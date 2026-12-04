#include "design.hpp"

#include <algorithm>
#include <cstring>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace primersim {

    namespace {
        const double R_GAS = 1.98720425864083;  // cal/(mol K)
    }

    Design::Design(const std::vector<std::string> &seqs, double mv, double dv,
                   double dntp, const std::vector<double> &temp_profile,
                   double address_conc, double primer_f, double primer_r,
                   unsigned int threads, int score_kind)
        : mv_(mv), dv_(dv), dntp_(dntp), conc_(address_conc), pf_(primer_f),
          pr_(primer_r), temps_(temp_profile), threads_(threads > 0 ? threads : 1),
          score_kind_(score_kind) {
        if (seqs.empty()) throw std::invalid_argument("no sequences");
        if (temps_.empty()) throw std::invalid_argument("empty temperature profile");
        if (score_kind < -1 || score_kind > 1) throw std::invalid_argument("score_kind must be -1, 0 or 1");
        score_temp_c_ = temps_[0];
        pa.num_cpu = threads_;
        pa.set_primer_pool(seqs);
        pa.populate_dimer_cache(mv, dv, dntp, /*temp_c=*/55.0);
        if (score_kind_ >= 0) build_score();
    }

    std::string Design::sequence(size_t p) const {
        if (p >= pa.primer_pool.size()) throw std::out_of_range("primer index out of range");
        return std::string(pa.primer_pool[p].seq);
    }

    // ---------------------------------------------------------------- score

    double Design::pair_K(size_t x, size_t y) const {
        const size_t M = 2 * pa.primer_pool.size();
        const double T = score_temp_c_ + 273.15;
        auto Kof = [T](double dh, double ds) -> double {
            if (!std::isfinite(dh) || !std::isfinite(ds)) return 0.0;
            return std::exp(-(dh - T * ds) / (R_GAS * T));
        };
        if (score_kind_ == 0) {
            size_t lo = std::min(x, y), hi = std::max(x, y);
            const auto &e = pa.dimer_cache[lo * (2*M - lo - 1) / 2 + hi];
            return Kof((double)e.dh, (double)e.ds);
        }
        // 3'-anchored: either strand's 3' end can be the one extended.
        auto k3 = [&](size_t a, size_t b) -> double {
            const auto &e = pa.dimer_3p_cache[a * M + b];
            return Kof((double)e.dh + pa.dh_3p_offset, (double)e.ds);
        };
        return (x == y) ? k3(x, x) : k3(x, y) + k3(y, x);
    }

    double Design::spec_dg(size_t p) const {
        const size_t M = 2 * pa.primer_pool.size();
        const size_t a = 2 * p;                 // seq slot; a+1 = rc slot
        const auto &e = pa.dimer_cache[a * (2*M - a - 1) / 2 + (a + 1)];
        return (double)e.dh - (score_temp_c_ + 273.15) * (double)e.ds;
    }

    void Design::build_score() {
        const size_t P = pa.primer_pool.size(), M = 2 * P;
        K_.assign(M * M, 0.0);
        for (size_t x = 0; x < M; x++)
            for (size_t y = x; y < M; y++)
                K_[x * M + y] = K_[y * M + x] = pair_K(x, y);
        Krow_.assign(M, 0.0);
        for (size_t x = 0; x < M; x++) {
            double s = 0.0;
            for (size_t y = 0; y < M; y++) s += K_[x * M + y];
            Krow_[x] = s;
        }
        spec_dg_.assign(P, 0.0);
        for (size_t p = 0; p < P; p++) spec_dg_[p] = spec_dg(p);
        recompute_scores();
    }

    void Design::recompute_scores() {
        const size_t P = pa.primer_pool.size(), M = 2 * P;
        const double RT = R_GAS * (score_temp_c_ + 273.15);
        const double count = 4.0 * (double)P - 2.0;
        scores_.assign(P, 0.0);
        for (size_t p = 0; p < P; p++) {
            const size_t f = 2 * p, r = 2 * p + 1;
            // Unintended: (f, s) for s != r and (r, s) for s != f, which
            // includes the self pairs (f, f) and (r, r).
            const double sum = Krow_[f] + Krow_[r] - 2.0 * K_[f * M + r];
            const double avg = std::max(sum, 0.0) / count;
            const double nonspec_dg = avg > 0.0 ? -RT * std::log(avg)
                                                : std::numeric_limits<double>::infinity();
            scores_[p] = (nonspec_dg - spec_dg_[p]) / 1000.0;
        }
    }

    void Design::refresh_score_slots(size_t p) {
        const size_t P = pa.primer_pool.size(), M = 2 * P;
        const size_t s0 = 2 * p, s1 = 2 * p + 1;
        // Save what will change.
        std::vector<double> old_r0(K_.begin() + s0 * M, K_.begin() + (s0 + 1) * M);
        std::vector<double> old_r1(K_.begin() + s1 * M, K_.begin() + (s1 + 1) * M);
        std::vector<double> old_krow = Krow_, old_scores = scores_;
        const double old_spec = spec_dg_[p];
        undo_.push_back([this, s0, s1, M, p, old_r0, old_r1, old_krow, old_scores, old_spec]() {
            for (size_t y = 0; y < M; y++) {
                K_[s0 * M + y] = K_[y * M + s0] = old_r0[y];
                K_[s1 * M + y] = K_[y * M + s1] = old_r1[y];
            }
            Krow_ = old_krow; scores_ = old_scores; spec_dg_[p] = old_spec;
        });
        // Update rows/columns s0, s1 and the row sums incrementally.
        for (size_t s : {s0, s1}) {
            for (size_t y = 0; y < M; y++) {
                const double nk = pair_K(s, y);
                const double ok = K_[s * M + y];
                if (y != s0 && y != s1) Krow_[y] += nk - ok;
                K_[s * M + y] = K_[y * M + s] = nk;
            }
        }
        for (size_t s : {s0, s1}) {
            double sum = 0.0;
            for (size_t y = 0; y < M; y++) sum += K_[s * M + y];
            Krow_[s] = sum;
        }
        spec_dg_[p] = spec_dg(p);
        recompute_scores();
    }

    // ---------------------------------------------------------------- pairs

    void Design::set_addresses(const std::vector<pairing> &addrs) {
        if (p3_stale_)
            throw std::runtime_error("3' cache is stale (sequences changed in score-only mode); "
                                     "build a new Design from the current sequences");
        for (const auto &a : addrs)
            if (a.f_idx < 0 || a.r_idx < 0 || (size_t)a.f_idx >= num_primers()
                    || (size_t)a.r_idx >= num_primers())
                throw std::out_of_range("address primer index out of range");
        addrs_ = addrs;
        const size_t N = addrs_.size();
        targets_.assign(N, TargetRun());
        W_.assign(N * N, 0.0);
        rowsum_.assign(N, 0.0);
        std::vector<size_t> all(N);
        for (size_t k = 0; k < N; k++) all[k] = k;
        refresh_pairs(all);
        undo_.clear();
    }

    void Design::set_address(size_t k, const pairing &pr) {
        if (k >= addrs_.size()) throw std::out_of_range("address index out of range");
        if (pr.f_idx < 0 || pr.r_idx < 0 || (size_t)pr.f_idx >= num_primers()
                || (size_t)pr.r_idx >= num_primers())
            throw std::out_of_range("address primer index out of range");
        const pairing old = addrs_[k];
        undo_.push_back([this, k, old]() { addrs_[k] = old; });
        addrs_[k] = pr;
        refresh_pairs({k});
    }

    // Recompute everything that depends on the addresses in `changed`: their
    // target runs and rows, and their columns in every other row.
    void Design::refresh_pairs(const std::vector<size_t> &changed) {
        const size_t N = addrs_.size();
        if (N == 0 || changed.empty()) return;
        std::vector<char> in_set(N, 0);
        for (size_t a : changed) in_set[a] = 1;

        // Save state for rollback.
        {
            std::vector<std::pair<size_t, TargetRun>> old_t;
            std::vector<std::pair<size_t, double>> old_w;
            for (size_t a : changed) {
                old_t.emplace_back(a, targets_[a]);
                for (size_t i = 0; i < N; i++) old_w.emplace_back(a * N + i, W_[a * N + i]);
            }
            for (size_t i : changed)
                for (size_t a = 0; a < N; a++)
                    if (!in_set[a]) old_w.emplace_back(a * N + i, W_[a * N + i]);
            std::vector<double> old_rowsum = rowsum_;
            undo_.push_back([this, old_t = std::move(old_t), old_w = std::move(old_w),
                             old_rowsum = std::move(old_rowsum)]() {
                for (const auto &t : old_t) targets_[t.first] = t.second;
                for (const auto &w : old_w) W_[w.first] = w.second;
                rowsum_ = old_rowsum;
            });
        }

        // Work items: target runs first (rows need them), then weights.
        for (size_t a : changed)
            pa.target_run(addrs_, a, temps_, conc_, pf_, pr_, mv_, dv_, dntp_, targets_[a]);
        auto weight = [&](size_t a, size_t i) -> double {
            if (a == i) return 0.0;
            return pa.offtarget_conc(addrs_, a, i, targets_[a], temps_, conc_)
                   / targets_[a].T_final;
        };
        for (size_t a : changed)
            for (size_t i = 0; i < N; i++) W_[a * N + i] = weight(a, i);
        for (size_t i : changed)
            for (size_t a = 0; a < N; a++)
                if (!in_set[a]) W_[a * N + i] = weight(a, i);
        for (size_t a = 0; a < N; a++) {
            double s = 0.0;
            for (size_t i = 0; i < N; i++) s += W_[a * N + i];
            rowsum_[a] = s;
        }
    }

    std::vector<double> Design::address_log10_ratios() const {
        std::vector<double> q(rowsum_.size());
        for (size_t a = 0; a < q.size(); a++)
            q[a] = rowsum_[a] > 0.0 ? -std::log10(rowsum_[a])
                                    : std::numeric_limits<double>::infinity();
        return q;
    }

    // ---------------------------------------------------------------- moves

    void Design::set_sequence(size_t p, const std::string &seq) {
        if (p >= pa.primer_pool.size()) throw std::out_of_range("primer index out of range");
        for (char c : seq)
            if (c != 'A' && c != 'C' && c != 'G' && c != 'T')
                throw std::invalid_argument("sequence must be ACGT");
        // Save the cache entries this primer touches, plus its sequence.
        std::vector<size_t> ti, pi;
        pa.primer_cache_indices(p, &ti, &pi);
        std::vector<dh_ds_cache_entry> old_t(ti.size()), old_p(pi.size());
        for (size_t k = 0; k < ti.size(); k++) old_t[k] = pa.dimer_cache[ti[k]];
        for (size_t k = 0; k < pi.size(); k++) old_p[k] = pa.dimer_3p_cache[pi[k]];
        dh_ds_cache_entry old_h0 = pa.hairpin_cache[2*p], old_h1 = pa.hairpin_cache[2*p+1];
        std::string old_seq = sequence(p);
        undo_.push_back([this, p, ti = std::move(ti), pi = std::move(pi),
                         old_t = std::move(old_t), old_p = std::move(old_p),
                         old_h0, old_h1, old_seq]() {
            primer_seq &ps = pa.primer_pool[p];
            delete[] ps.seq; delete[] ps.rc;
            ps.seq = new char[old_seq.size() + 1];
            ps.rc  = new char[old_seq.size() + 1];
            strcpy(ps.seq, old_seq.c_str());
            pa.reverse_comp(ps.seq, ps.rc);
            for (size_t k = 0; k < ti.size(); k++) pa.dimer_cache[ti[k]] = old_t[k];
            for (size_t k = 0; k < pi.size(); k++) pa.dimer_3p_cache[pi[k]] = old_p[k];
            pa.hairpin_cache[2*p] = old_h0;
            pa.hairpin_cache[2*p+1] = old_h1;
        });
        // Arm A (total-cache score, no addresses) never reads the 3' cache or
        // hairpins, so skip them; set_addresses refuses to run afterwards.
        const bool full = !(score_kind_ == 0 && addrs_.empty());
        pa.update_primer(p, seq, threads_, full);
        if (!full) p3_stale_ = true;

        if (score_kind_ >= 0) refresh_score_slots(p);
        if (!addrs_.empty()) {
            std::vector<size_t> changed;
            for (size_t a = 0; a < addrs_.size(); a++)
                if ((size_t)addrs_[a].f_idx == p || (size_t)addrs_[a].r_idx == p)
                    changed.push_back(a);
            refresh_pairs(changed);
        }
    }

    void Design::rollback() {
        for (auto it = undo_.rbegin(); it != undo_.rend(); ++it) (*it)();
        undo_.clear();
    }

}
