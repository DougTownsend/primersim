#include "design.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <condition_variable>
#include <cstring>
#include <mutex>
#include <sys/resource.h>
#include <exception>
#include <thread>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace primersim {

    // Persistent worker threads: run(n, f) calls f(i) for i in [0, n) on the
    // workers and the calling thread (dynamic assignment) and returns when
    // all are done, rethrowing the first exception. Idle workers sleep.
    class WorkerPool {
        public:
            explicit WorkerPool(unsigned int workers) {
                threads_.reserve(workers);
                for (unsigned int t = 0; t < workers; t++) threads_.emplace_back([this] { loop(); });
            }
            ~WorkerPool() {
                { std::lock_guard<std::mutex> lk(m_); stop_ = true; }
                cv_.notify_all();
                for (auto &th : threads_) th.join();
            }
            void run(size_t n, const std::function<void(size_t)> &f) {
                if (n == 0) return;
                if (threads_.empty() || n == 1) { for (size_t i = 0; i < n; i++) f(i); return; }
                {
                    std::lock_guard<std::mutex> lk(m_);
                    f_ = &f; n_ = n; next_ = 0; failed_ = false; err_ = nullptr;
                    busy_ = threads_.size();
                    job_++;
                }
                cv_.notify_all();
                work();
                {
                    std::unique_lock<std::mutex> lk(m_);
                    done_.wait(lk, [this] { return busy_ == 0; });
                    f_ = nullptr;
                }
                if (err_) std::rethrow_exception(err_);
            }
        private:
            void work() {
                try {
                    for (size_t i; !failed_.load(std::memory_order_relaxed)
                                   && (i = next_.fetch_add(1)) < n_; ) (*f_)(i);
                } catch (...) {
                    if (!failed_.exchange(true)) err_ = std::current_exception();
                }
            }
            void loop() {
                unsigned long long seen = 0;
                for (;;) {
                    {
                        std::unique_lock<std::mutex> lk(m_);
                        cv_.wait(lk, [&] { return stop_ || job_ != seen; });
                        if (stop_) return;
                        seen = job_;
                    }
                    work();
                    std::lock_guard<std::mutex> lk(m_);
                    if (--busy_ == 0) done_.notify_one();
                }
            }
            std::vector<std::thread> threads_;
            std::mutex m_;
            std::condition_variable cv_, done_;
            bool stop_ = false;
            unsigned long long job_ = 0;
            size_t busy_ = 0, n_ = 0;
            const std::function<void(size_t)> *f_ = nullptr;
            std::atomic<size_t> next_{0};
            std::atomic<bool> failed_{false};
            std::exception_ptr err_;
    };

    namespace {
        const double R_GAS = 1.98720425864083;  // cal/(mol K)
    }

    Design::Design(const std::vector<std::string> &seqs, double mv, double dv,
                   double dntp, const std::vector<double> &temp_profile,
                   double address_conc, double primer_f, double primer_r,
                   unsigned int threads, int score_kind, const std::string &thal_cache)
        : mv_(mv), dv_(dv), dntp_(dntp), conc_(address_conc), pf_(primer_f),
          pr_(primer_r), temps_(temp_profile), threads_(threads > 0 ? threads : 1),
          score_kind_(score_kind) {
        if (seqs.empty()) throw std::invalid_argument("no sequences");
        if (temps_.empty()) throw std::invalid_argument("empty temperature profile");
        if (score_kind < -1 || score_kind > 1) throw std::invalid_argument("score_kind must be -1, 0 or 1");
        score_temp_c_ = temps_[0];
        pa.num_cpu = threads_;
        pa.set_primer_pool(seqs);
        long repaired = -1;
        bool p3_valid = true;
        if (!thal_cache.empty())   // arm A (score_kind 0) never reads the 3' cache
            repaired = pa.load_thal_cache(thal_cache, mv, dv, dntp, /*temp_c=*/55.0, threads_,
                                          /*allow_p3_stale=*/score_kind_ == 0, &p3_valid);
        if (repaired < 0) {
            pa.populate_dimer_cache(mv, dv, dntp, /*temp_c=*/55.0);
        } else {
            cache_loaded_ = true;
            cache_repaired_ = repaired;
            if (!p3_valid) p3_stale_ = true;
        }
        if (score_kind_ >= 0) build_score();
    }

    void Design::save_thal_cache(const std::string &path) const {
        if (!undo_.empty())
            throw std::runtime_error("uncommitted changes; commit() or rollback() first");
        pa.save_thal_cache(path, !p3_stale_);
    }

    Design::~Design() = default;

    bool Design::seq_conflicts(size_t p, const std::string &seq) const {
        if (p >= pa.primer_pool.size()) throw std::out_of_range("primer index out of range");
        for (const auto &a : addrs_) {
            if ((size_t)a.f_idx == p && seq == pa.primer_pool[a.r_idx].seq) return true;
            if ((size_t)a.r_idx == p && seq == pa.primer_pool[a.f_idx].seq) return true;
        }
        return false;
    }

    std::string Design::sequence(size_t p) const {
        if (p >= pa.primer_pool.size()) throw std::out_of_range("primer index out of range");
        return std::string(pa.primer_pool[p].seq);
    }

    // ---------------------------------------------------------------- score

    double Design::pair_K(size_t x, size_t y) const {
        const double T = score_temp_c_ + 273.15;
        auto Kof = [T](double dh, double ds) -> double {
            if (!std::isfinite(dh) || !std::isfinite(ds)) return 0.0;
            return std::exp(-(dh - T * ds) / (R_GAS * T));
        };
        if (score_kind_ == 0) {
            const auto &e = pa.total_at(x, y);   // honors a candidate overlay
            return Kof((double)e.dh, (double)e.ds);
        }
        // 3'-anchored: either strand's 3' end can be the one extended.
        auto k3 = [&](size_t a, size_t b) -> double {
            const auto &e = pa.p3_at(a, b);
            return Kof((double)e.dh + pa.dh_3p_offset, (double)e.ds);
        };
        return (x == y) ? k3(x, x) : k3(x, y) + k3(y, x);
    }

    double Design::spec_dg(size_t p) const {
        const size_t a = 2 * p;                 // seq slot; a+1 = rc slot
        const auto &e = pa.total_at(a, a + 1);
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

    // Primer score from its two row sums, its intended-pair K and dG.
    // Unintended: (f, s) for s != r and (r, s) for s != f, which includes
    // the self pairs (f, f) and (r, r).
    double Design::score_value(double krow_f, double krow_r, double k_fr, double spec) const {
        const size_t P = pa.primer_pool.size();
        const double RT = R_GAS * (score_temp_c_ + 273.15);
        const double count = 4.0 * (double)P - 2.0;
        const double sum = krow_f + krow_r - 2.0 * k_fr;
        const double avg = std::max(sum, 0.0) / count;
        const double nonspec_dg = avg > 0.0 ? -RT * std::log(avg)
                                            : std::numeric_limits<double>::infinity();
        return (nonspec_dg - spec) / 1000.0;
    }

    void Design::recompute_scores() {
        const size_t P = pa.primer_pool.size(), M = 2 * P;
        scores_.assign(P, 0.0);
        for (size_t p = 0; p < P; p++) {
            const size_t f = 2 * p, r = 2 * p + 1;
            scores_[p] = score_value(Krow_[f], Krow_[r], K_[f * M + r], spec_dg_[p]);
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
        gen_++;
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
        gen_++;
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
            const size_t old_count = incremental_refreshes_;
            undo_.push_back([this, old_t = std::move(old_t), old_w = std::move(old_w),
                             old_rowsum = std::move(old_rowsum), old_count]() {
                for (const auto &t : old_t) targets_[t.first] = t.second;
                for (const auto &w : old_w) W_[w.first] = w.second;
                rowsum_ = old_rowsum;
                incremental_refreshes_ = old_count;   // counts committed refreshes only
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
        // Rows outside `changed` differ only in the changed columns: update
        // their sums by the difference (O(N |changed|) instead of O(N^2)).
        // An exact full recompute every N incremental refreshes keeps
        // rounding drift bounded at O(N) amortized cost per refresh.
        const bool full = changed.size() == N || ++incremental_refreshes_ >= N;
        for (size_t i : changed)
            for (size_t a = 0; a < N; a++)
                if (!in_set[a]) {
                    const double nw = weight(a, i);
                    if (!full) rowsum_[a] += nw - W_[a * N + i];
                    W_[a * N + i] = nw;
                }
        auto row_sum = [&](size_t a) {
            double s = 0.0;
            for (size_t i = 0; i < N; i++) s += W_[a * N + i];
            rowsum_[a] = s;
        };
        if (full) {
            for (size_t a = 0; a < N; a++) row_sum(a);
            incremental_refreshes_ = 0;
        } else {
            for (size_t a : changed) row_sum(a);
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
        set_sequence_impl(p, seq, nullptr);
    }

    void Design::set_sequence_impl(size_t p, const std::string &seq,
                                   const Primeanneal::SlotOverlay *ov) {
        if (p >= pa.primer_pool.size()) throw std::out_of_range("primer index out of range");
        gen_++;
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
        if (ov) {
            if (ov->p != p || ov->seq != seq || ov->full != full)
                throw std::logic_error("candidate overlay does not match the move");
            pa.install_overlay(*ov);        // the thal results evaluate_candidates computed
        } else {
            pa.update_primer(p, seq, threads_, full);
        }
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
        if (!undo_.empty()) gen_++;
        for (auto it = undo_.rbegin(); it != undo_.rend(); ++it) (*it)();
        undo_.clear();
    }


    // ---------------------------------------------------------- candidates

    namespace {
        double cpu_seconds() {
            rusage r;
            getrusage(RUSAGE_SELF, &r);
            return r.ru_utime.tv_sec + r.ru_stime.tv_sec + 1e-6 * (r.ru_utime.tv_usec + r.ru_stime.tv_usec);
        }
        double wall_seconds() {
            return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
        }

        struct OverlayGuard {   // install a thread's overlay for one scope
            explicit OverlayGuard(const Primeanneal::SlotOverlay *ov) { Primeanneal::tl_overlay = ov; }
            ~OverlayGuard() { Primeanneal::tl_overlay = nullptr; }
        };
    }

    std::vector<std::vector<double>> Design::evaluate_candidates(
            const std::vector<std::pair<size_t, std::string>> &cands) {
        if (p3_stale_ && !addrs_.empty())
            throw std::runtime_error("3' cache is stale; cannot evaluate pair candidates");
        const size_t C = cands.size();
        const bool full = !(score_kind_ == 0 && addrs_.empty());
        batch_gen_ = ~0ULL;
        for (size_t c = 0; c < C; c++) {
            if (cands[c].first >= pa.primer_pool.size()) throw std::out_of_range("primer index out of range");
            for (char ch : cands[c].second)
                if (ch != 'A' && ch != 'C' && ch != 'G' && ch != 'T')
                    throw std::invalid_argument("sequence must be ACGT");
        }
        if (!pool_) pool_.reset(new WorkerPool(threads_ - 1));
        double w = wall_seconds(), cpu = cpu_seconds();
        auto lap = [&](int k) {
            const double w1 = wall_seconds(), c1 = cpu_seconds();
            batch_timing_[2 * k] = w1 - w; batch_timing_[2 * k + 1] = c1 - cpu;
            w = w1; cpu = c1;
        };

        // Setup (arrays, sequences) and hairpins, one candidate per task.
        // resize keeps earlier batches' buffers for reuse.
        batch_.resize(C);
        pool_->run(C, [&](size_t c) {
            pa.prepare_overlay(batch_[c], cands[c].first, cands[c].second, full, nullptr);
            pa.overlay_hairpins(batch_[c]);
        });
        lap(0);

        // Phase 1: every candidate's thal calls in one pool. A unit is all
        // calls of one (slot j, partner b) of one candidate (<= 3 calls);
        // contiguous blocks keep each worker inside one candidate.
        thal_args ta_any = pa.cache_thal_args(), ta_3p = ta_any;
        ta_any.type = thal_any;
        ta_3p.type = thal_end1;
        const size_t M = 2 * pa.primer_pool.size(), U = 2 * M, T = C * U;
        const size_t block = 32;
        pool_->run((T + block - 1) / block, [&](size_t blk) {
            const size_t lo = blk * block, hi = std::min(T, lo + block);
            for (size_t k = lo; k < hi; k++) {
                const size_t c = k / U, r = k % U;
                pa.run_overlay_unit(batch_[c], (unsigned char)(r / M), r % M, ta_any, ta_3p);
            }
        });
        lap(1);

        // Phase 2: score the candidates concurrently, each with its overlay.
        std::vector<std::vector<double>> out(C);
        pool_->run(C, [&](size_t c) {
            OverlayGuard guard(&batch_[c]);
            if (!addrs_.empty())        out[c] = candidate_ratios(batch_[c].p);
            else if (score_kind_ >= 0)  out[c] = candidate_scores(batch_[c].p);
        });
        lap(2);
        batch_gen_ = gen_;
        return out;
    }

    void Design::apply_candidate(size_t c) {
        if (batch_gen_ != gen_ || c >= batch_.size())
            throw std::runtime_error("no current candidate batch (state changed since evaluate_candidates)");
        set_sequence_impl(batch_[c].p, batch_[c].seq, &batch_[c]);
    }

    // refresh_score_slots(p) + recompute_scores(), read-only and in the same
    // floating-point order, so the result is bit-identical.
    std::vector<double> Design::candidate_scores(size_t p) const {
        const size_t P = pa.primer_pool.size(), M = 2 * P;
        const size_t s0 = 2 * p, s1 = 2 * p + 1;
        std::vector<double> n0(M), n1(M);
        for (size_t y = 0; y < M; y++) n0[y] = pair_K(s0, y);
        for (size_t y = 0; y < M; y++) n1[y] = pair_K(s1, y);
        // Final K' entries: rows/columns s0, s1 from n0/n1; the (s0, s1)
        // pair ends as the s1 pass wrote it, n1[s0].
        auto Knew = [&](size_t x, size_t y) -> double {
            if (x == s0) return y == s1 ? n1[s0] : n0[y];
            if (x == s1) return n1[y];
            if (y == s0) return n0[x];
            if (y == s1) return n1[x];
            return K_[x * M + y];
        };
        std::vector<double> krow = Krow_;
        for (size_t y = 0; y < M; y++) {
            if (y == s0 || y == s1) continue;
            krow[y] += n0[y] - K_[s0 * M + y];
            krow[y] += n1[y] - K_[s1 * M + y];
        }
        for (size_t s : {s0, s1}) {
            double sum = 0.0;
            for (size_t y = 0; y < M; y++) sum += Knew(s, y);
            krow[s] = sum;
        }
        const double spec = spec_dg(p);
        std::vector<double> sc(P);
        for (size_t q = 0; q < P; q++) {
            const size_t f = 2 * q, r = 2 * q + 1;
            sc[q] = score_value(krow[f], krow[r], Knew(f, r), q == p ? spec : spec_dg_[q]);
        }
        return sc;
    }

    // refresh_pairs(addresses using p) + address_log10_ratios(), read-only
    // and in the same floating-point order, so the result is bit-identical.
    std::vector<double> Design::candidate_ratios(size_t p) {
        const size_t N = addrs_.size();
        std::vector<size_t> changed;
        for (size_t a = 0; a < N; a++)
            if ((size_t)addrs_[a].f_idx == p || (size_t)addrs_[a].r_idx == p)
                changed.push_back(a);
        if (changed.empty()) return address_log10_ratios();
        std::vector<long> pos(N, -1);
        for (size_t k = 0; k < changed.size(); k++) pos[changed[k]] = (long)k;

        std::vector<TargetRun> trs(changed.size());
        for (size_t k = 0; k < changed.size(); k++)
            pa.target_run(addrs_, changed[k], temps_, conc_, pf_, pr_, mv_, dv_, dntp_, trs[k]);
        auto tr_of = [&](size_t a) -> const TargetRun & {
            return pos[a] >= 0 ? trs[pos[a]] : targets_[a];
        };
        auto weight = [&](size_t a, size_t i) -> double {
            if (a == i) return 0.0;
            const TargetRun &tr = tr_of(a);
            return pa.offtarget_conc(addrs_, a, i, tr, temps_, conc_) / tr.T_final;
        };
        std::vector<std::vector<double>> rows(changed.size(), std::vector<double>(N));
        for (size_t k = 0; k < changed.size(); k++)
            for (size_t i = 0; i < N; i++) rows[k][i] = weight(changed[k], i);
        std::vector<std::vector<double>> cols(changed.size(), std::vector<double>(N, 0.0));
        for (size_t k = 0; k < changed.size(); k++)
            for (size_t a = 0; a < N; a++)
                if (pos[a] < 0) cols[k][a] = weight(a, changed[k]);

        const bool full = changed.size() == N || incremental_refreshes_ + 1 >= N;
        std::vector<double> q(N);
        for (size_t a = 0; a < N; a++) {
            double rs;
            if (pos[a] >= 0) {
                rs = 0.0;
                for (size_t i = 0; i < N; i++) rs += rows[pos[a]][i];
            } else if (full) {
                rs = 0.0;
                for (size_t i = 0; i < N; i++)
                    rs += pos[i] >= 0 ? cols[pos[i]][a] : W_[a * N + i];
            } else {
                rs = rowsum_[a];
                for (size_t k = 0; k < changed.size(); k++)
                    rs += cols[k][a] - W_[a * N + changed[k]];
            }
            q[a] = rs > 0.0 ? -std::log10(rs) : std::numeric_limits<double>::infinity();
        }
        return q;
    }

}
