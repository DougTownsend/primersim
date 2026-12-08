// pybind11 binding for primersim. Exposes a thin `Engine` class over
// Primeanneal: it owns the primer pool + the (primers, cations)-keyed
// dimer cache, and runs the parallel numerics. Everything the biologist
// touches — address tokens, binom enumeration, touchdown profiles,
// scalar→vector broadcasting, output shaping, validation — lives in the
// Python `Simulator` wrapper (primersim/__init__.py).
//
// The compute methods release the GIL (py::gil_scoped_release): the C++
// thread pool touches no Python objects, so this gives real parallelism
// without the multi-MB cache duplication that multiprocessing would cost.

#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include <pybind11/numpy.h>
#include <tuple>
#include <vector>
#include <string>
#include <stdexcept>
#include <cmath>

#include "eq.hpp"
#include "design.hpp"

namespace py = pybind11;
using primersim::Primeanneal;
using primersim::pairing;
using primersim::Design;

// One address from Python, as a (f_idx, r_idx, f_rc, r_rc) tuple. Python
// has already resolved "<idx>r" tokens into indices + rc flags.
using AddrTuple = std::tuple<int, int, bool, bool>;

namespace {

std::vector<pairing> to_pairings(const std::vector<AddrTuple> &addrs) {
    std::vector<pairing> out;
    out.reserve(addrs.size());
    for (const auto &a : addrs) {
        pairing p;
        p.f_idx = std::get<0>(a);
        p.r_idx = std::get<1>(a);
        p.f_rc  = std::get<2>(a);
        p.r_rc  = std::get<3>(a);
        out.push_back(p);
    }
    return out;
}

// Engine: a Primeanneal plus the salt the cache was last built with.
// Storing the salt here (rather than accepting it per-call) keeps the
// dimer cache and the live hairpin recomputation in sim_pcr consistent —
// the one correctness constraint the design calls out.
class Engine {
public:
    Engine(const std::string &primers_file, double mv, double dv,
           double dntp, unsigned int num_cpu, const std::string &thal_cache = "")
        : mv_(mv), dv_(dv), dntp_(dntp) {
        pa_.num_cpu = num_cpu > 0 ? num_cpu : 1;
        pa_.read_primer_pool(primers_file.c_str());
        if (pa_.primer_pool.empty())
            throw std::runtime_error("no primers read from '" + primers_file + "'");
        init_cache(thal_cache);
    }

    // Build from in-memory sequences instead of a primers file.
    Engine(const std::vector<std::string> &seqs, double mv, double dv,
           double dntp, unsigned int num_cpu, const std::string &thal_cache = "")
        : mv_(mv), dv_(dv), dntp_(dntp) {
        if (seqs.empty()) throw std::invalid_argument("no sequences given");
        for (const auto &sq : seqs)
            for (char c : sq)
                if (c != 'A' && c != 'C' && c != 'G' && c != 'T')
                    throw std::invalid_argument("sequences must be ACGT");
        pa_.num_cpu = num_cpu > 0 ? num_cpu : 1;
        pa_.set_primer_pool(seqs);
        init_cache(thal_cache);
    }

    // Thal-cache file (see Primeanneal::save_thal_cache): load_thal_cache
    // fills the caches from it, recomputing primers it lacks; a missing or
    // unusable file falls back to the full sweep.
    void init_cache(const std::string &thal_cache) {
        long r = -1;
        if (!thal_cache.empty())
            r = pa_.load_thal_cache(thal_cache, mv_, dv_, dntp_, /*temp_c=*/55.0, pa_.num_cpu,
                                    /*allow_p3_stale=*/false, nullptr);
        if (r < 0) {
            rebuild_cache();
            cache_loaded_ = false;
            cache_repaired_ = 0;
        } else {
            cache_loaded_ = true;
            cache_repaired_ = r;
        }
    }
    void save_thal_cache(const std::string &path) const { pa_.save_thal_cache(path, true); }
    bool cache_loaded() const { return cache_loaded_; }
    long cache_repaired() const { return cache_repaired_; }

    size_t num_primers() const { return pa_.primer_pool.size(); }

    std::string primer_seq(size_t i) const {
        if (i >= pa_.primer_pool.size())
            throw std::out_of_range("primer index out of range");
        return std::string(pa_.primer_pool[i].seq);
    }

    unsigned int num_cpu() const { return pa_.num_cpu; }

    // Constant dH (cal/mol) added to the 3'-anchored (productive) bindings
    // only — models extra stability from polymerase binding the primer's
    // 3' junction. Applied per-simulate at K computation; no cache rebuild,
    // so this is cheap to sweep. Negative = more stable.
    void set_3p_dh_offset(double dh) { pa_.dh_3p_offset = dh; }
    double get_3p_dh_offset() const { return pa_.dh_3p_offset; }

    void set_rejali_p_extend(bool enabled, double exponent) {
        if (!std::isfinite(exponent) || exponent < 0.0)
            throw std::invalid_argument("P_extend exponent must be finite and >= 0");
        pa_.rejali_p_extend_enabled = enabled;
        pa_.rejali_p_extend_exponent = exponent;
    }
    bool get_rejali_p_extend_enabled() const {
        return pa_.rejali_p_extend_enabled;
    }
    double get_rejali_p_extend_exponent() const {
        return pa_.rejali_p_extend_exponent;
    }
    double rejali_extension_probability(
            const std::string &primer, const std::string &target_site) const {
        if (primer.empty() || target_site.empty())
            throw std::invalid_argument("primer and target_site must be nonempty");
        return pa_.rejali_extension_probability(
            primer.c_str(), target_site.c_str());
    }
    void set_position_p_extend(
            bool enabled, double cutoff, double exponent, double floor) {
        if (!std::isfinite(cutoff) || cutoff <= 0.0)
            throw std::invalid_argument("P_extend cutoff must be finite and > 0");
        if (!std::isfinite(exponent) || exponent <= 0.0)
            throw std::invalid_argument("P_extend exponent must be finite and > 0");
        if (!std::isfinite(floor) || floor < 0.0 || floor > 1.0)
            throw std::invalid_argument("P_extend floor must be finite and in [0, 1]");
        pa_.position_p_extend_enabled = enabled;
        pa_.position_p_extend_cutoff = cutoff;
        pa_.position_p_extend_exponent = exponent;
        pa_.position_p_extend_floor = floor;
    }
    double configured_extension_probability(
            const std::string &primer, const std::string &target_site) const {
        if (primer.empty() || target_site.empty())
            throw std::invalid_argument("primer and target_site must be nonempty");
        return pa_.configured_extension_probability(
            primer.c_str(), target_site.c_str());
    }
    void set_address_p_extend(const std::vector<double> &probabilities) {
        for (double probability : probabilities) {
            if (!std::isfinite(probability) ||
                    probability < 0.0 || probability > 1.0) {
                throw std::invalid_argument(
                    "address extension probabilities must be finite and in [0, 1]");
            }
        }
        pa_.address_p_extend_override = probabilities;
    }

    // --- Manual thermodynamic-cache control -------------------------------
    // Override the dH/dS the engine uses, so primersim can be driven by an
    // external predictor (ViennaRNA / oxDNA / ...) instead of thal. The cache
    // is keyed by SLOT = 2*primer_index + kind, where kind 0 = the primer's
    // literal sequence and kind 1 = its reverse complement; num_slots() =
    // 2*num_primers(). Two caches:
    //   total (thal_any)  — symmetric interaction        [get/set_cache_total]
    //   3'  (thal_end1)   — slot `a`'s 3' end anchored    [get/set_cache_3p]
    // dh in cal/mol, ds in cal/mol/K; the engine forms K(T) = exp(-(dh - T*ds)
    // / (R*T)) each cycle. Construction and set_cations() repopulate from thal,
    // so apply manual values AFTER those. Entries left unset keep their thal
    // values (partial override is safe); note ds must not accidentally be left
    // at 0 with dh=0 for a real interaction (that is a phantom K=1 duplex).
    size_t num_slots() const { return 2 * pa_.primer_pool.size(); }

    void set_cache_total(int a, int b, double dh, double ds) {
        auto &e = pa_.dimer_cache[total_idx(a, b)];
        e.dh = (ThalReal)dh; e.ds = (ThalReal)ds;
    }
    std::tuple<double, double> get_cache_total(int a, int b) const {
        const auto &e = pa_.dimer_cache[total_idx(a, b)];
        return std::make_tuple((double)e.dh, (double)e.ds);
    }
    void set_cache_3p(int a, int b, double dh, double ds) {
        auto &e = pa_.dimer_3p_cache[tp_idx(a, b)];
        e.dh = (ThalReal)dh; e.ds = (ThalReal)ds;
    }
    std::tuple<double, double> get_cache_3p(int a, int b) const {
        const auto &e = pa_.dimer_3p_cache[tp_idx(a, b)];
        return std::make_tuple((double)e.dh, (double)e.ds);
    }

    // Rebuild the dH/dS cache under new cations. Expensive (runs the full
    // pairwise thal sweep over num_cpu threads); the salt correction is
    // baked into the stored entropy, so this is mandatory when cations
    // change. Temperature does NOT go here — it is applied per-cycle.
    void set_cations(double mv, double dv, double dntp) {
        mv_ = mv; dv_ = dv; dntp_ = dntp;
        py::gil_scoped_release nogil;
        rebuild_cache();
    }

    // Single-address simulation (item 6). Returns (ratio, final_concs)
    // where final_concs[i] is address i's final F+R total in this run.
    std::tuple<double, std::vector<double>>
    simulate_address(const std::vector<AddrTuple> &addrs, unsigned int addr,
                     const std::vector<double> &temp_profile,
                     const std::vector<double> &address_conc,
                     double primer_f, double primer_r) {
        std::vector<pairing> pairings = to_pairings(addrs);
        if (addr >= pairings.size())
            throw std::out_of_range("address index out of range");
        if (address_conc.size() != pairings.size())
            throw std::invalid_argument("address_conc length must equal number of addresses");
        double ratio;
        std::vector<double> concs;
        {
            py::gil_scoped_release nogil;
            ratio = pa_.sim_pcr(pairings, nullptr, addr,
                                (unsigned int)temp_profile.size(), temp_profile,
                                address_conc, primer_f, primer_r,
                                mv_, dv_, dntp_, /*log_cycles=*/false, &concs);
        }
        return std::make_tuple(ratio, std::move(concs));
    }

    // Batch simulation (item 7). Returns (ratios, NxN conc matrix).
    std::tuple<std::vector<double>, std::vector<std::vector<double>>>
    simulate_all(const std::vector<AddrTuple> &addrs,
                 const std::vector<double> &temp_profile,
                 const std::vector<double> &address_conc,
                 double primer_f, double primer_r, unsigned int threads) {
        std::vector<pairing> pairings = to_pairings(addrs);
        if (address_conc.size() != pairings.size())
            throw std::invalid_argument("address_conc length must equal number of addresses");
        std::vector<double> ratios;
        std::vector<std::vector<double>> mat;
        {
            py::gil_scoped_release nogil;
            pa_.sim_all(pairings, (unsigned int)temp_profile.size(), temp_profile,
                        address_conc, primer_f, primer_r, mv_, dv_, dntp_,
                        threads, &ratios, &mat);
        }
        return std::make_tuple(std::move(ratios), std::move(mat));
    }

    // Closed-form prediction (Primeanneal::predict_all). Returns
    // (ratios, weights) with weights a len(rows) x N float64 array;
    // rows empty = every address.
    std::tuple<std::vector<double>, py::array_t<double>>
    predict(const std::vector<AddrTuple> &addrs,
            const std::vector<double> &temp_profile,
            const std::vector<double> &address_conc,
            double primer_f, double primer_r, unsigned int threads,
            const std::vector<size_t> &rows) {
        std::vector<pairing> pairings = to_pairings(addrs);
        if (address_conc.size() != pairings.size())
            throw std::invalid_argument("address_conc length must equal number of addresses");
        std::vector<double> ratios, weights;
        {
            py::gil_scoped_release nogil;
            pa_.predict_all(pairings, (unsigned int)temp_profile.size(), temp_profile,
                            address_conc, primer_f, primer_r, mv_, dv_, dntp_,
                            threads, rows, &ratios, &weights);
        }
        const size_t N = pairings.size();
        const size_t NR = ratios.size();
        py::array_t<double> w({NR, N});
        if (NR * N)
            std::copy(weights.begin(), weights.end(), w.mutable_data());
        return std::make_tuple(std::move(ratios), std::move(w));
    }

private:
    void rebuild_cache() {
        pa_.populate_dimer_cache(mv_, dv_, dntp_, /*temp_c=*/55.0);
    }

    void check_slot(int s) const {
        if (s < 0 || (size_t)s >= 2 * pa_.primer_pool.size())
            throw std::out_of_range("cache slot out of range [0, 2*num_primers)");
    }
    // Canonical (symmetric) index into the triangular total cache.
    size_t total_idx(int a, int b) const {
        check_slot(a); check_slot(b);
        if (a > b) { int t = a; a = b; b = t; }
        size_t M = 2 * pa_.primer_pool.size();
        return (size_t)a * (2 * M - a - 1) / 2 + (size_t)b;
    }
    // Row-major index into the square 3'-anchored cache (a = anchored primer).
    size_t tp_idx(int a, int b) const {
        check_slot(a); check_slot(b);
        size_t M = 2 * pa_.primer_pool.size();
        return (size_t)a * M + (size_t)b;
    }

    Primeanneal pa_;
    double mv_, dv_, dntp_;
    bool cache_loaded_ = false;
    long cache_repaired_ = 0;
};

}  // namespace

PYBIND11_MODULE(_core, m) {
    m.doc() = "C++ core for primersim (PCR equilibrium simulator).";

    py::class_<Design>(m, "Design")
        .def(py::init([](const std::vector<std::string> &seqs, double mv, double dv,
                         double dntp, const std::vector<double> &temp_profile,
                         double address_conc, double primer_f, double primer_r,
                         unsigned int threads, int score_kind, const std::string &thal_cache) {
                 py::gil_scoped_release nogil;
                 return new Design(seqs, mv, dv, dntp, temp_profile, address_conc,
                                   primer_f, primer_r, threads, score_kind, thal_cache);
             }),
             py::arg("seqs"), py::arg("mv"), py::arg("dv"), py::arg("dntp"),
             py::arg("temp_profile"), py::arg("address_conc"),
             py::arg("primer_f"), py::arg("primer_r"), py::arg("threads"),
             py::arg("score_kind"), py::arg("thal_cache") = "")
        .def("save_thal_cache", [](const Design &d, const std::string &path) {
                 py::gil_scoped_release nogil;
                 d.save_thal_cache(path);
             }, py::arg("path"))
        .def("cache_loaded", &Design::cache_loaded)
        .def("cache_repaired", &Design::cache_repaired)
        .def("num_primers", &Design::num_primers)
        .def("sequence", &Design::sequence, py::arg("p"))
        .def("set_sequence", [](Design &d, size_t p, const std::string &seq) {
                 py::gil_scoped_release nogil;
                 d.set_sequence(p, seq);
             }, py::arg("p"), py::arg("seq"))
        .def("evaluate_candidates",
             [](Design &d, const std::vector<std::pair<size_t, std::string>> &cands) {
                 std::vector<std::vector<double>> qs;
                 {
                     py::gil_scoped_release nogil;
                     qs = d.evaluate_candidates(cands);
                 }
                 py::list out;
                 for (const auto &q : qs) {
                     py::array_t<double> a(q.size());
                     if (!q.empty()) std::copy(q.begin(), q.end(), a.mutable_data());
                     out.append(a);
                 }
                 return out;
             }, py::arg("candidates"),
             "Score (primer, sequence) moves without applying them; one objective "
             "vector per candidate (address log10 ratios, or primer scores)")
        .def("batch_timing", [](const Design &d) {
                 const auto &t = d.batch_timing();
                 py::dict r;
                 r["prep_wall"] = t[0]; r["prep_cpu"] = t[1];
                 r["thal_wall"] = t[2]; r["thal_cpu"] = t[3];
                 r["score_wall"] = t[4]; r["score_cpu"] = t[5];
                 return r;
             }, "Wall/CPU seconds of the last evaluate_candidates call by phase")
        .def("seq_conflicts", &Design::seq_conflicts, py::arg("p"), py::arg("seq"),
             "True if primer p taking seq would give some address equal F and R sequences")
        .def("apply_candidate", [](Design &d, size_t c) {
                 py::gil_scoped_release nogil;
                 d.apply_candidate(c);
             }, py::arg("c"))
        .def("set_addresses", [](Design &d, const std::vector<AddrTuple> &addrs) {
                 auto pr = to_pairings(addrs);
                 py::gil_scoped_release nogil;
                 d.set_addresses(pr);
             }, py::arg("addresses"))
        .def("set_address", [](Design &d, size_t k, const AddrTuple &a) {
                 auto pr = to_pairings({a});
                 py::gil_scoped_release nogil;
                 d.set_address(k, pr[0]);
             }, py::arg("k"), py::arg("address"))
        .def("num_addresses", &Design::num_addresses)
        .def("address", [](const Design &d, size_t k) {
                 const pairing &p = d.address(k);
                 return AddrTuple(p.f_idx, p.r_idx, p.f_rc, p.r_rc);
             }, py::arg("k"))
        .def("address_log10_ratios", &Design::address_log10_ratios)
        .def("primer_scores", &Design::primer_scores)
        .def("weights", [](const Design &d) {
                 const size_t N = d.num_addresses();
                 py::array_t<double> w({N, N});
                 if (N) std::copy(d.weights().begin(), d.weights().end(), w.mutable_data());
                 return w;
             })
        .def("cache_total", [](const Design &d, int a, int b) {
                 const size_t M = 2 * d.num_primers();
                 if (a < 0 || b < 0 || (size_t)a >= M || (size_t)b >= M)
                     throw std::out_of_range("slot out of range");
                 size_t lo = std::min(a, b), hi = std::max(a, b);
                 const auto &e = d.pa.dimer_cache[lo * (2*M - lo - 1) / 2 + hi];
                 return std::make_tuple((double)e.dh, (double)e.ds);
             }, py::arg("a"), py::arg("b"))
        .def("cache_3p", [](const Design &d, int a, int b) {
                 const size_t M = 2 * d.num_primers();
                 if (a < 0 || b < 0 || (size_t)a >= M || (size_t)b >= M)
                     throw std::out_of_range("slot out of range");
                 const auto &e = d.pa.dimer_3p_cache[(size_t)a * M + b];
                 return std::make_tuple((double)e.dh, (double)e.ds);
             }, py::arg("a"), py::arg("b"))
        .def("hairpin", [](const Design &d, int s) {
                 const auto &e = d.pa.hairpin_cache.at(s);
                 return std::make_tuple((double)e.dh, (double)e.ds);
             }, py::arg("slot"))
        .def("commit", &Design::commit)
        .def("rollback", &Design::rollback)
        .def("pending", &Design::pending);

    py::class_<Engine>(m, "Engine")
        .def(py::init<const std::string &, double, double, double, unsigned int,
                      const std::string &>(),
             py::arg("primers_file"), py::arg("mv"), py::arg("dv"),
             py::arg("dntp"), py::arg("num_cpu"), py::arg("thal_cache") = "",
             py::call_guard<py::gil_scoped_release>())
        .def(py::init<const std::vector<std::string> &, double, double, double, unsigned int,
                      const std::string &>(),
             py::arg("seqs"), py::arg("mv"), py::arg("dv"),
             py::arg("dntp"), py::arg("num_cpu"), py::arg("thal_cache") = "",
             py::call_guard<py::gil_scoped_release>())
        .def("save_thal_cache", &Engine::save_thal_cache, py::arg("path"),
             py::call_guard<py::gil_scoped_release>())
        .def("cache_loaded", &Engine::cache_loaded)
        .def("cache_repaired", &Engine::cache_repaired)
        .def("num_primers", &Engine::num_primers)
        .def("primer_seq", &Engine::primer_seq, py::arg("i"))
        .def("num_cpu", &Engine::num_cpu)
        .def("set_cations", &Engine::set_cations,
             py::arg("mv"), py::arg("dv"), py::arg("dntp"))
        .def("set_3p_dh_offset", &Engine::set_3p_dh_offset, py::arg("dh"))
        .def("get_3p_dh_offset", &Engine::get_3p_dh_offset)
        .def("set_rejali_p_extend", &Engine::set_rejali_p_extend,
             py::arg("enabled"), py::arg("exponent") = 1.0)
        .def("get_rejali_p_extend_enabled",
             &Engine::get_rejali_p_extend_enabled)
        .def("get_rejali_p_extend_exponent",
             &Engine::get_rejali_p_extend_exponent)
        .def("rejali_extension_probability",
             &Engine::rejali_extension_probability,
             py::arg("primer"), py::arg("target_site"))
        .def("set_position_p_extend", &Engine::set_position_p_extend,
             py::arg("enabled"), py::arg("cutoff"), py::arg("exponent"),
             py::arg("floor") = 0.0)
        .def("configured_extension_probability",
             &Engine::configured_extension_probability,
             py::arg("primer"), py::arg("target_site"))
        .def("set_address_p_extend", &Engine::set_address_p_extend,
             py::arg("probabilities"))
        .def("num_slots", &Engine::num_slots)
        .def("set_cache_total", &Engine::set_cache_total,
             py::arg("a"), py::arg("b"), py::arg("dh"), py::arg("ds"))
        .def("get_cache_total", &Engine::get_cache_total, py::arg("a"), py::arg("b"))
        .def("set_cache_3p", &Engine::set_cache_3p,
             py::arg("a"), py::arg("b"), py::arg("dh"), py::arg("ds"))
        .def("get_cache_3p", &Engine::get_cache_3p, py::arg("a"), py::arg("b"))
        .def("simulate_address", &Engine::simulate_address,
             py::arg("addresses"), py::arg("addr"), py::arg("temp_profile"),
             py::arg("address_conc"), py::arg("primer_f"), py::arg("primer_r"))
        .def("simulate_all", &Engine::simulate_all,
             py::arg("addresses"), py::arg("temp_profile"),
             py::arg("address_conc"), py::arg("primer_f"),
             py::arg("primer_r"), py::arg("threads"))
        .def("predict", &Engine::predict,
             py::arg("addresses"), py::arg("temp_profile"),
             py::arg("address_conc"), py::arg("primer_f"),
             py::arg("primer_r"), py::arg("threads"), py::arg("rows"));
}
