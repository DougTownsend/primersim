// Incremental evaluation state for primer-set design (phase three).
//
// A Design owns a Primeanneal whose primer pool is the set being designed.
// It keeps up to two objectives current as the set changes:
//
//   * primer scores (arm A): primergen's per-primer score,
//       q_p = -RT ln( mean K over p's 4P-2 unintended interactions )
//             - dG(p's intended duplex)                      [kcal/mol]
//     with K taken from the total (thal_any) cache, or optionally from the
//     3'-anchored cache (either strand's 3' end extending).
//
//   * pair weights (arms A' and B): predict_ratio's weight matrix
//     W[a][i] = off-target conc of address i / target conc in a's run, with
//     each address's quality = log10 ratio = -log10(sum_i W[a][i]).
//
// Every mutation (set_sequence, set_address) records how to undo itself.
// rollback() reverts everything since the last commit(), exactly (saved
// values are restored, nothing is recomputed), so a search can evaluate a
// candidate move and discard it cheaply.

#ifndef PRIMERSIM_DESIGN_HPP
#define PRIMERSIM_DESIGN_HPP

#include <array>
#include <functional>
#include <memory>
#include <string>
#include <vector>
#include "eq.hpp"

namespace primersim {

    class WorkerPool;   // persistent threads for evaluate_candidates (design.cpp)

    class Design {
        public:
            // score_kind: -1 = no primer-score objective, 0 = total (thal_any)
            // K, 1 = 3'-anchored K (K3p(x,y) + K3p(y,x); with dh_3p_offset).
            // thal_cache: optional file (Primeanneal::save_thal_cache) to fill
            // the thal caches from instead of the full sweep; primers not in
            // it are recomputed. Missing/unusable file -> full sweep.
            Design(const std::vector<std::string> &seqs, double mv, double dv,
                   double dntp, const std::vector<double> &temp_profile,
                   double address_conc, double primer_f, double primer_r,
                   unsigned int threads, int score_kind,
                   const std::string &thal_cache = "");
            ~Design();
            Design(const Design &) = delete;
            Design &operator=(const Design &) = delete;

            size_t num_primers() const { return pa.primer_pool.size(); }
            std::string sequence(size_t p) const;
            // Replace primer p's sequence; updates caches and both objectives.
            void set_sequence(size_t p, const std::string &seq);

            // Parallel candidate evaluation. Scores each candidate sequence
            // move (p, seq) as if set_sequence(p, seq) had been applied to
            // the current state, without changing anything: all candidates'
            // thal calls run in one thread pool, then the candidates are
            // scored concurrently. Returns, per candidate, the objective
            // vector the move would produce: address_log10_ratios() if
            // addresses are set, else primer_scores(). Bit-identical to
            // set_sequence + read-out. Sequences must be valid ACGT and the
            // caller must skip no-op moves (seq equal to the current one).
            std::vector<std::vector<double>> evaluate_candidates(
                const std::vector<std::pair<size_t, std::string>> &cands);
            // Apply candidate c of the last evaluate_candidates call (state
            // unchanged since) from its stored thal results: same effect and
            // undo record as set_sequence, without repeating the thal calls.
            void apply_candidate(size_t c);
            // Wall and CPU seconds of the last evaluate_candidates call:
            // {prep wall, prep cpu, thal wall, thal cpu, score wall, score cpu}
            // (prep = overlay setup + hairpins; CPU is the whole process's).
            const std::array<double, 6> &batch_timing() const { return batch_timing_; }
            // True if replacing primer p's sequence by seq would make some
            // address's F and R sequences equal.
            bool seq_conflicts(size_t p, const std::string &seq) const;

            // Pair objective. set_addresses() (re)initializes it and clears
            // the undo log; set_address() changes one address.
            void set_addresses(const std::vector<pairing> &addrs);
            void set_address(size_t k, const pairing &pr);
            size_t num_addresses() const { return addrs_.size(); }
            const pairing &address(size_t k) const { return addrs_.at(k); }
            std::vector<double> address_log10_ratios() const;
            const std::vector<double> &weights() const { return W_; }

            // Primer-score objective (empty if score_kind == -1).
            const std::vector<double> &primer_scores() const { return scores_; }

            // Write the thal caches of the current (committed) state.
            void save_thal_cache(const std::string &path) const;
            // How the constructor filled the caches: loaded from thal_cache
            // (with cache_repaired() primers recomputed) or a full sweep.
            bool cache_loaded() const { return cache_loaded_; }
            long cache_repaired() const { return cache_repaired_; }

            void commit() { undo_.clear(); }
            void rollback();
            size_t pending() const { return undo_.size(); }

            Primeanneal pa;

        private:
            double mv_, dv_, dntp_, conc_, pf_, pr_;
            std::vector<double> temps_;
            unsigned int threads_;
            int score_kind_;
            bool p3_stale_ = false;  // score-only mode skipped 3'/hairpin updates
            bool cache_loaded_ = false;
            long cache_repaired_ = 0;
            double score_temp_c_;

            // pair objective
            std::vector<pairing> addrs_;
            std::vector<TargetRun> targets_;
            std::vector<double> W_;       // N x N, row-major
            std::vector<double> rowsum_;
            size_t incremental_refreshes_ = 0;  // since the last full rowsum_ recompute

            // primer-score objective
            std::vector<double> K_;        // M x M symmetric
            std::vector<double> Krow_;     // row sums of K_
            std::vector<double> spec_dg_;  // per primer, cal/mol
            std::vector<double> scores_;   // per primer, kcal/mol

            std::vector<std::function<void()>> undo_;

            // Last evaluate_candidates batch, valid while gen_ == batch_gen_.
            std::vector<Primeanneal::SlotOverlay> batch_;
            unsigned long long gen_ = 0, batch_gen_ = ~0ULL;
            std::array<double, 6> batch_timing_{};
            std::unique_ptr<WorkerPool> pool_;   // created on first use

            double pair_K(size_t x, size_t y) const;
            double spec_dg(size_t p) const;
            void build_score();
            void refresh_score_slots(size_t p);
            void recompute_scores();
            double score_value(double krow_f, double krow_r, double k_fr, double spec) const;
            void set_sequence_impl(size_t p, const std::string &seq,
                                   const Primeanneal::SlotOverlay *ov);
            // Objective after replacing primer p, computed with the calling
            // thread's overlay installed; reads the state, writes nothing.
            std::vector<double> candidate_scores(size_t p) const;
            std::vector<double> candidate_ratios(size_t p);
            void refresh_pairs(const std::vector<size_t> &changed);
    };

}

#endif
