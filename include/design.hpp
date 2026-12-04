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

#include <functional>
#include <string>
#include <vector>
#include "eq.hpp"

namespace primersim {

    class Design {
        public:
            // score_kind: -1 = no primer-score objective, 0 = total (thal_any)
            // K, 1 = 3'-anchored K (K3p(x,y) + K3p(y,x); with dh_3p_offset).
            Design(const std::vector<std::string> &seqs, double mv, double dv,
                   double dntp, const std::vector<double> &temp_profile,
                   double address_conc, double primer_f, double primer_r,
                   unsigned int threads, int score_kind);

            size_t num_primers() const { return pa.primer_pool.size(); }
            std::string sequence(size_t p) const;
            // Replace primer p's sequence; updates caches and both objectives.
            void set_sequence(size_t p, const std::string &seq);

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
            double score_temp_c_;

            // pair objective
            std::vector<pairing> addrs_;
            std::vector<TargetRun> targets_;
            std::vector<double> W_;       // N x N, row-major
            std::vector<double> rowsum_;

            // primer-score objective
            std::vector<double> K_;        // M x M symmetric
            std::vector<double> Krow_;     // row sums of K_
            std::vector<double> spec_dg_;  // per primer, cal/mol
            std::vector<double> scores_;   // per primer, kcal/mol

            std::vector<std::function<void()>> undo_;

            double pair_K(size_t x, size_t y) const;
            double spec_dg(size_t p) const;
            void build_score();
            void refresh_score_slots(size_t p);
            void recompute_scores();
            void refresh_pairs(const std::vector<size_t> &changed);
    };

}

#endif
