#include <stdio.h>
#include <math.h>
#include <vector>
#include <string.h>
#include <stdlib.h>
#include <thread>
#include <atomic>
#include <random>
#include <numeric>
#include <algorithm>
#include <fstream>
#include <mutex>
#include <string>
#include <sys/stat.h>
#include <sys/mman.h>
#include <fcntl.h>
#include <unistd.h>
#include <cerrno>
#include <stdexcept>
#include <unordered_map>

#include "thal.h"
#include "eq.hpp"

namespace primersim{

    static size_t terminal_match_distance(
            const char *primer, const char *target_site) {
        const size_t primer_len = strlen(primer);
        const size_t target_len = strlen(target_site);
        const size_t overlap = std::min(primer_len, target_len);
        size_t distance = 0;
        while (distance < overlap &&
               primer[primer_len - 1 - distance] ==
               target_site[target_len - 1 - distance]) {
            ++distance;
        }
        return distance;
    }

    Primeanneal::Primeanneal(){
        num_cpu = 1;
    }

    Primeanneal::~Primeanneal(){
        for(auto &p : primers){
            delete[] p.f;
            delete[] p.rc;
        }
        primers.clear();
        for(auto &a : addresses){
            delete[] a.f;
            delete[] a.r;
            delete[] a.f_rc;
            delete[] a.r_rc;
        }
        addresses.clear();
        for(auto &p : primer_pool){
            delete[] p.seq;
            delete[] p.rc;
        }
        primer_pool.clear();
    }

    double Primeanneal::dg_to_eq_const(double dg, double temp_c){
        double temp_k = temp_c + 273.15;
        const double ideal_gas_constant = 1.98720425864083;
        return exp(dg / (-ideal_gas_constant*temp_k));
    }

    double Primeanneal::dhds_to_eq_const(ThalReal dhds[2], double temp_c){
        // dhds entries promote to double for the math; sim_pcr's chain
        // keeps full double precision regardless of ThalReal.
        double dg = (double)dhds[dh] - (temp_c+273.15) * (double)dhds[ds];
        return dg_to_eq_const(dg, temp_c);
    }

    double Primeanneal::rejali_extension_probability(
            const char *primer, const char *target_site) const {
        if (!rejali_p_extend_enabled)
            return 1.0;

        const size_t primer_len = strlen(primer);
        const size_t target_len = strlen(target_site);
        const size_t overlap = std::min(primer_len, target_len);

        // Align the 3' ends. PrimerSim address sites are primer identities
        // stored in the same 5'->3' orientation, so equal characters denote
        // a correctly paired primer/template base after reverse complementation.
        const size_t distance =
            terminal_match_distance(primer, target_site);

        // Perfect terminal overlap, or a mismatch beyond the region measured
        // by Rejali et al., receives no catalytic extension penalty.
        if (distance == overlap || distance >= 10)
            return 1.0;

        // Geometric-mean relative extension rates for the eight mismatch
        // types measured across position in the authors' 25-14 substrate.
        // Values at 4 and 6 bases are pooled by isotonic regression because
        // the final paper reports a monotonic position effect. Interpolation
        // is linear in log(rate), matching the log scale of the measurements.
        struct PositionRate { double distance; double relative_rate; };
        static constexpr PositionRate position_rates[] = {
            {0.0, 0.0004633221270574473},
            {1.0, 0.005532856707153395},
            {2.0, 0.07127021139924815},
            {4.0, 0.2449747468305833},
            {6.0, 0.2449747468305833},
            {8.0, 0.5591302252800897},
            {10.0, 0.6895983054607273},
        };

        double position_rate = position_rates[0].relative_rate;
        for (size_t i = 1; i < sizeof(position_rates) / sizeof(position_rates[0]); ++i) {
            if ((double)distance <= position_rates[i].distance) {
                const double x0 = position_rates[i - 1].distance;
                const double x1 = position_rates[i].distance;
                const double fraction = ((double)distance - x0) / (x1 - x0);
                const double log_rate =
                    std::log(position_rates[i - 1].relative_rate) * (1.0 - fraction) +
                    std::log(position_rates[i].relative_rate) * fraction;
                position_rate = std::exp(log_rate);
                break;
            }
        }

        auto complement = [](char base) -> char {
            switch (base) {
                case 'A': return 'T';
                case 'C': return 'G';
                case 'G': return 'C';
                case 'T': return 'A';
                default: return 'N';
            }
        };

        // The publication reports mismatch pairs as template-primer. The
        // target_site sequence is the primer identity for that site, so its
        // complement is the actual template base opposite the active primer.
        const char template_base =
            complement(target_site[target_len - 1 - distance]);
        const char primer_base = primer[primer_len - 1 - distance];

        // Terminal rates (nt/s/polymerase) from the same 25-14 substrate.
        // Scaling by their eight-type geometric mean preserves the position
        // curve while extending it to all 12 mismatch identities.
        double type_rate = 0.07135160756684689;
        if      (template_base == 'T' && primer_base == 'G') type_rate = 0.9600;
        else if (template_base == 'G' && primer_base == 'T') type_rate = 0.6600;
        else if (template_base == 'A' && primer_base == 'C') type_rate = 0.2600;
        else if (template_base == 'C' && primer_base == 'A') type_rate = 0.2500;
        else if (template_base == 'T' && primer_base == 'C') type_rate = 0.6100;
        else if (template_base == 'C' && primer_base == 'T') type_rate = 0.1400;
        else if (template_base == 'T' && primer_base == 'T') type_rate = 0.0490;
        else if (template_base == 'G' && primer_base == 'G') type_rate = 0.1150;
        else if (template_base == 'C' && primer_base == 'C') type_rate = 0.0180;
        else if (template_base == 'A' && primer_base == 'A') type_rate = 0.0150;
        else if (template_base == 'A' && primer_base == 'G') type_rate = 0.0029;
        else if (template_base == 'G' && primer_base == 'A') type_rate = 0.0037;

        static constexpr double position_type_geomean =
            0.07135160756684689;
        double probability = position_rate * type_rate / position_type_geomean;
        probability = std::max(0.0, std::min(1.0, probability));
        probability = std::pow(probability, rejali_p_extend_exponent);
        return std::max(0.0, std::min(1.0, probability));
    }

    double Primeanneal::position_extension_probability(
            const char *primer, const char *target_site) const {
        if (!position_p_extend_enabled)
            return 1.0;

        const size_t overlap = std::min(strlen(primer), strlen(target_site));
        const size_t distance =
            terminal_match_distance(primer, target_site);
        if (distance == overlap ||
                (double)distance >= position_p_extend_cutoff) {
            return 1.0;
        }

        const double scaled =
            (double)distance / position_p_extend_cutoff;
        return position_p_extend_floor +
            (1.0 - position_p_extend_floor) *
            std::pow(scaled, position_p_extend_exponent);
    }

    double Primeanneal::configured_extension_probability(
            const char *primer, const char *target_site) const {
        if (position_p_extend_enabled)
            return position_extension_probability(primer, target_site);
        return rejali_extension_probability(primer, target_site);
    }

    void Primeanneal::reverse_comp(const char *fwd, char *rc){
        int end = strlen(fwd)-1;
        for (int i = 0; i <= end; i++){
            if (fwd[i] == 'A')
                rc[end-i] = 'T';
            else if (fwd[i] == 'T')
                rc[end-i] = 'A';
            else if (fwd[i] == 'G')
                rc[end-i] = 'C';
            else if (fwd[i] == 'C')
                rc[end-i] = 'G';
        }
        rc[end+1] = '\0';
    }

    thal_results Primeanneal::calc_dimer(char *seq1, char *seq2, thal_args a){
        unsigned char *seq1_uchar = (unsigned char *)seq1;
        unsigned char *seq2_uchar = (unsigned char *)seq2;
        thal_results o;
        thal(seq1_uchar, seq2_uchar, &a, THL_FAST, &o);
        return o;
    }

    thal_results Primeanneal::calc_hairpin(char *seq1, thal_args a){
        unsigned char *seq1_uchar = (unsigned char *)seq1;
        a.type = thal_hairpin;
        thal_results o;
        thal(seq1_uchar, seq1_uchar, &a, THL_FAST, &o);
        return o;
    }

    void Primeanneal::read_primer_pool(const char *filename){
        // Free any previously-loaded primers before clearing.
        for (auto &p : primer_pool) {
            delete[] p.seq;
            delete[] p.rc;
        }
        primer_pool.clear();

        FILE *infile = fopen(filename, "r");
        char buffer[100];
        // Trailing space in format eats newlines / trailing whitespace.
        // %*[^\n] would fail on lines with no junk between the value
        // and the newline, leaving the stream stuck on the newline.
        while (fscanf(infile, "%99[ACGT] ", buffer) == 1) {
            primer_seq p;
            size_t len = strlen(buffer) + 1;
            p.seq = new char[len];
            p.rc  = new char[len];
            strcpy(p.seq, buffer);
            reverse_comp(p.seq, p.rc);
            primer_pool.push_back(p);
        }
        fclose(infile);
    }

    // Parse one "<idx>[r]" token (e.g. "12" or "12r") into idx + rc flag.
    // Returns true on success. Used by read_pairings.
    static bool parse_pair_token(const char *s, int *idx_out, bool *rc_out) {
        char *end = nullptr;
        long v = strtol(s, &end, 10);
        if (end == s) return false;
        *idx_out = (int)v;
        *rc_out  = (*end == 'r' || *end == 'R');
        return true;
    }

    void Primeanneal::read_pairings(const char *filename){
        pairings.clear();
        FILE *infile = fopen(filename, "r");
        char line[128];
        while (fgets(line, sizeof(line), infile)) {
            // Each line is "<idx>[r],<idx>[r]". The "r" suffix on either
            // token marks RC of that primer. Pre-RC files (no "r"
            // anywhere) parse correctly and produce f_rc=r_rc=false.
            char a[32], b[32];
            if (sscanf(line, "%31[0-9rR],%31[0-9rR]", a, b) != 2) continue;
            pairing pr;
            if (!parse_pair_token(a, &pr.f_idx, &pr.f_rc)) continue;
            if (!parse_pair_token(b, &pr.r_idx, &pr.r_rc)) continue;
            pairings.push_back(pr);
        }
        fclose(infile);
    }

    void Primeanneal::write_pairings(const char *filename){
        FILE *outfile = fopen(filename, "w");
        for (const auto &pr : pairings) {
            fprintf(outfile, "%d%s,%d%s\n",
                    pr.f_idx, pr.f_rc ? "r" : "",
                    pr.r_idx, pr.r_rc ? "r" : "");
        }
        fclose(outfile);
    }

    void Primeanneal::populate_dimer_cache(double mv_conc, double dv_conc, double dntp_conc, double temp_c){
        thal_args ta;
        set_thal_default_args(&ta);
        ta.mv = mv_conc;
        ta.dv = dv_conc;
        ta.dntp = dntp_conc;
        ta.temp = 273.15 + temp_c;

        // Two caches keyed by (primer_index, kind={seq=0, rc=1}) over
        // M = 2 * primer_pool.size() slots:
        //
        //   dimer_cache (thal_any, total interaction):
        //     symmetric → triangular storage; canonical (a, b) with
        //     a <= b at idx(a, b) = a*(2*M - a - 1)/2 + b. sim_pcr's
        //     cached() lambda swaps to canonical order before indexing.
        //
        //   dimer_3p_cache (thal_end1, primer-3'-end-anchored portion):
        //     asymmetric → square storage; idx(a, b) = a*M + b. seq1 is
        //     index `a`; thal_end1 anchors seq1's 3' end at the duplex
        //     end. Lookup convention is "primer in seq1 slot, strand
        //     in seq2 slot" so the result is the productive
        //     (amplifying) alignment energy.
        const size_t P = primer_pool.size();
        const size_t M = 2 * P;
        dimer_cache.assign(M * (M + 1) / 2, {0, 0});
        dimer_3p_cache.assign(M * M, {0, 0});
        cache_mv = mv_conc; cache_dv = dv_conc; cache_dntp = dntp_conc; cache_temp_c = temp_c;
        hairpin_cache.assign(M, {0, 0});
        for (size_t a = 0; a < M; a++) {
            char *sq = (a % 2 == 0) ? primer_pool[a/2].seq : primer_pool[a/2].rc;
            thal_results oh = calc_hairpin(sq, ta);
            hairpin_cache[a].dh = (ThalReal)oh.dh;
            hairpin_cache[a].ds = (ThalReal)oh.ds;
        }

        // Cyclic distribution by `a` for load balance — the triangular
        // half (any) has decreasing per-row work as a grows; the square
        // half (end1) is uniform. Cyclic averages both out.
        const unsigned int nthreads = num_cpu > 0 ? num_cpu : 1;
        std::vector<std::thread> threads;
        threads.reserve(nthreads);
        for (unsigned int t = 0; t < nthreads; t++) {
            threads.emplace_back([this, t, nthreads, M, ta]() {
                thal_args ta_any = ta; ta_any.type = thal_any;
                thal_args ta_3p  = ta; ta_3p.type  = thal_end1;
                for (size_t a = t; a < M; a += nthreads) {
                    size_t i = a / 2;
                    int    ki = (int)(a % 2);
                    char *seq_a = (ki == 0) ? this->primer_pool[i].seq : this->primer_pool[i].rc;
                    size_t row_off_any = a * (2*M - a - 1) / 2;
                    size_t row_off_3p  = a * M;
                    for (size_t b = 0; b < M; b++) {
                        size_t j = b / 2;
                        int    kj = (int)(b % 2);
                        char *seq_b = (kj == 0) ? this->primer_pool[j].seq : this->primer_pool[j].rc;

                        // 3' end-anchored alignment (asymmetric, full square).
                        thal_results o3p;
                        thal((unsigned char*)seq_a, (unsigned char*)seq_b,
                             &ta_3p, THL_FAST, &o3p);
                        auto &p3 = this->dimer_3p_cache[row_off_3p + b];
                        p3.dh = (ThalReal)o3p.dh;
                        p3.ds = (ThalReal)o3p.ds;

                        // Total alignment (symmetric, canonical only).
                        if (b >= a) {
                            thal_results oa;
                            thal((unsigned char*)seq_a, (unsigned char*)seq_b,
                                 &ta_any, THL_FAST, &oa);
                            auto &pa = this->dimer_cache[row_off_any + b];
                            pa.dh = (ThalReal)oa.dh;
                            pa.ds = (ThalReal)oa.ds;
                        }
                    }
                }
            });
        }
        for (auto &th : threads) th.join();
    }

    void Primeanneal::set_primer_pool(const std::vector<std::string> &seqs){
        for (auto &p : primer_pool) {
            delete[] p.seq;
            delete[] p.rc;
        }
        primer_pool.clear();
        for (const auto &s : seqs) {
            primer_seq p;
            p.seq = new char[s.size() + 1];
            p.rc  = new char[s.size() + 1];
            strcpy(p.seq, s.c_str());
            reverse_comp(p.seq, p.rc);
            primer_pool.push_back(p);
        }
        dimer_cache.clear();
        dimer_3p_cache.clear();
        hairpin_cache.clear();
    }

    void Primeanneal::primer_cache_indices(size_t p, std::vector<size_t> *total_idx, std::vector<size_t> *p3_idx) const {
        const size_t M = 2 * primer_pool.size();
        const size_t s0 = 2 * p, s1 = 2 * p + 1;
        total_idx->clear();
        p3_idx->clear();
        for (size_t s : {s0, s1}) {
            for (size_t b = 0; b < M; b++) {
                if (!(s == s1 && b == s0)) {                // total: (s0, s1) once
                    size_t lo = std::min(s, b), hi = std::max(s, b);
                    total_idx->push_back(lo * (2*M - lo - 1) / 2 + hi);
                }
                p3_idx->push_back(s * M + b);               // row s
                if (b != s0 && b != s1) p3_idx->push_back(b * M + s);  // column s
            }
        }
    }

    void Primeanneal::update_primer(size_t p, const std::string &seq, unsigned int threads, bool full){
        if (p >= primer_pool.size()) throw std::out_of_range("primer index out of range");
        if (cache_mv < 0) throw std::runtime_error("cache not built");
        delete[] primer_pool[p].seq;
        delete[] primer_pool[p].rc;
        primer_pool[p].seq = new char[seq.size() + 1];
        primer_pool[p].rc  = new char[seq.size() + 1];
        strcpy(primer_pool[p].seq, seq.c_str());
        reverse_comp(primer_pool[p].seq, primer_pool[p].rc);

        thal_args ta;
        set_thal_default_args(&ta);
        ta.mv = cache_mv; ta.dv = cache_dv; ta.dntp = cache_dntp;
        ta.temp = 273.15 + cache_temp_c;
        const size_t M = 2 * primer_pool.size();
        auto slot_seq = [this](size_t s) -> char* {
            return (s % 2 == 0) ? primer_pool[s/2].seq : primer_pool[s/2].rc;
        };
        // Work list: (kind, a, b, cache index). kind 0 = total, 1 = 3'.
        struct Task { int kind; size_t a, b, idx; };
        std::vector<Task> tasks;
        tasks.reserve(6 * M);
        const size_t s0 = 2 * p, s1 = 2 * p + 1;
        for (size_t s : {s0, s1}) {
            for (size_t b = 0; b < M; b++) {
                if (!(s == s1 && b == s0)) {
                    size_t lo = std::min(s, b), hi = std::max(s, b);
                    tasks.push_back({0, lo, hi, lo * (2*M - lo - 1) / 2 + hi});
                }
                if (!full) continue;
                tasks.push_back({1, s, b, s * M + b});
                if (b != s0 && b != s1) tasks.push_back({1, b, s, b * M + s});
            }
        }

        const unsigned int nthreads = threads > 0 ? threads : 1;
        auto work = [&](unsigned int t) {
            thal_args ta_any = ta; ta_any.type = thal_any;
            thal_args ta_3p  = ta; ta_3p.type  = thal_end1;
            for (size_t k = t; k < tasks.size(); k += nthreads) {
                const Task &tk = tasks[k];
                thal_results o;
                thal((unsigned char*)slot_seq(tk.a), (unsigned char*)slot_seq(tk.b),
                     tk.kind == 0 ? &ta_any : &ta_3p, THL_FAST, &o);
                auto &e = (tk.kind == 0) ? dimer_cache[tk.idx] : dimer_3p_cache[tk.idx];
                e.dh = (ThalReal)o.dh;
                e.ds = (ThalReal)o.ds;
            }
        };
        if (nthreads == 1) {
            work(0);
        } else {
            std::vector<std::thread> pool;
            for (unsigned int t = 0; t < nthreads; t++) pool.emplace_back(work, t);
            for (auto &th : pool) th.join();
        }
        if (full && hairpin_cache.size() == M) {
            for (size_t s : {s0, s1}) {
                thal_results oh = calc_hairpin(slot_seq(s), ta);
                hairpin_cache[s].dh = (ThalReal)oh.dh;
                hairpin_cache[s].ds = (ThalReal)oh.ds;
            }
        }
    }

    // ------------------------------------------------- thal-cache files

    namespace {
        // File layout: header, the pool's sequences ('\n'-terminated, zero-
        // padded to a multiple of 8 bytes), then the hairpin (M), total
        // (M(M+1)/2, triangular) and 3' (M*M) caches as raw entries,
        // M = 2 * num_primers. Native byte order; the header records the
        // entry width so a float build refuses a double file.
        const char THAL_CACHE_MAGIC[8] = {'P', 'A', 'T', 'H', 'A', 'L', 'C', '1'};
        struct ThalCacheHeader {
            char magic[8];
            uint32_t version;
            uint32_t entry_size;    // sizeof(dh_ds_cache_entry)
            uint64_t num_primers;
            uint64_t seq_bytes;     // sequence block incl. padding
            double mv, dv, dntp, temp_c;
            uint32_t p3_valid;
            uint32_t reserved;
        };
        static_assert(sizeof(ThalCacheHeader) % 8 == 0, "header must keep entries aligned");
    }

    void Primeanneal::save_thal_cache(const std::string &path, bool p3_valid) const {
        if (cache_mv < 0) throw std::runtime_error("cache not built");
        const size_t P = primer_pool.size(), M = 2 * P;
        if (hairpin_cache.size() != M || dimer_cache.size() != M * (M + 1) / 2
                || dimer_3p_cache.size() != M * M)
            throw std::runtime_error("cache sizes do not match the primer pool");
        std::string seqs;
        for (const auto &ps : primer_pool) { seqs += ps.seq; seqs += '\n'; }
        seqs.resize((seqs.size() + 7) / 8 * 8, '\0');
        ThalCacheHeader h{};
        memcpy(h.magic, THAL_CACHE_MAGIC, sizeof h.magic);
        h.version = 1;
        h.entry_size = sizeof(dh_ds_cache_entry);
        h.num_primers = P;
        h.seq_bytes = seqs.size();
        h.mv = cache_mv; h.dv = cache_dv; h.dntp = cache_dntp; h.temp_c = cache_temp_c;
        h.p3_valid = p3_valid ? 1 : 0;

        const std::string tmp = path + ".tmp";
        FILE *f = fopen(tmp.c_str(), "wb");
        if (!f) throw std::runtime_error("cannot write " + tmp + ": " + strerror(errno));
        auto fail = [&](const char *what) {
            std::string msg = std::string(what) + " " + tmp + ": " + strerror(errno);
            fclose(f);
            remove(tmp.c_str());
            throw std::runtime_error(msg);
        };
        auto put = [&](const void *p, size_t n) {
            if (n && fwrite(p, 1, n, f) != n) fail("cannot write");
        };
        const size_t E = sizeof(dh_ds_cache_entry);
        put(&h, sizeof h);
        put(seqs.data(), seqs.size());
        put(hairpin_cache.data(), hairpin_cache.size() * E);
        put(dimer_cache.data(), dimer_cache.size() * E);
        put(dimer_3p_cache.data(), dimer_3p_cache.size() * E);
        if (fflush(f) != 0 || fsync(fileno(f)) != 0) fail("cannot flush");
        if (fclose(f) != 0) {
            remove(tmp.c_str());
            throw std::runtime_error("cannot close " + tmp + ": " + strerror(errno));
        }
        if (rename(tmp.c_str(), path.c_str()) != 0) {
            remove(tmp.c_str());
            throw std::runtime_error("cannot rename " + tmp + " to " + path + ": " + strerror(errno));
        }
    }

    long Primeanneal::load_thal_cache(const std::string &path, double mv_conc, double dv_conc,
                                      double dntp_conc, double temp_c, unsigned int threads,
                                      bool allow_p3_stale, bool *p3_valid) {
        int fd = open(path.c_str(), O_RDONLY);
        if (fd < 0) return -1;
        struct stat st;
        if (fstat(fd, &st) != 0 || (size_t)st.st_size < sizeof(ThalCacheHeader)) {
            close(fd);
            return -1;
        }
        const size_t fsize = (size_t)st.st_size;
        void *base = mmap(nullptr, fsize, PROT_READ, MAP_PRIVATE, fd, 0);
        close(fd);
        if (base == MAP_FAILED) return -1;
        struct Unmap {
            void *p; size_t n;
            void release() { if (p) munmap(p, n); p = nullptr; }
            ~Unmap() { release(); }
        } unmap{base, fsize};
        const char *b = static_cast<const char *>(base);

        ThalCacheHeader h;
        memcpy(&h, b, sizeof h);
        const size_t E = sizeof(dh_ds_cache_entry);
        if (memcmp(h.magic, THAL_CACHE_MAGIC, sizeof h.magic) != 0 || h.version != 1
                || h.entry_size != E || h.seq_bytes % 8 != 0)
            return -1;
        if (h.mv != mv_conc || h.dv != dv_conc || h.dntp != dntp_conc || h.temp_c != temp_c)
            return -1;
        if (!h.p3_valid && !allow_p3_stale) return -1;
        const size_t FP = h.num_primers, FM = 2 * FP;
        if (FP == 0 || sizeof h + h.seq_bytes + (FM + FM * (FM + 1) / 2 + FM * FM) * E != fsize)
            return -1;

        // The file's sequences -> first index with that sequence.
        std::unordered_map<std::string, size_t> file_idx;
        file_idx.reserve(2 * FP);
        {
            const char *s = b + sizeof h, *end = s + h.seq_bytes;
            size_t k = 0;
            while (k < FP) {
                const char *nl = static_cast<const char *>(memchr(s, '\n', end - s));
                if (!nl) return -1;
                file_idx.emplace(std::string(s, nl), k++);
                s = nl + 1;
            }
        }

        const size_t P = primer_pool.size(), M = 2 * P;
        if (P == 0) return -1;
        std::vector<long> map(P);
        size_t missing = 0;
        bool identity = (P == FP);
        for (size_t i = 0; i < P; i++) {
            auto it = file_idx.find(primer_pool[i].seq);
            if (it == file_idx.end()) {
                map[i] = -1;
                missing++;
                identity = false;
            } else {
                map[i] = (long)it->second;
                if (it->second != i) identity = false;
            }
        }
        if (2 * missing >= P) return -1;

        const dh_ds_cache_entry *f_hp = reinterpret_cast<const dh_ds_cache_entry *>(
            b + sizeof h + h.seq_bytes);
        const dh_ds_cache_entry *f_tot = f_hp + FM;
        const dh_ds_cache_entry *f_3p = f_tot + FM * (FM + 1) / 2;
        hairpin_cache.assign(M, {0, 0});
        dimer_cache.assign(M * (M + 1) / 2, {0, 0});
        dimer_3p_cache.assign(M * M, {0, 0});
        if (identity) {
            memcpy(hairpin_cache.data(), f_hp, M * E);
            memcpy(dimer_cache.data(), f_tot, dimer_cache.size() * E);
            memcpy(dimer_3p_cache.data(), f_3p, dimer_3p_cache.size() * E);
        } else {
            // Slot s of the pool -> slot in the file (-1: recomputed below).
            std::vector<long> fs(M);
            for (size_t s = 0; s < M; s++)
                fs[s] = map[s / 2] < 0 ? -1 : 2 * map[s / 2] + (long)(s % 2);
            const unsigned int nthreads = threads > 0 ? threads : 1;
            auto work = [&](unsigned int t) {
                for (size_t a = t; a < M; a += nthreads) {
                    if (fs[a] < 0) continue;
                    const size_t fa = (size_t)fs[a];
                    hairpin_cache[a] = f_hp[fa];
                    const size_t row_any = a * (2 * M - a - 1) / 2;
                    for (size_t bb = 0; bb < M; bb++) {
                        if (fs[bb] < 0) continue;
                        const size_t fb = (size_t)fs[bb];
                        dimer_3p_cache[a * M + bb] = f_3p[fa * FM + fb];
                        if (bb >= a) {
                            const size_t lo = std::min(fa, fb), hi = std::max(fa, fb);
                            dimer_cache[row_any + bb] = f_tot[lo * (2 * FM - lo - 1) / 2 + hi];
                        }
                    }
                }
            };
            if (nthreads == 1) {
                work(0);
            } else {
                std::vector<std::thread> pool;
                for (unsigned int t = 0; t < nthreads; t++) pool.emplace_back(work, t);
                for (auto &th : pool) th.join();
            }
        }
        cache_mv = mv_conc; cache_dv = dv_conc; cache_dntp = dntp_conc; cache_temp_c = temp_c;
        if (p3_valid) *p3_valid = h.p3_valid != 0;
        const bool full = h.p3_valid != 0;
        unmap.release();
        for (size_t i = 0; i < P; i++)
            if (map[i] < 0) {
                const std::string seq(primer_pool[i].seq);   // update_primer frees the old copy
                update_primer(i, seq, threads, full);
            }
        return (long)missing;
    }

    // ---------------------------------------------------------- overlays

    thread_local const Primeanneal::SlotOverlay *Primeanneal::tl_overlay = nullptr;

    thal_args Primeanneal::cache_thal_args() const {
        thal_args ta;
        set_thal_default_args(&ta);
        ta.mv = cache_mv; ta.dv = cache_dv; ta.dntp = cache_dntp;
        ta.temp = 273.15 + cache_temp_c;
        return ta;
    }

    void Primeanneal::prepare_overlay(SlotOverlay &ov, size_t p, const std::string &seq, bool full,
                                      std::vector<OverlayTask> *tasks) const {
        if (p >= primer_pool.size()) throw std::out_of_range("primer index out of range");
        if (cache_mv < 0) throw std::runtime_error("cache not built");
        const size_t M = 2 * primer_pool.size();
        const size_t s0 = 2 * p, s1 = 2 * p + 1;
        ov.p = p;
        ov.full = full;
        ov.seq = seq;
        ov.rc.assign(seq.size(), 'N');
        // reverse_comp is non-const but pure; do it by hand to stay const.
        for (size_t k = 0; k < seq.size(); k++) {
            const char c = seq[seq.size() - 1 - k];
            ov.rc[k] = c == 'A' ? 'T' : c == 'T' ? 'A' : c == 'C' ? 'G' : c == 'G' ? 'C' : c;
        }
        for (int j = 0; j < 2; j++) {
            ov.hp[j] = dh_ds_cache_entry{};
            ov.tot[j].assign(M, dh_ds_cache_entry{});
            ov.row3[j].assign(full ? M : 0, dh_ds_cache_entry{});
            ov.col3[j].assign(full ? M : 0, dh_ds_cache_entry{});
        }
        // Same task set as update_primer (order is irrelevant: each writes
        // its own entry).
        if (!tasks) return;
        for (unsigned char j = 0; j < 2; j++) {
            const size_t s = j ? s1 : s0;
            for (size_t b = 0; b < M; b++) {
                if (!(s == s1 && b == s0)) tasks->push_back({0, j, b});
                if (!full) continue;
                tasks->push_back({1, j, b});
                if (b != s0 && b != s1) tasks->push_back({2, j, b});
            }
        }
    }

    void Primeanneal::run_overlay_task(SlotOverlay &ov, const OverlayTask &t,
                                       const thal_args &ta_any, const thal_args &ta_3p) {
        const size_t s0 = 2 * ov.p;
        const size_t s = s0 + t.j;
        auto seq_of = [&](size_t x) -> unsigned char* {
            if (x == s0)     return (unsigned char*)&ov.seq[0];
            if (x == s0 + 1) return (unsigned char*)&ov.rc[0];
            return (unsigned char*)((x % 2 == 0) ? primer_pool[x/2].seq : primer_pool[x/2].rc);
        };
        thal_results o;
        dh_ds_cache_entry *out;
        if (t.kind == 0) {          // total, canonical order (lo, hi) as update_primer
            const size_t lo = std::min(s, t.b), hi = std::max(s, t.b);
            thal(seq_of(lo), seq_of(hi), &ta_any, THL_FAST, &o);
            out = &ov.tot[t.j][t.b];
        } else if (t.kind == 1) {   // 3'(s, b)
            thal(seq_of(s), seq_of(t.b), &ta_3p, THL_FAST, &o);
            out = &ov.row3[t.j][t.b];
        } else {                    // 3'(b, s)
            thal(seq_of(t.b), seq_of(s), &ta_3p, THL_FAST, &o);
            out = &ov.col3[t.j][t.b];
        }
        out->dh = (ThalReal)o.dh;
        out->ds = (ThalReal)o.ds;
    }

    void Primeanneal::run_overlay_unit(SlotOverlay &ov, unsigned char j, size_t b,
                                       const thal_args &ta_any, const thal_args &ta_3p) {
        // Must match the task list in prepare_overlay.
        const size_t s0 = 2 * ov.p, s1 = s0 + 1, s = j ? s1 : s0;
        if (!(s == s1 && b == s0)) run_overlay_task(ov, {0, j, b}, ta_any, ta_3p);
        if (!ov.full) return;
        run_overlay_task(ov, {1, j, b}, ta_any, ta_3p);
        if (b != s0 && b != s1) run_overlay_task(ov, {2, j, b}, ta_any, ta_3p);
    }

    void Primeanneal::overlay_hairpins(SlotOverlay &ov) {
        if (!(ov.full && hairpin_cache.size() == 2 * primer_pool.size())) return;
        const thal_args ta = cache_thal_args();
        for (int j = 0; j < 2; j++) {
            thal_results oh = calc_hairpin(j ? &ov.rc[0] : &ov.seq[0], ta);
            ov.hp[j].dh = (ThalReal)oh.dh;
            ov.hp[j].ds = (ThalReal)oh.ds;
        }
    }

    void Primeanneal::install_overlay(const SlotOverlay &ov) {
        const size_t p = ov.p, M = 2 * primer_pool.size();
        const size_t s0 = 2 * p, s1 = 2 * p + 1;
        delete[] primer_pool[p].seq;
        delete[] primer_pool[p].rc;
        primer_pool[p].seq = new char[ov.seq.size() + 1];
        primer_pool[p].rc  = new char[ov.seq.size() + 1];
        strcpy(primer_pool[p].seq, ov.seq.c_str());
        reverse_comp(primer_pool[p].seq, primer_pool[p].rc);
        for (int j = 0; j < 2; j++) {
            const size_t s = j ? s1 : s0;
            for (size_t b = 0; b < M; b++) {
                if (!(s == s1 && b == s0)) {
                    const size_t lo = std::min(s, b), hi = std::max(s, b);
                    dimer_cache[lo * (2*M - lo - 1) / 2 + hi] = ov.tot[j][b];
                }
                if (!ov.full) continue;
                dimer_3p_cache[s * M + b] = ov.row3[j][b];
                if (b != s0 && b != s1) dimer_3p_cache[b * M + s] = ov.col3[j][b];
            }
        }
        if (ov.full && hairpin_cache.size() == M) {
            hairpin_cache[s0] = ov.hp[0];
            hairpin_cache[s1] = ov.hp[1];
        }
    }

    const dh_ds_cache_entry &Primeanneal::total_at(size_t a, size_t b) const {
        const size_t M = 2 * primer_pool.size();
        size_t lo = std::min(a, b), hi = std::max(a, b);
        if (const SlotOverlay *ov = tl_overlay) {
            const size_t s0 = 2 * ov->p;
            if (lo == s0 || lo == s0 + 1) return ov->tot[lo - s0][hi];
            if (hi == s0 || hi == s0 + 1) return ov->tot[hi - s0][lo];
        }
        return dimer_cache[lo * (2*M - lo - 1) / 2 + hi];
    }

    const dh_ds_cache_entry &Primeanneal::p3_at(size_t a, size_t b) const {
        const size_t M = 2 * primer_pool.size();
        if (const SlotOverlay *ov = tl_overlay) {
            if (ov->full) {
                const size_t s0 = 2 * ov->p;
                if (a == s0 || a == s0 + 1) return ov->row3[a - s0][b];
                if (b == s0 || b == s0 + 1) return ov->col3[b - s0][a];
            }
        }
        return dimer_3p_cache[a * M + b];
    }

    const dh_ds_cache_entry &Primeanneal::hairpin_at(size_t s) const {
        if (const SlotOverlay *ov = tl_overlay) {
            const size_t s0 = 2 * ov->p;
            if (ov->full && (s == s0 || s == s0 + 1)) return ov->hp[s - s0];
        }
        return hairpin_cache[s];
    }

    const char *Primeanneal::slot_seq(size_t s) const {
        if (const SlotOverlay *ov = tl_overlay) {
            const size_t s0 = 2 * ov->p;
            if (s == s0) return ov->seq.c_str();
            if (s == s0 + 1) return ov->rc.c_str();
        }
        return (s % 2 == 0) ? primer_pool[s/2].seq : primer_pool[s/2].rc;
    }

    void Primeanneal::read_addresses(const char *filename, bool with_temp_c = false){
        // Free any previously-allocated address strings before clearing
        // the vector — otherwise repeated calls leak.
        for(auto &a : addresses){
            delete[] a.f;
            delete[] a.r;
            delete[] a.f_rc;
            delete[] a.r_rc;
        }
        addresses.clear();
        FILE *infile = fopen(filename, "r");
        address a;
        char tmp_f[100];
        char tmp_r[100];
        while(true){
            if(with_temp_c){
                if(fscanf(infile, "%[ACGT],%[ACGT],%lf,%*[^\n]\n", tmp_f, tmp_r, &(a.temp_c)) == EOF)
                    break;
            } else {
                if(fscanf(infile, "%[ACGT],%[ACGT]%*[^\n]\n", tmp_f, tmp_r) == EOF)
                    break;
            }
            a.f    = new char[strlen(tmp_f)+1];
            a.r    = new char[strlen(tmp_r)+1];
            a.f_rc = new char[strlen(tmp_f)+1];
            a.r_rc = new char[strlen(tmp_r)+1];
            strcpy(a.f, tmp_f);
            strcpy(a.r, tmp_r);
            reverse_comp(a.f, a.f_rc);
            reverse_comp(a.r, a.r_rc);
            addresses.push_back(a);
        }
    }

    void Primeanneal::update_strand_concs(EQ &eq, int i, int addr, const std::vector<double> &temp_c_profile, int cycle, int end5, int end3){
        int end5_rc = 0;
        switch (end5){
            case 0: end5_rc = 0; break; //addr_end
            case 1: end5_rc = 2; break; //1 = primer f, 2 = primer frc
            case 2: end5_rc = 1; break;
            case 3: end5_rc = 4; break; //3 = primer r, 4 = primer rrc
            case 4: end5_rc = 3; break;
            default: break;
        }

        int bind_addr = i;
        if (end3 != 0) bind_addr = addr;

        // Extension only happens when the primer's 3' end is
        // anchored — use the 3'-end-mode (productive) K only. The
        // remaining total - 3p interaction stays as bound nonspec and
        // is accounted for via the K_nonamp path in
        // calc_strand_bindings.
        //
        // The binding site is the sequence actually at the strand's 3'
        // end. An unconverted end (end3 == addr_end) is the strand's
        // native site: F^rc for an R-strand, R^rc for an F-strand. A
        // converted end carries the complement of whichever primer made
        // the template's 5' end, so it is F^rc (primerfrc) or R^rc
        // (primerrrc) independent of strand orientation — e.g. an R-strand
        // copied from an R-primed template ends in R^rc and must be bound
        // with the R^rc-site constants, not the F^rc ones.
        const address_k_conc &kb = eq.address_k_conc_vec[bind_addr];
        const bool r_site_is_rrc = (end3 == primerrrc);  // default: frc
        const bool f_site_is_frc = (end3 == primerfrc);  // default: rrc

        //R strand bindings
        eq.c0[X] = eq.address_k_conc_vec[i].rstrand[end5][end3];
        eq.k[K_FX] = r_site_is_rrc ? kb.dhds_K_primer_f_addr_rrc_3p : kb.dhds_K_primer_f_addr_frc_3p;
        eq.k[K_RX] = r_site_is_rrc ? kb.dhds_K_primer_r_addr_rrc_3p : kb.dhds_K_primer_r_addr_frc_3p;
        eq.calc_cx();
        eq.calc_bound_concs();
        // Only the successfully extended fraction consumes primer and becomes
        // product. The remainder dissociates during denaturation and returns
        // to the primer pool for the next cycle.
        Real extended_fx = eq.c[FX] *
            (r_site_is_rrc ? kb.p_extend_primer_f_addr_rrc : kb.p_extend_primer_f_addr_frc);
        Real extended_rx = eq.c[RX] *
            (r_site_is_rrc ? kb.p_extend_primer_r_addr_rrc : kb.p_extend_primer_r_addr_frc);
        eq.c0[F] -= extended_fx;
        eq.c0[R] -= extended_rx;
        eq.address_k_conc_vec[i].fstrand_change[primerf][end5_rc] += extended_fx;
        eq.address_k_conc_vec[i].fstrand_change[primerr][end5_rc] += extended_rx;

        //F Strand Bindings
        eq.c0[X] = eq.address_k_conc_vec[i].fstrand[end5][end3];
        eq.k[K_FX] = f_site_is_frc ? kb.dhds_K_primer_f_addr_frc_3p : kb.dhds_K_primer_f_addr_rrc_3p;
        eq.k[K_RX] = f_site_is_frc ? kb.dhds_K_primer_r_addr_frc_3p : kb.dhds_K_primer_r_addr_rrc_3p;
        eq.calc_cx();
        eq.calc_bound_concs();
        extended_fx = eq.c[FX] *
            (f_site_is_frc ? kb.p_extend_primer_f_addr_frc : kb.p_extend_primer_f_addr_rrc);
        extended_rx = eq.c[RX] *
            (f_site_is_frc ? kb.p_extend_primer_r_addr_frc : kb.p_extend_primer_r_addr_rrc);
        eq.c0[F] -= extended_fx;
        eq.c0[R] -= extended_rx;
        eq.address_k_conc_vec[i].rstrand_change[primerf][end5_rc] += extended_fx;
        eq.address_k_conc_vec[i].rstrand_change[primerr][end5_rc] += extended_rx;
    }

    // Called 25 times per address per cycle from sim_pcr's inner loop.
    // The three Real& parameters are accumulators owned by the caller:
    //   nonspec_total   — sum of nonspecific strand concentrations across
    //                     all (end5, end3) pairs and addresses
    //   sum_f_weighted  — sum(strand_conc * F-primer-binding K), used by
    //                     the caller to derive the average k_FX
    //   sum_r_weighted  — same but for the R primer / k_RX
    void Primeanneal::calc_strand_bindings(EQ &eq, const std::vector<double> &temp_c_profile, int i, int cycle, int addr, int end5, int end3,
                                            Real &nonspec_total, Real &sum_f_weighted, Real &sum_r_weighted){
        (void)temp_c_profile; (void)cycle;  // K values now come from the cache
        int bind_addr5 = (end5 == 0) ? i : addr;
        int bind_addr3 = (end3 == 0) ? i : addr;

        int binding_end5 = 0;
        switch(end5){
            case 0: binding_end5 = 2; break; //binding to R of target addr
            case 1: binding_end5 = 0; break; //binding to primer F
            case 2: binding_end5 = 1; break; //binding to primer FRC
            case 3: binding_end5 = 2; break; //binding to primer R
            case 4: binding_end5 = 3; break; //binding to primer RRC
            default: break;
        }
        int binding_end3 = 0;
        switch(end3){
            case 0: binding_end3 = 1; break;
            case 1: binding_end3 = 0; break;
            case 2: binding_end3 = 1; break;
            case 3: binding_end3 = 2; break;
            case 4: binding_end3 = 3; break;
            default: break;
        }

        // K caches: K_total for 5'-end bindings (always non-amplifying),
        // K_nonamp = K_total − K_3p for 3'-end bindings (the residual
        // non-productive portion; the productive K_3p portion drives
        // extension separately via update_strand_concs).
        //
        // Every term is a strand OF ADDRESS i. Which address's constants
        // apply depends on the end: a native end (label 0) carries address
        // i's own sequence, while a primer-derived end carries the active
        // (target) primer's sequence and so binds with the target's
        // constants — hence K from bind_addr5 / bind_addr3, concentration
        // from i. (Reading the concentration from bind_addr instead would
        // count the target's strands once per address in the reaction.)
        const auto &K5        = eq.address_k_conc_vec[bind_addr5].tmp_dhds_K;
        const auto &K3_nonamp = eq.address_k_conc_vec[bind_addr3].tmp_dhds_K_nonamp;

        // Reverse strand bindings
        // 5' R -> R Strand -> FRC 3'
        nonspec_total += eq.address_k_conc_vec[i].rstrand[end5][end3];
        sum_f_weighted += eq.address_k_conc_vec[i].rstrand[end5][end3] * K5[0][binding_end5];
        sum_r_weighted += eq.address_k_conc_vec[i].rstrand[end5][end3] * K5[1][binding_end5];

        // 3' Binding (non-amp portion only — amp drives extension)
        nonspec_total += eq.address_k_conc_vec[i].rstrand[end5][end3];
        sum_f_weighted += eq.address_k_conc_vec[i].rstrand[end5][end3] * K3_nonamp[0][binding_end3];
        sum_r_weighted += eq.address_k_conc_vec[i].rstrand[end5][end3] * K3_nonamp[1][binding_end3];


        if (end5 == 0) binding_end5 = 0; //Address F
        if (end3 == 0) binding_end3 = 3; //Address RRC
        // 5' F -> F Strand -> RRC 3'
        nonspec_total += eq.address_k_conc_vec[i].fstrand[end5][end3];
        sum_f_weighted += eq.address_k_conc_vec[i].fstrand[end5][end3] * K5[0][binding_end5];
        sum_r_weighted += eq.address_k_conc_vec[i].fstrand[end5][end3] * K5[1][binding_end5];

        // 3' Binding (non-amp portion only — amp drives extension)
        nonspec_total += eq.address_k_conc_vec[i].fstrand[end5][end3];
        sum_f_weighted += eq.address_k_conc_vec[i].fstrand[end5][end3] * K3_nonamp[0][binding_end3];
        sum_r_weighted += eq.address_k_conc_vec[i].fstrand[end5][end3] * K3_nonamp[1][binding_end3];
    }

    // Populate one address_k_conc entry: dH/dS for every (active-primer x
    // address-i region) interaction of run `addr`, plus the conditional
    // extension probabilities. `ovr` is the per-address P_extend override
    // (empty = none) indexed like pairings_in. Pure function of the shared
    // read-only caches, so it is safe to call concurrently.
    void Primeanneal::fill_address_k(address_k_conc &kc, const std::vector<pairing> &pairings_in, size_t addr, size_t i, const std::vector<double> &ovr){
        // Read pre-computed dh/ds values from the two caches. The
        // caches are keyed by primer (not pairing), so we map
        // (pair_idx, address_kind ∈ {0=f, 1=f_rc, 2=r, 3=r_rc}) to
        // (primer_idx, primer_kind ∈ {0=seq, 1=rc}) using the
        // current pairings. The (ka & 1) ^ rc_flag XOR handles the
        // case where a slot already holds the RC of its canonical
        // primer (pa.f_rc / pa.r_rc = true).
        //
        // dimer_cache is symmetric/triangular → swap to a <= b
        // before indexing.
        // dimer_3p_cache is asymmetric (thal_end1 anchors seq1's
        // 3' end). The simulator's convention is "primer in seq1
        // / a_pair=addr, strand in seq2 / b_pair=i", so we never
        // swap here.
        auto resolve = [&pairings_in](size_t pair_idx, int k, int *pi_out, int *kind_out) {
            const auto &pp = pairings_in[pair_idx];
            bool is_r = (k & 2) != 0;
            *pi_out   = is_r ? pp.r_idx : pp.f_idx;
            *kind_out = (k & 1) ^ (int)(is_r ? pp.r_rc : pp.f_rc);
        };
        auto cached = [this, &resolve](size_t a_pair, int ka, size_t b_pair, int kb) -> const dh_ds_cache_entry& {
            int pi_a, pi_b, ka_kind, kb_kind;
            resolve(a_pair, ka, &pi_a, &ka_kind);
            resolve(b_pair, kb, &pi_b, &kb_kind);
            size_t a = (size_t)pi_a * 2 + ka_kind;
            size_t b = (size_t)pi_b * 2 + kb_kind;
            return this->total_at(a, b);   // honors a candidate overlay
        };
        auto cached_3p = [this, &resolve](size_t a_pair, int ka, size_t b_pair, int kb) -> const dh_ds_cache_entry& {
            int pi_a, pi_b, ka_kind, kb_kind;
            resolve(a_pair, ka, &pi_a, &ka_kind);
            resolve(b_pair, kb, &pi_b, &kb_kind);
            size_t a = (size_t)pi_a * 2 + ka_kind;
            size_t b = (size_t)pi_b * 2 + kb_kind;
            return this->p3_at(a, b);
        };
        auto resolved_seq = [this, &resolve](size_t pair_idx, int k) -> const char* {
            int primer_idx, kind;
            resolve(pair_idx, k, &primer_idx, &kind);
            return this->slot_seq(2 * (size_t)primer_idx + kind);
        };

        // Populate both total (any) and 3'-end-anchored (end1)
        // dh/ds values for every (primer_kind, addr_region) pair
        // touched by this address.
        // ii indexes the primer (0 = F, 1 = R); the address slot code
        // for primer R is 2 (slot 1 is F^rc, not a primer).
        for (int ii = 0; ii < 2; ii++){
            const int slot = (ii == 0) ? 0 : 2;
            for (int jj = 0; jj < 4; jj++){
                const auto &p   = cached   (addr, slot, i, jj);
                const auto &p3p = cached_3p(addr, slot, i, jj);
                kc.tmp_dhds   [ii][jj][dh] = p.dh;
                kc.tmp_dhds   [ii][jj][ds] = p.ds;
                kc.tmp_dhds_3p[ii][jj][dh] = p3p.dh;
                kc.tmp_dhds_3p[ii][jj][ds] = p3p.ds;
            }
        }

        // Map: addresses[].get_seq() returns f at 0, f_rc at 1, r at 2, r_rc at 3.
        { const auto &p = cached(addr, 0, i, 0); kc.dhds_primer_f_addr_f[dh]   = p.dh; kc.dhds_primer_f_addr_f[ds]   = p.ds; }
        { const auto &p = cached(addr, 0, i, 1); kc.dhds_primer_f_addr_frc[dh] = p.dh; kc.dhds_primer_f_addr_frc[ds] = p.ds; }
        { const auto &p = cached(addr, 0, i, 2); kc.dhds_primer_f_addr_r[dh]   = p.dh; kc.dhds_primer_f_addr_r[ds]   = p.ds; }
        { const auto &p = cached(addr, 0, i, 3); kc.dhds_primer_f_addr_rrc[dh] = p.dh; kc.dhds_primer_f_addr_rrc[ds] = p.ds; }
        { const auto &p = cached(addr, 2, i, 0); kc.dhds_primer_r_addr_f[dh]   = p.dh; kc.dhds_primer_r_addr_f[ds]   = p.ds; }
        { const auto &p = cached(addr, 2, i, 1); kc.dhds_primer_r_addr_frc[dh] = p.dh; kc.dhds_primer_r_addr_frc[ds] = p.ds; }
        { const auto &p = cached(addr, 2, i, 2); kc.dhds_primer_r_addr_r[dh]   = p.dh; kc.dhds_primer_r_addr_r[ds]   = p.ds; }
        { const auto &p = cached(addr, 2, i, 3); kc.dhds_primer_r_addr_rrc[dh] = p.dh; kc.dhds_primer_r_addr_rrc[ds] = p.ds; }

        // 3p variants of the four productive (frc, rrc) specific
        // bindings — only the 3'-end-anchored portion drives
        // extension in update_strand_concs.
        { const auto &p = cached_3p(addr, 0, i, 1); kc.dhds_primer_f_addr_frc_3p[dh] = p.dh; kc.dhds_primer_f_addr_frc_3p[ds] = p.ds; }
        { const auto &p = cached_3p(addr, 0, i, 3); kc.dhds_primer_f_addr_rrc_3p[dh] = p.dh; kc.dhds_primer_f_addr_rrc_3p[ds] = p.ds; }
        { const auto &p = cached_3p(addr, 2, i, 1); kc.dhds_primer_r_addr_frc_3p[dh] = p.dh; kc.dhds_primer_r_addr_frc_3p[ds] = p.ds; }
        { const auto &p = cached_3p(addr, 2, i, 3); kc.dhds_primer_r_addr_rrc_3p[dh] = p.dh; kc.dhds_primer_r_addr_rrc_3p[ds] = p.ds; }

        // Address sequences are primer identities. Comparing them in the
        // same orientation gives the terminal mismatch run that the
        // complementary template presents to each active primer.
        const char *active_f = resolved_seq(addr, 0);
        const char *active_r = resolved_seq(addr, 2);
        const char *target_f = resolved_seq(i, 0);
        const char *target_r = resolved_seq(i, 2);
        kc.p_extend_primer_f_addr_frc =
            (Real)configured_extension_probability(active_f, target_f);
        kc.p_extend_primer_r_addr_frc =
            (Real)configured_extension_probability(active_r, target_f);
        kc.p_extend_primer_f_addr_rrc =
            (Real)configured_extension_probability(active_f, target_r);
        kc.p_extend_primer_r_addr_rrc =
            (Real)configured_extension_probability(active_r, target_r);

        // A direct address-level calibration override takes precedence
        // over the sequence-derived Rejali values. All four productive
        // primer/end combinations receive the same conditional
        // probability for this target address.
        if (!ovr.empty()) {
            const Real probability =
                (Real)ovr.at(i);
            kc.p_extend_primer_f_addr_frc =
                probability;
            kc.p_extend_primer_r_addr_frc =
                probability;
            kc.p_extend_primer_f_addr_rrc =
                probability;
            kc.p_extend_primer_r_addr_rrc =
                probability;
        }
    }

    // Per-cycle K caches for one address entry at anneal temperature tc:
    // total, 3'-anchored (with dh_3p_offset) and non-amplifying K for every
    // (primer, region), plus the four productive-site K values used by
    // update_strand_concs.
    void Primeanneal::compute_cycle_K(address_k_conc &kc, double tc){
        auto safe_K = [this](ThalReal v[2], double tc_) -> Real {
            if (!std::isfinite((double)v[0]) || !std::isfinite((double)v[1])) return 0.0;
            return (Real)this->dhds_to_eq_const(v, tc_);
        };
        // 3'-binding K with the constant enthalpy offset that models the
        // extra stability the polymerase provides at the primer-template
        // 3' junction. Added to dH only (entropy unchanged). The
        // non-amplifying remainder (tmp_dhds_K_nonamp) below is formed
        // from the RAW 3' dh/ds, so this offset stabilizes ONLY the
        // productive/extending complex, not the non-amp portion.
        auto safe_K_3p = [this](ThalReal v[2], double tc_) -> Real {
            if (!std::isfinite((double)v[0]) || !std::isfinite((double)v[1])) return 0.0;
            ThalReal vv[2] = { (ThalReal)(v[0] + this->dh_3p_offset), v[1] };
            return (Real)this->dhds_to_eq_const(vv, tc_);
        };
        for (int p = 0; p < 2; p++) {
            for (int e = 0; e < 4; e++) {
                kc.tmp_dhds_K   [p][e] = safe_K(kc.tmp_dhds   [p][e], tc);
                kc.tmp_dhds_K_3p[p][e] = safe_K_3p(kc.tmp_dhds_3p[p][e], tc);
                bool finite_total = std::isfinite((double)kc.tmp_dhds[p][e][dh])
                                 && std::isfinite((double)kc.tmp_dhds[p][e][ds]);
                bool finite_3p    = std::isfinite((double)kc.tmp_dhds_3p[p][e][dh])
                                 && std::isfinite((double)kc.tmp_dhds_3p[p][e][ds]);
                if (!finite_total) {
                    kc.tmp_dhds_K_nonamp[p][e] = 0.0;       // no binding at all
                } else if (!finite_3p) {
                    kc.tmp_dhds_K_nonamp[p][e] = kc.tmp_dhds_K[p][e];  // total binding all non-amp
                } else if (kc.tmp_dhds[p][e][dh] == kc.tmp_dhds_3p[p][e][dh] &&
                           kc.tmp_dhds[p][e][ds] == kc.tmp_dhds_3p[p][e][ds]) {
                    kc.tmp_dhds_K_nonamp[p][e] = 0.0;       // total IS the 3p alignment
                } else {
                    ThalReal nonamp[2] = {
                        (ThalReal)(kc.tmp_dhds[p][e][dh] - kc.tmp_dhds_3p[p][e][dh]),
                        (ThalReal)(kc.tmp_dhds[p][e][ds] - kc.tmp_dhds_3p[p][e][ds]),
                    };
                    kc.tmp_dhds_K_nonamp[p][e] = dhds_to_eq_const(nonamp, tc);
                }
            }
        }
        kc.dhds_K_primer_f_addr_frc_3p = safe_K_3p(kc.dhds_primer_f_addr_frc_3p, tc);
        kc.dhds_K_primer_r_addr_frc_3p = safe_K_3p(kc.dhds_primer_r_addr_frc_3p, tc);
        kc.dhds_K_primer_f_addr_rrc_3p = safe_K_3p(kc.dhds_primer_f_addr_rrc_3p, tc);
        kc.dhds_K_primer_r_addr_rrc_3p = safe_K_3p(kc.dhds_primer_r_addr_rrc_3p, tc);
    }

    double Primeanneal::sim_pcr(const std::vector<pairing> &pairings_in, const char *out_filename, unsigned int addr, unsigned int pcr_cycles, const std::vector<double> &temp_c_profile, const std::vector<double> &address_conc, double primer_f_conc, double primer_r_conc, double mv_conc, double dv_conc, double dntp_conc, bool log_cycles, std::vector<double> *final_concs, const std::vector<double> *p_override, std::vector<double> *free_primer_trace){
        EQ eq;
        thal_args ta;
        thal_results o;
        set_thal_default_args(&ta);
        ta.mv = mv_conc;
        ta.dv = dv_conc;
        ta.dntp = dntp_conc;
        ta.temp = 273.15 + 55;
        const size_t N = pairings_in.size();
        const std::vector<double> &ovr =
            p_override ? *p_override : address_p_extend_override;
        if (!ovr.empty() && ovr.size() != N) {
            throw std::invalid_argument(
                "address extension probability count must equal number of addresses");
        }
        eq.address_k_conc_vec.resize(N);
        eq.last_nonspec_frc_total = 0.0;
        eq.last_nonspec_rrc_total = 0.0;

        for(unsigned int i = 0; i < N; i++){
            eq.address_k_conc_vec[i].fstrand[0][0] = (Real)address_conc[i];
            eq.address_k_conc_vec[i].rstrand[0][0] = (Real)address_conc[i];
            for(int ii = 0; ii < 5; ii++){
                for(int jj = 0; jj < 5; jj++){
                    if (!jj && !ii)
                        continue;
                    eq.address_k_conc_vec[i].fstrand[ii][jj] = 0.0;
                    eq.address_k_conc_vec[i].rstrand[ii][jj] = 0.0;
                }
            }

            fill_address_k(eq.address_k_conc_vec[i], pairings_in, addr, i, ovr);
        }

        // Hairpin energy is intramolecular and depends on the actual
        // sequence used — seq vs rc fold differently. Pick the right
        // one based on the pair's *_rc flags.
        // Reuse the hairpin cache when it was built under these cations
        // (identical thal call); otherwise compute directly.
        const bool hp_cached = hairpin_cache.size() == 2 * primer_pool.size()
            && cache_mv == mv_conc && cache_dv == dv_conc && cache_dntp == dntp_conc
            && cache_temp_c == 55.0;
        auto hairpin = [&](size_t idx, bool rc, ThalReal out[2]) {
            if (hp_cached) {
                const auto &e = hairpin_at(2 * idx + (rc ? 1 : 0));
                out[dh] = e.dh; out[ds] = e.ds;
            } else {
                char *sq = const_cast<char*>(slot_seq(2 * idx + (rc ? 1 : 0)));
                thal_results oh = calc_hairpin(sq, ta);
                out[dh] = oh.dh; out[ds] = oh.ds;
            }
        };
        ThalReal dhds_f_hairpin[2];
        hairpin(pairings_in[addr].f_idx, pairings_in[addr].f_rc, dhds_f_hairpin);
        ThalReal dhds_r_hairpin[2];
        hairpin(pairings_in[addr].r_idx, pairings_in[addr].r_rc, dhds_r_hairpin);
        (void)o;

        eq.c0[F] = primer_f_conc;
        eq.c0[R] = primer_r_conc;

        if(log_cycles){
            // Each cycle row written by sim_pcr has 12 comma-separated columns.
            // Cycle 0 fills columns 3, 4, 10, 12 with literal zeros (no growth
            // measurement is meaningful before any cycle has run); subsequent
            // cycles fill them with computed ratios. Layout:
            //
            //   1  cycle              (00..N, %02u)
            //   2  temp_c             (the cycle's temperature in C)
            //   3  f_growth_ratio     (target_F_total / target_F_last - 1)
            //   4  r_growth_ratio     (target_R_total / target_R_last - 1)
            //   5  c0[F]              (free F primer remaining)
            //   6  c0[R]              (free R primer remaining)
            //   7  total_f_conc       (target's F-strand total)
            //   8  total_r_conc       (target's R-strand total)
            //   9  total_nonspec_f    (sum of F-strand totals across non-target addrs)
            //  10  nonspec_f_growth   (total_nonspec_f / last_nonspec_f - 1)
            //  11  total_nonspec_r    (sum of R-strand totals across non-target addrs)
            //  12  nonspec_r_growth   (total_nonspec_r / last_nonspec_r - 1)
            FILE *outfile = fopen(out_filename, "a");
            fprintf(outfile, "%02u,%lf,0.000000000,0.000000000,%.9Le,%.9Le,%.9Le,%.9Le", 0, temp_c_profile[0], (long double)eq.c0[F], (long double)eq.c0[R], (long double)eq.address_k_conc_vec[addr].fstrand[addr_end][addr_end], (long double)eq.address_k_conc_vec[addr].rstrand[addr_end][addr_end]);
            // Cycle-0 dump: sum the initial fstrand/rstrand totals across
            // all non-target addresses for the nonspec columns.
            Real init_sum_fstrand = 0.0;
            Real init_sum_rstrand = 0.0;
            for(unsigned int i = 0; i < N; i++){
                if (i == addr)
                    continue;
                init_sum_fstrand += eq.address_k_conc_vec[i].fstrand[addr_end][addr_end];
                init_sum_rstrand += eq.address_k_conc_vec[i].rstrand[addr_end][addr_end];
            }
            fprintf(outfile, ",%.9Le,0.000000000,%.9Le,0.000000000\n", (long double)init_sum_fstrand, (long double)init_sum_rstrand);
            fclose(outfile);
        }
        for(unsigned int cycle = 1; cycle <= pcr_cycles; cycle++){
            // Primer dimer / hairpin constants. thal reports "no structure"
            // as non-finite dH/dS; treat that as K = 0 (inf - inf would
            // otherwise give NaN).
            auto finite_K = [this](ThalReal v[2], double tc_) -> Real {
                if (!std::isfinite((double)v[0]) || !std::isfinite((double)v[1])) return 0.0;
                return (Real)this->dhds_to_eq_const(v, tc_);
            };
            eq.k[K_FF] = finite_K(eq.address_k_conc_vec[addr].dhds_primer_f_addr_f, temp_c_profile[cycle-1]);
            eq.k[K_FR] = finite_K(eq.address_k_conc_vec[addr].dhds_primer_f_addr_r, temp_c_profile[cycle-1]);
            eq.k[K_RR] = finite_K(eq.address_k_conc_vec[addr].dhds_primer_r_addr_r, temp_c_profile[cycle-1]);
            eq.k[K_FH] = finite_K(dhds_f_hairpin, temp_c_profile[cycle-1]);
            eq.k[K_RH] = finite_K(dhds_r_hairpin, temp_c_profile[cycle-1]);

            // Populate per-address K caches for this cycle. Each value
            // would otherwise be recomputed 25 times by calc_strand_bindings
            // and update_strand_concs.
            //
            // Three K flavors per (primer, addr_region):
            //   tmp_dhds_K        — total (any-mode) interaction
            //   tmp_dhds_K_3p     — 3'-end-anchored / amplifying
            //   tmp_dhds_K_nonamp — total minus 3p in (dh, ds) space.
            //                       When total == 3p (the most stable
            //                       alignment IS the 3'-end-anchored
            //                       one), set K_nonamp = 0 — don't
            //                       model a phantom 0-ΔG (K = 1)
            //                       binding for the residue.
            // Helper: K from (dh, ds) — but force 0 if inputs are not
            // finite (thal can return ±∞ or NaN as sentinels for "no
            // alignment found", and inf-inf = NaN in the subtraction
            // below would otherwise poison every downstream formula).
            const double tc = temp_c_profile[cycle-1];
            for(unsigned int i = 0; i < N; i++)
                compute_cycle_K(eq.address_k_conc_vec[i], tc);

            // Per-cycle accumulators populated by calc_strand_bindings:
            //   nonspec_total   — total nonspecific strand concentration
            //   sum_f_weighted  — sum(strand_conc * F-primer K), used to
            //                     derive the average k_FX
            //   sum_r_weighted  — same for R primer / k_RX
            Real nonspec_total  = 0.0;
            Real sum_f_weighted = 0.0;
            Real sum_r_weighted = 0.0;

            for(unsigned int i = 0; i < N; i++){
                for(int end5 = 0; end5 < 5; end5++){
                    for (int end3 = 0; end3 < 5; end3++){
                        calc_strand_bindings(eq, temp_c_profile, i, cycle, addr, end5, end3,
                                              nonspec_total, sum_f_weighted, sum_r_weighted);
                    }
                }
            }
            //Set k[K_FX] and k[K_RX] to average eq constant
            eq.k[K_FX] = sum_f_weighted / nonspec_total;
            eq.k[K_RX] = sum_r_weighted / nonspec_total;

            eq.c0[X] = nonspec_total;

            eq.solve_eq();
            if (free_primer_trace) {
                free_primer_trace->push_back((double)eq.c[F]);
                free_primer_trace->push_back((double)eq.c[R]);
            }

            //Solve individual nonspecific concentrations and update c0 for next cycle
            for(unsigned int i = 0; i < N; i++){
                eq.address_k_conc_vec[i].last_f_conc = 0.0;
                eq.address_k_conc_vec[i].last_r_conc = 0.0;

                for(int ii = 0; ii < 5; ii++){
                    for(int jj = 0; jj < 5; jj++){
                        eq.address_k_conc_vec[i].last_f_conc += eq.address_k_conc_vec[i].fstrand[ii][jj];
                        eq.address_k_conc_vec[i].last_r_conc += eq.address_k_conc_vec[i].rstrand[ii][jj];

                        eq.address_k_conc_vec[i].fstrand_change[ii][jj] = 0.0;
                        eq.address_k_conc_vec[i].rstrand_change[ii][jj] = 0.0;
                    }
                }

                for (int end5 = 0; end5 < 5; end5++){
                    for (int end3 = 0 ; end3 < 5; end3++){
                        update_strand_concs(eq, i, addr, temp_c_profile, cycle, end5, end3);
                    }
                }

                //Add changes and sum all f and r strands
                eq.address_k_conc_vec[i].total_f_conc = 0.0;
                eq.address_k_conc_vec[i].total_r_conc = 0.0;
                for(int ii = 0; ii < 5; ii++){
                    for(int jj = 0; jj < 5; jj++){
                        eq.address_k_conc_vec[i].fstrand[ii][jj] += eq.address_k_conc_vec[i].fstrand_change[ii][jj];
                        eq.address_k_conc_vec[i].rstrand[ii][jj] += eq.address_k_conc_vec[i].rstrand_change[ii][jj];
                        eq.address_k_conc_vec[i].total_f_conc += eq.address_k_conc_vec[i].fstrand[ii][jj];
                        eq.address_k_conc_vec[i].total_r_conc += eq.address_k_conc_vec[i].rstrand[ii][jj];
                    }
                }
            }

            // Per-cycle target growth ratios for the active address's F
            // and R strands (printed in the cycle's first output row).
            Real f_growth_ratio = eq.address_k_conc_vec[addr].total_f_conc / eq.address_k_conc_vec[addr].last_f_conc - 1.0;
            Real r_growth_ratio = eq.address_k_conc_vec[addr].total_r_conc / eq.address_k_conc_vec[addr].last_r_conc - 1.0;

            eq.spec_total = eq.address_k_conc_vec[addr].total_f_conc + eq.address_k_conc_vec[addr].total_r_conc;

            if(log_cycles){
                // Columns 1..8 of the cycle row. See the cycle-0 fprintf
                // above for the full 12-column layout.
                FILE *outfile = fopen(out_filename, "a");
                fprintf(outfile, "%02u,%lf,%.9Lf,%.9Lf,%.9Le,%.9Le,%.9Le,%.9Le", cycle, temp_c_profile[cycle-1], (long double)f_growth_ratio, (long double)r_growth_ratio, (long double)eq.c0[F], (long double)eq.c0[R], (long double)eq.address_k_conc_vec[addr].total_f_conc, (long double)eq.address_k_conc_vec[addr].total_r_conc);
                fclose(outfile);
            }

            // Nonspec totals across all non-target addresses, for the
            // continuation row of the cycle's output.
            Real total_nonspec_f = 0.0;
            Real last_nonspec_f  = 0.0;
            Real total_nonspec_r = 0.0;
            Real last_nonspec_r  = 0.0;
            eq.nonspec_total = 0.0;
            for(unsigned int i = 0; i < N; i++){
                if (i == addr)
                    continue;
                total_nonspec_f += eq.address_k_conc_vec[i].total_f_conc;
                last_nonspec_f  += eq.address_k_conc_vec[i].last_f_conc;
                total_nonspec_r += eq.address_k_conc_vec[i].total_r_conc;
                last_nonspec_r  += eq.address_k_conc_vec[i].last_r_conc;
                eq.nonspec_total += eq.address_k_conc_vec[i].total_f_conc;
                eq.nonspec_total += eq.address_k_conc_vec[i].total_r_conc;
            }
            Real nonspec_f_growth = total_nonspec_f / last_nonspec_f - 1.0;
            Real nonspec_r_growth = total_nonspec_r / last_nonspec_r - 1.0;
            eq.last_nonspec_frc_total = total_nonspec_f;
            eq.last_nonspec_rrc_total = nonspec_f_growth;
            if(log_cycles){
                // Columns 9..12 of the cycle row, completing the line. See
                // the cycle-0 fprintf for the full 12-column layout.
                FILE *outfile = fopen(out_filename, "a");
                fprintf(outfile, ",%.9Le,%.9Lf,%.9Le,%.9Lf\n", (long double)total_nonspec_f, (long double)nonspec_f_growth, (long double)total_nonspec_r, (long double)nonspec_r_growth);
                fclose(outfile);
            }
        }

        // Item 9: report the final total DNA concentration (F-strand +
        // R-strand) of every address present in this run. Row for the
        // active address `addr` in the N×N matrix assembled by sim_all.
        if (final_concs) {
            final_concs->resize(N);
            for (unsigned int i = 0; i < N; i++)
                (*final_concs)[i] = (double)(eq.address_k_conc_vec[i].total_f_conc
                                           + eq.address_k_conc_vec[i].total_r_conc);
        }

        return (double)(eq.spec_total / eq.nonspec_total);
    }

    // Backward-compatible overload: uniform initial template split
    // dna_conc/N across all addresses (the legacy behavior). Kept so
    // test_eq / eval_addresses_thread stay byte-identical against the
    // regression baseline. Delegates to the per-address-vector core.
    double Primeanneal::sim_pcr(const std::vector<pairing> &pairings_in, const char *out_filename, unsigned int addr, unsigned int pcr_cycles, const std::vector<double> &temp_c_profile, double dna_conc, double primer_f_conc, double primer_r_conc, double mv_conc, double dv_conc, double dntp_conc, bool log_cycles){
        const size_t N = pairings_in.size();
        std::vector<double> address_conc(N, dna_conc / N);
        return sim_pcr(pairings_in, out_filename, addr, pcr_cycles, temp_c_profile, address_conc, primer_f_conc, primer_r_conc, mv_conc, dv_conc, dntp_conc, log_cycles, nullptr);
    }

    // Batch entry point (item 3): run sim_pcr for every address in
    // pairings_in, in parallel over `threads` workers. Returns the
    // ratio vector (one per address) and the N×N final-concentration
    // matrix — row a is address a's simulation, column i is address i's
    // final F+R total in that run. Each worker owns the rows it pulls
    // off the shared atomic counter, so there are no locks on the hot
    // path and results are independent of the thread count.
    void Primeanneal::sim_all(const std::vector<pairing> &pairings_in, unsigned int pcr_cycles, const std::vector<double> &temp_c_profile, const std::vector<double> &address_conc, double primer_f_conc, double primer_r_conc, double mv_conc, double dv_conc, double dntp_conc, unsigned int threads, std::vector<double> *ratios_out, std::vector<std::vector<double>> *conc_matrix_out){
        const size_t N = pairings_in.size();
        ratios_out->assign(N, 0.0);
        conc_matrix_out->assign(N, std::vector<double>(N, 0.0));

        unsigned int nthreads = threads > 0 ? threads : 1;
        std::atomic<size_t> next(0);
        std::vector<std::thread> pool;
        pool.reserve(nthreads);
        for (unsigned int t = 0; t < nthreads; t++) {
            pool.emplace_back([&]() {
                while (true) {
                    size_t a = next.fetch_add(1);
                    if (a >= N) break;
                    std::vector<double> row;
                    double ratio = sim_pcr(pairings_in, NULL, (unsigned int)a, pcr_cycles, temp_c_profile, address_conc, primer_f_conc, primer_r_conc, mv_conc, dv_conc, dntp_conc, /*log_cycles=*/false, &row);
                    (*ratios_out)[a] = ratio;
                    (*conc_matrix_out)[a] = std::move(row);
                }
            });
        }
        for (auto &th : pool) th.join();
    }

    // 3'-anchored (productive) K with the dh_3p_offset applied; 0 for
    // non-finite thal sentinels. Same formula as compute_cycle_K's safe_K_3p.
    Real Primeanneal::productive_K(const ThalReal v[2], double tc){
        if (!std::isfinite((double)v[0]) || !std::isfinite((double)v[1])) return 0.0;
        ThalReal vv[2] = { (ThalReal)(v[0] + dh_3p_offset), v[1] };
        return (Real)dhds_to_eq_const(vv, tc);
    }

    // Closed-form replacement for sim_all's off-target bookkeeping.
    //
    // While off-target strands are a negligible share of the primer budget,
    // sim_pcr is linear in them: every strand is extended each cycle with a
    // probability fixed by its 3' site, the anneal temperature and the free
    // primer concentrations c_F(k), c_R(k) — and those are set by the target
    // alone. So for run `a`:
    //
    //   1. Simulate the target by itself (sim_pcr on a one-address set).
    //      This yields T_final and the per-cycle free-primer trace, so primer
    //      depletion / plateau, touchdown profiles, p_extend models and
    //      unequal primer concentrations are all inherited exactly.
    //   2. For each other address i, propagate its strands through the same
    //      update_strand_concs rules, collapsed to the 10 states that matter:
    //        O        2 original strands (never consumed; constant)
    //        H[P][s]  5' end = active primer P, 3' end = i's native site s
    //                 (s = F_i^rc or R_i^rc) — one mispriming event deep
    //        C[Q][P]  5' end = primer Q, 3' end = P^rc — fully converted;
    //                 bound with the TARGET's site constants, i.e. it copies
    //                 exactly like target DNA (label-aware 3' site).
    //
    // weights[a][i] = final F+R total of address i / T_final, so the
    // predicted ratio of address a is 1 / sum_{i != a} weights[a][i]. Each
    // weight depends only on the pair (a, i), so the ratio of a within ANY
    // subset of the configured addresses is the row sum over that subset.
    //
    // rows selects which run addresses to compute (empty = all); the output
    // is rows.size() x N, row-major.
    void Primeanneal::predict_all(const std::vector<pairing> &pairings_in, unsigned int pcr_cycles, const std::vector<double> &temp_c_profile, const std::vector<double> &address_conc, double primer_f_conc, double primer_r_conc, double mv_conc, double dv_conc, double dntp_conc, unsigned int threads, const std::vector<size_t> &rows_in, std::vector<double> *ratios_out, std::vector<double> *weights_out){
        const size_t N = pairings_in.size();
        const std::vector<double> &ovr = address_p_extend_override;
        if (!ovr.empty() && ovr.size() != N)
            throw std::invalid_argument(
                "address extension probability count must equal number of addresses");
        if (temp_c_profile.size() != pcr_cycles)
            throw std::invalid_argument("temperature profile length must equal pcr_cycles");
        std::vector<size_t> rows = rows_in;
        if (rows.empty()) {
            rows.resize(N);
            for (size_t k = 0; k < N; k++) rows[k] = k;
        }
        for (size_t a : rows)
            if (a >= N) throw std::out_of_range("predict row index out of range");
        const size_t NR = rows.size();
        ratios_out->assign(NR, 0.0);
        weights_out->assign(NR * N, 0.0);
        const unsigned int C = pcr_cycles;

        auto worker_row = [&](size_t r) {
            const size_t a = rows[r];
            TargetRun tr;
            target_run(pairings_in, a, temp_c_profile, address_conc[a],
                       primer_f_conc, primer_r_conc, mv_conc, dv_conc, dntp_conc, tr);
            double wsum = 0.0;
            for (size_t i = 0; i < N; i++) {
                if (i == a) continue;
                const double w = offtarget_conc(pairings_in, a, i, tr, temp_c_profile,
                                                address_conc[i]) / tr.T_final;
                (*weights_out)[r * N + i] = w;
                wsum += w;
            }
            (*ratios_out)[r] = wsum > 0.0 ? 1.0 / wsum
                                          : std::numeric_limits<double>::infinity();
        };

        unsigned int nthreads = threads > 0 ? threads : 1;
        std::atomic<size_t> next(0);
        std::vector<std::thread> pool;
        pool.reserve(nthreads);
        for (unsigned int t = 0; t < nthreads; t++) {
            pool.emplace_back([&]() {
                while (true) {
                    size_t r = next.fetch_add(1);
                    if (r >= NR) break;
                    worker_row(r);
                }
            });
        }
        for (auto &th : pool) th.join();
    }


    // Step 1 of predict_all for run `a`: simulate the target alone.
    void Primeanneal::target_run(const std::vector<pairing> &pairings_in, size_t a, const std::vector<double> &temp_c_profile, double conc_a, double primer_f_conc, double primer_r_conc, double mv_conc, double dv_conc, double dntp_conc, TargetRun &out){
        const std::vector<double> &ovr = address_p_extend_override;
        const unsigned int C = (unsigned int)temp_c_profile.size();
        std::vector<pairing> single{pairings_in[a]};
        std::vector<double> conc1{conc_a};
        std::vector<double> ovr1;
        if (!ovr.empty()) ovr1.push_back(ovr.at(a));
        std::vector<double> finals;
        out.trace.clear();
        sim_pcr(single, NULL, 0, C, temp_c_profile, conc1,
                primer_f_conc, primer_r_conc, mv_conc, dv_conc, dntp_conc,
                /*log_cycles=*/false, &finals, &ovr1, &out.trace);
        out.T_final = finals[0];

        // Per-cycle extension efficiency at the target's own sites,
        // g[k][X][P]: primer X extending a strand whose 3' end is P^rc.
        address_k_conc kca;
        fill_address_k(kca, pairings_in, a, a, ovr);
        out.g.assign(4 * (size_t)C, 0.0);
        for (unsigned int k = 0; k < C; k++) {
            const double tc = temp_c_profile[k];
            const double cF = out.trace[2*k], cR = out.trace[2*k+1];
            const double KFf = productive_K(kca.dhds_primer_f_addr_frc_3p, tc);
            const double KRf = productive_K(kca.dhds_primer_r_addr_frc_3p, tc);
            const double KFr = productive_K(kca.dhds_primer_f_addr_rrc_3p, tc);
            const double KRr = productive_K(kca.dhds_primer_r_addr_rrc_3p, tc);
            const double df = 1.0 + KFf*cF + KRf*cR;
            const double dr = 1.0 + KFr*cF + KRr*cR;
            out.g[4*k + 0] = KFf*cF/df * kca.p_extend_primer_f_addr_frc;  // F on F^rc
            out.g[4*k + 1] = KFr*cF/dr * kca.p_extend_primer_f_addr_rrc;  // F on R^rc
            out.g[4*k + 2] = KRf*cR/df * kca.p_extend_primer_r_addr_frc;  // R on F^rc
            out.g[4*k + 3] = KRr*cR/dr * kca.p_extend_primer_r_addr_rrc;  // R on R^rc
        }
    }

    // Step 2 of predict_all: final F+R concentration of off-target address
    // i in the run of address a (10-state recursion; see predict_all).
    double Primeanneal::offtarget_conc(const std::vector<pairing> &pairings_in, size_t a, size_t i, const TargetRun &tr, const std::vector<double> &temp_c_profile, double conc_i){
        const std::vector<double> &ovr = address_p_extend_override;
        const unsigned int C = (unsigned int)temp_c_profile.size();
        const std::vector<double> &trace = tr.trace;
        const std::vector<double> &g = tr.g;
        address_k_conc kci;
        fill_address_k(kci, pairings_in, a, i, ovr);
        const double O = conc_i;
        double H[2][2] = {{0,0},{0,0}};   // [P][s], s: 0 = F_i^rc site, 1 = R_i^rc site
        double Cv[2][2] = {{0,0},{0,0}};  // [Q][P]: 5' Q, 3' P^rc
        double KFf=0, KRf=0, KFr=0, KRr=0, prev_tc = NAN;
        for (unsigned int k = 0; k < C; k++) {
            const double tc = temp_c_profile[k];
            if (tc != prev_tc) {
                KFf = productive_K(kci.dhds_primer_f_addr_frc_3p, tc);
                KRf = productive_K(kci.dhds_primer_r_addr_frc_3p, tc);
                KFr = productive_K(kci.dhds_primer_f_addr_rrc_3p, tc);
                KRr = productive_K(kci.dhds_primer_r_addr_rrc_3p, tc);
                prev_tc = tc;
            }
            const double cF = trace[2*k], cR = trace[2*k+1];
            const double df = 1.0 + KFf*cF + KRf*cR;
            const double dr = 1.0 + KFr*cF + KRr*cR;
            // a[X][s]: primer X extending i's native site s
            const double av[2][2] = {
                { KFf*cF/df * kci.p_extend_primer_f_addr_frc,
                  KFr*cF/dr * kci.p_extend_primer_f_addr_rrc },
                { KRf*cR/df * kci.p_extend_primer_r_addr_frc,
                  KRr*cR/dr * kci.p_extend_primer_r_addr_rrc } };
            const double *gk = &g[4*k];   // gk[2*X + P]
            double dH[2][2], dC[2][2] = {{0,0},{0,0}};
            for (int P = 0; P < 2; P++) {
                // Original R-strand (3' F_i^rc) -> product ends in R_i^rc;
                // original F-strand (3' R_i^rc) -> product ends in F_i^rc.
                dH[P][1] = av[P][0] * O;
                dH[P][0] = av[P][1] * O;
            }
            for (int Q = 0; Q < 2; Q++)
                for (int P = 0; P < 2; P++) {
                    // H (5' P) copied by Q at its native site -> C[Q][P]
                    dC[Q][P] += av[Q][0]*H[P][0] + av[Q][1]*H[P][1];
                    // C[Q][P] (3' P^rc) copied by X -> C[X][Q]
                    for (int X = 0; X < 2; X++)
                        dC[X][Q] += gk[2*X + P] * Cv[Q][P];
                }
            for (int u = 0; u < 2; u++)
                for (int v = 0; v < 2; v++) {
                    H[u][v] += dH[u][v];
                    Cv[u][v] += dC[u][v];
                }
        }
        const double total = 2.0*O + H[0][0] + H[0][1] + H[1][0] + H[1][1]
                           + Cv[0][0] + Cv[0][1] + Cv[1][0] + Cv[1][1];
        return total;
    }


    void Primeanneal::eval_addresses_thread(std::vector<double> *ratios, unsigned int pcr_cycles, const std::vector<double> &temp_c_profile, double dna_conc, double primer_f_conc, double primer_r_conc, double mv_conc, double dv_conc, double dntp_conc){
        while(true){
            unsigned int i;
            addr_mtx.lock();
            i = address_index;
            address_index++;
            addr_mtx.unlock();
            if(i >= pairings.size())
                break;
            double ratio = sim_pcr(this->pairings, NULL, i, temp_c_profile.size(), temp_c_profile, dna_conc, primer_f_conc, primer_r_conc, mv_conc, dv_conc, dntp_conc, /*log_cycles=*/false);
            (*ratios)[i] = ratio;
        }
    }

    // Log10-spaced histogram of amplification ratios. Bins span the
    // [HIST_LOG_MIN, HIST_LOG_MAX] decade range with HIST_BIN_PER_DECADE
    // resolution. Non-positive ratios go in the first row (lo=hi=0);
    // anything outside the range goes in dedicated under/overflow rows.
    static void write_log_histogram(const char *filename, const std::vector<double> &ratios){
        constexpr double log_min = -10.0;
        constexpr double log_max =  10.0;
        constexpr int bin_per_decade = 5;            // 0.2 decade per bin
        constexpr int n_bins = (int)((log_max - log_min) * bin_per_decade);
        std::vector<unsigned int> bins(n_bins, 0);
        unsigned int nonpositive = 0, underflow = 0, overflow = 0;
        for (double v : ratios) {
            if (!(v > 0.0)) { nonpositive++; continue; }
            double lv = std::log10(v);
            if (lv <  log_min) { underflow++; continue; }
            if (lv >= log_max) { overflow++;  continue; }
            int idx = (int)(((lv - log_min) / (log_max - log_min)) * n_bins);
            bins[idx]++;
        }
        FILE *f = fopen(filename, "w");
        fprintf(f, "bin_lo,bin_hi,count\n");
        fprintf(f, "0,0,%u\n", nonpositive);
        fprintf(f, "-inf,%e,%u\n", std::pow(10.0, log_min), underflow);
        for (int i = 0; i < n_bins; i++) {
            double lo = std::pow(10.0, log_min + (log_max - log_min) * i       / (double)n_bins);
            double hi = std::pow(10.0, log_min + (log_max - log_min) * (i + 1) / (double)n_bins);
            fprintf(f, "%e,%e,%u\n", lo, hi, bins[i]);
        }
        fprintf(f, "%e,inf,%u\n", std::pow(10.0, log_max), overflow);
        fclose(f);
    }

    void Primeanneal::eval_addresses(const char *out_filename, const char *hist_filename, unsigned int pcr_cycles, const std::vector<double> &temp_c_profile, double dna_conc, double primer_f_conc, double primer_r_conc, double mv_conc, double dv_conc, double dntp_conc){
        address_index = 0;
        std::vector<double> ratios(pairings.size(), 0.0);
        std::vector<std::thread> threads;
        for(unsigned int i = 0; i < num_cpu; i++){
            threads.push_back(std::thread(&Primeanneal::eval_addresses_thread, this, &ratios, temp_c_profile.size(), temp_c_profile, dna_conc, primer_f_conc, primer_r_conc, mv_conc, dv_conc, dntp_conc));
        }
        for (auto &t : threads)
            t.join();

        if (out_filename != NULL) {
            FILE *outfile = fopen(out_filename, "w");
            for (size_t i = 0; i < ratios.size(); i++)
                fprintf(outfile, "%zu,%e\n", i, ratios[i]);
            fclose(outfile);
        }
        if (hist_filename != NULL) {
            write_log_histogram(hist_filename, ratios);
        }
    }

    // Random partition of all `pool_size` primers into pool_size/2
    // (f_idx, r_idx) pairs. Every primer is used exactly once, and
    // any primer is eligible for either slot — the canonical F/R
    // role split from pairings.csv is NOT preserved. Each primer
    // independently has a 50% chance of being used as its reverse
    // complement (f_rc / r_rc set true). Used by sweep_pairings to
    // draw fresh trial assignments.
    static std::vector<pairing> random_pairings(
            size_t pool_size, std::mt19937 &rng){
        std::vector<int> perm(pool_size);
        std::iota(perm.begin(), perm.end(), 0);
        std::shuffle(perm.begin(), perm.end(), rng);
        std::bernoulli_distribution coin(0.5);
        const size_t n_pairs = pool_size / 2;
        std::vector<pairing> result(n_pairs);
        for (size_t i = 0; i < n_pairs; i++) {
            result[i].f_idx = perm[2 * i];
            result[i].r_idx = perm[2 * i + 1];
            result[i].f_rc  = coin(rng);
            result[i].r_rc  = coin(rng);
        }
        return result;
    }

    // Append-only writer for sweep results. All workers share one
    // writer; a mutex serializes write_trial so each trial's rows land
    // contiguously in a single file. Files roll over once the current
    // one passes max_per_file bytes, naming sweep.0000.csv,
    // sweep.0001.csv, ... in out_dir. total_bytes is atomic so workers
    // can poll over_limit() without taking the lock.
    class TrialWriter {
    public:
        TrialWriter(const char *out_dir_in, const char *file_prefix_in,
                    size_t max_per_file_bytes, size_t max_total_bytes,
                    std::string header_in)
            : out_dir(out_dir_in), file_prefix(file_prefix_in),
              max_per_file(max_per_file_bytes),
              max_total(max_total_bytes), header(std::move(header_in)) {
            rotate_locked();
        }
        ~TrialWriter(){ if (out.is_open()) out.close(); }
        // Write one trial's content (already newline-terminated rows)
        // atomically. Rolls to a new file before writing if this trial
        // would push the current file past max_per_file.
        void write_trial(const std::string &content) {
            std::lock_guard<std::mutex> lk(mu);
            if (cur_bytes + content.size() > max_per_file) rotate_locked();
            out.write(content.data(), (std::streamsize)content.size());
            cur_bytes   += content.size();
            total_bytes.fetch_add(content.size(), std::memory_order_relaxed);
        }
        bool over_limit() const {
            return max_total > 0 &&
                   total_bytes.load(std::memory_order_relaxed) >= max_total;
        }
    private:
        void rotate_locked() {
            if (out.is_open()) out.close();
            char fn[512];
            snprintf(fn, sizeof(fn), "%s/sweep.%s.%04d.csv",
                     out_dir.c_str(), file_prefix.c_str(), part_num++);
            out.open(fn);
            out << header;
            cur_bytes = header.size();
        }
        std::mutex mu;
        std::ofstream out;
        std::string out_dir;
        std::string file_prefix;
        int part_num = 0;
        size_t cur_bytes = 0;
        size_t max_per_file;
        std::atomic<size_t> total_bytes{0};
        size_t max_total;
        std::string header;
    };

    void Primeanneal::sweep_pairings(
            const char *out_dir,
            const char *file_prefix,
            int n_trials,
            double max_data_gb,
            const std::vector<int> &temperatures_c,
            unsigned int pcr_cycles,
            double dna_conc, double primer_f_conc, double primer_r_conc,
            double mv_conc, double dv_conc, double dntp_conc){
        mkdir(out_dir, 0755);  // best-effort

        // Build the CSV header once. f_pair / r_pair are "<idx>[r]"
        // tokens (e.g. "12r"); the primer sequences are recovered by
        // looking the index up in the primer pool file named in
        // file_prefix.
        std::string header = "trial_id,f_pair,r_pair";
        for (int t : temperatures_c) {
            header += ",";
            header += std::to_string(t);
            header += "C";
        }
        header += "\n";

        constexpr size_t per_file_cap = 500ULL * 1024 * 1024;  // 500 MB
        const size_t max_total_bytes = (max_data_gb > 0)
            ? (size_t)(max_data_gb * 1024.0 * 1024.0 * 1024.0)
            : 0;
        TrialWriter writer(out_dir, file_prefix, per_file_cap, max_total_bytes, header);

        // Worker stops on (a) n_trials cap, (b) data-size cap, or
        // (c) external SIGTERM. Each worker has an independent
        // /dev/urandom-seeded mt19937; pairings are built on demand.
        std::atomic<int> next_trial{0};
        auto worker = [&]() {
            std::random_device rd;
            std::mt19937 worker_rng(rd());
            while (true) {
                if (writer.over_limit()) break;
                int trial = next_trial.fetch_add(1);
                if (n_trials > 0 && trial >= n_trials) break;
                std::vector<pairing> local_pairings =
                    random_pairings(this->primer_pool.size(), worker_rng);
                const size_t N = local_pairings.size();
                const size_t T = temperatures_c.size();

                std::vector<std::vector<double>> ratios(N, std::vector<double>(T, 0.0));
                for (size_t i = 0; i < N; i++) {
                    for (size_t ti = 0; ti < T; ti++) {
                        std::vector<double> profile((size_t)pcr_cycles,
                                                    (double)temperatures_c[ti]);
                        ratios[i][ti] = sim_pcr(local_pairings, NULL, (unsigned int)i,
                                                pcr_cycles, profile,
                                                dna_conc, primer_f_conc, primer_r_conc,
                                                mv_conc, dv_conc, dntp_conc,
                                                /*log_cycles=*/false);
                    }
                }

                // Build the trial's full text in a local string, then
                // hand it to the writer in one atomic write — keeps
                // all rows of a trial contiguous in the file. Pair
                // columns use the same "<idx>[r]" token format as
                // pairings.csv.
                std::string content;
                content.reserve(N * 80);
                char numbuf[64];
                for (size_t i = 0; i < N; i++) {
                    const auto &pr = local_pairings[i];
                    snprintf(numbuf, sizeof(numbuf), "%d,%d%s,%d%s",
                             trial,
                             pr.f_idx, pr.f_rc ? "r" : "",
                             pr.r_idx, pr.r_rc ? "r" : "");
                    content += numbuf;
                    for (size_t ti = 0; ti < T; ti++) {
                        snprintf(numbuf, sizeof(numbuf), ",%e", ratios[i][ti]);
                        content += numbuf;
                    }
                    content += '\n';
                }
                writer.write_trial(content);
            }
        };

        const unsigned int nthreads = num_cpu > 0 ? num_cpu : 1;
        std::vector<std::thread> threads;
        threads.reserve(nthreads);
        for (unsigned int t = 0; t < nthreads; t++)
            threads.emplace_back(worker);
        for (auto &t : threads) t.join();
    }
}
