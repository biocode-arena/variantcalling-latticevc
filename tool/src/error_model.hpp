#pragma once
#include "bam.hpp"
#include "fasta.hpp"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <vector>

namespace latticevc {

struct CalibratedErrorModel {
    Platform platform = Platform::ILLUMINA;
    bool calibrated = false;

    double sub_prob[94];
    double del_open[33];
    double ins_open[33];
    double gap_extend = 0.22;

    void init_defaults(Platform plat) {
        platform = plat;
        for (int q = 0; q < 94; ++q) {
            int eff_q = q;
            if (plat == Platform::ILLUMINA) {
                if (q <= 3) eff_q = 3;
                else if (q > 32) eff_q = 30 + (q - 30) / 3;
            } else if (plat == Platform::PACBIO) {
                eff_q = std::clamp(q, 5, 36);
            } else {
                eff_q = std::clamp(q, 4, 25);
            }
            sub_prob[q] = std::clamp(std::pow(10.0, -0.1 * eff_q), 1.5e-4, 0.50);
        }

        if (plat == Platform::ILLUMINA) {
            gap_extend = 0.22;
            for (int l = 0; l <= 32; ++l) {
                if (l <= 4) {
                    del_open[l] = 2.5e-5;
                    ins_open[l] = 2.0e-5;
                } else {
                    // PCR-free Illumina stutter grows gently up to ~2.5% at L=14
                    double tract_del = std::min(0.06, 5.0e-5 * std::pow(1.42, std::min(18, l - 4)));
                    double tract_ins = std::min(0.05, 4.0e-5 * std::pow(1.40, std::min(18, l - 4)));
                    del_open[l] = tract_del / l;
                    ins_open[l] = tract_ins / l;
                }
            }
        } else if (plat == Platform::PACBIO) {
            gap_extend = 0.25;
            for (int l = 0; l <= 32; ++l) {
                if (l <= 3) {
                    del_open[l] = 7.0e-5;
                    ins_open[l] = 7.0e-5;
                } else {
                    double tract_del = std::min(0.14, 3.0e-4 * std::pow(1.44, std::min(16, l - 3)));
                    double tract_ins = std::min(0.12, 2.8e-4 * std::pow(1.42, std::min(16, l - 3)));
                    del_open[l] = tract_del / l;
                    ins_open[l] = tract_ins / l;
                }
            }
        } else {  // ONT R10.4.1 Guppy 6 SUP
            gap_extend = 0.30;
            for (int l = 0; l <= 32; ++l) {
                if (l <= 2) {
                    del_open[l] = 8.0e-4;
                    ins_open[l] = 5.0e-4;
                } else {
                    double tract_del = std::min(0.24, 2.2e-3 * std::pow(1.36, std::min(15, l - 2)));
                    double tract_ins = std::min(0.16, 1.4e-3 * std::pow(1.32, std::min(15, l - 2)));
                    del_open[l] = tract_del / l;
                    ins_open[l] = tract_ins / l;
                }
            }
        }
    }

    // Locus-aware calibration: measures empirical base-substitution and homopolymer stutter
    // strictly at non-polymorphic loci (excluding germline 0/1 and 1/1 variants!).
    void calibrate(const ReferenceContig& ref, Platform plat, const std::vector<BamRead>& reads) {
        init_defaults(plat);
        if (reads.size() < 200) return;

        const int32_t ref_len = static_cast<int32_t>(ref.seq.size());
        // Choose up to a 600 kb calibration span starting near the 10th percentile of `reads`
        int32_t cal_beg = std::max(0, reads[reads.size() / 10].pos);
        int32_t cal_end = std::min(ref_len, cal_beg + 600000);
        int32_t cal_len = cal_end - cal_beg;
        if (cal_len < 50000) return;

        struct CalSite {
            uint16_t dp = 0;
            uint16_t mm = 0;
            uint16_t del1 = 0;
            uint16_t ins1 = 0;
        };
        std::vector<CalSite> sites(cal_len);

        const int32_t max_cal_span = (plat == Platform::ILLUMINA) ? 2000 : 100000;
        auto it_lo = std::lower_bound(reads.begin(), reads.end(), cal_beg - max_cal_span,
                                      [](const BamRead& r, int32_t p) { return r.pos < p; });

        size_t used_reads = 0;
        for (auto it = it_lo; it != reads.end() && it->pos < cal_end && used_reads < 60000; ++it) {
            const BamRead& rd = *it;
            if (rd.mapq < 40 || (rd.flag & 0x800u)) continue;
            if (rd.clip_left > 15 || rd.clip_right > 15) continue;
            ++used_reads;

            int32_t r = rd.pos, q = 0;
            const int32_t l_seq = static_cast<int32_t>(rd.seq.size());
            for (uint32_t c : rd.cigar) {
                uint32_t op = c & 0xFu;
                int32_t len = static_cast<int32_t>(c >> 4);
                if (op == 0 || op == 7 || op == 8) {
                    if (r + len > cal_beg && r < cal_end && q + len <= l_seq) {
                        int32_t s_off = std::max(0, cal_beg - r);
                        int32_t e_off = std::min(len, cal_end - r);
                        for (int32_t k = s_off; k < e_off; ++k) {
                            int32_t rp = r + k;
                            auto& cs = sites[rp - cal_beg];
                            if (cs.dp < 60000) cs.dp++;
                            if (ref.seq[rp] != 'N' && rd.seq[q + k] != ref.seq[rp]) {
                                if (cs.mm < 60000) cs.mm++;
                            }
                        }
                    }
                    r += len;
                    q += len;
                } else if (op == 1) {
                    if (len == 1 && r > 0 && r <= ref_len) {
                        int32_t np = r - 1;
                        char ib = rd.seq[q];
                        while (np > 0 && ref.seq[np] == ib && ref.seq[np] != 'N') --np;
                        if (np >= cal_beg && np < cal_end && sites[np - cal_beg].ins1 < 60000) {
                            sites[np - cal_beg].ins1++;
                        }
                    }
                    q += len;
                } else if (op == 2) {
                    if (len == 1 && r > 0 && r < ref_len) {
                        int32_t np = r - 1;
                        while (np > 0 && ref.seq[np] == ref.seq[np + 1] && ref.seq[np] != 'N') --np;
                        if (np >= cal_beg && np < cal_end && sites[np - cal_beg].del1 < 60000) {
                            sites[np - cal_beg].del1++;
                        }
                    }
                    r += len;
                } else if (op == 3) {
                    r += len;
                } else if (op == 4) {
                    q += len;
                }
            }
        }

        // Second pass: measure base-quality substitution rates strictly at homozygous-ref sites (mm < 0.20 * dp)
        uint64_t q_tot[94] = {0};
        uint64_t q_err[94] = {0};
        size_t pass2_reads = 0;
        for (auto it = it_lo; it != reads.end() && it->pos < cal_end && pass2_reads < 30000; ++it) {
            const BamRead& rd = *it;
            if (rd.mapq < 40 || (rd.flag & 0x800u) || rd.clip_left > 15 || rd.clip_right > 15) continue;
            ++pass2_reads;
            int32_t r = rd.pos, q = 0;
            const int32_t l_seq = static_cast<int32_t>(rd.seq.size());
            for (uint32_t c : rd.cigar) {
                uint32_t op = c & 0xFu;
                int32_t len = static_cast<int32_t>(c >> 4);
                if (op == 0 || op == 7 || op == 8) {
                    if (r + len > cal_beg && r < cal_end && q + len <= l_seq) {
                        int32_t s_off = std::max(0, cal_beg - r);
                        int32_t e_off = std::min(len, cal_end - r);
                        for (int32_t k = s_off; k < e_off; ++k) {
                            int32_t rp = r + k;
                            const auto& cs = sites[rp - cal_beg];
                            if (cs.dp < 6 || cs.mm * 5 >= cs.dp) continue;  // Skip polymorphic germline SNVs!
                            char rb = ref.seq[rp];
                            if (rb == 'N') continue;
                            uint8_t qv = std::min<uint8_t>(93, rd.qual[q + k]);
                            q_tot[qv]++;
                            if (rd.seq[q + k] != rb) q_err[qv]++;
                        }
                    }
                    r += len; q += len;
                } else if (op == 1 || op == 4) { q += len; }
                else if (op == 2 || op == 3) { r += len; }
            }
        }

        for (int q = 5; q < 94; ++q) {
            if (q_tot[q] >= 1500) {
                double emp = static_cast<double>(q_err[q]) / static_cast<double>(q_tot[q]);
                sub_prob[q] = std::clamp(0.75 * std::max(1.5e-4, emp) + 0.25 * sub_prob[q], 1.5e-4, 0.45);
            }
        }

        // Accumulate homopolymer tract stutter strictly across non-polymorphic homopolymer tracts!
        // Because all 1bp indels in homopolymer [run_beg, run_end) left-normalize to anchor `run_beg - 1`,
        // `sites[run_beg - 1]` holds the EXACT tract-wide 1bp insertion & deletion count!
        uint64_t tract_dp[33] = {0};
        uint64_t tract_del[33] = {0};
        uint64_t tract_ins[33] = {0};

        int32_t p = cal_beg + 2;
        while (p < cal_end - 2) {
            char b = ref.seq[p];
            if (b == 'N') { ++p; continue; }
            int32_t r = p + 1;
            while (r < cal_end && ref.seq[r] == b) ++r;
            int hlen = std::min(32, r - p);
            int32_t anchor = p - 1;
            const auto& cs = sites[anchor - cal_beg];
            // Exclude germline polymorphic indels (AF >= 30% on Illumina/HiFi, >= 35% on ONT)
            double poly_cut = (plat == Platform::ONT) ? 0.35 : 0.28;
            if (cs.dp >= 6 && cs.del1 < poly_cut * cs.dp && cs.ins1 < poly_cut * cs.dp) {
                tract_dp[hlen] += cs.dp;
                tract_del[hlen] += cs.del1;
                tract_ins[hlen] += cs.ins1;
            }
            p = r;
        }

        const double max_tract_del = (plat == Platform::ILLUMINA) ? 0.08 : ((plat == Platform::PACBIO) ? 0.16 : 0.28);
        const double max_tract_ins = (plat == Platform::ILLUMINA) ? 0.07 : ((plat == Platform::PACBIO) ? 0.14 : 0.20);

        for (int l = 1; l <= 24; ++l) {
            if (tract_dp[l] >= 200) {
                double prior_tracts = 250.0;
                double prior_td = l * del_open[l];
                double prior_ti = l * ins_open[l];
                double emp_td = std::min(max_tract_del,
                    (static_cast<double>(tract_del[l]) + prior_tracts * prior_td) /
                    (static_cast<double>(tract_dp[l]) + prior_tracts));
                double emp_ti = std::min(max_tract_ins,
                    (static_cast<double>(tract_ins[l]) + prior_tracts * prior_ti) /
                    (static_cast<double>(tract_dp[l]) + prior_tracts));
                del_open[l] = std::clamp(emp_td / l, 1.5e-5, 0.04);
                ins_open[l] = std::clamp(emp_ti / l, 1.5e-5, 0.04);
            }
        }
        // Smooth monotonic non-decreasing tract error for l >= 5 with platform ceiling
        for (int l = 5; l <= 32; ++l) {
            double prev_td = (l - 1) * del_open[l - 1];
            double cur_td = std::min(max_tract_del, l * del_open[l]);
            if (cur_td < prev_td) cur_td = std::min(max_tract_del, prev_td * 1.03);
            del_open[l] = cur_td / l;

            double prev_ti = (l - 1) * ins_open[l - 1];
            double cur_ti = std::min(max_tract_ins, l * ins_open[l]);
            if (cur_ti < prev_ti) cur_ti = std::min(max_tract_ins, prev_ti * 1.03);
            ins_open[l] = cur_ti / l;
        }
        calibrated = true;
    }
};

}  // namespace latticevc
