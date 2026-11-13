#pragma once
#include "bam.hpp"
#include "error_model.hpp"
#include "fasta.hpp"
#include "pairhmm.hpp"
#include "vcf.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <map>
#include <string>
#include <string_view>
#include <unordered_map>
#include <vector>

namespace latticevc {

static inline int base_to_idx4(char c) {
    switch (c) {
        case 'A': return 0;
        case 'C': return 1;
        case 'G': return 2;
        case 'T': return 3;
        default:  return -1;
    }
}
static constexpr char IDX4_TO_BASE[4] = {'A', 'C', 'G', 'T'};

// Exact two-sided Fisher's exact test p-value (log10) on 2x2 strand table [[rf, rr], [af, ar]]
inline double fisher_strand_phred(int rf, int rr, int af, int ar) {
    int n = rf + rr + af + ar;
    if (n == 0 || (rf + af) == 0 || (rr + ar) == 0 || (rf + rr) == 0 || (af + ar) == 0) return 0.0;

    auto lfact = [](int x) -> double {
        return std::lgamma(x + 1.0);
    };
    int r1 = rf + rr;
    int r2 = af + ar;
    int c1 = rf + af;
    double log_denom = lfact(r1) + lfact(r2) + lfact(c1) + lfact(n - c1) - lfact(n);

    auto log_prob = [&](int a) -> double {
        int b = r1 - a;
        int c = c1 - a;
        int d = r2 - c;
        return log_denom - (lfact(a) + lfact(b) + lfact(c) + lfact(d));
    };

    double lp_obs = log_prob(rf);
    int a_min = std::max(0, c1 - r2);
    int a_max = std::min(r1, c1);
    double p_sum = 0.0;
    for (int a = a_min; a <= a_max; ++a) {
        double lp = log_prob(a);
        if (lp <= lp_obs + 1e-9) {
            p_sum += std::exp(lp);
        }
    }
    p_sum = std::clamp(p_sum, 1e-30, 1.0);
    return -10.0 * std::log10(p_sum);
}

// Map reference target coordinate `target_ref` to query offset on `rd` using CIGAR (+ checkpoints)
inline int32_t ref_to_query_offset(const BamRead& rd, int32_t target_ref, bool round_right) {
    if (target_ref <= rd.pos) {
        // First aligned query base (after left soft clip)
        int32_t q0 = 0;
        for (uint32_t c : rd.cigar) {
            uint32_t op = c & 0xFu;
            if (op == 4) q0 += static_cast<int32_t>(c >> 4);
            else if (op == 5) continue;
            else break;
        }
        return q0;
    }
    if (target_ref >= rd.end) {
        // Last aligned query base (before right soft clip)
        int32_t q_end = static_cast<int32_t>(rd.seq.size());
        for (size_t i = rd.cigar.size(); i > 0; --i) {
            uint32_t op = rd.cigar[i - 1] & 0xFu;
            if (op == 4) q_end -= static_cast<int32_t>(rd.cigar[i - 1] >> 4);
            else if (op == 5) continue;
            else break;
        }
        return q_end;
    }

    int32_t r = rd.pos;
    int32_t q = 0;
    size_t ci = 0;
    if (!rd.checkpoints.empty() && target_ref - r > 2048) {
        size_t lo = 0, hi = rd.checkpoints.size();
        while (lo + 1 < hi) {
            size_t mid = (lo + hi) >> 1;
            if (rd.checkpoints[mid].ref_pos <= target_ref) lo = mid;
            else hi = mid;
        }
        r = rd.checkpoints[lo].ref_pos;
        q = rd.checkpoints[lo].qry_pos;
        ci = rd.checkpoints[lo].cig_idx;
    }

    for (; ci < rd.cigar.size(); ++ci) {
        uint32_t c = rd.cigar[ci];
        uint32_t op = c & 0xFu;
        int32_t len = static_cast<int32_t>(c >> 4);
        if (op == 0 || op == 7 || op == 8) {
            if (target_ref >= r && target_ref < r + len) {
                return q + (target_ref - r);
            }
            r += len;
            q += len;
        } else if (op == 1 || op == 4) {
            if (op == 1 && r == target_ref && round_right) {
                return q + len;
            }
            q += len;
        } else if (op == 2 || op == 3) {
            if (target_ref >= r && target_ref < r + len) {
                return q;
            }
            r += len;
        }
    }
    return q;
}

struct ReadQualityFilter {
    uint8_t eff_mapq = 0;
    bool keep = false;
    bool is_mapq0 = false;
};

inline ReadQualityFilter assess_read_quality(
    const ReferenceContig& ref,
    Platform platform,
    const BamRead& rd
) {
    ReadQualityFilter res{};
    if (rd.flag & 0x800u) {
        if (platform == Platform::ILLUMINA && rd.mapq < 25) return res;
        if (platform != Platform::ILLUMINA && rd.mapq < 10) return res;
    }

    if (rd.mapq == 0) {
        res.is_mapq0 = true;
        res.eff_mapq = 9;
    } else {
        res.eff_mapq = std::min<uint8_t>(60, rd.mapq);
    }

    if (platform == Platform::ILLUMINA) {
        const int32_t l_seq = static_cast<int32_t>(rd.seq.size());
        const int32_t ref_len = static_cast<int32_t>(ref.seq.size());
        int n_qlow = 0;
        for (uint8_t qv : rd.qual) {
            if (qv <= 14) ++n_qlow;
        }
        int n_mm = 0;
        int32_t r = rd.pos, q = 0;
        for (uint32_t c : rd.cigar) {
            uint32_t op = c & 0xFu;
            int32_t len = static_cast<int32_t>(c >> 4);
            if (op == 0 || op == 7 || op == 8) {
                if (r >= 0 && r + len <= ref_len && q + len <= l_seq) {
                    for (int32_t k = 0; k < len; ++k) {
                        char rb = ref.seq[r + k];
                        if (rb != 'N' && rd.seq[q + k] != rb) ++n_mm;
                    }
                }
                r += len;
                q += len;
            } else if (op == 1 || op == 4) {
                q += len;
            } else if (op == 2 || op == 3) {
                r += len;
            }
        }

        uint32_t tot_clip = rd.clip_left + rd.clip_right;
        // Out-of-phase Illumina SBS sequencing garbage (e.g. G-quadruplex phasing loss: high Q11 + clips or high NM)
        if (n_mm >= 6 && (n_qlow >= 12 || tot_clip >= 40)) return res;
        if (n_qlow >= 30 && (tot_clip >= 30 || n_mm >= 2)) return res;
        if (n_qlow >= 50) return res;
        if (n_mm >= 9) return res;
        if (res.is_mapq0 && (n_mm > 5 || tot_clip > 20 || n_qlow > 22)) return res;

        if (n_mm >= 3 && (n_qlow >= 12 || tot_clip >= 25)) {
            int pen = 7 * (n_mm - 1);
            res.eff_mapq = static_cast<uint8_t>(std::max(4, static_cast<int>(res.eff_mapq) - pen));
        }
    } else {
        if (res.is_mapq0 && (rd.clip_left > 100 || rd.clip_right > 100)) return res;
    }

    res.keep = true;
    return res;
}

struct CandidateVariant {
    int32_t pos0 = 0;
    std::string ref;
    std::string alt;
    int count = 0;
    bool is_indel = false;
};

struct ActiveWindow {
    int32_t beg = 0;
    int32_t end = 0;
    std::vector<CandidateVariant> cands;
    bool has_clip_trigger = false;
};

inline void expand_window_for_repeats(const ReferenceContig& ref, int32_t& w_beg, int32_t& w_end) {
    const int32_t n = static_cast<int32_t>(ref.seq.size());
    int32_t orig_beg = w_beg;
    int32_t orig_end = w_end;

    // Expand across any homopolymer or period 2..6 tandem repeat overlapping [orig_beg - 2, orig_end + 2)
    for (int per = 1; per <= 6; ++per) {
        int32_t p_lo = std::max(0, orig_beg - per);
        int32_t p_hi = std::min(n - per, orig_end + 1);
        for (int32_t anchor = p_lo; anchor <= p_hi; ++anchor) {
            int32_t l = anchor;
            while (l > 0 && ref.seq[l - 1] == ref.seq[l - 1 + per] && (orig_beg - l) < 55) --l;
            int32_t r = anchor + per;
            while (r < n && ref.seq[r] == ref.seq[r - per] && (r - orig_end) < 55) ++r;
            if (r - l >= std::max(4, 2 * per + 1)) {
                w_beg = std::min(w_beg, std::max(0, l - 2));
                w_end = std::max(w_end, std::min(n, r + 2));
            }
        }
    }
}

inline void call_active_window_pairhmm(
    const ReferenceContig& ref,
    const CalibratedErrorModel& model,
    const std::vector<BamRead>& window_reads,
    const std::vector<size_t>& local_reads,
    const std::vector<ReadQualityFilter>& local_rq,
    const std::vector<size_t>& win_lidxs,
    const ActiveWindow& win,
    int32_t sub_start,
    int32_t sub_end,
    PairHmmScratch& hmm_scratch,
    std::vector<VcfCall>& out_calls
) {
    const Platform platform = model.platform;
    const int32_t chr_len = static_cast<int32_t>(ref.seq.size());
    int32_t pad_start = std::max(0, win.beg - 22);
    int32_t pad_end   = std::min(chr_len, win.end + 22);
    // Step pad_start / pad_end out of any homopolymer so window boundaries never split a homopolymer run!
    int shift_l = 0;
    while (pad_start > 0 && shift_l < 14 && ref.seq[pad_start] == ref.seq[pad_start - 1]) {
        --pad_start;
        ++shift_l;
    }
    int shift_r = 0;
    while (pad_end < chr_len && shift_r < 14 && ref.seq[pad_end] == ref.seq[pad_end - 1]) {
        ++pad_end;
        ++shift_r;
    }
    if (pad_end <= pad_start) return;

    const int32_t hap_start = std::max(0, pad_start - 36);
    const int32_t hap_end   = std::min(chr_len, pad_end + 36);
    const std::string left_margin  = ref.seq.substr(hap_start, pad_start - hap_start);
    const std::string p_ref        = ref.seq.substr(pad_start, pad_end - pad_start);
    const std::string right_margin = ref.seq.substr(pad_end, hap_end - pad_end);

    // Inner variant core [core_lo, core_hi) inside [pad_start, pad_end):
    // Generator A extracts read substrings strictly across [core_lo, core_hi) and wraps with invariant
    // reference flanks so random sequencing errors at pad_start/pad_end can NEVER create GQ=0 boundary ties!
    int32_t core_lo = std::max(pad_start, win.beg - 3);
    int32_t core_hi = std::min(pad_end, win.end + 3);
    while (core_lo > pad_start && ref.seq[core_lo] == ref.seq[core_lo - 1]) --core_lo;
    while (core_hi < pad_end && ref.seq[core_hi] == ref.seq[core_hi - 1]) ++core_hi;
    const std::string core_left_flank  = ref.seq.substr(pad_start, core_lo - pad_start);
    const std::string core_ref_mid     = ref.seq.substr(core_lo, core_hi - core_lo);
    const std::string core_right_flank = ref.seq.substr(core_hi, pad_end - core_hi);

    // Check fraction of MAPQ==0 vs MAPQ>=10 reads in this window to decide segdup MAPQ==0 rescue
    int n_mq0 = 0, n_mq10 = 0;
    for (size_t li : win_lidxs) {
        const BamRead& rd = window_reads[local_reads[li]];
        if (rd.end <= win.beg || rd.pos >= win.end) continue;
        if (local_rq[li].is_mapq0) ++n_mq0;
        else if (rd.mapq >= 10) ++n_mq10;
    }
    const bool allow_mapq0 = (n_mq0 >= 2 && n_mq0 >= 2 * n_mq10 && n_mq10 < 5);

    // 1. Generate Candidate Haplotypes over [pad_start, pad_end)
    std::unordered_map<std::string, double> cand_scores;
    cand_scores.reserve(64);
    cand_scores[p_ref] = 1e9;  // Reference always index 0

    // Generator A: Exact core-spanning read substrings wrapped with clean reference flanks
    for (size_t li : win_lidxs) {
        if (!allow_mapq0 && local_rq[li].is_mapq0) continue;
        const BamRead& rd = window_reads[local_reads[li]];
        if (rd.pos > core_lo - 8 || rd.end < core_hi + 8) continue;
        if (platform != Platform::ILLUMINA) {
            if ((rd.clip_left >= 20 && core_lo - rd.pos < 20) ||
                (rd.clip_right >= 20 && rd.end - core_hi < 20)) continue;
        }

        int32_t q_beg = ref_to_query_offset(rd, core_lo, false);
        int32_t q_end = ref_to_query_offset(rd, core_hi, true);
        int32_t slen = q_end - q_beg;
        if (q_beg < 0 || q_end > static_cast<int32_t>(rd.seq.size()) || slen < 1) continue;
        if (std::abs(slen - static_cast<int32_t>(core_ref_mid.size())) > 85) continue;

        int lowq = 0;
        bool has_n = false;
        for (int32_t q = q_beg; q < q_end; ++q) {
            if (rd.seq[q] == 'N') { has_n = true; break; }
            if (rd.qual[q] < ((platform == Platform::ONT) ? 9 : 16)) ++lowq;
        }
        if (has_n) continue;
        if (platform != Platform::ONT && lowq > 1) continue;
        if (platform == Platform::ONT && lowq > 5) continue;

        std::string mid_sub = rd.seq.substr(q_beg, slen);
        if (mid_sub != core_ref_mid) {
            std::string full_cand = core_left_flank + mid_sub + core_right_flank;
            cand_scores[full_cand] += (local_rq[li].eff_mapq >= 20) ? 4.0 : 2.0;
        }
    }

    // Generator B: Individual, pairwise, and multi-variant consensus backbone combinations of pileup candidates
    std::vector<CandidateVariant> sorted_cands = win.cands;
    std::sort(sorted_cands.begin(), sorted_cands.end(), [](const CandidateVariant& a, const CandidateVariant& b) {
        return a.count > b.count;
    });
    if (sorted_cands.size() > 8) sorted_cands.resize(8);

    auto apply_cand_subset = [&](std::vector<const CandidateVariant*> subset) -> std::string {
        std::sort(subset.begin(), subset.end(), [](const CandidateVariant* a, const CandidateVariant* b) {
            return a->pos0 < b->pos0;
        });
        std::string out;
        int32_t cur = pad_start;
        for (const auto* cv : subset) {
            int32_t cbeg = cv->pos0;
            int32_t cend = cv->pos0 + static_cast<int32_t>(cv->ref.size());
            if (cbeg < cur || cend > pad_end) return {};
            out.append(ref.seq, cur, cbeg - cur);
            out += cv->alt;
            cur = cend;
        }
        out.append(ref.seq, cur, pad_end - cur);
        return out;
    };

    for (size_t i = 0; i < sorted_cands.size(); ++i) {
        std::string s1 = apply_cand_subset({&sorted_cands[i]});
        if (!s1.empty() && s1 != p_ref) {
            cand_scores[s1] += 1.5 + std::min(6.0, 0.20 * sorted_cands[i].count);
        }
        for (size_t j = i + 1; j < std::min<size_t>(sorted_cands.size(), 6); ++j) {
            const auto* first = &sorted_cands[i];
            const auto* second = &sorted_cands[j];
            if (second->pos0 < first->pos0) std::swap(first, second);
            if (first->pos0 + static_cast<int32_t>(first->ref.size()) <= second->pos0) {
                std::string s2 = apply_cand_subset({first, second});
                if (!s2.empty() && s2 != p_ref) {
                    cand_scores[s2] += 1.2 + std::min(6.0, 0.12 * (first->count + second->count));
                }
            }
        }
    }

    // For dense multi-variant clusters (>= 3 candidates), build non-overlapping high-AF backbone
    // plus single-variant leave-one-out / add-one-in toggles so 3..8 variant haplotypes are never missed!
    if (sorted_cands.size() >= 3) {
        std::vector<const CandidateVariant*> backbone;
        int min_bb_cnt = std::max(2, static_cast<int>(0.42 * sorted_cands[0].count));
        for (const auto& cv : sorted_cands) {
            if (cv.count < min_bb_cnt) continue;
            bool overlaps = false;
            int32_t cbeg = cv.pos0, cend = cv.pos0 + static_cast<int32_t>(cv.ref.size());
            for (const auto* b : backbone) {
                int32_t bbeg = b->pos0, bend = b->pos0 + static_cast<int32_t>(b->ref.size());
                if (!(cend <= bbeg || cbeg >= bend)) { overlaps = true; break; }
            }
            if (!overlaps) backbone.push_back(&cv);
        }
        if (backbone.size() >= 2) {
            std::string s_bb = apply_cand_subset(backbone);
            if (!s_bb.empty() && s_bb != p_ref) cand_scores[s_bb] += 7.5;
            for (const auto& cv : sorted_cands) {
                auto it = std::find(backbone.begin(), backbone.end(), &cv);
                if (it != backbone.end()) {
                    auto sub = backbone;
                    sub.erase(std::find(sub.begin(), sub.end(), &cv));
                    std::string s_rem = apply_cand_subset(sub);
                    if (!s_rem.empty() && s_rem != p_ref) cand_scores[s_rem] += 5.5;
                } else {
                    auto sub = backbone;
                    sub.push_back(&cv);
                    std::string s_add = apply_cand_subset(sub);
                    if (!s_add.empty() && s_add != p_ref) cand_scores[s_add] += 5.5;
                }
            }
        }
    }

    // Generator C: Soft-clip k-mer re-anchoring and prefix-suffix overlap assembly (Illumina medium/large indels!)
    if (platform == Platform::ILLUMINA) {
        std::vector<std::string> left_anchored_prefixes;
        std::vector<std::string> right_anchored_suffixes;

        for (size_t li : win_lidxs) {
            if (!allow_mapq0 && local_rq[li].is_mapq0) continue;
            const BamRead& rd = window_reads[local_reads[li]];
            const int32_t l_seq = static_cast<int32_t>(rd.seq.size());

            if (rd.soft_right >= 6 && rd.soft_right <= 70 && rd.pos <= pad_start &&
                rd.end >= win.beg - 8 && rd.end <= win.end + 8) {
                int qsum = 0;
                for (int32_t q = l_seq - static_cast<int32_t>(rd.soft_right); q < l_seq; ++q) qsum += rd.qual[q];
                if (qsum >= 24 * static_cast<int>(rd.soft_right)) {
                    int32_t q_beg = ref_to_query_offset(rd, pad_start, false);
                    if (q_beg >= 0 && l_seq - q_beg >= 20) {
                        std::string pref = rd.seq.substr(q_beg);
                        left_anchored_prefixes.push_back(pref);
                        if (pref.size() >= 16) {
                            constexpr int K = 12;
                            std::string_view kmer(pref.data() + pref.size() - K, K);
                            int32_t search_lo = std::max(pad_start + 4, rd.end - 50);
                            int32_t search_hi = std::min(chr_len - K, pad_end - K);
                            int hits = 0, hit_pos = -1;
                            for (int32_t rp = search_lo; rp <= search_hi; ++rp) {
                                if (std::memcmp(ref.seq.data() + rp, kmer.data(), K) == 0) {
                                    ++hits;
                                    hit_pos = rp;
                                }
                            }
                            if (hits == 1 && hit_pos + K <= pad_end) {
                                std::string assembled = pref + ref.seq.substr(hit_pos + K, pad_end - (hit_pos + K));
                                if (assembled != p_ref && std::abs(int(assembled.size()) - int(p_ref.size())) <= 90) {
                                    cand_scores[assembled] += 2.2;
                                }
                            }
                        }
                    }
                }
            }

            if (rd.soft_left >= 6 && rd.soft_left <= 70 && rd.end >= pad_end &&
                rd.pos >= win.beg - 8 && rd.pos <= win.end + 8) {
                int qsum = 0;
                for (uint32_t q = 0; q < rd.soft_left; ++q) qsum += rd.qual[q];
                if (qsum >= 24 * static_cast<int>(rd.soft_left)) {
                    int32_t q_end = ref_to_query_offset(rd, pad_end, true);
                    if (q_end >= 20 && q_end <= l_seq) {
                        std::string suff = rd.seq.substr(0, q_end);
                        right_anchored_suffixes.push_back(suff);
                        if (suff.size() >= 16) {
                            constexpr int K = 12;
                            std::string_view kmer(suff.data(), K);
                            int32_t search_lo = pad_start;
                            int32_t search_hi = std::min(pad_end - K - 4, rd.pos + 50);
                            int hits = 0, hit_pos = -1;
                            for (int32_t rp = search_lo; rp <= search_hi; ++rp) {
                                if (std::memcmp(ref.seq.data() + rp, kmer.data(), K) == 0) {
                                    ++hits;
                                    hit_pos = rp;
                                }
                            }
                            if (hits == 1 && hit_pos >= pad_start) {
                                std::string assembled = ref.seq.substr(pad_start, hit_pos - pad_start) + suff;
                                if (assembled != p_ref && std::abs(int(assembled.size()) - int(p_ref.size())) <= 90) {
                                    cand_scores[assembled] += 2.2;
                                }
                            }
                        }
                    }
                }
            }
        }

        if (!left_anchored_prefixes.empty() && !right_anchored_suffixes.empty()) {
            size_t max_p = std::min<size_t>(left_anchored_prefixes.size(), 12);
            size_t max_s = std::min<size_t>(right_anchored_suffixes.size(), 12);
            for (size_t i = 0; i < max_p; ++i) {
                const auto& pr = left_anchored_prefixes[i];
                for (size_t j = 0; j < max_s; ++j) {
                    const auto& su = right_anchored_suffixes[j];
                    int max_ov = static_cast<int>(std::min(pr.size(), su.size())) - 4;
                    for (int ov = std::min(60, max_ov); ov >= 16; --ov) {
                        if (std::memcmp(pr.data() + pr.size() - ov, su.data(), ov) == 0) {
                            std::string assembled = pr + su.substr(ov);
                            if (assembled != p_ref && std::abs(int(assembled.size()) - int(p_ref.size())) <= 100) {
                                cand_scores[assembled] += 2.0;
                            }
                            break;
                        }
                    }
                }
            }
        }
    }

    if (cand_scores.size() <= 1) return;

    std::vector<std::pair<double, std::string>> ranked_haps;
    ranked_haps.reserve(cand_scores.size());
    for (auto& kv : cand_scores) {
        if (kv.first == p_ref) continue;
        ranked_haps.push_back({kv.second, kv.first});
    }
    std::sort(ranked_haps.begin(), ranked_haps.end(), [](const auto& a, const auto& b) {
        if (a.first != b.first) return a.first > b.first;
        return a.second < b.second;
    });

    constexpr size_t MAX_ALT_HAPS = 10;
    if (ranked_haps.size() > MAX_ALT_HAPS) ranked_haps.resize(MAX_ALT_HAPS);

    const int K = 1 + static_cast<int>(ranked_haps.size());
    std::vector<std::string> core_haps(K);
    std::vector<PreparedHaplotype> prep_haps(K);
    core_haps[0] = p_ref;
    prep_haps[0].prepare(left_margin + p_ref + right_margin, model);
    for (int h = 1; h < K; ++h) {
        core_haps[h] = std::move(ranked_haps[h - 1].second);
        prep_haps[h].prepare(left_margin + core_haps[h] + right_margin, model);
    }

    // 2. Score every overlapping read against all K prepared haplotypes with Pair-HMM
    struct ReadLik {
        uint64_t qname;
        uint8_t eff_mapq;
        uint8_t is_rev;
        double ll[12];
    };
    std::vector<ReadLik> read_liks;
    read_liks.reserve(win_lidxs.size());

    for (size_t li : win_lidxs) {
        if (!allow_mapq0 && local_rq[li].is_mapq0) continue;
        const BamRead& rd = window_reads[local_reads[li]];
        const int32_t l_seq = static_cast<int32_t>(rd.seq.size());

        int32_t eff_r_beg = rd.pos;
        int32_t eff_r_end = rd.end;
        if (platform != Platform::ILLUMINA) {
            if (rd.clip_left >= 15) eff_r_beg += 20;
            if (rd.clip_right >= 15) eff_r_end -= 20;
            if (eff_r_end <= eff_r_beg + 25) continue;
        }
        if (eff_r_end <= win.beg - 4 || eff_r_beg >= win.end + 4) continue;

        int32_t q_slice_beg = 0;
        int32_t q_slice_end = l_seq;

        if (platform == Platform::ILLUMINA) {
            if (rd.pos <= pad_start) {
                q_slice_beg = ref_to_query_offset(rd, pad_start, false);
            } else {
                bool use_left_clip = false;
                if (rd.soft_left > 0 && rd.soft_left <= 48 && rd.pos >= win.beg - 12 && rd.pos <= win.end + 12) {
                    int qsum = 0;
                    for (uint32_t q = 0; q < rd.soft_left; ++q) qsum += rd.qual[q];
                    if (qsum >= 20 * static_cast<int>(rd.soft_left)) use_left_clip = true;
                }
                q_slice_beg = use_left_clip ? 0 : ref_to_query_offset(rd, rd.pos, false);
            }

            if (rd.end >= pad_end) {
                q_slice_end = ref_to_query_offset(rd, pad_end, true);
            } else {
                bool use_right_clip = false;
                if (rd.soft_right > 0 && rd.soft_right <= 48 && rd.end >= win.beg - 12 && rd.end <= win.end + 12) {
                    int qsum = 0;
                    for (int32_t q = l_seq - static_cast<int32_t>(rd.soft_right); q < l_seq; ++q) qsum += rd.qual[q];
                    if (qsum >= 20 * static_cast<int>(rd.soft_right)) use_right_clip = true;
                }
                q_slice_end = use_right_clip ? l_seq : ref_to_query_offset(rd, rd.end, true);
            }
        } else {
            int32_t r_lo = std::max(pad_start, eff_r_beg);
            int32_t r_hi = std::min(pad_end, eff_r_end);
            if (r_hi <= r_lo + 15) continue;
            q_slice_beg = ref_to_query_offset(rd, r_lo, false);
            q_slice_end = ref_to_query_offset(rd, r_hi, true);
        }

        int32_t slice_len = q_slice_end - q_slice_beg;
        if (q_slice_beg < 0 || q_slice_end > l_seq || slice_len < 18) continue;
        if (slice_len > static_cast<int32_t>(prep_haps[0].seq.size()) + 120) continue;

        std::string_view r_sv(rd.seq.data() + q_slice_beg, slice_len);
        const uint8_t* q_ptr = rd.qual.data() + q_slice_beg;

        ReadLik rl{};
        rl.qname = rd.qname_hash;
        rl.eff_mapq = local_rq[li].eff_mapq;
        rl.is_rev = rd.is_rev;

        double max_ll = -1e18;
        for (int h = 0; h < K; ++h) {
            double v = compute_read_haplotype_log10_ll(r_sv, q_ptr, prep_haps[h], model, hmm_scratch);
            rl.ll[h] = v;
            if (v > max_ll) max_ll = v;
        }

        double min_acceptable_per_base = (platform == Platform::ONT) ? -0.24 : -0.15;
        if (max_ll < min_acceptable_per_base * slice_len) continue;

        double max_cap = (platform == Platform::ONT) ? 2.9 : 4.3;
        double eff_q = std::min<double>(max_cap * 10.0, rl.eff_mapq);
        double p_mis = std::pow(10.0, -0.1 * eff_q);
        for (int h = 0; h < K; ++h) {
            double diff = std::max(-30.0, rl.ll[h] - max_ll);
            rl.ll[h] = std::log10((1.0 - p_mis) * std::pow(10.0, diff) + p_mis);
        }
        read_liks.push_back(rl);
    }

    if (read_liks.size() < 2) return;

    // 3. Consolidate mate pairs sharing qname_hash into single physical DNA fragments
    std::sort(read_liks.begin(), read_liks.end(), [](const ReadLik& a, const ReadLik& b) {
        return a.qname < b.qname;
    });

    struct FragLik {
        uint8_t is_rev_mask; // bit 0 = fwd seen, bit 1 = rev seen
        double ll[12];
    };
    std::vector<FragLik> frags;
    frags.reserve(read_liks.size());

    const double frag_max_cap = (platform == Platform::ONT) ? 2.9 : 4.5;

    for (size_t i = 0; i < read_liks.size(); ) {
        if (platform == Platform::ILLUMINA && i + 1 < read_liks.size() &&
            read_liks[i].qname == read_liks[i + 1].qname) {
            const auto& r1 = read_liks[i];
            const auto& r2 = read_liks[i + 1];
            i += 2;
            FragLik fl{};
            fl.is_rev_mask = (1u << r1.is_rev) | (1u << r2.is_rev);
            double mll = -1e18;
            for (int h = 0; h < K; ++h) {
                fl.ll[h] = r1.ll[h] + r2.ll[h];
                if (fl.ll[h] > mll) mll = fl.ll[h];
            }
            double pair_mq = std::min<double>({frag_max_cap * 10.0, double(r1.eff_mapq), double(r2.eff_mapq)});
            double p_mis = std::pow(10.0, -0.1 * pair_mq);
            for (int h = 0; h < K; ++h) {
                double diff = std::max(-30.0, fl.ll[h] - mll);
                fl.ll[h] = std::log10((1.0 - p_mis) * std::pow(10.0, diff) + p_mis);
            }
            frags.push_back(fl);
        } else {
            const auto& r1 = read_liks[i];
            ++i;
            FragLik fl{};
            fl.is_rev_mask = (1u << r1.is_rev);
            for (int h = 0; h < K; ++h) fl.ll[h] = r1.ll[h];
            frags.push_back(fl);
        }
    }

    const int n_frags = static_cast<int>(frags.size());
    if (n_frags < 2) return;

    // 4. Evaluate Diploid Genotype Posteriors over all pairs 0 <= a <= b < K
    int max_hrun = 1, str_per = 1, str_bp = 1;
    ref.repeat_context((win.beg + win.end) / 2, max_hrun, str_per, str_bp);
    const bool is_repeat = (max_hrun >= 6 || str_bp >= 8);

    std::vector<bool> hap_has_indel(K, false);
    for (int h = 1; h < K; ++h) {
        hap_has_indel[h] = (core_haps[h].size() != p_ref.size());
    }

    double lin_ll[12];  // precomputed 10^ll per fragment in loop
    struct DiploidGt {
        int a, b;
        double prior;
        double ll;
    };
    std::vector<DiploidGt> gts;
    gts.reserve(K * (K + 1) / 2);

    for (int a = 0; a < K; ++a) {
        for (int b = a; b < K; ++b) {
            double pr = 0.0;
            if (a == 0 && b == 0) {
                pr = 0.0;
            } else if (a == 0) {
                pr = hap_has_indel[b] ? -3.4 : -3.0;
                if (hap_has_indel[b] && platform == Platform::ONT && max_hrun >= 6) {
                    pr -= 0.15 * std::min(10, max_hrun - 5);
                }
            } else if (a == b) {
                pr = hap_has_indel[a] ? -3.7 : -3.3;
                if (hap_has_indel[a] && platform == Platform::ONT && max_hrun >= 6) {
                    pr -= 0.15 * std::min(10, max_hrun - 5);
                }
            } else {
                // Compound het (1/2): more frequent in polymorphic STRs/homopolymers!
                pr = is_repeat ? -4.2 : -5.6;
                if ((hap_has_indel[a] || hap_has_indel[b]) && platform == Platform::ONT && max_hrun >= 6) {
                    pr -= 0.15 * std::min(10, max_hrun - 5);
                }
            }
            gts.push_back({a, b, pr, 0.0});
        }
    }

    constexpr double ref_bias_eps = 0.0014;

    for (const auto& f : frags) {
        for (int h = 0; h < K; ++h) {
            lin_ll[h] = std::pow(10.0, f.ll[h]);
        }
        for (auto& g : gts) {
            if (g.a > 0 && g.a == g.b) {
                // Homozygous alt: incorporate small paralogous reference-alignment mixture
                double p = (1.0 - ref_bias_eps) * lin_ll[g.a] + ref_bias_eps * lin_ll[0];
                g.ll += std::log10(std::max(1e-30, p));
            } else if (g.a > 0 && g.b > 0 && g.a != g.b) {
                double p = (1.0 - ref_bias_eps) * 0.5 * (lin_ll[g.a] + lin_ll[g.b]) + ref_bias_eps * lin_ll[0];
                g.ll += std::log10(std::max(1e-30, p));
            } else {
                g.ll += std::log10(std::max(1e-30, 0.5 * (lin_ll[g.a] + lin_ll[g.b])));
            }
        }
    }

    int best_idx = 0;
    double best_post = gts[0].ll + gts[0].prior;
    double second_post = -1e18;
    for (size_t gi = 1; gi < gts.size(); ++gi) {
        double post = gts[gi].ll + gts[gi].prior;
        if (post > best_post) {
            second_post = best_post;
            best_post = post;
            best_idx = static_cast<int>(gi);
        } else if (post > second_post) {
            second_post = post;
        }
    }

    if (best_idx == 0) return;  // 0/0 reference wins

    const int best_a = gts[best_idx].a;
    const int best_b = gts[best_idx].b;
    const double ref_post = gts[0].ll + gts[0].prior;
    const double qual = 10.0 * (best_post - ref_post);
    const int gq = static_cast<int>(std::round(10.0 * (best_post - second_post)));

    double min_qual = 14.5;
    if (platform == Platform::ONT && (hap_has_indel[best_a] || hap_has_indel[best_b]) && max_hrun >= 6) {
        min_qual = 20.0;
    }
    if (qual < min_qual) return;

    // Count fragment assignments and strand support for winning alleles
    int cnt_ref = 0, cnt_a = 0, cnt_b = 0;
    int ref_fwd = 0, ref_rev = 0, alt_fwd = 0, alt_rev = 0;
    int strong_alt_frags = 0;

    for (const auto& f : frags) {
        double l0 = f.ll[0];
        double la = (best_a > 0) ? f.ll[best_a] : -1e9;
        double lb = (best_b > 0 && best_b != best_a) ? f.ll[best_b] : -1e9;
        double best_alt_l = std::max(la, lb);

        if (best_alt_l > l0 + 0.25) {
            ++strong_alt_frags;
            if (best_a > 0 && (best_b == best_a || la >= lb)) ++cnt_a;
            else ++cnt_b;
            if (f.is_rev_mask & 1u) ++alt_fwd;
            if (f.is_rev_mask & 2u) ++alt_rev;
        } else {
            ++cnt_ref;
            if (f.is_rev_mask & 1u) ++ref_fwd;
            if (f.is_rev_mask & 2u) ++ref_rev;
        }
    }

    if (strong_alt_frags < 2) return;
    // For compound het 1/2, verify BOTH alt haplotypes have >= 2 fragments AND balanced minor ratio (>= 20%),
    // preventing 1/1 homopolymers with 10-15% stutter reads from splitting into false 1/2 calls!
    int final_a = best_a;
    int final_b = best_b;
    if (final_a > 0 && final_b > 0 && final_a != final_b) {
        int min_minor = std::max(2, static_cast<int>(std::ceil(0.20 * (cnt_a + cnt_b))));
        if (cnt_a < min_minor || cnt_b < min_minor) {
            int pick_h = (cnt_a >= cnt_b) ? final_a : final_b;
            double post_01 = -1e18, post_11 = -1e18;
            for (const auto& g : gts) {
                if (g.a == 0 && g.b == pick_h) post_01 = g.ll + g.prior;
                if (g.a == pick_h && g.b == pick_h) post_11 = g.ll + g.prior;
            }
            if (std::max(post_01, post_11) <= ref_post + 1.45) return;
            if (post_11 >= post_01) { final_a = pick_h; final_b = pick_h; }
            else                    { final_a = 0;      final_b = pick_h; }
        }
    }

    // Strand-bias filter for systematic single-strand sequencing errors (never triggers at low depth!)
    if ((alt_fwd == 0 || alt_rev == 0) && (ref_fwd >= 4 && ref_rev >= 4) && strong_alt_frags >= 5) {
        double fs = fisher_strand_phred(ref_fwd, ref_rev, alt_fwd, alt_rev);
        if (fs > 38.0 && (qual / strong_alt_frags) < 25.0) {
            return;
        }
    }

    emit_diploid_haplotype_calls(
        ref.seq,
        hap_start,
        prep_haps[0].seq,
        prep_haps[final_a].seq,
        prep_haps[final_b].seq,
        sub_start,
        sub_end,
        qual,
        gq,
        n_frags,
        cnt_ref,
        (final_a == final_b) ? (cnt_a + cnt_b) : ((final_a == 0) ? 0 : cnt_a),
        (final_a == final_b) ? 0 : ((final_a == 0) ? (cnt_a + cnt_b) : cnt_b),
        out_calls
    );
}

// Evaluate sub-region [sub_start, sub_end) combining fast calibrated isolated-SNV calling
// with full active-window haplotype assembly + Pair-HMM realignment!
inline void call_subregion_v2(
    const ReferenceContig& ref,
    const CalibratedErrorModel& model,
    const std::vector<BamRead>& window_reads,
    size_t read_idx_begin,
    size_t read_idx_end,
    int32_t sub_start,
    int32_t sub_end,
    std::vector<VcfCall>& out_calls
) {
    const Platform platform = model.platform;
    const int32_t chr_len = static_cast<int32_t>(ref.seq.size());
    constexpr int32_t SCAN_PAD = 65;
    const int32_t scan_beg = std::max(0, sub_start - SCAN_PAD);
    const int32_t scan_end = std::min(chr_len, sub_end + SCAN_PAD);
    const int32_t scan_len = scan_end - scan_beg;
    if (scan_len <= 0) return;

    // Pre-filter overlapping reads and cache quality assessments
    std::vector<size_t> local_reads;
    std::vector<ReadQualityFilter> local_rq;
    local_reads.reserve(read_idx_end - read_idx_begin);

    // Maintain a parallelrq vector indexed by window_reads index only for local_reads?
    // Even simpler: store local_reads + local_rq of same length `M`!
    for (size_t ri = read_idx_begin; ri < read_idx_end; ++ri) {
        const BamRead& rd = window_reads[ri];
        if (rd.end <= scan_beg - 80 || rd.pos >= scan_end + 80) continue;
        ReadQualityFilter rq = assess_read_quality(ref, platform, rd);
        if (!rq.keep) continue;
        local_reads.push_back(ri);
        local_rq.push_back(rq);
    }
    if (local_reads.empty()) return;
    // Cap extreme pericentromeric satellite pileups (>200x across 25kb) deterministically
    if (local_reads.size() > 35000) {
        std::vector<size_t> sub_lr;
        std::vector<ReadQualityFilter> sub_rq;
        sub_lr.reserve(35000);
        sub_rq.reserve(35000);
        double step = static_cast<double>(local_reads.size()) / 35000.0;
        for (size_t k = 0; k < 35000; ++k) {
            size_t idx = std::min(local_reads.size() - 1, static_cast<size_t>(k * step));
            sub_lr.push_back(local_reads[idx]);
            sub_rq.push_back(local_rq[idx]);
        }
        local_reads.swap(sub_lr);
        local_rq.swap(sub_rq);
    }

    // Per-position lightweight summary across [scan_beg, scan_end)
    struct SitePile {
        uint16_t dp_pos_mq = 0;
        uint16_t dp_mq10 = 0;
        uint16_t dp_mq0 = 0;
        uint16_t alt_cnt[4] = {0, 0, 0, 0};
        uint16_t clip_breaks = 0;
    };
    std::vector<SitePile> site_piles(scan_len);

    // Indel candidates keyed by norm_pos -> string("+INS" or "-LEN") -> count
    std::unordered_map<int32_t, std::map<std::string, int>> indel_counts;

    for (size_t li = 0; li < local_reads.size(); ++li) {
        const BamRead& rd = window_reads[local_reads[li]];
        const ReadQualityFilter& rq = local_rq[li];
        const int32_t l_seq = static_cast<int32_t>(rd.seq.size());

        // Record Illumina high-quality soft-clip breakpoints (down to >=3bp so 1 CIGAR indel + 1 short clip triggers!)
        if (platform == Platform::ILLUMINA && !rq.is_mapq0) {
            if (rd.soft_left >= 3 && rd.soft_left <= 70 && rd.pos >= scan_beg && rd.pos < scan_end) {
                int qsum = 0;
                for (uint32_t q = 0; q < rd.soft_left; ++q) qsum += rd.qual[q];
                if (qsum >= 23 * static_cast<int>(rd.soft_left)) {
                    site_piles[rd.pos - scan_beg].clip_breaks++;
                }
            }
            if (rd.soft_right >= 3 && rd.soft_right <= 70 && rd.end >= scan_beg && rd.end < scan_end) {
                int qsum = 0;
                for (int32_t q = l_seq - static_cast<int32_t>(rd.soft_right); q < l_seq; ++q) qsum += rd.qual[q];
                if (qsum >= 23 * static_cast<int>(rd.soft_right)) {
                    site_piles[rd.end - scan_beg].clip_breaks++;
                }
            }
        }

        const int clip_guard_l = (rd.clip_left >= 12) ? ((platform == Platform::ILLUMINA) ? 8 : 22) : ((rd.clip_left > 0) ? 4 : 0);
        const int clip_guard_r = (rd.clip_right >= 12) ? ((platform == Platform::ILLUMINA) ? 8 : 22) : ((rd.clip_right > 0) ? 4 : 0);

        int32_t r = rd.pos, q = 0;
        size_t ci = 0;
        if (!rd.checkpoints.empty() && r < scan_beg - 2048) {
            size_t lo = 0, hi = rd.checkpoints.size();
            while (lo + 1 < hi) {
                size_t mid = (lo + hi) >> 1;
                if (rd.checkpoints[mid].ref_pos <= scan_beg - 512) lo = mid;
                else hi = mid;
            }
            r = rd.checkpoints[lo].ref_pos;
            q = rd.checkpoints[lo].qry_pos;
            ci = rd.checkpoints[lo].cig_idx;
        }

        for (; ci < rd.cigar.size(); ++ci) {
            if (r >= scan_end + 80) break;
            uint32_t c = rd.cigar[ci];
            uint32_t op = c & 0xFu;
            int32_t len = static_cast<int32_t>(c >> 4);

            if (op == 0 || op == 7 || op == 8) {
                if (r + len > scan_beg && r < scan_end) {
                    int32_t s_off = std::max(0, scan_beg - r);
                    int32_t e_off = std::min(len, scan_end - r);
                    for (int32_t k = s_off; k < e_off; ++k) {
                        int32_t rp = r + k;
                        int32_t qp = q + k;
                        auto& sp = site_piles[rp - scan_beg];
                        if (rq.is_mapq0) {
                            if (sp.dp_mq0 < 60000) sp.dp_mq0++;
                            continue;  // Do not let MAPQ==0 reads seed false candidates unless segdup
                        }
                        if (sp.dp_pos_mq < 60000) sp.dp_pos_mq++;
                        if (rd.mapq >= 10 && sp.dp_mq10 < 60000) sp.dp_mq10++;
                        if ((rp - rd.pos) < clip_guard_l || (rd.end - 1 - rp) < clip_guard_r) continue;
                        uint8_t bq = rd.qual[qp];
                        if (bq < ((platform == Platform::ONT) ? 10 : 11)) continue;
                        char bch = rd.seq[qp];
                        if (bch != ref.seq[rp]) {
                            int bi = base_to_idx4(bch);
                            if (bi >= 0 && sp.alt_cnt[bi] < 60000) sp.alt_cnt[bi]++;
                        }
                    }
                }
                r += len;
                q += len;
            } else if (op == 1) {
                int32_t anchor = r - 1;
                if (!rq.is_mapq0 && len <= 85 && anchor >= scan_beg - 50 && anchor < scan_end + 50) {
                    bool near_clip = ((r - rd.pos) < clip_guard_l) || ((rd.end - r) < clip_guard_r);
                    if (!near_clip && q + len <= l_seq && anchor >= 0) {
                        int32_t np = anchor;
                        std::string ins_s = rd.seq.substr(q, len);
                        while (np > 0 && ref.seq[np] == ins_s.back() && ref.seq[np] != 'N') {
                            char ch = ins_s.back();
                            ins_s.pop_back();
                            ins_s.insert(ins_s.begin(), ch);
                            --np;
                        }
                        if (np >= scan_beg && np < scan_end) {
                            indel_counts[np]["+" + ins_s]++;
                        }
                    }
                }
                q += len;
            } else if (op == 2) {
                int32_t anchor = r - 1;
                if (!rq.is_mapq0 && len <= 85 && r + len > scan_beg - 50 && anchor < scan_end + 50) {
                    bool near_clip = ((r - rd.pos) < clip_guard_l) || ((rd.end - (r + len)) < clip_guard_r);
                    if (!near_clip && anchor >= 0 && r + len <= chr_len) {
                        int32_t np = anchor;
                        while (np > 0 && ref.seq[np] == ref.seq[np + len] && ref.seq[np] != 'N') {
                            --np;
                        }
                        if (np >= scan_beg && np < scan_end) {
                            indel_counts[np]["-" + std::to_string(len)]++;
                        }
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

    // Rescue MAPQ==0 candidate discovery ONLY inside segmental duplications (few/no MAPQ>=10 reads)!
    bool has_segdup_mq0 = false;
    for (int32_t i = 0; i < scan_len; ++i) {
        if (site_piles[i].dp_mq0 >= 2 && site_piles[i].dp_mq0 >= 2 * site_piles[i].dp_mq10 && site_piles[i].dp_mq10 < 5) {
            has_segdup_mq0 = true;
            break;
        }
    }
    if (has_segdup_mq0) {
        for (size_t li = 0; li < local_reads.size(); ++li) {
            if (!local_rq[li].is_mapq0) continue;
            const BamRead& rd = window_reads[local_reads[li]];
            int32_t r = rd.pos, q = 0;
            for (uint32_t c : rd.cigar) {
                uint32_t op = c & 0xFu;
                int32_t len = static_cast<int32_t>(c >> 4);
                if (op == 0 || op == 7 || op == 8) {
                    if (r + len > scan_beg && r < scan_end) {
                        int32_t s_off = std::max(0, scan_beg - r);
                        int32_t e_off = std::min(len, scan_end - r);
                        for (int32_t k = s_off; k < e_off; ++k) {
                            int32_t rp = r + k;
                            auto& sp = site_piles[rp - scan_beg];
                            if (sp.dp_mq0 >= 2 * sp.dp_mq10 && sp.dp_mq10 < 5 && rd.qual[q + k] >= 20 && rd.seq[q + k] != ref.seq[rp]) {
                                int bi = base_to_idx4(rd.seq[q + k]);
                                if (bi >= 0) sp.alt_cnt[bi]++;
                            }
                        }
                    }
                    r += len; q += len;
                } else if (op == 1) {
                    int32_t np = r - 1;
                    if (np >= scan_beg && np < scan_end && site_piles[np - scan_beg].dp_mq0 >= 2 * site_piles[np - scan_beg].dp_mq10 && site_piles[np - scan_beg].dp_mq10 < 5 && len <= 60) {
                        std::string ins_s = rd.seq.substr(q, len);
                        while (np > 0 && ref.seq[np] == ins_s.back() && ref.seq[np] != 'N') {
                            char ch = ins_s.back(); ins_s.pop_back(); ins_s.insert(ins_s.begin(), ch); --np;
                        }
                        if (np >= scan_beg && np < scan_end) indel_counts[np]["+" + ins_s]++;
                    }
                    q += len;
                } else if (op == 2) {
                    int32_t np = r - 1;
                    if (np >= scan_beg && np < scan_end && site_piles[np - scan_beg].dp_mq0 >= 2 * site_piles[np - scan_beg].dp_mq10 && site_piles[np - scan_beg].dp_mq10 < 5 && len <= 60 && r + len <= chr_len) {
                        while (np > 0 && ref.seq[np] == ref.seq[np + len] && ref.seq[np] != 'N') --np;
                        if (np >= scan_beg && np < scan_end) indel_counts[np]["-" + std::to_string(len)]++;
                    }
                    r += len;
                } else if (op == 3) { r += len; }
                else if (op == 4) { q += len; }
            }
        }
    }

    // Collect candidate triggers across [scan_beg, scan_end)
    std::vector<CandidateVariant> all_snv_cands;
    std::vector<CandidateVariant> all_indel_cands;
    std::vector<int32_t> clip_triggers;

    const double min_snv_af = (platform == Platform::ONT) ? 0.12 : 0.08;

    for (int32_t i = 0; i < scan_len; ++i) {
        int32_t pos0 = scan_beg + i;
        const auto& sp = site_piles[i];
        bool is_segdup_site = (sp.dp_mq0 >= 2 && sp.dp_mq0 >= 2 * sp.dp_mq10 && sp.dp_mq10 < 5);
        int dp = sp.dp_pos_mq + (is_segdup_site ? sp.dp_mq0 : 0);

        // Check soft-clip cluster trigger (within [i-1 .. i+1])
        int cb_sum = sp.clip_breaks;
        if (i > 0) cb_sum += site_piles[i - 1].clip_breaks;
        if (i + 1 < scan_len) cb_sum += site_piles[i + 1].clip_breaks;
        if (sp.clip_breaks >= 1 && cb_sum >= 2) {
            clip_triggers.push_back(pos0);
        }

        if (dp < 2 || ref.seq[pos0] == 'N') continue;
        for (int b = 0; b < 4; ++b) {
            if (sp.alt_cnt[b] >= 2 && static_cast<double>(sp.alt_cnt[b]) >= min_snv_af * dp) {
                all_snv_cands.push_back({
                    pos0, std::string(1, ref.seq[pos0]), std::string(1, IDX4_TO_BASE[b]), sp.alt_cnt[b], false
                });
            }
        }
    }

    for (const auto& kv : indel_counts) {
        int32_t pos0 = kv.first;
        if (pos0 < scan_beg || pos0 >= scan_end || ref.seq[pos0] == 'N') continue;
        const auto& sp = site_piles[pos0 - scan_beg];
        bool is_segdup_site = (sp.dp_mq0 >= 2 && sp.dp_mq0 >= 2 * sp.dp_mq10 && sp.dp_mq10 < 5);
        int dp = std::max(2, sp.dp_pos_mq + (is_segdup_site ? sp.dp_mq0 : 0));
        int hrun = ref.homopolymer_len_around(pos0 + 1);

        // Check if there is ANY high-Q soft-clip breakpoint within +-18bp (rescues 1-read CIGAR + 1 soft-clipped alt read!)
        bool has_near_clip = false;
        if (platform == Platform::ILLUMINA) {
            int32_t c_lo = std::max(scan_beg, pos0 - 18);
            int32_t c_hi = std::min(scan_end - 1, pos0 + 18);
            for (int32_t cp = c_lo; cp <= c_hi; ++cp) {
                if (site_piles[cp - scan_beg].clip_breaks > 0) { has_near_clip = true; break; }
            }
        }

        double min_af = 0.06;
        if (platform == Platform::ILLUMINA) {
            min_af = (hrun <= 7) ? 0.05 : ((hrun <= 11) ? 0.09 : 0.12);
        } else if (platform == Platform::PACBIO) {
            min_af = (hrun <= 5) ? 0.07 : ((hrun <= 9) ? 0.11 : 0.15);
        } else {
            min_af = (hrun <= 3) ? 0.10 : ((hrun <= 6) ? 0.14 : 0.17);
        }

        for (const auto& ik : kv.second) {
            int cnt = ik.second;
            const std::string& key = ik.first;
            int indel_len = (key[0] == '+') ? static_cast<int>(key.size() - 1) : std::atoi(key.c_str() + 1);
            bool allow_low_dp_single = (platform != Platform::ONT && dp <= 14 && (hrun <= 5 || indel_len >= 2));
            if (cnt < 2 && !(cnt == 1 && (has_near_clip || allow_low_dp_single))) continue;
            if (cnt >= 2 && static_cast<double>(cnt) < min_af * dp && !has_near_clip) continue;

            CandidateVariant cv;
            cv.pos0 = pos0;
            cv.count = cnt;
            cv.is_indel = true;
            if (key[0] == '+') {
                cv.ref = ref.seq.substr(pos0, 1);
                cv.alt = cv.ref + key.substr(1);
            } else {
                int dlen = std::atoi(key.c_str() + 1);
                if (pos0 + 1 + dlen > chr_len) continue;
                cv.ref = ref.seq.substr(pos0, 1 + dlen);
                cv.alt = ref.seq.substr(pos0, 1);
            }
            all_indel_cands.push_back(std::move(cv));
        }
    }

    // Build Active Windows around all indels, soft-clip triggers, clustered SNVs, and repeat SNVs!
    std::vector<ActiveWindow> raw_wins;
    for (const auto& ic : all_indel_cands) {
        int32_t wb = ic.pos0;
        int32_t we = ic.pos0 + static_cast<int32_t>(ic.ref.size());
        expand_window_for_repeats(ref, wb, we);
        raw_wins.push_back({wb, we, {ic}, false});
    }
    for (int32_t cp : clip_triggers) {
        int32_t wb = std::max(0, cp - 4);
        int32_t we = std::min(chr_len, cp + 4);
        expand_window_for_repeats(ref, wb, we);
        raw_wins.push_back({wb, we, {}, true});
    }

    // Check which SNVs are clustered (within 25bp of another SNV or indel/clip) or inside repeats
    for (size_t i = 0; i < all_snv_cands.size(); ++i) {
        int32_t p = all_snv_cands[i].pos0;
        bool clustered = false;
        if (i > 0 && p - all_snv_cands[i - 1].pos0 <= 25) clustered = true;
        if (i + 1 < all_snv_cands.size() && all_snv_cands[i + 1].pos0 - p <= 25) clustered = true;
        if (!clustered) {
            int hr = 1, sp = 1, sb = 1;
            ref.repeat_context(p, hr, sp, sb);
            if (hr >= 6 || sb >= 9) clustered = true;
        }
        if (clustered) {
            int32_t wb = p;
            int32_t we = p + 1;
            expand_window_for_repeats(ref, wb, we);
            raw_wins.push_back({wb, we, {all_snv_cands[i]}, false});
        }
    }

    // Sort and merge overlapping/nearby Active Windows (keeping max merged span <= 150bp)
    std::sort(raw_wins.begin(), raw_wins.end(), [](const ActiveWindow& a, const ActiveWindow& b) {
        if (a.beg != b.beg) return a.beg < b.beg;
        return a.end < b.end;
    });

    std::vector<ActiveWindow> active_wins;
    for (auto& w : raw_wins) {
        if (!active_wins.empty() && w.beg <= active_wins.back().end + 26 &&
            (std::max(active_wins.back().end, w.end) - active_wins.back().beg) <= 160) {
            auto& prev = active_wins.back();
            prev.end = std::max(prev.end, w.end);
            prev.has_clip_trigger |= w.has_clip_trigger;
            for (auto& c : w.cands) prev.cands.push_back(std::move(c));
        } else {
            active_wins.push_back(std::move(w));
        }
    }

    // Attach any remaining SNV candidates that fall inside or within 12bp of an ActiveWindow,
    // and separate truly isolated clean SNVs for the fast path!
    std::vector<int32_t> isolated_snv_positions;
    size_t aw_ptr = 0;
    for (const auto& sc : all_snv_cands) {
        while (aw_ptr < active_wins.size() && active_wins[aw_ptr].end + 12 < sc.pos0) {
            ++aw_ptr;
        }
        bool in_aw = false;
        for (size_t k = aw_ptr; k < active_wins.size(); ++k) {
            if (active_wins[k].beg - 12 > sc.pos0) break;
            if (sc.pos0 >= active_wins[k].beg - 12 && sc.pos0 <= active_wins[k].end + 12) {
                active_wins[k].beg = std::min(active_wins[k].beg, sc.pos0);
                active_wins[k].end = std::max(active_wins[k].end, sc.pos0 + 1);
                // Avoid duplicate candidate entry
                bool dup = false;
                for (const auto& ex : active_wins[k].cands) {
                    if (!ex.is_indel && ex.pos0 == sc.pos0 && ex.alt == sc.alt) { dup = true; break; }
                }
                if (!dup) active_wins[k].cands.push_back(sc);
                in_aw = true;
                break;
            }
        }
        if (!in_aw && sc.pos0 >= sub_start && sc.pos0 < sub_end) {
            if (isolated_snv_positions.empty() || isolated_snv_positions.back() != sc.pos0) {
                isolated_snv_positions.push_back(sc.pos0);
            }
        }
    }

    // Re-merge active windows in case attaching SNVs caused two windows to touch
    if (active_wins.size() >= 2) {
        std::vector<ActiveWindow> merged_aw;
        merged_aw.push_back(std::move(active_wins[0]));
        for (size_t i = 1; i < active_wins.size(); ++i) {
            if (active_wins[i].beg <= merged_aw.back().end + 8 &&
                (std::max(merged_aw.back().end, active_wins[i].end) - merged_aw.back().beg) <= 170) {
                auto& prev = merged_aw.back();
                prev.end = std::max(prev.end, active_wins[i].end);
                prev.has_clip_trigger |= active_wins[i].has_clip_trigger;
                for (auto& c : active_wins[i].cands) prev.cands.push_back(std::move(c));
            } else {
                merged_aw.push_back(std::move(active_wins[i]));
            }
        }
        active_wins.swap(merged_aw);
    }

    // Evaluate Active Windows with Pair-HMM haplotype realignment (zero BamRead copies!)
    PairHmmScratch hmm_scratch;
    std::vector<size_t> win_lidxs;
    win_lidxs.reserve(256);

    for (const auto& aw : active_wins) {
        if (aw.end < sub_start - 20 || aw.beg >= sub_end + 20) continue;
        win_lidxs.clear();
        for (size_t li = 0; li < local_reads.size(); ++li) {
            const BamRead& rd = window_reads[local_reads[li]];
            if (rd.pos >= aw.end + 70) break;  // coordinate-sorted!
            if (rd.end <= aw.beg - 70) continue;
            win_lidxs.push_back(li);
        }
        if (win_lidxs.size() > 160) {
            std::vector<size_t> ds;
            ds.reserve(160);
            double step = static_cast<double>(win_lidxs.size()) / 160.0;
            for (size_t k = 0; k < 160; ++k) {
                ds.push_back(win_lidxs[std::min(win_lidxs.size() - 1, static_cast<size_t>(k * step))]);
            }
            win_lidxs.swap(ds);
        }
        if (win_lidxs.size() >= 2) {
            call_active_window_pairhmm(
                ref, model, window_reads, local_reads, local_rq, win_lidxs,
                aw, sub_start, sub_end, hmm_scratch, out_calls
            );
        }
    }

    // Fast calibrated Bayesian genotyping for clean isolated SNVs (not near indels, repeats, or clusters)
    if (!isolated_snv_positions.empty()) {
        struct SnvBaseObs {
            uint64_t qname;
            uint8_t bi;
            uint8_t qual;
            uint8_t eff_mapq;
            uint8_t is_rev;
            uint8_t is_mq0;
        };
        std::vector<std::vector<SnvBaseObs>> iso_obs(isolated_snv_positions.size());

        for (size_t li = 0; li < local_reads.size(); ++li) {
            const BamRead& rd = window_reads[local_reads[li]];
            // Binary search isolated_snv_positions overlapping [rd.pos, rd.end)
            auto it0 = std::lower_bound(isolated_snv_positions.begin(), isolated_snv_positions.end(), rd.pos);
            if (it0 == isolated_snv_positions.end() || *it0 >= rd.end) continue;

            const ReadQualityFilter& rq = local_rq[li];
            const int clip_guard_l = (rd.clip_left >= 12) ? ((platform == Platform::ILLUMINA) ? 8 : 22) : ((rd.clip_left > 0) ? 4 : 0);
            const int clip_guard_r = (rd.clip_right >= 12) ? ((platform == Platform::ILLUMINA) ? 8 : 22) : ((rd.clip_right > 0) ? 4 : 0);

            for (auto it = it0; it != isolated_snv_positions.end() && *it < rd.end; ++it) {
                int32_t tp = *it;
                if ((tp - rd.pos) < clip_guard_l || (rd.end - 1 - tp) < clip_guard_r) continue;
                int32_t q_off = ref_to_query_offset(rd, tp, false);
                if (q_off < 0 || q_off >= static_cast<int32_t>(rd.seq.size())) continue;
                // Ensure tp is aligned to M/=/X, not inside a deletion!
                int32_t q_next = ref_to_query_offset(rd, tp + 1, false);
                if (q_next == q_off) continue;  // tp was deleted in this read

                int bi = base_to_idx4(rd.seq[q_off]);
                if (bi < 0) continue;
                uint8_t bq = rd.qual[q_off];
                if (bq < 8) continue;
                size_t s_idx = static_cast<size_t>(it - isolated_snv_positions.begin());
                iso_obs[s_idx].push_back({
                    rd.qname_hash, static_cast<uint8_t>(bi), bq, rq.eff_mapq, rd.is_rev, static_cast<uint8_t>(rq.is_mapq0 ? 1 : 0)
                });
            }
        }

        for (size_t si = 0; si < isolated_snv_positions.size(); ++si) {
            int32_t pos0 = isolated_snv_positions[si];
            int ref_bi = base_to_idx4(ref.seq[pos0]);
            if (ref_bi < 0) continue;

            auto& obs = iso_obs[si];
            int n_mq0 = 0, n_mq10 = 0;
            for (const auto& o : obs) {
                if (o.is_mq0) ++n_mq0;
                else if (o.eff_mapq >= 10) ++n_mq10;
            }
            bool allow_mq0 = (n_mq0 >= 2 && n_mq0 >= 2 * n_mq10 && n_mq10 < 5);

            std::sort(obs.begin(), obs.end(), [](const SnvBaseObs& a, const SnvBaseObs& b) {
                return a.qname < b.qname;
            });

            struct IsoFrag { uint8_t bi; uint8_t max_bq; double p_err; uint8_t rev_mask; };
            std::vector<IsoFrag> frags;
            frags.reserve(obs.size());
            const double min_frag_pe = (platform == Platform::ONT) ? 2.5e-3 : 1.5e-4;

            for (size_t i = 0; i < obs.size(); ) {
                if (!allow_mq0 && obs[i].is_mq0) { ++i; continue; }
                if (platform == Platform::ILLUMINA && i + 1 < obs.size() && obs[i].qname == obs[i + 1].qname) {
                    const auto& a = obs[i];
                    const auto& b = obs[i + 1];
                    i += 2;
                    if (!allow_mq0 && b.is_mq0) {
                        double pe_b = model.sub_prob[std::min<uint8_t>(93, a.qual)];
                        double pe_m = std::pow(10.0, -0.1 * a.eff_mapq);
                        frags.push_back({a.bi, a.qual, std::clamp(pe_b + pe_m, min_frag_pe, 0.35), static_cast<uint8_t>(1u << a.is_rev)});
                        continue;
                    }
                    if (a.bi == b.bi) {
                        double pe_b = std::min(model.sub_prob[std::min<uint8_t>(93, a.qual)],
                                               model.sub_prob[std::min<uint8_t>(93, b.qual)]) * 0.5;
                        double pe_m = std::pow(10.0, -0.1 * std::min(a.eff_mapq, b.eff_mapq));
                        frags.push_back({a.bi, std::max(a.qual, b.qual), std::clamp(pe_b + pe_m, min_frag_pe, 0.35),
                                         static_cast<uint8_t>((1u << a.is_rev) | (1u << b.is_rev))});
                    } else {
                        int dq = std::abs(int(a.qual) - int(b.qual));
                        if (dq < 10) continue;
                        const auto& pick = (a.qual >= b.qual) ? a : b;
                        double pe = std::clamp(std::pow(10.0, -0.1 * std::min<int>(dq, std::min(a.eff_mapq, b.eff_mapq))), 1e-3, 0.35);
                        frags.push_back({pick.bi, static_cast<uint8_t>(dq), pe, static_cast<uint8_t>(1u << pick.is_rev)});
                    }
                } else {
                    const auto& a = obs[i++];
                    double pe_b = model.sub_prob[std::min<uint8_t>(93, a.qual)];
                    double pe_m = std::pow(10.0, -0.1 * a.eff_mapq);
                    frags.push_back({a.bi, a.qual, std::clamp(pe_b + pe_m, min_frag_pe, 0.35), static_cast<uint8_t>(1u << a.is_rev)});
                }
            }

            if (frags.size() < 2) continue;
            int cnts[4] = {0, 0, 0, 0};
            uint8_t max_bq[4] = {0, 0, 0, 0};
            for (const auto& f : frags) {
                cnts[f.bi]++;
                if (f.max_bq > max_bq[f.bi]) max_bq[f.bi] = f.max_bq;
            }

            int a1 = -1, a2 = -1;
            for (int b = 0; b < 4; ++b) {
                if (b == ref_bi) continue;
                if (platform != Platform::ONT && max_bq[b] < 20) continue;
                if (a1 < 0 || cnts[b] > cnts[a1]) { a2 = a1; a1 = b; }
                else if (a2 < 0 || cnts[b] > cnts[a2]) { a2 = b; }
            }
            if (a1 < 0 || cnts[a1] < 2) continue;

            int als[3] = {ref_bi, a1, a2};
            int n_al = (a2 >= 0 && cnts[a2] >= 2) ? 3 : 2;
            struct GtS { int g0, g1; double pr; double ll; };
            std::vector<GtS> gts = {{0, 0, 0.0, 0.0}, {0, 1, -3.0, 0.0}, {1, 1, -3.3, 0.0}};
            if (n_al == 3) {
                gts.push_back({0, 2, -3.0, 0.0});
                gts.push_back({1, 2, -5.6, 0.0});
                gts.push_back({2, 2, -3.3, 0.0});
            }

            constexpr double ref_bias_eps = 0.0014;
            for (const auto& f : frags) {
                double pm = 1.0 - f.p_err;
                double pmis = f.p_err * (1.0 / 3.0);
                double p_ref_al = (f.bi == als[0]) ? pm : pmis;
                for (auto& g : gts) {
                    double p0 = (f.bi == als[g.g0]) ? pm : pmis;
                    double p1 = (f.bi == als[g.g1]) ? pm : pmis;
                    if (g.g0 > 0 && g.g1 > 0) {
                        double p_hom = 0.5 * (p0 + p1);
                        g.ll += std::log10((1.0 - ref_bias_eps) * p_hom + ref_bias_eps * p_ref_al);
                    } else {
                        g.ll += std::log10(0.5 * (p0 + p1));
                    }
                }
            }

            int best_g = 0;
            double best_p = gts[0].ll + gts[0].pr;
            double sec_p = -1e18;
            for (size_t gi = 1; gi < gts.size(); ++gi) {
                double p = gts[gi].ll + gts[gi].pr;
                if (p > best_p) { sec_p = best_p; best_p = p; best_g = static_cast<int>(gi); }
                else if (p > sec_p) { sec_p = p; }
            }
            if (best_g == 0) continue;

            double qual = 10.0 * (best_p - (gts[0].ll + gts[0].pr));
            if (qual < 14.5) continue;

            // Strand bias check on high-depth systematic single-strand errors
            int rf = 0, rr = 0, af = 0, ar = 0;
            for (const auto& f : frags) {
                if (f.bi == ref_bi) {
                    if (f.rev_mask & 1u) ++rf;
                    if (f.rev_mask & 2u) ++rr;
                } else if (f.bi == a1 || f.bi == a2) {
                    if (f.rev_mask & 1u) ++af;
                    if (f.rev_mask & 2u) ++ar;
                }
            }
            int alt_tot = cnts[a1] + ((n_al == 3 && gts[best_g].g1 == 2) ? cnts[a2] : 0);
            if ((af == 0 || ar == 0) && rf >= 4 && rr >= 4 && alt_tot >= 5) {
                double fs = fisher_strand_phred(rf, rr, af, ar);
                if (fs > 38.0 && (qual / alt_tot) < 22.0) continue;
            }

            VcfCall vc;
            vc.pos0 = pos0;
            vc.ref = std::string(1, ref.seq[pos0]);
            vc.qual = qual;
            vc.gq = static_cast<int>(std::round(10.0 * (best_p - sec_p)));
            vc.dp = static_cast<int>(frags.size());

            int g0 = gts[best_g].g0, g1 = gts[best_g].g1;
            if (g0 <= 1 && g1 <= 1) {
                vc.alts = {std::string(1, IDX4_TO_BASE[a1])};
                vc.gt0 = g0; vc.gt1 = g1;
                vc.ad = {cnts[ref_bi], cnts[a1]};
            } else if ((g0 == 0 && g1 == 2) || (g0 == 2 && g1 == 2)) {
                vc.alts = {std::string(1, IDX4_TO_BASE[a2])};
                vc.gt0 = (g0 == 2) ? 1 : 0; vc.gt1 = 1;
                vc.ad = {cnts[ref_bi], cnts[a2]};
            } else {
                vc.alts = {std::string(1, IDX4_TO_BASE[a1]), std::string(1, IDX4_TO_BASE[a2])};
                vc.gt0 = 1; vc.gt1 = 2;
                vc.ad = {cnts[ref_bi], cnts[a1], cnts[a2]};
            }
            out_calls.push_back(std::move(vc));
        }
    }
}

}  // namespace latticevc
