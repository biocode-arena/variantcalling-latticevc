#pragma once
#include "error_model.hpp"
#include "vcf.hpp"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <string>
#include <string_view>
#include <vector>

namespace latticevc {

struct PreparedHaplotype {
    std::string seq;
    std::vector<double> p_mm;
    std::vector<double> p_ins_open;
    std::vector<double> p_del_open;
    std::vector<double> eq_mask[4];
    bool has_any_n = false;
    double p_gap_ext = 0.22;
    double p_gap_close = 0.78;

    void prepare(std::string s, const CalibratedErrorModel& model) {
        seq = std::move(s);
        const int n = static_cast<int>(seq.size());
        p_mm.resize(n);
        p_ins_open.resize(n);
        p_del_open.resize(n);
        for (int b = 0; b < 4; ++b) eq_mask[b].assign(n, 0.0);
        has_any_n = false;
        for (int t = 0; t < n; ++t) {
            switch (seq[t]) {
                case 'A': eq_mask[0][t] = 1.0; break;
                case 'C': eq_mask[1][t] = 1.0; break;
                case 'G': eq_mask[2][t] = 1.0; break;
                case 'T': eq_mask[3][t] = 1.0; break;
                default:  has_any_n = true; break;
            }
        }
        p_gap_ext = model.gap_extend;
        p_gap_close = 1.0 - p_gap_ext;

        int j = 0;
        while (j < n) {
            int k = j + 1;
            while (k < n && seq[k] == seq[j]) ++k;
            int hlen = std::min(32, k - j);
            double pio = model.ins_open[hlen];
            double pdo = model.del_open[hlen];
            for (int t = j; t < k; ++t) {
                p_ins_open[t] = pio;
                p_del_open[t] = pdo;
            }
            j = k;
        }

        // Mild STR slippage boost strictly for non-homopolymer tandem repeats (primitive period 2..5, >= 3 copies)
        std::vector<uint8_t> boosted(n, 0);
        for (int per = 2; per <= 5; ++per) {
            for (int pos = 0; pos + 3 * per <= n; ++pos) {
                // Skip pure homopolymers (already modeled by calibrated homopolymer run length!)
                bool all_same = true;
                for (int u = 1; u < per; ++u) {
                    if (seq[pos + u] != seq[pos]) { all_same = false; break; }
                }
                if (all_same) continue;

                bool match = true;
                for (int u = 0; u < 2 * per; ++u) {
                    if (seq[pos + u] != seq[pos + per + u]) { match = false; break; }
                }
                if (match) {
                    int end = pos + 3 * per;
                    while (end < n && seq[end] == seq[end - per]) ++end;
                    double boost = (model.platform == Platform::ONT) ? 2.2 : 3.0;
                    for (int t = pos; t < end; ++t) {
                        if (!boosted[t]) {
                            p_ins_open[t] = std::min(0.012, p_ins_open[t] * boost);
                            p_del_open[t] = std::min(0.012, p_del_open[t] * boost);
                            boosted[t] = 1;
                        }
                    }
                    pos = end - 1;
                }
            }
        }

        for (int t = 0; t < n; ++t) {
            p_mm[t] = std::max(0.50, 1.0 - p_ins_open[t] - p_del_open[t]);
        }
    }
};

struct PairHmmScratch {
    std::vector<double> M_prev, M_cur;
    std::vector<double> I_prev, I_cur;
    std::vector<double> D_prev, D_cur;
};

// Fast double-domain Forward Pair-HMM with free entry on H and max-exit on H.
// Vectorizable inner M/I loop (zero horizontal dependency across j) + scalar D scan.
inline double compute_read_haplotype_log10_ll(
    std::string_view read_seq,
    const uint8_t* read_qual,
    const PreparedHaplotype& hap,
    const CalibratedErrorModel& model,
    PairHmmScratch& sc
) {
    const int m = static_cast<int>(read_seq.size());
    const int n = static_cast<int>(hap.seq.size());
    if (m == 0 || n == 0) return 0.0;

    if (static_cast<int>(sc.M_prev.size()) < n + 1) {
        int cap = n + 64;
        sc.M_prev.resize(cap);
        sc.M_cur.resize(cap);
        sc.I_prev.resize(cap);
        sc.I_cur.resize(cap);
        sc.D_prev.resize(cap);
        sc.D_cur.resize(cap);
    }

    static const double INIT_SCALE = std::ldexp(1.0, 700);
    static const double LOG10_INIT_SCALE = 700.0 * 0.30102999566398119521;
    static const double RENORM_UP = std::ldexp(1.0, 512);
    static const double RENORM_THRESH = std::ldexp(1.0, -512);
    static const double LOG10_RENORM = 512.0 * 0.30102999566398119521;

    double* __restrict__ M_p = sc.M_prev.data();
    double* __restrict__ M_c = sc.M_cur.data();
    double* __restrict__ I_p = sc.I_prev.data();
    double* __restrict__ I_c = sc.I_cur.data();
    double* __restrict__ D_p = sc.D_prev.data();
    double* __restrict__ D_c = sc.D_cur.data();

    const char* __restrict__ h_seq = hap.seq.data();
    const double* __restrict__ p_mm = hap.p_mm.data();
    const double* __restrict__ p_io = hap.p_ins_open.data();
    const double* __restrict__ p_do = hap.p_del_open.data();
    const double p_ge = hap.p_gap_ext;
    const double p_gc = hap.p_gap_close;

    // Row i = 1: free entry anywhere on H[1..n]
    {
        const char rb = read_seq[0];
        const uint8_t rq = std::min<uint8_t>(93, read_qual[0]);
        const double pe = model.sub_prob[rq];
        const double pm = 1.0 - pe;
        const double pmis = pe * (1.0 / 3.0);

        M_p[0] = 0.0;
        I_p[0] = 0.0;
        D_p[0] = 0.0;
        for (int j = 1; j <= n; ++j) {
            const char hb = h_seq[j - 1];
            const double emit_m = (rb == hb) ? pm : ((rb == 'N' || hb == 'N') ? 0.25 : pmis);
            M_p[j] = INIT_SCALE * emit_m;
            I_p[j] = 0.0;
        }
        double d_run = 0.0;
        for (int j = 1; j <= n; ++j) {
            d_run = p_do[j - 1] * M_p[j - 1] + p_ge * d_run;
            D_p[j] = d_run;
        }
    }

    int renorm_cnt = 0;

    for (int i = 2; i <= m; ++i) {
        const char rb = read_seq[i - 1];
        const uint8_t rq = std::min<uint8_t>(93, read_qual[i - 1]);
        const double pe = model.sub_prob[rq];
        const double pm = 1.0 - pe;
        const double pmis = pe * (1.0 / 3.0);

        M_c[0] = 0.0;
        I_c[0] = 0.0;
        D_c[0] = 0.0;

        int rb_idx = -1;
        switch (rb) {
            case 'A': rb_idx = 0; break;
            case 'C': rb_idx = 1; break;
            case 'G': rb_idx = 2; break;
            case 'T': rb_idx = 3; break;
            default:  break;
        }

        // Pass 1: M_c[1..n] and I_c[1..n] — branchless FMA AVX2 vectorizable loop!
        if (!hap.has_any_n && rb_idx >= 0) {
            const double* __restrict__ eq = hap.eq_mask[rb_idx].data();
            const double dm = pm - pmis;
            for (int j = 1; j <= n; ++j) {
                const double m_eq = eq[j - 1];
                const double emit_m = pmis + m_eq * dm;
                const double emit_i = 0.10 + m_eq * 0.60;
                const double trans_m = p_mm[j - 1] * M_p[j - 1] + p_gc * (I_p[j - 1] + D_p[j - 1]);
                M_c[j] = emit_m * trans_m;
                I_c[j] = emit_i * (p_io[j - 1] * M_p[j] + p_ge * I_p[j]);
            }
        } else {
            for (int j = 1; j <= n; ++j) {
                const char hb = h_seq[j - 1];
                const double emit_m = (rb == hb) ? pm : ((rb == 'N' || hb == 'N') ? 0.25 : pmis);
                const double emit_i = (rb == hb) ? 0.70 : ((rb == 'N') ? 0.25 : 0.10);
                const double trans_m = p_mm[j - 1] * M_p[j - 1] + p_gc * (I_p[j - 1] + D_p[j - 1]);
                M_c[j] = emit_m * trans_m;
                I_c[j] = emit_i * (p_io[j - 1] * M_p[j] + p_ge * I_p[j]);
            }
        }

        // Pass 2: D_c[1..n] scalar prefix scan; check row_max every 16 rows (238+ bits above IEEE-754 underflow)
        double d_run = 0.0;
        if ((i & 15) == 0 || i == m) {
            double row_max = 0.0;
            for (int j = 1; j <= n; ++j) {
                d_run = p_do[j - 1] * M_c[j - 1] + p_ge * d_run;
                D_c[j] = d_run;
                if (M_c[j] > row_max) row_max = M_c[j];
            }
            if (row_max > 0.0 && row_max < RENORM_THRESH) {
                for (int j = 1; j <= n; ++j) {
                    M_c[j] *= RENORM_UP;
                    I_c[j] *= RENORM_UP;
                    D_c[j] *= RENORM_UP;
                }
                ++renorm_cnt;
            }
        } else {
            for (int j = 1; j <= n; ++j) {
                d_run = p_do[j - 1] * M_c[j - 1] + p_ge * d_run;
                D_c[j] = d_run;
            }
        }

        std::swap(M_p, M_c);
        std::swap(I_p, I_c);
        std::swap(D_p, D_c);
    }

    double best_end = 0.0;
    for (int j = 1; j <= n; ++j) {
        double v = M_p[j] + I_p[j];
        if (v > best_end) best_end = v;
    }
    if (best_end <= 0.0) return -300.0;
    return std::log10(best_end) - LOG10_INIT_SCALE - renorm_cnt * LOG10_RENORM;
}

// Reference-coordinate edit extracted from aligning a candidate haplotype to ref_seq
struct HapEdit {
    int32_t ref_beg = 0;   // 0-based inclusive on chr20
    int32_t ref_end = 0;   // 0-based exclusive on chr20
    std::string alt;
};

// Global affine-gap Gotoh alignment of H_alt vs H_ref = ref_seq[hap_start .. hap_end)
// to extract normalized minimal variant edits.
inline std::vector<HapEdit> extract_haplotype_edits(
    const std::string& ref_seq,
    int32_t hap_start,
    std::string_view h_ref,
    std::string_view h_alt
) {
    std::vector<HapEdit> edits;
    if (h_ref == h_alt) return edits;

    const int n = static_cast<int>(h_ref.size());
    const int m = static_cast<int>(h_alt.size());
    if (n == 0 || m == 0) return edits;

    // Affine-gap global alignment: Match = 0, Mismatch = -4, GapOpen = -6, GapExt = -1
    constexpr int INF_NEG = -1000000;
    constexpr int MIS = -4;
    constexpr int GO = -6;
    constexpr int GE = -1;

    const int stride = m + 1;
    std::vector<int> M((n + 1) * stride, INF_NEG);
    std::vector<int> I((n + 1) * stride, INF_NEG); // insertion in h_alt (consumes j in h_alt)
    std::vector<int> D((n + 1) * stride, INF_NEG); // deletion in h_alt (consumes i in h_ref)
    // Traceback: bits 0..1 for M predecessor (0=M,1=I,2=D), bit 2 for I pred (0=M,1=I), bit 3 for D pred (0=M,1=D)
    std::vector<uint8_t> tb((n + 1) * stride, 0);

    M[0] = 0;
    for (int j = 1; j <= m; ++j) {
        I[j] = GO + j * GE;
        tb[j] = (j > 1) ? 4 : 0;
    }
    for (int i = 1; i <= n; ++i) {
        D[i * stride] = GO + i * GE;
        tb[i * stride] = (i > 1) ? 8 : 0;
    }

    for (int i = 1; i <= n; ++i) {
        for (int j = 1; j <= m; ++j) {
            int idx = i * stride + j;
            uint8_t t = 0;

            // D[i][j]: skip h_ref[i-1]
            int dm = M[(i - 1) * stride + j] + GO + GE;
            int dd = D[(i - 1) * stride + j] + GE;
            if (dd > dm) { D[idx] = dd; t |= 8; }
            else         { D[idx] = dm; }

            // I[i][j]: insert h_alt[j-1]
            int im = M[i * stride + (j - 1)] + GO + GE;
            int ii = I[i * stride + (j - 1)] + GE;
            if (ii > im) { I[idx] = ii; t |= 4; }
            else         { I[idx] = im; }

            // M[i][j]: align h_ref[i-1] with h_alt[j-1]
            int sub = (h_ref[i - 1] == h_alt[j - 1]) ? 0 : MIS;
            int mm = M[(i - 1) * stride + (j - 1)] + sub;
            int mi = I[(i - 1) * stride + (j - 1)] + sub;
            int md = D[(i - 1) * stride + (j - 1)] + sub;
            int best = mm;
            uint8_t mp = 0;
            if (mi > best) { best = mi; mp = 1; }
            if (md > best) { best = md; mp = 2; }
            M[idx] = best;
            t |= mp;
            tb[idx] = t;
        }
    }

    // Backtrack from (n, m)
    int state = 0;
    int best_final = M[n * stride + m];
    if (I[n * stride + m] > best_final) { best_final = I[n * stride + m]; state = 1; }
    if (D[n * stride + m] > best_final) { best_final = D[n * stride + m]; state = 2; }

    struct Op { char type; int r_idx; int a_idx; }; // 'M', 'X', 'I', 'D'
    std::vector<Op> ops;
    ops.reserve(n + m);
    int i = n, j = m;
    while (i > 0 || j > 0) {
        if (i == 0) state = 1;
        else if (j == 0) state = 2;
        uint8_t t = tb[i * stride + j];
        if (state == 0) {
            int next_s = t & 3;
            char tp = (h_ref[i - 1] == h_alt[j - 1]) ? 'M' : 'X';
            ops.push_back({tp, i - 1, j - 1});
            --i; --j;
            state = next_s;
        } else if (state == 1) {
            int next_s = (t & 4) ? 1 : 0;
            ops.push_back({'I', i, j - 1});
            --j;
            state = next_s;
        } else {
            int next_s = (t & 8) ? 2 : 0;
            ops.push_back({'D', i - 1, j});
            --i;
            state = next_s;
        }
    }
    std::reverse(ops.begin(), ops.end());

    // Group non-'M' operations into lossless RawBlocks on (h_ref, h_alt), normalize each,
    // and if left-normalization causes two blocks on the same haplotype to overlap, merge their
    // raw coordinates on (h_ref, h_alt) and re-normalize so ZERO variants are ever dropped!
    struct RawBlock {
        int r_lo, r_hi;
        int a_lo, a_hi;
        HapEdit norm;
    };
    std::vector<RawBlock> blocks;

    auto make_normalized_block = [&](int r_lo, int r_hi, int a_lo, int a_hi) -> RawBlock {
        VcfCall tmp;
        tmp.pos0 = hap_start + r_lo;
        tmp.ref = std::string(h_ref.substr(r_lo, r_hi - r_lo));
        tmp.alts = {std::string(h_alt.substr(a_lo, a_hi - a_lo))};
        normalize_variant(ref_seq, tmp);
        return RawBlock{
            r_lo, r_hi, a_lo, a_hi,
            HapEdit{tmp.pos0, tmp.pos0 + static_cast<int32_t>(tmp.ref.size()), tmp.alts[0]}
        };
    };

    size_t k = 0;
    while (k < ops.size()) {
        if (ops[k].type == 'M') { ++k; continue; }
        if (ops[k].type == 'X') {
            // Emit each substitution individually first; if an adjacent indel shifts across it,
            // the lossless overlap merger below combines them cleanly!
            int ri = ops[k].r_idx;
            int ai = ops[k].a_idx;
            blocks.push_back(make_normalized_block(ri, ri + 1, ai, ai + 1));
            ++k;
            continue;
        }
        // Contiguous indel run ('I' and/or 'D')
        size_t end_k = k + 1;
        while (end_k < ops.size() && (ops[end_k].type == 'I' || ops[end_k].type == 'D')) {
            ++end_k;
        }
        int r_lo = n, r_hi = 0;
        int a_lo = m, a_hi = 0;
        for (size_t u = k; u < end_k; ++u) {
            if (ops[u].type == 'D') {
                r_lo = std::min(r_lo, ops[u].r_idx);
                r_hi = std::max(r_hi, ops[u].r_idx + 1);
                a_lo = std::min(a_lo, ops[u].a_idx);
                a_hi = std::max(a_hi, ops[u].a_idx);
            } else {
                r_lo = std::min(r_lo, ops[u].r_idx);
                r_hi = std::max(r_hi, ops[u].r_idx);
                a_lo = std::min(a_lo, ops[u].a_idx);
                a_hi = std::max(a_hi, ops[u].a_idx + 1);
            }
        }
        if (r_lo > 0 && a_lo > 0) {
            --r_lo;
            --a_lo;
        } else if (r_hi < n && a_hi < m) {
            ++r_hi;
            ++a_hi;
        }
        blocks.push_back(make_normalized_block(r_lo, r_hi, a_lo, a_hi));
        k = end_k;
    }

    // Lossless iterative merge if any two blocks overlap on normalized reference coordinates
    bool changed = true;
    while (changed && blocks.size() >= 2) {
        changed = false;
        std::vector<RawBlock> next_b;
        next_b.reserve(blocks.size());
        next_b.push_back(blocks[0]);
        for (size_t idx = 1; idx < blocks.size(); ++idx) {
            auto& prev = next_b.back();
            const auto& cur = blocks[idx];
            if (cur.norm.ref_beg < prev.norm.ref_end) {
                int mr_lo = std::min(prev.r_lo, cur.r_lo);
                int mr_hi = std::max(prev.r_hi, cur.r_hi);
                int ma_lo = std::min(prev.a_lo, cur.a_lo);
                int ma_hi = std::max(prev.a_hi, cur.a_hi);
                prev = make_normalized_block(mr_lo, mr_hi, ma_lo, ma_hi);
                changed = true;
            } else {
                next_b.push_back(cur);
            }
        }
        blocks.swap(next_b);
    }

    edits.reserve(blocks.size());
    for (auto& b : blocks) edits.push_back(std::move(b.norm));
    return edits;
}

// Convert winning diploid haplotype pair (H_a, H_b) into normalized VcfCalls inside [sub_start, sub_end)
inline void emit_diploid_haplotype_calls(
    const std::string& ref_seq,
    int32_t hap_start,
    std::string_view h_ref,
    std::string_view h_a,
    std::string_view h_b,
    int32_t sub_start,
    int32_t sub_end,
    double qual,
    int gq,
    int dp,
    int cnt_ref,
    int cnt_a,
    int cnt_b,
    std::vector<VcfCall>& out_calls
) {
    if (h_a == h_ref && h_b == h_ref) return;

    auto edits_a = extract_haplotype_edits(ref_seq, hap_start, h_ref, h_a);
    auto edits_b = extract_haplotype_edits(ref_seq, hap_start, h_ref, h_b);

    auto apply_edits_in_span = [&](const std::vector<HapEdit>& eds, int32_t sbeg, int32_t send) -> std::string {
        std::string res;
        int32_t cur = sbeg;
        for (const auto& e : eds) {
            if (e.ref_end <= sbeg || e.ref_beg >= send) continue;
            if (e.ref_beg > cur) res.append(ref_seq, cur, e.ref_beg - cur);
            res += e.alt;
            cur = e.ref_end;
        }
        if (cur < send) res.append(ref_seq, cur, send - cur);
        return res;
    };

    // Collect union of edit intervals and merge overlapping intervals between H_a and H_b
    struct Span { int32_t beg, end; };
    std::vector<Span> spans;
    spans.reserve(edits_a.size() + edits_b.size());
    for (const auto& e : edits_a) spans.push_back({e.ref_beg, e.ref_end});
    for (const auto& e : edits_b) spans.push_back({e.ref_beg, e.ref_end});
    if (spans.empty()) return;

    std::sort(spans.begin(), spans.end(), [](const Span& x, const Span& y) {
        if (x.beg != y.beg) return x.beg < y.beg;
        return x.end < y.end;
    });

    std::vector<Span> merged;
    merged.push_back(spans[0]);
    for (size_t i = 1; i < spans.size(); ++i) {
        if (spans[i].beg < merged.back().end) {
            merged.back().end = std::max(merged.back().end, spans[i].end);
        } else {
            merged.push_back(spans[i]);
        }
    }

    bool multi_site_phased = (merged.size() >= 2);

    for (const auto& sp : merged) {
        std::string sr = ref_seq.substr(sp.beg, sp.end - sp.beg);
        std::string sa = apply_edits_in_span(edits_a, sp.beg, sp.end);
        std::string sb = apply_edits_in_span(edits_b, sp.beg, sp.end);
        if (sa == sr && sb == sr) continue;

        VcfCall vc;
        vc.pos0 = sp.beg;
        vc.ref = sr;
        vc.qual = qual;
        vc.gq = gq;
        vc.dp = dp;

        if (sa == sb) {
            vc.alts = {sa};
            vc.gt0 = 1;
            vc.gt1 = 1;
            vc.phased = multi_site_phased;
            vc.ad = {cnt_ref, cnt_a + cnt_b};
        } else if (sa == sr) {
            vc.alts = {sb};
            vc.gt0 = 0;
            vc.gt1 = 1;
            vc.phased = multi_site_phased;
            vc.ad = {cnt_ref + cnt_a, cnt_b};
        } else if (sb == sr) {
            vc.alts = {sa};
            vc.gt0 = multi_site_phased ? 1 : 0;
            vc.gt1 = multi_site_phased ? 0 : 1;
            vc.phased = multi_site_phased;
            vc.ad = {cnt_ref + cnt_b, cnt_a};
        } else {
            // Compound heterozygous 1/2!
            vc.alts = {sa, sb};
            vc.gt0 = 1;
            vc.gt1 = 2;
            vc.phased = true;
            vc.ad = {cnt_ref, cnt_a, cnt_b};
        }

        normalize_variant(ref_seq, vc);
        if (vc.pos0 >= sub_start && vc.pos0 < sub_end) {
            out_calls.push_back(std::move(vc));
        }
    }
}

}  // namespace latticevc
