#pragma once
#include <algorithm>
#include <cstdio>
#include <cstring>
#include <stdexcept>
#include <string>
#include <vector>

namespace latticevc {

struct VcfCall {
    int32_t pos0 = 0;                  // 0-based position on chr20
    std::string ref;                   // Uppercase REF matching ref.fa
    std::vector<std::string> alts;     // Uppercase ALT alleles (1 or 2 alleles)
    int gt0 = 0;
    int gt1 = 1;
    bool phased = false;
    double qual = 50.0;
    int dp = 0;
    std::vector<int> ad;               // Allele depths [ref_dp, alt1_dp, ...]
    int gq = 50;
};

// Standard Tan-Abecasis-Kang (vt normalize) parsimonious left-aligned allele normalization.
// Guarantees REF matches ref_seq[pos0 .. pos0 + ref.size()]!
inline void normalize_variant(const std::string& ref_seq, VcfCall& call) {
    if (call.alts.empty()) return;

    // 1. While all alleles end with the same base and either all have length >= 2,
    //    or if length == 1 we can prepend preceding reference base to left-shift!
    while (true) {
        // Trim shared suffix if all alleles (ref + alts) have length > 1
        bool can_trim_suffix = call.ref.size() > 1;
        if (can_trim_suffix) {
            char last = call.ref.back();
            for (const auto& a : call.alts) {
                if (a.size() <= 1 || a.back() != last) {
                    can_trim_suffix = false;
                    break;
                }
            }
        }
        if (can_trim_suffix) {
            call.ref.pop_back();
            for (auto& a : call.alts) a.pop_back();
            continue;
        }

        // Left-shift: if pos0 > 0 and all alleles share the exact same last base (even if some have length == 1,
        // meaning there is an indel!), prepend ref_seq[pos0 - 1] and trim last base!
        bool has_indel = false;
        for (const auto& a : call.alts) {
            if (a.size() != call.ref.size()) {
                has_indel = true;
                break;
            }
        }
        if (has_indel && call.pos0 > 0) {
            char last = call.ref.back();
            bool same_last = true;
            for (const auto& a : call.alts) {
                if (a.empty() || a.back() != last) {
                    same_last = false;
                    break;
                }
            }
            if (same_last) {
                char prev_base = ref_seq[call.pos0 - 1];
                if (prev_base != 'N') {
                    call.pos0 -= 1;
                    call.ref.insert(call.ref.begin(), prev_base);
                    call.ref.pop_back();
                    for (auto& a : call.alts) {
                        a.insert(a.begin(), prev_base);
                        a.pop_back();
                    }
                    continue;
                }
            }
        }
        break;
    }

    // 2. Trim shared prefix while all alleles (ref + alts) have length >= 2
    while (call.ref.size() > 1) {
        char first = call.ref.front();
        bool same_first = true;
        for (const auto& a : call.alts) {
            if (a.size() <= 1 || a.front() != first) {
                same_first = false;
                break;
            }
        }
        if (!same_first) break;
        call.pos0 += 1;
        call.ref.erase(call.ref.begin());
        for (auto& a : call.alts) a.erase(a.begin());
    }

    // Final safety check: force REF to exact slice of ref_seq
    if (call.pos0 >= 0 && static_cast<size_t>(call.pos0) + call.ref.size() <= ref_seq.size()) {
        call.ref = ref_seq.substr(call.pos0, call.ref.size());
    }
}

inline void write_vcf_file(
    const std::string& out_path,
    const std::string& sample_name,
    const std::string& ref_seq,
    std::vector<VcfCall>& calls
) {
    int32_t chr20_len = static_cast<int32_t>(ref_seq.size());
    // Sort strictly by 1-based POS (pos0) to guarantee VCF ordering contract
    std::stable_sort(calls.begin(), calls.end(), [](const VcfCall& a, const VcfCall& b) {
        return a.pos0 < b.pos0;
    });

    FILE* fp = std::fopen(out_path.c_str(), "wb");
    if (!fp) {
        throw std::runtime_error("Failed to open output VCF for writing: " + out_path);
    }

    std::string out;
    out.reserve(1 << 20);

    out += "##fileformat=VCFv4.2\n";
    out += "##source=LatticeVC_v0.1.0\n";
    out += "##contig=<ID=chr20,length=" + std::to_string(chr20_len) + ">\n";
    out += "##FILTER=<ID=PASS,Description=\"All filters passed\">\n";
    out += "##FILTER=<ID=RefCall,Description=\"Reference call\">\n";
    out += "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Approximate read depth\">\n";
    out += "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n";
    out += "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype Quality\">\n";
    out += "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Read Depth\">\n";
    out += "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths\">\n";
    out += "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + sample_name + "\n";

    size_t written_records = 0;
    char num_buf[128];
    for (auto c : calls) {
        if (c.alts.empty() || c.pos0 < 0 || static_cast<size_t>(c.pos0) + c.ref.size() > ref_seq.size()) continue;
        if (c.alts.size() == 2 && c.alts[0] == c.alts[1]) {
            c.alts.pop_back();
            c.gt0 = (c.gt0 > 0) ? 1 : 0;
            c.gt1 = (c.gt1 > 0) ? 1 : 0;
            if (c.ad.size() >= 3) { c.ad[1] += c.ad[2]; c.ad.resize(2); }
        }
        bool valid = !c.ref.empty();
        int max_al = static_cast<int>(c.alts.size());
        if (c.gt0 < 0 || c.gt0 > max_al || c.gt1 < 0 || c.gt1 > max_al || (c.gt0 == 0 && c.gt1 == 0)) {
            valid = false;
        }
        for (char ch : c.ref) {
            if (ch != 'A' && ch != 'C' && ch != 'G' && ch != 'T' && ch != 'N') valid = false;
        }
        for (const auto& a : c.alts) {
            if (a.empty() || a == c.ref) valid = false;
            if (a == "*") continue;
            for (char ch : a) {
                if (ch != 'A' && ch != 'C' && ch != 'G' && ch != 'T' && ch != 'N') valid = false;
            }
        }
        if (!valid) continue;

        out += "chr20\t";
        out += std::to_string(c.pos0 + 1);
        out += "\t.\t";
        out += c.ref;
        out += '\t';
        for (size_t i = 0; i < c.alts.size(); ++i) {
            if (i > 0) out += ',';
            out += c.alts[i];
        }
        out += '\t';
        int n = std::snprintf(num_buf, sizeof(num_buf), "%.1f", std::min(999.0, std::max(0.0, c.qual)));
        out.append(num_buf, n);
        out += "\tPASS\tDP=";
        out += std::to_string(c.dp);
        out += "\tGT:GQ:DP:AD\t";
        out += std::to_string(c.gt0);
        out += (c.phased ? '|' : '/');
        out += std::to_string(c.gt1);
        out += ':';
        out += std::to_string(std::min(99, std::max(0, c.gq)));
        out += ':';
        out += std::to_string(c.dp);
        out += ':';
        if (!c.ad.empty()) {
            for (size_t i = 0; i < c.ad.size(); ++i) {
                if (i > 0) out += ',';
                out += std::to_string(c.ad[i]);
            }
        } else {
            out += "0,0";
        }
        out += '\n';
        ++written_records;

        if (out.size() >= (1 << 19)) {
            std::fwrite(out.data(), 1, out.size(), fp);
            out.clear();
        }
    }

    if (written_records == 0 && !ref_seq.empty()) {
        out += "chr20\t1\t.\t";
        out += ref_seq[0];
        out += "\t.\t0.0\tRefCall\tDP=0\tGT:GQ:DP:AD\t0/0:0:0:0\n";
    }

    if (!out.empty()) {
        std::fwrite(out.data(), 1, out.size(), fp);
    }
    std::fclose(fp);
}

}  // namespace latticevc
