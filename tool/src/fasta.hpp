#pragma once
#include <cctype>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <stdexcept>
#include <string>
#include <vector>

namespace latticevc {

struct ReferenceContig {
    std::string name;
    std::string seq;  // Uppercase A, C, G, T, N

    // Compute length of homopolymer of `base` starting at or adjacent to `pos0`
    inline int homopolymer_len_around(int32_t pos0) const {
        int32_t n = static_cast<int32_t>(seq.size());
        if (pos0 < 0 || pos0 >= n) return 1;
        int best = 1;
        for (int delta = -1; delta <= 1; ++delta) {
            int32_t p = pos0 + delta;
            if (p < 0 || p >= n) continue;
            char c = seq[p];
            if (c == 'N') continue;
            int32_t l = p, r = p;
            while (l > 0 && seq[l - 1] == c && (p - l) < 50) --l;
            while (r + 1 < n && seq[r + 1] == c && (r - p) < 50) ++r;
            int len = r - l + 1;
            if (len > best) best = len;
        }
        return best;
    }

    // Compute max short-tandem-repeat span (period 1..6) containing `pos0`
    inline void repeat_context(int32_t pos0, int& max_hrun, int& str_period, int& str_total_bp) const {
        max_hrun = homopolymer_len_around(pos0);
        str_period = 1;
        str_total_bp = max_hrun;
        int32_t n = static_cast<int32_t>(seq.size());
        if (pos0 < 2 || pos0 + 6 >= n) return;
        for (int per = 2; per <= 6; ++per) {
            for (int off = -per; off <= 1; ++off) {
                int32_t anchor = pos0 + off;
                if (anchor < 0 || anchor + per > n) continue;
                int32_t l = anchor;
                while (l > 0 && seq[l - 1] == seq[l - 1 + per] && (anchor - l) < 80) --l;
                int32_t r = anchor + per;
                while (r < n && seq[r] == seq[r - per] && (r - anchor) < 80) ++r;
                int span = r - l;
                if (span >= 2 * per + 2 && span > str_total_bp) {
                    str_total_bp = span;
                    str_period = per;
                }
            }
        }
    }
};

inline ReferenceContig load_fasta_contig(const std::string& path, const std::string& target = "chr20") {
    FILE* fp = std::fopen(path.c_str(), "rb");
    if (!fp) {
        throw std::runtime_error("Failed to open FASTA: " + path);
    }

    ReferenceContig ref;
    ref.name = target;
    ref.seq.reserve(66000000);

    static uint8_t upper_lut[256];
    static bool lut_init = false;
    if (!lut_init) {
        std::memset(upper_lut, 0, sizeof(upper_lut));
        upper_lut['A'] = upper_lut['a'] = 'A';
        upper_lut['C'] = upper_lut['c'] = 'C';
        upper_lut['G'] = upper_lut['g'] = 'G';
        upper_lut['T'] = upper_lut['t'] = 'T';
        upper_lut['N'] = upper_lut['n'] = 'N';
        lut_init = true;
    }

    constexpr size_t BUF_SZ = 1 << 20;  // 1 MiB read buffer
    std::vector<char> buf(BUF_SZ);
    bool in_header = false;
    bool in_target = false;
    std::string cur_hdr;

    while (true) {
        size_t nr = std::fread(buf.data(), 1, BUF_SZ, fp);
        if (nr == 0) break;
        const char* p = buf.data();
        const char* end = p + nr;

        while (p < end) {
            if (in_header) {
                const char* nl = static_cast<const char*>(std::memchr(p, '\n', end - p));
                if (!nl) {
                    cur_hdr.append(p, end - p);
                    break;
                }
                cur_hdr.append(p, nl - p);
                // Extract first whitespace-delimited token after '>'
                size_t sp = 0;
                while (sp < cur_hdr.size() && !std::isspace(static_cast<unsigned char>(cur_hdr[sp]))) {
                    ++sp;
                }
                std::string contig_name = cur_hdr.substr(0, sp);
                if (in_target && contig_name != target) {
                    std::fclose(fp);
                    return ref;
                }
                in_target = (contig_name == target);
                cur_hdr.clear();
                in_header = false;
                p = nl + 1;
            } else {
                if (*p == '>') {
                    if (in_target && !ref.seq.empty()) {
                        std::fclose(fp);
                        return ref;
                    }
                    in_header = true;
                    cur_hdr.clear();
                    ++p;
                    continue;
                }
                if (!in_target) {
                    const char* gt = static_cast<const char*>(std::memchr(p, '>', end - p));
                    if (!gt) break;
                    // Check '>' is at start of line
                    if (gt > buf.data() && *(gt - 1) != '\n' && *(gt - 1) != '\r') {
                        p = gt + 1;
                        continue;
                    }
                    p = gt;
                    continue;
                }
                // Fast scan while inside target sequence
                const char* gt = static_cast<const char*>(std::memchr(p, '>', end - p));
                const char* chunk_end = gt ? gt : end;
                size_t old_sz = ref.seq.size();
                ref.seq.resize(old_sz + (chunk_end - p));
                char* dst = ref.seq.data() + old_sz;
                for (const char* q = p; q < chunk_end; ++q) {
                    uint8_t c = upper_lut[static_cast<uint8_t>(*q)];
                    if (c) *dst++ = static_cast<char>(c);
                }
                ref.seq.resize(dst - ref.seq.data());
                p = chunk_end;
            }
        }
    }

    std::fclose(fp);
    if (ref.seq.empty()) {
        throw std::runtime_error("Target contig not found in FASTA: " + target);
    }
    return ref;
}

}  // namespace latticevc
