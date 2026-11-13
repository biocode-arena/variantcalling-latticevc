#pragma once
#include <cstdint>
#include <cstring>
#include <stdexcept>
#include <vector>

namespace latticevc {

// Self-contained RFC 1951 raw DEFLATE + BGZF member decompressor.
// Uses 2-level canonical Huffman lookup tables (9-bit root + 6-bit subtables)
// and a 64-bit LSB-first bit buffer for high throughput without external libs.
struct HuffTable {
    static constexpr int ROOT_BITS = 10;
    static constexpr int ROOT_SIZE = 1 << ROOT_BITS;
    // Entry format:
    //   bit 31 == 0: direct hit -> sym = entry >> 8, bits = entry & 0xFF
    //   bit 31 == 1: subtable   -> sub_offset = (entry >> 8) & 0x7FFFFF, sub_bits = entry & 0xFF
    uint32_t table[ROOT_SIZE + 2048];

    static inline uint32_t bit_reverse(uint32_t v, int bits) {
        uint32_t r = 0;
        for (int i = 0; i < bits; ++i) {
            r = (r << 1) | (v & 1u);
            v >>= 1;
        }
        return r;
    }

    bool build(const uint8_t* lens, int num_syms) {
        int count[16] = {0};
        for (int i = 0; i < num_syms; ++i) {
            if (lens[i] > 15) return false;
            count[lens[i]]++;
        }
        if (count[0] == num_syms) {
            std::memset(table, 0, ROOT_SIZE * sizeof(uint32_t));
            return true;
        }

        int next_code[16] = {0};
        int code = 0;
        for (int bits = 1; bits <= 15; ++bits) {
            code = (code + count[bits - 1]) << 1;
            next_code[bits] = code;
        }

        std::memset(table, 0, ROOT_SIZE * sizeof(uint32_t));

        uint8_t sub_max_bits[ROOT_SIZE] = {0};
        uint16_t sym_code[320];
        for (int s = 0; s < num_syms; ++s) {
            int l = lens[s];
            if (l == 0) continue;
            uint32_t c = next_code[l]++;
            uint32_t rev = bit_reverse(c, l);
            sym_code[s] = static_cast<uint16_t>(rev);
            if (l > ROOT_BITS) {
                uint32_t root_idx = rev & (ROOT_SIZE - 1);
                uint8_t extra = static_cast<uint8_t>(l - ROOT_BITS);
                if (extra > sub_max_bits[root_idx]) sub_max_bits[root_idx] = extra;
            }
        }

        uint32_t alloc_pos = ROOT_SIZE;
        uint32_t sub_base[ROOT_SIZE] = {0};
        for (int r = 0; r < ROOT_SIZE; ++r) {
            if (sub_max_bits[r] > 0) {
                uint32_t sb = sub_max_bits[r];
                sub_base[r] = alloc_pos;
                table[r] = 0x80000000u | (alloc_pos << 8) | sb;
                alloc_pos += (1u << sb);
                if (alloc_pos > (sizeof(table) / sizeof(table[0]))) {
                    return false;
                }
                std::memset(table + sub_base[r], 0, (1u << sb) * sizeof(uint32_t));
            }
        }

        for (int s = 0; s < num_syms; ++s) {
            int l = lens[s];
            if (l == 0) continue;
            uint32_t rev = sym_code[s];
            if (l <= ROOT_BITS) {
                uint32_t entry = (static_cast<uint32_t>(s) << 8) | static_cast<uint32_t>(l);
                uint32_t step = 1u << l;
                for (uint32_t idx = rev; idx < ROOT_SIZE; idx += step) {
                    table[idx] = entry;
                }
            } else {
                uint32_t r = rev & (ROOT_SIZE - 1);
                uint32_t hi = rev >> ROOT_BITS;
                uint32_t sb = sub_max_bits[r];
                uint32_t lb = static_cast<uint32_t>(l - ROOT_BITS);
                uint32_t sub_entry = (static_cast<uint32_t>(s) << 8) | lb;
                uint32_t step = 1u << lb;
                uint32_t limit = 1u << sb;
                uint32_t base = sub_base[r];
                for (uint32_t idx = hi; idx < limit; idx += step) {
                    table[base + idx] = sub_entry;
                }
            }
        }
        return true;
    }
};

inline const HuffTable& fixed_lit_table() {
    static HuffTable tbl = []() {
        HuffTable t{};
        uint8_t lens[288];
        for (int i = 0; i <= 143; ++i) lens[i] = 8;
        for (int i = 144; i <= 255; ++i) lens[i] = 9;
        for (int i = 256; i <= 279; ++i) lens[i] = 7;
        for (int i = 280; i <= 287; ++i) lens[i] = 8;
        t.build(lens, 288);
        return t;
    }();
    return tbl;
}

inline const HuffTable& fixed_dist_table() {
    static HuffTable tbl = []() {
        HuffTable t{};
        uint8_t lens[32];
        for (int i = 0; i < 32; ++i) lens[i] = 5;
        t.build(lens, 32);
        return t;
    }();
    return tbl;
}

// Inflates a raw DEFLATE stream into [dst, dst + dst_cap).
// Returns exact uncompressed byte count, or -1 on error.
inline int inflate_raw(const uint8_t* src, size_t src_len, uint8_t* dst, size_t dst_cap) {
    static constexpr uint16_t LEN_BASE[29] = {
        3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 15, 17, 19, 23, 27, 31,
        35, 43, 51, 59, 67, 83, 99, 115, 131, 163, 195, 227, 258
    };
    static constexpr uint8_t LEN_EXTRA[29] = {
        0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2,
        3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 0
    };
    static constexpr uint16_t DIST_BASE[30] = {
        1, 2, 3, 4, 5, 7, 9, 13, 17, 25, 33, 49, 65, 97, 129, 193,
        257, 385, 513, 769, 1025, 1537, 2049, 3073, 4097, 6145, 8193, 12289, 16385, 24577
    };
    static constexpr uint8_t DIST_EXTRA[30] = {
        0, 0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6,
        7, 7, 8, 8, 9, 9, 10, 10, 11, 11, 12, 12, 13, 13
    };
    static constexpr uint8_t CL_ORDER[19] = {
        16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15
    };

    const uint8_t* in = src;
    const uint8_t* in_end = src + src_len;
    uint8_t* out = dst;
    uint8_t* out_end = dst + dst_cap;

    uint64_t bit_buf = 0;
    int bit_cnt = 0;

    auto refill = [&]() __attribute__((always_inline)) {
        if (in + 8 <= in_end) {
            uint64_t word;
            std::memcpy(&word, in, 8);
            int bytes = (63 - bit_cnt) >> 3;
            bit_buf |= (word << bit_cnt);
            in += bytes;
            bit_cnt += (bytes << 3);
        } else {
            while (bit_cnt <= 56 && in < in_end) {
                bit_buf |= static_cast<uint64_t>(*in++) << bit_cnt;
                bit_cnt += 8;
            }
        }
    };

    auto decode_sym = [&](const HuffTable& ht) __attribute__((always_inline)) -> int {
        uint32_t e = ht.table[bit_buf & (HuffTable::ROOT_SIZE - 1)];
        if ((e & 0x80000000u) == 0) {
            int b = static_cast<int>(e & 0xFFu);
            if (b == 0 || bit_cnt < b) return -1;
            bit_buf >>= b;
            bit_cnt -= b;
            return static_cast<int>(e >> 8);
        } else {
            if (bit_cnt < HuffTable::ROOT_BITS) return -1;
            bit_buf >>= HuffTable::ROOT_BITS;
            bit_cnt -= HuffTable::ROOT_BITS;
            uint32_t sub_off = (e >> 8) & 0x7FFFFFu;
            uint32_t sub_bits = e & 0xFFu;
            uint32_t se = ht.table[sub_off + (bit_buf & ((1u << sub_bits) - 1))];
            int b = static_cast<int>(se & 0xFFu);
            if (b == 0 || bit_cnt < b) return -1;
            bit_buf >>= b;
            bit_cnt -= b;
            return static_cast<int>(se >> 8);
        }
    };

    HuffTable dyn_lit, dyn_dist, cl_ht;

    bool bfinal = false;
    while (!bfinal) {
        if (bit_cnt < 3) refill();
        if (bit_cnt < 3) return -1;
        bfinal = (bit_buf & 1u) != 0;
        int btype = static_cast<int>((bit_buf >> 1) & 3u);
        bit_buf >>= 3;
        bit_cnt -= 3;

        if (btype == 0) {
            // Stored (uncompressed) block: align to byte boundary
            int drop = bit_cnt & 7;
            bit_buf >>= drop;
            bit_cnt -= drop;
            // Rewind prefetched whole bytes
            in -= (bit_cnt >> 3);
            bit_buf = 0;
            bit_cnt = 0;
            if (in + 4 > in_end) return -1;
            uint16_t len = static_cast<uint16_t>(in[0] | (in[1] << 8));
            uint16_t nlen = static_cast<uint16_t>(in[2] | (in[3] << 8));
            in += 4;
            if ((len ^ 0xFFFFu) != nlen) return -1;
            if (in + len > in_end || out + len > out_end) return -1;
            std::memcpy(out, in, len);
            in += len;
            out += len;
            continue;
        }

        const HuffTable* lit_ht = nullptr;
        const HuffTable* dist_ht = nullptr;

        if (btype == 1) {
            lit_ht = &fixed_lit_table();
            dist_ht = &fixed_dist_table();
        } else if (btype == 2) {
            refill();
            if (bit_cnt < 14) return -1;
            int hlit = static_cast<int>(bit_buf & 31u) + 257;
            int hdist = static_cast<int>((bit_buf >> 5) & 31u) + 1;
            int hclen = static_cast<int>((bit_buf >> 10) & 15u) + 4;
            bit_buf >>= 14;
            bit_cnt -= 14;

            uint8_t cl_lens[19] = {0};
            for (int i = 0; i < hclen; ++i) {
                if (bit_cnt < 3) refill();
                if (bit_cnt < 3) return -1;
                cl_lens[CL_ORDER[i]] = static_cast<uint8_t>(bit_buf & 7u);
                bit_buf >>= 3;
                bit_cnt -= 3;
            }
            if (!cl_ht.build(cl_lens, 19)) return -1;

            uint8_t all_lens[320] = {0};
            int total_codes = hlit + hdist;
            int idx = 0;
            while (idx < total_codes) {
                if (bit_cnt < 16) refill();
                int sym = decode_sym(cl_ht);
                if (sym < 0) return -1;
                if (sym < 16) {
                    all_lens[idx++] = static_cast<uint8_t>(sym);
                } else if (sym == 16) {
                    if (idx == 0) return -1;
                    if (bit_cnt < 2) refill();
                    if (bit_cnt < 2) return -1;
                    int rep = 3 + static_cast<int>(bit_buf & 3u);
                    bit_buf >>= 2;
                    bit_cnt -= 2;
                    if (idx + rep > total_codes) return -1;
                    uint8_t prev = all_lens[idx - 1];
                    for (int r = 0; r < rep; ++r) all_lens[idx++] = prev;
                } else if (sym == 17) {
                    if (bit_cnt < 3) refill();
                    if (bit_cnt < 3) return -1;
                    int rep = 3 + static_cast<int>(bit_buf & 7u);
                    bit_buf >>= 3;
                    bit_cnt -= 3;
                    if (idx + rep > total_codes) return -1;
                    for (int r = 0; r < rep; ++r) all_lens[idx++] = 0;
                } else if (sym == 18) {
                    if (bit_cnt < 7) refill();
                    if (bit_cnt < 7) return -1;
                    int rep = 11 + static_cast<int>(bit_buf & 127u);
                    bit_buf >>= 7;
                    bit_cnt -= 7;
                    if (idx + rep > total_codes) return -1;
                    for (int r = 0; r < rep; ++r) all_lens[idx++] = 0;
                } else {
                    return -1;
                }
            }
            if (!dyn_lit.build(all_lens, hlit)) return -1;
            if (!dyn_dist.build(all_lens + hlit, hdist)) return -1;
            lit_ht = &dyn_lit;
            dist_ht = &dyn_dist;
        } else {
            return -1;
        }

        // Main LZ77 symbol decode loop
        while (true) {
            if (bit_cnt < 32) refill();
            int sym = decode_sym(*lit_ht);
            if (sym < 256) {
                if (sym < 0 || out >= out_end) return -1;
                *out++ = static_cast<uint8_t>(sym);
            } else if (sym == 256) {
                break;
            } else {
                int l_idx = sym - 257;
                if (l_idx >= 29) return -1;
                int length = LEN_BASE[l_idx];
                int lex = LEN_EXTRA[l_idx];
                if (lex > 0) {
                    if (bit_cnt < lex) refill();
                    if (bit_cnt < lex) return -1;
                    length += static_cast<int>(bit_buf & ((1u << lex) - 1));
                    bit_buf >>= lex;
                    bit_cnt -= lex;
                }

                if (bit_cnt < 30) refill();
                int d_idx = decode_sym(*dist_ht);
                if (d_idx < 0 || d_idx >= 30) return -1;
                int dist = DIST_BASE[d_idx];
                int dex = DIST_EXTRA[d_idx];
                if (dex > 0) {
                    if (bit_cnt < dex) refill();
                    if (bit_cnt < dex) return -1;
                    dist += static_cast<int>(bit_buf & ((1u << dex) - 1));
                    bit_buf >>= dex;
                    bit_cnt -= dex;
                }

                if (dist > (out - dst) || out + length > out_end) return -1;
                const uint8_t* match = out - dist;
                if (dist >= 8 && out + length + 8 <= out_end) {
                    uint8_t* stop = out + length;
                    do {
                        uint64_t v;
                        std::memcpy(&v, match, 8);
                        std::memcpy(out, &v, 8);
                        match += 8;
                        out += 8;
                    } while (out < stop);
                    out = stop;
                } else if (dist == 1) {
                    std::memset(out, *match, length);
                    out += length;
                } else {
                    for (int i = 0; i < length; ++i) {
                        *out++ = *match++;
                    }
                }
            }
        }
    }

    return static_cast<int>(out - dst);
}

// Parse one gzip/BGZF member header at [buf, buf + avail), returning compressed block size
// and setting deflate_off / deflate_len / expected_isize.
struct BgzfBlockMeta {
    size_t block_total_bytes;
    size_t deflate_offset;
    size_t deflate_len;
    uint32_t isize;
};

inline bool parse_bgzf_header(const uint8_t* buf, size_t avail, BgzfBlockMeta& meta) {
    if (avail < 18) return false;
    if (buf[0] != 0x1f || buf[1] != 0x8b || buf[2] != 8) return false;
    uint8_t flg = buf[3];
    size_t pos = 10;
    size_t bsize_plus_1 = 0;

    if (flg & 0x04) {  // FEXTRA
        if (pos + 2 > avail) return false;
        uint16_t xlen = static_cast<uint16_t>(buf[pos] | (buf[pos + 1] << 8));
        pos += 2;
        if (pos + xlen > avail) return false;
        size_t sub_end = pos + xlen;
        size_t sp = pos;
        while (sp + 4 <= sub_end) {
            uint8_t si1 = buf[sp];
            uint8_t si2 = buf[sp + 1];
            uint16_t slen = static_cast<uint16_t>(buf[sp + 2] | (buf[sp + 3] << 8));
            sp += 4;
            if (si1 == 'B' && si2 == 'C' && slen == 2 && sp + 2 <= sub_end) {
                uint16_t bsize = static_cast<uint16_t>(buf[sp] | (buf[sp + 1] << 8));
                bsize_plus_1 = static_cast<size_t>(bsize) + 1;
            }
            sp += slen;
        }
        pos = sub_end;
    }
    if (flg & 0x08) {  // FNAME
        while (pos < avail && buf[pos] != 0) ++pos;
        if (pos >= avail) return false;
        ++pos;
    }
    if (flg & 0x10) {  // FCOMMENT
        while (pos < avail && buf[pos] != 0) ++pos;
        if (pos >= avail) return false;
        ++pos;
    }
    if (flg & 0x02) {  // FHCRC
        if (pos + 2 > avail) return false;
        pos += 2;
    }

    if (bsize_plus_1 == 0 || bsize_plus_1 > avail || bsize_plus_1 < pos + 8) {
        return false;
    }

    meta.block_total_bytes = bsize_plus_1;
    meta.deflate_offset = pos;
    meta.deflate_len = bsize_plus_1 - pos - 8;
    const uint8_t* tail = buf + bsize_plus_1 - 4;
    std::memcpy(&meta.isize, tail, 4);
    return true;
}

}  // namespace latticevc
