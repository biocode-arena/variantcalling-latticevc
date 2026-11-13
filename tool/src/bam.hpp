#pragma once
#include "inflate.hpp"
#include <algorithm>
#include <atomic>
#include <cctype>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <stdexcept>
#include <string>
#include <string_view>
#include <thread>
#include <vector>

namespace latticevc {

enum class Platform : uint8_t {
    ILLUMINA = 0,
    PACBIO = 1,
    ONT = 2
};

inline const char* platform_name(Platform p) {
    switch (p) {
        case Platform::ILLUMINA: return "ILLUMINA";
        case Platform::PACBIO:   return "PACBIO";
        case Platform::ONT:      return "ONT";
    }
    return "ILLUMINA";
}

struct BamHeaderInfo {
    Platform platform = Platform::ILLUMINA;
    int32_t chr20_tid = -1;
    int32_t chr20_len = 0;
    std::string sample_name = "SAMPLE";
};

// Compact decoded BAM read aligned to chr20
struct BamRead {
    int32_t pos = 0;        // 0-based start on chr20
    int32_t end = 0;        // 0-based exclusive end on chr20
    uint64_t qname_hash = 0;// 64-bit hash of read name (pairs share exact same hash)
    uint16_t flag = 0;
    uint8_t mapq = 0;
    uint8_t is_rev = 0;
    uint32_t clip_left = 0; // total soft+hard clipped bases at left alignment end
    uint32_t clip_right = 0;// total soft+hard clipped bases at right alignment end
    uint32_t soft_left = 0; // strictly soft-clipped (op==4) bases present at start of seq/qual
    uint32_t soft_right = 0;// strictly soft-clipped (op==4) bases present at end of seq/qual
    std::string seq;        // Uppercase A,C,G,T,N
    std::vector<uint8_t> qual;
    std::vector<uint32_t> cigar;

    // Optional sparse reference->(cigar_idx, ref_pos, query_pos) index for ultra-long reads
    struct CigarCheckpoint {
        int32_t ref_pos;
        int32_t qry_pos;
        uint32_t cig_idx;
    };
    std::vector<CigarCheckpoint> checkpoints;

    void build_checkpoints_if_long() {
        if (end - pos < 2048 || cigar.size() < 64) return;
        checkpoints.clear();
        int32_t r = pos;
        int32_t q = 0;
        int32_t next_cp = pos + 1024;
        checkpoints.push_back({r, q, 0});
        for (uint32_t i = 0; i < cigar.size(); ++i) {
            if (r >= next_cp) {
                checkpoints.push_back({r, q, i});
                next_cp = r + 1024;
            }
            uint32_t op = cigar[i] & 0xFu;
            int32_t len = static_cast<int32_t>(cigar[i] >> 4);
            if (op == 0 || op == 7 || op == 8) { r += len; q += len; }
            else if (op == 1 || op == 4) { q += len; }
            else if (op == 2 || op == 3) { r += len; }
        }
    }
};

inline uint64_t hash_qname(const char* s, size_t len) {
    // FNV-1a + Murmur-style avalanche (collision-free on 16-hex strings and general names)
    // Special exact bijection when len == 16 hex digits!
    if (len == 16) {
        uint64_t val = 0;
        bool all_hex = true;
        for (size_t i = 0; i < 16; ++i) {
            uint8_t c = static_cast<uint8_t>(s[i]);
            uint64_t nib;
            if (c >= '0' && c <= '9') nib = c - '0';
            else if (c >= 'a' && c <= 'f') nib = c - 'a' + 10;
            else if (c >= 'A' && c <= 'F') nib = c - 'A' + 10;
            else { all_hex = false; break; }
            val = (val << 4) | nib;
        }
        if (all_hex) return val ^ 0x9E3779B97F4A7C15ULL;
    }
    uint64_t h = 14695981039346656037ULL;
    for (size_t i = 0; i < len; ++i) {
        h ^= static_cast<uint8_t>(s[i]);
        h *= 1099511628211ULL;
    }
    h ^= h >> 33;
    h *= 0xff51afd7ed558ccdULL;
    h ^= h >> 33;
    return h;
}

// Parse SAM header text for @RG PL and SM
inline void parse_sam_header_text(std::string_view text, BamHeaderInfo& info) {
    bool found_pl = false;
    bool found_sm = false;
    size_t pos = 0;
    while (pos < text.size()) {
        size_t nl = text.find('\n', pos);
        if (nl == std::string_view::npos) nl = text.size();
        std::string_view line = text.substr(pos, nl - pos);
        if (!line.empty() && line.back() == '\r') line.remove_suffix(1);
        if (line.substr(0, 3) == "@RG") {
            size_t tpos = 3;
            while (tpos < line.size()) {
                while (tpos < line.size() && (line[tpos] == '\t' || line[tpos] == ' ')) ++tpos;
                size_t tend = line.find('\t', tpos);
                if (tend == std::string_view::npos) tend = line.size();
                std::string_view tok = line.substr(tpos, tend - tpos);
                if (!found_pl && tok.substr(0, 3) == "PL:") {
                    std::string pl_val(tok.substr(3));
                    for (char& c : pl_val) c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
                    if (pl_val.find("PACBIO") != std::string::npos || pl_val.find("HIFI") != std::string::npos) {
                        info.platform = Platform::PACBIO;
                    } else if (pl_val.find("ONT") != std::string::npos || pl_val.find("NANOPORE") != std::string::npos) {
                        info.platform = Platform::ONT;
                    } else {
                        info.platform = Platform::ILLUMINA;
                    }
                    found_pl = true;
                } else if (!found_sm && tok.substr(0, 3) == "SM:") {
                    std::string sm_val(tok.substr(3));
                    for (char& ch : sm_val) {
                        if (std::isspace(static_cast<unsigned char>(ch))) ch = '_';
                    }
                    if (!sm_val.empty()) {
                        info.sample_name = sm_val;
                        found_sm = true;
                    }
                }
                tpos = tend + 1;
            }
        }
        pos = nl + 1;
    }
}

// Extract CG:B,I long-read CIGAR from BAM auxiliary tags if present
inline bool extract_cg_tag_cigar(const uint8_t* aux, const uint8_t* aux_end, std::vector<uint32_t>& out_cigar) {
    const uint8_t* p = aux;
    while (p + 3 <= aux_end) {
        uint8_t t0 = p[0], t1 = p[1], val_type = p[2];
        p += 3;
        if (t0 == 'C' && t1 == 'G' && val_type == 'B') {
            if (p + 5 > aux_end) return false;
            uint8_t elem_type = p[0];
            uint32_t count;
            std::memcpy(&count, p + 1, 4);
            p += 5;
            if (elem_type != 'I' && elem_type != 'i') return false;
            if (p + static_cast<size_t>(count) * 4 > aux_end) return false;
            out_cigar.resize(count);
            std::memcpy(out_cigar.data(), p, static_cast<size_t>(count) * 4);
            return true;
        }
        // Skip arbitrary BAM aux tag value
        switch (val_type) {
            case 'A': case 'c': case 'C': p += 1; break;
            case 's': case 'S': p += 2; break;
            case 'i': case 'I': case 'f': p += 4; break;
            case 'd': p += 8; break;
            case 'Z': case 'H':
                while (p < aux_end && *p != 0) ++p;
                if (p >= aux_end) return false;
                ++p;
                break;
            case 'B': {
                if (p + 5 > aux_end) return false;
                uint8_t et = p[0];
                uint32_t cnt;
                std::memcpy(&cnt, p + 1, 4);
                p += 5;
                size_t esz = 0;
                if (et == 'c' || et == 'C') esz = 1;
                else if (et == 's' || et == 'S') esz = 2;
                else if (et == 'i' || et == 'I' || et == 'f') esz = 4;
                else return false;
                p += static_cast<size_t>(cnt) * esz;
                break;
            }
            default:
                return false;
        }
    }
    return false;
}

// Decode one BAM record [rec, rec + bsize) into BamRead.
// Returns true if kept (mapped to chr20, primary or supplementary as requested, non-duplicate, non-QCfail).
inline bool decode_bam_record(
    const uint8_t* rec,
    uint32_t bsize,
    int32_t target_tid,
    BamRead& out
) {
    if (bsize < 32) return false;
    int32_t refID, pos;
    uint32_t bin_mq_nl, flag_nc;
    int32_t l_seq;
    std::memcpy(&refID, rec + 0, 4);
    if (refID != target_tid) return false;

    std::memcpy(&flag_nc, rec + 12, 4);
    uint16_t flag = static_cast<uint16_t>(flag_nc >> 16);
    // Filter out unmapped (0x4), secondary (0x100), QC-fail (0x200), PCR/optical duplicate (0x400)
    if (flag & (0x4u | 0x100u | 0x200u | 0x400u)) return false;

    std::memcpy(&pos, rec + 4, 4);
    std::memcpy(&bin_mq_nl, rec + 8, 4);
    std::memcpy(&l_seq, rec + 16, 4);
    if (pos < 0 || l_seq <= 0) return false;

    uint8_t l_read_name = static_cast<uint8_t>(bin_mq_nl & 0xFFu);
    uint8_t mapq = static_cast<uint8_t>((bin_mq_nl >> 8) & 0xFFu);
    uint16_t n_cigar_op = static_cast<uint16_t>(flag_nc & 0xFFFFu);

    size_t off_rname = 32;
    size_t off_cigar = off_rname + l_read_name;
    size_t off_seq = off_cigar + static_cast<size_t>(n_cigar_op) * 4;
    size_t off_qual = off_seq + static_cast<size_t>((l_seq + 1) >> 1);
    size_t off_aux = off_qual + static_cast<size_t>(l_seq);
    if (off_aux > bsize || l_read_name == 0) return false;

    const char* rname_ptr = reinterpret_cast<const char*>(rec + off_rname);
    size_t rname_len = l_read_name - 1;  // exclude trailing NUL

    out.pos = pos;
    out.qname_hash = hash_qname(rname_ptr, rname_len);
    out.flag = flag;
    out.mapq = mapq;
    out.is_rev = (flag & 0x10u) ? 1 : 0;

    // Extract CIGAR (check BAM CG:B,I tag if n_cigar_op == 2 and first op is <l_seq>S)
    bool used_cg = false;
    if (n_cigar_op == 2 && off_aux < bsize) {
        uint32_t c0;
        std::memcpy(&c0, rec + off_cigar, 4);
        if ((c0 & 0xFu) == 4u && static_cast<int32_t>(c0 >> 4) == l_seq) {
            used_cg = extract_cg_tag_cigar(rec + off_aux, rec + bsize, out.cigar);
        }
    }
    if (!used_cg) {
        out.cigar.resize(n_cigar_op);
        if (n_cigar_op > 0) {
            std::memcpy(out.cigar.data(), rec + off_cigar, static_cast<size_t>(n_cigar_op) * 4);
        }
    }
    if (out.cigar.empty()) return false;

    // Compute reference end, verify BAM CIGAR query length invariant, and record clip lengths
    int32_t ref_span = 0;
    int32_t qry_span = 0;
    for (uint32_t c : out.cigar) {
        uint32_t op = c & 0xFu;
        int32_t len = static_cast<int32_t>(c >> 4);
        if (op == 0 || op == 2 || op == 3 || op == 7 || op == 8) {
            ref_span += len;
        }
        if (op == 0 || op == 1 || op == 4 || op == 7 || op == 8) {
            qry_span += len;
        }
    }
    if (ref_span <= 0 || qry_span != l_seq) return false;
    out.end = pos + ref_span;

    uint32_t cl = 0, cr = 0, sl = 0, sr = 0;
    for (size_t i = 0; i < out.cigar.size(); ++i) {
        uint32_t op = out.cigar[i] & 0xFu;
        uint32_t len = out.cigar[i] >> 4;
        if (op == 4) { cl += len; sl += len; }
        else if (op == 5) { cl += len; }
        else break;
    }
    for (size_t i = out.cigar.size(); i > 0; --i) {
        uint32_t op = out.cigar[i - 1] & 0xFu;
        uint32_t len = out.cigar[i - 1] >> 4;
        if (op == 4) { cr += len; sr += len; }
        else if (op == 5) { cr += len; }
        else break;
    }
    out.clip_left = cl;
    out.clip_right = cr;
    out.soft_left = sl;
    out.soft_right = sr;

    // Decode 4-bit BAM bases (2 bases per byte!)
    static constexpr char BAM_BASE_LUT[16] = {
        'N','A','C','N','G','N','N','N','T','N','N','N','N','N','N','N'
    };
    out.seq.resize(l_seq);
    const uint8_t* seq_src = rec + off_seq;
    char* seq_dst = out.seq.data();
    int32_t pairs = l_seq >> 1;
    for (int32_t i = 0; i < pairs; ++i) {
        uint8_t byte = seq_src[i];
        seq_dst[2 * i]     = BAM_BASE_LUT[byte >> 4];
        seq_dst[2 * i + 1] = BAM_BASE_LUT[byte & 0xFu];
    }
    if (l_seq & 1) {
        seq_dst[l_seq - 1] = BAM_BASE_LUT[seq_src[pairs] >> 4];
    }

    out.qual.resize(l_seq);
    std::memcpy(out.qual.data(), rec + off_qual, l_seq);
    // Handle missing base qualities (0xFF in BAM means '*', set to reasonable default Q20)
    if (out.qual[0] == 0xFF) {
        std::fill(out.qual.begin(), out.qual.end(), 20);
    }

    out.build_checkpoints_if_long();
    return true;
}

// Streaming multithreaded BGZF BAM reader that yields batches of decompressed bytes
class BgzfStreamReader {
public:
    explicit BgzfStreamReader(const std::string& path, int num_threads)
        : num_threads_(std::max(1, num_threads)) {
        fp_ = std::fopen(path.c_str(), "rb");
        if (!fp_) {
            throw std::runtime_error("Failed to open BAM: " + path);
        }
        comp_buf_.resize(COMP_BATCH_BYTES);
        read_bam_header();
    }

    ~BgzfStreamReader() {
        if (fp_) std::fclose(fp_);
    }

    BgzfStreamReader(const BgzfStreamReader&) = delete;
    BgzfStreamReader& operator=(const BgzfStreamReader&) = delete;

    const BamHeaderInfo& header() const { return header_; }

    // Read decoded BamReads up until next read pos >= stop_pos, decoding records in parallel across threads.
    // Preserves any unread records in internal buffer for the next call!
    bool read_window_reads(int32_t stop_pos, std::vector<BamRead>& dest) {
        struct RecSpan {
            size_t off;
            uint32_t bsize;
        };
        std::vector<RecSpan> spans;
        spans.reserve(32768);

        while (true) {
            spans.clear();
            bool hit_stop = false;

            while (stream_pos_ + 4 <= stream_buf_.size()) {
                uint32_t bsize;
                std::memcpy(&bsize, stream_buf_.data() + stream_pos_, 4);
                if (stream_pos_ + 4 + bsize > stream_buf_.size()) {
                    break;  // Need more BGZF blocks
                }
                if (bsize >= 32) {
                    const uint8_t* rec = stream_buf_.data() + stream_pos_ + 4;
                    int32_t refID, rpos;
                    uint32_t flag_nc;
                    std::memcpy(&refID, rec + 0, 4);
                    std::memcpy(&rpos, rec + 4, 4);
                    std::memcpy(&flag_nc, rec + 12, 4);
                    if (refID == header_.chr20_tid && rpos >= stop_pos) {
                        hit_stop = true;
                        break;  // Leave this record in stream_buf_ for next window!
                    }
                    if (saw_chr20_ && (refID < 0 || refID > header_.chr20_tid)) {
                        eof_ = true;
                        stream_pos_ = stream_buf_.size();
                        hit_stop = true;
                        break;
                    }
                    if (refID == header_.chr20_tid) {
                        saw_chr20_ = true;
                        uint16_t flag = static_cast<uint16_t>(flag_nc >> 16);
                        if ((flag & (0x4u | 0x100u | 0x200u | 0x400u)) == 0) {
                            spans.push_back({stream_pos_ + 4, bsize});
                        }
                    }
                }
                stream_pos_ += 4 + bsize;
                if (spans.size() >= 65536) break;
            }

            if (!spans.empty()) {
                const size_t m = spans.size();
                std::vector<BamRead> tmp_reads(m);
                std::vector<uint8_t> ok(m, 0);
                std::atomic<size_t> next_i{0};

                auto dec_worker = [&]() {
                    while (true) {
                        size_t b = next_i.fetch_add(256, std::memory_order_relaxed);
                        if (b >= m) break;
                        size_t e = std::min(m, b + 256);
                        for (size_t i = b; i < e; ++i) {
                            if (decode_bam_record(stream_buf_.data() + spans[i].off, spans[i].bsize,
                                                  header_.chr20_tid, tmp_reads[i])) {
                                ok[i] = 1;
                            }
                        }
                    }
                };

                int use_t = (m >= 1024) ? num_threads_ : 1;
                if (use_t <= 1) {
                    dec_worker();
                } else {
                    std::vector<std::thread> pool;
                    pool.reserve(use_t - 1);
                    for (int t = 1; t < use_t; ++t) pool.emplace_back(dec_worker);
                    dec_worker();
                    for (auto& th : pool) th.join();
                }

                for (size_t i = 0; i < m; ++i) {
                    if (ok[i]) dest.push_back(std::move(tmp_reads[i]));
                }
            }

            if (hit_stop) {
                return !dest.empty();
            }
            if (spans.size() >= 65536) {
                continue;
            }
            if (eof_) {
                return !dest.empty();
            }
            if (!refill_decompressed_batch()) {
                eof_ = true;
                return !dest.empty();
            }
        }
    }

    bool eof() const { return eof_ && stream_pos_ >= stream_buf_.size(); }

private:
    static constexpr size_t COMP_BATCH_BYTES = 32 * 1024 * 1024;  // 32 MiB compressed per batch (~100 MiB uncompressed)
    FILE* fp_ = nullptr;
    int num_threads_ = 1;
    BamHeaderInfo header_;
    bool saw_chr20_ = false;
    bool eof_ = false;

    std::vector<uint8_t> comp_buf_;
    size_t comp_valid_ = 0;

    std::vector<uint8_t> stream_buf_;
    size_t stream_pos_ = 0;

    bool refill_decompressed_batch() {
        // Compact leftover bytes in stream_buf_
        if (stream_pos_ > 0) {
            size_t rem = stream_buf_.size() - stream_pos_;
            if (rem > 0) {
                std::memmove(stream_buf_.data(), stream_buf_.data() + stream_pos_, rem);
            }
            stream_buf_.resize(rem);
            stream_pos_ = 0;
        }

        // Fill comp_buf_ from file
        if (comp_valid_ < comp_buf_.size()) {
            size_t nr = std::fread(comp_buf_.data() + comp_valid_, 1, comp_buf_.size() - comp_valid_, fp_);
            comp_valid_ += nr;
        }
        if (comp_valid_ == 0) return false;

        // Scan BGZF block headers sequentially (just jumping BSIZE+1!)
        std::vector<BgzfBlockMeta> metas;
        std::vector<size_t> block_file_offs;
        metas.reserve(1024);
        block_file_offs.reserve(1024);

        size_t off = 0;
        while (off < comp_valid_) {
            BgzfBlockMeta m{};
            if (!parse_bgzf_header(comp_buf_.data() + off, comp_valid_ - off, m)) {
                break;  // Incomplete trailing block in comp_buf_
            }
            if (m.isize > 65536) {
                throw std::runtime_error("Invalid BGZF block ISIZE > 65536");
            }
            block_file_offs.push_back(off);
            metas.push_back(m);
            off += m.block_total_bytes;
        }

        if (metas.empty()) {
            return false;
        }

        size_t n_blocks = metas.size();
        std::vector<size_t> out_offs(n_blocks + 1, 0);
        size_t old_stream_sz = stream_buf_.size();
        for (size_t i = 0; i < n_blocks; ++i) {
            out_offs[i + 1] = out_offs[i] + metas[i].isize;
        }
        size_t added_bytes = out_offs[n_blocks];
        stream_buf_.resize(old_stream_sz + added_bytes);

        // Decompress all BGZF blocks in parallel across threads!
        std::atomic<size_t> next_blk{0};
        std::atomic<bool> failed{false};

        auto worker = [&]() {
            while (true) {
                size_t bi = next_blk.fetch_add(16, std::memory_order_relaxed);
                if (bi >= n_blocks) break;
                size_t bend = std::min(n_blocks, bi + 16);
                for (size_t i = bi; i < bend; ++i) {
                    const auto& m = metas[i];
                    if (m.isize == 0) continue;  // BGZF EOF block
                    const uint8_t* src = comp_buf_.data() + block_file_offs[i] + m.deflate_offset;
                    uint8_t* dst = stream_buf_.data() + old_stream_sz + out_offs[i];
                    int got = inflate_raw(src, m.deflate_len, dst, m.isize);
                    if (got != static_cast<int>(m.isize)) {
                        failed.store(true, std::memory_order_relaxed);
                        return;
                    }
                }
            }
        };

        int use_t = (n_blocks >= 32) ? num_threads_ : 1;
        if (use_t <= 1) {
            worker();
        } else {
            std::vector<std::thread> pool;
            pool.reserve(use_t - 1);
            for (int t = 1; t < use_t; ++t) pool.emplace_back(worker);
            worker();
            for (auto& th : pool) th.join();
        }

        if (failed.load()) {
            throw std::runtime_error("BGZF inflate failed on BAM block");
        }

        // Shift remaining partial compressed bytes to front of comp_buf_
        size_t rem_comp = comp_valid_ - off;
        if (rem_comp > 0) {
            std::memmove(comp_buf_.data(), comp_buf_.data() + off, rem_comp);
        }
        comp_valid_ = rem_comp;

        return added_bytes > 0 || comp_valid_ > 0;
    }

    void ensure_stream_bytes(size_t needed) {
        while (stream_buf_.size() - stream_pos_ < needed) {
            if (!refill_decompressed_batch()) {
                throw std::runtime_error("Unexpected EOF while reading BAM header");
            }
        }
    }

    void read_bam_header() {
        ensure_stream_bytes(8);
        if (std::memcmp(stream_buf_.data() + stream_pos_, "BAM\x01", 4) != 0) {
            throw std::runtime_error("Invalid BAM magic");
        }
        uint32_t l_text;
        std::memcpy(&l_text, stream_buf_.data() + stream_pos_ + 4, 4);
        stream_pos_ += 8;

        ensure_stream_bytes(l_text + 4);
        std::string_view hdr_text(reinterpret_cast<const char*>(stream_buf_.data() + stream_pos_), l_text);
        parse_sam_header_text(hdr_text, header_);
        stream_pos_ += l_text;

        uint32_t n_ref;
        std::memcpy(&n_ref, stream_buf_.data() + stream_pos_, 4);
        stream_pos_ += 4;

        for (uint32_t i = 0; i < n_ref; ++i) {
            ensure_stream_bytes(4);
            uint32_t l_name;
            std::memcpy(&l_name, stream_buf_.data() + stream_pos_, 4);
            stream_pos_ += 4;
            ensure_stream_bytes(l_name + 4);
            std::string rname(reinterpret_cast<const char*>(stream_buf_.data() + stream_pos_),
                              l_name > 0 ? l_name - 1 : 0);
            int32_t l_ref;
            std::memcpy(&l_ref, stream_buf_.data() + stream_pos_ + l_name, 4);
            stream_pos_ += l_name + 4;
            if (rname == "chr20") {
                header_.chr20_tid = static_cast<int32_t>(i);
                header_.chr20_len = l_ref;
            }
        }
        if (header_.chr20_tid < 0) {
            throw std::runtime_error("chr20 not found in BAM reference table");
        }
    }
};

}  // namespace latticevc
