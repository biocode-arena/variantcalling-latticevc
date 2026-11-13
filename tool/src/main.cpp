#include "bam.hpp"
#include "error_model.hpp"
#include "fasta.hpp"
#include "realign_caller.hpp"
#include "vcf.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <thread>
#include <vector>

int main(int argc, char** argv) {
    if (argc < 5) {
        std::fprintf(stderr, "Usage: %s <reads.bam> <ref.fa> <out.vcf> <threads>\n", argv[0]);
        return 1;
    }

    const std::string bam_path = argv[1];
    const std::string ref_path = argv[2];
    const std::string out_path = argv[3];
    const int num_threads = std::max(1, std::atoi(argv[4]));

    try {
        using namespace latticevc;
        auto t0 = std::chrono::steady_clock::now();

        ReferenceContig ref = load_fasta_contig(ref_path, "chr20");
        BgzfStreamReader reader(bam_path, num_threads);
        const Platform platform = reader.header().platform;

        CalibratedErrorModel error_model;
        error_model.init_defaults(platform);

        const int32_t chr_len = static_cast<int32_t>(ref.seq.size());
        constexpr int32_t MACRO_WIN = 4000000;   // 4 Mb streaming macro-window
        constexpr int32_t SUB_WIN   = 25000;     // 25 kb parallel sub-region for fine load balancing across 8 threads
        constexpr int32_t OVERLAP   = 2000;

        std::vector<VcfCall> all_calls;
        all_calls.reserve(131072);

        std::vector<BamRead> window_reads;
        std::vector<BamRead> carry_reads;
        window_reads.reserve(1000000);

        for (int32_t win_start = 0; win_start < chr_len; win_start += MACRO_WIN) {
            int32_t win_end = std::min(chr_len, win_start + MACRO_WIN);
            window_reads.swap(carry_reads);
            carry_reads.clear();

            reader.read_window_reads(win_end + OVERLAP, window_reads);

            if (!window_reads.empty()) {
                if (!std::is_sorted(window_reads.begin(), window_reads.end(),
                                    [](const BamRead& a, const BamRead& b) { return a.pos < b.pos; })) {
                    std::stable_sort(window_reads.begin(), window_reads.end(),
                                     [](const BamRead& a, const BamRead& b) { return a.pos < b.pos; });
                }
                // Self-calibrate empirical substitution & homopolymer indel rates on the first non-empty read batch
                if (!error_model.calibrated && window_reads.size() >= 500) {
                    error_model.calibrate(ref, platform, window_reads);
                }

                int n_subs = (win_end - win_start + SUB_WIN - 1) / SUB_WIN;
                std::vector<std::vector<VcfCall>> sub_calls(n_subs);
                std::atomic<int> next_sub{0};

                auto worker = [&]() {
                    while (true) {
                        int si = next_sub.fetch_add(1, std::memory_order_relaxed);
                        if (si >= n_subs) break;
                        int32_t s_beg = win_start + si * SUB_WIN;
                        int32_t s_end = std::min(win_end, s_beg + SUB_WIN);

                        auto it_hi = std::lower_bound(
                            window_reads.begin(), window_reads.end(), s_end + OVERLAP,
                            [](const BamRead& r, int32_t p) { return r.pos < p; }
                        );
                        size_t idx_end = static_cast<size_t>(it_hi - window_reads.begin());

                        int32_t max_read_span = (platform == Platform::ILLUMINA) ? 2000 : 600000;
                        auto it_lo = std::lower_bound(
                            window_reads.begin(), it_hi, s_beg - max_read_span,
                            [](const BamRead& r, int32_t p) { return r.pos < p; }
                        );
                        size_t idx_beg = static_cast<size_t>(it_lo - window_reads.begin());

                        if (idx_beg < idx_end) {
                            call_subregion_v2(
                                ref, error_model, window_reads, idx_beg, idx_end,
                                s_beg, s_end, sub_calls[si]
                            );
                        }
                    }
                };

                int use_t = std::min(num_threads, n_subs);
                if (use_t <= 1) {
                    worker();
                } else {
                    std::vector<std::thread> threads;
                    threads.reserve(use_t - 1);
                    for (int t = 1; t < use_t; ++t) threads.emplace_back(worker);
                    worker();
                    for (auto& th : threads) th.join();
                }

                for (int si = 0; si < n_subs; ++si) {
                    for (auto& c : sub_calls[si]) {
                        all_calls.push_back(std::move(c));
                    }
                }

                for (auto& r : window_reads) {
                    if (r.end > win_end - OVERLAP) {
                        carry_reads.push_back(std::move(r));
                    }
                }
                window_reads.clear();
            }

            if (reader.eof() && carry_reads.empty()) break;
        }

        // Deduplicate any calls that normalized to the exact same pos0 + ref
        std::stable_sort(all_calls.begin(), all_calls.end(), [](const VcfCall& a, const VcfCall& b) {
            if (a.pos0 != b.pos0) return a.pos0 < b.pos0;
            return a.qual > b.qual;
        });
        std::vector<VcfCall> dedup_calls;
        dedup_calls.reserve(all_calls.size());
        for (auto& c : all_calls) {
            if (!dedup_calls.empty() && dedup_calls.back().pos0 == c.pos0 && dedup_calls.back().ref == c.ref) {
                continue;
            }
            dedup_calls.push_back(std::move(c));
        }

        write_vcf_file(out_path, reader.header().sample_name, ref.seq, dedup_calls);

        auto t1 = std::chrono::steady_clock::now();
        double elapsed = std::chrono::duration<double>(t1 - t0).count();
        std::fprintf(stderr, "[LatticeVC] Platform=%s Calls=%zu Elapsed=%.3fs\n",
                     platform_name(platform), dedup_calls.size(), elapsed);
        return 0;
    } catch (const std::exception& ex) {
        std::fprintf(stderr, "[LatticeVC ERROR] %s\n", ex.what());
        return 1;
    }
}
