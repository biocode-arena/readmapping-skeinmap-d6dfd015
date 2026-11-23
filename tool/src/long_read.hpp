#pragma once

#include "align.hpp"
#include "common.hpp"
#include "gzip_reader.hpp"
#include "ref_genome.hpp"
#include <condition_variable>
#include <queue>

namespace skein {

// Parallel Count-Min-Sketch Weighted Minimizer Index for ONT & PacBio HiFi long reads.
// Uses compact 1-bit frozen heavy-kmer bitsets (8x smaller than byte counters, L3-cache resident).
class LongReadIndex {
public:
    int k = 15;
    int w = 10;
    int p_bits = 22;
    uint64_t k_mask = 0;

    size_t cms_mask = 0;
    uint8_t heavy_thresh = 18;
    std::vector<uint64_t> heavy_bits1;
    std::vector<uint64_t> heavy_bits2;

    std::vector<uint64_t> keys;
    std::vector<uint32_t> vals; // (linear_ref_pos << 1) | ref_strand
    std::vector<uint32_t> prefix;
    uint32_t occ_cap = 300;

    struct Minimizer {
        uint64_t key;
        uint32_t pos;
        uint8_t strand;
    };

    void configure(bool is_hifi, uint64_t genome_len) {
        if (is_hifi) {
            k = 19;
            w = 15;
        } else {
            k = 15;
            w = 10;
        }
        k_mask = (1ULL << (2 * k)) - 1;
        if (genome_len < 20000000ULL) {
            p_bits = 20;
            cms_mask = (1ULL << 22) - 1; // 4M bits = 0.5 MB x 2
        } else if (genome_len < 80000000ULL) {
            p_bits = 22;
            cms_mask = (1ULL << 24) - 1; // 16M bits = 2 MB x 2
        } else {
            p_bits = 23;
            cms_mask = (1ULL << 25) - 1; // 32M bits = 4 MB x 2
        }
        heavy_thresh = 18;
    }

    inline bool is_heavy(uint64_t canon) const noexcept {
        uint64_t h1 = hash64(canon) & cms_mask;
        if (((heavy_bits1[h1 >> 6] >> (h1 & 63)) & 1ULL) == 0) return false;
        uint64_t h2 = hash64(canon ^ 0x517cc1b727220a95ULL) & cms_mask;
        return ((heavy_bits2[h2 >> 6] >> (h2 & 63)) & 1ULL) != 0;
    }

    void extract_minimizers(const uint8_t* seq, uint32_t len, uint32_t base_offset,
                            std::vector<Minimizer>& out) const {
        out.clear();
        if (static_cast<int>(len) < k) return;

        struct WinItem {
            uint64_t prio;
            uint64_t key;
            uint32_t pos;
            uint8_t strand;
        };
        WinItem dq[64];
        uint32_t dq_head = 0, dq_tail = 0;

        const int k_shift = 2 * (k - 1);
        uint64_t kf = 0, kr = 0;
        uint32_t valid = 0;
        uint32_t last_emitted = std::numeric_limits<uint32_t>::max();

        for (uint32_t i = 0; i < len; ++i) {
            uint8_t b = seq[i];
            if (b >= 4) {
                valid = 0;
                kf = kr = 0;
                dq_head = dq_tail = 0;
                continue;
            }
            kf = ((kf << 2) | b) & k_mask;
            kr = (kr >> 2) | (static_cast<uint64_t>(3u - b) << k_shift);
            ++valid;

            if (static_cast<int>(valid) >= k) {
                uint32_t kpos = i - static_cast<uint32_t>(k - 1);
                uint8_t st = (kf < kr) ? 0 : 1;
                uint64_t canon = (st == 0) ? kf : kr;
                uint64_t key = mix_kmer64(canon, k_mask);
                uint64_t prio = hash64(canon) >> 1;
                if (is_heavy(canon)) prio |= (1ULL << 63);

                while (dq_tail != dq_head && dq[(dq_tail - 1) & 63].prio > prio) {
                    --dq_tail;
                }
                dq[dq_tail & 63] = {prio, key, kpos, st};
                ++dq_tail;

                uint32_t win_start = (kpos + 1 >= static_cast<uint32_t>(w)) ? (kpos + 1 - static_cast<uint32_t>(w)) : 0;
                while (dq_head != dq_tail && dq[dq_head & 63].pos < win_start) {
                    ++dq_head;
                }

                if (static_cast<int>(valid) >= k + w - 1) {
                    const auto& best = dq[dq_head & 63];
                    if (best.pos != last_emitted) {
                        last_emitted = best.pos;
                        out.push_back({best.key, base_offset + best.pos, best.strand});
                    }
                }
            }
        }
        if (out.empty() && dq_head != dq_tail) {
            const auto& best = dq[dq_head & 63];
            out.push_back({best.key, base_offset + best.pos, best.strand});
        }
    }

    void build(const RefGenome& ref, bool is_hifi, int threads) {
        configure(is_hifi, ref.total_bases);
        threads = std::max(1, threads);

        const size_t cms_sz = cms_mask + 1;
        std::vector<std::atomic<uint8_t>> acms1(cms_sz);
        std::vector<std::atomic<uint8_t>> acms2(cms_sz);
        for (size_t i = 0; i < cms_sz; ++i) {
            acms1[i].store(0, std::memory_order_relaxed);
            acms2[i].store(0, std::memory_order_relaxed);
        }

        struct Chunk {
            uint32_t c_idx;
            uint32_t start;
            uint32_t end;
        };
        std::vector<Chunk> chunks;
        const uint32_t CHUNK_SZ = 1u << 19;
        for (uint32_t c = 0; c < ref.contigs.size(); ++c) {
            uint32_t clen = ref.contigs[c].len;
            if (static_cast<int>(clen) < k) continue;
            for (uint32_t st = 0; st < clen; st += CHUNK_SZ) {
                chunks.push_back({c, st, std::min(clen, st + CHUNK_SZ)});
            }
        }

        // Pass 1: parallel CMS heavy k-mer counting
        {
            std::atomic<size_t> next_ch{0};
            const int k_shift = 2 * (k - 1);
            auto cms_worker = [&]() {
                while (true) {
                    size_t ci = next_ch.fetch_add(1, std::memory_order_relaxed);
                    if (ci >= chunks.size()) break;
                    const auto& ch = chunks[ci];
                    const auto& ctg = ref.contigs[ch.c_idx];
                    uint32_t ext_end = std::min(ctg.len, ch.end + static_cast<uint32_t>(k - 1));
                    const uint8_t* ptr = ref.seq.data() + ctg.offset + ch.start;
                    uint32_t slen = ext_end - ch.start;
                    uint64_t kf = 0, kr = 0;
                    uint32_t valid = 0;
                    for (uint32_t i = 0; i < slen; ++i) {
                        uint8_t b = ptr[i];
                        if (b >= 4) { valid = 0; kf = kr = 0; continue; }
                        kf = ((kf << 2) | b) & k_mask;
                        kr = (kr >> 2) | (static_cast<uint64_t>(3u - b) << k_shift);
                        if (++valid >= static_cast<uint32_t>(k)) {
                            uint64_t canon = (kf < kr) ? kf : kr;
                            uint64_t h1 = hash64(canon) & cms_mask;
                            if (acms1[h1].load(std::memory_order_relaxed) < heavy_thresh) {
                                acms1[h1].fetch_add(1, std::memory_order_relaxed);
                            }
                            uint64_t h2 = hash64(canon ^ 0x517cc1b727220a95ULL) & cms_mask;
                            if (acms2[h2].load(std::memory_order_relaxed) < heavy_thresh) {
                                acms2[h2].fetch_add(1, std::memory_order_relaxed);
                            }
                        }
                    }
                }
            };
            std::vector<std::thread> pool;
            for (int t = 0; t < threads; ++t) pool.emplace_back(cms_worker);
            for (auto& th : pool) th.join();
        }

        // Pack into compact 1-bit heavy bitsets (8x smaller -> L3 cache resident!)
        const size_t n_words = cms_sz >> 6;
        heavy_bits1.assign(n_words, 0);
        heavy_bits2.assign(n_words, 0);
        for (size_t w_i = 0; w_i < n_words; ++w_i) {
            uint64_t m1 = 0, m2 = 0;
            size_t base = w_i << 6;
            for (int b = 0; b < 64; ++b) {
                if (acms1[base + b].load(std::memory_order_relaxed) >= heavy_thresh) m1 |= (1ULL << b);
                if (acms2[base + b].load(std::memory_order_relaxed) >= heavy_thresh) m2 |= (1ULL << b);
            }
            heavy_bits1[w_i] = m1;
            heavy_bits2[w_i] = m2;
        }
        std::vector<std::atomic<uint8_t>>().swap(acms1);
        std::vector<std::atomic<uint8_t>>().swap(acms2);

        // Pass 2: parallel weighted minimizer extraction into 256 coarse buckets
        struct RawEntry {
            uint64_t key;
            uint32_t val;
        };
        static constexpr int N_BUCKETS = 256;
        const int key_shift_b = 2 * k - 8;
        std::vector<std::vector<std::vector<RawEntry>>> thread_buckets(
            static_cast<size_t>(threads),
            std::vector<std::vector<RawEntry>>(N_BUCKETS));

        {
            std::atomic<size_t> next_ch{0};
            auto ext_worker = [&](int tid) {
                auto& my_b = thread_buckets[static_cast<size_t>(tid)];
                std::vector<Minimizer> mins;
                mins.reserve(CHUNK_SZ / 4);
                while (true) {
                    size_t ci = next_ch.fetch_add(1, std::memory_order_relaxed);
                    if (ci >= chunks.size()) break;
                    const auto& ch = chunks[ci];
                    const auto& ctg = ref.contigs[ch.c_idx];
                    uint32_t pre = (ch.start >= static_cast<uint32_t>(w + k)) ? (ch.start - static_cast<uint32_t>(w + k)) : 0;
                    uint32_t post = std::min(ctg.len, ch.end + static_cast<uint32_t>(w + k));
                    extract_minimizers(ref.seq.data() + ctg.offset + pre, post - pre,
                                       ctg.offset + pre, mins);
                    uint32_t emit_lo = ctg.offset + ch.start;
                    uint32_t emit_hi = ctg.offset + ch.end;
                    for (const auto& m : mins) {
                        if (m.pos >= emit_lo && m.pos < emit_hi) {
                            uint32_t val = (m.pos << 1) | m.strand;
                            my_b[(m.key >> key_shift_b) & 255].push_back({m.key, val});
                        }
                    }
                }
            };
            std::vector<std::thread> pool;
            for (int t = 0; t < threads; ++t) pool.emplace_back(ext_worker, t);
            for (auto& th : pool) th.join();
        }

        std::array<size_t, N_BUCKETS + 1> b_off{};
        b_off[0] = 0;
        for (int b = 0; b < N_BUCKETS; ++b) {
            size_t cnt = 0;
            for (int t = 0; t < threads; ++t) cnt += thread_buckets[t][b].size();
            b_off[b + 1] = b_off[b] + cnt;
        }
        size_t total = b_off[N_BUCKETS];
        keys.resize(total);
        vals.resize(total);

        {
            std::atomic<int> next_b{0};
            auto sort_worker = [&]() {
                std::vector<RawEntry> buf;
                while (true) {
                    int b = next_b.fetch_add(1, std::memory_order_relaxed);
                    if (b >= N_BUCKETS) break;
                    size_t bsz = b_off[b + 1] - b_off[b];
                    if (bsz == 0) continue;
                    buf.clear();
                    buf.reserve(bsz);
                    for (int t = 0; t < threads; ++t) {
                        auto& tb = thread_buckets[t][b];
                        buf.insert(buf.end(), tb.begin(), tb.end());
                        std::vector<RawEntry>().swap(tb);
                    }
                    std::sort(buf.begin(), buf.end(), [](const RawEntry& a, const RawEntry& b) {
                        if (a.key != b.key) return a.key < b.key;
                        return a.val < b.val;
                    });
                    size_t out_i = b_off[b];
                    for (size_t i = 0; i < bsz; ++i) {
                        keys[out_i + i] = buf[i].key;
                        vals[out_i + i] = buf[i].val;
                    }
                }
            };
            std::vector<std::thread> pool;
            for (int t = 0; t < threads; ++t) pool.emplace_back(sort_worker);
            for (auto& th : pool) th.join();
        }

        const size_t n_pref = 1ULL << p_bits;
        const int shift = 2 * k - p_bits;
        prefix.assign(n_pref + 1, 0);
        for (size_t i = 0; i < total; ++i) {
            prefix[(keys[i] >> shift) + 1]++;
        }
        for (size_t i = 1; i <= n_pref; ++i) {
            prefix[i] += prefix[i - 1];
        }

        // Compute adaptive frequency cutoff (99.95th percentile of distinct minimizer counts, clamped [200, 600])
        std::vector<uint32_t> high_cnts;
        size_t n_distinct = 0;
        for (size_t i = 0; i < total; ) {
            size_t j = i + 1;
            while (j < total && keys[j] == keys[i]) ++j;
            uint32_t cnt = static_cast<uint32_t>(j - i);
            ++n_distinct;
            if (cnt >= 100) high_cnts.push_back(cnt);
            i = j;
        }
        if (!high_cnts.empty() && n_distinct > 0) {
            std::sort(high_cnts.begin(), high_cnts.end(), std::greater<uint32_t>());
            size_t idx_cut = static_cast<size_t>(n_distinct * 0.0005);
            if (idx_cut < high_cnts.size()) {
                occ_cap = std::clamp<uint32_t>(high_cnts[idx_cut], 200, 600);
            } else {
                occ_cap = 350;
            }
        } else {
            occ_cap = 350;
        }
    }

    inline std::pair<uint32_t, uint32_t> lookup(uint64_t key) const noexcept {
        const uint32_t pb = static_cast<uint32_t>(key >> (2 * k - p_bits));
        uint32_t lo = prefix[pb];
        uint32_t hi = prefix[pb + 1];
        if (lo == hi) return {0, 0};

        uint32_t a = lo, b = hi;
        if (hi - lo <= 16) {
            while (a < hi && keys[a] < key) ++a;
            uint32_t st = a;
            while (a < hi && keys[a] == key) ++a;
            return {st, a};
        }
        while (a < b) {
            uint32_t mid = a + ((b - a) >> 1);
            if (keys[mid] < key) a = mid + 1;
            else b = mid;
        }
        uint32_t st = a;
        if (st == hi || keys[st] != key) return {0, 0};
        b = hi;
        while (a < b) {
            uint32_t mid = a + ((b - a) >> 1);
            if (keys[mid] <= key) a = mid + 1;
            else b = mid;
        }
        return {st, a};
    }
};

class LongReadMapper {
public:
    const RefGenome& ref;
    const LongReadIndex& idx;
    bool is_hifi;
    AlignParams ap;

    int bw_chain = 1000;
    int max_dist_x = 10000;
    int max_dist_y = 5000;
    int zdrop = 400;

    LongReadMapper(const RefGenome& r, const LongReadIndex& i, bool hifi)
        : ref(r), idx(i), is_hifi(hifi)
    {
        if (is_hifi) {
            ap = {2, 4, 1, 6, 2, 0};
            bw_chain = 500;
            max_dist_x = 5000;
            max_dist_y = 5000;
            zdrop = 400;
        } else {
            ap = {2, 4, 1, 4, 2, 0};
            bw_chain = 1000;
            max_dist_x = 10000;
            max_dist_y = 5000;
            zdrop = 400;
        }
    }

    struct Anchor {
        uint32_t ref_pos;
        uint32_t q_pos;
        uint8_t strand;
    };

    struct Chain {
        int32_t chain_score = 0;
        int32_t align_score = -1000000;
        bool aligned = false;
        int32_t ctg = -1;
        uint8_t strand = 0;
        uint32_t q_start = 0, q_end = 0;
        uint32_t r_start = 0, r_end = 0;
        std::vector<std::pair<uint32_t, uint32_t>> anchors;
        bool is_secondary = false;
        int parent_idx = -1;
    };

    struct WorkerScratch {
        std::vector<uint8_t> q_fwd, q_rc;
        std::vector<LongReadIndex::Minimizer> q_mins;
        std::vector<std::pair<uint32_t, uint32_t>> q_ranges;
        std::vector<uint8_t> selected;
        std::vector<Anchor> anchors;
        std::vector<int32_t> anc_ctg;
        std::vector<int32_t> dp_f;
        std::vector<int32_t> dp_p;
        std::vector<uint8_t> used;
        std::vector<std::pair<int32_t, uint32_t>> endpoints;
        AlignScratch align_sc;
    };

    struct LongReadResult {
        bool mapped = false;
        int32_t ctg = -1;
        int32_t pos = 0;
        uint8_t strand = 0;
        uint8_t mapq = 0;
        std::vector<CigarOp> cigar;
    };

    int32_t align_chain(
        const Chain& ch,
        const uint8_t* q_seq, int q_len,
        bool emit_cigar,
        int32_t& out_ref_start,
        std::vector<CigarOp>& out_cigar,
        AlignScratch& asc) const
    {
        if (ch.anchors.empty() || ch.ctg < 0) return -1000000;
        const auto& ci = ref.contigs[static_cast<size_t>(ch.ctg)];
        const uint8_t* r_seq = ref.seq.data() + ci.offset;
        const int r_len = static_cast<int>(ci.len);
        const int k = idx.k;

        if (emit_cigar) out_cigar.clear();

        int32_t r0 = static_cast<int32_t>(ch.anchors[0].first);
        int32_t q0 = static_cast<int32_t>(ch.anchors[0].second);
        int32_t total_score = 0;
        int32_t ref_start = r0;
        int32_t left_clip = q0;

        ExtResult left_ext;
        if (q0 > 0 && r0 > 0) {
            int max_lq = std::min(q0, 4000);
            int max_lr = std::min(r0, max_lq + 128);
            asc.lr_rq.resize(static_cast<size_t>(max_lq));
            asc.lr_rr.resize(static_cast<size_t>(max_lr));
            for (int i = 0; i < max_lq; ++i) asc.lr_rq[i] = q_seq[q0 - 1 - i];
            for (int j = 0; j < max_lr; ++j) asc.lr_rr[j] = r_seq[r0 - 1 - j];
            left_ext = align_lr_extend(asc.lr_rq.data(), max_lq, asc.lr_rr.data(), max_lr,
                                       64, zdrop, ap, emit_cigar, asc);
            if (left_ext.score > 0) {
                total_score += left_ext.score;
                ref_start = r0 - left_ext.t_used;
                left_clip = q0 - left_ext.q_used;
            }
        }
        out_ref_start = ref_start;

        if (emit_cigar) {
            if (left_clip > 0) push_cigar(out_cigar, 'S', static_cast<uint32_t>(left_clip));
            if (left_ext.score > 0) {
                for (auto it = left_ext.cigar.rbegin(); it != left_ext.cigar.rend(); ++it) {
                    push_cigar(out_cigar, it->op, it->len);
                }
            }
        }

        int32_t cur_r = r0;
        int32_t cur_q = q0;
        for (size_t ai = 0; ai < ch.anchors.size(); ++ai) {
            int32_t ar = static_cast<int32_t>(ch.anchors[ai].first);
            int32_t aq = static_cast<int32_t>(ch.anchors[ai].second);

            if (ar < cur_r || aq < cur_q) {
                int32_t ov = std::max(cur_r - ar, cur_q - aq);
                if (ov >= k) continue;
                ar += ov;
                aq += ov;
                int32_t rem_k = k - ov;
                if (ar > cur_r || aq > cur_q) {
                    total_score += align_lr_gap(q_seq + cur_q, aq - cur_q,
                                                r_seq + cur_r, ar - cur_r,
                                                ap, emit_cigar, out_cigar, asc);
                }
                if (ar + rem_k <= r_len && aq + rem_k <= q_len) {
                    total_score += rem_k * ap.match;
                    if (emit_cigar) push_cigar(out_cigar, 'M', static_cast<uint32_t>(rem_k));
                    cur_r = ar + rem_k;
                    cur_q = aq + rem_k;
                }
                continue;
            }

            if (ar > cur_r || aq > cur_q) {
                total_score += align_lr_gap(q_seq + cur_q, aq - cur_q,
                                            r_seq + cur_r, ar - cur_r,
                                            ap, emit_cigar, out_cigar, asc);
            }
            int32_t take = std::min({k, r_len - ar, q_len - aq});
            if (take > 0) {
                total_score += take * ap.match;
                if (emit_cigar) push_cigar(out_cigar, 'M', static_cast<uint32_t>(take));
                cur_r = ar + take;
                cur_q = aq + take;
            }
        }

        int32_t right_q_rem = q_len - cur_q;
        int32_t right_r_rem = r_len - cur_r;
        int32_t right_clip = right_q_rem;
        if (right_q_rem > 0 && right_r_rem > 0) {
            auto right_ext = align_lr_extend(q_seq + cur_q, right_q_rem,
                                             r_seq + cur_r, right_r_rem,
                                             64, zdrop, ap, emit_cigar, asc);
            if (right_ext.score > 0) {
                total_score += right_ext.score;
                right_clip = right_q_rem - right_ext.q_used;
                if (emit_cigar) {
                    for (const auto& op : right_ext.cigar) {
                        push_cigar(out_cigar, op.op, op.len);
                    }
                }
            }
        }
        if (emit_cigar && right_clip > 0) {
            push_cigar(out_cigar, 'S', static_cast<uint32_t>(right_clip));
        }

        return total_score;
    }

    void map_read(const FastqRead& read, LongReadResult& res, WorkerScratch& ws) const {
        res = LongReadResult{};
        const int L = static_cast<int>(read.seq.size());
        if (L < idx.k) return;

        encode_seq(read.seq, ws.q_fwd);
        revcomp_2bit(ws.q_fwd, ws.q_rc);

        idx.extract_minimizers(ws.q_fwd.data(), static_cast<uint32_t>(L), 0, ws.q_mins);
        if (ws.q_mins.empty()) return;

        const size_t nm = ws.q_mins.size();
        ws.q_ranges.resize(nm);
        for (size_t i = 0; i < nm; ++i) {
            ws.q_ranges[i] = idx.lookup(ws.q_mins[i].key);
        }

        // --- Two-Tier Uniform Repeat-Thinning Seed Selection (ZERO prefix truncation!) ---
        // Tier 1: keep ALL informative low-copy minimizers (occ <= LOW_OCC = 24) across entire read.
        // Tier 2: in any bin of size BIN_SZ lacking a Tier-1 seed (e.g. inside a TE or heterochromatin),
        //         select the single lowest-occ minimizer (up to occ_cap, or 2000 inside long deserts).
        ws.selected.assign(nm, 0);
        const uint32_t LOW_OCC = 24;
        const uint32_t BIN_SZ = is_hifi ? 180u : 120u;
        const uint32_t cap = idx.occ_cap;

        for (size_t i = 0; i < nm; ++i) {
            uint32_t occ = ws.q_ranges[i].second - ws.q_ranges[i].first;
            if (occ > 0 && occ <= LOW_OCC) {
                ws.selected[i] = 1;
            }
        }

        // Scan bins across the entire read uniformly
        size_t cur_i = 0;
        for (uint32_t bin_start = 0; bin_start < static_cast<uint32_t>(L); bin_start += BIN_SZ) {
            uint32_t bin_end = bin_start + BIN_SZ;
            while (cur_i < nm && ws.q_mins[cur_i].pos < bin_start) ++cur_i;
            bool has_low = false;
            size_t best_j = nm;
            uint32_t best_occ = cap + 1;
            for (size_t j = cur_i; j < nm && ws.q_mins[j].pos < bin_end; ++j) {
                if (ws.selected[j]) { has_low = true; break; }
                uint32_t occ = ws.q_ranges[j].second - ws.q_ranges[j].first;
                if (occ > 0 && occ < best_occ) {
                    best_occ = occ;
                    best_j = j;
                }
            }
            if (!has_low && best_j < nm) {
                ws.selected[best_j] = 1;
            }
        }

        // Desert recovery: if any interval >= 700 bp still has no selected seed (ultra-high-copy repeat > occ_cap),
        // OR if the entire read has < 3 selected seeds (e.g., a 500 bp read inside a high-copy repeat!),
        // pick lowest-occ seed per 200 bp bin up to occ <= 4000.
        auto recover_desert = [&](uint32_t q_lo, uint32_t q_hi, size_t idx_lo, size_t idx_hi, bool force) {
            if (!force && q_hi <= q_lo + 700) return;
            const uint32_t max_rec_occ = std::max<uint32_t>(cap * 8, 4000);
            const uint32_t step_b = force ? 120u : 250u;
            for (uint32_t bs = q_lo; bs < q_hi; bs += step_b) {
                uint32_t be = bs + step_b;
                size_t best_j = nm;
                uint32_t best_occ = max_rec_occ + 1;
                for (size_t j = idx_lo; j < idx_hi; ++j) {
                    uint32_t qp = ws.q_mins[j].pos;
                    if (qp < bs) continue;
                    if (qp >= be) break;
                    uint32_t occ = ws.q_ranges[j].second - ws.q_ranges[j].first;
                    if (occ > 0 && occ < best_occ) {
                        best_occ = occ;
                        best_j = j;
                    }
                }
                if (best_j < nm) ws.selected[best_j] = 1;
            }
        };
        uint32_t last_cov_q = 0;
        size_t desert_idx = 0;
        size_t n_sel = 0;
        for (size_t i = 0; i < nm; ++i) {
            if (ws.selected[i]) {
                ++n_sel;
                if (ws.q_mins[i].pos > last_cov_q + 700) {
                    recover_desert(last_cov_q, ws.q_mins[i].pos, desert_idx, i, false);
                }
                last_cov_q = ws.q_mins[i].pos;
                desert_idx = i + 1;
            }
        }
        if (n_sel < 3) {
            recover_desert(0, static_cast<uint32_t>(L), 0, nm, true);
        } else if (static_cast<uint32_t>(L) > last_cov_q + 700) {
            recover_desert(last_cov_q, static_cast<uint32_t>(L), desert_idx, nm, false);
        }

        // Emit anchors and run chaining (with automatic forced repeat-recovery retry if chains empty!)
        std::vector<Chain> chains;
        chains.reserve(32);

        for (int attempt = 0; attempt < 2; ++attempt) {
            if (attempt == 1) {
                // Retry for short noisy reads embedded inside ultra-high-copy repeats where random
                // sequencing errors created isolated low-occ noise seeds and prevented desert recovery!
                bool any_unselected = false;
                for (size_t i = 0; i < nm; ++i) {
                    if (!ws.selected[i] && ws.q_ranges[i].second > ws.q_ranges[i].first) {
                        any_unselected = true;
                        break;
                    }
                }
                if (!any_unselected) break;
                recover_desert(0, static_cast<uint32_t>(L), 0, nm, true);
            }

            size_t total_est = 0;
            for (size_t i = 0; i < nm; ++i) {
                if (!ws.selected[i]) continue;
                uint32_t occ = ws.q_ranges[i].second - ws.q_ranges[i].first;
                total_est += std::min<uint32_t>(occ, attempt == 0 ? cap : std::max<uint32_t>(cap * 4, 2000));
            }
            const uint32_t max_per_seed = (attempt == 0)
                                              ? ((total_est > 160000) ? std::max<uint32_t>(40, cap / 4) : cap)
                                              : std::max<uint32_t>(cap * 2, 1000);

            ws.anchors.clear();
            ws.anchors.reserve(std::min<size_t>(total_est, 200000));
            for (size_t i = 0; i < nm; ++i) {
                if (!ws.selected[i]) continue;
                auto [lo, hi] = ws.q_ranges[i];
                uint32_t occ = hi - lo;
                if (occ == 0) continue;
                uint32_t step = (occ > max_per_seed) ? std::max(1u, occ / max_per_seed) : 1u;
                uint32_t qp_fwd = ws.q_mins[i].pos;
                uint32_t qp_rc = static_cast<uint32_t>(L - idx.k) - qp_fwd;
                uint8_t q_st = ws.q_mins[i].strand;
                for (uint32_t p = lo; p < hi; p += step) {
                    uint32_t v = idx.vals[p];
                    uint32_t rpos = v >> 1;
                    uint8_t r_st = static_cast<uint8_t>(v & 1);
                    uint8_t aln_st = q_st ^ r_st;
                    ws.anchors.push_back({rpos, (aln_st == 0) ? qp_fwd : qp_rc, aln_st});
                }
            }

            if (ws.anchors.empty()) continue;

            std::sort(ws.anchors.begin(), ws.anchors.end(), [](const Anchor& a, const Anchor& b) {
                if (a.strand != b.strand) return a.strand < b.strand;
                if (a.ref_pos != b.ref_pos) return a.ref_pos < b.ref_pos;
                return a.q_pos < b.q_pos;
            });

            // --- Co-linear Chaining DP ---
            const size_t na = ws.anchors.size();
            ws.dp_f.resize(na);
            ws.dp_p.resize(na);
            ws.anc_ctg.resize(na);
            const int k = idx.k;
            const float chn_pen_gap = 0.01f * static_cast<float>(k);
            const int max_iter = 50;
            const int max_skip = 20;

            int cur_c = -1;
            uint32_t cur_lo = 0, cur_hi = 0;
            for (size_t i = 0; i < na; ++i) {
                uint32_t rp = ws.anchors[i].ref_pos;
                if (cur_c < 0 || rp < cur_lo || rp >= cur_hi) {
                    cur_c = ref.pos_to_contig(rp);
                    if (cur_c >= 0) {
                        cur_lo = ref.contigs[static_cast<size_t>(cur_c)].offset;
                        cur_hi = cur_lo + ref.contigs[static_cast<size_t>(cur_c)].len;
                    } else {
                        cur_lo = cur_hi = 0;
                    }
                }
                ws.anc_ctg[i] = cur_c;
            }

            for (size_t i = 0; i < na; ++i) {
                const uint32_t ri = ws.anchors[i].ref_pos;
                const uint32_t qi = ws.anchors[i].q_pos;
                const uint8_t si = ws.anchors[i].strand;
                const int32_t ci = ws.anc_ctg[i];

                int32_t best_f = k;
                int32_t best_j = -1;
                int n_skip = 0;
                int n_iter = 0;

                for (int64_t j = static_cast<int64_t>(i) - 1; j >= 0; --j) {
                    if (ws.anchors[j].strand != si || ws.anc_ctg[j] != ci) break;
                    int32_t dr = static_cast<int32_t>(ri - ws.anchors[j].ref_pos);
                    if (dr > max_dist_x) break;
                    if (dr == 0) continue;

                    int32_t dq = static_cast<int32_t>(qi) - static_cast<int32_t>(ws.anchors[j].q_pos);
                    if (dq <= 0 || dq > max_dist_y) continue;

                    int32_t dd = std::abs(dr - dq);
                    if (dd > bw_chain) continue;

                    int32_t alpha = std::min({dr, dq, k});
                    int32_t pen = 0;
                    if (dd > 0) {
                        int32_t log2_dd = 31 - __builtin_clz(static_cast<uint32_t>(dd));
                        pen = static_cast<int32_t>(chn_pen_gap * static_cast<float>(dd)) + (log2_dd >> 1);
                    }
                    int32_t sc = ws.dp_f[j] + alpha - pen;
                    if (sc > best_f) {
                        best_f = sc;
                        best_j = static_cast<int32_t>(j);
                        if (n_skip > 0) --n_skip;
                    } else if (best_j >= 0) {
                        if (++n_skip >= max_skip) break;
                    }
                    if (++n_iter >= max_iter) break;
                }
                ws.dp_f[i] = best_f;
                ws.dp_p[i] = best_j;
            }

            ws.endpoints.clear();
            const int32_t min_chain_score = std::min(40, std::max(k + 5, L / 15));
            for (size_t i = 0; i < na; ++i) {
                if (ws.dp_f[i] >= min_chain_score) {
                    ws.endpoints.emplace_back(ws.dp_f[i], static_cast<uint32_t>(i));
                }
            }
            if (ws.endpoints.empty()) continue;

            std::sort(ws.endpoints.begin(), ws.endpoints.end(), [](const auto& a, const auto& b) {
                return a.first > b.first;
            });

            ws.used.assign(na, 0);
            const int min_anchors = (L >= 1000) ? 3 : 2;

            for (const auto& [end_f, end_idx] : ws.endpoints) {
                if (ws.used[end_idx]) continue;
                if (chains.size() >= 64 && end_f < chains[0].chain_score / 3) break;

                int32_t c = ws.anc_ctg[end_idx];
                if (c < 0) continue;
                uint32_t c_off = ref.contigs[static_cast<size_t>(c)].offset;

                std::vector<uint32_t> path;
                int32_t cur = static_cast<int32_t>(end_idx);
                while (cur >= 0 && !ws.used[cur]) {
                    ws.used[cur] = 1;
                    path.push_back(static_cast<uint32_t>(cur));
                    cur = ws.dp_p[cur];
                }
                if (static_cast<int>(path.size()) < min_anchors) continue;

                int32_t actual_score = end_f;
                if (cur >= 0) actual_score -= ws.dp_f[cur];
                if (actual_score < min_chain_score) continue;

                std::reverse(path.begin(), path.end());
                Chain ch;
                ch.chain_score = actual_score;
                ch.ctg = c;
                ch.strand = ws.anchors[path[0]].strand;
                ch.anchors.reserve(path.size());
                for (uint32_t idx_a : path) {
                    ch.anchors.emplace_back(ws.anchors[idx_a].ref_pos - c_off, ws.anchors[idx_a].q_pos);
                }
                ch.q_start = ch.anchors.front().second;
                ch.q_end = ch.anchors.back().second + static_cast<uint32_t>(k);
                ch.r_start = ch.anchors.front().first;
                ch.r_end = ch.anchors.back().first + static_cast<uint32_t>(k);
                chains.push_back(std::move(ch));
            }
            if (!chains.empty()) break;
        }

        if (chains.empty()) return;

        std::sort(chains.begin(), chains.end(), [](const Chain& a, const Chain& b) {
            return a.chain_score > b.chain_score;
        });

        auto fwd_q_interval = [&](const Chain& ch) -> std::pair<uint32_t, uint32_t> {
            if (ch.strand == 0) return {ch.q_start, ch.q_end};
            uint32_t qs = (static_cast<uint32_t>(L) > ch.q_end) ? (static_cast<uint32_t>(L) - ch.q_end) : 0;
            uint32_t qe = (static_cast<uint32_t>(L) > ch.q_start) ? (static_cast<uint32_t>(L) - ch.q_start) : 0;
            return {qs, qe};
        };

        for (size_t i = 0; i < chains.size(); ++i) {
            auto [qs_i, qe_i] = fwd_q_interval(chains[i]);
            uint32_t len_i = (qe_i > qs_i) ? (qe_i - qs_i) : 1;
            for (size_t j = 0; j < i; ++j) {
                if (chains[j].is_secondary) continue;
                auto [qs_j, qe_j] = fwd_q_interval(chains[j]);
                uint32_t len_j = (qe_j > qs_j) ? (qe_j - qs_j) : 1;
                uint32_t ov_lo = std::max(qs_i, qs_j);
                uint32_t ov_hi = std::min(qe_i, qe_j);
                if (ov_hi > ov_lo && 2u * (ov_hi - ov_lo) >= std::min(len_i, len_j)) {
                    chains[i].is_secondary = true;
                    chains[i].parent_idx = static_cast<int>(j);
                    break;
                }
            }
        }

        // Multi-chain base-level re-scoring for competitive repeats
        int32_t top_f = chains[0].chain_score;
        std::vector<size_t> to_eval;
        to_eval.push_back(0);
        for (size_t i = 1; i < chains.size() && to_eval.size() < 6; ++i) {
            if (chains[i].chain_score >= static_cast<int32_t>(top_f * 0.65)) {
                bool same_locus = false;
                for (size_t ei : to_eval) {
                    if (chains[ei].ctg == chains[i].ctg && chains[ei].strand == chains[i].strand) {
                        uint32_t ov_lo = std::max(chains[ei].r_start, chains[i].r_start);
                        uint32_t ov_hi = std::min(chains[ei].r_end, chains[i].r_end);
                        if (ov_hi > ov_lo) {
                            uint32_t ov = ov_hi - ov_lo;
                            uint32_t un = (chains[ei].r_end - chains[ei].r_start) +
                                          (chains[i].r_end - chains[i].r_start) - ov;
                            if (2u * ov >= un) { same_locus = true; break; }
                        }
                    }
                }
                if (!same_locus) to_eval.push_back(i);
            }
        }

        size_t best_idx = 0;
        int32_t best_ref_start = 0;
        std::vector<CigarOp> best_cigar;

        if (to_eval.size() == 1) {
            const uint8_t* qp = (chains[0].strand == 0) ? ws.q_fwd.data() : ws.q_rc.data();
            chains[0].align_score = align_chain(chains[0], qp, L, true, best_ref_start, best_cigar, ws.align_sc);
            chains[0].aligned = true;
            best_idx = 0;
        } else {
            int32_t best_as = -100000000;
            std::vector<CigarOp> dummy;
            for (size_t ci : to_eval) {
                const uint8_t* qp = (chains[ci].strand == 0) ? ws.q_fwd.data() : ws.q_rc.data();
                int32_t dummy_rs = 0;
                chains[ci].align_score = align_chain(chains[ci], qp, L, false, dummy_rs, dummy, ws.align_sc);
                chains[ci].aligned = true;
                if (chains[ci].align_score > best_as ||
                    (chains[ci].align_score == best_as && chains[ci].chain_score > chains[best_idx].chain_score)) {
                    best_as = chains[ci].align_score;
                    best_idx = ci;
                }
            }
            const uint8_t* qp = (chains[best_idx].strand == 0) ? ws.q_fwd.data() : ws.q_rc.data();
            chains[best_idx].align_score = align_chain(chains[best_idx], qp, L, true, best_ref_start, best_cigar, ws.align_sc);
        }

        const auto& win = chains[best_idx];
        if (win.align_score <= 0 || best_cigar.empty() || best_ref_start < 0) return;

        // Calibrated long-read MAPQ
        const double lambda_lr = is_hifi ? 0.22 : 0.12;
        const double s1 = static_cast<double>(win.align_score);
        const double f1 = static_cast<double>(std::max(1, win.chain_score));

        double w_diff = 0.0;
        int32_t f2_best = 0;
        for (size_t i = 0; i < chains.size(); ++i) {
            if (i == best_idx) continue;
            if (chains[i].ctg == win.ctg && chains[i].strand == win.strand) {
                uint32_t ov_lo = std::max(chains[i].r_start, win.r_start);
                uint32_t ov_hi = std::min(chains[i].r_end, win.r_end);
                if (ov_hi > ov_lo) {
                    uint32_t ov = ov_hi - ov_lo;
                    uint32_t un = (chains[i].r_end - chains[i].r_start) + (win.r_end - win.r_start) - ov;
                    if (2u * ov >= un) continue;
                }
            }
            if (chains[i].chain_score > f2_best) f2_best = chains[i].chain_score;

            double sc_i = chains[i].aligned
                              ? static_cast<double>(chains[i].align_score)
                              : (s1 * static_cast<double>(chains[i].chain_score) / f1);
            double ds = sc_i - s1;
            if (ds > -200.0) {
                w_diff += std::exp(lambda_lr * ds);
            }
        }

        double m_cnt = static_cast<double>(win.anchors.size());
        double mm2_q = 40.0 * (1.0 - static_cast<double>(f2_best) / f1) *
                       std::min(1.0, m_cnt / 10.0) * std::log(std::max(2.0, f1));

        double p_wrong = (w_diff + 1e-6) / (1.0 + w_diff + 1e-6);
        double bayes_q = -10.0 * std::log10(std::clamp(p_wrong, 1e-6, 1.0));

        double final_q = bayes_q;
        if (m_cnt < 10.0) {
            final_q = std::min(final_q, std::max(0.0, mm2_q));
        }
        uint32_t rlen = cigar_ref_len(best_cigar);
        if (rlen < static_cast<uint32_t>(L) / 3) {
            final_q = std::min(final_q, 20.0);
        }

        res.mapped = true;
        res.ctg = win.ctg;
        res.pos = best_ref_start;
        res.strand = win.strand;
        res.mapq = static_cast<uint8_t>(std::clamp<int>(static_cast<int>(std::lround(final_q)), 0, 60));
        res.cigar = std::move(best_cigar);
    }

    void append_sam_record(std::string& out, const FastqRead& read, const LongReadResult& res) const {
        uint16_t flag = 0;
        if (!res.mapped) flag = 0x4;
        else if (res.strand) flag = 0x10;

        out.append(read.name);
        out.push_back('\t');
        append_u32(out, flag);
        out.push_back('\t');

        if (res.mapped) {
            out.append(ref.contigs[static_cast<size_t>(res.ctg)].name);
            out.push_back('\t');
            append_u32(out, static_cast<uint32_t>(res.pos + 1));
            out.push_back('\t');
            append_u32(out, res.mapq);
            out.push_back('\t');
            append_cigar(out, res.cigar);
        } else {
            out.append("*\t0\t0\t*");
        }
        out.append("\t*\t0\t0\t");

        if (res.mapped && res.strand) {
            append_revcomp_ascii(out, read.seq);
            out.push_back('\t');
            append_reversed(out, read.qual);
        } else {
            out.append(read.seq);
            out.push_back('\t');
            out.append(read.qual);
        }
        out.push_back('\n');
    }
};

inline bool run_long_reads(
    const RefGenome& ref,
    const std::string& fq_path,
    const std::string& out_sam_path,
    bool is_hifi,
    int threads)
{
    threads = std::max(1, threads);
    auto t_start = std::chrono::steady_clock::now();

    LongReadIndex index;
    index.build(ref, is_hifi, threads);
    std::cerr << "[SkeinMap] Long-read (" << (is_hifi ? "hifi" : "ont")
              << ") index built: k=" << index.k << " w=" << index.w
              << " entries=" << index.keys.size() << " occ_cap=" << index.occ_cap
              << " in " << elapsed_sec(t_start) << "s\n";

    FILE* out_fp = std::fopen(out_sam_path.c_str(), "wb");
    if (!out_fp) {
        std::cerr << "Error: cannot open output " << out_sam_path << "\n";
        return false;
    }
    std::vector<char> fbuf(1 << 20);
    std::setvbuf(out_fp, fbuf.data(), _IOFBF, fbuf.size());

    {
        std::string hdr = "@HD\tVN:1.6\tSO:unsorted\n";
        for (const auto& c : ref.contigs) {
            hdr += "@SQ\tSN:" + c.name + "\tLN:" + std::to_string(c.len) + "\n";
        }
        hdr += "@PG\tID:SkeinMap\tPN:SkeinMap\tVN:0.1.0\n";
        std::fwrite(hdr.data(), 1, hdr.size(), out_fp);
    }

    FastFileReader reader;
    if (!reader.open(fq_path)) {
        std::cerr << "Error: cannot open " << fq_path << "\n";
        std::fclose(out_fp);
        return false;
    }

    LongReadMapper mapper(ref, index, is_hifi);

    static constexpr size_t BATCH_BASES = 2000000;
    static constexpr size_t MAX_QUEUE = 12;

    std::mutex q_mtx, out_mtx;
    std::condition_variable cv_not_empty, cv_not_full;
    std::queue<std::vector<FastqRead>> queue;
    bool producer_done = false;

    std::thread producer([&]() {
        while (true) {
            std::vector<FastqRead> batch;
            size_t bases = 0;
            FastqRead rec;
            while (bases < BATCH_BASES && reader.read_fastq(rec)) {
                bases += rec.seq.size();
                batch.push_back(std::move(rec));
            }
            if (batch.empty()) break;
            std::unique_lock<std::mutex> lk(q_mtx);
            cv_not_full.wait(lk, [&]() { return queue.size() < MAX_QUEUE; });
            queue.push(std::move(batch));
            lk.unlock();
            cv_not_empty.notify_one();
        }
        {
            std::lock_guard<std::mutex> lk(q_mtx);
            producer_done = true;
        }
        cv_not_empty.notify_all();
    });

    auto worker = [&]() {
        LongReadMapper::WorkerScratch ws;
        LongReadMapper::LongReadResult res;
        std::string sam_buf;
        sam_buf.reserve(BATCH_BASES * 3);
        while (true) {
            std::vector<FastqRead> batch;
            {
                std::unique_lock<std::mutex> lk(q_mtx);
                cv_not_empty.wait(lk, [&]() { return !queue.empty() || producer_done; });
                if (queue.empty()) break;
                batch = std::move(queue.front());
                queue.pop();
            }
            cv_not_full.notify_one();

            sam_buf.clear();
            for (const auto& read : batch) {
                mapper.map_read(read, res, ws);
                mapper.append_sam_record(sam_buf, read, res);
            }
            {
                std::lock_guard<std::mutex> lk(out_mtx);
                std::fwrite(sam_buf.data(), 1, sam_buf.size(), out_fp);
            }
        }
    };

    std::vector<std::thread> workers;
    for (int t = 0; t < threads; ++t) workers.emplace_back(worker);
    producer.join();
    for (auto& w : workers) w.join();

    std::fclose(out_fp);
    std::cerr << "[SkeinMap] Long-read mapping finished in " << elapsed_sec(t_start) << "s\n";
    return true;
}

} // namespace skein
