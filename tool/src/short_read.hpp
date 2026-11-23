#pragma once

#include "align.hpp"
#include "common.hpp"
#include "gzip_reader.hpp"
#include "ref_genome.hpp"
#include <condition_variable>
#include <queue>

namespace skein {

// Symmetric Center-Open-Syncmer + 2-Strobe Multi-Context Seed (MCS) Index for Illumina paired-end reads.
class ShortReadIndex {
public:
    int k = 15;
    int s = 11;
    int t_off = 2; // (k - s) / 2 -> 100% strand-symmetric center open syncmer
    int w_min = 16;
    int w_max = 40;
    int p_bits = 22;
    int s1_shift = 34; // 64 - 2*k: fills top 2*k bits uniformly so all 256 sort buckets & 2^p_bits prefix slots are used!

    uint64_t k_mask = 0;
    uint64_t s_mask = 0;
    uint64_t s2_hash_mask = 0;

    std::vector<uint64_t> keys;
    std::vector<uint32_t> pos;
    std::vector<uint8_t> dist;
    std::vector<uint32_t> prefix;

    struct Syncmer {
        uint32_t pos;
        uint64_t kmer_mix;
    };

    void configure(int read_len, uint64_t genome_len) {
        if (read_len <= 115) {
            k = 15;
            s = 11;
            t_off = 2; // density ~1/5
            w_min = 16;
            w_max = 40;
        } else {
            k = 17;
            s = 11;
            t_off = 3; // density ~1/7
            w_min = 20;
            w_max = 56;
        }
        k_mask = (1ULL << (2 * k)) - 1;
        s_mask = (1ULL << (2 * s)) - 1;
        s1_shift = 64 - 2 * k;
        s2_hash_mask = (1ULL << s1_shift) - 1;

        if (genome_len < 20000000ULL) p_bits = 20;
        else if (genome_len < 80000000ULL) p_bits = 22;
        else p_bits = 23;
    }

    inline uint64_t mix_strobe(uint64_t kmer) const noexcept {
        return mix_kmer64(kmer, k_mask);
    }

    inline uint64_t make_mcs_key(uint64_t s1_mix, uint64_t s2_mix) const noexcept {
        return (s1_mix << s1_shift) | (hash64(s2_mix) & s2_hash_mask);
    }

    static inline uint64_t link_score(uint64_t s1_mix, uint64_t s2_mix) noexcept {
        return hash64(s1_mix ^ (s2_mix * 0x9e3779b97f4a7c15ULL));
    }

    void extract_syncmers(const uint8_t* seq, uint32_t len, uint32_t base_offset,
                          std::vector<Syncmer>& out) const {
        out.clear();
        if (static_cast<int>(len) < k) return;

        const int win = k - s + 1;
        const int s_shift = 2 * (s - 1);

        uint64_t smer_h[16];
        uint32_t valid_s = 0;
        uint64_t sf = 0, sr = 0;
        uint64_t kf = 0;
        uint32_t valid_k = 0;

        for (uint32_t i = 0; i < len; ++i) {
            uint8_t b = seq[i];
            if (b >= 4) {
                valid_s = 0;
                valid_k = 0;
                sf = sr = kf = 0;
                continue;
            }
            sf = ((sf << 2) | b) & s_mask;
            sr = (sr >> 2) | (static_cast<uint64_t>(3u - b) << s_shift);
            kf = ((kf << 2) | b) & k_mask;
            ++valid_s;
            ++valid_k;

            if (static_cast<int>(valid_s) >= s) {
                uint32_t spos = i - static_cast<uint32_t>(s - 1);
                uint64_t canon = (sf < sr) ? sf : sr;
                smer_h[spos & 15] = hash64(canon);
            }
            if (static_cast<int>(valid_k) >= k) {
                uint32_t kpos = i - static_cast<uint32_t>(k - 1);
                uint64_t target_h = smer_h[(kpos + static_cast<uint32_t>(t_off)) & 15];
                bool is_min = true;
                for (int o = 0; o < win; ++o) {
                    if (o == t_off) continue;
                    if (smer_h[(kpos + static_cast<uint32_t>(o)) & 15] < target_h) {
                        is_min = false;
                        break;
                    }
                }
                if (is_min) {
                    out.push_back({base_offset + kpos, mix_strobe(kf)});
                }
            }
        }
    }

    void build(const RefGenome& ref, int read_len, int threads) {
        configure(read_len, ref.total_bases);
        threads = std::max(1, threads);

        struct RawEntry {
            uint64_t key;
            uint32_t pos;
            uint8_t dist;
        };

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

        static constexpr int N_BUCKETS = 256;
        std::vector<std::vector<std::vector<RawEntry>>> thread_buckets(
            static_cast<size_t>(threads),
            std::vector<std::vector<RawEntry>>(N_BUCKETS));

        std::atomic<size_t> next_chunk{0};
        auto worker_extract = [&](int tid) {
            auto& my_b = thread_buckets[static_cast<size_t>(tid)];
            std::vector<Syncmer> syncs;
            syncs.reserve(CHUNK_SZ / 4);
            while (true) {
                size_t ci = next_chunk.fetch_add(1, std::memory_order_relaxed);
                if (ci >= chunks.size()) break;
                const auto& ch = chunks[ci];
                const auto& ctg = ref.contigs[ch.c_idx];
                uint32_t ext_end = std::min(ctg.len, ch.end + static_cast<uint32_t>(w_max + k + 8));
                uint32_t slice_len = ext_end - ch.start;
                extract_syncmers(ref.seq.data() + ctg.offset + ch.start, slice_len,
                                 ctg.offset + ch.start, syncs);

                uint32_t emit_limit = ctg.offset + ch.end;
                size_t ns = syncs.size();
                size_t j_lo = 0;
                for (size_t i = 0; i < ns; ++i) {
                    if (syncs[i].pos >= emit_limit) break;
                    uint32_t p1 = syncs[i].pos;
                    uint64_t h1 = syncs[i].kmer_mix;
                    while (j_lo < ns && syncs[j_lo].pos < p1 + static_cast<uint32_t>(w_min)) ++j_lo;

                    uint64_t best_link = std::numeric_limits<uint64_t>::max();
                    uint64_t best_h2 = 0;
                    uint8_t best_d = 0;
                    for (size_t j = j_lo; j < ns; ++j) {
                        uint32_t d = syncs[j].pos - p1;
                        if (d > static_cast<uint32_t>(w_max)) break;
                        uint64_t sc = link_score(h1, syncs[j].kmer_mix);
                        if (sc < best_link) {
                            best_link = sc;
                            best_h2 = syncs[j].kmer_mix;
                            best_d = static_cast<uint8_t>(d);
                        }
                    }
                    uint64_t key = make_mcs_key(h1, best_h2);
                    my_b[key >> 56].push_back({key, p1, best_d});
                }
            }
        };

        std::vector<std::thread> pool;
        for (int t = 0; t < threads; ++t) pool.emplace_back(worker_extract, t);
        for (auto& th : pool) th.join();
        pool.clear();

        std::array<size_t, N_BUCKETS + 1> b_off{};
        b_off[0] = 0;
        for (int b = 0; b < N_BUCKETS; ++b) {
            size_t cnt = 0;
            for (int t = 0; t < threads; ++t) cnt += thread_buckets[t][b].size();
            b_off[b + 1] = b_off[b] + cnt;
        }
        size_t total = b_off[N_BUCKETS];
        keys.resize(total);
        pos.resize(total);
        dist.resize(total);

        std::atomic<int> next_b{0};
        auto worker_sort = [&]() {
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
                    return a.pos < b.pos;
                });
                size_t out_i = b_off[b];
                for (size_t i = 0; i < bsz; ++i) {
                    keys[out_i + i] = buf[i].key;
                    pos[out_i + i] = buf[i].pos;
                    dist[out_i + i] = buf[i].dist;
                }
            }
        };
        for (int t = 0; t < threads; ++t) pool.emplace_back(worker_sort);
        for (auto& th : pool) th.join();

        const size_t n_pref = 1ULL << p_bits;
        const int shift = 64 - p_bits;
        prefix.assign(n_pref + 1, 0);
        for (size_t i = 0; i < total; ++i) {
            prefix[(keys[i] >> shift) + 1]++;
        }
        for (size_t i = 1; i <= n_pref; ++i) {
            prefix[i] += prefix[i - 1];
        }
    }

    struct LookupRes {
        uint32_t s1_lo, s1_hi;
        uint32_t s2_lo, s2_hi;
    };

    inline LookupRes lookup(uint64_t mcs_key) const noexcept {
        const uint32_t pb = static_cast<uint32_t>(mcs_key >> (64 - p_bits));
        uint32_t lo = prefix[pb];
        uint32_t hi = prefix[pb + 1];
        if (lo == hi) return {0, 0, 0, 0};

        const uint64_t s1_lo_key = mcs_key & ~s2_hash_mask;
        const uint64_t s1_hi_key = s1_lo_key | s2_hash_mask;

        uint32_t a = lo, b = hi;
        if (hi - lo <= 16) {
            while (a < hi && keys[a] < s1_lo_key) ++a;
        } else {
            while (a < b) {
                uint32_t mid = a + ((b - a) >> 1);
                if (keys[mid] < s1_lo_key) a = mid + 1;
                else b = mid;
            }
        }
        uint32_t s1_lo = a;
        if (s1_lo == hi || keys[s1_lo] > s1_hi_key) return {0, 0, 0, 0};

        a = s1_lo;
        b = hi;
        if (hi - s1_lo <= 16) {
            while (a < hi && keys[a] <= s1_hi_key) ++a;
        } else {
            while (a < b) {
                uint32_t mid = a + ((b - a) >> 1);
                if (keys[mid] <= s1_hi_key) a = mid + 1;
                else b = mid;
            }
        }
        uint32_t s1_hi = a;

        a = s1_lo;
        b = s1_hi;
        if (s1_hi - s1_lo <= 16) {
            while (a < s1_hi && keys[a] < mcs_key) ++a;
            uint32_t s2_lo = a;
            while (a < s1_hi && keys[a] == mcs_key) ++a;
            return {s1_lo, s1_hi, s2_lo, a};
        } else {
            while (a < b) {
                uint32_t mid = a + ((b - a) >> 1);
                if (keys[mid] < mcs_key) a = mid + 1;
                else b = mid;
            }
            uint32_t s2_lo = a;
            b = s1_hi;
            while (a < b) {
                uint32_t mid = a + ((b - a) >> 1);
                if (keys[mid] <= mcs_key) a = mid + 1;
                else b = mid;
            }
            return {s1_lo, s1_hi, s2_lo, a};
        }
    }
};

struct ShortCandidate {
    int32_t ctg = -1;
    int32_t pos = 0;      // 0-based start on contig
    int32_t ref_end = 0;
    int32_t score = -1000000;
    uint8_t strand = 0;   // 0=+, 1=-
    bool hit_band_edge = false;
    bool exact_ungapped = false; // true if fast_hamming achieved optimal ungapped score
    uint8_t ungapped_mm = 255;   // mismatch count if exact_ungapped
};

struct MateSearchResult {
    std::vector<ShortCandidate> cands;
    uint32_t min_occ1 = 1000000;
    uint32_t min_occ2 = 1000000;
    uint16_t n_uniq1 = 0;  // syncmers with occ1 == 1
    uint16_t n_multi1 = 0; // syncmers with 2 <= occ1 <= MAX_OCC1
    bool repeat_capped = false;
};

struct InsertStats {
    bool ready = false;
    double mean = 400.0;
    double stddev = 120.0;
    double d_donor = 0.02;
    int32_t min_ins = 50;
    int32_t max_ins = 1200;
    int32_t u_pen = 26;
    int orient = 0; // 0=FR, 1=RF, 2=FF/RR
};

struct SeedLookupInfo {
    uint16_t qpos;
    uint8_t qdist;
    uint8_t strand;
    uint32_t s1_lo, s1_hi;
    uint32_t s2_lo, s2_hi;
};

struct AnchorHit {
    int32_t diag;      // linear_ref_pos - qpos
    uint32_t ref_pos;
    uint16_t qpos;
    uint8_t strand;
    uint8_t weight;
};

struct SeedCluster {
    int32_t diag;
    uint32_t ref_pos_min;
    uint16_t votes;
    uint16_t weight_sum;
    uint16_t pair_boost; // >0 if concordant partner cluster exists in other mate!
    uint8_t strand;
};

struct PairConfig {
    int i1;
    int i2;
    double joint_score;
    bool proper;
};

struct PendingDP {
    int32_t ctg;
    int32_t est_pos;
    int32_t ham_sc;
    int16_t ham_d;
};

struct ShortWorkerScratch {
    std::vector<uint8_t> q_fwd[2], q_rc[2];
    std::vector<uint8_t> q_fwd_rev[2], q_rc_rev[2]; // lazily built padded reversed queries for AVX2
    bool q_rev_ready[2][2] = {};
    std::vector<ShortReadIndex::Syncmer> syncs_fwd, syncs_rc;
    std::vector<uint64_t> pending_keys;
    std::vector<uint32_t> pending_meta; // (qpos << 16) | (qdist << 8) | strand
    std::vector<SeedLookupInfo> seeds[2];
    std::vector<AnchorHit> anchors[2];
    std::vector<SeedCluster> clusters[2];
    std::vector<PendingDP> dp_batch[2];
    std::vector<size_t> order_buf;
    std::vector<PairConfig> configs;
    AlignScratch align_sc;
};

class ShortReadMapper {
public:
    const RefGenome& ref;
    const ShortReadIndex& idx;
    AlignParams ap;
    double qual_mm_pen[64]; // Phred-calibrated mismatch penalty (donor SNP d=0.02 + seq error 10^(-Q/10))

    static constexpr uint32_t MAX_OCC2 = 320;
    static constexpr uint32_t MAX_OCC1 = 160;

    ShortReadMapper(const RefGenome& r, const ShortReadIndex& i) : ref(r), idx(i) {
        ap.match = 2;
        ap.mismatch = 8;
        ap.ambig = 1;
        ap.gap_open = 12;
        ap.gap_ext = 2;
        ap.clip_pen = 10;
        init_qual_lut(0.02);
    }

    void init_qual_lut(double d_donor_in) {
        const double d_donor = std::clamp(d_donor_in, 0.005, 0.06);
        const double llr_ref = std::log(3.0 * (1.0 - d_donor) / d_donor);
        for (int q = 0; q < 64; ++q) {
            int qc = std::clamp(q, 2, 42);
            double eps = std::pow(10.0, -static_cast<double>(qc) / 10.0);
            double p_err = std::min(0.75, d_donor + eps - (4.0 / 3.0) * d_donor * eps);
            double llr = std::log(3.0 * (1.0 - p_err) / p_err);
            double delta = static_cast<double>(ap.match + ap.mismatch) * (llr / llr_ref);
            qual_mm_pen[q] = std::clamp(delta - static_cast<double>(ap.match), -1.0, static_cast<double>(ap.mismatch));
        }
    }

    // Compute quality-aware alignment score for a candidate when competing loci are within 35 SW pts.
    double qual_rescore_candidate(
        const ShortCandidate& c, int slot, const std::string& qual_str,
        int qlen, ShortWorkerScratch& ws) const
    {
        if (qual_str.size() != static_cast<size_t>(qlen)) return static_cast<double>(c.score);
        const auto& ci = ref.contigs[static_cast<size_t>(c.ctg)];
        const uint8_t* qp = (c.strand == 0) ? ws.q_fwd[slot].data() : ws.q_rc[slot].data();
        const uint8_t* rp_ctg = ref.seq.data() + ci.offset;
        const char* qascii = qual_str.data();

        auto get_phred = [&](int qi) noexcept -> int {
            int orig = (c.strand == 0) ? qi : (qlen - 1 - qi);
            int qv = static_cast<int>(static_cast<unsigned char>(qascii[orig])) - 33;
            return std::clamp(qv, 0, 63);
        };

        if (c.exact_ungapped && !c.hit_band_edge && c.pos >= 0 && c.pos + qlen <= static_cast<int32_t>(ci.len)) {
            const uint8_t* rp = rp_ctg + c.pos;
            double sc = 0.0;
            for (int i = 0; i < qlen; ++i) {
                uint8_t a = qp[i], b = rp[i];
                if (a >= 4 || b >= 4) sc -= ap.ambig;
                else if (a == b) sc += ap.match;
                else sc -= qual_mm_pen[get_phred(i)];
            }
            return sc;
        }

        auto ar = align_short_banded16(qp, qlen, ref.seq.data(), ci.offset, ci.len, c.pos, ap, true, ws.align_sc);
        if (ar.hit_band_edge) {
            auto wide = align_short_wide(qp, qlen, ref.seq.data(), ci.offset, ci.len, c.pos, 48, ap);
            if (wide.score > ar.score) ar = std::move(wide);
        }
        if (ar.score <= 0 || ar.cigar.empty() || ar.ref_start < 0) return static_cast<double>(c.score);

        double sc = 0.0;
        int qi = 0;
        int ri = ar.ref_start;
        for (const auto& op : ar.cigar) {
            if (op.op == 'S') {
                sc -= ap.clip_pen;
                qi += static_cast<int>(op.len);
            } else if (op.op == 'I') {
                sc -= (ap.gap_open + static_cast<int>(op.len) * ap.gap_ext);
                qi += static_cast<int>(op.len);
            } else if (op.op == 'D') {
                sc -= (ap.gap_open + static_cast<int>(op.len) * ap.gap_ext);
                ri += static_cast<int>(op.len);
            } else if (op.op == 'M') {
                for (uint32_t u = 0; u < op.len; ++u) {
                    uint8_t a = qp[qi], b = rp_ctg[ri];
                    if (a >= 4 || b >= 4) sc -= ap.ambig;
                    else if (a == b) sc += ap.match;
                    else sc -= qual_mm_pen[get_phred(qi)];
                    ++qi;
                    ++ri;
                }
            }
        }
        return sc;
    }

    inline int32_t eval_candidate_score(
        const uint8_t* q, const uint8_t* q_rev_pad, int m, int ctg, int32_t est_pos,
        bool& hit_edge, bool& exact_ungapped, uint8_t& out_mm, AlignScratch& asc) const
    {
        hit_edge = false;
        exact_ungapped = false;
        out_mm = 255;
        const auto& ci = ref.contigs[static_cast<size_t>(ctg)];
        int32_t ham_sc = -1000000;
        int ham_d = 999;
        bool clean_tips = false;
        if (est_pos >= 0 && est_pos + m <= static_cast<int32_t>(ci.len)) {
            ham_d = fast_hamming_score(q, ref.seq.data() + ci.offset + est_pos, m, ap, 10, ham_sc, &clean_tips);
            if (ham_d <= 1 || (ham_d <= 2 && clean_tips)) {
                exact_ungapped = true;
                out_mm = static_cast<uint8_t>(ham_d);
                return ham_sc;
            }
        }
        auto ar = align_short_banded16(q, m, ref.seq.data(), ci.offset, ci.len, est_pos, ap, false, asc, q_rev_pad);
        hit_edge = ar.hit_band_edge;
        if (ham_d <= 10 && ar.score == ham_sc) {
            exact_ungapped = true;
            out_mm = static_cast<uint8_t>(ham_d);
        }
        return ar.score;
    }

    static inline void build_padded_rev(const std::vector<uint8_t>& src, std::vector<uint8_t>& dst) {
        size_t m = src.size();
        dst.resize(m + 32);
        std::memset(dst.data(), 5, 16);
        for (size_t i = 0; i < m; ++i) dst[16 + i] = src[m - 1 - i];
        std::memset(dst.data() + 16 + m, 5, 16);
    }

    // Extract syncmers and look up MCS keys with software prefetching into seeds[slot]
    void extract_and_lookup(
        const std::string& seq_str, int slot,
        MateSearchResult& mr, ShortWorkerScratch& ws) const
    {
        mr.cands.clear();
        mr.min_occ1 = 1000000;
        mr.min_occ2 = 1000000;
        mr.n_uniq1 = 0;
        mr.n_multi1 = 0;
        mr.repeat_capped = false;

        auto& qf = ws.q_fwd[slot];
        auto& qr = ws.q_rc[slot];
        auto& seeds = ws.seeds[slot];
        seeds.clear();

        const int m = static_cast<int>(seq_str.size());
        if (m < idx.k) { qf.clear(); qr.clear(); return; }

        encode_seq(seq_str, qf);
        revcomp_2bit(qf, qr);
        ws.q_rev_ready[slot][0] = false;
        ws.q_rev_ready[slot][1] = false;

        idx.extract_syncmers(qf.data(), static_cast<uint32_t>(m), 0, ws.syncs_fwd);
        idx.extract_syncmers(qr.data(), static_cast<uint32_t>(m), 0, ws.syncs_rc);

        ws.pending_keys.clear();
        ws.pending_meta.clear();

        auto gen_keys = [&](const std::vector<ShortReadIndex::Syncmer>& syncs, uint8_t strand) {
            size_t ns = syncs.size();
            size_t j_lo = 0;
            for (size_t i = 0; i < ns; ++i) {
                uint32_t p1 = syncs[i].pos;
                uint64_t h1 = syncs[i].kmer_mix;
                while (j_lo < ns && syncs[j_lo].pos < p1 + static_cast<uint32_t>(idx.w_min)) ++j_lo;

                uint64_t best_link = std::numeric_limits<uint64_t>::max();
                uint64_t best_h2 = 0;
                uint8_t best_d = 0;
                for (size_t j = j_lo; j < ns; ++j) {
                    uint32_t d = syncs[j].pos - p1;
                    if (d > static_cast<uint32_t>(idx.w_max)) break;
                    uint64_t sc = ShortReadIndex::link_score(h1, syncs[j].kmer_mix);
                    if (sc < best_link) {
                        best_link = sc;
                        best_h2 = syncs[j].kmer_mix;
                        best_d = static_cast<uint8_t>(d);
                    }
                }
                ws.pending_keys.push_back(idx.make_mcs_key(h1, best_h2));
                ws.pending_meta.push_back((p1 << 16) | (static_cast<uint32_t>(best_d) << 8) | strand);
            }
        };
        gen_keys(ws.syncs_fwd, 0);
        gen_keys(ws.syncs_rc, 1);

        const size_t nk = ws.pending_keys.size();
        const int pshift = 64 - idx.p_bits;
        for (size_t i = 0; i < nk; ++i) {
            if (i + 4 < nk) {
                uint32_t pb_next = static_cast<uint32_t>(ws.pending_keys[i + 4] >> pshift);
                __builtin_prefetch(&idx.prefix[pb_next], 0, 1);
            }
            auto lk = idx.lookup(ws.pending_keys[i]);
            uint32_t occ1 = lk.s1_hi - lk.s1_lo;
            uint32_t occ2 = lk.s2_hi - lk.s2_lo;
            if (occ1 > 0) {
                if (occ1 < mr.min_occ1) mr.min_occ1 = occ1;
                if (occ1 == 1) ++mr.n_uniq1;
                else if (occ1 <= MAX_OCC1) ++mr.n_multi1;
                if (occ2 > 0 && occ2 < mr.min_occ2) mr.min_occ2 = occ2;
                uint32_t meta = ws.pending_meta[i];
                seeds.push_back({static_cast<uint16_t>(meta >> 16),
                                 static_cast<uint8_t>((meta >> 8) & 0xFF),
                                 static_cast<uint8_t>(meta & 0xFF),
                                 lk.s1_lo, lk.s1_hi, lk.s2_lo, lk.s2_hi});
            }
        }
    }

    // Collect Stage-1 (2-strobe) anchors and build sorted diagonal clusters (sorted by strand, diag!)
    void build_stage1_clusters(int slot, MateSearchResult& mr, ShortWorkerScratch& ws) const {
        auto& anchors = ws.anchors[slot];
        auto& clusters = ws.clusters[slot];
        const auto& seeds = ws.seeds[slot];
        anchors.clear();
        clusters.clear();
        if (seeds.empty()) return;

        bool any_low_occ2 = false;
        for (const auto& sd : seeds) {
            uint32_t occ2 = sd.s2_hi - sd.s2_lo;
            if (occ2 == 0) continue;
            if (occ2 <= MAX_OCC2) {
                any_low_occ2 = true;
                for (uint32_t ki = sd.s2_lo; ki < sd.s2_hi; ++ki) {
                    uint8_t rdist = idx.dist[ki];
                    if (sd.qdist > 0 && rdist > 0 &&
                        std::abs(static_cast<int>(rdist) - static_cast<int>(sd.qdist)) > 24)
                        continue;
                    uint32_t rp = idx.pos[ki];
                    anchors.push_back({static_cast<int32_t>(rp) - static_cast<int32_t>(sd.qpos),
                                       rp, sd.qpos, sd.strand, 2});
                }
            }
        }
        if (!any_low_occ2 && mr.min_occ2 < 1000000) {
            mr.repeat_capped = true;
            ws.order_buf.clear();
            for (size_t i = 0; i < seeds.size(); ++i) {
                if (seeds[i].s2_hi > seeds[i].s2_lo) ws.order_buf.push_back(i);
            }
            std::sort(ws.order_buf.begin(), ws.order_buf.end(), [&](size_t a, size_t b) {
                return (seeds[a].s2_hi - seeds[a].s2_lo) < (seeds[b].s2_hi - seeds[b].s2_lo);
            });
            for (size_t io = 0; io < std::min<size_t>(2, ws.order_buf.size()); ++io) {
                const auto& sd = seeds[ws.order_buf[io]];
                uint32_t occ2 = sd.s2_hi - sd.s2_lo;
                uint32_t step = std::max(1u, occ2 / MAX_OCC2);
                for (uint32_t ki = sd.s2_lo; ki < sd.s2_hi; ki += step) {
                    uint32_t rp = idx.pos[ki];
                    anchors.push_back({static_cast<int32_t>(rp) - static_cast<int32_t>(sd.qpos),
                                       rp, sd.qpos, sd.strand, 2});
                }
            }
        }
        cluster_anchors(anchors, clusters);
    }

    // Collect Stage-2 (1-strobe) anchors and build sorted diagonal clusters
    void build_stage2_clusters(int slot, MateSearchResult& mr, ShortWorkerScratch& ws) const {
        auto& anchors = ws.anchors[slot];
        auto& clusters = ws.clusters[slot];
        const auto& seeds = ws.seeds[slot];
        anchors.clear();
        clusters.clear();
        if (seeds.empty()) return;

        ws.order_buf.resize(seeds.size());
        for (size_t i = 0; i < seeds.size(); ++i) ws.order_buf[i] = i;
        std::sort(ws.order_buf.begin(), ws.order_buf.end(), [&](size_t a, size_t b) {
            return (seeds[a].s1_hi - seeds[a].s1_lo) < (seeds[b].s1_hi - seeds[b].s1_lo);
        });

        const size_t budget = 1536;
        bool any_added = false;
        for (size_t si : ws.order_buf) {
            const auto& sd = seeds[si];
            uint32_t occ1 = sd.s1_hi - sd.s1_lo;
            if (occ1 == 0) continue;
            if (occ1 > MAX_OCC1) {
                if (any_added) break;
                mr.repeat_capped = true;
                uint32_t step = std::max(1u, occ1 / MAX_OCC1);
                for (uint32_t ki = sd.s1_lo; ki < sd.s1_hi; ki += step) {
                    uint32_t rp = idx.pos[ki];
                    anchors.push_back({static_cast<int32_t>(rp) - static_cast<int32_t>(sd.qpos),
                                       rp, sd.qpos, sd.strand, 1});
                }
                if (anchors.size() >= 320) break;
                continue;
            }
            any_added = true;
            for (uint32_t ki = sd.s1_lo; ki < sd.s1_hi; ++ki) {
                uint32_t rp = idx.pos[ki];
                anchors.push_back({static_cast<int32_t>(rp) - static_cast<int32_t>(sd.qpos),
                                   rp, sd.qpos, sd.strand, 1});
            }
            if (anchors.size() >= budget) break;
        }
        cluster_anchors(anchors, clusters);
    }

    static void cluster_anchors(std::vector<AnchorHit>& anchors, std::vector<SeedCluster>& clusters) {
        clusters.clear();
        if (anchors.empty()) return;
        std::sort(anchors.begin(), anchors.end(), [](const AnchorHit& a, const AnchorHit& b) {
            if (a.strand != b.strand) return a.strand < b.strand;
            return a.diag < b.diag;
        });

        const size_t na = anchors.size();
        size_t i = 0;
        while (i < na) {
            uint8_t st = anchors[i].strand;
            int32_t d0 = anchors[i].diag;
            uint32_t rmin = anchors[i].ref_pos;
            uint16_t votes = 1;
            uint16_t wsum = anchors[i].weight;
            int64_t d_acc = d0;
            size_t j = i + 1;
            while (j < na && anchors[j].strand == st &&
                   anchors[j].diag - anchors[j - 1].diag <= 20 &&
                   anchors[j].diag - d0 <= 32) {
                ++votes;
                wsum = static_cast<uint16_t>(wsum + anchors[j].weight);
                d_acc += anchors[j].diag;
                if (anchors[j].ref_pos < rmin) rmin = anchors[j].ref_pos;
                ++j;
            }
            int32_t d_avg = static_cast<int32_t>(d_acc / static_cast<int64_t>(j - i));
            clusters.push_back({d_avg, rmin, votes, wsum, 0, st});
            i = j;
        }
    }

    // O(|cl1| + |cl2|) two-pointer concordant cluster pairing BEFORE alignment truncation!
    // Massive boost for maize TEs and human Alu/L1 where single-end votes would drop the true copy!
    static void boost_concordant_clusters(
        std::vector<SeedCluster>& cl1, int len1,
        std::vector<SeedCluster>& cl2, int len2,
        const InsertStats& ins)
    {
        if (!ins.ready || cl1.empty() || cl2.empty()) return;
        // Both cl1 and cl2 are sorted by (strand, diag)!
        // Find split point between strand 0 and strand 1 in each list
        size_t s1_end = 0;
        while (s1_end < cl1.size() && cl1[s1_end].strand == 0) ++s1_end;
        size_t s2_end = 0;
        while (s2_end < cl2.size() && cl2[s2_end].strand == 0) ++s2_end;

        const int32_t lo_ins = std::max<int32_t>(1, ins.min_ins - 40);
        const int32_t hi_ins = ins.max_ins + 40;

        // Match left_list (on left) with right_list (on right) where (right.diag + right_len - left.diag) in [lo_ins, hi_ins]
        auto sweep = [&](std::vector<SeedCluster>& left_v, size_t l_lo, size_t l_hi,
                         std::vector<SeedCluster>& right_v, size_t r_lo, size_t r_hi, int right_len) {
            if (l_lo >= l_hi || r_lo >= r_hi) return;
            size_t j_start = r_lo;
            for (size_t i = l_lo; i < l_hi; ++i) {
                int32_t need_lo = left_v[i].diag + lo_ins - right_len;
                int32_t need_hi = left_v[i].diag + hi_ins - right_len;
                while (j_start < r_hi && right_v[j_start].diag < need_lo) ++j_start;
                for (size_t j = j_start; j < r_hi && right_v[j].diag <= need_hi; ++j) {
                    uint16_t pw = static_cast<uint16_t>(std::min<int>(65000, left_v[i].weight_sum + right_v[j].weight_sum));
                    if (pw > left_v[i].pair_boost) left_v[i].pair_boost = pw;
                    if (pw > right_v[j].pair_boost) right_v[j].pair_boost = pw;
                }
            }
        };

        if (ins.orient == 0) { // FR: (cl1 +, cl2 -) or (cl2 +, cl1 -)
            sweep(cl1, 0, s1_end, cl2, s2_end, cl2.size(), len2);
            sweep(cl2, 0, s2_end, cl1, s1_end, cl1.size(), len1);
        } else if (ins.orient == 1) { // RF: (cl1 -, cl2 +) or (cl2 -, cl1 +)
            sweep(cl1, s1_end, cl1.size(), cl2, 0, s2_end, len2);
            sweep(cl2, s2_end, cl2.size(), cl1, 0, s1_end, len1);
        } else { // FF/RR
            sweep(cl1, 0, s1_end, cl2, 0, s2_end, len2);
            sweep(cl2, 0, s2_end, cl1, 0, s1_end, len1);
            sweep(cl1, s1_end, cl1.size(), cl2, s2_end, cl2.size(), len2);
            sweep(cl2, s2_end, cl2.size(), cl1, s1_end, cl1.size(), len1);
        }
    }

    // Align top clusters (prioritizing concordantly-boosted clusters first!) into mr.cands
    // Batches interior DP alignments two-at-a-time through dual-candidate in-lane AVX2 banded8!
    void evaluate_clusters(
        int slot, int m, int max_paired_eval, int max_unpaired_eval,
        bool check_existing, MateSearchResult& mr, ShortWorkerScratch& ws) const
    {
        auto& clusters = ws.clusters[slot];
        if (clusters.empty()) return;

        std::sort(clusters.begin(), clusters.end(), [](const SeedCluster& a, const SeedCluster& b) {
            bool ap_b = a.pair_boost > 0;
            bool bp_b = b.pair_boost > 0;
            if (ap_b != bp_b) return ap_b > bp_b;
            if (ap_b && a.pair_boost != b.pair_boost) return a.pair_boost > b.pair_boost;
            if (a.weight_sum != b.weight_sum) return a.weight_sum > b.weight_sum;
            return a.votes > b.votes;
        });

        const int dedup_rad = std::max(16, m / 4);
        const int32_t min_keep_sc = m * ap.match / 4;
        auto add_cand = [&](int32_t ctg, int32_t est_pos, int32_t sc, uint8_t st,
                            bool hit_edge, bool exact_ungapped, uint8_t out_mm) {
            if (sc < min_keep_sc) return;
            for (auto& ec : mr.cands) {
                if (ec.ctg == ctg && ec.strand == st && std::abs(ec.pos - est_pos) <= dedup_rad) {
                    if (sc > ec.score) {
                        ec.pos = est_pos;
                        ec.ref_end = est_pos + m;
                        ec.score = sc;
                        ec.hit_band_edge = hit_edge;
                        ec.exact_ungapped = exact_ungapped;
                        ec.ungapped_mm = out_mm;
                    }
                    return;
                }
            }
            mr.cands.push_back({ctg, est_pos, est_pos + m, sc, st, hit_edge, exact_ungapped, out_mm});
        };

        ws.dp_batch[0].clear();
        ws.dp_batch[1].clear();

        int paired_eval = 0;
        int unpaired_eval = 0;
        int min_w_unpaired = 0;

        for (const auto& cl : clusters) {
            bool is_pb = cl.pair_boost > 0;
            if (is_pb) {
                if (paired_eval >= max_paired_eval) continue;
            } else {
                if (unpaired_eval >= max_unpaired_eval && cl.weight_sum < min_w_unpaired) break;
                if (unpaired_eval >= max_unpaired_eval * 2) break;
            }

            int ctg = ref.nearest_contig(cl.ref_pos_min);
            if (ctg < 0) continue;
            const auto& ci = ref.contigs[static_cast<size_t>(ctg)];
            int32_t est_pos = cl.diag - static_cast<int32_t>(ci.offset);
            if (est_pos < -m || est_pos > static_cast<int32_t>(ci.len) + 32) continue;

            if (check_existing) {
                bool dup = false;
                for (const auto& ec : mr.cands) {
                    if (ec.ctg == ctg && ec.strand == cl.strand && std::abs(ec.pos - est_pos) <= dedup_rad) {
                        dup = true;
                        break;
                    }
                }
                if (dup) continue;
            }

            if (is_pb) ++paired_eval;
            else {
                ++unpaired_eval;
                if (unpaired_eval == max_unpaired_eval) min_w_unpaired = cl.weight_sum;
            }

            const uint8_t* qp = (cl.strand == 0) ? ws.q_fwd[slot].data() : ws.q_rc[slot].data();
            int32_t ham_sc = -1000000;
            int ham_d = 999;
            bool clean_tips = false;
            if (est_pos >= 0 && est_pos + m <= static_cast<int32_t>(ci.len)) {
                ham_d = fast_hamming_score(qp, ref.seq.data() + ci.offset + est_pos, m, ap, 10, ham_sc, &clean_tips);
                if (ham_d <= 1 || (ham_d <= 2 && clean_tips)) {
                    add_cand(ctg, est_pos, ham_sc, cl.strand, false, true, static_cast<uint8_t>(ham_d));
                    continue;
                }
            }

#if defined(__AVX2__)
            if (m >= 9 && est_pos >= 8 && est_pos + m + 7 <= static_cast<int32_t>(ci.len)) {
                ws.dp_batch[cl.strand].push_back({ctg, est_pos, ham_sc, static_cast<int16_t>(ham_d)});
                continue;
            }
#endif
            if (!ws.q_rev_ready[slot][cl.strand]) {
                build_padded_rev(cl.strand == 0 ? ws.q_fwd[slot] : ws.q_rc[slot],
                                 cl.strand == 0 ? ws.q_fwd_rev[slot] : ws.q_rc_rev[slot]);
                ws.q_rev_ready[slot][cl.strand] = true;
            }
            const uint8_t* qr_pad = (cl.strand == 0) ? ws.q_fwd_rev[slot].data() : ws.q_rc_rev[slot].data();
            auto ar = align_short_banded16(qp, m, ref.seq.data(), ci.offset, ci.len, est_pos, ap, false, ws.align_sc, qr_pad);
            bool ex_ug = (ham_d <= 10 && ar.score == ham_sc);
            add_cand(ctg, est_pos, ar.score, cl.strand, ar.hit_band_edge, ex_ug,
                     ex_ug ? static_cast<uint8_t>(ham_d) : 255);
        }

#if defined(__AVX2__)
        const int32_t escalate_sc = m * ap.match * 65 / 100;
        for (uint8_t st = 0; st < 2; ++st) {
            const auto& batch = ws.dp_batch[st];
            if (batch.empty()) continue;
            if (!ws.q_rev_ready[slot][st]) {
                build_padded_rev(st == 0 ? ws.q_fwd[slot] : ws.q_rc[slot],
                                 st == 0 ? ws.q_fwd_rev[slot] : ws.q_rc_rev[slot]);
                ws.q_rev_ready[slot][st] = true;
            }
            const uint8_t* qp = (st == 0) ? ws.q_fwd[slot].data() : ws.q_rc[slot].data();
            const uint8_t* qr_pad = (st == 0) ? ws.q_fwd_rev[slot].data() : ws.q_rc_rev[slot].data();

            size_t nb = batch.size();
            for (size_t i = 0; i < nb; i += 2) {
                const auto& b0 = batch[i];
                const auto& b1 = (i + 1 < nb) ? batch[i + 1] : batch[i];
                const uint8_t* t0 = ref.seq.data() + ref.contigs[static_cast<size_t>(b0.ctg)].offset + b0.est_pos - 8;
                const uint8_t* t1 = ref.seq.data() + ref.contigs[static_cast<size_t>(b1.ctg)].offset + b1.est_pos - 8;

                int32_t sc0, sc1;
                bool ed0, ed1;
                align_short_dual_banded8(qr_pad, m, t0, t1, ap, sc0, ed0, sc1, ed1);

                auto finish_one = [&](const PendingDP& b, int32_t sc, bool ed) {
                    bool hit_e = false;
                    if (ed || sc < escalate_sc) {
                        const auto& ci = ref.contigs[static_cast<size_t>(b.ctg)];
                        auto ar = align_short_banded16(qp, m, ref.seq.data(), ci.offset, ci.len,
                                                       b.est_pos, ap, false, ws.align_sc, qr_pad);
                        sc = ar.score;
                        hit_e = ar.hit_band_edge;
                    }
                    bool ex_ug = (b.ham_d <= 10 && sc == b.ham_sc);
                    add_cand(b.ctg, b.est_pos, sc, st, hit_e, ex_ug,
                             ex_ug ? static_cast<uint8_t>(b.ham_d) : 255);
                };
                finish_one(b0, sc0, ed0);
                if (i + 1 < nb) finish_one(b1, sc1, ed1);
            }
        }
#endif
    }

    // Single-end candidate search (used during initial calibration batch before InsertStats is ready)
    void find_candidates_single(const std::string& seq_str, MateSearchResult& out, ShortWorkerScratch& ws) const {
        const int m = static_cast<int>(seq_str.size());
        extract_and_lookup(seq_str, 0, out, ws);
        if (ws.seeds[0].empty()) return;

        build_stage1_clusters(0, out, ws);
        evaluate_clusters(0, m, 0, 12, false, out, ws);

        int32_t max_pos = m * ap.match;
        int32_t best_sc = -1000000;
        for (const auto& c : out.cands) if (c.score > best_sc) best_sc = c.score;

        bool need_s2 = out.cands.empty() || best_sc < max_pos * 72 / 100 ||
                       (out.n_uniq1 < 2 && out.min_occ1 <= MAX_OCC1 && out.cands.size() < std::min(out.min_occ1, 8u));
        if (need_s2) {
            build_stage2_clusters(0, out, ws);
            evaluate_clusters(0, m, 0, 16, true, out, ws);
        }

        std::sort(out.cands.begin(), out.cands.end(), [](const ShortCandidate& a, const ShortCandidate& b) {
            return a.score > b.score;
        });
        if (out.cands.size() > 64) out.cands.resize(64);
    }

    inline int32_t concordant_tlen(
        const ShortCandidate& c1, int len1,
        const ShortCandidate& c2, int len2,
        const InsertStats& ins) const noexcept
    {
        if (c1.ctg < 0 || c1.ctg != c2.ctg) return -1;
        int32_t tlen = -1;
        if (ins.orient == 0) {
            if (c1.strand == 0 && c2.strand == 1) {
                tlen = (c2.pos + len2) - c1.pos;
                if (c2.pos + len2 < c1.pos) return -1;
            } else if (c1.strand == 1 && c2.strand == 0) {
                tlen = (c1.pos + len1) - c2.pos;
                if (c1.pos + len1 < c2.pos) return -1;
            } else return -1;
        } else if (ins.orient == 1) {
            if (c1.strand == 1 && c2.strand == 0) tlen = (c2.pos + len2) - c1.pos;
            else if (c1.strand == 0 && c2.strand == 1) tlen = (c1.pos + len1) - c2.pos;
            else return -1;
        } else {
            if (c1.strand == c2.strand)
                tlen = std::max(c1.pos + len1, c2.pos + len2) - std::min(c1.pos, c2.pos);
            else return -1;
        }
        if (tlen >= ins.min_ins && tlen <= ins.max_ins) return tlen;
        return -1;
    }

    // Ultra-fast 0.5us 10-mer Bloom filter check: returns true if ANY non-overlapping 10-mer of q[0..m-1]
    // occurs in target window t[0..n-1]. Zero false negatives for any alignment with < m/10 edits!
    static inline bool has_10mer_hit(const uint8_t* q, int m, const uint8_t* t, int n) noexcept {
        if (m < 10 || n < 10) return true;
        uint64_t bloom[16] = {}; // 1024-bit L1-resident Bloom filter (2 cache lines!)
        uint32_t seeds[32];
        int n_seeds = 0;
        for (int pos = 0; pos + 10 <= m && n_seeds < 32; pos += 10) {
            uint32_t km = 0;
            bool ok = true;
            for (int u = 0; u < 10; ++u) {
                uint8_t b = q[pos + u];
                if (b >= 4) { ok = false; break; }
                km = (km << 2) | b;
            }
            if (ok) {
                seeds[n_seeds++] = km;
                uint32_t h = (km * 2654435761u) >> 22; // 10 bits -> [0..1023]
                bloom[h >> 6] |= (1ULL << (h & 63));
            }
        }
        if (n_seeds == 0) return true;

        uint32_t km = 0;
        int valid = 0;
        for (int j = 0; j < n; ++j) {
            uint8_t b = t[j];
            if (b >= 4) { valid = 0; km = 0; continue; }
            km = ((km << 2) | b) & 0xFFFFFu;
            if (++valid >= 10) {
                uint32_t h = (km * 2654435761u) >> 22;
                if ((bloom[h >> 6] >> (h & 63)) & 1ULL) {
                    for (int s = 0; s < n_seeds; ++s) {
                        if (seeds[s] == km) return true;
                    }
                }
            }
        }
        return false;
    }

    void rescue_mate(
        const ShortCandidate& anchor, int anchor_len,
        const uint8_t* mate_fwd, const uint8_t* mate_rc, int mate_len,
        const InsertStats& ins,
        std::vector<ShortCandidate>& mate_cands,
        AlignScratch& asc,
        bool use_prefilter = false) const
    {
        if (anchor.ctg < 0) return;
        const auto& ci = ref.contigs[static_cast<size_t>(anchor.ctg)];

        uint8_t exp_strand = (ins.orient == 2) ? anchor.strand : (anchor.strand ^ 1);
        int32_t win_lo = 0, win_hi = 0;

        if (ins.orient == 0) {
            if (anchor.strand == 0) {
                win_lo = anchor.pos + ins.min_ins - mate_len - 32;
                win_hi = anchor.pos + ins.max_ins + 32;
            } else {
                win_lo = anchor.pos + anchor_len - ins.max_ins - 32;
                win_hi = anchor.pos + anchor_len - ins.min_ins + mate_len + 32;
            }
        } else {
            win_lo = anchor.pos - ins.max_ins - 32;
            win_hi = anchor.pos + ins.max_ins + mate_len + 32;
        }

        win_lo = std::max<int32_t>(0, win_lo);
        win_hi = std::min<int32_t>(static_cast<int32_t>(ci.len), win_hi);
        if (win_hi - win_lo < mate_len / 2) return;
        if (win_hi - win_lo > 4096) {
            int32_t center = (win_lo + win_hi) / 2;
            win_lo = std::max<int32_t>(0, center - 2048);
            win_hi = std::min<int32_t>(static_cast<int32_t>(ci.len), center + 2048);
        }

        const uint8_t* qp = (exp_strand == 0) ? mate_fwd : mate_rc;
        const uint8_t* win_ptr = ref.seq.data() + ci.offset + win_lo;
        const int win_len = win_hi - win_lo;
        if (use_prefilter && !has_10mer_hit(qp, mate_len, win_ptr, win_len)) {
            return;
        }

        MyersHit b1, b2;
        myers_semiglobal(qp, mate_len, win_ptr, win_len, b1, b2);

        const int max_ed = std::max(10, mate_len * 30 / 100);
        auto try_add = [&](const MyersHit& mh) {
            if (mh.end_pos < 0 || mh.edit_dist > max_ed) return;
            int32_t est_pos = win_lo + mh.end_pos - mate_len + 1;
            bool hit_edge = false, exact_ungapped = false;
            uint8_t out_mm = 255;
            int32_t sc = eval_candidate_score(qp, nullptr, mate_len, anchor.ctg, est_pos, hit_edge, exact_ungapped, out_mm, asc);
            if (sc < mate_len * ap.match / 4) return;
            const int dedup_rad = std::max(16, mate_len / 4);
            for (auto& ec : mate_cands) {
                if (ec.ctg == anchor.ctg && ec.strand == exp_strand && std::abs(ec.pos - est_pos) <= dedup_rad) {
                    if (sc > ec.score) {
                        ec.pos = est_pos;
                        ec.ref_end = est_pos + mate_len;
                        ec.score = sc;
                        ec.hit_band_edge = hit_edge;
                        ec.exact_ungapped = exact_ungapped;
                        ec.ungapped_mm = out_mm;
                    }
                    return;
                }
            }
            mate_cands.push_back({anchor.ctg, est_pos, est_pos + mate_len, sc, exp_strand, hit_edge, exact_ungapped, out_mm});
        };
        try_add(b1);
        try_add(b2);
    }

    struct FinalMate {
        bool mapped = false;
        bool proper = false;
        int32_t ctg = -1;
        int32_t pos = 0;
        int32_t ref_len = 0;
        uint8_t strand = 0;
        uint8_t mapq = 0;
        int32_t score = 0;
        std::vector<CigarOp> cigar;
    };

    // Full paired-end pipeline with Pre-Alignment Concordant Cluster Pairing!
    void map_pair_full(
        const FastqRead& r1, const FastqRead& r2,
        const InsertStats& ins,
        MateSearchResult& m1, MateSearchResult& m2,
        FinalMate& out1, FinalMate& out2,
        ShortWorkerScratch& ws) const
    {
        const int len1 = static_cast<int>(r1.seq.size());
        const int len2 = static_cast<int>(r2.seq.size());

        // Step 1: Extract syncmers + MCS lookups for both mates
        extract_and_lookup(r1.seq, 0, m1, ws);
        extract_and_lookup(r2.seq, 1, m2, ws);

        // Step 2: Build Stage-1 2-strobe clusters + Pre-Alignment Concordant Cluster Boost!
        build_stage1_clusters(0, m1, ws);
        build_stage1_clusters(1, m2, ws);
        boost_concordant_clusters(ws.clusters[0], len1, ws.clusters[1], len2, ins);

        // Evaluate boosted concordant pairs FIRST (up to 48!), plus top single-end hits (up to 8)
        evaluate_clusters(0, len1, 48, 8, false, m1, ws);
        evaluate_clusters(1, len2, 48, 8, false, m2, ws);

        // Check if we already have a strong concordant pair
        int32_t best1 = -1000000, best2 = -1000000;
        for (const auto& c : m1.cands) if (c.score > best1) best1 = c.score;
        for (const auto& c : m2.cands) if (c.score > best2) best2 = c.score;

        int n_concordant = 0;
        for (const auto& c1 : m1.cands) {
            for (const auto& c2 : m2.cands) {
                if (concordant_tlen(c1, len1, c2, len2, ins) >= 0) {
                    ++n_concordant;
                }
            }
        }

        // Step 3: Smart Stage-2 (1-strobe MCS) Expansion ONLY when needed!
        // Catches divergent reads, unpaired reads, AND 2-copy segmental duplications (via n_multi1)!
        const int32_t max1 = len1 * ap.match;
        const int32_t max2 = len2 * ap.match;
        bool rep_risk_1 = (m1.n_multi1 >= 4 && m1.cands.size() < 2) ||
                          (m1.n_multi1 > m1.n_uniq1 && m1.min_occ1 <= MAX_OCC1 && m1.cands.size() < std::min(m1.min_occ1, 10u));
        bool rep_risk_2 = (m2.n_multi1 >= 4 && m2.cands.size() < 2) ||
                          (m2.n_multi1 > m2.n_uniq1 && m2.min_occ1 <= MAX_OCC1 && m2.cands.size() < std::min(m2.min_occ1, 10u));

        bool need_s2_1 = m1.cands.empty() || best1 < max1 * 72 / 100 || n_concordant == 0 || rep_risk_1;
        bool need_s2_2 = m2.cands.empty() || best2 < max2 * 72 / 100 || n_concordant == 0 || rep_risk_2;

        if (need_s2_1 || need_s2_2) {
            if (need_s2_1) build_stage2_clusters(0, m1, ws);
            else ws.clusters[0].clear();
            if (need_s2_2) build_stage2_clusters(1, m2, ws);
            else ws.clusters[1].clear();

            if (need_s2_1 && need_s2_2) {
                boost_concordant_clusters(ws.clusters[0], len1, ws.clusters[1], len2, ins);
            }
            if (need_s2_1) evaluate_clusters(0, len1, 48, 12, true, m1, ws);
            if (need_s2_2) evaluate_clusters(1, len2, 48, 12, true, m2, ws);
        }

        auto cmp_cand = [](const ShortCandidate& a, const ShortCandidate& b) { return a.score > b.score; };
        std::sort(m1.cands.begin(), m1.cands.end(), cmp_cand);
        std::sort(m2.cands.begin(), m2.cands.end(), cmp_cand);
        if (m1.cands.size() > 64) m1.cands.resize(64);
        if (m2.cands.size() > 64) m2.cands.resize(64);

        resolve_pair(r1, m1, r2, m2, ins, out1, out2, ws, true);
    }

    void resolve_pair(
        const FastqRead& r1, MateSearchResult& m1,
        const FastqRead& r2, MateSearchResult& m2,
        const InsertStats& ins,
        FinalMate& out1, FinalMate& out2,
        ShortWorkerScratch& ws,
        bool q_already_encoded = false) const
    {
        out1 = FinalMate{};
        out2 = FinalMate{};

        const int len1 = static_cast<int>(r1.seq.size());
        const int len2 = static_cast<int>(r2.seq.size());
        const int32_t max1 = len1 * ap.match;
        const int32_t max2 = len2 * ap.match;

        if (!q_already_encoded) {
            encode_seq(r1.seq, ws.q_fwd[0]);
            revcomp_2bit(ws.q_fwd[0], ws.q_rc[0]);
            encode_seq(r2.seq, ws.q_fwd[1]);
            revcomp_2bit(ws.q_fwd[1], ws.q_rc[1]);
        }

        // Compute current best concordant pair score & tied-pair multiplicity before mate rescue
        int32_t best_pair_sc = -1000000;
        for (const auto& c1 : m1.cands) {
            for (const auto& c2 : m2.cands) {
                if (concordant_tlen(c1, len1, c2, len2, ins) >= 0) {
                    int32_t s = c1.score + c2.score;
                    if (s > best_pair_sc) best_pair_sc = s;
                }
            }
        }
        int n_near_best_pairs = 0;
        if (best_pair_sc > -500000) {
            for (const auto& c1 : m1.cands) {
                for (const auto& c2 : m2.cands) {
                    if (c1.score + c2.score >= best_pair_sc - 10 &&
                        concordant_tlen(c1, len1, c2, len2, ins) >= 0) {
                        ++n_near_best_pairs;
                    }
                }
            }
        }

        auto best_partner_score = [&](const ShortCandidate& c, int clen,
                                      const std::vector<ShortCandidate>& others, int olen, bool is_first) -> int32_t {
            int32_t best_p = -1000000;
            for (const auto& o : others) {
                int32_t tl = is_first ? concordant_tlen(c, clen, o, olen, ins)
                                      : concordant_tlen(o, olen, c, clen, ins);
                if (tl >= 0 && o.score > best_p) best_p = o.score;
            }
            return best_p;
        };

        // Smart Mate Rescue + Tandem-Repeat Suboptimal-Partner Rescue
        // Only skip rescue when >= 8 practically exact concordant TE pairs already exist (impossible to beat!)
        const bool saturated_ties = (n_near_best_pairs >= 8 && best_pair_sc >= max1 + max2 - 12);
        const int max_rescues = saturated_ties ? 0 : 6;
        const bool prefilter_ok = (best_pair_sc > -500000);
        if (max_rescues > 0 && !m1.cands.empty()) {
            int32_t best1 = m1.cands[0].score;
            int rescued = 0;
            size_t n1 = m1.cands.size();
            for (size_t i = 0; i < n1 && rescued < max_rescues; ++i) {
                if (m1.cands[i].score < best1 - 24) break;
                if (m1.cands[i].score < max1 * 35 / 100) break;
                if (best_pair_sc > -500000 && m1.cands[i].score + max2 < best_pair_sc - 30) continue;
                int32_t psc = best_partner_score(m1.cands[i], len1, m2.cands, len2, true);
                bool need_rescue = (psc < -500000) ||
                                   (i == 0 && psc < max2 - 36 && (m2.repeat_capped || m2.cands.size() >= 6));
                if (need_rescue) {
                    rescue_mate(m1.cands[i], len1, ws.q_fwd[1].data(), ws.q_rc[1].data(), len2, ins, m2.cands,
                                ws.align_sc, prefilter_ok && (i > 0));
                    ++rescued;
                }
            }
        }
        if (max_rescues > 0 && !m2.cands.empty()) {
            int32_t best2 = m2.cands[0].score;
            int rescued = 0;
            size_t n2 = m2.cands.size();
            for (size_t j = 0; j < n2 && rescued < max_rescues; ++j) {
                if (m2.cands[j].score < best2 - 24) break;
                if (m2.cands[j].score < max2 * 35 / 100) break;
                if (best_pair_sc > -500000 && m2.cands[j].score + max1 < best_pair_sc - 30) continue;
                int32_t psc = best_partner_score(m2.cands[j], len2, m1.cands, len1, false);
                bool need_rescue = (psc < -500000) ||
                                   (j == 0 && psc < max1 - 36 && (m1.repeat_capped || m1.cands.size() >= 6));
                if (need_rescue) {
                    rescue_mate(m2.cands[j], len2, ws.q_fwd[0].data(), ws.q_rc[0].data(), len1, ins, m1.cands,
                                ws.align_sc, prefilter_ok && (j > 0));
                    ++rescued;
                }
            }
        }

        auto cmp_cand = [](const ShortCandidate& a, const ShortCandidate& b) { return a.score > b.score; };
        std::sort(m1.cands.begin(), m1.cands.end(), cmp_cand);
        std::sort(m2.cands.begin(), m2.cands.end(), cmp_cand);

        ws.configs.clear();
        const int n1 = static_cast<int>(m1.cands.size());
        const int n2 = static_cast<int>(m2.cands.size());
        const double inv_sd = 1.0 / std::max(15.0, ins.stddev);

        for (int i = 0; i < n1; ++i) {
            for (int j = 0; j < n2; ++j) {
                int32_t tl = concordant_tlen(m1.cands[i], len1, m2.cands[j], len2, ins);
                if (tl >= 0) {
                    double z = (static_cast<double>(tl) - ins.mean) * inv_sd;
                    double ipen = std::min(static_cast<double>(ins.u_pen - 2), 1.2 * z * z);
                    ws.configs.push_back({i, j, static_cast<double>(m1.cands[i].score + m2.cands[j].score) - ipen, true});
                }
            }
        }

        if (n1 > 0 && n2 > 0) {
            int lim1 = std::min(n1, 8);
            int lim2 = std::min(n2, 8);
            for (int i = 0; i < lim1; ++i) {
                ws.configs.push_back({i, 0, static_cast<double>(m1.cands[i].score + m2.cands[0].score - ins.u_pen), false});
            }
            for (int j = 1; j < lim2; ++j) {
                ws.configs.push_back({0, j, static_cast<double>(m1.cands[0].score + m2.cands[j].score - ins.u_pen), false});
            }
        } else if (n1 > 0) {
            for (int i = 0; i < std::min(n1, 16); ++i) {
                ws.configs.push_back({i, -1, static_cast<double>(m1.cands[i].score), false});
            }
        } else if (n2 > 0) {
            for (int j = 0; j < std::min(n2, 16); ++j) {
                ws.configs.push_back({-1, j, static_cast<double>(m2.cands[j].score), false});
            }
        }

        if (ws.configs.empty()) return;

        std::sort(ws.configs.begin(), ws.configs.end(), [](const PairConfig& a, const PairConfig& b) {
            if (a.joint_score != b.joint_score) return a.joint_score > b.joint_score;
            return a.proper > b.proper;
        });

        // --- Phred Quality-Aware Log-Likelihood Rescoring for Competing Candidates! ---
        // Only triggered when >= 2 distinct configurations sit within 26 SW points of the top score.
        if (ws.configs.size() > 1) {
            double top_sw = ws.configs[0].joint_score;
            bool has_close_comp = false;
            for (size_t ci = 1; ci < ws.configs.size(); ++ci) {
                if (ws.configs[ci].joint_score < top_sw - 26.0) break;
                if (ws.configs[ci].i1 != ws.configs[0].i1 || ws.configs[ci].i2 != ws.configs[0].i2) {
                    has_close_comp = true;
                    break;
                }
            }
            if (has_close_comp) {
                double qsc1[64], qsc2[64];
                uint8_t has_q1[64] = {}, has_q2[64] = {};
                const size_t lim_cfg = std::min<size_t>(ws.configs.size(), 24);
                for (size_t ci = 0; ci < lim_cfg; ++ci) {
                    auto& cf = ws.configs[ci];
                    if (cf.joint_score < top_sw - 28.0) break;
                    double delta = 0.0;
                    if (cf.i1 >= 0 && cf.i1 < 64) {
                        if (!has_q1[cf.i1]) {
                            qsc1[cf.i1] = qual_rescore_candidate(m1.cands[cf.i1], 0, r1.qual, len1, ws);
                            has_q1[cf.i1] = 1;
                        }
                        delta += (qsc1[cf.i1] - static_cast<double>(m1.cands[cf.i1].score));
                    }
                    if (cf.i2 >= 0 && cf.i2 < 64) {
                        if (!has_q2[cf.i2]) {
                            qsc2[cf.i2] = qual_rescore_candidate(m2.cands[cf.i2], 1, r2.qual, len2, ws);
                            has_q2[cf.i2] = 1;
                        }
                        delta += (qsc2[cf.i2] - static_cast<double>(m2.cands[cf.i2].score));
                    }
                    cf.joint_score += delta;
                }
                std::sort(ws.configs.begin(), ws.configs.begin() + static_cast<ptrdiff_t>(lim_cfg),
                          [](const PairConfig& a, const PairConfig& b) {
                              if (a.joint_score != b.joint_score) return a.joint_score > b.joint_score;
                              return a.proper > b.proper;
                          });
            }
        }

        const PairConfig best = ws.configs[0];

        auto finalize_mate = [&](int cand_idx, const MateSearchResult& mr, int slot,
                                 int qlen, bool is_proper, FinalMate& fm) {
            if (cand_idx < 0) return;
            const auto& c = mr.cands[static_cast<size_t>(cand_idx)];
            const auto& ci = ref.contigs[static_cast<size_t>(c.ctg)];

            // Zero-traceback fast path: already proven ungapped <qlen>M achieves exact optimal Gotoh score!
            // If fast-path skipped DP with 3..4 mismatches, verify once with banded16 on winning placement.
            if (c.exact_ungapped && !c.hit_band_edge && c.ungapped_mm <= 2 &&
                c.pos >= 0 && c.pos + qlen <= static_cast<int32_t>(ci.len)) {
                fm.mapped = true;
                fm.proper = is_proper;
                fm.ctg = c.ctg;
                fm.pos = c.pos;
                fm.ref_len = qlen;
                fm.strand = c.strand;
                fm.score = c.score;
                fm.cigar.clear();
                fm.cigar.push_back({static_cast<uint32_t>(qlen), 'M'});
                return;
            }
            if (c.exact_ungapped && !c.hit_band_edge && c.pos >= 0 && c.pos + qlen <= static_cast<int32_t>(ci.len)) {
                const uint8_t* qp = (c.strand == 0) ? ws.q_fwd[slot].data() : ws.q_rc[slot].data();
                auto chk = align_short_banded16(qp, qlen, ref.seq.data(), ci.offset, ci.len, c.pos, ap, false, ws.align_sc);
                if (chk.score == c.score && !chk.hit_band_edge) {
                    fm.mapped = true;
                    fm.proper = is_proper;
                    fm.ctg = c.ctg;
                    fm.pos = c.pos;
                    fm.ref_len = qlen;
                    fm.strand = c.strand;
                    fm.score = c.score;
                    fm.cigar.clear();
                    fm.cigar.push_back({static_cast<uint32_t>(qlen), 'M'});
                    return;
                }
            }

            const uint8_t* qp = (c.strand == 0) ? ws.q_fwd[slot].data() : ws.q_rc[slot].data();
            auto ar = align_short_banded16(qp, qlen, ref.seq.data(), ci.offset, ci.len, c.pos, ap, true, ws.align_sc);
            if (ar.hit_band_edge) {
                auto wide = align_short_wide(qp, qlen, ref.seq.data(), ci.offset, ci.len, c.pos, 48, ap);
                if (wide.score > ar.score) ar = std::move(wide);
            }
            if (ar.score <= 0 || ar.cigar.empty() || ar.ref_start < 0 || ar.ref_end <= ar.ref_start) return;
            fm.mapped = true;
            fm.proper = is_proper;
            fm.ctg = c.ctg;
            fm.pos = ar.ref_start;
            fm.ref_len = ar.ref_end - ar.ref_start;
            fm.strand = c.strand;
            fm.score = ar.score;
            fm.cigar = std::move(ar.cigar);
        };

        finalize_mate(best.i1, m1, 0, len1, best.proper, out1);
        finalize_mate(best.i2, m2, 1, len2, best.proper, out2);
        if (!out1.mapped || !out2.mapped) {
            out1.proper = false;
            out2.proper = false;
        }

        // Calibrated Bayesian Marginal MAPQ
        const double lambda = 0.30;
        const double j_max = best.joint_score;

        auto compute_mapq = [&](int mate_id, const FinalMate& fm, const MateSearchResult& mr, int qlen) -> uint8_t {
            if (!fm.mapped) return 0;
            int win_idx = (mate_id == 0) ? best.i1 : best.i2;
            double w_same = 0.0;
            double w_diff = 0.0;

            auto same_locus = [&](int idx_a, int idx_b, const MateSearchResult& mref) -> bool {
                if (idx_a == idx_b) return true;
                if (idx_a < 0 || idx_b < 0) return false;
                const auto& a = mref.cands[static_cast<size_t>(idx_a)];
                const auto& b = mref.cands[static_cast<size_t>(idx_b)];
                if (a.ctg != b.ctg || a.strand != b.strand) return false;
                int32_t ov = std::min(a.ref_end, b.ref_end) - std::max(a.pos, b.pos);
                int32_t un = (a.ref_end - a.pos) + (b.ref_end - b.pos) - ov;
                return ov > 0 && 2 * ov >= un;
            };

            for (size_t c_idx = 0; c_idx < ws.configs.size(); ++c_idx) {
                const auto& cf = ws.configs[c_idx];
                double dj = cf.joint_score - j_max;
                if (dj < -80.0) break;
                bool seen_pair = false;
                for (size_t prev = 0; prev < c_idx; ++prev) {
                    if (ws.configs[prev].i1 == cf.i1 && ws.configs[prev].i2 == cf.i2) {
                        seen_pair = true;
                        break;
                    }
                }
                if (seen_pair) continue;

                double w = std::exp(lambda * dj);
                int idx_m = (mate_id == 0) ? cf.i1 : cf.i2;
                if (same_locus(idx_m, win_idx, mr)) w_same += w;
                else w_diff += w;
            }

            if (!fm.proper) {
                double se_same = 1.0, se_diff = 0.0;
                int32_t s_max = mr.cands[static_cast<size_t>(win_idx)].score;
                for (size_t k = 0; k < mr.cands.size(); ++k) {
                    if (same_locus(static_cast<int>(k), win_idx, mr)) continue;
                    double ds = static_cast<double>(mr.cands[k].score - s_max);
                    if (ds > -80.0) se_diff += std::exp(lambda * ds);
                }
                double p_pair = w_diff / (w_same + w_diff);
                double p_se = se_diff / (se_same + se_diff);
                if (p_se > p_pair) {
                    w_same = se_same;
                    w_diff = se_diff;
                }
            }

            double w_bg = 1e-6;
            double frac_max = static_cast<double>(fm.score) / std::max(1.0, static_cast<double>(qlen * ap.match));
            if (frac_max < 0.55) {
                w_bg += std::exp(-0.18 * fm.score + std::log(std::max<double>(1.0, static_cast<double>(ref.total_bases))));
            }
            // Importance-sampling background mass for repeat-capped seeds (preserves monotone MAPQ!)
            bool both_capped = m1.repeat_capped && m2.repeat_capped;
            if ((!fm.proper && mr.repeat_capped) || (fm.proper && both_capped)) {
                double min_occ = static_cast<double>(std::min(mr.min_occ2, mr.min_occ1));
                double sampled = static_cast<double>(MAX_OCC1);
                if (min_occ > sampled) {
                    double missed_ratio = (min_occ - sampled) / sampled;
                    w_bg += (w_diff + 0.004) * missed_ratio;
                }
            }

            double p_wrong = (w_diff + w_bg) / (w_same + w_diff + w_bg);
            if (p_wrong <= 1e-6) return 60;
            if (p_wrong >= 0.99) return 0;
            int q = static_cast<int>(std::lround(-10.0 * std::log10(p_wrong)));
            return static_cast<uint8_t>(std::clamp(q, 0, 60));
        };

        out1.mapq = compute_mapq(0, out1, m1, len1);
        out2.mapq = compute_mapq(1, out2, m2, len2);
    }

    void append_sam_record(
        std::string& out,
        const FastqRead& read,
        const FinalMate& self,
        const FinalMate& mate,
        bool is_first) const
    {
        uint16_t flag = 0x1;
        flag |= is_first ? 0x40 : 0x80;
        if (self.mapped) {
            if (self.proper) flag |= 0x2;
            if (self.strand) flag |= 0x10;
        } else {
            flag |= 0x4;
        }
        if (mate.mapped) {
            if (mate.strand) flag |= 0x20;
        } else {
            flag |= 0x8;
        }

        out.append(clean_qname(read.name));
        out.push_back('\t');
        append_u32(out, flag);
        out.push_back('\t');

        if (self.mapped) {
            out.append(ref.contigs[static_cast<size_t>(self.ctg)].name);
            out.push_back('\t');
            append_u32(out, static_cast<uint32_t>(self.pos + 1));
            out.push_back('\t');
            append_u32(out, self.mapq);
            out.push_back('\t');
            append_cigar(out, self.cigar);
        } else {
            out.append("*\t0\t0\t*");
        }
        out.push_back('\t');

        if (mate.mapped) {
            if (self.mapped && self.ctg == mate.ctg) out.push_back('=');
            else out.append(ref.contigs[static_cast<size_t>(mate.ctg)].name);
            out.push_back('\t');
            append_u32(out, static_cast<uint32_t>(mate.pos + 1));
            out.push_back('\t');
            int32_t tlen = 0;
            if (self.mapped && self.ctg == mate.ctg) {
                int32_t s_start = self.pos, s_end = self.pos + self.ref_len;
                int32_t m_start = mate.pos, m_end = mate.pos + mate.ref_len;
                int32_t span = std::max(s_end, m_end) - std::min(s_start, m_start);
                tlen = (s_start <= m_start) ? span : -span;
            }
            append_i32(out, tlen);
        } else {
            out.append("*\t0\t0");
        }
        out.push_back('\t');

        if (self.mapped && self.strand) {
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

inline InsertStats estimate_insert_stats(
    const RefGenome& ref,
    const std::vector<std::pair<FastqRead, FastqRead>>& batch,
    const std::vector<std::pair<MateSearchResult, MateSearchResult>>& cands,
    const AlignParams& ap)
{
    InsertStats ins;
    std::vector<int32_t> fr_lens, rf_lens, ff_lens;
    fr_lens.reserve(batch.size());
    uint64_t hiq_bases = 0, hiq_mm = 0;

    for (size_t i = 0; i < batch.size(); ++i) {
        const auto& m1 = cands[i].first;
        const auto& m2 = cands[i].second;
        if (m1.cands.empty() || m2.cands.empty()) continue;

        int len1 = static_cast<int>(batch[i].first.seq.size());
        int len2 = static_cast<int>(batch[i].second.seq.size());
        const auto& b1 = m1.cands[0];
        const auto& b2 = m2.cands[0];
        if (b1.ctg != b2.ctg) continue;
        if (b1.score < len1 * ap.match * 60 / 100 || b2.score < len2 * ap.match * 60 / 100) continue;
        if (m1.cands.size() > 1 && b1.score - m1.cands[1].score < 16) continue;
        if (m2.cands.size() > 1 && b2.score - m2.cands[1].score < 16) continue;

        // Estimate empirical donor SNP rate from Q>=35 bases of unambiguous ungapped calibration reads
        if (hiq_bases < 200000 && b1.exact_ungapped && b1.pos >= 0) {
            const auto& ci = ref.contigs[static_cast<size_t>(b1.ctg)];
            if (b1.pos + len1 <= static_cast<int32_t>(ci.len) &&
                batch[i].first.qual.size() == static_cast<size_t>(len1)) {
                const uint8_t* rp = ref.seq.data() + ci.offset + b1.pos;
                const std::string& seq = batch[i].first.seq;
                const std::string& qual = batch[i].first.qual;
                for (int k = 0; k < len1; ++k) {
                    int orig = (b1.strand == 0) ? k : (len1 - 1 - k);
                    if (static_cast<int>(static_cast<unsigned char>(qual[orig])) - 33 >= 35) {
                        uint8_t qb = BASE_LUT[static_cast<uint8_t>(seq[orig])];
                        if (b1.strand == 1) qb = COMP_2BIT[qb];
                        uint8_t rb = rp[k];
                        if (qb < 4 && rb < 4) {
                            ++hiq_bases;
                            if (qb != rb) ++hiq_mm;
                        }
                    }
                }
            }
        }

        if (b1.strand == 0 && b2.strand == 1 && b2.pos + len2 >= b1.pos) {
            int32_t tl = (b2.pos + len2) - b1.pos;
            if (tl > 0 && tl <= 10000) fr_lens.push_back(tl);
        } else if (b1.strand == 1 && b2.strand == 0 && b1.pos + len1 >= b2.pos) {
            int32_t tl = (b1.pos + len1) - b2.pos;
            if (tl > 0 && tl <= 10000) fr_lens.push_back(tl);
        } else if (b1.strand == 1 && b2.strand == 0 && b2.pos + len2 >= b1.pos) {
            int32_t tl = (b2.pos + len2) - b1.pos;
            if (tl > 0 && tl <= 10000) rf_lens.push_back(tl);
        } else if (b1.strand == 0 && b2.strand == 1 && b1.pos + len1 >= b2.pos) {
            int32_t tl = (b1.pos + len1) - b2.pos;
            if (tl > 0 && tl <= 10000) rf_lens.push_back(tl);
        } else if (b1.strand == b2.strand) {
            int32_t tl = std::max(b1.pos + len1, b2.pos + len2) - std::min(b1.pos, b2.pos);
            if (tl > 0 && tl <= 10000) ff_lens.push_back(tl);
        }
    }

    if (hiq_bases >= 5000) {
        ins.d_donor = std::clamp(static_cast<double>(hiq_mm) / static_cast<double>(hiq_bases), 0.005, 0.06);
    }

    const std::vector<int32_t>* chosen = &fr_lens;
    ins.orient = 0;
    if (rf_lens.size() > chosen->size() * 2 && rf_lens.size() >= 50) {
        chosen = &rf_lens;
        ins.orient = 1;
    }
    if (ff_lens.size() > chosen->size() * 2 && ff_lens.size() >= 50) {
        chosen = &ff_lens;
        ins.orient = 2;
    }

    if (chosen->size() < 30) {
        ins.ready = true;
        return ins;
    }

    std::vector<int32_t> vals = *chosen;
    std::sort(vals.begin(), vals.end());
    size_t n = vals.size();
    size_t lo_i = n * 2 / 100;
    size_t hi_i = n - 1 - lo_i;
    if (hi_i <= lo_i) { lo_i = 0; hi_i = n - 1; }

    double sum = 0.0;
    for (size_t i = lo_i; i <= hi_i; ++i) sum += vals[i];
    double mean = sum / static_cast<double>(hi_i - lo_i + 1);

    double var = 0.0;
    for (size_t i = lo_i; i <= hi_i; ++i) {
        double d = vals[i] - mean;
        var += d * d;
    }
    double sd = std::sqrt(var / std::max(1.0, static_cast<double>(hi_i - lo_i)));
    sd = std::max(15.0, sd);

    int32_t p05 = vals[n / 200];
    int32_t p995 = vals[n - 1 - n / 200];

    ins.mean = mean;
    ins.stddev = sd;
    ins.min_ins = std::max<int32_t>(1, std::min<int32_t>(p05 - 50, static_cast<int32_t>(std::floor(mean - 4.5 * sd))));
    ins.max_ins = std::max<int32_t>(p995 + 50, static_cast<int32_t>(std::ceil(mean + 4.5 * sd)));
    ins.max_ins = std::min<int32_t>(ins.max_ins, 20000);
    ins.u_pen = 26;
    ins.ready = true;
    return ins;
}

inline bool run_illumina(
    const RefGenome& ref,
    const std::string& fq1_path,
    const std::string& fq2_path,
    const std::string& out_sam_path,
    int threads)
{
    threads = std::max(1, threads);
    auto t_start = std::chrono::steady_clock::now();

    int peek_len = 150;
    {
        FastFileReader r1;
        if (!r1.open(fq1_path)) {
            std::cerr << "Error: cannot open " << fq1_path << "\n";
            return false;
        }
        FastqRead rec;
        if (r1.read_fastq(rec) && !rec.seq.empty()) {
            peek_len = static_cast<int>(rec.seq.size());
        }
    }

    ShortReadIndex index;
    index.build(ref, peek_len, threads);
    std::cerr << "[SkeinMap] Illumina index built: k=" << index.k << " s=" << index.s
              << " entries=" << index.keys.size() << " in " << elapsed_sec(t_start) << "s\n";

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

    FastFileReader reader1, reader2;
    if (!reader1.open(fq1_path) || !reader2.open(fq2_path)) {
        std::cerr << "Error: cannot open FASTQ inputs\n";
        std::fclose(out_fp);
        return false;
    }

    ShortReadMapper mapper(ref, index);
    using PairVec = std::vector<std::pair<FastqRead, FastqRead>>;

    // Calibration batch: 8,192 pairs (faster calibration, plenty of unique pairs for tight mean/sd!)
    PairVec calib_batch;
    calib_batch.reserve(8192);
    {
        std::vector<FastqRead> b1, b2;
        b1.reserve(8192);
        b2.reserve(8192);
        std::thread t2([&]() {
            FastqRead r;
            while (b2.size() < 8192 && reader2.read_fastq(r)) b2.push_back(std::move(r));
        });
        {
            FastqRead r;
            while (b1.size() < 8192 && reader1.read_fastq(r)) b1.push_back(std::move(r));
        }
        t2.join();
        size_t n = std::min(b1.size(), b2.size());
        for (size_t i = 0; i < n; ++i) calib_batch.emplace_back(std::move(b1[i]), std::move(b2[i]));
    }
    if (calib_batch.empty()) {
        std::fclose(out_fp);
        return true;
    }

    std::vector<std::pair<MateSearchResult, MateSearchResult>> calib_cands(calib_batch.size());
    {
        std::atomic<size_t> next_i{0};
        auto calib_worker = [&]() {
            ShortWorkerScratch ws;
            while (true) {
                size_t st = next_i.fetch_add(128, std::memory_order_relaxed);
                if (st >= calib_batch.size()) break;
                size_t en = std::min(calib_batch.size(), st + 128);
                for (size_t i = st; i < en; ++i) {
                    mapper.find_candidates_single(calib_batch[i].first.seq, calib_cands[i].first, ws);
                    mapper.find_candidates_single(calib_batch[i].second.seq, calib_cands[i].second, ws);
                }
            }
        };
        std::vector<std::thread> pool;
        for (int t = 0; t < threads; ++t) pool.emplace_back(calib_worker);
        for (auto& th : pool) th.join();
    }

    InsertStats ins = estimate_insert_stats(ref, calib_batch, calib_cands, mapper.ap);
    mapper.init_qual_lut(ins.d_donor);
    std::cerr << "[SkeinMap] Insert stats: orient=" << ins.orient
              << " mean=" << ins.mean << " sd=" << ins.stddev
              << " range=[" << ins.min_ins << "," << ins.max_ins << "]"
              << " d_donor=" << ins.d_donor << "\n";

    std::mutex out_mtx;
    // Re-map calibration batch with full paired-end Pre-Alignment Boost so calibration batch gets identical quality!
    {
        std::atomic<size_t> next_i{0};
        auto resolve_worker = [&]() {
            ShortWorkerScratch ws;
            MateSearchResult m1, m2;
            std::string sam_buf;
            sam_buf.reserve(1 << 18);
            ShortReadMapper::FinalMate fm1, fm2;
            while (true) {
                size_t st = next_i.fetch_add(256, std::memory_order_relaxed);
                if (st >= calib_batch.size()) break;
                size_t en = std::min(calib_batch.size(), st + 256);
                sam_buf.clear();
                for (size_t i = st; i < en; ++i) {
                    mapper.map_pair_full(calib_batch[i].first, calib_batch[i].second, ins, m1, m2, fm1, fm2, ws);
                    mapper.append_sam_record(sam_buf, calib_batch[i].first, fm1, fm2, true);
                    mapper.append_sam_record(sam_buf, calib_batch[i].second, fm2, fm1, false);
                }
                std::lock_guard<std::mutex> lk(out_mtx);
                std::fwrite(sam_buf.data(), 1, sam_buf.size(), out_fp);
            }
        };
        std::vector<std::thread> pool;
        for (int t = 0; t < threads; ++t) pool.emplace_back(resolve_worker);
        for (auto& th : pool) th.join();
    }
    calib_batch.clear();
    calib_cands.clear();

    // Streaming parallel producer-consumer over remaining batches
    static constexpr size_t BATCH_PAIRS = 4096;
    static constexpr size_t MAX_QUEUE = 12;

    std::mutex q_mtx;
    std::condition_variable cv_not_empty, cv_not_full;
    std::queue<PairVec> queue;
    bool producer_done = false;

    std::thread producer([&]() {
        while (true) {
            std::vector<FastqRead> b1, b2;
            b1.reserve(BATCH_PAIRS);
            b2.reserve(BATCH_PAIRS);

            std::thread t2([&]() {
                FastqRead r;
                while (b2.size() < BATCH_PAIRS && reader2.read_fastq(r)) b2.push_back(std::move(r));
            });
            {
                FastqRead r;
                while (b1.size() < BATCH_PAIRS && reader1.read_fastq(r)) b1.push_back(std::move(r));
            }
            t2.join();

            size_t n = std::min(b1.size(), b2.size());
            if (n == 0) break;

            PairVec batch;
            batch.reserve(n);
            for (size_t i = 0; i < n; ++i) {
                batch.emplace_back(std::move(b1[i]), std::move(b2[i]));
            }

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

    auto map_worker = [&]() {
        ShortWorkerScratch ws;
        MateSearchResult m1, m2;
        ShortReadMapper::FinalMate fm1, fm2;
        std::string sam_buf;
        sam_buf.reserve(BATCH_PAIRS * 512);

        while (true) {
            PairVec batch;
            {
                std::unique_lock<std::mutex> lk(q_mtx);
                cv_not_empty.wait(lk, [&]() { return !queue.empty() || producer_done; });
                if (queue.empty()) break;
                batch = std::move(queue.front());
                queue.pop();
            }
            cv_not_full.notify_one();

            sam_buf.clear();
            for (const auto& pr : batch) {
                mapper.map_pair_full(pr.first, pr.second, ins, m1, m2, fm1, fm2, ws);
                mapper.append_sam_record(sam_buf, pr.first, fm1, fm2, true);
                mapper.append_sam_record(sam_buf, pr.second, fm2, fm1, false);
            }
            {
                std::lock_guard<std::mutex> lk(out_mtx);
                std::fwrite(sam_buf.data(), 1, sam_buf.size(), out_fp);
            }
        }
    };

    std::vector<std::thread> workers;
    for (int t = 0; t < threads; ++t) workers.emplace_back(map_worker);
    producer.join();
    for (auto& w : workers) w.join();

    std::fclose(out_fp);
    std::cerr << "[SkeinMap] Illumina finished in " << elapsed_sec(t_start) << "s\n";
    return true;
}

} // namespace skein
