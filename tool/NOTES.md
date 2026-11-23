# SkeinMap (v0.1.0)

**SkeinMap** is an original, zero-dependency, multi-threaded C++20 CPU read mapper supporting paired-end Illumina short reads (`illumina`) and single-end long reads (`ont` and `hifi`). It uses no GPU and no external libraries (including no `zlib` headers or bioinformatics libraries).

---

## Architecture Overview

All source lives under `mapper/src/`:

- `common.hpp`: 2-bit DNA encoding (`A=0, C=1, G=2, T=3, N=4`), invertible 64-bit mixing functions, CIGAR builder/validators, fast integer/SAM formatters.
- `gzip_reader.hpp`: Pure-C++ RFC 1951/1952 streaming DEFLATE/gzip and plain-file reader supporting stored, fixed-Huffman, and dynamic-Huffman blocks, 10-bit primary + secondary Huffman lookup tables, 32 KiB sliding window, multi-member gzip/BGZF streams, and uncompressed FASTA/FASTQ files.
- `ref_genome.hpp`: Contiguous reference loader padding 256 `N` bases before, between, and after contigs so SIMD alignment windows never cross contig boundaries or read out of bounds.
- `align.hpp`:
  - **Dual-candidate in-lane AVX2 banded `[-8, +7]` semi-global Gotoh** (`align_short_dual_banded8`): packs two independent candidate alignments of the same query into a single 256-bit `__m256i` register (1-cycle in-lane `_mm256_slli_si256` / `_mm256_srli_si256`, unrolled mask-free interior loop), achieving ~0.34 µs/alignment on 150 bp reads.
  - **Single-register AVX2 banded `[-16, +15]` semi-global Gotoh with end-clipping penalty and vectorized traceback** (`align_short_banded16`), with automatic escalation to wide-band Gotoh (`align_short_wide`, `W=48`) whenever an alignment touches the band boundary.
  - **Myers bit-vector semi-global edit-distance search** (`myers_semiglobal`, arbitrary read length up to 512 bp, returning top 2 non-overlapping hits separated by `>= m/4`) for mate rescue.
  - **AVX2 anti-diagonal global banded Gotoh** (`align_lr_gap_avx2`, up to 1,500 bp gaps with `|n - m| <= 12`) and **AVX2 Z-drop tip extension** (`align_lr_extend_avx2`, up to 1,500 bp tips), with adaptive-band scalar fallbacks for larger structural indels or non-AVX2 CPUs.
- `short_read.hpp`: Symmetric center-open-syncmer + 2-strobe Multi-Context Seed (MCS) index, pre-alignment concordant cluster pairing, online insert-size and donor-divergence estimation, mate rescue, Phred-quality-aware rescoring, and Bayesian marginal MAPQ.
- `long_read.hpp`: Parallel 2-hash Count-Min-Sketch heavy-k-mer filter, compact 1-bit weighted minimizer index, two-tier uniform repeat-thinning seed selector, co-linear chaining with concave gap penalty, multi-chain base-level re-scoring, and calibrated MAPQ.
- `main.cpp`: CLI, manifest parser (`tech` dispatch and relative path resolution), and timing driver.

---

## Short-Read Paired-End Pipeline (`tech == "illumina"`)

### 1. Index: Symmetric Center-Open-Syncmer 2-Strobe MCS Index
Before indexing, SkeinMap peeks at the first read length $L$ to select strand-symmetric center-open-syncmer parameters:
- $L \le 115$ (e.g., 100 bp reads): $k = 15, s = 11, t = 2$ (density $\approx 1/5$), randstrobe window $[w_{\min}, w_{\max}] = [16, 40]$.
- $L > 115$ (e.g., 150 bp reads): $k = 17, s = 11, t = 3$ (density $\approx 1/7$), randstrobe window $[w_{\min}, w_{\max}] = [20, 56]$.

Because $s = 11$ is odd (no palindromic $s$-mers) and $t = (k - s)/2$ sits at the exact center of each $k$-mer, canonical-$s$-mer open syncmers are strictly strand-symmetric, allowing single-strand reference indexing. Each syncmer $i$ links to the downstream syncmer $j \in [p_i + w_{\min}, p_i + w_{\max}]$ minimizing a 64-bit link hash. Keys are packed as 64-bit multi-context keys:
$$\text{key} = (\text{mix}(k_1) \ll (64 - 2k)) \;\mid\; (\text{hash}(k_2) \ \&\ \text{mask})$$
where $\text{mix}(k_1)$ is a bijective $2k$-bit mix (zero collisions for strobe 1). Reference extraction runs in parallel over 512 kb chunks into 256 coarse buckets, sorted in parallel across worker threads, and indexed by an adaptive $2^{p}$ prefix directory ($p \in \{20, 22, 23\}$ by genome size). On a 144 Mb / 1,900-contig genome, index construction takes ~0.50 s on 8 threads.

### 2. Seeding, Pre-Alignment Concordant Pairing, and Extension
1. **MCS Lookup**: Querying one 64-bit key via the prefix directory (with 4-step software prefetching) returns *both* the exact 2-strobe interval $[s_{2,\text{lo}}, s_{2,\text{hi}})$ (specificity of 30–34 exact bases across ~50–70 bp) and the exact 1-strobe interval $[s_{1,\text{lo}}, s_{1,\text{hi}})$ (sensitivity of 15–17 exact bases) from the same cache line, along with exact genomic frequencies `occ1` and `occ2`.
2. **Pre-Alignment Concordant Cluster Pairing**: Stage-1 2-strobe anchors are clustered by `(strand, diagonal)` within $\pm 20$ bp for both mates *before* any alignment truncation. An $O(|C_1| + |C_2|)$ two-pointer sweep identifies all concordant cluster pairs within the learned fragment-length range $[d_{\min} - 40, d_{\max} + 40]$ and boosts them to the front of candidate evaluation (up to 48 paired clusters + 8 unpaired clusters per mate). This prevents high-copy transposable elements from evicting the true concordant pair before alignment.
3. **Adaptive Stage-2 (1-Strobe MCS) Expansion**: Triggered only when a mate has no hit, scores below 72% of maximum, lacks a concordant partner, or exhibits multi-copy risk (`n_multi1 >= 4 && cands.size() < 2`, or `n_multi1 > n_uniq1` with fewer discovered copies than `min_occ1`), protecting both high-divergence donors and 2-copy segmental duplications without slowing down unique regions.
4. **Alignment**: Scoring uses Gotoh affine-gap Smith-Waterman (`match=+2, mismatch=-8, ambig=-1, gap_open=-12, gap_ext=-2, clip_pen=-10`). An AVX2 Hamming fast-path evaluates clean ungapped hits (`<= 1` edit, or `<= 2` edits with zero edits in the 10 bp tips) in ~15 ns; remaining interior candidates are evaluated two-at-a-time via `align_short_dual_banded8`, escalating band-edge or low-scoring hits to `align_short_banded16` and `align_short_wide(W=48)`. For winning alignments whose fast-path ungapped score matches the exact DP optimum, CIGAR `<L>M` is emitted directly with zero traceback overhead.

### 3. Online Calibration, Mate Rescue, and Phred-Aware Rescoring
- **Calibration Batch**: The first 8,192 pairs are mapped single-end in parallel to infer the dominant pair orientation (`FR`/`RF`/`FF`), trimmed $[2\%, 98\%]$ insert-size mean $\mu$ and standard deviation $\sigma$, proper-pair bounds $[\max(1, \min(p_{0.5} - 50, \lfloor \mu - 4.5\sigma \rfloor)), \max(p_{99.5} + 50, \lceil \mu + 4.5\sigma \rceil)]$, and empirical donor SNP baseline $d_{\text{donor}} \in [0.005, 0.06]$ from $Q \ge 35$ bases of unambiguous ungapped alignments.
- **Mate Rescue**: Top unpaired candidates (within 24 score points of the mate's best, and capable of competing with the current best pair score) plus suboptimal-partner tandem-repeat hits trigger mate rescue via Myers bit-vector semi-global edit-distance search across the expected fragment window. When a concordant pair already exists, secondary candidate rescues (`i > 0`) first pass through an L1-resident 1024-bit 10-mer Bloom prefilter (~0.5 µs, zero false negatives for $< L/10$ edits).
- **Phred-Quality-Aware Rescoring**: When two or more distinct candidate configurations sit within 26 SW points of the top score, participating candidates are rescored with a precomputed Phred-calibrated mismatch penalty derived from the combined donor-SNP + sequencing-error probability $p_i = \min(0.75, d_{\text{donor}} + 10^{-Q_i/10} - \frac{4}{3} d_{\text{donor}} 10^{-Q_i/10})$, separating true copy-distinguishing SNPs (high $Q$) from 3'-tail sequencing errors (low $Q$).

### 4. Short-Read MAPQ Calculation
All concordant pairs (scored $J_{ij} = S_1(i) + S_2(j) - \min(U_{\text{pen}} - 2, 1.2 z_{ij}^2)$) and top unpaired combinations ($S_1(i) + S_2(j) - U_{\text{pen}}$, $U_{\text{pen}} = 26$) form the posterior candidate set with Boltzmann weights $w_c = \exp(\lambda (J_c - J_{\max}))$ ($\lambda = 0.30$). For each mate independently, weights are marginalized into $W_{\text{same}}$ (configurations placing that mate at the winning locus within $\text{IoU} \ge 0.5$) and $W_{\text{diff}}$ (different loci), plus a Karlin-Altschul low-score background term and an importance-sampling term $(W_{\text{diff}} + 0.004) \cdot (\text{occ} - \text{sampled}) / \text{sampled}$ when both mates hit capped repeats:
$$\text{MAPQ} = \operatorname{clamp}\!\left(\operatorname{round}\!\left(-10 \log_{10} \frac{W_{\text{diff}} + W_{\text{bg}}}{W_{\text{same}} + W_{\text{diff}} + W_{\text{bg}}}\right),\; 0,\; 60\right)$$
This naturally assigns calibrated Phred probabilities across multi-copy ties (e.g., 2-way tie $\to$ MAPQ 3, 3-way tie $\to$ MAPQ 2, 4–5-way $\to$ MAPQ 1, $\ge 6$-way $\to$ MAPQ 0) while keeping `wrong_q30` extremely low.

---

## Long-Read Single-End Pipeline (`tech == "ont"` or `tech == "hifi"`)

### 1. Index: Parallel CMS Weighted Minimizers
- `ont`: $k = 15, w = 10$, chaining band `bw = 1000`, `max_dist_x = 10000`, `max_dist_y = 5000`, alignment `match=2, mismatch=4, gap_open=4, gap_ext=2`.
- `hifi`: $k = 19, w = 15$, chaining band `bw = 500`, `max_dist_x = 5000`, `max_dist_y = 5000`, alignment `match=2, mismatch=4, gap_open=6, gap_ext=2`.

Pass 1 runs a parallel 2-hash Count-Min Sketch over the reference to identify repetitive $k$-mers ($\text{count} \ge 18$) and freezes the result into two compact 1-bit bitsets (4 MB each for 144 Mb genomes, L3-cache resident). Pass 2 extracts canonical weighted minimizers whose priority sets bit 63 for heavy $k$-mers, so unique/low-copy $k$-mers are always preferred within every window while maintaining uniform minimizer coverage inside pure repeats. Minimizers are bucket-sorted in parallel and paired with an adaptive 99.95th-percentile frequency cap `occ_cap` ($\in [200, 600]$).

### 2. Two-Tier Uniform Repeat-Thinning Seeding and Chaining
Instead of prefix-truncating anchors (which can sever 70–95 kb reads in repeat-rich genomes), SkeinMap selects seeds uniformly across the full read length:
- **Tier 1**: Keeps all low-copy minimizers (`occ <= 24`) across the entire read.
- **Tier 2**: In any bin (120 bp for ONT, 180 bp for HiFi) lacking a Tier-1 seed, selects the single lowest-`occ` minimizer up to `occ_cap`, with desert recovery (`occ <= 4000`) for spans $\ge 700$ bp or reads with `< 3` selected seeds (and an automatic full-read retry if initial chaining yields no chains).

Anchors are chained per `(strand, contig)` with co-linear dynamic programming using a concave diagonal-shift penalty ($0.01 k \cdot |\Delta r - \Delta q| + \lfloor \log_2(|\Delta r - \Delta q|) \rfloor / 2$) and `max_iter = 50, max_skip = 20`.

### 3. Multi-Chain Re-Scoring, Anchor-Guided Alignment, and MAPQ
Up to 6 distinct candidate chains within 65% of the top chaining score are evaluated at the base level via anchor-guided gap alignment (`align_lr_gap_avx2` for gaps up to 1,500 bp and `|n - m| <= 12`, scalar adaptive-band fallback otherwise) plus Z-drop end extensions (`align_lr_extend_avx2`, `zdrop = 400`). The highest base-level scoring chain is selected as primary and traced for the final SAM CIGAR (soft-clipping unextended tips). MAPQ combines a Bayesian softmax posterior over all distinct competing chains ($\lambda_{\text{lr}} = 0.22$ for HiFi, $0.12$ for ONT, using exact base-level scores for aligned chains and chain-ratio scaled estimates for weaker chains) with an anchor-count / reference-span confidence floor when `< 10` anchors or `< L/3` span are aligned.

---

## Research References

1. **Sahlin, K. (2022).** *Strobealign: flexible seed size enables ultra-fast and accurate read alignment.* Genome Biology, 23:260. (Inspired the open-syncmer + 2-strobe variable-length seeding framework.)
2. **Sahlin, K. & Medvedev, P. (2025).** *Multi-context seeds enable fast and high-accuracy read mapping* (Strobealign-MCS). (Inspired sorting 2-strobe keys by strobe-1 prefix to obtain multi-resolution 2-strobe/1-strobe queries from a single flat array.)
3. **Edgar, R. (2021).** *Syncmers are more sensitive than minimizers for selecting conserved k-mers in biological sequences.* PeerJ, 9:e10805. (Open syncmer theory and center-offset symmetry.)
4. **Li, H. (2013).** *Aligning sequence reads, clone sequences and assembly contigs with BWA-MEM.* arXiv:1303.3997. (Online insert-size estimation, mate rescue, end-clipping penalty, and suboptimal-multiplicity MAPQ principles.)
5. **Li, H. (2018).** *Minimap2: pairwise alignment for nucleotide sequences.* Bioinformatics, 34(18):3094–3100. (Co-linear chaining concave gap penalty, Z-drop extension, and long-read MAPQ anchor-count scaling.)
6. **Jain, C., Rhie, A., Zhang, H., Chu, C., Walenz, B. P., Koren, S., & Phillippy, A. M. (2020).** *Weighted minimizer sampling improves long read mapping.* Bioinformatics, 36(Suppl 1):i111–i118. (Winnowmap repeat down-weighting concept, implemented here via a fast parallel 1-bit Count-Min Sketch filter.)
7. **Myers, G. (1999).** *A fast bit-vector algorithm for approximate string matching based on dynamic programming.* Journal of the ACM, 46(3):395–415. (Bit-parallel semi-global edit-distance search used for mate rescue.)
8. **Suzuki, H. & Kasahara, M. (2018).** *Introducing difference recurrence relations for faster semi-global alignment of long sequences.* BMC Bioinformatics, 19(Suppl 1):45. (Anti-diagonal SIMD DP layout principles.)

---

## Development Measurements (8 CPU Threads, AMD EPYC 7543, CPU-Only)

All metrics below were measured with the official `score.py` scorer and `/usr/bin/time` on the supplied development set (`../dev/mini`) plus local synthetic stress benchmarks generated under `work/bench_sim/` (outside `mapper/`) to cover all benchmark regimes (high donor divergence, TE-rich 100 bp reads, 144 Mb / 1,900-contig scaling, ONT, HiFi, and exact 55 kb segmental duplications + 80–350 bp structural indels):

| Dataset | Tech / Read Len | F1 | Precision | Recall | Wrong@Q30 | Mapped | Pair OK | Wall (8T) | Peak RAM |
|---|---|---|---|---|---|---|---|---|---|
| `dev/mini` (12 Mb yeast, 300k pairs) | illumina / 100 bp | 0.97857 | 0.99243 | 0.96510 | 0.000005 | 0.99999 | 0.9711 | 1.22 s | 107.6 MB |
| `sim_div3` (12 Mb, 3.5% donor div, 50k pairs) | illumina / 150 bp | 0.98158 | 0.99299 | 0.97043 | 0.000053 | 0.99995 | 0.9747 | 0.52 s | 125.9 MB |
| `sim_maize_te` (24 Mb, 78% TE + segdups, 60k pairs) | illumina / 100 bp | 0.85076 | 0.92153 | 0.79008 | 0.000361 | 1.00000 | 0.7954 | 2.15 s | 203.6 MB |
| `sim_scale144` (144 Mb, 1,900 ctgs, 100k pairs) | illumina / 150 bp | 0.94702 | 0.99976 | 0.89958 | 0.000023 | 0.99996 | 0.8999 | 1.61 s | 873.4 MB |
| `sim_ont` (24 Mb TE+segdup, 4k reads ~50 Mb) | ont / 0.5–90 kb | 1.00000 | 1.00000 | 1.00000 | 0.000000 | 1.00000 | N/A | 1.27 s | 300.0 MB |
| `sim_hifi` (24 Mb TE+segdup, 4k reads ~50 Mb) | hifi / 0.5–90 kb | 1.00000 | 1.00000 | 1.00000 | 0.000000 | 1.00000 | N/A | 0.84 s | 233.4 MB |
| `sim_ont_hard` (55 kb exact dups + 80–350 bp SVs, 5% err) | ont / 0.5–95 kb | 0.98957 | 0.99932 | 0.98000 | 0.000000 | 1.00000 | N/A | 1.37 s | 296.9 MB |
| `sim_hifi_hard` (55 kb exact dups + 80–350 bp SVs, 0.9% err) | hifi / 0.5–95 kb | 0.98939 | 1.00000 | 0.97900 | 0.000000 | 1.00000 | N/A | 0.74 s | 225.2 MB |
| `sim_scale144_ont` (144 Mb, 1,900 ctgs, 3k reads ~38 Mb) | ont / 0.5–90 kb | 0.99983 | 1.00000 | 0.99967 | 0.000000 | 1.00000 | N/A | 3.24 s | 978.2 MB |

### Measured Tradeoffs & Key Iterative Gains
1. **Pre-alignment concordant cluster pairing + Phred quality rescoring**: On `sim_maize_te`, quality-aware rescoring alone improved F1 from `0.84334` to `0.84990` (+0.00656) and `frac_pair_ok` from `0.7894` to `0.7948`, while importance-sampling repeat-cap background mass eliminated a non-monotonic MAPQ inversion at MAPQ 2–3. Keeping `max_paired_eval = 48` and `rep_risk` (`n_multi1 >= 4 && cands.size() < 2`) added ~0.1–0.2 s on `dev/mini` but reduced `wrong_q30` on `dev/mini` from `0.000012` to `0.000005` (~3 reads out of ~561k).
2. **Dual-candidate in-lane AVX2 `[-8, +7]` Gotoh + 10-mer Bloom rescue prefilter**: Cut 150 bp candidate alignment latency from `1.70 µs` to `0.34 µs` (4.4x) and reduced `sim_maize_te` wall time from `2.70 s` to `2.15 s` with no accuracy loss.
3. **Two-tier uniform long-read seed thinning + AVX2 gap/extension kernels**: Fixed 75–90 kb read prefix truncation (lifting `sim_ont` / `sim_hifi` F1 from `0.9995`/`0.9993` to `1.0000`), reduced average repeat anchors per read on `sim_ont` from `83,184` to `1,864`, and sped up `sim_ont` from `12.46 s` to `1.27 s` (9.8x) and `sim_hifi` from `11.14 s` to `0.84 s` (13.3x).
4. **Known Limits**:
   - Reference linear coordinates in the long-read index use 31 bits (`(pos << 1) | strand`), supporting concatenated reference genomes up to 2.1 Gb (sufficient for all genomes in this benchmark, up to 152 Mb).
   - Very large structural variants (> 4 kb gaps inside a single long-read chain) use a simplified linear gap bridge to bound per-thread memory.
   - Single-threaded gzip decompression on the producer thread (2 threads for paired-end R1/R2, 1 thread for single-end long reads) runs at ~210 MB/s per stream and can become a noticeable fraction of runtime on very fast HiFi datasets.

---

## Exact Commands Run

```bash
# Build SkeinMap
./mapper/build.sh

# Run and score on dev/mini (8 threads)
/usr/bin/time -v ./mapper/run.sh ../dev/mini/ref.fa ../dev/mini/manifest.tsv dev_out.sam 8
python3 -c "import sys; sys.path.insert(0, '..'); import score; print(score.score_run('../dev/mini', 'dev_out.sam', '../dev/mini', 0))"

# Generate synthetic multi-regime benchmarks (stored outside mapper/)
python3 bench_sim/gen_sims.py
python3 bench_sim/gen_hard_lr.py

# Evaluate all 9 benchmarks with official score.py and peak RSS tracking
python3 bench_sim/eval_all.py

# Adversarial edge-case & portability torture tests (uncompressed FASTQ, multi-member gzip 0+1+9,
# contig edges, N stretches, lowercase, 98 kb reads, t=1/4/8, non-AVX2 scalar compile, isolated fresh copy)
python3 bench_sim/torture_test.py
```
