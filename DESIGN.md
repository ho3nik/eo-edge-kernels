# Design (v3): forty-seven streams

*Why a satellite season-median kernel misses the memory roofline on edge ARM SoCs, and which fix recovers it.*

## 1. Thesis

**The workload.** One growing season of Sentinel-2 imagery is a deep temporal stack: 47 scenes here. The per-pixel temporal median at the heart of a watershed-monitoring pipeline reads every scene for every output pixel. Scenes arrive one image at a time, so the natural storage is date-major: one plane per scene.
- At the study size, each plane is 2 MiB for int16 data or 4 MiB for float32. Those are power-of-two pitches.
- The median kernel reads 47 concurrent streams. The fused kernel, which reads the B04, B08 and scene-classification (SCL) planes for each scene, reads 141.

**Platform-clusters.** The memory system belongs to the SoC, so every prediction is made per platform-cluster:

| Platform-cluster | Cores | Caches | DRAM |
|---|---|---|---|
| Pi5-A76 | Raspberry Pi 5, 4× A76 | 64 KB L1D, 512 KB L2 per core, 2 MB L3 | 32-bit LPDDR4X |
| RK-A76 | Orange Pi 5 Pro (RK3588S), 4× A76 | 64 KB L1D, 512 KB L2 per core | 64-bit LPDDR5, shared with RK-A55 |
| RK-A55 | the same RK3588S, 4× A55 | 32 KB L1D, 128 KB L2 per core | the same 3 MB L3 and DRAM |
| Nano-A57 | Jetson Nano 4 GB, 4× A57 | 32 KB L1D, 2 MB L2 shared | 64-bit LPDDR4 |

Two contrasts carry the attribution:
- same core, different memory: Pi5-A76 vs RK-A76;
- same memory, different core: RK-A76 vs RK-A55.

**Three predictions.**

1. **A76 clusters.** The date-major median kernel runs below the STREAM-read ceiling, and a date-blocked layout recovers it: blocked reaches ≥ 0.85× the STREAM-read ceiling in pixel units, with all threads.
   - Three mechanisms could cause the gap, and each has its own fix:
     - cache-set aliasing, fixed by padding the planes;
     - hardware-prefetcher stream capacity, fixed by software prefetch;
     - DRAM row and bank conflicts, fixed only by blocking.
   - We predict that aliasing is the largest of the three on the Pi 5 at one vector per stream visit with its default 16 KB pages.
2. **A55 and A57.** Once aliasing is removed (padded planes), the kernel is bound in-core.
   - Blocked vs padded is ≤ 1.1×.
   - Narrowing to int16, with bytes held fixed, gives ≥ 1.5×.
3. **End to end.** On the Pi 5, decompressing the stack takes longer than the optimized median: inflate plus predictor undo take ≥ 3× the time of the fused blocked int16 median.

Each prediction has a numeric cutoff and an inconclusive band (§2).

**Why aliasing is expected.** Each plane sits at the same offset modulo every power-of-two cache way size, so the 47 lines that one vector visit touches compete for one set.
- How many of them can coexist is associativity × 2^(set-index bits above the page offset). It depends on page size wherever the cache is physically indexed:

| Cache | 4 KB pages | 16 KB pages |
|---|---|---|
| A76 L1D (64 KB, 4-way) | ≈ 16 | 4 |
| A76 L2 (512 KB, 8-way) | 128 | 32 |
| A55 L1D (32 KB, 4-way) | 8 | — |
| A55 L2 (128 KB, 4-way) | 32 | — |
| A57 L1D (32 KB, 2-way) | 8 | — |

- With 16-byte visits, a 64-byte line is touched 4 times. Between two touches it must survive 46 other loads (140 in the fused kernel).
- With fewer than 47 coexisting lines, each line can be refetched up to 4 times from the next level.
- A dev-host demonstration (x86, one thread, 47 streams × 8 MiB) shows how large this can be. With 16-byte visits, padding the pitch by 37 lines raised read bandwidth from 1.9–2.5 to 11.1–12.1 GB/s.

**Source pipeline.** The author's Earth Engine codebase computes:
- cloud-masked NDVI per scene, NDVI = normalizedDifference(B8, B4);
- the growing-season median of per-scene NDVI;
- Getis-Ord Gi\* hotspots on season layers (square binary window, r = 3 at 30 m).

The kernels follow its definitions. Known differences:
- the mask: SCL here, Cloud Score+ in Earth Engine;
- Gi\* statistics are taken over the raster, not a watershed polygon;
- Earth Engine's even-count median rule is undocumented. It decides 50.2% of pixels here, and the parity script settles it (§6).

**Motivation, stated conditionally.** Earth Engine's terms forbid use that breaches export-control laws, and they define those laws to include US Treasury (OFAC) sanctions [Earth Engine Terms §2.2(c), §14.15]. Iran is under comprehensive US sanctions (31 CFR Part 560).
- Whether a given team there may use Earth Engine is a legal question this study does not answer. If a team cannot, the analysis has to run on local hardware.
- The data still has to be downloaded: about 10–13 GB of compressed imagery per tile-season.
- The study measures what limits commodity boards on the computing part.

**On-board relevance is limited.** SCL comes from ground processing, and a season median is not an on-board workload. Only K1-style per-scene screening with an on-board mask is relevant on board, as Φ-sat-1 did on a Myriad 2 vision processor. The report says this in one paragraph.

## 2. Research questions and decision rules

**Rules for every question.**
- **Order of decisions.** RQ5 (boundedness) is decided first for every tier-1 configuration (§8). "Memory-bound" and "in-core-bound" elsewhere mean RQ5's classification of that configuration.
- **Thread count.** Every cutoff is evaluated at both 1 thread and all threads of the cluster. A verdict names the thread count.
- **Wording.** "Supported" means the cutoff is met with its bootstrap 95% CI. "Refuted" means the refutation cutoff is met with its CI. Anything else is "inconclusive".
- **Penalty threshold.** One threshold is used throughout: a stream penalty exists when BW(k)/BW(1) ≤ 0.75.

| # | Question | Decision rule |
|---|---|---|
| RQ1 | **k-stream bandwidth.** How does read bandwidth fall with stream count k (1…141), granularity g (16, 64, 1024 B), pitch (power of two as in the kernel, including per-thread row offsets, vs padded by 37 lines) and page size? | Penalty at k = 47 and k = 141, g = 16 B, both pitches. **Supported** for a cluster if the padded penalty exists (padded BW ≤ 0.75 × BW(1)), i.e. many streams cost bandwidth beyond aliasing. **Refuted** if padded ≥ 0.9 × BW(1). |
| RQ2a | **Aliasing.** | Padded date-major ≥ 1.25× faster than power-of-two date-major, and L1D refills per pixel-date ≥ 1.5× the padded run's: **supported**. < 1.1×: **refuted**. Page-size test on the Pi 5: the speedup under 16 KB pages exceeds that under 4 KB pages by ≥ 10%. |
| RQ2b | **Prefetcher capacity.** | Software prefetch on padded date-major ≥ 1.15× faster: **supported**. < 1.05×: **refuted**. The k-stream knee (first k with padded BW ≤ 0.9 × BW(1)) is reported per cluster. |
| RQ2c | **DRAM-side conflicts.** | Blocked ≥ 1.15× faster than padded + prefetch, with LLC refill bytes within 15% of compulsory for both: **supported**. < 1.05×: **refuted**. The gap must be larger at all threads than at 1 thread, and differ between Pi5-A76 and RK-A76. |
| RQ3 | **Branches → algorithm → SIMD ladder** (scalar branchy quickselect → scalar branchless quickselect → scalar network → SIMD network; same blocked float32 stack; 1 thread). | (a) Branchless ≥ 1.3× faster than branchy on real order (**refuted** < 1.1×). (b) Branchy is ≥ 10% faster on real order than on valid-shuffled order (**refuted** < 3%), with instructions and comparisons per pixel reported so work changes are visible. (c) The misprediction stall share on real order is ≥ 30% (**refuted** < 15%), shuffled as the bound. The share is p × mispredicts / cycles, with p fitted from cycles ≈ a·instructions + p·mispredicts over the three inputs. A76 clusters decide; A55 and A57 are reported. |
| RQ4a | **Fusion.** Fused int16 vs unfused (K1 writes an int16 stack, then the int16 network), both blocked. | On memory-bound configurations: fused ≥ 1.25× faster (**refuted** < 1.1×). Where a DRAM-side byte source exists, ≥ 1.6× fewer DRAM bytes; elsewhere the bytes clause is "not tested". Compulsory traffic: 4.25 vs 8.25 B per pixel-date, 1.94× (2.41× counting write-allocate). |
| RQ4b | **Narrowing, bytes fixed.** The int16 network vs a float32 network that reads the same int16 stack and converts in registers. | In-core-bound configurations: int16 ≥ 1.5× (**refuted** < 1.2×). Memory-bound: ≤ 1.15×. |
| RQ5 | **Boundedness by DVFS.** | Frequency sensitivity s = ln(t_lo / t_hi) / ln(f_hi / f_lo), normalized as σ = (s − s_m) / (s_c − s_m), where s_m and s_c come from the matching memory ceiling (k-stream point with the same k, g, pitch and threads) and the in-core ceiling at the same two frequencies. σ ≤ 0.25: memory-bound. σ ≥ 0.75: in-core-bound, except "cache-bound" when L1D refills per pixel-date are ≥ 1.5× compulsory lines (L2-served misses also scale with clock). Between: mixed. f_lo is the lowest available frequency ≥ f_hi / 2.5; if f_hi / f_lo < 1.4 the test is marked weak. |
| RQ6 | **Decode share, end to end** (Pi 5, all threads, warm page cache). | libdeflate inflate + predictor undo ≥ 3× the fused blocked int16 median: **supported**. ≤ 1.5×: **refuted**. zlib is reported alongside. Cold-cache read time is reported, with the storage device named. |
| K1 | **Is the vector divide the K1 bound?** | On A55 and A57: reciprocal + Newton ≥ 1.3× faster than IEEE divide (**refuted** < 1.1×). On A76 (memory-bound): ≤ 1.15×. |

**Signatures.** A cluster's result pattern names its mechanism:

| Mechanism | Padding helps | Prefetch helps | Only blocking helps | Refills well above compulsory | Depends on page size | Knee at fixed k |
|---|---|---|---|---|---|---|
| Aliasing | yes | | | yes | yes | |
| Prefetcher capacity | no | yes | | | | yes |
| DRAM conflicts | no | no | yes | no (near compulsory) | | grows with total streams across threads |

## 3. Data and kernels

**Data semantics.**
- The Earth Search `sentinel-2-l2a` DNs already have the −1000 baseline offset removed. The item flag `earthsearch:boa_offset_applied` cannot be trusted:
  - 9 of the 47 scenes carry it false;
  - 6 of those have enough vegetation pixels to show the offset is removed;
  - the other 3 are nearly all cloud and take the majority decision.
- So the offset is decided per scene from the pixels, in both directions. The test is the share of vegetation pixels (SCL = 4) with red DN < 1000:
  - ≥ 2% means the offset is removed (observed: 6.8–96%, median 82%, over the 34 scenes with ≥ 1000 vegetation pixels);
  - ≤ 0.5% means it is present;
  - anything between fails the fetch.
- NDVI = (B08 − B04)/(B08 + B04) on the delivered DNs. The scale cancels.
- A pixel is valid if SCL ∈ {4, 5, 6, 7} and B04 > 0 and B08 > 0.
- This matches COPERNICUS/S2_SR_HARMONIZED plus `normalizedDifference`.

**Study block.**
- One COG-aligned 1024² tile (rows 8192–9215, cols 5120–6143 of tile 40SGF). It is the quadrant of the selected 2048 window with the largest composite-NDVI variance.
- It is one 1024² tile of each 10 m band COG and one 512² tile of the 20 m SCL COG. The end to end therefore decodes exactly what it uses.
- Statistics:
  - valid count per pixel p0/p10/p50/p90/p100 = 19/21/23/26/30 of 47;
  - invalid share 49.8%;
  - even-count share 50.2%;
  - adjacent-pixel mask disagreement 0.32%.
- The same block is used on every board. The 2048 window is a size check only.

**K1: per-scene mask + NDVI.**
- Input: the full tile (10980²), the clearest April 2025 scene.
- Variants:
  - plain C, auto-vectorized, with the vectorization report kept;
  - SIMD with IEEE divide;
  - SIMD with reciprocal + Newton steps (two on NEON, one on AVX-512; tolerance 2×10⁻⁶);
  - int16 output, which can write straight into the blocked layout.

**K2: temporal median.** Output = `numpy.nanmedian` over valid scenes.

*Layouts* (median kernel on an NDVI stack):
- **pow2:** date-major, plane pitch = P elements (a power of two).
- **pad:** date-major, pitch P + 37 lines.
- **pad+pf:** pad with software prefetch (PRFM, distance tuned once per core type).
- **blk:** date-blocked, [P/64][T][64], one contiguous stream.
- Optional, tier 2: **copyin**, which strip-mines each 256-pixel strip of all dates into an L1 buffer, the g = 1 KB case.

*Fused raw layouts:*
- **pow2 and pad:** one output row at a time. Each scene's SCL row is read for both 10 m rows it serves: 141 streams, +0.25 B/px if the second read misses.
- **blk:** 2 × 32-pixel blocks, each date's B04 (64 × u16), B08 (64 × u16) and SCL (16 × u8) interleaved in one array. That is one stream at exactly the compulsory 4.25 B per pixel-date.

*Variants:*
- scalar branchy quickselect (Wirth);
- scalar branchless quickselect: branch-free NaN compaction, Lomuto partition with conditional moves, median-of-3 pivot. Only O(log n) data-dependent branches remain, for choosing a side;
- scalar network;
- SIMD network, float32 and int16;
- float32 network on the int16 stack (RQ4b);
- fused float32 and int16;
- unfused int16 (K1 int16 into the stack, then the int16 network).

The networks come from Batcher's odd-even merge sort for n = 64:
- 543 comparators;
- 378 after removing comparators that touch padding wires (padding sits on the top wires);
- 341 after keeping only those feeding ranks 0…23.

Scalar variants are built with `-fno-tree-vectorize -fno-tree-slp-vectorize`. The disassembly is checked for three things:
- no data-dependent branch in the branchless partition loop or compaction;
- no if-conversion of the branchy variant;
- no vectorization of the scalar network.

*int16 rules.*
- q = round-half-even(float32(NDVI) × 10⁴); invalid → INT16_MAX.
- Even-count output = float32((a + b) × 0.5) / 10⁴.
- Builds use `-ffp-contract=off`, so no FMA re-rounds the product. The NumPy reference uses the same float32 operations, so integer paths match exactly.

*Inputs for RQ3:*
- real order;
- valid-shuffled: valid values permuted among valid positions per pixel, mask fixed;
- sorted: valid values ascending, mask fixed. This bounds the work; it is not a control.

*Mask sweep* (spatially coherent synthetic masks: thresholded smooth random fields, adjacent disagreement matched to the real 0.32%):
- valid fractions {0.1, 0.25, 0.5, 0.75, 0.95};
- variants: both quickselects, float32 and int16 SIMD networks;
- 1 thread, on the A76 clusters.

**K3: Gi\*.** Variants: naive O(r²), separable running sums, separable fused (ring buffer).
- Input: the April single-scene K1 NDVI, not a season composite. Cost depends on size and NaN share, not on which layer it is.
- Pipeline setting: 3 × 3 mean of valid pixels to 30 m (3660², 53.6 MB), r = 3.
- 10 m setting: r = 9 on a 3660² crop.
- Tolerance: |Δz| ≤ 10⁻³ and ≥ 99.99% agreement on |z| > 1.96, with float64 statistics.
- K3 is tier 2. Its in-core ceiling is measured on a 256-wide strip, because the ring buffer at width 3660 (102 KB at r = 3) is not L1-resident.

**E2E.** The study block's compressed tiles (47 dates × B04, B08, SCL; deflate, TIFF Predictor = 2, read from the COG tags), stored locally. Stages:
1. read;
2. inflate (libdeflate, statically linked; zlib alongside);
3. predictor undo;
4. scatter into the blocked layout;
5. fused blocked int16 median;
6. 30 m aggregate + K3.

Time per stage, threads across dates. Warm runs decide RQ6; cold runs (`drop_caches`) report the read stage. Decoded tiles must equal the rasterio-decoded stack bit for bit.

## 4. Platforms and toolchain

- **Boards:** the four platform-clusters in §1.
- **Dev host:** an x86-64 VM (Emerald Rapids, 2 vCPU, AVX-512) for development, correctness and dry runs. Its 260 MB L3 holds the 1024 block, so its numbers are labelled development-only.
- **Mac:** a MacBook Pro (Apple M-series, chip recorded), ceilings only, kept out of cross-platform plots.
- **Toolchain:** static aarch64 binaries cross-compiled with one compiler (GCC 13), `-mcpu=cortex-a76 / cortex-a55 / cortex-a57`, `-ffp-contract=off`.
  - NEON paths are verified under qemu-aarch64 before any board run.
  - Boards need only the binary, the data directory and a POSIX shell. Data is prepared once and copied with rsync.
- **Pi 5 page size:** the default `kernel_2712.img` uses 16 KB pages; `kernel=kernel8.img` in config.txt boots 4 KB pages.
- **THP:** set to `never` for all runs (recorded); tier 2 repeats the layouts with `always`.
- **GPU:** out of scope. The Nano's GPU shares its LPDDR4 with the CPU.

## 5. Method

**Pixel roofline.** For each variant and configuration:
- **In-core ceiling C:** pixels/s on a pool of distinct blocks sized to half of L2. Spills and selection overhead are included.
  - A pool, not one replayed block, so the branch predictor cannot memorize inputs.
  - A quickselect ceiling is accepted only if its mispredicts per pixel are within 10% of the DRAM-resident run.
- **Memory ceiling M:** bandwidth / compulsory bytes per pixel. The bandwidth is the k-stream point matching the variant's (k, g, pitch, threads); the STREAM-read line is drawn too.
- **Both bounds reported:** full overlap min(C, M) and no overlap 1/(1/C + 1/M). The in-order A55 overlaps poorly.
- **Classification:** by RQ5, never by the plot.
- **Byte convention:** no write-allocate, for roofs and kernels alike.

**Ceilings, per platform-cluster, 1 thread and all:**
- STREAM read/copy/triad;
- k-stream read;
- fp32 and int16 min/max throughput, scalar compare/select, fp32 divide and add.

The k-stream loop keeps instructions per byte constant across k: one flat visit loop with a stream index, unrolled. It is valid only if BW(k = 1, g = 16 B) is within 10% of STREAM read.

**Byte and refill evidence.**
- **Required on every board, from the core PMU:**
  - L1D refills, which carry the aliasing signature;
  - L2D refills and write-backs;
  - LLC traffic = (refills + write-backs) × 64 B, using L3D_CACHE_REFILL/WB on A76 and A55 where implemented, and L2D on the A57;
  - DTLB refills and walks.
- **RK3588S:** the `rockchip_ddr` DRAM PMU (mainline driver, 2023) validates the LLC proxy on STREAM and on one kernel.
  - Day 1 checks whether the board's kernel has it. If not, the RK3588S counter runs use a mainline image.
  - It counts every bus master, so runs are headless and idle bytes/s are subtracted.
  - On mainline, the DDR clock is checked with `rockchip_ddr/cycles`. On the vendor kernel, the `dmc` devfreq is pinned.
- **Elsewhere:** DRAM-side bytes clauses are "not tested", and no DRAM-side mechanism is claimed there.
- **Optional:** tegrastats EMC% on the Nano.

**Control.**
- **Pinning and clocks:**
  - threads pinned with `pthread_setaffinity_np`;
  - cpufreq fixed: performance governor, or a fixed pair for RQ5;
  - on the RK3588S, all three cpufreq policies set;
  - Jetson `nvpmodel -m 0` + `jetson_clocks`.
- **Throttling:** checked from cpufreq `time_in_state` deltas per run. A run with < 99% of its time at the target frequency is discarded and counted.
- **Recorded per run:** page size, THP, kernel version.
- **Runs per configuration:**
  - timing: 2 warm-ups, then 10 runs of ≥ 1 s each;
  - k-stream: 5 runs of ≥ 0.5 s per point;
  - energy: 5 runs of ≥ 20 s.
  - Tier-1 configurations repeat over 3 boots. Bootstrap 95% CIs on every ratio.

**Counters (arm64).**
- Raw retired branch events (BR_RETIRED, BR_MIS_PRED_RETIRED) where the core implements them; otherwise the speculative events, named as such.
- Cycles, instructions, the refill events above.
- Events are resolved by name against the PMU that owns the pinned CPU.

**Energy.**
- One logging USB-C meter on all boards. Pi 5 PMIC and Nano INA3221 readings are calibrated against it.
- Idle power is measured under the same governor; energy per scene = (P_run − P_idle) × t.

**Correctness.** Every variant is checked against the NumPy reference:
- integer paths: exact;
- float paths: ≤ 2 ulp;
- reciprocal paths: ≤ 2×10⁻⁶;
- K3: as above.

## 6. Earth Engine parity

One script, run by the author with his Earth Engine login before the report. Same 47 scenes, the study block, the SCL mask:
- per-pixel agreement of the Earth Engine NDVI median vs K2;
- the pipeline's Gi\* vs K3;
- a 4-image constant collection that settles the even-count rule;
- whether Earth Engine has both 2024-12-13 tandem acquisitions (S2A and S2C, 28 s apart).

The dev host has no Earth Engine credentials.

## 7. Threats to validity

- **One tile, one season.** The coherent-mask sweep tests sensitivity to cloud fraction at realistic mask correlation.
- **Mask choice.** SCL vs Cloud Score+ changes which pixels are valid. It does not change kernel cost at a given valid count and mask correlation.
- **Compiler.** Cross-compiled binaries isolate hardware from compiler. A native build is reported separately, tier 2.
- **DRAM evidence.** The DRAM-side mechanism is only claimed where a DRAM counter exists.
- **Energy.** Instruments disagree. The single meter is the reference, and calibration offsets are reported.

## 8. Scope, tiers and schedule (two weeks)

**Tier 1 (decides verdicts), per platform-cluster:**
- k-stream: k ∈ {1, 47, 141} × g ∈ {16, 64} B × {pow2, padded} × {1, all} threads;
- int16 network and fused int16 on {pow2, pad, pad+pf, blk} × {1, all};
- RQ4a/b pairs;
- the RQ3 ladder on the A76 clusters;
- RQ5 at f_lo for all of the above;
- the Pi 5 page-size pair;
- E2E on the Pi 5.

At 10 × ~1 s per configuration this is about 1–2 h per cluster.

**Tier 2:** full k sweep (1–141) and g = 1 KB; float32 layouts; copyin; THP always; K1 and K3 studies; mask sweep; A55/A57 ladder; energy per scene vs frequency; native-compiler build.

**Deliverables:**
- a repository: C kernels with NEON and AVX paths, generators, a POSIX-sh run script, NumPy references, tests, analysis;
- results per board;
- a short report that marks each prediction supported, inconclusive or refuted, with CIs and the mechanism table filled in per cluster.

## 9. Related work

- **Orbital edge computing:** Denby & Lucia (IEEE CAL 2019; ASPLOS 2020); Kodan (ASPLOS 2023).
- **On-board benchmarks:** ESA OBPMark (Steenari et al., OBDP 2021), GPU4S Bench, Φ-sat-1 (Giuffrida et al., IEEE TGRS 2022).
- **Sorting networks:** Batcher (AFIPS 1968); SIMD sorting (Chhugani et al., VLDB 2008); separable sorting-network median filters (Adams, TOG 2021).
- **Branch-free partitioning:** BlockQuicksort (Edelkamp & Weiß, ESA 2016); vqsort (Blacher et al., 2022).
- **Roofline:** Williams et al. (CACM 2009); cache-aware roofline (Ilic et al., IEEE CAL 2014).
- **Fusion and scheduling:** Halide (Ragan-Kelley et al., PLDI 2013).
- **Domain:** Gi\* (Getis & Ord 1992; Ord & Getis 1995); Earth Engine (Gorelick et al. 2017); Sen2Cor (Main-Knorn et al. 2017); Cloud Score+ (Pasquarella et al. 2023).

## Changes from v2 (for the reviewer)

**Major items**

1. **Mechanisms separated (MAJOR 1):**
   - pitch is a k-stream factor (power of two matching the kernel vs padded);
   - kernel layouts pow2 / pad / pad+pf / blk, with optional copyin;
   - Pi 5 4 KB vs 16 KB pages; THP fixed and recorded;
   - 1 and all threads for every cutoff;
   - one prediction and signature per mechanism (RQ2a–c, signature table);
   - thesis part 1 now predicts the decomposition.
2. **Bytes evidence (MAJOR 2):**
   - core-PMU refill/LLC proxy required everywhere;
   - `rockchip_ddr` on a mainline kernel if the vendor kernel lacks it, headless and idle-subtracted, validating the proxy;
   - DRAM clauses "not tested" elsewhere.
3. **Unit of analysis (MAJOR 3):**
   - platform-cluster, with the two contrasts;
   - RQ4b holds bytes fixed (float32 network on the int16 stack);
   - added cutoffs: blocked ≥ 0.85× STREAM, A55/A57 layout ≤ 1.1×, K1 divide;
   - RQ5 decided first, normalized by the ceilings' own frequency sensitivity, with a weak flag for narrow frequency ranges and a cache-bound class from refills;
   - RQ6 names libdeflate as deciding, the Pi 5, and the storage device.
4. **RQ3 (MAJOR 4):**
   - renamed a ladder;
   - valid-only shuffle with the mask fixed;
   - instructions and comparisons reported per input;
   - p fitted, not assumed;
   - sorted input as a work bound;
   - (c) names its input;
   - scalar builds without vectorization, with disassembly checks.
5. **Roofline (MAJOR 5):**
   - L2-sized pool of distinct blocks, accepted only if mispredicts match the DRAM-resident run within 10%;
   - no-overlap bound reported;
   - classification by RQ5;
   - matched k-stream point;
   - K3 in-core on a strip.
6. **Feasibility (MAJOR 6):**
   - 1 s timing runs; 20 s only for energy; reboots only for tier 1;
   - tier 1 / tier 2 split, about 1–2 h per cluster for tier 1.

**Minor items**

1. Two-sided, pixel-based offset rule. The flag is false on 9 scenes; on at least 6 of them it is wrong.
2. SCL handling and the single interleaved blocked array stated.
3. K3 input stated.
4. E2E: storage named, cold and warm, Predictor tag, static libdeflate.
5. Mask-sweep fractions and variants listed.
6. Earth Engine terms cited instead of the Workspace page.
7. One penalty threshold (0.75).
8. k-stream constant instructions per byte, with a validity check against STREAM.
9. Parity script run by the author before the report.
10. Threats wording.
11. RQ3 reported on A55/A57.

Also changed:
- the study block is a COG-aligned tile, not the window centre, so the end to end decodes nothing it does not use;
- `-ffp-contract=off` for exact integer paths.
