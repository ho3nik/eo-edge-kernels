# Design (v6): forty-seven streams

*Why a satellite season-median kernel misses the memory roofline on edge ARM SoCs, and which fix recovers it.*

## In short

This document fixed the study's questions, methods and pass/fail rules before the experiments ran. Most rules were committed and git-tagged before the runs they decide, and each section says when it was written. The tags are listed in [REPORT.md](REPORT.md).

- The question: why the season median, which reads 47 photos for every pixel, reads memory more slowly than small ARM boards allow, and which data layout fixes it.
- The method: a benchmark that reads many photos the way the median does and changes one thing at a time. The things changed are the gap after each photo, the page size, the order in which pages are first written, and the physical page behind each page of the program. The real kernels then run with each layout.
- The rules: every hypothesis has a numeric pass mark written down in advance. For example, the power-of-two slowdown counts as present only if the gap makes reading at least 1.25× faster.
- The results: [REPORT.md](REPORT.md) explains them in plain words, and [docs/full-results.md](docs/full-results.md) has every number.

The rest of this document is written for specialists.

## 1. Thesis

#### The workload

One growing season of Sentinel-2 imagery is a deep temporal stack: 47 scenes here. The per-pixel temporal median at the heart of a watershed-monitoring pipeline reads every scene for every output pixel.
- Scenes arrive one image at a time, so the natural storage is date-major: one plane per scene.
- At the study size each plane is 2 MiB (int16) or 4 MiB (float32), a power-of-two pitch.
- The median kernel reads 47 concurrent streams. The fused kernel, which reads the B04, B08 and scene-classification (SCL) planes of each scene, reads 141.

#### Platform-clusters

The memory system belongs to the SoC, so every prediction is made per platform-cluster:

| Platform-cluster | Board | Cores | Caches | DRAM |
|---|---|---|---|---|
| Pi5-A76 | Raspberry Pi 5 | 4× A76 | 64 KB L1D, 512 KB L2 per core; 2 MB L3 | 32-bit LPDDR4X |
| RK-A76 | Orange Pi 5 Pro (RK3588S) | 4× A76 | 64 KB L1D, 512 KB L2 per core; 3 MB L3 shared with RK-A55 | 64-bit LPDDR5 |
| RK-A55 | the same RK3588S | 4× A55 | 32 KB L1D, 128 KB L2 per core; the same L3 | the same DRAM |
| Nano-A57 | Jetson Nano 4 GB | 4× A57 | 32 KB L1D; 2 MB L2 | 64-bit LPDDR4 |

Two contrasts carry the attribution:
- same core, different memory: Pi5-A76 vs RK-A76;
- same memory, different core: RK-A76 vs RK-A55.

#### The study has two levels

- What limits many-stream reads: Each mechanism is decided on a k-stream microbenchmark, where compute cannot hide it (RQ1).
- What each mechanism costs the real kernel: The layout ladder pow2 → pad → pad+pf → blk splits the date-major kernel's time into steps (RQ2), and DVFS classifies every configuration as memory-, cache- or in-core-bound (RQ5).

#### Three predictions

1. Pi5-A76 and RK-A76: the power-of-two penalty. With 47–141 power-of-two-pitched streams and 16-byte visits, the power-of-two penalty P = BW(pad) / BW(pow2) is the largest mechanism on the Pi 5 with its default 16 KB pages, and it is a cache-set effect.
   - "Largest" means its ratio's CI lies above the CIs of the prefetch ratio and the residual ratio. TLB pressure has no bandwidth ratio in RQ1, so it is ranked only through the kernel ladder.
   - "A cache-set effect" is decided by §2d Rule 1, which splits P into a physical factor and a random-frame factor and attributes the latter to TLB sets or page-offset cache sets (L1D, and at 16 KB pages the L2), each with its own verdict. v6 found on the dev host that P is mostly physical; the boards decide it for the A76.
   - On RK-A76 (4 KB pages), the L2 holds 128 same-offset lines. So L2 aliasing should appear only at k = 141, and the aliasing ratio at k = 47 should be smaller than on the Pi 5.
   - The other mechanisms each get their own test: prefetch coverage/MLP, TLB pressure, and a residual at compulsory traffic consistent with DRAM-side conflicts.
   - In the kernel, the ladder recovers the date-major penalty. Where the blocked kernel is memory-bound, it reaches ≥ 0.85× the STREAM-read ceiling in pixel units.
2. RK-A55 and Nano-A57: in-core. The int16 network on the padded layout is in-core-bound.
   - Blocked vs padded is ≤ 1.1×.
   - Narrowing to int16, with bytes held fixed, gives ≥ 1.5×.
3. Pi 5 end to end: decode dominates. Inflate plus predictor undo take ≥ 3× the time of the fused blocked int16 median.

#### Why aliasing is expected

At the same pixel offset, every plane maps to the same cache sets.
- How many of those lines can coexist is associativity × 2^(physically indexed set bits above the page offset):

| Cache | Lines that can coexist |
|---|---|
| A76 L2 (512 KB, 8-way) | 128 with 4 KB pages, 32 with 16 KB pages |
| A55 L2 (128 KB, 4-way) | 32 |
| A55 L1D (32 KB, 4-way) | 8, or 4 if bit 12 comes from the virtual address |
| A57 L1D (32 KB, 2-way) | 8 |
| A76 L1D | 4 if it takes index bits 12–13 from the virtual address, at both page sizes; otherwise 16 with 4 KB pages |

- Pre-registered knees: Refills per data line should jump once k exceeds a level's capacity in this table. Bandwidth should drop only where the level serving the refetches cannot keep up.
  - Dev host (x86, Emerald Rapids): L1D is 48 KB, 12-way, with all index bits inside the 4 KB page offset, so 12 same-offset lines coexist at any page size. L2 is 2 MB, 16-way: about 512 lines with 4 KB pages, but 16 with 2 MB transparent huge pages, because then the planes are physically aligned.
  - Predicted for the dev host:
    - the pow2 / pad bandwidth gap opens above k ≈ 12;
    - with THP `always`, the gap at k ≥ 24 is larger than with THP `never`, while the padded curve barely moves.
  - The dev host has no counters, so this is a bandwidth-only test. It was written down before the corrected k-stream harness (16-byte loads on every ISA) was run.
  - A short pow2 sweep tests this: k ∈ {2, 4, 8, 12, 16, 24, 32, 64, 96}, g = 16 B, 1 thread, cache counter group, on all clusters and at both Pi 5 page sizes.
  - The A76 L1D knee (k ≈ 4 or ≈ 16) settles whether that cache indexes with virtual-address bits.
  - The result is a predicted-vs-measured knee plot per cluster and page size.
- With 16-byte visits, a 64-byte line is touched 4 times and must survive 46 other loads (140 in the fused kernel) between touches.
- With fewer coexisting lines than streams, a line can be refetched up to 4 times.
- On the dev host (x86, one thread, 47 streams × 8 MiB), padding the pitch by 37 lines raised 16-byte-visit bandwidth from about 2 to about 12 GB/s. That was a preliminary measurement made during the design review; the report uses its own.

#### Source pipeline

The author's Earth Engine codebase computes:
- cloud-masked NDVI per scene, NDVI = `normalizedDifference(B8, B4)`;
- the growing-season median of per-scene NDVI;
- Getis-Ord Gi\* hotspots on season layers (square binary window, r = 3 at 30 m).

The kernels follow its definitions. Known differences:
- the mask: SCL here, Cloud Score+ in Earth Engine;
- Gi\* statistics are taken over the raster, not a watershed polygon;
- Earth Engine's even-count median rule is undocumented. It decides 50.2% of pixels here, and the parity script settles it (§6).

#### Motivation, stated conditionally

Earth Engine's terms forbid use that breaches export-control laws, defined to include US Treasury (OFAC) sanctions [Earth Engine Terms §2.2(c), §14.15]. Iran is under comprehensive US sanctions (31 CFR Part 560).
- Whether a given team there may use Earth Engine is a legal question this study does not answer. If a team cannot, the analysis has to run on local hardware.
- The data still has to be downloaded: about 10–13 GB of compressed imagery per tile-season.
- The study measures what limits commodity boards on the computing part.

#### On-board relevance is limited

SCL comes from ground processing, and a season median is not an on-board workload. Only K1-style per-scene screening with an on-board mask is relevant on board, as Φ-sat-1 did on a Myriad 2 vision processor. The report says this in one paragraph.

## 2. Research questions and decision rules

#### Definitions

- A cutoff is **met** when the whole bootstrap 95% CI of the ratio lies beyond it. "**Supported**", "**refuted**" and "**inconclusive**" follow from that.
- Two ratios **differ** when their 95% CIs do not overlap. A ratio is **unchanged** when its CI lies inside [0.8, 1.25]. One ratio **exceeds** another when its CI lies wholly above the other's.
- The k = 1 **validity gate** (BW(k = 1, g = 16) / the 16-byte STREAM read within 0.9–1.1) is an instrument check, applied to the point estimate; its CI is reported and flagged when it extends beyond the band.
- **Bootstrap** is hierarchical: resample boots, then processes within boots. Each process contributes the median of its repetitions, because repetitions inside one process share its physical page allocation, which decides set conflicts at 4 KB pages (v6; v5 resampled repetitions, which narrowed the CIs). With 3 boots there are few distinct boot resamples, so per-boot ratios are reported next to every CI.
- A verdict is "**not applicable**" when its RQ5 precondition fails, and "**not tested**" when no configuration qualifies. Either way the measured ratio is reported against the roofline prediction $\min(C, M)_a / \min(C, M)_b$.
- Every verdict names its platform-cluster and thread count (1 or all). Pinned runs on the RK3588S keep the other cluster idle at a fixed frequency, because L3 is shared.

**RQ5 is decided first** for every tier-1 configuration. "Memory-, cache- or in-core-bound" elsewhere means RQ5's class.

| # | Question | Decision rule |
|---|---|---|
| RQ1 | **Mechanisms, on the k-stream microbenchmark.** Read bandwidth with k streams (k ∈ {1, 2, 4, 8, 16, 24, 32, 47, 64, 96, 141}), visit size g (16, 64 B; 128 B at k = 141), pitch (pow2 as in the kernel, including per-thread offsets; or padded by 37 lines), software prefetch (off/on), 1 and all threads, and page size (Pi 5 only). Counters: L1D, L2D and LLC refills and write-backs, DTLB refills and walks. Refill counters are calibrated on STREAM read per core first. | Decided per (cluster, k ∈ {47, 141}, threads) at g = 16 B. The 64 and 128 B points are reported only.<br>• **Power-of-two penalty** (v5: "aliasing"): BW(pad) / BW(pow2) ≥ 1.25 and L1D or L2D refills per data line ≥ 1.5× padded: supported; < 1.1 refuted. §2d Rule 1 splits it into a physical factor and a random-frame factor (TLB sets, page-offset cache sets). Pi 5 page-size clause, on L2D refills: the pow2/pad refill ratio under 16 KB pages exceeds that under 4 KB pages.<br>• **Prefetch coverage/MLP:** BW(pad+pf) / BW(pad) ≥ 1.15 supported; < 1.05 refuted.<br>• **TLB pressure:** DTLB refills per KB at k vs k = 1 ≥ 4×, unchanged by padding or prefetch, falling with 16 KB pages on the Pi 5: present. < 2×: absent.<br>• **Residual at compulsory traffic, consistent with DRAM-side conflicts:** BW(pad+pf) / BW(plateau) ≤ 0.85, where the plateau is the highest padded bandwidth at k ≤ 16, taken inside each bootstrap replicate so that picking the best point does not bias the reference upward (v6.1; v6.2 for the replicate rule; v6 used BW(1), but one stream is limited by its own prefetch depth, 11.7 vs 13.2 GB/s at k = 2 on the dev host), with LLC traffic per data line ≤ 1.15× the STREAM calibration ratio: supported; ≥ 0.95 refuted. It must grow from 1 to all threads, and the Pi5-A76 and RK-A76 ratios are compared.<br>• The **knee**, the smallest k from which BW(pad) stays ≤ 0.9 × BW(1), is reported. |
| RQ2 | **Cost in the kernel.** int16 network and fused int16 on pow2 → pad → pad+pf → blk, plus pow2+pf as an order check. | Each step ratio is reported with its CI, as a decomposition of date-major time into aliasing, prefetch/MLP, TLB/DRAM residual and in-core time (one figure per cluster). A step is judged unless RQ5 classes its starting layout in-core-bound. If RQ5 is uninformative for it, the step is judged when the measured rate is ≤ 0.8 × C. **Thesis 1 kernel clause:** where RQ5 classes blk memory-bound, blk ≥ 0.85 × M_STREAM is supported and < 0.7 refuted. **Thesis 2:** on A55/A57, int16 network blk vs pad ≤ 1.1× supported, ≥ 1.25× refuted. |
| RQ3 | **Ladder: branches → algorithm → SIMD** (same blocked float32 stack, 1 thread). Variants: Wirth (reported baseline); quickselect with branches; the same quickselect with conditional selects; scalar network; SIMD network. Both quickselects use one Lomuto partition and one order-independent pivot (median of 3 at hashed positions), so they differ only in branch vs select. Inputs: real order, valid values shuffled in 25/50/75/100% of valid positions (mask fixed), and sorted. | (a) Select ≥ 1.3× faster than branch on real order (refuted < 1.1×). (b) Branch variant ≥ 10% faster on real than fully shuffled (refuted < 3%), counted only if instructions per pixel differ ≤ 3%; it then tests predictability alone. (c) Misprediction stall share on real order ≥ 30% (refuted < 15%), fully shuffled as the bound. The share is p × mispredicts / cycles. Precondition: the hashed pivot makes the work equal across inputs (comparisons and swaps per pixel within 3%, from an instrumented, untimed run). p is then fitted from cycles ≈ K + p·mispredicts over the six inputs, leaving four residual degrees of freedom to check the model, and cross-checked against a branch-penalty microbenchmark. Sorted input is the most predictable input at equal work, which anchors the fit. A76 clusters decide; A55 and A57 are reported. |
| RQ4a | **Fusion.** Fused int16 vs unfused (K1 writes an int16 stack, then the int16 network), both blocked. | Judged only where both are memory-bound: fused ≥ 1.25× faster (refuted < 1.1×). With a DRAM-side byte source, also ≥ 1.6× fewer DRAM bytes; elsewhere the bytes clause is not tested. Compulsory traffic: 4.25 vs 8.25 B per pixel-date, 1.94× (2.41× counting write-allocate). |
| RQ4b | **Narrowing, bytes fixed.** int16 network vs a float32 network reading the same int16 stack and converting in registers. | In-core class if the int16 variant is in-core-bound: ≥ 1.5× supported, < 1.2× refuted. Memory class if the float32 variant is memory-bound: ≤ 1.15× expected. Otherwise mixed, reported. |
| RQ5 | **Boundedness by DVFS.** | s = ln(t_lo / t_hi) / ln($f_\mathrm{hi}$ / $f_\mathrm{lo}$); σ = (s − $s_m$) / ($s_c$ − $s_m$), with $s_m$ from the matching memory ceiling (k-stream point at the same k, g, pitch, prefetch and threads) and $s_c$ from the in-core ceiling at the same two frequencies.<br>• Informative only if $s_c$ − $s_m$ ≥ 0.4 (CI); otherwise uninformative.<br>• Memory-bound: σ CI inside [−∞, 0.25].<br>• In-core-bound: σ CI inside [0.75, ∞], unless L1D refills per pixel-date are ≥ 1.5× compulsory lines, scaled by the per-core STREAM refill calibration. That makes it cache-bound, since L2-served misses also scale with clock.<br>• Otherwise mixed.<br>• $f_\mathrm{lo}$ is the lowest available frequency ≥ $f_\mathrm{hi}$ / 2.5. If $f_\mathrm{hi}$ / $f_\mathrm{lo}$ < 1.4 the test is weak.<br>• The DRAM clock is logged at both frequencies (devfreq, `rockchip_ddr` cycles, Tegra EMC rate), so CPU-EMC coupling is visible. |
| RQ6 | **Decode share, end to end** (Pi 5, all threads, warm page cache). | libdeflate inflate + predictor undo ≥ 3× the fused blocked int16 median: supported; ≤ 1.5× refuted. zlib is reported alongside. Cold-cache read time is reported, with the storage device named. |
| K1 | **Is the vector divide the K1 bound?** | On A55/A57, reciprocal + Newton ≥ 1.3× faster than IEEE divide (refuted < 1.1×); on A76, ≤ 1.15×. The fused kernels use the IEEE vector divide (FDIV), 47 per pixel, which can set the fused in-core limit on A55/A57. |

#### Mechanism signatures (k-stream, RQ1)

| Mechanism | Padding helps | Prefetch helps | Refills vs padded | DTLB refills | Page size (Pi 5) | Scaling |
|---|---|---|---|---|---|---|
| Cache-set aliasing | yes, pads 1 and 65; not pad 64 (L1D) | | L1D/L2D ≥ 1.5× | | L2D effect larger at 16 KB | |
| TLB-set aliasing | yes, pads 64 and 65; not pad 1 (k ≤ 64) | | | high for pow2, low padded | changes the set stride | |
| Prefetch coverage/MLP | no | yes | | | | knee at a fixed k |
| TLB capacity pressure | no | no | | high, grows with k | falls with 16 KB pages | |
| Residual (DRAM-side) | no | no | LLC at compulsory | | | grows with total streams across threads |
| Physical set conflicts (v6) | yes, every pad, with ordered touch | | L2D or L3D higher ordered than shuffled | | | gone with shuffled first touch |
| Page-offset L2 sets (v6.2; 16 KB pages) | pads 1, 37, 64; not the one-page pad (256) | | L2D ≥ 1.5× under shuffled touch | | absent at 4 KB pages | stays with shuffled touch |

v5 had one TLB row and assumed padding leaves TLB behaviour unchanged. It does not: planes 2 MiB apart share their low virtual page-number bits, so a set-associative TLB indexed by those bits puts all k pages in one set, and a 37-line pad (0.58 pages per plane) spreads them. The pad factorial below separates the two set effects.

### 2b. Pad factorial (v6; written before the pad runs)

#### Design

The k-stream benchmark with 16-byte visits and 1 thread, 8 processes per point, on every cluster and both Pi 5 page sizes. The pitch is 2 MiB plus n cache lines.

| Factor | Levels |
|---|---|
| streams k | 1, 8, 16, 24, 32, 47, 64, 96, 141 |
| pad n (cache lines) | 0, 1, 8, 32, 37, 64, 65; v6.2 adds 256 at 16 KB pages |

- n = 1 and 65 move plane i by i lines: every L1D set index differs, so cache-set aliasing goes away. The virtual page number moves by ⌊i/64⌋ pages for n = 1, so for k ≤ 64 the low page-number bits stay equal and TLB sets keep aliasing; for n = 65 they also move.
- n = 64 moves plane i by exactly i pages: the page offset is unchanged, so a cache indexed within the 4 KB page offset (the x86 L1D, the A55/A57 L1D for bits below 12) still aliases, while TLB sets spread.
- n = 8 and 32 leave 8 and 2 distinct L1D set groups: aliasing returns once k/8 or k/2 exceeds the associativity.
- n = 37 spreads both (the v5 pad).
- Every cluster's expected per-level misses for each n will come from a trace-driven simulation (`tools/cachesim.c`), committed before any board run.

#### Statistic

The recovery fraction $f_{n}$ = (BW(n) − BW(0)) / (BW(37) − BW(0)) per (cluster, k), with a bootstrap CI. It is evaluated only where the pow2 aliasing ratio BW(37)/BW(0) has its CI above 1.25.
- TLB-set dominant: $f_{64}$ exceeds $f_{1}$ (CIs disjoint) at k ∈ {24, 32, 47, 64}.
- Cache-set dominant: $f_{1}$ exceeds $f_{64}$ at those k.
- Otherwise unresolved. $f_{65}$ should be unchanged from 1 (CI inside [0.8, 1.25]) in every case; if it is not, the pad changes something this model does not include.

#### Disclosure

The rule above names only "TLB-set dominant", "cache-set dominant" and "unresolved". The result that refuted the dev-host prediction, both pads recovering more than half the gap, fits none of them, so the analysis added a fourth outcome, "neither: $f_{1}$ and $f_{64}$ both have their CI above 0.5", after the data came in. The refutation of the prediction ($f_{64}$ does not exceed $f_{1}$) follows from the rule as written; the "neither" label does not.

#### Dev-host prediction (x86 Emerald Rapids, 4 KB pages, THP never)

The pow2 penalty comes from the set-associative structures behind the L1D, not from L1D aliasing itself:
- 4 KB pages: the second-level TLB (2048 entries, reported 16-way) holds at most 16 of the k same-set pages, matching the measured gap opening between k = 16 and 24. So **$f_{64}$ exceeds $f_{1}$ at k ∈ {24, 32, 47, 64} (TLB-set dominant).**
- 2 MB pages (THP always): the 2 MB page numbers of the planes are consecutive, so TLB sets do not collide, while physically aligned planes collide in L2 sets. A 64-line pad moves bits 12–16 and spreads L2 sets but not L1D sets. So **$f_{64}$ ≥ 0.5 (CI) at k ≥ 24** if L1D aliasing alone costs little.
- The x86 L1D has 12 ways, so if L1D refetches from L2 were costly the gap would open above k = 12; v5's knee test found it within 1.1 up to k = 16.

### 2c. Physical layout (v6; added after the dev-host pad results)

#### Why

On the dev host the pad factorial refuted the §2b prediction in an unexpected way: every pad, including 1 line (TLB sets still collide) and 64 lines (L1D sets still collide), recovered most of the power-of-two penalty. Neither virtually indexed structure explains it. A physically indexed one could, if the planes' physical addresses keep their virtual spacing. Linux's page allocator often returns physically contiguous runs for memory touched in order (70–99% of consecutive pages on the dev host), so a power-of-two virtual pitch can also be a power-of-two physical distance.

#### Design

The same k-stream points with the pages first-touched in a random order (`--touch shuffle`). The virtual addresses, and so the VIPT L1D sets and the TLB sets, are unchanged, while the kernel assigns frames in touch order and physical colors scatter. The first run used 1 thread, 16-byte visits, pads 0, 1, 37 and 64, and 8 processes per point, with stream counts from 1 to 141; its ordered-touch counterpart was the §2b data. Every k-stream record now carries the measured physical layout (share of consecutive pages that are physically consecutive, and the L2 page-color load of the k planes) read from `/proc/self/pagemap`.

#### Rule

Where the ordered-touch gap BW(37)/BW(0) has its CI above 1.25, q = gap(shuffled) / gap(ordered):
- **physical** if q's CI lies below 0.8;
- **virtual** if q is unchanged (CI inside [0.8, 1.25]);
- otherwise partly physical or unresolved.

#### Status

A 3-process check before this section was written already showed the gap at k = 47 falling from 1.7–4.2× to about 1.0× under shuffled touch, so the dev-host run is a replication, not a test written in advance. On the boards it is a test: the model in §5 assumes random frames, which is the shuffled condition, and the boards' L2D/LLC refill counters and (on the RK3588S) DRAM counters can name the physically indexed structure, which the dev host cannot.

### 2d. Splitting the penalty, the physical structure, and model agreement (v6.1, revised in v6.2; written before the runs it decides)

#### Terms

The **power-of-two penalty** is P(k) = BW(pad 37) / BW(pow2) on the k-stream at 1 thread and g = 16 B. Earlier versions called it "aliasing". The dev-host data show it has more than one cause, so v6.1 splits it into three effects and gives each its own verdict. The §2b and §2c verdicts already reported stand as written.

#### What was known when this was written

The first shuffled-touch run (pads 0, 1, 37 and 64 only; not interleaved with ordered touch) showed P ≈ 1.6 at k = 141 under shuffled touch, with $f_{1}$ ≈ 1 and $f_{64}$ ≈ 0. Rule 1 on the dev host is therefore partly a replication. Pads 8, 32 and 65 under shuffled touch, the interleaved design and pad 2048 have not been run. Every board run is a test. One exception was missed in v6.1 and is disclosed in v6.2: Rule 3 at 2 MB pages reads the pads-section data of the THP campaign from 12:18–12:29, which existed before this section was written (13:19). That verdict is therefore not a pre-registered test.

#### Data

The phys section now runs both touch orders in one randomized list, so their processes alternate and drift hits both equally. It uses the §2b pads at k ∈ {1, 16, 24, 32, 47, 64, 141}, with 8 processes per order. On the boards the same list also runs with the cache and TLB counter groups (3 processes each). The kernels gain a shuffled-touch pow2 rung (int16 network and fused int16, both thread counts and both RQ5 frequencies), and every kernel record carries its measured contiguity. The physical share of the kernel's pow2 step is computed only from campaigns that ran both touch orders interleaved, and it is reported with the contiguity of each layout, because ordered-touch contiguity depends on what the process allocated before. RQ5 reports how many date-major configurations its contiguity gate leaves unclassified.

#### Rule 1: the physical factor and the random-frame factor, per cluster and k ∈ {24, 32, 47, 64, 141} (v6.2)

Write $P_o$ and $P_s$ for the penalty under ordered and shuffled touch. $P_o$ = ($P_o$ / $P_s$) × $P_s$: a physical factor $P_o$ / $P_s$ times the random-frame factor $P_s$, which is what remains when frames are random.
- **Physical effect** (a physically indexed structure fed by contiguous frames): present if q = $P_s$ / $P_o$ has its CI below 0.8; absent if q is unchanged; partial otherwise. This is the §2c statistic.
- Random-frame factor: It holds whatever does not depend on frame contiguity: TLB sets, and cache sets indexed inside the page offset. That includes a physically indexed cache whose set index lies mostly inside the page: the A76 L2 at 16 KB pages takes only bits 14–15 from the frame, so 47 planes share 4 colors × 8 ways = 32 lines even with random frames. $P_s$ is attributed as follows:
  - all effects absent if $P_s$ has its CI below 1.1; inconclusive between 1.1 and 1.25;
  - if $P_s$ has its CI above 1.25, the shuffled-touch recovery fractions of pad 1 and of the **one-page pad** (64 lines at 4 KB pages, 256 at 16 KB pages; it moves whole pages and keeps every plane at the same page offset) split it: **TLB-set effect** if $f_{page}$ exceeds $f_{1}$; **page-offset cache-set effect** if $f_{1}$ exceeds $f_{page}$; unresolved otherwise. v6.1 used pad 64 at every page size, which at 16 KB pages is a quarter page and moves L1D and L2 index bits 12–13.
  - Counter clauses under shuffled touch, on the boards: DTLB walks per KB, pow2 / pad 37, ≥ 4× for the TLB-set effect; L1D refills per data line ≥ 1.5× for the page-offset L1D effect. Without counters a verdict reads "by bandwidth only".
  - **Page-offset L2 set conflicts** are reported beside that split: present if L2D refills per data line under shuffled touch, pow2 / pad 37, have their CI above 1.5.
- Larger factor at each k: the physical factor or the random-frame factor, whichever has its CI wholly above the other's; otherwise neither is ranked first. This replaces the single "aliasing" entry in RQ1's ranking; the power-of-two penalty as a whole is still ranked against prefetch and the residual.

#### Rule 2: which physical structure

- **Dev host** (no counters; THP always, so the low 21 address bits are physical): pads of 0, 37 and 2048 lines, with the Rule 1 stream counts plus 16, 8 processes, 1 thread. A pad of 2048 lines (128 KiB) moves plane i by i × 2¹⁷ bytes. It keeps every set index below bit 17 aliased, which covers the L1D and the 2048-set L2, and it moves the bits above 17 that the LLC slice hash and the DRAM mapping use. §2b's $f_{64}$ ≥ 0.5 at 2 MB pages already excludes the L1D. Where the 2 MB-page penalty has its CI above 1.25: **L2 sets** if $f_{2048}$ has its CI below 0.25 and §2b's $f_{64}$ at 2 MB pages has its CI above 0.5 at the same k (v6.2: checked per k, not assumed); **LLC or DRAM side** if $f_{2048}$ is above 0.75; mixed otherwise. "L2 sets" means a structure indexed only by bits 6–16 other than the L1D; that it is the L2 rests on the penalty's rise past the L2's 16 ways and on the model's L2 prediction, not on this test alone. On a VM this holds only if the host keeps guest-physical address bits 12–20 when it maps guest memory.
- **Boards** (counters; 4 KB or 16 KB pages): at k ∈ {47, 141}, pow2, wherever Rule 1 finds a physical effect (present or partial). On the A57, whose L2 is the last level, the L3 step is skipped and the DRAM step uses L2 refills:
  - **L2 sets** if L2D refills per data line, ordered / shuffled, have their CI above 1.5;
  - else **L3 sets** if L3D refills per data line, ordered / shuffled, have their CI above 1.5;
  - else **DRAM side** if L3D refills per data line are within 1.15× the STREAM calibration at both touch orders; on the RK3588S, `rockchip_ddr` bytes per data line are reported at both orders;
  - unresolved otherwise.

#### Rule 3: model agreement

The model (`tools/cachesim.c`, predictions committed in `docs/predictions/predictions.csv` before any board run) assumes random frames. That is the shuffled-touch condition at 4 KB and 16 KB pages. At 2 MB pages the frame order cannot change bits below 21, so the ordered (pads-section) data are used. For each cluster, page size and model variant, every comparison below that the data decide counts as agree or disagree:
- (a) **Refill ratios.** For L1D and L2D at each k with counters: the measured pow2 / pad 37 ratio of refills per data line agrees if it is within a factor of 1.5 of the predicted ratio of misses per line.
- (b) **Walk class.** At each k with TLB counters: walks per KB, pow2 / pad 37, are high if ≥ 4× and low if < 2×; it agrees if the class matches the predicted class. A measurement between 2× and 4× is not counted.
- (c) **Knee.** The model's knee is the smallest k from which its pow2 / pad 37 ratio at some level (L1, L2 or L3 misses per line, or walks per KB) stays ≥ 1.5. Where counters exist at three or more k, the measured knee uses the same definition on the measured refill and walk ratios (v6.2), so like is compared with like; without counters it is the smallest k from which P stays ≥ 1.25. Point estimates; it agrees if the two are within one step of the measured k grid.
- (d) **Sign of each pad.** For n ∈ {1, 8, 32, 64, 65}, at each k where P has its CI above 1.25: the model predicts recovery if pad n removes at least half the pow2 excess, ($m_{0}$ − $m_{n}$) / ($m_{0}$ − $m_{37}$) ≥ 0.5, at every level where $m_{0}$ / $m_{37}$ ≥ 1.5, and no recovery otherwise. The measurement shows recovery if $f_{n}$ has its CI above 0.5 and none if below; a CI straddling 0.5 is not counted.
- Verdict per variant: agrees if ≥ 80% of counted comparisons agree; disagrees if < 50%; partial otherwise; not tested with fewer than 5 counted comparisons. Where two variants are simulated (the x86 DTLB ways, the A76 and A55 L1D index bits), one is preferred only if its share is ≥ 20 points higher.

### 2e. Which structure at 4 KB pages: constructed physical layouts (v6.3; dev host; written before the runs it decides)

#### Why

At 4 KB pages, ordered touch gives P ≈ 3 at k = 47, yet the planes' guest-visible L2 page colors are as spread as with random frames: the busiest color holds 11% of the planes ordered and 9% shuffled. Two explanations remain. (a) The planes crowd some structure through address bits the color measure does not capture, for instance because the host maps guest pages differently than the guest sees. (b) Persistence: with contiguous runs, planes that collide keep colliding for the length of a run, while random frames re-draw collisions at every page.

#### Method

`tools/framebench.c` keeps the k-stream's virtual layout and chooses the frame behind every 4 KB page: it faults a pool of 2 MB transparent huge pages (physically contiguous and 2 MB-aligned) and moves pages or runs out of it with `mremap`, which keeps the frame and changes only the virtual address. pagemap confirms each layout. Modes:
- `ordered`, `shuffled`: plain allocation with ordered or random first touch, the anchors from §2c;
- `rand`: random pool frames;
- `run4`, `run16`, `run64`: runs of 4, 16 or 64 contiguous frames with random start colors;
- `crowd`: page j of every plane in L2 color j mod 32 (bits 12–16 equal), not contiguous;
- `align`: page j of every plane at offset j of a 2 MB block (bits 12–20 equal), not contiguous;
- `block`: each plane one whole 2 MB block (bits 0–20 equal, as with 2 MB pages, but mapped with 4 KB pages).

Each layout runs at 47 and 141 streams, with pads of 0 and 37 lines, 1 thread and a footprint of at least 1040 MiB, in 6 processes per layout drawn in one randomized list.

#### Statistic

P(mode) = BW(pad 37) / BW(pow2); k = 47 decides, 141 is reported.

#### Rules

- Validity: P(ordered) has its CI above 2 and P(shuffled) below 1.25, or the test is void.
- **Color crowding suffices** if P(crowd) has its CI above 1.5. **Persistence suffices** if P(run64) has its CI above 1.5 (its colors are random by construction).
- **Bits 17–20 add** if P(align) exceeds P(crowd); they do not if P(align) / P(crowd) is unchanged; unresolved otherwise. **Contiguity adds to alignment** by the same test on P(block) and P(align).
- The ordered-touch structure:
  - "run persistence" if persistence suffices and P(run64) and P(ordered) have overlapping CIs;
  - "color crowding" if crowding suffices and P(run64) has its CI below 1.25. Then ordered touch needs crowding that the guest-visible colors do not show, which points at the host's mapping;
  - "neither" if P(crowd) and P(run64) both have CIs below 1.25;
  - "mixed" otherwise.
- P against run length (1, 4, 16, 64, then ordered) is reported as a dose-response.

#### Caveat

As in §2c, the frames are guest-physical. The boards repeat this section on 4 KB-page kernels (RK3588S, Nano), where the counters can also name the structure.

### 2f. Frame maps, allocator states and the kernel's buffers (v6.4; RK3588S; written before the runs it decides)

#### Why

The 1–3 December board runs found that random first touch removes most of the power-of-two slowdown on both core types (§2c). They left four questions open. Does set crowding, measured over the whole buffer, predict the slowdown and the L2 refills? Does the effect depend on the state of the page allocator when the run starts? Which buffer of the median kernel carries the kernel's gain under random touch? Do the refill counters count what their names say? §2e's placement tool cannot answer the first question on the board, because it needs 2 MB pages and the board's kernel has none, so this version rebuilds it on ordinary pages.

#### What was known when this was written

The §2c results on both core types, the first-stripe color load of every run, and the kernel times with and without random touch. None of the runs below existed. The tools were run once on the development host to check that they work; those runs are not data.

#### Metrics

- **Over-full share M2.** In the read test, plane i's line l of stripe s sits at byte s·k·pitch + i·pitch + 64·l, and the k planes' lines at the same l are read together. Each line maps to a cache set: its physical line number mod the number of sets. M2 is the share of plane lines whose set receives more of the k lines at that l than the cache has ways. At the power-of-two pitch this equals the share of (plane, page) pairs whose page color (frame mod the number of colors) holds more than `ways` of the k pages at the same page index. With the 37-line pad the planes' lines fall in different sets and M2 is about 0.
- **M3** is the same for the L3.
- Geometry: A76 L2 1024 sets × 8 ways (16 colors), A55 L2 512 × 4 (8 colors), L3 4096 × 12 (64 colors), from the Cortex-A76 and Cortex-A55 manuals and the RK3588's 3 MB L3. `platform.txt` records what sysfs reports.
- **D** is the share of pages whose frame offset, (frame − virtual page) mod the L2 colors, differs from the previous page's. Contiguity (§2c) is kept.
- M2 replaces the first-stripe color load, which looked at one stripe only.
- `tests/physmap_check.c` checks M2, M3 and D on frame maps with known answers.

#### Rules for every run

- The board, kernel and clocks are those of §4 and §5: Orange Pi 5 Pro, Linux 6.1.43, 4 KB pages, no transparent huge pages.
- Before every process the run saves `/proc/buddyinfo`, `/proc/pagetypeinfo`, `/proc/meminfo`, `/proc/swaps`, the compaction and migration counters of `/proc/vmstat`, and the uptime (`pre/<n>.txt` in the run directory). Every run line records the state and the uptime.
- Timing, counters and the frame map come from the same process. Each process locks its large buffers with `mlock`, reads their frame map before timing and again after it, and is discarded if any frame moved. `vm.compact_unevictable_allowed` is 0 during the campaign, so compaction leaves locked pages alone. Throttled processes are discarded as in §5.
- The raw frame map is kept for at least one process per point and boot (two for experiment 3).
- The points of each list run in a fresh random order in every pass, as in §2d.
- Statistics are those of §2: process medians, the hierarchical bootstrap, 95% intervals. "Interval below x" means the whole interval. gap = BW(37-line pad) / BW(power of two). q = gap(random order) / gap(address order), as in §2c. Address order is first touch in address order, the default; random order is `--touch shuffle`.
- `python/analyze_v64.py` evaluates every mark below, and `tests/test_analyze_v64.py` checks it on synthetic runs with known answers. `tools/run_v64.sh` runs one boot.

#### Experiment 1: the frame map of the read test

A76, one core, k ∈ {1, 16, 24, 32, 47, 64, 141}, both pitches, address and random order. Per order: 8 timing processes, which also time each stripe, and 6 counter processes (3 with the cache group, 3 with the TLB group). Fresh state.

Pass, all of:
- M2(address) − M2(random) > 0.2 at every k from 16 to 64, in every boot (medians over processes, power-of-two pitch);
- M2(address) ≥ 0.5 at 47 planes and ≥ 0.3 at 16 and 32 (medians over all boots);
- M2(random) < 0.05 at 16, 24, 32 and 47 planes;
- Spearman rank correlation ≥ 0.8 between M2 and L2 refills per data line over the power-of-two cells. A cell is one boot, k and order; its values are the medians of its counter processes, each of which carries its own buffer's M2;
- in address order at 16, 32 and 47 planes, Spearman ≥ 0.7 between a stripe's M2 and its read time, over all stripes of all timing processes at that k;
- M3 at 47 planes ≥ 0.1 in address order and < 0.05 in random order.

If it fails, the color explanation is withdrawn for the read test and the frame-map result is reported as measured.

#### Experiment 2: allocator states

Each boot runs four states in this order:
1. **Fresh**: the first measurement within 5 minutes of boot. Experiments 1 and 3 in one list, then 4 and 5 at all their points, then the counter processes of experiments 1, 3 and 4 (experiment 5 runs its own right after its timing).
2. **Late**: after the fresh block and the calibration, with no setup.
3. **Fragmented**: files of about the RAM size are read, to fill the page cache. `tools/fraghelper` then allocates 80% of MemAvailable, writes it in random order, frees a random half page by page with `madvise(MADV_DONTNEED)`, and holds the rest while the state's runs go.
4. **Compacted**: the helper exits; `echo 3 > /proc/sys/vm/drop_caches`; `echo 1 > /proc/sys/vm/compact_memory`. If the kernel lacks the second file, the run notes it and goes on right after the helper exits.

In the late, fragmented and compacted states the run repeats experiment 1 at 16, 32 and 47 planes (8 timing processes and 3 cache-counter processes per order), experiment 3 at 47 planes, and experiment 4's timing.

Pass, both of:
- in every state, q at 47 planes has its interval below 0.8, on one A76 core and on four;
- Spearman ≥ 0.8 between M2 and L2 refills per line over the address-order cells of all states pooled (one cell per boot, state and k ∈ {16, 32, 47}).

Reported with the verdict, because each would change the reading: two states whose address-order gaps at 47 planes have disjoint intervals while their M2 medians differ by less than 0.05; and an address-order gap at 47 planes whose interval reaches below 1.1 in all three new states.

If it fails in some states, the title and abstract say the effect can change with the allocator's state, and the slowdown is reported per state.

#### Experiment 3: write order on four cores

A76, four threads; one thread writes the buffer first, as in every read-test run. k ∈ {1, 16, 32, 47}, both pitches, both orders, 8 timing processes and 3 cache-counter processes per order. The 16-byte read loop runs on the same four cores in the same list. Fresh state; 47 planes also in the other states (experiment 2).

Pass, both of:
- the instrument check, BW(k = 1, 37-line pad, address order) / the 16-byte read on four cores, within 0.9–1.1 (point estimate, as in §5);
- q at 47 planes on four cores, fresh state, has its interval below 0.8.

If it fails, the write-order effect is reported as a one-core result.

#### Experiment 4: which buffer carries the kernel's gain

The median kernel with the int16 network (`k2`, `net_i16`) on the A76 and the A55, 1 and 4 threads. 5 timing processes per layout in every state; 3 cache-counter processes per layout in the fresh state. Six layouts:
1. power of two, address order;
2. power of two, random order for every large buffer (the §2d rung);
3. power of two, random order for the input stack only;
4. power of two, random order for every large buffer except the stack;
5. padded, address order;
6. padded, random order for every large buffer.

Each run records every large buffer's M2, contiguity and color load. Write t1 to t6 for the median times, s3 = (t1 − t3) / (t1 − t2) and s4 = (t1 − t4) / (t1 − t2). The marks are evaluated in each state, core type and thread count where layout 2 saves at least 10% of t1 (point estimate); elsewhere the numbers are reported only.

Pass, in every evaluated configuration:
- s3 ≥ 0.8, with its interval above 0.5;
- s4 < 0.2;
- the stack's color load ≤ 0.25 in layout 3 (median over processes);
- |t6 / t5 − 1| ≤ 0.06.

If it fails, the abstract drops the link between the stack's colors and the speedup, and the text says which buffers carry the gain.

#### Experiment 5: hand-placed frames

`tools/framebench.c` gains a pool of ordinary 4 KB pages. It allocates three times the target, reads every frame from pagemap, sorts the pages by L3 color (the L2 color is the L3 color mod 16), and moves pages into place with `mremap`; `vm.max_map_count` is raised. The built layout is locked and its frames are read again after timing. Page j of a plane takes:
- `rand4k`: a frame of random color;
- `samel2`: L2 color j mod 16 in every plane, other frame bits random;
- `samel3`: L3 color j mod 64 in every plane;
- `graded`m, m ∈ {6, 8, 12, 24}, 47 planes only: planes 0 to m − 1 share L2 color j mod 16, and the other planes spread evenly over the other 15 colors, at most 3 per color. Only the shared color can be over-full, so M2 = m / 47 when m > 8 and 0 otherwise;
- anchors: `ordered` and `shuffled`, plain allocation in address and random order, in the same tool.

A76, one core, one stripe per k (k planes of 2 MiB), k ∈ {16, 32, 47} (`graded`: 47), both pitches, 6 timing and 3 cache-counter processes per placement. Fresh state.

Pass, all of:
- random placement within 20% of the random-order anchor: |BW(rand4k) / BW(shuffled) − 1| ≤ 0.2 at each k and pitch (point estimates);
- same-L2-color placement slows the read at least 0.8 times as much as the address-order anchor: s(samel2) ≥ 0.8 s(ordered) at each k, with s = gap − 1 (point estimates);
- the gap rises from m = 8 to m = 12: gap(graded12) / gap(graded8) has its interval above 1.

If same-color placement does not reproduce the slowdown, the color explanation is withdrawn. A missing step between 8 and 12 planes changes one sentence.

#### Experiment 6: counter calibration

`tools/calib.c` on one core of each type, 3 processes per test in every boot, counting L1D accesses, L1D, L2D and L3D refills, and page walks:
- `randline`: one 16-byte read from a random line of every page of a 512 MiB buffer, pages in random order, with the eight pages that share one 64-byte line of page-table entries kept together. Each read misses every level once. A level that also counts the walk's page-table line sees at most one more refill per eight reads. Expected per read: 1 to 1.125 refills at each level.
- `l1set`: 12 lines that share one L1D set by virtual and by physical address, read round robin 10⁸ times, with no L2 set holding more of them than its ways minus one. Twelve lines in a 4-way set miss on at least 95% of reads under LRU, pseudo-LRU or random replacement. Expected: about 1 L1 refill per read and about 0 at L2 and L3. On these cores the lines of one L1 set fall in only four L2 sets, so they cannot all sit in different L2 sets. A 5-line version runs too and is reported; with random replacement 5 lines can hit.
- `l1set` with `--match va` and `--match pa` (reported): lines that share the L1 index bits above the page offset only by virtual or only by physical address. The version that crowds one set shows which address indexes the L1 (bits 12–13 on the A76, bit 12 on the A55).
- The one-plane sequential read already in the suite (k = 1, 64-byte groups), reported.

Pass, on both core types: `randline` within 10% of the expected range at each level, that is 0.9 to 1.2375 refills per read; `l1set` (12 lines) with 0.9 to 1.1 L1 refills per read and at most 0.1 L2 and L3 refills per read.

If it fails, the counters are used only to show that refills rise, not to name the cache.

#### Schedule

Three boots. `tools/run_v64.sh` runs the four states of one boot, with the calibration between the fresh and late states, in about 1.5 to 2 hours, and runs the correctness check at the end of each boot.

## 3. Data and kernels

#### Data semantics

- The Earth Search `sentinel-2-l2a` DNs already have the −1000 baseline offset removed. The item flag `earthsearch:boa_offset_applied` cannot be trusted:
  - it is false on 9 of the 47 scenes;
  - the pixels show the offset removed on all 9;
  - 7 scenes have no valid pixel in the study block, so their offset does not matter.
- So the offset is decided per scene from the pixels, in both directions. The test is the share of red DN < 1000 among vegetation pixels (SCL = 4), or water pixels (SCL = 6):
  - ≥ 2% means the offset is removed (observed 4–96%);
  - ≤ 0.5% means it is present;
  - anything between fails the fetch.
- Evidence comes from the first source with enough pixels:
  1. vegetation in the window (≥ 1000 pixels): 34 scenes;
  2. water in the window (≥ 1000): 4 scenes;
  3. vegetation over the whole tile at 8× overview (≥ 100): 2 scenes.
- NDVI = (B08 − B04)/(B08 + B04) on the delivered DNs. The scale cancels.
- A pixel is valid if SCL ∈ {4, 5, 6, 7} and B04 > 0 and B08 > 0.
- This matches `COPERNICUS/S2_SR_HARMONIZED` plus `normalizedDifference`.

#### Study block

- One COG-aligned 1024² tile (rows 8192–9215, cols 5120–6143 of tile 40SGF). It is the quadrant of the selected 2048 window with the largest composite-NDVI variance.
- It is one 1024² tile of each 10 m band COG and one 512² tile of the 20 m SCL COG. The end to end therefore decodes exactly what it uses.
- Statistics:
  - valid count per pixel p0/p10/p50/p90/p100 = 19/21/23/26/30 of 47;
  - invalid share 49.8%;
  - even-count share 50.2%;
  - adjacent-pixel mask disagreement 0.32%.
- The same block is used on every board. The 2048 window is a size check only.

#### K1: per-scene mask + NDVI

- Input: the full tile (10980²), the clearest April 2025 scene.
- Variants:
  - plain C, auto-vectorized, with the vectorization report kept;
  - SIMD with IEEE divide;
  - SIMD with reciprocal + Newton steps (two on NEON, one on AVX-512; tolerance 2×10⁻⁶);
  - int16 output, which can write straight into the blocked layout.

#### K2: temporal median

Output = `numpy.nanmedian` over valid scenes.

*Layouts* (median kernel on an NDVI stack):
- pow2: date-major, plane pitch = P elements (a power of two).
- pad: date-major, pitch P + 37 lines.
- pad+pf: pad with software prefetch (PRFM). The distance is tuned once per platform-cluster, and the k-stream benchmark uses the same distance for its matching ceiling.
- pow2+pf: an order check on the ladder.
- blk+pf: blocked with the same software prefetch. Added after the dev-host dry run, where blocked was slower than pad+pf; reported, not a verdict.
- blk: date-blocked, [P/64][T][64], one contiguous stream.
- Optional, tier 2: **copyin**, which strip-mines each 256-pixel strip of all dates into an L1 buffer, the g = 1 KB case.

*Fused raw layouts:*
- pow2 and pad: 64-pixel groups along a row. For each scene, a group reads 128 B of B04, 128 B of B08 and 32 B of SCL. Each SCL row is read for both 10 m rows it serves: +0.25 B/px if the second read misses.
  - That is 94 streams at 128-byte visits plus 47 at 32-byte visits.
  - Its memory ceiling is bracketed by the k = 141 points at g = 64 and 128 B, an approximation stated with the result.
- blk: 2 × 32-pixel blocks, each date's B04 (64 × u16), B08 (64 × u16) and SCL (16 × u8) interleaved in one array. That is one stream at exactly the compulsory 4.25 B per pixel-date.

*Variants:*
- Wirth's quickselect (pivot a[k]), the reported baseline;
- quickselect with branches: NaN compaction with a branch, Lomuto partition with a branch, pivot = median of three elements at hashed positions (independent of input order);
- the same quickselect with conditional selects: branch-free compaction and partition, the same pivot. Only O(log n) data-dependent branches remain, for choosing a side;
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
- q = round-half-even(float32(NDVI) × 10⁴); invalid → `INT16_MAX`.
- Even-count output = float32((a + b) × 0.5) / 10⁴.
- Builds use `-ffp-contract=off`, so no FMA re-rounds the product. The NumPy reference uses the same float32 operations, so integer paths match exactly.

*Inputs for RQ3:*
- real order;
- shuffled in q = 25, 50, 75, 100% of valid positions: valid values permuted among a random q-subset of each pixel's valid positions, mask fixed;
- sorted: valid values ascending, mask fixed. With the hashed pivot the work is the same as for the other inputs, so sorted is the most predictable input at equal work.

*Mask sweep* (spatially coherent synthetic masks: thresholded smooth random fields, adjacent disagreement matched to the real 0.32%):
- valid fractions {0.1, 0.25, 0.5, 0.75, 0.95};
- variants: both quickselects, float32 and int16 SIMD networks;
- 1 thread, on the A76 clusters.

#### K3: Gi\*

Variants: naive O(r²), separable running sums, separable fused (ring buffer).
- Input: the April single-scene K1 NDVI, not a season composite. Cost depends on size and NaN share, not on which layer it is.
- Pipeline setting: 3 × 3 mean of valid pixels to 30 m (3660², 53.6 MB), r = 3.
- 10 m setting: r = 9 on a 3660² crop.
- Tolerance: |Δz| ≤ 10⁻³ and ≥ 99.99% agreement on |z| > 1.96, with float64 statistics.
- K3 is tier 2. Its in-core ceiling is measured on a 256-wide strip, because the ring buffer at width 3660 (102 KB at r = 3) is not L1-resident.

#### E2E

The study block's compressed tiles (47 dates × B04, B08, SCL; deflate, TIFF Predictor = 2, read from the COG tags), stored locally. Stages:
1. read;
2. inflate (libdeflate, statically linked; zlib alongside);
3. predictor undo;
4. scatter into the blocked layout;
5. fused blocked int16 median;
6. 30 m aggregate + K3.

Time per stage, threads across dates. Warm runs decide RQ6; cold runs (`drop_caches`) report the read stage. Decoded tiles must equal the rasterio-decoded stack bit for bit.

## 4. Platforms and toolchain

- Boards: the four platform-clusters in §1.
- Dev host: an x86-64 VM (Emerald Rapids, 2 vCPU, AVX-512) for development, correctness and dry runs. Its 260 MB L3 holds the 1024 block, so its numbers are labelled development-only.
- Mac: a MacBook Pro (Apple M-series, chip recorded), ceilings only, kept out of cross-platform plots.
- Toolchain: static aarch64 binaries cross-compiled with one compiler (GCC 13), `-mcpu=cortex-a76 / cortex-a55 / cortex-a57`, `-ffp-contract=off`.
  - NEON paths are verified under qemu-aarch64 before any board run.
  - Boards need only the binary, the data directory and a POSIX shell. Data is prepared once and copied with rsync.
- Pi 5 page size: the default `kernel_2712.img` uses 16 KB pages; `kernel=kernel8.img` in config.txt boots 4 KB pages.
- THP: set to `never` for all runs (recorded); tier 2 repeats the layouts with `always`.
- GPU: out of scope. The Nano's GPU shares its LPDDR4 with the CPU.

## 5. Method

#### Pixel roofline

For each variant and configuration:
- In-core ceiling C: pixels/s on a pool of distinct blocks sized to half of L2. Spills and selection overhead are included.
  - A pool, not one replayed block, so the branch predictor cannot memorize inputs.
  - A quickselect ceiling is accepted only if its mispredicts per pixel are within 10% of the DRAM-resident run.
- Memory ceiling M: bandwidth / compulsory bytes per pixel. The bandwidth is the k-stream point matching the variant's (k, g, pitch, prefetch, threads); the STREAM-read line is drawn too.
- Both bounds reported: full overlap min(C, M) and no overlap 1/(1/C + 1/M). The in-order A55 overlaps poorly.
- Classification: by RQ5, never by the plot.
- Byte convention: no write-allocate, for roofs and kernels alike.

#### Ceilings, per platform-cluster, 1 thread and all

- STREAM read/copy/triad;
- k-stream read;
- fp32 and int16 min/max throughput, scalar compare/select, fp32 divide and add.

The k-stream loop keeps instructions per byte nearly constant across k: one generated straight-line loop per (k, g, prefetch), with the compiler held to the round order and to one running pointer (`tools/gen_kstream.py`). `tools/kstream_ipb.py` measures instructions per byte from each build's disassembly (v6 dev-host build: 0.126–0.139 at g = 16 B for every k on x86, 0.189–0.213 on the ARM builds). Buffers are 2 MiB-aligned, so a 64-byte visit is one line. The footprint at every k is at least max(512 MiB, 4 × LLC). The loop is valid only if BW(k = 1, g = 16 B) is within 10% of the 16-byte STREAM read, both ways; every RQ1 verdict at a thread count where this fails is "invalid".

#### Byte and refill evidence

- Required on every board, from the core PMU:
  - L1D refills, which carry the aliasing signature;
  - L2D refills and write-backs;
  - LLC traffic = (refills + write-backs) × 64 B, using `L3D_CACHE_REFILL` and `L3D_CACHE_WB` on the A76 and A55 where implemented, and L2D on the A57;
  - DTLB refills and walks.
- RK3588S: the `rockchip_ddr` DRAM PMU (mainline driver, 2023) validates the LLC proxy on STREAM and on one kernel.
  - Day 1 checks whether the board's kernel has it. If not, the RK3588S counter runs use a mainline image.
  - It counts every bus master, so runs are headless and idle bytes/s are subtracted.
  - On mainline, the DDR clock is checked with `rockchip_ddr/cycles`. On the vendor kernel, the `dmc` devfreq is pinned.
- Elsewhere: DRAM-side bytes clauses are "not tested", and no DRAM-side mechanism is claimed there.
- Optional: tegrastats EMC% on the Nano.

#### Control

- Pinning and clocks:
  - threads pinned with `pthread_setaffinity_np`;
  - cpufreq fixed: performance governor, or a fixed pair for RQ5;
  - on the RK3588S, all three cpufreq policies set;
  - Jetson `nvpmodel -m 0` + `jetson_clocks`.
- Throttling: checked from cpufreq `time_in_state` deltas per run. A run with < 99% of its time at the target frequency is discarded and counted.
- Recorded per run: page size, THP, kernel version.
- **Runs per configuration** (v6: replicated across processes, in a new random order for every process):
  - timing: 5 processes × (2 warm-ups, then 2 runs of ≥ 1 s);
  - k-stream: 8 processes × 2 repetitions of ≥ 0.5 s per point; counter passes 3 processes;
  - energy: 5 runs of ≥ 20 s.
  - Tier-1 configurations repeat over 3 boots. Bootstrap 95% CIs on every ratio.

#### Counters (arm64)

- Raw retired branch events (`BR_RETIRED`, `BR_MIS_PRED_RETIRED`) where the core implements them; otherwise the speculative events, named as such.
- Events are resolved by name against the PMU that owns the pinned CPU.
- They run in fixed groups that fit the six programmable counters, so nothing is multiplexed. Each group is a separate 3-run pass, budgeted in tier 1:
  - branch: cycles, instructions, branches, mispredicts;
  - cache: cycles, L1D, L2D and LLC refills, L2D and L3D write-backs;
  - TLB: cycles, L1D TLB refills, DTLB walks.
- A branch-penalty microbenchmark (a branch on a loaded random bit vs a loaded constant) gives p per core for RQ3's cross-check.

#### Energy

- One logging USB-C meter on all boards. Pi 5 PMIC and Nano INA3221 readings are calibrated against it.
- Idle power is measured under the same governor; energy per scene = ($P_\mathrm{run}$ − $P_\mathrm{idle}$) × t.

#### Correctness

Every variant is checked against the NumPy reference:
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

- One tile, one season: The coherent-mask sweep tests sensitivity to cloud fraction at realistic mask correlation.
- Mask choice: SCL vs Cloud Score+ changes which pixels are valid. It does not change kernel cost at a given valid count and mask correlation.
- Compiler: Cross-compiled binaries isolate hardware from compiler. A native build is reported separately, tier 2.
- DRAM evidence: The DRAM-side mechanism is only claimed where a DRAM counter exists.
- Energy: Instruments disagree. The single meter is the reference, and calibration offsets are reported.

## 8. Scope, tiers and schedule (two weeks)

#### Tier 1 (decides verdicts), per platform-cluster

- k-stream, about 70 points:
  - padded sweep over the 11 k values at g = 16 B;
  - the full factorial {pow2, pad} × {prefetch off, on} at (k, g) ∈ {(47, 16), (47, 64), (141, 16), (141, 64), (141, 128)}. This gives every tier-1 kernel configuration, including the fused pad bracket and pow2+pf, a matching ceiling;
  - all at 1 and all threads, plus the three counter groups;
  - the pre-registered pow2 knee sweep (1 thread, cache group).
- int16 network and fused int16 on pow2, pad, pad+pf, blk and pow2+pf × {1, all};
- the RQ4a/b pairs;
- in-core ceilings for these variants;
- the RQ3 ladder (5 variants × 6 inputs, 1 thread) on the A76 clusters;
- RQ5 at $f_\mathrm{lo}$ for all of the above;
- the Pi 5 page-size pair. The 4 KB-page boot repeats:
  - pow2, pad and pad+pf at k ∈ {47, 141}, g = 16 B, with the cache and TLB groups;
  - the knee sweep;
  - the int16-network ladder;
- E2E on the Pi 5.

Budget (v6, with process replication and the pad factorial): about 2 h per boot per cluster including the counter and DVFS passes, so about 6 h per cluster with 3 boots; boots run unattended.

#### Day plan

- Day 1: board checks:
  - PMU events by name;
  - `rockchip_ddr`, or a mainline boot on the Orange Pi;
  - available frequencies;
  - `kernel8.img` on the Pi 5;
  - meter logging;
  - data copied, and `--check` passing on every board.
- Days 2–3: tier-1 k-stream and ceilings on all clusters (first boot).
- Days 4–5: tier-1 kernel runs and prefetch-distance tuning. Tier-1 code frozen by day 5.
- Days 6–9: the second and third boots, the Pi 5 4 KB-page boot, the Orange Pi counter runs, and E2E.
- Days 10–14: analysis and report.

Tier 2 starts only after tier 1 is complete.
- Cut order: tier 2 → the A57 ladder → the third boot. The tier-1 k-stream and RQ5 runs are never cut.
- Main schedule risk: a mainline boot on the Orange Pi 5 Pro.

#### Tier 2

pow2 k sweep and g = 1 KB; float32 layouts; copyin; THP always; K1 and K3 studies; mask sweep; A55/A57 ladder; energy per scene vs frequency; native-compiler build.

#### Deliverables

- a repository: C kernels with NEON and AVX paths, generators, a POSIX-sh run script, NumPy references, tests, analysis;
- results per board;
- a short report that marks each prediction supported, inconclusive or refuted, with CIs and the mechanism table filled in per cluster.

## 9. Related work

- Cache conflicts from page placement and data layout: page coloring (Kessler & Hill, ACM TOCS 1992); padding to remove conflict misses (Rivera & Tseng, PLDI 1998).
- Orbital edge computing: Denby & Lucia (IEEE CAL 2019; ASPLOS 2020); Kodan (ASPLOS 2023).
- On-board benchmarks: ESA OBPMark (Steenari et al., OBDP 2021), GPU4S Bench, Φ-sat-1 (Giuffrida et al., IEEE TGRS 2022).
- Sorting networks: Batcher (AFIPS 1968); SIMD sorting (Chhugani et al., VLDB 2008); separable sorting-network median filters (Adams, TOG 2021).
- Branch-free partitioning: BlockQuicksort (Edelkamp & Weiß, ESA 2016); vqsort (Blacher et al., 2022).
- Roofline: Williams et al. (CACM 2009); cache-aware roofline (Ilic et al., IEEE CAL 2014).
- Fusion and scheduling: Halide (Ragan-Kelley et al., PLDI 2013).
- Domain: Gi\* (Getis & Ord 1992; Ord & Getis 1995); Earth Engine (Gorelick et al. 2017); Sen2Cor (Main-Knorn et al. 2017); Cloud Score+ (Pasquarella et al. 2023).

## Design history

The changes from version to version, with the reasons, are in [docs/design-history.md](docs/design-history.md). Every pre-registered version is also a git tag.
