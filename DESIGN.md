# Design (v6): forty-seven streams

*Why a satellite season-median kernel misses the memory roofline on edge ARM SoCs, and which fix recovers it.*

## 1. Thesis

**The workload.** One growing season of Sentinel-2 imagery is a deep temporal stack: 47 scenes here. The per-pixel temporal median at the heart of a watershed-monitoring pipeline reads every scene for every output pixel.
- Scenes arrive one image at a time, so the natural storage is date-major: one plane per scene.
- At the study size each plane is 2 MiB (int16) or 4 MiB (float32), a power-of-two pitch.
- The median kernel reads 47 concurrent streams. The fused kernel, which reads the B04, B08 and scene-classification (SCL) planes of each scene, reads 141.

**Platform-clusters.** The memory system belongs to the SoC, so every prediction is made per platform-cluster:

| Platform-cluster | Board | Cores | Caches | DRAM |
|---|---|---|---|---|
| Pi5-A76 | Raspberry Pi 5 | 4× A76 | 64 KB L1D, 512 KB L2 per core; 2 MB L3 | 32-bit LPDDR4X |
| RK-A76 | Orange Pi 5 Pro (RK3588S) | 4× A76 | 64 KB L1D, 512 KB L2 per core; 3 MB L3 shared with RK-A55 | 64-bit LPDDR5 |
| RK-A55 | the same RK3588S | 4× A55 | 32 KB L1D, 128 KB L2 per core; the same L3 | the same DRAM |
| Nano-A57 | Jetson Nano 4 GB | 4× A57 | 32 KB L1D; 2 MB L2 | 64-bit LPDDR4 |

Two contrasts carry the attribution:
- same core, different memory: Pi5-A76 vs RK-A76;
- same memory, different core: RK-A76 vs RK-A55.

**The study has two levels.**
- **What limits many-stream reads.** Each mechanism is decided on a k-stream microbenchmark, where compute cannot hide it (RQ1).
- **What each mechanism costs the real kernel.** The layout ladder pow2 → pad → pad+pf → blk splits the date-major kernel's time into steps (RQ2), and DVFS classifies every configuration as memory-, cache- or in-core-bound (RQ5).

**Three predictions.**
1. **Pi5-A76 and RK-A76: the power-of-two penalty.** With 47–141 power-of-two-pitched streams and 16-byte visits, the power-of-two penalty P = BW(pad) / BW(pow2) is the largest mechanism on the Pi 5 with its default 16 KB pages, and it is a cache-set effect.
   - "Largest" means its ratio's CI lies above the CIs of the prefetch ratio and the residual ratio. TLB pressure has no bandwidth ratio in RQ1, so it is ranked only through the kernel ladder.
   - "A cache-set effect" is decided by §2d Rule 1, which splits P into a physical factor and a random-frame factor and attributes the latter to TLB sets or page-offset cache sets (L1D, and at 16 KB pages the L2), each with its own verdict. v6 found on the dev host that P is mostly physical; the boards decide it for the A76.
   - On RK-A76 (4 KB pages), the L2 holds 128 same-offset lines. So L2 aliasing should appear only at k = 141, and the aliasing ratio at k = 47 should be smaller than on the Pi 5.
   - The other mechanisms each get their own test: prefetch coverage/MLP, TLB pressure, and a residual at compulsory traffic consistent with DRAM-side conflicts.
   - In the kernel, the ladder recovers the date-major penalty. Where the blocked kernel is memory-bound, it reaches ≥ 0.85× the STREAM-read ceiling in pixel units.
2. **RK-A55 and Nano-A57: in-core.** The int16 network on the padded layout is in-core-bound.
   - Blocked vs padded is ≤ 1.1×.
   - Narrowing to int16, with bytes held fixed, gives ≥ 1.5×.
3. **Pi 5 end to end: decode dominates.** Inflate plus predictor undo take ≥ 3× the time of the fused blocked int16 median.

**Why aliasing is expected.** At the same pixel offset, every plane maps to the same cache sets.
- How many of those lines can coexist is associativity × 2^(physically indexed set bits above the page offset):

| Cache | Lines that can coexist |
|---|---|
| A76 L2 (512 KB, 8-way) | 128 with 4 KB pages, 32 with 16 KB pages |
| A55 L2 (128 KB, 4-way) | 32 |
| A55 L1D (32 KB, 4-way) | 8, or 4 if bit 12 comes from the virtual address |
| A57 L1D (32 KB, 2-way) | 8 |
| A76 L1D | 4 if it takes index bits 12–13 from the virtual address, at both page sizes; otherwise 16 with 4 KB pages |

- **Pre-registered knees.** Refills per data line should jump once k exceeds a level's capacity in this table. Bandwidth should drop only where the level serving the refetches cannot keep up.
  - **Dev host (x86, Emerald Rapids).** L1D is 48 KB, 12-way, with all index bits inside the 4 KB page offset, so 12 same-offset lines coexist at any page size. L2 is 2 MB, 16-way: about 512 lines with 4 KB pages, but 16 with 2 MB transparent huge pages, because then the planes are physically aligned.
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

**Source pipeline.** The author's Earth Engine codebase computes:
- cloud-masked NDVI per scene, NDVI = normalizedDifference(B8, B4);
- the growing-season median of per-scene NDVI;
- Getis-Ord Gi\* hotspots on season layers (square binary window, r = 3 at 30 m).

The kernels follow its definitions. Known differences:
- the mask: SCL here, Cloud Score+ in Earth Engine;
- Gi\* statistics are taken over the raster, not a watershed polygon;
- Earth Engine's even-count median rule is undocumented. It decides 50.2% of pixels here, and the parity script settles it (§6).

**Motivation, stated conditionally.** Earth Engine's terms forbid use that breaches export-control laws, defined to include US Treasury (OFAC) sanctions [Earth Engine Terms §2.2(c), §14.15]. Iran is under comprehensive US sanctions (31 CFR Part 560).
- Whether a given team there may use Earth Engine is a legal question this study does not answer. If a team cannot, the analysis has to run on local hardware.
- The data still has to be downloaded: about 10–13 GB of compressed imagery per tile-season.
- The study measures what limits commodity boards on the computing part.

**On-board relevance is limited.** SCL comes from ground processing, and a season median is not an on-board workload. Only K1-style per-scene screening with an on-board mask is relevant on board, as Φ-sat-1 did on a Myriad 2 vision processor. The report says this in one paragraph.

## 2. Research questions and decision rules

**Definitions.**
- A cutoff is **met** when the whole bootstrap 95% CI of the ratio lies beyond it. "**Supported**", "**refuted**" and "**inconclusive**" follow from that.
- Two ratios **differ** when their 95% CIs do not overlap. A ratio is **unchanged** when its CI lies inside [0.8, 1.25]. One ratio **exceeds** another when its CI lies wholly above the other's.
- The k = 1 **validity gate** (BW(k = 1, g = 16) / the 16-byte STREAM read within 0.9–1.1) is an instrument check, applied to the point estimate; its CI is reported and flagged when it extends beyond the band.
- **Bootstrap** is hierarchical: resample boots, then processes within boots. Each process contributes the median of its repetitions, because repetitions inside one process share its physical page allocation, which decides set conflicts at 4 KB pages (v6; v5 resampled repetitions, which narrowed the CIs). With 3 boots there are few distinct boot resamples, so per-boot ratios are reported next to every CI.
- A verdict is "**not applicable**" when its RQ5 precondition fails, and "**not tested**" when no configuration qualifies. Either way the measured ratio is reported against the roofline prediction min(C, M)_a / min(C, M)_b.
- Every verdict names its platform-cluster and thread count (1 or all). Pinned runs on the RK3588S keep the other cluster idle at a fixed frequency, because L3 is shared.

**RQ5 is decided first** for every tier-1 configuration. "Memory-, cache- or in-core-bound" elsewhere means RQ5's class.

| # | Question | Decision rule |
|---|---|---|
| RQ1 | **Mechanisms, on the k-stream microbenchmark.** Read bandwidth with k streams (k ∈ {1, 2, 4, 8, 16, 24, 32, 47, 64, 96, 141}), visit size g (16, 64 B; 128 B at k = 141), pitch (pow2 as in the kernel, including per-thread offsets; or padded by 37 lines), software prefetch (off/on), 1 and all threads, and page size (Pi 5 only). Counters: L1D, L2D and LLC refills and write-backs, DTLB refills and walks. Refill counters are calibrated on STREAM read per core first. | Decided per (cluster, k ∈ {47, 141}, threads) at g = 16 B. The 64 and 128 B points are reported only.<br>• **Power-of-two penalty** (v5: "aliasing"): BW(pad) / BW(pow2) ≥ 1.25 and L1D or L2D refills per data line ≥ 1.5× padded: supported; < 1.1 refuted. §2d Rule 1 splits it into a physical factor and a random-frame factor (TLB sets, page-offset cache sets). Pi 5 page-size clause, on L2D refills: the pow2/pad refill ratio under 16 KB pages exceeds that under 4 KB pages.<br>• **Prefetch coverage/MLP:** BW(pad+pf) / BW(pad) ≥ 1.15 supported; < 1.05 refuted.<br>• **TLB pressure:** DTLB refills per KB at k vs k = 1 ≥ 4×, unchanged by padding or prefetch, falling with 16 KB pages on the Pi 5: present. < 2×: absent.<br>• **Residual at compulsory traffic, consistent with DRAM-side conflicts:** BW(pad+pf) / BW(plateau) ≤ 0.85, where the plateau is the highest padded bandwidth at k ≤ 16, taken inside each bootstrap replicate so that picking the best point does not bias the reference upward (v6.1; v6.2 for the replicate rule; v6 used BW(1), but one stream is limited by its own prefetch depth, 11.7 vs 13.2 GB/s at k = 2 on the dev host), with LLC traffic per data line ≤ 1.15× the STREAM calibration ratio: supported; ≥ 0.95 refuted. It must grow from 1 to all threads, and the Pi5-A76 and RK-A76 ratios are compared.<br>• The **knee**, the smallest k from which BW(pad) stays ≤ 0.9 × BW(1), is reported. |
| RQ2 | **Cost in the kernel.** int16 network and fused int16 on pow2 → pad → pad+pf → blk, plus pow2+pf as an order check. | Each step ratio is reported with its CI, as a decomposition of date-major time into aliasing, prefetch/MLP, TLB/DRAM residual and in-core time (one figure per cluster). A step is judged unless RQ5 classes its starting layout in-core-bound. If RQ5 is uninformative for it, the step is judged when the measured rate is ≤ 0.8 × C. **Thesis 1 kernel clause:** where RQ5 classes blk memory-bound, blk ≥ 0.85 × M_STREAM is supported and < 0.7 refuted. **Thesis 2:** on A55/A57, int16 network blk vs pad ≤ 1.1× supported, ≥ 1.25× refuted. |
| RQ3 | **Ladder: branches → algorithm → SIMD** (same blocked float32 stack, 1 thread). Variants: Wirth (reported baseline); quickselect with branches; the same quickselect with conditional selects; scalar network; SIMD network. Both quickselects use one Lomuto partition and one order-independent pivot (median of 3 at hashed positions), so they differ only in branch vs select. Inputs: real order, valid values shuffled in 25/50/75/100% of valid positions (mask fixed), and sorted. | (a) Select ≥ 1.3× faster than branch on real order (refuted < 1.1×). (b) Branch variant ≥ 10% faster on real than fully shuffled (refuted < 3%), counted only if instructions per pixel differ ≤ 3%; it then tests predictability alone. (c) Misprediction stall share on real order ≥ 30% (refuted < 15%), fully shuffled as the bound. The share is p × mispredicts / cycles. Precondition: the hashed pivot makes the work equal across inputs (comparisons and swaps per pixel within 3%, from an instrumented, untimed run). p is then fitted from cycles ≈ K + p·mispredicts over the six inputs, leaving four residual degrees of freedom to check the model, and cross-checked against a branch-penalty microbenchmark. Sorted input is the most predictable input at equal work, which anchors the fit. A76 clusters decide; A55 and A57 are reported. |
| RQ4a | **Fusion.** Fused int16 vs unfused (K1 writes an int16 stack, then the int16 network), both blocked. | Judged only where both are memory-bound: fused ≥ 1.25× faster (refuted < 1.1×). With a DRAM-side byte source, also ≥ 1.6× fewer DRAM bytes; elsewhere the bytes clause is not tested. Compulsory traffic: 4.25 vs 8.25 B per pixel-date, 1.94× (2.41× counting write-allocate). |
| RQ4b | **Narrowing, bytes fixed.** int16 network vs a float32 network reading the same int16 stack and converting in registers. | In-core class if the int16 variant is in-core-bound: ≥ 1.5× supported, < 1.2× refuted. Memory class if the float32 variant is memory-bound: ≤ 1.15× expected. Otherwise mixed, reported. |
| RQ5 | **Boundedness by DVFS.** | s = ln(t_lo / t_hi) / ln(f_hi / f_lo); σ = (s − s_m) / (s_c − s_m), with s_m from the matching memory ceiling (k-stream point at the same k, g, pitch, prefetch and threads) and s_c from the in-core ceiling at the same two frequencies.<br>• Informative only if s_c − s_m ≥ 0.4 (CI); otherwise uninformative.<br>• Memory-bound: σ CI inside [−∞, 0.25].<br>• In-core-bound: σ CI inside [0.75, ∞], unless L1D refills per pixel-date are ≥ 1.5× compulsory lines, scaled by the per-core STREAM refill calibration. That makes it cache-bound, since L2-served misses also scale with clock.<br>• Otherwise mixed.<br>• f_lo is the lowest available frequency ≥ f_hi / 2.5. If f_hi / f_lo < 1.4 the test is weak.<br>• The DRAM clock is logged at both frequencies (devfreq, `rockchip_ddr` cycles, Tegra EMC rate), so CPU-EMC coupling is visible. |
| RQ6 | **Decode share, end to end** (Pi 5, all threads, warm page cache). | libdeflate inflate + predictor undo ≥ 3× the fused blocked int16 median: supported; ≤ 1.5× refuted. zlib is reported alongside. Cold-cache read time is reported, with the storage device named. |
| K1 | **Is the vector divide the K1 bound?** | On A55/A57, reciprocal + Newton ≥ 1.3× faster than IEEE divide (refuted < 1.1×); on A76, ≤ 1.15×. The fused kernels use the IEEE vector divide (FDIV), 47 per pixel, which can set the fused in-core limit on A55/A57. |

**Mechanism signatures (k-stream, RQ1):**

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

**Design.** k-stream at g = 16 B, 1 thread, k ∈ {1, 8, 16, 24, 32, 47, 64, 96, 141}, pitch = 2 MiB + n lines for n ∈ {0, 1, 8, 32, 37, 64, 65}, 8 processes per point, every cluster and both Pi 5 page sizes.
- n = 1 and 65 move plane i by i lines: every L1D set index differs, so cache-set aliasing goes away. The virtual page number moves by ⌊i/64⌋ pages for n = 1, so for k ≤ 64 the low page-number bits stay equal and TLB sets keep aliasing; for n = 65 they also move.
- n = 64 moves plane i by exactly i pages: the page offset is unchanged, so a cache indexed within the 4 KB page offset (the x86 L1D, the A55/A57 L1D for bits below 12) still aliases, while TLB sets spread.
- n = 8 and 32 leave 8 and 2 distinct L1D set groups: aliasing returns once k/8 or k/2 exceeds the associativity.
- n = 37 spreads both (the v5 pad).
- Every cluster's expected per-level misses for each n will come from a trace-driven simulation (`tools/cachesim.c`), committed before any board run.

**Statistic.** The recovery fraction f_n = (BW(n) − BW(0)) / (BW(37) − BW(0)) per (cluster, k), with a bootstrap CI. It is evaluated only where the pow2 aliasing ratio BW(37)/BW(0) has its CI above 1.25.
- **TLB-set dominant:** f_64 exceeds f_1 (CIs disjoint) at k ∈ {24, 32, 47, 64}.
- **Cache-set dominant:** f_1 exceeds f_64 at those k.
- Otherwise unresolved. f_65 should be unchanged from 1 (CI inside [0.8, 1.25]) in every case; if it is not, the pad changes something this model does not include.

**Disclosure.** The rule above names only "TLB-set dominant", "cache-set dominant" and "unresolved". The result that refuted the dev-host prediction, both pads recovering more than half the gap, fits none of them, so the analysis added a fourth outcome, "neither: f_1 and f_64 both have their CI above 0.5", after the data came in. The refutation of the prediction (f_64 does not exceed f_1) follows from the rule as written; the "neither" label does not.

**Dev-host prediction (x86 Emerald Rapids, 4 KB pages, THP never).** The pow2 penalty comes from the set-associative structures behind the L1D, not from L1D aliasing itself:
- 4 KB pages: the second-level TLB (2048 entries, reported 16-way) holds at most 16 of the k same-set pages, matching the measured gap opening between k = 16 and 24. So **f_64 exceeds f_1 at k ∈ {24, 32, 47, 64} (TLB-set dominant).**
- 2 MB pages (THP always): the 2 MB page numbers of the planes are consecutive, so TLB sets do not collide, while physically aligned planes collide in L2 sets. A 64-line pad moves bits 12–16 and spreads L2 sets but not L1D sets. So **f_64 ≥ 0.5 (CI) at k ≥ 24** if L1D aliasing alone costs little.
- The x86 L1D has 12 ways, so if L1D refetches from L2 were costly the gap would open above k = 12; v5's knee test found it within 1.1 up to k = 16.

### 2c. Physical layout (v6; added after the dev-host pad results)

**Why.** On the dev host the pad factorial refuted the §2b prediction in an unexpected way: every pad, including 1 line (TLB sets still collide) and 64 lines (L1D sets still collide), recovered most of the power-of-two penalty. Neither virtually indexed structure explains it. A physically indexed one could, if the planes' physical addresses keep their virtual spacing. Linux's page allocator often returns physically contiguous runs for memory touched in order (70–99% of consecutive pages on the dev host), so a power-of-two virtual pitch can also be a power-of-two physical distance.

**Design.** The same k-stream points with the pages first-touched in a random order (`--touch shuffle`): the virtual addresses, and so the VIPT L1D sets and the TLB sets, are unchanged, while the kernel assigns frames in touch order and physical colors scatter. 1 thread, g = 16 B, k ∈ {1, 16, 24, 32, 47, 64, 96, 141}, pads {0, 1, 37, 64}, 8 processes; the ordered-touch counterpart is the §2b data. Every k-stream record now carries the measured physical layout (share of consecutive pages that are physically consecutive, and the L2 page-color load of the k planes) read from `/proc/self/pagemap`.

**Rule.** Where the ordered-touch gap BW(37)/BW(0) has its CI above 1.25, q = gap(shuffled) / gap(ordered):
- **physical** if q's CI lies below 0.8;
- **virtual** if q is unchanged (CI inside [0.8, 1.25]);
- otherwise partly physical or unresolved.

**Status.** A 3-process check before this section was written already showed the gap at k = 47 falling from 1.7–4.2× to about 1.0× under shuffled touch, so the dev-host run is a replication, not a test written in advance. On the boards it is a test: the model in §5 assumes random frames, which is the shuffled condition, and the boards' L2D/LLC refill counters and (on the RK3588S) DRAM counters can name the physically indexed structure, which the dev host cannot.

### 2d. Splitting the penalty, the physical structure, and model agreement (v6.1, revised in v6.2; written before the runs it decides)

**Terms.** The **power-of-two penalty** is P(k) = BW(pad 37) / BW(pow2) on the k-stream at 1 thread and g = 16 B. Earlier versions called it "aliasing". The dev-host data show it has more than one cause, so v6.1 splits it into three effects and gives each its own verdict. The §2b and §2c verdicts already reported stand as written.

**What was known when this was written.** The first shuffled-touch run (pads 0, 1, 37 and 64 only; not interleaved with ordered touch) showed P ≈ 1.6 at k = 141 under shuffled touch, with f_1 ≈ 1 and f_64 ≈ 0. Rule 1 on the dev host is therefore partly a replication. Pads 8, 32 and 65 under shuffled touch, the interleaved design and pad 2048 have not been run. Every board run is a test. One exception was missed in v6.1 and is disclosed in v6.2: Rule 3 at 2 MB pages reads the pads-section data of the THP campaign from 12:18–12:29, which existed before this section was written (13:19). That verdict is therefore not a pre-registered test.

**Data.** The phys section now runs both touch orders in one randomized list, so their processes alternate and drift hits both equally: k ∈ {1, 16, 24, 32, 47, 64, 141}, pads {0, 1, 8, 32, 37, 64, 65}, 8 processes per order. On the boards the same list also runs with the cache and TLB counter groups (3 processes each). The kernels gain a shuffled-touch pow2 rung (int16 network and fused int16, both thread counts and both RQ5 frequencies), and every kernel record carries its measured contiguity. The physical share of the kernel's pow2 step is computed only from campaigns that ran both touch orders interleaved, and it is reported with the contiguity of each layout, because ordered-touch contiguity depends on what the process allocated before. RQ5 reports how many date-major configurations its contiguity gate leaves unclassified.

**Rule 1: the physical factor and the random-frame factor, per cluster and k ∈ {24, 32, 47, 64, 141}** (v6.2). Write P_o and P_s for the penalty under ordered and shuffled touch. P_o = (P_o / P_s) × P_s: a physical factor P_o / P_s times the random-frame factor P_s, which is what remains when frames are random.
- **Physical effect** (a physically indexed structure fed by contiguous frames): present if q = P_s / P_o has its CI below 0.8; absent if q is unchanged; partial otherwise. This is the §2c statistic.
- **Random-frame factor.** It holds whatever does not depend on frame contiguity: TLB sets, and cache sets indexed inside the page offset. That includes a physically indexed cache whose set index lies mostly inside the page: the A76 L2 at 16 KB pages takes only bits 14–15 from the frame, so 47 planes share 4 colors × 8 ways = 32 lines even with random frames. P_s is attributed as follows:
  - all effects absent if P_s has its CI below 1.1; inconclusive between 1.1 and 1.25;
  - if P_s has its CI above 1.25, the shuffled-touch recovery fractions of pad 1 and of the **one-page pad** (64 lines at 4 KB pages, 256 at 16 KB pages; it moves whole pages and keeps every plane at the same page offset) split it: **TLB-set effect** if f_page exceeds f_1; **page-offset cache-set effect** if f_1 exceeds f_page; unresolved otherwise. v6.1 used pad 64 at every page size, which at 16 KB pages is a quarter page and moves L1D and L2 index bits 12–13.
  - Counter clauses under shuffled touch, on the boards: DTLB walks per KB, pow2 / pad 37, ≥ 4× for the TLB-set effect; L1D refills per data line ≥ 1.5× for the page-offset L1D effect. Without counters a verdict reads "by bandwidth only".
  - **Page-offset L2 set conflicts** are reported beside that split: present if L2D refills per data line under shuffled touch, pow2 / pad 37, have their CI above 1.5.
- **Larger factor at each k:** the physical factor or the random-frame factor, whichever has its CI wholly above the other's; otherwise neither is ranked first. This replaces the single "aliasing" entry in RQ1's ranking; the power-of-two penalty as a whole is still ranked against prefetch and the residual.

**Rule 2: which physical structure.**
- **Dev host** (no counters; THP always, so the low 21 address bits are physical): k ∈ {16, 24, 32, 47, 64, 141}, pads {0, 37, 2048}, 8 processes, 1 thread. A pad of 2048 lines (128 KiB) moves plane i by i × 2^17 bytes. It keeps every set index below bit 17 aliased, which covers the L1D and the 2048-set L2, and it moves the bits above 17 that the LLC slice hash and the DRAM mapping use. §2b's f_64 ≥ 0.5 at 2 MB pages already excludes the L1D. Where the 2 MB-page penalty has its CI above 1.25: **L2 sets** if f_2048 has its CI below 0.25 and §2b's f_64 at 2 MB pages has its CI above 0.5 at the same k (v6.2: checked per k, not assumed); **LLC or DRAM side** if f_2048 is above 0.75; mixed otherwise. "L2 sets" means a structure indexed only by bits 6–16 other than the L1D; that it is the L2 rests on the penalty's rise past the L2's 16 ways and on the model's L2 prediction, not on this test alone. On a VM this holds only if the host backs guest memory with pages of at least 2 MB.
- **Boards** (counters; 4 KB or 16 KB pages): at k ∈ {47, 141}, pow2, wherever Rule 1 finds a physical effect (present or partial). On the A57, whose L2 is the last level, the L3 step is skipped and the DRAM step uses L2 refills:
  - **L2 sets** if L2D refills per data line, ordered / shuffled, have their CI above 1.5;
  - else **L3 sets** if L3D refills per data line, ordered / shuffled, have their CI above 1.5;
  - else **DRAM side** if L3D refills per data line are within 1.15× the STREAM calibration at both touch orders; on the RK3588S, `rockchip_ddr` bytes per data line are reported at both orders;
  - unresolved otherwise.

**Rule 3: model agreement.** The model (`tools/cachesim.c`, predictions committed in `docs/predictions/predictions.csv` before any board run) assumes random frames. That is the shuffled-touch condition at 4 KB and 16 KB pages. At 2 MB pages the frame order cannot change bits below 21, so the ordered (pads-section) data are used. For each cluster, page size and model variant, every comparison below that the data decide counts as agree or disagree:
- (a) **Refill ratios.** For L1D and L2D at each k with counters: the measured pow2 / pad 37 ratio of refills per data line agrees if it is within a factor of 1.5 of the predicted ratio of misses per line.
- (b) **Walk class.** At each k with TLB counters: walks per KB, pow2 / pad 37, are high if ≥ 4× and low if < 2×; it agrees if the class matches the predicted class. A measurement between 2× and 4× is not counted.
- (c) **Knee.** The model's knee is the smallest k from which its pow2 / pad 37 ratio at some level (L1, L2 or L3 misses per line, or walks per KB) stays ≥ 1.5. Where counters exist at three or more k, the measured knee uses the same definition on the measured refill and walk ratios (v6.2), so like is compared with like; without counters it is the smallest k from which P stays ≥ 1.25. Point estimates; it agrees if the two are within one step of the measured k grid.
- (d) **Sign of each pad.** For n ∈ {1, 8, 32, 64, 65}, at each k where P has its CI above 1.25: the model predicts recovery if pad n removes at least half the pow2 excess, (m_0 − m_n) / (m_0 − m_37) ≥ 0.5, at every level where m_0 / m_37 ≥ 1.5, and no recovery otherwise. The measurement shows recovery if f_n has its CI above 0.5 and none if below; a CI straddling 0.5 is not counted.
- **Verdict per variant:** agrees if ≥ 80% of counted comparisons agree; disagrees if < 50%; partial otherwise; not tested with fewer than 5 counted comparisons. Where two variants are simulated (the x86 DTLB ways, the A76 and A55 L1D index bits), one is preferred only if its share is ≥ 20 points higher.

### 2e. Which structure at 4 KB pages: constructed physical layouts (v6.3; dev host; written before the runs it decides)

**Why.** At 4 KB pages, ordered touch gives P ≈ 3 at k = 47, yet the planes' guest-visible L2 page colors are as spread as with random frames: the busiest color holds 11% of the planes ordered and 9% shuffled. Two explanations remain. (a) The planes crowd some structure through address bits the color measure does not capture, for instance because the host maps guest pages differently than the guest sees. (b) Persistence: with contiguous runs, planes that collide keep colliding for the length of a run, while random frames re-draw collisions at every page.

**Method.** `tools/framebench.c` keeps the k-stream's virtual layout and chooses the frame behind every 4 KB page: it faults a pool of 2 MB transparent huge pages (physically contiguous and 2 MB-aligned) and moves pages or runs out of it with `mremap`, which keeps the frame and changes only the virtual address. pagemap confirms each layout. Modes:
- `ordered`, `shuffled`: plain allocation with ordered or random first touch, the anchors from §2c;
- `rand`: random pool frames;
- `run4`, `run16`, `run64`: runs of 4, 16 or 64 contiguous frames with random start colors;
- `crowd`: page j of every plane in L2 color j mod 32 (bits 12–16 equal), not contiguous;
- `align`: page j of every plane at offset j of a 2 MB block (bits 12–20 equal), not contiguous;
- `block`: each plane one whole 2 MB block (bits 0–20 equal, as with 2 MB pages, but mapped with 4 KB pages).

k ∈ {47, 141}, pads {0, 37}, 1 thread, footprint ≥ 1040 MiB, 6 processes per mode in one randomized list.

**Statistic.** P(mode) = BW(pad 37) / BW(pow2); k = 47 decides, 141 is reported.

**Rules.**
- **Validity:** P(ordered) has its CI above 2 and P(shuffled) below 1.25, or the test is void.
- **Color crowding suffices** if P(crowd) has its CI above 1.5. **Persistence suffices** if P(run64) has its CI above 1.5 (its colors are random by construction).
- **Bits 17–20 add** if P(align) exceeds P(crowd); they do not if P(align) / P(crowd) is unchanged; unresolved otherwise. **Contiguity adds to alignment** by the same test on P(block) and P(align).
- **The ordered-touch structure:**
  - "run persistence" if persistence suffices and P(run64) and P(ordered) have overlapping CIs;
  - "color crowding" if crowding suffices and P(run64) has its CI below 1.25. Then ordered touch needs crowding that the guest-visible colors do not show, which points at the host's mapping;
  - "neither" if P(crowd) and P(run64) both have CIs below 1.25;
  - "mixed" otherwise.
- P against run length (1, 4, 16, 64, then ordered) is reported as a dose-response.

**Caveat.** As in §2c, the frames are guest-physical. The boards repeat this section on 4 KB-page kernels (RK3588S, Nano), where the counters can also name the structure.

## 3. Data and kernels

**Data semantics.**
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
- **pad+pf:** pad with software prefetch (PRFM). The distance is tuned once per platform-cluster, and the k-stream benchmark uses the same distance for its matching ceiling.
- **pow2+pf:** an order check on the ladder.
- **blk+pf:** blocked with the same software prefetch. Added after the dev-host dry run, where blocked was slower than pad+pf; reported, not a verdict.
- **blk:** date-blocked, [P/64][T][64], one contiguous stream.
- Optional, tier 2: **copyin**, which strip-mines each 256-pixel strip of all dates into an L1 buffer, the g = 1 KB case.

*Fused raw layouts:*
- **pow2 and pad:** 64-pixel groups along a row. For each scene, a group reads 128 B of B04, 128 B of B08 and 32 B of SCL. Each SCL row is read for both 10 m rows it serves: +0.25 B/px if the second read misses.
  - That is 94 streams at 128-byte visits plus 47 at 32-byte visits.
  - Its memory ceiling is bracketed by the k = 141 points at g = 64 and 128 B, an approximation stated with the result.
- **blk:** 2 × 32-pixel blocks, each date's B04 (64 × u16), B08 (64 × u16) and SCL (16 × u8) interleaved in one array. That is one stream at exactly the compulsory 4.25 B per pixel-date.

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
- q = round-half-even(float32(NDVI) × 10⁴); invalid → INT16_MAX.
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
- **Memory ceiling M:** bandwidth / compulsory bytes per pixel. The bandwidth is the k-stream point matching the variant's (k, g, pitch, prefetch, threads); the STREAM-read line is drawn too.
- **Both bounds reported:** full overlap min(C, M) and no overlap 1/(1/C + 1/M). The in-order A55 overlaps poorly.
- **Classification:** by RQ5, never by the plot.
- **Byte convention:** no write-allocate, for roofs and kernels alike.

**Ceilings, per platform-cluster, 1 thread and all:**
- STREAM read/copy/triad;
- k-stream read;
- fp32 and int16 min/max throughput, scalar compare/select, fp32 divide and add.

The k-stream loop keeps instructions per byte nearly constant across k: one generated straight-line loop per (k, g, prefetch), with the compiler held to the round order and to one running pointer (`tools/gen_kstream.py`). `tools/kstream_ipb.py` measures instructions per byte from each build's disassembly (v6 dev-host build: 0.126–0.139 at g = 16 B for every k on x86, 0.189–0.213 on the ARM builds). Buffers are 2 MiB-aligned, so a 64-byte visit is one line. The footprint at every k is at least max(512 MiB, 4 × LLC). The loop is valid only if BW(k = 1, g = 16 B) is within 10% of the 16-byte STREAM read, both ways; every RQ1 verdict at a thread count where this fails is "invalid".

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
- **Runs per configuration** (v6: replicated across processes, in a new random order for every process):
  - timing: 5 processes × (2 warm-ups, then 2 runs of ≥ 1 s);
  - k-stream: 8 processes × 2 repetitions of ≥ 0.5 s per point; counter passes 3 processes;
  - energy: 5 runs of ≥ 20 s.
  - Tier-1 configurations repeat over 3 boots. Bootstrap 95% CIs on every ratio.

**Counters (arm64).**
- Raw retired branch events (BR_RETIRED, BR_MIS_PRED_RETIRED) where the core implements them; otherwise the speculative events, named as such.
- Events are resolved by name against the PMU that owns the pinned CPU.
- They run in fixed groups that fit the six programmable counters, so nothing is multiplexed. Each group is a separate 3-run pass, budgeted in tier 1:
  - branch: cycles, instructions, branches, mispredicts;
  - cache: cycles, L1D, L2D and LLC refills, L2D and L3D write-backs;
  - TLB: cycles, L1D TLB refills, DTLB walks.
- A branch-penalty microbenchmark (a branch on a loaded random bit vs a loaded constant) gives p per core for RQ3's cross-check.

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
- k-stream, about 70 points:
  - padded sweep over the 11 k values at g = 16 B;
  - the full factorial {pow2, pad} × {prefetch off, on} at (k, g) ∈ {(47, 16), (47, 64), (141, 16), (141, 64), (141, 128)}. This gives every tier-1 kernel configuration, including the fused pad bracket and pow2+pf, a matching ceiling;
  - all at 1 and all threads, plus the three counter groups;
  - the pre-registered pow2 knee sweep (1 thread, cache group).
- int16 network and fused int16 on pow2, pad, pad+pf, blk and pow2+pf × {1, all};
- the RQ4a/b pairs;
- in-core ceilings for these variants;
- the RQ3 ladder (5 variants × 6 inputs, 1 thread) on the A76 clusters;
- RQ5 at f_lo for all of the above;
- the Pi 5 page-size pair. The 4 KB-page boot repeats:
  - pow2, pad and pad+pf at k ∈ {47, 141}, g = 16 B, with the cache and TLB groups;
  - the knee sweep;
  - the int16-network ladder;
- E2E on the Pi 5.

Budget (v6, with process replication and the pad factorial): about 2 h per boot per cluster including the counter and DVFS passes, so about 6 h per cluster with 3 boots; boots run unattended.

**Day plan.**
- **Day 1:** board checks:
  - PMU events by name;
  - `rockchip_ddr`, or a mainline boot on the Orange Pi;
  - available frequencies;
  - `kernel8.img` on the Pi 5;
  - meter logging;
  - data copied, and `--check` passing on every board.
- **Days 2–3:** tier-1 k-stream and ceilings on all clusters (first boot).
- **Days 4–5:** tier-1 kernel runs and prefetch-distance tuning. Tier-1 code frozen by day 5.
- **Days 6–9:** the second and third boots, the Pi 5 4 KB-page boot, the Orange Pi counter runs, and E2E.
- **Days 10–14:** analysis and report.

Tier 2 starts only after tier 1 is complete.
- **Cut order:** tier 2 → the A57 ladder → the third boot. The tier-1 k-stream and RQ5 runs are never cut.
- **Main schedule risk:** a mainline boot on the Orange Pi 5 Pro.

**Tier 2:** pow2 k sweep and g = 1 KB; float32 layouts; copyin; THP always; K1 and K3 studies; mask sweep; A55/A57 ladder; energy per scene vs frequency; native-compiler build.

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

## Changes from v5 (after a review of the built study)

1. **TLB-set aliasing** separated from cache-set aliasing: a corrected mechanism table and the pad factorial (§2b), with a dev-host prediction committed before the pad runs (tag `prereg-devhost-pads`).
2. **Trace-driven cache/TLB model** (`tools/cachesim.c`, `tools/predict.py`): predicted refills and page walks per line for every cluster, pow2 and every pad, both page sizes; committed before any board run (`docs/predictions/`).
3. **Replication at the process level:** 8 processes per k-stream point and 5 per kernel configuration, in random order; the bootstrap resamples processes, not repetitions.
4. **k-stream instrument:** generated straight-line loops with near-constant instructions per byte (measured per build); 2 MiB-aligned buffers (plain `malloc` returned 16 mod 64, so 64-byte visits spanned two lines); footprint ≥ 4 × LLC at every k; the k = 1 validity check is two-sided and gates every RQ1 verdict.
5. **Analysis implements every rule:** RQ5 σ classes, all counter clauses, the ranking, theses 1 and 2, K1, the contrasts, per-boot ratios, energy per scene; `tests/test_analyze.py` checks them on synthetic runs with known answers.
6. **Runner:** a 4 KB-page Pi 5 boot is its own cluster (`pi5-a76-p4k`); the prefetch distance is tuned only on request and stored; analysis keys include the prefetch distance and exclude tuning runs; `--check` runs on every board first; idle DRAM traffic is counted for subtraction.
7. **Thread pool:** persistent workers, so kernels that dispatch many short passes (unfused: 48 per call) no longer pay thread creation per pass; counted runs keep per-call threads, which perf's inherited counters require.
8. **Physical layout as a factor (§2c):** shuffled first touch, and the measured physical layout in every k-stream record. Added after the dev-host pad results refuted both virtual explanations.
9. **v6.1 (after the second review of the built study):** the power-of-two penalty split into a physical and two virtual effects with their own verdicts, a rule naming the physical structure, and a rule scoring the model against the data (§2d); both touch orders interleaved in one list; a shuffled-touch kernel rung and contiguity in every kernel record, with RQ5 comparing two frequencies only at matching contiguity; the residual measured against the padded plateau; the validity gate's convention stated; Pi 5 firmware throttling read before and after every run.
10. **v6.2 (after the third review):** Rule 1 names P_s the random-frame factor, uses the one-page pad (256 lines at 16 KB pages) for the TLB-set test, and adds the page-offset L2 clause, so a Pi 5 L2 conflict that random frames keep is not filed as virtual; a 16 KB-page synthetic case tests it. Rule 2 checks the L1D exclusion per k. Rule 3 takes the measured knee from counters where they exist. The residual plateau is taken inside each bootstrap replicate. The physical share uses interleaved campaigns only. The pre-registration status of the 2 MB-page model verdict is corrected.
11. **v6.3:** §2e, constructed physical layouts (`tools/framebench.c`), to name the structure behind the 4 KB ordered-touch penalty on the dev host.

## Changes from v4 (reviewer approved v4; minor items applied)

1. RQ3 p-fit is cycles ≈ K + p·mispredicts, with equal work as a precondition; sorted is an equal-work anchor.
2. Tier-1 k-stream is a full {pow2, pad} × {prefetch off, on} factorial at the five (k, g) points, so every kernel configuration has a matching ceiling.
3. RQ1 decided at g = 16 B.
4. Ranking rule for "largest mechanism"; TLB ranked only through the ladder.
5. RQ2 precondition: judge unless in-core-bound; if RQ5 is uninformative, judge when the rate is ≤ 0.8 × C.
6. Cache-bound rule calibrated by the STREAM refill ratio.
7. L3D write-backs added to the cache group; the 4 KB-page repeat list is named.
8. "Unchanged" and "exceeds" defined; per-boot ratios reported.
9. A55 VIPT caveat.
10. Text fixes, plus the RK-A76 prediction at 4 KB pages.
11. Pre-registered aliasing knees with a pow2 sweep (the reviewer's highest-leverage suggestion).

## Changes from v3

**Major items**

1. **RQ3 (MAJOR 1):**
   - both quickselects use one Lomuto partition and one hashed median-of-3 pivot, so they differ only in branch vs select; Wirth is kept as a reported baseline;
   - (b) counts only if instructions per pixel differ ≤ 3%;
   - partial shuffles at 25/50/75%;
   - swaps as a regressor, so the p-fit has three residual degrees of freedom;
   - a branch-penalty microbenchmark cross-checks p;
   - comparisons and swaps per pixel come from an instrumented, untimed run.
2. **Conditional verdicts (MAJOR 2):**
   - the thesis 1 kernel clause applies only where blk is memory-bound;
   - RQ2 steps are judged only from memory-, cache- or mixed-bound starting layouts;
   - class rules for RQ4a (both memory-bound) and RQ4b (by variant);
   - "not applicable" and "not tested" defined, with the roofline-predicted ratio always reported;
   - "met", "differ" and the hierarchical bootstrap defined.
3. **Mechanisms (MAJOR 3, and the highest-leverage change):**
   - mechanisms are decided on the k-stream microbenchmark (RQ1), and the kernel ladder measures their cost (RQ2) as a decomposition with pow2+pf as an order check;
   - padded k sweep in tier 1;
   - a TLB-pressure row;
   - "prefetch coverage/MLP";
   - the DRAM row reworded as a residual at compulsory traffic, one-sided against the per-core STREAM refill calibration;
   - a k-stream + PRFM ceiling at the kernel's distance;
   - page size marked n/a off the Pi 5.

**Minor items**

1. RQ5 guards: s_c − s_m ≥ 0.4, the CI inside its band, the other RK cluster idle, the DRAM clock logged at f_lo.
2. Page-size clause tested on L2D refills.
3. Fused-kernel stream approximation stated, with g = 128 B added at k = 141.
4. Fused-kernel divide named; thesis 2 names its kernel.
5. Prefetch distance tuned per platform-cluster.
6. RQ1 decided per (k, threads) cell.
7. Fixed counter groups, no multiplexing, budgeted.
8. Offset evidence: window vegetation → window water → tile-wide overview. All 9 flag-false scenes are decided by pixels; the 7 with no evidence have no valid pixel in the study block.
9. Day plan with cut order.

## Changes from v2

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
