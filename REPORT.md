# Report: status and first results

**Where it stands.** The study is built, checked, and dry-run end to end on an x86 development VM. The four ARM board runs that decide the verdicts have not happened yet.
- Every kernel matches a NumPy reference: bit for bit on integer paths, within stated tolerances on float paths. This holds natively and, for the three ARM builds, under emulation.
- The analysis implements every decision rule in `DESIGN.md`, and a synthetic-data test checks each rule against a known answer.
- A trace-driven cache/TLB model has predicted, for every board, the counters the runs will measure. The predictions are committed and tagged, so the board results can be checked against them.

**What the development VM shows** (x86, 1 thread, 16-byte visits, 1 GB footprint, 8 processes per point; 95% bootstrap CIs):
1. **A power-of-two plane pitch cuts read bandwidth 3.1× at 47 streams and 5.3× at 141.**
   - The ratios are 3.07 [2.86, 3.23] and 5.34 [4.93, 5.81].
   - The bandwidths behind them: 4.2 vs 13.0 GB/s, and 2.0 vs 10.6 GB/s.
   - Padding each plane by 37 cache lines removes the loss.
2. **The cause is the physical layout of memory, not the virtual one.**
   - *Physical layout* here means which physical page frames back the buffer; the *virtual layout* is the addresses the program uses.
   - First test: the same virtual addresses, with the pages first-touched in random order, which scatters the physical frames. The 47-stream penalty falls from 2.99× to 1.07× (ratio 0.36 [0.32, 0.38]).
   - Second test: a pad factorial. A 1-line pad keeps the TLB sets colliding, and a 64-line pad keeps the L1D sets colliding. Each still recovers about 90% of the gap. That rules out both virtually indexed explanations, including my pre-registered TLB prediction.
3. **Linux's page allocator creates the problem.** When a buffer's pages are touched in order, 87% of consecutive pages are physically consecutive. The virtual power-of-two spacing then survives into physical addresses. Which physically indexed structure pays for it the VM cannot show, because it has no counters. The boards can.
4. **2 MB pages make the penalty larger:** 4.08× at 47 streams vs 3.07× with 4 KB pages (ratio 1.33 [1.24, 1.46]). Padded bandwidth does not move.
5. **End to end, decompression dominates:**
   - libdeflate inflate plus predictor undo take 9.4× as long as the fused median kernel (CI [7.9, 12.0]); with zlib, 19.9×;
   - the median takes 33 ms of a 400 ms pipeline.

`docs/devhost-summary.md` has every number with its CI. `DESIGN.md` has the hypotheses and rules, and `docs/predictions/` has the model's predictions.

## Terms

- **Stream:** one sequential read through one date plane. The median reads 47 planes per pixel (one per scene); the fused kernel reads 141 (three bands per scene).
- **pow2 / pad n:** plane pitch exactly 2 MiB (a power of two), or 2 MiB plus n cache lines of 64 bytes. "pad" alone means n = 37.
- **Gap:** BW(pad 37) / BW(pow2), the bandwidth lost to the power-of-two pitch.
- **k-stream benchmark:** reads k planes round-robin, 16 bytes per visit (one NEON vector), as the median kernel does on ARM.
- **Recovery fraction f_n:** (BW(pad n) − BW(pow2)) / (BW(pad 37) − BW(pow2)), the share of the gap a pad of n lines recovers.
- **Process replication:** each point runs in 8 separate processes in random order. Repetitions inside one process share its memory allocation, so CIs resample processes, not repetitions.
- **CI:** 95% bootstrap confidence interval over boots, then processes.

## Correctness

| Check | Result |
|---|---|
| Native x86 (AVX-512, GCC 13), every kernel × variant × layout vs the NumPy reference | 52/52 (quick suite, v6 binaries) |
| NEON builds (A76, A55, A57) under qemu-aarch64 | 55/55 each on the v5 binaries; v6 quick suite in `docs/emulated/` |
| End-to-end decode of the 141 compressed COG tiles | bit-identical to the rasterio-decoded stack on all four targets |
| Integer paths (int16 NDVI, int16 median, layouts) | bit-exact |
| Float paths | bit-exact, except two: the reciprocal NDVI path (allowed 2×10⁻⁶, observed 1.2×10⁻⁷) and Gi\* (allowed \|Δz\| ≤ 10⁻³ with ≥ 99.99% agreement on \|z\| > 1.96; observed ≤ 3×10⁻⁴ and ≥ 99.9999%) |
| Every generated k-stream loop reads exactly its streams' bytes (`tests/kstream_check.c`) | 216/216 on x86 and on the three ARM builds |
| Decision rules on synthetic runs with known answers (`tests/test_analyze.py`) | all pass |
| Disassembly of the scalar RQ3 kernels (`make check-asm`) | the branchy kernel keeps its data-dependent branch, the branch-free one has none, and the scalar network has no vector instructions |

## The instrument

The bandwidth harness was rebuilt after a review of the first build. Each change removes an artifact that could have produced a plausible but wrong number.
- **Alignment.** Every buffer is now 2 MiB-aligned. Plain `malloc` returned addresses 16 bytes past a cache-line boundary, so every 64-byte visit touched two lines.
- **Constant instructions per byte.** Each (k, visit size, prefetch) combination runs a generated straight-line loop. Compiler barriers keep the 16-byte round order: without them GCC merged rounds into 64-byte visits, which hides the very reuse the benchmark measures.
  - Instructions per byte at 16-byte visits vary only 0.126–0.139 across all k on x86, and 0.189–0.213 on the ARM builds (`docs/kstream_ipb.md`).
  - The dip at k = 2 in the old harness is gone. Bandwidth now rises from 11.7 GB/s at k = 1 to 13.2 GB/s at k = 2.
- **Footprint.** At least max(512 MiB, 4 × LLC) at every k. Here that is 1040 MiB against a 260 MiB L3; the old 141-stream point fit in 282 MiB.
- **Validity check.** The design requires BW(k = 1) within 10% of a plain 16-byte read, both ways. It now holds: 0.92 [0.87, 0.98] with 1 thread and 0.93 [0.83, 0.97] with 2 threads. In v5 these were 0.85 and 1.31, so every v5 RQ1 verdict was formally invalid.
- **Physical layout.** Each k-stream record now carries the measured layout from `/proc/self/pagemap`:
  - the share of consecutive pages that are physically consecutive;
  - how many of the k planes share an L2 page color.

## Development-VM results

**The host.** An x86-64 cloud VM: Emerald Rapids, 2 vCPUs, 260 MB L3. It has no frequency control and no hardware counters, so RQ5 and every counter clause are "not tested" here.
- The k-stream results are DRAM-resident and replicated across 8 processes. They are the trustworthy numbers on this host.
- The kernels' working sets (94–200 MB) fit in the L3, so kernel results are not in the boards' DRAM regime.
- The 2-thread kernel CIs are wide (some span 0.5–2.4×), because the VM's two vCPUs are noisy.
- There is one boot, so no per-boot ratios.

### RQ1: what limits many-stream reads

![k-stream bandwidth](docs/figures/fig_kstream_vm-x86.png)

**Padded pitch.** Bandwidth stays at 12.8–13.5 GB/s from 2 to 47 streams and falls only to 10.4–11.2 GB/s at 64–141. The knee (the first k from which padded bandwidth stays at or below 0.9 × BW(1)) never occurs.

**Power-of-two pitch.** Bandwidth falls from 11.7 GB/s at 16 streams to 7.5 at 32, 4.2 at 47 and 2.0 at 141.

| Mechanism (design rule) | k = 47 | k = 141 | Verdict |
|---|---|---|---|
| Aliasing: pad / pow2 ≥ 1.25 and refills ≥ 1.5× | 3.07 [2.86, 3.23] | 5.34 [4.93, 5.81] | bandwidth clause met at both k and both thread counts; refill clause needs counters |
| Prefetch coverage: pad+pf / pad ≥ 1.15 | 1.04 [0.98, 1.12] | 1.07 [0.96, 1.11] | inconclusive |
| Residual: pad+pf / BW(1) ≤ 0.85 | 1.16 [1.07, 1.21] | 0.98 [0.87, 1.03] | refuted at k = 47 (47 padded streams read faster than one stream), inconclusive at 141 |
| TLB pressure | — | — | needs counters |

### Pad factorial: neither virtual explanation holds

![pad factorial](docs/figures/fig_pads_vm-x86.png)

Before these runs, `DESIGN.md` §2b predicted the dev-host penalty came from TLB-set aliasing (committed and tagged `prereg-devhost-pads`). The reasoning:
- planes 2 MiB apart share their low virtual page-number bits;
- a set-associative TLB indexed by those bits therefore holds only as many of them as it has ways;
- the second-level TLB is reported 16-way, which matches the gap opening between 16 and 24 streams.

The test was a factorial of pads:
- a 1-line pad keeps the TLB sets colliding (for k ≤ 64) but spreads the cache sets;
- a 64-line pad does the reverse, because it keeps every plane at the same page offset.

**The prediction is refuted.** At k = 47:
- the 1-line pad recovers f_1 = 0.91 [0.80, 0.99] of the gap;
- the 64-line pad recovers f_64 = 0.86 [0.79, 0.94];
- at k = 32 and 64 the two pads again recover 0.89–1.26.

The textbook alternative, L1D set aliasing, fails the same way, because the 64-line pad keeps L1D sets aliased and still recovers most of the gap.

L1D aliasing does cost something at very large k. At 141 streams the 64-line pad recovers only 0.55 [0.53, 0.63], and at 64–96 streams the 8-line pad, which leaves 8 L1D set groups, recovers less than the others.

### Physical layout: the cause

![physical layout](docs/figures/fig_phys_vm-x86.png)

**Why this test.** Every pad works, so the plausible candidate is a structure that sees physical addresses. A 4 KB page normally randomizes the physical address bits above bit 12, and with them a physically indexed cache's sets. That randomization does not happen here.

**Contiguity.** With pages touched in order (the default for any buffer filled sequentially), 87% of consecutive pages were physically consecutive. Earlier spot checks ranged from 52% to 99%.

**The test (DESIGN §2c).** Touch the same pages in random order first:
- the kernel assigns frames in touch order, so the physical layout scatters (0% contiguous);
- the virtual addresses, and with them the L1D sets and the TLB sets, stay identical.

| k | gap, pages touched in order | gap, touched in random order | ratio | planes in the busiest L2 color: in order / random |
|---|---|---|---|---|
| 24 | 1.25 [1.17, 1.43] | 1.02 [0.93, 1.08] | 0.82 [0.70, 0.89] | 9 / 3 of 24 |
| 47 | 2.99 [2.83, 3.25] | 1.07 [0.99, 1.09] | 0.36 [0.32, 0.38] | 9 / 5 of 47 |
| 64 | 3.57 [3.34, 3.78] | 0.88 [0.84, 0.94] | 0.25 [0.23, 0.27] | 9 / 5 of 64 |
| 141 | 5.13 [4.99, 5.44] | 1.59 [1.50, 1.94] | 0.31 [0.28, 0.37] | 23 / 10 of 141 |

**What this shows.** The power-of-two penalty is physical at every k from 32 up: the gap shrinks by 3–4× with scattered frames. The 1.59× left at 141 streams fits the L1D aliasing measured with the 64-line pad.

**What it does not show.** Which physical structure pays is not settled here.
- The ordered layout crowds more planes into one L2 page color: about 9 of 47, against 5 with scattered frames.
- But 9 is below the L2's 16 ways, so plain L2 capacity conflicts do not explain a 3× gap by themselves.
- What differs is persistence. In the ordered layout, a group of colliding planes keeps colliding for a whole contiguous run. With scattered frames, collisions re-randomize at every page.
- The candidates are the L2 or L3 set and slice mapping, the hardware prefetchers' tracking, and the DRAM bank mapping.
- On the boards, the L2D and L3D refill counters and the RK3588S DRAM counters can separate them.

**Caveat.** The 3-process check that prompted this test came first, so the dev-host run replicates that finding rather than testing it blind. The boards run it as a test.

### Page size

![gap vs streams](docs/figures/fig_knee_vm-x86.png)

**v5 pre-registered predictions** (tag `prereg-devhost-knee`):
- "The gap opens above k ≈ 12": **refuted.** The gap stays within 1.11 up to k = 16, and the first k whose CI lies above 1.1 is 24.
- "With 2 MB pages the gap at k ≥ 24 is larger and padded bandwidth is unchanged": **inconclusive** on the rule's own terms. At every k from 32 up the gap is 1.10–1.33× larger and padded bandwidth unchanged (0.97–1.06), but at k = 24 the ratio's CI includes 1 (1.03 [0.96, 1.18]).

**v6 pre-registered prediction:** "with 2 MB pages a 64-line pad recovers at least half of the gap at k ≥ 24": **supported** at every k (f_64 = 0.61–1.18). A 2 MB page fixes the physical address bits up to bit 20, so the 64-line pad spreads physical sets, while the 2 MB TLB has no set conflict.

### RQ2: the layouts in the real kernel

![kernel ladder](docs/figures/fig_ladder_vm-x86.png)

**int16 median network**, 1 thread: 60, 61, 66, 46 and 59 Mpx/s on pow2, pad, pad+pf, blk and blk+pf. Its in-core ceiling is 101 Mpx/s.
- Padding gives nothing here: 1.01 [0.87, 1.09].
- The 94 MB stack fits in the 260 MB L3, so the power-of-two penalty, which needs DRAM-scale footprints in the k-stream data, does not appear.

**Fused int16 kernel** (raw bands in, median out; 141 streams, 200 MB):
- it gains 1.57× [1.50, 1.66] from padding at 1 thread;
- it reaches 20 Mpx/s blocked, against an in-core ceiling of 34.5.

**Neither kernel is classified.** On the design's rule a kernel is in-core-bound only at ≥ 0.8 of its in-core ceiling without DVFS (RQ5). These kernels run at 0.34–0.66 of it, so "compute-limited" would be a guess. The boards' DVFS runs decide.

### RQ3: branches, algorithm, SIMD (1 thread)

**Equal work.** Both quickselects use the same partition and the same hashed pivot, so they make the same 67.3 comparisons per pixel on every input order. The branch-free version swaps on more comparisons, 49.3 swaps per pixel against 24.6.

| Step | Speedup [CI] | Verdict |
|---|---|---|
| Branch-free vs branchy quickselect, real order | 1.16 [1.03, 1.33] | inconclusive (cutoff 1.3) |
| Branchy on real vs shuffled order | 1.13 [1.04, 1.26] | not tested: the rule requires instruction counts per pixel within 3%, which need counters |
| Scalar → SIMD network | 8.4 [6.8, 9.3] | reported |

- The textbook Wirth quickselect runs 4.7× faster on sorted input than on shuffled input. Its work depends on input order, which is why the study's quickselects use a hashed pivot.
- A mispredicted branch costs about 6.6 ns, from the branch-penalty microbenchmark.

### RQ4: fusion and narrowing

- **Fusion** (unfused time / fused time): 1.34× [1.14, 1.52] at 1 thread.
  - v5 reported 2.48× at 2 threads. That figure came from creating and joining threads 48 times per call in the unfused kernel.
  - Workers are now persistent, and the unfused kernel scales 1.7× from 1 to 2 threads (15.2 to 25.9 Mpx/s), like the fused one (1.6×).
- **Narrowing with bytes fixed** (float32 network on the int16 stack, vs the int16 network): 1.07× [0.94, 1.21].
- Both verdicts need RQ5 classes, so "not tested" here.

### RQ6: end to end

![end to end](docs/figures/fig_e2e_vm-x86.png)

**Input.** The study block's 141 compressed COG tiles: 123 MB for 47 scenes × 3 bands. Deflate compresses the reflectance bands only 1.6× and the SCL band 19×.

**Stage times**, 2 threads, warm page cache, medians over 5 processes:

| Stage | Time |
|---|---|
| read | 30 ms |
| inflate (libdeflate) | 272 ms |
| predictor undo | 34 ms |
| scatter to the blocked layout | 34 ms |
| fused blocked int16 median | 33 ms |
| Gi\* at 30 m | 1.5 ms |

- **Decode / median:** 9.4× [7.9, 12.0], which supports the design's prediction (cutoff 3×; the Pi 5 decides).
- **zlib:** 19.9×.
- **Fusing decode with the layout scatter** saves memory traffic but not time on this host: 338 ms vs 341 ms.

## Predictions for the boards

`tools/cachesim.c` replays the exact k-stream addresses through each core's documented caches and TLBs:
- cache sizes, ways and index bits, from the Arm technical reference manuals;
- TLB sizes and ways, also from the TRMs;
- random physical frames, the scattered-touch condition.

`tools/predict.py` writes the results to `docs/predictions/`. They were committed (tag `prereg-model`) before any board run and before the dev-host pad results were read.

| Cluster | Predicted signature of the power-of-two pitch (scattered frames) |
|---|---|
| Pi 5 A76, 16 KB pages | L1D and L2 refetch every visit at k = 47 (4 and 3.8 misses per line); page walks only from k = 64 |
| RK3588S A76, 4 KB pages | L1D refetches at k = 47 but L2 at compulsory level (1.0); L2 misses (3.0) and a page walk per visit at k = 141 |
| RK3588S A55 | a page walk on every visit from k = 24 (16-entry micro-TLB, 4-way main TLB); L2 refetches at k = 47 |
| Jetson Nano A57 | L1D refetches from k = 4 (2-way L1D); a page walk on every visit from k = 47 (32-entry L1 DTLB) |

**What the predictions say.** The power-of-two cost on the little cores should be mostly TLB-set conflicts, not cache conflicts, and the pad factorial and TLB counters test exactly that.

**How the boards check them.** Every board also runs the ordered-touch and scattered-touch comparison. If the dev-host result carries over, the ordered layout will add a physical penalty on top of these predictions. The counters will then show which structure pays it.

## What the boards decide

The runbook is in `README.md`. Tier 1 is about 2 h per boot per core cluster, so about 6 h per cluster with three boots; boots run unattended. The boards provide what the VM cannot:

| Needed for | Provided by the boards |
|---|---|
| Every refill, TLB and stall-share clause (RQ1, RQ3c) | hardware counters, resolved per core cluster |
| Memory, cache or in-core classes (RQ2 judgements, RQ4, theses 1 and 2) | DVFS frequency pairs (RQ5) |
| Which physical structure pays for ordered layouts | L2D/L3D refills under both touch orders; `rockchip_ddr` DRAM bytes on a mainline kernel |
| The model's predicted signatures | the pad factorial with cache and TLB counters, at both Pi 5 page sizes |
| Same-core / different-memory and same-memory / different-core contrasts | Pi5-A76 vs RK-A76, RK-A76 vs RK-A55 |
| Energy per scene | the USB-C meter log and the board sensors |

Before the report, the parity script (`python/ee_parity.py`) settles three things on the author's Earth Engine login:
- which scenes Earth Engine has;
- how Earth Engine's median treats an even count, which decides 50.2% of pixels;
- how closely its composite and Gi\* match the kernels.

## Pre-registration record

Each prediction was committed before the data that tests it existed. Git tags mark the commits:
- **`prereg-devhost-knee`:** the v5 dev-host knee and page-size predictions, written before the corrected harness ran.
- **`prereg-devhost-pads`:** the pad factorial and the TLB-set prediction, written before the pad runs.
- **`prereg-model`:** the model's predicted counters for every board, written before any board run and before the dev-host pad results were read.

Section §2c (physical layout) was added after the pad results, and the report says so wherever it uses that section.

## Problems found and fixed

Each of these would have produced a wrong result that looked plausible.
- **Reflectance offset subtracted twice.**
  - Sentinel-2 products from processing baseline 04.00 on store reflectance × 10⁴ + 1000. Earth Search removes the +1000 and is supposed to say so in an item property (`earthsearch:boa_offset_applied`).
  - Pixel statistics show the offset was removed in all 47 scenes, but the property reads false on 9 of them. Trusting it would have subtracted 1000 a second time.
  - The offset is now decided from the pixels, with a two-sided test, and the evidence is stored in the manifest.
- **Branch-free code compiled back into a branch.** GCC turned the conditional-select partition back into a branch. The kernel now uses the standard branch-free Lomuto step, and `make check-asm` verifies from the disassembly that the inner loops have no data-dependent branch.
- **The k-stream instrument** (found in review):
  - misaligned buffers;
  - loops whose instructions per byte changed with k;
  - a footprint barely above the L3 at k = 141;
  - a one-sided validity check;
  - CIs that treated repetitions inside one process as independent.
  All are fixed (see "The instrument").
- **The compiler merged 16-byte visits into 64-byte ones** once the loops were unrolled. The generated loops pin the visit order with compiler barriers, and `tools/kstream_ipb.py` checks the result.
- **Thread creation inflated the fusion gain** (see RQ4).
- **The analysis pooled configurations that should be kept apart:**
  - prefetch-tuning runs with the measured runs;
  - a 4 KB-page Pi 5 boot with the 16 KB-page boots;
  - only one end-to-end process per configuration was used.
  - Runs are now keyed by section, prefetch distance and page-size label.
- **A model assumption that the hardware does not honor.** The design, and my first prediction, assumed 4 KB pages randomize physical index bits. On this host they do not, because the page allocator returns contiguous memory. That is now a measured factor of the study rather than an assumption.
