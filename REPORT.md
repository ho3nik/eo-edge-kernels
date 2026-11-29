# Report: status and first results

**Where it stands.** The study is built, checked, and dry-run end to end on an x86 development VM. The four ARM board runs that decide the verdicts have not happened yet.
- Every kernel matches a NumPy reference: bit for bit on integer paths, within stated tolerances on float paths. This holds natively and, for the three ARM builds, under emulation.
- The analysis implements every decision rule in `DESIGN.md`, and a synthetic-data test checks each rule against a known answer.
- A trace-driven cache/TLB model has predicted, for every board, the counters the runs will measure. The predictions are committed and tagged, so the board results can be checked against them.

**What the development VM shows** (x86, 1 thread, 16-byte visits, 1 GB footprint, 8 processes per point; 95% bootstrap CIs):
1. **A power-of-two plane pitch cuts read bandwidth 3.1× at 47 streams and 5.3× at 141.**
   - The ratios are 3.07 [2.86, 3.23] and 5.34 [4.94, 5.79]; the bandwidths behind them are 4.2 vs 13.0 GB/s and 2.0 vs 10.6 GB/s.
   - Padding each plane by 37 cache lines removes the loss.
2. **Most of the penalty comes from the physical layout of memory.** Same virtual addresses, pages first-touched in random order so the physical frames scatter: the 47-stream penalty falls from 2.96× to 0.98×. The ratio of the two, 0.33 [0.30, 0.38], replicates the first, non-interleaved run (0.36).
3. **The collision is in the L2 cache's sets, through page color, at both page sizes.**
   - With 2 MB pages, a 128 KiB pad keeps every set-index bit below bit 17 aligned and recovers none of the penalty (f_2048 = 0.00 [−0.03, 0.02] at 47 streams), while a 4 KB pad recovers all of it.
   - With 4 KB pages, I built the physical layout page by page (§2e). Putting page j of every plane in the same L2 color (address bits 12–16) gives 4.15× at 47 streams, as much as whole 2 MB blocks (4.46×). Contiguous runs of 4–64 frames with random colors give 1.05–1.09×, so contiguity itself costs nothing.
   - Ordered touch still gives 3.37× although the planes' colors, as the guest sees them, are nearly as spread as random. The crowding it causes is therefore not visible in the guest's frame numbers. The likeliest source is how the hypervisor maps guest memory; whether Linux's own allocator crowds colors on bare metal is for the boards, which measure the colors directly.
4. **What remains with scattered frames is a smaller effect, at 141 streams only:** 1.66× [1.49, 1.93]. A 1-line pad removes it and a one-page pad does not, which points to L1D sets inside the page offset (bandwidth evidence only). No TLB-set effect larger than about 10% appears at any k.
5. **The cache/TLB model disagrees with the bandwidth data on this host** (2 of 5 comparisons agree). It predicts L1D and second-level-TLB set conflicts from 16 streams on; with scattered frames the measured penalty appears only at 141. The predicted misses may well happen and cost little; only the boards' counters can tell.
6. **2 MB pages make the penalty larger:** 4.08× at 47 streams vs 3.07× with 4 KB pages (ratio 1.33 [1.24, 1.46]). Padded bandwidth does not move.
7. **End to end, decompression dominates:** libdeflate inflate plus predictor undo take 9.4× as long as the fused median kernel (CI [7.9, 12.0]); with zlib, 19.9×. The median takes 33 ms of a 400 ms pipeline.

**A caveat that applies to points 2–4.** On a VM, `/proc/self/pagemap` shows guest-physical frames. How the host maps guest memory to its own is not visible. The penalty tracks guest-physical contiguity, which suggests the host backs the guest with pages of at least 2 MB, but that is an inference.

`docs/devhost-summary.md` has every number with its CI. `DESIGN.md` has the hypotheses and rules, and `docs/predictions/` has the model's predictions. The raw runs are in `results/`.

## Terms

- **Stream:** one sequential read through one date plane. The median reads 47 planes per pixel (one per scene); the fused kernel reads 141 (three bands per scene).
- **pow2 / pad n:** plane pitch exactly 2 MiB (a power of two), or 2 MiB plus n cache lines of 64 bytes. "pad" alone means n = 37.
- **Power-of-two penalty P:** BW(pad 37) / BW(pow2), the bandwidth lost to the power-of-two pitch. Earlier versions called it the aliasing ratio or the gap. It has more than one cause, so v6.1 names it by what is measured.
- **Ordered and shuffled touch:** the buffer's pages are first written in address order (the default for any buffer filled front to back) or in a random order. Linux assigns physical frames in first-touch order, so shuffled touch scatters the frames while the virtual addresses stay identical. P_o and P_s are the penalty under each.
- **k-stream benchmark:** reads k planes round-robin, 16 bytes per visit (one NEON vector), as the median kernel does on ARM.
- **Recovery fraction f_n:** (BW(pad n) − BW(pow2)) / (BW(pad 37) − BW(pow2)), the share of the penalty a pad of n lines recovers.
- **Process replication:** each point runs in 8 separate processes in random order. Repetitions inside one process share its memory allocation, so CIs resample processes, not repetitions.
- **CI:** 95% bootstrap confidence interval over boots, then processes.

## Correctness

| Check | Result |
|---|---|
| Native x86 (AVX-512, GCC 13), every kernel × variant × layout vs the NumPy reference | 52/52 (quick suite, v6.1 binaries) |
| NEON builds (A76, A55, A57) under qemu-aarch64 | 52/52 each, quick suite on the v6 binaries (`docs/emulated/`). v6.1 adds a page-touch option and layout fields to the harness |
| End-to-end decode of the 141 compressed COG tiles | bit-identical to the rasterio-decoded stack on all four targets |
| Integer paths (int16 NDVI, int16 median, layouts) | bit-exact |
| Float paths | bit-exact, except two: the reciprocal NDVI path (allowed 2×10⁻⁶, observed 1.2×10⁻⁷) and Gi\* (allowed \|Δz\| ≤ 10⁻³ with ≥ 99.99% agreement on \|z\| > 1.96; observed ≤ 3×10⁻⁴ and ≥ 99.9999%) |
| Every generated k-stream loop reads exactly its streams' bytes (`tests/kstream_check.c`) | 216/216 on x86 and on the three ARM builds |
| Decision rules on synthetic runs with known answers (`tests/test_analyze.py`), including every §2d rule, the RQ5 cache, mixed and uninformative classes, K1 and energy | all pass |
| Disassembly of the scalar RQ3 kernels (`make check-asm`) | the branchy kernel keeps its data-dependent branch, the branch-free one has none, and the scalar network has no vector instructions |

## The instrument

The bandwidth harness was rebuilt after the first review. Each change removes an artifact that could have produced a plausible but wrong number.
- **Alignment.** Every buffer is 2 MiB-aligned. Plain `malloc` returned addresses 16 bytes past a cache-line boundary, so every 64-byte visit touched two lines.
- **Constant instructions per byte.** Each (k, visit size, prefetch) combination runs a generated straight-line loop. Compiler barriers keep the 16-byte round order: without them GCC merged rounds into 64-byte visits, which hides the reuse the benchmark measures.
  - Instructions per byte at 16-byte visits vary only 0.126–0.139 across all k on x86, and 0.189–0.213 on the ARM builds (`docs/kstream_ipb.md`).
  - Bandwidth now rises from 11.7 GB/s at k = 1 to 13.2 GB/s at k = 2; the old harness showed a dip there.
- **Footprint.** At least max(512 MiB, 4 × LLC) at every k: 1040 MiB here, against a 260 MiB L3.
- **Validity check.** BW(k = 1) must be within 10% of a plain 16-byte read, both ways, judged on the point estimate. It holds: 0.92 [0.87, 0.98] with 1 thread and 0.93 [0.83, 0.97] with 2 threads. The CIs reach below 0.9, which the report flags. In v5 these were 0.85 and 1.31, so every v5 RQ1 verdict was formally invalid.
- **Physical layout.** Every k-stream and kernel record carries the measured layout from `/proc/self/pagemap`:
  - the share of consecutive pages that are physically consecutive;
  - the share of planes in the most crowded L2 page color.

## Development-VM results

**The host.** An x86-64 cloud VM: Emerald Rapids, 2 vCPUs, 2 MB 16-way L2 per core, 260 MB L3. It has no frequency control and no hardware counters, so RQ5 and every counter clause are "not tested" here.
- The k-stream results are DRAM-resident and replicated across 8 processes. They are the trustworthy numbers on this host.
- The kernels' working sets (94–200 MB) fit in the L3, so kernel results are not in the boards' DRAM regime. Two kernel campaigns two hours apart agree within 11% per configuration at 1 thread (median ratio 1.0) and within 20% at 2 threads; the analysis pools them.
- The 2-thread kernel CIs are wide (some span 0.7–1.5×), because the VM's two vCPUs are noisy.
- There is one boot, so no per-boot ratios.

### RQ1: what limits many-stream reads

![k-stream bandwidth](docs/figures/fig_kstream_vm-x86.png)

**Padded pitch.** Bandwidth stays at 12.8–13.5 GB/s from 2 to 47 streams and falls only to 10.4–11.2 GB/s at 64–141. The knee (the first k from which padded bandwidth stays at or below 0.9 × BW(1)) never occurs.

**Power-of-two pitch.** Bandwidth falls from 11.7 GB/s at 16 streams to 7.5 at 32, 4.2 at 47 and 2.0 at 141.

| Mechanism (design rule) | k = 47 | k = 141 | Verdict |
|---|---|---|---|
| Power-of-two penalty: pad / pow2 ≥ 1.25 and refills ≥ 1.5× | 3.07 [2.86, 3.23] | 5.34 [4.94, 5.79] | bandwidth clause met at both k and both thread counts; refill clause needs counters |
| Prefetch coverage: pad+pf / pad ≥ 1.15 | 1.04 [0.98, 1.12] | 1.07 [0.96, 1.11] | inconclusive |
| Residual: pad+pf / padded plateau ≤ 0.85 | 1.01 [0.92, 1.03] | 0.86 [0.75, 0.87] | inconclusive at both |
| TLB pressure | — | — | needs counters |

The residual's reference is now the padded plateau, the best padded bandwidth at k ≤ 16, taken inside each bootstrap replicate so that choosing the best point does not inflate it. It replaces BW(1). One stream is limited by its own prefetch depth (11.7 vs 13.2 GB/s at k = 2), so BW(1) made 47 padded streams look faster than compulsory traffic allows (1.16 in v6).

### Pad factorial: neither virtual explanation holds

![pad factorial](docs/figures/fig_pads_vm-x86.png)

Before these runs, `DESIGN.md` §2b predicted the dev-host penalty came from TLB-set conflicts (tag `prereg-devhost-pads`). The reasoning:
- planes 2 MiB apart share their low virtual page-number bits;
- a set-associative TLB indexed by those bits therefore holds only as many of them as it has ways;
- the second-level TLB is reported 16-way, which matches the penalty opening between 16 and 24 streams.

The test was a factorial of pads:
- a 1-line pad keeps the TLB sets colliding (for k ≤ 64) but spreads the cache sets;
- a 64-line pad does the reverse, because it keeps every plane at the same page offset.

**The prediction is refuted.** At k = 47 the 1-line pad recovers f_1 = 0.89 [0.79, 0.98] of the penalty and the 64-line pad f_64 = 0.84 [0.78, 0.92]. At k = 32 and 64 the two pads recover 0.90–1.26. The textbook alternative, L1D set conflicts, fails the same way, because the 64-line pad keeps L1D sets aligned and still recovers most of the penalty.

The §2b rule named three outcomes: TLB-set dominant, cache-set dominant, unresolved. "Both pads recover more than half" fits none of them, so the analysis's label "neither" was added after the data. The refutation follows from the rule as written.

### Physical layout: the main cause

![physical layout](docs/figures/fig_phys_vm-x86.png)

**Why this test.** Every pad works, so the candidate is a structure indexed by physical address. A 4 KB page is supposed to randomize the physical address bits above bit 12. With pages touched in order, 87% of consecutive pages are physically consecutive, so the power-of-two spacing might survive into physical addresses. §2e later showed that contiguity is not the mechanism; color crowding is.

**The test (DESIGN §2c).** Touch the same pages in random order first. The frames scatter (0% consecutive), while the virtual addresses, and with them the L1D sets and the TLB sets, stay identical. Since v6.1 the two touch orders run interleaved in one randomized list, 8 processes each.

| k | P, pages touched in order | P, touched in random order | ratio (shuffled / ordered) |
|---|---|---|---|
| 24 | 1.33 [1.15, 1.50] | 1.07 [1.02, 1.11] | 0.81 [0.71, 0.94] |
| 32 | 1.68 [1.49, 1.80] | 1.02 [0.96, 1.09] | 0.61 [0.55, 0.70] |
| 47 | 2.96 [2.79, 3.25] | 0.98 [0.91, 1.09] | 0.33 [0.30, 0.38] |
| 64 | 3.91 [3.64, 4.11] | 0.87 [0.81, 0.94] | 0.22 [0.20, 0.25] |
| 141 | 5.63 [5.27, 6.07] | 1.66 [1.50, 1.93] | 0.29 [0.26, 0.35] |

The physical effect is present at every k from 32 up (ratio CI below 0.8) and partial at 24. At 64 streams with scattered frames, the padded pitch is slower than pow2 (P_s = 0.87); the 37-line pad has some cost of its own there that this study does not explain.

### Splitting the penalty (DESIGN §2d Rule 1)

P_o = (P_o / P_s) × P_s: a physical factor times the random-frame factor P_s, which is what remains when frames are random. P_s holds the TLB-set effect and set conflicts indexed inside the page offset. Under shuffled touch, a 1-line pad and a one-page pad (64 lines here) split them.

| k | physical factor P_o / P_s | random-frame factor P_s | f_1, shuffled | f_64, shuffled | verdict |
|---|---|---|---|---|---|
| 32 | 1.64 [1.43, 1.80] | 1.02 [0.96, 1.09] | – | – | physical only |
| 47 | 3.01 [2.69, 3.39] | 0.98 [0.91, 1.09] | – | – | physical only |
| 64 | 4.48 [4.04, 4.89] | 0.87 [0.81, 0.94] | – | – | physical only |
| 141 | 3.39 [2.84, 3.88] | 1.66 [1.49, 1.93] | 0.97 [0.85, 1.26] | 0.00 [−0.15, 0.19] | physical, plus page-offset L1D sets |

- The physical factor is the larger one at every k from 32 up.
- No TLB-set effect larger than about 10% appears. At k = 24–64, P_s stays below 1.11. At k = 47 its CI ends right at the rule's 1.1 threshold: this draw says "absent", and an earlier bootstrap draw said "inconclusive". At 141 streams the pads point the other way: f_1 exceeds f_64.
- The page-offset L1D effect at 141 streams rests on bandwidth only; the boards' L1D refill counters test it. It also explains why the 64-line pad recovers only 0.55 [0.52, 0.61] of the ordered-touch penalty at 141.
- This rule was written knowing the first shuffled-touch run, which showed the same pattern at 141 streams, so on the dev host it is a replication.
- v6.2 changed the rule before any board run. The third review found that v6.1 would misfile a Pi 5 L2 conflict as virtual. At 16 KB pages the A76 L2 takes only two index bits from the frame, so 47 planes crowd 4 colors × 8 ways even with random frames, and the model predicts it. Two changes cover this. A page-offset L2 clause reads the L2D refills under shuffled touch. At 16 KB pages, a 256-line pad, one page, replaces the 64-line pad, which is only a quarter page there. A synthetic 16 KB case tests both.

### Which physical structure (DESIGN §2d Rule 2)

With 2 MB pages (THP `always`) the low 21 address bits are physical, so the planes share every set-index bit below bit 21. A 2048-line pad (128 KiB) moves plane i by i × 2^17 bytes. It keeps the L1D (bits 6–11) and the 2048-set L2 (bits 6–16) aligned and moves the bits above 17, which the LLC slice hash and the DRAM mapping use. The 64-line pad excludes the L1D: at each of these k it recovers at least half the 2 MB-page penalty (f_64 = 0.61–1.18), and since v6.2 the rule checks that per k.

| k | P (pad 37 / pow2) | pad 2048 / pow2 | f_2048 | verdict |
|---|---|---|---|---|
| 32 | 1.96 [1.81, 2.16] | 0.96 [0.68, 1.01] | −0.04 [−0.35, 0.01] | L2 sets |
| 47 | 4.18 [3.94, 4.40] | 0.99 [0.89, 1.06] | 0.00 [−0.03, 0.02] | L2 sets |
| 64 | 4.31 [4.04, 4.56] | 0.99 [0.94, 1.03] | 0.00 [−0.02, 0.01] | L2 sets |
| 141 | 6.85 [6.32, 7.27] | 1.03 [0.95, 1.10] | 0.00 [−0.01, 0.02] | L2 sets |

**With 2 MB pages the penalty is L2 set conflicts.** Moving every bit above 17 buys nothing; moving bits 6–16 buys everything. Strictly, the test places the cost in a structure indexed only by address bits 6–16 other than the L1D; a prefetcher table keyed on those bits would also fit. Two further facts point at the L2. The penalty climbs steeply once the planes outnumber the L2's 16 ways (1.35× at 24 streams, 2.09× at 32). The trace-driven model predicts 4 L2 misses per line for pow2 from 24 streams at 2 MB pages, and 1 for every simulated pad.

### The structure at 4 KB pages: constructed layouts (DESIGN §2e)

**Why.** At 4 KB pages, ordered touch gives a 3× penalty, yet the planes' L2 page colors, as the guest's frame numbers show them, are nearly as spread as random: the busiest color holds 11–15% of the planes, against 9–10% for random frames. So either the planes crowd the L2 in a way those numbers miss, or contiguity hurts by itself, because colliding planes keep colliding for a whole contiguous run.

**Method.** `tools/framebench.c` keeps the k-stream's virtual layout and chooses the frame behind every 4 KB page. It faults a pool of 2 MB huge pages, which are physically contiguous and aligned, and moves single pages or runs out of it with `mremap`, which keeps each frame and changes only its virtual address. pagemap confirms each layout. The rule was tagged (`prereg-v63`, 14:35) before the runs (14:35–14:43); 6 processes per mode, in random order.

| Layout (k = 47) | Contiguity | Busiest color | P = pad 37 / pow2 |
|---|---|---|---|
| ordered touch (anchor) | 0.92 | 15% of planes | 3.37 [2.84, 3.55] |
| shuffled touch (anchor) | 0.00 | 9% | 1.12 [1.05, 1.24] |
| random frames | 0.00 | 10% | 1.10 [1.02, 1.15] |
| runs of 4 / 16 / 64 frames, random colors | 0.75 / 0.94 / 0.98 | 10% | 1.05 / 1.09 / 1.08 |
| same L2 color per page (bits 12–16), not contiguous | 0.00 | 100% | 4.15 [3.92, 4.29] |
| same bits 12–20 per page, not contiguous | 0.00 | 100% | 4.01 [3.78, 4.49] |
| whole 2 MB blocks, mapped with 4 KB pages | 1.00 | 100% | 4.46 [4.08, 4.83] |

**What this shows.**
- Aligning only the L2 color bits reproduces the whole penalty. Aligning bits 17–20 as well adds nothing (4.01 vs 4.15), so the LLC slice hash and the DRAM bits above 17 are not involved. Whole 2 MB blocks add nothing beyond the alignment either (4.46 vs 4.01, CIs overlapping).
- Contiguity alone, with random colors, costs nothing at any run length. Persistence is ruled out.
- So at 4 KB pages, as at 2 MB, the penalty is L2 set conflicts through page color: textbook page coloring.
- At 141 streams the same pattern holds (crowd 6.75×, runs 1.64–1.66×, random 1.67×). The 1.6× floor there is the page-offset L1D effect of Rule 1.

**What it leaves open.** Ordered touch produces the crowding, yet the guest's frame numbers do not show it. The pre-registered rule's verdict is "color crowding: ... points at the host's mapping". A hypervisor that backs guest memory in the order the guest first touches it would produce exactly this: host frames, and with them the L2 colors, would follow the guest's virtual order. That is an inference; the VM gives no view of host frames. On the boards there is no hypervisor, so pagemap's colors are the real ones. The boards will show directly whether Linux's own allocator crowds colors under ordered touch. If it does not, the 4 KB "contiguity effect" is a property of this VM, and only huge pages produce the conflict on bare metal.

### What the model gets right and wrong (DESIGN §2d Rule 3)

The model counts misses with random frames, the shuffled-touch condition. On the VM only two of its four comparisons can run: the knee and the sign of each pad, both read from bandwidth.

| Page size | Agree | Verdict | Main disagreement |
|---|---|---|---|
| 4 KB (vs shuffled touch) | 2 of 5 | disagrees | the model's penalty starts at 16 streams (L1D sets, second-level-TLB sets); the measured one at 141 |
| 2 MB (vs ordered touch) | 16 of 30 | partial | the model predicts that pads 32 and 64, which keep L1D sets aligned, leave misses; bandwidth recovers fully anyway |

The 2 MB comparison is not a pre-registered test: it reads the pads campaign that ran (12:18–12:29) before Rule 3 was written (13:19). Both DTLB variants score the same, so neither is preferred. The common reason is that the model predicts misses and the rule asks about bandwidth. On this host, L1D misses served by the L2 and page walks for 24–64 streams cost little bandwidth. The boards test the misses themselves with refill and walk counters, which is the comparison the model was built for.

### Page size

![penalty vs streams](docs/figures/fig_knee_vm-x86.png)

**v5 pre-registered predictions** (tag `prereg-devhost-knee`):
- "The penalty opens above k ≈ 12": **refuted.** It stays within 1.11 up to k = 16, and the first k whose CI lies above 1.1 is 24.
- "With 2 MB pages the penalty at k ≥ 24 is larger and padded bandwidth is unchanged": **inconclusive** on the rule's own terms. At every k from 32 up the penalty is 1.10–1.33× larger and padded bandwidth unchanged (0.97–1.06), but at k = 24 the ratio's CI includes 1 (1.03 [0.95, 1.17]).

**v6 pre-registered prediction:** "with 2 MB pages a 64-line pad recovers at least half of the penalty at k ≥ 24": **supported** at every k (f_64 = 0.61–1.18).

### RQ2: the layouts in the real kernel

![kernel ladder](docs/figures/fig_ladder_vm-x86.png)

**int16 median network**, 1 thread: 57, 60, 66, 47 and 59 Mpx/s on pow2, pad, pad+pf, blk and blk+pf. Its in-core ceiling is 101 Mpx/s.
- Padding gives nothing: 1.06 [0.91, 1.13]. The 94 MB stack fits in the 260 MB L3, and the penalty in the k-stream data needs DRAM-scale footprints.
- The blocked layout is slower than the padded one (0.72 [0.68, 0.77]), the reverse of what the design expects on the boards. Software prefetch on the blocked layout recovers most of it (47 → 59 Mpx/s). A blocked stack is one sequential stream, and one stream is limited by its prefetch depth here (the k-stream shows 11.7 GB/s for one stream and 13.2 for two). This is a plausible reading, not a tested one.

**Fused int16 kernel** (raw bands in, median out; 141 streams, 200 MB):
- it gains 1.60× [1.54, 1.71] from padding at 1 thread and reaches 21 Mpx/s blocked, against an in-core ceiling of 34.5;
- shuffled touch recovers only 13% [1, 38] of that step, measured within the interleaved campaign. But its ordered pow2 stack was only 29% contiguous, against 77% for its padded stack and 81% for the int16 network's: how contiguous an ordered allocation comes out depends on what the process allocated before. So this rung says little either way. A cleaner test, a kernel-level pad factorial, is listed under next steps.

**Neither kernel is classified.** On the design's rule a kernel is in-core-bound only at ≥ 0.8 of its in-core ceiling without DVFS (RQ5). These kernels run at 0.33–0.73 of it, so "compute-limited" would be a guess. The boards' DVFS runs decide, comparing frequencies only at matching contiguity.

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

- **Fusion** (unfused time / fused time): 1.39× [1.20, 1.45] at 1 thread and 1.23× [1.16, 1.48] at 2 threads.
  - v5 reported 2.48× at 2 threads. That figure came from creating and joining threads 48 times per call in the unfused kernel. Workers are now persistent, and both kernels scale about 1.6–1.8× from 1 to 2 threads.
- **Narrowing with bytes fixed** (float32 network on the int16 stack, vs the int16 network): 1.16× [1.09, 1.20] at 1 thread.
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
- random physical frames, the shuffled-touch condition.

`tools/predict.py` writes the results to `docs/predictions/`. They were committed (tag `prereg-model`) before any board run and before the dev-host pad results were read.

| Cluster | Predicted signature of the power-of-two pitch (scattered frames) |
|---|---|
| Pi 5 A76, 16 KB pages | L1D and L2 refetch every visit at k = 47 (4 and 3.8 misses per line); page walks only from k = 64 |
| RK3588S A76, 4 KB pages | L1D refetches at k = 47 but L2 at compulsory level (1.0); L2 misses (3.0) and a page walk per visit at k = 141 |
| RK3588S A55 | a page walk on every visit from k = 24 (16-entry micro-TLB, 4-way main TLB); L2 refetches at k = 47 |
| Jetson Nano A57 | L1D refetches from k = 4 (2-way L1D); a page walk on every visit from k = 47 (32-entry L1 DTLB) |

**What the predictions say.** On the little cores the power-of-two cost should be mostly TLB-set conflicts, not cache conflicts. The pad factorial and the TLB counters under shuffled touch test exactly that (Rule 3, comparisons a and b).

**What the dev host adds.** On x86 the model's misses did not translate into bandwidth until 141 streams, and the large penalty came from the physical layout, which the model does not include. If that carries over, the boards will show a physical factor on top of these predictions under ordered touch, and Rule 2's counters will name the structure.

## What the boards decide

The runbook is in `README.md`. Tier 1 is about 2 h per boot per core cluster, so about 6 h per cluster with three boots; boots run unattended. The boards provide what the VM cannot:

| Needed for | Provided by the boards |
|---|---|
| Every refill, TLB and stall-share clause (RQ1, RQ3c, §2d Rule 1) | hardware counters, resolved per core cluster |
| Memory, cache or in-core classes (RQ2 judgements, RQ4, theses 1 and 2) | DVFS frequency pairs (RQ5) |
| Which physical structure pays under ordered touch (§2d Rule 2) | L2D/L3D refills under both touch orders; `rockchip_ddr` DRAM bytes on a mainline kernel |
| Whether Linux's own allocator crowds L2 colors on bare metal (§2e) | pagemap colors in every record, with no hypervisor in between; the constructed-layout runs on the 4 KB-page kernels |
| The model's predicted misses (§2d Rule 3) | the pad factorial with cache and TLB counters under shuffled touch, at both Pi 5 page sizes |
| Same-core / different-memory and same-memory / different-core contrasts | Pi5-A76 vs RK-A76, RK-A76 vs RK-A55 |
| Energy per scene | the USB-C meter log and the board sensors |
| Pi 5 thermal and power throttling | the firmware throttle word before and after every run; throttled runs are discarded |

Before the report, the parity script (`python/ee_parity.py`) settles three things on the author's Earth Engine login:
- which scenes Earth Engine has;
- how Earth Engine's median treats an even count, which decides 50.2% of pixels;
- how closely its composite and Gi\* match the kernels.

## Next experiment on the dev host (optional, about 1 h)

- **Kernel-level pad factorial.** The fused kernel's 1.60× padding gain matches the k-stream random-frame factor at 141 streams (1.66×), and shuffled touch removes little of it. Running the fused kernel at pads 1 and 64 tests whether it is the same page-offset L1D effect: if pad 1 recovers it and pad 64 does not, the microbenchmark finding carries into the real kernel.
- The run-length question is answered by §2e: contiguous runs with random colors cost nothing.

## Pre-registration record

Each prediction was committed before the data that tests it existed. Git tags mark the commits:
- **`prereg-devhost-knee`** (bbfeb70, 09:04 UTC): the v5 dev-host knee and page-size predictions, written before the corrected harness ran.
- **`prereg-devhost-pads`** (3ba0e39, 11:21): the pad factorial and the TLB-set prediction, written before the pad runs (11:35).
- **`prereg-model`** (c04ebe7, 11:40): the model's predicted counters for every board, written before any board run and before the dev-host pad results were read.
- **`prereg-v61`** (1011ed5, 13:19): §2d, which splits the power-of-two penalty, names the physical structure (pad 2048) and scores the model. It was written before the interleaved touch-order runs (13:20), the kernels' shuffled-touch rung (13:37) and the pad-2048 run (13:43).
- **`prereg-v62`** (63d23ae, 14:17): the §2d revisions after the third review (random-frame factor, one-page pad, page-offset L2 clause, counter-based knee), before any board run.
- **`prereg-v63`** (789fd51, 14:35): §2e, the constructed-layout test, before its runs (14:35–14:43).

Two things were not written in advance, and the report says so where it uses them:
- §2c (physical layout) was added after the pad results.
- The "neither" label for the §2b outcome was added after the data.
- Rule 3's 2 MB-page verdict uses data that predate the rule.

§2d's Rule 1 was written knowing the first shuffled-touch run (pads 0, 1, 37 and 64), so on the dev host it is partly a replication. Rules 2 and 3 use runs that did not exist when they were written.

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
  - Runs are now keyed by section, prefetch distance, page-size label and touch order.
- **A model assumption that the hardware does not honor.** The design, and my first prediction, assumed 4 KB pages randomize physical index bits. On this host, with ordered touch, they do not. §2e shows the cost comes from L2 color crowding, not contiguity, and that the guest's frame numbers do not show the crowding. Page order is now a measured factor of the study rather than an assumption.
- **The residual was measured against one stream,** which is slower than two. It is now measured against the padded plateau.
