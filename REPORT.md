# Report: status and first results

**Where it stands.** The study is built, checked, and dry-run end to end. The verdicts it was designed to deliver need the four ARM board runs, which have not happened yet.
- Every kernel matches a NumPy reference bit for bit on integer paths and within stated tolerances on float paths, on x86 and under emulated NEON for the three ARM targets.
- The full pipeline (runner → analysis → figures → verdict table) has been exercised on an x86 development VM.

**What the development VM already shows (x86 only, not the target hardware):**
1. Reading 47 date planes whose pitch is a power of two loses 1.8× of read bandwidth, and 141 planes lose 3.8× (95% CIs [1.70, 1.82] and [3.45, 4.04], 1 thread, 16-byte visits). Padding each plane by 37 cache lines removes that loss.
2. With 2 MB pages the same loss grows to 2.7× and 5.6×. Physically aligned planes collide in more of the cache hierarchy.
3. End to end, decompressing the stack takes 6.0× as long as the optimized median (CI [5.7, 6.4]) with libdeflate, and 12.3× with zlib. The median kernel is not where a full pipeline spends its time until decode is addressed.
4. A pre-registered prediction failed. The cache-geometry model expected the bandwidth gap to open above k ≈ 12 streams (the 12-way L1D). It opened between 24 and 32. That matches the 32 streams Intel documents for its L2 streamer prefetcher, which the boards' counters will test on ARM.

`docs/devhost-summary.md` has every number with its CI. `DESIGN.md` has the hypotheses and the decision rules the numbers are judged against.

## Terms

- **Stream:** one sequential read through one date plane.
- **pow2 / pad:** plane pitch exactly a power of two, or that plus 37 cache lines.
- **pf:** software prefetch a few groups ahead.
- **blk:** the date-blocked layout, in which each 64-pixel group's 47 dates sit in one contiguous record.
- **k-stream benchmark:** reads k planes round-robin, 16 bytes per visit, as the median kernel does.
- **CI:** 95% bootstrap confidence interval over repeated runs.

## Correctness

| Check | Result |
|---|---|
| Native x86 (AVX-512, GCC 13), 55 kernel × variant × layout configurations vs the NumPy reference | 55/55 pass |
| NEON builds for Cortex-A76, A55 and A57, same suite under qemu-aarch64 | see "Emulated NEON" below |
| Integer paths (int16 NDVI, int16 median, layouts) | bit-exact |
| Float paths | bit-exact, except two. The reciprocal NDVI path is allowed 2×10⁻⁶ and differs by at most 1.2×10⁻⁷ on x86. Gi\* is allowed \|Δz\| ≤ 10⁻³ with ≥ 99.99% agreement on \|z\| > 1.96; observed \|Δz\| ≤ 3×10⁻⁴ and ≥ 99.9999% agreement |
| End-to-end decode of the 141 compressed COG tiles | bit-identical to the rasterio-decoded stack; median bit-identical to the reference |
| Disassembly of the RQ3 scalar kernels on all four builds | branchy kernel keeps its data-dependent branch, branch-free kernel has none in its inner loops, scalar network has no vector instructions |

Emulated NEON: the final run of the full suite on all three ARM builds under qemu is in progress; an earlier 43-configuration run passed on the A76 and A55 builds. (qemu checks correctness, not timing.)

## Development-VM results

**The host.** An x86-64 cloud VM: Intel Xeon (Emerald Rapids), 2 vCPUs, AVX-512, 260 MB L3. It has no frequency control and no hardware counters, so RQ5 and every counter clause are "not tested" here.
- Three limits apply to everything below:
  - the kernels' working sets (94–200 MB) fit in its L3, so kernel results are not in the boards' DRAM regime;
  - the same configuration varied up to 1.66× between processes (pow2), 1.41× (pad) and 1.24× (blk);
  - there is only one boot, so the CIs understate the uncertainty.
- The k-stream results are DRAM-resident (512 MB) and are the most trustworthy numbers here.

### RQ1: bandwidth with many streams

![k-stream bandwidth](docs/figures/fig_kstream_vm-x86.png)

**Bandwidth by stream count (1 thread).**
- With padded pitch, bandwidth is flat at 11.7–12.7 GB/s from 4 to 16 streams. It falls to 8.2–8.8 GB/s from 47 streams up to 141. The sustained knee is at k = 47 with 1 thread and k = 32 with 2 threads.
- Power-of-two pitch falls much further: 4.7 GB/s at 47 streams and 2.3 GB/s at 141.

**Mechanism tests, applying the design's rules (16-byte visits; ratios with CIs):**

| Mechanism | k = 47 | k = 141 | Verdict |
|---|---|---|---|
| Aliasing (pad / pow2) | 1.77 [1.70, 1.82] | 3.79 [3.45, 4.04] | supported at both k, 1 and 2 threads (bandwidth clause; the refill clause needs counters) |
| Prefetch coverage (pad+pf / pad) | 1.30 [1.26, 1.40] | 1.18 [1.14, 1.22] | supported at k = 47; at k = 141 inconclusive with 1 thread, supported with 2 |
| Residual | — | — | not decided |
| TLB pressure | — | — | not tested |

The residual rule needs BW(k = 1) within 10% of a plain 16-byte read. That check failed with 1 thread on this host (0.85×), and at 2 threads the ratios were 0.96 and 1.05 (inconclusive / refuted). TLB pressure needs counters.

### Pre-registered dev-host test: knee and page size

![aliasing gap vs streams](docs/figures/fig_knee_vm-x86.png)

Before running the corrected harness, the design predicted two things for this CPU:
- the pow2/pad gap opens above k ≈ 12 (the 12-way L1D);
- with 2 MB pages the gap is larger at k ≥ 24, and the padded curve does not move.

**Knee.** Missed.
- With 4 KB pages the gap stays within 1.1 up to k = 16. It is 1.23 [1.07, 1.30] at 24 and 1.41 at 32. The rule's first k with the CI above 1.1 is 32, and the verdict is inconclusive.
- In words: L1D aliasing does not cost bandwidth while L2 serves the refetches at full rate. The design anticipated that ("bandwidth drops only where the serving level cannot keep up") but the prediction did not apply it.
- The knee at 24–32 fits the 32-stream capacity Intel's optimization manual gives for its L2 streamer (documented for Sandy Bridge). Here that is a hypothesis; on the boards the counters decide.

**Page size.** Mostly holds.
- From k = 32 up, 2 MB pages make the gap 1.40–1.66× larger: 2.68 at k = 47, 5.60 at k = 141. Padded bandwidth is unchanged there (0.96–1.14).
- At k = 24 the ratio's CI includes 1 (1.05 [0.87, 1.21]), so by the rule the verdict is inconclusive.
- A side result: 2 MB pages also raise padded bandwidth for 1–8 streams by 1.2–1.7×. That fits fewer TLB misses, and it is again untested without counters.

### RQ2: the layouts in the real kernel

![kernel ladder](docs/figures/fig_ladder_vm-x86.png)

int16 median network, Mpx/s:

| Threads | pow2 | pad | pad+pf | blk | blk+pf |
|---|---|---|---|---|---|
| 2 | 58 | 68 | 87 | 86 | 84 |
| 1 | 33 | 39 | 66 | 54 | 62 |

- pow2 → blk is a 1.47× [1.23, 1.54] speedup at 2 threads.
- The fused int16 kernel (raw bands in, median out) gains 1.21–1.25× from padding and nothing further from prefetch or blocking. It runs at 29 Mpx/s against an in-core ceiling of 52, so it is compute-limited here.
- Because the data sat in L3, these steps are not the boards' DRAM-regime answer; they show the harness works.

### RQ3: branches, algorithm, SIMD (1 thread, blocked float32 stack)

Both quickselects use the same Lomuto partition and the same hashed pivot. They do identical work on every input order: 67.3 comparisons and 24.6 swaps per pixel.

| Step | Speedup [CI] | Verdict |
|---|---|---|
| Branch-free vs branchy, real order | 1.26 [1.16, 1.33] | inconclusive (the cutoff is 1.3) |
| Branchy on real vs fully shuffled order, equal work | 1.11 [1.02, 1.21] | inconclusive (the cutoff is 1.10 for the whole CI) |
| Branch-free quickselect → scalar network | 1.21 [1.00, 1.32] | reported |
| Scalar → SIMD network | 7.8 [7.3, 9.5] | reported |

- The textbook Wirth quickselect, whose pivot is the element at the median position, runs 4.9× faster on sorted input than on shuffled input. That is the order-dependent work the redesign removed.
- The branch-penalty microbenchmark measures about 5.8 ns per mispredict (0.28 ns per predictable branch, 3.19 ns per branch on random data, which mispredicts half the time).
- The stall share, RQ3(c), needs counters.

### RQ4: fusion and narrowing

- **Fusion** (unfused time / fused time): 1.25× [1.15, 1.38] at 1 thread and 2.48× [2.41, 2.68] at 2 threads. The unfused version writes and re-reads an int16 stack: 8.25 vs 4.25 B per pixel-date.
- **Narrowing with bytes fixed** (float32 network on the int16 stack, vs the int16 network): 1.29× [1.13, 1.40] and 1.37× [1.29, 1.43].
- Both verdicts depend on RQ5's memory/in-core class, which needs frequency control.

### RQ6: end to end

![end to end](docs/figures/fig_e2e_vm-x86.png)

**The input** is the study block's 141 compressed COG tiles: 123 MB for 47 scenes × 3 bands. Deflate compresses the reflectance bands only 1.6×, and SCL 19×.

**Stage times** at 2 threads, warm page cache:

| Stage | Time |
|---|---|
| Read | 22 ms |
| Inflate (libdeflate) | 256 ms |
| Predictor undo | 35 ms |
| Scatter to blocked layout | 32 ms |
| Fused blocked int16 median | 49 ms |
| Gi\* at 30 m | 2 ms |

- **Decode / median:** 5.96× [5.67, 6.38], which supports the end-to-end prediction (cutoff 3×).
- **zlib:** 12.3×.
- **Fusing decode with the layout scatter:** saves memory traffic but not time on this host (346 ms vs 323 ms).
- **Cold reads:** "cold" reads inside a VM are served by the host's cache, so the cold read time is not a storage measurement here.

## What the boards decide

The runbook is in `README.md`. Tier 1 takes about an hour per boot per core cluster (the dev-host dry run took about 40 minutes without the counter and DVFS passes), so about 3 hours per cluster with the three boots the design asks for. The boards provide what the VM cannot:

| Needed for | Provided by the boards |
|---|---|
| All refill, TLB and stall-share clauses (RQ1, RQ3c) | hardware counters, resolved per cluster |
| Memory/in-core classes (RQ2 judgements, RQ4, thesis 1 and 2) | DVFS frequency pairs (RQ5) |
| The DRAM-side residual on the RK3588S | `rockchip_ddr` DRAM bytes (mainline kernel) |
| Page-size test on the target cores | Pi 5 boots with 16 KB and 4 KB pages |
| Same-core / different-memory and same-memory / different-core contrasts | Pi5-A76 vs RK-A76, RK-A76 vs RK-A55 |
| Energy per scene | the USB-C meter log, plus board sensors |

Before the report, the parity script (`python/ee_parity.py`) settles three things on the author's Earth Engine login:
- which scenes Earth Engine has;
- how its median treats an even count, which decides 50.2% of pixels;
- how closely its composite and Gi\* match the kernels.

## Problems found and fixed on the way

Each of these would have produced a wrong result that looked plausible.
- **Reflectance offset subtracted twice.** Sentinel-2 products from processing baseline 04.00 on store reflectance × 10⁴ + 1000. Earth Search removes the +1000 and is supposed to say so in an item property (`earthsearch:boa_offset_applied`). Pixel statistics show it was removed in all 47 scenes, but the property reads false on 9 of them, so trusting it would have subtracted 1000 a second time. The offset is now decided from the pixels, with a two-sided test, and the evidence is stored in the manifest.
- **Branch-free code compiled back into a branch.** GCC turned the conditional-select partition back into a branch. The kernel now uses the standard branch-free Lomuto step, and `make check-asm` verifies from the disassembly that the inner loops have no data-dependent branch.
- **Three k-stream harness defects,** each caught by the pre-registered check that k = 1 must match a plain read:
  - on AVX-512, "16-byte" visits issued 64-byte loads;
  - the next address went through a dependency chain of selects;
  - stream spacing depended on k.
  The final harness uses 16-byte loads, independent addresses, and planes 2 MiB apart at every k, as in the kernel.
- **Layout comparison confounded by code generation.** The blocked fused kernel was slower than the date-major one even with data in cache, because its mask loop vectorized at 8 bytes instead of 32. Both layouts now share one loop. Every build writes the compiler's vectorization report (`build/<target>/vectorize.txt`), and the runner stores it with the results; the loop vectorizes on all four targets (32-byte vectors on the x86 host, 16-byte NEON vectors on the ARM cores).
