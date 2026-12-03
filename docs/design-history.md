# Design history

What changed between versions of [DESIGN.md](../DESIGN.md), newest first, and why. Each pre-registered version is a git tag; `git show <tag>:DESIGN.md` prints it.

## From v5 (after a review of the built study)

1. TLB-set aliasing separated from cache-set aliasing: a corrected mechanism table and the pad factorial (§2b), with a dev-host prediction committed before the pad runs (tag `prereg-devhost-pads`).
2. Trace-driven cache/TLB model (`tools/cachesim.c`, `tools/predict.py`): predicted refills and page walks per line for every cluster, pow2 and every pad, both page sizes; committed before any board run (`docs/predictions/`).
3. Replication at the process level: 8 processes per k-stream point and 5 per kernel configuration, in random order; the bootstrap resamples processes, not repetitions.
4. k-stream instrument: generated straight-line loops with near-constant instructions per byte (measured per build); 2 MiB-aligned buffers (plain `malloc` returned 16 mod 64, so 64-byte visits spanned two lines); footprint ≥ 4 × LLC at every k; the k = 1 validity check is two-sided and gates every RQ1 verdict.
5. Analysis implements every rule: RQ5 σ classes, all counter clauses, the ranking, theses 1 and 2, K1, the contrasts, per-boot ratios, energy per scene; `tests/test_analyze.py` checks them on synthetic runs with known answers.
6. Runner: a 4 KB-page Pi 5 boot is its own cluster (`pi5-a76-p4k`); the prefetch distance is tuned only on request and stored; analysis keys include the prefetch distance and exclude tuning runs; `--check` runs on every board first; idle DRAM traffic is counted for subtraction.
7. Thread pool: persistent workers, so kernels that dispatch many short passes (unfused: 48 per call) no longer pay thread creation per pass; counted runs keep per-call threads, which perf's inherited counters require.
8. Physical layout as a factor (§2c): shuffled first touch, and the measured physical layout in every k-stream record. Added after the dev-host pad results refuted both virtual explanations.
9. v6.1 (after the second review of the built study): the power-of-two penalty split into a physical and two virtual effects with their own verdicts, a rule naming the physical structure, and a rule scoring the model against the data (§2d); both touch orders interleaved in one list; a shuffled-touch kernel rung and contiguity in every kernel record, with RQ5 comparing two frequencies only at matching contiguity; the residual measured against the padded plateau; the validity gate's convention stated; Pi 5 firmware throttling read before and after every run.
10. v6.2 (after the third review): Rule 1 names P_s the random-frame factor, uses the one-page pad (256 lines at 16 KB pages) for the TLB-set test, and adds the page-offset L2 clause, so a Pi 5 L2 conflict that random frames keep is not filed as virtual; a 16 KB-page synthetic case tests it. Rule 2 checks the L1D exclusion per k. Rule 3 takes the measured knee from counters where they exist. The residual plateau is taken inside each bootstrap replicate. The physical share uses interleaved campaigns only. The pre-registration status of the 2 MB-page model verdict is corrected.
11. v6.3: §2e, constructed physical layouts (`tools/framebench.c`), to name the structure behind the 4 KB ordered-touch penalty on the dev host.
12. v6.4 (after the 1–3 December board runs): §2f. Six experiments on the RK3588S with pass marks fixed before the runs: the whole-buffer frame map of the read test with the over-full shares M2 and M3 and per-stripe times; four allocator states per boot; the write-order test on four cores; which buffer of the median kernel carries the gain; hand-placed frames from a pool of 4 KB pages; and a calibration of the refill counters. Every process saves the allocator's state first, locks its buffers and is discarded if a frame moves. M2 replaces the first-stripe color load.

## From v4 (reviewer approved v4; minor items applied)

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
11. Pre-registered aliasing knees with a pow2 sweep (the reviewer's most useful suggestion).

## From v3

**Major items**

1. RQ3 (MAJOR 1):
   - both quickselects use one Lomuto partition and one hashed median-of-3 pivot, so they differ only in branch vs select; Wirth is kept as a reported baseline;
   - (b) counts only if instructions per pixel differ ≤ 3%;
   - partial shuffles at 25/50/75%;
   - swaps as a regressor, so the p-fit has three residual degrees of freedom;
   - a branch-penalty microbenchmark cross-checks p;
   - comparisons and swaps per pixel come from an instrumented, untimed run.
2. Conditional verdicts (MAJOR 2):
   - the thesis 1 kernel clause applies only where blk is memory-bound;
   - RQ2 steps are judged only from memory-, cache- or mixed-bound starting layouts;
   - class rules for RQ4a (both memory-bound) and RQ4b (by variant);
   - "not applicable" and "not tested" defined, with the roofline-predicted ratio always reported;
   - "met", "differ" and the hierarchical bootstrap defined.
3. Mechanisms (MAJOR 3, the most useful change):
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

## From v2

**Major items**

1. Mechanisms separated (MAJOR 1):
   - pitch is a k-stream factor (power of two matching the kernel vs padded);
   - kernel layouts pow2 / pad / pad+pf / blk, with optional copyin;
   - Pi 5 4 KB vs 16 KB pages; THP fixed and recorded;
   - 1 and all threads for every cutoff;
   - one prediction and signature per mechanism (RQ2a–c, signature table);
   - thesis part 1 now predicts the decomposition.
2. Bytes evidence (MAJOR 2):
   - core-PMU refill/LLC proxy required everywhere;
   - `rockchip_ddr` on a mainline kernel if the vendor kernel lacks it, headless and idle-subtracted, validating the proxy;
   - DRAM clauses "not tested" elsewhere.
3. Unit of analysis (MAJOR 3):
   - platform-cluster, with the two contrasts;
   - RQ4b holds bytes fixed (float32 network on the int16 stack);
   - added cutoffs: blocked ≥ 0.85× STREAM, A55/A57 layout ≤ 1.1×, K1 divide;
   - RQ5 decided first, normalized by the ceilings' own frequency sensitivity, with a weak flag for narrow frequency ranges and a cache-bound class from refills;
   - RQ6 names libdeflate as deciding, the Pi 5, and the storage device.
4. RQ3 (MAJOR 4):
   - renamed a ladder;
   - valid-only shuffle with the mask fixed;
   - instructions and comparisons reported per input;
   - p fitted, not assumed;
   - sorted input as a work bound;
   - (c) names its input;
   - scalar builds without vectorization, with disassembly checks.
5. Roofline (MAJOR 5):
   - L2-sized pool of distinct blocks, accepted only if mispredicts match the DRAM-resident run within 10%;
   - no-overlap bound reported;
   - classification by RQ5;
   - matched k-stream point;
   - K3 in-core on a strip.
6. Feasibility (MAJOR 6):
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
