# DESIGN §2f (v6.4) results

Data: results/v64. Boots: 3a925bce, 403f1022, 6aec7ebb. Records by state: calib 108, compact 936, frag 936, fresh 3354, late 936. Processes: 2745; dropped as throttled: 0; dropped because a frame moved: 0.

| experiment | verdict |
|---|---|
| 1 | fail |
| 2 | fail |
| 3 | pass |
| 4 | fail |
| 5 | pass |
| 6 | fail |

## Experiment 1: frame map of the read test (one core, fresh state)

M2 and M3: share of plane lines whose cache set holds more of the k planes' lines than it has ways (L2, L3), at the power-of-two pitch; medians over processes. Contiguity: share of consecutive virtual pages that are physically consecutive. D: share of pages whose frame offset (frame minus virtual page, mod the L2 colors) differs from the previous page's. Gap: BW(37-line pad) / BW(power of two), with 95% intervals.

| k | M2 addr | M2 rand | M3 addr | M3 rand | contig addr | contig rand | D addr | D rand | gap addr | gap rand |
|---|---|---|---|---|---|---|---|---|---|---|
| 1 | – | – | – | – | 0.98 | 0.00 | 0.01 | 0.94 | 0.99 [0.96, 1.03] | 0.99 [0.99, 1.00] |
| 16 | 0.94 | 0.00 | 0.88 | 0.00 | 0.98 | 0.00 | 0.01 | 0.94 | 4.77 [4.43, 5.10] | 1.71 [1.70, 1.78] |
| 24 | 0.96 | 0.00 | 0.89 | 0.00 | 0.98 | 0.00 | 0.01 | 0.94 | 9.75 [8.75, 11.05] | 2.94 [2.71, 3.26] |
| 32 | 0.96 | 0.00 | 0.88 | 0.00 | 0.98 | 0.00 | 0.01 | 0.94 | 19.34 [17.69, 22.05] | 2.98 [2.96, 3.31] |
| 47 | 0.97 | 0.01 | 0.92 | 0.00 | 0.98 | 0.00 | 0.01 | 0.94 | 14.71 [12.98, 16.35] | 2.45 [2.36, 2.69] |
| 64 | 0.97 | 0.04 | 0.91 | 0.00 | 0.98 | 0.00 | 0.01 | 0.94 | 10.45 [9.06, 11.50] | 2.07 [2.04, 2.26] |
| 141 | 0.97 | 0.65 | 0.92 | 0.00 | 0.98 | 0.00 | 0.01 | 0.94 | 11.09 [9.91, 12.04] | 2.36 [2.33, 2.51] |

Stripes (address order, power of two): Spearman over all stripes of all timing processes between stripe M2 and stripe read time (registered), and with each time divided by its process's median (reported).

| k | stripes | rho (registered) | rho within process | SD of stripe M2 |
|---|---|---|---|---|
| 16 | 384 | 0.43 | 0.41 | 0.15 |
| 32 | 192 | 0.59 | 0.56 | 0.08 |
| 47 | 144 | 0.44 | 0.45 | 0.05 |

**Verdict: fail.**

## Experiment 2: allocator states (A76, 47 planes)

q = gap(random order) / gap(address order), gap = BW(37-line pad) / BW(power of two), with 95% intervals; M2 and contiguity at the power-of-two pitch, medians over processes. First process: minutes after boot at the state's first measurement (earliest over boots).

| state | threads | gap addr | gap rand | q | M2 addr | M2 rand | M3 addr | contig addr | first process (min) |
|---|---|---|---|---|---|---|---|---|---|
| fresh | 1 | 14.71 [12.98, 16.34] | 2.45 [2.36, 2.69] | 0.17 [0.15, 0.19] | 0.97 | 0.01 | 0.92 | 0.98 | 1.2 |
| fresh | 4 | 9.64 [9.26, 10.67] | 1.76 [1.73, 1.89] | 0.18 [0.17, 0.20] | 0.97 | 0.01 | 0.94 | 0.99 | 1.2 |
| late | 1 | 13.10 [12.42, 13.84] | 2.45 [2.44, 2.47] | 0.19 [0.18, 0.20] | 0.96 | 0.01 | 0.82 | 0.96 | 45.8 |
| late | 4 | 8.95 [8.54, 9.23] | 1.76 [1.75, 1.77] | 0.20 [0.19, 0.21] | 0.96 | 0.01 | 0.82 | 0.96 | 45.8 |
| frag | 1 | 2.47 [2.44, 2.49] | 2.46 [2.44, 2.48] | 1.00 [0.98, 1.01] | 0.01 | 0.01 | 0.00 | 0.02 | 65.8 |
| frag | 4 | 1.77 [1.75, 1.79] | 1.78 [1.76, 1.79] | 1.01 [0.99, 1.02] | 0.01 | 0.01 | 0.00 | 0.02 | 65.8 |
| compact | 1 | 7.10 [4.51, 7.43] | 2.46 [2.44, 2.47] | 0.35 [0.33, 0.55] | 0.81 | 0.01 | 0.42 | 0.81 | 81.1 |
| compact | 4 | 5.31 [3.33, 5.35] | 1.77 [1.76, 1.78] | 0.33 [0.33, 0.53] | 0.81 | 0.01 | 0.42 | 0.81 | 81.1 |

Pooled cells (boot, state, k = 16, 32, 47; address order): Spearman 0.87 over 36 cells.

Failure patterns named in advance: 4 thread(s): the 47-plane address-order gap differs between fresh and late while M2 does not (0.97 vs 0.96).

**Verdict: fail.**

## Experiment 3: write order on 4 A76 cores (fresh state)

Instrument check: BW(k = 1, 37-line pad, address order) / the 16-byte read loop on the same cores (valid if 0.9–1.1). One-core rows for comparison.

| threads | k | instrument check | gap addr | gap rand | q |
|---|---|---|---|---|---|
| 1 | 16 | 1.12 [1.09, 1.13] | 4.77 [4.43, 5.10] | 1.71 [1.70, 1.78] | 0.36 [0.34, 0.39] |
| 1 | 32 | 1.12 [1.09, 1.13] | 19.34 [17.73, 22.24] | 2.98 [2.95, 3.32] | 0.15 [0.14, 0.18] |
| 1 | 47 | 1.12 [1.09, 1.13] | 14.71 [13.00, 16.36] | 2.45 [2.36, 2.68] | 0.17 [0.15, 0.19] |
| 4 | 16 | 0.91 [0.86, 1.04] | 4.48 [4.31, 5.29] | 1.57 [1.51, 1.76] | 0.35 [0.30, 0.40] |
| 4 | 32 | 0.91 [0.86, 1.04] | 12.29 [11.48, 13.47] | 1.95 [1.95, 2.10] | 0.16 [0.15, 0.18] |
| 4 | 47 | 0.91 [0.86, 1.04] | 9.64 [9.27, 10.67] | 1.76 [1.73, 1.89] | 0.18 [0.16, 0.20] |

**Verdict: pass.**

## Experiment 4: which buffer carries the kernel's gain (median kernel)

Layouts: 1 power of two, address order; 2 random order for every large buffer; 3 random order for the input stack only; 4 random order for every large buffer but the stack; 5 padded, address order; 6 padded, random order. Share = (t1 − tx) / (t1 − t2), with 95% intervals. Evaluated where layout 2 saves at least 10% of layout 1's time. Stack M2 in layouts 1–6.

| state | core | threads | layout 2 saves | layout 3 share | layout 4 share | stack color load (3) | t6 / t5 − 1 (%) | stack M2 1–6 | verdict |
|---|---|---|---|---|---|---|---|---|---|
| fresh | a76 | 1 | 65% | 1.00 [0.99, 1.00] | 0.02 [-0.08, 0.09] | 0.14 | -8.9 | 1.00 / 0.01 / 0.01 / 1.00 / 0.00 / 0.00 | fail |
| fresh | a76 | 4 | 72% | 1.00 [1.00, 1.00] | 0.01 [-0.08, 0.08] | 0.13 | -4.6 | 1.00 / 0.01 / 0.01 / 1.00 / 0.00 / 0.00 | pass |
| fresh | a55 | 1 | 50% | 1.00 [0.99, 1.00] | -0.00 [-0.01, 0.01] | 0.20 | -0.5 | 1.00 / 0.84 / 0.84 / 1.00 / 0.00 / 0.00 | pass |
| fresh | a55 | 4 | 49% | 1.00 [0.99, 1.01] | -0.00 [-0.02, 0.01] | 0.20 | -0.1 | 1.00 / 0.84 / 0.84 / 1.00 / 0.00 / 0.00 | pass |
| late | a76 | 1 | 63% | 1.00 [1.00, 1.00] | -0.02 [-0.04, 0.01] | 0.13 | -6.0 | 1.00 / 0.01 / 0.01 / 1.00 / 0.00 / 0.00 | fail |
| late | a76 | 4 | 70% | 1.00 [1.00, 1.00] | 0.00 [-0.03, 0.03] | 0.13 | -3.4 | 1.00 / 0.01 / 0.01 / 1.00 / 0.00 / 0.00 | pass |
| late | a55 | 1 | 50% | 1.00 [1.00, 1.01] | -0.00 [-0.02, 0.01] | 0.20 | 0.0 | 1.00 / 0.84 / 0.84 / 1.00 / 0.00 / 0.00 | pass |
| late | a55 | 4 | 50% | 1.00 [0.99, 1.01] | 0.01 [-0.02, 0.03] | 0.20 | 0.2 | 1.00 / 0.84 / 0.84 / 1.00 / 0.00 / 0.00 | pass |
| frag | a76 | 1 | 0% | -0.87 [-6.02, 8.42] | 1.06 [-5.64, 6.98] | 0.13 | -0.3 | 0.01 / 0.01 / 0.01 / 0.01 / 0.00 / 0.00 | not evaluated (layout 2 saves < 10%) |
| frag | a76 | 4 | 0% | 0.88 [-3.33, 3.87] | -0.18 [-4.29, 4.23] | 0.13 | 0.1 | 0.01 / 0.01 / 0.01 / 0.01 / 0.00 / 0.00 | not evaluated (layout 2 saves < 10%) |
| frag | a55 | 1 | 0% | -0.76 [-14.52, 10.82] | 2.04 [-13.49, 15.25] | 0.20 | -0.3 | 0.84 / 0.84 / 0.84 / 0.84 / 0.00 / 0.00 | not evaluated (layout 2 saves < 10%) |
| frag | a55 | 4 | -0% | -0.91 [-9.94, 19.76] | -0.95 [-10.53, 22.62] | 0.20 | -0.1 | 0.85 / 0.84 / 0.84 / 0.84 / 0.00 / 0.00 | not evaluated (layout 2 saves < 10%) |
| compact | a76 | 1 | 55% | 1.00 [0.99, 1.01] | 0.00 [-0.93, 0.47] | 0.13 | -5.8 | 1.00 / 0.01 / 0.01 / 1.00 / 0.00 / 0.00 | pass |
| compact | a76 | 4 | 65% | 1.00 [0.99, 1.00] | -0.02 [-1.28, 0.56] | 0.13 | -1.4 | 1.00 / 0.01 / 0.01 / 1.00 / 0.00 / 0.00 | pass |
| compact | a55 | 1 | 47% | 1.00 [0.98, 1.02] | 0.01 [-1.13, 0.51] | 0.20 | 0.1 | 1.00 / 0.85 / 0.84 / 1.00 / 0.00 / 0.00 | pass |
| compact | a55 | 4 | 48% | 1.00 [0.99, 1.00] | 0.01 [-0.47, 0.34] | 0.20 | -0.0 | 1.00 / 0.84 / 0.84 / 1.00 / 0.00 / 0.00 | pass |

Median times (reported): layouts 1 and 5 in ms, and the speedup t1 / tx of layouts 2 to 6.

| state | core | threads | t1 (ms) | t5 (ms) | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|---|---|---|
| fresh | a76 | 1 | 248.8 | 73.7 | 2.86 | 2.85 | 1.01 | 3.37 | 3.70 |
| fresh | a76 | 4 | 91.7 | 26.9 | 3.63 | 3.63 | 1.01 | 3.41 | 3.57 |
| fresh | a55 | 1 | 1119.1 | 411.7 | 1.98 | 1.98 | 1.00 | 2.72 | 2.73 |
| fresh | a55 | 4 | 291.3 | 101.7 | 1.98 | 1.98 | 1.00 | 2.86 | 2.87 |
| late | a76 | 1 | 237.9 | 71.9 | 2.73 | 2.73 | 0.99 | 3.31 | 3.52 |
| late | a76 | 4 | 84.9 | 26.6 | 3.36 | 3.37 | 1.00 | 3.19 | 3.30 |
| late | a55 | 1 | 1117.4 | 410.3 | 1.99 | 1.99 | 1.00 | 2.72 | 2.72 |
| late | a55 | 4 | 291.4 | 101.5 | 1.99 | 1.99 | 1.00 | 2.87 | 2.87 |
| frag | a76 | 1 | 87.1 | 67.5 | 1.00 | 1.00 | 1.00 | 1.29 | 1.29 |
| frag | a76 | 4 | 25.3 | 25.7 | 1.00 | 1.00 | 1.00 | 0.98 | 0.98 |
| frag | a55 | 1 | 565.0 | 409.8 | 1.00 | 1.00 | 1.00 | 1.38 | 1.38 |
| frag | a55 | 4 | 147.3 | 101.6 | 1.00 | 1.00 | 1.00 | 1.45 | 1.45 |
| compact | a76 | 1 | 194.8 | 71.4 | 2.23 | 2.24 | 1.00 | 2.73 | 2.90 |
| compact | a76 | 4 | 71.4 | 26.1 | 2.83 | 2.82 | 0.99 | 2.74 | 2.77 |
| compact | a55 | 1 | 1059.1 | 409.4 | 1.88 | 1.88 | 1.00 | 2.59 | 2.58 |
| compact | a55 | 4 | 280.7 | 101.6 | 1.91 | 1.91 | 1.01 | 2.76 | 2.76 |

**Verdict: fail.**

## Experiment 5: hand-placed frames (A76, one core, one stripe per k)

GB/s at the power-of-two pitch and with the 37-line pad (medians), gap = BW(pad) / BW(power of two) with its 95% interval, and the built layout's M2, M3 and contiguity; L2 refills per line from the counter processes.

| placement | k | GB/s pow2 | GB/s pad | gap | M2 | M3 | contig | L2 refills/line |
|---|---|---|---|---|---|---|---|---|
| ordered | 16 | 4.58 | 8.43 | 1.84 [1.81, 1.85] | 0.00 | 0.00 | 0.64 | 0.49 |
| ordered | 32 | 1.85 | 6.67 | 3.60 [3.54, 3.66] | 0.64 | 0.00 | 0.77 | 3.36 |
| ordered | 47 | 1.70 | 5.32 | 3.13 [3.08, 3.19] | 0.76 | 0.03 | 0.83 | 5.55 |
| shuffled | 16 | 4.89 | 8.39 | 1.71 [1.71, 1.73] | 0.00 | 0.00 | 0.00 | 0.27 |
| shuffled | 32 | 2.26 | 6.67 | 2.95 [2.92, 2.97] | 0.00 | 0.00 | 0.00 | 0.91 |
| shuffled | 47 | 2.32 | 5.28 | 2.28 [2.26, 2.31] | 0.01 | 0.00 | 0.00 | 0.90 |
| rand4k | 16 | 4.87 | 8.38 | 1.72 [1.71, 1.73] | 0.00 | 0.00 | 0.00 | 0.27 |
| rand4k | 32 | 2.26 | 6.66 | 2.94 [2.93, 2.96] | 0.00 | 0.00 | 0.00 | 0.91 |
| rand4k | 47 | 2.31 | 5.29 | 2.29 [2.27, 2.31] | 0.01 | 0.00 | 0.00 | 0.90 |
| samel2 | 16 | 1.83 | 8.41 | 4.59 [4.55, 4.62] | 1.00 | 0.00 | 0.00 | 4.36 |
| samel2 | 32 | 1.21 | 6.66 | 5.50 [5.42, 5.55] | 1.00 | 0.06 | 0.00 | 9.01 |
| samel2 | 47 | 1.03 | 5.29 | 5.12 [5.02, 5.19] | 1.00 | 0.49 | 0.00 | 9.76 |
| samel3 | 16 | 1.53 | 8.41 | 5.48 [5.43, 5.50] | 1.00 | 1.00 | 0.00 | 4.25 |
| samel3 | 32 | 0.31 | 6.69 | 21.35 [21.16, 21.53] | 1.00 | 1.00 | 0.00 | 9.50 |
| samel3 | 47 | 0.36 | 5.31 | 14.67 [14.52, 14.75] | 1.00 | 1.00 | 0.00 | 7.49 |
| graded6 | 47 | 2.32 | 5.31 | 2.29 [2.28, 2.30] | 0.00 | 0.00 | 0.00 | 0.79 |
| graded8 | 47 | 2.31 | 5.30 | 2.30 [2.28, 2.32] | 0.00 | 0.00 | 0.00 | 0.88 |
| graded12 | 47 | 2.18 | 5.30 | 2.42 [2.39, 2.46] | 0.26 | 0.00 | 0.00 | 1.61 |
| graded24 | 47 | 1.87 | 5.28 | 2.83 [2.76, 2.93] | 0.51 | 0.00 | 0.00 | 3.54 |

M2 against L2 refills per line over the placement cells (reported): Spearman 0.92 (19 cells).

**Verdict: pass.**

## Experiment 6: counter calibration (one core)

Events per read, medians over processes. randline expects 1 to 1.125 refills per read at each level (the 1/8 is one page-table line per eight pages, if the counters count walks); pass within 10% of that range. l1set with 12 lines expects about 1 L1 refill per read and about 0 at the L2 and L3; pass within 0.1 of those. The va and pa rows say which address indexes the L1 above the page offset: the matched address crowds one set (about 1 refill per read) if the L1 uses it.

| core | test | processes | L1 accesses | L1 refills | L2 refills | L3 refills | walks |
|---|---|---|---|---|---|---|---|
| a55 | randline | 9 | 2.000 | 1.000 | 1.126 | 1.086 | 1.000 |
| a55 | l1set (both, 12 lines) | 9 | 5.000 | 0.862 | 0.000 | 0.000 | 0.000 |
| a55 | l1set (both, 5 lines) | 9 | 5.018 | 0.417 | 0.000 | 0.000 | 0.000 |
| a55 | l1set (va, default lines) | 9 | 5.021 | 0.658 | 0.000 | 0.000 | 0.000 |
| a55 | l1set (pa, default lines) | 9 | 5.012 | 0.000 | 0.000 | 0.000 | 0.000 |
| a76 | randline | 9 | 1.000 | 1.000 | 1.158 | 1.176 | 1.032 |
| a76 | l1set (both, 12 lines) | 9 | 4.128 | 0.984 | 0.000 | 0.000 | 0.000 |
| a76 | l1set (both, 5 lines) | 9 | 4.001 | 0.182 | 0.000 | 0.000 | 0.000 |
| a76 | l1set (va, default lines) | 9 | 4.188 | 0.999 | 0.000 | 0.000 | 0.000 |
| a76 | l1set (pa, default lines) | 9 | 4.000 | 0.000 | 0.000 | 0.000 | 0.000 |

One-plane sequential read (k = 1, 64-byte groups), refills per line, L1 / L2 / L3: a55: 0.007 / 1.003 / 0.968; a76: 0.582 / 0.509 / 1.003

**Verdict: fail.**
