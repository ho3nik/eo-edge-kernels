# Report

This is the plain-language write-up. Every number with its confidence interval, and every test, including the ones that failed or came out inconclusive, is in [docs/full-results.md](docs/full-results.md).

## What I was trying to find out

My watershed-monitoring pipeline builds a cloud-free vegetation map for each growing season. For every pixel it takes NDVI, a measure of how green the plants are, from each satellite photo of the season, and keeps the middle value, the median. In the test area here a season has 47 photos. I rewrote that step in C for small ARM boards like the Raspberry Pi 5. Reading 47 photos at once turned out to be much slower than reading a few, so I set out to find out why.

So far everything ran on one x86 cloud machine. The ARM boards are next.

In short, storing the photos exactly 2 MiB apart makes reading them 3.1× slower, and a 2.3 KB gap after each photo fixes it. The cause is conflicts in the L2 cache, which depend on where the operating system puts each memory page. The other suspects are ruled out.

None of this is a new phenomenon. Power-of-two spacing has been known to cause cache conflicts for a long time, and padding is a standard compiler fix for it (Rivera and Tseng, PLDI 1998). Kessler and Hill described in 1992 how the physical page that data lands on decides which cache sets it uses (ACM TOCS). What I did is measure what it costs this pipeline and pin down which part of the chip is responsible.

## The slowdown

![read speed against the number of streams](docs/figures/fig_kstream_vm-x86.png)

A stream here is one photo read from start to end. The benchmark reads k streams at once, 16 bytes from each in turn, the way the median does. In the left panel (one thread), the orange line has the photos exactly 2 MiB apart and the blue line adds the gap. Up to 16 streams they stay close. Past that the orange line drops.

At 47 streams it reads 4.2 GB/s (gigabytes per second) against 13.0 GB/s with the gap. That's 3.1× slower [2.86, 3.23]; numbers in brackets are 95% confidence intervals. At 141 streams it's 2.0 GB/s, 5.3× slower. With 2 MB memory pages instead of 4 KB ones, the slowdown at 47 streams grows to 4.1×.

## The fix

The gap is 37 cache lines of 64 bytes each, 2.3 KB in total, after each photo. That's 0.1% more memory. With the gap, reading stays between 12.8 and 13.5 GB/s up to 47 streams, and above 10 GB/s at 141.

It helps the real code too. The fused kernel starts from three raw bands per photo, so it reads 141 streams from 200 MB. The gap makes it 1.60× faster on one thread [1.54, 1.71]. The 47-stream median kernel doesn't change on this machine (1.06×, within noise). Its 94 MB of data fits in the 260 MB L3 cache, so it's read from there rather than from main memory. The boards' largest caches hold 2–3 MB, so on the boards the data won't fit.

## Why it happens

The L2 cache is the processor's second level of on-chip memory, 2 MB per core here. It's split into 2048 sets of 16 slots, and each 64-byte line can only go into one set, picked by bits 6 to 16 of its physical address. Bits 6 to 11 are the position inside a 4 KB page, so for photos exactly 2 MiB apart they're identical at the same pixel. Bits 12 to 16 depend on which physical page the operating system handed out. Their value is called the page's color, and there are 32 colors.

If the same page of every photo has the same color, the same pixel of all 47 photos fights over one set of 16 slots. Every read then pushes out data that's needed again soon. It's like giving 47 people one row of 16 lockers.

I checked this two ways.

With 2 MB pages, every address bit below bit 21 comes straight from the program's layout, so all photos share a color. A gap of 2048 lines moves only bits 17 and up, and it recovers none of the slowdown (0.99× at 47 streams). The 37-line gap moves bits 6 to 16 and recovers all of it.

With 4 KB pages, I picked the physical page behind every page of the program myself, using a pool of 2 MB pages and the `mremap` system call. The program's addresses stay the same in every layout. Only the physical pages change.

Table 1. Slowdown at 47 streams for each physical layout.

| Physical layout | Slowdown |
|---|---|
| the default: pages first written front to back | 3.37× |
| pages placed at random | 1.10× |
| contiguous runs of 64 pages, colors random | 1.08× |
| the same color for the same page of every photo, pages scattered | 4.15× |
| whole 2 MB blocks, which match every bit below bit 21 | 4.46× |

Matching the colors alone brings back the whole slowdown. Contiguous memory with random colors costs almost nothing. Matching bits 17 to 20 as well adds nothing (4.01× against 4.15×). The L3 cache's slice selection and main memory use those higher bits, so they're out too.

## What it isn't

![bandwidth recovered by gaps of 1, 37 and 64 cache lines](docs/figures/fig_pads_vm-x86.png)

Before this experiment I predicted the cause was the TLB, the processor's cache of address translations. A gap of one cache line leaves the photos' TLB conflicts in place. A gap of one page (64 lines) leaves their L1 cache conflicts in place. In the figure, both track the full 37-line gap up to 64 streams. At 47 streams the 1-line gap recovers 89% of the slowdown and the 64-line gap recovers 84%. So up to 64 streams it's neither the TLB nor the L1 cache, and my prediction was wrong.

## Is the code right?

| Check | Result |
|---|---|
| Every kernel, variant and layout against a NumPy reference, on x86 | 52 of 52 |
| The same on three ARM builds, run under emulation | 52 of 52 on each |
| Decoding all 141 compressed image tiles | identical bytes on all four builds |
| Integer kernels | bit-exact |
| Benchmark loops read exactly the bytes they should | 216 of 216 on each build |

## Other speedups

- The vector (SIMD) version of the median, which works on many pixels per instruction, is 8.4× faster than the scalar one [6.8, 9.3].
- Computing NDVI inside the median kernel, instead of in a separate pass, makes it 1.39× faster on one thread [1.20, 1.45] and 1.23× faster on two.
- The whole pipeline takes about 400 ms on two threads for the study's 123 MB of compressed input, and the median is 33 ms of that. Decompressing the photos takes 9.4× as long as the median [7.9, 12.0]. The design predicted at least 3×, so this supports the prediction, and the Pi 5 run will decide it. Decompression is what to speed up next.

## What the Pi 5 should show

This part is a prediction, not a measurement. A cache model replays the benchmark's exact addresses through the Pi 5's documented caches, with pages placed at random. I committed its output before any board run. The Pi 5 uses 16 KB pages by default, which leaves its L2 only 4 colors, so 47 photos can't spread out even when their pages land at random. Without the gap, the model says each 64-byte line gets fetched about 4 times instead of once, nearly once per 16-byte read.

Table 2. Predicted misses per 64-byte line on the Pi 5, 16 KB pages, pages placed at random.

| Streams | L1, no gap | L1, with gap | L2, no gap | L2, with gap |
|---|---|---|---|---|
| 47 | 4.00 | 1.00 | 3.83 | 1.00 |
| 141 | 4.00 | 1.00 | 4.00 | 1.00 |

On x86 the same model predicted conflicts earlier than they showed up in read speed, so the Pi 5 run is the real test.

## Keeping myself honest

I committed each prediction and its pass/fail rule to git, and tagged it, before running the experiment that tests it. Times are UTC on 29 November 2026.

| Tag | Commit | Committed | What it fixed in advance |
|---|---|---|---|
| `prereg-devhost-knee` | e53e3cc | 09:04 | where the slowdown starts, and the effect of page size |
| `prereg-devhost-pads` | 9e2b6c9 | 11:21 | the gap experiment and the TLB prediction |
| `prereg-model` | 0300dac | 11:40 | the cache model's predictions for every board |
| `prereg-v61` | b9dba3e | 13:19 | the rules that split the slowdown, test the 2048-line gap, and compare the model with the data |
| `prereg-v62` | ac36b72 | 14:17 | the rule revised for the Pi 5's 16 KB pages |
| `prereg-v63` | e82f569 | 14:35 | the physical-layout test |

Each measurement runs in several separate processes, 8 for most, in random order. The confidence intervals come from the spread across processes.

I also found and fixed eight problems that would have given plausible but wrong results. In one, the metadata of 9 of the 47 scenes wrongly said a reflectance offset was still in the pixels, so the code would have subtracted it twice. The offset is now read from the pixels themselves. The full results list all eight.

## What's still open

- Everything so far comes from one x86 cloud machine, booted once. Next are the Raspberry Pi 5, the Orange Pi 5 Pro and the Jetson Nano, with hardware counters. The model's predictions for every board are in the full results.
- On this machine the default layout crowds colors, yet the program's own view of its physical pages shows nearly random colors. My best guess is that the hypervisor, the software running the virtual machine, hands out host memory in the order the program first writes it. The boards have no hypervisor.
- The cache model predicts conflicts from 16 streams on. With random pages, the measured slowdown only shows up at 141 streams. The boards' counters will tell whether those predicted misses don't happen or just don't cost much.
