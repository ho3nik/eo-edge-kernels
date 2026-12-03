# Report

This is the plain-language write-up. Every number with its interval, and every test, including the ones that failed or came out inconclusive, is in [docs/full-results.md](docs/full-results.md). The board's generated tables are in [results/analysis-rk3588/summary.md](results/analysis-rk3588/summary.md).

## What I was trying to find out

My watershed-monitoring pipeline builds a cloud-free vegetation map for each growing season. For every pixel it takes NDVI, a measure of how green the plants are, from each satellite image of the season, and keeps the middle value, the median. In the test area a season has 47 images. I rewrote that step in C for small ARM boards. Reading 47 images at once turned out to be much slower than reading a few, so I set out to find out why.

I first studied the problem on an x86 cloud machine. Then I ran the full set of experiments on an Orange Pi 5 Pro, three times, rebooting the board in between.

In short, storing the images exactly 2 MiB apart makes the real median kernel 2.2 to 2.7 times slower on the board, and a 2.3 KB gap after each image fixes it. The slowdown comes from cache-set conflicts. Linux makes them worse by giving neighboring pages neighboring physical frames, which carries the conflicts into the L2 cache. What remains comes from address bits that no page placement can change.

None of this is a new phenomenon. Power-of-two spacing has been known to cause cache conflicts for a long time, and padding is a standard compiler fix for it (Rivera and Tseng, PLDI 1998). Kessler and Hill showed in 1992 how the physical page that data lands on decides which cache sets it uses (ACM TOCS). They also evaluated "page coloring", an older placement from MIPS systems that gives each page a frame with the same cache-set bits as its virtual address. Linux's neighboring frames can do part of the same thing by accident: in the median kernel's memory every image ended up with the same set bits, and in the part of the read test's memory that I sampled, about a quarter of the images shared the busiest set group, against an eighth with scattered pages. What I did is measure what this costs the pipeline on a real embedded board and pin down which part of the chip is responsible.

## The board

The Orange Pi 5 Pro has a Rockchip RK3588S chip with four fast Cortex-A76 cores at 2.256 GHz and four small Cortex-A55 cores at 1.8 GHz. Each A76 core has a 64 KB L1 data cache and a 512 KB L2. Each A55 core has a 32 KB L1 data cache and a 128 KB L2. All eight cores share a 3 MB L3. The board ran Linux 6.1.43 with 4 KB pages. The clock speeds were fixed at their maximum, and any run during which the chip slowed itself down from heat was thrown out. That happened to 59 of 4,774 runs in the first boot, and to none after I added a fan.

## The slowdown

![read speed against the number of images read at once](docs/figures/board_bandwidth_a76.png)

The benchmark reads k images at once, 16 bytes from each in turn, the way the median does. The orange line has the images exactly 2 MiB apart. The blue line adds the 2.3 KB gap, which is 37 cache lines of 64 bytes. The chart shows the four fast cores working together.

With one or two images the two lines match. From four images on, the orange line falls behind. At 32 images it reads 7.9 times slower. At the workload's 47 images it reads 7.2 times slower [6.4, 7.8]. Numbers in brackets are bootstrap intervals over the three boots; with three boots they are about the spread between boots. The blue line slows down too as k grows, but it stays within 2.7 times of its single-image speed.

## Why: Linux's page placement

A cache is split into sets, and each 64-byte line of data can only go into one set, picked by some bits of its address. The L1 cache picks its set mostly from the address bits inside a 4 KB page, which are the same in the address the program sees (the virtual address) and in the actual location in the memory chips (the physical address). The larger caches pick their sets from the physical address, and the operating system decides which physical frame holds each page of the program.

Images exactly 2 MiB apart share every set bit of their virtual addresses. Whether they also share them physically depends on the frames Linux hands out. So the benchmark first writes its memory in one of two orders: front to back, as programs normally fill an array, or in random order. The program's addresses stay the same in both. I read the frames back from `/proc/self/pagemap`.

![the slowdown with pages written in order and in random order](docs/figures/board_page_order_a76.png)

Written front to back, 88% of the pages on the A76 runs sat right after the previous page in physical memory (93% on the A55), so images 2 MiB apart can keep the same set bits physically too. On one fast core at 47 images, the slowdown is 9.8 times with the pages in order and 2.3 times with them scattered.

The event counters, which count what the hardware does, point at the L2. With the pages in order, the A76's L2 refills 8.7 times more lines [8.3, 8.9] than with them scattered. The shared L3 refills 4.2 times more. On the A55 the L2 refills barely change (1.1 times) while the L3 refills rise 2.9 times, so there the physical part of the slowdown sits in the shared L3.

## The part page placement can't fix

![bandwidth recovered by gaps of 1, 37 and 64 cache lines](docs/figures/fig_pads_rk-a76.png)

Even with scattered pages, a 2.3 times slowdown remains on one fast core. Two more gap sizes show where it lives.

- A 1-line gap moves each image to a different cache set but keeps it in the same TLB set. (The TLB is the small cache that remembers where each page lives.)
- A 64-line gap, exactly one page, moves the images to different pages but keeps the address bits inside the page aligned.

With scattered pages at 47 images, the 1-line gap recovers 93% of what the full gap recovers, and the 64-line gap recovers 4%. So at 47 images the TLB isn't the cause on the fast cores, because all 47 pages fit in their 48-entry first-level data TLB, and the rest of the slowdown comes from the address bits inside the page (bits 6 to 11). Those bits make up most of the A76's L1 set number and part of its L2 set number, and they are the same for every image wherever Linux puts it. Only a gap changes them.

Before the experiments I predicted that the TLB was the cause. I committed that prediction to git, and on the fast cores it was wrong. On the small cores, by contrast, the 1-line gap recovers only 32% with scattered pages, so there the TLB does play a part.

## The real kernels

Table 1. Speedup over the 2 MiB layout, with bootstrap intervals over three boots.

| Kernel | Cores | Threads | With the gap | Pages scattered, no gap | Each pixel's dates stored together |
|---|---|---|---|---|---|
| Median, 47 images | A76 | 1 | 2.38 [1.96, 2.55] | 1.91 [1.58, 1.97] | 3.53 [2.90, 3.70] |
| | A76 | 4 | 2.22 [1.75, 2.44] | 2.27 [1.79, 2.42] | 4.62 [3.63, 4.92] |
| | A55 | 1 | 2.57 [2.44, 2.66] | 1.87 [1.77, 1.94] | 5.42 [5.13, 5.61] |
| | A55 | 4 | 2.74 [2.69, 2.81] | 1.90 [1.86, 1.94] | 5.66 [5.52, 5.80] |
| Fused NDVI and median, 141 images | A76 | 1 | 1.61 [1.55, 1.74] | 1.20 [1.15, 1.29] | 3.22 [3.07, 3.40] |
| | A76 | 4 | 1.78 [1.69, 1.93] | 1.32 [1.25, 1.44] | 3.67 [3.47, 3.99] |
| | A55 | 1 | 1.91 [1.83, 2.11] | 1.19 [1.14, 1.31] | 3.04 [2.92, 3.34] |
| | A55 | 4 | 2.18 [2.03, 2.34] | 1.26 [1.18, 1.35] | 3.51 [3.35, 3.76] |

The slowdown survives in the real kernels. On the median kernel, scattering the pages with no gap saves 82% of the time the gap saves on one fast core. On four fast cores the two speedups are the same within the boot spread (2.27 and 2.22 times). On the small cores it saves about three quarters. Storing each pixel's dates together avoids the strided reads altogether and is the fastest layout. The fused kernel computes NDVI from two bands and a cloud mask for each date, so it reads 141 planes, and it gains less from scattered pages.

![the median and fused kernels for each layout on the fast cores](docs/figures/fig_ladder_rk-a76.png)

In this chart pow2 is the 2 MiB layout, pad adds the gap, blk stores each pixel's dates together, and "+pf" adds software prefetching, which asks the processor to load data before the code needs it. Prefetching adds 1.8 times on top of the gap on the small cores and 1.1 times on the fast ones.

## The small cores

The A55 cores run instructions strictly in order, and that matters for one of the pre-registered checks. The check compares the benchmark reading a single image with a plain read loop, and requires the two to be within 10% of each other. On the fast cores the check passes with four threads (0.91) and narrowly fails with one (1.11), for a reason I haven't found. On the small cores it fails at 0.75. The check only gates the slowdown verdicts. The touch-order verdicts compare two slowdowns measured with the same loop, so they stand, and on both kinds of core they call the effect physical at every image count.

The reason is in the machine code. To keep the 16-byte reads from being merged, the benchmark's loop puts each load right before the add that uses its value. An out-of-order core like the A76 hides that. An in-order core waits on every load. The plain loop issues eight loads before it uses any of them. So I report the small cores' benchmark numbers, but I don't count them as confirmed, and their conclusions above rest on the real kernels and the event counters.

## Is the code right?

| Check | Result |
|---|---|
| Every kernel, variant and layout against a NumPy reference, on the Orange Pi 5 Pro | 52 of 52, on both core types, in every boot |
| The same on x86 | 52 of 52 |
| The same on three ARM builds, run under emulation | 52 of 52 on each |
| Decoding all 141 compressed image tiles | identical bytes on all four builds |
| Integer kernels | bit-exact |
| Benchmark loops read exactly the bytes they should | 216 of 216 on each build |

## What the x86 machine showed first

The first measurements ran on an x86 cloud virtual machine with 2 MB of L2 per core. There, at 47 images, the 2 MiB layout read 3.1 times slower [2.86, 3.23]. At 141 images it read 5.3 times slower. With 2 MB memory pages, which almost remove TLB misses, the slowdown at 47 images grew to 4.1 times, so the TLB wasn't the cause there either.

On that machine I also placed the physical page behind every page of the program myself, using a pool of 2 MB pages and the `mremap` system call. The program's addresses stayed the same in every layout. Only the physical pages changed.

Table 2. Slowdown at 47 images for each physical layout on the x86 machine.

| Physical layout | Slowdown |
|---|---|
| the default: pages first written front to back | 3.37× |
| pages placed at random | 1.10× |
| contiguous runs of 64 pages, colors random | 1.08× |
| the same color for the same page of every image, pages scattered | 4.15× |
| whole 2 MB blocks, which match every bit below bit 21 | 4.46× |

A page's color is the value of the address bits that pick the L2 set above the 4 KB page offset, bits 12 to 16 on that machine. Matching the colors alone brought back the whole slowdown, and contiguous memory with random colors cost almost nothing.

One puzzle stayed open on the x86 machine. Its default layout crowded the colors, yet the program's own view of its physical pages showed nearly random colors. My guess was that the hypervisor, the software running the virtual machine, hands out host memory in the order the program first writes it. The board has no hypervisor, and it showed that Linux's own allocator hands out neighboring frames to pages written in order.

## Other speedups

These come from the x86 machine.

- The vector (SIMD) version of the median, which works on many pixels per instruction, is 8.4× faster than the scalar one [6.8, 9.3].
- Computing NDVI inside the median kernel, instead of in a separate pass, makes it 1.39× faster on one thread [1.20, 1.45] and 1.23× faster on two.
- The whole pipeline takes about 400 ms on two threads for the study's 123 MB of compressed input, and the median is 33 ms of that. Decompressing the images takes 9.4× as long as the median [7.9, 12.0]. Decompression is what to speed up next.

## What the Pi 5 should show

This part is a prediction, not a measurement. A cache model replays the benchmark's exact addresses through the Pi 5's documented caches, with pages placed at random. I committed its output before any board run. The Pi 5 uses 16 KB pages by default, which leaves its L2 only 4 colors, so 47 images can't spread out even when their pages land at random. Without the gap, the model says each 64-byte line gets fetched about 4 times instead of once.

Table 3. Predicted misses per 64-byte line on the Pi 5, 16 KB pages, pages placed at random.

| Images | L1, no gap | L1, with gap | L2, no gap | L2, with gap |
|---|---|---|---|---|
| 47 | 4.00 | 1.00 | 3.83 | 1.00 |
| 141 | 4.00 | 1.00 | 4.00 | 1.00 |

On the Orange Pi the same model agreed with 71% of the measured fast-core ratios and 70% of the small-core ratios, so the Pi 5 run is still the real test.

## Keeping myself honest

I committed each prediction and its pass/fail rule to git, and tagged it, before running the experiment that tests it. Times are UTC on 29 November 2026. The Orange Pi runs, from 1 to 3 December, used these rules unchanged.

| Tag | Commit | Committed | What it fixed in advance |
|---|---|---|---|
| `prereg-devhost-knee` | e53e3cc | 09:04 | where the slowdown starts, and the effect of page size |
| `prereg-devhost-pads` | 9e2b6c9 | 11:21 | the gap experiment and the TLB prediction |
| `prereg-model` | 0300dac | 11:40 | the cache model's predictions for every board |
| `prereg-v61` | b9dba3e | 13:19 | the rules that split the slowdown, test the 2048-line gap, and compare the model with the data |
| `prereg-v62` | ac36b72 | 14:17 | the rule revised for the Pi 5's 16 KB pages |
| `prereg-v63` | e82f569 | 14:35 | the physical-layout test |

On the board, every benchmark point ran in 8 separate processes and every kernel setting in 5, in a fresh random order, in each of three boots. The intervals come from resampling boots and then processes. With three boots they are about as wide as the spread between boots, so I read them as that spread, not as 95% confidence intervals.

I also found and fixed eight problems that would have given plausible but wrong results. In one, the metadata of 9 of the 47 scenes wrongly said a reflectance offset was still in the pixels, so the code would have subtracted it twice. The offset is now read from the pixels themselves. The full results list all eight.

## What's still open

- The Raspberry Pi 5 and the Jetson Nano are still to run. The Pi 5's 16 KB pages leave only 4 colors, so the model predicts the slowdown there even with random pages.
- The size of the slowdown varied between boots: at 47 images on four fast cores it ranged from 6.4 to 7.8 times, in the same order as the boots' page contiguity (86%, 88% and 90%).
- The cache model's largest misses are in the L1 between 16 and 32 images, so its account of the L1 is incomplete.
- In the read test I sampled the frames of the first group of images only, which is also the first memory each process writes. There the set bits look random up to 32 images, yet the slowdown with pages in order is still large. The share of images in the busiest set group grows as the sample reaches further into the buffer (0.23 at 47 images, 0.57 at 141), and the median kernel's input, written after about 200 MB of other data, had every image in one group. So the later parts of the read test's buffer probably crowd too. A dump of every page's frame would settle it.
- The test that builds each physical layout page by page couldn't run on the board, because the vendor kernel lacks transparent huge pages, which the test uses to get its pool of 2 MB pages. On this board the touch-order test and the event counters answer the same question.
- The benchmark's loop could be rewritten to load ahead on in-order cores, and a short extra run on the small cores would then confirm their benchmark numbers.
- The random-order kernel runs scattered every large buffer, not only the input stack, and the gap was never combined with random order. A run that scatters only the stack, and one with both the gap and random order, would show how much of the kernel's gain comes from the stack's placement.
- Every boot ran the same script in the same order, so the three boots repeat one allocation history. A fresh boot and a fragmented system would show how far the effect depends on it.
