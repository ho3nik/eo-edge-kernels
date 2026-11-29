# Report

This study asks why one step of a satellite-imaging pipeline reads memory slowly, and how to fix it. The step is the season median. For each pixel it takes the middle value of 47 photos of the same spot, one per satellite pass, which removes most clouds. Everything so far ran on an x86 cloud machine. The ARM boards run next.

The short version:

- Storing the 47 photos exactly 2 MiB apart in memory makes reading them 3.1× slower.
- A gap of 2.3 KB after each photo removes the slowdown.
- The cause is conflicts in the L2 cache that depend on where the operating system places each page in physical memory. The experiments rule out the other suspects.
- Every kernel matches a reference implementation, and every prediction was committed to git before its test.

Power-of-two spacing is a known source of cache conflicts. Padding arrays to avoid them is a standard compiler technique (Rivera and Tseng, PLDI 1998). The physical page that data lands on decides which cache sets it uses, which is called page coloring; Kessler and Hill studied it in 1992 (ACM TOCS). This study measures what the effect costs this pipeline and shows which part of the chip is responsible.

The detailed version is in [docs/full-results.md](docs/full-results.md). It has every confidence interval and every test, including the ones that failed or came out inconclusive.

## Terms

- A stream is one photo read from start to end. The median reads 47 streams at once. The fused kernel, which starts from three raw bands per photo, reads 141.
- A cache line is the 64-byte block the processor moves between memory and its caches.
- The L1 and L2 caches are the first and second levels of the processor's on-chip memory. On this machine the L2 holds 2 MB per core.
- Memory is handed out in pages of 4 KB, or 2 MB when huge pages are on. The operating system decides which physical page backs each page of a program.
- GB/s is gigabytes read per second.
- Numbers in brackets are 95% confidence intervals.

## 1. Photos exactly 2 MiB apart read 3× slower

![read speed against the number of streams](docs/figures/fig_kstream_vm-x86.png)

The benchmark reads k streams the way the median does, 16 bytes from each in turn. In the left panel (one thread), the orange line has the photos exactly 2 MiB apart. The blue line adds the 2.3 KB gap. Past 16 streams the orange line falls. At 47 streams it reads 4.2 GB/s against 13.0 GB/s with the gap. That is 3.1× slower [2.86, 3.23]. At 141 streams it reads 2.0 GB/s, 5.3× slower. With 2 MB pages the slowdown at 47 streams grows to 4.1×.

## 2. A 2.3 KB gap fixes it

The gap is 37 cache lines after each photo, which adds 0.1% to the memory the photos use. With it, reading stays between 12.8 and 13.5 GB/s up to 47 streams, and above 10 GB/s at 141.

The gap also speeds up the real kernel. The fused kernel reads 141 streams from 200 MB, and the gap makes it 1.60× faster on one thread [1.54, 1.71]. The 47-stream median kernel does not change on this machine (1.06×, within noise). Its 94 MB of data fits in the machine's 260 MB L3 cache, so it is read from the L3 rather than from main memory. The boards' largest caches hold 2–3 MB, so the median's data will not fit there.

## 3. The cause: page color in the L2 cache

The L2 cache is split into 2048 sets of 16 slots. A cache line can go only into one set, chosen by bits 6 to 16 of its physical address. Bits 6 to 11 give the position inside a 4 KB page. For photos exactly 2 MiB apart, these bits are the same for the same pixel of every photo. Bits 12 to 16 depend on which physical page the operating system picked. Their value is called the page's color, and there are 32 colors.

When the same page of every photo has the same color, the same pixel of all 47 photos competes for one set of 16 slots. Each read then pushes out data that is needed again soon. It is like giving 47 people one row of 16 lockers.

Two experiments show that this is the cause.

With 2 MB pages, every address bit below bit 21 comes straight from the program's layout, so all photos share a color. A gap of 2048 lines moves only bits 17 and above, and it recovers none of the slowdown (0.99× at 47 streams). The 37-line gap moves bits 6 to 16 and recovers all of it.

With 4 KB pages, I chose the physical page behind each page of the program, using a pool of 2 MB pages and the `mremap` system call. The program's addresses stayed the same in every layout. Only the physical pages changed.

Table 1. Slowdown at 47 streams for each physical layout.

| Physical layout | Slowdown |
|---|---|
| the default: pages first written front to back | 3.37× |
| pages placed at random | 1.10× |
| contiguous runs of 64 pages, colors random | 1.08× |
| the same color for the same page of every photo, pages scattered | 4.15× |
| whole 2 MB blocks, which match every bit below bit 21 | 4.46× |

Matching the colors alone recreates the whole slowdown. Contiguous memory with random colors costs almost nothing. Matching bits 17 to 20 as well adds nothing (4.01× against 4.15×). The L3 cache's slice selection and main memory use those higher bits, so they are ruled out.

## 4. The other suspects are ruled out

![bandwidth recovered by gaps of 1, 37 and 64 cache lines](docs/figures/fig_pads_vm-x86.png)

Before this experiment I predicted that the TLB was the cause. The TLB is the processor's cache of address translations. A gap of one cache line leaves the photos' TLB conflicts in place. A gap of one page (64 lines) leaves their L1 cache conflicts in place. In the figure, both gaps track the full 37-line gap up to 64 streams. At 47 streams the 1-line gap recovers 89% of the slowdown, and the 64-line gap recovers 84%. So up to 64 streams neither the TLB nor the L1 cache causes it, and my prediction was wrong.

## 5. Every kernel is correct

| Check | Result |
|---|---|
| Every kernel, variant and layout against a NumPy reference, on x86 | 52 of 52 |
| The same on three ARM builds, run under emulation | 52 of 52 on each |
| Decoding all 141 compressed image tiles | identical bytes on all four builds |
| Integer kernels | bit-exact |
| Benchmark loops read exactly the bytes they should | 216 of 216 on each build |

## 6. Other results

- The vector (SIMD) median runs 8.4× faster than the scalar version [6.8, 9.3]. SIMD instructions process many pixels at once.
- Computing NDVI, a vegetation index, inside the median kernel instead of in a separate pass makes it 1.39× faster on one thread [1.20, 1.45]. On two threads the gain is 1.23×.
- The whole pipeline takes about 400 ms on two threads for the study's 123 MB of compressed input. The median is 33 ms of that. Decompressing the photos takes 9.4× as long as the median [7.9, 12.0]. The design predicted at least 3×, so this supports the prediction, and the Pi 5 run decides it. Decompression is the next thing to speed up.

## 7. What the Pi 5 should show (predicted, not yet measured)

A cache model replays the benchmark's exact addresses through the Pi 5's documented caches, with physical pages placed at random. It was committed before any board run. The Pi 5 uses 16 KB pages by default, which leaves its L2 only 4 colors. So the 47 photos cannot spread out even when their pages land at random. The model predicts that without the gap, each 64-byte line is fetched about 4 times instead of once, nearly once for every 16-byte read.

Table 2. Predicted misses per 64-byte line on the Pi 5, 16 KB pages, pages placed at random.

| Streams | L1, no gap | L1, with gap | L2, no gap | L2, with gap |
|---|---|---|---|---|
| 47 | 4.00 | 1.00 | 3.83 | 1.00 |
| 141 | 4.00 | 1.00 | 4.00 | 1.00 |

On x86 the same model predicted conflicts earlier than they showed up in read speed, so the Pi 5 run is the real test.

## 8. How the study avoids fooling itself

Each prediction and its pass/fail rule was committed and git-tagged before the experiment that tests it. Times are UTC on 29 November 2026.

| Tag | Commit | Committed | What it fixed in advance |
|---|---|---|---|
| `prereg-devhost-knee` | e53e3cc | 09:04 | where the slowdown starts, and the effect of page size |
| `prereg-devhost-pads` | 9e2b6c9 | 11:21 | the gap experiment and the TLB prediction |
| `prereg-model` | 0300dac | 11:40 | the cache model's predictions for every board |
| `prereg-v61` | b9dba3e | 13:19 | the rules that split the slowdown, test the 2048-line gap, and compare the model with the data |
| `prereg-v62` | ac36b72 | 14:17 | the rule revised for the Pi 5's 16 KB pages |
| `prereg-v63` | e82f569 | 14:35 | the physical-layout test |

Each measurement runs in several separate processes, 8 for most, in random order. The confidence intervals come from the spread across processes.

Eight problems that would have produced plausible wrong results were found and fixed. In one, the metadata of 9 of the 47 scenes wrongly said a reflectance offset was still in the pixels, which would have subtracted it twice. The offset is now read from the pixels themselves. The full results list all eight.

## Still open

- All results come from one x86 cloud machine, booted once. The ARM boards come next: Raspberry Pi 5, Orange Pi 5 Pro and Jetson Nano, with hardware counters. The model's predictions for every board are in the full results.
- On this machine the default layout crowds colors, yet the program's view of its own physical pages shows nearly random colors. The likeliest reason is that the hypervisor, the software that runs the virtual machine, hands out host memory in the order the program first writes it. The boards have no hypervisor.
- The cache model predicts conflicts from 16 streams on. With random pages, the measured slowdown appears only at 141 streams. The boards' counters will show whether the predicted misses do not happen or cost little.
