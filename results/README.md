# Raw runs

Each directory is one campaign written by `tools/run.sh`: `runs.jsonl` (one JSON record per measurement), `notes.txt`, `platform.txt`, `system.json`, `stderr.txt`.

Orange Pi 5 Pro (RK3588S), three boots, both core clusters:

| Directory | What it holds |
|---|---|
| `rk-a76-boot94a6feda-20261201-230958`, `rk-a55-boot94a6feda-20261201-230958` | boot 1 (no fan; 59 A76 runs discarded for throttling) |
| `rk-a76-boota9dde925-20261202-084015`, `rk-a55-boota9dde925-20261202-084015` | boot 2 (fan) |
| `rk-a76-boot0da384f4-20261202-235553`, `rk-a55-boot0da384f4-20261202-235553` | boot 3 (fan) |
| `analysis-rk3588/` | `summary.md`, `verdicts.json` and figures for the three boots |
| `rk-thermal.log` | board temperatures every 5 s during all three boots: Unix time, seven sensors in millidegrees Celsius, then the frequency in kHz of cores 0, 4 and 6 |
| `pf-rk-a76.txt`, `pf-rk-a55.txt` | the software-prefetch distance tuned on each cluster |

The time in a folder name is the board's local clock, which was wrong for part of boot 2. The boot ID in the name, read from `/proc/sys/kernel/random/boot_id`, is what the analysis groups by.

Reproduce the board's numbers:

```sh
python3 python/analyze.py results/rk-a*-boot* --out results/analysis-rk3588
```

Orange Pi 5 Pro, second set (DESIGN §2f, tag `prereg-v64`), three boots on 4 December 2026, each through four memory states:

| Path | What it holds |
|---|---|
| `v64/rk-{a76,a55}-boot<id>-<time>-<state>/` | one folder per core type, boot and state (`fresh`, `calib`, `late`, `frag`, `compact`, and `end` for the correctness check). `compact` is the released state: this kernel cannot compact memory, so it is the state after the helper exits and the page cache is dropped |
| `v64/*/pre.tar.gz` | the allocator snapshot taken before every process: `/proc/buddyinfo`, `/proc/pagetypeinfo`, `/proc/meminfo`, `/proc/swaps`, the compaction and migration counters of `/proc/vmstat`, and the uptime |
| `v64/framemaps-boot<id>.tar.xz` | the raw frame maps (one file per buffer and k) of the processes that kept them, for each boot |
| `v64/driver-boot<id>.log` | the log of `tools/run_v64.sh` for each boot, with the uptime at every step |
| `analysis-v64/` | `summary.md`, `verdicts.json` and `fig_states_rk-a76.png` from `python/analyze_v64.py`; `paper_numbers.md` from `python/paper_numbers.py` (per-boot values, the timing runs' frame measures, free memory by block order, the kernels by state, the first set's refill ratios) |

Boot IDs 403f1022, 3a925bce and 6aec7ebb, in that order. Folder names use the board's local clock (UTC−5). In boot 403f1022 that clock was 10 h 13 min slow until it synchronized, partway through the released (`compact`) state: most of its folders and record times read 3 December, but the driver log's clock step and every record's `uptime` put the boot at 05:22 UTC on 4 December, after the `prereg-v64` tag (3 December, 20:45 UTC). Boots 3a925bce and 6aec7ebb started at 07:57 and 09:39 UTC. Unpack the frame maps with `tar xJf v64/framemaps-boot<id>.tar.xz -C v64`; the analysis does not need them, because each record already carries its buffers' M2, M3, D and contiguity.

```sh
python3 python/analyze_v64.py results/v64 --out results/analysis-v64
python3 python/paper_numbers.py
```

Dev host (x86 VM), the campaigns the report uses:

| Directory | What it holds |
|---|---|
| `vm-x86-bootfbdf4558-20261129-111657` | the main run: speed limits, the stream benchmark, gap sizes, kernels, end to end |
| `vm-x86-bootfbdf4558-20261129-123605-layout` | 4 extra gap-size runs, pages written in order, that also record the physical page layout |
| `vm-x86-bootfbdf4558-20261129-132028` | pages first written in order and in random order, interleaved (§2c, §2d) |
| `vm-x86-thpalways-bootfbdf4558-20261129-121435` | 2 MB pages: the stream benchmark and gap sizes |
| `vm-x86-thpalways-bootfbdf4558-20261129-134319` | 2 MB pages: gaps of 0, 37 and 2048 lines (§2d Rule 2) |
| `vm-x86-bootfbdf4558-20261129-143518` | physical layouts built page by page (§2e, `tools/framebench.c`) |

`superseded/` holds earlier campaigns made with older harness versions, and the first shuffled-touch run, which the interleaved v6.1 run replaces. The analysis skips that folder.

Reproduce the dev host's numbers:

```sh
python3 python/analyze.py results/vm-x86-boot* results/vm-x86-thpalways-* --out results/analysis
```
