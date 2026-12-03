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
