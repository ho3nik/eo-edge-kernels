# Raw runs

Each directory is one campaign written by `tools/run.sh`: `runs.jsonl` (one JSON record per measurement), `notes.txt`, `platform.txt`, `system.json`, `stderr.txt`.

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

Reproduce every number in the report:

```sh
python3 python/analyze.py results/vm-x86-boot* results/vm-x86-thpalways-* --out results/analysis
```
