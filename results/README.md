# Raw runs

Each directory is one campaign written by `tools/run.sh`: `runs.jsonl` (one JSON record per measurement), `notes.txt`, `platform.txt`, `system.json`, `stderr.txt`.

Dev host (x86 VM), the campaigns the report uses:

| Directory | What it holds |
|---|---|
| `vm-x86-bootfbdf4558-20261129-111657` | v6 main campaign: ceilings, k-stream, pad factorial, kernels, ladder, end to end |
| `vm-x86-bootfbdf4558-20261129-123605-layout` | 4 extra ordered-touch pad processes with layout statistics |
| `vm-x86-bootfbdf4558-20261129-132028` | v6.1: both touch orders interleaved (§2c/§2d), kernels with the shuffled-touch rung |
| `vm-x86-thpalways-bootfbdf4558-20261129-121435` | 2 MB pages: k-stream page-size test and pad factorial |
| `vm-x86-thpalways-bootfbdf4558-20261129-134319` | 2 MB pages: pads 0, 37 and 2048 (§2d Rule 2) |
| `vm-x86-bootfbdf4558-20261129-143518` | v6.3: constructed physical layouts (§2e, `tools/framebench.c`) |

`superseded/` holds earlier campaigns made with older harness versions, and the first shuffled-touch run, which the interleaved v6.1 run replaces. The analysis skips that folder.

Reproduce the report's numbers:

```sh
python3 python/analyze.py results/vm-x86-boot* results/vm-x86-thpalways-* --out results/analysis
```
