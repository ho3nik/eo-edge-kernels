#!/usr/bin/env python3
"""Instructions per byte of every generated k-stream loop, read from the
disassembly of a build.

For each function ks_k<K>_g<G>_pf<P> the loop body is the span from the
target of the function's backward branch to that branch. Its instruction
count, divided by the bytes one iteration reads (from gen_kstream.py --meta),
is the static instructions per byte. Loads per iteration are counted too, so a
reader can check that the compiler kept one load per 16 bytes.

usage: kstream_ipb.py BINARY [OBJDUMP] [--md]
"""
import json
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
LOAD_X86 = re.compile(r"\b(v?movu?p[sd]|v?movdq[au]8?|v?add[ps]s)\b.*\(")
LOAD_ARM = re.compile(r"^\s*(ldr|ldp|ld1)\s+q")


def functions(dump):
    cur, out = None, {}
    for line in dump.splitlines():
        m = re.match(r"^([0-9a-f]+) <(ks_k\d+_g\d+_pf\d)>:", line)
        if m:
            cur = m.group(2)
            out[cur] = []
            continue
        if cur is None:
            continue
        if not line.strip():
            cur = None
            continue
        m = re.match(r"^\s*([0-9a-f]+):\s+(.*)$", line)
        if m:
            out[cur].append((int(m.group(1), 16), m.group(2).strip()))
    return out


def loop_body(ins):
    """instructions from the backward branch's target to the branch"""
    best = None
    for i, (addr, text) in enumerate(ins):
        m = re.search(r"\b(j[a-z]+|b\.[a-z]+|b|cbn?z|tbn?z)\s+([0-9a-f]+)\b", text)
        if not m:
            continue
        tgt = int(m.group(2), 16)
        if tgt < addr and tgt >= ins[0][0]:
            j = next(j for j, (a, _) in enumerate(ins) if a == tgt)
            body = ins[j:i + 1]
            if best is None or len(body) > len(best):
                best = body
    return best or []


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    binary = args[0]
    objdump = args[1] if len(args) > 1 else "objdump"
    dump = subprocess.run([objdump, "-d", "--no-show-raw-insn", binary], capture_output=True, text=True,
                          check=True).stdout
    meta = json.loads(subprocess.run([sys.executable, os.path.join(HERE, "gen_kstream.py"), "--meta"],
                                     capture_output=True, text=True, check=True).stdout)
    fns = functions(dump)
    arm = "aarch64" in objdump or "\tldr\t" in dump[:200000]
    rows = []
    for name, m in sorted(meta.items(), key=lambda kv: (kv[1]["g"], kv[1]["pf"], kv[1]["k"])):
        body = loop_body(fns.get(name, []))
        if not body:
            rows.append((m["k"], m["g"], m["pf"], None, None, None))
            continue
        n = len(body)
        loads = sum(1 for _, t in body if (LOAD_ARM.match(t) if arm else LOAD_X86.search(t)))
        rows.append((m["k"], m["g"], m["pf"], n, n / m["bytes_per_iter"], loads / m["loads_per_iter"]))
    if "--md" in sys.argv:
        print(f"Instructions per byte of the k-stream loops in `{os.path.relpath(binary)}` (static count of one loop iteration).\n")
        for g in (16, 64, 128):
            for pf in (0, 1):
                sel = [r for r in rows if r[1] == g and r[2] == pf]
                print(f"g = {g} B, prefetch {'on' if pf else 'off'}: " + ", ".join(
                    f"k={k}: {ipb:.3f}" if ipb else f"k={k}: –" for k, _, _, _, ipb, _ in sel))
        ok = [r for r in rows if r[4]]
        print(f"\nLoad instructions per 16 bytes: {min(r[5] for r in ok):.2f}–{max(r[5] for r in ok):.2f}.")
        return
    print("k\tg\tpf\tinsns_per_iter\tinsns_per_byte\tloads_per_16B")
    for r in rows:
        print("\t".join("–" if v is None else (f"{v:.3f}" if isinstance(v, float) else str(v)) for v in r))


if __name__ == "__main__":
    main()
