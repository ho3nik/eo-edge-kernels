#!/usr/bin/env python3
"""Disassembly checks for the scalar RQ3 kernels (k2_scalar.o).

For every innermost loop (a backward conditional branch whose body holds no
other backward branch) that compares floats, report whether the body holds
another conditional branch:
  qs_branchless  must have none: its compaction and partition are branch-free
  qs_branchy     must have one: the partition's data-dependent branch survived
                 (the compiler did not if-convert it)
  net_scalar     must contain no vector instructions and no branch in its
                 compare loops
Usage: tools/check_asm.py OBJDUMP_OUTPUT
"""
import re
import sys

FCMP = re.compile(r"^(fcmpe?|v?u?comiss|v?u?comisd)$")
ARM_CB = re.compile(r"^(b\.\w+|cbn?z|tbn?z)$")
X86_CB = re.compile(r"^j(?!mp)\w+$")
ARM_VEC = re.compile(r"\bv\d+\.\d*[bhsd]\b")
X86_VEC = re.compile(r"^v?(min|max|add|sub|mul|div|cmp|blend|and|or)p[sd]$")


def functions(text):
    cur, out = None, {}
    for line in text.splitlines():
        m = re.match(r"^([0-9a-f]+) <([^>]+)>:", line)
        if m:
            cur = m.group(2)
            out[cur] = []
            continue
        m = re.match(r"^\s*([0-9a-f]+):\s+(\S+)\s*(.*)$", line)
        if m and cur:
            out[cur].append((int(m.group(1), 16), m.group(2), m.group(3)))
    return out


def target(op, args):
    m = re.search(r"\b([0-9a-f]+) <", args)
    return int(m.group(1), 16) if m else None


def loops(ins, is_cb):
    back = []
    for a, op, args in ins:
        t = target(op, args)
        if (is_cb(op) or op in ("b", "jmp")) and t is not None and t < a:
            back.append((t, a, op))
    res = []
    for t, a, op in back:
        if not is_cb(op):
            continue
        nested = any(t <= t2 and a2 < a and (t2, a2) != (t, a) for t2, a2, _ in back)
        if nested:
            continue
        body = [x for x in ins if t <= x[0] <= a]
        has_fcmp = any(FCMP.match(x[1]) for x in body)
        inner = [x for x in body[:-1] if is_cb(x[1])]
        res.append((t, a, len(body), has_fcmp, len(inner)))
    return res


def main():
    text = open(sys.argv[1]).read()
    fns = functions(text)
    arm = any(op.startswith("b.") for f in fns.values() for _, op, _ in f)
    is_cb = (lambda o: bool(ARM_CB.match(o))) if arm else (lambda o: bool(X86_CB.match(o)))
    ok = True
    for name in ("k2s_qs_branchy", "k2s_qs_branchless", "k2s_net_scalar", "k2s_qs_wirth"):
        if name not in fns:
            print(f"MISSING {name}")
            ok = False
            continue
        ins = fns[name]
        fl = [l for l in loops(ins, is_cb) if l[3]]
        nvec = sum(1 for _, op, args in ins if (ARM_VEC.search(args) if arm else X86_VEC.match(op)))
        desc = ", ".join(f"loop {l[2]} instr / {l[4]} inner branch" for l in fl)
        if name == "k2s_qs_branchless":
            good = all(l[4] == 0 for l in fl) and fl
        elif name == "k2s_qs_branchy":
            good = any(l[4] > 0 for l in fl)
        elif name == "k2s_net_scalar":
            good = nvec == 0 and all(l[4] == 0 for l in fl)
        else:
            good = True
        ok &= bool(good)
        print(f"{'OK  ' if good else 'FAIL'} {name}: {len(ins)} instr, {nvec} vector; compare loops: {desc or 'none'}")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
