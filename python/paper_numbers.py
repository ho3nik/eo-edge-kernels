#!/usr/bin/env python3
"""Numbers the letter prints that results/analysis-v64/summary.md does not.

    python3 python/paper_numbers.py                -> results/analysis-v64/paper_numbers.md

summary.md gives the pass marks and pooled values. This file adds the per-boot
values, the frame measures of the timing runs alone, free memory from the
allocator snapshots, the kernels' times by state, and the first campaign's
refill ratios and spread. It reads the records with analyze_v64.py's loader,
so the same processes are dropped (throttled, or a frame moved). A per-boot
value is the ratio of the medians of that boot's process medians; pooled
values are ratios of medians over the processes of all three boots, with the
hierarchical-bootstrap 95% intervals in summary.md and verdicts.json. Frame
measures (M2, M3, contiguity) are medians over records. Small free memory is
memory free in blocks under 64 KiB (orders 0 to 3, both zones) in the
snapshot saved before each process (pre.tar.gz in every run folder).
"""
import argparse
import collections
import glob
import os
import sys
import tarfile

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import analyze as A  # noqa: E402
import analyze_v64 as V  # noqa: E402

NAMES = {"fresh": "fresh", "late": "late", "frag": "fragmented", "compact": "released"}


# ------------------------------------------------------------------ snapshots
def snapshots(path):
    """{(run folder, n): text of pre/n.txt}"""
    S = {}
    for tgz in sorted(glob.glob(os.path.join(path, "*", "pre.tar.gz"))):
        with tarfile.open(tgz) as t:
            for m in t.getmembers():
                if m.isfile() and m.name.endswith(".txt"):
                    S[(os.path.dirname(tgz), int(os.path.basename(m.name)[:-4]))] = t.extractfile(m).read().decode()
    return S


def free_by_order(txt):
    """MiB free at each order 0-10, summed over zones, from /proc/buddyinfo"""
    sec = txt.split("== buddyinfo")[1].split("==")[0]
    tot = np.zeros(11)
    for line in sec.strip().splitlines():
        cnt = np.array([int(v) for v in line.split()[4:]], float)
        tot[:len(cnt)] += cnt * 2.0 ** np.arange(len(cnt))
    return tot * 4 / 1024


def small(txt, zone=None):
    """MiB free in blocks under 64 KiB (orders 0-3), in one zone or (zone=None) in all"""
    if zone is None:
        return float(free_by_order(txt)[:4].sum())
    sec = txt.split("== buddyinfo")[1].split("==")[0]
    for line in sec.strip().splitlines():
        w = line.replace(",", " ").split()
        if w[3] == zone:
            cnt = np.array([int(v) for v in w[4:]], float)
            return float((cnt[:4] * 2.0 ** np.arange(4)).sum()) * 4 / 1024
    return None


def zone_free(txt, zone):
    sec = txt.split("== buddyinfo")[1].split("==")[0]
    for line in sec.strip().splitlines():
        w = line.replace(",", " ").split()
        if w[3] == zone:
            cnt = np.array([int(v) for v in w[4:]], float)
            return float((cnt * 2.0 ** np.arange(len(cnt))).sum()) * 4 / 1024
    return None


def zones(txt):
    """{zone: MiB spanned by its pageblocks}, from /proc/pagetypeinfo, and CmaTotal"""
    out = {}
    sec = txt.split("Number of blocks type")[1].split("==")[0]
    for line in sec.strip().splitlines()[1:]:
        w = line.replace(",", " ").split()
        if len(w) > 4 and w[2] == "zone":
            out[w[3]] = sum(int(v) for v in w[4:]) * 2
    cma = [ln.split()[1] for ln in txt.splitlines() if ln.startswith("CmaTotal:")]
    tot = [ln.split()[1] for ln in txt.splitlines() if ln.startswith("MemTotal:")]
    return out, (int(cma[0]) / 1024 if cma else None), (int(tot[0]) / 2 ** 20 if tot else None)


# ------------------------------------------------------------------ helpers
def f(v, d=2):
    return "–" if v is None else f"{v:.{d}f}"


def pb(c, d=2):
    return ", ".join(f"{x:.{d}f}" for x in (c or {}).get("per_boot") or [])


def ratio_txt(c, d=2):
    """pooled point and per-boot values; the registered intervals are in summary.md"""
    if c is None:
        return "–"
    return f"{c['ratio']:.{d}f}; per boot {pb(c, d)}"


def per_boot_med(recs, val):
    by = collections.defaultdict(list)
    for x in recs:
        by[x["boot"]].append(x)
    return {b: V.med(xs, val) for b, xs in sorted(by.items())}


def table(head, rows):
    return ("| " + " | ".join(head) + " |\n|" + "---|" * len(head) + "\n" +
            "\n".join("| " + " | ".join(str(c) for c in r) + " |" for r in rows) + "\n")


def boot_q(R, st, k, th):
    """per-boot q = gap(random) / gap(address)"""
    gs = V.gap(V.A_G(R, st, k, "pad", "seq", th), V.A_G(R, st, k, "pow2", "seq", th))
    gx = V.gap(V.A_G(R, st, k, "pad", "shuffle", th), V.A_G(R, st, k, "pow2", "shuffle", th))
    if not (gs and gx):
        return []
    return [b / a for a, b in zip(gs["per_boot"], gx["per_boot"])]


# ------------------------------------------------------------------ sections
def read_test(R, pre, S, out):
    boots = sorted({x["boot"] for x in R})
    out.append(f"Boots, in the order of the per-boot lists: {', '.join(boots)}. They ran in the order 403f1022, "
               "3a925bce, 6aec7ebb.\n")
    rows, frows = [], []
    for st in V.STATES:
        tim = V.sel(R, kind="ks", section="fmap", state=st)
        up = [x["uptime"] / 60 for x in tim if x["uptime"] is not None]
        t47 = [x for x in tim if x["res"].get("k") == 47]
        sm = {}
        for x in t47:
            t = S[(x["pid"][0], pre[x["pid"]])]
            sm.setdefault(x["pid"], (x["boot"], small(t, "Normal"), small(t), zone_free(t, "DMA")))
        allv = [v for _, v, _, _ in sm.values()]
        allz = [v for _, _, v, _ in sm.values()]
        dma = [v for _, _, _, v in sm.values()]
        byb = collections.defaultdict(list)
        for b, v, _, _ in sm.values():
            byb[b].append(v)
        fr = []
        for th in (1, 4):
            a = V.sel(R, kind="ks", section="fmap", state=st, r_k=47, r_pitch="pow2", r_touch="seq", r_threads=th)
            fr.append(" / ".join(f(V.med(a, lambda r, m=m: r.get(m))) for m in ("m2", "m3", "phys_contig")))
        rnd = V.sel(R, kind="ks", section="fmap", state=st, r_k=47, r_pitch="pow2", r_touch="shuffle")
        rows.append([NAMES[st], f"{min(up):.1f}–{max(up):.1f}", f"{np.median(allv):.1f}",
                     ", ".join(f"{np.median(byb[b]):.1f}" for b in boots), f"{np.median(allz):.1f}",
                     f"{min(dma):.0f}–{max(dma):.0f}", fr[0], fr[1], f(V.med(rnd, lambda r: r.get("m2")))])
        a1 = V.sel(R, kind="ks", section="fmap", state=st, r_k=47, r_pitch="pow2", r_touch="seq", r_threads=1)
        frows.append([NAMES[st]] + [" / ".join(f(v) for v in per_boot_med(a1, lambda r, m=m: r.get(m)).values())
                                    for m in ("m2", "m3", "phys_contig")])
    out.append("## Read test at 47 planes by state (Table I)\n\nTiming runs: minutes after boot of every timing "
               "process of the state. Small free memory: in the Normal zone, which supplied the buffers, median over "
               "the 47-plane timing processes, then per boot; the next column sums both zones, and the DMA zone's "
               "free memory shows it was not used outside the fragmented state. M2 / M3 / contiguity: power-of-two "
               "pitch, address order, 47-plane timing records (the counter processes ran later and are in "
               "summary.md's pooled values).\n\n" +
               table(["state", "timing runs (min)", "small free, Normal (MiB)", "per boot", "small free, both zones",
                      "DMA free (MiB)", "M2 / M3 / contig, 1 core", "M2 / M3 / contig, 4 cores", "M2 random order"],
                     rows))
    out.append("Per boot, one core, address order (M2, M3, contiguity; boots in the order above):\n\n" +
               table(["state", "M2", "M3", "contiguity"], frows))
    srows, wrows = [], []
    for st in V.STATES:
        xs = V.sel(R, kind="ks", section="fmap", state=st, r_k=47, r_pitch="pow2", r_touch="seq", r_threads=1)
        M = [x["res"]["m2_stripes"] for x in xs if x["res"].get("m2_stripes")]
        T = [x["res"]["stripe_ms"] for x in xs if x["res"].get("stripe_ms")]
        if M and T:
            srows.append([NAMES[st], len(M), " / ".join(f"{v:.2f}" for v in np.median(np.array(M), axis=0)),
                          " / ".join(f"{v:.0f}" for v in np.median(np.array(T), axis=0))])
        for th in (1, 4):
            by = collections.defaultdict(list)
            for x in V.sel(R, kind="ks", section="fmap", state=st, r_k=47, r_pitch="pow2", r_touch="seq",
                           r_threads=th):
                by[x["boot"]].append(x["res"].get("m2"))
            wrows.append([NAMES[st], th] + [f"{min(by[b]):.3f}–{max(by[b]):.3f}" for b in boots])
    out.append("Per stripe, one core, address order, 47 planes (stripes in the order they were written and read; "
               "medians over processes):\n\n" + table(["state", "processes", "M2 by stripe", "read time by stripe (ms)"],
                                                         srows))
    out.append("M2 of the timing processes within each boot and state (min–max), 47 planes, address order:\n\n" +
               table(["state", "threads"] + boots, wrows))
    srows = []
    for st in V.STATES:
        for th in (4, 1):
            for touch in ("seq", "shuffle"):
                g = V.gap(V.A_G(R, st, 47, "pad", touch, th), V.A_G(R, st, 47, "pow2", touch, th))
                srows.append([NAMES[st], th, {"seq": "address", "shuffle": "random"}[touch], ratio_txt(g)])
    out.append("Slowdown BW(37-line pad) / BW(power of two) at 47 planes:\n\n" +
               table(["state", "threads", "order", "pooled; per boot"], srows))
    qrows = []
    for st in V.STATES:
        for th in (4, 1):
            qrows.append([NAMES[st], th, ", ".join(f"{q:.3f}" for q in boot_q(R, st, 47, th))])
    out.append("q = slowdown(random order) / slowdown(address order) per boot, 47 planes:\n\n" +
               table(["state", "threads", "q per boot"], qrows))
    prow = []
    for th in (1, 4):
        for st in V.STATES:
            for touch in ("seq", "shuffle"):
                P = A.procs(V.A_G(R, st, 47, "pad", touch, th))
                prow.append([th, NAMES[st], {"seq": "address", "shuffle": "random"}[touch]] +
                            [f"{np.median(P[b]):.3f}" if b in P else "–" for b in boots])
    out.append("Padded read at 47 planes, GB/s, per boot:\n\n" + table(["threads", "state", "order"] + boots, prow))


def fresh_k(R, out):
    rows = []
    for k in (16, 24, 32, 47, 64, 141):
        cells = []
        for touch in ("seq", "shuffle"):
            a = V.sel(R, kind="ks", section="fmap", state="fresh", r_k=k, r_pitch="pow2", r_touch=touch, r_threads=1)
            cells.append(" / ".join(f(V.med(a, lambda r, m=m: r.get(m))) for m in ("m2", "m3", "phys_contig")))
            g = V.gap(V.A_G(R, "fresh", k, "pad", touch, 1), V.A_G(R, "fresh", k, "pow2", touch, 1))
            cells.append(f(g["ratio"]) if g else "–")
        rows.append([k] + cells)
    out.append("## Fresh state, one core, timing records, 16 to 141 planes\n\n" +
               table(["k", "M2 / M3 / contig, address", "slowdown, address", "M2 / M3 / contig, random",
                      "slowdown, random"], rows))
    crows = []
    for k in (16, 24, 32, 47, 64, 141):
        a = V.sel(R, kind="ks", section="fmapcnt", state="fresh", r_k=k, r_pitch="pow2", r_touch="seq", r_threads=1)
        if a:
            crows.append([k, len(a)] + [f(V.med(a, lambda r, m=m: r.get(m))) for m in ("m2", "m3", "phys_contig")])
    out.append("Counter processes of the fresh state (32–40 minutes after boot), one core, address order:\n\n" +
               table(["k", "records", "M2", "M3", "contiguity"], crows))


def correlation(R, out):
    cells = V.m2_l2_cells(R, states=V.STATES, ks=(16, 32, 47), touches=("seq",), th=1)
    rho, n = V.spearman([c[0] for c in cells], [c[1] for c in cells])
    hi = [c for c in cells if c[2][1] != "frag"]
    rho2, n2 = V.spearman([c[0] for c in hi], [c[1] for c in hi])
    out.append(f"## M2 against L2 refills (experiment 2's second mark)\n\nRank correlation over the one-core "
               f"address-order cells of all states: {f(rho)} over {n} cells; without the fragmented state: "
               f"{f(rho2)} over {n2} cells.\n")


def instrument(R, out):
    rows = []
    for th in (1, 4):
        k1 = V.A_G(R, "fresh", 1, "pad", "seq", th)
        rd = V.G(V.sel(R, kind="read16", section="fmap", state="fresh", r_threads=th), V.reps)
        R2 = [x for x in R if x["boot"] != "403f1022"]
        k2 = V.A_G(R2, "fresh", 1, "pad", "seq", th)
        rd2 = V.G(V.sel(R2, kind="read16", section="fmap", state="fresh", r_threads=th), V.reps)
        c2 = A.ratio(k2, rd2)
        rows.append([th, ratio_txt(A.ratio(k1, rd), 3), f(c2["ratio"], 3) if c2 else "–"])
    out.append("## Instrument check, second campaign\n\nBW(k = 1, 37-line pad, address order) / the 16-byte read "
               "loop on the same cores; valid if the point estimate is within 0.9–1.1.\n\n" +
               table(["threads", "check; per boot", "without boot 403f1022"], rows))


def fresh_free(R, pre, S, out):
    rows = []
    groups = (("read test, timing", "fmap", "a76"), ("median kernel", "kstack", "a76"),
              ("hand-placed frames", "place", "a76"), ("median kernel", "kstack", "a55"),
              ("read test, counters", "fmapcnt", "a76"), ("median kernel, counters", "kstackcnt", "a76"),
              ("median kernel, counters", "kstackcnt", "a55"))
    for name, sec, core in groups:
        xs = [x for x in R if x["state"] == "fresh" and x["section"] == sec and x["core"] == core]
        seen = {}
        for x in xs:
            seen.setdefault(x["pid"], (x["uptime"], small(S[(x["pid"][0], pre[x["pid"]])])))
        if not seen:
            continue
        up = [u / 60 for u, _ in seen.values() if u is not None]
        v = np.array([s for _, s in seen.values()])
        rows.append([name, core.upper(), f"{min(up):.1f}–{max(up):.1f}", len(v), f"{np.median(v):.1f}",
                     f"{np.percentile(v, 10):.1f}–{np.percentile(v, 90):.1f}"])
    out.append("## Small free memory through the fresh state\n\nPer process, before it started.\n\n" +
               table(["runs", "core", "minutes after boot", "processes", "small free, median (MiB)",
                      "10th–90th percentile"], rows))


def orders(R, pre, S, out):
    rows = []
    for st in V.STATES:
        seen = {}
        for x in V.sel(R, kind="ks", section="fmap", state=st, r_k=47):
            seen.setdefault(x["pid"], free_by_order(S[(x["pid"][0], pre[x["pid"]])]))
        M = np.median(np.array(list(seen.values())), axis=0)
        rows.append([NAMES[st], f"{M.sum() / 1024:.2f}"] + [f"{v:.0f}" for v in M] +
                    [f"{M[:4].sum() / M.sum():.3f}", f"{M[0] / M.sum():.2f}"])
    out.append("## Free memory by block order\n\nMiB free in blocks of 2^n pages, both zones, median over the "
               "47-plane timing processes of each state.\n\n" +
               table(["state", "free (GiB)"] + [f"n={i}" for i in range(11)] +
                     ["share under 64 KiB", "share single pages"], rows))
    first = S[min(S)]
    z, cma, tot = zones(first)
    out.append("Zones (pageblocks × 2 MiB, from /proc/pagetypeinfo): " +
               ", ".join(f"{k} {v} MiB" for k, v in z.items()) + f"; CmaTotal {f(cma, 0)} MiB; "
               f"MemTotal {f(tot)} GiB.\n")
    fp = sorted({x["res"].get("footprint_mb") for x in V.sel(R, kind="ks", section="fmap", r_k=47)} - {None})
    out.append(f"Read-test buffer at 47 planes: {', '.join(str(v) for v in fp)} MiB per pitch.\n")


def meminfo(txt, key):
    for ln in txt.splitlines():
        if ln.startswith(key + ":"):
            return int(ln.split()[1]) / 1024
    return None


def counters(R, pre, S, path, out):
    rows = []
    for st in V.STATES:
        seen = {}
        for x in V.sel(R, kind="ks", section="fmap", state=st, r_k=47):
            t = S[(x["pid"][0], pre[x["pid"]])]
            seen.setdefault(x["pid"], (meminfo(t, "Cached"), meminfo(t, "MemFree")))
        c = np.array(list(seen.values()), float)
        rows.append([NAMES[st], f"{np.median(c[:, 0]) / 1024:.2f}", f"{np.median(c[:, 1]) / 1024:.2f}"])
    used = [meminfo(t, "SwapTotal") - meminfo(t, "SwapFree") for t in S.values() if meminfo(t, "SwapTotal")]
    out.append("## Memory counters (/proc/meminfo before each process)\n\nMedians over the 47-plane timing "
               "processes.\n\n" + table(["state", "Cached (GiB)", "MemFree (GiB)"], rows) +
               f"\nSwap in use, largest over all {len(used)} snapshots: {max(used):.2f} MiB.\n")
    lines = []
    for log in sorted(glob.glob(os.path.join(path, "driver-boot*.log"))):
        for ln in open(log, errors="replace"):
            if "page cache filled" in ln or "helper holds" in ln or "after the helper" in ln:
                lines.append(f"- {os.path.basename(log)}: {ln.split(': ', 1)[1].strip()}")
    if lines:
        out.append("Fragmented state, from the driver logs (MB = MiB):\n\n" + "\n".join(lines) + "\n")


def kernels(R, out):
    recs = V.sel(R, kind="bench", section="kstack", r_kernel="k2", r_variant="net_i16")
    boots = sorted({x["boot"] for x in recs})

    def Gl(core, st, th, lay, tch):
        return V.G([x for x in recs if x["core"] == core and x["state"] == st and x["res"]["threads"] == th and
                    x["res"]["layout"] == lay and x["res"].get("touch") == tch and not x["cpass"]], V.times)
    rows, s3all, t5s, t1s = [], [], collections.defaultdict(list), collections.defaultdict(list)
    for core in ("a76", "a55"):
        for th in (1, 4):
            for st in V.STATES:
                g = [Gl(core, st, th, lay, tch) for lay, tch in V.LAYOUTS4]
                if not all(g):
                    continue
                P = [A.procs(x) for x in g]
                m = [{b: float(np.median(p[b])) for b in p} for p in P]
                t = [A.point(x) for x in g]
                s3 = [m[0][b] / m[2][b] for b in boots]
                s5 = [m[0][b] / m[4][b] for b in boots]
                if st != "frag":
                    s3all += [(v, core, th, st, b) for v, b in zip(s3, boots)]
                t5s[(core, th)].append(t[4])
                t1s[(core, th)].append(t[0])
                s4 = [m[0][b] / m[3][b] for b in boots]
                sh = lambda i: ", ".join(f"{(m[0][b] - m[i][b]) / (m[0][b] - m[1][b]):.2f}" for b in boots)
                rows.append([NAMES[st], core.upper(), th, f"{1e3 * t[0]:.1f} ({', '.join(f'{1e3 * m[0][b]:.1f}' for b in boots)})",
                             f"{1e3 * t[4]:.1f} ({', '.join(f'{1e3 * m[4][b]:.1f}' for b in boots)})",
                             f"{t[0] / t[2]:.2f} ({', '.join(f'{v:.2f}' for v in s3)})",
                             f"{t[0] / t[3]:.2f} ({', '.join(f'{v:.2f}' for v in s4)})",
                             f"{t[0] / t[4]:.2f} ({', '.join(f'{v:.2f}' for v in s5)})",
                             f"{100 * (t[5] / t[4] - 1):.2f}",
                             f"{(t[0] - t[1]) / t[0]:.2f}", sh(2), sh(3)])
    out.append("## Median kernel by state\n\nLayouts as in summary.md (1 power of two, address order; 3 random "
               "order for the input stack only; 5 padded, address order; 6 padded, random order). Pooled medians "
               "with per-boot values in parentheses.\n\n" +
               table(["state", "core", "threads", "t1 (ms)", "t5 (ms)", "t1 / t3", "t1 / t4", "t1 / t5",
                      "t6 / t5 − 1 (%)", "layout 2 saves", "share s3 per boot", "share s4 per boot"], rows) +
               "\nShares s3 = (t1 − t3) / (t1 − t2) and s4 = (t1 − t4) / (t1 − t2), per boot; they mean little where "
               "layout 2 saves under 10% (the fragmented state).\n")
    srow = []
    for core in ("a76", "a55"):
        for th in (1, 4):
            v = []
            for lay, tch in V.LAYOUTS4:
                xs = [x for x in recs if x["core"] == core and x["state"] == "fresh" and x["res"]["threads"] == th and
                      x["res"]["layout"] == lay and x["res"].get("touch") == tch]
                v.append(f(V.med(xs, lambda r: ((r.get("frames") or {}).get("stack") or {}).get("m2"))))
            srow.append([core.upper(), th] + v)
    out.append("The stack's M2 by layout, fresh state (medians over records):\n\n" +
               table(["core", "threads", "1", "2", "3", "4", "5", "6"], srow))
    lo, hi = min(s3all), max(s3all)
    out.append(f"Layout 3's per-boot speedup outside the fragmented state: {lo[0]:.2f} ({lo[1].upper()}, {lo[2]} "
               f"thread(s), {NAMES[lo[3]]}, boot {lo[4]}) to {hi[0]:.2f} ({hi[1].upper()}, {hi[2]} thread(s), "
               f"{NAMES[hi[3]]}, boot {hi[4]}).\n")
    out.append("Spread over the four states, max / min of the pooled medians: " +
               "; ".join(f"{c.upper()} {th} thread(s): t5 {max(v) / min(v):.3f}, t1 {max(t1s[(c, th)]) / min(t1s[(c, th)]):.2f}"
                         for (c, th), v in t5s.items()) + ".\n")


def placement(R, out):
    tim = [x for x in V.sel(R, kind="fb", section="place") if not x["cpass"]]

    def Gm(mode, k, pad):
        return V.G([x for x in tim if x["res"]["mode"] == mode and x["res"]["k"] == k and
                    x["res"]["pad_lines"] == pad], V.reps)
    g8 = V.gap(Gm("graded8", 47, 37), Gm("graded8", 47, 0))
    g12 = V.gap(Gm("graded12", 47, 37), Gm("graded12", 47, 0))
    step = [b / a for a, b in zip(g8["per_boot"], g12["per_boot"])] if g8 and g12 else []
    out.append("## Hand-placed frames\n\nSlowdown at 47 planes, m = 8 and m = 12 planes sharing an L2 color: "
               f"{ratio_txt(g8)} and {ratio_txt(g12)}; step gap(12) / gap(8) per boot: "
               f"{', '.join(f'{v:.3f}' for v in step)}.\n")


def without_first_boot(R, out, boot="403f1022"):
    """the registered analysis on the second and third boots alone"""
    R2 = [x for x in R if x["boot"] != boot]
    A.RNG = np.random.default_rng(20261129)          # as a fresh run of analyze_v64.py on these boots
    L = V.Log()
    NT = V.nthreads(R2)
    res = {"1": V.exp1(R2, L), "2": V.exp2(R2, L, NT), "3": V.exp3(R2, L, NT), "4": V.exp4(R2, L),
           "5": V.exp5(R2, L), "6": V.exp6(R2, L)}
    out.append(f"## The registered analysis without boot {boot}\n\nVerdicts: " +
               ", ".join(f"experiment {k} {v}" for k, v in res.items()) + ".\n\n" +
               L.T[1].replace("## Experiment 2", "### Experiment 2") + "\n\n" +
               L.T[2].replace("## Experiment 3", "### Experiment 3") + "\n")


def first_campaign(path, out):
    recs = A.load(sorted(glob.glob(os.path.join(path, "rk-a*-boot*"))))
    if not recs:
        return
    cl = A.index(recs)
    c = cl.get("rk-a76")
    lines = ["## First campaign (results/rk-*)\n"]
    if c:
        for th in (4, 1):
            al = A.ratio(A.ks(c, 47, 16, "pad", 0, th), A.ks(c, 47, 16, "pow2", 0, th))
            rl = []
            for e in ("l1d_cache_refill", "l2d_cache_refill"):
                rl.append(A.ratio(A.cnt_group(c, (47, 16, "pow2", 0, th, "hi", "main"), [e], "line"),
                                  A.cnt_group(c, (47, 16, "pad", 0, th, "hi", "main"), [e], "line")))
            lines.append(f"- A76, {th} thread(s), 47 planes, address order: slowdown {ratio_txt(al)}. "
                         f"L1D refills per line, power of two / pad: {ratio_txt(rl[0])}. "
                         f"L2D: {ratio_txt(rl[1])}.")
    cells = []
    for name, cc in sorted(cl.items()):
        for store, what in ((cc.ks, "read test"), (cc.kern, "kernel")):
            for key, byboot in store.items():
                for b, ps in byboot.items():
                    meds = [float(np.median(p)) for p in ps if len(p)]
                    if len(meds) > 1:
                        m = float(np.median(meds))
                        cells.append((max(abs(v / m - 1) for v in meds), name, what, key, b))
    if cells:
        d = np.array([x[0] for x in cells])
        w = max(cells)
        key = w[3]
        if w[2] == "read test":
            key = f"k = {key[0]}, {key[2]} pitch, {key[4]} thread(s), prefetch {key[3]}, group {key[6]}"
        lines.append(f"- Spread within a boot: in {100 * np.mean(d <= 0.06):.1f}% of {len(d)} (configuration, boot) "
                     f"cells every process median lay within 6% of the boot's median; worst {100 * w[0]:.1f}%: "
                     f"{w[1]}, {w[2]} ({key}), boot {w[4]}.")
    order = sorted({("-".join(os.path.basename(r["_dir"]).split("-")[3:5]), r.get("boot")) for r in recs})
    lines.append("- Boots in time order: " + ", ".join(dict.fromkeys(b for _, b in order)) + ".")
    for name in sorted(cl):
        per, thr = collections.Counter(), collections.Counter()
        for r in recs:
            if r.get("cluster") != name:
                continue
            per[r.get("boot")] += 1
            res = r.get("result")
            if r.get("section") not in ("check", "idle") and isinstance(res, dict) and \
                    (A.throttled(res, r.get("freq_khz", 0) or 0) or A.fw_throttled(r.get("fw_throttle"))):
                thr[r.get("boot")] += 1
        lines.append(f"- {name}: records per boot " + ", ".join(f"{b} {n}" for b, n in sorted(per.items())) +
                     "; throttled runs dropped per boot " + ", ".join(f"{b} {thr[b]}" for b in sorted(per)) + ".")
    out.append("\n".join(lines) + "\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("path", nargs="?", default="results/v64")
    ap.add_argument("--first", default="results", help="folder holding the first campaign's rk-* runs")
    ap.add_argument("--out", default="results/analysis-v64/paper_numbers.md")
    a = ap.parse_args()
    R, _ = V.load([a.path])
    pre = {}
    for r in A.load([a.path]):
        pre.setdefault((r.get("_dir"), r.get("proc_n"), r.get("t0")), r.get("pre"))
    S = snapshots(a.path)
    out = ["# Numbers printed in the letter, beyond summary.md\n\nGenerated by python/paper_numbers.py from "
           f"{a.path} and the first campaign in {a.first}.\n"]
    read_test(R, pre, S, out)
    fresh_k(R, out)
    correlation(R, out)
    instrument(R, out)
    fresh_free(R, pre, S, out)
    orders(R, pre, S, out)
    counters(R, pre, S, a.path, out)
    kernels(R, out)
    placement(R, out)
    without_first_boot(R, out)
    first_campaign(a.first, out)
    os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
    with open(a.out, "w") as fh:
        fh.write("\n".join(out))
    print(f"wrote {a.out}")


if __name__ == "__main__":
    main()
