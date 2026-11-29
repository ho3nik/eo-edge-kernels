#!/usr/bin/env python3
"""Turn results/*/runs.jsonl into the study's tables, figures and verdicts.

    python python/analyze.py results/            all clusters found
    python python/analyze.py results/ --out results/analysis

Writes <out>/summary.md (tables and the verdict table), <out>/verdicts.json and
figures <out>/fig_*.png. Decision rules are DESIGN.md §2: a cutoff is met when
the whole bootstrap 95% CI lies beyond it; the bootstrap resamples boots, then
runs within boots. Clauses that need data a run did not produce (counters,
DVFS) are reported as "not tested", never guessed.
"""
import argparse
import collections
import glob
import json
import math
import os
import sys

import numpy as np

RNG = np.random.default_rng(20261129)
NBOOT = 2000
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
C1, C2, C3, C4 = "#257de0", "#f47230", "#00b894", "#f2a600"   # validated categorical slots 1-4


# ------------------------------------------------------------------ loading
def load(paths):
    recs = []
    for p in paths:
        for f in sorted(glob.glob(os.path.join(p, "**", "runs.jsonl"), recursive=True)):
            if "superseded" in f.split(os.sep):
                continue
            for line in open(f):
                line = line.strip()
                if not line:
                    continue
                try:
                    r = json.loads(line)
                except json.JSONDecodeError:
                    continue
                r["_dir"] = os.path.dirname(f)
                recs.append(r)
    return recs


def is_counter_pass(res):
    """a run made with --events (its timing is not used)"""
    return bool(res.get("pmu"))


def has_counters(res):
    """counters were actually read (not only reported unavailable)"""
    return any(k != "_unavailable" for k in (res.get("pmu") or {}))


def throttled(res):
    sysd = res.get("sys") or {}
    return any(f.get("top_share", 1) < 0.99 for f in sysd.get("freq", []) if f.get("seconds", 0) > 0.5)


# ------------------------------------------------------------- statistics
def boot_stat(groups, fn=np.median, n=NBOOT):
    """hierarchical bootstrap: resample boots, then values within each boot"""
    groups = [np.asarray(g, float) for g in groups if len(g)]
    if not groups:
        return None
    out = np.empty(n)
    for i in range(n):
        bs = RNG.integers(0, len(groups), len(groups))
        vals = np.concatenate([RNG.choice(groups[b], len(groups[b])) for b in bs])
        out[i] = fn(vals)
    return out


def ratio_ci(ga, gb, invert=False):
    """CI of median(a) / median(b) (independent resampling); invert: b / a"""
    a, b = boot_stat(ga), boot_stat(gb)
    if a is None or b is None:
        return None
    r = (b / a) if invert else (a / b)
    pa, pb = np.median(np.concatenate([np.asarray(g) for g in ga])), np.median(np.concatenate([np.asarray(g) for g in gb]))
    point = (pb / pa) if invert else (pa / pb)
    return {"ratio": float(point), "lo": float(np.percentile(r, 2.5)), "hi": float(np.percentile(r, 97.5)),
            "boots": len(ga)}


def verdict_ge(ci, support, refute):
    """'larger is the effect' rules: supported if CI >= support, refuted if CI < refute"""
    if ci is None:
        return "not tested"
    if ci["lo"] >= support:
        return "supported"
    if ci["hi"] < refute:
        return "refuted"
    return "inconclusive"


def verdict_le(ci, support, refute):
    """'smaller supports' rules: supported if CI <= support, refuted if CI >= refute"""
    if ci is None:
        return "not tested"
    if ci["hi"] <= support:
        return "supported"
    if ci["lo"] >= refute:
        return "refuted"
    return "inconclusive"


def fmt_ci(ci, digits=2):
    if ci is None:
        return "–"
    return f"{ci['ratio']:.{digits}f} [{ci['lo']:.{digits}f}, {ci['hi']:.{digits}f}]"


# -------------------------------------------------------------- indexing
class Cluster:
    def __init__(self, name):
        self.name = name
        self.kernels = collections.defaultdict(lambda: collections.defaultdict(list))  # key -> boot -> [s]
        self.kcount = collections.defaultdict(lambda: collections.defaultdict(list))   # key -> boot -> [pmu]
        self.kmeta = {}
        self.kstream = collections.defaultdict(lambda: collections.defaultdict(list))  # key -> boot -> [GB/s]
        self.kspmu = collections.defaultdict(list)
        self.ceil = collections.defaultdict(lambda: collections.defaultdict(list))
        self.branch = []
        self.e2e = collections.defaultdict(list)
        self.e2e_cold = []
        self.discarded = 0
        self.threads = set()
        self.isa = None
        self.page = None


def index(recs):
    cl = {}
    for r in recs:
        res = r.get("result")
        if not res:
            continue
        name = r["cluster"]
        c = cl.setdefault(name, Cluster(name))
        boot = r.get("boot", "?")
        freq = "lo" if r.get("section") == "dvfs" else "hi"
        if "kernel" in res and res["kernel"] != "e2e":
            if throttled(res):
                c.discarded += 1
                continue
            c.isa = res.get("isa", c.isa)
            c.page = res.get("page", c.page)
            c.threads.add(res["threads"])
            key = (res["kernel"], res["variant"], res["layout"], res.get("order", "real"),
                   res.get("mask", "real"), res["threads"], freq)
            if has_counters(res):
                c.kcount[key][boot].append(res)
            elif not is_counter_pass(res):
                c.kernels[key][boot].extend(res["runs"])
                c.kmeta[key] = res
        elif res.get("kernel") == "e2e":
            if r.get("section") == "e2e_cold":
                c.e2e_cold.append(res)
            else:
                c.e2e[(res["decoder"], res["mode"], res["threads"])].append(res)
        elif res.get("test") == "kstream":
            key = (res["k"], res["g"], res["pitch"], res.get("pf_bytes", 0), res["threads"], freq)
            # bandwidth from every pass (counting costs a few register reads)
            c.kstream[key][boot].extend(res.get("reps") or [res["median"]])
            if has_counters(res):
                c.kspmu[key].append(res)
        elif res.get("test") == "branch":
            c.branch.append(res)
        elif "test" in res:
            c.ceil[(res["test"], res["threads"], freq)][boot].extend(res.get("reps") or [res["median"]])
    return cl


def groups(d):
    return [v for v in d.values() if v]


def med(d):
    g = groups(d)
    return float(np.median(np.concatenate(g))) if g else None


# ---------------------------------------------------------------- analysis
def analyze_cluster(c, out, figs):
    V = []          # verdict rows
    T = []          # markdown sections
    nts = sorted(c.threads) or [1]
    ntall = max(nts)
    thr_name = {ntall: f"all ({ntall}) threads", 1: "1 thread"}

    # ---- ceilings
    rows = []
    for th in sorted({k[1] for k in c.ceil}):
        r = [th]
        for t in ("read", "read16", "copy", "triad", "fma", "minmax_f32", "minmax_i16", "minmax_scalar", "div_f32", "add_f32"):
            m = med(c.ceil.get((t, th, "hi"), {}))
            r.append(f"{m:.1f}" if m is not None else "–")
        rows.append(r)
    if rows:
        T.append("### Ceilings\n\nBandwidth in GB/s (STREAM convention), throughput in Gop/s, medians over repetitions.\n\n"
                 "| threads | read | read (16 B loads) | copy | triad | fma | minmax f32 | minmax i16 | minmax scalar | div f32 | add f32 |\n"
                 "|---|---|---|---|---|---|---|---|---|---|---|\n" +
                 "\n".join("| " + " | ".join(str(x) for x in r) + " |" for r in rows))
    if c.branch:
        b = c.branch[0]
        T.append(f"Branch penalty microbenchmark: {b.get('ns_per_branch_const', 0):.2f} ns per predictable branch, "
                 f"{b.get('ns_per_branch_random', 0):.2f} ns per random branch, so a mispredict costs about "
                 f"{b.get('penalty_ns_at_half', 0):.2f} ns.")

    # ---- RQ1: k-stream mechanisms
    def ks(k, g, pitch, pf, th, freq="hi"):
        return groups(c.kstream.get((k, g, pitch, pf, th, freq), {}))

    pfs = sorted({k[3] for k in c.kstream if k[3] > 0})
    pfb = pfs[0] if pfs else None
    rows = []
    valid1 = {}
    for th in nts:
        b1 = med(c.kstream.get((1, 16, "pad", 0, th, "hi"), {}))
        rd = med(c.ceil.get(("read16", th, "hi"), {})) or med(c.ceil.get(("read", th, "hi"), {}))
        valid1[th] = (b1 / rd) if (b1 and rd) else None
    for th in nts:
        bw1 = ks(1, 16, "pad", 0, th)
        for k in (47, 141):
            al = ratio_ci(ks(k, 16, "pad", 0, th), ks(k, 16, "pow2", 0, th)) if ks(k, 16, "pow2", 0, th) else None
            pf = ratio_ci(ks(k, 16, "pad", pfb, th), ks(k, 16, "pad", 0, th)) if pfb and ks(k, 16, "pad", pfb, th) else None
            rs = ratio_ci(ks(k, 16, "pad", pfb, th), bw1) if pfb and bw1 and ks(k, 16, "pad", pfb, th) else None
            cnt = bool(c.kspmu)
            va = verdict_ge(al, 1.25, 1.1)
            vp = verdict_ge(pf, 1.15, 1.05)
            vr = verdict_le(rs, 0.85, 0.95)
            if valid1.get(th) is not None and valid1[th] < 0.9:
                vr = f"invalid: BW(k=1) is {valid1[th]:.2f} x the 16-byte read"
            rows.append([thr_name.get(th, th), k, fmt_ci(al), va, fmt_ci(pf), vp, fmt_ci(rs), vr])
            note = "" if cnt else " (refill clause not tested: no counters)"
            V.append(("RQ1 aliasing", f"k={k}, {thr_name.get(th, th)}", fmt_ci(al), va + note))
            V.append(("RQ1 prefetch coverage/MLP", f"k={k}, {thr_name.get(th, th)}", fmt_ci(pf), vp))
            V.append(("RQ1 residual at compulsory traffic", f"k={k}, {thr_name.get(th, th)}", fmt_ci(rs),
                      vr + ("" if cnt else " (traffic clause not tested)")))
        V.append(("RQ1 TLB pressure", thr_name.get(th, th), "–", "not tested" if not c.kspmu else "see counters"))
    if rows:
        T.append("### RQ1: k-stream mechanisms (g = 16 B)\n\nRatios of median bandwidth with bootstrap 95% CIs. "
                 "Aliasing = pad / pow2; prefetch = pad+pf / pad; residual = pad+pf / BW(k = 1)."
                 f" Software prefetch distance: {pfb} B.\n\n"
                 "| threads | k | aliasing | verdict | prefetch | verdict | residual | verdict |\n|---|---|---|---|---|---|---|---|\n" +
                 "\n".join("| " + " | ".join(str(x) for x in r) + " |" for r in rows))
    # knee and sweep table
    sweep = {}
    for th in nts:
        b1 = med(c.kstream.get((1, 16, "pad", 0, th, "hi"), {}))
        pts = []
        for k in sorted({k[0] for k in c.kstream if k[1] == 16 and k[2] == "pad" and k[3] == 0 and k[4] == th}):
            m = med(c.kstream[(k, 16, "pad", 0, th, "hi")])
            pts.append((k, m))
        # knee: smallest k from which padded bandwidth stays <= 0.9 x BW(1)
        knee = next((k for i, (k, m) in enumerate(pts)
                     if b1 and all(m2 <= 0.9 * b1 for _, m2 in pts[i:])), None)
        sweep[th] = (pts, b1, knee)
        pow2 = [(k, med(c.kstream[(k, 16, "pow2", 0, th, "hi")]))
                for k in sorted({k[0] for k in c.kstream if k[1] == 16 and k[2] == "pow2" and k[3] == 0 and k[4] == th})]
        sweep[th] = (pts, b1, knee, pow2)
    if any(v[0] for v in sweep.values()):
        lines = []
        for th, (pts, b1, knee, pow2) in sweep.items():
            v = valid1.get(th)
            lines.append(f"- {thr_name.get(th, th)}: BW(k=1) = {b1:.1f} GB/s"
                         + (f" ({v:.2f} × the 16-byte STREAM read; the harness check needs ≥ 0.9)" if v else "")
                         + f"; knee (smallest k from which padded BW stays ≤ 0.9 × BW(1)): {knee if knee else 'none up to 141'}.")
        T.append("**Padded sweep.**\n\n" + "\n".join(lines))
        fig_kstream(c, sweep, pfb, figs)

    # ---- RQ2: kernel ladder
    def kt(kernel, variant, layout, th, order="real", freq="hi"):
        return groups(c.kernels.get((kernel, variant, layout, order, "real", th, freq), {}))

    rows = []
    ladder = {}
    for kern, var in (("k2", "net_i16"), ("fused", "fused_i16")):
        for th in nts:
            t = {l: kt(kern, var, l, th) for l in ("pow2", "pow2pf", "pad", "pf", "blk", "blkpf")}
            if not all(t[l] for l in ("pow2", "pow2pf", "pad", "pf", "blk")):
                continue
            px = c.kmeta[(kern, var, "blk", "real", "real", th, "hi")]["pixels"]
            bpp = c.kmeta[(kern, var, "blk", "real", "real", th, "hi")]["bytes_per_px"]
            steps = {"aliasing pow2→pad": ratio_ci(t["pow2"], t["pad"]),
                     "prefetch pad→pf": ratio_ci(t["pad"], t["pf"]),
                     "residual pf→blk": ratio_ci(t["pf"], t["blk"]),
                     "order check pow2→pow2pf": ratio_ci(t["pow2"], t["pow2pf"]),
                     "total pow2→blk": ratio_ci(t["pow2"], t["blk"]),
                     "blk→blk+pf": ratio_ci(t["blk"], t["blkpf"]) if t["blkpf"] else None}
            mpx = {l: px / np.median(np.concatenate(v)) / 1e6 for l, v in t.items() if v}
            ladder[(var, th)] = (mpx, steps, t, px)
            read = med(c.ceil.get(("read", th, "hi"), {}))
            frac = (mpx["blk"] * 1e6 * bpp / 1e9 / read) if read else None
            rows.append([var, thr_name.get(th, th)] + [f"{mpx[l]:.0f}" if l in mpx else "–" for l in ("pow2", "pow2pf", "pad", "pf", "blk", "blkpf")] +
                        [fmt_ci(steps[s]) for s in ("aliasing pow2→pad", "prefetch pad→pf", "residual pf→blk", "total pow2→blk", "blk→blk+pf")] +
                        [f"{frac:.2f}" if frac else "–"])
    if rows:
        T.append("### RQ2: cost in the kernel (layout ladder)\n\nMpx/s per layout; step ratios are speedups (time before / time after) "
                 "with bootstrap 95% CIs. Last column: blocked compulsory traffic as a share of STREAM read at the same thread count.\n\n"
                 "| variant | threads | pow2 | pow2+pf | pad | pad+pf | blk | blk+pf | aliasing step | prefetch step | residual step | total pow2→blk | blk→blk+pf | blk / STREAM |\n"
                 "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|\n" +
                 "\n".join("| " + " | ".join(str(x) for x in r) + " |" for r in rows))
        fig_ladder(c, ladder, figs)

    # ---- in-core ceilings
    inc = {}
    for key, d in c.kernels.items():
        if key[2] == "incore":
            m = c.kmeta[key]
            inc[(key[1], key[5])] = m["pixels"] / np.median(np.concatenate(groups(d))) / 1e6
    if inc:
        T.append("### In-core ceilings (pool of distinct blocked groups, half of L2 per thread)\n\n| variant | threads | Mpx/s |\n|---|---|---|\n" +
                 "\n".join(f"| {v} | {th} | {x:.1f} |" for (v, th), x in sorted(inc.items())))

    # RQ2 judgement where RQ5 is unavailable: judge a step when rate <= 0.8 C
    rq5 = any(k[6] == "lo" for k in c.kernels)
    for (var, th), (mpx, steps, t, px) in ladder.items():
        C = inc.get((var, th))
        for s, ci in steps.items():
            if s.startswith("total") or s.startswith("order") or s.startswith("blk→"):
                continue
            start = {"aliasing pow2→pad": "pow2", "prefetch pad→pf": "pad", "residual pf→blk": "pf"}[s]
            judged = rq5 or (C is not None and mpx[start] <= 0.8 * C)
            if not judged:
                v = "not applicable (start may be in-core-bound; no DVFS)"
            else:
                v = {"supported": "helps", "refuted": "hurts", "inconclusive": "no clear effect"}[verdict_ge(ci, 1.05, 1.0)]
            V.append((f"RQ2 {s}", f"{var}, {thr_name.get(th, th)}", fmt_ci(ci), v))

    # ---- RQ3 ladder
    lad = {}
    for v in ("qs_wirth", "qs_branchy", "qs_branchless", "net_scalar", "net_f32"):
        for o in ("real", "shuf25", "shuf50", "shuf75", "shuffled", "sorted"):
            g = kt("k2", v, "blk", 1, order=o)
            if g:
                lad[(v, o)] = g
    if lad:
        px = next(c.kmeta[k]["pixels"] for k in c.kmeta if k[0] == "k2")
        orders = ("real", "shuf25", "shuf50", "shuf75", "shuffled", "sorted")
        rows = []
        for v in ("qs_wirth", "qs_branchy", "qs_branchless", "net_scalar", "net_f32"):
            rows.append([v] + [f"{px / np.median(np.concatenate(lad[(v, o)])) / 1e6:.2f}" if (v, o) in lad else "–" for o in orders])
        work = []
        for v in ("qs_branchy", "qs_branchless"):
            for o in orders:
                m = c.kmeta.get(("k2", v, "blk", o, "real", 1, "hi"))
                if m and "cmp_per_px" in m:
                    work.append((v, o, m["cmp_per_px"], m["swaps_per_px"]))
        T.append("### RQ3: branches → algorithm → SIMD (blocked float32 stack, 1 thread)\n\nMpx/s by input order.\n\n"
                 "| variant | " + " | ".join(orders) + " |\n|---|" + "---|" * len(orders) + "\n" +
                 "\n".join("| " + " | ".join(r) + " |" for r in rows))
        if work:
            T.append("Work per pixel (instrumented, untimed): " + "; ".join(
                f"{v} {o}: {cm:.1f} comparisons, {sw:.1f} swaps" for v, o, cm, sw in work if o in ("real", "shuffled", "sorted")))
        if ("qs_branchy", "real") in lad and ("qs_branchless", "real") in lad:
            a = ratio_ci(lad[("qs_branchy", "real")], lad[("qs_branchless", "real")])
            V.append(("RQ3 (a) select vs branch, real order", "1 thread", fmt_ci(a), verdict_ge(a, 1.3, 1.1)))
        if ("qs_branchy", "real") in lad and ("qs_branchy", "shuffled") in lad:
            b = ratio_ci(lad[("qs_branchy", "shuffled")], lad[("qs_branchy", "real")])
            wr = {o: cm for v, o, cm, sw in work if v == "qs_branchy"}
            ok = "real" in wr and "shuffled" in wr and abs(wr["real"] / wr["shuffled"] - 1) <= 0.03
            vb = verdict_ge(b, 1.10, 1.03) if ok else "not tested (work differs)"
            V.append(("RQ3 (b) real vs shuffled, branch variant", "1 thread", fmt_ci(b), vb + (" (equal work checked)" if ok else "")))
        steps = [("qs_branchless", "net_scalar", "algorithm: branchless QS → scalar network"),
                 ("net_scalar", "net_f32", "data parallelism: scalar → SIMD network")]
        for a_, b_, name in steps:
            if (a_, "real") in lad and (b_, "real") in lad:
                V.append((f"RQ3 ladder, {name}", "1 thread", fmt_ci(ratio_ci(lad[(a_, "real")], lad[(b_, "real")])), "reported"))
        V.append(("RQ3 (c) misprediction stall share", "1 thread", "–",
                  "not tested (no counters)" if not any(k[0] == "k2" for k in c.kcount) else "see counters"))

    # ---- RQ4
    def speed(a, b, th):
        ga, gb = kt(*a, th), kt(*b, th)
        return ratio_ci(ga, gb) if ga and gb else None
    for th in nts:
        f = speed(("unfused", "net_i16", "blk"), ("fused", "fused_i16", "blk"), th)
        n = speed(("k2", "net_f32_i16", "blk"), ("k2", "net_i16", "blk"), th)
        cls = "" if rq5 else " (class needs RQ5; not applicable)"
        if f:
            V.append(("RQ4a fusion (unfused / fused time)", thr_name.get(th, th), fmt_ci(f), "reported" + cls))
        if n:
            V.append(("RQ4b narrowing (f32-on-i16 / i16 time)", thr_name.get(th, th), fmt_ci(n), "reported" + cls))
    V.append(("RQ5 boundedness (DVFS)", "all", "–", "tested" if rq5 else "not tested (no frequency control on this host)"))

    # ---- RQ6 e2e
    erow = []
    for (dec, mode, th), lst in sorted(c.e2e.items()):
        st = lst[0]["stages_runs"]
        dec_s = [a + b for a, b in zip(st["inflate"], st["predictor"])] if mode == "separate" else st["decode_fused"]
        ci = ratio_ci([dec_s], [st["median"]])
        erow.append([dec, mode, th] + [f"{np.median(st[s]) * 1e3:.1f}" for s in
                                       ("read", "inflate", "predictor", "layout", "decode_fused", "median", "gistar")] + [fmt_ci(ci)])
        if dec == "libdeflate" and mode == "separate":
            V.append(("RQ6 decode / median", f"{dec}, {thr_name.get(th, th)}", fmt_ci(ci), verdict_ge(ci, 3.0, 1.5)))
    if erow:
        cold = ""
        if c.e2e_cold:
            rd = [r["stages_med"]["read"] for r in c.e2e_cold]
            cold = f"\n\nCold-cache read of the compressed tiles: median {np.median(rd) * 1e3:.0f} ms over {len(rd)} runs."
        T.append("### RQ6: end to end (ms per stage, medians)\n\n| decoder | mode | threads | read | inflate | predictor | layout | decode (fused) | median | Gi* | decode / median |\n"
                 "|---|---|---|---|---|---|---|---|---|---|---|\n" +
                 "\n".join("| " + " | ".join(str(x) for x in r) + " |" for r in erow) + cold)
        fig_e2e(c, figs)
    if inc and ladder:
        fig_roofline(c, ladder, inc, sweep, figs)
    return T, V


# ---------------------------------------------------------------- figures
def _style(ax, title, xlabel, ylabel):
    ax.set_title(title, color=INK, fontsize=11, loc="left")
    ax.set_xlabel(xlabel, color=INK2, fontsize=9)
    ax.set_ylabel(ylabel, color=INK2, fontsize=9)
    ax.tick_params(colors=INK2, labelsize=8)
    ax.grid(True, color=GRID, linewidth=0.6)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(GRID)


def _plt():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    return plt


def _log2_ticks(ax, ks):
    """plain-number ticks at the measured k values on a log2 axis"""
    from matplotlib.ticker import FixedLocator, NullLocator
    ticks = [k for k in (1, 2, 4, 8, 16, 32, 64, 128) if min(ks) <= k <= max(ks) * 1.1] or list(ks)
    ax.xaxis.set_major_locator(FixedLocator(ticks))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.set_xticklabels([str(t) for t in ticks])


def fig_kstream(c, sweep, pfb, figs):
    plt = _plt()
    ths = sorted(sweep)
    fig, axes = plt.subplots(1, len(ths), figsize=(5.2 * len(ths), 3.6), squeeze=False)
    for ax, th in zip(axes[0], ths):
        pts, b1, knee, pow2 = sweep[th]
        if pts:
            ax.plot([k for k, _ in pts], [m for _, m in pts], color=C1, lw=1.5, marker="o", ms=5, label="padded pitch")
            ax.annotate("padded", (pts[-1][0], pts[-1][1]), textcoords="offset points", xytext=(4, 4), color=INK, fontsize=8)
        if pow2:
            ax.plot([k for k, _ in pow2], [m for _, m in pow2], color=C2, lw=1.5, marker="s", ms=5, label="power-of-two pitch")
            ax.annotate("power-of-two", (pow2[-1][0], pow2[-1][1]), textcoords="offset points", xytext=(4, -10), color=INK, fontsize=8)
        if pfb:
            pf = [(k, med(c.kstream[(k, 16, "pad", pfb, th, "hi")])) for k in (47, 141) if (k, 16, "pad", pfb, th, "hi") in c.kstream]
            if pf:
                ax.plot([k for k, _ in pf], [m for _, m in pf], ls="none", color=C3, marker="D", ms=6, label="padded + prefetch")
        ax.set_xscale("log", base=2)
        _log2_ticks(ax, [k for k, _ in pts] or [1, 141])
        ax.set_ylim(bottom=0)
        _style(ax, f"{c.name}: read bandwidth vs streams, {th} thread{'s' if th > 1 else ''}",
               "concurrent streams k (16-byte visits)", "GB/s")
        ax.legend(frameon=False, fontsize=8, labelcolor=INK)
    fig.tight_layout()
    p = f"fig_kstream_{c.name}.png"
    fig.savefig(os.path.join(figs, p), dpi=150)
    plt.close(fig)


def fig_ladder(c, ladder, figs):
    plt = _plt()
    ths = sorted({th for _, th in ladder})
    lays = ("pow2", "pow2pf", "pad", "pf", "blk", "blkpf")
    names = ("pow2", "pow2+pf", "pad", "pad+pf", "blk", "blk+pf")
    fig, axes = plt.subplots(1, len(ths), figsize=(5.2 * len(ths), 3.6), squeeze=False)
    for ax, th in zip(axes[0], ths):
        x = np.arange(len(lays))
        for j, (var, col) in enumerate((("net_i16", C1), ("fused_i16", C2))):
            if (var, th) not in ladder:
                continue
            mpx, steps, t, px = ladder[(var, th)]
            ys, lo, hi = [], [], []
            for l in lays:
                if not t.get(l):
                    ys.append(0); lo.append(0); hi.append(0)
                    continue
                b = boot_stat(t[l])
                ys.append(px / np.median(np.concatenate(t[l])) / 1e6)
                lo.append(ys[-1] - px / np.percentile(b, 97.5) / 1e6)
                hi.append(px / np.percentile(b, 2.5) / 1e6 - ys[-1])
            ax.bar(x + (j - 0.5) * 0.38, ys, width=0.36, color=col, label=var.replace("_", " "),
                   yerr=[lo, hi], error_kw={"ecolor": INK2, "elinewidth": 0.8, "capsize": 2})
        ax.set_xticks(x)
        ax.set_xticklabels(names)
        _style(ax, f"{c.name}: median kernels by layout, {th} thread{'s' if th > 1 else ''}", "layout", "Mpx/s (95% CI)")
        ax.legend(frameon=False, fontsize=8, labelcolor=INK)
    fig.tight_layout()
    fig.savefig(os.path.join(figs, f"fig_ladder_{c.name}.png"), dpi=150)
    plt.close(fig)


def fig_e2e(c, figs):
    plt = _plt()
    from matplotlib.patches import Patch
    stages = ("read", "inflate", "predictor", "layout", "decode_fused", "median", "gistar")
    names = {"read": "read", "inflate": "inflate", "predictor": "predictor undo", "layout": "layout",
             "decode_fused": "decode (fused)", "median": "median", "gistar": "Gi*"}
    cols = {"read": "#9c9c9c", "inflate": C1, "predictor": "#84b9f3", "layout": C3, "decode_fused": "#1b64be",
            "median": C2, "gistar": C4}
    items = sorted(c.e2e.items())
    longest = max(sum(lst[0]["stages_med"].values()) for _, lst in items) * 1e3
    fig, ax = plt.subplots(figsize=(8, 1.2 + 0.55 * len(items)))
    used = []
    for i, ((dec, mode, th), lst) in enumerate(items):
        st = lst[0]["stages_med"]
        left = 0
        for s_ in stages:
            w = st.get(s_, 0) * 1e3
            if w <= 0:
                continue
            ax.barh(i, w, left=left, color=cols[s_], edgecolor="white", linewidth=1.5, height=0.6)
            if s_ not in used:
                used.append(s_)
            if w > 0.16 * longest:
                ax.text(left + w / 2, i, names[s_], ha="center", va="center", fontsize=7, color="white")
            left += w
    ax.set_yticks(range(len(items)))
    ax.set_yticklabels([f"{d} {m}, {t} thr" for (d, m, t), _ in items])
    _style(ax, f"{c.name}: end-to-end time per stage (median)", "ms for the 47-scene study block", "")
    ax.grid(axis="y", visible=False)
    ax.legend(handles=[Patch(color=cols[s_], label=names[s_]) for s_ in stages if s_ in used],
              frameon=False, fontsize=7, labelcolor=INK, ncol=len(used), loc="upper center",
              bbox_to_anchor=(0.5, -0.28))
    fig.tight_layout()
    fig.savefig(os.path.join(figs, f"fig_e2e_{c.name}.png"), dpi=150)
    plt.close(fig)


def fig_roofline(c, ladder, inc, sweep, figs):
    plt = _plt()
    th = max(th for _, th in ladder)
    read = med(c.ceil.get(("read", th, "hi"), {}))
    k47 = med(c.kstream.get((47, 16, "pow2", 0, th, "hi"), {}))
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    xs = np.logspace(-3, -1.5, 50)                       # pixels per byte
    if read:
        ax.plot(xs, read * 1e3 * xs, color=INK2, lw=1.2)
        ax.annotate(f"STREAM read {read:.0f} GB/s", (xs[-1], read * 1e3 * xs[-1]), textcoords="offset points",
                    xytext=(-120, 6), fontsize=8, color=INK2)
    if k47:
        ax.plot(xs, k47 * 1e3 * xs, color=C2, lw=1.2, ls="--")
        ax.annotate(f"47 power-of-two streams {k47:.1f} GB/s", (xs[-1], k47 * 1e3 * xs[-1]), textcoords="offset points",
                    xytext=(-150, -12), fontsize=8, color=INK2)
    for (var, col) in (("net_i16", C1), ("fused_i16", C3)):
        if (var, th) not in ladder:
            continue
        mpx, steps, t, px = ladder[(var, th)]
        bpp = c.kmeta[("k2" if var == "net_i16" else "fused", var, "blk", "real", "real", th, "hi")]["bytes_per_px"]
        for l, mk, dy in (("pow2", "s", -10), ("pad", "^", 0), ("blk", "o", 10)):
            ax.plot([1 / bpp], [mpx[l]], marker=mk, ms=7, color=col, ls="none")
            ax.annotate(f"{var} {l}", (1 / bpp, mpx[l]), textcoords="offset points", xytext=(8, dy), fontsize=7,
                        color=INK, va="center")
        if (var, th) in inc:
            ax.axhline(inc[(var, th)], color=col, lw=1.0, ls=":")
            ax.annotate(f"in-core {var}", (xs[0], inc[(var, th)]), textcoords="offset points", xytext=(2, 3), fontsize=7, color=INK2)
    ax.set_xscale("log")
    ax.set_yscale("log")
    from matplotlib.ticker import FuncFormatter
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    _style(ax, f"{c.name}: pixel roofline, {th} threads", "pixels per compulsory byte", "Mpx/s")
    fig.tight_layout()
    fig.savefig(os.path.join(figs, f"fig_roofline_{c.name}.png"), dpi=150)
    plt.close(fig)


# ----------------------------------------------------------- knee / THP test
def knee_table(c, th=1):
    """per k: (pad BW, pow2 BW, aliasing ratio CI) at g = 16 B"""
    rows = {}
    ks_ = sorted({k[0] for k in c.kstream if k[1] == 16 and k[3] == 0 and k[4] == th and k[5] == "hi"})
    for k in ks_:
        pad = groups(c.kstream.get((k, 16, "pad", 0, th, "hi"), {}))
        pw = groups(c.kstream.get((k, 16, "pow2", 0, th, "hi"), {}))
        if pad and pw:
            rows[k] = (np.median(np.concatenate(pad)), np.median(np.concatenate(pw)), ratio_ci(pad, pw), pad, pw)
    return rows


def thp_test(cl, out):
    """dev-host pre-registered test (DESIGN.md §1): gap opens above k ~ 12;
    with THP always the gap at k >= 24 is larger and the padded curve barely moves"""
    T, V = [], []
    for name in sorted(cl):
        if name.endswith("-thpalways") or name + "-thpalways" not in cl:
            continue
        a, b = knee_table(cl[name]), knee_table(cl[name + "-thpalways"])
        if not a or not b:
            continue
        rows = []
        for k in sorted(set(a) & set(b)):
            pad_ratio = ratio_ci(b[k][3], a[k][3])
            gap_ratio = None
            if a[k][2] and b[k][2]:
                ra = boot_stat(a[k][3]) / boot_stat(a[k][4])
                rb = boot_stat(b[k][3]) / boot_stat(b[k][4])
                q = rb / ra
                gap_ratio = {"ratio": float(b[k][2]["ratio"] / a[k][2]["ratio"]), "lo": float(np.percentile(q, 2.5)),
                             "hi": float(np.percentile(q, 97.5))}
            rows.append((k, a[k], b[k], pad_ratio, gap_ratio))
        T.append(f"### Pre-registered knee and page-size test ({name}, 1 thread, g = 16 B)\n\n"
                 "Aliasing gap = padded / power-of-two bandwidth. THP `always` backs the buffer with 2 MB pages.\n\n"
                 "| k | pad GB/s (never) | pow2 GB/s (never) | gap, THP never | gap, THP always | gap always / never | pad always / never |\n"
                 "|---|---|---|---|---|---|---|\n" +
                 "\n".join(f"| {k} | {x[0]:.1f} | {x[1]:.1f} | {fmt_ci(x[2])} | {fmt_ci(y[2])} | {fmt_ci(g)} | {fmt_ci(p)} |"
                           for k, x, y, p, g in rows))
        small = [r for r in rows if r[0] <= 8]
        big = [r for r in rows if r[0] >= 16]
        if small and big:
            ok_small = all(r[1][2]["hi"] < 1.1 for r in small)
            ok_big = all(r[1][2]["lo"] > 1.1 for r in big)
            bad = any(r[1][2]["lo"] > 1.1 for r in small) or any(r[1][2]["hi"] <= 1.1 for r in big if r[0] >= 24)
            v = "supported" if ok_small and ok_big else ("refuted" if bad else "inconclusive")
            first = next((r[0] for r in rows if r[1][2]["lo"] > 1.1), None)
            V.append(("dev-host knee: gap opens above k ≈ 12", name, f"first k with gap CI > 1.1: {first}", v))
        big24 = [r for r in rows if r[0] >= 24 and r[4]]
        if big24:
            ok = all(r[4]["lo"] > 1.0 for r in big24)
            padok = all(0.8 <= r[3]["lo"] and r[3]["hi"] <= 1.25 for r in big24 if r[3])   # "unchanged" (DESIGN §2)
            refuted = all(r[4]["hi"] < 1.0 for r in big24)
            v = "supported" if ok and padok else ("refuted" if refuted else "inconclusive")
            V.append(("dev-host THP: gap larger with 2 MB pages at k ≥ 24, padded unchanged", name,
                      "; ".join(f"k={r[0]}: {fmt_ci(r[4])}" for r in big24), v))
        fig_knee(name, rows, out)
    return T, V


def fig_knee(name, rows, figs):
    plt = _plt()
    fig, ax = plt.subplots(figsize=(6.4, 3.8))
    ks_ = [r[0] for r in rows]
    for idx, (lab, col, mk) in enumerate((("THP never (4 KB pages)", C1, "o"), ("THP always (2 MB pages)", C2, "s"))):
        ys = [r[1 + idx][2]["ratio"] for r in rows]
        lo = [r[1 + idx][2]["ratio"] - r[1 + idx][2]["lo"] for r in rows]
        hi = [r[1 + idx][2]["hi"] - r[1 + idx][2]["ratio"] for r in rows]
        ax.errorbar(ks_, ys, yerr=[lo, hi], color=col, marker=mk, ms=5, lw=1.5, capsize=2, label=lab)
        ax.annotate(lab.split(" (")[0], (ks_[-1], ys[-1]), textcoords="offset points", xytext=(4, 2), fontsize=8, color=INK)
    ax.axvline(12, color=INK2, lw=0.8, ls=":")
    ax.annotate("12-way L1D", (12, ax.get_ylim()[1]), textcoords="offset points", xytext=(3, -12), fontsize=8, color=INK2)
    ax.axhline(1, color=GRID, lw=1)
    ax.set_xscale("log", base=2)
    _log2_ticks(ax, ks_)
    _style(ax, f"{name}: aliasing gap vs streams (1 thread, 16-byte visits)", "concurrent streams k",
           "padded / power-of-two bandwidth")
    ax.legend(frameon=False, fontsize=8, labelcolor=INK)
    fig.tight_layout()
    fig.savefig(os.path.join(figs, f"fig_knee_{name}.png"), dpi=150)
    plt.close(fig)


# -------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("paths", nargs="*", default=["results"])
    ap.add_argument("--out", default=None)
    args = ap.parse_args()
    recs = load(args.paths)
    if not recs:
        sys.exit("no runs.jsonl found")
    out = args.out or os.path.join(args.paths[0], "analysis")
    os.makedirs(out, exist_ok=True)
    cl = index(recs)
    md, allv = [], {}
    for name in sorted(cl):
        c = cl[name]
        T, V = analyze_cluster(c, out, out)
        allv[name] = [{"question": q, "where": w, "ratio_ci": r, "verdict": v} for q, w, r, v in V]
        md.append(f"## {name}\n\nISA {c.isa or '–'}, page size {c.page or '–'} B, threads {sorted(c.threads) or [1]}; "
                  f"{c.discarded} throttled runs discarded.\n\n" + "\n\n".join(T) +
                  "\n\n### Verdicts\n\n| question | where | ratio [95% CI] | verdict |\n|---|---|---|---|\n" +
                  "\n".join(f"| {q} | {w} | {r} | {v} |" for q, w, r, v in V))
    T, V = thp_test(cl, out)
    if T:
        md.append("## Page-size test\n\n" + "\n\n".join(T) + "\n\n| question | where | result | verdict |\n|---|---|---|---|\n" +
                  "\n".join(f"| {q} | {w} | {r} | {v} |" for q, w, r, v in V))
        allv["thp_test"] = [{"question": q, "where": w, "result": r, "verdict": v} for q, w, r, v in V]
    open(os.path.join(out, "summary.md"), "w").write(
        "# Results summary (generated by python/analyze.py)\n\n" + "\n\n".join(md) + "\n")
    json.dump(allv, open(os.path.join(out, "verdicts.json"), "w"), indent=1)
    print(f"wrote {out}/summary.md, verdicts.json and figures for {', '.join(sorted(cl))}")


if __name__ == "__main__":
    main()
