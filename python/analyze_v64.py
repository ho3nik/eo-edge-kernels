#!/usr/bin/env python3
"""The pass marks of DESIGN.md §2f (v6.4) from the runs of tools/run_v64.sh.

    python3 python/analyze_v64.py                       results/v64 -> results/analysis-v64
    python3 python/analyze_v64.py results/v64 --out DIR

Writes DIR/summary.md (tables and verdicts) and DIR/verdicts.json.

Statistics follow analyze.py: each process contributes the median of its
repetitions; intervals come from the hierarchical bootstrap (boots, then
processes within each boot; 2000 resamples, seed 20261129), 95% percentile
intervals. Before any statistic, the analysis drops every process that was
throttled and every process in which a frame moved between the two reads of
its frame map (§2f). A mark whose data a run did not produce is "not tested".
tests/test_analyze_v64.py checks the marks on synthetic runs with known answers.
"""
import argparse
import collections
import json
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import analyze as A  # noqa: E402

SECTIONS = ("fmap", "fmapcnt", "kstack", "kstackcnt", "place", "calib")
STATES = ("fresh", "late", "frag", "compact")
E1_K = (1, 16, 24, 32, 47, 64, 141)
LAYOUTS4 = (("pow2", "seq"), ("pow2", "shuffle"), ("pow2", "shuffle-stack"), ("pow2", "shuffle-other"),
            ("pad", "seq"), ("pad", "shuffle"))
CAL_RANGE = {"randline": {"l1d_cache_refill": (0.9, 1.2375), "l2d_cache_refill": (0.9, 1.2375),
                          "l3d_cache_refill": (0.9, 1.2375)},
             "l1set": {"l1d_cache_refill": (0.9, 1.1), "l2d_cache_refill": (0.0, 0.1), "l3d_cache_refill": (0.0, 0.1)}}


# ------------------------------------------------------------------ loading
def moved(res):
    """frames changed between the two reads of the frame map"""
    if (res.get("frames_moved") or 0) > 0:
        return True
    return any((b.get("frames_moved") or 0) > 0 for b in (res.get("frames") or {}).values() if isinstance(b, dict))


def kind_of(res):
    if res.get("test") == "kstream":
        return "ks"
    if res.get("test") in ("read16", "read"):
        return res["test"]
    if res.get("test") == "framebench":
        return "fb"
    if res.get("test") == "calib":
        return "calib"
    if "kernel" in res:
        return "bench"
    return None


def load(paths):
    """normalized records of the §2f sections, with the discarded processes removed"""
    raw = [r for r in A.load(paths) if r.get("section") in SECTIONS and isinstance(r.get("result"), dict)]
    info = {"records": len(raw), "throttled": set(), "moved": set(), "procs": set()}
    out = []
    for r in raw:
        res = r["result"]
        pid = (r.get("_dir"), r.get("proc_n"), r.get("t0"))
        info["procs"].add(pid)
        if A.throttled(res, r.get("freq_khz", 0) or 0) or A.fw_throttled(r.get("fw_throttle")):
            info["throttled"].add(pid)
        if moved(res):
            info["moved"].add(pid)
        kind = kind_of(res)
        if kind is None:
            continue
        out.append({"pid": pid, "boot": r.get("boot", "?"), "state": r.get("state") or "", "section": r["section"],
                    "core": A.core_of(r.get("cluster", "")), "cluster": r.get("cluster", ""), "uptime": r.get("uptime"),
                    "kind": kind, "cnt": A.counted(res), "cpass": A.counter_pass(res), "res": res})
    bad = info["throttled"] | info["moved"]
    return [x for x in out if x["pid"] not in bad], info


def sel(R, **f):
    """records whose fields (or result fields, prefixed r_) match"""
    out = []
    for x in R:
        ok = True
        for k, v in f.items():
            have = x["res"].get(k[2:]) if k.startswith("r_") else x.get(k)
            if callable(v):
                ok = v(have)
            elif isinstance(v, (tuple, set, frozenset)):
                ok = have in v
            else:
                ok = have == v
            if not ok:
                break
        if ok:
            out.append(x)
    return out


def G(recs, val):
    """{boot: [np.array per process]}, as analyze.py builds its groups"""
    g = collections.defaultdict(list)
    for x in recs:
        v = val(x["res"])
        if v is None:
            continue
        a = np.atleast_1d(np.asarray(v, float))
        a = a[np.isfinite(a)]
        if len(a):
            g[x["boot"]].append(a)
    return dict(g) or None


def reps(res):
    return res.get("reps") or ([res["median"]] if "median" in res else None)


def times(res):
    return res.get("runs")


def med(recs, val):
    v = [val(x["res"]) for x in recs]
    v = [float(a) for a in v if a is not None and math.isfinite(float(a)) and float(a) >= 0]
    return float(np.median(v)) if v else None


def per_line(res, ev):
    pmu = res.get("pmu") or {}
    if ev not in pmu:
        return None
    if res.get("test") == "framebench":
        b = res.get("pmu_bytes") or 0
    else:
        b = (res.get("bytes_per_rep") or 0) * res.get("pmu_reps", 1)
    return pmu[ev] / (b / 64) if b else None


def spearman(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok], y[ok]
    if len(x) < 3:
        return None, len(x)

    def rank(a):
        o = np.argsort(a, kind="mergesort")
        r = np.empty(len(a))
        r[o] = np.arange(len(a), dtype=float)
        for v in np.unique(a):                     # ties share their average rank
            m = a == v
            if m.sum() > 1:
                r[m] = r[m].mean()
        return r
    rx, ry = rank(x), rank(y)
    if rx.std() == 0 or ry.std() == 0:
        return None, len(x)
    return float(np.corrcoef(rx, ry)[0, 1]), len(x)


def fx(v, d=2):
    return "–" if v is None else f"{v:.{d}f}"


def gap(Gpad, Gpow):
    """BW(pad 37) / BW(pow2): a ratio CI"""
    return A.ratio(Gpad, Gpow)


def qratio(Gs_pad, Gs_pow, Gx_pad, Gx_pow):
    """q = gap(random order) / gap(address order), as §2c"""
    gs, gx = A.ratio(Gs_pad, Gs_pow), A.ratio(Gx_pad, Gx_pow)
    if not (gs and gx):
        return None
    num = A.dist(Gx_pad) / A.dist(Gx_pow)
    den = A.dist(Gs_pad) / A.dist(Gs_pow)
    return A.ci(num / den, gx["ratio"] / gs["ratio"])


# ------------------------------------------------------------------ verdict log
class Log:
    def __init__(self):
        self.V, self.T = [], []

    def mark(self, exp, name, where, value, ok, detail=""):
        verdict = "not tested" if ok is None else "pass" if ok else "fail"
        self.V.append({"experiment": exp, "mark": name, "where": where, "value": value, "verdict": verdict,
                       "detail": detail})
        return ok

    def verdict(self, exp, oks, extra=""):
        v = {True: "pass", False: "fail", None: "not tested"}[allok(oks)]
        self.V.append({"experiment": exp, "mark": "experiment verdict", "where": "", "value": None, "verdict": v,
                       "detail": extra})
        return v


def allok(oks):
    oks = list(oks)
    if any(o is False for o in oks):
        return False
    if not oks or any(o is None for o in oks):
        return None
    return True


# ------------------------------------------------------------------ experiment 1
def ks1(R, state, k, pitch, touch, th):
    """the timing records of one read-test point"""
    return sel(R, kind="ks", section="fmap", state=state, r_k=k, r_pitch=pitch, r_touch=touch, r_threads=th,
               cpass=False)


def exp1(R, L, nt1=1):
    exp = "1 frame map of the read test"
    m2rec = lambda k, t, boot=None: [x for x in sel(R, kind="ks", section=("fmap", "fmapcnt"), state="fresh", r_k=k,
                                                     r_pitch="pow2", r_touch=t, r_threads=nt1)
                                     if boot is None or x["boot"] == boot]
    boots = sorted({x["boot"] for x in sel(R, kind="ks", section="fmap", state="fresh")})
    rows, oks = [], []
    for k in E1_K:
        a, b = m2rec(k, "seq"), m2rec(k, "shuffle")
        ma, mb = med(a, lambda r: r.get("m2")), med(b, lambda r: r.get("m2"))
        m3a, m3b = med(a, lambda r: r.get("m3")), med(b, lambda r: r.get("m3"))
        da, db = med(a, lambda r: r.get("d_share")), med(b, lambda r: r.get("d_share"))
        ca, cb = med(a, lambda r: r.get("phys_contig")), med(b, lambda r: r.get("phys_contig"))
        Gs = lambda p, t: A_G(R, "fresh", k, p, t, nt1)
        gs, gx = gap(Gs("pad", "seq"), Gs("pow2", "seq")), gap(Gs("pad", "shuffle"), Gs("pow2", "shuffle"))
        rows.append([k, fx(ma), fx(mb), fx(m3a), fx(m3b), fx(ca), fx(cb), fx(da), fx(db), A.fmt(gs), A.fmt(gx)])
    # (a) per boot, address minus random > 0.2 at 16-64
    for k in (16, 24, 32, 47, 64):
        for bt in boots:
            ma = med(m2rec(k, "seq", bt), lambda r: r.get("m2"))
            mb = med(m2rec(k, "shuffle", bt), lambda r: r.get("m2"))
            d = None if ma is None or mb is None else ma - mb
            oks.append(L.mark(exp, "M2 address − M2 random > 0.2", f"k={k}, boot {bt}", d, None if d is None else d > 0.2))
        if not boots:
            oks.append(L.mark(exp, "M2 address − M2 random > 0.2", f"k={k}", None, None))
    # (b), (c), (f) pooled medians
    for k, lim in ((47, 0.5), (16, 0.3), (32, 0.3)):
        v = med(m2rec(k, "seq"), lambda r: r.get("m2"))
        oks.append(L.mark(exp, f"M2 address ≥ {lim}", f"k={k}", v, None if v is None else v >= lim))
    for k in (16, 24, 32, 47):
        v = med(m2rec(k, "shuffle"), lambda r: r.get("m2"))
        oks.append(L.mark(exp, "M2 random < 0.05", f"k={k}", v, None if v is None else v < 0.05))
    v3a = med(m2rec(47, "seq"), lambda r: r.get("m3"))
    v3b = med(m2rec(47, "shuffle"), lambda r: r.get("m3"))
    oks.append(L.mark(exp, "M3 address ≥ 0.1", "k=47", v3a, None if v3a is None else v3a >= 0.1))
    oks.append(L.mark(exp, "M3 random < 0.05", "k=47", v3b, None if v3b is None else v3b < 0.05))
    # (d) Spearman over power-of-two cells (boot, k, order): M2 vs L2 refills per line
    cells = m2_l2_cells(R, states=("fresh",), ks=E1_K, touches=("seq", "shuffle"), th=nt1)
    rho, n = spearman([c[0] for c in cells], [c[1] for c in cells])
    oks.append(L.mark(exp, "Spearman(M2, L2 refills per line) ≥ 0.8", f"{n} power-of-two cells", rho,
                      None if rho is None else rho >= 0.8))
    # (e) stripe time vs stripe M2, address order, pow2
    srows = []
    for k in (16, 32, 47):
        xs, ys, zs = [], [], []
        for x in ks1(R, "fresh", k, "pow2", "seq", nt1):
            m, t = x["res"].get("m2_stripes"), x["res"].get("stripe_ms")
            if m and t and len(m) == len(t):
                xs += list(m)
                ys += list(t)
                mt = float(np.median(t))
                zs += [ti / mt for ti in t]
        rho, n = spearman(xs, ys)
        rho2, _ = spearman(xs, zs)
        srows.append([k, n, fx(rho), fx(rho2), fx(float(np.std(xs)) if xs else None)])
        oks.append(L.mark(exp, "Spearman(stripe M2, stripe time) ≥ 0.7", f"k={k}, {n} stripes", rho,
                          None if rho is None else rho >= 0.7))
    v = L.verdict(exp, oks)
    L.T.append("## Experiment 1: frame map of the read test (one core, fresh state)\n\n"
               "M2 and M3: share of plane lines whose cache set holds more of the k planes' lines than it has ways "
               "(L2, L3), at the power-of-two pitch; medians over processes. Contiguity: share of consecutive "
               "virtual pages that are physically consecutive. D: share of pages whose frame offset (frame minus "
               "virtual page, mod the L2 colors) differs from the previous page's. Gap: BW(37-line pad) / BW(power "
               "of two), with 95% intervals.\n\n"
               "| k | M2 addr | M2 rand | M3 addr | M3 rand | contig addr | contig rand | D addr | D rand | "
               "gap addr | gap rand |\n|---|---|---|---|---|---|---|---|---|---|---|\n" +
               "\n".join("| " + " | ".join(str(c) for c in r) + " |" for r in rows) +
               "\n\nStripes (address order, power of two): Spearman over all stripes of all timing processes between "
               "stripe M2 and stripe read time (registered), and with each time divided by its process's median "
               "(reported).\n\n| k | stripes | rho (registered) | rho within process | SD of stripe M2 |\n"
               "|---|---|---|---|---|\n" + "\n".join("| " + " | ".join(str(c) for c in r) + " |" for r in srows) +
               f"\n\n**Verdict: {v}.**")
    return v


def A_G(R, state, k, pitch, touch, th):
    return G(ks1(R, state, k, pitch, touch, th), reps)


def m2_l2_cells(R, states, ks, touches, th):
    """(median M2, median L2 refills per line, label) per (boot, state, k, order) cell at the power-of-two pitch,
    from the counter processes (each carries its own buffer's M2)"""
    cells = []
    recs = [x for x in sel(R, kind="ks", section="fmapcnt", r_pitch="pow2", r_threads=th, state=set(states),
                           r_k=set(ks), r_touch=set(touches)) if x["cnt"] and "l2d_cache_refill" in (x["res"].get("pmu") or {})]
    by = collections.defaultdict(list)
    for x in recs:
        by[(x["boot"], x["state"], x["res"]["k"], x["res"]["touch"])].append(x)
    for key, xs in sorted(by.items(), key=lambda kv: str(kv[0])):
        m2 = med(xs, lambda r: r.get("m2"))
        l2 = med(xs, lambda r: per_line(r, "l2d_cache_refill"))
        if m2 is not None and l2 is not None:
            cells.append((m2, l2, key))
    return cells


# ------------------------------------------------------------------ experiments 2 and 3
def nthreads(R):
    th = sorted({x["res"].get("threads") for x in sel(R, kind="ks", section="fmap")} - {None})
    return th[-1] if th else 4


def exp2(R, L, NT):
    exp = "2 allocator states"
    rows, oks, per = [], [], {}
    for st in STATES:
        for th in (1, NT):
            Gs = lambda p, t: A_G(R, st, 47, p, t, th)
            q = qratio(Gs("pad", "seq"), Gs("pow2", "seq"), Gs("pad", "shuffle"), Gs("pow2", "shuffle"))
            gs = gap(Gs("pad", "seq"), Gs("pow2", "seq"))
            gx = gap(Gs("pad", "shuffle"), Gs("pow2", "shuffle"))
            recs = sel(R, kind="ks", section=("fmap", "fmapcnt"), state=st, r_k=47, r_pitch="pow2", r_threads=th)
            ma = med([x for x in recs if x["res"]["touch"] == "seq"], lambda r: r.get("m2"))
            mb = med([x for x in recs if x["res"]["touch"] == "shuffle"], lambda r: r.get("m2"))
            ca = med([x for x in recs if x["res"]["touch"] == "seq"], lambda r: r.get("phys_contig"))
            m3a = med([x for x in recs if x["res"]["touch"] == "seq"], lambda r: r.get("m3"))
            per[(st, th)] = (gs, ma)
            up = [x["uptime"] for x in sel(R, section="fmap", state=st) if x["uptime"] is not None]
            rows.append([st, th, A.fmt(gs), A.fmt(gx), A.fmt(q), fx(ma), fx(mb), fx(m3a), fx(ca),
                         f"{min(up) / 60:.1f}" if up else "–"])
            oks.append(L.mark(exp, "q = gap(random) / gap(address) < 0.8 (whole interval)", f"{st}, {th} thread(s), k=47",
                              q, None if q is None else q["hi"] < 0.8))
    cells = m2_l2_cells(R, states=STATES, ks=(16, 32, 47), touches=("seq",), th=1)
    rho, n = spearman([c[0] for c in cells], [c[1] for c in cells])
    oks.append(L.mark(exp, "pooled Spearman(M2, L2 refills per line) ≥ 0.8", f"{n} address-order cells, all states",
                      rho, None if rho is None else rho >= 0.8))
    # outcomes that DESIGN §2f says would change the reading (reported, not marks)
    flags = []
    for th in (1, NT):
        for i, s in enumerate(STATES):
            for t in STATES[i + 1:]:
                (ga, ma), (gb, mb) = per.get((s, th), (None, None)), per.get((t, th), (None, None))
                if ga and gb and ma is not None and mb is not None and (ga["lo"] > gb["hi"] or gb["lo"] > ga["hi"]) \
                        and abs(ma - mb) < 0.05:
                    flags.append(f"{th} thread(s): the 47-plane address-order gap differs between {s} and {t} while "
                                 f"M2 does not ({ma:.2f} vs {mb:.2f})")
        gone = [s for s in STATES[1:] if per.get((s, th), (None,))[0] is not None and per[(s, th)][0]["lo"] < 1.1]
        if len(gone) == 3:
            flags.append(f"{th} thread(s): no clear address-order gap at 47 planes (interval reaches below 1.1) in "
                         "every new state")
    v = L.verdict(exp, oks)
    L.T.append("## Experiment 2: allocator states (A76, 47 planes)\n\n"
               "q = gap(random order) / gap(address order), gap = BW(37-line pad) / BW(power of two), with 95% "
               "intervals; M2 and contiguity at the power-of-two pitch, medians over processes. First process: minutes "
               "after boot at the state's first measurement (earliest over boots).\n\n"
               "| state | threads | gap addr | gap rand | q | M2 addr | M2 rand | M3 addr | contig addr | first process (min) |\n"
               "|---|---|---|---|---|---|---|---|---|---|\n" +
               "\n".join("| " + " | ".join(str(c) for c in r) + " |" for r in rows) +
               f"\n\nPooled cells (boot, state, k = 16, 32, 47; address order): Spearman {fx(rho)} over {n} cells.\n\n" +
               ("Failure patterns named in advance: " + "; ".join(flags) + "." if flags else
                "Failure patterns named in advance (gap changes between states while M2 does not; no gap in any new "
                "state): none seen.") + f"\n\n**Verdict: {v}.**")
    return v


def exp3(R, L, NT):
    exp = "3 four-core write-order test"
    oks, rows = [], []
    for th in (1, NT):
        k1 = A_G(R, "fresh", 1, "pad", "seq", th)
        rd = G(sel(R, kind="read16", section="fmap", state="fresh", r_threads=th), reps)
        chk = A.ratio(k1, rd) if k1 and rd else None
        if th == NT:
            oks.append(L.mark(exp, "instrument check BW(k=1, pad) / 16-byte read within 0.9–1.1 (point)",
                              f"{th} threads", chk, None if chk is None else 0.9 <= chk["ratio"] <= 1.1))
        for k in (16, 32, 47):
            Gs = lambda p, t: A_G(R, "fresh", k, p, t, th)
            q = qratio(Gs("pad", "seq"), Gs("pow2", "seq"), Gs("pad", "shuffle"), Gs("pow2", "shuffle"))
            rows.append([th, k, A.fmt(chk), A.fmt(gap(Gs("pad", "seq"), Gs("pow2", "seq"))),
                         A.fmt(gap(Gs("pad", "shuffle"), Gs("pow2", "shuffle"))), A.fmt(q)])
            if th == NT and k == 47:
                oks.append(L.mark(exp, "q < 0.8 (whole interval)", f"{th} threads, k=47, fresh", q,
                                  None if q is None else q["hi"] < 0.8))
    v = L.verdict(exp, oks)
    L.T.append(f"## Experiment 3: write order on {NT} A76 cores (fresh state)\n\nInstrument check: BW(k = 1, 37-line "
               "pad, address order) / the 16-byte read loop on the same cores (valid if 0.9–1.1). One-core rows for "
               "comparison.\n\n| threads | k | instrument check | gap addr | gap rand | q |\n|---|---|---|---|---|---|\n" +
               "\n".join("| " + " | ".join(str(c) for c in r) + " |" for r in rows) + f"\n\n**Verdict: {v}.**")
    return v


# ------------------------------------------------------------------ experiment 4
def exp4(R, L):
    exp = "4 which kernel buffer carries the gain"
    oks, rows, evaluated, trows = [], [], 0, []
    recs = sel(R, kind="bench", section="kstack", r_kernel="k2", r_variant="net_i16")
    for st in STATES:
        for core in ("a76", "a55", "x86"):
            for th in sorted({x["res"]["threads"] for x in recs if x["core"] == core and x["state"] == st}):
                Gl = {}
                for lay, tch in LAYOUTS4:
                    Gl[(lay, tch)] = G([x for x in recs if x["core"] == core and x["state"] == st and
                                        x["res"]["threads"] == th and x["res"]["layout"] == lay and
                                        x["res"].get("touch") == tch and not x["cpass"]], times)
                g = [Gl[k] for k in LAYOUTS4]
                if not all(g[:4]):
                    continue
                t = [A.point(x) if x else None for x in g]
                d = [A.dist(x) if x else None for x in g]
                trows.append([st, core, th, fx(1e3 * t[0], 1), fx(1e3 * t[4], 1) if t[4] else "–"] +
                             [fx(t[0] / x) if x else "–" for x in t[1:]])
                save2 = (t[0] - t[1]) / t[0]
                s3 = A.ci((d[0] - d[2]) / (d[0] - d[1]), (t[0] - t[2]) / (t[0] - t[1])) if t[0] != t[1] else None
                s4 = A.ci((d[0] - d[3]) / (d[0] - d[1]), (t[0] - t[3]) / (t[0] - t[1])) if t[0] != t[1] else None
                pad = t[5] / t[4] - 1 if t[4] and t[5] else None
                lay3 = [x for x in recs if x["core"] == core and x["state"] == st and x["res"]["threads"] == th and
                        x["res"]["layout"] == "pow2" and x["res"].get("touch") == "shuffle-stack"]
                cl3 = med(lay3, lambda r: ((r.get("frames") or {}).get("stack") or {}).get("color_load"))
                m2s = [med([x for x in recs if x["core"] == core and x["state"] == st and x["res"]["threads"] == th and
                            x["res"]["layout"] == lay and x["res"].get("touch") == tch],
                           lambda r: ((r.get("frames") or {}).get("stack") or {}).get("m2")) for lay, tch in LAYOUTS4]
                where = f"{st}, {core}, {th} thread(s)"
                if save2 < 0.10:
                    rows.append([st, core, th, f"{100 * save2:.0f}%", A.fmt(s3), A.fmt(s4), fx(cl3),
                                 fx(None if pad is None else 100 * pad, 1), " / ".join(fx(m) for m in m2s),
                                 "not evaluated (layout 2 saves < 10%)"])
                    continue
                evaluated += 1
                o = [L.mark(exp, "layout 3 saves ≥ 80% of layout 2's saving, interval above 50%", where, s3,
                            None if s3 is None else s3["ratio"] >= 0.8 and s3["lo"] > 0.5),
                     L.mark(exp, "layout 4 saves < 20% of it", where, s4, None if s4 is None else s4["ratio"] < 0.2),
                     L.mark(exp, "stack color load ≤ 0.25 in layout 3", where, cl3, None if cl3 is None else cl3 <= 0.25),
                     L.mark(exp, "layouts 5 and 6 within 6%", where, pad, None if pad is None else abs(pad) <= 0.06)]
                oks += o
                rows.append([st, core, th, f"{100 * save2:.0f}%", A.fmt(s3), A.fmt(s4), fx(cl3),
                             fx(None if pad is None else 100 * pad, 1), " / ".join(fx(m) for m in m2s),
                             {True: "pass", False: "fail", None: "not tested"}[allok(o)]])
    if not evaluated:
        oks.append(L.mark(exp, "at least one evaluated configuration", "", None, None))
    v = L.verdict(exp, oks)
    L.T.append("## Experiment 4: which buffer carries the kernel's gain (median kernel)\n\nLayouts: 1 power of two, "
               "address order; 2 random order for every large buffer; 3 random order for the input stack only; "
               "4 random order for every large buffer but the stack; 5 padded, address order; 6 padded, random order. "
               "Share = (t1 − tx) / (t1 − t2), with 95% intervals. Evaluated where layout 2 saves at least 10% of "
               "layout 1's time. Stack M2 in layouts 1–6.\n\n| state | core | threads | layout 2 saves | layout 3 share | "
               "layout 4 share | stack color load (3) | t6 / t5 − 1 (%) | stack M2 1–6 | verdict |\n"
               "|---|---|---|---|---|---|---|---|---|---|\n" +
               "\n".join("| " + " | ".join(str(c) for c in r) + " |" for r in rows) +
               "\n\nMedian times (reported): layouts 1 and 5 in ms, and the speedup t1 / tx of layouts 2 to 6.\n\n"
               "| state | core | threads | t1 (ms) | t5 (ms) | 2 | 3 | 4 | 5 | 6 |\n|---|---|---|---|---|---|---|---|---|---|\n" +
               "\n".join("| " + " | ".join(str(c) for c in r) + " |" for r in trows) + f"\n\n**Verdict: {v}.**")
    return v


# ------------------------------------------------------------------ experiment 5
def exp5(R, L):
    exp = "5 hand-placed frames"
    recs = sel(R, kind="fb", section="place")
    tim = [x for x in recs if not x["cpass"]]
    Gm = lambda m, k, pad: G([x for x in tim if x["res"]["mode"] == m and x["res"]["k"] == k and
                              x["res"]["pad_lines"] == pad], reps)
    oks, rows = [], []
    modes = ("ordered", "shuffled", "rand4k", "samel2", "samel3", "graded6", "graded8", "graded12", "graded24")
    for m in modes:
        for k in (16, 32, 47):
            g0, g37 = Gm(m, k, 0), Gm(m, k, 37)
            if not (g0 or g37):
                continue
            rr = [x for x in recs if x["res"]["mode"] == m and x["res"]["k"] == k and x["res"]["pad_lines"] == 0]
            l2 = med([x for x in rr if x["cnt"]], lambda r: per_line(r, "l2d_cache_refill"))
            rows.append([m, k, fx(A.point(g0)), fx(A.point(g37)), A.fmt(gap(g37, g0)),
                         fx(med(rr, lambda r: r.get("m2"))), fx(med(rr, lambda r: r.get("m3"))),
                         fx(med(rr, lambda r: r.get("phys_contig"))), fx(l2)])
    for k in (16, 32, 47):
        for pad in (0, 37):
            ga, gb = Gm("rand4k", k, pad), Gm("shuffled", k, pad)
            r = A.point(ga) / A.point(gb) - 1 if ga and gb else None
            oks.append(L.mark(exp, "random placement within 20% of the random-order anchor", f"k={k}, pad {pad}", r,
                              None if r is None else abs(r) <= 0.2))
        s = {}
        for m in ("samel2", "ordered"):
            g0, g37 = Gm(m, k, 0), Gm(m, k, 37)
            s[m] = A.point(g37) / A.point(g0) - 1 if g0 and g37 else None
        ok = None if None in s.values() else s["samel2"] >= 0.8 * s["ordered"]
        oks.append(L.mark(exp, "same-L2-color slowdown ≥ 0.8 × the address-order anchor's", f"k={k}",
                          None if ok is None else {"samel2": s["samel2"], "ordered": s["ordered"]}, ok))
    g8 = (Gm("graded8", 47, 37), Gm("graded8", 47, 0))
    g12 = (Gm("graded12", 47, 37), Gm("graded12", 47, 0))
    step = None
    if all(g8) and all(g12):
        d12 = A.dist(g12[0]) / A.dist(g12[1])
        d8 = A.dist(g8[0]) / A.dist(g8[1])
        step = A.ci(d12 / d8, (A.point(g12[0]) / A.point(g12[1])) / (A.point(g8[0]) / A.point(g8[1])))
    oks.append(L.mark(exp, "gap rises from m = 8 to m = 12 (gap12 / gap8, interval above 1)", "k=47", step,
                      None if step is None else step["lo"] > 1))
    cells = [(med([x for x in recs if x["res"]["mode"] == m and x["res"]["k"] == k and x["res"]["pad_lines"] == 0],
                  lambda r: r.get("m2")),
              med([x for x in recs if x["cnt"] and x["res"]["mode"] == m and x["res"]["k"] == k and
                   x["res"]["pad_lines"] == 0], lambda r: per_line(r, "l2d_cache_refill"))) for m in modes for k in (16, 32, 47)]
    cells = [c for c in cells if None not in c]
    rho, n = spearman([c[0] for c in cells], [c[1] for c in cells])
    v = L.verdict(exp, oks)
    L.T.append("## Experiment 5: hand-placed frames (A76, one core, one stripe per k)\n\nGB/s at the power-of-two "
               "pitch and with the 37-line pad (medians), gap = BW(pad) / BW(power of two) with its 95% interval, "
               "and the built layout's M2, M3 and contiguity; L2 refills per line from the counter processes.\n\n"
               "| placement | k | GB/s pow2 | GB/s pad | gap | M2 | M3 | contig | L2 refills/line |\n"
               "|---|---|---|---|---|---|---|---|---|\n" +
               "\n".join("| " + " | ".join(str(c) for c in r) + " |" for r in rows) +
               f"\n\nM2 against L2 refills per line over the placement cells (reported): Spearman {fx(rho)} "
               f"({n} cells).\n\n**Verdict: {v}.**")
    return v


# ------------------------------------------------------------------ experiment 6
def exp6(R, L):
    exp = "6 counter calibration"
    oks, rows = [], []
    recs = sel(R, kind="calib", section="calib")
    for core in sorted({x["core"] for x in recs}):
        for mode, match, lines in (("randline", None, None), ("l1set", "both", 12), ("l1set", "both", 5),
                                   ("l1set", "va", None), ("l1set", "pa", None)):
            xs = [x for x in recs if x["core"] == core and x["res"]["mode"] == mode and
                  (match is None or x["res"].get("match", "both") == match) and
                  (lines is None or x["res"].get("nlines", len(x["res"].get("lines") or [])) == lines)]
            if not xs:
                continue
            vals = {ev: med(xs, lambda r, ev=ev: (r.get("pmu") or {}).get(ev, float("nan")) / r["reads"])
                    for ev in ("l1d_cache_refill", "l2d_cache_refill", "l3d_cache_refill", "dtlb_walk", "l1d_cache")}
            label = mode if match is None else f"{mode} ({match}, {lines or 'default'} lines)"
            rows.append([core, label, len(xs)] + [fx(vals[e], 3) for e in ("l1d_cache", "l1d_cache_refill",
                                                                                "l2d_cache_refill", "l3d_cache_refill",
                                                                                "dtlb_walk")])
            if (mode, match, lines) in (("randline", None, None), ("l1set", "both", 12)):
                for ev, (lo, hi) in CAL_RANGE[mode].items():
                    v = vals[ev]
                    oks.append(L.mark(exp, f"{ev} per read within [{lo}, {hi}]", f"{core}, {label}", v,
                                      None if v is None or not math.isfinite(v) else lo <= v <= hi))
    if not recs:
        oks.append(L.mark(exp, "calibration runs present", "", None, None))
    seq = sel(R, kind="ks", section="calib", r_k=1, r_g=64)
    seqrows = []
    for c in sorted({x["core"] for x in seq}):
        xs = [x for x in seq if x["core"] == c and x["cnt"]]
        seqrows.append([c] + [fx(med(xs, lambda r, e=e: per_line(r, e)), 3)
                              for e in ("l1d_cache_refill", "l2d_cache_refill", "l3d_cache_refill")])
    v = L.verdict(exp, oks)
    L.T.append("## Experiment 6: counter calibration (one core)\n\nEvents per read, medians over processes. randline "
               "expects 1 to 1.125 refills per read at each level (the 1/8 is one page-table line per eight pages, "
               "if the counters count walks); pass within 10% of that range. l1set with 12 lines expects about 1 L1 "
               "refill per read and about 0 at the L2 and L3; pass within 0.1 of those. The va and pa rows say which "
               "address indexes the L1 above the page offset: the matched address crowds one set (about 1 refill per "
               "read) if the L1 uses it.\n\n| core | test | processes | L1 accesses | L1 refills | L2 refills | "
               "L3 refills | walks |\n|---|---|---|---|---|---|---|---|\n" +
               "\n".join("| " + " | ".join(str(c) for c in r) + " |" for r in rows) +
               ("\n\nOne-plane sequential read (k = 1, 64-byte groups), refills per line, L1 / L2 / L3: " +
                "; ".join(f"{r[0]}: {r[1]} / {r[2]} / {r[3]}" for r in seqrows) if seqrows else "") +
               f"\n\n**Verdict: {v}.**")
    return v


# ------------------------------------------------------------------ figure
def fig_states(R, out, core="a76"):
    """47-plane slowdown on one core by state and write order, and L2 refills per line against M2"""
    Rc = [x for x in R if x["core"] == core]
    if not sel(Rc, kind="ks", section="fmap", r_k=47, r_threads=1):
        return None
    plt = A._plt()
    from matplotlib.ticker import FixedLocator, FixedFormatter, NullLocator
    names = {"fresh": "fresh", "late": "late", "frag": "fragmented", "compact": "released"}
    states = [s for s in STATES if sel(Rc, kind="ks", section="fmap", state=s, r_k=47)]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.6, 3.8))
    x = np.arange(len(states))
    for touch, col, dx, lab in (("seq", A.C2, -0.08, "address order (default)"),
                                ("shuffle", A.C1, 0.08, "random order")):
        y, lo, hi = [], [], []
        for st in states:
            gp, g2 = A_G(Rc, st, 47, "pad", touch, 1), A_G(Rc, st, 47, "pow2", touch, 1)
            r = A.ratio(gp, g2)["ratio"]
            pb = [np.median([np.median(a) for a in gp[b]]) / np.median([np.median(a) for a in g2[b]]) for b in gp]
            y.append(r)
            lo.append(max(r - min(pb), 0))
            hi.append(max(max(pb) - r, 0))
        ax1.errorbar(x + dx, y, yerr=[lo, hi], fmt="o", ms=5, color=col, ecolor=col, capsize=2, lw=1.4, label=lab)
    ax1.set_yscale("log")
    ax1.yaxis.set_major_locator(FixedLocator([1, 2, 5, 10, 20]))
    ax1.yaxis.set_major_formatter(FixedFormatter(["1", "2", "5", "10", "20"]))
    ax1.yaxis.set_minor_locator(NullLocator())
    ax1.set_ylim(1, 25)
    ax1.set_xticks(x)
    ax1.set_xticklabels([names[s] for s in states])
    A._style(ax1, f"{A.pretty('rk-' + core)}: 47 planes, 1 thread, by allocator state", "state",
             "BW(pad 37) / BW(pow2)")
    ax1.legend(frameon=False, fontsize=8, labelcolor=A.INK)
    cells = m2_l2_cells(Rc, states=states, ks=(16, 24, 32, 47, 64, 141), touches=("seq", "shuffle"), th=1)
    for touch, col in (("seq", A.C2), ("shuffle", A.C1)):
        ax2.scatter([c[0] for c in cells if c[2][3] == touch], [c[1] for c in cells if c[2][3] == touch], s=16,
                    color=col, alpha=0.8, linewidths=0)
    ax2.set_xlim(-0.05, 1.05)
    ax2.set_ylim(bottom=0)
    A._style(ax2, "power-of-two pitch, 16 to 141 planes, all states", "over-full share M2",
             "L2D_CACHE_REFILL per line read")
    fig.tight_layout()
    path = os.path.join(out, f"fig_states_rk-{core}.png")
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


# ------------------------------------------------------------------ main
def run(paths, out):
    R, info = load(paths)
    L = Log()
    NT = nthreads(R)
    res = {"1": exp1(R, L), "2": exp2(R, L, NT), "3": exp3(R, L, NT), "4": exp4(R, L), "5": exp5(R, L),
           "6": exp6(R, L)}
    boots = sorted({x["boot"] for x in R})
    states = collections.Counter(x["state"] for x in R)
    by_state = ", ".join("%s %d" % (k or "none", v) for k, v in sorted(states.items()))
    head = ("# DESIGN §2f (v6.4) results\n\n"
            f"Data: {', '.join(paths)}. Boots: {', '.join(boots) or 'none'}. Records by state: "
            f"{by_state}. Processes: {len(info['procs'])}; "
            f"dropped as throttled: {len(info['throttled'])}; dropped because a frame moved: {len(info['moved'])}.\n\n"
            "| experiment | verdict |\n|---|---|\n" +
            "\n".join(f"| {k} | {v} |" for k, v in res.items()) + "\n")
    os.makedirs(out, exist_ok=True)
    with open(os.path.join(out, "summary.md"), "w") as f:
        f.write(head + "\n" + "\n\n".join(L.T) + "\n")
    fig_states(R, out)
    with open(os.path.join(out, "verdicts.json"), "w") as f:
        json.dump({"experiments": res, "marks": L.V, "dropped": {"throttled": len(info["throttled"]),
                                                                  "moved": len(info["moved"])}}, f, indent=1,
                  default=float)
    return res, L


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("paths", nargs="*", default=["results/v64"])
    ap.add_argument("--out", default="results/analysis-v64")
    a = ap.parse_args()
    res, _ = run(a.paths, a.out)
    for k, v in res.items():
        print(f"experiment {k}: {v}")
    print(f"wrote {a.out}/summary.md and verdicts.json")


if __name__ == "__main__":
    main()
