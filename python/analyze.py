#!/usr/bin/env python3
"""Turn results/*/runs.jsonl into the study's tables, figures and verdicts.

    python python/analyze.py results/            all clusters found
    python python/analyze.py results/ --out results/analysis

Writes <out>/summary.md, <out>/verdicts.json and <out>/fig_*.png.

Decision rules are DESIGN.md §2 and §2b. A cutoff is met when the whole
bootstrap 95% CI lies beyond it. The bootstrap is hierarchical: it resamples
boots, then processes within each boot; each process contributes the median of
its repetitions (repetitions inside one process share its page allocation, so
they are not independent). Per-boot ratios are printed next to every CI.

A clause whose data a run did not produce (counters, DVFS, a second page size)
is "not tested"; a verdict whose RQ5 precondition fails is "not applicable".
Neither is guessed. tests/test_analyze.py checks the rules on synthetic runs
with known answers.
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
VEC_BYTES = {"neon": 16, "avx512": 64, "avx2": 32}
LAYOUTS = ("pow2", "pow2pf", "pad", "pf", "blk", "blkpf")
PF_LAYOUTS = ("pow2pf", "pf", "blkpf")
ORDERS = ("real", "shuf25", "shuf50", "shuf75", "shuffled", "sorted")
LADDER = ("qs_wirth", "qs_branchy", "qs_branchless", "net_scalar", "net_f32")
PADS = (1, 8, 32, 37, 64, 65)


def pitch_name(n):
    return "pow2" if n == 0 else "pad" if n == 37 else f"pad{n}"


def core_of(name):
    for c in ("a76", "a55", "a57", "x86"):
        if f"-{c}" in name:
            return c
    return "?"


# ------------------------------------------------------------------ loading
def load(paths):
    recs = []
    for p in paths:
        files = [p] if os.path.isfile(p) else sorted(glob.glob(os.path.join(p, "**", "runs.jsonl"), recursive=True))
        for f in files:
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


def counted(res):
    """counters were actually read (not only reported unavailable)"""
    return any(k != "_unavailable" for k in (res.get("pmu") or {}))


def counter_pass(res):
    """a run made with --events: its timing is never used"""
    return bool(res.get("pmu"))


def throttled(res, fkhz):
    """DESIGN §5: < 99% of the time at the target frequency. The share alone
    would pass a run throttled the whole time, so the most common frequency
    must also be the pinned one."""
    for f in (res.get("sys") or {}).get("freq", []):
        if f.get("seconds", 0) < 0.5:
            continue
        if f.get("top_share", 1) < 0.99:
            return True
        if fkhz and abs(f.get("top_mhz", 0) * 1000 - fkhz) > 0.01 * fkhz:
            return True
    return False


class Cluster:
    def __init__(self, name):
        self.name = name
        self.core = core_of(name)
        dd = lambda: collections.defaultdict(list)
        self.kern = collections.defaultdict(dd)     # kernel key -> boot -> [run times of one process]
        self.kmeta = {}
        self.kcnt = collections.defaultdict(list)   # kernel key -> [(boot, counted result)]
        self.ks = collections.defaultdict(dd)       # k-stream key -> boot -> [GB/s reps of one process]
        self.kscnt = collections.defaultdict(list)  # k-stream key -> [(boot, counted result)]
        self.ceil = collections.defaultdict(dd)     # (test, threads, freq) -> boot -> [reps]
        self.branch = []
        self.e2e = collections.defaultdict(dd)      # (decoder, mode, threads) -> boot -> [result]
        self.e2e_win = []                           # e2e wrapper records (times, for energy)
        self.e2e_cold = []
        self.idle = []                              # idle-window wrapper records
        self.check = []
        self.fkhz = collections.defaultdict(list)   # "hi"/"lo" -> freq_khz values
        self.discarded = 0
        self.threads = set()
        self.isa = None
        self.pages = set()
        self.dirs = set()
        self.boots = set()
        self.fp = []                                # (k-stream footprint MiB, LLC KiB)
        self.layout = collections.defaultdict(list) # (group, pitch, k) -> [(phys_contig, color_load)]
        self.foot = ""


def kkey(res, freq):
    layout = res["layout"]
    pf = res.get("pf", 0) if layout in PF_LAYOUTS else 0
    return (res["kernel"], res["variant"], layout, res.get("order", "real"), res.get("mask", "real"),
            res["threads"], pf, freq)


def kskey(res, freq, section):
    return (res["k"], res["g"], res["pitch"], res.get("pf_bytes", 0), res["threads"], freq,
            section if section in ("pads", "phys") else "main")


def index(recs):
    cl = {}
    for r in recs:
        sec = r.get("section", "")
        if sec == "tune":                         # tuning runs never pool with measurements
            continue
        name = r["cluster"]
        c = cl.setdefault(name, Cluster(name))
        c.dirs.add(r.get("_dir"))
        boot = r.get("boot", "?")
        freq = "lo" if sec == "dvfs" else "hi"
        fk = r.get("freq_khz", 0) or 0
        res = r.get("result")
        if sec == "check":
            c.check.append(res)
            continue
        if sec == "idle":
            c.idle.append(r)
            continue
        if not isinstance(res, dict):
            continue
        if throttled(res, fk):
            c.discarded += 1
            continue
        if res.get("page"):
            c.pages.add(res["page"])
        if "kernel" in res and res["kernel"] not in ("e2e", "sysinfo"):
            c.isa = res.get("isa", c.isa)
            c.threads.add(res["threads"])
            key = kkey(res, freq)
            if counted(res):
                c.kcnt[key].append((boot, res))
            elif not counter_pass(res):
                c.kern[key][boot].append(np.asarray(res["runs"], float))
                c.kmeta[key] = res
                c.fkhz[freq].append(fk)
                c.boots.add(boot)
        elif res.get("kernel") == "e2e":
            if sec == "e2e_cold":
                c.e2e_cold.append(res)
            else:
                c.e2e[(res["decoder"], res["mode"], res["threads"])][boot].append(res)
                c.e2e_win.append(r)
        elif res.get("test") == "kstream":
            key = kskey(res, freq, sec)
            pitch_b = res["plane_bytes"] + res.get("pad_lines", 37 if res["pitch"] == "pad" else 0) * 64
            c.fp.append((res.get("footprint_mb") or res["stripes"] * res["k"] * pitch_b / 2 ** 20, res.get("llc_kb")))
            if res.get("phys_contig", -1) >= 0:
                c.layout[(key[6], res["pitch"], res["k"])].append((res["phys_contig"], res.get("color_load", -1)))
            if counted(res):
                c.kscnt[key].append((boot, res))
            elif not counter_pass(res):
                c.ks[key][boot].append(np.asarray(res.get("reps") or [res["median"]], float))
                c.fkhz[freq].append(fk)
                c.boots.add(boot)
        elif res.get("test") == "branch":
            c.branch.append(res)
        elif res.get("test") == "idle":
            c.idle.append(r)
        elif "test" in res:
            c.ceil[(res["test"], res["threads"], freq)][boot].append(np.asarray(res.get("reps") or [res["median"]], float))
    return cl


# ------------------------------------------------------------- statistics
def procs(G):
    """{boot: [reps per process]} -> {boot: [process medians]}"""
    if not G:
        return {}
    return {b: [float(np.median(p)) for p in ps if len(p)] for b, ps in G.items() if any(len(p) for p in ps)}


def dist(G, fn=np.median):
    """bootstrap distribution of fn(process medians): resample boots, then
    processes within each resampled boot"""
    P = procs(G)
    if not P:
        return None
    B = [np.asarray(v) for v in P.values()]
    S = [b[RNG.integers(0, len(b), (NBOOT, len(b)))] for b in B]
    if len(B) == 1:
        return fn(S[0], axis=1)
    sel = RNG.integers(0, len(B), (NBOOT, len(B)))
    return np.array([fn(np.concatenate([S[j][i] for j in sel[i]])) for i in range(NBOOT)])


def point(G):
    P = procs(G)
    return float(np.median(np.concatenate([np.asarray(v) for v in P.values()]))) if P else None


def nproc(G):
    return sum(len(v) for v in procs(G).values())


def ci(d, pt):
    if d is None or pt is None or not math.isfinite(pt):
        return None
    d = d[np.isfinite(d)]
    if len(d) < NBOOT // 2:
        return None
    return {"ratio": float(pt), "lo": float(np.percentile(d, 2.5)), "hi": float(np.percentile(d, 97.5)), "per_boot": []}


def ratio(Ga, Gb):
    """CI of stat(a) / stat(b), with per-boot ratios"""
    if not Ga or not Gb:
        return None
    da, db = dist(Ga), dist(Gb)
    if da is None or db is None:
        return None
    r = ci(da / db, point(Ga) / point(Gb))
    if r is None:
        return None
    Pa, Pb = procs(Ga), procs(Gb)
    r["per_boot"] = [float(np.median(Pa[b]) / np.median(Pb[b])) for b in sorted(set(Pa) & set(Pb))]
    r["procs"] = (nproc(Ga), nproc(Gb))
    return r


def ge(c, sup, ref):
    """larger supports: supported if CI >= sup, refuted if CI < ref"""
    if c is None:
        return "not tested"
    if c["lo"] >= sup:
        return "supported"
    if c["hi"] < ref:
        return "refuted"
    return "inconclusive"


def le(c, sup, ref):
    """smaller supports: supported if CI <= sup, refuted if CI >= ref"""
    if c is None:
        return "not tested"
    if c["hi"] <= sup:
        return "supported"
    if c["lo"] >= ref:
        return "refuted"
    return "inconclusive"


def unchanged(c):
    return c is not None and c["lo"] >= 0.8 and c["hi"] <= 1.25


def exceeds(a, b):
    return a is not None and b is not None and a["lo"] > b["hi"]


def fmt(c, digits=2):
    if c is None:
        return "–"
    return f"{c['ratio']:.{digits}f} [{c['lo']:.{digits}f}, {c['hi']:.{digits}f}]"


def fmt_boots(c):
    if c is None or len(c.get("per_boot") or []) < 2:
        return ""
    return ", ".join(f"{x:.2f}" for x in c["per_boot"])


def desc(c):
    """descriptive label for a speedup (no cutoff): CI vs 1"""
    if c is None:
        return "not tested"
    if c["lo"] > 1:
        return "faster"
    if c["hi"] < 1:
        return "slower"
    return "no clear difference"


# -------------------------------------------------------------- accessors
def ks(c, k, g, pitch, pf, th, freq="hi", grp="main"):
    return c.ks.get((k, g, pitch, pf, th, freq, grp)) if c else None


def kt(c, kernel, variant, layout, th, order="real", mask="real", freq="hi"):
    """process groups of kernel times; pf layouts use the cluster's tuned distance
    (the one with the most processes)"""
    if layout in PF_LAYOUTS:
        cands = [k for k in c.kern if k[:6] == (kernel, variant, layout, order, mask, th) and k[7] == freq]
        if not cands:
            return None
        return c.kern[max(cands, key=lambda k: nproc(c.kern[k]))]
    return c.kern.get((kernel, variant, layout, order, mask, th, 0, freq))


def meta(c, kernel, variant, layout, th):
    for k, m in c.kmeta.items():
        if k[:3] == (kernel, variant, layout) and k[5] == th:
            return m
    return None


def rate(c, G, kernel, variant, layout, th):
    m = meta(c, kernel, variant, layout, th)
    p = point(G)
    return (m["pixels"] / p / 1e6) if (m and p) else None


def pf_bytes(c, th, freq="hi"):
    vals = [k[3] for k in c.ks if k[3] > 0 and k[4] == th and k[5] == freq]
    return collections.Counter(vals).most_common(1)[0][0] if vals else None


def cnt_group(c, key, events, unit):
    """{boot: [[value per process]]} of summed counter events, per data line
    ("line") or per KB ("kb") for k-stream keys; per pixel-date ("pxd") for
    kernel keys"""
    store = c.kscnt if unit in ("line", "kb") else c.kcnt
    G = collections.defaultdict(list)
    idle = idle_ddr_rate(c) if any(e.startswith("rockchip_ddr/") for e in events) else 0.0
    for boot, res in store.get(key, []):
        pmu = res.get("pmu") or {}
        if not all(e in pmu for e in events):
            continue
        v = sum(pmu[e] for e in events)
        if idle:                                  # DRAM counters count every bus master: subtract idle traffic
            dur = res["t_med"] * res["pmu_calls"] if "t_med" in res else (res["bytes_per_rep"] * res.get("pmu_reps", 1) / (res["median"] * 1e9))
            v = max(v - idle * dur, 0.0)
        if unit == "line":
            v /= res["bytes_per_rep"] * res.get("pmu_reps", 1) / 64
        elif unit == "kb":
            v /= res["bytes_per_rep"] * res.get("pmu_reps", 1) / 1024
        else:
            v /= res["pmu_calls"] * res["pixels"] * res["T"]
        G[boot].append(np.array([v]))
    return dict(G) or None


def idle_ddr_rate(c):
    """DRAM bytes per second with the board idle (DESIGN §5), from the idle windows"""
    rates = []
    for r in c.idle:
        res = r.get("result") if isinstance(r.get("result"), dict) else None
        pmu = (res or {}).get("pmu") or {}
        rb, wb = pmu.get("rockchip_ddr/read-bytes"), pmu.get("rockchip_ddr/write-bytes")
        if rb is not None and wb is not None and res.get("seconds"):
            rates.append((rb + wb) / res["seconds"])
    return float(np.median(rates)) if rates else 0.0


def llc_events(c):
    return ["l2d_cache_refill", "l2d_cache_wb"] if c.core == "a57" else ["l3d_cache_refill", "l3d_cache_wb"]


def s_dist(G_hi, G_lo, f_hi, f_lo, bw=False):
    """frequency sensitivity s = ln(t_lo / t_hi) / ln(f_hi / f_lo); for
    bandwidths t is 1/BW"""
    a, b = dist(G_hi), dist(G_lo)
    if a is None or b is None:
        return None, None
    L = math.log(f_hi / f_lo)
    if bw:
        return np.log(a / b) / L, math.log(point(G_hi) / point(G_lo)) / L
    return np.log(b / a) / L, math.log(point(G_lo) / point(G_hi)) / L


# ------------------------------------------------------------------ RQ5
def rq5(c):
    """class per kernel configuration (DESIGN §2 RQ5): memory / cache /
    in-core / mixed / uninformative; empty without DVFS data"""
    out = {}
    if not c.fkhz.get("lo") or not c.fkhz.get("hi"):
        return out
    f_hi, f_lo = float(np.median(c.fkhz["hi"])), float(np.median(c.fkhz["lo"]))
    if not f_hi or not f_lo or f_hi <= f_lo:
        return out
    weak = f_hi / f_lo < 1.4
    g_vec = VEC_BYTES.get(c.isa, 16)
    for key in list(c.kern):
        kernel, variant, layout, order, mask, th, pf, freq = key
        if freq != "hi" or layout == "incore" or order != "real" or mask != "real":
            continue
        lo_key = key[:7] + ("lo",)
        if lo_key not in c.kern:
            continue
        pfb = pf_bytes(c, th) or 0                   # the matching memory point (DESIGN §5)
        if kernel == "k2" and layout in ("pow2", "pow2pf", "pad", "pf"):
            mk = (47, g_vec, "pow2" if layout.startswith("pow2") else "pad", pfb if layout in PF_LAYOUTS else 0)
        elif kernel == "fused" and layout in ("pow2", "pow2pf", "pad", "pf"):
            mk = (141, 128, "pow2" if layout.startswith("pow2") else "pad", pfb if layout in PF_LAYOUTS else 0)
        else:                                         # blocked layouts read one stream
            mk = (1, 16, "pad", 0)
        Gc_hi = c.kern.get((kernel, variant, "incore", "real", "real", th, 0, "hi"))
        Gc_lo = c.kern.get((kernel, variant, "incore", "real", "real", th, 0, "lo"))
        borrowed = ""
        if not (Gc_hi and Gc_lo):                     # no in-core ceiling of its own (unfused):
            Gc_hi = c.kern.get(("k2", "net_i16", "incore", "real", "real", th, 0, "hi"))   # s_c of the int16
            Gc_lo = c.kern.get(("k2", "net_i16", "incore", "real", "real", th, 0, "lo"))   # network on this core
            borrowed = " (s_c from the int16 network)"
        s, s_pt = s_dist(c.kern[key], c.kern[lo_key], f_hi, f_lo)
        sm, sm_pt = s_dist(ks(c, *mk, th), ks(c, *mk, th, freq="lo"), f_hi, f_lo, bw=True)
        sc, sc_pt = s_dist(Gc_hi, Gc_lo, f_hi, f_lo)
        if s is None or sm is None or sc is None:
            out[key] = {"class": "not tested (missing a matching ceiling at f_lo)", "weak": weak}
            continue
        spread = ci(sc - sm, sc_pt - sm_pt)
        sigma = ci((s - sm) / (sc - sm), (s_pt - sm_pt) / (sc_pt - sm_pt) if sc_pt != sm_pt else float("nan"))
        if spread is None or spread["lo"] < 0.4 or sigma is None:
            cls = "uninformative"
        elif sigma["hi"] <= 0.25:
            cls = "memory"
        elif sigma["lo"] >= 0.75:
            # cache-bound if L1D refills per pixel-date >= 1.5x compulsory lines, scaled by the STREAM calibration
            m = c.kmeta.get(key)
            r = cnt_group(c, key, ["l1d_cache_refill"], "pxd")
            cal = cnt_group(c, (1, 64, "pad", 0, th, "hi", "main"), ["l1d_cache_refill"], "line")
            if r and cal and m:
                cls = "cache" if point(r) >= 1.5 * (m["bytes_per_px"] / m["T"] / 64) * point(cal) else "in-core"
            else:
                cls = "in-core (cache clause not tested)"
        else:
            cls = "mixed"
        out[key] = {"class": cls, "sigma": sigma, "spread": spread, "weak": weak, "note": borrowed}
    return out


def cls_of(R, kernel, variant, layout, th):
    for key, v in R.items():
        if key[:3] == (kernel, variant, layout) and key[5] == th:
            return v["class"]
    return None


# ------------------------------------------------------------------ RQ1
def rq1(c, V, T, nts, thr):
    pfb = {th: pf_bytes(c, th) for th in nts}
    gate = {}
    for th in nts:
        b1 = ks(c, 1, 16, "pad", 0, th)
        rd = c.ceil.get(("read16", th, "hi")) or c.ceil.get(("read", th, "hi"))
        gate[th] = ratio(b1, rd) if b1 and rd else None
    rows, sweep = [], {}
    for th in nts:
        g = gate[th]
        bad = (f"invalid: BW(k=1) is {g['ratio']:.2f} × the 16-byte read (needs 0.9–1.1)"
               if g is not None and not 0.9 <= g["ratio"] <= 1.1 else None)
        for k in (47, 141):
            if not ks(c, k, 16, "pad", 0, th):
                continue
            al = ratio(ks(c, k, 16, "pad", 0, th), ks(c, k, 16, "pow2", 0, th))
            pf = ratio(ks(c, k, 16, "pad", pfb[th], th), ks(c, k, 16, "pad", 0, th)) if pfb[th] else None
            rs = ratio(ks(c, k, 16, "pad", pfb[th], th), ks(c, 1, 16, "pad", 0, th)) if pfb[th] else None
            # aliasing: bandwidth clause and refill clause (L1D or L2D refills per line >= 1.5x padded)
            rl = [ratio(cnt_group(c, (k, 16, "pow2", 0, th, "hi", "main"), [e], "line"),
                        cnt_group(c, (k, 16, "pad", 0, th, "hi", "main"), [e], "line"))
                  for e in ("l1d_cache_refill", "l2d_cache_refill")]
            rl = [x for x in rl if x]
            if bad:
                va = bad
            elif al is None:
                va = "not tested"
            elif al["hi"] < 1.1:
                va = "refuted"
            elif al["lo"] >= 1.25:
                va = ("supported" if any(x["lo"] >= 1.5 for x in rl) else "inconclusive (refill clause not met)") if rl \
                    else "bandwidth clause met; refill clause not tested (no counters)"
            else:
                va = "inconclusive"
            vp = bad or ge(pf, 1.15, 1.05)
            # residual, with the LLC-traffic clause against the STREAM calibration
            llc = ratio(cnt_group(c, (k, 16, "pad", pfb[th] or 0, th, "hi", "main"), llc_events(c), "line"),
                        cnt_group(c, (1, 64, "pad", 0, th, "hi", "main"), llc_events(c), "line"))
            if bad:
                vr = bad
            elif rs is None:
                vr = "not tested"
            elif rs["hi"] <= 0.85:
                vr = ("supported" if llc["hi"] <= 1.15 else "inconclusive (traffic clause not met)") if llc \
                    else "bandwidth clause met; traffic clause not tested (no counters)"
            elif rs["lo"] >= 0.95:
                vr = "refuted"
            else:
                vr = "inconclusive"
            # TLB pressure: DTLB refills per KB at k vs k = 1, unchanged by padding and by prefetch
            tk = cnt_group(c, (k, 16, "pad", 0, th, "hi", "main"), ["l1d_tlb_refill"], "kb")
            t1 = cnt_group(c, (1, 16, "pad", 0, th, "hi", "main"), ["l1d_tlb_refill"], "kb")
            tr = ratio(tk, t1) if tk and t1 else None
            tpad = ratio(cnt_group(c, (k, 16, "pow2", 0, th, "hi", "main"), ["l1d_tlb_refill"], "kb"), tk) if tk else None
            tpf = ratio(cnt_group(c, (k, 16, "pad", pfb[th] or 0, th, "hi", "main"), ["l1d_tlb_refill"], "kb"), tk) if tk else None
            if tr is None:
                vt = "not tested (no counters)"
            elif tr["lo"] >= 4 and unchanged(tpad) and unchanged(tpf):
                vt = "present"
            elif tr["hi"] < 2:
                vt = "absent"
            else:
                vt = "inconclusive" + ("" if unchanged(tpad) else " (DTLB refills change with padding: TLB-set effect, see §2b)")
            # ranking: the largest mechanism's CI lies above the other two
            inv = {"ratio": 1 / rs["ratio"], "lo": 1 / rs["hi"], "hi": 1 / rs["lo"]} if rs else None
            if bad or al is None:
                rank = "–"
            elif exceeds(al, pf) and exceeds(al, inv):
                rank = "aliasing"
            elif exceeds(pf, al) and exceeds(pf, inv):
                rank = "prefetch coverage"
            elif exceeds(inv, al) and exceeds(inv, pf):
                rank = "residual"
            else:
                rank = "no single largest"
            w = f"k={k}, {thr(th)}"
            V.append(("RQ1 aliasing (pad / pow2)", w, al, va))
            V.append(("RQ1 prefetch coverage/MLP (pad+pf / pad)", w, pf, vp))
            V.append(("RQ1 residual (pad+pf / BW(1))", w, rs, vr))
            V.append(("RQ1 TLB pressure (DTLB refills per KB, k vs 1)", w, tr, vt))
            V.append(("RQ1 largest mechanism", w, None, rank))
            rows.append([thr(th), k, fmt(al), va, fmt(pf), vp, fmt(rs), vr])
        # knee: smallest k from which padded BW stays <= 0.9 BW(1)
        b1 = point(ks(c, 1, 16, "pad", 0, th))
        kl = lambda p: sorted({x[0] for x in c.ks if x[1:6] == (16, p, 0, th, "hi") and x[6] == "main"})
        pts = [(k, point(ks(c, k, 16, "pad", 0, th))) for k in kl("pad")]
        pw = [(k, point(ks(c, k, 16, "pow2", 0, th))) for k in kl("pow2")]
        knee = next((k for i, (k, m) in enumerate(pts) if b1 and all(m2 <= 0.9 * b1 for _, m2 in pts[i:])), None)
        if pts:
            sweep[th] = (pts, b1, knee, pw, g)
            V.append(("RQ1 knee (smallest k with padded BW ≤ 0.9 × BW(1) from there on)", thr(th), None,
                      f"k = {knee}" if knee else "none"))
        if g is not None:
            V.append(("Harness check: BW(k=1, g=16) / 16-byte STREAM read (valid if 0.9–1.1)", thr(th), g,
                      "valid" if 0.9 <= g["ratio"] <= 1.1 else "INVALID"))
    if len(nts) > 1:                               # the residual must grow from 1 to all threads
        for k in (47, 141):
            r1 = ratio(ks(c, k, 16, "pad", pfb[nts[0]], nts[0]), ks(c, 1, 16, "pad", 0, nts[0])) if pfb[nts[0]] else None
            ra = ratio(ks(c, k, 16, "pad", pfb[nts[-1]], nts[-1]), ks(c, 1, 16, "pad", 0, nts[-1])) if pfb[nts[-1]] else None
            v = "not tested" if not (r1 and ra) else "yes" if exceeds(r1, ra) else "no" if exceeds(ra, r1) else "inconclusive"
            V.append(("RQ1 residual grows from 1 to all threads", f"k={k}", None,
                      v + (f" (1 thread {fmt(r1)}, all {fmt(ra)})" if r1 and ra else "")))
    if rows:
        pfs = sorted({x for x in pfb.values() if x})
        T.append("### RQ1: k-stream mechanisms (g = 16 B)\n\nRatios of median bandwidth with bootstrap 95% CIs over boots and "
                 "processes. Aliasing = pad / pow2; prefetch = pad+pf / pad; residual = pad+pf / BW(k = 1). Software prefetch "
                 f"distance: {', '.join(f'{v} B' for v in pfs) or '–'}. {c.foot}\n\n"
                 "| threads | k | aliasing | verdict | prefetch | verdict | residual | verdict |\n|---|---|---|---|---|---|---|---|\n" +
                 "\n".join("| " + " | ".join(str(x) for x in r) + " |" for r in rows))
        lines = [f"- {thr(th)}: BW(k=1) = {b1:.1f} GB/s" + (f", {fmt(g)} × the 16-byte read (valid if 0.9–1.1)" if g else "")
                 + f"; knee: {knee}." for th, (pts, b1, knee, pw, g) in sweep.items()]
        T.append("**Padded sweep.**\n\n" + "\n".join(lines))
    return sweep


# ------------------------------------------------------------- pad factorial
def recovery(c, k, n, freq="hi"):
    """f_n = (BW(n) - BW(0)) / (BW(37) - BW(0)) at 1 thread, g = 16 B (DESIGN §2b)"""
    G0, G37, Gn = (ks(c, k, 16, pitch_name(m), 0, 1, freq, "pads") for m in (0, 37, n))
    if not (G0 and G37 and Gn):
        return None
    d0, d37, dn = dist(G0), dist(G37), dist(Gn)
    p0, p37, pn = point(G0), point(G37), point(Gn)
    if p37 == p0:
        return None
    return ci((dn - d0) / (d37 - d0), (pn - p0) / (p37 - p0))


def pads(c, V, T):
    keys = [x for x in c.ks if x[6] == "pads" and x[4] == 1 and x[5] == "hi"]
    if not keys:
        return None
    rows, rec = [], {}
    for k in sorted({x[0] for x in keys}):
        base = ks(c, k, 16, "pow2", 0, 1, grp="pads")
        r = {n: ratio(ks(c, k, 16, pitch_name(n), 0, 1, grp="pads"), base) for n in PADS}
        f = {n: recovery(c, k, n) for n in (1, 8, 32, 64, 65)}
        rec[k] = (r, f)
        rows.append([k, f"{point(base):.1f}" if base else "–"] + [fmt(r[n]) for n in PADS] + [fmt(f[1]), fmt(f[64]), fmt(f[65])])
    T.append("### Pad factorial (DESIGN §2b; 1 thread, g = 16 B)\n\nBandwidth relative to the power-of-two pitch for a pad "
             "of n cache lines, and recovery fractions f_n = (BW(n) − BW(0)) / (BW(37) − BW(0)).\n\n"
             "| k | pow2 GB/s | n=1 | n=8 | n=32 | n=37 | n=64 | n=65 | f_1 | f_64 | f_65 |\n"
             "|---|---|---|---|---|---|---|---|---|---|---|\n" + "\n".join("| " + " | ".join(str(x) for x in r) + " |" for r in rows))
    evaluated = []
    for k in (24, 32, 47, 64):
        if k not in rec:
            continue
        r, f = rec[k]
        if r[37] is None or r[37]["lo"] < 1.25:
            v = "not evaluated (BW(37)/BW(0) CI not above 1.25)"
        elif f[1] and f[64] and f[1]["lo"] >= 0.5 and f[64]["lo"] >= 0.5:
            v = "neither: both pads recover more than half the gap"
            evaluated.append((k, f))
        elif exceeds(f[64], f[1]):
            v = "TLB-set dominant (f_64 > f_1)"
            evaluated.append((k, f))
        elif exceeds(f[1], f[64]):
            v = "cache-set dominant (f_1 > f_64)"
            evaluated.append((k, f))
        else:
            v = "unresolved"
            evaluated.append((k, f))
        extra = "" if f[65] is None or unchanged(f[65]) else "; f_65 not unchanged from 1"
        V.append(("§2b pad factorial: which set effect", f"k={k}, 1 thread", None,
                  f"{v} (f_1 {fmt(f[1])}, f_64 {fmt(f[64])}, f_65 {fmt(f[65])}){extra}"))
    if evaluated and c.core == "x86":
        # the dev-host prediction (DESIGN §2b): TLB-set dominant at k = 24, 32, 47, 64. Under TLB-set
        # dominance pad 1, which keeps TLB sets aliased, cannot recover more than half of the gap.
        if any(f[1] and f[1]["lo"] >= 0.5 for _, f in evaluated):
            v = "refuted: pad 1 recovers more than half the gap at k = " + ", ".join(str(k) for k, f in evaluated if f[1] and f[1]["lo"] >= 0.5)
        elif len(evaluated) == 4 and all(exceeds(f[64], f[1]) for _, f in evaluated):
            v = "supported"
        else:
            v = "inconclusive"
        V.append(("§2b dev-host prediction: TLB-set dominant (f_64 > f_1) at k = 24, 32, 47, 64", "1 thread", None, v))
    return rec


# ------------------------------------------------------------- physical layout
def phys(c, V, T):
    """DESIGN §2c: the same virtual layout with sequential vs shuffled first
    touch. A physically indexed cause shrinks the pow2 gap under shuffle; a
    virtually indexed one (VIPT L1D sets, TLB sets) leaves it unchanged."""
    keys = [x for x in c.ks if x[6] == "phys" and x[4] == 1 and x[5] == "hi"]
    if not keys:
        return None
    rows, out = [], {}
    for k in sorted({x[0] for x in keys}):
        gs = ratio(ks(c, k, 16, "pad", 0, 1, grp="pads"), ks(c, k, 16, "pow2", 0, 1, grp="pads"))
        gx = ratio(ks(c, k, 16, "pad", 0, 1, grp="phys"), ks(c, k, 16, "pow2", 0, 1, grp="phys"))
        q = None
        if gs and gx:
            num = dist(ks(c, k, 16, "pad", 0, 1, grp="phys")) / dist(ks(c, k, 16, "pow2", 0, 1, grp="phys"))
            den = dist(ks(c, k, 16, "pad", 0, 1, grp="pads")) / dist(ks(c, k, 16, "pow2", 0, 1, grp="pads"))
            q = ci(num / den, gx["ratio"] / gs["ratio"])
        f1, f64 = recovery_grp(c, k, 1, "phys"), recovery_grp(c, k, 64, "phys")
        lay = lambda g: c.layout.get((g, "pow2", k), [])
        med = lambda xs, i: f"{np.median([x[i] for x in xs]):.2f}" if xs and all(x[i] >= 0 for x in xs) else "–"
        rows.append([k, fmt(gs), fmt(gx), fmt(q), med(lay("pads"), 0), med(lay("phys"), 0), med(lay("pads"), 1), med(lay("phys"), 1),
                     fmt(f1), fmt(f64)])
        out[k] = (gs, gx, q)
        if gs and gs["lo"] >= 1.25 and q:
            v = "physical (gap shrinks under shuffled touch)" if q["hi"] < 0.8 else \
                "virtual (gap unchanged)" if unchanged(q) else "partly physical" if q["hi"] < 1 else "unresolved"
            V.append(("§2c physical layout: is the pow2 gap physical or virtual?", f"k={k}, 1 thread", q, v))
    T.append("### Physical layout (DESIGN §2c; 1 thread, g = 16 B)\n\nGap = BW(pad 37) / BW(pow2) with pages first-touched in "
             "order (the default) and in a random order (same virtual addresses, scattered physical frames). "
             "Contiguity = share of consecutive virtual pages that are physically consecutive; color load = share of the "
             "k planes in the most crowded L2 page color at the same offset (about 1/colors when random).\n\n"
             "| k | gap, ordered touch | gap, shuffled touch | shuffled / ordered | contiguity ordered | contiguity shuffled | "
             "color load ordered | color load shuffled | f_1 shuffled | f_64 shuffled |\n|---|---|---|---|---|---|---|---|---|---|\n" +
             "\n".join("| " + " | ".join(str(x) for x in r) + " |" for r in rows))
    return out


def recovery_grp(c, k, n, grp):
    G0, G37, Gn = (ks(c, k, 16, pitch_name(m), 0, 1, "hi", grp) for m in (0, 37, n))
    if not (G0 and G37 and Gn):
        return None
    d0, d37, dn = dist(G0), dist(G37), dist(Gn)
    p0, p37, pn = point(G0), point(G37), point(Gn)
    return ci((dn - d0) / (d37 - d0), (pn - p0) / (p37 - p0)) if p37 != p0 else None


# ------------------------------------------------------------------ RQ2 / theses
def rq2(c, V, T, R, nts, thr):
    ladder, inc = {}, {}
    for key, G in c.kern.items():
        if key[2] == "incore" and key[7] == "hi":
            inc[(key[0], key[1], key[5])] = c.kmeta[key]["pixels"] / point(G) / 1e6
    steps = {"aliasing pow2→pad": ("pow2", "pad"), "prefetch pad→pf": ("pad", "pf"), "residual pf→blk": ("pf", "blk"),
             "order check pow2→pow2pf": ("pow2", "pow2pf"), "total pow2→blk": ("pow2", "blk"), "blk→blk+pf": ("blk", "blkpf")}
    rows = []
    for kern, var in (("k2", "net_i16"), ("fused", "fused_i16")):
        for th in nts:
            t = {l: kt(c, kern, var, l, th) for l in LAYOUTS}
            if not all(t[l] for l in ("pow2", "pad", "pf", "blk")):
                continue
            S = {s: ratio(t[a], t[b]) if t.get(a) and t.get(b) else None for s, (a, b) in steps.items()}
            mpx = {l: rate(c, t[l], kern, var, l, th) for l in LAYOUTS if t.get(l)}
            ladder[(var, th)] = (mpx, S, t)
            C = inc.get((kern, var, th))
            for s in ("aliasing pow2→pad", "prefetch pad→pf", "residual pf→blk"):
                start = steps[s][0]
                cl = cls_of(R, kern, var, start, th)
                if cl and cl.startswith("in-core"):
                    v = "not applicable (RQ5: start in-core-bound)"
                elif cl in ("memory", "cache", "mixed"):
                    v = desc(S[s]) + f" (RQ5: start {cl}-bound)"
                elif C is not None and mpx[start] <= 0.8 * C:
                    v = desc(S[s]) + f" (no RQ5; start at {mpx[start] / C:.2f} × in-core ceiling)"
                elif C is not None:
                    v = f"not applicable (no RQ5; start at {mpx[start] / C:.2f} × in-core ceiling, above 0.8)"
                else:
                    v = "not tested (no RQ5, no in-core ceiling)"
                V.append((f"RQ2 {s}", f"{var}, {thr(th)}", S[s], v))
            for s in ("order check pow2→pow2pf", "total pow2→blk", "blk→blk+pf"):
                if S[s]:
                    V.append((f"RQ2 {s}", f"{var}, {thr(th)}", S[s], desc(S[s]) + " (reported)"))
            # thesis 1 kernel clause: where blk is memory-bound, blk >= 0.85 x M_STREAM (pixel units)
            m, rd = meta(c, kern, var, "blk", th), c.ceil.get(("read", th, "hi"))
            frac = None
            if m and rd:
                frac = ci((m["pixels"] / dist(t["blk"])) / (dist(rd) * 1e9 / m["bytes_per_px"]),
                          (m["pixels"] / point(t["blk"])) / (point(rd) * 1e9 / m["bytes_per_px"]))
            cl = cls_of(R, kern, var, "blk", th)
            v1 = "not tested (no RQ5)" if cl is None else f"not applicable (RQ5: blk {cl}-bound)" if cl != "memory" else ge(frac, 0.85, 0.7)
            V.append(("Thesis 1 kernel clause: blk ≥ 0.85 × STREAM in pixel units", f"{var}, {thr(th)}", frac, v1))
            rows.append([var, thr(th)] + [f"{mpx[l]:.0f}" if l in mpx else "–" for l in LAYOUTS] +
                        [fmt(S[s]) for s in ("aliasing pow2→pad", "prefetch pad→pf", "residual pf→blk", "total pow2→blk", "blk→blk+pf")] +
                        [f"{C:.0f}" if C else "–", f"{frac['ratio']:.2f}" if frac else "–"])
    if c.core in ("a55", "a57"):                    # thesis 2
        for th in nts:
            gp, gb = kt(c, "k2", "net_i16", "pad", th), kt(c, "k2", "net_i16", "blk", th)
            a = ratio(gp, gb) if gp and gb else None
            V.append(("Thesis 2: int16 network blk vs pad ≤ 1.1×", thr(th), a, le(a, 1.1, 1.25)))
            V.append(("Thesis 2: int16 network on pad is in-core-bound (RQ5)", thr(th), None,
                      cls_of(R, "k2", "net_i16", "pad", th) or "not tested (no RQ5)"))
    if rows:
        T.append("### RQ2: cost in the kernel (layout ladder)\n\nMpx/s per layout. Steps are speedups (time before / time after) "
                 "with 95% CIs over boots and processes; 'faster' or 'slower' means the CI excludes 1, a description rather "
                 "than a pre-registered cutoff. C = in-core ceiling; last column: blk rate / (STREAM read / compulsory bytes).\n\n"
                 "| variant | threads | pow2 | pow2+pf | pad | pad+pf | blk | blk+pf | aliasing | prefetch | residual | total | blk→blk+pf | C | blk / M_STREAM |\n"
                 "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|\n" + "\n".join("| " + " | ".join(str(x) for x in r) + " |" for r in rows))
    if inc:
        T.append("### In-core ceilings (pools of distinct blocked groups, half of L2 per thread)\n\n| kernel | variant | threads | Mpx/s |\n"
                 "|---|---|---|---|\n" + "\n".join(f"| {k} | {v} | {th} | {x:.1f} |" for (k, v, th), x in sorted(inc.items())))
    return ladder, inc


# ------------------------------------------------------------------ RQ3
def rq3(c, V, T):
    lad = {(v, o): kt(c, "k2", v, "blk", 1, order=o) for v in LADDER for o in ORDERS}
    lad = {k: v for k, v in lad.items() if v}
    if not lad:
        return
    rows = [[v] + [f"{rate(c, lad[(v, o)], 'k2', v, 'blk', 1):.2f}" if (v, o) in lad else "–" for o in ORDERS] for v in LADDER]
    T.append("### RQ3: branches → algorithm → SIMD (blocked float32 stack, 1 thread)\n\nMpx/s by input order.\n\n"
             "| variant | " + " | ".join(ORDERS) + " |\n|---|" + "---|" * len(ORDERS) + "\n" + "\n".join("| " + " | ".join(r) + " |" for r in rows))
    work = {}
    for v in ("qs_branchy", "qs_branchless"):
        for o in ORDERS:
            m = c.kmeta.get(("k2", v, "blk", o, "real", 1, 0, "hi"))
            if m and "cmp_per_px" in m:
                work[(v, o)] = (m["cmp_per_px"], m["swaps_per_px"])
    if work:
        T.append("Work per pixel (instrumented, untimed): " + "; ".join(
            f"{v} {o}: {w[0]:.1f} comparisons, {w[1]:.1f} swaps" for (v, o), w in work.items() if o in ("real", "shuffled", "sorted")))

    def equal_work(v):
        ws = [work[(v, o)] for o in ORDERS if (v, o) in work]
        return len(ws) == len(ORDERS) and all(abs(w[0] / ws[0][0] - 1) <= 0.03 and abs(w[1] / max(ws[0][1], 1e-9) - 1) <= 0.03 for w in ws)

    def inst_per_px(v, o):
        res = [r for _, r in c.kcnt.get(("k2", v, "blk", o, "real", 1, 0, "hi"), []) if "inst_retired" in r.get("pmu", {})]
        return float(np.median([r["pmu"]["inst_retired"] / (r["pmu_calls"] * r["pixels"]) for r in res])) if res else None

    tag = "" if c.core in ("a76", "x86") else " (reported; A76 clusters decide)"
    if ("qs_branchy", "real") in lad and ("qs_branchless", "real") in lad:
        a = ratio(lad[("qs_branchy", "real")], lad[("qs_branchless", "real")])
        V.append(("RQ3 (a) select vs branch, real order", "1 thread", a, ge(a, 1.3, 1.1) + tag))
    if ("qs_branchy", "real") in lad and ("qs_branchy", "shuffled") in lad:
        b = ratio(lad[("qs_branchy", "shuffled")], lad[("qs_branchy", "real")])
        ir, isf = inst_per_px("qs_branchy", "real"), inst_per_px("qs_branchy", "shuffled")
        if ir is None or isf is None:
            vb = "not tested (the instructions-per-pixel precondition needs counters)"
        elif abs(ir / isf - 1) > 0.03:
            vb = f"not tested (instructions per pixel differ by {abs(ir / isf - 1):.1%})"
        else:
            vb = ge(b, 1.10, 1.03)
        V.append(("RQ3 (b) real vs shuffled, branch variant", "1 thread", b, vb + tag))
    for a_, b_, name in (("qs_branchless", "net_scalar", "algorithm: branch-free QS → scalar network"),
                         ("net_scalar", "net_f32", "data parallelism: scalar → SIMD network")):
        if (a_, "real") in lad and (b_, "real") in lad:
            V.append((f"RQ3 ladder, {name}", "1 thread", ratio(lad[(a_, "real")], lad[(b_, "real")]), "reported"))
    # (c) stall share: fit cycles ~ K + p * mispredicts over the six inputs
    pts = []
    for o in ORDERS:
        res = [r for _, r in c.kcnt.get(("k2", "qs_branchy", "blk", o, "real", 1, 0, "hi"), [])
               if "cpu_cycles" in r.get("pmu", {}) and any(e in r["pmu"] for e in ("br_mis_pred_retired", "br_mis_pred"))]
        if res:
            r = res[0]
            n = r["pmu_calls"] * r["pixels"]
            mp = r["pmu"].get("br_mis_pred_retired", r["pmu"].get("br_mis_pred"))
            pts.append((o, r["pmu"]["cpu_cycles"] / n, mp / n))
    if len(pts) < 6:
        V.append(("RQ3 (c) misprediction stall share", "1 thread", None, "not tested (needs branch counters on all six inputs)"))
    elif not equal_work("qs_branchy"):
        V.append(("RQ3 (c) misprediction stall share", "1 thread", None, "not tested (work differs by more than 3% across inputs)"))
    else:
        y, x = np.array([p[1] for p in pts]), np.array([p[2] for p in pts])
        X = np.vstack([np.ones_like(x), x]).T
        coef = np.linalg.lstsq(X, y, rcond=None)[0]
        dof = len(y) - 2
        se = math.sqrt(float(np.sum((y - X @ coef) ** 2) / dof) * np.linalg.inv(X.T @ X)[1, 1])
        tq = {4: 2.776, 3: 3.182, 2: 4.303}.get(dof, 2.0)
        p, plo, phi = coef[1], coef[1] - tq * se, coef[1] + tq * se
        real = next(q for q in pts if q[0] == "real")
        share = {"ratio": p * real[2] / real[1], "lo": plo * real[2] / real[1], "hi": phi * real[2] / real[1], "per_boot": []}
        cross = ""
        if c.branch and c.fkhz.get("hi") and c.branch[0].get("penalty_ns_at_half"):
            cross = f"; branch microbenchmark: {c.branch[0]['penalty_ns_at_half'] * np.median(c.fkhz['hi']) / 1e6:.1f} cycles"
        V.append(("RQ3 (c) misprediction stall share (real order)", "1 thread", share,
                  ge(share, 0.30, 0.15) + tag + f"; fitted p = {p:.1f} [{plo:.1f}, {phi:.1f}] cycles per mispredict{cross}"))


# ------------------------------------------------------------------ RQ4
def rq4(c, V, R, nts, thr):
    if not c.kern:
        return
    for th in nts:
        gu, gf = kt(c, "unfused", "net_i16", "blk", th), kt(c, "fused", "fused_i16", "blk", th)
        f = ratio(gu, gf) if gu and gf else None
        cu, cf = cls_of(R, "unfused", "net_i16", "blk", th), cls_of(R, "fused", "fused_i16", "blk", th)
        if f is None:
            vf = "not tested"
        elif cu is None or cf is None:
            vf = "not tested (no RQ5)"
        elif cu == "memory" and cf == "memory":
            vf = ge(f, 1.25, 1.1)
            ev = ["rockchip_ddr/read-bytes", "rockchip_ddr/write-bytes"]
            bu = cnt_group(c, ("unfused", "net_i16", "blk", "real", "real", th, 0, "hi"), ev, "pxd")
            bf = cnt_group(c, ("fused", "fused_i16", "blk", "real", "real", th, 0, "hi"), ev, "pxd")
            db = ratio(bu, bf) if bu and bf else None
            vf += "; DRAM-bytes clause (≥ 1.6× fewer): " + (f"{'met' if db['lo'] >= 1.6 else 'not met'} ({fmt(db)})" if db else "not tested")
        else:
            vf = f"not applicable (RQ5: unfused {cu}, fused {cf})"
        V.append(("RQ4a fusion (unfused / fused time)", thr(th), f, vf))
        gn, g16 = kt(c, "k2", "net_f32_i16", "blk", th), kt(c, "k2", "net_i16", "blk", th)
        n = ratio(gn, g16) if gn and g16 else None
        c16, c32 = cls_of(R, "k2", "net_i16", "blk", th), cls_of(R, "k2", "net_f32_i16", "blk", th)
        if n is None:
            vn = "not tested"
        elif c16 is None:
            vn = "not tested (no RQ5)"
        elif c16.startswith("in-core"):
            vn = "in-core class: " + ge(n, 1.5, 1.2)
        elif c32 == "memory":
            vn = "memory class: " + ("supported" if n["hi"] <= 1.15 else "refuted" if n["lo"] > 1.15 else "inconclusive")
        else:
            vn = f"mixed (RQ5: int16 {c16}, float32 {c32}), reported"
        V.append(("RQ4b narrowing, bytes fixed (f32-on-i16 / i16 time)", thr(th), n, vn))


# ------------------------------------------------------------------ RQ6, K1, energy
def stage_med(G, s):
    return float(np.median([np.median(r["stages_runs"][s]) for lst in G.values() for r in lst if s in r["stages_runs"]]))


def rq6(c, V, T, thr):
    rows = []
    for (dec, mode, th), G in sorted(c.e2e.items()):
        dec_G, med_G = {}, {}
        for b, lst in G.items():                   # one value per process and stage
            dec_G[b] = [np.asarray([a + p for a, p in zip(r["stages_runs"]["inflate"], r["stages_runs"]["predictor"])]
                                   if mode == "separate" else r["stages_runs"]["decode_fused"], float) for r in lst]
            med_G[b] = [np.asarray(r["stages_runs"]["median"], float) for r in lst]
        rr = ratio(dec_G, med_G)
        n = sum(len(v) for v in G.values())
        rows.append([dec, mode, th, n] + [f"{stage_med(G, s) * 1e3:.1f}" for s in
                                          ("read", "inflate", "predictor", "layout", "decode_fused", "median", "gistar")] + [fmt(rr)])
        if dec == "libdeflate" and mode == "separate":
            tag = "" if c.name.startswith("pi5") else " (reported; the Pi 5 decides)"
            V.append(("RQ6 decode / median (inflate + predictor vs fused blocked int16 median)", f"{dec}, {thr(th)}", rr, ge(rr, 3.0, 1.5) + tag))
        elif dec == "zlib" and mode == "separate":
            V.append(("RQ6 decode / median with zlib", thr(th), rr, "reported"))
    if rows:
        cold = ""
        if c.e2e_cold:
            rd = [r["stages_med"]["read"] for r in c.e2e_cold]
            cold = f"\n\nCold-cache read of the compressed tiles: median {np.median(rd) * 1e3:.0f} ms over {len(rd)} runs."
        T.append("### RQ6: end to end (ms per stage; medians over processes)\n\n"
                 "| decoder | mode | threads | processes | read | inflate | predictor | layout | decode (fused) | median | Gi* | decode / median |\n"
                 "|---|---|---|---|---|---|---|---|---|---|---|---|\n" + "\n".join("| " + " | ".join(str(x) for x in r) + " |" for r in rows) + cold)


def k1(c, V, nts, thr):
    lays = sorted({k[2] for k in c.kern if k[0] == "k1"})
    for th in nts:
        for lay in lays:
            gd, gr = kt(c, "k1", "simd_div", lay, th), kt(c, "k1", "simd_rcp", lay, th)
            if not (gd and gr):
                continue
            r = ratio(gd, gr)
            v = ge(r, 1.3, 1.1) if c.core in ("a55", "a57") else le(r, 1.15, 1.15 + 1e-9) if c.core == "a76" else "reported"
            V.append(("K1 reciprocal + Newton vs IEEE divide (speedup)", thr(th), r, v))


def energy(c, V):
    """energy per scene = (P_run - P_idle) x active time / scenes, from the board
    sensor log (DESIGN §5). The active time is the measured stage time of each
    run; P_run is the mean sensor power over the process's window."""
    for d in sorted(x for x in c.dirs if x):
        p = os.path.join(d, "power.csv")
        if not os.path.exists(p):
            continue
        t, w = [], []
        for line in open(p):
            parts = line.strip().split(",")
            try:
                t.append(float(parts[0])); w.append(float(parts[2]))
            except (ValueError, IndexError):
                pass
        t, w = np.array(t), np.array(w)
        idle = [w[(t >= r["t0"]) & (t <= r["t1"])] for r in c.idle if r.get("_dir") == d]
        idle = np.concatenate(idle) if idle else np.array([])
        if len(idle) < 5:
            continue
        p_idle = float(np.median(idle))
        per = collections.defaultdict(list)
        for r in c.e2e_win:
            if r.get("_dir") != d:
                continue
            res = r["result"]
            win = w[(t >= r["t0"]) & (t <= r["t1"])]
            if len(win) < 5:
                continue
            active = sum(sum(v) for v in res["stages_runs"].values())
            per[(res["decoder"], res["mode"])].append((float(np.mean(win)) - p_idle) * active / (res["runs"] * res["T"]))
        for (dec, mode), e in sorted(per.items()):
            V.append(("Energy per scene above idle (board sensor; e2e)", f"{dec} {mode}", None,
                      f"{np.median(e) * 1e3:.1f} mJ per scene (idle {p_idle:.2f} W, {len(e)} processes)"))


# ------------------------------------------------------------------ cross-cluster
def contrasts(cl, V):
    def al(name, k, th=1):
        c = cl.get(name)
        return ratio(ks(c, k, 16, "pad", 0, th), ks(c, k, 16, "pow2", 0, th)) if c and ks(c, k, 16, "pad", 0, th) else None

    if "pi5-a76" in cl and "rk-a76" in cl:          # prediction 1, second clause
        a, b = al("pi5-a76", 47), al("rk-a76", 47)
        v = "not tested" if not (a and b) else "supported" if exceeds(a, b) else "refuted" if exceeds(b, a) else "inconclusive"
        V.append(("Prediction 1: RK-A76 (4 KB pages) aliasing at k=47 smaller than Pi5-A76", "1 thread", None,
                  f"{v} (Pi 5 {fmt(a)}, RK {fmt(b)})"))
    if "pi5-a76" in cl and "pi5-a76-p4k" in cl:     # Pi 5 page-size clauses
        for k in (47, 141):
            rr = [ratio(cnt_group(cl[n], (k, 16, "pow2", 0, 1, "hi", "main"), ["l2d_cache_refill"], "line"),
                        cnt_group(cl[n], (k, 16, "pad", 0, 1, "hi", "main"), ["l2d_cache_refill"], "line"))
                  for n in ("pi5-a76", "pi5-a76-p4k")]
            v = "not tested (counters)" if None in rr else "supported" if exceeds(rr[0], rr[1]) else \
                "refuted" if exceeds(rr[1], rr[0]) else "inconclusive"
            V.append(("RQ1 aliasing, Pi 5 page-size clause (L2D refill ratio higher at 16 KB)", f"k={k}", None,
                      f"{v} (16 KB {fmt(rr[0])}, 4 KB {fmt(rr[1])})"))
            t16 = cnt_group(cl["pi5-a76"], (k, 16, "pad", 0, 1, "hi", "main"), ["l1d_tlb_refill"], "kb")
            t4 = cnt_group(cl["pi5-a76-p4k"], (k, 16, "pad", 0, 1, "hi", "main"), ["l1d_tlb_refill"], "kb")
            tr = ratio(t16, t4) if t16 and t4 else None
            V.append(("RQ1 TLB pressure, Pi 5 clause (DTLB refills fall with 16 KB pages)", f"k={k}", tr,
                      "not tested (counters)" if tr is None else "yes" if tr["hi"] < 1 else "no" if tr["lo"] >= 1 else "inconclusive"))
    for a, b, what in (("pi5-a76", "rk-a76", "same core (A76), different memory"),
                       ("rk-a76", "rk-a55", "same memory (RK3588S), different core")):
        if a in cl and b in cl:
            for k in (47, 141):
                ra, rb = al(a, k), al(b, k)
                v = "not tested" if not (ra and rb) else "differ" if (exceeds(ra, rb) or exceeds(rb, ra)) else "do not differ"
                V.append((f"Contrast, {what}: aliasing ratio", f"k={k}, 1 thread", None, f"{v} ({a} {fmt(ra)}, {b} {fmt(rb)})"))
            ga, gb = ks(cl[a], 1, 16, "pad", 0, 1), ks(cl[b], 1, 16, "pad", 0, 1)
            V.append((f"Contrast, {what}: single-stream bandwidth ({a} / {b})", "1 thread", ratio(ga, gb) if ga and gb else None, "reported"))


def thp_test(cl, V, T, figs):
    """dev-host pre-registered tests (DESIGN §1): gap opens above k ~ 12; with
    THP always the gap at k >= 24 is larger and the padded curve barely moves"""
    for name in sorted(cl):
        if name.endswith("-thpalways") or name + "-thpalways" not in cl:
            continue
        a, b = cl[name], cl[name + "-thpalways"]
        rows = []
        for k in sorted({x[0] for x in a.ks if x[1] == 16 and x[4] == 1 and x[6] == "main"}):
            pa, wa, pb, wb = ks(a, k, 16, "pad", 0, 1), ks(a, k, 16, "pow2", 0, 1), ks(b, k, 16, "pad", 0, 1), ks(b, k, 16, "pow2", 0, 1)
            if not (pa and wa and pb and wb):
                continue
            ga, gb = ratio(pa, wa), ratio(pb, wb)
            gg = ci((dist(pb) / dist(wb)) / (dist(pa) / dist(wa)), gb["ratio"] / ga["ratio"])
            rows.append((k, ga, gb, gg, ratio(pb, pa), point(pa), point(wa)))
        if not rows:
            continue
        T.append(f"### Page-size test ({name}, 1 thread, g = 16 B)\n\nGap = padded / power-of-two bandwidth. THP `always` backs "
                 "the buffers with 2 MB pages.\n\n| k | pad GB/s | pow2 GB/s | gap, 4 KB pages | gap, 2 MB pages | gap 2 MB / 4 KB | pad 2 MB / 4 KB |\n"
                 "|---|---|---|---|---|---|---|\n" +
                 "\n".join(f"| {k} | {p:.1f} | {w:.1f} | {fmt(x)} | {fmt(y)} | {fmt(g)} | {fmt(pp)} |" for k, x, y, g, pp, p, w in rows))
        first = next((r[0] for r in rows if r[1]["lo"] > 1.1), None)
        small_ok = all(r[1]["hi"] < 1.1 for r in rows if r[0] <= 8)
        v = "supported" if first is not None and first <= 16 and small_ok else "refuted" if first is not None and first >= 24 else "inconclusive"
        V.append(("Dev-host pre-registered: gap opens above k ≈ 12 (4 KB pages)", name, None, f"{v}; first k with gap CI > 1.1: {first}"))
        big = [r for r in rows if r[0] >= 24]
        if big:
            larger = all(r[3] and r[3]["lo"] > 1.0 for r in big)
            padok = all(unchanged(r[4]) for r in big)
            v = "supported" if larger and padok else "refuted" if all(r[3] and r[3]["hi"] < 1.0 for r in big) else "inconclusive"
            V.append(("Dev-host pre-registered: with 2 MB pages the gap at k ≥ 24 is larger, padded unchanged", name, None,
                      v + "; " + "; ".join(f"k={r[0]}: gap ratio {fmt(r[3])}, pad {fmt(r[4])}" for r in big)))
        fig_knee(name, rows, figs)
        # §2b with 2 MB pages: f_64 >= 0.5 at k >= 24
        if any(x[6] == "pads" for x in b.ks):
            for k in (24, 32, 47, 64, 96, 141):
                f64 = recovery(b, k, 64)
                if f64 is None:
                    continue
                V.append(("§2b dev-host prediction, 2 MB pages: f_64 ≥ 0.5", f"{name}-thpalways, k={k}", f64, ge(f64, 0.5, 0.5)))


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


def _log2_ticks(ax, ks_):
    from matplotlib.ticker import FixedLocator, NullLocator
    ticks = [k for k in (1, 2, 4, 8, 16, 32, 64, 128) if min(ks_) <= k <= max(ks_) * 1.1] or list(ks_)
    ax.xaxis.set_major_locator(FixedLocator(ticks))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.set_xticklabels([str(t) for t in ticks])


def fig_kstream(c, sweep, figs):
    plt = _plt()
    ths = sorted(sweep)
    fig, axes = plt.subplots(1, len(ths), figsize=(5.2 * len(ths), 3.6), squeeze=False)
    for ax, th in zip(axes[0], ths):
        pts, b1, knee, pw, g = sweep[th]
        ax.plot([k for k, _ in pts], [m for _, m in pts], color=C1, lw=1.5, marker="o", ms=5, label="padded pitch (37 lines)")
        if pw:
            ax.plot([k for k, _ in pw], [m for _, m in pw], color=C2, lw=1.5, marker="s", ms=5, label="power-of-two pitch")
        pfb = pf_bytes(c, th)
        if pfb:
            pf = [(k, point(ks(c, k, 16, "pad", pfb, th))) for k in (1, 47, 141) if ks(c, k, 16, "pad", pfb, th)]
            if pf:
                ax.plot([k for k, _ in pf], [m for _, m in pf], ls="none", color=C3, marker="D", ms=6, label="padded + prefetch")
        ax.set_xscale("log", base=2)
        _log2_ticks(ax, [k for k, _ in pts])
        ax.set_ylim(bottom=0)
        _style(ax, f"{c.name}: read bandwidth vs streams, {th} thread{'s' if th > 1 else ''}", "concurrent streams k (16-byte visits)", "GB/s")
        ax.legend(frameon=False, fontsize=8, labelcolor=INK)
    fig.tight_layout()
    fig.savefig(os.path.join(figs, f"fig_kstream_{c.name}.png"), dpi=150)
    plt.close(fig)


def fig_pads(c, rec, figs):
    plt = _plt()
    fig, ax = plt.subplots(figsize=(6.8, 3.9))
    kl = sorted(rec)
    cols = {37: C3, 65: C4, 1: C1, 64: C2, 32: "#5c5c5c", 8: "#9c9c9c"}
    for n in (37, 65, 1, 64, 32, 8):
        ys = [rec[k][0][n]["ratio"] if rec[k][0][n] else np.nan for k in kl]
        lo = [rec[k][0][n]["ratio"] - rec[k][0][n]["lo"] if rec[k][0][n] else 0 for k in kl]
        hi = [rec[k][0][n]["hi"] - rec[k][0][n]["ratio"] if rec[k][0][n] else 0 for k in kl]
        ax.errorbar(kl, ys, yerr=[lo, hi], color=cols[n], marker="o", ms=4, lw=1.4, capsize=2, label=f"{n}")
    ax.axhline(1, color=GRID, lw=1)
    ax.set_xscale("log", base=2)
    _log2_ticks(ax, kl)
    _style(ax, f"{c.name}: bandwidth relative to power-of-two pitch (1 thread)", "concurrent streams k", "BW(pad n) / BW(pow2)")
    ax.legend(frameon=False, fontsize=8, labelcolor=INK, ncol=6, title="pad n (cache lines)", title_fontsize=8, loc="upper left")
    fig.tight_layout()
    fig.savefig(os.path.join(figs, f"fig_pads_{c.name}.png"), dpi=150)
    plt.close(fig)


def fig_phys(c, ph, figs):
    plt = _plt()
    fig, ax = plt.subplots(figsize=(6.4, 3.8))
    kl = sorted(k for k in ph if ph[k][0] and ph[k][1])
    for idx, (lab, col, mk) in enumerate((("pages touched in order (default)", C2, "s"), ("pages touched in random order", C1, "o"))):
        ys = [ph[k][idx]["ratio"] for k in kl]
        lo = [ph[k][idx]["ratio"] - ph[k][idx]["lo"] for k in kl]
        hi = [ph[k][idx]["hi"] - ph[k][idx]["ratio"] for k in kl]
        ax.errorbar(kl, ys, yerr=[lo, hi], color=col, marker=mk, ms=5, lw=1.5, capsize=2, label=lab)
    ax.axhline(1, color=GRID, lw=1)
    ax.set_xscale("log", base=2)
    _log2_ticks(ax, kl)
    _style(ax, f"{c.name}: power-of-two penalty vs physical layout (1 thread)", "concurrent streams k",
           "BW(pad 37) / BW(pow2)")
    ax.legend(frameon=False, fontsize=8, labelcolor=INK)
    fig.tight_layout()
    fig.savefig(os.path.join(figs, f"fig_phys_{c.name}.png"), dpi=150)
    plt.close(fig)


def fig_ladder(c, ladder, figs):
    plt = _plt()
    ths = sorted({th for _, th in ladder})
    names = ("pow2", "pow2+pf", "pad", "pad+pf", "blk", "blk+pf")
    fig, axes = plt.subplots(1, len(ths), figsize=(5.2 * len(ths), 3.6), squeeze=False)
    for ax, th in zip(axes[0], ths):
        x = np.arange(len(LAYOUTS))
        for j, (var, kern, col) in enumerate((("net_i16", "k2", C1), ("fused_i16", "fused", C2))):
            if (var, th) not in ladder:
                continue
            mpx, S, t = ladder[(var, th)]
            m = meta(c, kern, var, "blk", th)
            ys, lo, hi = [], [], []
            for l in LAYOUTS:
                if not t.get(l):
                    ys.append(0); lo.append(0); hi.append(0)
                    continue
                d = dist(t[l])
                ys.append(m["pixels"] / point(t[l]) / 1e6)
                lo.append(ys[-1] - m["pixels"] / np.percentile(d, 97.5) / 1e6)
                hi.append(m["pixels"] / np.percentile(d, 2.5) / 1e6 - ys[-1])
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
    meds = {key: {s: stage_med(G, s) for s in stages} for key, G in items}
    longest = max(sum(m.values()) for m in meds.values()) * 1e3
    fig, ax = plt.subplots(figsize=(8, 1.2 + 0.55 * len(items)))
    used = []
    for i, (key, _) in enumerate(items):
        left = 0
        for s_ in stages:
            w = meds[key].get(s_, 0) * 1e3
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
              frameon=False, fontsize=7, labelcolor=INK, ncol=len(used), loc="upper center", bbox_to_anchor=(0.5, -0.28))
    fig.tight_layout()
    fig.savefig(os.path.join(figs, f"fig_e2e_{c.name}.png"), dpi=150)
    plt.close(fig)


def fig_knee(name, rows, figs):
    plt = _plt()
    fig, ax = plt.subplots(figsize=(6.4, 3.8))
    ks_ = [r[0] for r in rows]
    for idx, (lab, col, mk) in enumerate((("4 KB pages (THP never)", C1, "o"), ("2 MB pages (THP always)", C2, "s"))):
        ys = [r[1 + idx]["ratio"] for r in rows]
        lo = [r[1 + idx]["ratio"] - r[1 + idx]["lo"] for r in rows]
        hi = [r[1 + idx]["hi"] - r[1 + idx]["ratio"] for r in rows]
        ax.errorbar(ks_, ys, yerr=[lo, hi], color=col, marker=mk, ms=5, lw=1.5, capsize=2, label=lab)
    ax.axhline(1, color=GRID, lw=1)
    ax.set_xscale("log", base=2)
    _log2_ticks(ax, ks_)
    _style(ax, f"{name}: aliasing gap vs streams (1 thread, 16-byte visits)", "concurrent streams k", "padded / power-of-two bandwidth")
    ax.legend(frameon=False, fontsize=8, labelcolor=INK)
    fig.tight_layout()
    fig.savefig(os.path.join(figs, f"fig_knee_{name}.png"), dpi=150)
    plt.close(fig)


# ------------------------------------------------------------------ per cluster
def analyze_cluster(c, figs):
    V, T = [], []
    nts = sorted({k[4] for k in c.ks if k[5] == "hi"} | c.threads) or [1]
    ntall = max(nts)
    thr = lambda th: "1 thread" if th == 1 else f"all ({th}) threads" if th == ntall else f"{th} threads"
    if c.fp:
        lo = min(f for f, _ in c.fp)
        llc = max((l for _, l in c.fp if l), default=None)
        c.foot = f"Smallest k-stream footprint: {lo:.0f} MiB" + (
            f"; last-level cache {llc / 1024:.0f} MiB, so the 4 × LLC rule is {'met' if lo * 1024 >= 4 * llc else 'NOT met'}." if llc else ".")
    if c.check:
        ok = all(r and r.get("ok") for r in c.check)
        V.append(("Correctness check on this machine (tests/check_all.sh, quick)", "", None,
                  ("passed " if ok else "FAILED ") + ", ".join(f"{r['passed']}/{r['total']}" for r in c.check if r)))
    rows = []
    for th in sorted({k[1] for k in c.ceil if k[2] == "hi"}):
        r = [th]
        for t in ("read", "read16", "copy", "triad", "fma", "minmax_f32", "minmax_i16", "minmax_scalar", "div_f32", "add_f32"):
            m = point(c.ceil.get((t, th, "hi")))
            r.append(f"{m:.1f}" if m is not None else "–")
        rows.append(r)
    if rows:
        T.append("### Ceilings\n\nBandwidth in GB/s (STREAM convention), throughput in Gop/s; medians over processes.\n\n"
                 "| threads | read | read (16 B loads) | copy | triad | fma | minmax f32 | minmax i16 | minmax scalar | div f32 | add f32 |\n"
                 "|---|---|---|---|---|---|---|---|---|---|---|\n" + "\n".join("| " + " | ".join(str(x) for x in r) + " |" for r in rows))
    if c.branch:
        b = c.branch[0]
        T.append(f"Branch penalty microbenchmark: {b.get('ns_per_branch_const', 0):.2f} ns per predictable branch, "
                 f"{b.get('ns_per_branch_random', 0):.2f} ns per random branch, so a mispredict costs about "
                 f"{b.get('penalty_ns_at_half', 0):.2f} ns.")
    R = rq5(c)
    if R:
        T.append("### RQ5: boundedness by DVFS\n\n| configuration | σ [95% CI] | s_c − s_m | class |\n|---|---|---|---|\n" +
                 "\n".join(f"| {k[0]} {k[1]} {k[2]}, {thr(k[5])} | {fmt(v.get('sigma'))} | {fmt(v.get('spread'))} | {v['class']}"
                           f"{' (weak: f_hi / f_lo < 1.4)' if v.get('weak') else ''}{v.get('note', '')} |" for k, v in sorted(R.items())))
        for k, v in sorted(R.items()):
            V.append(("RQ5 class", f"{k[0]} {k[1]} {k[2]}, {thr(k[5])}", v.get("sigma"), v["class"]))
    else:
        V.append(("RQ5 boundedness (DVFS)", "all", None, "not tested (no f_lo runs)"))
    sweep = rq1(c, V, T, nts, thr)
    if sweep:
        fig_kstream(c, sweep, figs)
    rec = pads(c, V, T)
    if rec:
        fig_pads(c, rec, figs)
    ph = phys(c, V, T)
    if ph:
        fig_phys(c, ph, figs)
    ladder, inc = rq2(c, V, T, R, nts, thr)
    if ladder:
        fig_ladder(c, ladder, figs)
    rq3(c, V, T)
    rq4(c, V, R, nts, thr)
    rq6(c, V, T, thr)
    if c.e2e:
        fig_e2e(c, figs)
    k1(c, V, nts, thr)
    energy(c, V)
    return T, V


def vrow(q, w, c, v):
    return {"question": q, "where": w, "ratio_ci": fmt(c), "per_boot": fmt_boots(c), "verdict": v,
            "ci": None if c is None else {k: c[k] for k in ("ratio", "lo", "hi")}}


def write(out, cl, results):
    md, allv = [], {}
    for name, (T, V) in results.items():
        c = cl.get(name)
        allv[name] = [vrow(*v) for v in V]
        head = f"## {name}\n\n"
        if c is not None:
            head += (f"ISA {c.isa or '–'}, page size {', '.join(str(p) for p in sorted(c.pages)) or '–'} B, "
                     f"{len(c.boots)} boot(s), threads {sorted(c.threads) or [1]}; {c.discarded} throttled runs discarded.\n\n")
        md.append(head + "\n\n".join(T) + "\n\n### Verdicts\n\n| question | where | ratio [95% CI] | per boot | verdict |\n"
                  "|---|---|---|---|---|\n" + "\n".join(f"| {q} | {w} | {fmt(ci_)} | {fmt_boots(ci_)} | {v} |" for q, w, ci_, v in V))
    open(os.path.join(out, "summary.md"), "w").write("# Results summary (generated by python/analyze.py)\n\n" + "\n\n".join(md) + "\n")
    json.dump(allv, open(os.path.join(out, "verdicts.json"), "w"), indent=1)


def run(paths, out):
    recs = load(paths)
    if not recs:
        sys.exit("no runs.jsonl found")
    os.makedirs(out, exist_ok=True)
    cl = index(recs)
    results = {name: analyze_cluster(cl[name], out) for name in sorted(cl)}
    V, T = [], []
    contrasts(cl, V)
    thp_test(cl, V, T, out)
    if V or T:
        results["cross-cluster"] = (T, V)
    write(out, cl, results)
    return cl, results


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("paths", nargs="*", default=["results"])
    ap.add_argument("--out", default=None)
    args = ap.parse_args()
    out = args.out or os.path.join(args.paths[0], "analysis")
    cl, _ = run(args.paths, out)
    print(f"wrote {out}/summary.md, verdicts.json and figures for {', '.join(sorted(cl))}")


if __name__ == "__main__":
    main()
