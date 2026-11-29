#!/usr/bin/env python3
"""Predicted refill and TLB counters for every platform-cluster, from the
trace-driven model in tools/cachesim.c (DESIGN.md §2b). Written before any
board run; the boards' counters test these curves.

    python3 tools/predict.py [--out docs/predictions]

Writes predictions.csv (one row per cluster, model variant, page size, k and
pad), predictions.md (the summary the report quotes) and
fig_predicted_<cluster>.png. Geometry and sources are in CLUSTERS below.
Where a vendor document leaves a parameter open (the A76/A55 L1D index bits
above the page offset; the x86 L1 DTLB ways), both variants are simulated and
the measurement decides between them.
"""
import argparse
import csv
import json
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
SIM = os.path.join(ROOT, "build", "cachesim")
KS = [1, 2, 4, 8, 12, 16, 24, 32, 47, 64, 96, 141]
PADS = [0, 1, 8, 32, 37, 64, 65]
SEEDS = [1, 2, 3]

# name: (page sizes, {variant: cachesim args})
# Sources: Arm Cortex-A76 TRM (100798) and Arm's A76 block diagram: L1D 64 KB 4-way, L2 8-way,
# L1 DTLB 48 entries fully associative, L2 TLB 1280 entries 5-way. Cortex-A55 TRM (100442):
# L1D 4-way VIPT, 16-entry L1 data micro-TLB, 1024-entry 4-way main TLB. Cortex-A57 TRM (100026):
# L1D 32 KB 2-way PIPT, L2 16-way, 32-entry L1 DTLB, 1024-entry 4-way L2 TLB. Board L2/L3 sizes:
# Pi 5 (BCM2712) 512 KB L2 per core, 2 MB L3; RK3588S 512 KB (A76) / 128 KB (A55) L2, 3 MB L3;
# Jetson Nano 2 MB L2. x86 (Golden/Raptor Cove, Emerald Rapids): L1D 48 KB 12-way, L2 2 MB 16-way,
# 2048-entry STLB reported 16-way; L1 DTLB 64-96 entries with undocumented ways (two variants).
A76 = "--l1 64,4 --l2 512,8 --dtlb 48 --stlb 1280,5"
CLUSTERS = {
    "x86-devhost": (["4K", "2M"], {"DTLB 64x4-way": "--l1 48,12 --l2 2048,16 --dtlb 64,4 --stlb 2048,16",
                                   "DTLB 64 fully assoc.": "--l1 48,12 --l2 2048,16 --dtlb 64 --stlb 2048,16"}),
    "pi5-a76": (["16K", "4K"], {"L1D index bits 12-13 physical": A76 + " --l3 2048,16",
                                "L1D index bits 12-13 virtual": A76 + " --l3 2048,16 --l1va"}),
    "rk-a76": (["4K"], {"L1D index bits 12-13 physical": A76 + " --l3 3072,12",
                        "L1D index bits 12-13 virtual": A76 + " --l3 3072,12 --l1va"}),
    "rk-a55": (["4K"], {"L1D index bit 12 physical": "--l1 32,4 --l2 128,4 --l3 3072,12 --dtlb 16 --stlb 1024,4",
                        "L1D index bit 12 virtual": "--l1 32,4 --l2 128,4 --l3 3072,12 --dtlb 16 --stlb 1024,4 --l1va"}),
    "nano-a57": (["4K"], {"PIPT": "--l1 32,2 --l2 2048,16 --dtlb 32 --stlb 1024,4"}),
}


def sim(args, k, pad, page, seed):
    cmd = [SIM, "--k", str(k), "--pad", str(pad), "--page", page, "--span", "256" if page != "2M" else "512",
           "--seed", str(seed)] + args.split()
    return json.loads(subprocess.run(cmd, capture_output=True, text=True, check=True).stdout)


def mean(rows, f):
    return sum(r[f] for r in rows) / len(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=os.path.join(ROOT, "docs", "predictions"))
    a = ap.parse_args()
    if not os.path.exists(SIM):
        subprocess.run(["gcc", "-O2", "-o", SIM, os.path.join(HERE, "cachesim.c")], check=True)
    os.makedirs(a.out, exist_ok=True)
    rows = []
    for name, (pages, variants) in CLUSTERS.items():
        for var, args in variants.items():
            for page in pages:
                for k in KS:
                    for pad in PADS:
                        rs = [sim(args, k, pad, page, s) for s in SEEDS]
                        rows.append({"cluster": name, "variant": var, "page": page, "k": k, "pad": pad,
                                     **{f: round(mean(rs, f), 4) for f in ("l1_mpl", "l2_mpl", "l3_mpl", "dtlb_mpkb", "walks_pkb")}})
    with open(os.path.join(a.out, "predictions.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    write_md(rows, a.out)
    figures(rows, os.path.join(ROOT, "docs", "figures"))
    print(f"wrote {len(rows)} predictions to {a.out}")


def get(rows, **kw):
    for r in rows:
        if all(r[k] == v for k, v in kw.items()):
            return r
    return None


def first_k(rows, field, thresh, **kw):
    """smallest k at which `field` exceeds `thresh`"""
    for k in KS:
        r = get(rows, k=k, **kw)
        if r and r[field] > thresh:
            return k
    return None


def write_md(rows, out):
    L = ["# Predicted counters from the cache/TLB model (tools/cachesim.c)\n",
         "Misses per 64-byte data line (L1D, L2) and page walks per KB, one thread, 16-byte visits, mean of 3 random "
         "physical-page layouts. A compulsory miss is 1 per line; 4 per line means every 16-byte visit misses. "
         "Walks per KB: 0.25 is one per 4 KB page; 64 is one per visit. Base pages get random physical frames, which is the shuffled-touch condition of DESIGN §2c; with pages touched in order Linux often returns contiguous frames, and the boards measure both.\n"]
    for name, (pages, variants) in CLUSTERS.items():
        L.append(f"## {name}\n")
        L.append("| model | page | k | L1D pow2 / pad37 | L2 pow2 / pad37 | walks/KB pow2 / pad37 | first k with walks/visit (pow2) | first k with L1D refetch (pow2) |")
        L.append("|---|---|---|---|---|---|---|---|")
        for var in variants:
            for page in pages:
                fk_w = first_k(rows, "walks_pkb", 8, cluster=name, variant=var, page=page, pad=0)
                fk_l1 = first_k(rows, "l1_mpl", 1.5, cluster=name, variant=var, page=page, pad=0)
                for k in (47, 141):
                    p0 = get(rows, cluster=name, variant=var, page=page, k=k, pad=0)
                    p37 = get(rows, cluster=name, variant=var, page=page, k=k, pad=37)
                    L.append(f"| {var} | {page} | {k} | {p0['l1_mpl']:.2f} / {p37['l1_mpl']:.2f} | {p0['l2_mpl']:.2f} / {p37['l2_mpl']:.2f} | "
                             f"{p0['walks_pkb']:.2f} / {p37['walks_pkb']:.2f} | {fk_w} | {fk_l1} |")
        # pad signature at k = 47: which pads remove the L1D refetches and the walks
        L.append("\nPad signature at k = 47 (L1D misses per line; walks per KB) by pad n:\n")
        L.append("| model | page | " + " | ".join(f"n={n}" for n in PADS) + " |")
        L.append("|---|---|" + "---|" * len(PADS))
        for var in variants:
            for page in pages:
                cells = []
                for n in PADS:
                    r = get(rows, cluster=name, variant=var, page=page, k=47, pad=n)
                    cells.append(f"{r['l1_mpl']:.1f}; {r['walks_pkb']:.1f}")
                L.append(f"| {var} | {page} | " + " | ".join(cells) + " |")
        L.append("")
    open(os.path.join(out, "predictions.md"), "w").write("\n".join(L) + "\n")


def figures(rows, figs):
    sys.path.insert(0, os.path.join(ROOT, "python"))
    import analyze as A
    plt = A._plt()
    os.makedirs(figs, exist_ok=True)
    for name, (pages, variants) in CLUSTERS.items():
        var = next(iter(variants))
        fig, axes = plt.subplots(1, 2, figsize=(10.4, 3.6))
        for page, ls in zip(pages, ("-", "--")):
            for pad, col in ((0, A.C2), (37, A.C1)):
                sel = [get(rows, cluster=name, variant=var, page=page, k=k, pad=pad) for k in KS]
                lab = f"{'pow2' if pad == 0 else 'pad 37'}, {page} pages"
                axes[0].plot(KS, [r["l1_mpl"] for r in sel], color=col, ls=ls, marker="o", ms=3, lw=1.4, label=lab)
                axes[1].plot(KS, [max(r["walks_pkb"], 0.1) for r in sel], color=col, ls=ls, marker="o", ms=3, lw=1.4, label=lab)
        for ax, title, yl in ((axes[0], "L1D misses per data line", "misses per 64-byte line"),
                              (axes[1], "page walks per KB", "walks per KB (log)")):
            ax.set_xscale("log", base=2)
            A._log2_ticks(ax, KS)
            A._style(ax, f"{name}: predicted {title}", "concurrent streams k", yl)
        axes[1].set_yscale("log")
        axes[0].legend(frameon=False, fontsize=7, labelcolor=A.INK)
        fig.suptitle(f"model: {var}", fontsize=8, color=A.INK2, x=0.99, ha="right")
        fig.tight_layout()
        fig.savefig(os.path.join(figs, f"fig_predicted_{name}.png"), dpi=150)
        plt.close(fig)


if __name__ == "__main__":
    main()
