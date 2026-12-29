#!/usr/bin/env python3
"""
Turn the chromosome I investigation into one figure and one table.

Three things are shown, in the order the argument was actually made:

  A. Where the real sample's chromosome I calls sit. They are not spread and
     not at the telomeres. They sit on two genes.
  B. The allele fraction of the calls on FLO9, against every other call. This
     is what decides whether those calls are real differences or reads from a
     similar sequence piling up.
  C. The simulation that tested the first explanation offered. Divergence
     planted densely in subtelomeric regions is recovered WORSE than
     background divergence, so those regions lose variants rather than
     inventing them.
"""

import re
import subprocess
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

RES = Path("results")
WORK = Path("work")
FIG = Path("figures/04_chromosome1_investigation.png")

REAL_VCF = RES / "yGR1645.haploid.filtered.vcf.gz"
CHR1_LEN = 230_218
FLO = {
    "FLO9": ("I", 24_000, 27_968),
    "FLO1": ("I", 203_403, 208_016),
    "FLO5": ("VIII", 525_392, 528_619),
    "FLO10": ("XI", 646_356, 649_865),
}

BLUE, ORANGE = "#257de0", "#f47230"
INK, INK2 = "#191919", "#666666"


def query(vcf, fmt, region=None):
    cmd = ["bcftools", "query", "-f", fmt]
    if region:
        cmd += ["-r", region]
    cmd.append(str(vcf))
    out = subprocess.run(cmd, capture_output=True, text=True, check=True).stdout
    return [l.split("\t") for l in out.splitlines() if l]


def allele_fraction(ad):
    parts = [int(x) for x in ad.strip().split(",") if x.strip().isdigit()]
    if len(parts) < 2 or sum(parts) == 0:
        return None
    return sum(parts[1:]) / sum(parts)


def load_real():
    rows = query(REAL_VCF, "%CHROM\t%POS\t%QUAL\t%INFO/DP\t[%AD]\n")
    recs = []
    for c, p, q, d, ad in rows:
        recs.append({"chrom": c, "pos": int(p), "qual": float(q),
                     "dp": int(d), "af": allele_fraction(ad)})
    return recs


def in_span(rec, span):
    chrom, start, end = span
    return rec["chrom"] == chrom and start <= rec["pos"] <= end


def simulation_recall():
    """Recall by planted class from the divergence run."""
    truth = {}
    for line in open(RES / "divergence_truth.vcf"):
        if line.startswith("#"):
            continue
        f = line.split("\t")
        truth[(f[0], f[1])] = line.rstrip().split("KIND=")[1]
    missed = {}
    for line in open(WORK / "div/isec/0000.vcf"):
        if line.startswith("#"):
            continue
        f = line.split("\t")
        k = truth.get((f[0], f[1]), "?")
        missed[k] = missed.get(k, 0) + 1
    planted = {}
    for v in truth.values():
        planted[v] = planted.get(v, 0) + 1
    return {k: ((planted[k] - missed.get(k, 0)), planted[k]) for k in sorted(planted)}


def mean_depth(bam, region):
    out = subprocess.run(["samtools", "depth", "-a", "-r", region, str(bam)],
                         capture_output=True, text=True, check=True).stdout
    vals = [int(l.split("\t")[2]) for l in out.splitlines() if l]
    return sum(vals) / len(vals) if vals else 0.0


def main():
    recs = load_real()
    chr1 = [r for r in recs if r["chrom"] == "I"]
    flo9 = [r for r in recs if in_span(r, FLO["FLO9"])]
    flo_all = [r for r in recs if any(in_span(r, s) for s in FLO.values())]
    others = [r for r in recs if r not in flo_all and r["af"] is not None]

    recall = simulation_recall()
    div_bam = WORK / "div/run/bam/div.bam"
    d_flo = mean_depth(div_bam, "I:22000-30000")
    d_ctrl = mean_depth(div_bam, "I:100000-120000")

    fig = plt.figure(figsize=(11, 6.4))
    gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.25], hspace=0.55, wspace=0.28,
                          left=0.07, right=0.97, top=0.90, bottom=0.10)

    # ---- A: positions along chromosome I
    ax = fig.add_subplot(gs[0, :])
    for name in ("FLO9", "FLO1"):
        _, s, e = FLO[name]
        ax.axvspan(s / 1000, e / 1000, color=ORANGE, alpha=0.18, lw=0)
        ax.text((s + e) / 2000, 1.02, name, ha="center", va="bottom",
                fontsize=9, color=INK, transform=ax.get_xaxis_transform())
    # binned, because 35 of the calls fall inside 4 kb and single lines on a
    # 230 kb axis would merge into one stripe and hide the density
    edges = np.arange(0, CHR1_LEN / 1000 + 2, 2)
    ax.hist([r["pos"] / 1000 for r in chr1], bins=edges, color=BLUE)
    ax.set_xlim(0, CHR1_LEN / 1000)
    ax.set_ylabel("calls per 2 kb", fontsize=9, color=INK2)
    ax.set_xlabel("position along chromosome I (kb)", fontsize=9, color=INK2)
    inflo = sum(1 for r in chr1 if any(in_span(r, FLO[n]) for n in ("FLO9", "FLO1")))
    ax.set_title(f"A.  {len(chr1)} calls on chromosome I, {inflo} of them inside two flocculin genes",
                 fontsize=10.5, color=INK, loc="left", pad=16)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("bottom", "left"):
        ax.spines[side].set_color(INK2)
    ax.tick_params(colors=INK2, labelsize=8)

    # ---- B: allele fraction
    ax = fig.add_subplot(gs[1, 0])
    # shown as a share of each group, because the two groups differ in size by
    # a factor of five and raw counts would say more about n than about shape
    bins = np.linspace(0.4, 1.0, 13)
    o = [r["af"] for r in others]
    f = [r["af"] for r in flo9 if r["af"] is not None]
    for vals, colour, name in ((o, BLUE, "all other calls"), (f, ORANGE, "FLO9 calls")):
        w = np.ones(len(vals)) / len(vals) * 100
        ax.hist(vals, bins=bins, weights=w, histtype="step", lw=2,
                color=colour, label=f"{name} (n={len(vals)})")
    ax.axvline(0.5, color=INK2, lw=1, ls="--")
    ax.text(0.505, 52, "a collapsed paralog\nwould sit here", fontsize=7.5,
            color=INK2, va="top", ha="left")
    ax.set_xlim(0.4, 1.0)
    ax.set_ylim(0, 100)
    ax.set_xlabel("fraction of reads carrying the alternative allele", fontsize=9, color=INK2)
    ax.set_ylabel("share of the group (%)", fontsize=9, color=INK2)
    ax.set_title(f"B.  FLO9 calls sit at {np.median(f):.2f}, not at 0.5, so they are\n"
                 f"     real differences rather than piled up reads",
                 fontsize=10.5, color=INK, loc="left", pad=10)
    ax.legend(frameon=False, fontsize=8, labelcolor=INK2, loc="upper left")
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("bottom", "left"):
        ax.spines[side].set_color(INK2)
    ax.tick_params(colors=INK2, labelsize=8)

    # ---- C: simulation recall by planted class
    ax = fig.add_subplot(gs[1, 1])
    labels, vals, ns = [], [], []
    for kind in ("background", "subtelomeric"):
        found, total = recall[kind]
        labels.append(kind)
        vals.append(found / total * 100)
        ns.append((found, total))
    bars = ax.bar(labels, vals, width=0.5, color=[BLUE, ORANGE])
    for b, v, (fo, to) in zip(bars, vals, ns):
        ax.text(b.get_x() + b.get_width() / 2, v + 1.5, f"{v:.1f}%",
                ha="center", fontsize=10, color=INK)
        ax.text(b.get_x() + b.get_width() / 2, v / 2, f"{fo} of {to}",
                ha="center", fontsize=8, color="white")
    ax.set_ylim(0, 112)
    ax.set_ylabel("planted variants recovered", fontsize=9, color=INK2)
    ax.set_title("C.  Dense subtelomeric divergence loses variants,\n     it does not invent them",
                 fontsize=10.5, color=INK, loc="left", pad=10)
    ax.text(0.5, -0.30, f"a diverged extra copy of FLO9 raised depth to {d_flo:.0f}x "
                        f"against {d_ctrl:.0f}x,\nbut every call it produced failed the quality filter",
            transform=ax.transAxes, ha="center", va="top", fontsize=7.5, color=INK2)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("bottom", "left"):
        ax.spines[side].set_color(INK2)
    ax.tick_params(colors=INK2, labelsize=8)

    FIG.parent.mkdir(exist_ok=True)
    fig.savefig(FIG, dpi=170, facecolor="white")
    print(f"wrote {FIG}")

    # ---- the table that goes with it
    out = RES / "chromosome1_investigation.tsv"
    with open(out, "w") as fh:
        fh.write("measure\tvalue\n")
        fh.write(f"calls total\t{len(recs)}\n")
        fh.write(f"calls on chromosome I\t{len(chr1)}\n")
        fh.write(f"calls inside FLO1 or FLO9\t{inflo}\n")
        span = sum(e - s for _, s, e in FLO.values())
        fh.write(f"FLO gene span bp\t{span}\n")
        fh.write(f"FLO share of genome pct\t{span / 12157105 * 100:.3f}\n")
        fh.write(f"FLO share of calls pct\t{len(flo_all) / len(recs) * 100:.1f}\n")
        rest1 = len(chr1) - inflo
        fh.write(f"chromosome I calls outside FLO\t{rest1}\n")
        fh.write(f"chromosome I share of calls excluding FLO pct\t{rest1 / len(recs) * 100:.1f}\n")
        fh.write("chromosome I share of genome pct\t1.9\n")
        fh.write(f"FLO9 median allele fraction\t{np.median(f):.2f}\n")
        fh.write(f"other calls median allele fraction\t{np.median(o):.2f}\n")
        for kind, (found, total) in recall.items():
            fh.write(f"simulated recall {kind} pct\t{found / total * 100:.1f}\n")
        fh.write(f"simulated depth at diverged FLO9 copy\t{d_flo:.1f}\n")
        fh.write(f"simulated depth at control region\t{d_ctrl:.1f}\n")
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
