#!/usr/bin/env python3
"""Collect the per-stage numbers into summary tables and two figures.

Reads the logs written by the two pipeline scripts, so it has to run after
them. Everything it writes goes to results/ and figures/.
"""
import csv
import glob
import gzip
import json
import os
import re
import subprocess
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(BASE, "results")
FIG = os.path.join(BASE, "figures")
os.makedirs(FIG, exist_ok=True)

RNA_SAMPLES = ["wt_sample1", "wt_sample2", "wt_sample3",
               "mu_sample1", "mu_sample2", "mu_sample3"]
COND = {s: ("WT" if s.startswith("wt") else "snf2") for s in RNA_SAMPLES}


def read_fastp(path):
    d = json.load(open(path))
    return (d["summary"]["before_filtering"]["total_reads"],
            d["summary"]["after_filtering"]["total_reads"])


def read_hisat2(path):
    t = open(path).read()
    total = int(re.search(r"Total reads: (\d+)", t).group(1))
    rate = float(re.search(r"Overall alignment rate: ([\d.]+)%", t).group(1))
    once = int(re.search(r"Aligned 1 time: (\d+)", t).group(1))
    return total, rate, once


# ---------------------------------------------------------------- RNA table
counts_path = os.path.join(RES, "rna_gene_counts.tsv")
rows = [r for r in csv.reader(open(counts_path), delimiter="\t")
        if not r[0].startswith("#")]
header = [h.split("/")[-1].replace(".bam", "") for h in rows[0][6:]]
counts = {r[0]: list(map(int, r[6:])) for r in rows[1:]}
libsize = {s: sum(counts[g][i] for g in counts) for i, s in enumerate(header)}

summary = {}
for line in open(counts_path + ".summary"):
    f = line.rstrip("\n").split("\t")
    if f[0] != "Status":
        summary[f[0]] = list(map(int, f[1:]))

rna_rows = []
for i, s in enumerate(header):
    raw, kept = read_fastp(f"{BASE}/work/rna/qc/{s}.fastp.json")
    total, rate, once = read_hisat2(f"{BASE}/work/rna/logs/{s}.hisat2.txt")
    rna_rows.append({
        "sample": s,
        "condition": COND[s],
        "reads_raw": raw,
        "reads_after_trim": kept,
        "pct_kept": round(100 * kept / raw, 2),
        "pct_aligned": rate,
        "pct_unique": round(100 * once / total, 2),
        "assigned_to_genes": summary["Assigned"][i],
        "pct_assigned": round(100 * summary["Assigned"][i] / total, 2),
        "multimapping": summary["Unassigned_MultiMapping"][i],
    })

with open(os.path.join(RES, "rna_qc_summary.tsv"), "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rna_rows[0]), delimiter="\t")
    w.writeheader()
    w.writerows(rna_rows)

# ------------------------------------------------- controls on the RNA arm
# SNF2 is deleted in the mutant, so it is a positive control for the whole
# chain: genome, annotation, read assignment and sample labelling. ACT1 is a
# housekeeping gene and should not move.
def cpm(gene):
    return {s: counts[gene][i] / libsize[s] * 1e6 for i, s in enumerate(header)}

controls = {"SNF2 (YOR290C)": cpm("YOR290C"), "ACT1 (YFL039C)": cpm("YFL039C")}
with open(os.path.join(RES, "rna_controls.tsv"), "w") as fh:
    fh.write("gene\tsample\tcondition\tcpm\traw_count\n")
    for name, vals in controls.items():
        gid = name.split("(")[1].rstrip(")")
        for i, s in enumerate(header):
            fh.write(f"{name}\t{s}\t{COND[s]}\t{vals[s]:.2f}\t{counts[gid][i]}\n")

# ---------------------------------------------------------------- DNA table
def bcf(args):
    return subprocess.run(["bcftools"] + args, capture_output=True,
                          text=True, check=True).stdout


def vcf_counts(path):
    n = len(bcf(["view", "-H", path]).strip().splitlines() or [])
    snp = len(bcf(["view", "-H", "-v", "snps", path]).strip().splitlines() or [])
    ind = len(bcf(["view", "-H", "-v", "indels", path]).strip().splitlines() or [])
    chrI = len(bcf(["view", "-H", "-r", "I", path]).strip().splitlines() or [])
    return n, snp, ind, chrI


dip = os.path.join(RES, "yGR1645.filtered.vcf.gz")
hap = os.path.join(RES, "yGR1645.haploid.filtered.vcf.gz")
with open(os.path.join(RES, "dna_variant_summary.tsv"), "w") as fh:
    fh.write("calling\trecords\tsnps\tindels\tchrI\tchrI_pct\n")
    for label, path in [("diploid", dip), ("haploid", hap)]:
        n, snp, ind, c1 = vcf_counts(path)
        fh.write(f"{label}\t{n}\t{snp}\t{ind}\t{c1}\t{100*c1/n:.1f}\n")

# allele fractions of the heterozygous calls under diploid calling
af = []
for line in bcf(["query", "-i", 'GT="0/1"', "-f", "[%AD]\n", dip]).splitlines():
    parts = [int(x) for x in line.split(",")[:2]]
    if sum(parts) > 0:
        af.append(parts[1] / sum(parts))

# ------------------------------------------------------------------ figures
fig, ax = plt.subplots(1, 2, figsize=(11, 4))
colors = {"WT": "#4C72B0", "snf2": "#C44E52"}

x = range(len(header))
ax[0].bar([i - 0.2 for i in x], [r["pct_aligned"] for r in rna_rows],
          width=0.4, label="aligned", color="#4C72B0")
ax[0].bar([i + 0.2 for i in x], [r["pct_assigned"] for r in rna_rows],
          width=0.4, label="assigned to genes", color="#8FAADC")
ax[0].set_xticks(list(x))
ax[0].set_xticklabels(header, rotation=45, ha="right", fontsize=8)
ax[0].set_ylabel("percent of trimmed reads")
ax[0].set_ylim(0, 100)
ax[0].set_title("RNA arm: alignment and gene assignment")
ax[0].legend(fontsize=8)

snf2 = controls["SNF2 (YOR290C)"]
act1 = controls["ACT1 (YFL039C)"]
ax[1].bar([i - 0.2 for i in x], [snf2[s] for s in header], width=0.4,
          color=[colors[COND[s]] for s in header], label="SNF2")
ax[1].bar([i + 0.2 for i in x], [act1[s] for s in header], width=0.4,
          color="#BBBBBB", label="ACT1")
ax[1].set_yscale("symlog", linthresh=1)
ax[1].set_xticks(list(x))
ax[1].set_xticklabels(header, rotation=45, ha="right", fontsize=8)
ax[1].set_ylabel("CPM (symlog)")
ax[1].set_title("Positive control: SNF2 is deleted in the mutant")
ax[1].legend(fontsize=8)

plt.tight_layout()
fig.savefig(os.path.join(FIG, "01_rna_qc_and_control.png"), dpi=150,
            bbox_inches="tight")
plt.close(fig)

fig, ax = plt.subplots(1, 2, figsize=(11, 4))
ax[0].hist(af, bins=18, range=(0, 1), color="#C44E52", edgecolor="white")
ax[0].axvline(0.5, color="black", linestyle="--", linewidth=1)
ax[0].set_xlabel("alternate allele fraction")
ax[0].set_ylabel("heterozygous calls")
ax[0].set_title("Diploid calling: het calls do not sit at 0.5")

genome = {"I": 230218}
total_bp = 12157105
dip_n, _, _, dip_c1 = vcf_counts(dip)
hap_n, _, _, hap_c1 = vcf_counts(hap)
expected = 100 * genome["I"] / total_bp
ax[1].bar(["expected\nfrom length", "diploid\ncalling", "haploid\ncalling"],
          [expected, 100 * dip_c1 / dip_n, 100 * hap_c1 / hap_n],
          color=["#BBBBBB", "#C44E52", "#4C72B0"])
ax[1].set_ylabel("percent of calls on chromosome I")
ax[1].set_title("Chromosome I is 1.9% of the genome")
plt.tight_layout()
fig.savefig(os.path.join(FIG, "02_dna_ploidy_and_mapping.png"), dpi=150,
            bbox_inches="tight")
plt.close(fig)

print("wrote:")
for p in sorted(glob.glob(os.path.join(RES, "*")) + glob.glob(os.path.join(FIG, "*"))):
    print(f"  {os.path.relpath(p, BASE)}")
