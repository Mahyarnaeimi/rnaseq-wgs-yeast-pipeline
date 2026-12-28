#!/usr/bin/env bash
# Score the DNA arm against the planted truth set from scripts/06.
#
# Comparing two VCFs is not a text diff. The same indel can be written in more
# than one way, so both files are normalised first with bcftools norm, which
# left aligns indels and splits multiallelic records. Only then does
# bcftools isec produce a set intersection that means what it looks like.
set -euo pipefail

BASE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
FA="$BASE/ref/Saccharomyces_cerevisiae.R64-1-1.dna.toplevel.fa"
WORK="$BASE/work/sim"
RES="$BASE/results"
TRUTH="$RES/benchmark_truth.vcf.gz"
RAW="$WORK/run/sim.raw.vcf.gz"
FILTERED="$RES/sim.filtered.vcf.gz"
BAM="$WORK/run/bam/sim.bam"

echo "== normalising"
for pair in "truth:$TRUTH" "raw:$RAW" "filtered:$FILTERED"; do
    name="${pair%%:*}"; src="${pair#*:}"
    bcftools norm -f "$FA" -m -any -Oz -o "$WORK/$name.norm.vcf.gz" "$src" 2> /dev/null
    bcftools index -f "$WORK/$name.norm.vcf.gz"
done

echo "== intersecting"
for name in raw filtered; do
    rm -rf "$WORK/isec_$name"
    bcftools isec -p "$WORK/isec_$name" "$WORK/truth.norm.vcf.gz" "$WORK/$name.norm.vcf.gz" 2> /dev/null
done

echo "== scoring"
python3 -I - "$WORK" "$RES" <<'PYEOF'
import sys
from pathlib import Path

work, res = Path(sys.argv[1]), Path(sys.argv[2])


def classify(ref, alt):
    if len(ref) == 1 and len(alt) == 1:
        return "SNV"
    return "DEL" if len(ref) > len(alt) else "INS"


def load(path):
    out = []
    for line in open(path):
        if line.startswith("#"):
            continue
        f = line.split("\t")
        out.append((f[0], int(f[1]), classify(f[3], f[4])))
    return out


truth_by_class = {}
for line in open(res / "benchmark_truth.vcf"):
    if line.startswith("#"):
        continue
    k = line.rstrip().split("KIND=")[1]
    truth_by_class[k] = truth_by_class.get(k, 0) + 1

rows = []
for name in ("raw", "filtered"):
    d = work / f"isec_{name}"
    fn, fp, tp = load(d / "0000.vcf"), load(d / "0001.vcf"), load(d / "0002.vcf")
    for cls in ("SNV", "DEL", "INS", "ALL"):
        if cls == "ALL":
            t, f_n, f_p = len(tp), len(fn), len(fp)
        else:
            t = sum(1 for r in tp if r[2] == cls)
            f_n = sum(1 for r in fn if r[2] == cls)
            f_p = sum(1 for r in fp if r[2] == cls)
        recall = t / (t + f_n) * 100 if t + f_n else float("nan")
        prec = t / (t + f_p) * 100 if t + f_p else float("nan")
        rows.append((name, cls, t, f_n, f_p, recall, prec))

with open(res / "benchmark_metrics.tsv", "w") as fh:
    fh.write("filter\tclass\ttrue_positive\tfalse_negative\tfalse_positive\trecall_pct\tprecision_pct\n")
    for r in rows:
        fh.write(f"{r[0]}\t{r[1]}\t{r[2]}\t{r[3]}\t{r[4]}\t{r[5]:.2f}\t{r[6]:.2f}\n")

print(f"  planted: " + ", ".join(f"{v} {k}" for k, v in sorted(truth_by_class.items())))
print(f"  {'filter':9s} {'class':5s} {'TP':>6s} {'FN':>5s} {'FP':>5s} {'recall':>8s} {'precision':>10s}")
for r in rows:
    print(f"  {r[0]:9s} {r[1]:5s} {r[2]:6d} {r[3]:5d} {r[4]:5d} {r[5]:7.2f}% {r[6]:9.2f}%")
PYEOF

echo "== mismapping"
# Each simulated read carries its source contig in its name, so the rate at
# which reads land on the wrong contig can be measured directly rather than
# inferred. This is the check that decides whether calls concentrated on one
# chromosome can be blamed on reads arriving there from elsewhere.
samtools view -F 0x900 -q 20 "$BAM" \
| awk 'BEGIN {OFS="\t"; print "chrom","reads_from","left_here","arrived_here"}
       {n=split($1,a,"_"); o=a[n]; t=$3; tot[o]++; if(o!=t){out[o]++; into[t]++}}
       END {for (c in tot) print c, tot[c], out[c]+0, into[c]+0}' \
> "$RES/benchmark_mismapping.tsv"

python3 -I - "$RES" <<'PYEOF'
import sys
from pathlib import Path
res = Path(sys.argv[1])
rows = [l.rstrip("\n").split("\t") for l in open(res / "benchmark_mismapping.tsv")][1:]
rows = [(c, int(a), int(b), int(d)) for c, a, b, d in rows]
tot = sum(r[1] for r in rows)
mis = sum(r[2] for r in rows)
print(f"  {tot:,} reads at MAPQ >= 20, {mis} on the wrong contig ({mis/tot*100:.4f}%)")
for c, a, b, d in sorted(rows, key=lambda r: -r[1])[:3]:
    print(f"    {c:5s} {a:>9,} from here, {b} left, {d} arrived")
held = [r for r in rows if r[0] in ("I", "Mito")]
for c, a, b, d in held:
    print(f"    {c:5s} {a:>9,} from here, {b} left, {d} arrived   (nothing planted here)")
PYEOF

echo "done"
