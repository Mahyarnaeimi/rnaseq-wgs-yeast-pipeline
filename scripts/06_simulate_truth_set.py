#!/usr/bin/env python3
"""
Plant a known set of variants into the reference genome, then simulate reads
from the altered genome.

The point is to produce sequencing data whose correct answer is known in
advance, so the DNA arm can be scored rather than merely inspected. The
pipeline that consumes these reads is not modified in any way: it aligns them
back to the ORIGINAL reference, so every planted difference should surface as
a call.

Two sequences are deliberately left untouched, chromosome I and the
mitochondrial genome. Any call on those is a false positive by construction.

What this simulator models: uniform coverage, a per-base error rate that
worsens along the read, and a fragment length distribution. What it does not
model: PCR duplicates, GC bias, adapter contamination, the position specific
error patterns of a real instrument, or divergence between sample and
reference beyond the planted sites. The benchmark therefore gives an upper
bound on pipeline accuracy, not a prediction of accuracy on real data, and
the README says so. scripts/08 adds the divergence this one leaves out.
"""

import random
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from ngs_sim import pick_sites, read_fasta, simulate_reads, write_truth_vcf

REF = Path("ref/R64.fa")
OUT_DIR = Path("work/sim")
TRUTH_VCF = Path("results/benchmark_truth.vcf")
SEED = 20261229

N_SNV = 2000
N_INDEL = 200
MAX_INDEL_LEN = 10
MIN_SPACING = 200          # keep planted variants far enough apart to score singly
HELD_OUT = {"I", "Mito"}   # negative controls: nothing planted here

DEPTH = 30
FRAG_MEAN = 300

rng = np.random.default_rng(SEED)
random.seed(SEED)


def plant(seqs, rng):
    """
    Alter the genome and record the truth in REFERENCE coordinates.

    Variants are applied left to right so the altered sequence can be built by
    concatenation, while each record keeps the position it occupies in the
    original reference. That is the coordinate system the caller will report
    in, because the reads are aligned back to the unaltered reference.
    """
    plantable = [c for c in seqs if c not in HELD_OUT]
    total = sum(len(seqs[c]) for c in plantable)

    altered, truth = {}, []
    for chrom in seqs:
        seq = seqs[chrom]
        if chrom in HELD_OUT:
            altered[chrom] = seq
            continue

        share = len(seq) / total
        n_snv = max(1, int(round(N_SNV * share)))
        n_indel = max(1, int(round(N_INDEL * share)))
        sites = pick_sites(seq, n_snv + n_indel, MIN_SPACING, rng,
                           margin=FRAG_MEAN * 2, guard=MAX_INDEL_LEN)
        kinds = ["SNV"] * n_snv + ["INDEL"] * n_indel
        random.shuffle(kinds)
        kinds = kinds[:len(sites)]

        pieces, cursor = [], 0
        for pos, kind in zip(sites, kinds):
            ref_base = chr(seq[pos])
            if kind == "SNV":
                alt_base = random.choice([b for b in "ACGT" if b != ref_base])
                pieces.append(seq[cursor:pos])
                pieces.append(np.frombuffer(alt_base.encode(), dtype=np.uint8))
                cursor = pos + 1
                truth.append((chrom, pos + 1, ref_base, alt_base, "SNV"))
            else:
                length = random.randint(1, MAX_INDEL_LEN)
                if random.random() < 0.5:
                    # deletion: VCF anchors on the base before the deleted run
                    deleted = "".join(chr(b) for b in seq[pos + 1:pos + 1 + length])
                    if "N" in deleted:
                        continue
                    pieces.append(seq[cursor:pos + 1])
                    cursor = pos + 1 + length
                    truth.append((chrom, pos + 1, ref_base + deleted, ref_base, "DEL"))
                else:
                    inserted = "".join(random.choice("ACGT") for _ in range(length))
                    pieces.append(seq[cursor:pos + 1])
                    pieces.append(np.frombuffer(inserted.encode(), dtype=np.uint8))
                    cursor = pos + 1
                    truth.append((chrom, pos + 1, ref_base, ref_base + inserted, "INS"))
        pieces.append(seq[cursor:])
        altered[chrom] = np.concatenate(pieces)

    return altered, truth


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    print("reading reference")
    seqs = read_fasta(REF)
    print(f"  {len(seqs)} contigs, {sum(len(s) for s in seqs.values()):,} bases")

    print("planting variants")
    altered, truth = plant(seqs, rng)
    n = write_truth_vcf(truth, seqs, TRUTH_VCF)
    kinds = {}
    for rec in truth:
        kinds[rec[4]] = kinds.get(rec[4], 0) + 1
    print(f"  {n:,} planted: " + ", ".join(f"{v:,} {k}" for k, v in sorted(kinds.items())))
    print(f"  held out with nothing planted: {', '.join(sorted(HELD_OUT))}")

    print(f"simulating reads at {DEPTH}x")
    pairs = simulate_reads(altered, OUT_DIR / "sim_R1.fastq.gz", OUT_DIR / "sim_R2.fastq.gz",
                           rng, depth=DEPTH, frag_mean=FRAG_MEAN)
    print(f"  {pairs:,} pairs written to {OUT_DIR}")


if __name__ == "__main__":
    main()
