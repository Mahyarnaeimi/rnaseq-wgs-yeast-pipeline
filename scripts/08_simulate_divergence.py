#!/usr/bin/env python3
"""
Test two candidate explanations for the chromosome I call enrichment seen in
the real sample, by building each one deliberately and seeing which produces
false variant calls.

The real sample puts 49 of 226 calls on chromosome I, which is 1.9% of the
genome. Inspecting where those calls actually sit shows 42 of the 49 inside
two genes, FLO9 at 24 kb and FLO1 at 203 kb, both members of the four gene
flocculin family whose members are long, internally repetitive and similar to
one another. That suggests a specific mechanism rather than a property of the
chromosome. This script tests it.

Two things are built into one simulated sample:

  A. Dense divergence in the subtelomeric 25 kb at both ends of every
     chromosome. This is the first explanation offered, that chromosome I is
     small and largely subtelomeric and real strains diverge most there.
     Everything planted here is in the truth set, so if these positions are
     simply called, that is correct behaviour and not an artefact.

  B. A diverged extra copy of FLO9, present in the sample and absent from the
     reference. Nothing about it is in the truth set. Reads from it have
     nowhere to go but the single reference copy, so any call it produces is
     a false positive, and the depth it adds is measurable.

If B produces a cluster of false calls at raised depth and A does not, the
mechanism behind the real chromosome I enrichment is paralogous reads
collapsing onto one locus, not subtelomeric divergence.
"""

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from ngs_sim import diverge, pick_sites, read_fasta, simulate_reads, write_truth_vcf

REF = Path("ref/Saccharomyces_cerevisiae.R64-1-1.dna.toplevel.fa")
OUT_DIR = Path("work/div")
TRUTH_VCF = Path("results/divergence_truth.vcf")
SEED = 20261230

SUBTEL = 25_000        # bases at each chromosome end treated as subtelomeric
SUBTEL_SPACING = 500   # one planted difference per 500 bases there
BACKGROUND_SPACING = 20_000
FLO9 = ("I", 24_000, 27_968)
FLO9_DIVERGENCE = 0.03  # roughly the similarity reported between FLO paralogs
FLO9_COPIES = 1
DEPTH = 30
EXCLUDE = {"Mito"}

rng = np.random.default_rng(SEED)


def plant(seqs):
    """Substitute single bases, densely in subtelomeres and sparsely elsewhere."""
    altered, truth = {}, []
    for chrom, seq in seqs.items():
        if chrom in EXCLUDE:
            altered[chrom] = seq
            continue
        out = seq.copy()
        ends = [(0, SUBTEL), (len(seq) - SUBTEL, len(seq))]

        sites = []
        for lo, hi in ends:
            n = (hi - lo) // SUBTEL_SPACING
            window = seq[lo:hi]
            local = pick_sites(window, n, SUBTEL_SPACING // 2, rng, margin=600)
            sites += [(lo + p, "subtelomeric") for p in local]

        mid = seq[SUBTEL:len(seq) - SUBTEL]
        if len(mid) > BACKGROUND_SPACING * 2:
            n = len(mid) // BACKGROUND_SPACING
            forbid = []
            if chrom == FLO9[0]:
                forbid = [(FLO9[1] - SUBTEL - 2000, FLO9[2] - SUBTEL + 2000)]
            local = pick_sites(mid, n, BACKGROUND_SPACING // 2, rng, margin=600, forbid=forbid)
            sites += [(SUBTEL + p, "background") for p in local]

        for pos, kind in sites:
            ref_base = chr(seq[pos])
            if ref_base not in "ACGT":
                continue
            alt_base = "ACGT"["ACGT".index(ref_base) - 1]
            out[pos] = ord(alt_base)
            truth.append((chrom, pos + 1, ref_base, alt_base, kind))
        altered[chrom] = out
    return altered, truth


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    print("reading reference")
    seqs = read_fasta(REF)

    print("planting divergence")
    altered, truth = plant(seqs)
    n = write_truth_vcf(truth, seqs, TRUTH_VCF, order=list(seqs))
    kinds = {}
    for rec in truth:
        kinds[rec[4]] = kinds.get(rec[4], 0) + 1
    print(f"  {n:,} planted: " + ", ".join(f"{v:,} {k}" for k, v in sorted(kinds.items())))

    print("adding a diverged extra copy of FLO9")
    chrom, start, end = FLO9
    flank = 1500
    block = seqs[chrom][start - flank:end + flank]
    sources = dict(altered)
    for i in range(FLO9_COPIES):
        copy, changed = diverge(block, FLO9_DIVERGENCE, rng)
        sources[f"FLO9COPY{i}"] = copy
        print(f"  copy {i}: {len(block):,} bases, {len(changed):,} substitutions "
              f"({len(changed) / len(block) * 100:.1f}%), nothing of it in the truth set")

    print(f"simulating reads at {DEPTH}x")
    pairs = simulate_reads(sources, OUT_DIR / "div_R1.fastq.gz", OUT_DIR / "div_R2.fastq.gz",
                           rng, depth=DEPTH)
    print(f"  {pairs:,} pairs written to {OUT_DIR}")


if __name__ == "__main__":
    main()
