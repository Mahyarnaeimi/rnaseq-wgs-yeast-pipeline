#!/usr/bin/env python3
"""
Plant a known set of variants into the reference genome, then simulate reads
from the altered genome.

The point is to produce sequencing data whose correct answer is known in
advance, so the DNA arm can be scored rather than merely inspected. The
pipeline that consumes these reads is not modified in any way: it aligns them
back to the ORIGINAL reference, so every planted difference should surface as
a call.

Two chromosomes are deliberately left untouched, chromosome I and the
mitochondrial genome. Any call on those is a false positive by construction,
which turns the chromosome I enrichment seen in the real data from a
hypothesis into something measurable.

What this simulator models: uniform coverage, a per-base error rate that
worsens along the read, and a fragment length distribution. What it does not
model: PCR duplicates, GC bias, adapter contamination, or the position
specific error patterns of a real instrument. The benchmark therefore gives
an upper bound on pipeline accuracy, not a prediction of accuracy on real
data, and the README says so.
"""

import gzip
import random
from pathlib import Path

import numpy as np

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
READ_LEN = 100
FRAG_MEAN = 300
FRAG_SD = 40
QUAL_START = 35            # Phred at the first base
QUAL_END = 25              # Phred at the last base
CHUNK = 100_000            # read pairs per write, to bound memory

rng = np.random.default_rng(SEED)
random.seed(SEED)

ACGT = np.frombuffer(b"ACGT", dtype=np.uint8)


def read_fasta(path):
    """Return {name: uint8 array of ASCII bases}, upper cased."""
    seqs, name, parts = {}, None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = np.frombuffer("".join(parts).upper().encode(), dtype=np.uint8)
                name = line[1:].split()[0]
                parts = []
            else:
                parts.append(line.strip())
    if name is not None:
        seqs[name] = np.frombuffer("".join(parts).upper().encode(), dtype=np.uint8)
    return seqs


def pick_sites(seq, n, spacing, rng):
    """n positions at least `spacing` apart, away from N runs and the ends."""
    margin = FRAG_MEAN * 2
    chosen, tries = [], 0
    taken = np.zeros(len(seq), dtype=bool)
    while len(chosen) < n and tries < n * 200:
        tries += 1
        p = int(rng.integers(margin, len(seq) - margin))
        lo, hi = max(0, p - spacing), min(len(seq), p + spacing)
        if taken[lo:hi].any():
            continue
        window = seq[p - MAX_INDEL_LEN - 1:p + MAX_INDEL_LEN + 1]
        if (window == ord("N")).any():
            continue
        chosen.append(p)
        taken[lo:hi] = True
    return sorted(chosen)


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
        sites = pick_sites(seq, n_snv + n_indel, MIN_SPACING, rng)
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


def write_truth_vcf(truth, seqs, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    order = {c: i for i, c in enumerate(seqs)}
    truth = sorted(truth, key=lambda r: (order[r[0]], r[1]))
    with open(path, "w") as fh:
        fh.write("##fileformat=VCFv4.2\n")
        for chrom, seq in seqs.items():
            fh.write(f"##contig=<ID={chrom},length={len(seq)}>\n")
        fh.write('##INFO=<ID=KIND,Number=1,Type=String,Description="Planted variant class">\n')
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for chrom, pos, ref, alt, kind in truth:
            fh.write(f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t.\tPASS\tKIND={kind}\n")
    return len(truth)


def revcomp(block):
    """Reverse complement a (n, L) uint8 array of ASCII bases."""
    table = np.arange(256, dtype=np.uint8)
    for a, b in zip(b"ACGTN", b"TGCAN"):
        table[a] = b
    return table[block[:, ::-1]]


def simulate(altered, out1, out2, rng):
    """
    Draw fragments uniformly across the altered genome and emit read pairs.

    Errors are introduced per base with a probability matching the quality
    score assigned to that position, so the quality string is honest rather
    than decorative: a base reported at Q30 really was corrupted one time in a
    thousand.
    """
    quals = np.linspace(QUAL_START, QUAL_END, READ_LEN)
    err_p = 10.0 ** (-quals / 10.0)
    qual_line = "".join(chr(int(round(q)) + 33) for q in quals)

    # substitution lookup: for each base, the three others
    alt_table = np.zeros((256, 3), dtype=np.uint8)
    for b in b"ACGT":
        alt_table[b] = np.array([x for x in ACGT if x != b], dtype=np.uint8)
    alt_table[ord("N")] = np.frombuffer(b"NNN", dtype=np.uint8)

    names = list(altered)
    lengths = np.array([len(altered[c]) for c in names], dtype=np.float64)
    weights = lengths / lengths.sum()
    total_pairs = int(lengths.sum() * DEPTH / (2 * READ_LEN))

    def corrupt(block):
        hit = rng.random(block.shape) < err_p[None, :]
        if not hit.any():
            return block
        idx = rng.integers(0, 3, size=int(hit.sum()))
        out = block.copy()
        out[hit] = alt_table[block[hit], idx]
        return out

    written = 0
    with gzip.open(out1, "wb", compresslevel=1) as f1, \
         gzip.open(out2, "wb", compresslevel=1) as f2:
        while written < total_pairs:
            n = min(CHUNK, total_pairs - written)
            counts = rng.multinomial(n, weights)
            buf1, buf2 = [], []
            for chrom, k in zip(names, counts):
                if k == 0:
                    continue
                seq = altered[chrom]
                frag = rng.normal(FRAG_MEAN, FRAG_SD, k).astype(np.int64)
                np.clip(frag, READ_LEN + 20, FRAG_MEAN * 2, out=frag)
                start = rng.integers(0, len(seq) - frag.max() - 1, size=k)

                off = np.arange(READ_LEN)
                r1 = seq[start[:, None] + off[None, :]]
                r2_start = start + frag - READ_LEN
                r2 = revcomp(seq[r2_start[:, None] + off[None, :]])

                r1, r2 = corrupt(r1), corrupt(r2)
                for i in range(k):
                    name = f"sim{written + i}_{chrom}"
                    buf1.append(f"@{name}/1\n{r1[i].tobytes().decode()}\n+\n{qual_line}\n")
                    buf2.append(f"@{name}/2\n{r2[i].tobytes().decode()}\n+\n{qual_line}\n")
            f1.write("".join(buf1).encode())
            f2.write("".join(buf2).encode())
            written += n
            print(f"  {written:>9,} / {total_pairs:,} read pairs", end="\r", flush=True)
    print()
    return written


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
    pairs = simulate(altered, OUT_DIR / "sim_R1.fastq.gz", OUT_DIR / "sim_R2.fastq.gz", rng)
    print(f"  {pairs:,} pairs written to {OUT_DIR}")


if __name__ == "__main__":
    main()
