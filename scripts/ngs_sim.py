"""
Shared pieces for the simulation benchmarks in scripts/06 and scripts/08.

Both scripts plant known changes into the reference and generate reads from
the altered sequence, so the reading, planting and read generation live here
rather than in two copies.
"""

import gzip

import numpy as np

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


def revcomp(block):
    """Reverse complement a (n, L) uint8 array of ASCII bases."""
    table = np.arange(256, dtype=np.uint8)
    for a, b in zip(b"ACGTN", b"TGCAN"):
        table[a] = b
    return table[block[:, ::-1]]


def pick_sites(seq, n, spacing, rng, margin, guard=0, forbid=None):
    """
    n positions at least `spacing` apart, away from N runs, chromosome ends and
    any (start, end) range listed in `forbid`.
    """
    chosen, tries = [], 0
    taken = np.zeros(len(seq), dtype=bool)
    if forbid:
        for a, b in forbid:
            taken[max(0, a):min(len(seq), b)] = True
    lo_bound, hi_bound = margin, len(seq) - margin
    if hi_bound <= lo_bound:
        return []
    while len(chosen) < n and tries < max(n * 200, 2000):
        tries += 1
        p = int(rng.integers(lo_bound, hi_bound))
        lo, hi = max(0, p - spacing), min(len(seq), p + spacing)
        if taken[lo:hi].any():
            continue
        if (seq[max(0, p - guard - 1):p + guard + 1] == ord("N")).any():
            continue
        chosen.append(p)
        taken[lo:hi] = True
    return sorted(chosen)


def write_truth_vcf(truth, seqs, path, order=None):
    """truth: list of (chrom, 1-based pos, ref, alt, kind)."""
    path.parent.mkdir(parents=True, exist_ok=True)
    rank = {c: i for i, c in enumerate(order or seqs)}
    rows = sorted(truth, key=lambda r: (rank.get(r[0], 1 << 30), r[1]))
    with open(path, "w") as fh:
        fh.write("##fileformat=VCFv4.2\n")
        for chrom, seq in seqs.items():
            fh.write(f"##contig=<ID={chrom},length={len(seq)}>\n")
        fh.write('##INFO=<ID=KIND,Number=1,Type=String,Description="Planted variant class">\n')
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for chrom, pos, ref, alt, kind in rows:
            fh.write(f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t.\tPASS\tKIND={kind}\n")
    return len(rows)


def simulate_reads(sources, out1, out2, rng, depth, read_len=100,
                   frag_mean=300, frag_sd=40, qual_start=35, qual_end=25,
                   chunk=100_000):
    """
    Draw fragments uniformly across `sources` and emit read pairs.

    `sources` is {name: sequence}. The name is written into each read
    identifier, so where a read actually came from can be recovered after
    alignment and mismapping counted rather than inferred.

    Errors are introduced per base with a probability matching the quality
    assigned to that position, so the quality string is honest: a base
    reported at Q30 really was corrupted one time in a thousand.
    """
    quals = np.linspace(qual_start, qual_end, read_len)
    err_p = 10.0 ** (-quals / 10.0)
    qual_line = "".join(chr(int(round(q)) + 33) for q in quals)

    alt_table = np.zeros((256, 3), dtype=np.uint8)
    for b in b"ACGT":
        alt_table[b] = np.array([x for x in ACGT if x != b], dtype=np.uint8)
    alt_table[ord("N")] = np.frombuffer(b"NNN", dtype=np.uint8)

    names = [n for n in sources if len(sources[n]) > frag_mean * 3]
    lengths = np.array([len(sources[n]) for n in names], dtype=np.float64)
    weights = lengths / lengths.sum()
    total_pairs = int(lengths.sum() * depth / (2 * read_len))

    def corrupt(block):
        hit = rng.random(block.shape) < err_p[None, :]
        if not hit.any():
            return block
        idx = rng.integers(0, 3, size=int(hit.sum()))
        out = block.copy()
        out[hit] = alt_table[block[hit], idx]
        return out

    written = 0
    off = np.arange(read_len)
    with gzip.open(out1, "wb", compresslevel=1) as f1, \
         gzip.open(out2, "wb", compresslevel=1) as f2:
        while written < total_pairs:
            n = min(chunk, total_pairs - written)
            counts = rng.multinomial(n, weights)
            buf1, buf2 = [], []
            for name, k in zip(names, counts):
                if k == 0:
                    continue
                seq = sources[name]
                frag = rng.normal(frag_mean, frag_sd, k).astype(np.int64)
                np.clip(frag, read_len + 20, frag_mean * 2, out=frag)
                start = rng.integers(0, len(seq) - frag.max() - 1, size=k)
                r1 = corrupt(seq[start[:, None] + off[None, :]])
                r2 = corrupt(revcomp(seq[(start + frag - read_len)[:, None] + off[None, :]]))
                for i in range(k):
                    tag = f"sim{written + i}_{name}"
                    buf1.append(f"@{tag}/1\n{r1[i].tobytes().decode()}\n+\n{qual_line}\n")
                    buf2.append(f"@{tag}/2\n{r2[i].tobytes().decode()}\n+\n{qual_line}\n")
            f1.write("".join(buf1).encode())
            f2.write("".join(buf2).encode())
            written += n
            print(f"  {written:>9,} / {total_pairs:,} read pairs", end="\r", flush=True)
    print()
    return written


def diverge(seq, rate, rng):
    """Return a copy of `seq` with `rate` of its bases substituted at random."""
    out = seq.copy()
    n = int(len(seq) * rate)
    pos = rng.choice(len(seq), size=n, replace=False)
    idx = rng.integers(0, 3, size=n)
    alt_table = np.zeros((256, 3), dtype=np.uint8)
    for b in b"ACGT":
        alt_table[b] = np.array([x for x in ACGT if x != b], dtype=np.uint8)
    alt_table[ord("N")] = np.frombuffer(b"NNN", dtype=np.uint8)
    out[pos] = alt_table[seq[pos], idx]
    return out, sorted(int(p) for p in pos)
