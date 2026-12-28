#!/usr/bin/env bash
# Fetch the reference and the raw reads, then build the alignment indexes.
#
# ENA serves FASTQ over plain HTTPS, so no SRA toolkit is needed. Downloads
# are verified against the byte count ENA reports and against gzip integrity,
# and retried if either check fails. Transfers of this size are interrupted
# often enough that the check is not optional: several files in the first run
# of this script arrived truncated but with a plausible size.
set -euo pipefail

BASE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
REF="$BASE/ref"
ENA="https://www.ebi.ac.uk/ena/portal/api/filereport"
ENSEMBL="https://ftp.ensembl.org/pub/release-116"
mkdir -p "$REF" "$BASE/data/rna" "$BASE/data/dna"

fetch_verified () {   # $1 url  $2 out  $3 expected bytes
    local url="$1" out="$2" exp="$3" got
    for try in 1 2 3 4 5; do
        rm -f "$out"
        curl -sS --retry 6 --retry-delay 2 --retry-all-errors -m 600 -o "$out" "$url" || true
        got=$(stat -c%s "$out" 2>/dev/null || echo 0)
        if [ "$got" = "$exp" ] && gzip -t "$out" 2>/dev/null; then
            echo "  $(basename "$out") ok ($got bytes)"
            return 0
        fi
        echo "  $(basename "$out") attempt $try: $got of $exp, retrying"
    done
    echo "  FAILED: $(basename "$out")" >&2
    return 1
}

ena_field () {        # $1 accession  $2 field
    curl -sS -m 60 "$ENA?accession=$1&result=read_run&fields=$2&format=tsv" \
        | tail -1 | cut -f2 | tr -d '\r'
}

# ---------------------------------------------------------------- reference
echo "== reference: S. cerevisiae R64-1-1, Ensembl release 116"
cd "$REF"
curl -sS -m 300 -O "$ENSEMBL/fasta/saccharomyces_cerevisiae/dna/Saccharomyces_cerevisiae.R64-1-1.dna.toplevel.fa.gz"
curl -sS -m 300 -O "$ENSEMBL/gtf/saccharomyces_cerevisiae/Saccharomyces_cerevisiae.R64-1-1.63.gtf.gz"
gunzip -kf Saccharomyces_cerevisiae.R64-1-1.dna.toplevel.fa.gz
FA="$REF/Saccharomyces_cerevisiae.R64-1-1.dna.toplevel.fa"
samtools faidx "$FA"

# Both indexes take seconds on a 12 Mb genome. The same two commands on a
# human genome would need roughly 160 GB of RAM for HISAT2, which is why
# prebuilt human indexes are distributed and this one is not.
echo "== indexes"
hisat2-build -p "${THREADS:-2}" "$FA" "$REF/hisat2_R64" > /dev/null
bwa index -p "$REF/bwa_R64" "$FA" 2>/dev/null

# ------------------------------------------------------------------ RNA-seq
# PRJEB5348, Gierlinski/Schurch: 48 wild-type and 48 snf2 deletion replicates
# of S. cerevisiae, each sequenced over seven lanes. Three biological
# replicates per condition are taken here, one lane each.
echo "== RNA-seq reads (PRJEB5348)"
cd "$BASE/data/rna"
while IFS=$'\t' read -r SAMPLE COND RUN; do
    [ "$SAMPLE" = "sample" ] && continue
    fetch_verified "https://$(ena_field "$RUN" fastq_ftp)" \
                   "$SAMPLE.fastq.gz" "$(ena_field "$RUN" fastq_bytes)"
done < "$BASE/config/samples_rna.tsv"

# --------------------------------------------------------------- whole genome
# PRJNA257354, an S288C-derived laboratory strain. 1.03 M read pairs over a
# 12 Mb genome is about 35x, which is ample for calling small variants.
echo "== WGS reads (PRJNA257354)"
cd "$BASE/data/dna"
RUN=SRR1972547
URLS=$(ena_field "$RUN" fastq_ftp)
BYTES=$(ena_field "$RUN" fastq_bytes)
i=1
for U in ${URLS//;/ }; do
    fetch_verified "https://$U" "yGR1645_${i}.fastq.gz" "$(echo "$BYTES" | cut -d';' -f$i)"
    i=$((i + 1))
done

echo "done"
