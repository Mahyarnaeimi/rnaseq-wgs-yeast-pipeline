#!/usr/bin/env bash
# RNA arm: FASTQ -> trimmed FASTQ -> BAM -> gene counts
# Layer 1 (fastp, HISAT2, samtools) and layer 2 (featureCounts).
set -euo pipefail

BASE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
REF="$BASE/ref"
IN="$BASE/data/rna"
WORK="$BASE/work/rna"
RES="$BASE/results"
THREADS="${THREADS:-2}"

mkdir -p "$WORK/trimmed" "$WORK/bam" "$WORK/qc" "$WORK/logs" "$RES"

SAMPLES=$(tail -n +2 "$BASE/config/samples_rna.tsv" | cut -f1)

for S in $SAMPLES; do
    echo "== $S"

    # Layer 1a: quality control and adapter trimming.
    # Reads below q20 over a 4-base sliding window are cut; reads under 30 bp
    # are dropped. fastp writes a JSON report that the summary step reads.
    fastp \
        -i "$IN/$S.fastq.gz" \
        -o "$WORK/trimmed/$S.fastq.gz" \
        --cut_front --cut_tail --cut_mean_quality 20 \
        --length_required 30 \
        --json "$WORK/qc/$S.fastp.json" \
        --html "$WORK/qc/$S.fastp.html" \
        --thread "$THREADS" \
        2> "$WORK/logs/$S.fastp.log"

    # Layer 1b: splice-aware alignment to the genome, then coordinate sort.
    # HISAT2 is used rather than STAR because its memory footprint is about
    # 4 GB for a human genome and a fraction of that here, so the same script
    # runs on a laptop. Piping straight into samtools sort avoids writing an
    # intermediate SAM, which for these samples would be several GB.
    hisat2 \
        -p "$THREADS" \
        -x "$REF/hisat2_R64" \
        -U "$WORK/trimmed/$S.fastq.gz" \
        --new-summary --summary-file "$WORK/logs/$S.hisat2.txt" \
        2> "$WORK/logs/$S.hisat2.stderr" \
    | samtools sort -@ "$THREADS" -o "$WORK/bam/$S.bam" -

    samtools index "$WORK/bam/$S.bam"
    samtools flagstat "$WORK/bam/$S.bam" > "$WORK/logs/$S.flagstat.txt"
done

# Layer 2: assign aligned reads to genes.
# -t exon -g gene_id counts reads overlapping exons and groups them per gene.
# The library is unstranded single-end, so no -s or -p flag.
echo "== featureCounts"
BAMS=$(for S in $SAMPLES; do printf "%s " "$WORK/bam/$S.bam"; done)
featureCounts \
    -a "$REF/Saccharomyces_cerevisiae.R64-1-1.63.gtf.gz" \
    -t exon -g gene_id \
    -T "$THREADS" \
    -o "$RES/rna_gene_counts.tsv" \
    $BAMS \
    2> "$WORK/logs/featurecounts.log"

echo "done"
