#!/usr/bin/env bash
# DNA arm: paired FASTQ -> BAM -> VCF
#
# SAMPLE, IN_DIR, WORK_DIR and PLOIDY_FLAG can be overridden from the
# environment so the simulated benchmark in scripts/07 runs this exact code
# path rather than a copy of it. Defaults reproduce the real sample.
# Layer 1 (fastp, BWA-MEM, samtools) and layer 2 (bcftools variant calling).
set -euo pipefail

BASE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
REF="$BASE/ref"
IN="${IN_DIR:-$BASE/data/dna}"
WORK="${WORK_DIR:-$BASE/work/dna}"
RES="$BASE/results"
THREADS="${THREADS:-2}"
FA="$REF/Saccharomyces_cerevisiae.R64-1-1.dna.toplevel.fa"
S="${SAMPLE:-yGR1645}"

mkdir -p "$WORK/trimmed" "$WORK/bam" "$WORK/qc" "$WORK/logs" "$RES"

# Layer 1a: trim both mates together so that pairing is preserved.
echo "== fastp"
fastp \
    -i "$IN/${S}_1.fastq.gz" -I "$IN/${S}_2.fastq.gz" \
    -o "$WORK/trimmed/${S}_1.fastq.gz" -O "$WORK/trimmed/${S}_2.fastq.gz" \
    --cut_front --cut_tail --cut_mean_quality 20 \
    --length_required 30 \
    --detect_adapter_for_pe \
    --json "$WORK/qc/$S.fastp.json" \
    --html "$WORK/qc/$S.fastp.html" \
    --thread "$THREADS" \
    2> "$WORK/logs/$S.fastp.log"

# Layer 1b: align with BWA-MEM. Unlike the RNA arm this aligner is not
# splice-aware, which is correct here: genomic reads have no introns to span.
# The read group is set because downstream callers and GATK-style tools
# require one, and because it records which sample a read came from.
echo "== bwa mem"
bwa mem -t "$THREADS" \
    -R "@RG\tID:$S\tSM:$S\tPL:ILLUMINA\tLB:$S" \
    "$REF/bwa_R64" \
    "$WORK/trimmed/${S}_1.fastq.gz" "$WORK/trimmed/${S}_2.fastq.gz" \
    2> "$WORK/logs/$S.bwa.log" \
| samtools sort -n -@ "$THREADS" -o "$WORK/bam/$S.namesort.bam" -

# Layer 1c: mark PCR and optical duplicates. This needs the name-sorted BAM
# above so that mates sit together, then fixmate to add the mate score tags
# markdup relies on, then a coordinate sort.
echo "== fixmate, sort, markdup"
samtools fixmate -m -@ "$THREADS" "$WORK/bam/$S.namesort.bam" "$WORK/bam/$S.fixmate.bam"
samtools sort -@ "$THREADS" -o "$WORK/bam/$S.possort.bam" "$WORK/bam/$S.fixmate.bam"
samtools markdup -@ "$THREADS" -s \
    "$WORK/bam/$S.possort.bam" "$WORK/bam/$S.bam" \
    2> "$WORK/logs/$S.markdup.txt"
samtools index "$WORK/bam/$S.bam"
samtools flagstat "$WORK/bam/$S.bam" > "$WORK/logs/$S.flagstat.txt"
samtools coverage "$WORK/bam/$S.bam" > "$WORK/logs/$S.coverage.txt"
rm -f "$WORK/bam/$S.namesort.bam" "$WORK/bam/$S.fixmate.bam" "$WORK/bam/$S.possort.bam"

# Layer 2: call variants against the reference.
# mpileup gathers the per-base evidence, call -mv emits only variant sites.
# Duplicates are skipped by default. -a AD,DP keeps the per-allele depths that
# the filter below needs.
echo "== bcftools mpileup and call"
bcftools mpileup \
    -f "$FA" \
    -a AD,DP \
    --threads "$THREADS" \
    -q 20 -Q 20 \
    "$WORK/bam/$S.bam" \
    2> "$WORK/logs/$S.mpileup.log" \
| bcftools call -mv ${PLOIDY_FLAG:-} --threads "$THREADS" -Oz -o "$WORK/$S.raw.vcf.gz"
bcftools index "$WORK/$S.raw.vcf.gz"

# A minimum depth of 10 and quality of 30 removes most of what a caller emits
# from thin or noisy evidence. These are conventional starting thresholds, not
# tuned ones, and the effect of the filter is reported below.
echo "== filter"
bcftools filter \
    -i 'QUAL>=30 && INFO/DP>=10' \
    -Oz -o "$RES/${S}.filtered.vcf.gz" \
    "$WORK/$S.raw.vcf.gz"
bcftools index "$RES/${S}.filtered.vcf.gz"

bcftools stats "$WORK/$S.raw.vcf.gz"        > "$WORK/logs/$S.raw.stats.txt"
bcftools stats "$RES/${S}.filtered.vcf.gz"  > "$RES/${S}.filtered.stats.txt"

echo "done"
