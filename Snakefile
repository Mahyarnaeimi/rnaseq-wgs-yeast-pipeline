# Yeast RNA-seq and WGS pipelines, from FASTQ to gene counts and to a VCF.
#
# The shell scripts in scripts/ run the same steps top to bottom and are the
# easier thing to read first. This file expresses the same work as rules with
# declared inputs and outputs, so Snakemake can resolve the order itself, run
# independent samples in parallel, and resume after a failure without redoing
# finished steps.
#
#   snakemake -n                 what would run
#   snakemake --cores 4          run it
#   snakemake --dag | dot -Tpng  draw the graph

import csv

configfile: "config/config.yaml"

HT2_EXT = [".1.ht2", ".2.ht2", ".3.ht2", ".4.ht2",
           ".5.ht2", ".6.ht2", ".7.ht2", ".8.ht2"]
BWA_EXT = [".amb", ".ann", ".bwt", ".pac", ".sa"]

REF_FA  = f"ref/{config['reference']['fasta']}"
REF_GTF = f"ref/{config['reference']['gtf']}"

with open("config/samples_rna.tsv") as fh:
    RNA = {r["sample"]: r for r in csv.DictReader(fh, delimiter="\t")}
with open("config/samples_dna.tsv") as fh:
    DNA = {r["sample"]: r for r in csv.DictReader(fh, delimiter="\t")}


rule all:
    input:
        "results/rna_gene_counts.tsv",
        "results/rna_qc_summary.tsv",
        "results/rna_controls.tsv",
        "results/dna_variant_summary.tsv",
        expand("results/{s}.filtered.vcf.gz", s=DNA),
        expand("results/{s}.haploid.filtered.vcf.gz", s=DNA),
        "figures/01_rna_qc_and_control.png",
        "figures/02_dna_ploidy_and_mapping.png",
        "results/rna_differential_expression.tsv",
        "figures/03_de_pca_and_volcano.png"


# --------------------------------------------------------------- references
rule hisat2_index:
    input: REF_FA
    output: multiext("ref/hisat2_R64", *HT2_EXT)
    threads: 2
    shell: "hisat2-build -p {threads} {input} ref/hisat2_R64 > /dev/null"


rule bwa_index:
    input: REF_FA
    output: multiext("ref/bwa_R64", *BWA_EXT)
    shell: "bwa index -p ref/bwa_R64 {input} 2> /dev/null"


rule faidx:
    input: REF_FA
    output: REF_FA + ".fai"
    shell: "samtools faidx {input}"


# ------------------------------------------------------------------ RNA arm
rule rna_trim:
    input: "data/rna/{sample}.fastq.gz"
    output:
        fq="work/rna/trimmed/{sample}.fastq.gz",
        json="work/rna/qc/{sample}.fastp.json",
        html="work/rna/qc/{sample}.fastp.html"
    log: "work/rna/logs/{sample}.fastp.log"
    threads: 2
    shell:
        "fastp -i {input} -o {output.fq} "
        "--cut_front --cut_tail --cut_mean_quality 20 --length_required 30 "
        "--json {output.json} --html {output.html} --thread {threads} 2> {log}"


rule rna_align:
    # Splice-aware alignment, piped straight into a coordinate sort so that no
    # intermediate SAM is written.
    input:
        fq="work/rna/trimmed/{sample}.fastq.gz",
        idx=rules.hisat2_index.output
    output:
        bam="work/rna/bam/{sample}.bam",
        bai="work/rna/bam/{sample}.bam.bai",
        summary="work/rna/logs/{sample}.hisat2.txt"
    log: "work/rna/logs/{sample}.hisat2.stderr"
    threads: 2
    shell:
        "hisat2 -p {threads} -x ref/hisat2_R64 -U {input.fq} "
        "--new-summary --summary-file {output.summary} 2> {log} "
        "| samtools sort -@ {threads} -o {output.bam} - && "
        "samtools index {output.bam}"


rule rna_count:
    input:
        bams=expand("work/rna/bam/{s}.bam", s=RNA),
        gtf=REF_GTF
    output:
        counts="results/rna_gene_counts.tsv",
        summary="results/rna_gene_counts.tsv.summary"
    log: "work/rna/logs/featurecounts.log"
    threads: 2
    shell:
        "featureCounts -a {input.gtf} -t exon -g gene_id -T {threads} "
        "-o {output.counts} {input.bams} 2> {log}"


# ------------------------------------------------------------------ DNA arm
rule dna_trim:
    input:
        r1="data/dna/{sample}_1.fastq.gz",
        r2="data/dna/{sample}_2.fastq.gz"
    output:
        r1="work/dna/trimmed/{sample}_1.fastq.gz",
        r2="work/dna/trimmed/{sample}_2.fastq.gz",
        json="work/dna/qc/{sample}.fastp.json",
        html="work/dna/qc/{sample}.fastp.html"
    log: "work/dna/logs/{sample}.fastp.log"
    threads: 2
    shell:
        "fastp -i {input.r1} -I {input.r2} -o {output.r1} -O {output.r2} "
        "--cut_front --cut_tail --cut_mean_quality 20 --length_required 30 "
        "--detect_adapter_for_pe --json {output.json} --html {output.html} "
        "--thread {threads} 2> {log}"


rule dna_align:
    # Name sort rather than coordinate sort, because fixmate needs mates
    # adjacent. The read group is required by most downstream callers.
    input:
        r1="work/dna/trimmed/{sample}_1.fastq.gz",
        r2="work/dna/trimmed/{sample}_2.fastq.gz",
        idx=rules.bwa_index.output
    output: temp("work/dna/bam/{sample}.namesort.bam")
    log: "work/dna/logs/{sample}.bwa.log"
    threads: 2
    shell:
        r"bwa mem -t {threads} "
        r"-R '@RG\tID:{wildcards.sample}\tSM:{wildcards.sample}\tPL:ILLUMINA\tLB:{wildcards.sample}' "
        r"ref/bwa_R64 {input.r1} {input.r2} 2> {log} "
        r"| samtools sort -n -@ {threads} -o {output} -"


rule dna_markdup:
    input: rules.dna_align.output
    output:
        bam="work/dna/bam/{sample}.bam",
        bai="work/dna/bam/{sample}.bam.bai",
        stats="work/dna/logs/{sample}.markdup.txt"
    threads: 2
    shell:
        "samtools fixmate -m -@ {threads} {input} - "
        "| samtools sort -@ {threads} -o work/dna/bam/{wildcards.sample}.possort.bam - && "
        "samtools markdup -@ {threads} -s "
        "work/dna/bam/{wildcards.sample}.possort.bam {output.bam} 2> {output.stats} && "
        "samtools index {output.bam} && "
        "rm -f work/dna/bam/{wildcards.sample}.possort.bam"


rule dna_call:
    # ploidy is a wildcard so the same rule produces both the default diploid
    # call and the haploid one the organism actually requires. The comparison
    # between them is the point; see the README.
    input:
        bam="work/dna/bam/{sample}.bam",
        fa=REF_FA,
        fai=REF_FA + ".fai"
    output: "work/dna/{sample}.{ploidy}.raw.vcf.gz"
    log: "work/dna/logs/{sample}.{ploidy}.mpileup.log"
    threads: 2
    params:
        flag=lambda w: "" if w.ploidy == "diploid" else "--ploidy 1"
    shell:
        "bcftools mpileup -f {input.fa} -a AD,DP --threads {threads} "
        "-q 20 -Q 20 {input.bam} 2> {log} "
        "| bcftools call -mv {params.flag} --threads {threads} -Oz -o {output} && "
        "bcftools index {output}"


rule dna_filter:
    # Conventional starting thresholds, not tuned ones. What the filter
    # removes is reported rather than assumed.
    input: "work/dna/{sample}.{ploidy}.raw.vcf.gz"
    output: "results/{sample}.{ploidy}.filtered.vcf.gz"
    shell:
        "bcftools filter -i 'QUAL>=30 && INFO/DP>=10' -Oz -o {output} {input} && "
        "bcftools index {output} && "
        "bcftools stats {output} > results/{wildcards.sample}.{wildcards.ploidy}.stats.txt"


rule rename_diploid:
    # The summary script and the README refer to the diploid VCF without a
    # ploidy tag, since it is the default calling.
    input: "results/{sample}.diploid.filtered.vcf.gz"
    output: "results/{sample}.filtered.vcf.gz"
    shell:
        "cp {input} {output} && bcftools index -f {output} && "
        "cp results/{wildcards.sample}.diploid.stats.txt "
        "results/{wildcards.sample}.filtered.stats.txt"


rule differential_expression:
    # Counts to a tested gene list. Kept separate from rna_count because it is
    # the only step that needs R, and because the count matrix is the natural
    # handover point between the pipeline and an analysis.
    input: "results/rna_gene_counts.tsv"
    output:
        tsv="results/rna_differential_expression.tsv",
        top="results/rna_de_top25.tsv",
        fig="figures/03_de_pca_and_volcano.png"
    log: "work/rna/logs/deseq2.log"
    shell: "Rscript scripts/05_differential_expression.R > {log} 2>&1"


# ----------------------------------------------------------------- summary
rule summarise:
    input:
        counts="results/rna_gene_counts.tsv",
        dip=expand("results/{s}.filtered.vcf.gz", s=DNA),
        hap=expand("results/{s}.haploid.filtered.vcf.gz", s=DNA)
    output:
        "results/rna_qc_summary.tsv",
        "results/rna_controls.tsv",
        "results/dna_variant_summary.tsv",
        "figures/01_rna_qc_and_control.png",
        "figures/02_dna_ploidy_and_mapping.png"
    shell: "python3 scripts/04_summarise.py"
