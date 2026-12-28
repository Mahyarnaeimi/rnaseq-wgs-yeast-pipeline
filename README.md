# Yeast RNA-seq and WGS: from FASTQ to counts and variants

Two short pipelines over *Saccharomyces cerevisiae*, written to cover the
stages that sit below a typical analysis: read trimming, alignment to a
reference, and the step that turns alignments into something countable.

The RNA arm takes raw reads to a gene count matrix. The DNA arm takes raw
reads to a filtered VCF. Both run on a laptop in a few minutes, because the
yeast genome is 12 Mb rather than 3 Gb.

This is the upstream half of my
[GDSC drug-response project](https://github.com/Mahyarnaeimi/GDSC-drug-response-prediction),
which starts from an expression matrix somebody else produced. Here that
matrix is produced instead.

## What each arm does

| | RNA arm | DNA arm |
|:--|:--|:--|
| trimming | fastp | fastp |
| alignment | HISAT2, splice-aware | BWA-MEM |
| post-processing | sort, index | fixmate, sort, markdup |
| quantification | featureCounts | bcftools mpileup and call |
| output | gene count matrix | filtered VCF |
| formats touched | FASTQ, SAM/BAM, GTF | FASTQ, SAM/BAM, VCF |

HISAT2 is used rather than STAR for a practical reason: its memory footprint
is about 4 GB on a human genome against STAR's 27 to 30 GB, so the same
commands scale from this repository to a real genome on ordinary hardware.
Building a human HISAT2 index is the exception and needs roughly 160 GB, which
is why prebuilt human indexes are distributed. On yeast the index builds in
six seconds.

## Running it

```bash
conda env create -f environment.yml && conda activate ngs-yeast

bash scripts/01_download.sh          # reference, reads, indexes
bash scripts/02_rna_align_count.sh   # RNA arm
bash scripts/03_dna_align_call.sh    # DNA arm
python3 scripts/04_summarise.py      # tables and figures
```

Or as a workflow, which resolves the order itself, runs independent samples in
parallel and resumes after a failure without redoing finished work:

```bash
snakemake -n              # what would run
snakemake --cores 4       # run it
```

The shell scripts and the `Snakefile` express the same steps. The scripts are
easier to read first; the workflow is what you would actually use on more than
a handful of samples.

Downloads are verified against the byte count ENA reports and against gzip
integrity, and retried when either check fails. That is not defensive
programming for its own sake: on the first run of this pipeline three of the
eight files arrived truncated, at plausible sizes, and would have been used
silently.

## Data

Nothing is redistributed here. `scripts/01_download.sh` fetches everything.

**Reference.** *S. cerevisiae* R64-1-1, Ensembl release 116. 16 chromosomes
plus the mitochondrion, 12,157,105 bases, 7,127 annotated genes.

**RNA-seq.** `PRJEB5348`, from Gierlinski and Schurch's replicate study:
48 wild-type and 48 `snf2` deletion cultures, each sequenced over seven lanes.
Three biological replicates per condition are used here, one lane each,
roughly 1.1 M reads per wild-type sample and 1.9 M per mutant.

**WGS.** `PRJNA257354`, one S288C-derived laboratory strain, 1.03 M read pairs
over a 12 Mb genome, about 33x mean depth.

## RNA arm results

| sample | condition | reads | kept after trim | aligned | unique | assigned to genes |
|:--|:--|--:|--:|--:|--:|--:|
| wt_sample1 | WT | 1,093,957 | 99.8% | 96.6% | 85.7% | 76.9% |
| wt_sample2 | WT | 1,078,049 | 99.8% | 96.6% | 85.7% | 76.8% |
| wt_sample3 | WT | 1,066,501 | 99.8% | 96.6% | 85.6% | 76.8% |
| mu_sample1 | snf2 | 1,885,330 | 99.8% | 97.4% | 89.4% | 78.5% |
| mu_sample2 | snf2 | 1,870,525 | 99.8% | 97.5% | 89.4% | 78.5% |
| mu_sample3 | snf2 | 1,853,031 | 99.8% | 97.5% | 89.5% | 78.5% |

The gap between "aligned" and "assigned to genes" is mostly multi-mapping
reads, which featureCounts discards by default: 290,000 to 370,000 per sample,
largely ribosomal and repeated loci.

### The pipeline is checked against a known answer

`SNF2` is deleted in the mutant strain, so its count should collapse. It does,
to zero:

| gene | WT mean | mutant mean | ratio |
|:--|--:|--:|--:|
| `SNF2` (YOR290C) | 169.0 CPM | 0.2 CPM | 0.001 |
| `ACT1` (YFL039C) | 2,570 CPM | 2,695 CPM | 1.05 |

Raw counts for `SNF2` are 148, 143 and 129 in the wild type against 0, 0 and 1
in the mutant, while the housekeeping control does not move. A single number
confirms the genome build, the annotation, the read assignment and the sample
labelling all at once. Any pipeline producing a count matrix should have a
control like this, and most published ones do not show theirs.

![RNA arm quality control and the SNF2 control](figures/01_rna_qc_and_control.png)

## DNA arm results, and a wrong default

`bcftools call` assumes diploid unless told otherwise. S288C laboratory strains
are haploid, so the default is wrong here. Rather than just fixing it, the two
callings are run and compared, because the difference shows what the wrong
assumption does.

| calling | records | SNPs | indels | on chromosome I |
|:--|--:|--:|--:|--:|
| diploid (default) | 347 | 261 | 86 | 23.1% |
| haploid (correct) | 226 | 166 | 60 | 21.7% |

The diploid calling emits 147 heterozygous genotypes. A haploid genome cannot
have any. Their allele fractions say what they are: a true heterozygous site
in a diploid sits near 0.5, and these have a median of 0.32 with the mode
between 0.2 and 0.3. They are not heterozygous sites. They are positions where
reads from more than one locus pile onto one, and the minority allele is the
mismapped fraction.

Setting `--ploidy 1` removes 121 of the 347 calls.

**What the fix does not remove.** Chromosome I is 230 kb of a 12.1 Mb genome,
1.9%, and carries 22% of the calls under either calling: more than a
tenfold enrichment that survives the ploidy correction. Yeast subtelomeres are dense
with repeated gene families, and chromosome I is small and almost all
subtelomere. Removing that would need a mappability mask or a blacklist of
problem regions, which this pipeline does not have. The enrichment is reported
rather than hidden, because a variant list from repeat-rich regions is the
most common way a clean-looking VCF misleads.

![Allele fractions and the chromosome I enrichment](figures/02_dna_ploidy_and_mapping.png)

## Limits

**One organism, small genome.** Every runtime here is a yeast runtime. The
commands transfer to a human genome; the resource requirements do not.

**No differential expression.** The RNA arm stops at the count matrix, which
is where this repository is aimed. DESeq2 or edgeR would be the next step.

**Variant calling is not validated against truth.** There is no benchmark
callset for this strain here, so precision and recall are unknown. The
chromosome I enrichment above is evidence that some calls are wrong, not a
measurement of how many.

**Filters are conventional, not tuned.** `QUAL>=30` and `DP>=10` are starting
thresholds. They remove 54% of raw calls, and nothing here establishes that
the 45% kept are right.

**One lane per replicate.** The source study sequenced each culture over seven
lanes. Using one keeps the download small at the cost of depth.

## Layout

```
Snakefile                      the two arms as a workflow
config/
  config.yaml                  reference and study parameters
  samples_rna.tsv              six RNA samples and their conditions
  samples_dna.tsv              the WGS sample
scripts/
  01_download.sh               reference, reads, indexes, with verification
  02_rna_align_count.sh        RNA arm
  03_dna_align_call.sh         DNA arm
  04_summarise.py              tables and figures
results/
  rna_gene_counts.tsv          7,127 genes x 6 samples
  rna_qc_summary.tsv           per-sample trimming, alignment, assignment
  rna_controls.tsv             SNF2 and ACT1
  dna_variant_summary.tsv      diploid against haploid calling
  yGR1645.filtered.vcf.gz      default diploid calling
  yGR1645.haploid.filtered.vcf.gz
figures/
environment.yml
```

`data/`, `ref/` and `work/` are not tracked; the download script rebuilds them.

## Sources

- Gierlinski M. *et al.* Statistical models for RNA-seq data derived from a
  two-condition 48-replicate experiment. *Bioinformatics* 31(22), 2015.
- Schurch N.J. *et al.* How many biological replicates are needed in an RNA-seq
  experiment and which differential expression tool should you use? *RNA*
  22(6), 2016.
- Kim D., Langmead B., Salzberg S.L. HISAT: a fast spliced aligner with low
  memory requirements. *Nature Methods* 12, 2015.
- Li H., Durbin R. Fast and accurate short read alignment with
  Burrows-Wheeler transform. *Bioinformatics* 25(14), 2009.
- Danecek P. *et al.* Twelve years of SAMtools and BCFtools. *GigaScience*
  10(2), 2021.
- Liao Y., Smyth G.K., Shi W. featureCounts: an efficient general purpose
  program for assigning sequence reads to genomic features. *Bioinformatics*
  30(7), 2014.
