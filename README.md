# Yeast RNA-seq and WGS: from FASTQ to counts and variants

Two short pipelines over *Saccharomyces cerevisiae*, written to cover the
stages that sit below a typical analysis: read trimming, alignment to a
reference, and the step that turns alignments into something countable.

The RNA arm takes raw reads to a gene count matrix. The DNA arm takes raw
reads to a filtered VCF. Both run on a laptop in a few minutes, because the
yeast genome is 12 Mb rather than 3 Gb.

## What each arm does

| | RNA arm | DNA arm |
|:--|:--|:--|
| trimming | fastp | fastp |
| alignment | HISAT2, splice-aware | BWA-MEM |
| post-processing | sort, index | fixmate, sort, markdup |
| quantification | featureCounts | bcftools mpileup and call |
| analysis | DESeq2 | |
| output | tested gene list | filtered VCF |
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

### Differential expression

DESeq2 rather than a t-test per gene, because counts are not normal and a
gene's variance depends on its mean. DESeq2 models counts as negative
binomial, estimates each gene's dispersion, then shrinks those estimates
toward a fitted trend. With three replicates a per-gene variance estimate is
far too noisy on its own; borrowing strength across thousands of genes is what
makes the test usable at this sample size.

Genes with fewer than 10 reads in at least 3 samples are dropped first, which
leaves 5,473 of 7,127. Of those, 2,026 are significant at an adjusted p below
0.05, 1,234 down and 792 up, and 358 move by more than twofold.

Thirty-seven percent of the transcriptome moving looks implausible until you
remember what was deleted. `SNF2` is the ATPase of the SWI/SNF chromatin
remodelling complex, so losing it changes the accessibility of promoters
across the genome. The replicate study this data comes from reports the same
scale of response.

**The deleted gene ranks first.** `SNF2` has a shrunken log2 fold change of
-5.87 at an adjusted p of 1.6e-15, and it is the single most depleted gene of
all 5,473 tested. Not merely significant: rank 1 by effect size. The first
principal component of the variance-stabilised counts carries 97% of the
variance and separates the two groups cleanly.

![PCA and volcano plot](figures/03_de_pca_and_volcano.png)

Fold changes are shrunk before ranking, because the raw log2 fold change of a
low-count gene is wildly overestimated. The script prefers `apeglm` and falls
back to DESeq2's normal prior when it is not installed, reporting which it
used; the numbers above are from the normal prior.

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
1.9%, and carries 22% of the calls under either calling: more than a tenfold
enrichment that survives the ploidy correction.

This was first put down to mismapping, on the reasoning that chromosome I is
small and largely subtelomeric and that yeast subtelomeres are dense with
repeated gene families. That explanation is wrong, and the section below
replaces it.

![Allele fractions and the chromosome I enrichment](figures/02_dna_ploidy_and_mapping.png)

## Benchmark: what the DNA arm actually gets right

The RNA arm has a positive control, the deleted gene that must vanish and
does. The DNA arm had none: it produced 226 variants with no way to say
whether they were correct. A variant list nobody can check is not evidence
that a caller works.

The fix is to build data whose answer is known. `scripts/06_simulate_truth_set.py`
plants 2,198 variants into the reference at recorded positions, 1,998 single
base substitutions and 200 insertions and deletions of 1 to 10 bases, then
simulates 1.8 million read pairs at 30x from the altered genome. Chromosome I
and the mitochondrial genome are deliberately left untouched, so any call
there is a false positive by construction.

The reads then go through the DNA arm with nothing changed. `03_dna_align_call.sh`
takes the sample name and paths from the environment, so the benchmark runs
the same code as the real sample rather than a copy of it.

| filter | class | recall | precision |
|:--|:--|--:|--:|
| none | SNV | 97.90% | 99.90% |
| none | indel | 95.50% | 100.00% |
| none | all | 97.68% | 99.91% |
| QUAL 30, DP 10 | SNV | 97.05% | 100.00% |
| QUAL 30, DP 10 | indel | 95.00% | 100.00% |
| QUAL 30, DP 10 | all | **96.86%** | **100.00%** |

Indels are recovered a little less often than substitutions, which is
expected: an indel has to survive alignment before it can be called, and reads
spanning one carry a gap the aligner may place slightly differently.

**The filter costs more than it gains here.** It removes 2 false positives and
18 true ones. On this data the conventional `QUAL>=30 && INFO/DP>=10` is
stricter than it needs to be, and that is worth knowing: on the real sample the
same filter removed 54% of calls, which cannot be read as removing 54% noise.
The thresholds stay as they are, because they are the conventional starting
point and the benchmark is what tells you the price.

**What the benchmark does not say.** The simulator models uniform coverage, a
fragment length distribution, and a per base error rate that worsens along the
read in step with the quality string it writes. It does not model PCR
duplicates, GC bias, adapter contamination, instrument specific error
patterns, or any divergence between sample and reference beyond the planted
sites. These numbers are therefore a ceiling on accuracy, not a prediction of
accuracy on real data.

Comparing two VCFs is not a text diff, because the same indel can be written
more than one way. Both files are passed through `bcftools norm` to left align
indels and split multiallelic records before `bcftools isec` intersects them.

## The chromosome I enrichment, resolved

The benchmark above refuted the explanation this README first gave. Three
further steps, each cheap and each ruling something out, replace it.

**Where the calls sit.** The 49 calls on chromosome I are not spread across it
and are not at the telomeres. Binned, they form two spikes. Checking the
annotation at those coordinates names them: 35 calls inside `FLO9` at 24 kb
and 7 inside `FLO1` at 203 kb, which is 42 of the 49.

`FLO1`, `FLO5`, `FLO9` and `FLO10` are the four flocculin genes. They are long,
internally repetitive, similar to one another, and among the most variable
genes in the yeast genome, differing between strains in both sequence and
tandem repeat copy number. Two of the four sit on chromosome I, which is the
smallest chromosome. That is the whole of the enrichment:

| | share of genome | share of calls |
|:--|--:|--:|
| the four FLO genes | 0.13% | 18.6% |
| chromosome I, all calls | 1.9% | 21.7% |
| chromosome I, FLO genes excluded | 1.9% | 3.1% |

Take out two genes and an elevenfold enrichment becomes 1.6 fold. The
enrichment was never a property of chromosome I.

**Whether those calls are real.** A repeat-rich gene attracting reads from its
paralogs would show it in the allele fraction: reads from two sources mixing at
one locus give intermediate fractions, around 0.5. The `FLO9` calls have a
median allele fraction of 0.94 with a median QUAL of 228. Nearly every read
carries the alternative allele, so these are genuine differences between this
strain's `FLO9` and the reference copy, not reads arriving from elsewhere. They
do sit slightly below the 1.00 median of every other call, which is consistent
with a small paralogous contribution on top of real divergence, and the depth
there is 51x against a genome median of 31x, so the locus is carrying more
sequence than one clean copy.

**Whether subtelomeric divergence could have done it.** Tested directly by
`scripts/08_simulate_divergence.py`, which plants dense divergence in the 25 kb
at both ends of every chromosome, and separately adds a 3% diverged extra copy
of `FLO9` that exists in the sample and not in the reference.

Dense subtelomeric divergence produced no false calls at all. It produced
missing ones: 76.2% of planted subtelomeric variants were recovered against
97.7% of background variants. Divergence in repeat-rich regions costs
sensitivity, it does not manufacture variants.

The diverged extra copy reproduced the depth signature closely, 51.3x against
29.8x in a control region where the real locus shows 51x against 31x. It
produced 17 candidate calls, every one of which failed the QUAL 30 filter,
because a 50/50 mixture of two sequences is exactly what a haploid model
cannot call confidently. That is the signature the real `FLO9` calls do not
have.

![The chromosome I investigation](figures/04_chromosome1_investigation.png)

**What this leaves.** The calls on `FLO9` and `FLO1` look like real sequence
divergence in a gene family known to vary between strains, sitting on the
smallest chromosome. They are reported, and so is the raised depth, because a
variant list from a repeat-rich gene deserves the caveat either way. What is
no longer claimed is that they are a mapping artefact.

## Limits

**One organism, small genome.** Every runtime here is a yeast runtime. The
commands transfer to a human genome; the resource requirements do not.

**No functional interpretation.** The RNA arm produces a tested gene list and
stops. What those 2,026 genes do is not asked here, and the obvious next step
is not as simple as it looks: with 37% of the tested transcriptome moving, an
overrepresentation test against a genome background will return almost every
category as significant, because the foreground is a third of the background.
A rank based method such as GSEA, or a restriction to the 358 genes past
twofold, is the form that question has to take, and neither is done here. The
variants are likewise unannotated: there is no VEP or SnpEff step, so the VCF
says where the variants are and not what they hit.

**Accuracy is measured on simulated data, not on this strain.** The benchmark
above gives 96.86% recall at 100% precision, but on reads generated from the
reference with known changes planted in. There is no gold standard callset for
this strain, so the numbers describe the pipeline under favourable conditions
rather than its performance on the real sample. A measurement with a stated
scope beats no measurement, and its scope is stated.

**Filters are conventional, not tuned.** `QUAL>=30` and `DP>=10` are starting
thresholds, kept as they are. The benchmark prices them: on simulated data
they remove 2 false calls and 18 true ones. On the real sample they remove 54%
of raw calls, and what that 54% consists of is still unknown.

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
  05_differential_expression.R DESeq2, snf2 against wild type
  ngs_sim.py                   shared pieces of the two simulators
  06_simulate_truth_set.py     plant variants, simulate reads
  07_benchmark_calls.sh        normalise, intersect, score
  08_simulate_divergence.py    subtelomeric divergence and a diverged paralog
  09_divergence_figure.py      the chromosome I figure and table
results/
  rna_gene_counts.tsv          7,127 genes x 6 samples
  rna_qc_summary.tsv           per-sample trimming, alignment, assignment
  rna_controls.tsv             SNF2 and ACT1
  rna_differential_expression.tsv   5,473 genes tested
  rna_de_top25.tsv             the strongest 25
  dna_variant_summary.tsv      diploid against haploid calling
  yGR1645.filtered.vcf.gz      default diploid calling
  yGR1645.haploid.filtered.vcf.gz
  benchmark_truth.vcf          answer key for the accuracy benchmark
  benchmark_metrics.tsv        recall and precision by class
  benchmark_mismapping.tsv     reads landing on the wrong contig
  divergence_truth.vcf         answer key for the divergence test
  chromosome1_investigation.tsv   the numbers behind figure 04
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
- Love M.I., Huber W., Anders S. Moderated estimation of fold change and
  dispersion for RNA-seq data with DESeq2. *Genome Biology* 15, 2014.
- Kim D., Langmead B., Salzberg S.L. HISAT: a fast spliced aligner with low
  memory requirements. *Nature Methods* 12, 2015.
- Li H., Durbin R. Fast and accurate short read alignment with
  Burrows-Wheeler transform. *Bioinformatics* 25(14), 2009.
- Danecek P. *et al.* Twelve years of SAMtools and BCFtools. *GigaScience*
  10(2), 2021.
- Liao Y., Smyth G.K., Shi W. featureCounts: an efficient general purpose
  program for assigning sequence reads to genomic features. *Bioinformatics*
  30(7), 2014.
