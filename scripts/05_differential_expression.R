#!/usr/bin/env Rscript
# Differential expression on the featureCounts matrix: snf2 deletion vs wild
# type, three biological replicates each.
#
# DESeq2 rather than a t-test per gene because RNA-seq counts are not normal
# and the variance of a gene depends on its mean. DESeq2 models counts as
# negative binomial, estimates each gene's dispersion, then shrinks those
# estimates toward a fitted mean-dispersion trend. With three replicates a
# per-gene variance estimate on its own is far too noisy to test against;
# borrowing strength across the 7,127 genes is what makes the test usable.

suppressMessages({
    library(DESeq2)
})

base <- normalizePath(file.path(dirname(sub("--file=", "",
        grep("--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])), ".."))
res_dir <- file.path(base, "results")
fig_dir <- file.path(base, "figures")
dir.create(fig_dir, showWarnings = FALSE)

# ------------------------------------------------------------------ counts
raw <- read.delim(file.path(res_dir, "rna_gene_counts.tsv"),
                  comment.char = "#", check.names = FALSE)
counts <- as.matrix(raw[, 7:ncol(raw)])
rownames(counts) <- raw$Geneid
colnames(counts) <- sub("\\.bam$", "", basename(colnames(counts)))

samples <- read.delim(file.path(base, "config", "samples_rna.tsv"))
rownames(samples) <- samples$sample
samples <- samples[colnames(counts), ]
samples$condition <- factor(samples$condition, levels = c("WT", "snf2"))

stopifnot(identical(colnames(counts), rownames(samples)))
cat(sprintf("counts: %d genes x %d samples\n", nrow(counts), ncol(counts)))

# ------------------------------------------------------------------ DESeq2
dds <- DESeqDataSetFromMatrix(counts, colData = samples, design = ~ condition)

# Genes with almost no reads carry no information and only cost multiple
# testing power. Requiring 10 reads in at least 3 samples, the size of the
# smaller group, is the conventional light filter.
keep <- rowSums(counts(dds) >= 10) >= 3
cat(sprintf("kept %d of %d genes with >=10 reads in >=3 samples\n",
            sum(keep), length(keep)))
dds <- dds[keep, ]

dds <- DESeq(dds, quiet = TRUE)
res <- results(dds, contrast = c("condition", "snf2", "WT"), alpha = 0.05)

# Shrink the fold changes. Raw log2 fold changes for low-count genes are
# wildly overestimated; apeglm pulls them toward zero in proportion to how
# noisy each one is, which makes the ranking by effect size meaningful.
shrunk <- tryCatch(
    lfcShrink(dds, coef = "condition_snf2_vs_WT", type = "apeglm", quiet = TRUE),
    error = function(e) {
        cat("apeglm unavailable, falling back to the normal prior\n")
        lfcShrink(dds, coef = "condition_snf2_vs_WT", type = "normal", quiet = TRUE)
    })

out <- as.data.frame(shrunk)
out$gene <- rownames(out)
out <- out[order(out$padj, na.last = NA), c("gene", "baseMean",
          "log2FoldChange", "lfcSE", "pvalue", "padj")]
write.table(out, file.path(res_dir, "rna_differential_expression.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

sig <- subset(out, padj < 0.05)
cat(sprintf("\nsignificant at padj < 0.05: %d of %d tested (%.1f%%)\n",
            nrow(sig), nrow(out), 100 * nrow(sig) / nrow(out)))
cat(sprintf("  up in snf2:   %d\n", sum(sig$log2FoldChange > 0)))
cat(sprintf("  down in snf2: %d\n", sum(sig$log2FoldChange < 0)))
cat(sprintf("  |log2FC| > 1: %d\n", sum(abs(sig$log2FoldChange) > 1)))

# ------------------------------------------------------- the known answer
# SNF2 is the deleted gene. If the whole chain is right it must come out as
# the most extreme depletion in the experiment, not merely significant.
snf2 <- out[out$gene == "YOR290C", ]
cat("\nSNF2 (YOR290C), the deleted gene:\n")
if (nrow(snf2) == 1) {
    cat(sprintf("  log2FoldChange %.2f   padj %.3g   baseMean %.1f\n",
                snf2$log2FoldChange, snf2$padj, snf2$baseMean))
    cat(sprintf("  rank by log2FoldChange among %d tested genes: %d\n",
                nrow(out), rank(out$log2FoldChange)[out$gene == "YOR290C"]))
} else {
    cat("  filtered out before testing\n")
}

write.table(head(out, 25), file.path(res_dir, "rna_de_top25.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# ------------------------------------------------------------------ figures
vsd <- vst(dds, blind = TRUE)
pca <- plotPCA(vsd, intgroup = "condition", returnData = TRUE)
pv <- round(100 * attr(pca, "percentVar"))

png(file.path(fig_dir, "03_de_pca_and_volcano.png"),
    width = 1650, height = 600, res = 150)
par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1))

cols <- c(WT = "#4C72B0", snf2 = "#C44E52")
plot(pca$PC1, pca$PC2, pch = 19, cex = 1.6,
     col = cols[as.character(pca$condition)],
     xlab = sprintf("PC1  (%d%%)", pv[1]),
     ylab = sprintf("PC2  (%d%%)", pv[2]),
     main = "Samples separate by condition on PC1")
legend("topright", names(cols), col = cols, pch = 19, bty = "n", cex = 0.9)

plot(out$log2FoldChange, -log10(out$padj), pch = 16, cex = 0.4,
     col = ifelse(out$padj < 0.05, "#C44E52AA", "#99999955"),
     xlab = "log2 fold change  (snf2 vs WT)",
     ylab = "-log10 adjusted p",
     main = "Differential expression")
abline(h = -log10(0.05), lty = 2, col = "grey40")
if (nrow(snf2) == 1) {
    points(snf2$log2FoldChange, -log10(snf2$padj), pch = 1, cex = 2.2, lwd = 2)
    text(snf2$log2FoldChange, -log10(snf2$padj), "SNF2", pos = 4, cex = 0.85)
}
invisible(dev.off())

cat("\nwrote results/rna_differential_expression.tsv, results/rna_de_top25.tsv,\n")
cat("      figures/03_de_pca_and_volcano.png\n")
