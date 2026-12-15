# Porites astreoides: sensitivity of differential expression to colony/genet dependence
# Input: original raw CountMatrix.csv and updated Metadata.origin.csv.
# Run in R/RStudio. Edit paths below if necessary. Original files are not overwritten.
# BiocManager::install(c("DESeq2", "edgeR", "limma", "statmod"))
# install.packages("ggplot2")

library(DESeq2)
library(edgeR)
library(limma)
library(ggplot2)

base_dir <- path.expand("~/haifa/cayman/rna/mapping/github")
counts_file <- file.path(base_dir, "CountMatrix.csv")
metadata_file <- file.path(base_dir, "Metadata.origin.csv")
out_dir <- file.path(base_dir, "rin", "genet_sensitivity")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
alpha <- 0.05
lfc_cut <- 1
conditions <- c("S", "SS", "SD", "D", "DD", "DS")

#### 1. Import and align raw counts and metadata ####
countData <- as.matrix(read.csv(counts_file, row.names = 1, check.names = FALSE))
MetaData <- read.csv(metadata_file, stringsAsFactors = FALSE, check.names = FALSE)
required <- c("id", "condition", "site", "rRNA", "RIN2", "origin", "genet")
stopifnot(all(required %in% names(MetaData)),
          !anyNA(MetaData[, required]), !anyDuplicated(MetaData$id),
          !anyDuplicated(colnames(countData)), !anyDuplicated(rownames(countData)),
          is.numeric(countData), all(is.finite(countData)),
          all(countData >= 0), all(countData == round(countData)),
          setequal(colnames(countData), MetaData$id))
stopifnot(all(nzchar(trimws(MetaData$genet))), all(nzchar(trimws(MetaData$origin))))
rownames(MetaData) <- MetaData$id
MetaData <- MetaData[colnames(countData), , drop = FALSE]
MetaData$condition <- factor(MetaData$condition, levels = conditions)
MetaData$site <- factor(MetaData$site, levels = c("MF", "CC"))
MetaData$rRNA <- factor(MetaData$rRNA)
MetaData$RIN2 <- factor(MetaData$RIN2)
MetaData$origin <- factor(MetaData$origin)
MetaData$genet <- factor(MetaData$genet)
stopifnot(!anyNA(MetaData[, required]), all(table(MetaData$condition) > 0),
          identical(colnames(countData), rownames(MetaData)),
          all(tapply(as.character(MetaData$genet), MetaData$origin,
                     function(x) length(unique(x))) == 1))
print(with(MetaData, table(genet, condition)))
write.csv(with(MetaData, as.data.frame.matrix(table(genet, condition))),
          file.path(out_dir, "genet_by_condition.csv"))
write.csv(MetaData, file.path(out_dir, "metadata_aligned.csv"))

# Same prefilter as the original DESeq2 script (not filterByExpr).
keep <- rowSums(countData >= 10) >= 4
countData <- countData[keep, , drop = FALSE]
stopifnot(nrow(countData) > 0, all(colSums(countData) > 0))
message("Samples: ", ncol(countData), "; genes: ", nrow(countData),
        "; origins: ", nlevels(MetaData$origin), "; genets: ", nlevels(MetaData$genet))
if (nrow(countData) != 31989) warning("Gene count differs from the original script (31989). Check inputs.")

#### 2. M1: reproduce original DESeq2 Wald model ####
dds <- DESeqDataSetFromMatrix(countData = countData, colData = MetaData,
                              design = ~ site + rRNA + RIN2 + condition)
dds <- DESeq(dds)

#### 3. M2: unblocked limma-voom ####
# Same fixed effects; no intercept makes pairwise contrasts easy to specify.
design <- model.matrix(~ 0 + condition + site + rRNA + RIN2, data = MetaData)
colnames(design) <- sub("^condition", "", colnames(design))
stopifnot(qr(design)$rank == ncol(design), nrow(design) >= ncol(design) + 2,
          identical(rownames(design), colnames(countData)))
print(colnames(design))
# Standard TMM normalization for limma; all limma models use the same DGEList.
dge <- DGEList(counts = countData)
dge <- calcNormFactors(dge, method = "TMM")
pdf(file.path(out_dir, "voom_unblocked.pdf"), width = 6, height = 5)
v <- voom(dge, design, plot = TRUE)
dev.off()
fit_unblocked <- lmFit(v, design)

#### 4. M3 and M4: blocked limma-voom (two-pass duplicateCorrelation) ####
fit_blocked <- function(block, label) {
  stopifnot(length(block) == ncol(dge), anyDuplicated(block) > 0)
  cor1 <- duplicateCorrelation(v, design, block = block)
  stopifnot(is.finite(cor1$consensus.correlation))
  pdf(file.path(out_dir, paste0("voom_", label, ".pdf")), width = 6, height = 5)
  vb <- voom(dge, design, block = block,
             correlation = cor1$consensus.correlation, plot = TRUE)
  dev.off()
  cor2 <- duplicateCorrelation(vb, design, block = block)
  stopifnot(is.finite(cor2$consensus.correlation))
  fit <- lmFit(vb, design, block = block, correlation = cor2$consensus.correlation)
  list(fit = fit, first = cor1$consensus.correlation,
       final = cor2$consensus.correlation)
}
origin_model <- fit_blocked(MetaData$origin, "origin")
genet_model <- fit_blocked(MetaData$genet, "genet")
correlations <- data.frame(block = c("origin", "genet"),
                           first_pass = c(origin_model$first, genet_model$first),
                           final = c(origin_model$final, genet_model$final))
print(correlations)
write.csv(correlations, file.path(out_dir, "within_block_correlations.csv"), row.names = FALSE)

#### 5. The original eight main contrasts + optional ninth from old Venn code ####
# Direction follows the original main DEG barplot, NOT some reversed GO file names.
pairs <- rbind(c("S", "D"), c("D", "DD"), c("S", "SS"), c("SS", "DD"),
               c("SS", "SD"), c("SS", "DS"), c("SD", "DD"), c("DS", "DD"),
               c("SD", "DS"))
contrast_names <- paste(pairs[,1], pairs[,2], sep = "v")
cm <- makeContrasts(contrasts = paste(pairs[,1], pairs[,2], sep = "-"), levels = design)
colnames(cm) <- contrast_names
fits <- list(limma = fit_unblocked, origin = origin_model$fit, genet = genet_model$fit)
pair_fits <- lapply(fits, function(f) eBayes(contrasts.fit(f, cm)))

# Standardize column names so downstream code can use DESeq2-style tables.
get_limma <- function(fit, coef) {
  x <- topTable(fit, coef = coef, number = Inf, sort.by = "none", adjust.method = "BH")
  data.frame(gene = rownames(x), log2FoldChange = x$logFC,
             pvalue = x$P.Value, padj = x$adj.P.Val, stat = x$t)
}
get_deseq <- function(a, b) {
  x <- as.data.frame(results(dds, contrast = c("condition", a, b), alpha = alpha))
  data.frame(gene = rownames(x), log2FoldChange = x$log2FoldChange,
             pvalue = x$pvalue, padj = x$padj, stat = x$stat)
}
# FDR-only (main figure) or FDR + observed absolute log2FC > 1 (GO input).
# This deliberately does NOT use treat() or DESeq2 lfcThreshold, which test different nulls.
is_deg <- function(x, cutoff = 0) {
  !is.na(x$padj) & x$padj < alpha & is.finite(x$log2FoldChange) &
    (if (cutoff == 0) TRUE else abs(x$log2FoldChange) > cutoff)
}
write_tables <- function(x, model, contrast) {
  prefix <- file.path(out_dir, paste(model, contrast, sep = "."))
  write.csv(x, paste0(prefix, ".all.csv"), row.names = FALSE)
  for (cutoff in c(0, lfc_cut)) {
    y <- x[is_deg(x, cutoff), , drop = FALSE]
    y <- y[order(y$padj), , drop = FALSE]
    y$Expression <- ifelse(y$log2FoldChange > 0, "Upregulated", "Downregulated")
    suffix <- if (cutoff == 0) ".DE.genes.FDR.csv" else ".DE.genes.lfc1.csv"
    # Gene IDs as row names, like your old GO tables.
    rownames(y) <- y$gene
    y$gene <- NULL
    write.csv(y, paste0(prefix, suffix))
  }
}

#### 6. Compare models quantitatively ####
# Three comparisons isolate method, split-colony dependence, and genet dependence;
# the fourth directly compares original DESeq2 with the genet-blocked result.
comparisons <- list(c("DESeq2", "limma"), c("limma", "origin"),
                    c("limma", "genet"), c("origin", "genet"), c("DESeq2", "genet"))
ratio <- function(a, b) if (b == 0) NA_real_ else a / b
safe_cor <- function(x, y, method) {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 3 || sd(x[ok]) == 0 || sd(y[ok]) == 0) return(NA_real_)
  cor(x[ok], y[ok], method = method)
}
compare_pair <- function(a, b, contrast, model_a, model_b, cutoff) {
  stopifnot(setequal(a$gene, b$gene))
  b <- b[match(a$gene, b$gene), , drop = FALSE]
  da <- is_deg(a, cutoff); db <- is_deg(b, cutoff)
  common <- da & db
  same <- sign(a$log2FoldChange[common]) == sign(b$log2FoldChange[common])
  # All original DEGs, including those no longer significant in model B.
  valid_a <- da & is.finite(b$log2FoldChange)
  data.frame(contrast = contrast, model_a = model_a, model_b = model_b,
             threshold = if (cutoff == 0) "FDR" else "FDR+LFC1",
             tested_a = sum(!is.na(a$padj)), tested_b = sum(!is.na(b$padj)),
             DE_a = sum(da), DE_b = sum(db), shared = sum(common),
             only_a = sum(da & !db), only_b = sum(!da & db),
             retained_fraction = ratio(sum(common), sum(da)),
             jaccard = ratio(sum(common), sum(da | db)),
             shared_same_direction_fraction = ratio(sum(same), length(same)),
             original_DE_same_direction_fraction = ratio(sum(sign(a$log2FoldChange[valid_a]) ==
                                                                sign(b$log2FoldChange[valid_a])), sum(valid_a)),
             pearson_all_LFC = safe_cor(a$log2FoldChange, b$log2FoldChange, "pearson"),
             spearman_all_LFC = safe_cor(a$log2FoldChange, b$log2FoldChange, "spearman"),
             spearman_original_DE_LFC = safe_cor(a$log2FoldChange[da], b$log2FoldChange[da], "spearman"),
             median_abs_LFC_change_original_DE = if (any(valid_a)) median(abs(a$log2FoldChange[valid_a] -
                                                                             b$log2FoldChange[valid_a])) else NA_real_)
}
all_results <- list(); summary_rows <- list(); comparison_rows <- list(); scatter_rows <- list()
for (i in seq_len(nrow(pairs))) {
  cn <- contrast_names[i]
  tabs <- c(list(DESeq2 = get_deseq(pairs[i,1], pairs[i,2])),
            lapply(pair_fits, get_limma, coef = cn))
  all_results[[cn]] <- tabs
  for (model in names(tabs)) {
    x <- tabs[[model]]
    write_tables(x, model, cn)
    for (cutoff in c(0, lfc_cut)) {
      de <- is_deg(x, cutoff)
      summary_rows[[length(summary_rows) + 1L]] <- data.frame(
        contrast = cn, model = model, threshold = if (cutoff == 0) "FDR" else "FDR+LFC1",
        up = sum(de & x$log2FoldChange > 0, na.rm = TRUE),
        down = sum(de & x$log2FoldChange < 0, na.rm = TRUE), total = sum(de))
    }
  }
  for (cmp in comparisons) {
    a <- tabs[[cmp[1]]]; b <- tabs[[cmp[2]]]
    for (cutoff in c(0, lfc_cut)) {
      comparison_rows[[length(comparison_rows) + 1L]] <- compare_pair(a, b, cn, cmp[1], cmp[2], cutoff)
    }
    b <- b[match(a$gene, b$gene), , drop = FALSE]
    da <- is_deg(a); db <- is_deg(b)
    merged <- data.frame(gene = a$gene, LFC_a = a$log2FoldChange, LFC_b = b$log2FoldChange,
                         FDR_a = a$padj, FDR_b = b$padj,
                         status = ifelse(da & db, "Both", ifelse(da, "A only", ifelse(db, "B only", "Neither"))))
    write.csv(merged, file.path(out_dir, paste0(cmp[1], "_vs_", cmp[2], ".", cn, ".comparison.csv")), row.names = FALSE)
    if (cmp[2] == "genet" && cmp[1] %in% c("DESeq2", "limma", "origin")) {
      merged$contrast <- cn; merged$comparison <- paste(cmp, collapse = " vs ")
      scatter_rows[[length(scatter_rows) + 1L]] <- merged
    }
  }
}
deg_summary <- do.call(rbind, summary_rows)
comparison_summary <- do.call(rbind, comparison_rows)
write.csv(deg_summary, file.path(out_dir, "DEG_counts.csv"), row.names = FALSE)
write.csv(comparison_summary, file.path(out_dir, "model_comparison_summary.csv"), row.names = FALSE)
print(subset(comparison_summary, model_b == "genet" & threshold == "FDR"))

#### 7. Comparison figures ####
deg_summary$model <- factor(deg_summary$model, levels = c("DESeq2", "limma", "origin", "genet"))
deg_summary$contrast <- factor(deg_summary$contrast, levels = contrast_names)
p_counts <- ggplot(deg_summary, aes(contrast, total, fill = model)) +
  geom_col(position = "dodge") + facet_wrap(~ threshold, scales = "free_y", ncol = 1) +
  labs(x = NULL, y = "Number of DE genes", fill = "Model") + theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "top")
ggsave(file.path(out_dir, "DEG_counts.pdf"), p_counts, width = 10, height = 7)
# Draw non-DEGs first, then highlight model-specific and shared significant genes.
scat <- do.call(rbind, scatter_rows)
scat$status <- factor(scat$status, levels = c("Neither", "A only", "B only", "Both"))
scat$contrast <- factor(scat$contrast, levels = contrast_names)
scat <- scat[is.finite(scat$LFC_a) & is.finite(scat$LFC_b), ]
for (cmp in unique(scat$comparison)) {
  z <- scat[scat$comparison == cmp, ]; z <- z[order(z$status), ]
  p <- ggplot(z, aes(LFC_a, LFC_b)) + geom_abline(slope = 1, intercept = 0, linetype = 2) +
    geom_point(aes(color = status), size = 0.35, alpha = 0.45) +
    facet_wrap(~ contrast, ncol = 3) + coord_equal() + theme_bw() +
    scale_color_manual(values = c("Neither" = "grey75", "A only" = "#E69F00", "B only" = "#0072B2", "Both" = "#009E73")) +
    labs(x = paste0(sub(" vs .*", "", cmp), " log2FC"), y = "Genet-blocked log2FC", color = "FDR < 0.05") +
    theme(legend.position = "bottom")
  ggsave(file.path(out_dir, paste0(gsub(" ", "_", cmp), ".LFC.pdf")), p, width = 10, height = 10)
}

saveRDS(list(dds = dds, fits = fits, pair_fits = pair_fits, contrasts = cm,
             results = all_results, correlations = correlations,
             metadata = MetaData), file.path(out_dir, "sensitivity_models.rds"))
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
message("Done. Results: ", out_dir)
