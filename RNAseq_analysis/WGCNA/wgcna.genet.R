# WGCNA sensitivity analysis: genet identity only
# Starting point: EXISTING network, eigengenes and module assignments.
# No blockwiseModules(), no new VST, no new sample exclusions.
# Original files are read only. Run this script in a fresh R session.

library(tidyverse)
library(WGCNA)
library(limma)
library(ComplexHeatmap)
library(flashClust)
library(multcompView)
library(ggpattern)
library(grid)

#### 1. Load existing WGCNA results and updated metadata ####
# UPDATED: edit only these paths if needed.
project_dir <- path.expand("~/haifa/cayman/rna/mapping/github")
workspace_file <- file.path(project_dir, "rin/070725.vst.RData")
metadata_file <- file.path(project_dir, "Metadata.origin.csv")
geneinfo_file <- file.path(project_dir, "rin/geneInfo.vst.outliers.csv")
out_dir <- file.path(project_dir, "rin/WGCNA_genet")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Load into a separate environment so old objects cannot overwrite new settings.
old <- new.env()
load(workspace_file, envir = old)
if (!all(c("datExpr", "MEs") %in% ls(old))) {
  stop("Saved workspace must contain datExpr and the original color-labelled MEs. ",
       "Load your final WGCNA session and save those objects; do not rebuild the network.")
}
datExpr <- as.data.frame(old$datExpr)
MEs <- as.data.frame(old$MEs)
stopifnot(!is.null(rownames(datExpr)), !anyDuplicated(rownames(datExpr)),
          !anyDuplicated(colnames(datExpr)), !anyDuplicated(rownames(MEs)),
          setequal(rownames(datExpr), rownames(MEs)))
MEs <- MEs[rownames(datExpr), , drop = FALSE]
stopifnot(nrow(datExpr) == 29L, all(is.finite(as.matrix(datExpr))),
          all(is.finite(as.matrix(MEs))),
          !any(c("78-MF-DS-54", "91-CC-DS-89") %in% rownames(datExpr)))

MetaData <- read.csv(metadata_file, check.names = FALSE, stringsAsFactors = FALSE)
stopifnot(all(c("id", "condition", "genet") %in% names(MetaData)),
          !anyDuplicated(MetaData$id))
MetaData <- MetaData[match(rownames(datExpr), MetaData$id), , drop = FALSE]
stopifnot(identical(MetaData$id, rownames(datExpr)),
          !anyNA(MetaData$genet), all(nzchar(trimws(MetaData$genet))))
conditions <- c("S", "D", "SS", "DD", "SD", "DS")
MetaData$condition <- factor(MetaData$condition, levels = conditions)
MetaData$genet <- factor(MetaData$genet)
rownames(MetaData) <- MetaData$id
stopifnot(identical(as.integer(table(MetaData$condition)), c(6L,6L,5L,5L,4L,3L)))
print(table(MetaData$condition, MetaData$genet))
print(table(MetaData$genet))

# UPDATED: use the actual geneInfo table that was input to clusterProfiler.
# Keep the exact original module-to-cluster assignment (including grey if present).
geneInfo_original <- read.csv(geneinfo_file, header = TRUE, row.names = 1,
                              check.names = FALSE, stringsAsFactors = FALSE)
stopifnot(all(c("gene_id", "moduleColor", "moduleCluster") %in% names(geneInfo_original)),
          !anyDuplicated(geneInfo_original$gene_id),
          setequal(geneInfo_original$gene_id, colnames(datExpr)))
geneInfo_original$moduleCluster <- as.character(geneInfo_original$moduleCluster)
moduleCluster <- unique(geneInfo_original[, c("moduleColor", "moduleCluster")])
stopifnot(!anyNA(moduleCluster), !anyDuplicated(moduleCluster$moduleColor),
          setequal(moduleCluster$moduleColor, colnames(MEs)),
          setequal(moduleCluster$moduleCluster, as.character(1:9)))
if ("MEgrey" %in% moduleCluster$moduleColor) {
  message("MEgrey is retained for exact comparability with the original analysis; it is not a genuine co-expression module.")
}

# Same binary trait matrix as original script, in original column order if available.
traits <- unique(as.character(MetaData$condition))
if (exists("MetaData_bin", envir = old, inherits = FALSE)) {
  traits <- colnames(old$MetaData_bin)
}
stopifnot(setequal(traits, conditions))
MetaData_bin <- sapply(traits, function(x) as.integer(MetaData$condition == x))
rownames(MetaData_bin) <- MetaData$id
nSamples <- nrow(datExpr)

#### 2. Helper functions for genet-aware limma tests ####
# UPDATED: only genet is used as a block. Fixed effects remain unchanged.
# For original Pearson correlation tests, use unmoderated GLS slope tests:
# without blocking, these are equivalent to the usual two-sided Pearson t-test.
# GS/MM coefficients and heatmap colors remain the original Pearson r values.
# With blocking, p-values test the GLS slope, NOT the raw Pearson r itself.
# MM tests remain exploratory: eigengenes were estimated from these same genes.
correlation_log <- list()
fit_with_genet <- function(y, design, label) {
  stopifnot(identical(colnames(y), MetaData$id), nrow(design) == nSamples,
            qr(design)$rank == ncol(design))
  dc <- limma::duplicateCorrelation(y, design, block = MetaData$genet)
  rho <- dc$consensus.correlation
  if (length(rho) != 1L || !is.finite(rho)) {
    stop("Non-finite consensus correlation for ", label,
         ". Inspect that fit rather than silently using an independent model.")
  }
  correlation_log[[label]] <<- data.frame(test = label, n_features = nrow(y),
                                          consensus_correlation = rho,
                                          n_finite_gene_cor = sum(is.finite(dc$atanh.correlations)))
  message(label, ": genet correlation = ", signif(rho, 4))
  limma::lmFit(y, design, block = MetaData$genet, correlation = rho)
}

slope_pvalues <- function(fit, coef = 2L) {
  tstat <- fit$coefficients[, coef] / (fit$stdev.unscaled[, coef] * fit$sigma)
  p <- 2 * stats::pt(-abs(tstat), df = fit$df.residual)
  setNames(p, rownames(fit$coefficients))
}

binary_design <- function(trait) {
  model.matrix(~ trait, data = data.frame(trait = as.numeric(trait), row.names = MetaData$id))
}

# Check saved geneInfo coefficients against the existing datExpr / MEs.
# Stops if workspace and GO input were created by different WGCNA runs.
check_equal <- function(a, b, label, tolerance = 1e-6) {
  if (!isTRUE(all.equal(as.numeric(a), as.numeric(b), tolerance = tolerance))) {
    stop("Mismatch in ", label, ": check that workspace and original geneInfo CSV are from the same analysis.")
  }
}

#### 3. Module-trait relationships: left side of Fig. 6 ####
# Same Pearson correlations as the original heatmap.
moduleTraitCor <- stats::cor(MEs, MetaData_bin, use = "p")
moduleTraitPvalue_original <- WGCNA::corPvalueStudent(moduleTraitCor, nSamples)
dimnames(moduleTraitPvalue_original) <- dimnames(moduleTraitCor)
moduleTraitPvalue <- moduleTraitPvalue_original

# UPDATED: per-trait comparison (one condition vs all remaining samples).
# Same null hypothesis as the original binary-trait correlation, but with
# within-genet residual correlation. No extra covariates or moderation added.
for (tr in traits) {
  design <- binary_design(MetaData_bin[, tr])
  fit <- fit_with_genet(t(as.matrix(MEs)), design, paste0("module_trait_", tr))
  moduleTraitPvalue[, tr] <- slope_pvalues(fit)[rownames(moduleTraitCor)]
}
stopifnot(all(is.finite(moduleTraitPvalue)))
write.csv(moduleTraitCor, file.path(out_dir, "moduleTraitCor.csv"))
write.csv(moduleTraitPvalue, file.path(out_dir, "moduleTraitPvalue.genet.csv"))
module_trait_comparison <- tibble(
  module = rep(rownames(moduleTraitCor), times = ncol(moduleTraitCor)),
  trait = rep(colnames(moduleTraitCor), each = nrow(moduleTraitCor)),
  Pearson_r = as.vector(moduleTraitCor),
  p_original = as.vector(moduleTraitPvalue_original),
  p_genet = as.vector(moduleTraitPvalue)
) %>% mutate(significant_original = p_original < 0.05,
             significant_genet = p_genet < 0.05,
             status = case_when(significant_original & significant_genet ~ "retained",
                                significant_original ~ "lost",
                                significant_genet ~ "gained", TRUE ~ "neither"))
write.csv(module_trait_comparison, file.path(out_dir, "module_trait_comparison.csv"), row.names = FALSE)

# Same heatmap as original revision. Bold is based on the UNROUNDED p-value.
heatmappval <- signif(moduleTraitPvalue, 1)
htmap.colors <- sub("^ME", "", names(MEs))
MEDiss <- 1 - stats::cor(MEs)
METree <- flashClust::flashClust(as.dist(MEDiss), method = "average")
ht <- Heatmap(moduleTraitCor, name = "Eigengene",
              column_title = "Module-trait eigengene correlation",
              col = WGCNA::blueWhiteRed(50),
              row_names_side = "left", row_dend_side = "left",
              width = unit(4.4, "cm"), height = unit(10.5, "cm"),
              column_order = seq_along(traits), column_dend_reorder = FALSE,
              cluster_columns = hclust(dist(t(moduleTraitCor)), method = "average"),
              column_split = 6, column_dend_height = unit(0.5, "in"),
              cluster_rows = METree, row_split = 9, row_gap = unit(1.5, "mm"), border = TRUE,
              cell_fun = function(j, i, x, y, w, h, col) {
                grid.text(sprintf("%s", heatmappval[i, j]), x, y,
                          gp = gpar(fontsize = 6, fontface = if (moduleTraitPvalue[i, j] < 0.05) "bold" else "plain"))
              },
              column_names_gp = gpar(fontsize = 6),
              row_names_gp = gpar(fontsize = 6, alpha = 0.75, border = TRUE, fill = htmap.colors))

pdf(file.path(out_dir, "WGCNA_heatmap.genet.pdf"), width = 5, height = 6)
ht_drawn <- ComplexHeatmap::draw(ht)
rcl.list <- ComplexHeatmap::row_order(ht_drawn)
dev.off()
# Confirm heatmap clustering reproduces the original cluster labels.
plot_clusters <- stack(setNames(lapply(rcl.list, function(i) rownames(moduleTraitCor)[i]),
                                seq_along(rcl.list)))
names(plot_clusters) <- c("moduleColor", "moduleCluster")
if (!identical(as.character(plot_clusters$moduleCluster[match(moduleCluster$moduleColor, plot_clusters$moduleColor)]),
               as.character(moduleCluster$moduleCluster))) {
  stop("Heatmap cluster numbering differs from original geneInfo. Check saved MEs and cluster ordering before combining panels.")
}

#### 4. Limma on the nine module clusters: right side of Fig. 6 ####
# Same averaging of existing eigengenes as your original script.
cluster_list <- list()
for (i in 1:9) {
  colors <- moduleCluster$moduleColor[moduleCluster$moduleCluster == as.character(i)]
  cluster_list[[paste0("cluster", i)]] <- rowMeans(MEs[, colors, drop = FALSE], na.rm = TRUE)
}
expressionProfile_data <- as.data.frame(cluster_list)
rownames(expressionProfile_data) <- MetaData$id
if (exists("expressionProfile_data", envir = old, inherits = FALSE)) {
  original_profile <- old$expressionProfile_data
  if (setequal(rownames(original_profile), MetaData$id) &&
      setequal(colnames(original_profile), names(expressionProfile_data))) {
    check_equal(as.matrix(expressionProfile_data),
                as.matrix(original_profile[MetaData$id, names(expressionProfile_data)]), "cluster expression profiles")
  }
}

des_mat <- model.matrix(~ 0 + condition, data = MetaData)
colnames(des_mat) <- conditions
expr <- t(as.matrix(expressionProfile_data))

# UPDATED: retain original model for comparison, and fit same model with genet.
fit_original <- limma::lmFit(expr, design = des_mat)
fit <- fit_with_genet(expr, des_mat, "nine_cluster_pairwise")
pairs <- combn(conditions, 2, simplify = FALSE)
contrast_defs <- vapply(pairs, function(pair) paste(pair, collapse = " - "), character(1))
names(contrast_defs) <- vapply(pairs, function(pair) paste(pair, collapse = "_vs_"), character(1))
contr.matrix <- limma::makeContrasts(contrasts = unname(contrast_defs), levels = des_mat)
colnames(contr.matrix) <- names(contrast_defs)
fit2_original <- limma::eBayes(limma::contrasts.fit(fit_original, contr.matrix), robust = TRUE)
fit2 <- limma::eBayes(limma::contrasts.fit(fit, contr.matrix), robust = TRUE)

get_pairwise <- function(fit2, model) {
  bind_rows(lapply(colnames(contr.matrix), function(con) {
    limma::topTable(fit2, coef = con, number = Inf, adjust.method = "BH", sort.by = "none") %>%
      tibble::rownames_to_column("cluster") %>%
      transmute(cluster, contrast = con, model = model,
                eigengene_difference = logFC, pvalue = P.Value, padj = adj.P.Val)
  }))
}
cluster_comparison <- bind_rows(get_pairwise(fit2_original, "original"), get_pairwise(fit2, "genet")) %>%
  pivot_wider(names_from = model, values_from = c(eigengene_difference, pvalue, padj)) %>%
  mutate(status = case_when(padj_original < 0.05 & padj_genet < 0.05 ~ "retained",
                            padj_original < 0.05 ~ "lost", padj_genet < 0.05 ~ "gained", TRUE ~ "neither"))
stopifnot(all(is.finite(cluster_comparison$padj_genet)), all(is.finite(cluster_comparison$padj_original)))
write.csv(cluster_comparison, file.path(out_dir, "cluster_pairwise_comparison.csv"), row.names = FALSE)
print(table(cluster_comparison$status))

# UPDATED: correct original contrast lookup; same BH per contrast over 9 clusters.
make_letters <- function(fit2) {
  cluster_pval_lists <- setNames(vector("list", 9), paste0("cluster", 1:9))
  for (clust in names(cluster_pval_lists)) {
    pvals <- setNames(numeric(length(pairs)), vapply(pairs, function(x) paste(x, collapse = "-"), character(1)))
    for (i in seq_along(pairs)) {
      contrast_name <- paste(pairs[[i]], collapse = "_vs_")
      tt <- limma::topTable(fit2, coef = contrast_name, number = Inf, adjust.method = "BH")
      pvals[i] <- tt[clust, "adj.P.Val"]
    }
    cluster_pval_lists[[clust]] <- pvals
  }
  lapply(cluster_pval_lists, function(pv) multcompView::multcompLetters(pv, threshold = 0.05)$Letters)
}
cluster_letters_original <- make_letters(fit2_original)
cluster_letters <- make_letters(fit2)
letters_long <- function(x) bind_rows(lapply(names(x), function(cl) {
  data.frame(Cluster = cl, Condition = names(x[[cl]]), Letter = unname(x[[cl]]))
}))
write.csv(left_join(rename(letters_long(cluster_letters_original), Letter_original = Letter),
                    rename(letters_long(cluster_letters), Letter_genet = Letter), by = c("Cluster", "Condition")),
          file.path(out_dir, "cluster_letters_comparison.csv"), row.names = FALSE)

#### 5. Original right panel and combined figure ####
# Only significance letters change; observed eigengene values are unchanged.
eigengenes_long <- t(expressionProfile_data) %>% as.data.frame() %>%
  rownames_to_column("Cluster") %>% pivot_longer(-Cluster, names_to = "Sample", values_to = "Eigengene") %>%
  left_join(MetaData %>% select(Sample = id, Condition = condition), by = "Sample")
eigengenes_subset <- eigengenes_long
annotation_letters <- letters_long(cluster_letters) %>%
  left_join(eigengenes_subset %>% group_by(Cluster, Condition) %>%
              summarise(y = max(Eigengene) + 0.05, .groups = "drop"), by = c("Cluster", "Condition"))
plot_levels <- c("SD", "S", "SS", "D", "DD", "DS")
annotation_letters$Condition <- factor(annotation_letters$Condition, levels = plot_levels)
eigengenes_subset$Condition <- factor(eigengenes_subset$Condition, levels = plot_levels)
fill_colors <- c(S = "#f75f55", SS = "#f75f55", SD = "#f75f55", D = "#00A9FF", DD = "#00A9FF", DS = "#00A9FF")
fill_patterns <- c(S = "none", SS = "circle", SD = "stripe", D = "none", DD = "stripe", DS = "circle")
bars <- ggplot(eigengenes_subset, aes(x = Condition, y = Eigengene)) +
  geom_boxplot_pattern(aes(fill = Condition, pattern = Condition), width = 0.1,
                       pattern_fill = "gray30", pattern_density = 0.3, pattern_spacing = 0.05,
                       alpha = 1, linewidth = 0.4) +
  geom_text(data = annotation_letters, aes(x = Condition, y = y, label = Letter),
            nudge_y = 0.05 * max(eigengenes_subset$Eigengene), inherit.aes = FALSE) +
  facet_wrap(~ Cluster, ncol = 3, scales = "free_y") +
  labs(title = "Eigengene expression across clusters", y = "Eigengene expression", x = "Condition") +
  scale_fill_manual(values = fill_colors) + scale_pattern_manual(values = fill_patterns) +
  guides(fill = "none", pattern = "none", color = "none") + theme_minimal(base_size = 12) +
  theme(strip.text = element_text(face = "bold"), title = element_text(size = 11))
ggsave(file.path(out_dir, "WGCNA_clusters.genet.pdf"), bars, width = 5, height = 7)
saveRDS(bars, file.path(out_dir, "WGCNA_clusters.genet.rds"))

pdf(file.path(out_dir, "WGCNA_Fig6.genet.pdf"), width = 12, height = 6.5)
grid.newpage()
pushViewport(viewport(layout = grid.layout(nrow = 1, ncol = 2, widths = unit(c(1, 1.2), "null"))))
pushViewport(viewport(layout.pos.row = 1, layout.pos.col = 1))
ComplexHeatmap::draw(ht_drawn, newpage = FALSE)
ComplexHeatmap::decorate_heatmap_body("Eigengene", {
  grid.text("Module\nclusters", x = unit(-12, "lines"), y = 1.2, rot = 0, gp = gpar(fontsize = 11, fontface = "italic"))
})
upViewport()
pushViewport(viewport(layout.pos.row = 1, layout.pos.col = 2))
grid.draw(ggplotGrob(bars))
upViewport(2)
dev.off()

#### 6. GS and MM: sensitivity of gene selection for clusterProfiler ####
# UPDATED: retain original Pearson coefficients and their cutoffs, but update
# the p-values with genet-aware GLS. The original geneInfo is the baseline.
# GS: one-vs-rest slope for each trait, consensus estimated across all genes.
# MM: slope of expression on own-module eigengene; consensus estimated within
# that module. These MM p-values are exploratory (same data define eigengene).
# Only the OWN-module MM p-value is required for your GO filter.
# No FDR correction is added here because original GS/MM screens used nominal p.
# This section can take longer than the figure, since duplicateCorrelation fits
# a correlation model per feature. No network reconstruction is performed.

y <- t(as.matrix(datExpr))
gene_ids <- geneInfo_original$gene_id
ix <- match(gene_ids, rownames(y))
stopifnot(!anyNA(ix))
GS <- stats::cor(datExpr, MetaData_bin, use = "p")
GS_p_original <- WGCNA::corPvalueStudent(GS, nSamples)
MM <- stats::cor(datExpr, MEs, use = "p")
MM_p_original <- WGCNA::corPvalueStudent(MM, nSamples)

# Verify old input really is the one derived from this workspace.
for (tr in traits) {
  check_equal(geneInfo_original[[paste0("GS.", tr)]], GS[gene_ids, tr], paste0("GS.", tr))
  check_equal(geneInfo_original[[paste0("p.GS.", tr)]], GS_p_original[ix, match(tr, colnames(GS))], paste0("p.GS.", tr))
}
for (me in colnames(MEs)) {
  mod <- sub("^ME", "", me)
  idx <- which(geneInfo_original$moduleColor == me)
  ids <- gene_ids[idx]
  check_equal(geneInfo_original[[paste0("MM.", mod)]][idx], MM[ids, me], paste0("MM.", mod))
  check_equal(geneInfo_original[[paste0("p.MM.", mod)]][idx], MM_p_original[match(ids, rownames(MM)), match(me, colnames(MM))], paste0("p.MM.", mod))
}

# UPDATED: copy original file to preserve downstream schema and annotations.
# Off-module p.MM columns are set to NA, not misleadingly labelled as adjusted.
geneInfo <- geneInfo_original
for (nm in grep("^p\\.MM\\.", names(geneInfo), value = TRUE)) geneInfo[[nm]] <- NA_real_

for (tr in traits) {
  design <- binary_design(MetaData_bin[, tr])
  fit <- fit_with_genet(y, design, paste0("GS_", tr))
  p <- slope_pvalues(fit)[gene_ids]
  if (any(!is.finite(p))) warning("Non-finite GS p-values for ", tr, "; inspect before interpreting selection.")
  if (any(!is.finite(p) & abs(geneInfo_original[[paste0("GS.", tr)]]) > 0.2, na.rm = TRUE))
    stop("Non-finite adjusted GS p-values among eligible genes for ", tr, ".")
  geneInfo[[paste0("p.GS.", tr)]] <- unname(p)
}

for (me in colnames(MEs)) {
  mod <- sub("^ME", "", me)
  idx <- which(geneInfo$moduleColor == me)
  ids <- gene_ids[idx]
  if (!length(ids)) next
  design <- model.matrix(~ eigengene, data = data.frame(eigengene = MEs[[me]], row.names = MetaData$id))
  fit <- fit_with_genet(y[ids, , drop = FALSE], design, paste0("MM_", mod))
  p <- slope_pvalues(fit)[ids]
  if (any(!is.finite(p))) warning("Non-finite MM p-values for ", me, "; inspect before interpreting selection.")
  if (any(!is.finite(p) & abs(geneInfo_original[[paste0("MM.", mod)]][idx]) > 0.8, na.rm = TRUE))
    stop("Non-finite adjusted MM p-values among eligible genes for ", me, ".")
  geneInfo[[paste0("p.MM.", mod)]][idx] <- unname(p)
}
write.csv(geneInfo, file.path(out_dir, "geneInfo.vst.outliers.genet.csv"))
write.csv(bind_rows(correlation_log), file.path(out_dir, "within_genet_correlations.csv"), row.names = FALSE)

#### 7. Exactly the original clusterProfiler gene selection ####
# UPDATED: compare gene IDs, not merely totals. Same abs(MM) and abs(GS),
# same nominal p-values, same OR across six traits as your GO script.
# Implement vectorized own-module lookup instead of rowwise get(); same filter.
select_GO_genes <- function(info) {
  own_mm <- own_p <- rep(NA_real_, nrow(info))
  for (me in unique(info$moduleColor)) {
    idx <- which(info$moduleColor == me)
    mod <- sub("^ME", "", me)
    own_mm[idx] <- info[[paste0("MM.", mod)]][idx]
    own_p[idx] <- info[[paste0("p.MM.", mod)]][idx]
  }
  trait_pass <- sapply(conditions, function(tr) {
    abs(info[[paste0("GS.", tr)]]) > 0.2 & info[[paste0("p.GS.", tr)]] < 0.05
  })
  keep <- !is.na(own_mm) & abs(own_mm) > 0.8 & !is.na(own_p) & own_p < 0.05 &
    rowSums(trait_pass, na.rm = TRUE) > 0
  info[keep, c("gene_id", "moduleColor", "moduleCluster"), drop = FALSE]
}
GO_original <- select_GO_genes(geneInfo_original)
GO_genet <- select_GO_genes(geneInfo)
message("Original selected genes: ", nrow(GO_original), "; genet-adjusted: ", nrow(GO_genet))
# Original GO script comment says 6394; report mismatch rather than hide it.
if (nrow(GO_original) != 6394L) warning("Original selection does not reproduce the comment of 6394 genes. Verify the exact historical GO input and filtering version.")
write.csv(GO_original, file.path(out_dir, "GO_selected_genes.original.csv"), row.names = FALSE)
write.csv(GO_genet, file.path(out_dir, "GO_selected_genes.genet.csv"), row.names = FALSE)
GO_comparison <- bind_rows(lapply(as.character(1:9), function(cl) {
  a <- unique(GO_original$gene_id[GO_original$moduleCluster == cl])
  b <- unique(GO_genet$gene_id[GO_genet$moduleCluster == cl])
  shared <- intersect(a, b)
  data.frame(moduleCluster = cl, n_original = length(a), n_genet = length(b),
             n_shared = length(shared), n_lost = length(setdiff(a, b)), n_gained = length(setdiff(b, a)),
             percent_retained = if (length(a)) 100 * length(shared) / length(a) else NA_real_,
             jaccard = if (length(union(a, b))) length(shared) / length(union(a, b)) else NA_real_,
             rerun_GO = !setequal(a, b))
}))
write.csv(GO_comparison, file.path(out_dir, "GO_gene_selection_comparison.csv"), row.names = FALSE)
GO_changes <- full_join(mutate(GO_original, original = TRUE), mutate(GO_genet, genet = TRUE),
                        by = c("gene_id", "moduleColor", "moduleCluster")) %>%
  mutate(original = replace_na(original, FALSE), genet = replace_na(genet, FALSE),
         status = case_when(original & genet ~ "retained", original ~ "lost", TRUE ~ "gained"))
write.csv(GO_changes, file.path(out_dir, "GO_gene_selection_details.csv"), row.names = FALSE)
print(GO_comparison)
if (any(GO_comparison$rerun_GO)) {
  message("Rerun clusterProfiler for clusters: ", paste(GO_comparison$moduleCluster[GO_comparison$rerun_GO], collapse = ", "))
} else message("All GO gene sets are identical: no ORA rerun required if background and annotation are unchanged.")

# Save only updated objects, not the entire large workspace or TOMs.
saveRDS(list(moduleTraitCor = moduleTraitCor, moduleTraitPvalue = moduleTraitPvalue,
             moduleCluster = moduleCluster, expressionProfile_data = expressionProfile_data,
             cluster_letters = cluster_letters, fit2 = fit2, GO_comparison = GO_comparison),
        file.path(out_dir, "WGCNA_genet_results.rds"))
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
