# ==============================================================================
# HELLS-CIN2-3 | 02_DEG_analysis.R
# Differential expression and biological-context gene-set intersection
# Manuscript Sections 2.1, 2.2 and 3.1; Figure 1A-D.
# Reconstructed from the manuscript, NOT the recovered original script.
# Run from the repository root after 01_Data_preprocessing.R:
#   Rscript scripts/02_DEG_analysis.R
#
# Required packages: limma, ggplot2, pheatmap, VennDiagram
# R version reported in manuscript: 4.2.0
# GeneCards inputs must be the archived, already filtered gene symbol lists
# (relevance score > 2.0), one symbol per line, no header. Do not substitute
# invented or current gene sets and present them as the original inputs.
# ==============================================================================

options(stringsAsFactors = FALSE)
required_packages <- c("limma", "ggplot2", "pheatmap", "VennDiagram")
missing_packages <- required_packages[!vapply(required_packages,
  requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) {
  stop("Install the required packages: ", paste(missing_packages, collapse = ", "))
}
if (!file.exists("README.md") || !dir.exists("scripts") || !dir.exists("data")) {
  stop("Run this script from the HELLS-CIN2-3 repository root.")
}

# Fixed manuscript thresholds; the BH-adjusted P value is reported but is
# not used for the original exploratory DEG inclusion criterion.
lfc_cutoff <- 0.5
p_cutoff <- 0.05
n_top <- 50L
processed_dir <- file.path("data", "processed")
out_dir <- file.path("results", "02_DEG_analysis")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
expr_file <- file.path(processed_dir, "GSE63514_expression.rds")
info_file <- file.path(processed_dir, "GSE63514_sample_info.csv")
ferro_file <- file.path("data", "ferroptosis_genes.txt")
oxidative_file <- file.path("data", "oxidative_stress_genes.txt")
# Clear prior completion marker so stale output is not mistaken for a new run.
complete_file <- file.path(out_dir, "analysis_complete.txt")
if (file.exists(complete_file)) unlink(complete_file)

if (!all(file.exists(c(expr_file, info_file)))) {
  stop("Missing processed inputs. Run scripts/01_Data_preprocessing.R first.")
}
expr <- readRDS(expr_file)
info <- read.csv(info_file, colClasses = "character", check.names = FALSE)
if (!is.matrix(expr) || !is.numeric(expr) || any(!is.finite(expr)) ||
    is.null(rownames(expr)) || is.null(colnames(expr)) ||
    anyNA(rownames(expr)) || anyNA(colnames(expr)) ||
    any(!nzchar(rownames(expr))) || any(!nzchar(colnames(expr))) ||
    anyDuplicated(rownames(expr)) || anyDuplicated(colnames(expr)) ||
    nrow(expr) < 2L) {
  stop("Invalid gene-level expression matrix. Inspect preprocessing QC.")
}
if (!all(c("sample_id", "group") %in% names(info)) ||
    anyNA(info$sample_id) || anyDuplicated(info$sample_id) ||
    anyNA(info$group) || !setequal(info$sample_id, colnames(expr))) {
  stop("Sample metadata are incomplete or do not match expression columns.")
}
info <- info[match(colnames(expr), info$sample_id), , drop = FALSE]
if (!all(info$group %in% c("Normal", "CIN2_3"))) {
  stop("Unexpected group labels; expected Normal and CIN2_3 from script 01.")
}
group <- factor(info$group, levels = c("Normal", "CIN2_3"))
if (!identical(as.integer(table(group)), c(24L, 62L))) {
  stop("Expected 24 Normal and 62 CIN2_3 samples; inspect sample selection.")
}
if (!"HELLS" %in% rownames(expr)) stop("HELLS missing from input matrix.")
# No repeat log transformation, additional normalization or batch correction.
# Keep the gene-level scale established in script 01.
plot_group <- factor(ifelse(group == "Normal", "Normal", "CIN2/3"),
                     levels = c("Normal", "CIN2/3"))
group_colors <- c("Normal" = "#377EB8", "CIN2/3" = "#E64B35")

# ------------------------------------------------------------------------------
# 1. PCA (Figure 1A)
# Reconstruction choice: all retained genes, mean-centered but not scaled to
# unit variance. Constant genes are omitted (no contribution to PCA).
# No DEG or high-variance selection is applied before PCA.
# ------------------------------------------------------------------------------
gene_variance <- apply(expr, 1L, stats::var)
variable <- is.finite(gene_variance) & gene_variance > 0
if (sum(variable) < 2L) stop("Too few variable genes for PCA.")
pca <- stats::prcomp(t(expr[variable, , drop = FALSE]), center = TRUE,
                    scale. = FALSE, rank. = 2L)
if (ncol(pca$x) < 2L || sum(pca$sdev^2) <= 0) stop("PCA failed.")
pct <- 100 * pca$sdev^2 / sum(pca$sdev^2)
pca_df <- data.frame(sample_id = info$sample_id, group = plot_group,
                     PC1 = pca$x[, 1L], PC2 = pca$x[, 2L])
write.csv(pca_df, file.path(out_dir, "PCA_scores.csv"), row.names = FALSE)
write.csv(data.frame(PC = seq_along(pct), explained_variance_pct = pct),
          file.path(out_dir, "PCA_explained_variance.csv"), row.names = FALSE)
p_pca <- ggplot2::ggplot(pca_df, ggplot2::aes(x = PC1, y = PC2, color = group)) +
  ggplot2::geom_point(size = 2.6, alpha = 0.85) +
  ggplot2::scale_color_manual(values = group_colors) +
  ggplot2::labs(x = sprintf("PC1 (%.1f%%)", pct[1L]),
                y = sprintf("PC2 (%.1f%%)", pct[2L]), color = NULL) +
  ggplot2::theme_classic(base_size = 12)
ggplot2::ggsave(file.path(out_dir, "Figure_1A_PCA.pdf"), p_pca,
                width = 6, height = 5, units = "in")

# ------------------------------------------------------------------------------
# 2. limma differential expression (Figure 1B)
# Reconstruction choice: standard two-group, unadjusted linear model with
# ordinary empirical Bayes moderation (trend = FALSE, robust = FALSE).
# Positive logFC means higher expression in CIN2/3.
# ------------------------------------------------------------------------------
design <- stats::model.matrix(~ 0 + group)
colnames(design) <- levels(group)
rownames(design) <- info$sample_id
contrast <- limma::makeContrasts(CIN2_3 - Normal, levels = design)
fit <- limma::lmFit(expr, design)
fit <- limma::contrasts.fit(fit, contrast)
fit <- limma::eBayes(fit, trend = FALSE, robust = FALSE)
tab <- limma::topTable(fit, coef = 1L, number = Inf,
                       adjust.method = "BH", sort.by = "none")
if (nrow(tab) != nrow(expr)) stop("Incomplete limma output.")
tab <- data.frame(gene_symbol = rownames(tab), tab, row.names = NULL,
                  check.names = FALSE)
valid_test <- is.finite(tab$logFC) & is.finite(tab$P.Value)
selected <- valid_test & abs(tab$logFC) > lfc_cutoff & tab$P.Value < p_cutoff
tab$regulation <- ifelse(selected & tab$logFC > 0, "Upregulated",
                   ifelse(selected & tab$logFC < 0, "Downregulated",
                          ifelse(valid_test, "Not significant", "Not tested")))
# Deterministic output ranking by nominal P, absolute logFC, then gene symbol.
tab <- tab[order(tab$P.Value, -abs(tab$logFC), tab$gene_symbol, na.last = TRUE), ]
degs <- tab[tab$regulation %in% c("Upregulated", "Downregulated"), , drop = FALSE]
write.csv(tab, file.path(out_dir, "limma_all_genes.csv"), row.names = FALSE)
write.csv(degs, file.path(out_dir, "DEGs.csv"), row.names = FALSE)
writeLines(degs$gene_symbol, file.path(out_dir, "DEG_genes.txt"))
writeLines(degs$gene_symbol[degs$regulation == "Upregulated"],
           file.path(out_dir, "upregulated_genes.txt"))
writeLines(degs$gene_symbol[degs$regulation == "Downregulated"],
           file.path(out_dir, "downregulated_genes.txt"))

volcano <- tab[is.finite(tab$logFC) & is.finite(tab$P.Value), , drop = FALSE]
# Avoid an infinite plotting coordinate for P values rounded to zero;
# the underlying result table is never changed.
volcano$minus_log10_p <- -log10(pmax(volcano$P.Value, .Machine$double.xmin))
volcano$regulation <- factor(volcano$regulation,
  levels = c("Not significant", "Downregulated", "Upregulated"))
volcano <- volcano[order(volcano$regulation), , drop = FALSE]
p_volcano <- ggplot2::ggplot(volcano,
  ggplot2::aes(x = logFC, y = minus_log10_p, color = regulation)) +
  ggplot2::geom_point(size = 1.1, alpha = 0.65) +
  ggplot2::geom_vline(xintercept = c(-lfc_cutoff, lfc_cutoff),
                      linetype = "dashed", color = "grey45") +
  ggplot2::geom_hline(yintercept = -log10(p_cutoff),
                      linetype = "dashed", color = "grey45") +
  ggplot2::scale_color_manual(values = c("Not significant" = "grey75",
    "Downregulated" = "#377EB8", "Upregulated" = "#E64B35"), drop = FALSE) +
  ggplot2::labs(x = expression(log[2]~fold~change),
                y = expression(-log[10]~italic(P)), color = NULL) +
  ggplot2::theme_classic(base_size = 12)
ggplot2::ggsave(file.path(out_dir, "Figure_1B_Volcano.pdf"), p_volcano,
                width = 6.5, height = 5, units = "in")

# ------------------------------------------------------------------------------
# 3. Top 50 DEGs heatmap (Figure 1C)
# Reconstruction choices: nominal P ranking, row-wise Z score for display,
# complete-linkage Euclidean row clustering and fixed Normal/CIN2_3 columns.
# Row scaling is visualization-only, never an input to limma or WGCNA.
# ------------------------------------------------------------------------------
if (nrow(degs) < 2L) stop("Too few DEGs to generate a heatmap.")
heat_candidates <- degs$gene_symbol[gene_variance[degs$gene_symbol] > 0]
if (length(heat_candidates) < n_top) {
  warning("Fewer than 50 nonconstant DEGs; plotting available genes only.")
}
top_genes <- head(heat_candidates, n_top)
if (length(top_genes) < 2L) stop("Too few nonconstant DEGs for the heatmap.")
col_order <- order(group, info$sample_id)
heat <- expr[top_genes, col_order, drop = FALSE]
heat_z <- t(scale(t(heat)))
if (any(!is.finite(heat_z))) stop("Non-finite row Z scores.")
annotation <- data.frame(Group = plot_group[col_order],
                         row.names = info$sample_id[col_order])
write.csv(heat_z, file.path(out_dir, "top_DEG_heatmap_zscores.csv"))
write.csv(degs[match(top_genes, degs$gene_symbol), , drop = FALSE],
          file.path(out_dir, "top_DEG_heatmap_genes.csv"), row.names = FALSE)
pheatmap::pheatmap(heat_z, scale = "none", cluster_rows = TRUE,
  cluster_cols = FALSE, clustering_distance_rows = "euclidean",
  clustering_method = "complete", annotation_col = annotation,
  annotation_colors = list(Group = group_colors),
  gaps_col = sum(group == "Normal"), show_colnames = FALSE,
  color = grDevices::colorRampPalette(c("#2166AC", "#FFFFFF", "#B2182B"))(101),
  border_color = NA, fontsize_row = 7,
  filename = file.path(out_dir, "Figure_1C_Heatmap.pdf"), width = 8, height = 9)

# Reference values are comparison targets, never forced output. Report actual
# counts and numerical differences even if reconstructed results do not match.
qc <- data.frame(metric = c("PC1_variance_pct", "PC2_variance_pct",
    "DEGs", "Upregulated", "Downregulated"),
  observed = c(pct[1L], pct[2L], nrow(degs),
    sum(degs$regulation == "Upregulated"), sum(degs$regulation == "Downregulated")),
  manuscript = c(26.1, 10.1, 3151, 1755, 1396))
write_qc <- function(x) {
  x$difference <- x$observed - x$manuscript
  write.csv(x, file.path(out_dir, "reproduction_check.csv"), row.names = FALSE)
  print(x, row.names = FALSE)
}
write_qc(qc)
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))

# ------------------------------------------------------------------------------
# 4. Three-way intersection of DEGs and GeneCards annotation sets (Figure 1D)
# Input format: UTF-8 plain text, one gene symbol per line, no column header.
# These files are already filtered at relevance score > 2.0; this script
# cannot reconstruct historical database results from reported counts alone.
# Symbols are compared exactly after trimming whitespace; no silent aliases,
# uppercasing or gene-universe restriction of the full annotation sets.
# ------------------------------------------------------------------------------
missing_lists <- c(ferro_file, oxidative_file)[!file.exists(c(ferro_file, oxidative_file))]
if (length(missing_lists)) {
  stop("Figure 1A-C and DEG tables have been saved. Figure 1D is pending. ",
       "Supply the original, permitted GeneCards lists: ",
       paste(missing_lists, collapse = ", "), call. = FALSE)
}
read_gene_list <- function(path) {
  genes <- trimws(readLines(path, encoding = "UTF-8", warn = FALSE))
  genes <- sub("^\ufeff", "", genes)
  genes <- trimws(genes)
  genes <- genes[nzchar(genes)]
  if (!length(genes)) stop("Empty gene list: ", path)
  if (tolower(genes[1L]) %in% c("gene", "genes", "symbol", "gene_symbol", "gene symbol")) {
    stop("Remove the column header from: ", path)
  }
  if (any(!grepl("^[[:alnum:]][[:alnum:]._-]*$", genes)) ||
      any(toupper(genes) %in% c("NA", "NULL", "NONE"))) {
    stop("Invalid gene symbol or extra columns in ", path,
         ". Use one gene symbol per line.")
  }
  if (anyDuplicated(genes)) warning("Duplicate symbols removed from ", path)
  sort(unique(genes))
}
ferro <- read_gene_list(ferro_file)
oxidative <- read_gene_list(oxidative_file)
sets <- list(DEGs = degs$gene_symbol, Ferroptosis = ferro, `Oxidative stress` = oxidative)
overlap <- sort(Reduce(intersect, sets))
writeLines(overlap, file.path(out_dir, "overlap_genes.txt"))
write.csv(degs[match(overlap, degs$gene_symbol), , drop = FALSE],
          file.path(out_dir, "overlap_DEGs.csv"), row.names = FALSE)
# Save membership of every gene for auditable Venn region counts.
all_genes <- sort(unique(unlist(sets, use.names = FALSE)))
membership <- data.frame(gene_symbol = all_genes,
    DEG = all_genes %in% sets$DEGs, ferroptosis = all_genes %in% ferro,
    oxidative_stress = all_genes %in% oxidative)
write.csv(membership, file.path(out_dir, "gene_set_membership.csv"), row.names = FALSE)

venn_grob <- VennDiagram::venn.diagram(x = sets, filename = NULL,
  fill = c("#E64B35", "#4DBBD5", "#00A087"), alpha = 0.40,
  col = "grey35", cex = 1.15, cat.cex = 1.0, margin = 0.12,
  scaled = FALSE, disable.logging = TRUE)
grDevices::pdf(file.path(out_dir, "Figure_1D_Venn.pdf"), width = 7, height = 6)
tryCatch({grid::grid.newpage(); grid::grid.draw(venn_grob)},
         finally = grDevices::dev.off())

qc <- rbind(qc, data.frame(metric = c("Ferroptosis_genes", "Oxidative_stress_genes",
  "Three_way_overlap"), observed = c(length(ferro), length(oxidative), length(overlap)),
  manuscript = c(1141, 10475, 179)))
write_qc(qc)
if (any(round(qc$observed, 1L) != qc$manuscript)) {
  warning("Some reconstructed results differ from the manuscript. Review original ",
          "preprocessing, model, plotting settings and gene list provenance. ",
          "Do not alter data or thresholds simply to force agreement.")
}
if (!length(overlap)) warning("No overlapping genes; review input lists before enrichment.")
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
writeLines(c("All analysis stages executed.",
             "This marker does not certify reproduction of the manuscript.",
             "Inspect reproduction_check.csv before downstream analysis."), complete_file)
message("Analysis finished. Inspect results/02_DEG_analysis/ before proceeding.")
