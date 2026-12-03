# ==============================================================================
# HELLS-CIN2-3 | 03_GO_KEGG_analysis.R
# GO and KEGG over-representation analysis (ORA); Figure 1E-F.
# Reconstructed from manuscript Sections 2.3 and 3.1; NOT the original script.
# Run from the repository root after successful completion of script 02:
#   Rscript scripts/03_GO_KEGG_analysis.R
# R version reported in manuscript: 4.2.0
# Required packages: clusterProfiler, AnnotationDbi, org.Hs.eg.db
# KEGG online annotation requires internet access and may change over time.
# Unreported settings (background, size limits, ID mapping, number of plotted
# terms and figure layout) are reconstruction choices, not original settings.
# ============================================================================
options(stringsAsFactors = FALSE)
if (!file.exists("README.md") || !dir.exists("scripts") || !dir.exists("data")) {
  stop("Run this script from the HELLS-CIN2-3 repository root.")
}
out_dir <- file.path("results", "03_GO_KEGG_analysis")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
complete_file <- file.path(out_dir, "analysis_complete.txt")
if (file.exists(complete_file)) unlink(complete_file)
required <- c("clusterProfiler", "AnnotationDbi", "org.Hs.eg.db")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install the required packages: ", paste(missing, collapse = ", "))

# Manuscript criterion and documented reconstruction choices.
p_cutoff <- 0.05
min_size <- 10L
max_size <- 500L
n_go_plot <- 5L     # Up to five nominally enriched terms per GO ontology.
n_kegg_plot <- 8L   # Up to eight nominally enriched KEGG pathways.
expected_overlap <- 179L  # Comparison reference ONLY; never used to select genes.

# ------------------------------------------------------------------------------
# 1. Load the actual three-way intersection and the tested gene universe.
# The original enrichment background is not specified in the manuscript.
# Reconstruction: all genes with finite limma logFC and nominal P values,
# restricted to genes that can be mapped unambiguously to Entrez IDs.
# ------------------------------------------------------------------------------
prev <- file.path("results", "02_DEG_analysis")
needed <- file.path(prev, c("analysis_complete.txt", "overlap_genes.txt",
                           "overlap_DEGs.csv", "limma_all_genes.csv"))
if (!all(file.exists(needed))) {
  stop("Complete script 02 with the archived GeneCards gene lists first. Missing: ",
       paste(needed[!file.exists(needed)], collapse = ", "))
}
if (any(file.info(needed[-1L])$mtime > file.info(needed[1L])$mtime)) {
  stop("Script 02 outputs are newer than its completion marker. Rerun script 02.")
}
foreground <- trimws(readLines(needed[2L], encoding = "UTF-8", warn = FALSE))
foreground <- foreground[nzchar(foreground)]
if (!length(foreground) || anyDuplicated(foreground)) {
  stop("Empty or duplicated intersection genes. Inspect script 02 outputs.")
}
all_deg <- read.csv(needed[4L], check.names = FALSE)
overlap_deg <- read.csv(needed[3L], check.names = FALSE)
if (!all(c("gene_symbol", "logFC", "P.Value", "regulation") %in% names(all_deg)) ||
    !all(c("gene_symbol", "logFC", "P.Value") %in% names(overlap_deg)) ||
    anyNA(all_deg$gene_symbol) || anyDuplicated(all_deg$gene_symbol) ||
    any(!nzchar(all_deg$gene_symbol)) || !is.numeric(all_deg$logFC) ||
    !is.numeric(all_deg$P.Value)) stop("Invalid upstream DEG tables.")
if (anyNA(overlap_deg$gene_symbol) || anyDuplicated(overlap_deg$gene_symbol) ||
    !setequal(foreground, overlap_deg$gene_symbol)) {
  stop("The upstream overlap list and overlap DEG table disagree.")
}
valid <- is.finite(all_deg$logFC) & is.finite(all_deg$P.Value) &
  all_deg$P.Value >= 0 & all_deg$P.Value <= 1
background <- sort(unique(all_deg$gene_symbol[valid]))
qualified <- all_deg$gene_symbol[valid & abs(all_deg$logFC) > 0.5 & all_deg$P.Value < 0.05]
if (!all(foreground %in% qualified)) stop("Overlap includes genes outside the DEG criterion.")
if (length(foreground) != expected_overlap) {
  warning("Observed overlap: ", length(foreground), "; manuscript: 179. ",
          "Proceeding with the computed list; inspect script 02 reproduction checks.")
}

# ------------------------------------------------------------------------------
# 2. Map symbols to Entrez IDs, retaining a full mapping audit.
# Reconstruction: exclude symbols with zero or multiple distinct Entrez IDs;
# deduplicate Entrez IDs in both foreground and background. Multiple symbols
# mapping to the same ID are recorded, rather than counted more than once.
# No silent alias conversion or manual addition of genes.
# ------------------------------------------------------------------------------
orgdb <- org.Hs.eg.db::org.Hs.eg.db
known <- intersect(background, AnnotationDbi::keys(orgdb, keytype = "SYMBOL"))
if (!length(known)) stop("No background symbols found in org.Hs.eg.db.")
map <- AnnotationDbi::select(orgdb, keys = known, keytype = "SYMBOL",
                            columns = "ENTREZID")
map <- unique(map[, c("SYMBOL", "ENTREZID")])
map <- map[!is.na(map$ENTREZID) & nzchar(map$ENTREZID), , drop = FALSE]
map$ENTREZID <- as.character(map$ENTREZID)
map$in_foreground <- map$SYMBOL %in% foreground
write.csv(map, file.path(out_dir, "all_symbol_entrez_mappings.csv"), row.names = FALSE)
by_symbol <- split(map$ENTREZID, map$SYMBOL)
audit <- data.frame(gene_symbol = background,
                    in_foreground = background %in% foreground,
                    stringsAsFactors = FALSE)
audit$n_entrez_ids <- vapply(background, function(x) length(by_symbol[[x]]), integer(1))
audit$entrez_ids <- vapply(background, function(x) {
  paste(sort(unique(by_symbol[[x]])), collapse = ";")
}, character(1))
audit$status <- ifelse(audit$n_entrez_ids == 0L, "Unmapped",
                       ifelse(audit$n_entrez_ids == 1L, "Retained", "Ambiguous_excluded"))
write.csv(audit, file.path(out_dir, "gene_mapping_audit.csv"), row.names = FALSE)
write.csv(audit[audit$in_foreground, ], file.path(out_dir, "foreground_mapping_audit.csv"), row.names = FALSE)
retained <- audit[audit$status == "Retained", , drop = FALSE]
fg_ids <- sort(unique(retained$entrez_ids[retained$in_foreground]))
bg_ids <- sort(unique(retained$entrez_ids))
if (!length(fg_ids) || !all(fg_ids %in% bg_ids) || length(fg_ids) >= length(bg_ids)) {
  stop("Invalid mapped foreground/background. Inspect the gene mapping audit.")
}
writeLines(fg_ids, file.path(out_dir, "foreground_entrez_ids.txt"))
writeLines(bg_ids, file.path(out_dir, "background_entrez_ids.txt"))
# Plot labels are derived only from foreground symbols actually mapped to IDs.
fg_map <- retained[retained$in_foreground, , drop = FALSE]
label_by_id <- vapply(split(fg_map$gene_symbol, fg_map$entrez_ids), function(x) {
  paste(sort(unique(x)), collapse = "/")
}, character(1))
qc <- data.frame(metric = c("Input_overlap_symbols", "Mapped_foreground_symbols",
  "Unmapped_foreground_symbols", "Ambiguous_foreground_symbols", "Foreground_unique_Entrez",
  "Tested_background_symbols", "Background_unique_Entrez"),
  observed = c(length(foreground), nrow(fg_map),
    sum(audit$in_foreground & audit$status == "Unmapped"),
    sum(audit$in_foreground & audit$status == "Ambiguous_excluded"),
    length(fg_ids), length(background), length(bg_ids)),
  manuscript = c(expected_overlap, rep(NA_integer_, 6L)))
write.csv(qc, file.path(out_dir, "reproduction_check.csv"), row.names = FALSE)
if (nrow(fg_map) < length(foreground)) warning("Some foreground symbols were excluded; inspect mapping audit.")
write.csv(data.frame(input = needed, md5 = unname(tools::md5sum(needed))),
          file.path(out_dir, "input_checksums.csv"), row.names = FALSE)
writeLines(c(paste("Run date (UTC):", format(Sys.time(), tz = "UTC", usetz = TRUE)),
  "Background: all finite limma-tested genes, unambiguously mapped to Entrez ID.",
  "ID policy: exact SYMBOL mapping; exclude one-to-many and unmapped symbols.",
  paste("Nominal P cutoff:", p_cutoff), "Adjustment: BH within BP, CC, MF and KEGG separately.",
  paste("Gene set size range:", min_size, "to", max_size),
  paste("Maximum plotted terms per GO ontology:", n_go_plot),
  paste("Maximum plotted KEGG pathways:", n_kegg_plot),
  "GO annotation: installed org.Hs.eg.db; KEGG: online hsa data.",
  "The above unspecified settings are reconstruction choices, not verified original settings."),
  file.path(out_dir, "analysis_parameters.txt"))
write.csv(AnnotationDbi::metadata(orgdb), file.path(out_dir, "orgdb_metadata.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))

# ------------------------------------------------------------------------------
# 3. Enrichment and nominal-P filtering.
# Set package output cutoffs to 1 so nominally enriched terms are not removed
# by the adjusted-P/q-value display filter. Report adjusted P and q-value.
# The database-specific effective background is determined by clusterProfiler.
# ------------------------------------------------------------------------------
empty_result <- function() data.frame(ID = character(), Description = character(),
  GeneRatio = character(), BgRatio = character(), pvalue = numeric(),
  p.adjust = numeric(), qvalue = numeric(), geneID = character(), Count = integer())
format_result <- function(obj, category) {
  d <- if (is.null(obj)) empty_result() else as.data.frame(obj)
  if (!nrow(d) && !all(names(empty_result()) %in% names(d))) d <- empty_result()
  if (!all(names(empty_result()) %in% names(d))) stop("Unexpected enrichment result columns.")
  d$ontology <- rep(category, nrow(d))
  d$gene_symbols <- vapply(strsplit(as.character(d$geneID), "/", fixed = TRUE),
    function(ids) paste(unname(label_by_id[ids]), collapse = ";"), character(1))
  d$nominal_significant <- is.finite(d$pvalue) & d$pvalue < p_cutoff
  d$BH_significant <- is.finite(d$p.adjust) & d$p.adjust < p_cutoff
  d[order(d$pvalue, d$p.adjust, d$ID, na.last = TRUE), , drop = FALSE]
}
export_result <- function(d, prefix) {
  write.csv(d, file.path(out_dir, paste0(prefix, "_all_terms.csv")), row.names = FALSE)
  sig <- d[d$nominal_significant, , drop = FALSE]
  write.csv(sig, file.path(out_dir, paste0(prefix, "_nominal_P_lt_0.05.csv")), row.names = FALSE)
  sig
}
go_objects <- list()
go_all <- list()
go_sig <- list()
for (ont in c("BP", "CC", "MF")) {
  message("Running GO ", ont, " enrichment...")
  obj <- clusterProfiler::enrichGO(gene = fg_ids, OrgDb = orgdb, keyType = "ENTREZID",
    ont = ont, universe = bg_ids, pvalueCutoff = 1, pAdjustMethod = "BH",
    qvalueCutoff = 1, minGSSize = min_size, maxGSSize = max_size, readable = FALSE)
  go_objects[ont] <- list(obj)
  go_all[[ont]] <- format_result(obj, ont)
  go_sig[[ont]] <- export_result(go_all[[ont]], paste0("GO_", ont))
}
saveRDS(go_objects, file.path(out_dir, "GO_enrichment_objects.rds"))
# Some package versions add columns, so bind a stable common result schema.
common_cols <- c(names(empty_result()), "ontology", "gene_symbols", "nominal_significant", "BH_significant")
combine_go <- function(x) do.call(rbind, lapply(x, function(d) d[, common_cols, drop = FALSE]))
go_all_combined <- combine_go(go_all)
go_sig_combined <- combine_go(go_sig)
write.csv(go_all_combined, file.path(out_dir, "GO_all_terms.csv"), row.names = FALSE)
write.csv(go_sig_combined, file.path(out_dir, "GO_nominal_P_lt_0.05.csv"), row.names = FALSE)

# ------------------------------------------------------------------------------
# 4. Circular gene-to-term network for nominally enriched terms.
# Reconstructed figure layout (not claimed to reproduce original styling).
# Terms are ranked by nominal P, then adjusted P and ID. All mapped genes
# belonging to displayed terms are included; links show membership only.
# Export node and edge tables to make every plotted relationship auditable.
# Uses base R graphics to avoid version-specific cnetplot argument changes.
# ------------------------------------------------------------------------------
plot_network <- function(d, filename, title, prefix) {
  edge_list <- lapply(seq_len(nrow(d)), function(i) {
    ids <- unique(strsplit(as.character(d$geneID[i]), "/", fixed = TRUE)[[1L]])
    data.frame(term_id = rep(as.character(d$ID[i]), length(ids)), entrez_id = ids,
               stringsAsFactors = FALSE)
  })
  edges <- if (length(edge_list)) unique(do.call(rbind, edge_list)) else
    data.frame(term_id = character(), entrez_id = character())
  edges$gene_symbol <- unname(label_by_id[edges$entrez_id])
  if (anyNA(edges$gene_symbol)) stop("Unexpected non-foreground ID in enrichment result.")
  write.csv(d, file.path(out_dir, paste0(prefix, "_plotted_terms.csv")), row.names = FALSE)
  write.csv(edges, file.path(out_dir, paste0(prefix, "_gene_term_edges.csv")), row.names = FALSE)
  genes <- unique(edges$entrez_id[order(edges$gene_symbol, edges$entrez_id)])
  palette <- c(BP = "#3B82B6", CC = "#268C75", MF = "#A269B7", KEGG = "#C65C3C")
  pdf_height <- max(9, min(24, 5 + length(genes) * 0.10))
  grDevices::pdf(file.path(out_dir, filename), width = 15, height = pdf_height,
                 useDingbats = FALSE)
  on.exit(grDevices::dev.off(), add = TRUE)
  graphics::par(mar = c(2, 2, 4, 2), xpd = NA)
  graphics::plot.new()
  graphics::plot.window(xlim = c(-2.0, 3.1), ylim = c(-1.40, 1.40))
  graphics::title(main = title, cex.main = 1.3)
  if (!nrow(d) || !length(genes)) {
    graphics::text(0.5, 0, "No terms met nominal P < 0.05.")
    return(invisible(NULL))
  }
  # Left and right arcs of the same conceptual circle; links bend inward.
  arc <- function(a, b, n) if (n == 1L) mean(c(a, b)) else seq(a, b, length.out = n)
  ga <- arc(2*pi/3, 4*pi/3, length(genes))
  ta <- arc(pi/3, -pi/3, nrow(d))
  gx <- cos(ga); gy <- sin(ga)
  tx <- cos(ta); ty <- sin(ta)
  term_colors <- unname(palette[d$ontology])
  for (j in seq_len(nrow(edges))) {
    g <- match(edges$entrez_id[j], genes)
    k <- match(edges$term_id[j], d$ID)
    t <- seq(0, 1, length.out = 35)
    # Quadratic Bezier curve with the center as its control point.
    graphics::lines((1-t)^2 * gx[g] + t^2 * tx[k],
                    (1-t)^2 * gy[g] + t^2 * ty[k],
                    col = grDevices::adjustcolor(term_colors[k], alpha.f = 0.18), lwd = 0.65)
  }
  graphics::points(gx, gy, pch = 21, bg = "grey65", col = "grey40", cex = 0.65)
  graphics::points(tx, ty, pch = 21, bg = term_colors, col = "white", cex = 1.5)
  # Place labels in aligned columns with leader lines. All gene labels are shown.
  yl <- if (length(genes) == 1L) 0 else seq(1.14, -1.14, length.out = length(genes))
  yr <- if (nrow(d) == 1L) 0 else seq(1.14, -1.14, length.out = nrow(d))
  graphics::segments(gx, gy, -1.18, yl, col = "grey70", lwd = 0.4)
  graphics::text(-1.21, yl, unname(label_by_id[genes]), adj = 1,
                 cex = if (length(genes) > 80L) 0.55 else 0.70)
  graphics::segments(tx, ty, 1.18, yr, col = term_colors, lwd = 0.65)
  term_labels <- vapply(seq_len(nrow(d)), function(i) {
    paste(c(strwrap(as.character(d$Description[i]), width = 39),
      sprintf("%s | P = %.2g | FDR = %s", d$ID[i], d$pvalue[i],
        ifelse(is.finite(d$p.adjust[i]), formatC(d$p.adjust[i], digits = 2, format = "g"), "NA"))),
      collapse = "\n")
  }, character(1))
  graphics::text(1.23, yr, term_labels, adj = c(0, 0.5), cex = 0.69, col = "grey20")
  graphics::legend("bottom", inset = -0.04, legend = unique(d$ontology),
    col = unname(palette[unique(d$ontology)]), pch = 19, horiz = TRUE, bty = "n", cex = 0.9)
  graphics::mtext("Nominal P < 0.05; links indicate gene membership, not causal relationships.",
                  side = 1, line = 0.5, cex = 0.75)
  invisible(NULL)
}
go_plot <- combine_go(lapply(go_sig, head, n = n_go_plot))
plot_network(go_plot, "Figure_1E_GO_circular.pdf", "GO enrichment: gene-term network", "GO")

# ------------------------------------------------------------------------------
# 5. KEGG ORA (online human annotation; Entrez IDs match human KEGG IDs).
# Keep GO outputs if the online request fails; do not silently substitute a
# different pathway database or mark the script complete.
# ------------------------------------------------------------------------------
message("Running KEGG enrichment (requires online KEGG annotation)...")
kegg_obj <- tryCatch(clusterProfiler::enrichKEGG(gene = fg_ids, organism = "hsa",
  keyType = "kegg", universe = bg_ids, pvalueCutoff = 1, pAdjustMethod = "BH",
  qvalueCutoff = 1, minGSSize = min_size, maxGSSize = max_size,
  use_internal_data = FALSE), error = function(e) {
    stop("KEGG enrichment failed; GO outputs have been saved. ", conditionMessage(e), call. = FALSE)
  })
if (is.null(kegg_obj)) warning("KEGG returned no enrichment object; inspect mapping and online access.")
kegg_all <- format_result(kegg_obj, "KEGG")
kegg_sig <- export_result(kegg_all, "KEGG")
saveRDS(kegg_obj, file.path(out_dir, "KEGG_enrichment_object.rds"))
plot_network(head(kegg_sig, n_kegg_plot), "Figure_1F_KEGG_circular.pdf",
             "KEGG enrichment: gene-pathway network", "KEGG")
summary <- data.frame(category = c("BP", "CC", "MF", "KEGG"),
  returned_terms = c(vapply(go_all, nrow, integer(1)), nrow(kegg_all)),
  nominal_P_lt_0.05 = c(vapply(go_sig, nrow, integer(1)), nrow(kegg_sig)),
  BH_P_lt_0.05 = c(vapply(go_all, function(d) sum(d$BH_significant), integer(1)),
                  as.integer(sum(kegg_all$BH_significant))))
write.csv(summary, file.path(out_dir, "enrichment_summary.csv"), row.names = FALSE)
print(summary, row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
if (is.null(kegg_obj)) stop("KEGG returned NULL. No completion marker written; investigate before release.")
writeLines(c("All requested stages executed.",
  "This marker does not certify reproduction of the original manuscript.",
  "Review mapping, enrichment results, original settings and database versions."), complete_file)
message("Analysis finished. Inspect results/03_GO_KEGG_analysis/ before proceeding.")
