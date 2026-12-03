# ==============================================================================
# HELLS-CIN2-3 | 01_Data_preprocessing.R
# GEO data acquisition and gene-level expression preprocessing
#
# Reconstructed workflow based on manuscript Sections 2.1, 2.2 and 2.13
# and GEO records. This is not the recovered original analysis script.
# Reconstructed preprocessing choices must be verified before publication.
#
# Run from the repository root:
#   Rscript scripts/01_Data_preprocessing.R
#
# Reported study environment: R 4.2.0
# Required Bioconductor packages: GEOquery, Biobase
# If needed, install them in a compatible R/Bioconductor environment:
#   install.packages("BiocManager")
#   BiocManager::install(c("GEOquery", "Biobase"))
#
# Sources:
# https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE63514
# https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE138080
# https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL570
# https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL4133
# ==============================================================================

options(stringsAsFactors = FALSE, timeout = max(600, getOption("timeout")))

required_packages <- c("GEOquery", "Biobase")
missing_packages <- required_packages[!vapply(required_packages,
  requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) {
  stop("Install the required Bioconductor packages: ",
       paste(missing_packages, collapse = ", "))
}
if (!file.exists("README.md") || !dir.exists("scripts") ||
    !dir.exists("data")) {
  stop("Run this script from the HELLS-CIN2-3 repository root.")
}

raw_dir <- file.path("data", "raw")
processed_dir <- file.path("data", "processed")
qc_dir <- file.path(processed_dir, "qc")
for (d in c(raw_dir, processed_dir, qc_dir)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

# Reconstruction settings (not explicitly reported in the manuscript):
# - GPL annotations downloaded from GEO (submitter platform tables).
# - Exclude unannotated or ambiguous probes.
# - Exclude probes with non-finite expression in any retained sample.
# - Collapse multiple probes for a gene by their arithmetic mean on the
#   selected expression scale. No additional normalization is applied.
# - For GSE138080, log2-transform positive normalized intensities;
#   non-positive values are treated as missing before probe filtering.
# Verify these choices against archived original analysis files if available.

cohorts <- list(
  GSE63514 = list(platform = "GPL570", log2_transform = FALSE,
                 expected = c(Normal = 24L, CIN2 = 22L, CIN3 = 40L)),
  GSE138080 = list(platform = "GPL4133", log2_transform = TRUE,
                  expected = c(Normal = 10L, HGCIN = 15L))
)

# Download the processed Series Matrix, not the raw CEL or Agilent files.
get_series <- function(accession, platform) {
  series <- GEOquery::getGEO(accession, GSEMatrix = TRUE,
                             getGPL = FALSE, destdir = raw_dir)
  if (inherits(series, "ExpressionSet")) series <- list(series)
  matches <- vapply(series, function(eset) {
    identical(as.character(Biobase::annotation(eset)), platform)
  }, logical(1))
  if (sum(matches) != 1L) {
    stop(accession, ": expected exactly one ExpressionSet for ", platform)
  }
  series[[which(matches)]]
}

# Assign disease groups using sample titles in GEO, not expression values.
# Non-target samples remain in the audit file but are not analysed.
make_sample_info <- function(eset, accession, expected) {
  mat <- Biobase::exprs(eset)
  pheno <- Biobase::pData(eset)
  if (anyDuplicated(colnames(mat)) || anyDuplicated(rownames(pheno))) {
    stop(accession, ": duplicate sample identifiers")
  }
  if (!"title" %in% names(pheno) ||
      !all(colnames(mat) %in% rownames(pheno))) {
    stop(accession, ": missing sample titles or unmatched sample identifiers")
  }
  pheno <- pheno[colnames(mat), , drop = FALSE]
  title <- trimws(as.character(pheno$title))
  if (anyNA(title) || any(!nzchar(title))) {
    stop(accession, ": missing sample titles")
  }
  diagnosis <- rep("Excluded", length(title))
  if (accession == "GSE63514") {
    diagnosis[grepl("^Normal[-_ ]?[0-9]+$", title, ignore.case = TRUE)] <- "Normal"
    diagnosis[grepl("^CIN2[-_ ]?[0-9]+$", title, ignore.case = TRUE)] <- "CIN2"
    diagnosis[grepl("^CIN3[-_ ]?[0-9]+$", title, ignore.case = TRUE)] <- "CIN3"
  } else if (accession == "GSE138080") {
    diagnosis[grepl("^Normal[-_ ]?[0-9]+$", title, ignore.case = TRUE)] <- "Normal"
    diagnosis[grepl("^HGCIN[-_ ]?[0-9]+$", title, ignore.case = TRUE)] <- "HGCIN"
  } else {
    stop("Unsupported accession: ", accession)
  }
  included <- diagnosis %in% names(expected)
  group <- ifelse(diagnosis == "Normal", "Normal",
                  ifelse(included, "CIN2_3", NA_character_))
  info <- data.frame(sample_id = colnames(mat), title = title,
                     diagnosis = diagnosis, group = group, included = included)
  write.csv(info, file.path(qc_dir, paste0(accession, "_all_samples.csv")),
            row.names = FALSE, na = "")
  observed <- table(factor(diagnosis[included], levels = names(expected)))
  if (!identical(as.integer(observed), as.integer(expected))) {
    stop(accession, ": unexpected group counts. Expected ",
         paste(names(expected), expected, collapse = "; "),
         "; observed ", paste(names(observed), observed, collapse = "; "),
         ". Inspect the all-samples QC file before continuing.")
  }
  info <- info[included, c("sample_id", "title", "diagnosis", "group"), drop = FALSE]
  info <- info[order(match(info$group, c("Normal", "CIN2_3")),
                     info$sample_id), , drop = FALSE]
  rownames(info) <- NULL
  info
}

# Download platform annotation and map GEO probe IDs to unique gene symbols.
# GPL570 commonly uses 'Gene Symbol'; GPL4133 uses 'GENE_SYMBOL'.
# Normalize column names only, never expression values or probe IDs.
get_probe_annotation <- function(platform, probe_ids) {
  gpl <- GEOquery::getGEO(platform, AnnotGPL = FALSE, destdir = raw_dir)
  annotation <- GEOquery::Table(gpl)
  canonical_names <- tolower(gsub("[^[:alnum:]]", "", names(annotation)))
  id_col <- which(canonical_names == "id")
  symbol_col <- which(canonical_names == "genesymbol")
  if (length(id_col) != 1L || length(symbol_col) != 1L) {
    stop(platform, ": could not identify unique ID and Gene Symbol columns. ",
         "Available columns: ", paste(names(annotation), collapse = ", "))
  }
  ids <- trimws(as.character(annotation[[id_col]]))
  symbols <- trimws(as.character(annotation[[symbol_col]]))
  if (anyDuplicated(ids)) stop(platform, ": duplicated annotation IDs")
  matched <- match(probe_ids, ids)
  gene <- symbols[matched]
  # A valid symbol must be a single token; reject multi-gene assignments
  # (e.g. A /// B, A; B) and missing/placeholder annotations.
  valid <- !is.na(gene) & nzchar(gene) &
    !toupper(gene) %in% c("NA", "N/A", "NULL", "NONE", "---", "--", "-") &
    grepl("^[[:alnum:]][[:alnum:]._-]*$", gene)
  gene[!valid] <- NA_character_
  data.frame(probe_id = probe_ids, gene_symbol = gene,
             matched_platform = !is.na(matched), valid_symbol = valid)
}

# Summarize the distribution without using disease labels.
expression_summary <- function(mat, stage) {
  values <- as.numeric(mat)
  finite <- is.finite(values)
  q <- if (any(finite)) {
    quantile(values[finite], probs = c(0, .25, .5, .75, .99, 1), names = FALSE)
  } else rep(NA_real_, 6L)
  data.frame(stage = stage, rows = nrow(mat), samples = ncol(mat),
             non_finite = sum(!finite), non_positive = sum(values[finite] <= 0),
             minimum = q[1], q25 = q[2], median = q[3], q75 = q[4],
             q99 = q[5], maximum = q[6])
}

preprocess <- function(accession, config) {
  message("Processing ", accession, " (", config$platform, ")")
  eset <- get_series(accession, config$platform)
  sample_info <- make_sample_info(eset, accession, config$expected)
  mat <- Biobase::exprs(eset)[, sample_info$sample_id, drop = FALSE]
  if (!is.numeric(mat) || is.null(rownames(mat)) || anyDuplicated(rownames(mat))) {
    stop(accession, ": invalid probe-level matrix")
  }
  qc_before <- expression_summary(mat, "GEO_selected_samples")
  if (config$log2_transform) {
    # GSE138080 GEO VALUE: normalized signal intensities.
    # Log2 is a reconstruction assumption; no pseudocount is introduced.
    mat[!is.finite(mat) | mat <= 0] <- NA_real_
    mat <- log2(mat)
  }
  # GSE63514 GEO VALUE: normalized GC-RMA, base-2 log transformed.
  # Keep that scale unchanged, including any valid negative values.
  qc_after <- expression_summary(mat, "After_scale_handling")

  probe_map <- get_probe_annotation(config$platform, rownames(mat))
  complete <- rowSums(!is.finite(mat)) == 0L
  keep <- probe_map$valid_symbol & complete
  probe_map$complete_expression <- complete
  probe_map$retained <- keep
  write.csv(probe_map, file.path(qc_dir, paste0(accession, "_probe_mapping.csv")),
            row.names = FALSE, na = "")
  if (!any(keep)) stop(accession, ": no eligible annotated probes")

  # Reconstructed duplicate-probe policy: arithmetic mean for each gene.
  genes <- probe_map$gene_symbol[keep]
  summed <- rowsum(mat[keep, , drop = FALSE], group = genes, reorder = TRUE)
  counts <- table(factor(genes, levels = rownames(summed)))
  expr <- sweep(summed, 1L, as.numeric(counts), FUN = "/")
  if (any(!is.finite(expr)) || anyDuplicated(rownames(expr)) ||
      !identical(colnames(expr), sample_info$sample_id)) {
    stop(accession, ": gene-level matrix failed integrity checks")
  }
  if (!"HELLS" %in% rownames(expr)) {
    stop(accession, ": HELLS is absent after annotation; inspect the QC mapping")
  }
  write.csv(rbind(qc_before, qc_after, expression_summary(expr, "Gene_level")),
            file.path(qc_dir, paste0(accession, "_expression_summary.csv")),
            row.names = FALSE)
  write.csv(data.frame(gene_symbol = rownames(expr), n_probes = as.integer(counts)),
            file.path(qc_dir, paste0(accession, "_gene_probe_counts.csv")),
            row.names = FALSE)
  write.csv(data.frame(sample_info, HELLS = as.numeric(expr["HELLS", ])),
            file.path(qc_dir, paste0(accession, "_HELLS_expression.csv")),
            row.names = FALSE)

  # Use RDS for downstream R scripts to preserve matrix dimensions and IDs.
  # CSV exports are also provided for inspection or other software.
  saveRDS(expr, file.path(processed_dir, paste0(accession, "_expression.rds")))
  write.csv(expr, file.path(processed_dir, paste0(accession, "_expression.csv")))
  write.csv(sample_info, file.path(processed_dir, paste0(accession, "_sample_info.csv")),
            row.names = FALSE)
  message(accession, ": ", nrow(expr), " genes x ", ncol(expr), " samples")
  print(table(sample_info$group))
  invisible(data.frame(accession = accession, platform = config$platform,
                       normal = sum(sample_info$group == "Normal"),
                       CIN2_3 = sum(sample_info$group == "CIN2_3"),
                       original_probes = nrow(mat), retained_probes = sum(keep),
                       genes = nrow(expr), log2_transform = config$log2_transform))
}

# Process discovery and validation datasets independently.
# No cross-platform merging, batch correction, feature selection or
# outcome-driven preprocessing is performed in this script.
summary_table <- do.call(rbind, lapply(names(cohorts), function(accession) {
  preprocess(accession, cohorts[[accession]])
}))
write.csv(summary_table, file.path(qc_dir, "preprocessing_summary.csv"),
          row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(qc_dir, "sessionInfo.txt"))
message("Preprocessing complete. Inspect all QC files before downstream analysis.")
print(summary_table, row.names = FALSE)
