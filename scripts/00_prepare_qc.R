# Step 00: reconstruct QC and prepare the collaborator's review material.
# Read the six initial CellBender objects and packaged historical checkpoints.
# Save objects/seurat_qc.RDS and objects/seurat_pre_qc_flagged.RDS.
# Write QC figures and their supporting tables in results/qc/.
# Historical fits are reused only after the reconstructed inputs match.

source("support.R")
source("helpers/qc_reporting.R")
start_step("00")
dir.create("results/qc", showWarnings = FALSE)
# Checkpoints: record agreement and stop immediately if an input differs.
check_qc <- function(ok, item, detail) {
  record_check("00", item, if (isTRUE(ok)) "MATCH" else "DIFFERENT", detail)
  if (!isTRUE(ok)) {
    stop(
      "00 stopped: ",
      item,
      " differs. See results/comparisons/00_summary.csv."
    )
  }
}

# 1. Identify samples and the two historical cell-name prefixes.
# Sample plus barcode identifies a cell; a barcode alone is not unique.
samples <- c(
  "C1i_BA8037",
  "C4i_BA8038",
  "C5i_BA8039",
  "S2i_BA8040",
  "S3i_BA8041",
  "S4i_BA8042"
)
prefixes <- c("C1", "C4", "C5", "S2", "S3", "S4")
initial_prefixes <- c("C1", "C2", "C3", "S1", "S2", "S3")

# These recorded calls are fixed inputs; DoubletFinder is not refitted here.
message(paste0(
  "Reading the saved DoubletFinder calls; this ",
  "large file can take a minute."
))
fits <- readRDS("inputs/qc/seurat_stringent_doubletfinder.RDS")
# lapply extracts the same metadata from each sample into a named list.
# DoubletFinder was run only on cells that passed stringent quality limits.
calls <- lapply(
  samples,
  function(sample) {
    x <- fits[[sample]]
    fields <- grep("^DF.classifications_", names(x[[]]), value = TRUE)
    scores <- grep("^pANN_", names(x[[]]), value = TRUE)
    stopifnot(
      length(fields) == 1L,
      length(scores) == 1L,
      !anyDuplicated(x$barcode)
    )
    data.frame(
      barcode = x$barcode,
      class = as.character(x[[fields, drop = TRUE]]),
      score = x[[scores, drop = TRUE]],
      original_call_column = fields
    )
  }
)
names(calls) <- samples
rm(fits)
invisible(gc())

# 2. Recover the original mitochondrial gene list (IDs and symbols).
mito <- read.table("inputs/qc/mito_genes.txt", header = TRUE, sep = "\t")
mito <- unique(na.omit(c(mito$ensmblID, mito$symbol)))
rna_parts <- raw_parts <- cell_tables <- summaries <- list()

# 3. Recalculate QC metrics on every initial cell, one sample at a time.
# RNA contains corrected counts; raw contains uncorrected RNA counts.
for (i in seq_along(samples)) {
  sample <- samples[i]
  message("QC: ", sample)
  x <- readRDS(
    file.path("inputs/qc", paste0("seurat_", sample, "_cellbender.RDS"))
  )
  counts <- GetAssayData(x, assay = "RNA", layer = "counts")
  stopifnot(
    all(x$sample_name == sample),
    identical(colnames(x), unname(x$barcode))
  )
  depth <- Matrix::colSums(counts)
  features <- Matrix::colSums(counts > 0)
  mito_genes <- intersect(mito, rownames(counts))
  stopifnot(length(mito_genes) > 0L)
  pct_mt <- Matrix::colSums(counts[mito_genes, , drop = FALSE]) / depth * 100
  # Stored metric; the original full BAMs are unavailable.
  nf <- x$nuclear_fraction
  # Every bound is inclusive. A cell must satisfy all seven limits.
  # The later five-cell gene filter has not yet been applied.
  # These are the recorded limits; their original derivation is undocumented.
  pass <- depth >= 750 & depth <= 50000 & features >= 200 & features <= 6000 &
    pct_mt <= 6 & nf >= .08 & nf <= .62
  stopifnot(!anyNA(pass))
  recorded <- calls[[sample]]
  check_qc(
    setequal(colnames(x)[pass], recorded$barcode),
    paste(sample, "stringent QC"),
    paste(
      sum(pass),
      paste0(
        "cells selected by recalculated metrics and ",
        "original thresholds."
      )
    )
  )
  # match aligns recorded calls to the current barcode order.
  # Failed-quality cells have no call: NA means not assessed, not singlet.
  call_index <- match(colnames(x), recorded$barcode)
  classification <- recorded$class[call_index]
  score <- recorded$score[call_index]
  stopifnot(all(classification[pass] %in% c("Singlet", "Doublet")))
  keep <- pass & !is.na(classification) & classification == "Singlet"
  # The first naming used C1/C2/C3/S1/S2/S3; the merge used sample labels.
  cell_ids <- paste0(prefixes[i], "_", initial_prefixes[i], "_", colnames(x))
  rna_parts[[sample]] <- counts
  raw_parts[[sample]] <- GetAssayData(x, assay = "raw", layer = "counts")
  colnames(rna_parts[[sample]]) <- colnames(raw_parts[[sample]]) <- cell_ids
  cell_tables[[sample]] <- data.frame(
    cell = cell_ids,
    sample = sample,
    barcode = colnames(x),
    condition = x$condition,
    nCount_RNA = as.numeric(depth),
    nFeature_RNA = as.numeric(features),
    percent.mt = as.numeric(pct_mt),
    nuclear_fraction = nf,
    pass_stringent_qc = as.logical(pass),
    recorded_DoubletFinder_class = classification,
    recorded_DoubletFinder_score = score,
    kept = as.logical(keep)
  )
  summaries[[sample]] <- data.frame(
    sample = sample,
    initial_cells = ncol(x),
    stringent_pass = sum(pass),
    doublets_removed = sum(pass & classification == "Doublet", na.rm = TRUE),
    final_singlets = sum(keep),
    mitochondrial_features = paste(mito_genes, collapse = ";"),
    recorded_call_column = recorded$original_call_column[1]
  )
  write.csv(
    do.call(rbind, summaries),
    "results/qc/sample_counts.csv",
    row.names = FALSE
  )
  # Release large objects between samples to limit RAM use.
  # invisible hides the memory-report printout, not the calculation.
  rm(x, counts)
  invisible(gc())
}

# 4. Assemble the full pre-QC population and its good/bad/retained flags.
# do.call(rbind, ...) stacks the per-sample metadata tables by row.
cells <- do.call(rbind, cell_tables)
rownames(cells) <- NULL
cells <- qc_flag_table(cells)
write.csv(cells, "results/qc/cell_decisions.csv", row.names = FALSE)
stopifnot(
  all(
    vapply(
      rna_parts,
      function(x) identical(rownames(x), rownames(rna_parts[[1]])),
      logical(1)
    )
  ),
  all(
    vapply(
      raw_parts,
      function(x) identical(rownames(x), rownames(raw_parts[[1]])),
      logical(1)
    )
  )
)
pre_counts <- do.call(cbind, rna_parts)
pre_raw_counts <- do.call(cbind, raw_parts)
rm(rna_parts, raw_parts, cell_tables, calls)
invisible(gc())
stopifnot(
  identical(colnames(pre_counts), cells$cell),
  identical(colnames(pre_raw_counts), cells$cell)
)
counts <- pre_counts[, cells$kept, drop = FALSE]
raw_counts <- pre_raw_counts[, cells$kept, drop = FALSE]

# Count expressing cells after singlet selection, across all six samples.
# Apply this gene rule to corrected RNA only; raw keeps its full genes.
expressing_cells <- Matrix::rowSums(counts > 0)
keep_genes <- expressing_cells >= 5
write.csv(
  data.frame(
    gene = rownames(counts),
    expressing_cells = expressing_cells,
    kept = keep_genes
  ),
  "results/qc/gene_filter.csv",
  row.names = FALSE
)
counts <- counts[keep_genes, , drop = FALSE]

# 5. Verify reconstructed counts before attaching historical processing.
message(paste0(
  "Checking the reconstructed counts against the ",
  "original QC checkpoint."
))
qc <- readRDS("inputs/seurat_qc.RDS")
original_fit <- fit_fingerprint(qc)
check_qc(
  setequal(colnames(counts), colnames(qc)),
  "Final cell membership",
  paste(ncol(counts), "reconstructed cells;", ncol(qc), "original cells.")
)
check_qc(
  setequal(rownames(counts), rownames(qc)),
  "RNA gene filter",
  paste(nrow(counts), "reconstructed genes;", nrow(qc), "original genes.")
)
# Align both genes and cells before comparing individual count values.
# Equal dimensions or similar cell counts alone would not establish identity.
counts <- counts[rownames(qc), colnames(qc), drop = FALSE]
check_qc(
  Matrix::nnzero(
    counts - GetAssayData(qc, assay = "RNA", layer = "counts")
  ) == 0L,
  "Corrected RNA counts",
  paste0(
    "Every reconstructed RNA count equals the ",
    "original QC checkpoint."
  )
)
check_qc(
  setequal(rownames(raw_counts), rownames(qc[["raw"]])),
  "Raw assay genes",
  "The original raw assay retains its full gene universe."
)
raw_counts <- raw_counts[rownames(qc[["raw"]]), colnames(qc), drop = FALSE]
check_qc(
  Matrix::nnzero(
    raw_counts - GetAssayData(qc, assay = "raw", layer = "counts")
  ) == 0L,
  "Raw RNA counts",
  paste0(
    "Every reconstructed raw count equals the ",
    "original QC checkpoint."
  )
)
aligned <- cells[match(colnames(qc), cells$cell), ]
check_qc(
  all(aligned$kept) && all(aligned$sample == qc$sample_name) &&
    all(aligned$condition == qc$condition),
  "Selected sample identities",
  paste0(
    "All selected cells retain their original ",
    "sample and condition."
  )
)
pct_delta <- max(abs(aligned$percent.mt - qc$percent.mt))
check_qc(
  pct_delta < 1e-10,
  "Mitochondrial percentage",
  paste("Maximum rounding difference", signif(pct_delta, 4))
)
check_qc(
  identical(aligned$nuclear_fraction, unname(qc$nuclear_fraction)),
  "Stored nuclear fraction",
  paste0(
    "The initial saved nuclear fractions agree ",
    "exactly with the original checkpoint."
  )
)
check_qc(
  identical(
    aligned$recorded_DoubletFinder_score,
    unname(qc$DoubletFinder.score)
  ),
  "Recorded DoubletFinder scores",
  paste0(
    "Saved per-cell scores agree exactly; calls ",
    "were not refitted."
  )
)

# Counts are reconstructed; normalized/scaled data and fits are inherited.
# Replace count storage without reordering the historical assay maps.
# The direct slots below are intentional: public setters can reorder layers.
# The preceding identity checks and following validity check protect this edit.
replace_counts <- function(assay, value) {
  if (inherits(assay, "Assay5")) {
    stopifnot(
      "counts" %in% names(assay@layers),
      identical(dim(value), dim(assay@layers[["counts"]]))
    )
    dimnames(value) <- dimnames(assay@layers[["counts"]])
    assay@layers[["counts"]] <- value
  } else {
    stopifnot(inherits(assay, "Assay"))
    assay@counts <- value
  }
  assay
}
qc@assays[["RNA"]] <- replace_counts(qc[["RNA"]], counts)
qc@assays[["raw"]] <- replace_counts(qc[["raw"]], raw_counts)
verify_fit(qc, original_fit, "QC", "00")
# Store which parts were recalculated and which historical state was reused.
qc@misc$qc_preparation <- list(
  step = "00_prepare_qc.R",
  initial_objects = "inputs/qc/",
  recalculated = paste0(
    "Count/gene metrics, mitochondrial percentage, ",
    "stringent filtering and gene prevalence."
  ),
  inherited = paste0(
    "Nuclear fractions, DoubletFinder ",
    "calls/scores, historical normalized/scaled ",
    "expression, metadata, integration, clustering ",
    "and embeddings."
  ),
  historical_fit_source = "inputs/seurat_qc.RDS",
  checks = "results/comparisons/00_summary.csv"
)
stopifnot(isTRUE(validObject(qc)), ncol(qc) == 45396L, nrow(qc) == 17645L)
message(paste0(
  "Saving the prepared QC object; this large ",
  "file can take a minute."
))
save_object(qc, "qc")
record_check(
  "00",
  "Historical processing",
  "INHERITED",
  paste0(
    "Integration, clustering, UMAPs and existing ",
    "standardized metadata retained after exact ",
    "count/membership checks."
  )
)
rm(qc, counts, raw_counts)
invisible(gc())

# 6. Prepare the full flagged object and its original pre-QC exploration.
# Good quality means threshold pass; qc_keep additionally requires singlet.
# The helper verifies counts, expression and coordinates before saving.
pre_qc <- prepare_pre_qc(cells, pre_counts, pre_raw_counts)
rm(pre_counts, pre_raw_counts)
invisible(gc())
message(paste0(
  "Saving all 62,017 cells with flags and the ",
  "original UMAP; compression for sharing can ",
  "take several minutes."
))
save_object(pre_qc, "pre_qc_flagged", compress = TRUE)

# 7. Draw sharing figures and retain plotting warnings in the audit trail.
with_recorded_warnings(
  write_qc_plots(pre_qc, do.call(rbind, summaries)),
  "00",
  "QC figure generation"
)
write_overview()
rm(pre_qc, cells)
invisible(gc())
message(paste0(
  "00 finished: final QC and full flagged pre-QC ",
  "objects saved; QC figures are in ",
  "results/qc/plots/."
))
