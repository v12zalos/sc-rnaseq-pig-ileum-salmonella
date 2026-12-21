# Step 01: apply final labels to the original all-cell, B and T/ILC fits.
# Read the prepared QC object, original B/T objects and annotation records.
# Save seurat_all.RDS, seurat_b.RDS and seurat_t.RDS in objects/.
# Cluster numbers here refer to the fixed historical fits.

source("support.R")
start_step("01")

# 1. Load the prepared count checkpoint and the recorded annotation states.
# record contains historical inputs and expected labels for the comparisons.
record <- readRDS("inputs/recorded_annotation.rds")
if (!file.exists("objects/seurat_qc.RDS")) {
  stop('Run source("00_prepare_qc.R") first.')
}
all <- read_object("qc")
qc_counts <- GetAssayData(all, assay = "RNA", layer = "counts")
original_fit <- fit_fingerprint(all)

# The recovered all-cell predictions and cluster-16 split are fixed inputs here.
stopifnot(identical(colnames(all), rownames(record$all_transfer)))

# 2. Restore the recorded transfer metadata, then apply the final rules.
# Reference transfer and the cluster-16 split are inherited, not refitted.
all@meta.data <- record$all_transfer
all$is_17 <- all$harmony_clusters == 17
all$sub.cluster <- record$subclusters
all$annotation_level1 <- all$label_transfer
all$annotation_level1[all$sub.cluster %in% c("16_0", "16_1")] <- "Mono/macro"
all$annotation_level1[all$sub.cluster == "16_2"] <- "Dendritic cells"
all$annotation_level1[all$sub.cluster == "16_3"] <- "Other T-cells C16_3"
all$annotation_level1[all$seurat_clusters == 23] <- "Enterocytes"
all$annotation_level1[all$harmony_clusters == 17] <- "Other T-cells C17"
# Check both the final labels and the stored fit before saving.
verify_recorded_annotation(all, record$expected$all)
verify_fit(all, original_fit, "all", "01")
compare_metadata(
  all,
  record$expected$all,
  c("harmony_clusters", "sub.cluster", "annotation_level1"),
  "all"
)
all <- mark_historical(
  all,
  "seurat_qc.RDS",
  paste0(
    "Recovered all-cell transfer metadata and ",
    "subclusters; documented level-1 labels ",
    "reapplied."
  )
)
all@misc$reproduction$prepared_qc <- "objects/seurat_qc.RDS"
save_object(all, "all")
rm(all)
invisible(gc())

# 3. Handle the fixed B and T/ILC subsets in turn.
# x is the current subset; the same code then checks and saves each one.
# Later all-cell relabelling does not redefine these historical subsets.
for (name in c("b", "t")) {
  file <- if (name == "b") "seurat_b_transfer.RDS" else "seurat_t_transfer.RDS"
  x <- readRDS(file.path("inputs", file))
  original_fit <- fit_fingerprint(x)
  # Check cell identifiers and RNA counts against the QC input.
  lineage <- if (name == "b") "B cells" else "T/ILC cells"
  expected_cells <- rownames(record$all_transfer)[
    record$all_transfer$lineage_transfer == lineage
  ]
  stopifnot(setequal(colnames(x), expected_cells))
  check_counts(x, qc_counts)
  record_check(
    "01",
    paste(name, "RNA counts"),
    "MATCH",
    paste0(
      "Exact counts match the corresponding cells in ",
      "the QC checkpoint."
    )
  )

  # Start with historical subtype labels and apply the documented overrides.
  # Categories labelled T-B doublets remain in the historical analysis.
  x$annotation_level2 <- x$label_transfer_subtype
  if (name == "b") {
    x$annotation_level2[x$harmony_subclusters == "15"] <- "T-B cells doublets"
  } else {
    x$annotation_level2[
      x$harmony_subclusters %in% c("6", "10")
    ] <- "T-B cells doublets"
    # Named entries map original cluster IDs to final manual interpretations.
    # These assignments are meaningful for this stored clustering only.
    labels <- c(
      "9_0" = "Cytotoxic CD8 T cells",
      "9_1" = "NK cells CD8-",
      "12" = "NK cells CD8+",
      "8" = "Cycling CD4 and CD8 ab T",
      "4" = "Follicular CD4 ab T",
      "0" = "Non-naive CD4 ab T",
      "3" = "Non-naive CD4 ab T",
      "1" = "Non-naive CD8 ab T",
      "2" = "Naive CD8 T",
      "5" = "IFN-responsive CD8 T",
      "7" = "Other T cells"
    )
    for (cluster in names(labels)) {
      x$annotation_level2[x$harmony_subclusters == cluster] <- labels[[cluster]]
    }
    # Retain the final assignment to T cluster 5 in the historical script.
    x$annotation_level2 <- gsub("/", "_", x$annotation_level2, fixed = TRUE)
  }
  verify_recorded_annotation(x, record$expected[[name]])
  verify_fit(x, original_fit, name, "01")
  compare_metadata(
    x,
    record$expected[[name]],
    c(
      "harmony_clusters",
      "harmony_subclusters",
      "predicted.id",
      "prediction.score.max",
      "annotation_level2"
    ),
    name
  )
  # Here cluster numbers are historical, so no profile matching is needed.
  # These fields let marker exports match their original worksheet names.
  x$manual_cluster <- as.character(x$harmony_clusters)
  x$manual_subcluster <- as.character(x$harmony_subclusters)
  x <- mark_historical(
    x,
    file,
    paste0(
      "Documented final level-2 annotations ",
      "reapplied to the original clusters."
    )
  )
  save_object(x, name)
  rm(x)
  invisible(gc())
}
rm(qc_counts, record)
invisible(gc())
message(paste0(
  "01 finished: historical all/B/T fits ",
  "preserved; final annotations checked."
))
