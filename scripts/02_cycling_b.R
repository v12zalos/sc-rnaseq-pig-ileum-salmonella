# Step 02: recover the cycling-B population and apply its fine labels.
# Read the annotated B object and the packaged original cycling-B fit.
# Save objects/seurat_cycling_b.RDS with the original cells and embeddings.
# Fine cluster labels are available; original per-cell phase scores are not.

source("support.R")
start_step("02")

# 1. Verify that the recovered fit contains exactly the cycling B cells.
# Use the B subtype annotation, rather than a fresh cluster-based selection.
cycling <- readRDS("inputs/seurat_cycling_b.RDS")
original_fit <- fit_fingerprint(cycling)
b <- read_object("b")
expected_cells <- colnames(b)[b$annotation_level2 == "Cycling B cells"]
stopifnot(ncol(cycling) == 14601L, setequal(colnames(cycling), expected_cells))
check_counts(cycling, GetAssayData(b, assay = "RNA", layer = "counts"))
record_check(
  "02",
  "Cycling-B membership and RNA counts",
  "MATCH",
  paste0(
    "The same 14,601 cells selected by the ",
    "historical B annotation, with identical RNA ",
    "counts."
  )
)
rm(b)
invisible(gc())

# 2. Map nine historical clusters to eight documented fine labels.
# The names describe cluster interpretations, not newly scored cell phases.
labels <- c(
  "0" = "Proliferative G2M/S cells",
  "1" = "Proliferative G2M-phase cells",
  "2" = "Proliferative S-phase B cells",
  "3" = "Transitioning proliferative B cells",
  "4" = "Proliferative S-phase B cells",
  "5" = "Memory-like B cell",
  "6" = "Proliferative G2M-phase B cells",
  "7" = "Cytokine-responsive B cells",
  "8" = "Proliferative B cells"
)
# Character cluster IDs look up entries by name; unname drops vector names.
cycling$annotation_level3 <- unname(
  labels[as.character(cycling$harmony_clusters)]
)
stopifnot(!anyNA(cycling$annotation_level3))
cycling$manual_cluster <- as.character(cycling$harmony_clusters)
verify_fit(cycling, original_fit, "cycling_b", "02")
record_check(
  "02",
  "Cycling-B final annotation",
  "REAPPLIED",
  paste0(
    "Documented mapping of 9 historical clusters ",
    "to 8 fine labels; no clustering refit."
  )
)

# 3. Save the annotated fit with an explicit record of its historical origin.
cycling <- mark_historical(
  cycling,
  "seurat_cycling_b.RDS",
  paste0(
    "Documented level-3 labels reapplied. Original ",
    "phase scores and ortholog mapping are still ",
    "missing."
  )
)
save_object(cycling, "cycling_b")
record_check(
  "02",
  "Cell-cycle scoring",
  "PENDING",
  paste0(
    "Original pig ortholog mapping and per-cell ",
    "scores missing; phase figure retained only as ",
    "a reference in ",
    "inputs/recorded_results/figures/cycling_b/."
  )
)
rm(cycling)
invisible(gc())
message(paste0(
  "02 finished: original cycling-B fit and ",
  "documented finer labels saved."
))
