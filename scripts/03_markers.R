# Step 03: find genes that distinguish annotated types or stored clusters.
# Read the four annotated cell objects from steps 01 and 02.
# Save marker workbooks and companion R tables in results/markers/.
# Different historical exports used different marker filters; keep each one.

source("support.R")
start_step("04")

# 1. Calculate one-versus-rest Wilcoxon markers for a chosen grouping.
# x is a Seurat object; group names its metadata grouping column.
# style selects the historical filtering rule for that export.
# The reason for choosing different filters between exports is undocumented.
marker_tables <- function(x, group, style) {
  Idents(x) <- group
  # old: allow all fold changes initially, then keep positive significant hits.
  # strict: retain adjusted p < 0.05 and log2 fold change > 0.5 afterward.
  # positive: use FindAllMarkers with only.pos and its existing defaults.
  markers <- if (style == "old") {
    FindAllMarkers(x, logfc.threshold = 0)
  } else {
    FindAllMarkers(x, only.pos = (style == "positive"))
  }
  tables <- lapply(
    unique(markers$cluster),
    function(cluster) {
      m <- markers[markers$cluster == cluster, , drop = FALSE]
      if (style == "old") {
        m <- m[m$p_val_adj < .05 & m$avg_log2FC > 0, , drop = FALSE]
      }
      if (style == "strict") {
        m <- m[m$p_val_adj < .05 & m$avg_log2FC > .5, , drop = FALSE]
      }
      col <- if (style == "old") "diff_pct" else "pct_diff"
      # Rank by the difference in fractions of cells expressing the gene.
      # Preserve both historical column names for this fraction difference.
      m[[col]] <- m$pct.1 - m$pct.2
      m[order(-m[[col]]), , drop = FALSE]
    }
  )
  names(tables) <- paste0(
    if (style == "positive") "cluster " else "",
    unique(markers$cluster)
  )
  # Attach the historical cluster-to-sheet mapping for workbook comparisons.
  # The attribute travels with the tables into the shared export helper.
  manual <- if (group == "harmony_subclusters") {
    "manual_subcluster"
  } else if (group == "harmony_clusters") "manual_cluster" else NULL
  if (!is.null(manual)) {
    correspondence <- vapply(
      unique(markers$cluster),
      function(g) {
        unique(x[[manual, drop = TRUE]][x[[group, drop = TRUE]] == g])[1]
      },
      character(1)
    )
    attr(tables, "sheet_map") <- setNames(
      paste0(if (style == "positive") "cluster " else "", correspondence),
      names(tables)
    )
  }
  tables
}

# 2. Export type-level and cluster-level markers for each population.
# Slashes in all-cell labels are normalized in this in-memory copy only.
for (name in c("all", "b", "t", "cycling_b")) {
  x <- read_object(name)
  if (name == "all") {
    x$annotation_level1 <- gsub("/", "_", x$annotation_level1, fixed = TRUE)
    write_result(
      marker_tables(x, "annotation_level1", "old"),
      "cell_types_all_markers.xlsx",
      "markers",
      "04"
    )
    write_result(
      marker_tables(x, "sub.cluster", "positive"),
      "markers_clusters.xlsx",
      "markers",
      "04"
    )
  } else if (name == "b") {
    write_result(
      marker_tables(x, "annotation_level2", "old"),
      "b_cells_cell_types_all_markers.xlsx",
      "markers",
      "04"
    )
    write_result(
      marker_tables(x, "harmony_subclusters", "positive"),
      "markers_clusters_b_cells.xlsx",
      "markers",
      "04"
    )
  } else if (name == "t") {
    write_result(
      marker_tables(x, "annotation_level2", "strict"),
      "markers_all_ann_level2.xlsx",
      "markers",
      "04"
    )
    write_result(
      marker_tables(x, "harmony_subclusters", "strict"),
      "markers_all_subclusters.xlsx",
      "markers",
      "04"
    )
    write_result(
      marker_tables(x, "harmony_subclusters", "positive"),
      "markers_clusters_t_cells.xlsx",
      "markers",
      "04"
    )
  } else {
    write_result(
      marker_tables(x, "harmony_clusters", "old"),
      "cycling_b/b_cells_cycling_clusters_all_markers.xlsx",
      "markers",
      "04"
    )
  }
  rm(x)
  invisible(gc())
}
message("04 finished: marker tables regenerated and compared.")
