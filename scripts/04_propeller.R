# Step 04: differential cell-type abundance with propeller (speckle).
# Read objects/seurat_all.RDS, objects/seurat_b.RDS and objects/seurat_t.RDS (step 01).
# Write one table per analysis and one proportion plot per analysis in results/propeller/.
# Proportions are calculated per animal (sample_name) relative to the cells kept
# in each analysis, after excluding doublets and "Other" groups.

library(Seurat)
library(speckle)   # install beforehand: BiocManager::install("speckle")
library(ggplot2)
library(dplyr)

out_dir <- "results/propeller"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Analyses: object, annotation column and labels to exclude
analyses <- list(
  level1_all = list(
    object  = "objects/seurat_all.RDS",
    column  = "annotation_level1",
    exclude = c("Other T-cells C16_3", "Other T-cells C17")
  ),
  level2_b = list(
    object  = "objects/seurat_b.RDS",
    column  = "annotation_level2",
    exclude = c("T-B cells doublets")
  ),
  level2_t = list(
    object  = "objects/seurat_t.RDS",
    column  = "annotation_level2",
    exclude = c("T-B cells doublets", "Other T cells")
  )
)

run_propeller <- function(name, a) {
  message("propeller: ", name)
  md <- readRDS(a$object)@meta.data
  col <- a$column

  # Stop if an excluded label does not exist (a typo would silently keep the group)
  stopifnot(all(a$exclude %in% unique(md[[col]])))
  md <- md[!md[[col]] %in% a$exclude, ]
  md[[col]] <- as.character(md[[col]])

  # Check the design: animals per group
  design <- unique(md[, c("sample_name", "condition")])
  print(table(design$condition))
  stopifnot(!anyDuplicated(design$sample_name))

  # Test. Groups are ordered alphabetically (control, infected), so
  # PropRatio = control / infected (< 1 means higher proportion in infected).
  res <- propeller(
    clusters  = md[[col]],
    sample    = as.character(md$sample_name),
    group     = as.character(md$condition),
    transform = "asin"
  )
  print(res)
  write.csv(res, file.path(out_dir, paste0("propeller_", name, ".csv")))

  # Per-animal proportions (zeros included) for the plot
  tab <- as.data.frame(table(md$sample_name, md[[col]]), responseName = "n")
  names(tab)[1:2] <- c("sample_name", "cluster")
  tab$percentage <- 100 * tab$n / ave(tab$n, tab$sample_name, FUN = sum)
  tab$condition <- design$condition[match(tab$sample_name, design$sample_name)]
  write.csv(tab, file.path(out_dir, paste0("proportions_per_animal_", name, ".csv")),
            row.names = FALSE)

  summary_tab <- tab %>%
    group_by(condition, cluster) %>%
    summarise(media = mean(percentage), sd = sd(percentage), .groups = "drop")

  p <- ggplot(tab, aes(x = condition, y = percentage, colour = condition)) +
    geom_jitter(width = 0.06, height = 0, size = 2.5, alpha = 0.9) +
    geom_errorbar(data = summary_tab,
                  aes(x = condition, ymin = media - sd, ymax = media + sd),
                  inherit.aes = FALSE, width = 0.12, colour = "grey40") +
    geom_point(data = summary_tab, aes(x = condition, y = media),
               inherit.aes = FALSE, shape = 18, size = 3, colour = "black") +
    facet_wrap(~ cluster, scales = "free_y", ncol = 3) +
    scale_colour_manual(values = c(control = "#FA8072", infected = "#17BECF")) +
    labs(x = NULL, y = "Cell-type proportion (%)", colour = NULL) +
    theme_bw() +
    theme(legend.position = "none",
          axis.text.x = element_text(angle = 45, hjust = 1),
          strip.background = element_rect(fill = "grey95", colour = "black"),
          strip.text = element_text(face = "bold"))

  ggsave(file.path(out_dir, paste0("proportions_", name, ".tiff")),
         plot = p, device = "tiff", dpi = 1200, width = 180, height = 140,
         units = "mm", compression = "lzw", bg = "white")
  invisible(res)
}

for (name in names(analyses)) run_propeller(name, analyses[[name]])

writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo_propeller.txt"))
message("04 finished: propeller tables and plots saved in ", out_dir)
