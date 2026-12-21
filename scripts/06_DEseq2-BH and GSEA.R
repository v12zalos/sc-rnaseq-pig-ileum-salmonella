# Step 06: compare infected with control and examine GO enrichment.


getwd()

library(Seurat)
library(SeuratObject)
library(dplyr)

pb_all <- readRDS(
  "objects/seurat_pseudobulk_all.RDS"
)

# Extraer counts agregados
counts_all <- LayerData(
  pb_all,
  assay = "RNA",
  layer = "counts"
)

# Extraer metadatos
metadata_all <- pb_all@meta.data

# Inspeccionar columnas
colnames(metadata_all)

# Mostrar primeros perfiles
head(metadata_all)

# Comprobar dimensiones
dim(counts_all)

# Comprobar condiciones
table(metadata_all$condition)

# Examinar identificadores individuales
unique(metadata_all$animal)
unique(metadata_all$orig.ident)
unique(metadata_all$animal)


pb_all <- readRDS(
  "objects/seurat_pseudobulk_all.RDS"
)

print(colnames(pb_all@meta.data))

print(head(pb_all@meta.data))

print(dim(LayerData(
  pb_all,
  assay = "RNA",
  layer = "counts"
)))


### 1. Comprobación definitiva de las réplicas
library(dplyr)

metadata_all %>%
  distinct(animal, condition, annotation_level1) %>%
  count(annotation_level1, condition) %>%
  tidyr::pivot_wider(
    names_from = condition,
    values_from = n,
    values_fill = 0
  ) %>%
  print(n = Inf)


### 2. Comprobar que los counts son adecuados para DESeq2
counts_all <- LayerData(
  pb_all,
  assay = "RNA",
  layer = "counts"
)

# Comprobar valores
summary(as.vector(counts_all))

# Comprobar si son enteros
all(counts_all == round(counts_all))

# Comprobar que no existen valores negativos
all(counts_all >= 0)

# Comprobar valores NA
sum(is.na(counts_all))

### 3. Comprobar también los otros dos objetos
pb_b <- readRDS(
  "objects/seurat_pseudobulk_b.RDS"
)

pb_t <- readRDS(
  "objects/seurat_pseudobulk_t.RDS"
)

# Examinar metadatos
colnames(pb_b@meta.data)
colnames(pb_t@meta.data)

# Número de perfiles
dim(LayerData(pb_b, assay = "RNA", layer = "counts"))

dim(LayerData(pb_t, assay = "RNA", layer = "counts"))

# Número de individuos por condición
table(pb_b$condition)
table(pb_t$condition)

# Distribución por subtipo celular
table(pb_b$annotation_level2, pb_b$condition)
table(pb_t$annotation_level2, pb_t$condition)

##############################
### ANALISIS DEFINITIVO
##############################

design = ~ condition

contrast = c("condition", "infected", "control")



### 2. Script definitivo: reanálisis independiente DESeq2 + BH

library(Seurat)
library(SeuratObject)
library(DESeq2)
library(dplyr)
library(tidyr)

# Crear carpeta de resultados
dir.create(
  "DESeq2_reanalysis_BH_min1",
  recursive = TRUE,
  showWarnings = FALSE
)

# Función de análisis por objeto pseudobulk

run_pseudobulk_deseq <- function(
    pb,
    annotation,
    object_name,
    min_count = 10,
    min_samples = 2
) {
  
  message("\n================================")
  message("ANALIZANDO: ", object_name)
  message("================================")
  
  # 1. Extraer raw counts
  count_matrix <- LayerData(
    pb,
    assay = "RNA",
    layer = "counts"
  )
  
  count_matrix <- as.matrix(count_matrix)
  
  # 2. Extraer metadatos
  meta <- pb@meta.data
  
  # Alinear metadatos con matriz
  meta <- meta[colnames(count_matrix), , drop = FALSE]
  
  stopifnot(
    identical(rownames(meta), colnames(count_matrix))
  )
  
  # 3. Comprobar counts
  if (anyNA(count_matrix) ||
      any(count_matrix < 0) ||
      any(count_matrix != round(count_matrix))) {
    stop("La matriz no contiene raw counts válidos")
  }
  
  # 4. Preparar variables
  meta$condition <- factor(
    meta$condition,
    levels = c("control", "infected")
  )
  
  if (anyNA(meta$condition)) {
    stop("Hay condiciones no reconocidas")
  }
  
  celltypes <- unique(as.character(meta[[annotation]]))
  
  results_list <- list()
  dds_list <- list()
  
  for (ct in celltypes) {
    
    message("\nTipo celular: ", ct)
    
    tryCatch({
      
      # Seleccionar perfiles
      idx <- !is.na(meta[[annotation]]) &
        as.character(meta[[annotation]]) == ct
      
      meta_ct <- meta[idx, , drop = FALSE]
      
      counts_ct <- count_matrix[, idx, drop = FALSE]
      
      # Comprobar individuos
      if (anyDuplicated(meta_ct$animal)) {
        stop("Hay más de un perfil por individuo")
      }
      
      n_control <- sum(meta_ct$condition == "control")
      n_infected <- sum(meta_ct$condition == "infected")
      
      message(
        "Control: ", n_control,
        " | Infected: ", n_infected
      )
      
      if (n_control < 2 || n_infected < 2) {
        stop("Menos de dos réplicas en algún grupo")
      }
      
      # Filtrado de genes
      keep <- rowSums(counts_ct >= min_count) >= min_samples
      
      counts_filtered <- counts_ct[keep, , drop = FALSE]
      
      if (nrow(counts_filtered) == 0) {
        stop("No quedan genes después del filtrado")
      }
      
      message("Genes conservados: ", nrow(counts_filtered))
      
      # 5. Crear objeto DESeq2
      dds <- DESeqDataSetFromMatrix(
        countData = round(counts_filtered),
        colData = meta_ct,
        design = ~ condition
      )
      
      # 6. Ejecutar DESeq2
      dds <- DESeq(dds)
      
      # 7. Contraste infected vs control
      res <- results(
        dds,
        contrast = c("condition", "infected", "control"),
        alpha = 0.05,
        pAdjustMethod = "BH"
      )
      
      # 8. Extraer resultados
      res_df <- as.data.frame(res)
      
      res_df$gene <- rownames(res_df)
      
      res_df$celltype <- ct
      
      res_df$n_control <- n_control
      res_df$n_infected <- n_infected
      
      # Identificador seguro
      key <- make.names(ct)
      
      results_list[[key]] <- res_df
      dds_list[[key]] <- dds
      
      # 9. Guardar matrices
      write.csv(
        counts_filtered,
        paste0(
          "results/DESeq2_reanalysis/",
          object_name, "_",
          key, "_raw_counts.csv"
        )
      )
      
      write.csv(
        counts(dds, normalized = TRUE),
        paste0(
          "results/DESeq2_reanalysis/",
          object_name, "_",
          key, "_normalized_counts.csv"
        )
      )
      
      message("OK: ", ct)
      
    }, error = function(e) {
      
      message(
        "ERROR en ", ct, ": ",
        conditionMessage(e)
      )
      
    })
  }
  
  # Devolver resultados
  list(
    results = results_list,
    dds = dds_list
  )
}


##Ejecutar los tres análisis

getwd()

dir.create(
  "DESeq2_reanalysis_BH_min1",
  recursive = TRUE,
  showWarnings = FALSE
)

# Comprobar
dir.exists("DESeq2_reanalysis_BH_min1")


# Cargar objetos
pb_all <- readRDS(
  "objects/seurat_pseudobulk_all.RDS"
)

pb_b <- readRDS(
  "objects/seurat_pseudobulk_b.RDS"
)

pb_t <- readRDS(
  "objects/seurat_pseudobulk_t.RDS"
)

# Análisis general
fit_all <- run_pseudobulk_deseq(
  pb_all,
  annotation = "annotation_level1",
  object_name = "ALL"
)

# Análisis de células B
fit_b <- run_pseudobulk_deseq(
  pb_b,
  annotation = "annotation_level2",
  object_name = "B"
)

# Análisis T/ILC
fit_t <- run_pseudobulk_deseq(
  pb_t,
  annotation = "annotation_level2",
  object_name = "T"
)

## 3. Unificar resultados y guardar
# Combinar resultados de los tres objetos
all_results <- bind_rows(
  bind_rows(fit_all$results),
  bind_rows(fit_b$results),
  bind_rows(fit_t$results)
)

# La columna padj ya contiene BH calculado por DESeq2
all_results <- all_results %>%
  mutate(padj_BH = padj)

# Exportar resultados completos
write.csv(
  all_results,
  "DESeq2_reanalysis_BH_min1/ALL_DESeq2_results.csv",
  row.names = FALSE
)

# Guardar objetos DESeq2
saveRDS(
  list(
    all = fit_all$dds,
    B = fit_b$dds,
    T = fit_t$dds
  ),
  "DESeq2_reanalysis_BH_min1/DESeq2_objects.rds"
)

# Guardar resultados
saveRDS(
  list(
    all = fit_all$results,
    B = fit_b$results,
    T = fit_t$results
  ),
  "DESeq2_reanalysis_BH_min1/DESeq2_results.rds"
)

## 4. Extraer genes diferencialmente expresados
DEGs <- all_results %>%
  filter(
    !is.na(padj_BH),
    padj_BH < 0.05
  )

write.csv(
  DEGs,
  "DESeq2_reanalysis_BH_min1/DEGs_significant.csv",
  row.names = FALSE
)

## 5. Resumen por población celular
DEGs_summary <- all_results %>%
  group_by(celltype) %>%
  summarise(
    total_tested = sum(!is.na(pvalue)),
    significant_FDR = sum(padj_BH < 0.05, na.rm = TRUE),
    
    DEGs_log2FC = sum(
      padj_BH < 0.05,
      na.rm = TRUE
    ),
    
    upregulated = sum(
      padj_BH < 0.05,
      na.rm = TRUE
    ),
    
    downregulated = sum(
      padj_BH < 0.05,
      na.rm = TRUE
    ),
    
    .groups = "drop"
  )

write.csv(
  DEGs_summary,
  "DESeq2_reanalysis_BH_min1/DEGs_summary.csv",
  row.names = FALSE
)

print(DEGs_summary)


## COMPROBACIONES TRAS SCRIPT
length(fit_all$results)
length(fit_b$results)
length(fit_t$results)

names(fit_all$results)
names(fit_b$results)
names(fit_t$results)

head(DEGs_summary)

## TENER LOS RESULTADOS POR SEPARADO
##1. Crear las tres carpetas
base_dir <- "DESeq2_reanalysis_BH_min1"

dir.create(
  file.path(base_dir, "ALL"),
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  file.path(base_dir, "B"),
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  file.path(base_dir, "T"),
  recursive = TRUE,
  showWarnings = FALSE
)

## 2. Exportar matrices por separado
export_counts <- function(dds_list, folder) {
  
  output_dir <- file.path(base_dir, folder)
  
  for (ct in names(dds_list)) {
    
    dds <- dds_list[[ct]]
    
    # Raw counts
    write.csv(
      counts(dds),
      file.path(
        output_dir,
        paste0(ct, "_raw_counts.csv")
      )
    )
    
    # Normalized counts
    write.csv(
      counts(dds, normalized = TRUE),
      file.path(
        output_dir,
        paste0(ct, "_normalized_counts.csv")
      )
    )
  }
}

# Exportar
export_counts(fit_all$dds, "ALL")
export_counts(fit_b$dds, "B")
export_counts(fit_t$dds, "T")


## 3. Guardar también los resultados DESeq2 por separado

write.csv(
  bind_rows(fit_all$results),
  file.path(base_dir, "ALL", "ALL_DESeq2_results.csv"),
  row.names = FALSE
)

write.csv(
  bind_rows(fit_b$results),
  file.path(base_dir, "B", "B_DESeq2_results.csv"),
  row.names = FALSE
)

write.csv(
  bind_rows(fit_t$results),
  file.path(base_dir, "T", "T_DESeq2_results.csv"),
  row.names = FALSE
)

## 4. Guardar los DEG significativos por separado
get_DEGs <- function(results_list) {
  
  bind_rows(results_list) %>%
    filter(
      !is.na(padj),
      padj < 0.05,
      abs(log2FoldChange) > 1
    )
}

write.csv(
  get_DEGs(fit_all$results),
  file.path(base_dir, "ALL", "ALL_DEGs_significant_FC1.csv"),
  row.names = FALSE
)

write.csv(
  get_DEGs(fit_b$results),
  file.path(base_dir, "B", "B_DEGs_significant_FC1.csv"),
  row.names = FALSE
)

write.csv(
  get_DEGs(fit_t$results),
  file.path(base_dir, "T", "T_DEGs_significant_FC1.csv"),
  row.names = FALSE
)

get_DEGs <- function(results_list) {
  
  bind_rows(results_list) %>%
    filter(
      !is.na(padj),
      padj < 0.05
    )
}

write.csv(
  get_DEGs(fit_all$results),
  file.path(base_dir, "ALL", "ALL_DEGs_significant.csv"),
  row.names = FALSE
)

write.csv(
  get_DEGs(fit_b$results),
  file.path(base_dir, "B", "B_DEGs_significant.csv"),
  row.names = FALSE
)

write.csv(
  get_DEGs(fit_t$results),
  file.path(base_dir, "T", "T_DEGs_significant.csv"),
  row.names = FALSE
)

# 5. Comprobar la estructura final
list.files(
  base_dir,
  recursive = TRUE
)





library(clusterProfiler)
library(BiocParallel)
library(AnnotationDbi)

# Recuperar la anotación porcina
if (!exists("pig_db")) {
  pig_db <- AnnotationDbi::loadDb(
    "inputs/org.Ss.eg.sqlite"
  )
}

###############################################################################
# GSEA pre-ranked (fgsea) por tipo celular a partir de los resultados
# COMPLETOS de DESeq2 (todos los genes, sin filtrar por significacion).
#
# Entrada (una de dos):
#   a) un CSV con todos los tipos celulares y una columna de tipo celular
#      (p. ej. DESeq2_all_celltypes.csv)
#   b) un .rds con una lista de data.frames, uno por tipo celular
# Ranking: estadistico de Wald (columna 'stat'). Positivo = mayor en infectados
# si el contraste fue infected vs control.
###############################################################################

library(msigdbr)
msigdbr_species()   # debe aparecer "Sus scrofa"


suppressPackageStartupMessages({
  library(fgsea)
  library(msigdbr)
  library(dplyr)
})
set.seed(42)

## ------------------------------ CONFIG -------------------------------------



input_file <- "T/NK_cells_CD8minus_DESeq2.csv"   # EDITA (.csv o .rds)
tab <- read.csv(f, sep = ";", dec = ".", stringsAsFactors = FALSE)
names(tab)                              # nombres de columna
dim(tab)                                # filas y columnas
head(tab, 3)                            # primeras filas
table(tab$celltype)

celltype_col <- "celltype"        # solo para CSV: columna del tipo celular
species   <- "Sus scrofa"         # cerdo; gene sets de MSigDB mapeados por ortologia (ver msigdbr_species())
min_size  <- 3
max_size  <- 500
padj_cut  <- 0.05
out_dir   <- "T/GSEA_T"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)



## ------------------------- CARGAR RESULTADOS DESEQ2 ------------------------
if (grepl("\\.rds$", input_file, ignore.case = TRUE)) {
  deseq_list <- readRDS(input_file)
  stopifnot(is.list(deseq_list), !is.null(names(deseq_list)))
  deseq_list <- lapply(deseq_list, as.data.frame)
} else {
  # Detecta el separador (";" si viene de Excel en español) y mantiene el punto decimal
  first_line <- readLines(input_file, n = 1, warn = FALSE)
  sep_use <- if (grepl(";", first_line) && !grepl(",", first_line)) ";" else ","
  tab <- read.csv(input_file, sep = sep_use, dec = ".", stringsAsFactors = FALSE)
  
  for (cc in intersect(c("baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj"), names(tab))) {
    if (!is.numeric(tab[[cc]])) tab[[cc]] <- as.numeric(gsub(",", ".", tab[[cc]]))
  }
  
  if (!celltype_col %in% names(tab)) {
    stop("La columna '", celltype_col, "' no existe. Columnas: ", paste(names(tab), collapse = ", "))
  }
  deseq_list <- split(tab, tab[[celltype_col]])
}
cat("Tipos celulares:\n")
print(data.frame(celltype = names(deseq_list), genes = sapply(deseq_list, nrow)))




## ------------------------- GENE SETS (MSigDB) ------------------------------
get_sets <- function(collection, subcollection = NULL) {
  m <- if (is.null(subcollection)) {
    msigdbr(species = species, collection = collection)
  } else {
    msigdbr(species = species, collection = collection,
            subcollection = subcollection)
  }
  split(m$gene_symbol, m$gs_name)
}
# Usa las mismas colecciones que en el analisis anterior si eran otras.
collections <- list(
  Hallmark = get_sets("H"),
  GO_BP    = get_sets("C5", "GO:BP"),
  Reactome = get_sets("C2", "CP:REACTOME")
)

## ---------------------- RANKING Y COMPROBACIONES ---------------------------
make_ranking <- function(df, ct) {
  genes <- if ("gene" %in% names(df)) df$gene else rownames(df)
  fc_col <- intersect(c("log2FoldChange", "avg_log2FC", "logFC"), names(df))[1]
  p_col  <- intersect(c("pvalue", "p_val", "PValue"), names(df))[1]
  score <- if ("stat" %in% names(df)) df$stat
  else if (!is.na(fc_col) && "lfcSE" %in% names(df)) df[[fc_col]] / df$lfcSE
  else if (!is.na(fc_col) && !is.na(p_col))
    sign(df[[fc_col]]) * -log10(pmax(df[[p_col]], 1e-300))
  else stop(ct, ": no encuentro 'stat' ni log2FC con p-valor.")
  
  # La tabla NO debe estar filtrada por significacion
  padj_col <- intersect(c("padj", "p_val_adj", "padj_BH"), names(df))[1]
  if (!is.na(padj_col) && all(df[[padj_col]] < 0.05, na.rm = TRUE) && nrow(df) < 2000) {
    warning(ct, ": todos los genes tienen padj < 0.05 (", nrow(df), " genes). ",
            "La tabla parece FILTRADA por significacion; GSEA no es valido asi.")
  }
  keep <- !is.na(score) & !is.na(genes) & !duplicated(genes)
  sort(setNames(score[keep], genes[keep]), decreasing = TRUE)
}

## ------------------------------ EJECUCION ----------------------------------
all_res <- list()
for (i in seq_along(deseq_list)) {
  ct <- names(deseq_list)[i]
  stats <- make_ranking(deseq_list[[ct]], ct)
  if (length(stats) < 1000) {
    message("Aviso: ", ct, " solo tiene ", length(stats), " genes en el ranking.")
  }
  # Comprobacion de simbolos: fraccion de genes del ranking presentes en GO:BP
  gene_match <- mean(names(stats) %in% unlist(collections$GO_BP))
  if (gene_match < 0.4) {
    warning(ct, ": solo ", round(100 * gene_match), "% de los genes esta en los gene sets. ",
            "Revisa 'species' y el formato de los simbolos.")
  }
  
  ct_res <- list()
  for (col in names(collections)) {
    res <- fgsea(pathways = collections[[col]], stats = stats,
                 minSize = min_size, maxSize = max_size, eps = 0)
    if (nrow(res) == 0) next
    res <- as.data.frame(res[order(res$pval), ])
    res$leadingEdge <- vapply(res$leadingEdge, paste, character(1), collapse = ";")
    res$celltype <- ct
    res$collection <- col
    ct_res[[col]] <- res
    all_res[[paste(i, col)]] <- res
  }
  if (length(ct_res) > 0) {
    # El indice i garantiza nombres de archivo unicos aunque dos tipos celulares
    # solo se diferencien en espacios (p. ej. "Cycling  B cells" y "Cycling B cells").
    fn <- sprintf("GSEA_%02d_%s.csv", i, gsub("[^A-Za-z0-9._-]", "_", ct))
    write.csv(do.call(rbind, ct_res), file.path(out_dir, fn), row.names = FALSE)
  }
  cat(sprintf("%s: %d genes en el ranking (%.0f%% en gene sets)\n",
              ct, length(stats), 100 * gene_match))
}

combined <- do.call(rbind, all_res)
write.csv(combined, file.path(out_dir, "GSEA_T_NKCD8minus.csv"), row.names = FALSE)
saveRDS(split(combined, combined$celltype), file.path(out_dir, "GSEA_T_NKCD8minus.rds"))

summary_tab <- combined %>%
  group_by(celltype, collection) %>%
  summarise(sets_tested = n(),
            padj_lt_0.05 = sum(padj < padj_cut, na.rm = TRUE),
            up_in_infected = sum(padj < padj_cut & NES > 0, na.rm = TRUE),
            up_in_control  = sum(padj < padj_cut & NES < 0, na.rm = TRUE),
            .groups = "drop")
write.csv(summary_tab, file.path(out_dir, "GSEA_summary_T_NKCD8minus.csv"), row.names = FALSE)
print(as.data.frame(summary_tab))
