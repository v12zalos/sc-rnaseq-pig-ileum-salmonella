# Single-cell transcriptomic atlas of the porcine ileum during acute Salmonella Typhimurium infection identifies a myeloid glycolytic response and candidate immunometabolic programs: analysis code

Code to reproduce the single-cell RNA-seq analyses of Suarez-Cardenas et al., Frontiers in Immunology.

## Data

- Raw and processed data: GEO accession [GSE346900].
- Large intermediate files required by the scripts (inputs/, see below): [Zenodo DOI / GEO supplementary files].
- Samples: C1i_BA8037, C4i_BA8038, C5i_BA8039, S2i_BA8040, S3i_BA8041, S4i_BA8042 ([C:control and S:infected]).

- Processed objects used here: `seurat_all`, `seurat_t`, `seurat_b`.
- Cell metadata required for the compositional analyses (`metadata.csv`): one row per cell, with columns
  - `sample_name`: animal (biological replicate)
  - `condition`: `control` / `infected`
  - `annotation_level1`: first-level annotation
  - `annotation_level2`: second-level annotation (B cells and T/ILC/NK cells)

## Repository structure
README.md
objects/                  Seurat objects saved by the scripts
scripts/                  numbered analysis scripts


## Scripts

Run them in numerical order.

Script	Description	Main output
00_prepare_qc.R	Recalculates QC metrics (counts, genes, mitochondrial and nuclear fraction), applies the QC thresholds and the recorded DoubletFinder calls, filters genes expressed in fewer than 5 cells, and checks the result against the original QC object	objects/seurat_qc.RDS, objects/seurat_pre_qc_flagged.RDS, results/qc/
01_annotation.R	Applies the final level-1 labels (all cells) and level-2 labels (B cells and T/ILC/NK cells) to the original fits	objects/seurat_all.RDS, objects/seurat_b.RDS, objects/seurat_t.RDS
02_cycling_b.R	Recovers the cycling B-cell population and applies its level-3 labels	objects/seurat_cycling_b.RDS
03_markers.R	One-versus-rest Wilcoxon markers for cell types and clusters at each level	results/markers/*.xlsx
04_propeller.R	Differential cell-type abundance with propeller (speckle) at level 1 and at level 2 (T and B)	results/propeller/
05_scCODA.R	Differential cell-type abundance with scCODA (pertpy) at level 1 and level 2 (T and B)	results/sccoda/
06_DEseq2-BH and GSEA.R	[Differential expression and GO enrichment]	[results/...]




## Analysis details

- Doublet populations and "Other" cell groups were excluded from the compositional analyses.
- Proportions were calculated per animal relative to the total number of cells retained in each analysis (all cells at level 1; total T/ILC/NK or B cells at level 2).
- Excluded from the analyses: doublet populations (T-B cells doublets) and "Other" groups (Other T-cells C16_3, Other T-cells C17 at level 1; Other T cells within the T/ILC/NK compartment). Proportions are therefore relative to the cells retained in each analysis.
- Each animal (sample_name) is one biological replicate.
- propeller (speckle): arcsine square-root transformation, linear models, Benjamini-Hochberg correction. In the output tables, PropRatio is control / infected (values below 1 indicate a higher proportion in infected animals).
- scCODA (pertpy 1.5.2): FDR 0.05, infected versus control. Level 1 and T cells: automatic reference, seeds 1-3. B cells: resting B cells as reference (automatic selection chose a rare population and gave unstable runs), seeds 1-5. Each cell type is also used in turn as the reference to assess robustness. Runs with non-convergence signs (implausibly wide intervals) are flagged in the supplementary table and not used for interpretation.

## Software 
R version 4.5.2: Seurat 6.0.0, speckle 1.10.0, reticulate 1.47.0, ggplot2 4.0.4, dplyr 1.2.1, openxlsx 4.2.9.
Python (installed automatically by reticulate through py_require): pertpy 1.5.2, with anndata, numpy, pandas, numpyro and jax; exact versions in results/sccoda/*_versions.txt.
Session information: results/propeller/sessionInfo_propeller.txt, results/sccoda/sessionInfo_sccoda.txt and [sessionInfo.txt for the other steps].


## How to run

1. Download the data (see Data) and place the files in inputs/.
2. Install the R packages listed above. speckle is on Bioconductor: BiocManager::install("speckle").
3. Start a fresh R session in the working directory and run 00 to 08 in order. Run 05_scCODA.R in a fresh session, because reticulate must start Python after py_require.

Notes: scCODA uses MCMC sampling, so small numerical differences between systems are expected even with fixed seeds. Step 00 loads large objects and needs several GB of memory.

## Citation

If you use this code, please cite the article above and [Zenodo DOI of this repository].

##License

MIT

## Contact

Sara Zaldivar Lopez, szaldivar@uco.es
