# Step 05: compositional analysis with scCODA (pertpy), called from R with reticulate.
# Read objects/seurat_all.RDS, objects/seurat_b.RDS and objects/seurat_t.RDS (step 01).
# Write effects per seed and the reference sensitivity in results/sccoda/<analysis>/.
# Doublets and "Other" groups are excluded. Proportions are relative to the cells kept.
# Run in a fresh R session (reticulate must start Python after py_require).

library(Seurat)
library(reticulate)
py_require("pertpy[jax]==1.5.2")

col_sample <- "sample_name"   # biological replicate (animal)
col_group  <- "condition"
control    <- "control"       # reference level of the condition

# One entry per analysis. `reference = "automatic"` lets scCODA choose the reference.
# `seed_sens` is the seed used for the reference sensitivity; for B cells seed 1 did
# not converge, so a converged seed is used.
analyses <- list(
  level1_all = list(
    object = "objects/seurat_all.RDS", column = "annotation_level1",
    exclude = c("Other T-cells C16_3", "Other T-cells C17"),
    seeds = 1:3, reference = "automatic", seed_sens = 1L
  ),
  level2_t = list(
    object = "objects/seurat_t.RDS", column = "annotation_level2",
    exclude = c("T-B cells doublets", "Other T cells"),
    seeds = 1:3, reference = "automatic", seed_sens = 1L
  ),
  level2_b = list(
    object = "objects/seurat_b.RDS", column = "annotation_level2",
    exclude = c("T-B cells doublets"),
    seeds = 1:5, reference = "Resting B cells", seed_sens = 2L
  )
  # Optional sensitivity analysis without one animal (not part of the main results):
  # level2_b_without_C4i = list(
  #   object = "objects/seurat_b.RDS", column = "annotation_level2",
  #   exclude = c("T-B cells doublets"), drop_samples = "C4i_BA8038",
  #   seeds = 1:5, reference = "Resting B cells", seed_sens = 2L
  # )
)

# Python function that runs one analysis (kept in a raw string to avoid escaping quotes)
py_run_string(r"---(
import anndata as ad
import numpy as np
import pandas as pd
import pertpy as pt
from importlib.metadata import version

def run_analysis(meta, control, seeds, reference, seed_sens, prefix):
    adata = ad.AnnData(X=np.zeros((len(meta), 1)), obs=meta)
    model = pt.tl.Sccoda()

    def run(ref, seed):
        mdata = model.load(adata, type='cell_level', generate_sample_level=True,
                           cell_type_identifier='cell_type',
                           sample_identifier='sample_id',
                           covariate_obs=['condition'])
        mdata = model.prepare(mdata, modality_key='coda',
                              formula=f"C(condition, Treatment('{control}'))",
                              reference_cell_type=ref)
        model.run_nuts(mdata, modality_key='coda', rng_key=int(seed))
        model.set_fdr(mdata, est_fdr=0.05, modality_key='coda')
        return mdata

    # Main analysis: one run per seed; all seeds are kept and reported
    for seed in seeds:
        mdata = run(reference, seed)
        print(f'--- {prefix}, seed {int(seed)} ---')
        model.summary(mdata, modality_key='coda')   # acceptance rate, reference used
        model.get_effect_df(mdata, modality_key='coda').to_csv(
            f'{prefix}_effects_seed{int(seed)}.csv')
        print(model.credible_effects(mdata, modality_key='coda'))

    # Sensitivity to the reference: every cell type used in turn as the reference
    results = {c: model.credible_effects(run(c, seed_sens), modality_key='coda')
               for c in sorted(meta['cell_type'].unique())}
    pd.DataFrame(results).to_csv(f'{prefix}_reference_sensitivity.csv')

    with open(f'{prefix}_versions.txt', 'w') as f:
        for p in ['pertpy', 'anndata', 'numpy', 'pandas', 'numpyro', 'jax']:
            f.write(f'{p} {version(p)}\n')
)---")

for (name in names(analyses)) {
  a <- analyses[[name]]
  message("scCODA: ", name)

  md <- readRDS(a$object)@meta.data
  stopifnot(all(c(col_sample, col_group, a$column) %in% colnames(md)))

  # Stop if an excluded label does not exist (a typo would silently keep the group)
  stopifnot(all(a$exclude %in% unique(md[[a$column]])))
  md <- md[!md[[a$column]] %in% a$exclude, ]
  if (!is.null(a$drop_samples)) md <- md[!md[[col_sample]] %in% a$drop_samples, ]

  meta <- data.frame(
    sample_id = as.character(md[[col_sample]]),
    condition = as.character(md[[col_group]]),
    cell_type = as.character(md[[a$column]]),
    row.names = rownames(md)
  )
  stopifnot(!anyNA(meta), control %in% meta$condition)

  # Check the design: animals per group and cells per animal and population
  print(table(unique(meta[, c("sample_id", "condition")])$condition))
  print(table(meta$sample_id, meta$cell_type))

  out <- file.path("results/sccoda", name)
  dir.create(out, recursive = TRUE, showWarnings = FALSE)

  py$run_analysis(
    meta      = r_to_py(meta),
    control   = control,
    seeds     = as.list(as.integer(a$seeds)),
    reference = a$reference,
    seed_sens = as.integer(a$seed_sens),
    prefix    = file.path(out, name)
  )
}

writeLines(capture.output(sessionInfo()), "results/sccoda/sessionInfo_sccoda.txt")
message("05 finished: scCODA results saved in results/sccoda/")
