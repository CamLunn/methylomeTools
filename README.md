# methylomeTools

> **Development status:** under active development. Unit and end-to-end tests
> are still being expanded, so check results against direct sva and DSS calls
> before publishing.

methylomeTools is an R package for sequencing-based DNA methylation studies. It
covers the steps between a `BSseq` object and a list of annotated regions:

1. filter loci by read coverage;
2. estimate surrogate variables (SVA) for hidden confounders;
3. fit DSS multifactor models in parallel across the genome;
4. call regions with comb-p;
5. plot sites and regions, and annotate regions for human hg38.

## Installation

From a clone of the repository:

```sh
Rscript inst/examples/install_dependencies.R
R CMD INSTALL .
```

The package needs R 4.1.0 or later. It has not been tested across many R and
Bioconductor versions. To install into a shared library on a cluster, see
[HPC setup](docs/HPC.md).

```r
library(methylomeTools)
help(package = "methylomeTools")
```

## Main functions

| Task | Functions | Input |
|---|---|---|
| Coverage filtering | `mask_matrices_by_coverage()`, `make_coverage_threshold_matrices()` | Coverage and optional methylation matrices |
| SVA | `prepare_methyl_matrix()`, `run_sva_on_matrix()`, `build_methyl_svs()` | Feature-by-sample beta or M-value matrix and model matrices |
| DSS | `run_dss_parallel()` | `BSseq` read counts and sample metadata |
| Site plots | `plot_dss_manhattan()`, `plot_top_dml_betas_scatter()`, `plot_top_dml_betas_boxplot()` | DSS results; CpG plots also need the `BSseq` object and metadata |
| Region calling | `run_combp_on_dss()` | Positions and site-level P values |
| Region plots | `make_dmr_site_table()`, `make_dmr_methylation_long()`, `plot_dmr_browser()`, `plot_dmr_stacked_counts()` | Region coordinates, `BSseq` object and metadata; annotated regions for the counts |
| Annotation | `annotate_hg38_dmrs()`, CpG database helpers | hg38 regions, or a CpG metadata SQLite database |

Conventions:

- Matrices have features in rows and samples in columns.
- DSS needs methylated and total read counts. Beta values alone are not enough.
- In a `BSseq` object, the assay named `M` holds methylated read counts. This is
  not the same as the log2 M-values used for SVA.
- No patient data or lab databases are distributed with the package.

## SVA example

The model matrices must follow the column order of the methylation matrix.
`model.matrix()` silently drops rows with missing covariates, so check the
row count.

```r
metadata <- metadata[match(colnames(beta_matrix), metadata$sample_id), , drop = FALSE]
stopifnot(identical(metadata$sample_id, colnames(beta_matrix)))
rownames(metadata) <- metadata$sample_id

mod <- model.matrix(~ exposure + age + sex + batch, data = metadata)
mod0 <- model.matrix(~ age + sex + batch, data = metadata)
stopifnot(nrow(mod) == ncol(beta_matrix))

sv <- build_methyl_svs(
  meth_mat = beta_matrix,
  mod = mod,
  mod0 = mod0,
  value_type = "beta",
  feature_strategy = "hvf_only",
  n_hvf = 100000,
  num_sv_method = "be",
  blas_threads = 4
)

# Join by sample ID instead of relying on row order.
idx <- match(metadata$sample_id, sv$sv$sample_id)
stopifnot(!anyNA(idx))
sv_names <- grep("^SV[0-9]+$", names(sv$sv), value = TRUE)
metadata[sv_names] <- sv$sv[idx, sv_names, drop = FALSE]
```

How the data are handled:

- With `value_type = "beta"`, selected features are converted to M-values with
  `log2(beta / (1 - beta))`. Values are clipped at 1e-6 first, so beta values of
  exactly 0 or 1 become about -19.9 or 19.9.
- Features are ranked for variability on the scale you supply. Pass
  `value_type = "M"` if your matrix already holds M-values.
- SVA needs complete data. Selected features with any missing value are removed.

The feature and thread counts above are examples. Choose them for your data.

## Parallelism

SVA runs in a single R process. `blas_threads` asks the BLAS library for more
threads for matrix operations. It only helps if R uses a threaded BLAS, and it
does not speed up every step. The [BLAS guide](docs/BLAS.md) explains how to
check and configure this.

DSS runs in parallel processes, set with `n_workers` and `parallel_backend`.
On Linux and macOS, `parallel_backend = "fork"` is usually fastest, because
workers share the parent's memory. With `"psock"`, each work unit is written to
disk first and every worker reads only its own unit.

For batch jobs, `submit_methyl_svs_slurm()` writes and submits an SVA job, and
`run_dss_parallel(backend = "slurm")` writes a DSS array job. See the
[HPC guide](docs/HPC.md).

To fit several models on the same samples, run `prepare_methyl_matrix()` once
and pass the result to `run_sva_on_matrix()` for each model.

## Example and further documentation

A small synthetic example is installed with the package:

```r
source(system.file("examples", "quickstart.R", package = "methylomeTools"))
```

- [Analysis workflow](docs/WORKFLOW.md)
- [HPC and SLURM setup](docs/HPC.md)
- [BLAS libraries and threading](docs/BLAS.md)
- [Changes](docs/CHANGES.md)
- Function help: `?run_dss_parallel`, `?build_methyl_svs`, and so on.

## Current limitations

- Plots show observed beta values. They are not adjusted for the covariates in
  the DSS model.
- `run_combp_on_dss()` needs the ENmix package.
- Generated SLURM scripts depend on your cluster's configuration.
- Annotation supports human hg38 only. Optional DMR browser tracks need
  annotation tables (data frames or RDS files), and the CpG database helpers
  need a database with the expected schema.

## Citation and license

MIT license; see [LICENSE.md](LICENSE.md). Maintainer: Cam Lunn
<cameron.lunn@nyulangone.org>.

Run `citation("methylomeTools")` for the software citation. Please also cite the
methods you use, such as sva, DSS and ENmix. See the
[citation guide](docs/CITATION_GUIDE.md).
