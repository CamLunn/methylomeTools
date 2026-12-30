# Analysis workflow

This guide walks through a typical analysis: surrogate variables, DSS, regions
and plots. Each function's help page has the full list of arguments.

## 1. Line up the inputs

- Matrices have features in rows and samples in columns.
- Sample IDs and feature IDs are unique.
- Metadata rows follow the matrix column order.

`model.matrix()` silently drops rows with missing covariates, so check that the
model matrices have one row per sample.

```r
metadata <- metadata[match(colnames(beta_matrix), metadata$sample_id), , drop = FALSE]
stopifnot(identical(metadata$sample_id, colnames(beta_matrix)))
rownames(metadata) <- metadata$sample_id

mod <- model.matrix(~ exposure + age + sex + batch, metadata)
mod0 <- model.matrix(~ age + sex + batch, metadata)
stopifnot(nrow(mod) == ncol(beta_matrix),
          qr(mod)$rank == ncol(mod),
          qr(mod0)$rank == ncol(mod0))
```

## 2. Estimate surrogate variables

```r
sv <- build_methyl_svs(beta_matrix, mod, mod0, value_type = "beta",
  feature_strategy = "hvf_only", n_hvf = 200000, override_hvf = TRUE,
  num_sv_method = "be")
```

What happens to the data:

- Features are ranked by variability on the scale you supply, and the top
  `n_hvf` are kept.
- With `value_type = "beta"`, the selected features are converted to log2
  M-values, clipping at 1e-6. Pass `value_type = "M"` if your matrix already
  holds M-values.
- `missingness_max` (default 0.05) decides which features are eligible. After
  selection, any feature that still has a missing value is removed, because SVA
  needs complete data.
- Feature IDs can be anything unique. IDs of the form `chr.pos` or
  `chr.start.end` are also read as coordinates.

To fit several models on the same samples, run `prepare_methyl_matrix()` once
and pass the result to `run_sva_on_matrix()` for each model. A saved preparation
is only valid for the same samples and preparation settings.

SVA runs in one R process. `blas_threads` can speed up matrix operations if R
uses a threaded BLAS library; see [BLAS.md](BLAS.md).

## 3. Add the SVs to the metadata and run DSS

Join the SVs by sample ID rather than by row order.

```r
idx <- match(metadata$sample_id, sv$sv$sample_id)
stopifnot(!anyNA(idx))
sv_names <- grep("^SV[0-9]+$", names(sv$sv), value = TRUE)
metadata[sv_names] <- sv$sv[idx, sv_names, drop = FALSE]

fit_formula <- reformulate(c("exposure", "age", "sex", "batch", sv_names))
run <- run_dss_parallel(bs = bs, meta = metadata, formula = fit_formula,
  outcome_col = "exposure", outcome_type = "continuous",
  sample_id_col = "sample_id", n_workers = 4, parallel_backend = "psock",
  smoothing = FALSE, partition_mode = "chromosome",
  outdir = "outputs/exposure_dss", result_prefix = "exposure")
results <- readRDS("outputs/exposure_dss/exposure_merged_results.rds")$main
```

Notes:

- DSS needs methylated and total read counts. Array beta values are not enough.
- SVs do not replace modelling the biology you know about.
- `canonical_chr_only = TRUE` keeps `chr1`-`chr22`, `chrX` and `chrY`. For other
  species or naming styles, set it to `FALSE` and choose chromosomes with
  `chr_subset`.

Multiple testing:

- The genome is fitted in separate units (chromosomes or blocks). After merging,
  Benjamini-Hochberg FDR is recomputed across all analysed sites for each test
  and stored in `fdr_global`. The per-unit values are kept in `fdrs_per_chr`.
- Without smoothing, DSS fits each CpG separately, so block and chromosome
  partitions give identical results. Smoothing always uses whole chromosomes.
- The job summary lists any units that failed.

Output folders:

- Use a new output folder for every analysis.
- `resume = TRUE` is only for re-running with identical counts and settings. The
  configuration check compares metadata, loci and model settings, but not the
  count values themselves.

## 4. Call and plot regions

```r
regions <- run_combp_on_dss(results, outdir = "outputs/combp",
  dist_cutoff = 300, bin_size = 60, seed = 0.01, n_cores = 4)$dmrs
# Example thresholds; choose your own.
regions <- subset(regions, sidak < 0.05 & nprobe >= 3)

sites <- make_dmr_site_table(bs, regions)
long <- make_dmr_methylation_long(bs, sites, dmr_id = sites$dmr_id[1],
  metadata = metadata, min_coverage = 10, flank_radius_bp = 500)
browser <- plot_dmr_browser(long$dmr_df, long$methylation_long,
  dmr_id = sites$dmr_id[1], phenotype_col = "exposure", curve_method = "none")
browser$plot
```

In `run_combp_on_dss()`, `seed` is the P value that starts a region. It is not
a random seed.

If comb-p finds no regions, or no CpGs fall inside them, there is nothing to
plot.

About the plots:

- `plot_top_dml_betas_scatter()` and `plot_top_dml_betas_boxplot()` take the
  `BSseq` object, the DSS results and the metadata.
- All plots show observed beta values. They are not adjusted for the model's
  covariates, even when the statistics are.
- DMR browser curves are descriptive only.
- Optional browser tracks need annotation tables in the same genome build,
  chromosome naming style and coordinate convention as your data. Pass them
  as data frames, or as paths to RDS files. When plotting many DMRs, read the
  files once and pass the data frames.
- The gene track draws one transcript per gene: the canonical transcript if
  it is in the window, otherwise the flagged canonical or the longest. A
  message names the genes where a fallback was used. Genes without an ID use
  `gene_id_fallback_col` (by default `ensembl_gene_id`).
- `plot_dmr_stacked_counts()` counts regions per annotation category, stacked
  by a second category such as direction. For example, with the output of
  `annotate_hg38_dmrs()` and a `direction` column added to it:

  ```r
  plot_dmr_stacked_counts(annotated, "cpg_context", "direction",
    stack_levels = c("Hypo", "Hyper"),
    stack_labels = c(Hypo = "Hypomethylated", Hyper = "Hypermethylated"),
    label_stack = "Hypo")
  ```
- The browser can only show CpGs that were extracted, so choose `padding` in
  `plot_dmr_browser()` and `flank_radius_bp` together.

`annotate_hg38_dmrs()` works for human hg38 only. Other assemblies need their
own annotation resources.

Building the annotations downloads data and takes several minutes, and compute
nodes often have no internet access. Build them once on a machine that does,
save them, and point the package at the file:

```r
build_hg38_annotations("/shared/annotations/hg38_annotations.rds")
options(methylomeTools.hg38_annotations = "/shared/annotations/hg38_annotations.rds")
annotate_hg38_dmrs(dmrs)   # loads the file; no downloads
```

`build_hg38_annotations()` downloads the FANTOM5 enhancers from the first of
its sources that works; pass a local copy as `enhancer_bed` if none can be
reached, or `NULL` to leave them out. Extra ranges given as
`extra_annotations` (with `type` and `id` columns) are saved in the same file.
Give them a distinct prefix such as `encode_ccre_`: `annotate_hg38_dmrs()`
counts any type containing "enhancer" in `enhancer_overlap`.
