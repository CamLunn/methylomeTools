# Changes

## 0.1.0.9009

- `plot_dmr_browser()` no longer stops on gaps in the gene annotation. For a
  gene with several transcripts in the window it draws the canonical
  transcript if that is in the window, otherwise the transcript flagged in the
  new `canonical_flag_col` (default `is_canonical_transcript`), otherwise the
  longest, and says which genes needed a fallback. Before, it stopped when a
  gene had no canonical transcript, more than one, or one outside the window.
  Rows without a gene ID use the new `gene_id_fallback_col` (default
  `ensembl_gene_id`), then the gene name, then the transcript ID, instead of
  being grouped together as one gene.
- `plot_dmr_browser()` takes the annotation tracks as data frames as well as
  RDS paths, so a table read once can be reused across plots.
- New `plot_dmr_stacked_counts()`: horizontal stacked bars of region counts per
  annotation category, with a total and chosen-category label on each bar.

## 0.1.0.9008

- New `build_hg38_annotations()` builds the annotations that
  `annotate_hg38_dmrs()` uses and can save them to a file.
  `annotate_hg38_dmrs()` has a new `annotations` argument, defaulting to
  `getOption("methylomeTools.hg38_annotations")`, that takes the saved file or
  the `GRanges`. With a saved file, annotating needs no internet access and
  takes seconds instead of rebuilding everything on every call.
- FANTOM5 enhancers are now downloaded over HTTPS. annotatr in Bioconductor
  3.20 and earlier fetches them over plain HTTP, which now fails with "cannot
  open the connection". `build_hg38_annotations()` tries the FANTOM5 server,
  then two mirrors (RIKEN and the DBCLS archive), or a local file given as
  `enhancer_bed`; `enhancer_bed = NULL` leaves the enhancers out. They are
  lifted from hg19 to hg38 with the same AnnotationHub chain as annotatr
  (`AH14150`).
- `build_hg38_annotations(extra_annotations = )` saves extra ranges, such as
  ENCODE cCREs, in the same file, so `annotate_hg38_dmrs()` reports them
  without passing them on every call. Enhancer IDs (`enhancer:1`, ...)
  number the lifted ranges in genome order, so they may differ from earlier
  runs; the ranges are the same.

## 0.1.0.9007

- `submit_methyl_svs_slurm()` and `run_dss_parallel(backend = "slurm")` now
  pass the submitting session's library folders to the job, as `R_LIBS`, after
  the modules are loaded. Before, `Rscript` on the compute node only searched
  R's own library and `R_LIBS_USER`, so a methylomeTools or DSS installed in a
  lab or project library failed with "there is no package called ...". New
  arguments `lib_paths` and `slurm_lib_paths` default to `.libPaths()`; `NULL`
  turns this off.
- The SVA job now lists the library folders it searched when methylomeTools
  cannot be found.

## 0.1.0.9006

- `run_dss_parallel(parallel_backend = "psock")` no longer sends the full
  BSseq object with every task. Each work unit is written to `unit_inputs/` in
  the output folder, each worker reads only its own unit, and the files are
  deleted afterwards. Before, the function sent to workers carried the whole
  object, so a run with many blocks copied the full dataset once per block.
  Results are unchanged.
- The per-unit fitting code moved out of `run_dss_parallel()` into package-level
  internal functions (`R/dss_workers.R`), used by the serial, fork and PSOCK
  backends. The test plan is built once and shared by all units.
- Removed an unused internal helper (`build_binary_from_levels`).

## 0.1.0.9005

### Fixes that can change results

- `mask_matrices_by_coverage()`: beta values computed from `meth_mat` are now
  calculated after the matrices are aligned. Before, a methylated-count matrix
  whose rows or columns were in a different order from the coverage matrix gave
  wrong beta values without any error.
- `mask_matrices_by_coverage(mode = "subset")` and
  `make_coverage_threshold_matrices()` (which uses subset mode by default) now
  set entries below the coverage limits to `NA` in the rows they keep. Before,
  a "mincov10" matrix kept every value of a CpG if any one sample passed.
- `run_dss_parallel(backend = "slurm")`: the test plan is now resolved once by
  the same code as the in-process backend and saved for the array tasks. This
  fixes binary outcomes (array tasks tested the outcome name instead of the
  design column), `ref = NULL`, numeric `coef` values and formulas or paths
  containing quotes. Generated scripts no longer require `/usr/bin/time`.

### Fixes that add errors or warnings

- `run_dss_parallel()`: a `ref` that is not a level of a binary outcome is now
  an error. Before, the first level was used silently, which could flip the
  sign of every effect. With `ref = NULL`, the chosen level is reported.
- `run_dss_parallel(outcome_type = "auto")`: a numeric outcome with 3 to 10
  whole-number values now gives a warning, since group codes would otherwise
  be fitted as a linear trend.
- `plot_dss_manhattan(directional = TRUE)` now stops for statistics that are
  never negative (omnibus tests), instead of labelling every site "Hyper".
- Matrices with text that cannot be read as numbers now give an error instead
  of silently becoming `NA`. Samples missing from some matrices are dropped
  with a warning.

### Other fixes

- `plot_top_dml_betas_boxplot()`: each sample is now assigned to one tertile
  from its phenotype value. Before, tertiles were computed over all CpG-sample
  rows, so a sample could fall in different tertiles in different panels.
- `prepare_methyl_matrix()`, `run_sva_on_matrix()` and `run_dss_parallel()`
  restore the caller's random-number state and BLAS thread settings on exit.
- `selected_feature_table.tsv.gz` is now gzip-compressed.
- DSS memory logs report memory in use correctly (previously too low).
- `run_combp_on_dss()` defaults to the cores available to the session instead
  of 10.
- The two-worker DSS test is skipped under `devtools::load_all()`, because
  PSOCK workers need an installed copy of the package.
- Block and chromosome partitions were checked to give identical results
  without smoothing; the guides and help page no longer say otherwise.

## 0.1.0.9004

### Breaking changes

These arguments did nothing except warn or error, so they were removed. Code
that passes them now fails with "unused argument".

- `prepare_methyl_matrix()`, `build_methyl_svs()`: removed `workers`, `impute`,
  `impute_method` and `knn_k`. SVA always runs in one R process, and features
  with missing values are always removed. Use `blas_threads` for BLAS threading.
- `build_methyl_svs()`, `run_sva_on_matrix()`: `sva_method` now accepts only
  `"irw"`; `"two_step"` was removed.
- `run_dss_parallel()`: removed `save_test_only`, which was never used.
- `make_dmr_methylation_long()`: removed `dms_row_col`, which was never used.
  All site-level columns in `dmr_dms_long` (for example joined DSS statistics)
  are now carried through, not only a fixed list of names.

### Deprecations

- `run_dss_multifactor_by_chr()`, `make_truseq_mats_by_mincov_from_base()` and
  `process_beta_EPIC()` now give a deprecation warning. Use
  `run_dss_parallel()`, `make_coverage_threshold_matrices()` and
  `align_array_beta_to_cpgs()`.

### Other changes

- SLURM scripts from `submit_methyl_svs_slurm()` no longer contain
  cluster-specific paths. The module init scripts to try are set with
  `options(methylomeTools.module_init = ...)`.
- DSS workers no longer set the unused `NUMEXPR_NUM_THREADS` variable.
- Help pages are now generated with roxygen2 and every exported function has an
  example. `tools/update_usage.R` and `docs/FUNCTION_REFERENCE.md` were removed.
- README and guides were rewritten to describe current behaviour only.
- Internal clean-up: removed a no-op logging function, a placeholder imputation
  function and leftover comments. Results are unchanged.
- `dplyr::select()` calls use strings instead of `.data$`, removing a
  tidyselect deprecation warning.
- `LICENSE.md` is excluded from the built package.

## 0.1.0.9003

- Added a platform-aware BLAS setup guide and linked it from the README and HPC
  documentation.
- Added an optional Python utility for inspecting an OpenBLAS shared library.
- Excluded GitHub citation metadata from the R package source build.
- Analysis functions are unchanged from 0.1.0.9002.

## 0.1.0.9002

- Removed extra empty arguments from help usage and function-reference signatures.
- Initialized PSOCK worker library paths and namespaces explicitly.
- Included unit-specific errors and log paths in failed DSS run messages.
- Forwarded live DSS output-compression and memory-log settings to each unit.
- Used portable character escapes in R source and registered data-mask columns
  for static code analysis.
- Removed an empty argument section from the no-argument database helper.

## 0.1.0.9001

- Converted selected beta values to log2 M values when `value_type = "beta"`.
  Results differ from older beta-input runs; older beta-input caches are rejected.
- Corrected SVA worker reporting. Preprocessing uses one R process; `workers`
  values above one warn. BLAS threading remains separate.
- Honored explicit BLAS thread counts in SLURM arguments, the startup environment,
  and the generated R driver. Thread counts above the CPU allocation are rejected.
- Added errors for rank-deficient or nonnested SVA designs, fractional manual SV
  counts, and SV counts that exhaust residual degrees of freedom.
- Disabled the legacy `two_step` option, which called `svaseq` on methylation
  values. The supported estimator is `sva::sva()` with `sva_method = "irw"`.
- Added regression tests for SVA scale handling, designs, and SLURM thread settings.
- Repaired help-page color defaults and synchronized documented signatures with
  function definitions.

## 0.1.0.9000

- Organized methylation preparation, SVA, DSS, comb-p, annotation, database access,
  and plotting functions into an R package.
- Added DSS PSOCK and fork backends, output configuration guards, and explicit
  resume behavior.
- Added sample-order checks and support for arbitrary unique feature IDs in SVA.
- Added `make_dmr_site_table()` to connect region results to browser inputs.
- Added array-to-CpG mapping with multiple probes, optional sample-name mapping,
  and explicit missing-value handling.
- Added optional installation-library support, MIT licensing, and citation files.

## Deprecated names

| Deprecated name | Use instead |
|---|---|
| `run_dss_multifactor_by_chr()` | `run_dss_parallel()` |
| `make_truseq_mats_by_mincov_from_base()` | `make_coverage_threshold_matrices()` |
| `process_beta_EPIC()` | `align_array_beta_to_cpgs()` |

`process_beta_EPIC()` keeps its original argument names and uses
`na.rm = FALSE`: a CpG is missing for a sample if any of its mapped probes is
missing. CpGs with no matching probe stay missing.
