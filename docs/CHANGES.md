# Changes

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
