# Deprecated aliases. Each forwards to its replacement with a deprecation
# warning. They will be removed in a future release.

#' Deprecated function names
#'
#' These functions were renamed. They still work but warn, and will be removed
#' in a future release.
#'
#' * `run_dss_multifactor_by_chr()`: use [run_dss_parallel()].
#' * `make_truseq_mats_by_mincov_from_base()`: use
#'   [make_coverage_threshold_matrices()].
#' * `process_beta_EPIC()`: use [align_array_beta_to_cpgs()].
#'
#' @param ... Arguments passed to the replacement function.
#' @param beta_EPIC_i Matrix of EPIC beta values (probes by array samples).
#' @param EPIC_qc Sample sheet mapping array sample IDs to `sample_id`.
#' @param truseq_epic_map_df Data frame mapping CpGs to EPIC probes.
#' @param sample_id_col Column of `EPIC_qc` holding array sample IDs.
#' @param probe_col Column of `truseq_epic_map_df` holding probe IDs.
#'
#' @return The value of the replacement function.
#' @name methylomeTools-deprecated
#' @keywords internal
#' @export
run_dss_multifactor_by_chr <- function(...) {
  .Deprecated("run_dss_parallel", package = "methylomeTools")
  run_dss_parallel(...)
}

#' @rdname methylomeTools-deprecated
#' @export
make_truseq_mats_by_mincov_from_base <- function(...) {
  .Deprecated("make_coverage_threshold_matrices", package = "methylomeTools")
  make_coverage_threshold_matrices(...)
}

# Keeps the original argument names and na.rm = FALSE behaviour.
#' @rdname methylomeTools-deprecated
#' @export
process_beta_EPIC <- function(beta_EPIC_i, EPIC_qc, truseq_epic_map_df,
                              sample_id_col = "Basename",
                              probe_col = "arraymap_probe_epic_v1") {
  .Deprecated("align_array_beta_to_cpgs", package = "methylomeTools")
  mapping <- truseq_epic_map_df
  mapping$.mapping_id <- as.character(mapping[[probe_col]])
  align_array_beta_to_cpgs(beta_EPIC_i, mapping, probe_col = probe_col,
    cpg_id_col = ".mapping_id", sample_metadata = EPIC_qc,
    array_sample_col = sample_id_col, sample_id_col = "sample_id", na.rm = FALSE)
}
