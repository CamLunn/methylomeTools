#' methylomeTools: methylation analysis, parallel modeling and visualization
#'
#' Tools for sequencing-based DNA methylation studies: coverage filtering,
#' surrogate variable analysis ([build_methyl_svs()]), parallel DSS modeling
#' ([run_dss_parallel()]), comb-p region calling ([run_combp_on_dss()]),
#' site and region plots, hg38 annotation and CpG metadata database helpers.
#'
#' @keywords internal
#' @import dplyr
#' @importFrom rlang .data .env :=
#' @importFrom stats model.matrix setNames
#' @importFrom utils head write.table read.csv
#' @importFrom graphics plot hist
"_PACKAGE"
