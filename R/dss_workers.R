# Per-unit DSS work, shared by the serial, fork and PSOCK backends of
# run_dss_parallel().
#
# These functions live at package level on purpose. A function defined inside
# run_dss_parallel() carries that function's whole environment, including the
# full BSseq object, whenever it is sent to a PSOCK worker. Package-level
# functions are sent as a reference to the package namespace, so each task
# only carries its own arguments.

# Memory in use by this process, in MB.
.dss_memory_mb <- function() {
  rss_mb <- NA_real_
  vmhwm_mb <- NA_real_
  status_file <- "/proc/self/status"
  if (file.exists(status_file)) {
    txt <- tryCatch(readLines(status_file, warn = FALSE), error = function(e) character())
    parse_kb <- function(z) {
      if (!length(z)) return(NA_real_)
      as.numeric(gsub("[^0-9]", "", z)) / 1024
    }
    rss_mb <- parse_kb(grep("^VmRSS:", txt, value = TRUE))
    vmhwm_mb <- parse_kb(grep("^VmHWM:", txt, value = TRUE))
  }
  # Column 2 of gc() is memory in use, in Mb, for Ncells and Vcells.
  gc_used_mb <- sum(gc()[, 2])
  data.frame(rss_mb = rss_mb, vmhwm_mb = vmhwm_mb, gc_used_mb = gc_used_mb)
}

.dss_log_line <- function(log_file, ...) {
  line <- paste0("[", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "] ",
                 paste0(..., collapse = ""))
  cat(line, "\n", file = log_file, append = TRUE)
}

# Contrast vector comparing the mean of the case levels with the mean of the
# control levels of a factor outcome, in the columns of fit$X.
.dss_level_contrast <- function(fit, outcome_col, case, control, meta_df) {
  xcols <- colnames(fit$X)
  ref_level <- levels(meta_df[[outcome_col]])[1]

  coef_for_level <- function(level_name) {
    if (identical(level_name, ref_level)) return(NULL)
    exact <- c(paste0(outcome_col, level_name),
               paste0(outcome_col, make.names(level_name)))
    hits <- which(xcols %in% exact)
    if (length(hits) == 1) return(hits)
    escaped <- gsub("([.|()\\^{}+$*?]|\\[|\\])", "\\\\\\1", outcome_col)
    hits <- grep(paste0("^", escaped), xcols)
    hit_names <- xcols[hits]
    hit_idx <- hits[grepl(make.names(level_name), make.names(hit_names), fixed = TRUE) |
                      grepl(level_name, hit_names, fixed = TRUE)]
    if (length(hit_idx) == 1) return(hit_idx)
    stop("Could not uniquely map factor level '", level_name,
         "' to fit$X columns. Available: ", paste(xcols, collapse = ", "))
  }

  v <- rep(0, ncol(fit$X))
  for (lv in case) {
    idx <- coef_for_level(lv)
    if (!is.null(idx)) v[idx] <- v[idx] + 1 / length(case)
  }
  for (lv in control) {
    idx <- coef_for_level(lv)
    if (!is.null(idx)) v[idx] <- v[idx] - 1 / length(control)
  }
  matrix(v, ncol = 1)
}

# Fit and test one work unit.
#
# unit:     list with label, chr and n_loci.
# get_data: function() returning the unit's BSseq subset. It is only called if
#           the unit still needs fitting, so resumed units cost no data access.
# plan:     the test plan built once by run_dss_parallel() (meta, formula and
#           the list of tests).
# settings: list of output and fitting options.
#
# Returns a one-row summary list; errors are caught and returned as
# status = "error" so one failed unit does not stop the others.
.dss_run_unit <- function(unit, get_data, plan, settings) {
  label <- unit$label
  chr <- unit$chr
  log_file <- file.path(settings$logs_dir, paste0(settings$result_prefix, "_", label, ".log"))
  res_file <- file.path(settings$results_dir, paste0(settings$result_prefix, "_", label, ".rds"))

  # Skip units that already finished (run_dss_parallel() only allows existing
  # results when resume = TRUE).
  if (file.exists(res_file) &&
      identical(tryCatch(readRDS(res_file)$status, error = function(e) NA), "ok")) {
    return(list(chr = chr, label = label, status = "ok", n_loci = NA,
                result_file = res_file))
  }

  tryCatch(
    .dss_fit_unit(unit, get_data, plan, settings, log_file, res_file),
    error = function(e) {
      .dss_log_line(log_file, "ERROR: ", conditionMessage(e))
      list(chr = chr, label = label, status = "error",
           error = conditionMessage(e), log_file = log_file)
    }
  )
}

.dss_fit_unit <- function(unit, get_data, plan, settings, log_file, res_file) {
  n <- as.integer(settings$pin_blas_threads_n)
  Sys.setenv(OMP_NUM_THREADS = n, OPENBLAS_NUM_THREADS = n,
             MKL_NUM_THREADS = n, VECLIB_MAXIMUM_THREADS = n)
  if (requireNamespace("RhpcBLASctl", quietly = TRUE)) {
    try(RhpcBLASctl::blas_set_num_threads(n), silent = TRUE)
    try(RhpcBLASctl::omp_set_num_threads(n), silent = TRUE)
  }

  label <- unit$label
  chr <- unit$chr
  compress <- switch(settings$save_compression,
                     gzip = "gzip", xz = "xz", none = FALSE, "gzip")
  t0_total <- proc.time()[["elapsed"]]
  mem0 <- .dss_memory_mb()
  .dss_log_line(log_file, "Starting unit: ", label, " (chr=", chr, ")")
  .dss_log_line(log_file, "Initial memory (MB): rss=", round(mem0$rss_mb, 1),
                ", vmhwm=", round(mem0$vmhwm_mb, 1),
                ", gc_used=", round(mem0$gc_used_mb, 1))

  if (isTRUE(unit$n_loci == 0)) {
    out <- list(chr = chr, label = label, status = "empty", n_loci = 0L,
                result_file = NA_character_)
    if (isTRUE(settings$save_rds)) saveRDS(out, res_file, compress = compress)
    .dss_log_line(log_file, "No loci in unit.")
    return(out)
  }

  bs_unit <- get_data()
  n_loci <- nrow(bs_unit)
  .dss_log_line(log_file, "Loci in unit: ", n_loci)

  meta_use <- plan$meta
  formula_use <- plan$formula
  x_preview <- stats::model.matrix(formula_use, data = meta_use)
  if (qr(x_preview)$rank < ncol(x_preview)) {
    stop("Rank-deficient design matrix on ", label)
  }
  .dss_log_line(log_file, "Formula used: ", paste(format(formula_use), collapse = " "))
  .dss_log_line(log_file, "Design columns: ", paste(colnames(x_preview), collapse = ", "))

  t0_fit <- proc.time()[["elapsed"]]
  fit <- DSS::DMLfit.multiFactor(
    BSobj = bs_unit, design = meta_use, formula = formula_use,
    smoothing = settings$smoothing, smoothing.span = settings$smoothing.span
  )
  t_fit <- proc.time()[["elapsed"]] - t0_fit
  .dss_log_line(log_file, "Fit time (sec): ", round(t_fit, 2))

  tests <- list()
  summaries <- list()
  for (tp in plan$test_plan) {
    t0_test <- proc.time()[["elapsed"]]
    res <- switch(
      tp$type,
      coef = DSS::DMLtest.multiFactor(fit, coef = tp$coef),
      term = DSS::DMLtest.multiFactor(fit, term = tp$term),
      contrast = DSS::DMLtest.multiFactor(fit, Contrast = tp$Contrast),
      level_contrast = DSS::DMLtest.multiFactor(
        fit,
        Contrast = .dss_level_contrast(fit, tp$outcome_col, tp$case, tp$control, meta_use)
      ),
      stop("Unknown test type: ", tp$type)
    )
    t_test <- proc.time()[["elapsed"]] - t0_test
    .dss_log_line(log_file, "Test done: ", tp$name, " | loci=", nrow(res),
                  " | sec=", round(t_test, 2))
    tests[[tp$name]] <- res
    summaries[[tp$name]] <- list(name = tp$name, type = tp$type,
                                 time_sec = t_test, n_loci = nrow(res))
  }

  mem1 <- .dss_memory_mb()
  out <- list(
    chr = chr, label = label, status = "ok", n_loci = n_loci,
    tests = tests, test_summaries = summaries,
    timing_sec = list(fit = t_fit, pre_save_total = proc.time()[["elapsed"]] - t0_total)
  )
  if (isTRUE(settings$save_fit)) out$fit <- fit
  if (isTRUE(settings$save_log_memory)) out$memory_mb <- list(start = mem0, end = mem1)

  t0_save <- proc.time()[["elapsed"]]
  if (isTRUE(settings$save_rds)) saveRDS(out, res_file, compress = compress)
  t_save <- proc.time()[["elapsed"]] - t0_save
  t_total <- proc.time()[["elapsed"]] - t0_total
  .dss_log_line(log_file, "Finished unit ", label, " | total sec=", round(t_total, 2),
                " | final rss=", round(mem1$rss_mb, 1))

  if (isTRUE(settings$gc_each_chr)) {
    rm(bs_unit, fit, tests, out)
    invisible(gc())
  }

  list(
    chr = chr, label = label, status = "ok", n_loci = n_loci,
    result_file = if (isTRUE(settings$save_rds)) res_file else NA_character_,
    log_file = log_file, fit_time_sec = t_fit, save_time_sec = t_save,
    total_time_sec = t_total, rss_end_mb = mem1$rss_mb, vmhwm_end_mb = mem1$vmhwm_mb
  )
}

# PSOCK worker setup: use the parent's library paths and load the packages
# whose S4 methods the fits need.
.dss_worker_init <- function(paths) {
  .libPaths(paths)
  for (pkg in c("methylomeTools", "DSS", "bsseq", "GenomicRanges",
                "SummarizedExperiment")) {
    loadNamespace(pkg)
  }
  NULL
}

# PSOCK task: read this unit's BSseq subset from disk, then run it.
.dss_run_unit_file <- function(task, plan, settings) {
  .dss_run_unit(task$unit, function() readRDS(task$unit_file), plan, settings)
}
