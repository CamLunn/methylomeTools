`%||%` <- function(x, y) if (is.null(x)) y else x

.require_optional <- function(packages) {
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly=TRUE)]
  if (length(missing)) stop("Install optional packages with BiocManager::install(): ",
                           paste(missing, collapse=", "), call.=FALSE)
  invisible(TRUE)
}

.available_workers <- function() {
  if (requireNamespace("parallelly", quietly=TRUE))
    return(max(1L, as.integer(parallelly::availableCores()) - 1L))
  allocated <- suppressWarnings(as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1")))
  if (is.na(allocated) || allocated < 1L) allocated <- 1L
  max(1L, allocated - 1L)
}

# Record BLAS/OpenMP thread settings and return a function that restores
# them. Functions that change thread counts call this first and register the
# result with on.exit(), so the caller's session is left as it was.
.save_thread_settings <- function() {
  vars <- c("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
            "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS")
  old_env <- Sys.getenv(vars, unset = NA, names = TRUE)
  old_blas <- NA_integer_
  old_omp <- NA_integer_
  if (requireNamespace("RhpcBLASctl", quietly = TRUE)) {
    old_blas <- tryCatch(RhpcBLASctl::blas_get_num_procs(),
                         error = function(e) NA_integer_)
    old_omp <- tryCatch(RhpcBLASctl::omp_get_max_threads(),
                        error = function(e) NA_integer_)
  }
  function() {
    for (v in vars) {
      if (is.na(old_env[[v]])) {
        Sys.unsetenv(v)
      } else {
        do.call(Sys.setenv, stats::setNames(list(old_env[[v]]), v))
      }
    }
    if (!is.na(old_blas)) try(RhpcBLASctl::blas_set_num_threads(old_blas), silent = TRUE)
    if (!is.na(old_omp)) try(RhpcBLASctl::omp_set_num_threads(old_omp), silent = TRUE)
    invisible(NULL)
  }
}

# Record the global random number state and return a function that restores
# it, so set.seed() inside a function does not change the caller's stream.
.save_seed <- function() {
  env <- globalenv()
  had_seed <- exists(".Random.seed", envir = env, inherits = FALSE)
  old_seed <- if (had_seed) get(".Random.seed", envir = env, inherits = FALSE) else NULL
  function() {
    if (had_seed) {
      assign(".Random.seed", old_seed, envir = env)
    } else if (exists(".Random.seed", envir = env, inherits = FALSE)) {
      rm(".Random.seed", envir = env)
    }
    invisible(NULL)
  }
}

# Shell lines that give a batch job the submitting session's library folders.
# Rscript on a compute node starts with only R's own library and R_LIBS_USER,
# so packages installed in a lab or project library are not found unless the
# job is told where they are. R's system library is left out because the
# job's R adds its own.
.r_libs_export_lines <- function(lib_paths) {
  if (is.null(lib_paths) || !length(lib_paths)) return(character(0))
  if (!is.character(lib_paths) || anyNA(lib_paths))
    stop("lib_paths must be a character vector of library folders, or NULL")
  system_libs <- normalizePath(c(.Library, .Library.site), mustWork = FALSE)
  lib_paths <- unique(normalizePath(lib_paths, mustWork = FALSE))
  lib_paths <- lib_paths[!lib_paths %in% system_libs]
  if (!length(lib_paths)) return(character(0))
  if (any(grepl(":", lib_paths, fixed = TRUE)))
    stop("Library folders cannot contain ':' (it separates entries in R_LIBS)")
  c("# Library folders from the submitting R session.",
    paste0("export R_LIBS=", shQuote(paste(lib_paths, collapse = ":"), type = "sh")))
}
