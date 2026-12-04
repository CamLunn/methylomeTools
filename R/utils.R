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
