test_that("SVA preparation accepts probe IDs and preserves direct sva results", {
  set.seed(11)
  x <- matrix(rnorm(500*24), 500, dimnames=list(paste0("cg", 1:500), paste0("s", 1:24)))
  meta <- data.frame(group=rep(0:1, each=12), row.names=colnames(x))
  mod <- model.matrix(~ group, meta); mod0 <- model.matrix(~ 1, meta)
  prep <- prepare_methyl_matrix(x, value_type="M", feature_strategy="hvf_only",
    n_hvf=200, override_hvf=TRUE, verbose=FALSE)
  result <- run_sva_on_matrix(prep, mod, mod0, num_sv_method="manual", num_sv_manual=1,
                              seed=3, verbose=FALSE)
  set.seed(3)
  direct <- sva::sva(prep$x_sva, mod, mod0, n.sv=1)
  expect_equal(abs(cor(result$sv$SV1, direct$sv[, 1])), 1, tolerance=1e-6)
  expect_identical(result$sv$sample_id, colnames(x))
  expect_error(run_sva_on_matrix(prep, mod[24:1, ], mod0,
    num_sv_method="manual", num_sv_manual=1, verbose=FALSE), "sample order")
})

test_that("beta preparation converts endpoints and preserves M-value inputs", {
  beta <- matrix(seq(0, 1, length.out = 30 * 12), 30,
                 dimnames = list(paste0("cg", 1:30), paste0("s", 1:12)))
  prepare <- function(x, type) {
    prepare_methyl_matrix(x, value_type = type, user_cpg_set = rownames(x),
      feature_strategy = "user_set_only", center_features = FALSE,
      scale_features = FALSE, verbose = FALSE)
  }
  converted <- beta_to_m(beta)
  from_beta <- prepare(beta, "beta")
  from_m <- prepare(converted, "M")
  expect_equal(from_beta$x_sva, converted)
  expect_equal(from_beta$x_sva, from_m$x_sva)
  expect_true(all(is.finite(from_beta$x_sva)))
})

test_that("SVA rejects invalid designs and stale beta preparations", {
  set.seed(5)
  x <- matrix(rnorm(40 * 12), 40,
              dimnames = list(paste0("cg", 1:40), paste0("s", 1:12)))
  meta <- data.frame(group = rep(0:1, each = 6), other = rep(0:2, 4),
                     row.names = colnames(x))
  mod <- model.matrix(~ group, meta)
  mod0 <- model.matrix(~ 1, meta)
  prep <- prepare_methyl_matrix(x, value_type = "M",
    user_cpg_set = rownames(x), feature_strategy = "user_set_only", verbose = FALSE)
  run <- function(full = mod, null = mod0, n = 1, object = prep) {
    run_sva_on_matrix(object, full, null, num_sv_method = "manual",
                      num_sv_manual = n, verbose = FALSE)
  }
  expect_error(run(cbind(mod, duplicate = mod[, 2])), "rank-deficient")
  expect_error(run(null = model.matrix(~ other, meta)), "nested")
  expect_error(run(n = 1.5), "non-negative integer")
  expect_error(run(n = 10), "allow at most")
  expect_error(run_sva_on_matrix(prep, mod, mod0, sva_method = "two_step"), "should be")
  prep$cfg$value_type <- "beta"
  prep$preparation_version <- NULL
  expect_error(run(object = prep), "predates M-value conversion")
})

test_that("removed SVA arguments are rejected and BLAS threads are validated", {
  x <- matrix(rnorm(40 * 12), 40,
              dimnames = list(paste0("cg", 1:40), paste0("s", 1:12)))
  expect_error(prepare_methyl_matrix(x, value_type = "M", workers = 2,
                                     verbose = FALSE), "unused argument")
  expect_error(prepare_methyl_matrix(x, value_type = "M", impute = TRUE,
                                     verbose = FALSE), "unused argument")
  expect_error(.sv_set_blas_threads(c(1, 2)), "positive integer")
})

test_that("deprecated aliases warn and forward", {
  b <- matrix(c(.1, .3), 1, dimnames = list("p1", c("s1", "s2")))
  map <- data.frame(arraymap_probe_epic_v1 = "p1")
  qc <- data.frame(Basename = c("s1", "s2"), sample_id = c("A", "B"))
  expect_warning(out <- process_beta_EPIC(b, qc, map), "deprecated")
  expect_identical(colnames(out), c("A", "B"))
})

test_that("SLURM SVA honors an explicit BLAS thread request", {
  out <- tempfile("sva_slurm_")
  on.exit(unlink(out, recursive = TRUE), add = TRUE)
  x <- matrix(seq_len(120), 10,
              dimnames = list(paste0("cg", 1:10), paste0("s", 1:12)))
  meta <- data.frame(group = rep(0:1, each = 6), row.names = colnames(x))
  mod <- model.matrix(~ group, meta)
  mod0 <- model.matrix(~ 1, meta)
  submit_methyl_svs_slurm(x, mod, mod0, outdir = out, cpus_per_task = 8,
    blas_threads = 2, submit = FALSE, dry_run = TRUE)
  scripts <- list.files(out, pattern = "\\.(sh|sbatch)$", recursive = TRUE, full.names = TRUE)
  expect_gt(length(scripts), 0)
  script <- paste(unlist(lapply(scripts, readLines)), collapse = "\n")
  expect_match(script, "export OPENBLAS_NUM_THREADS=2", fixed = TRUE)
  rds <- list.files(out, pattern = "\\.rds$", recursive = TRUE, full.names = TRUE)
  objects <- lapply(rds, readRDS)
  expect_true(any(vapply(objects, function(x) is.list(x) && identical(x$blas_threads, 2L),
                         logical(1))))
})

test_that("SLURM SVA job searches the submitting session's libraries", {
  lib <- tempfile("lib_")
  dir.create(lib)
  out <- tempfile("sva_slurm_")
  on.exit(unlink(c(out, lib), recursive = TRUE), add = TRUE)
  x <- matrix(seq_len(120), 10,
              dimnames = list(paste0("cg", 1:10), paste0("s", 1:12)))
  meta <- data.frame(group = rep(0:1, each = 6), row.names = colnames(x))
  mod <- model.matrix(~ group, meta)
  mod0 <- model.matrix(~ 1, meta)
  sbatch_of <- function(...) {
    unlink(out, recursive = TRUE)
    job <- submit_methyl_svs_slurm(x, mod, mod0, outdir = out,
      r_module = "r/4.4.1", extra_modules = "openssl/1.1.1",
      submit = FALSE, dry_run = TRUE, ...)
    readLines(job$sbatch)
  }

  # R's own library is dropped; the job's R adds it.
  sb <- sbatch_of(lib_paths = c(lib, .Library))
  lib_line <- grep("^export R_LIBS=", sb)
  expect_length(lib_line, 1)
  expect_identical(sb[lib_line],
    paste0("export R_LIBS=", shQuote(normalizePath(lib), type = "sh")))
  # Set after the modules, before R starts.
  expect_gt(lib_line, max(grep("^module load", sb)))
  expect_lt(lib_line, grep("^Rscript", sb))

  expect_false(any(grepl("R_LIBS", sbatch_of(lib_paths = NULL))))
  expect_error(sbatch_of(lib_paths = "/a:b"), "cannot contain")
})

test_that("SVA functions leave the caller's seed and thread settings unchanged", {
  skip_if_not_installed("RhpcBLASctl")   # without it, blas_threads only warns
  set.seed(11)
  x <- matrix(rnorm(200 * 12), 200,
              dimnames = list(paste0("cg", 1:200), paste0("s", 1:12)))
  meta <- data.frame(group = rep(0:1, each = 6), row.names = colnames(x))
  old_omp <- Sys.getenv("OMP_NUM_THREADS", unset = NA)
  on.exit(if (is.na(old_omp)) Sys.unsetenv("OMP_NUM_THREADS")
          else Sys.setenv(OMP_NUM_THREADS = old_omp), add = TRUE)
  Sys.setenv(OMP_NUM_THREADS = "3")

  set.seed(99)
  seed_before <- .Random.seed
  prep <- prepare_methyl_matrix(x, value_type = "M", feature_strategy = "hvf_only",
    n_hvf = 100, override_hvf = TRUE, seed = 1, blas_threads = 1, verbose = FALSE)
  expect_identical(.Random.seed, seed_before)
  expect_identical(Sys.getenv("OMP_NUM_THREADS"), "3")

  run_sva_on_matrix(prep, model.matrix(~ group, meta), model.matrix(~ 1, meta),
    num_sv_method = "manual", num_sv_manual = 1, seed = 1, blas_threads = 1,
    verbose = FALSE)
  expect_identical(.Random.seed, seed_before)
  expect_identical(Sys.getenv("OMP_NUM_THREADS"), "3")
})

test_that("the selected feature table is written gzip-compressed", {
  set.seed(11)
  x <- matrix(rnorm(200 * 12), 200,
              dimnames = list(paste0("cg", 1:200), paste0("s", 1:12)))
  meta <- data.frame(group = rep(0:1, each = 6), row.names = colnames(x))
  prep <- prepare_methyl_matrix(x, value_type = "M", feature_strategy = "hvf_only",
    n_hvf = 100, override_hvf = TRUE, verbose = FALSE)
  dir <- tempfile("diag_")
  run_sva_on_matrix(prep, model.matrix(~ group, meta), model.matrix(~ 1, meta),
    num_sv_method = "manual", num_sv_manual = 1, diagnostics = "feature_summary",
    diagnostics_dir = dir, verbose = FALSE)
  f <- file.path(dir, "selected_feature_table.tsv.gz")
  expect_true(file.exists(f))
  # gzip files start with the bytes 1f 8b.
  expect_identical(readBin(f, "raw", 2), as.raw(c(0x1f, 0x8b)))
  tab <- utils::read.delim(gzfile(f))
  expect_gt(nrow(tab), 0)
})
