test_that("DSS serial and PSOCK agree with direct chromosome fits", {
  skip_if_not_installed("DSS")
  set.seed(18)
  meta <- data.frame(sample_id=paste0("s", 1:16), exposure=rep(0:1, each=8))
  chr <- rep(c("chr1", "chr2"), each=100)
  pos <- rep(seq(100, by=20, length.out=100), 2)
  cov <- matrix(30L, 200, 16)
  meth <- matrix(rbinom(3200, 30, .4), 200, 16)
  bs <- bsseq::BSseq(chr=chr, pos=pos, M=meth, Cov=cov, sampleNames=meta$sample_id)
  run <- function(workers) {
    out <- tempfile("dss_")
    run_dss_parallel(bs, meta, ~ exposure, outcome_col="exposure", outcome_type="continuous",
      sample_id_col="sample_id", partition_mode="chromosome", n_workers=workers,
      parallel_backend="psock", outdir=out, result_prefix="test",
      save_compression="none", verbose=FALSE)
    tab <- readRDS(file.path(out, "test_merged_results.rds"))$main
    tab[order(tab$chr, tab$pos), ]
  }
  a <- run(1)
  if (!(requireNamespace("pkgload", quietly = TRUE) &&
        pkgload::is_dev_package("methylomeTools"))) {
    # PSOCK workers load the installed package, which load_all() doesn't provide.
    b <- run(2)
    expect_equal(a$pvals, b$pvals, tolerance=1e-8)
  }
  direct <- lapply(unique(chr), function(ch) {
    fit <- DSS::DMLfit.multiFactor(bs[chr == ch, ], design=meta, formula=~ exposure, smoothing=FALSE)
    DSS::DMLtest.multiFactor(fit, coef="exposure")
  })
  direct <- do.call(rbind, direct)
  direct <- direct[order(direct$chr, direct$pos), ]
  expect_equal(a$pvals, direct$pvals, tolerance=1e-8)
  expect_equal(a$fdr_global, p.adjust(a$pvals, "BH"))
})

dss_test_data <- function(group) {
  set.seed(7)
  n <- length(group)
  meta <- data.frame(sample_id = paste0("s", seq_len(n)), group = group,
                     stringsAsFactors = FALSE)
  chr <- rep(c("chr1", "chr2"), each = 60)
  pos <- rep(seq(100, by = 20, length.out = 60), 2)
  cov <- matrix(30L, 120, n)
  meth <- matrix(rbinom(120 * n, 30, 0.4), 120, n)
  bs <- bsseq::BSseq(chr = chr, pos = pos, M = meth, Cov = cov,
                     sampleNames = meta$sample_id)
  list(bs = bs, meta = meta)
}

run_binary <- function(d, ...) {
  run_dss_parallel(d$bs, d$meta, ~ group, outcome_col = "group",
    outcome_type = "binary", sample_id_col = "sample_id",
    partition_mode = "chromosome", n_workers = 1, outdir = tempfile("dss_"),
    result_prefix = "test", save_compression = "none", ...)
}

test_that("an unknown binary reference level is an error, not a silent switch", {
  skip_if_not_installed("DSS")
  d <- dss_test_data(rep(c("case", "control"), each = 6))
  expect_error(run_binary(d, ref = "Control", verbose = FALSE), "not a level")
  expect_message(run_binary(d, ref = NULL, verbose = TRUE),
                 "'case' as the reference level")
})

test_that("numeric outcomes that look like group codes give a warning", {
  skip_if_not_installed("DSS")
  d <- dss_test_data(rep(1:3, each = 4))
  expect_warning(
    run_dss_parallel(d$bs, d$meta, ~ group, outcome_col = "group",
      sample_id_col = "sample_id", partition_mode = "chromosome",
      n_workers = 1, outdir = tempfile("dss_"), verbose = FALSE),
    "group codes"
  )
})

test_that("SLURM array tasks test the same binary coefficient as a live run", {
  skip_if_not_installed("DSS")
  skip_on_os("windows")
  d <- dss_test_data(rep(c("case", "control"), each = 6))

  live_dir <- tempfile("dss_live_")
  run_dss_parallel(d$bs, d$meta, ~ group, outcome_col = "group",
    outcome_type = "binary", ref = "control", sample_id_col = "sample_id",
    partition_mode = "chromosome", n_workers = 1, outdir = live_dir,
    result_prefix = "test", save_compression = "none", verbose = FALSE)
  live <- readRDS(file.path(live_dir, "test_merged_results.rds"))$main

  slurm <- run_dss_parallel(d$bs, d$meta, ~ group, outcome_col = "group",
    outcome_type = "binary", ref = "control", sample_id_col = "sample_id",
    partition_mode = "chromosome", backend = "slurm",
    outdir = tempfile("dss_slurm_"), result_prefix = "test", verbose = FALSE)

  # The plan names the real design column, not the raw outcome name.
  plan <- readRDS(slurm$plan_file)
  expect_identical(plan$test_plan[[1]]$coef, "groupcase")

  # Run array task 1 with the arguments written into the sbatch script.
  sb <- readLines(slurm$sbatch_script)
  arg_lines <- grep("^  '.*=", sb, value = TRUE)
  args <- sub("^  '(.*)'( \\\\)?$", "\\1", arg_lines)
  args <- c(args, "task_id=1")
  rscript <- file.path(R.home("bin"), "Rscript")
  out <- system2(rscript, c(shQuote(slurm$worker_script), shQuote(args)),
                 stdout = TRUE, stderr = TRUE,
                 env = paste0("R_LIBS=", paste(.libPaths(), collapse = ":")))
  status <- attr(out, "status")
  expect_true(is.null(status) || status == 0, info = paste(out, collapse = "\n"))

  mani <- utils::read.table(slurm$slurm_manifest_file, header = TRUE, sep = "\t")
  label <- mani$label[mani$task_id == 1]
  task <- readRDS(file.path(slurm$results_dir, paste0("test_", label, ".rds")))
  expect_identical(task$status, "ok")
  got <- task$tests$main
  ref_tab <- live[live$chr == mani$chr[mani$task_id == 1], ]
  got <- got[order(got$pos), ]
  ref_tab <- ref_tab[order(ref_tab$pos), ]
  expect_equal(got$pvals, ref_tab$pvals, tolerance = 1e-8)
})

test_that("block and chromosome partitions give identical results without smoothing", {
  skip_if_not_installed("DSS")
  d <- dss_test_data(rep(c("case", "control"), each = 6))
  fit <- function(mode, size = 150000L) {
    out <- tempfile("dss_part_")
    run_dss_parallel(d$bs, d$meta, ~ group, outcome_col = "group",
      outcome_type = "binary", ref = "control", sample_id_col = "sample_id",
      partition_mode = mode, target_block_size = size, n_workers = 1,
      outdir = out, result_prefix = "p", save_compression = "none", verbose = FALSE)
    r <- readRDS(file.path(out, "p_merged_results.rds"))$main
    r[order(r$chr, r$pos), ]
  }
  expect_equal(fit("block", 20L)$pvals, fit("chromosome")$pvals, tolerance = 1e-10)
})
