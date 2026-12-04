test_that("directional Manhattan plots reject statistics with no sign", {
  set.seed(1)
  res <- data.frame(chr = rep(c("chr1", "chr2"), each = 50),
                    pos = rep(seq_len(50) * 1000, 2),
                    pvals = runif(100))
  res$fdr_global <- p.adjust(res$pvals, "BH")
  res$stat <- rchisq(100, df = 2)   # omnibus test: never negative
  expect_error(plot_dss_manhattan(res, directional = TRUE), "signed statistic")
  expect_s3_class(plot_dss_manhattan(res, directional = FALSE)$plot, "ggplot")
  res$stat <- rnorm(100)
  expect_s3_class(plot_dss_manhattan(res, directional = TRUE)$plot, "ggplot")
})

test_that("each sample falls in one tertile across all box-plot panels", {
  set.seed(1)
  n <- 12
  cov <- matrix(20L, 3, n)
  cov[1, 1:4] <- 0L   # first CpG has no coverage for four samples
  meth <- matrix(rbinom(3 * n, 20, 0.5), 3)
  meth[cov == 0L] <- 0L
  bs <- bsseq::BSseq(chr = rep("chr1", 3), pos = c(100, 200, 300),
    M = meth, Cov = cov, sampleNames = paste0("s", seq_len(n)))
  dml <- data.frame(chr = "chr1", pos = c(100, 200, 300),
                    fdr_global = c(0.01, 0.02, 0.03))
  meta <- data.frame(sample_id = paste0("s", seq_len(n)), age = seq_len(n))
  out <- plot_top_dml_betas_boxplot(bs, dml, meta, group_col = "age", top_n = 3)
  per_sample <- unique(out$plot_df[, c(".sample_id", "group_tertile")])
  expect_equal(nrow(per_sample), n)
  # Tertiles follow age: the youngest four are "Low", the oldest four "High".
  low <- per_sample$.sample_id[per_sample$group_tertile == "Low"]
  expect_setequal(low, paste0("s", 1:4))
})
