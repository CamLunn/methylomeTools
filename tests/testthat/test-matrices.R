test_that("beta conversion preserves scale, missingness and names", {
  b <- matrix(c(0, .25, .5, .75, 1, NA), 3, dimnames=list(letters[1:3], c("s1", "s2")))
  m <- beta_to_m(b)
  expect_equal(m[2, 1], log2(.25/.75))
  expect_true(is.finite(m[1, 1]))
  expect_true(is.na(m[3, 2]))
  expect_identical(dimnames(m), dimnames(b))
  expect_error(beta_to_m(matrix(1.2)), "between")
})

test_that("array mappings retain row order and handle absent probes", {
  b <- matrix(c(.1, .3, .5, .2, .4, .6), 3,
              dimnames=list(c("p1", "p2", "p3"), c("s1", "s2")))
  map <- data.frame(cpg_id=c("cgA", "cgB", "cgC"), probe_ids=c("p3,p1,p2", "absent", "p2"))
  x <- align_array_beta_to_cpgs(b, map)
  expect_identical(rownames(x), map$cpg_id)
  expect_equal(as.numeric(x[1, ]), c(.3, .4))
  expect_true(all(is.na(x[2, ])))
  expect_equal(as.numeric(x[3, ]), c(.3, .4))
})

test_that("beta is computed after aligning meth and cov matrices", {
  cov <- matrix(c(10, 20, 40, 10, 20, 40), 3,
                dimnames = list(c("a", "b", "c"), c("s1", "s2")))
  meth <- matrix(c(5, 5, 10, 1, 2, 4), 3,
                 dimnames = list(c("a", "b", "c"), c("s1", "s2")))
  expected <- meth / cov
  # Same loci and samples, different order.
  meth_shuffled <- meth[c("c", "a", "b"), c("s2", "s1")]
  out <- mask_matrices_by_coverage(cov, meth_mat = meth_shuffled,
                                   return_what = "beta", verbose = FALSE)
  expect_equal(out[rownames(expected), colnames(expected)], expected)
})

test_that("subset mode masks failing entries in the rows it keeps", {
  cov <- matrix(c(2, 30, 5, 12, 1, 3), 3,
                dimnames = list(c("a", "b", "c"), c("s1", "s2")))
  meth <- round(cov / 2)
  out <- mask_matrices_by_coverage(cov, meth_mat = meth, lo.count = 10,
                                   mode = "subset", keep_rule = "any",
                                   return_what = "all", verbose = FALSE)
  # Rows with at least one passing sample are kept ...
  expect_identical(rownames(out$cov), c("a", "b"))
  # ... but no returned value comes from coverage below 10.
  expect_true(all(is.na(out$cov) | out$cov >= 10))
  expect_identical(is.na(out$beta), is.na(out$cov))
  expect_true(is.na(out$beta["a", "s1"]))
  expect_equal(out$beta["a", "s2"], meth["a", "s2"] / 12)

  bins <- make_coverage_threshold_matrices(meth_mat = meth, cov_mat = cov,
    thresholds = 10, return_what = "cov", verbose = FALSE)
  expect_true(all(is.na(bins[[1]]) | bins[[1]] >= 10))
})

test_that("non-numeric matrix values are rejected, not silently set to NA", {
  cov <- data.frame(s1 = c("10", "x"), s2 = c("5", "8"),
                    row.names = c("a", "b"))
  expect_error(mask_matrices_by_coverage(cov, meth_mat = cov, verbose = FALSE),
               "non-numeric")
  ok <- data.frame(s1 = c("10", NA), s2 = c("5", "8"), row.names = c("a", "b"))
  expect_silent(mask_matrices_by_coverage(ok, meth_mat = ok, verbose = FALSE))
})

test_that("samples missing from some matrices are dropped with a warning", {
  cov <- matrix(10, 2, 3, dimnames = list(c("a", "b"), c("s1", "s2", "s3")))
  meth <- cov[, c("s1", "s2")] / 2
  expect_warning(
    out <- mask_matrices_by_coverage(cov, meth_mat = meth, verbose = FALSE),
    "s3"
  )
  expect_identical(colnames(out), c("s1", "s2"))
})
