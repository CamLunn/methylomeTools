annotation_test_ranges <- function() {
  gr <- GenomicRanges::GRanges(
    c("chr7", "chr7"),
    IRanges::IRanges(c(27100000, 27200000), width = 1000)
  )
  S4Vectors::mcols(gr) <- S4Vectors::DataFrame(
    id = c("enhancer:1", "island:1"),
    tx_id = NA_character_, gene_id = NA_character_, symbol = NA_character_,
    type = c("hg38_enhancers_fantom", "hg38_cpg_islands")
  )
  gr
}

skip_without_annotation_packages <- function() {
  for (p in c("annotatr", "GenomicFeatures", "AnnotationDbi",
              "TxDb.Hsapiens.UCSC.hg38.knownGene", "org.Hs.eg.db"))
    skip_if_not_installed(p)
}

test_that("annotate_hg38_dmrs uses saved annotations instead of building them", {
  skip_without_annotation_packages()
  gr <- annotation_test_ranges()
  f <- tempfile(fileext = ".rds")
  on.exit(unlink(f), add = TRUE)
  saveRDS(gr, f)

  dmrs <- data.frame(chr = "7", start = c(27100500, 27300000),
                     end = c(27100600, 27300100), id = c("a", "b"))
  run <- function(...) {
    out <- annotate_hg38_dmrs(dmrs, start_col = "start", end_col = "end",
                              dmr_id_col = "id", ...)
    out[match(dmrs$id, out$dmr_id), ]
  }

  # From a file: only region "a" overlaps the enhancer.
  from_file <- run(annotations = f)
  expect_identical(from_file$enhancer_overlap, c(TRUE, FALSE))
  expect_identical(from_file$enhancer_ids, c("enhancer:1", NA_character_))

  # A GRanges and the option give the same result.
  expect_equal(run(annotations = gr), from_file)
  old <- options(methylomeTools.hg38_annotations = f)
  on.exit(options(old), add = TRUE)
  expect_equal(run(), from_file)
})

test_that("annotate_hg38_dmrs rejects missing or incomplete annotations", {
  skip_without_annotation_packages()
  dmrs <- data.frame(chr = "chr7", start_1based = 27100500, end_1based = 27100600)
  expect_error(annotate_hg38_dmrs(dmrs, annotations = tempfile(fileext = ".rds")),
               "not found")
  bad <- annotation_test_ranges()
  S4Vectors::mcols(bad)$symbol <- NULL
  expect_error(annotate_hg38_dmrs(dmrs, annotations = bad), "symbol")
  expect_error(annotate_hg38_dmrs(dmrs, annotations = data.frame()), "GRanges")
})
