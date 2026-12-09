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

test_that("the FANTOM5 enhancer file comes from the first source that works", {
  bed <- tempfile(fileext = ".bed.gz")
  on.exit(unlink(bed), add = TRUE)
  writeLines("chr1\t100\t200", gzfile(bed))

  expect_message(got <- .fetch_enhancer_bed(c(tempfile(), bed)), "File not found")
  expect_identical(got$path, bed)
  expect_identical(got$source, normalizePath(bed))
  expect_false(got$temp)

  expect_error(suppressMessages(.fetch_enhancer_bed(tempfile())),
               "No FANTOM5 enhancer source worked")
  expect_error(.fetch_enhancer_bed(character(0)), "URLs or file paths")
})

test_that("extra annotations take the annotatr chromosomes and columns", {
  base <- annotation_test_ranges()
  GenomeInfoDb::seqlevels(base) <- c("chr1", "chr7")
  GenomeInfoDb::seqlengths(base) <- c(248956422L, 159345973L)

  extra <- GenomicRanges::GRanges(
    c("chr7", "chrUn_KI270302v1"), IRanges::IRanges(c(500, 600), width = 10),
    type = factor(c("encode_ccre_dELS", "encode_ccre_PLS")),
    id = c("EH38E1", "EH38E2"), score = 1:2
  )
  expect_message(got <- .align_annotations(extra, base), "Dropping 1 of 2")
  expect_length(got, 1)
  expect_identical(names(S4Vectors::mcols(got)), names(S4Vectors::mcols(base)))
  expect_identical(got$type, "encode_ccre_dELS")
  expect_identical(got$symbol, NA_character_)
  expect_identical(GenomeInfoDb::seqinfo(got), GenomeInfoDb::seqinfo(base))
  expect_length(c(base, got), 3)

  ensembl_style <- GenomicRanges::GRanges("7", IRanges::IRanges(500, width = 10),
                                          type = "x", id = "y")
  expect_error(.align_annotations(ensembl_style, base), "UCSC names")
})

test_that("build_hg38_annotations checks its arguments before building", {
  for (p in c("annotatr", "AnnotationHub", "rtracklayer",
              "TxDb.Hsapiens.UCSC.hg38.knownGene", "org.Hs.eg.db"))
    skip_if_not_installed(p)
  f <- tempfile(fileext = ".rds")
  on.exit(unlink(f), add = TRUE)
  saveRDS(1, f)
  expect_error(build_hg38_annotations(f), "File exists")
  expect_error(build_hg38_annotations(file.path(tempfile(), "a.rds")),
               "Folder does not exist")

  no_id <- GenomicRanges::GRanges("chr1", IRanges::IRanges(1, 10), type = "x")
  expect_error(build_hg38_annotations(extra_annotations = no_id), "id")
  expect_error(build_hg38_annotations(extra_annotations = data.frame()), "GRanges")
})
