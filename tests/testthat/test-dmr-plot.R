dmr_plot_inputs <- function() {
  n <- 6
  bs <- bsseq::BSseq(
    chr = rep("chr1", 3), pos = c(1000, 1100, 1200),
    M = matrix(rep(c(4L, 10L, 16L), times = n), 3), Cov = matrix(20L, 3, n),
    sampleNames = paste0("s", seq_len(n))
  )
  regions <- data.frame(chr = "chr1", start_1based = 1000L, end_1based = 1200L,
                        dmr_id = "d1")
  sites <- make_dmr_site_table(bs, regions, dmr_id_col = "dmr_id")
  meta <- data.frame(sample_id = paste0("s", seq_len(n)),
                     group = rep(c("a", "b"), each = 3))
  # make_dmr_methylation_long() prints a status table; keep test output quiet.
  utils::capture.output(suppressMessages(
    out <- make_dmr_methylation_long(bs, sites, "d1", metadata = meta,
                                     min_coverage = 1L)
  ))
  out
}

# Plot window is 500-1700 (DMR 1000-1200, padding 500).
#   gene 100 (GENEA): canonical T1 named, two transcripts in the window -> T1.2
#   no Entrez ID, ENSG9: no canonical; T3 is longer over its full length -> T3.1
#   gene 200 (GENEB): named canonical T5 is outside the window; T7 flagged -> T7.1
#   gene 300 (GENEC): one transcript -> T8.1
dmr_plot_genes <- function() {
  g <- data.frame(
    chr = "chr1",
    start = c(600, 801, 900, 1300, 5000, 1250, 20000, 600, 1500, 1100),
    end   = c(800, 1500, 1000, 1400, 9000, 1450, 21000, 700, 1600, 1150),
    feature = c("exon", "intron", "exon", "exon", "exon", "exon", "exon",
                "exon", "exon", "exon"),
    strand = "+",
    gene_id = c("100", "100", "100", NA, NA, NA, "200", "200", "200", "300"),
    ensembl_gene_id = c("E1", "E1", "E1", "ENSG9", "ENSG9", "ENSG9", "E2", "E2",
                        "E2", "E3"),
    gene_name = c("GENEA", "GENEA", "GENEA", NA, NA, NA, "GENEB", "GENEB",
                  "GENEB", "GENEC"),
    transcript_id = c("T1.2", "T1.2", "T2.1", "T3.1", "T3.1", "T4.1", "T5.1",
                      "T6.1", "T7.1", "T8.1"),
    canonical_transcript_id = c("T1", "T1", "T1", NA, NA, NA, "T5", "T5", "T5", NA),
    is_canonical_transcript = c(TRUE, TRUE, FALSE, FALSE, FALSE, FALSE, TRUE,
                                FALSE, TRUE, TRUE),
    stringsAsFactors = FALSE
  )
  g
}

drawn_transcripts <- function(out) {
  sort(unique(out$gene_annotations$.plot_transcript_id))
}

test_that("plot_dmr_browser draws one transcript per gene with fallbacks", {
  skip_if_not_installed("patchwork")
  long <- dmr_plot_inputs()
  genes <- dmr_plot_genes()

  expect_message(
    out <- plot_dmr_browser(long$dmr_df, long$methylation_long, "d1",
                            phenotype_col = "group", curve_method = "none",
                            gene_features_df = genes),
    "2 gene\\(s\\).*ENSG9, GENEB"
  )
  expect_s3_class(out$plot, "patchwork")
  expect_identical(drawn_transcripts(out), c("T1.2", "T3.1", "T7.1", "T8.1"))
  # The transcript without an Entrez ID is labelled with its Ensembl gene ID.
  expect_identical(
    unique(out$gene_annotations$.plot_gene_name[
      out$gene_annotations$.plot_transcript_id == "T3.1"]),
    "ENSG9"
  )
})

test_that("plot_dmr_browser reads a path and a data frame the same way", {
  skip_if_not_installed("patchwork")
  long <- dmr_plot_inputs()
  f <- tempfile(fileext = ".rds")
  on.exit(unlink(f), add = TRUE)
  saveRDS(dmr_plot_genes(), f)
  run <- function(genes) {
    suppressMessages(plot_dmr_browser(long$dmr_df, long$methylation_long, "d1",
      phenotype_col = "group", curve_method = "none", gene_features_df = genes))
  }
  expect_identical(run(f)$gene_annotations, run(dmr_plot_genes())$gene_annotations)
  expect_error(run(1), "data frame, or a single path")
})

test_that("plot_dmr_browser works without canonical columns", {
  skip_if_not_installed("patchwork")
  long <- dmr_plot_inputs()
  genes <- dmr_plot_genes()
  genes$canonical_transcript_id <- NULL
  genes$is_canonical_transcript <- NULL
  out <- suppressMessages(plot_dmr_browser(long$dmr_df, long$methylation_long, "d1",
    phenotype_col = "group", curve_method = "none", gene_features_df = genes))
  # Longest transcript per gene; T6.1 and T7.1 tie, so the first ID is used.
  expect_identical(drawn_transcripts(out), c("T1.2", "T3.1", "T6.1", "T8.1"))
})
