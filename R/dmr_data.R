
#' Call differentially methylated regions with comb-p
#'
#' Formats site-level P values for [ENmix::combp()], runs it in `outdir`, and
#' reads back the regions with explicit coordinate columns.
#'
#' @param dss_res Data frame of site results with `chr`, `pos` and the P value
#'   column. An optional `cpg_id` column is used as the probe name.
#' @param outdir Output folder. comb-p writes fixed file names here, so use a
#'   new folder for each run.
#' @param p_col Column of `dss_res` holding P values.
#' @param dist_cutoff Maximum distance in base pairs between neighbouring
#'   sites in a region (`dist.cutoff` in ENmix).
#' @param bin_size Bin size in base pairs for the autocorrelation calculation
#'   (`bin.size` in ENmix).
#' @param seed P value threshold for a site to start a region (`seed` in
#'   ENmix). This is not a random seed.
#' @param n_cores Number of cores ENmix may use. Defaults to the cores
#'   available to this session, minus one.
#' @param make_plots If `TRUE`, let ENmix draw its region and Manhattan plots.
#'
#' @return A list with `input` (the data passed to comb-p) and `dmrs` (a data
#'   frame of regions with `chr`, `start_1based`, `end_1based`, `width_bp`,
#'   `start_bed` and the ENmix columns, or `NULL` when no region was found).
#' @export
#' @examples
#' \dontrun{
#' res <- readRDS("outputs/dss/exposure_merged_results.rds")$main
#' regions <- run_combp_on_dss(res, outdir = tempfile("combp_"))$dmrs
#' }
run_combp_on_dss <- function(
    dss_res,
    outdir = "combp_results",
    p_col = "pvals",
    dist_cutoff = 1000,
    bin_size = 310,
    seed = 0.01,
    n_cores = .available_workers(),
    make_plots = FALSE
) {
  required <- c("chr", "pos", p_col)
  
  missing_cols <- setdiff(required, names(dss_res))
  if (length(missing_cols) > 0) {
    stop(
      "Missing required columns: ",
      paste(missing_cols, collapse = ", ")
    )
  }
  
  # ENmix writes fixed filenames into the working directory
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  
  result_file <- file.path(outdir, "resu_combp.csv")
  
  if (file.exists(result_file)) {
    stop(
      result_file,
      " already exists. Use a new output directory to avoid reading stale results."
    )
  }
  
  combp_input <- dss_res %>%
    transmute(
      # ENmix accepts chromosome labels without the "chr" prefix
      chr   = sub("^chr", "", as.character(chr), ignore.case = TRUE),
      start = as.integer(pos),
      end   = as.integer(pos),
      p     = as.numeric(.data[[p_col]]),
      probe = if ("cpg_id" %in% names(dss_res)) {
        as.character(cpg_id)
      } else {
        paste0(as.character(chr), ".", pos, ".", pos)
      }
    ) %>%
    filter(
      !is.na(chr),
      !is.na(start),
      !is.na(end),
      is.finite(p)
    )
  
  if (anyDuplicated(combp_input[c("chr", "start")])) {
    stop(
      "Duplicated chromosome-position combinations were found. ",
      "Resolve these before running comb-p."
    )
  }
  
  # qnorm() is used internally, so p-values must be strictly between 0 and 1
  combp_input <- combp_input %>%
    mutate(
      p = pmin(pmax(p, 1e-300), 1 - 1e-15),
      chr_order = case_when(
        grepl("^[0-9]+$", chr) ~ as.integer(chr),
        chr == "X" ~ 23L,
        chr == "Y" ~ 24L,
        chr == "M" | chr == "MT" ~ 25L,
        TRUE ~ 999L
      )
    ) %>%
    arrange(chr_order, start) %>%
    dplyr::select(-chr_order)
  
  old_wd <- getwd()
  on.exit(setwd(old_wd), add = TRUE)
  setwd(outdir)
  
  ENmix::combp(
    data = combp_input,
    dist.cutoff = dist_cutoff,
    bin.size = bin_size,
    seed = seed,
    region_plot = make_plots,
    mht_plot = make_plots,
    nCores = n_cores,
    verbose = TRUE
  )
  
  if (!file.exists("resu_combp.csv")) {
    warning("comb-p did not produce resu_combp.csv; it may have found no regions.")
    return(list(
      input = combp_input,
      dmrs = NULL
    ))
  }
  
  combp_dmrs <- read.csv(
    "resu_combp.csv",
    stringsAsFactors = FALSE
  ) %>%
    mutate(
      chr = paste0("chr", chr),
      
      # ENmix subtracts one from the first CpG position when writing output.
      # Keep both BED-like and 1-based coordinates explicit.
      start_bed = start,
      start_1based = start + 1L,
      end_1based = end,
      width_bp = end_1based - start_1based + 1L
    ) %>%
    relocate(chr, start_1based, end_1based, width_bp)
  
  list(
    input = combp_input,
    dmrs = combp_dmrs
  )
}
#' Extract per-sample methylation for one DMR and its surroundings
#'
#' Looks up the CpGs of one DMR in a `BSseq` object, adds neighbouring CpGs
#' within `flank_radius_bp` of the region, and returns read counts, beta
#' values and coverage status in long format for [plot_dmr_browser()].
#'
#' @param bsobj A `BSseq` object.
#' @param dmr_dms_long Data frame with one row per DMR-CpG pair, usually from
#'   [make_dmr_site_table()]. Any extra site-level columns (for example DSS
#'   statistics) are carried through.
#' @param dmr_id The DMR to extract.
#' @param metadata Optional sample metadata joined by `sample_id_col`.
#' @param dmr_id_col,dms_chr_col,dms_pos_col,dmr_chr_col,dmr_start_col,dmr_end_col,dmr_width_col
#'   Column names in `dmr_dms_long`.
#' @param sample_id_col Sample ID column name used in the output and in
#'   `metadata`.
#' @param min_coverage Observations with lower coverage get no beta value and
#'   are labelled as below threshold.
#' @param keep_unobserved If `FALSE`, drop observations without a beta value.
#' @param keep_dms_statistics If `FALSE`, drop the extra site-level columns.
#' @param flank_radius_bp Distance in base pairs beyond each DMR boundary
#'   from which neighbouring CpGs are added.
#'
#' @return A list with `dmr_df` (the DMR interval), `window_df`, `cpg_sites`,
#'   `neighboring_sites`, `methylation_long` (one row per CpG and sample),
#'   `dmr_sites` and `unmatched_sites`.
#' @export
#' @examples
#' bs <- bsseq::BSseq(chr = rep("chr1", 4), pos = c(99, 100, 110, 111),
#'   M = matrix(5L, 4, 3), Cov = matrix(10L, 4, 3),
#'   sampleNames = c("s1", "s2", "s3"))
#' sites <- make_dmr_site_table(bs,
#'   data.frame(chr = "chr1", start_1based = 100L, end_1based = 110L))
#' long <- make_dmr_methylation_long(bs, sites, sites$dmr_id[1],
#'   min_coverage = 1, flank_radius_bp = 5)
#' head(long$methylation_long)
make_dmr_methylation_long <- function(
    bsobj,
    dmr_dms_long,
    dmr_id,
    metadata = NULL,
    
    # dmr_dms_long columns
    dmr_id_col = "dmr_id",
    dms_chr_col = "dms_chr",
    dms_pos_col = "dms_pos",
    dmr_chr_col = "dmr_chr",
    dmr_start_col = "dmr_start",
    dmr_end_col = "dmr_end",
    dmr_width_col = "dmr_width",
    
    # Metadata/sample settings
    sample_id_col = "sample_id",
    min_coverage = 10L,
    
    # Output behavior
    keep_unobserved = TRUE,
    keep_dms_statistics = TRUE,
    
    # Distance beyond each DMR boundary; 0 preserves original site selection
    flank_radius_bp = 0L
) {
  
  # ============================================================
  # Dependencies and validation
  # ============================================================
  
  required_packages <- c(
    "bsseq",
    "GenomicRanges",
    "SummarizedExperiment",
    "dplyr",
    "tidyr",
    "tibble"
  )
  
  missing_packages <- required_packages[
    !vapply(
      required_packages,
      requireNamespace,
      quietly = TRUE,
      FUN.VALUE = logical(1)
    )
  ]
  
  if (length(missing_packages) > 0L) {
    stop(
      "Install the following required packages:\n",
      paste(missing_packages, collapse = ", ")
    )
  }
  
  if (!inherits(bsobj, "BSseq")) {
    stop("`bsobj` must be a BSseq object.")
  }
  
  if (!is.data.frame(dmr_dms_long)) {
    stop("`dmr_dms_long` must be a data frame.")
  }
  
  required_columns <- c(
    dmr_id_col,
    dms_chr_col,
    dms_pos_col,
    dmr_chr_col,
    dmr_start_col,
    dmr_end_col
  )
  
  missing_columns <- setdiff(
    required_columns,
    names(dmr_dms_long)
  )
  
  if (length(missing_columns) > 0L) {
    stop(
      "`dmr_dms_long` is missing required columns: ",
      paste(missing_columns, collapse = ", ")
    )
  }
  
  if (
    length(min_coverage) != 1L ||
    is.na(min_coverage) ||
    !is.numeric(min_coverage) ||
    min_coverage < 1
  ) {
    stop("`min_coverage` must be one positive integer.")
  }
  
  min_coverage <- as.integer(min_coverage)
  
  if (
    length(flank_radius_bp) != 1L ||
    !is.numeric(flank_radius_bp) ||
    is.na(flank_radius_bp) ||
    !is.finite(flank_radius_bp) ||
    flank_radius_bp < 0 ||
    flank_radius_bp != floor(flank_radius_bp) ||
    flank_radius_bp > .Machine$integer.max
  ) {
    stop("`flank_radius_bp` must be one non-negative integer.")
  }
  flank_radius_bp <- as.integer(flank_radius_bp)
  
  # ============================================================
  # Subset dmr_dms_long to the requested DMR
  # ============================================================

  target_dmr_id <- as.character(dmr_id)
  
  if (length(target_dmr_id) != 1L || is.na(target_dmr_id)) {
    stop("`dmr_id` must be one non-missing DMR identifier.")
  }
  
  selected_dmr_long <- dmr_dms_long |>
    dplyr::filter(
      as.character(.data[[dmr_id_col]]) == .env$target_dmr_id
    )
  
  if (nrow(selected_dmr_long) == 0L) {
    available_ids <- unique(
      as.character(dmr_dms_long[[dmr_id_col]])
    )
    
    stop(
      "`dmr_id = \"", target_dmr_id,
      "\"` was not found.\n",
      "Example available IDs: ",
      paste(utils::head(available_ids, 10L), collapse = ", ")
    )
  }
  
  dmr_df <- selected_dmr_long |>
    dplyr::transmute(
      dmr_id = .env$target_dmr_id,
      chr = as.character(.data[[dmr_chr_col]]),
      start = as.integer(.data[[dmr_start_col]]),
      end = as.integer(.data[[dmr_end_col]])
    ) |>
    dplyr::distinct()
  
  if (nrow(dmr_df) != 1L) {
    stop(
      "After filtering to `", target_dmr_id, "`, the selected rows ",
      "correspond to ", nrow(dmr_df),
      " different DMR intervals:\n",
      paste(
        paste0(
          dmr_df$chr, ":",
          dmr_df$start, "-",
          dmr_df$end
        ),
        collapse = "\n"
      )
    )
  }
  
  if (
    is.na(dmr_df$chr) || !nzchar(dmr_df$chr) ||
    is.na(dmr_df$start) || is.na(dmr_df$end) ||
    dmr_df$start < 1L || dmr_df$end < dmr_df$start
  ) {
    stop("The DMR must have a chromosome and valid 1-based inclusive boundaries.")
  }
  
  if (dmr_width_col %in% names(selected_dmr_long)) {
    width_values <- unique(
      as.integer(selected_dmr_long[[dmr_width_col]])
    )
    width_values <- width_values[!is.na(width_values)]
    
    dmr_df$width <- if (length(width_values) > 0L) {
      width_values[[1L]]
    } else {
      dmr_df$end - dmr_df$start + 1L
    }
  } else {
    dmr_df$width <- dmr_df$end - dmr_df$start + 1L
  }
  
  # ============================================================
  # Keep one row per CpG
  # ============================================================

  # Region-level columns describe the DMR, not the CpG. Every other column
  # (coordinates, row index and any site statistics joined by the caller,
  # such as pvals or stat) is carried through per CpG.
  region_columns <- c(
    dmr_id_col,
    dmr_chr_col,
    dmr_start_col,
    dmr_end_col,
    dmr_width_col
  )

  site_columns <- setdiff(
    names(selected_dmr_long),
    region_columns
  )

  dmr_sites <- selected_dmr_long |>
    dplyr::select(
      dplyr::all_of(site_columns)
    ) |>
    dplyr::distinct() |>
    dplyr::mutate(
      dms_chr = as.character(
        .data[[dms_chr_col]]
      ),
      dms_pos = as.integer(
        .data[[dms_pos_col]]
      ),
      cpg_id = paste0(
        .data$dms_chr,
        ":",
        .data$dms_pos
      )
    )
  
  # Warn when one CpG carries conflicting site-level values, then keep
  # one row per genomic CpG.
  duplicate_coordinates <- dmr_sites |>
    dplyr::count(
      .data$dms_chr,
      .data$dms_pos,
      name = "n"
    ) |>
    dplyr::filter(.data$n > 1L)
  
  if (nrow(duplicate_coordinates) > 0L) {
    warning(
      nrow(duplicate_coordinates),
      " CpG coordinate(s) had multiple distinct site-level records. ",
      "The first record per coordinate will be retained."
    )
  }
  
  dmr_sites <- dmr_sites |>
    dplyr::arrange(
      .data$dms_chr,
      .data$dms_pos
    ) |>
    dplyr::distinct(
      .data$dms_chr,
      .data$dms_pos,
      .keep_all = TRUE
    )
  
  if (nrow(dmr_sites) == 0L) {
    stop(
      "No unique CpG sites were found for `dmr_id = ",
      dmr_id,
      "`."
    )
  }
  
  # ============================================================
  # Match DMR CpGs to BSseq rows
  # ============================================================
  
  bs_ranges <- SummarizedExperiment::rowRanges(bsobj)
  
  bs_chr <- as.character(
    GenomicRanges::seqnames(bs_ranges)
  )
  
  bs_pos <- as.integer(
    GenomicRanges::start(bs_ranges)
  )
  
  bs_coordinate <- paste0(
    bs_chr,
    ":",
    bs_pos
  )
  
  if (anyDuplicated(bs_coordinate)) {
    stop(
      "The BSseq object contains duplicated chromosome-position ",
      "coordinates. Coordinate matching would be ambiguous."
    )
  }
  
  requested_coordinate <- paste0(
    dmr_sites$dms_chr,
    ":",
    dmr_sites$dms_pos
  )
  
  bs_index <- match(
    requested_coordinate,
    bs_coordinate
  )
  
  # Chromosome naming differences can produce zero overlaps.
  if (all(is.na(bs_index))) {
    dmr_has_chr <- all(
      grepl("^chr", dmr_sites$dms_chr)
    )
    
    bs_has_chr <- all(
      grepl("^chr", bs_chr)
    )
    
    if (dmr_has_chr != bs_has_chr) {
      if (bs_has_chr) {
        matched_chr <- paste0(
          "chr",
          sub("^chr", "", dmr_sites$dms_chr)
        )
      } else {
        matched_chr <- sub(
          "^chr",
          "",
          dmr_sites$dms_chr
        )
      }
      
      requested_coordinate_alternate <- paste0(
        matched_chr,
        ":",
        dmr_sites$dms_pos
      )
      
      alternate_index <- match(
        requested_coordinate_alternate,
        bs_coordinate
      )
      
      if (any(!is.na(alternate_index))) {
        message(
          "Harmonized chromosome naming between `dmr_dms_long` ",
          "and `bsobj`."
        )
        
        dmr_sites$dms_chr <- matched_chr
        dmr_sites$cpg_id <- requested_coordinate_alternate
        requested_coordinate <- requested_coordinate_alternate
        bs_index <- alternate_index
      }
    }
  }
  
  # Resolve the interval chromosome independently of whether its listed
  # DMR CpGs match. Neighbor retrieval also works when those CpGs are absent.
  interval_chr <- dmr_df$chr[[1L]]
  if (!interval_chr %in% bs_chr) {
    alternate_chr <- if (grepl("^chr", interval_chr)) {
      sub("^chr", "", interval_chr)
    } else {
      paste0("chr", interval_chr)
    }
    if (alternate_chr %in% bs_chr) {
      interval_chr <- alternate_chr
    }
  }
  
  # plot_dmr_browser() filters methylation rows by exact chromosome name.
  # Return the DMR chromosome in the same style as the extracted BSseq rows,
  # while preserving the original DMR boundaries for its highlight.
  dmr_df$chr <- interval_chr
  
  # Genomic positions in this function are 1-based and inclusive.
  window_start <- max(1, as.double(dmr_df$start) - flank_radius_bp)
  window_end <- min(
    .Machine$integer.max,
    as.double(dmr_df$end) + flank_radius_bp
  )
  window_df <- tibble::tibble(
    dmr_id = target_dmr_id,
    chr = interval_chr,
    start = as.integer(window_start),
    end = as.integer(window_end),
    flank_radius_bp = flank_radius_bp
  )
  
  same_dmr_chr <- sub("^chr", "", dmr_sites$dms_chr) ==
    sub("^chr", "", interval_chr)
  same_dmr_chr[is.na(same_dmr_chr)] <- FALSE
  dmr_sites$dms_chr[same_dmr_chr] <- interval_chr
  dmr_sites$cpg_id <- paste0(dmr_sites$dms_chr, ":", dmr_sites$dms_pos)
  bs_index <- match(dmr_sites$cpg_id, bs_coordinate)
  
  # Membership is relative to this DMR, even if a neighbor belongs to another.
  dmr_sites$in_dmr <-
    sub("^chr", "", dmr_sites$dms_chr) == sub("^chr", "", interval_chr) &
    dmr_sites$dms_pos >= dmr_df$start &
    dmr_sites$dms_pos <= dmr_df$end
  dmr_sites$distance_to_dmr_bp <- ifelse(
    sub("^chr", "", dmr_sites$dms_chr) == sub("^chr", "", interval_chr),
    pmax(dmr_df$start - dmr_sites$dms_pos,
         dmr_sites$dms_pos - dmr_df$end, 0),
    NA_real_
  )
  dmr_sites$bsobj_row <- bs_index
  
  missing_sites <- dmr_sites |>
    dplyr::filter(
      is.na(.data$bsobj_row)
    )
  
  if (nrow(missing_sites) > 0L) {
    warning(
      nrow(missing_sites),
      " of ",
      nrow(dmr_sites),
      " DMR CpG sites were not found in `bsobj`. Examples: ",
      paste(
        utils::head(missing_sites$cpg_id, 5L),
        collapse = ", "
      )
    )
  }
  
  matched_sites <- dmr_sites |>
    dplyr::filter(
      !is.na(.data$bsobj_row)
    ) |>
    dplyr::mutate(
      bsobj_row = as.integer(.data$bsobj_row)
    ) |>
    dplyr::arrange(.data$dms_pos)
  
  # Retrieve flanking CpGs from BSseq, including non-significant sites.
  # Do not add unlisted sites inside the DMR: retain the original DMR list.
  neighbor_index <- which(
    bs_chr == interval_chr &
      bs_pos >= window_start & bs_pos <= window_end &
      (bs_pos < dmr_df$start | bs_pos > dmr_df$end)
  )
  neighbor_index <- setdiff(neighbor_index, matched_sites$bsobj_row)
  
  neighboring_sites <- tibble::tibble(
    dms_chr = bs_chr[neighbor_index],
    dms_pos = bs_pos[neighbor_index],
    cpg_id = bs_coordinate[neighbor_index],
    bsobj_row = as.integer(neighbor_index),
    in_dmr = rep(FALSE, length(neighbor_index)),
    distance_to_dmr_bp = pmax(
      dmr_df$start - bs_pos[neighbor_index],
      bs_pos[neighbor_index] - dmr_df$end, 0
    )
  ) |>
    dplyr::arrange(.data$dms_pos)
  
  # Respect custom coordinate column names. dms_row/statistics remain NA
  # for new neighbors because the selected input contains no such records.
  neighboring_sites[[dms_chr_col]] <- neighboring_sites$dms_chr
  neighboring_sites[[dms_pos_col]] <- neighboring_sites$dms_pos
  
  matched_sites <- dplyr::bind_rows(matched_sites, neighboring_sites) |>
    dplyr::arrange(.data$dms_chr, .data$dms_pos)
  
  if (nrow(matched_sites) == 0L) {
    stop(
      "No listed DMR CpGs or flanking CpGs were found in `bsobj`. ",
      "Check the genome build, chromosome naming, and radius."
    )
  }
  
  # ============================================================
  # Extract coverage and methylated-read counts
  # ============================================================
  
  sample_ids <- colnames(bsobj)
  
  if (is.null(sample_ids)) {
    stop("The BSseq object does not have sample names.")
  }
  
  if (anyDuplicated(sample_ids)) {
    stop("The BSseq sample names must be unique.")
  }
  
  coverage_mat <- bsseq::getCoverage(
    BSseq = bsobj,
    type = "Cov"
  )[matched_sites$bsobj_row, , drop = FALSE]
  
  methylated_mat <- bsseq::getCoverage(
    BSseq = bsobj,
    type = "M"
  )[matched_sites$bsobj_row, , drop = FALSE]
  
  coverage_mat <- as.matrix(coverage_mat)
  methylated_mat <- as.matrix(methylated_mat)
  
  storage.mode(coverage_mat) <- "numeric"
  storage.mode(methylated_mat) <- "numeric"
  
  colnames(coverage_mat) <- sample_ids
  colnames(methylated_mat) <- sample_ids
  
  # ============================================================
  # Convert matrices to long format
  # ============================================================
  
  coverage_df <- as.data.frame(
    coverage_mat,
    check.names = FALSE
  )
  
  coverage_df$site_index <- seq_len(
    nrow(coverage_df)
  )
  
  methylated_df <- as.data.frame(
    methylated_mat,
    check.names = FALSE
  )
  
  methylated_df$site_index <- seq_len(
    nrow(methylated_df)
  )
  
  coverage_long <- coverage_df |>
    tidyr::pivot_longer(
      cols = -site_index,
      names_to = sample_id_col,
      values_to = "coverage"
    )
  
  methylated_long <- methylated_df |>
    tidyr::pivot_longer(
      cols = -site_index,
      names_to = sample_id_col,
      values_to = "methylated_reads"
    )
  
  methylation_long <- coverage_long |>
    dplyr::left_join(
      methylated_long,
      by = c(
        "site_index",
        sample_id_col
      )
    )
  
  # Use the column names expected by plot_dmr_browser().
  site_information <- matched_sites |>
    dplyr::mutate(
      site_index = dplyr::row_number(),
      dmr_id = .env$target_dmr_id,
      chr = .data$dms_chr,
      pos = .data$dms_pos
    )
  
  if (!keep_dms_statistics) {
    site_information <- site_information |>
      dplyr::select(
        "site_index",
        "dmr_id",
        "chr",
        "pos",
        "cpg_id",
        "bsobj_row",
        "in_dmr",
        "distance_to_dmr_bp"
      )
  }
  
  methylation_long <- site_information |>
    dplyr::left_join(
      methylation_long,
      by = "site_index"
    )
  
  # ============================================================
  # Restore missingness and calculate beta
  # ============================================================
  
  methylation_long <- methylation_long |>
    dplyr::mutate(
      coverage = as.numeric(.data$coverage),
      methylated_reads = as.numeric(
        .data$methylated_reads
      ),
      
      measurement_status = dplyr::case_when(
        is.na(.data$coverage) |
          is.na(.data$methylated_reads) ~
          "Missing",
        
        .data$coverage < 0 |
          .data$methylated_reads < 0 |
          .data$methylated_reads > .data$coverage ~
          "Invalid",
        
        # Zero coverage is reported in the below-threshold category.
        # Filtering pipelines often store masked sites as 0/0.
        .data$coverage == 0 ~
          paste0("Coverage < ", min_coverage),
        
        # Positive coverage below min_coverage.
        .data$coverage < min_coverage ~
          paste0("Coverage < ", min_coverage),
        
        TRUE ~
          "Observed"
      ),
      
      beta = dplyr::if_else(
        .data$measurement_status == "Observed",
        .data$methylated_reads / .data$coverage,
        NA_real_
      ),
      
      methylation_percent = 100 * .data$beta,
      is_observed = .data$measurement_status == "Observed"
    )
  
  # ============================================================
  # Join phenotype/sample metadata
  # ============================================================
  
  if (!is.null(metadata)) {
    metadata <- as.data.frame(metadata)
    
    if (!sample_id_col %in% names(metadata)) {
      # Allow sample IDs stored as row names.
      metadata[[sample_id_col]] <- rownames(metadata)
    }
    
    metadata[[sample_id_col]] <- as.character(
      metadata[[sample_id_col]]
    )
    
    if (anyNA(metadata[[sample_id_col]])) {
      stop(
        "The metadata contains missing sample IDs in `",
        sample_id_col,
        "`."
      )
    }
    
    if (anyDuplicated(metadata[[sample_id_col]])) {
      duplicated_ids <- unique(
        metadata[[sample_id_col]][
          duplicated(metadata[[sample_id_col]])
        ]
      )
      
      stop(
        "The metadata contains duplicated sample IDs: ",
        paste(
          utils::head(duplicated_ids, 10L),
          collapse = ", "
        )
      )
    }
    
    missing_metadata <- setdiff(
      sample_ids,
      metadata[[sample_id_col]]
    )
    
    if (length(missing_metadata) > 0L) {
      warning(
        length(missing_metadata),
        " BSseq samples were not found in the metadata. ",
        "Their phenotype values will be NA."
      )
    }
    
    methylation_long <- methylation_long |>
      dplyr::left_join(
        metadata,
        by = sample_id_col,
        # Preserve plotting columns (chr, pos, beta, coverage, etc.).
        # Conflicting metadata columns receive a _metadata suffix.
        suffix = c("", "_metadata")
      )
  }
  
  # ============================================================
  # Final formatting
  # ============================================================
  
  methylation_long <- methylation_long |>
    dplyr::mutate(
      measurement_status = factor(
        .data$measurement_status,
        levels = c(
          "Observed",
          paste0("Coverage < ", min_coverage),
          "Missing",
          "Invalid"
        )
      )
    ) |>
    dplyr::arrange(
      .data$pos,
      .data[[sample_id_col]]
    ) |>
    dplyr::select(
      -"site_index"
    )
  
  if (!keep_unobserved) {
    methylation_long <- methylation_long |>
      dplyr::filter(.data$is_observed)
  }
  
  message(
    "DMR: ", dmr_id, "\n",
    "DMR interval: ",
    dmr_df$chr, ":",
    format(dmr_df$start, big.mark = ","),
    "-",
    format(dmr_df$end, big.mark = ","), "\n",
    "Unique CpGs in dmr_dms_long: ",
    format(nrow(dmr_sites), big.mark = ","), "\n",
    "CpGs inside the DMR matched to bsobj: ",
    format(sum(matched_sites$in_dmr), big.mark = ","), "\n",
    "Flanking radius (bp): ", flank_radius_bp, "\n",
    "Neighboring CpGs added: ",
    format(nrow(neighboring_sites), big.mark = ","), "\n",
    "Total CpGs extracted: ",
    format(nrow(matched_sites), big.mark = ","), "\n",
    "Samples: ",
    format(length(sample_ids), big.mark = ","), "\n",
    "CpG-sample observations: ",
    format(nrow(methylation_long), big.mark = ",")
  )
  
  print(
    table(
      methylation_long$measurement_status,
      useNA = "ifany"
    )
  )
  
  list(
    dmr_df = dmr_df,
    window_df = window_df,
    cpg_sites = matched_sites,
    neighboring_sites = neighboring_sites,
    methylation_long = methylation_long,
    dmr_sites = dmr_sites,
    unmatched_sites = missing_sites
  )
}
