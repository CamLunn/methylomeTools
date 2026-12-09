#' Annotate DMRs with hg38 genes, CpG islands and enhancers
#'
#' Overlaps regions with annotatr's hg38 gene, CpG island and FANTOM5
#' enhancer annotations (plus any custom ranges), and adds the nearest gene
#' and distance to that gene's TSS from `TxDb.Hsapiens.UCSC.hg38.knownGene`.
#'
#' Building the annotations downloads data and takes several minutes. Build
#' them once with [build_hg38_annotations()], save them to a file, and pass
#' that file as `annotations` (or set the `methylomeTools.hg38_annotations`
#' option) so that later calls need no internet access.
#'
#' @param dmr_df Data frame of regions with 1-based, closed coordinates.
#' @param chr_col,start_col,end_col Coordinate columns; chromosomes may be
#'   given with or without the `chr` prefix.
#' @param dmr_id_col Optional ID column; `NULL` numbers the regions.
#' @param include_intergenic_cpg If `FALSE`, drop the broad "inter-CpG-island"
#'   category.
#' @param extra_annotations Optional `GRanges` of extra annotations (for
#'   example ENCODE cCREs), with optional `type` and `id` metadata columns.
#' @param annotations Prebuilt annotations from [build_hg38_annotations()]: a
#'   path to the saved `.rds` file, or the `GRanges` itself. Defaults to
#'   `getOption("methylomeTools.hg38_annotations")`; when that is `NULL`, the
#'   annotations are built in this call, which needs internet access.
#'
#' @return `dmr_df` with added annotation columns: overlapping annotation
#'   types, CpG island context, gene features, overlapping genes and
#'   transcripts, promoter and regulatory overlap flags, nearest gene and
#'   distances to its body and TSS.
#' @export
#' @examples
#' \dontrun{
#' annotate_hg38_dmrs(data.frame(chr = "chr7", start_1based = 27100000,
#'                               end_1based = 27101000))
#' }
annotate_hg38_dmrs <- function(
    dmr_df,
    chr_col = "chr",
    start_col = "start_1based",
    end_col = "end_1based",
    dmr_id_col = NULL,
    include_intergenic_cpg = TRUE,
    extra_annotations = NULL,
    annotations = getOption("methylomeTools.hg38_annotations")
) {
  
  .require_optional(c("annotatr", "GenomicFeatures", "TxDb.Hsapiens.UCSC.hg38.knownGene", "org.Hs.eg.db", "AnnotationDbi"))
  required <- c(chr_col, start_col, end_col)
  
  if (!all(required %in% names(dmr_df))) {
    stop(
      "Missing required columns: ",
      paste(setdiff(required, names(dmr_df)), collapse = ", ")
    )
  }
  
  # ----------------------------------------------------------
  # Prepare DMR coordinates
  # ----------------------------------------------------------
  
  dmrs <- as.data.frame(dmr_df)
  
  dmrs$.dmr_index <- seq_len(nrow(dmrs))
  
  if (is.null(dmr_id_col)) {
    dmrs$.dmr_id <- paste0("DMR_", dmrs$.dmr_index)
  } else {
    if (!dmr_id_col %in% names(dmrs)) {
      stop("The dmr_id_col was not found in dmr_df.")
    }
    
    dmrs$.dmr_id <- as.character(dmrs[[dmr_id_col]])
  }
  
  dmrs$.chr <- as.character(dmrs[[chr_col]])
  dmrs$.chr <- ifelse(
    grepl("^chr", dmrs$.chr, ignore.case = TRUE),
    sub("^chr", "chr", dmrs$.chr, ignore.case = TRUE),
    paste0("chr", dmrs$.chr)
  )
  
  dmrs$.start <- as.integer(dmrs[[start_col]])
  dmrs$.end <- as.integer(dmrs[[end_col]])
  
  if (anyNA(dmrs[, c(".chr", ".start", ".end")])) {
    stop("Missing chromosome, start, or end values were found.")
  }
  
  if (any(dmrs$.start < 1L)) {
    stop(
      "Coordinates must be 1-based. ",
      "If using raw ENmix output, its 'start' column may be BED-like ",
      "and should be converted using start_1based = start + 1."
    )
  }
  
  if (any(dmrs$.start > dmrs$.end)) {
    stop("At least one DMR has start > end.")
  }
  
  gr_dmrs <- GenomicRanges::GRanges(
    seqnames = dmrs$.chr,
    ranges = IRanges::IRanges(
      start = dmrs$.start,
      end = dmrs$.end
    ),
    strand = "*",
    dmr_index = dmrs$.dmr_index,
    dmr_id = dmrs$.dmr_id
  )
  
  # Restrict to standard human chromosomes
  standard_chr <- paste0(
    "chr",
    c(1:22, "X", "Y", "M")
  )
  
  if (any(!as.character(GenomicRanges::seqnames(gr_dmrs)) %in% standard_chr)) {
    warning(
      "Some DMRs are not on standard chromosomes. ",
      "They will be retained but may not receive annotations."
    )
  }
  
  # ----------------------------------------------------------
  # Load or build the annotations
  # ----------------------------------------------------------
  
  annotations_gr <- .load_hg38_annotations(annotations)
  
  # Optionally exclude the very broad inter-CpG-island category
  if (!include_intergenic_cpg) {
    annotations_gr <- annotations_gr[
      S4Vectors::mcols(annotations_gr)$type != "hg38_cpg_inter"
    ]
  }
  
  # Optional custom regulatory annotations, e.g. ENCODE cCREs
  if (!is.null(extra_annotations)) {
    if (!inherits(extra_annotations, "GRanges")) {
      stop("extra_annotations must be a GRanges object.")
    }
    
    if (is.null(S4Vectors::mcols(extra_annotations)$type)) {
      S4Vectors::mcols(extra_annotations)$type <- "hg38_custom_regulatory"
    }
    
    if (is.null(S4Vectors::mcols(extra_annotations)$id)) {
      S4Vectors::mcols(extra_annotations)$id <- paste0(
        "custom_",
        seq_along(extra_annotations)
      )
    }
    
    annotations_gr <- c(annotations_gr, extra_annotations)
  }
  
  # Harmonize chromosome naming
  GenomeInfoDb::seqlevelsStyle(annotations_gr) <- "UCSC"
  
  common_seqlevels <- intersect(
    GenomeInfoDb::seqlevels(gr_dmrs),
    GenomeInfoDb::seqlevels(annotations_gr)
  )
  
  gr_dmrs_overlap <- GenomeInfoDb::keepSeqlevels(
    gr_dmrs,
    common_seqlevels,
    pruning.mode = "coarse"
  )
  
  annotations_overlap <- GenomeInfoDb::keepSeqlevels(
    annotations_gr,
    common_seqlevels,
    pruning.mode = "coarse"
  )
  
  # ----------------------------------------------------------
  # Find overlapping annotations
  # ----------------------------------------------------------
  
  annotation_hits <- GenomicRanges::findOverlaps(
    gr_dmrs_overlap,
    annotations_overlap,
    ignore.strand = TRUE
  )
  
  if (length(annotation_hits) > 0) {
    
    annot_hit_df <- tibble::tibble(
      dmr_index = S4Vectors::mcols(gr_dmrs_overlap)$dmr_index[
        S4Vectors::queryHits(annotation_hits)
      ],
      annotation_type = as.character(
        S4Vectors::mcols(annotations_overlap)$type[
          S4Vectors::subjectHits(annotation_hits)
        ]
      ),
      annotation_id = as.character(
        S4Vectors::mcols(annotations_overlap)$id[
          S4Vectors::subjectHits(annotation_hits)
        ]
      ),
      gene_symbol = as.character(
        S4Vectors::mcols(annotations_overlap)$symbol[
          S4Vectors::subjectHits(annotation_hits)
        ]
      ),
      gene_id = as.character(
        S4Vectors::mcols(annotations_overlap)$gene_id[
          S4Vectors::subjectHits(annotation_hits)
        ]
      ),
      transcript_id = as.character(
        S4Vectors::mcols(annotations_overlap)$tx_id[
          S4Vectors::subjectHits(annotation_hits)
        ]
      )
    )
    
  } else {
    
    annot_hit_df <- tibble::tibble(
      dmr_index = integer(),
      annotation_type = character(),
      annotation_id = character(),
      gene_symbol = character(),
      gene_id = character(),
      transcript_id = character()
    )
  }
  
  collapse_unique <- function(x) {
    x <- unique(x[!is.na(x) & x != ""])
    
    if (length(x) == 0) {
      return(NA_character_)
    }
    
    paste(sort(x), collapse = ";")
  }
  
  # ----------------------------------------------------------
  # Collapse annotations to one row per DMR
  # ----------------------------------------------------------
  
  annotation_summary <- annot_hit_df %>%
    dplyr::group_by(dmr_index) %>%
    dplyr::summarise(
      overlapping_annotation_types = collapse_unique(
        sub("^hg38_", "", annotation_type)
      ),
      
      cpg_annotation = collapse_unique(
        sub(
          "^hg38_cpg_",
          "",
          annotation_type[grepl("^hg38_cpg_", annotation_type)]
        )
      ),
      
      gene_features = collapse_unique(
        sub(
          "^hg38_genes_",
          "",
          annotation_type[grepl("^hg38_genes_", annotation_type)]
        )
      ),
      
      overlapping_genes = collapse_unique(
        gene_symbol[
          grepl("^hg38_genes_", annotation_type)
        ]
      ),
      
      overlapping_gene_ids = collapse_unique(
        gene_id[
          grepl("^hg38_genes_", annotation_type)
        ]
      ),
      
      overlapping_transcripts = collapse_unique(
        transcript_id[
          grepl("^hg38_genes_", annotation_type)
        ]
      ),
      
      enhancer_overlap = any(
        grepl("enhancer", annotation_type, ignore.case = TRUE)
      ),
      
      enhancer_ids = collapse_unique(
        annotation_id[
          grepl("enhancer", annotation_type, ignore.case = TRUE)
        ]
      ),
      
      promoter_overlap = any(
        annotation_type == "hg38_genes_promoters"
      ),
      
      regulatory_annotations = collapse_unique(
        sub(
          "^hg38_",
          "",
          annotation_type[
            grepl(
              "promoter|enhancer|regulatory",
              annotation_type,
              ignore.case = TRUE
            )
          ]
        )
      ),
      
      .groups = "drop"
    )
  
  # ----------------------------------------------------------
  # Obtain gene-level hg38 knownGene loci
  # ----------------------------------------------------------
  
  txdb <- TxDb.Hsapiens.UCSC.hg38.knownGene::TxDb.Hsapiens.UCSC.hg38.knownGene
  
  gene_gr <- GenomicFeatures::genes(
    txdb,
    single.strand.genes.only = TRUE
  )
  
  GenomeInfoDb::seqlevelsStyle(gene_gr) <- "UCSC"
  
  gene_gr <- GenomeInfoDb::keepStandardChromosomes(
    gene_gr,
    pruning.mode = "coarse"
  )
  
  gene_entrez <- names(gene_gr)
  
  gene_symbol <- AnnotationDbi::mapIds(
    org.Hs.eg.db::org.Hs.eg.db,
    keys = gene_entrez,
    keytype = "ENTREZID",
    column = "SYMBOL",
    multiVals = "first"
  )
  
  S4Vectors::mcols(gene_gr)$entrez_id <- gene_entrez
  S4Vectors::mcols(gene_gr)$symbol <- unname(gene_symbol)
  
  # ----------------------------------------------------------
  # Find closest gene
  # ----------------------------------------------------------
  
  closest_gene_index <- GenomicRanges::nearest(
    gr_dmrs,
    gene_gr,
    select = "arbitrary",
    ignore.strand = TRUE
  )
  
  closest_gene <- tibble::tibble(
    dmr_index = dmrs$.dmr_index,
    nearest_gene_symbol = NA_character_,
    nearest_gene_entrez = NA_character_,
    nearest_gene_chr = NA_character_,
    nearest_gene_start = NA_integer_,
    nearest_gene_end = NA_integer_,
    nearest_gene_strand = NA_character_,
    distance_to_gene_bp = NA_integer_,
    overlaps_nearest_gene_body = NA,
    nearest_gene_tss = NA_integer_,
    distance_to_tss_bp = NA_integer_,
    signed_distance_to_tss_bp = NA_integer_,
    position_relative_to_gene = NA_character_
  )
  
  valid <- which(!is.na(closest_gene_index))
  
  if (length(valid) > 0) {
    
    matched_genes <- gene_gr[closest_gene_index[valid]]
    matched_dmrs <- gr_dmrs[valid]
    
    # Edge-to-edge distance to gene body
    gene_body_distance <- pmax(
      BiocGenerics::start(matched_genes) - BiocGenerics::end(matched_dmrs),
      BiocGenerics::start(matched_dmrs) - BiocGenerics::end(matched_genes),
      0L
    )
    
    overlaps_gene <- IRanges::overlapsAny(
      matched_dmrs,
      matched_genes,
      ignore.strand = TRUE
    )
    
    # TSS is strand-specific
    gene_tss <- ifelse(
      as.character(GenomicRanges::strand(matched_genes)) == "-",
      BiocGenerics::end(matched_genes),
      BiocGenerics::start(matched_genes)
    )
    
    dmr_midpoint <- floor(
      (BiocGenerics::start(matched_dmrs) + BiocGenerics::end(matched_dmrs)) / 2
    )
    
    # Positive values are downstream relative to transcription
    signed_tss_distance <- ifelse(
      as.character(GenomicRanges::strand(matched_genes)) == "-",
      gene_tss - dmr_midpoint,
      dmr_midpoint - gene_tss
    )
    
    relative_position <- case_when(
      overlaps_gene ~ "overlaps_gene_body",
      signed_tss_distance < 0 ~ "upstream",
      signed_tss_distance > 0 ~ "downstream",
      TRUE ~ "at_TSS"
    )
    
    closest_gene[valid, ] <- tibble::tibble(
      dmr_index = dmrs$.dmr_index[valid],
      nearest_gene_symbol = as.character(
        S4Vectors::mcols(matched_genes)$symbol
      ),
      nearest_gene_entrez = as.character(
        S4Vectors::mcols(matched_genes)$entrez_id
      ),
      nearest_gene_chr = as.character(
        GenomicRanges::seqnames(matched_genes)
      ),
      nearest_gene_start = BiocGenerics::start(matched_genes),
      nearest_gene_end = BiocGenerics::end(matched_genes),
      nearest_gene_strand = as.character(
        GenomicRanges::strand(matched_genes)
      ),
      distance_to_gene_bp = as.integer(gene_body_distance),
      overlaps_nearest_gene_body = overlaps_gene,
      nearest_gene_tss = as.integer(gene_tss),
      distance_to_tss_bp = as.integer(
        abs(signed_tss_distance)
      ),
      signed_distance_to_tss_bp = as.integer(
        signed_tss_distance
      ),
      position_relative_to_gene = relative_position
    )
  }
  
  # ----------------------------------------------------------
  # Return one annotated row per DMR
  # ----------------------------------------------------------
  
  original_cols <- names(dmr_df)
  
  # Avoid returning the original ID column twice
  if (!is.null(dmr_id_col)) {
    original_cols <- setdiff(original_cols, dmr_id_col)
  }
  
  output <- dmrs %>%
    dplyr::left_join(
      annotation_summary,
      by = c(".dmr_index" = "dmr_index")
    ) %>%
    dplyr::left_join(
      closest_gene,
      by = c(".dmr_index" = "dmr_index")
    ) %>%
    dplyr::mutate(
      enhancer_overlap = dplyr::coalesce(
        enhancer_overlap,
        FALSE
      ),
      promoter_overlap = dplyr::coalesce(
        promoter_overlap,
        FALSE
      ),
      cpg_context = dplyr::case_when(
        grepl(
          "islands",
          cpg_annotation,
          ignore.case = TRUE
        ) ~ "CpG island",
        
        grepl(
          "shores",
          cpg_annotation,
          ignore.case = TRUE
        ) ~ "CpG shore",
        
        grepl(
          "shelves",
          cpg_annotation,
          ignore.case = TRUE
        ) ~ "CpG shelf",
        
        grepl(
          "inter",
          cpg_annotation,
          ignore.case = TRUE
        ) ~ "Inter-CGI",
        
        TRUE ~ NA_character_
      )
    ) %>%
    dplyr::rename(
      dmr_id = .dmr_id
    ) %>%
    dplyr::select(
      dmr_id,
      dplyr::all_of(original_cols),
      nearest_gene_symbol,
      nearest_gene_entrez,
      distance_to_gene_bp,
      overlaps_nearest_gene_body,
      position_relative_to_gene,
      nearest_gene_tss,
      distance_to_tss_bp,
      signed_distance_to_tss_bp,
      nearest_gene_chr,
      nearest_gene_start,
      nearest_gene_end,
      nearest_gene_strand,
      overlapping_genes,
      gene_features,
      promoter_overlap,
      enhancer_overlap,
      enhancer_ids,
      regulatory_annotations,
      cpg_context,
      cpg_annotation,
      overlapping_annotation_types,
      dplyr::everything()
    ) %>%
    dplyr::select(
      -dplyr::starts_with(".")
    )
  
  return(output)
}


# annotatr codes built by build_hg38_annotations(), besides the enhancers.
.hg38_annotatr_codes <- c(
  "hg38_basicgenes",                 # 1-5 kb upstream, promoters, UTRs, exons, introns
  "hg38_cpgs",                       # CpG islands, shores, shelves, inter-CGI
  "hg38_genes_intergenic",
  "hg38_genes_intronexonboundaries"
)

# The FANTOM5 permissive enhancer file (hg19) that annotatr uses, and two
# mirrors of it, tried in this order.
.fantom5_enhancer_urls <- paste0(c(
  "https://fantom.gsc.riken.jp/5/datafiles/phase2.0/extra/Enhancers/",
  "https://fantoms.gsc.riken.jp/5/datafiles/latest/extra/Enhancers/",
  "https://dbarchive.biosciencedbc.jp/data/fantom5/datafiles/LATEST/extra/Enhancers/"
), "human_permissive_enhancers_phase_1_and_2.bed.gz")

#' Build the hg38 annotations used by annotate_hg38_dmrs()
#'
#' Builds annotatr's hg38 gene and CpG island annotations and the FANTOM5
#' enhancers, adds any extra annotations you supply, and optionally saves the
#' result to a file. Run it once on a machine with internet access, then pass
#' the file to [annotate_hg38_dmrs()] (argument `annotations`, or the
#' `methylomeTools.hg38_annotations` option): later calls load it in seconds
#' and need no downloads.
#'
#' @param file Optional `.rds` path to save the annotations to. Its folder must
#'   exist.
#' @param enhancer_bed Where to get the FANTOM5 permissive enhancer BED file
#'   (hg19): URLs or local paths, tried in order until one works. The default
#'   is the FANTOM5 server followed by two mirrors, all over HTTPS (annotatr in
#'   Bioconductor 3.20 and earlier uses plain HTTP, which fails). `NULL` leaves
#'   FANTOM5 enhancers out.
#' @param extra_annotations Optional `GRanges` to save with the annotations,
#'   for example ENCODE cCREs, with 1-based closed coordinates and metadata
#'   columns `type` and `id`, and UCSC chromosome names (`chr1`). Ranges on
#'   chromosomes annotatr does not use are dropped. Choose `type` values with care: [annotate_hg38_dmrs()] counts
#'   any type containing "enhancer" towards `enhancer_overlap`, and treats
#'   types starting with `hg38_genes_` or `hg38_cpg_` as annotatr's. A prefix
#'   such as `encode_ccre_` keeps them separate.
#' @param overwrite If `FALSE`, an existing `file` is an error.
#'
#' @details The enhancers are lifted from hg19 to hg38 with the UCSC chain in
#'   AnnotationHub (`AH14150`), as annotatr does. Their `id`s
#'   (`enhancer:1`, ...) number the lifted ranges in genome order. The build
#'   date, annotatr version, the enhancer source used and the number of ranges
#'   of each extra type are stored in `S4Vectors::metadata()` of the result.
#'
#' @return Invisibly, a `GRanges` with metadata columns `id`, `tx_id`,
#'   `gene_id`, `symbol` and `type`.
#' @export
#' @examples
#' \dontrun{
#' build_hg38_annotations("hg38_annotations.rds")
#' options(methylomeTools.hg38_annotations = "hg38_annotations.rds")
#' }
build_hg38_annotations <- function(
    file = NULL,
    enhancer_bed = .fantom5_enhancer_urls,
    extra_annotations = NULL,
    overwrite = FALSE
) {
  .require_optional(c("annotatr", "AnnotationHub", "rtracklayer",
                      "TxDb.Hsapiens.UCSC.hg38.knownGene", "org.Hs.eg.db"))
  if (!is.null(file)) {
    stopifnot(is.character(file), length(file) == 1L)
    if (file.exists(file) && !isTRUE(overwrite))
      stop("File exists: ", file, ". Use overwrite = TRUE to replace it.")
    if (!dir.exists(dirname(file)))
      stop("Folder does not exist: ", dirname(file))
  }
  if (!is.null(extra_annotations)) .check_extra_annotations(extra_annotations)

  message("Building annotatr hg38 gene and CpG island annotations...")
  base <- annotatr::build_annotations(genome = "hg38",
                                      annotations = .hg38_annotatr_codes)
  parts <- list(base)

  enhancer_source <- NA_character_
  n_enhancers <- 0L
  if (!is.null(enhancer_bed)) {
    message("Building FANTOM5 enhancers...")
    bed <- .fetch_enhancer_bed(enhancer_bed)
    if (bed$temp) on.exit(unlink(bed$path), add = TRUE)
    enh <- .align_annotations(.lift_fantom_enhancers(bed$path), base)
    enhancer_source <- bed$source
    n_enhancers <- length(enh)
    parts <- c(parts, list(enh))
  } else {
    message("Leaving out FANTOM5 enhancers (enhancer_bed = NULL).")
  }

  extra_types <- integer(0)
  if (!is.null(extra_annotations)) {
    extra <- .align_annotations(extra_annotations, base)
    extra_types <- c(table(S4Vectors::mcols(extra)$type))
    parts <- c(parts, list(extra))
  }

  annots <- do.call(c, unname(parts))
  S4Vectors::metadata(annots) <- list(
    built = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"),
    annotatr_version = as.character(utils::packageVersion("annotatr")),
    annotatr_codes = .hg38_annotatr_codes,
    enhancer_source = enhancer_source,
    n_enhancers = n_enhancers,
    extra_types = extra_types
  )

  if (!is.null(file)) {
    saveRDS(annots, file)
    message("Saved ", length(annots), " annotations to ", file)
  }
  invisible(annots)
}

# Path to the FANTOM5 enhancer BED: the first source that works. URLs are
# downloaded to a temporary file (temp = TRUE).
.fetch_enhancer_bed <- function(sources) {
  if (!is.character(sources) || !length(sources) || anyNA(sources))
    stop("enhancer_bed must be URLs or file paths, or NULL", call. = FALSE)
  for (src in sources) {
    if (grepl("^(https?|ftp)://", src)) {
      path <- tempfile(fileext = ".bed.gz")
      ok <- tryCatch({
        utils::download.file(src, path, mode = "wb", quiet = TRUE)
        TRUE
      }, error = function(e) FALSE, warning = function(w) FALSE)
      if (ok && file.exists(path) && file.size(path) > 0)
        return(list(path = path, source = src, temp = TRUE))
      unlink(path)
      message("Could not download ", src)
    } else if (file.exists(src) && file.size(src) > 0) {
      return(list(path = src, source = normalizePath(src), temp = FALSE))
    } else {
      message("File not found: ", src)
    }
  }
  stop("No FANTOM5 enhancer source worked. Download ",
       "human_permissive_enhancers_phase_1_and_2.bed.gz on a machine with ",
       "internet access and pass its path as enhancer_bed, or use ",
       "enhancer_bed = NULL to leave the enhancers out.", call. = FALSE)
}

# FANTOM5 permissive enhancers (hg19 BED), lifted to hg38 as annotatr does.
.lift_fantom_enhancers <- function(path) {
  hg19 <- rtracklayer::import.bed(path)
  chain <- AnnotationHub::AnnotationHub()[["AH14150"]]   # UCSC hg19ToHg38
  enh <- sort(unlist(rtracklayer::liftOver(hg19, chain)))
  enh <- GenomicRanges::granges(enh)
  S4Vectors::mcols(enh)$id <- paste0("enhancer:", seq_along(enh))
  S4Vectors::mcols(enh)$type <- "hg38_enhancers_fantom"
  enh
}

.check_extra_annotations <- function(x) {
  if (!inherits(x, "GRanges"))
    stop("extra_annotations must be a GRanges", call. = FALSE)
  missing <- setdiff(c("type", "id"), names(S4Vectors::mcols(x)))
  if (length(missing))
    stop("extra_annotations lack metadata columns: ",
         paste(missing, collapse = ", "), call. = FALSE)
  if (anyNA(S4Vectors::mcols(x)$type))
    stop("extra_annotations has missing type values", call. = FALSE)
  invisible(TRUE)
}

# Give ranges the chromosomes, lengths and metadata columns of the annotatr
# ranges, so they combine with c(). Ranges on other chromosomes are dropped.
.align_annotations <- function(gr, base) {
  gr <- GenomicRanges::granges(gr, use.mcols = TRUE)
  keep <- as.character(GenomicRanges::seqnames(gr)) %in% GenomeInfoDb::seqlevels(base)
  if (length(gr) && !any(keep))
    stop("None of the ranges are on the annotatr chromosomes; use UCSC names ",
         "such as chr1", call. = FALSE)
  if (!all(keep))
    message("Dropping ", sum(!keep), " of ", length(gr),
            " ranges on chromosomes not in the annotatr annotations")
  gr <- gr[keep]
  GenomeInfoDb::seqlevels(gr) <- GenomeInfoDb::seqlevels(base)
  GenomeInfoDb::seqinfo(gr) <- GenomeInfoDb::seqinfo(base)
  cols <- names(S4Vectors::mcols(base))
  for (cl in setdiff(cols, names(S4Vectors::mcols(gr))))
    S4Vectors::mcols(gr)[[cl]] <- NA_character_
  for (cl in intersect(c("id", "type"), cols))
    S4Vectors::mcols(gr)[[cl]] <- as.character(S4Vectors::mcols(gr)[[cl]])
  S4Vectors::mcols(gr) <- S4Vectors::mcols(gr)[, cols, drop = FALSE]
  gr
}

# Annotations for annotate_hg38_dmrs(): a saved file, a GRanges, or NULL to
# build them now.
.load_hg38_annotations <- function(annotations) {
  if (is.null(annotations)) return(build_hg38_annotations())
  if (is.character(annotations)) {
    stopifnot(length(annotations) == 1L)
    if (!file.exists(annotations))
      stop("Annotation file not found: ", annotations,
           "\nBuild it with build_hg38_annotations(file = ...).", call. = FALSE)
    annotations <- readRDS(annotations)
  }
  if (!inherits(annotations, "GRanges"))
    stop("annotations must be a GRanges, the path of one saved with ",
         "build_hg38_annotations(), or NULL.", call. = FALSE)
  needed <- c("id", "tx_id", "gene_id", "symbol", "type")
  missing <- setdiff(needed, names(S4Vectors::mcols(annotations)))
  if (length(missing))
    stop("annotations lack metadata columns: ", paste(missing, collapse = ", "),
         call. = FALSE)
  annotations
}
