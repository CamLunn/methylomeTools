#' Plot DMR counts across annotation categories as stacked bars
#'
#' Draws one horizontal bar per location (for example CpG context or gene
#' feature), stacked by a second category (for example direction of the
#' methylation difference), with a count label at the end of each bar.
#'
#' @param data Data frame with one row per DMR, or per DMR and location when a
#'   DMR falls in several locations (each row is counted once).
#' @param location_col,stack_col Columns giving the bar (y axis) and the stack
#'   category, as strings or unquoted names. Rows missing either are dropped.
#' @param location_levels Optional order of the bars, bottom to top. Locations
#'   not listed are dropped with a warning. If `NULL`, bars are ordered by
#'   total (largest at the top) or by first appearance; see `sort_by_total`.
#' @param stack_levels Optional order of the stack categories. Every observed
#'   value must be listed. If `NULL`, order of first appearance.
#' @param stack_labels Optional display labels for the stack categories: a
#'   vector named by `stack_levels`, or an unnamed vector in the same order.
#' @param stack_colors Optional fill colours, named by display label or by
#'   stack level.
#' @param title,subtitle,x_label Plot text. If `subtitle` is `NULL`, it gives
#'   the number of rows counted.
#' @param sort_by_total If `TRUE` and `location_levels` is `NULL`, order bars by
#'   total count.
#' @param show_labels Draw the count label at the end of each bar.
#' @param label_stack Stack category to report in the end label, next to the
#'   total: for example `"Hypo"` gives "Total: 120 | Hypomethylated: 45
#'   (37.5%)". If `NULL`, the label lists every category.
#' @param show_percent Add each category's percentage of the bar to the label.
#' @param label_separator Separator between the parts of the label.
#' @param label_size Text size of the label.
#' @param right_expansion Extra space to the right of the longest bar for the
#'   labels, as a fraction of the x range.
#'
#' @return A `ggplot` object. Its `data` element holds the counts per location
#'   and stack category (`n`, `n_total`, `proportion`, `percent`).
#' @export
#' @examples
#' dmrs <- data.frame(
#'   cpg_context = c("CpG island", "CpG island", "CpG shore", "Inter-CGI"),
#'   direction = c("Hypo", "Hyper", "Hypo", "Hypo")
#' )
#' plot_dmr_stacked_counts(
#'   dmrs, "cpg_context", "direction",
#'   stack_levels = c("Hypo", "Hyper"),
#'   stack_labels = c(Hypo = "Hypomethylated", Hyper = "Hypermethylated"),
#'   label_stack = "Hypo"
#' )
plot_dmr_stacked_counts <- function(
    data,
    location_col,
    stack_col,
    location_levels = NULL,
    stack_levels = NULL,
    stack_labels = NULL,
    stack_colors = NULL,
    title = "DMR distribution across genomic annotations",
    subtitle = NULL,
    x_label = "Number of DMRs",
    sort_by_total = TRUE,
    show_labels = TRUE,
    label_stack = NULL,
    show_percent = TRUE,
    label_separator = " | ",
    label_size = 3.2,
    right_expansion = 0.75
) {

  if (!is.data.frame(data)) stop("`data` must be a data frame.")
  location_name <- rlang::as_name(rlang::ensym(location_col))
  stack_name <- rlang::as_name(rlang::ensym(stack_col))
  missing_cols <- setdiff(c(location_name, stack_name), names(data))
  if (length(missing_cols) > 0L) {
    stop("`data` has no column: ", paste(missing_cols, collapse = ", "))
  }

  # Rows with both a location and a stack category
  input_df <- data.frame(
    .location = as.character(data[[location_name]]),
    .stack = as.character(data[[stack_name]]),
    stringsAsFactors = FALSE
  )
  input_df <- input_df[!is.na(input_df$.location) & !is.na(input_df$.stack), ,
                       drop = FALSE]
  if (nrow(input_df) == 0L) {
    stop("No non-missing observations remain for `", location_name,
         "` and `", stack_name, "`.")
  }

  # Stack order and labels
  stack_levels <- if (is.null(stack_levels)) {
    unique(input_df$.stack)
  } else {
    as.character(stack_levels)
  }
  unlisted_stack_values <- setdiff(unique(input_df$.stack), stack_levels)
  if (length(unlisted_stack_values) > 0L) {
    stop("The following observed values are missing from `stack_levels`: ",
         paste(unlisted_stack_values, collapse = ", "))
  }

  if (is.null(stack_labels)) {
    stack_labels <- stats::setNames(stack_levels, stack_levels)
  } else if (is.null(names(stack_labels))) {
    if (length(stack_labels) != length(stack_levels)) {
      stop("Unnamed `stack_labels` must have the same length as `stack_levels`.")
    }
    stack_labels <- stats::setNames(as.character(stack_labels), stack_levels)
  } else {
    missing_labels <- setdiff(stack_levels, names(stack_labels))
    if (length(missing_labels) > 0L) {
      stop("No display labels were supplied for: ",
           paste(missing_labels, collapse = ", "))
    }
    stack_labels <- stats::setNames(as.character(stack_labels[stack_levels]),
                                    stack_levels)
  }
  display_labels <- unname(stack_labels[stack_levels])

  if (!is.null(label_stack)) {
    if (!is.character(label_stack) || length(label_stack) != 1L ||
        !label_stack %in% stack_levels) {
      stop("`label_stack` must be one of `stack_levels`: ",
           paste(stack_levels, collapse = ", "))
    }
  }

  # Counts per location and stack category, including zero counts
  plot_df <- input_df |>
    dplyr::count(.location, .stack, name = "n") |>
    tidyr::complete(.location, .stack = stack_levels, fill = list(n = 0L)) |>
    dplyr::group_by(.location) |>
    dplyr::mutate(
      n_total = sum(.data$n),
      proportion = dplyr::if_else(.data$n_total > 0, .data$n / .data$n_total, 0),
      percent = 100 * .data$proportion
    ) |>
    dplyr::ungroup()

  # Location order (factor levels go bottom to top)
  if (is.null(location_levels)) {
    location_levels <- if (sort_by_total) {
      plot_df |>
        dplyr::distinct(.data$.location, .data$n_total) |>
        dplyr::arrange(.data$n_total, .data$.location) |>
        dplyr::pull(".location")
    } else {
      unique(input_df$.location)
    }
  } else {
    location_levels <- as.character(location_levels)
    unlisted_locations <- setdiff(unique(input_df$.location), location_levels)
    if (length(unlisted_locations) > 0L) {
      warning("The following locations are omitted because they are not in ",
              "`location_levels`: ", paste(unlisted_locations, collapse = ", "))
    }
  }

  plot_df <- plot_df |>
    dplyr::mutate(
      location_plot = factor(.data$.location, levels = location_levels),
      stack_plot = factor(.data$.stack, levels = stack_levels,
                          labels = display_labels)
    ) |>
    dplyr::filter(!is.na(.data$location_plot), !is.na(.data$stack_plot))
  if (nrow(plot_df) == 0L) {
    stop("No locations in `location_levels` occur in the data.")
  }

  if (is.null(subtitle)) {
    subtitle <- paste0("Stacked bars show counts among ",
                       scales::comma(sum(plot_df$n)), " annotated DMRs")
  }

  p <- ggplot2::ggplot(
    plot_df,
    ggplot2::aes(x = .data$n, y = .data$location_plot, fill = .data$stack_plot)
  ) +
    ggplot2::geom_col(width = 0.72, color = "black", linewidth = 0.25)

  # One label at the end of each bar: the total, then one category or all
  if (show_labels) {
    part <- function(n, percent, label) {
      if (show_percent) {
        sprintf("%s: %s (%.1f%%)", label, scales::comma(n), percent)
      } else {
        sprintf("%s: %s", label, scales::comma(n))
      }
    }
    label_rows <- if (is.null(label_stack)) {
      plot_df
    } else {
      plot_df[plot_df$.stack == label_stack, , drop = FALSE]
    }
    end_labels <- label_rows |>
      dplyr::arrange(.data$location_plot, .data$stack_plot) |>
      dplyr::group_by(.data$location_plot, .data$n_total) |>
      dplyr::summarise(
        label = paste(
          c(paste0("Total: ", scales::comma(dplyr::first(.data$n_total))),
            part(.data$n, .data$percent, as.character(.data$stack_plot))),
          collapse = label_separator
        ),
        .groups = "drop"
      )
    p <- p +
      ggplot2::geom_text(
        data = end_labels,
        ggplot2::aes(x = .data$n_total, y = .data$location_plot,
                     label = .data$label),
        inherit.aes = FALSE, hjust = -0.05, size = label_size, color = "black"
      )
  }

  if (!is.null(stack_colors)) {
    # Accept colours named by stack level as well as by display label
    if (!is.null(names(stack_colors)) &&
        all(stack_levels %in% names(stack_colors)) &&
        !all(display_labels %in% names(stack_colors))) {
      stack_colors <- stats::setNames(unname(stack_colors[stack_levels]),
                                      display_labels)
    }
    missing_colors <- setdiff(display_labels, names(stack_colors))
    if (length(missing_colors) > 0L) {
      stop("`stack_colors` is missing colors for: ",
           paste(missing_colors, collapse = ", "))
    }
    p <- p + ggplot2::scale_fill_manual(values = stack_colors,
                                        breaks = display_labels,
                                        drop = FALSE, name = NULL)
  } else {
    p <- p + ggplot2::scale_fill_discrete(drop = FALSE, name = NULL)
  }

  p +
    ggplot2::scale_x_continuous(
      labels = scales::comma,
      expand = ggplot2::expansion(mult = c(0, right_expansion))
    ) +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::labs(x = x_label, y = NULL, title = title, subtitle = subtitle) +
    ggplot2::theme_classic(base_size = 12) +
    ggplot2::theme(
      axis.title.x = ggplot2::element_text(size = 12,
                                           margin = ggplot2::margin(t = 8)),
      axis.text.x = ggplot2::element_text(size = 10, color = "black"),
      axis.text.y = ggplot2::element_text(size = 10.5, color = "black"),
      axis.line.y = ggplot2::element_blank(),
      axis.ticks.y = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(size = 14, face = "bold"),
      plot.subtitle = ggplot2::element_text(size = 10.5, color = "grey30",
                                            margin = ggplot2::margin(b = 10)),
      legend.position = "top",
      legend.justification = "left",
      legend.text = ggplot2::element_text(size = 10),
      plot.margin = ggplot2::margin(10, 180, 10, 10)
    )
}
