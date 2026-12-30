stacked_dmrs <- function() {
  data.frame(
    context = c(rep("CpG island", 5), rep("CpG shore", 3), "Inter-CGI", NA),
    direction = c("Hypo", "Hypo", "Hypo", "Hyper", "Hyper",
                  "Hypo", "Hyper", "Hyper", "Hypo", "Hypo")
  )
}

test_that("plot_dmr_stacked_counts counts, orders and labels the bars", {
  p <- plot_dmr_stacked_counts(
    stacked_dmrs(), "context", "direction",
    stack_levels = c("Hypo", "Hyper"),
    stack_labels = c(Hypo = "Hypomethylated", Hyper = "Hypermethylated"),
    label_stack = "Hypo"
  )
  expect_s3_class(p, "ggplot")
  counts <- p$data
  island <- counts[counts$.location == "CpG island", ]
  expect_equal(island$n[island$.stack == "Hypo"], 3)
  expect_equal(unique(island$n_total), 5)
  # Zero counts are kept, and the row with no context is dropped.
  expect_equal(counts$n[counts$.location == "Inter-CGI" & counts$.stack == "Hyper"], 0)
  expect_equal(sum(counts$n), 9)
  # Largest bar at the top (last factor level).
  expect_identical(levels(counts$location_plot),
                   c("Inter-CGI", "CpG shore", "CpG island"))
  labels <- ggplot2::layer_data(p, 2)$label
  expect_true("Total: 5 | Hypomethylated: 3 (60.0%)" %in% labels)
  expect_true("Total: 1 | Hypomethylated: 1 (100.0%)" %in% labels)
})

test_that("plot_dmr_stacked_counts labels every category when label_stack is NULL", {
  p <- plot_dmr_stacked_counts(stacked_dmrs(), context, direction,
                               stack_levels = c("Hypo", "Hyper"),
                               show_percent = FALSE, label_separator = "; ")
  expect_true("Total: 5; Hypo: 3; Hyper: 2" %in% ggplot2::layer_data(p, 2)$label)
  expect_length(
    plot_dmr_stacked_counts(stacked_dmrs(), "context", "direction",
                            show_labels = FALSE)$layers, 1)
})

test_that("plot_dmr_stacked_counts checks levels, labels and colours", {
  d <- stacked_dmrs()
  expect_error(plot_dmr_stacked_counts(d, "context", "direction", stack_levels = "Hypo"),
               "missing from `stack_levels`: Hyper")
  expect_error(plot_dmr_stacked_counts(d, "context", "direction", label_stack = "Up"),
               "must be one of")
  expect_error(plot_dmr_stacked_counts(d, "context", "missing_col"), "no column")
  expect_warning(
    p <- plot_dmr_stacked_counts(d, "context", "direction",
                                 location_levels = c("CpG shore", "CpG island")),
    "omitted.*Inter-CGI"
  )
  expect_equal(sum(p$data$n), 8)

  # Colours may be named by stack level or by display label.
  labs <- c(Hypo = "Hypomethylated", Hyper = "Hypermethylated")
  by_level <- plot_dmr_stacked_counts(d, "context", "direction", stack_labels = labs,
                                      stack_colors = c(Hypo = "blue", Hyper = "red"))
  by_label <- plot_dmr_stacked_counts(d, "context", "direction", stack_labels = labs,
    stack_colors = c(Hypomethylated = "blue", Hypermethylated = "red"))
  expect_identical(ggplot2::layer_data(by_level, 1)$fill,
                   ggplot2::layer_data(by_label, 1)$fill)
  expect_error(plot_dmr_stacked_counts(d, "context", "direction",
                                       stack_colors = c(Hypo = "blue")),
               "missing colors")
})
