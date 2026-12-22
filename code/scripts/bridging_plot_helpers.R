# ============================================================================
# bridging_plot_helpers.R
# ============================================================================
# Figure 2-style bridging plots for ANY swept parameter.
#
# Formerly prop_hi_plot_helpers.R. The rename is honest rather than cosmetic:
# the function never contained a single reference to prop_hi, only comments
# saying "e.g. prop_hi". It has been parameter-agnostic since it was written,
# and the old name made it look narrower than it is.
#
# Generalised from create_bridging_plots_single() in 11_19_helper_functions.R,
# with the swept parameter passed in rather than hardcoded as p_msmw_w.
#
# MK's original function is NOT modified. This is a separate function with a
# different name, so both can coexist and the published figures stay
# reproducible from the original code.
#
# WHAT IT IS AGNOSTIC TO
#   the swept parameter: name, values, labels, axis text, legend title,
#   number of arms (up to the palette length), and their spacing
#
# WHAT IT IS STILL TIED TO  — deliberately, and why the name says "bridging"
#   the bridging output schema, specifically:
#     - rows are selected with measure == "total_between_network_proportion"
#     - the two proportions are the columns MSM.MSMW and MSMW.MSW
#       (read.csv mangles "MSM+MSMW" to "MSM.MSMW"; readr would not, and would
#        silently break every reference here)
#     - the bridging metric is their product
#   Every sweep in this project produces that schema, so making these arguments
#   would add surface area for no present benefit. If a future analysis needs a
#   different measure or different column names, that is the moment to lift
#   them out — not before.
#
# Differences from the original, all deliberate:
#   1. group_col / group_levels / group_labels / legend_title are arguments
#   2. errors loudly if the data contains values outside group_levels
#      (the original silently produced an all-NA factor and a broken plot)
#   3. x-axis breaks and error-bar width derive from group_levels
#   4. cowplot legend extraction works under ggplot2 >= 3.5
#   5. reports n per group, so thin groups are visible
#
# USED BY
#   prop_hi_ground_truth_plots.R      (prop_hi_sens)
#   behav_prop_ground_truth_plots.R   (behav_prop_sens)
# ============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(cowplot)
})

create_bridging_plots_grouped <- function(
  data,
  output_dir,
  group_col,                                    # the swept parameter's column
  group_levels,                                 # its values, NUMERIC: used for
                                                # scale_x_continuous breaks and
                                                # the error-bar width
  group_labels  = as.character(group_levels),   # used in the legend
  axis_labels   = NULL,                         # used on the x-axis; defaults
                                                # to group_labels. Set shorter
                                                # ones when levels sit close
                                                # together, or they collide.
  legend_title  = group_col,
  # Okabe-Ito: blue / orange / green. Colourblind-safe and well separated.
  # The original 5-colour rainbow starts orange, YELLOW, green — the yellow
  # reads poorly on white, so with only three groups it is worth picking.
  palette = c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#F0E442"),
  scatter_filename  = "01_bridging_scatter.tiff",
  summary_filename  = "02_bridging_summary.tiff",
  combined_filename = "03_bridging_combined.tiff",
  width1 = 7,  height1 = 5,
  width2 = 12, height2 = 5,
  width_grid = 12, height_grid = 5,
  dpi = 300,
  main_title       = "Between Network Bridging Analysis",
  scatter_xlab     = "Bridging Proportion 1 (MSMW with MSM)",
  scatter_ylab     = "Bridging Proportion 2 (MSMW with MSW)",
  summary_title    = "Bridging Metrics",
  summary_subtitle = "Median ± Interquartile Range",
  summary_xlab     = NULL,
  # NULL means each panel of B carries its OWN y-axis title, matching its strip
  # ("Bridging Prop. 1", "Bridging Prop. 2", "Bridging Metric"), as the main
  # text's Figure 2 does. Pass a single string to put that one label on all
  # three instead, which is what this did before 2026-11-29.
  summary_ylab     = NULL,
  errorbar_width   = NULL
) {

  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  if (!group_col %in% names(data)) {
    stop(sprintf("Column '%s' not found. Available: %s",
                 group_col, paste(names(data), collapse = ", ")))
  }
  if (length(palette) < length(group_levels)) {
    stop(sprintf("palette has %d colours but there are %d groups",
                 length(palette), length(group_levels)))
  }
  palette <- palette[seq_along(group_levels)]

  if (is.null(summary_xlab)) summary_xlab <- legend_title
  if (is.null(axis_labels))  axis_labels  <- group_labels

  # Error-bar width scaled to the x-range. The original used 0.02 across the
  # rho range 0.05-0.95 (span 0.9), i.e. ~2.2% of the span. Deriving it from
  # group_levels keeps the bars proportionate whatever the sweep's scale --
  # prop_hi spans 0.225, behav_prop spans 0.03, and both look right.
  if (is.null(errorbar_width)) {
    errorbar_width <- diff(range(group_levels)) * 0.022
  }

  plot_data <- data %>%
    filter(measure == "total_between_network_proportion") %>%
    mutate(
      .group_val = .data[[group_col]],
      .group_f   = factor(.data[[group_col]],
                          levels = group_levels,
                          labels = group_labels),
      product    = MSM.MSMW * MSMW.MSW
    )

  if (nrow(plot_data) == 0) {
    stop("No rows with measure == 'total_between_network_proportion'")
  }

  # The original silently produced NAs here if the hardcoded levels did not
  # match the data. Fail loudly instead.
  n_na <- sum(is.na(plot_data$.group_f))
  if (n_na > 0) {
    stop(sprintf(
      paste0("%d of %d rows have a '%s' value outside group_levels.\n",
             "  group_levels : %s\n",
             "  observed     : %s"),
      n_na, nrow(plot_data), group_col,
      paste(group_levels, collapse = ", "),
      paste(sort(unique(plot_data$.group_val)), collapse = ", ")))
  }

  message("Plotting ", nrow(plot_data), " simulations across ",
          length(group_levels), " groups:")
  plot_data %>%
    count(.group_f) %>%
    mutate(line = paste0("   ", .group_f, ": n = ", n)) %>%
    pull(line) %>%
    walk(message)

  # --- Panel A: one point per simulation -----------------------------------
  p1 <- ggplot(plot_data, aes(x = MSM.MSMW, y = MSMW.MSW, color = .group_f)) +
    geom_point(size = 2, alpha = 0.7) +
    scale_color_manual(values = palette, name = legend_title) +
    theme_classic() +
    theme(legend.position = "right",
          plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
          axis.title = element_text(size = 12)) +
    labs(title = "Bridging Proportions", x = scatter_xlab, y = scatter_ylab)

  # --- Panel B: medians + IQR, three panels --------------------------------
  # Built as three SEPARATE plots combined with plot_grid, not as one
  # facet_wrap. A facet_wrap carries exactly one y-axis title for the whole
  # strip, so the three measures would share a single generic label. The main
  # text's Figure 2 gives each panel its own ("Bridging Prop. 1",
  # "Bridging Prop. 2", "Bridging Metric"), which is the only way the reader
  # can tell which quantity a given axis belongs to. Each sub-plot still
  # facets on its own single level, so it keeps the grey strip box and the
  # panels look identical to the faceted version.
  #
  # The x-axis title is drawn ONCE beneath the row rather than repeated under
  # each panel. scales = "free_y" is implicit here: separate plots never
  # shared a y scale to begin with.
  PANEL_LEVELS <- c("MSM.MSMW", "MSMW.MSW", "product")
  PANEL_LABELS <- c("Bridging Prop. 1", "Bridging Prop. 2", "Bridging Metric")

  p2_data <- plot_data %>%
    pivot_longer(cols = c(MSM.MSMW, MSMW.MSW, product)) %>%
    group_by(.group_val, .group_f, name) %>%
    summarize(median   = median(value, na.rm = TRUE),
              quant_25 = quantile(value, 0.25, na.rm = TRUE),
              quant_75 = quantile(value, 0.75, na.rm = TRUE),
              n        = sum(!is.na(value)),
              .groups  = "drop") %>%
    mutate(panel = factor(name, levels = PANEL_LEVELS, labels = PANEL_LABELS))

  build_summary_panel <- function(lab) {
    ggplot(filter(p2_data, panel == lab),
           aes(x = .group_val, y = median, color = .group_f)) +
      geom_point(size = 3) +
      geom_errorbar(aes(ymin = quant_25, ymax = quant_75),
                    width = errorbar_width, linewidth = 0.8) +
      # drop = FALSE so a panel keeps every group's colour even if one group
      # is all NA for that measure.
      scale_color_manual(name = legend_title, values = palette, drop = FALSE) +
      scale_x_continuous(breaks = group_levels, labels = axis_labels) +
      facet_wrap(~panel) +
      theme_classic() +
      theme(legend.position = "none",
            strip.background = element_rect(fill = "grey90", color = "black",
                                            linewidth = 0.5),
            axis.title = element_text(size = 12),
            strip.text = element_text(size = 11, face = "bold")) +
      labs(x = NULL,
           y = if (is.null(summary_ylab)) as.character(lab) else summary_ylab)
  }

  # align = "h", axis = "tb" lines the three plotting areas up with each other
  # even though their y-axis titles and tick labels differ in width.
  p2_row <- plot_grid(plotlist = lapply(PANEL_LABELS, build_summary_panel),
                      nrow = 1, align = "h", axis = "tb")

  p2_parts   <- list(ggdraw() + draw_label(summary_title, fontface = "bold",
                                           size = 14))
  p2_heights <- 0.12
  if (!is.null(summary_subtitle) && nzchar(summary_subtitle)) {
    p2_parts   <- c(p2_parts,
                    list(ggdraw() + draw_label(summary_subtitle, size = 10,
                                               colour = "grey30")))
    p2_heights <- c(p2_heights, 0.09)
  }
  p2_parts   <- c(p2_parts, list(p2_row))
  p2_heights <- c(p2_heights, 1)
  if (!is.null(summary_xlab)) {
    p2_parts   <- c(p2_parts,
                    list(ggdraw() + draw_label(summary_xlab, size = 12)))
    p2_heights <- c(p2_heights, 0.10)
  }

  p2 <- plot_grid(plotlist = p2_parts, ncol = 1, rel_heights = p2_heights)

  # --- Combined ------------------------------------------------------------
  # cowplot::get_legend returns an empty grob under ggplot2 >= 3.5, which
  # silently drops the legend. Try the modern accessor first.
  legend <- tryCatch(
    cowplot::get_plot_component(p1, "guide-box-right"),
    error = function(e) cowplot::get_legend(p1)
  )

  # p2 is already a plot_grid composite with its legends suppressed per panel,
  # so unlike p1 it takes no theme() here -- adding one to a gtable errors.
  p_combined <- plot_grid(p1 + theme(legend.position = "none"),
                          p2,
                          legend,
                          ncol = 3, rel_widths = c(1, 1.4, 0.35),
                          labels = c("A", "B", ""))

  p_final <- plot_grid(
    ggdraw() + draw_label(main_title, fontface = "bold", size = 16, hjust = 0.5),
    p_combined, ncol = 1, rel_heights = c(0.12, 1))

  ggsave(file.path(output_dir, scatter_filename),  p1,
         width = width1, height = height1, dpi = dpi, bg = "white")
  ggsave(file.path(output_dir, summary_filename),  p2,
         width = width2, height = height2, dpi = dpi, bg = "white")
  ggsave(file.path(output_dir, combined_filename), p_final,
         width = width_grid, height = height_grid, dpi = dpi, bg = "white")

  message("Plots written to: ", output_dir)

  invisible(list(scatter = p1, summary = p2, combined = p_final,
                 plot_data = plot_data, summary_data = p2_data))
}
