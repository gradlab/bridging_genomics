# ============================================================================
# HELPER FUNCTIONS
# ============================================================================

analyze_kw_dunn <- function(
  df, measures = c("MSM.MSMW", "MSMW.MSW", "product"),
  group_col = "p_msmw_w", adjust = "bh", na_rm = TRUE,
  write_csv = FALSE, out_prefix = "kw_dunn", eps_display = 1e-300
) {
  stopifnot(is.data.frame(df), group_col %in% names(df))
  measures <- measures[measures %in% names(df)]
  df[[group_col]] <- as.factor(df[[group_col]])

  pretty_p <- function(p, eps = 1e-300, digits = 3) {
    ifelse(as.numeric(p) < eps, paste0("< ", format(eps, scientific = TRUE)),
           format(signif(as.numeric(p), digits), scientific = TRUE))
  }

  kw_list <- dunn_list <- list()
  for (v in measures) {
    dfi <- if (na_rm) df[!is.na(df[[v]]) & !is.na(df[[group_col]]), ] else df

    kw <- kruskal.test(stats::as.formula(paste(v, "~", group_col)), data = dfi)
    logp <- pchisq(unname(kw$statistic), unname(kw$parameter), lower.tail = FALSE, log.p = TRUE)

    kw_list[[v]] <- tibble(
      variable = v, group_col = group_col, statistic = unname(kw$statistic),
      df = unname(kw$parameter), p.value = exp(logp), log10_p = -logp / log(10),
      p_display = pretty_p(exp(logp))
    )

    dunn <- FSA::dunnTest(stats::as.formula(paste(v, "~", group_col)), data = dfi, method = adjust)
    ddf <- tibble::as_tibble(dunn$res)
    if ("P.unadj" %in% names(ddf)) ddf$P.unadj_display <- pretty_p(ddf$P.unadj)
    if ("P.adj" %in% names(ddf)) ddf$P.adj_display <- pretty_p(ddf$P.adj)
    ddf$variable <- v
    dunn_list[[v]] <- ddf
  }

  kw_summary <- bind_rows(kw_list)
  dunn_summary <- bind_rows(dunn_list)

  if (write_csv) {
    dir.create(dirname(out_prefix), recursive = TRUE, showWarnings = FALSE)
    write.csv(kw_summary, paste0(out_prefix, "_kw_summary.csv"), row.names = FALSE)
    write.csv(dunn_summary, paste0(out_prefix, "_dunn_summary.csv"), row.names = FALSE)
  }

  list(kw_summary = kw_summary, dunn_summary = dunn_summary)
}

# ============================================================================

analyze_kw_dunn_by_strata <- function(
  df, group_col = "p_msmw_w", pop_col = "population", ds_col = "downsample_rate",
  measures_full = c("MSM.MSMW", "MSMW.MSW", "product"), measures_other = "product",
  adjust_kw = "BH", adjust_dunn = "bh", na_rm = TRUE, write_csv = FALSE,
  out_prefix = "kw_dunn", eps_display = 1e-300
) {
  stopifnot(is.data.frame(df))
  measures_full <- measures_full[measures_full %in% names(df)]
  measures_other <- measures_other[measures_other %in% names(df)]
  df[[group_col]] <- as.factor(df[[group_col]])

  pop_map <- c(
    "all" = "all sequences", "detected_only" = "detected only",
    "symptomatic_only" = "symptomatic only", "symptomatic_men" = "symptomatic men",
    "high_activity_symptomatic_men" = "high activity symptomatic men",
    "random_subsample_high_activity" = "random subsample of high activity"
  )

  df$population_label <- recode(df[[pop_col]], !!!pop_map, .default = df[[pop_col]])
  df$population_label <- factor(df$population_label, 
    levels = c("all sequences", "detected only", "symptomatic only", "symptomatic men",
               "high activity symptomatic men", "random subsample of high activity"), ordered = TRUE)

  pretty_p <- function(p, eps = 1e-300, digits = 3) {
    ifelse(as.numeric(p) < eps, paste0("< ", format(eps, scientific = TRUE)),
           format(signif(as.numeric(p), digits), scientific = TRUE))
  }

  kw_rows <- dunn_rows <- list()
  strata <- df %>% distinct(population_label, !!sym(ds_col)) %>% arrange(population_label, !!sym(ds_col))

  for (i in seq_len(nrow(strata))) {
    pop_i <- strata$population_label[i]
    ds_i <- strata[[ds_col]][i]
    dfi <- df %>% filter(population_label == pop_i, .data[[ds_col]] == ds_i)
    if (nrow(dfi) == 0) next

    measures <- if (as.character(pop_i) == "all sequences") measures_full else measures_other

    for (v in measures) {
      dtest <- if (na_rm) dfi[!is.na(dfi[[v]]) & !is.na(dfi[[group_col]]), ] else dfi
      if (nrow(dtest) == 0 || n_distinct(dtest[[group_col]]) < 2) next

      # KW test
      kw <- kruskal.test(as.formula(paste(v, "~", group_col)), data = dtest)
      logp <- pchisq(unname(kw$statistic), unname(kw$parameter), lower.tail = FALSE, log.p = TRUE)

      kw_rows[[length(kw_rows) + 1]] <- tibble(
        population_label = pop_i, !!ds_col := ds_i, variable = v,
        statistic = unname(kw$statistic), df = unname(kw$parameter), p.value = exp(logp),
        p_display = pretty_p(exp(logp)), n_groups = n_distinct(dtest[[group_col]]), n_total = nrow(dtest)
      )

      # Dunn test
      if (n_distinct(dtest[[group_col]]) >= 2) {
        dunn <- FSA::dunnTest(as.formula(paste(v, "~", group_col)), data = dtest, method = adjust_dunn)
        ddf <- tibble::as_tibble(dunn$res)
        if ("P.unadj" %in% names(ddf)) ddf$P.unadj_display <- pretty_p(ddf$P.unadj)
        if ("P.adj" %in% names(ddf)) ddf$P.adj_display <- pretty_p(ddf$P.adj)
        ddf$population_label <- pop_i
        ddf[[ds_col]] <- ds_i
        ddf$variable <- v
        dunn_rows[[length(dunn_rows) + 1]] <- ddf
      }
    }
  }

  kw_summary <- bind_rows(kw_rows) %>%
    mutate(
      p_adj_global = p.adjust(p.value, method = adjust_kw),
      p_sig_global = p_adj_global < 0.05
    ) %>%
    arrange(population_label, !!sym(ds_col), variable)

  dunn_summary <- if (length(dunn_rows)) bind_rows(dunn_rows) else tibble()

  if (write_csv) {
    dir.create(dirname(out_prefix), recursive = TRUE, showWarnings = FALSE)
    write.csv(kw_summary, paste0(out_prefix, "_KW_summary.csv"), row.names = FALSE)
    write.csv(dunn_summary, paste0(out_prefix, "_Dunn_summary.csv"), row.names = FALSE)
  }

  list(kw_summary = kw_summary, dunn_summary = dunn_summary)
}

# ============================================================================

create_bridging_plots_single <- function(
  data, output_dir, palette_name = "bold_scientific_rainbow",
  scatter_filename = "bridging_scatter.png", summary_filename = "bridging_summary.png",
  combined_filename = "bridging_combined.png",
  width1 = 7, height1 = 5, width2 = 12, height2 = 5, width_grid = 12, height_grid = 5,
  dpi = 300, main_title = "Between Network Bridging Analysis",
  scatter_xlab = "Bridging Proportion 1 (MSMW with MSM)",
  scatter_ylab = "Bridging Proportion (MSMW with MSW)",
  summary_title = "Bridging Metrics by p_MSMW_W",
  summary_subtitle = "Median ± Interquartile Range",
  summary_xlab = "p_MSMW_W", summary_ylab = "Bridging Proportion"
) {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  palettes <- list(
    bold_scientific_rainbow = c("#D55E00", "#F0E442", "#009E73", "#0072B2", "#CC79A7"),
    coolwarm = c("#2166ac", "#67a9cf", "#f7f7f7", "#ef8a62", "#b2182b"),
    modern = c("#e31a1c", "#b3de69", "#1f78b4", "#fdbf6f", "#6a3d9a")
  )

  if (!palette_name %in% names(palettes)) {
    stop("Palette not found. Available: ", paste(names(palettes), collapse = ", "))
  }

  selected_palette <- palettes[[palette_name]]

  plot_data <- data %>%
    filter(measure == "total_between_network_proportion") %>%
    mutate(
      p_msmw_w_f = factor(p_msmw_w, levels = c(0.05, 0.25, 0.5, 0.75, 0.95),
                          labels = c("0.05", "0.25", "0.50", "0.75", "0.95")),
      product = MSM.MSMW * MSMW.MSW
    )

  if (nrow(plot_data) == 0) stop("No data found for measure == 'total_between_network_proportion'")

  # Scatter plot
  p1 <- ggplot(plot_data, aes(x = MSM.MSMW, y = MSMW.MSW, color = p_msmw_w_f)) +
    geom_point(size = 2, alpha = 0.7) +
    scale_color_manual(values = selected_palette, name = bquote(rho ~ " Value")) +
    theme_classic() +
    theme(legend.position = "right", plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
          axis.title = element_text(size = 12)) +
    labs(title = "Bridging Proportions", x = scatter_xlab, y = scatter_ylab)

  # Summary plot with medians + IQR
  p2_data <- plot_data %>%
    pivot_longer(cols = c(MSM.MSMW, MSMW.MSW, product)) %>%
    group_by(p_msmw_w, p_msmw_w_f, name) %>%
    summarize(median = median(value, na.rm = TRUE),
              quant_25 = quantile(value, 0.25, na.rm = TRUE),
              quant_75 = quantile(value, 0.75, na.rm = TRUE), .groups = "drop")

  p2 <- ggplot(p2_data, aes(x = p_msmw_w, y = median, color = p_msmw_w_f)) +
    geom_point(size = 3) +
    geom_errorbar(aes(ymin = quant_25, ymax = quant_75), width = 0.02, linewidth = 0.8) +
    scale_color_manual(name = bquote(rho ~ " Value"), values = selected_palette) +
    scale_x_continuous(breaks = c(0.05, 0.25, 0.5, 0.75, 0.95),
                       labels = c("0.05", "0.25", "0.50", "0.75", "0.95")) +
    facet_wrap(~factor(name, levels = c("MSM.MSMW", "MSMW.MSW", "product"),
                       labels = c("Bridging Prop. 1", "Bridging Prop. 2", "Bridging Metric")),
               scales = "free_y", nrow = 1) +
    theme_classic() +
    theme(legend.position = "right", 
  plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
  strip.background = element_rect(fill = "grey90", color = "black", linewidth = 0.5),
          axis.title = element_text(size = 12), strip.text = element_text(size = 11, face = "bold")) +
    labs(title = summary_title, subtitle = summary_subtitle, x = summary_xlab, y = summary_ylab)

  # Combined plot
  legend <- get_legend(p1)
  p1_no_legend <- p1 + theme(legend.position = "none")
  p2_no_legend <- p2 + theme(legend.position = "none")

  p_combined <- plot_grid(p1_no_legend, p2_no_legend, legend, ncol = 3, rel_widths = c(1, 1.4, 0.35),
                          labels = c("A", "B", ""))
  p_final <- plot_grid(ggdraw() + draw_label(main_title, fontface = "bold", size = 16, hjust = 0.5),
                       p_combined, ncol = 1, rel_heights = c(0.12, 1))

  # Save all versions
  ggsave(file.path(output_dir, scatter_filename), p1, width = width1, height = height1, dpi = dpi, bg = "white")
  ggsave(file.path(output_dir, summary_filename), p2, width = width2, height = height2, dpi = dpi, bg = "white")
  ggsave(file.path(output_dir, combined_filename), p_final, width = width_grid, height = height_grid, dpi = dpi, bg = "white")

  message("✅ Bridging plots saved to: ", output_dir)
  invisible(list(scatter = p1, summary = p2, combined = p_final))
}

# ============================================================================

create_master_summary_table <- function(
  phylo_data,
  gt_data,
  output_dir = "../11_19_output/tables",
  write_csv = TRUE,
  pop_order = c("all", "detected_only", "symptomatic_only", "symptomatic_men", 
                "high_activity_symptomatic_men", "random_subsample_high_activity"),
  pop_labels = c(
    "all" = "All Sequences",
    "detected_only" = "Detected Only",
    "symptomatic_only" = "Symptomatic Only",
    "symptomatic_men" = "Symptomatic Men",
    "high_activity_symptomatic_men" = "High Activity Symptomatic Men",
    "random_subsample_high_activity" = "Random Subsample High Activity"
  ),
  downsample_order = c(100, 50, 25, 10, 5, 4, 3, 2, 1),
  rho_order = c(0.05, 0.25, 0.5, 0.75, 0.95)
) {
  
  library(dplyr)
  library(tidyr)
  library(readr)
  
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  
  # ============================================================================
  # Format function for scientific notation with IQR
  # ============================================================================
  format_sci <- function(val, iqr_low, iqr_high) {
    sprintf("%.2e (%.2e - %.2e)", val, iqr_low, iqr_high)
  }
  
  # ============================================================================
  # Process phylo data
  # ============================================================================
  phylo_long <- phylo_data %>%
    pivot_longer(
      cols = c(MSM.MSMW, MSMW.MSW, product),
      names_to = "measure",
      values_to = "phylo_value"
    ) %>%
    filter(
      (population == "all") | (population != "all" & measure == "product")
    )
  
  # Aggregate phylo across replicates within each sim
  phylo_by_sim <- phylo_long %>%
    group_by(sim_id, p_msmw_w, population, downsample_rate, measure) %>%
    summarise(phylo_sim_median = median(phylo_value, na.rm = TRUE), .groups = "drop")
  
  # ============================================================================
  # Process GT data
  # ============================================================================
  gt_long <- gt_data %>%
    pivot_longer(
      cols = c(MSM.MSMW, MSMW.MSW, product),
      names_to = "measure",
      values_to = "gt_value"
    )
  
  # ============================================================================
  # JOIN phylo + GT and compute differences
  # ============================================================================
  joined_by_sim <- phylo_by_sim %>%
    left_join(
      gt_long %>%
        group_by(sim_id, p_msmw_w, measure) %>%
        summarise(gt_value = median(gt_value, na.rm = TRUE), .groups = "drop"),
      by = c("sim_id", "p_msmw_w", "measure")
    ) %>%
    mutate(
      difference = phylo_sim_median - gt_value,
      rel_diff_to_gt = difference / gt_value,
      rel_diff_to_est = difference / phylo_sim_median
    )
  
  # ============================================================================
  # AGGREGATE across sims
  # ============================================================================
  summary_table <- joined_by_sim %>%
    group_by(p_msmw_w, population, downsample_rate, measure) %>%
    summarise(
      # Phylo values
      phylo_median = median(phylo_sim_median, na.rm = TRUE),
      phylo_q25 = quantile(phylo_sim_median, 0.25, na.rm = TRUE),
      phylo_q75 = quantile(phylo_sim_median, 0.75, na.rm = TRUE),
      
      # GT values
      gt_median = median(gt_value, na.rm = TRUE),
      
      # Absolute differences
      abs_diff_median = median(difference, na.rm = TRUE),
      abs_diff_q25 = quantile(difference, 0.25, na.rm = TRUE),
      abs_diff_q75 = quantile(difference, 0.75, na.rm = TRUE),
      
      # Relative to GT
      rel_gt_median = median(rel_diff_to_gt, na.rm = TRUE),
      rel_gt_q25 = quantile(rel_diff_to_gt, 0.25, na.rm = TRUE),
      rel_gt_q75 = quantile(rel_diff_to_gt, 0.75, na.rm = TRUE),
      
      # Relative to estimate
      rel_est_median = median(rel_diff_to_est, na.rm = TRUE),
      rel_est_q25 = quantile(rel_diff_to_est, 0.25, na.rm = TRUE),
      rel_est_q75 = quantile(rel_diff_to_est, 0.75, na.rm = TRUE),
      
      .groups = "drop"
    )
  
  # ============================================================================
  # Final assembly & formatting
  # ============================================================================
  master <- summary_table %>%
    mutate(
      # Measure labels
      measure_label = case_when(
        measure == "MSM.MSMW" ~ "MSMW with MSM",
        measure == "MSMW.MSW" ~ "MSMW with MSW",
        measure == "product" ~ "Product",
        TRUE ~ measure
      ),
      
      # Format values with scientific notation
      phylo_formatted = format_sci(phylo_median, phylo_q25, phylo_q75),
      gt_formatted = format_sci(gt_median, gt_median, gt_median),  # No IQR for GT
      abs_diff_formatted = format_sci(abs_diff_median, abs_diff_q25, abs_diff_q75),
      rel_diff_gt_formatted = format_sci(rel_gt_median, rel_gt_q25, rel_gt_q75),
      rel_diff_est_formatted = format_sci(rel_est_median, rel_est_q25, rel_est_q75),
      
      # Population labels & factors for ordering
      population_label = pop_labels[as.character(population)],
      population_factor = factor(population, levels = pop_order, ordered = TRUE),
      downsample_factor = factor(downsample_rate, levels = downsample_order, ordered = TRUE),
      rho_factor = factor(p_msmw_w, levels = rho_order, ordered = TRUE)
    ) %>%
    arrange(population_factor, downsample_factor, measure_label, rho_factor) %>%
    select(
      population_label, downsample_rate, p_msmw_w, measure_label,
      phylo_formatted,
      gt_formatted,
      abs_diff_formatted,
      rel_diff_gt_formatted,
      rel_diff_est_formatted
    ) %>%
    rename(
      Population = population_label,
      Downsample_Percent = downsample_rate,
      Rho = p_msmw_w,
      Measure = measure_label,
      Phylo_Estimate_IQR = phylo_formatted,
      GT_Median = gt_formatted,
      Absolute_Diff_IQR = abs_diff_formatted,
      Relative_to_GT_IQR = rel_diff_gt_formatted,
      Relative_to_Estimate_IQR = rel_diff_est_formatted
    )
  
  if (write_csv) {
    readr::write_csv(master, 
                     file.path(output_dir, "phylo_vs_gt_master_table.csv"))
    message("✅ Master table saved to: ", 
            file.path(output_dir, "phylo_vs_gt_master_table.csv"))
  }
  
  invisible(master)
}