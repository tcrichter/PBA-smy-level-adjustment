
#===============================================================================
# 08_PBA_plots.R
#
# Visualization of PBA Simulation Results
#
# This file creates plots to help understand the distribution of estimates
# across realizations, not just summary statistics (mean, median).
#
# Plots are produced on both:
#   - Additive scale (RD, lnRR, lnOR)
#   - Multiplicative scale (RR, OR) where applicable
#
# For multiplicative scale, two estimation methods are shown:
#   - Geometric mean: exp(mean of log estimates)
#   - Arithmetic mean: mean of exponentiated estimates
#
# NOTE: Titles and subtitles are NOT included in plots - these should be
#       added in the Rmd file for consistent LaTeX typography.
#
# Integration: Plots are exported to the environment and can be included
#              in 09_PBA_render.Rmd using standard R chunk syntax.
#
#===============================================================================

PBA.plots <- function(measure,
                      df.all.realizations,
                      df.smy.realizations,
                      df.theo.effects = NULL,
                      effect.scale,
                      seed.chosen,
                      file.index.n,
                      send.to.env) {

  #=============================================================================
  # SETUP
  #=============================================================================

  suppressMessages({
    library(ggplot2)
    library(dplyr)
  })

  # Filter to current simulation group
  all_real <- df.all.realizations %>% filter(sim.grps == file.index.n)
  smry     <- df.smy.realizations %>% filter(sim.grps == file.index.n)

  #-----------------------------------------------------------------------------
  # True effect is the SET value, not observed (observed has random error)
  #-----------------------------------------------------------------------------

  true_effect_add <- smry[, "set.Effect.X_Y"]
  r_real          <- nrow(all_real)

  #-----------------------------------------------------------------------------
  # Measure-specific labels
  #-----------------------------------------------------------------------------

  if (measure == "RD") {
    add_label  <- "Risk Difference"
    mult_label <- NULL
    has_mult   <- FALSE
  } else if (measure == "RR") {
    add_label  <- "ln(RR)"
    mult_label <- "Risk Ratio"
    has_mult   <- TRUE
  } else if (measure == "OR") {
    add_label  <- "ln(OR)"
    mult_label <- "Odds Ratio"
    has_mult   <- TRUE
  }

  #-----------------------------------------------------------------------------
  # Model labels - full names with line breaks for axis labels
  #-----------------------------------------------------------------------------

  model_labels_full <- c(
    "Model 1:\nConfounding adjusted\nMisclassification absent",
    "Model 2:\nConfounding unadjusted\nMisclassification absent",
    "Model 3:\nConfounding adjusted\nMisclassification unadjusted",
    "Model 4:\nConfounding unadjusted\nMisclassification unadjusted",
    "Model (PBA) 5:\nConfounding unadjusted\nMisclassification adjusted",
    "Model (PBA) 6:\nConfounding adjusted\nMisclassification adjusted"
  )

  # For density/histogram facets (full names, semicolon separated, no line breaks)
  model_labels_facet <- c(
    "Model 1: Confounding adjusted; Misclassification absent",
    "Model 2: Confounding unadjusted; Misclassification absent",
    "Model 3: Confounding adjusted; Misclassification unadjusted",
    "Model 4: Confounding unadjusted; Misclassification unadjusted",
    "Model (PBA) 5: Confounding unadjusted; Misclassification adjusted",
    "Model (PBA) 6: Confounding adjusted; Misclassification adjusted"
  )

  #-----------------------------------------------------------------------------
  # Color palette for models
  #-----------------------------------------------------------------------------

  model_colors <- c(
    "#2E7D32",
    "#1565C0",
    "#EF6C00",
    "#C62828",
    "#7B1FA2",
    "#00838F"
  )
  names(model_colors) <- model_labels_full

  model_colors_facet <- model_colors
  names(model_colors_facet) <- model_labels_facet

  #-----------------------------------------------------------------------------
  # Theme for plots - larger base size, no title/subtitle styling needed
  #-----------------------------------------------------------------------------

  theme_pba <- theme_bw(base_size = 13) +
    theme(
      legend.position  = "bottom",
      legend.title     = element_blank(),
      legend.text      = element_text(size = 10),
      panel.grid.minor = element_blank(),
      strip.text       = element_text(face = "bold", size = 10.5),
      axis.title       = element_text(size = 12),
      axis.text        = element_text(size = 11.5)
    )


  #=============================================================================
  # SECTION 1: ADDITIVE SCALE PLOTS
  #=============================================================================

  #-----------------------------------------------------------------------------
  # 1.1 Density: All Models Overlaid
  #-----------------------------------------------------------------------------

  df_add_long <- all_real %>%
    transmute(
      V1 = B1.glm_Y_X.C,
      V2 = B2.glm_Y_X,
      V3 = B3.glm_Y_S.C,
      V4 = B4.glm_Y_S,
      V5 = B5.pba.est,
      V6 = B6.pba.est
    ) %>%
    tidyr::pivot_longer(
      cols      = everything(),
      names_to  = "Model_code",
      values_to = "Estimate"
    ) %>%
    mutate(
      Model = factor(
        case_when(
          Model_code == "V1" ~ model_labels_facet[1],
          Model_code == "V2" ~ model_labels_facet[2],
          Model_code == "V3" ~ model_labels_facet[3],
          Model_code == "V4" ~ model_labels_facet[4],
          Model_code == "V5" ~ model_labels_facet[5],
          Model_code == "V6" ~ model_labels_facet[6]
        ),
        levels = model_labels_facet
      )
    )

  # Data for full labels (box, violin, coverage, CI width)
  df_add_full <- all_real %>%
    transmute(
      V1 = B1.glm_Y_X.C,
      V2 = B2.glm_Y_X,
      V3 = B3.glm_Y_S.C,
      V4 = B4.glm_Y_S,
      V5 = B5.pba.est,
      V6 = B6.pba.est
    ) %>%
    tidyr::pivot_longer(
      cols      = everything(),
      names_to  = "Model_code",
      values_to = "Estimate"
    ) %>%
    mutate(
      Model = factor(
        case_when(
          Model_code == "V1" ~ model_labels_full[1],
          Model_code == "V2" ~ model_labels_full[2],
          Model_code == "V3" ~ model_labels_full[3],
          Model_code == "V4" ~ model_labels_full[4],
          Model_code == "V5" ~ model_labels_full[5],
          Model_code == "V6" ~ model_labels_full[6]
        ),
        levels = model_labels_full
      )
    )

  plot_density_add <- ggplot(df_add_long, aes(x = Estimate, fill = Model, color = Model)) +
    geom_density(alpha = 0.3, linewidth = 0.8) +
    geom_vline(xintercept = true_effect_add, linetype = "dashed", color = "black", linewidth = 1) +
    scale_fill_manual(values = model_colors_facet) +
    scale_color_manual(values = model_colors_facet) +
    labs(
      x = add_label,
      y = "Density"
    ) +
    theme_pba +
    guides(fill = guide_legend(nrow = 3), color = guide_legend(nrow = 3))


  #-----------------------------------------------------------------------------
  # 1.2 Faceted Histograms: Fixed axes, computed binwidth
  #-----------------------------------------------------------------------------

  # Compute range and binwidth for consistent axes
  x_range   <- range(df_add_long$Estimate, na.rm = TRUE)
  x_span    <- diff(x_range)
  binwidth  <- x_span / 30

  # Get max count for y-axis consistency
  hist_data <- ggplot_build(
    ggplot(df_add_long, aes(x = Estimate)) +
      geom_histogram(binwidth = binwidth) +
      facet_wrap(~ Model)
  )
  max_count <- max(hist_data$data[[1]]$count, na.rm = TRUE)

  plot_hist_facet_add <- ggplot(df_add_long, aes(x = Estimate, fill = Model)) +
    geom_histogram(binwidth = binwidth, color = "white", alpha = 0.8) +
    geom_vline(xintercept = true_effect_add, linetype = "dashed", color = "black", linewidth = 0.8) +
    facet_wrap(~ Model, ncol = 2) +
    scale_fill_manual(values = model_colors_facet) +
    scale_x_continuous(limits = c(x_range[1] - 0.05 * x_span, x_range[2] + 0.05 * x_span)) +
    scale_y_continuous(limits = c(0, max_count * 1.05)) +
    labs(
      x = add_label,
      y = "Count"
    ) +
    theme_pba +
    theme(
      legend.position = "none",
      strip.text      = element_text(size = 9)
    )


  #-----------------------------------------------------------------------------
  # 1.3 Boxplot Comparison (full model names)
  #-----------------------------------------------------------------------------

  plot_box_add <- ggplot(df_add_full, aes(x = Model, y = Estimate, fill = Model)) +
    geom_boxplot(alpha = 0.7, outlier.alpha = 0.5) +
    geom_hline(yintercept = true_effect_add, linetype = "dashed", color = "black", linewidth = 1) +
    scale_fill_manual(values = model_colors) +
    labs(
      x = NULL,
      y = add_label
    ) +
    theme_pba +
    theme(
      legend.position = "none",
      axis.text.x     = element_text(size = 9, lineheight = 0.9)
    )


  #-----------------------------------------------------------------------------
  # 1.4 Violin + Jitter Plot (full model names)
  #-----------------------------------------------------------------------------

  plot_violin_add <- ggplot(df_add_full, aes(x = Model, y = Estimate, fill = Model)) +
    geom_violin(alpha = 0.6, draw_quantiles = c(0.25, 0.5, 0.75)) +
    geom_jitter(alpha = 0.1, width = 0.2, size = 0.5) +
    geom_hline(yintercept = true_effect_add, linetype = "dashed", color = "black", linewidth = 1) +
    scale_fill_manual(values = model_colors) +
    labs(
      x = NULL,
      y = add_label
    ) +
    theme_pba +
    theme(
      legend.position = "none",
      axis.text.x     = element_text(size = 9, lineheight = 0.9)
    )


  #-----------------------------------------------------------------------------
  # 1.5 Bias Distribution (Estimate - True Effect)
  #-----------------------------------------------------------------------------

  df_bias <- all_real %>%
    transmute(
      V1 = B1.glm_Y_X.C - true_effect_add,
      V2 = B2.glm_Y_X   - true_effect_add,
      V3 = B3.glm_Y_S.C - true_effect_add,
      V4 = B4.glm_Y_S   - true_effect_add,
      V5 = B5.pba.est   - true_effect_add,
      V6 = B6.pba.est   - true_effect_add
    ) %>%
    tidyr::pivot_longer(
      cols      = everything(),
      names_to  = "Model_code",
      values_to = "Bias"
    ) %>%
    mutate(
      Model = factor(
        case_when(
          Model_code == "V1" ~ model_labels_full[1],
          Model_code == "V2" ~ model_labels_full[2],
          Model_code == "V3" ~ model_labels_full[3],
          Model_code == "V4" ~ model_labels_full[4],
          Model_code == "V5" ~ model_labels_full[5],
          Model_code == "V6" ~ model_labels_full[6]
        ),
        levels = model_labels_full
      )
    )

  plot_bias_add <- ggplot(df_bias, aes(x = Model, y = Bias, fill = Model)) +
    geom_hline(yintercept = 0, linetype = "solid", color = "black", linewidth = 0.8) +
    geom_boxplot(alpha = 0.7, outlier.alpha = 0.5) +
    scale_fill_manual(values = model_colors) +
    labs(
      x = NULL,
      y = paste0("Bias (", add_label, ")")
    ) +
    theme_pba +
    theme(
      legend.position = "none",
      axis.text.x     = element_text(size = 9, lineheight = 0.9)
    )


  #=============================================================================
  # SECTION 2: MULTIPLICATIVE SCALE PLOTS (RR and OR only)
  #=============================================================================

  if (has_mult) {

    true_effect_mult <- exp(true_effect_add)

    #---------------------------------------------------------------------------
    # Two estimation approaches for multiplicative scale:
    # 1. Geometric mean: exp(mean of log estimates) - from summary
    # 2. Arithmetic mean: mean(exp(estimates)) - computed from raw data
    #---------------------------------------------------------------------------

    # Transform to multiplicative scale (individual estimates)
    df_mult_long <- all_real %>%
      transmute(
        V1 = exp(B1.glm_Y_X.C),
        V2 = exp(B2.glm_Y_X),
        V3 = exp(B3.glm_Y_S.C),
        V4 = exp(B4.glm_Y_S),
        V5 = exp(B5.pba.est),
        V6 = exp(B6.pba.est)
      ) %>%
      tidyr::pivot_longer(
        cols      = everything(),
        names_to  = "Model_code",
        values_to = "Estimate"
      ) %>%
      mutate(
        Model = factor(
          case_when(
            Model_code == "V1" ~ model_labels_facet[1],
            Model_code == "V2" ~ model_labels_facet[2],
            Model_code == "V3" ~ model_labels_facet[3],
            Model_code == "V4" ~ model_labels_facet[4],
            Model_code == "V5" ~ model_labels_facet[5],
            Model_code == "V6" ~ model_labels_facet[6]
          ),
          levels = model_labels_facet
        )
      )

    df_mult_full <- all_real %>%
      transmute(
        V1 = exp(B1.glm_Y_X.C),
        V2 = exp(B2.glm_Y_X),
        V3 = exp(B3.glm_Y_S.C),
        V4 = exp(B4.glm_Y_S),
        V5 = exp(B5.pba.est),
        V6 = exp(B6.pba.est)
      ) %>%
      tidyr::pivot_longer(
        cols      = everything(),
        names_to  = "Model_code",
        values_to = "Estimate"
      ) %>%
      mutate(
        Model = factor(
          case_when(
            Model_code == "V1" ~ model_labels_full[1],
            Model_code == "V2" ~ model_labels_full[2],
            Model_code == "V3" ~ model_labels_full[3],
            Model_code == "V4" ~ model_labels_full[4],
            Model_code == "V5" ~ model_labels_full[5],
            Model_code == "V6" ~ model_labels_full[6]
          ),
          levels = model_labels_full
        )
      )

    #---------------------------------------------------------------------------
    # 2.1 Density Plot (Multiplicative)
    #---------------------------------------------------------------------------

    plot_density_mult_geo <- ggplot(df_mult_long, aes(x = Estimate, fill = Model, color = Model)) +
      geom_density(alpha = 0.3, linewidth = 0.8) +
      geom_vline(xintercept = true_effect_mult, linetype = "dashed", color = "black", linewidth = 1) +
      geom_vline(xintercept = 1, linetype = "dotted", color = "gray50", linewidth = 0.8) +
      scale_fill_manual(values = model_colors_facet) +
      scale_color_manual(values = model_colors_facet) +
      labs(
        x = mult_label,
        y = "Density"
      ) +
      theme_pba +
      guides(fill = guide_legend(nrow = 3), color = guide_legend(nrow = 3))


    #---------------------------------------------------------------------------
    # 2.2 Faceted Histograms (Multiplicative) - fixed axes
    #---------------------------------------------------------------------------

    x_range_mult  <- range(df_mult_long$Estimate, na.rm = TRUE)
    x_span_mult   <- diff(x_range_mult)
    binwidth_mult <- x_span_mult / 30

    hist_data_mult <- ggplot_build(
      ggplot(df_mult_long, aes(x = Estimate)) +
        geom_histogram(binwidth = binwidth_mult) +
        facet_wrap(~ Model)
    )
    max_count_mult <- max(hist_data_mult$data[[1]]$count, na.rm = TRUE)

    plot_hist_facet_mult <- ggplot(df_mult_long, aes(x = Estimate, fill = Model)) +
      geom_histogram(binwidth = binwidth_mult, color = "white", alpha = 0.8) +
      geom_vline(xintercept = true_effect_mult, linetype = "dashed", color = "black", linewidth = 0.8) +
      geom_vline(xintercept = 1, linetype = "dotted", color = "gray50", linewidth = 0.6) +
      facet_wrap(~ Model, ncol = 2) +
      scale_fill_manual(values = model_colors_facet) +
      scale_x_continuous(limits = c(x_range_mult[1] - 0.05 * x_span_mult, x_range_mult[2] + 0.05 * x_span_mult)) +
      scale_y_continuous(limits = c(0, max_count_mult * 1.05)) +
      labs(
        x = mult_label,
        y = "Count"
      ) +
      theme_pba +
      theme(
        legend.position = "none",
        strip.text      = element_text(size = 9)
      )


    #---------------------------------------------------------------------------
    # 2.3 Boxplot (Multiplicative)
    #---------------------------------------------------------------------------

    plot_box_mult_geo <- ggplot(df_mult_full, aes(x = Model, y = Estimate, fill = Model)) +
      geom_boxplot(alpha = 0.7, outlier.alpha = 0.5) +
      geom_hline(yintercept = true_effect_mult, linetype = "dashed", color = "black", linewidth = 1) +
      geom_hline(yintercept = 1, linetype = "dotted", color = "gray50", linewidth = 0.8) +
      scale_fill_manual(values = model_colors) +
      labs(
        x = NULL,
        y = mult_label
      ) +
      theme_pba +
      theme(
        legend.position = "none",
        axis.text.x     = element_text(size = 9, lineheight = 0.9)
      )


    #---------------------------------------------------------------------------
    # 2.4 Barplot comparing Geometric vs Arithmetic mean estimates
    #---------------------------------------------------------------------------

    geo_means <- df_mult_full %>%
      group_by(Model) %>%
      summarise(
        Geometric  = exp(mean(log(Estimate), na.rm = TRUE)),
        Arithmetic = mean(Estimate, na.rm = TRUE),
        .groups    = "drop"
      )

    # add theoretical true effects if available
    if (!is.null(df.theo.effects) && measure != "RD") {

      # extract model number from full label - handles "Model 1:" and "Model (PBA) 5:"
      geo_means <- geo_means %>%
        mutate(
          Model_num = paste0("B", stringr::str_extract(Model, "[0-9]"))
        ) %>%
        left_join(
          df.theo.effects %>%
            rename(Model_num = Model) %>%
            select(Model_num, Theo_Mult),
          by = "Model_num"
        ) %>%
        mutate(
          # B5 (PBA, conf unadjusted) targets B2's truth (confounded, no MC)
          # B6 (PBA, conf adjusted) targets B1's truth (causal effect)
          Theo_Mult = case_when(
            Model_num == "B5" ~ df.theo.effects$Theo_Mult[df.theo.effects$Model == "B2"],
            Model_num == "B6" ~ df.theo.effects$Theo_Mult[df.theo.effects$Model == "B1"],
            TRUE ~ Theo_Mult
          ),
          Geo_diff   = abs(Geometric - Theo_Mult),
          Arith_diff = abs(Arithmetic - Theo_Mult),
          Closer     = ifelse(Geo_diff < Arith_diff, "Geometric", "Arithmetic")
        ) %>%
        select(-Model_num)

    } else {
      # fallback: use single true effect for all models
      geo_means <- geo_means %>%
        mutate(
          Theo_Mult  = true_effect_mult,
          Geo_diff   = abs(Geometric - true_effect_mult),
          Arith_diff = abs(Arithmetic - true_effect_mult),
          Closer     = ifelse(Geo_diff < Arith_diff, "Geometric", "Arithmetic")
        )
    }

    geo_means_long <- geo_means %>%
      tidyr::pivot_longer(
        cols      = c(Geometric, Arithmetic),
        names_to  = "Method",
        values_to = "Mean_Estimate"
      )

    plot_means_comparison <- ggplot(geo_means_long, aes(x = Model, y = Mean_Estimate, fill = Method)) +
      geom_col(position = position_dodge(width = 0.8), alpha = 0.8, width = 0.7) +
      # add horizontal lines for each model's theoretical true effect
      geom_segment(
        data = geo_means,
        aes(x = as.numeric(factor(Model)) - 0.4,
            xend = as.numeric(factor(Model)) + 0.4,
            y = Theo_Mult, yend = Theo_Mult),
        inherit.aes = FALSE,
        linetype = "dashed", color = "grey40", linewidth = 0.8
      ) +
      scale_fill_manual(values = c("Geometric" = "#4CAF50", "Arithmetic" = "#2196F3")) +
      labs(
        x = NULL,
        y = paste0("Mean ", mult_label)
      ) +
      theme_pba +
      theme(
        axis.text.x     = element_text(size = 8, lineheight = 0.9),
        legend.position = "bottom"
      )

    # export summary for Rmd
    geo_arith_summary <- geo_means %>%
      select(Model, Geometric, Arithmetic, Theo_Mult, Closer)

    #---------------------------------------------------------------------------
    # 2.5 Bias Ratio (Multiplicative Scale)
    #---------------------------------------------------------------------------

    df_bias_mult <- all_real %>%
      transmute(
        V1 = exp(B1.glm_Y_X.C) / true_effect_mult,
        V2 = exp(B2.glm_Y_X)   / true_effect_mult,
        V3 = exp(B3.glm_Y_S.C) / true_effect_mult,
        V4 = exp(B4.glm_Y_S)   / true_effect_mult,
        V5 = exp(B5.pba.est)   / true_effect_mult,
        V6 = exp(B6.pba.est)   / true_effect_mult
      ) %>%
      tidyr::pivot_longer(
        cols      = everything(),
        names_to  = "Model_code",
        values_to = "BiasRatio"
      ) %>%
      mutate(
        Model = factor(
          case_when(
            Model_code == "V1" ~ model_labels_full[1],
            Model_code == "V2" ~ model_labels_full[2],
            Model_code == "V3" ~ model_labels_full[3],
            Model_code == "V4" ~ model_labels_full[4],
            Model_code == "V5" ~ model_labels_full[5],
            Model_code == "V6" ~ model_labels_full[6]
          ),
          levels = model_labels_full
        )
      )

    plot_bias_mult <- ggplot(df_bias_mult, aes(x = Model, y = BiasRatio, fill = Model)) +
      geom_hline(yintercept = 1, linetype = "solid", color = "black", linewidth = 0.8) +
      geom_boxplot(alpha = 0.7, outlier.alpha = 0.5) +
      scale_fill_manual(values = model_colors) +
      labs(
        x = NULL,
        y = "Bias Ratio"
      ) +
      theme_pba +
      theme(
        legend.position = "none",
        axis.text.x     = element_text(size = 9, lineheight = 0.9)
      )

  }


  #=============================================================================
  # SECTION 3: COVERAGE AND CONFIDENCE INTERVAL PLOTS
  #=============================================================================

  #-----------------------------------------------------------------------------
  # 3.1 CI Coverage Plot (does the CI contain the TRUE effect?)
  #-----------------------------------------------------------------------------

  df_coverage <- all_real %>%
    transmute(
      realization = row_number(),
      B1_covers   = (B1.glm.LCI <= true_effect_add) & (true_effect_add <= B1.glm.UCI),
      B2_covers   = (B2.glm.LCI <= true_effect_add) & (true_effect_add <= B2.glm.UCI),
      B3_covers   = (B3.glm.LCI <= true_effect_add) & (true_effect_add <= B3.glm.UCI),
      B4_covers   = (B4.glm.LCI <= true_effect_add) & (true_effect_add <= B4.glm.UCI),
      B5_covers   = (B5.pba.LCI <= true_effect_add) & (true_effect_add <= B5.pba.UCI),
      B6_covers   = (B6.pba.LCI <= true_effect_add) & (true_effect_add <= B6.pba.UCI)
    )

  coverage_summary <- data.frame(
    Model = factor(model_labels_full, levels = model_labels_full),
    Coverage = c(
      mean(df_coverage$B1_covers, na.rm = TRUE),
      mean(df_coverage$B2_covers, na.rm = TRUE),
      mean(df_coverage$B3_covers, na.rm = TRUE),
      mean(df_coverage$B4_covers, na.rm = TRUE),
      mean(df_coverage$B5_covers, na.rm = TRUE),
      mean(df_coverage$B6_covers, na.rm = TRUE)
    )
  )

  plot_coverage <- ggplot(coverage_summary, aes(x = Model, y = Coverage, fill = Model)) +
    geom_hline(yintercept = 0.95, linetype = "dashed", color = "gray60", linewidth = 1) +
    geom_col(alpha = 0.8) +
    geom_text(aes(label = sprintf("%.1f%%", Coverage * 100)), vjust = -0.5, size = 4) +
    scale_fill_manual(values = model_colors) +
    scale_y_continuous(limits = c(0, 1.08), labels = scales::percent) +
    labs(
      x = NULL,
      y = "Coverage"
    ) +
    theme_pba +
    theme(
      legend.position = "none",
      axis.text.x     = element_text(size = 9, lineheight = 0.9)
    )


  #-----------------------------------------------------------------------------
  # 3.2 CI Width Comparison (full model names)
  #-----------------------------------------------------------------------------

  df_ci_width <- all_real %>%
    transmute(
      V1 = B1.glm.UCI - B1.glm.LCI,
      V2 = B2.glm.UCI - B2.glm.LCI,
      V3 = B3.glm.UCI - B3.glm.LCI,
      V4 = B4.glm.UCI - B4.glm.LCI,
      V5 = B5.pba.UCI - B5.pba.LCI,
      V6 = B6.pba.UCI - B6.pba.LCI
    ) %>%
    tidyr::pivot_longer(
      cols      = everything(),
      names_to  = "Model_code",
      values_to = "CI_Width"
    ) %>%
    mutate(
      Model = factor(
        case_when(
          Model_code == "V1" ~ model_labels_full[1],
          Model_code == "V2" ~ model_labels_full[2],
          Model_code == "V3" ~ model_labels_full[3],
          Model_code == "V4" ~ model_labels_full[4],
          Model_code == "V5" ~ model_labels_full[5],
          Model_code == "V6" ~ model_labels_full[6]
        ),
        levels = model_labels_full
      )
    )

  plot_ci_width <- ggplot(df_ci_width, aes(x = Model, y = CI_Width, fill = Model)) +
    geom_boxplot(alpha = 0.7, outlier.alpha = 0.5) +
    scale_fill_manual(values = model_colors) +
    labs(
      x = NULL,
      y = paste0("CI Width (", add_label, ")")
    ) +
    theme_pba +
    theme(
      legend.position = "none",
      axis.text.x     = element_text(size = 9, lineheight = 0.9)
    )


  #=============================================================================
  # SECTION 4: SUMMARY STATISTICS TABLE
  #=============================================================================

  summary_stats_add <- df_add_full %>%
    group_by(Model) %>%
    summarise(
      Mean   = mean(Estimate, na.rm = TRUE),
      Median = median(Estimate, na.rm = TRUE),
      SD     = sd(Estimate, na.rm = TRUE),
      Q2.5   = quantile(Estimate, 0.025, na.rm = TRUE),
      Q97.5  = quantile(Estimate, 0.975, na.rm = TRUE),
      .groups = "drop"
    )

  if (has_mult) {
    summary_stats_mult <- df_mult_full %>%
      group_by(Model) %>%
      summarise(
        Arithmetic_Mean = mean(Estimate, na.rm = TRUE),
        Geometric_Mean  = exp(mean(log(Estimate), na.rm = TRUE)),
        Median          = median(Estimate, na.rm = TRUE),
        SD              = sd(Estimate, na.rm = TRUE),
        Q2.5            = quantile(Estimate, 0.025, na.rm = TRUE),
        Q97.5           = quantile(Estimate, 0.975, na.rm = TRUE),
        .groups = "drop"
      )
  }


  #=============================================================================
  # EXPORT PLOTS TO ENVIRONMENT
  #=============================================================================

  plot_list <- list(
    # Additive scale plots
    plot_density_add    = plot_density_add,
    plot_hist_facet_add = plot_hist_facet_add,
    plot_box_add        = plot_box_add,
    plot_violin_add     = plot_violin_add,
    plot_bias_add       = plot_bias_add,
    # CI-related plots
    plot_coverage       = plot_coverage,
    plot_ci_width       = plot_ci_width,
    # Summary statistics
    summary_stats_add   = summary_stats_add,
    # Histogram info for Rmd reference
    n_bins              = 30,
    binwidth_add        = binwidth
  )

  # Multiplicative scale plots (if applicable)
  if (has_mult) {
    plot_list <- c(
      plot_list,
      list(
        plot_density_mult_geo  = plot_density_mult_geo,
        plot_hist_facet_mult   = plot_hist_facet_mult,
        plot_box_mult_geo      = plot_box_mult_geo,
        plot_means_comparison  = plot_means_comparison,
        plot_bias_mult         = plot_bias_mult,
        summary_stats_mult     = summary_stats_mult,
        geo_arith_summary      = geo_arith_summary,
        binwidth_mult          = binwidth_mult
      )
    )
  }

  assign("sim_plot_list", plot_list, envir = send.to.env)


  #=============================================================================
  # MESSAGES
  #=============================================================================

  message("08_ function(s) run: PBA.plots()")

  n_plots <- length(plot_list)
  message(n_plots, " plots generated and stored in sim_plot_list")

  invisible(names(plot_list))

}


message("EXECUTED R.script: 08_PBA_plots.R")
