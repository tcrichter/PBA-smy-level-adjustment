
#===============================================================================
# 07_PBA_exports.R
#
# EXPORT SIMULATION RESULTS TO EXCEL FILES
#
# This script exports simulation results to Excel (.xlsx) files for external
# analysis and record-keeping. It creates structured summaries that combine
# parameter settings with evaluation metrics.
#
#===============================================================================
#
# OUTPUT FILES:
#
# 1. PBA.Summarizing_[measure]s_[timestamp].xlsx
#    - Raw summary data from df.smy.realizations
#    - One row per simulation group
#    - Contains all computed metrics (estimates, bias, MSE, coverage, etc.)
#
# 2. PBA.Comparisons_[measure]s_[timestamp].xlsx
#    - Structured comparison table with model information
#    - Includes model metadata (confounding/misclassification adjustment status)
#    - For RR/OR: includes both additive and multiplicative scale results
#    - For RR/OR: includes both algebraic and geometric mean evaluations
#
#===============================================================================
#
# MODEL CODING:
#
#   Model | Confounding    | Misclassification | PBA
#   ------|----------------|-------------------|-----
#   B1    | adjusted       | DNE               | No
#   B2    | unadjusted     | DNE               | No
#   B3    | adjusted       | unadjusted        | No
#   B4    | unadjusted     | unadjusted        | No
#   B5.2x2| unadjusted     | adjusted (fixed)  | No
#   B5    | unadjusted     | adjusted          | Yes
#   B6    | adjusted       | adjusted          | Yes
#
#   DNE = Does Not Exist (true exposure X used instead of misclassified S)
#
#===============================================================================
#
# EVALUATION TYPES (for RR/OR):
#
# - ALGEBRAIC: mean(exp(x)) - arithmetic mean of exponentiated values
#   Variance, Bias, MSE computed directly on exponentiated estimates
#
# - GEOMETRIC: exp(mean(x)) - exponentiation of arithmetic mean on log scale
#   Variance and MSE via delta method; Bias as ratio (1 = no bias)
#   Coverage identical to additive scale (monotonic transformation)
#
#===============================================================================
#
# FILE AGGREGATION:
#
# When processing multiple simulation groups (rows in perm.mod.vars), individual
# Excel files are created first, then aggregated into a single file on the last
# iteration. The individual files are deleted after successful aggregation.
#
# This approach is memory-efficient: results aren't held in R memory, but
# written to disk incrementally and then combined.
#
#===============================================================================


PBA.export <- function(xpath,
                       file.index.n,
                       perm.mod.vars,
                       df.smy.realizations,
                       df.all.realizations) {

  #=============================================================================
  # SETUP
  #=============================================================================

  # extract parameters for this simulation group
  perm.mod.vars_v <- perm.mod.vars[file.index.n, ]
  measure_v       <- perm.mod.vars[file.index.n, "set.outcome.measure"]

  # generate timestamped filenames
  timestamp <- format(Sys.time(), "%Y%m%d_%Hh%Mm")
  xname1    <- paste0("PBA.Summarizing_", measure_v, "s_", timestamp, ".xlsx")
  xname2    <- paste0("PBA.Comparisons_", measure_v, "s_", timestamp, ".xlsx")


  #=============================================================================
  # EXPORT 1: RAW SUMMARY DATA
  #=============================================================================
  # simple export of the full summary data frame

  writexl::write_xlsx(x = df.smy.realizations, path = paste0(xpath, xname1))


  #=============================================================================
  # TRACK FILE PATHS FOR AGGREGATION
  #=============================================================================
  # store paths in global lists so we can aggregate at the end

  if (!exists("xlsx.list.smry", envir = .GlobalEnv)) { assign("xlsx.list.smry", list(), envir = .GlobalEnv) }
  if (!exists("xlsx.list.comp", envir = .GlobalEnv)) { assign("xlsx.list.comp", list(), envir = .GlobalEnv) }

  .GlobalEnv[["xlsx.list.smry"]][[file.index.n]] <- paste0(xpath, xname1)
  .GlobalEnv[["xlsx.list.comp"]][[file.index.n]] <- paste0(xpath, xname2)


  #=============================================================================
  # MODEL INFORMATION TABLE
  #=============================================================================
  # metadata describing each model's adjustment status

  model.info <- data.frame(
    Models = c(1, 2, 3, 4, 5, 5, 6),
    Confounding = factor(
      c(2, 1, 2, 1, 1, 1, 2),
      levels = c(0, 1, 2),
      labels = c("DNE", "unadjusted", "adjusted")
    ),
    Misclassification = factor(
      c(0, 0, 1, 1, 2, 2, 2),
      levels = c(0, 1, 2),
      labels = c("DNE", "unadjusted", "adjusted")
    ),
    ProbBiasAnalysis = factor(
      c(0, 0, 0, 0, 0, 1, 1),
      levels = c(0, 1),
      labels = c("No", "Yes")
    )
  )


  #=============================================================================
  # HELPER: Extract evaluation metrics for all models
  #=============================================================================

  extract_metrics <- function(df, prefix = "") {

    # column name patterns for B1, B2, B3, B4, B5.2x2, B5.pba, B6
    est_cols  <- paste0(prefix, c("B1.Estmr", "B2.Estmr", "B3.Estmr", "B4.Estmr", "B5.Estmr2", "B5.Estmr", "B6.Estmr"))
    sd_cols   <- paste0(prefix, c("B1.Estmr.sd", "B2.Estmr.sd", "B3.Estmr.sd", "B4.Estmr.sd", "B5.Estmr.sd2", "B5.Estmr.sd", "B6.Estmr.sd"))
    bias_cols <- paste0(prefix, c("B1.Estmr.bias", "B2.Estmr.bias", "B3.Estmr.bias", "B4.Estmr.bias", "B5.Estmr.bias2", "B5.Estmr.bias", "B6.Estmr.bias"))
    mse_cols  <- paste0(prefix, c("B1.Estmr.MSE", "B2.Estmr.MSE", "B3.Estmr.MSE", "B4.Estmr.MSE", "B5.Estmr.MSE2", "B5.Estmr.MSE", "B6.Estmr.MSE"))
    cov_cols  <- paste0(prefix, c("B1.Estmr.Coverage", "B2.Estmr.Coverage", "B3.Estmr.Coverage", "B4.Estmr.Coverage", "B5.Estmr.Coverage2", "B5.Estmr.Coverage", "B6.Estmr.Coverage"))

    data.frame(
      Estimate = as.numeric(df[est_cols]),
      sd       = as.numeric(df[sd_cols]),
      Bias     = as.numeric(df[bias_cols]),
      MSE      = as.numeric(df[mse_cols]),
      Coverage = as.numeric(df[cov_cols])
    )
  }


  #=============================================================================
  # EXPORT 2: COMPARISON TABLE (RD - Additive Scale Only)
  #=============================================================================

  if (measure_v == "RD") {

    # build evaluation metrics data frame
    eval_df <- data.frame(
      Scale = rep("additive", nrow(model.info)),
      model.info,
      Evaluation = rep("algebraic", nrow(model.info)),
      extract_metrics(df.smy.realizations)
    )

    # build simulation settings data frame
    settings_df <- data.frame(
      Scale = rep("additive", nrow(model.info)),
      model.info,
      df.smy.realizations[, grep("^sim|iter|replic|^m.", names(df.smy.realizations), value = TRUE)]
    )

    # merge and export
    comparison_df <- merge(
      x = eval_df,
      y = settings_df,
      by = c("Scale", "Models", "Confounding", "Misclassification", "ProbBiasAnalysis")
    )

    writexl::write_xlsx(x = comparison_df, path = paste0(xpath, xname2))

  }


  #=============================================================================
  # EXPORT 2: COMPARISON TABLE (RR/OR - Both Scales)
  #=============================================================================

  if (measure_v != "RD") {

    #---------------------------------------------------------------------------
    # Part 1: Evaluation metrics (three evaluation approaches)
    #---------------------------------------------------------------------------

    # A) Multiplicative scale, algebraic evaluation: mean(exp(x))
    eval_mult_alg <- data.frame(
      Scale = rep("multiplicative", nrow(model.info)),
      model.info,
      Evaluation = rep("algebraic", nrow(model.info)),
      extract_metrics(df.smy.realizations, prefix = "exp")
    )

    # B) Additive scale, algebraic evaluation: mean(x)
    eval_add_alg <- data.frame(
      Scale = rep("additive", nrow(model.info)),
      model.info,
      Evaluation = rep("algebraic", nrow(model.info)),
      extract_metrics(df.smy.realizations, prefix = "")
    )

    # C) Multiplicative scale, geometric evaluation: exp(mean(x))
    #    Using delta method for variance and MSE

    est_cols_raw <- c("B1.glm_Y_X.C", "B2.glm_Y_X", "B3.glm_Y_S.C", "B4.glm_Y_S", "B5.2x2_adj", "B5.pba.est", "B6.pba.est")

    # Get additive scale metrics
    add_means <- sapply(df.all.realizations[est_cols_raw], mean)
    add_vars  <- sapply(df.all.realizations[est_cols_raw], var)
    add_mse   <- as.numeric(df.smy.realizations[c("B1.Estmr.MSE", "B2.Estmr.MSE",  "B3.Estmr.MSE",
                                                  "B4.Estmr.MSE", "B5.Estmr.MSE2", "B5.Estmr.MSE",
                                                  "B6.Estmr.MSE")])

    # true value on log scale
    true_log <- log(perm.mod.vars_v$set.Effect.X_Y)
    true_exp <- perm.mod.vars_v$set.Effect.X_Y

    # geometric mean estimates: exp(mean(log_estimates))
    geom_estimates <- exp(add_means)

    # Delta method variance: exp(2*mean) * var(log_estimates)
    geom_vars <- exp(2 * add_means) * add_vars

    # bias as ratio: exp(mean) / exp(true)
    geom_bias_ratio <- geom_estimates / true_exp

    # Delta method MSE: exp(2*true) * MSE_log
    geom_mse <- exp(2 * true_log) * add_mse

    # coverage is identical to additive scale (monotonic transformation)
    geom_coverage <- as.numeric(df.smy.realizations[c("B1.Estmr.Coverage",  "B2.Estmr.Coverage",
                                                      "B3.Estmr.Coverage",  "B4.Estmr.Coverage",
                                                      "B5.Estmr.Coverage2", "B5.Estmr.Coverage",
                                                      "B6.Estmr.Coverage")])

    eval_mult_geom <- data.frame(
      Scale      = rep("multiplicative", nrow(model.info)),
      model.info,
      Evaluation = rep("geometric", nrow(model.info)),
      Estimate   = as.numeric(geom_estimates),
      sd         = as.numeric(sqrt(geom_vars)),
      Bias       = as.numeric(geom_bias_ratio),
      MSE        = as.numeric(geom_mse),
      Coverage   = as.numeric(geom_coverage)
    )

    # combine all evaluation approaches
    eval_combined <- rbind(eval_mult_alg, eval_add_alg, eval_mult_geom)

    #---------------------------------------------------------------------------
    # Part 2: Simulation settings (for each scale)
    #---------------------------------------------------------------------------

    # common columns for both scales
    common_cols <- c("sim.grps",        "m.set.PBA.iters", "m.obs.PBA.iters",
                     "m.prc.PBA.iters", "m.rmv.PBA.iters", "realizations",
                     "set.n",           "set.se.X",        "set.sp.X",
                     "set.Prev.C")

    # multiplicative scale settings (use exponentiated effect parameters)
    exp_effect_cols <- grep("^expset.int|^expset.Eff", names(df.smy.realizations), value = TRUE)
    settings_mult <- data.frame(
      Scale = rep("multiplicative", nrow(model.info)),
      model.info,
      df.smy.realizations[common_cols],
      df.smy.realizations[exp_effect_cols] %>% setNames(gsub("exp", "", names(.)))
    )

    # additive scale settings (use log-scale effect parameters)
    add_effect_cols <- grep("^set.int|^set.Eff", names(df.smy.realizations), value = TRUE)
    settings_add <- data.frame(
      Scale = rep("additive", nrow(model.info)),
      model.info,
      df.smy.realizations[common_cols],
      df.smy.realizations[add_effect_cols]
    )

    # combine settings for both scales
    settings_combined <- rbind(settings_mult, settings_add)

    #---------------------------------------------------------------------------
    # Part 3: Merge and export
    #---------------------------------------------------------------------------

    comparison_df <- merge(
      x = eval_combined,
      y = settings_combined,
      by = c("Scale", names(model.info)),
      sort = FALSE,
      no.dups = FALSE
    ) %>%
      dplyr::arrange(Scale, Evaluation, Models) %>%
      dplyr::select(Scale, Evaluation, Models, dplyr::everything())

    writexl::write_xlsx(x = comparison_df, path = paste0(xpath, xname2))

  }


  #=============================================================================
  # AGGREGATE FILES (on last iteration)
  #=============================================================================
  # Combine individual Excel files into single aggregated files
  # Then delete the individual files to clean up
  #_____________________________________________________________________________

  if (file.index.n == nrow(perm.mod.vars)) {

    #---------------------------------------------------------------------------
    # Aggregate summary files
    #---------------------------------------------------------------------------
    agg_smry_filename <- paste0(xpath, "PBA.Summarizing_", measure_v, "s_", timestamp, ".xlsx")

    agg_smry_data <- Reduce(
      rbind,
      lapply(.GlobalEnv[["xlsx.list.smry"]], function(x) data.frame(readxl::read_excel(x)) )
    )

    writexl::write_xlsx(agg_smry_data, agg_smry_filename)

    # delete individual files after successful aggregation
    if (file.exists(agg_smry_filename)) { file.remove(unlist(.GlobalEnv[["xlsx.list.smry"]])) }

    #---------------------------------------------------------------------------
    # Aggregate comparison files
    #---------------------------------------------------------------------------
    agg_comp_filename <- paste0(xpath, "PBA.Comparisons_", measure_v, "s_", timestamp, ".xlsx")

    agg_comp_data <- Reduce(
      rbind,
      lapply(.GlobalEnv[["xlsx.list.comp"]], function(x) data.frame(readxl::read_excel(x)) )
    )

    writexl::write_xlsx(agg_comp_data, agg_comp_filename)

  }

  message("07_ function(s) run: PBA.export()")

}


message("EXECUTED R.script: 07_PBA_exports.R")
