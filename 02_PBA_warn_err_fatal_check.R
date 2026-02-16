
#===============================================================================
# 02_PBA_warn_err_fatal_check.R
#
# INPUT VALIDATION AND PRE-SIMULATION CHECKS
#
# This script validates user-input parameters before running the PBA simulation.
# It checks for conditions that would cause the simulation to fail or produce
# unreliable results.
#
#===============================================================================
#
# PURPOSE:
#
# Before running thousands of simulation realizations, we want to catch:
#   1. FATAL ERRORS - conditions that will crash the simulation
#   2. WARNINGS - conditions that may produce unreliable or unexpected results
#
# The function checks each row of perm.mod.vars (each parameter combination)
# and reports any issues found.
#
# CHECKS PERFORMED:
#
# 1. Sensitivity + Specificity > 1 (required for misclassification adjustment)
#    - If se + sp <= 1, the denominator (se + sp - 1) becomes 0 or negative
#    - This causes division by zero in the bias adjustment formulas
#
# 2. Sensitivity and Specificity within [0, 1]
#    - Values > 1 are not valid probabilities
#
# 3. Beta distribution parameters > 0
#    - The shape parameters (alpha, beta) must be positive
#    - Calculated from user's se/sp and their confidence intervals
#
# 4. Probability bounds with uncertainty
#    - Warns if se + margin of error >= 1 or <= 0.5
#    - Such values will generate many impossible values in PBA
#
# 5. Zero-variance variables
#    - If any probability equals exactly 0 or 1, that variable has no variance
#    - GLMs cannot estimate effects for such variables
#
# 6. Probability > 1 (RR/RD with log/identity link)
#    - For RR: exp(intercept + effects) can exceed 1 if intercept/effects are too large
#    - For RD: intercept + effects can exceed 1 with identity link
#    - GLM will fail with "no valid set of coefficients"
#
# 7. Extreme stratum probabilities (RR/RD GLM convergence risk)
#    - For RR (log link) and RD (identity link), probabilities very close to 0 or 1
#      can cause GLM convergence failures due to sampling variation
#    - Warns if any stratum probability is < 0.10 or > 0.90
#    - Even valid theoretical probabilities can cause failures when:
#      * Outcome is rare in some strata
#      * Random samples have fewer events than expected
#      * All effects are in the same direction
#
# 7c. Expected cell counts too low (GLM convergence risk)
#    - Calculates expected cell counts for ALL models using log/identity link:
#      * Y|X,C strata (for B1: Y~X+C and B2: Y~X)
#      * Y|S,C strata (for B3: Y~S+C and B4: Y~S)
#      * X|C strata (for QC model: X~C)
#      * S|C strata (for QC model: S~C)
#      * Y|C strata (for QC model: Y~C)
#    - Computes lower bound: E[count] - 2*SE[count]
#    - Warns if lower bound < 5, indicating high risk of convergence failure
#    - Catches issues like high exposure prevalence that can fail log link
#
# 8. Misclassification adjustment cell compatibility
#    - Even when se + sp > 1, certain combinations of sensitivity/specificity
#      and 2x2 cell distributions can produce negative adjusted cell counts
#    - See CHECK 8 section below for detailed explanation
#
# OUTPUTS:
#
# Exports to send.to.env:
#   - warn.err.list: List containing warnings, errors, and diagnostic info
#   - bias.eff.list: Theoretical bias calculations based on set parameters
#
# If fatal errors are found, the function calls stop() to halt execution.
#
# PARAMETERS:
#
#   df          : Parameter data frame (perm.mod.vars)
#   send.to.env : Environment to export results to (typically .GlobalEnv)
#   effect.scale: Scale of effect inputs (0 = additive, 1 = multiplicative)
#                 Must match the scale used in perm.mod.vars
#
# DEPENDENCIES:
#
# Requires from PBA.reqFuns():
#   - estBetaParams(): Estimates Beta distribution parameters from mean and variance
#
# Requires from 03_AllProbs.R:
#   - probs.set(): Calculates theoretical probabilities from set parameters
#
#===============================================================================


warn.err.fatal <- function(df, send.to.env, effect.scale = 1) {

  #-----------------------------------------------------------------------------
  # Unicode symbols for messages
  #-----------------------------------------------------------------------------
  alpha_sym <- "\u03B1"
  beta_sym  <- "\u03B2"
  mu_sym    <- "\u03BC"
  var_sym   <- "\u03C3\u00B2"

  #-----------------------------------------------------------------------------
  # helper function: check if value is impossible (NA, negative, infinite, or > 1)
  #-----------------------------------------------------------------------------
  is_impossible <- function(x) {
    is.na(x) | x < 0 | x > 1 | !is.finite(x)
  }

  #-----------------------------------------------------------------------------
  # initialize output lists
  #-----------------------------------------------------------------------------
  warn.err.list <- list()
  bias.eff.list <- list()

  #=============================================================================
  # CHECK EACH ROW OF PARAMETERS
  #=============================================================================

  for (r in seq_len(nrow(df))) {

    # Extract parameters for this row
    se.X      <- df[r, "set.se.X"]
    sp.X      <- df[r, "set.sp.X"]
    se.B.97.5 <- df[r, "set.se.beta.97.5"]
    se.B.02.5 <- df[r, "set.se.beta.02.5"]
    sp.B.97.5 <- df[r, "set.sp.beta.97.5"]
    sp.B.02.5 <- df[r, "set.sp.beta.02.5"]
    measure   <- df[r, "set.outcome.measure"]

    # Initialize warning/error list for this row
    WEL <- list()

    #---------------------------------------------------------------------------
    # CHECK 1: Sensitivity + Specificity > 1
    #---------------------------------------------------------------------------
    # Required for misclassification adjustment formula denominator (se + sp - 1)

    if (se.X + sp.X <= 1) {
      WEL[["error_se_sp_sum"]] <- paste0(
        "ERROR: sensitivity + specificity <= 1 (", round(se.X + sp.X, 3), ").\n",
        "This produces undefined cell counts during misclassification adjustment ",
        "(division by zero in denominator: se + sp - 1)."
      )
    }

    #---------------------------------------------------------------------------
    # CHECK 2: Sensitivity and Specificity within valid range [0, 1]
    #---------------------------------------------------------------------------

    if (se.X > 1 || se.X < 0) {
      WEL[["error_se_range"]] <- paste0(
        "ERROR: sensitivity = ", se.X, " is outside the valid range [0, 1]."
      )
    }

    if (sp.X > 1 || sp.X < 0) {
      WEL[["error_sp_range"]] <- paste0(
        "ERROR: specificity = ", sp.X, " is outside the valid range [0, 1]."
      )
    }

    #---------------------------------------------------------------------------
    # CHECK 3: Sensitivity bounds with uncertainty
    #---------------------------------------------------------------------------
    # warn if the 95% CI for sensitivity extends beyond [0.5, 1]

    if (se.X + se.B.97.5 >= 1 || se.X - se.B.02.5 <= 0.5) {
      WEL[["warning_se_bounds"]] <- paste0(
        "WARNING: sensitivity 95% CI extends beyond [0.5, 1].\n",
        "  Upper bound: ", round(se.X + se.B.97.5, 3), " (should be < 1)\n",
        "  Lower bound: ", round(se.X - se.B.02.5, 3), " (should be > 0.5)\n",
        "This may generate many impossible values in PBA iterations."
      )
    }

    #---------------------------------------------------------------------------
    # CHECK 4: Specificity bounds with uncertainty
    #---------------------------------------------------------------------------

    if (sp.X + sp.B.97.5 >= 1 || sp.X - sp.B.02.5 <= 0.5) {
      WEL[["warning_sp_bounds"]] <- paste0(
        "WARNING: specificity 95% CI extends beyond [0.5, 1].\n",
        "  Upper bound: ", round(sp.X + sp.B.97.5, 3), " (should be < 1)\n",
        "  Lower bound: ", round(sp.X - sp.B.02.5, 3), " (should be > 0.5)\n",
        "This may generate many impossible values in PBA iterations."
      )
    }

    #---------------------------------------------------------------------------
    # CHECK 5: Beta distribution parameters > 0
    #---------------------------------------------------------------------------
    # calculate SD from 95% CI width (CI width / 3.92 where 3.92 = 2 * 1.96)

    q.2sided <- 3.92
    se.sd <- ((se.X + se.B.97.5) - (se.X - se.B.02.5)) / q.2sided
    sp.sd <- ((sp.X + sp.B.97.5) - (sp.X - sp.B.02.5)) / q.2sided

    # calculate Beta parameters
    if (se.X >= 1) {
      se.B.params <- list(alpha = 1, beta = 0)
    } else {
      se.B.params <- estBetaParams(mu = se.X, var = se.sd^2)
    }

    if (sp.X >= 1) {
      sp.B.params <- list(alpha = 1, beta = 0)
    } else {
      sp.B.params <- estBetaParams(mu = sp.X, var = sp.sd^2)
    }

    # check if any Beta parameter is <= 0
    beta_params <- c(
      se_alpha = se.B.params$alpha,
      se_beta  = se.B.params$beta,
      sp_alpha = sp.B.params$alpha,
      sp_beta  = sp.B.params$beta
    )

    if (any(beta_params <= 0)) {
      bad_params <- names(beta_params)[beta_params <= 0]
      WEL[["error_beta_params"]] <- paste0(
        "ERROR: Beta distribution shape parameters must be > 0.\n",
        "  Sensitivity: ", alpha_sym, " = ", round(se.B.params$alpha, 4),
        ", ", beta_sym, " = ", round(se.B.params$beta, 4), "\n",
        "  Specificity: ", alpha_sym, " = ", round(sp.B.params$alpha, 4),
        ", ", beta_sym, " = ", round(sp.B.params$beta, 4), "\n",
        "Problem parameter(s): ", paste(bad_params, collapse = ", "), "\n",
        "Formula: ", alpha_sym, " = ((1-", mu_sym, ")/", var_sym, " - 1/", mu_sym, ") * ", mu_sym, "\u00B2\n",
        "         ", beta_sym, " = ", alpha_sym, " * (1/", mu_sym, " - 1)"
      )
    }

    #---------------------------------------------------------------------------
    # CHECK 6: Pre-check for probability > 1 (RR/RD link function constraints)
    #---------------------------------------------------------------------------
    # For RR (log link):      P = exp(linear predictor), so if LP > 0, P > 1
    # For RD (identity link): P = linear predictor, so if LP > 1, P > 1
    # For OR (logit link):    P = expit(LP) is always in (0,1), no issue
    #
    # This check catches parameter combinations that will cause GLM to fail
    # with "no valid set of coefficients has been found"
    #___________________________________________________________________________

    if (measure %in% c("RR", "RD")) {

      # get parameters (transform to additive scale if needed)
      int_X  <- df[r, "set.intercept.X"]
      int_Y  <- df[r, "set.intercept.Y"]
      eff_CX <- df[r, "set.Effect.C_X"]
      eff_CY <- df[r, "set.Effect.C_Y"]
      eff_XY <- df[r, "set.Effect.X_Y"]

      if (effect.scale == 1) {
        # parameters are on multiplicative scale, need to log transform
        int_X  <- log(int_X)
        int_Y  <- log(int_Y)
        eff_CX <- log(eff_CX)
        eff_CY <- log(eff_CY)
        eff_XY <- log(eff_XY)
      }

      # calculate maximum linear predictors (when all binary vars = 1)
      max_LP_X <- int_X + eff_CX * 1               # P(X=1 | C=1)
      max_LP_Y <- int_Y + eff_CY * 1 + eff_XY * 1  # P(Y=1 | X=1, C=1)

      # also check intermediate combinations
      LP_X_C0    <- int_X                    # P(X=1 | C=0)
      LP_X_C1    <- int_X + eff_CX           # P(X=1 | C=1)
      LP_Y_X0_C0 <- int_Y                    # P(Y=1 | X=0, C=0)
      LP_Y_X0_C1 <- int_Y + eff_CY           # P(Y=1 | X=0, C=1)
      LP_Y_X1_C0 <- int_Y + eff_XY           # P(Y=1 | X=1, C=0)
      LP_Y_X1_C1 <- int_Y + eff_CY + eff_XY  # P(Y=1 | X=1, C=1)

      all_LPs <- c(
        "P(X=1|C=0)"     = LP_X_C0,
        "P(X=1|C=1)"     = LP_X_C1,
        "P(Y=1|X=0,C=0)" = LP_Y_X0_C0,
        "P(Y=1|X=0,C=1)" = LP_Y_X0_C1,
        "P(Y=1|X=1,C=0)" = LP_Y_X1_C0,
        "P(Y=1|X=1,C=1)" = LP_Y_X1_C1
      )

      if (measure == "RR") {
        # for RR (log link): P = exp(LP), need exp(LP) <= 1, i.e., LP <= 0
        probs_from_LP <- exp(all_LPs)
        invalid_probs <- probs_from_LP[probs_from_LP > 1]

        if (length(invalid_probs) > 0) {
          WEL[["error_prob_exceeds_1"]] <- paste0(
            "ERROR: For RR (log link), probabilities exceed 1.\n",
            "With log link, P = exp(linear predictor), so the linear predictor must be <= 0.\n\n",
            "Current parameters produce:\n",
            paste(sapply(names(invalid_probs), function(nm) {
              paste0("  ", nm, " = exp(", round(all_LPs[nm], 3), ") = ",
                     round(invalid_probs[nm], 3), " > 1 **INVALID**")
            }), collapse = "\n"),
            "\n\nAll linear predictors and resulting probabilities:\n",
            paste(sapply(names(all_LPs), function(nm) {
              paste0("  ", nm, ": LP = ", round(all_LPs[nm], 3),
                     ", P = ", round(exp(all_LPs[nm]), 4),
                     ifelse(exp(all_LPs[nm]) > 1, " **INVALID**", ""))
            }), collapse = "\n"),
            "\n\nTo fix: Use negative intercepts and ensure all LP combinations <= 0.\n",
            "Example for RR: intercept.Y = -2.3, Effect.X_Y = 0.4, Effect.C_Y = 0.3\n",
            "  gives max LP = -2.3 + 0.4 + 0.3 = -1.6, P = exp(-1.6) = 0.20"
          )
        }

        # also warn if probabilities are very close to 1 (may cause numerical issues)
        near_one <- probs_from_LP[probs_from_LP > 0.90 & probs_from_LP <= 1]
        if (length(near_one) > 0 && length(invalid_probs) == 0) {
          WEL[["warning_prob_near_1"]] <- paste0(
            "WARNING: Some probabilities are very close to 1 (> 0.90).\n",
            "This may cause numerical instability in GLM estimation.\n",
            paste(sapply(names(near_one), function(nm) {
              paste0("  ", nm, " = ", round(near_one[nm], 4))
            }), collapse = "\n")
          )
        }

      } else if (measure == "RD") {
        # for RD (identity link): P = LP directly, need 0 <= LP <= 1
        invalid_high <- all_LPs[all_LPs > 1]
        invalid_low  <- all_LPs[all_LPs < 0]

        if (length(invalid_high) > 0 || length(invalid_low) > 0) {
          WEL[["error_prob_exceeds_1"]] <- paste0(
            "ERROR: For RD (identity link), probabilities are outside [0, 1].\n",
            "With identity link, P = linear predictor directly.\n\n",
            if (length(invalid_high) > 0) paste0(
              "Probabilities > 1:\n",
              paste(sapply(names(invalid_high), function(nm) {
                paste0("  ", nm, " = ", round(invalid_high[nm], 3), " > 1 **INVALID**")
              }), collapse = "\n"), "\n\n"
            ) else "",
            if (length(invalid_low) > 0) paste0(
              "Probabilities < 0:\n",
              paste(sapply(names(invalid_low), function(nm) {
                paste0("  ", nm, " = ", round(invalid_low[nm], 3), " < 0 **INVALID**")
              }), collapse = "\n"), "\n\n"
            ) else "",
            "To fix: Ensure intercept and all effect combinations stay within [0, 1]."
          )
        }
      }
    }

    #---------------------------------------------------------------------------
    # CHECK 7: Zero-variance variables (probabilities of 0 or 1)
    #---------------------------------------------------------------------------
    # calculate all theoretical probabilities from set parameters

    df.set.prob.check <- data.frame(
      probs.set(
        sim.grps      = df[r, "sim.grps"],
        n             = df[r, "set.n"],
        measure       = df[r, "set.outcome.measure"],
        Effect.X_Y    = df[r, "set.Effect.X_Y"],
        Effect.C_Y    = df[r, "set.Effect.C_Y"],
        Effect.C_X    = df[r, "set.Effect.C_X"],
        Prevalence.C  = df[r, "set.Prev.C"],
        intercept.X   = df[r, "set.intercept.X"],
        intercept.Y   = df[r, "set.intercept.Y"],
        sensitivity.X = se.X,
        specificity.X = sp.X,
        effect.scale  = effect.scale
      )$df.theprobs.out
    ) %>%
      dplyr::mutate(
        Pr_equals_1   = (Theoretical == 1),
        Pr_equals_0   = (Theoretical == 0),
        Pr_exceeds_1  = (Theoretical > 1),
        Pr_below_0    = (Theoretical < 0),
        Pr_impossible = is_impossible(Theoretical),
        set.outcome.measure = df[r, "set.outcome.measure"]
      ) %>%
      dplyr::relocate(set.outcome.measure, .after = sim.grps)

    # calculate expected frequency given sample size
    df.set.prob.check$ExFreq_given_n <- df.set.prob.check$Theoretical * df[r, "set.n"]
    df.set.prob.check$ExFreq_given_n[df.set.prob.check$Pr.Type == "Conditional"] <- NA

    # find problematic probabilities
    prob_issues <- which(
      df.set.prob.check$Pr_equals_1 |
      df.set.prob.check$Pr_equals_0 |
      df.set.prob.check$Pr_impossible
    )

    if (length(prob_issues) > 0) {
      problem_probs <- df.set.prob.check[prob_issues, c("Probs", "Theoretical")]

      # categorize the problems
      probs_eq_1 <- df.set.prob.check[df.set.prob.check$Pr_equals_1, c("Probs", "Theoretical")]
      probs_eq_0 <- df.set.prob.check[df.set.prob.check$Pr_equals_0, c("Probs", "Theoretical")]
      probs_gt_1 <- df.set.prob.check[df.set.prob.check$Pr_exceeds_1, c("Probs", "Theoretical")]
      probs_lt_0 <- df.set.prob.check[df.set.prob.check$Pr_below_0, c("Probs", "Theoretical")]

      error_msg <- "ERROR: Some probabilities are invalid.\n"

      if (nrow(probs_gt_1) > 0) {
        error_msg <- paste0(error_msg,
          "\nProbabilities > 1 (impossible):\n",
          paste(capture.output(print(probs_gt_1, row.names = FALSE)), collapse = "\n"),
          "\n  -> For RR, ensure intercepts are negative and sum of LP <= 0",
          "\n  -> For RD, ensure intercept + effects <= 1\n"
        )
      }

      if (nrow(probs_lt_0) > 0) {
        error_msg <- paste0(error_msg,
          "\nProbabilities < 0 (impossible):\n",
          paste(capture.output(print(probs_lt_0, row.names = FALSE)), collapse = "\n"),
          "\n"
        )
      }

      if (nrow(probs_eq_1) > 0) {
        error_msg <- paste0(error_msg,
          "\nProbabilities = 1 (zero variance, GLM will fail):\n",
          paste(capture.output(print(probs_eq_1, row.names = FALSE)), collapse = "\n"),
          "\n"
        )
      }

      if (nrow(probs_eq_0) > 0) {
        error_msg <- paste0(error_msg,
          "\nProbabilities = 0 (zero variance, GLM will fail):\n",
          paste(capture.output(print(probs_eq_0, row.names = FALSE)), collapse = "\n"),
          "\n"
        )
      }

      error_msg <- paste0(error_msg, "\nSee 'warn.err.list$prob_details' for full probability table.")

      WEL[["error_zero_variance"]] <- error_msg
    }

    #---------------------------------------------------------------------------
    # CHECK 7b: Extreme stratum probabilities (GLM convergence risk for RR/RD)
    #---------------------------------------------------------------------------
    # For RR (log link) and RD (identity link), even when theoretical probabilities
    # are valid (within [0,1]), values very close to 0 or 1 can cause GLM
    # convergence failures due to sampling variation.
    #
    # The log-link GLM uses iterative weighted least squares (IWLS). During
    # optimization, it may step into parameter regions where predicted
    # probabilities exceed 1, causing the algorithm to fail with:
    # "no valid set of coefficients has been found: please supply starting values"
    #
    # This is more likely when:
    # - Outcome is rare in some strata (e.g., P(Y|X,C) < 0.10)
    # - Random sampling produces even fewer events than expected
    # - All effects are in the same direction (all protective or all harmful)
    #
    # We warn if any stratum-specific probability is < 0.10 or > 0.90.
    #___________________________________________________________________________

    if (measure %in% c("RR", "RD")) {

      # get conditional probabilities for Y given X and C (stratum-specific)
      cond_probs_Y <- df.set.prob.check %>%
        dplyr::filter(Pr.Type == "Conditional") %>%
        dplyr::filter(grepl("^pr\\.Y", Probs))

      # also check conditional probabilities for X given C
      cond_probs_X <- df.set.prob.check %>%
        dplyr::filter(Pr.Type == "Conditional") %>%
        dplyr::filter(grepl("^pr\\.X", Probs))

      cond_probs <- rbind(cond_probs_Y, cond_probs_X)

      # find extreme probabilities
      extreme_low <- cond_probs %>% dplyr::filter(Theoretical < 0.10)
      extreme_high <- cond_probs %>% dplyr::filter(Theoretical > 0.90)

      if (nrow(extreme_low) > 0 || nrow(extreme_high) > 0) {
        WEL[["warning_extreme_probs"]] <- paste0(
          "WARNING: Some stratum probabilities are extreme (< 0.10 or > 0.90).\n",
          "For ", measure, " with ",
          ifelse(measure == "RR", "log", "identity"),
          " link, this may cause GLM convergence failures\n",
          "due to sampling variation, even though theoretical probabilities are valid.\n\n",
          if (nrow(extreme_low) > 0) paste0(
            "Probabilities < 0.10 (rare events - high convergence risk):\n",
            paste(capture.output(print(
              extreme_low[, c("Probs", "Theoretical")],
              row.names = FALSE
            )), collapse = "\n"),
            "\n\n"
          ) else "",
          if (nrow(extreme_high) > 0) paste0(
            "Probabilities > 0.90 (near-certain events):\n",
            paste(capture.output(print(
              extreme_high[, c("Probs", "Theoretical")],
              row.names = FALSE
            )), collapse = "\n"),
            "\n\n"
          ) else "",
          "Consider adjusting parameters to keep all stratum probabilities in [0.10, 0.90].\n",
          "This ensures robustness across random realizations.\n\n",
          "Alternative: If these parameters are required, add starting values to GLM calls:\n",
          "  glm(..., start = c(log(mean(Y)), 0, 0))"
        )
      }
    }

    #---------------------------------------------------------------------------
    # CHECK 7c: Expected cell counts too low (GLM convergence risk)
    #---------------------------------------------------------------------------
    # GLM with log/identity link can fail when expected cell counts are too low,
    # even if theoretical probabilities look acceptable. This is because sampling
    # variation can produce zero or near-zero cells in some strata.
    #
    # We check expected event counts for ALL models that use log/identity link:
    #   - B1, B2: Y ~ X models (true exposure)
    #   - B3, B4: Y ~ S models (misclassified exposure)
    #   - QC models: X ~ C, Y ~ C, S ~ C
    #
    # For each, we calculate the lower bound: E[count] - 2*SE[count].
    # If this falls below 5, there's meaningful risk of convergence failure.
    #
    # For binomial counts:
    #   E[count] = n_stratum * p
    #   SE[count] = sqrt(n_stratum * p * (1-p))
    #   Lower bound ≈ E[count] - 2*SE[count]
    #---------------------------------------------------------------------------

    if (measure %in% c("RR", "RD")) {

      n_sim <- df[r, "set.n"]
      prev_C <- df[r, "set.Prev.C"]

      # helper to safely extract probability
      get_prob <- function(name) {
        val <- df.set.prob.check$Theoretical[df.set.prob.check$Probs == name]
        if (length(val) == 0) return(NA)
        return(val)
      }

      # helper to calculate expected counts and bounds
      calc_cell_stats <- function(n_stratum, p_event) {
        expected <- n_stratum * p_event
        se <- sqrt(n_stratum * p_event * (1 - p_event))
        lower <- expected - 2 * se
        data.frame(
          n_stratum = n_stratum,
          p_event = p_event,
          expected_events = expected,
          se_events = se,
          lower_bound = lower
        )
      }

      all_strata <- data.frame()

      #-------------------------------------------------------------------------
      # Y | X, C strata (for models B1: Y~X+C and B2: Y~X)
      #-------------------------------------------------------------------------
      p_Y1_X0_C0 <- get_prob("pr.Y1_X0.C0")
      p_Y1_X0_C1 <- get_prob("pr.Y1_X0.C1")
      p_Y1_X1_C0 <- get_prob("pr.Y1_X1.C0")
      p_Y1_X1_C1 <- get_prob("pr.Y1_X1.C1")
      p_X0_C0    <- get_prob("pr.X0.C0")
      p_X0_C1    <- get_prob("pr.X0.C1")
      p_X1_C0    <- get_prob("pr.X1.C0")
      p_X1_C1    <- get_prob("pr.X1.C1")

      probs_YXC <- c(p_Y1_X0_C0, p_Y1_X0_C1, p_Y1_X1_C0, p_Y1_X1_C1,
                     p_X0_C0, p_X0_C1, p_X1_C0, p_X1_C1)

      if (!any(is.na(probs_YXC))) {
        strata_YXC <- rbind(
          cbind(model = "Y|X,C", stratum = "Y=1|X=0,C=0",calc_cell_stats(p_X0_C0 * n_sim, p_Y1_X0_C0)),
          cbind(model = "Y|X,C", stratum = "Y=1|X=0,C=1",calc_cell_stats(p_X0_C1 * n_sim, p_Y1_X0_C1)),
          cbind(model = "Y|X,C", stratum = "Y=1|X=1,C=0",calc_cell_stats(p_X1_C0 * n_sim, p_Y1_X1_C0)),
          cbind(model = "Y|X,C", stratum = "Y=1|X=1,C=1",calc_cell_stats(p_X1_C1 * n_sim, p_Y1_X1_C1))
        )
        all_strata <- rbind(all_strata, strata_YXC)
      }

      #-------------------------------------------------------------------------
      # Y | S, C strata (for models B3: Y~S+C and B4: Y~S)
      #-------------------------------------------------------------------------
      p_Y1_S0_C0 <- get_prob("pr.Y1_S0.C0")
      p_Y1_S0_C1 <- get_prob("pr.Y1_S0.C1")
      p_Y1_S1_C0 <- get_prob("pr.Y1_S1.C0")
      p_Y1_S1_C1 <- get_prob("pr.Y1_S1.C1")
      p_S0_C0    <- get_prob("pr.S0.C0")
      p_S0_C1    <- get_prob("pr.S0.C1")
      p_S1_C0    <- get_prob("pr.S1.C0")
      p_S1_C1    <- get_prob("pr.S1.C1")

      probs_YSC <- c(p_Y1_S0_C0, p_Y1_S0_C1, p_Y1_S1_C0, p_Y1_S1_C1,
                     p_S0_C0, p_S0_C1, p_S1_C0, p_S1_C1)

      if (!any(is.na(probs_YSC))) {
        strata_YSC <- rbind(
          cbind(model = "Y|S,C", stratum = "Y=1|S=0,C=0",calc_cell_stats(p_S0_C0 * n_sim, p_Y1_S0_C0)),
          cbind(model = "Y|S,C", stratum = "Y=1|S=0,C=1",calc_cell_stats(p_S0_C1 * n_sim, p_Y1_S0_C1)),
          cbind(model = "Y|S,C", stratum = "Y=1|S=1,C=0",calc_cell_stats(p_S1_C0 * n_sim, p_Y1_S1_C0)),
          cbind(model = "Y|S,C", stratum = "Y=1|S=1,C=1",calc_cell_stats(p_S1_C1 * n_sim, p_Y1_S1_C1))
        )
        all_strata <- rbind(all_strata, strata_YSC)
      }

      #-------------------------------------------------------------------------
      # X | C strata (for QC model: X~C)
      # This checks if exposure prevalence is too high/low given C
      #-------------------------------------------------------------------------
      p_X1_C0 <- get_prob("pr.X1_C0")
      p_X1_C1 <- get_prob("pr.X1_C1")

      if (!any(is.na(c(p_X1_C0, p_X1_C1, prev_C)))) {
        n_C0 <- n_sim * (1 - prev_C)
        n_C1 <- n_sim * prev_C

        strata_XC <- rbind(
          cbind(model = "X|C", stratum = "X=1|C=0",calc_cell_stats(n_C0, p_X1_C0)),
          cbind(model = "X|C", stratum = "X=1|C=1",calc_cell_stats(n_C1, p_X1_C1)),
          cbind(model = "X|C", stratum = "X=0|C=0",calc_cell_stats(n_C0, 1 - p_X1_C0)),
          cbind(model = "X|C", stratum = "X=0|C=1",calc_cell_stats(n_C1, 1 - p_X1_C1))
        )
        all_strata <- rbind(all_strata, strata_XC)
      }

      #-------------------------------------------------------------------------
      # S | C strata (for QC model: S~C)
      #-------------------------------------------------------------------------
      p_S1_C0 <- get_prob("pr.S1_C0")
      p_S1_C1 <- get_prob("pr.S1_C1")

      if (!any(is.na(c(p_S1_C0, p_S1_C1, prev_C)))) {
        n_C0 <- n_sim * (1 - prev_C)
        n_C1 <- n_sim * prev_C

        strata_SC <- rbind(
          cbind(model = "S|C", stratum = "S=1|C=0",calc_cell_stats(n_C0, p_S1_C0)),
          cbind(model = "S|C", stratum = "S=1|C=1",calc_cell_stats(n_C1, p_S1_C1)),
          cbind(model = "S|C", stratum = "S=0|C=0",calc_cell_stats(n_C0, 1 - p_S1_C0)),
          cbind(model = "S|C", stratum = "S=0|C=1",calc_cell_stats(n_C1, 1 - p_S1_C1))
        )
        all_strata <- rbind(all_strata, strata_SC)
      }

      #-------------------------------------------------------------------------
      # Y | C strata (for QC model: Y~C)
      #-------------------------------------------------------------------------
      p_Y1_C0 <- get_prob("pr.Y1_C0")
      p_Y1_C1 <- get_prob("pr.Y1_C1")

      if (!any(is.na(c(p_Y1_C0, p_Y1_C1, prev_C)))) {
        n_C0 <- n_sim * (1 - prev_C)
        n_C1 <- n_sim * prev_C

        strata_YC <- rbind(
          cbind(model = "Y|C", stratum = "Y=1|C=0",calc_cell_stats(n_C0, p_Y1_C0)),
          cbind(model = "Y|C", stratum = "Y=1|C=1",calc_cell_stats(n_C1, p_Y1_C1)),
          cbind(model = "Y|C", stratum = "Y=0|C=0",calc_cell_stats(n_C0, 1 - p_Y1_C0)),
          cbind(model = "Y|C", stratum = "Y=0|C=1",calc_cell_stats(n_C1, 1 - p_Y1_C1))
        )
        all_strata <- rbind(all_strata, strata_YC)
      }

      #-------------------------------------------------------------------------
      # Flag problem strata (lower bound < 5)
      #-------------------------------------------------------------------------
      if (nrow(all_strata) > 0) {

        # Convert to numeric (cbind may have made them character)
        all_strata$n_stratum <- as.numeric(all_strata$n_stratum)
        all_strata$p_event <- as.numeric(all_strata$p_event)
        all_strata$expected_events <- as.numeric(all_strata$expected_events)
        all_strata$se_events <- as.numeric(all_strata$se_events)
        all_strata$lower_bound <- as.numeric(all_strata$lower_bound)

        problem_strata <- all_strata[all_strata$lower_bound < 5, ]

        if (nrow(problem_strata) > 0) {
          WEL[["warning_low_cell_counts"]] <- paste0(
            "WARNING: Some strata have high risk of very low cell counts.\n",
            "For ", measure, " with ", ifelse(measure == "RR", "log", "identity"),
            " link, this may cause GLM convergence failures.\n\n",
            "Rule: E[count] - 2*SE should be > 5 for stability.\n\n",
            "Problematic strata:\n",
            paste(capture.output(print(
              data.frame(
                model = problem_strata$model,
                stratum = problem_strata$stratum,
                n_stratum = round(problem_strata$n_stratum, 1),
                p_event = round(problem_strata$p_event, 4),
                expected = round(problem_strata$expected_events, 1),
                SE = round(problem_strata$se_events, 1),
                lower_bound = round(problem_strata$lower_bound, 1)
              ),
              row.names = FALSE
            )), collapse = "\n"),
            "\n\nConsider:\n",
            "  - Increasing sample size (set.n)\n",
            "  - Adjusting parameters to increase cell counts in sparse strata\n",
            "  - Using parameters that produce more balanced distributions"
          )
        }
      }
    }

    #---------------------------------------------------------------------------
    # DIAGNOSTIC: Probability summary by variable
    #---------------------------------------------------------------------------
    # Track min/max probabilities for each variable

    df.prs <- data.frame()

    # Overall min/max
    df.prs <- rbind(
      df.prs,
      data.frame(
        var = "All",
        check = "Max",
        df.set.prob.check[which.max(df.set.prob.check$Theoretical), ]
      ),
      data.frame(
        var = "All",
        check = "Min",
        df.set.prob.check[which.min(df.set.prob.check$Theoretical), ]
      )
    )

    # Per-variable min/max
    for (v in c("C", "X", "Y", "S")) {
      var_rows <- grepl(paste0("^pr\\.", v), df.set.prob.check$Probs)
      if (any(var_rows)) {
        var_probs <- df.set.prob.check[var_rows, ]
        df.prs <- rbind(
          df.prs,
          data.frame(var = v, check = "Max", var_probs[which.max(var_probs$Theoretical), ]),
          data.frame(var = v, check = "Min", var_probs[which.min(var_probs$Theoretical), ])
        )
      }
    }

    #---------------------------------------------------------------------------
    # CHECK 8: Misclassification adjustment cell compatibility
    #---------------------------------------------------------------------------
    #
    # BACKGROUND:
    # The misclassification bias adjustment corrects an observed (misclassified)
    # 2x2 table back to the "true" cell counts using sensitivity and specificity.
    # For non-differential misclassification, the adjustment formulas are:
    #
    #   a1 = (a*sp + b*sp - b) / (se + sp - 1)
    #   b1 = (b*se + a*se - a) / (se + sp - 1)
    #   c1 = (c*sp + d*sp - d) / (se + sp - 1)
    #   d1 = (d*se + c*se - c) / (se + sp - 1)
    #
    # Where: a,b,c,d = observed (misclassified) cells
    #        a1,b1,c1,d1 = bias-adjusted (corrected) cells
    #        se = sensitivity, sp = specificity
    #
    # THE PROBLEM:
    # Even when se + sp > 1 (denominator is positive), the NUMERATORS can become
    # negative if the observed cell distribution is incompatible with the
    # sensitivity/specificity values. This produces impossible negative cell counts.
    #
    # MATHEMATICAL CONSTRAINTS:
    # For adjusted cells to be non-negative, we need:
    #
    #   a1 >= 0  requires:  a*sp + b*sp - b >= 0  -->  b/a <= sp/(1-sp)
    #   b1 >= 0  requires:  b*se + a*se - a >= 0  -->  a/b <= se/(1-se)
    #   c1 >= 0  requires:  c*sp + d*sp - d >= 0  -->  d/c <= sp/(1-sp)
    #   d1 >= 0  requires:  d*se + c*se - c >= 0  -->  c/d <= se/(1-se)
    #
    # INTERPRETATION:
    # - The ratio of unexposed to exposed (b/a or d/c) cannot exceed sp/(1-sp)
    # - The ratio of exposed to unexposed (a/b or c/d) cannot exceed se/(1-se)
    #
    # In other words: if specificity is 0.90 (sp/(1-sp) = 19), then among cases,
    # we cannot have more than 19 unexposed per exposed person. If we do, the
    # adjustment formula "over-corrects" and produces negative counts.
    #
    # This typically happens when:
    # - Sensitivity or specificity is low (close to 0.5)
    # - The exposure is rare (few exposed cases/controls)
    # - There's a strong imbalance in the 2x2 table
    #___________________________________________________________________________

    # calculate expected 2x2 cell counts from theoretical probabilities
    n_sim <- df[r, "set.n"]

    # helper to get probability
    pr_check <- function(name) {
      val <- df.set.prob.check$Theoretical[df.set.prob.check$Probs == name]
      if (length(val) == 0) return(NA)
      return(val)
    }

    # Expected observed (misclassified) 2x2 table cells
    # These are based on S (misclassified exposure), not X (true exposure)
    a_obs <- pr_check("pr.Y1.S1") * n_sim  # Cases, classified exposed
    b_obs <- pr_check("pr.Y1.S0") * n_sim  # Cases, classified unexposed
    c_obs <- pr_check("pr.Y0.S1") * n_sim  # Controls, classified exposed
    d_obs <- pr_check("pr.Y0.S0") * n_sim  # Controls, classified unexposed

    # check if we have valid probabilities to compute cells
    if (!any(is.na(c(a_obs, b_obs, c_obs, d_obs)))) {

      # calculate what the adjusted cells would be
      denom <- se.X + sp.X - 1

      if (denom > 0) {  # Only check if denominator is valid

        a1_num <- a_obs * sp.X + b_obs * sp.X - b_obs
        b1_num <- b_obs * se.X + a_obs * se.X - a_obs
        c1_num <- c_obs * sp.X + d_obs * sp.X - d_obs
        d1_num <- d_obs * se.X + c_obs * se.X - c_obs

        a1_adj <- a1_num / denom
        b1_adj <- b1_num / denom
        c1_adj <- c1_num / denom
        d1_adj <- d1_num / denom

        # check for negative adjusted cells
        adj_cells <- c(a1 = a1_adj, b1 = b1_adj, c1 = c1_adj, d1 = d1_adj)
        negative_cells <- adj_cells[adj_cells < 0]

        if (length(negative_cells) > 0) {

          # calculate the constraint ratios for interpretation
          sp_ratio <- sp.X / (1 - sp.X)
          se_ratio <- se.X / (1 - se.X)

          WEL[["warning_cell_compatibility"]] <- paste0(
            "WARNING: Misclassification adjustment produces negative cell counts.\n",
            "The combination of sensitivity/specificity and expected 2x2 table\n",
            "distribution is incompatible.\n\n",
            "Expected observed cells (misclassified):\n",
            "  a (Y=1, S=1) = ", round(a_obs, 1), "\n",
            "  b (Y=1, S=0) = ", round(b_obs, 1), "\n",
            "  c (Y=0, S=1) = ", round(c_obs, 1), "\n",
            "  d (Y=0, S=0) = ", round(d_obs, 1), "\n\n",
            "Adjusted cells (corrected):\n",
            "  a1 = ", round(a1_adj, 1), ifelse(a1_adj < 0, " ** NEGATIVE **", ""), "\n",
            "  b1 = ", round(b1_adj, 1), ifelse(b1_adj < 0, " ** NEGATIVE **", ""), "\n",
            "  c1 = ", round(c1_adj, 1), ifelse(c1_adj < 0, " ** NEGATIVE **", ""), "\n",
            "  d1 = ", round(d1_adj, 1), ifelse(d1_adj < 0, " ** NEGATIVE **", ""), "\n\n",
            "Constraints (for non-negative adjusted cells):\n",
            "  b/a must be <= sp/(1-sp) = ", round(sp_ratio, 2),
            "  [actual: ", round(b_obs/a_obs, 2), "]\n",
            "  a/b must be <= se/(1-se) = ", round(se_ratio, 2),
            "  [actual: ", round(a_obs/b_obs, 2), "]\n",
            "  d/c must be <= sp/(1-sp) = ", round(sp_ratio, 2),
            "  [actual: ", round(d_obs/c_obs, 2), "]\n",
            "  c/d must be <= se/(1-se) = ", round(se_ratio, 2),
            "  [actual: ", round(c_obs/d_obs, 2), "]\n\n",
            "Consider:\n",
            "  - Increasing sensitivity and/or specificity\n",
            "  - Adjusting effect sizes to change cell distribution\n",
            "  - Using a larger sample size"
          )
        }
      }
    }

    #---------------------------------------------------------------------------
    # THEORETICAL BIAS CALCULATIONS
    #---------------------------------------------------------------------------
    # Calculate expected bias magnitudes from set parameters
    # These help verify the simulation is working correctly

    # helper to extract probability by name
    pr <- function(name) {
      df.set.prob.check$Theoretical[df.set.prob.check$Probs == name]
    }

    # ratio function depends on measure
    rtype <- if (measure == "OR") {
      function(p) p / (1 - p)  # odds
    } else {
      function(p) p            # probability/risk
    }

    # calculate theoretical effects using Mantel-Haenszel formulas
    theory_effects <- calculate_theoretical_effects(pr, rtype, measure)

    #---------------------------------------------------------------------------
    # STORE RESULTS FOR THIS ROW
    #---------------------------------------------------------------------------

    warn.err.list[["messages"]][[r]]      <- WEL
    warn.err.list[["prob_summary"]][[r]]  <- df.prs
    warn.err.list[["prob_details"]][[r]]  <- df.set.prob.check %>% dplyr::arrange(ExFreq_given_n)
    warn.err.list[["prob_issues"]][[r]]   <- prob_issues

    bias.eff.list[[paste0(measure, "_row", r)]] <- theory_effects

  } # end loop over rows

  #=============================================================================
  # EXPORT RESULTS
  #=============================================================================

  list2env(
    envir = send.to.env,
    x = list(
      warn.err.list = warn.err.list,
      bias.eff.list = bias.eff.list
    )
  )

  #=============================================================================
  # REPORT ERRORS AND STOP IF FATAL
  #=============================================================================

  # collect all errors across all rows
  all_errors <- unlist(lapply(warn.err.list[["messages"]], function(x) {
    x[grepl("^error", names(x))]
  }))

  all_warnings <- unlist(lapply(warn.err.list[["messages"]], function(x) {
    x[grepl("^warning", names(x))]
  }))

  # Print warnings
  if (length(all_warnings) > 0) {
    message("\n", paste(rep("=", 70), collapse = ""))
    message("WARNINGS DETECTED IN PARAMETER VALIDATION")
    message(paste(rep("=", 70), collapse = ""), "\n")
    for (w in all_warnings) {
      message(w, "\n")
    }
  }

  # Print errors and stop
  if (length(all_errors) > 0) {
    message("\n", paste(rep("=", 70), collapse = ""))
    message("FATAL ERRORS DETECTED - SIMULATION CANNOT PROCEED")
    message(paste(rep("=", 70), collapse = ""), "\n")
    for (e in all_errors) {
      message(e, "\n")
    }
    message("\nSee 'warn.err.list' for detailed diagnostic information.")
    stop("Simulation halted due to invalid parameters.", call. = FALSE)
  }

  message("Parameter validation complete. No fatal errors detected.")
}


#===============================================================================
# HELPER FUNCTION: Calculate theoretical effects
#===============================================================================
# Computes Mantel-Haenszel adjusted effects from theoretical probabilities
# Used to verify simulation results against expected values

calculate_theoretical_effects <- function(pr, rtype, measure) {

  effects <- list()

  # effect of C on X
  effects$CX <- rtype(pr("pr.X1_C1")) / rtype(pr("pr.X1_C0"))

  if (measure == "OR") {

    # MH OR: Effect of X on Y adjusted for C
    effects$XY_C <- (
      (pr("pr.Y1.X1.C1") / pr("pr.C1")) * pr("pr.Y0.X0.C1") +
      (pr("pr.Y1.X1.C0") / (1 - pr("pr.C1"))) * pr("pr.Y0.X0.C0")
    ) / (
      (pr("pr.Y1.X0.C1") / pr("pr.C1")) * pr("pr.Y0.X1.C1") +
      (pr("pr.Y1.X0.C0") / (1 - pr("pr.C1"))) * pr("pr.Y0.X1.C0")
    )

    # MH OR: Effect of C on Y adjusted for X
    effects$CY_X <- (
      (pr("pr.Y1.X1.C1") / pr("pr.X1")) * pr("pr.Y0.X1.C0") +
      (pr("pr.Y1.X0.C1") / (1 - pr("pr.X1"))) * pr("pr.Y0.X0.C0")
    ) / (
      (pr("pr.Y1.X1.C0") / pr("pr.X1")) * pr("pr.Y0.X1.C1") +
      (pr("pr.Y1.X0.C0") / (1 - pr("pr.X1"))) * pr("pr.Y0.X0.C1")
    )

    # MH OR: Effect of S on Y adjusted for C (misclassified exposure)
    effects$SY_C <- (
      (pr("pr.Y1.S1.C1") / pr("pr.C1")) * pr("pr.Y0.S0.C1") +
      (pr("pr.Y1.S1.C0") / (1 - pr("pr.C1"))) * pr("pr.Y0.S0.C0")
    ) / (
      (pr("pr.Y1.S0.C1") / pr("pr.C1")) * pr("pr.Y0.S1.C1") +
      (pr("pr.Y1.S0.C0") / (1 - pr("pr.C1"))) * pr("pr.Y0.S1.C0")
    )

  } else if (measure == "RR") {

    # MH RR: Effect of X on Y adjusted for C
    effects$XY_C <- (
      (pr("pr.Y1.X1.C1") / pr("pr.C1")) * pr("pr.X0.C1") +
      (pr("pr.Y1.X1.C0") / (1 - pr("pr.C1"))) * pr("pr.X0.C0")
    ) / (
      (pr("pr.Y1.X0.C1") / pr("pr.C1")) * pr("pr.X1.C1") +
      (pr("pr.Y1.X0.C0") / (1 - pr("pr.C1"))) * pr("pr.X1.C0")
    )

    # MH RR: Effect of C on Y adjusted for X
    effects$CY_X <- (
      (pr("pr.Y1.X1.C1") / pr("pr.X1")) * pr("pr.X1.C0") +
      (pr("pr.Y1.X0.C1") / (1 - pr("pr.X1"))) * pr("pr.X0.C0")
    ) / (
      (pr("pr.Y1.X1.C0") / pr("pr.X1")) * pr("pr.X1.C1") +
      (pr("pr.Y1.X0.C0") / (1 - pr("pr.X1"))) * pr("pr.X0.C1")
    )

    # MH RR: Effect of S on Y adjusted for C
    effects$SY_C <- (
      (pr("pr.Y1.S1.C1") / pr("pr.C1")) * pr("pr.S0.C1") +
      (pr("pr.Y1.S1.C0") / (1 - pr("pr.C1"))) * pr("pr.S0.C0")
    ) / (
      (pr("pr.Y1.S0.C1") / pr("pr.C1")) * pr("pr.S1.C1") +
      (pr("pr.Y1.S0.C0") / (1 - pr("pr.C1"))) * pr("pr.S1.C0")
    )

  } else if (measure == "RD") {

    # standardized RD: Effect of X on Y adjusted for C
    effects$XY_C <- (
      (pr("pr.Y1_X1.C1") - pr("pr.Y1_X0.C1")) * pr("pr.C1") +
      (pr("pr.Y1_X1.C0") - pr("pr.Y1_X0.C0")) * (1 - pr("pr.C1"))
    )

    # standardized RD: Effect of C on Y adjusted for X
    effects$CY_X <- (
      (pr("pr.Y1_X1.C1") - pr("pr.Y1_X1.C0")) * pr("pr.X1") +
      (pr("pr.Y1_X0.C1") - pr("pr.Y1_X0.C0")) * (1 - pr("pr.X1"))
    )

    # standardized RD: Effect of S on Y adjusted for C
    effects$SY_C <- (
      (pr("pr.Y1_S1.C1") - pr("pr.Y1_S0.C1")) * pr("pr.C1") +
      (pr("pr.Y1_S1.C0") - pr("pr.Y1_S0.C0")) * (1 - pr("pr.C1"))
    )
  }

  # theoretical misclassification bias (true effect vs misclassified effect)
  if (measure == "RD") {
    effects$MC_bias <- effects$XY_C - effects$SY_C  # additive
  } else {
    effects$MC_bias <- effects$XY_C / effects$SY_C  # multiplicative
  }

  return(effects)
}


message("EXECUTED R.script: 02_PBA_warn_err_fatal_check.R")
