
#===============================================================================
# 04_PBA_main_iterations.R
#
# CORE PBA SIMULATION ENGINE - Single Realization
#
# This is the heart of the PBA simulation. It runs ONE realization:
#   1. Generates a dataset with confounding and misclassification
#   2. Fits models to estimate effects under various conditions
#   3. Performs probabilistic bias analysis (PBA) with m iterations
#   4. Returns estimates, standard errors, confidence intervals, and diagnostics
#
#===============================================================================
#
# CONCEPTUAL OVERVIEW:
#
# We simulate a simple epidemiologic scenario with:
#   - C: Confounder (binary, exogenous; this is 'W' in the simulation paper)
#   - X: True exposure (binary, caused by C)
#   - Y: Outcome (binary, caused by X and C)
#   - S: Misclassified exposure (X* in the paper; S for coding ease)
#
# We estimate 6 different effect measures:
#
#   B1: Y ~ X + C  (true exposure, adjusted for confounding) - GOLD STANDARD
#   B2: Y ~ X      (true exposure, unadjusted) - confounding bias only
#   B3: Y ~ S + C  (misclassified exposure, adjusted) - misclassification bias only
#   B4: Y ~ S      (misclassified exposure, unadjusted) - BOTH biases
#   B5: PBA-adjusted for misclassification only
#   B6: PBA-adjusted for both misclassification and confounding
#
#===============================================================================
#
# PBA METHODOLOGY (following Chapter 8 of Lash, Fox & Fink "QBA" text):
#
# The PBA accounts for three sources of uncertainty:
#
#   1. BIAS PARAMETER UNCERTAINTY
#      - Sensitivity and specificity are not known exactly
#      - We model them with Beta distributions based on user's 95% CI
#      - Draw m values of se and sp from these distributions
#
#   2. SAMPLING ERROR IN EXPECTED CELL COUNTS
#      - Even with known se/sp, the "true" 2x2 table is uncertain
#      - Use Beta-binomial model for exposure prevalence in cases/controls
#      - Use PPV/NPV to redistribute observed cells to expected true cells
#
#   3. CONVENTIONAL RANDOM ERROR
#      - Add normal random error based on standard error of the estimate
#      - This propagates the statistical uncertainty in the effect estimate
#
# Each PBA iteration produces one estimate. The distribution of m estimates
# reflects total uncertainty from all three sources.
#
#===============================================================================
#
# IMPORTANT NOTES:
#
# - All estimates within this function are on the ADDITIVE scale
#   (RD, log-RR, or log-OR depending on the measure chosen)
# - Transformation to multiplicative scale (RR, OR) happens in PBA.SMRY()
# - The 'trans.' functions come from 01_PBA_simple_functions.R
# - The 'lnk' variable (link function) is created by PBA.reqFuns()
#
#===============================================================================


  #-----------------------------------------------------------------------------
  # HELPER: Diagnostic GLM wrapper for log/identity link
  #-----------------------------------------------------------------------------
  # This function wraps glm() calls and provides detailed diagnostics when
  # the model fails to converge (common with log link for RR).
  #
  # When a failure occurs, it outputs:
  #   - Cell counts for each stratum
  #   - Observed probabilities
  #   - Which stratum likely caused the failure
  #
  # Usage: safe_glm(Y ~ X + C, data = dset, family = binomial(link = "log"))
  # Primary reason for this function is to QC and diagnose errors not accounted
  # for or anticipated yet by warn.err.fatal() from 02_PBA_warn_err_fatal_check.R
  #_____________________________________________________________________________

  safe_glm <- function(formula, data, family, model_name = "model") {

    result <- tryCatch({
      glm(formula, data = data, family = family)
    }, error = function(e) {

      # send observed probabilities to env for QC
      assign("QC_obs_probs",
             .GlobalEnv$probs.obs(data,
                                  sim.grps   = 0,
                                  add_counts = TRUE,
                                  add_denom  = TRUE,
                                  add_pcheck = TRUE
                                  ),
             envir = .GlobalEnv)

      # Get variable names from formula
      vars       <- all.vars(formula)
      outcome    <- vars[1]
      predictors <- vars[-1]

      # Calculate cell counts for diagnostics
      cat("\n")
      cat(paste(rep("=", 70), collapse = ""), "\n")
      cat("GLM CONVERGENCE FAILURE DIAGNOSTICS\n")
      cat(paste(rep("=", 70), collapse = ""), "\n")
      cat("Model:", model_name, "\n")
      cat("Formula:", deparse(formula), "\n")
      cat("Link:", family$link, "\n")
      cat("Error:", e$message, "\n\n")

      # Overall counts
      cat("--- Overall counts ---\n")
      cat("n =", nrow(data), "\n")
      cat(paste0(outcome, "=1: ", sum(data[[outcome]] == 1)," (", round(100 * mean(data[[outcome]]), 1), "%)\n"))

      # For each predictor, show cross-tabulation with outcome
      for (pred in predictors) {
        cat("\n--- Cell counts:", outcome, "by", pred, "---\n")
        tbl <- table(data[[outcome]], data[[pred]])
        print(tbl)
        cat("Row proportions (P(", outcome, "|", pred, ")):\n", sep = "")
        print(round(prop.table(tbl, margin = 2), 4))
      }

      # If we have both X/S and C, show 3-way breakdown
      if (length(predictors) == 2) {

        pred1 <- predictors[1]  # X or S
        pred2 <- predictors[2]  # C

        cat("\n--- Stratum-specific counts:", outcome, "= 1 by", pred1, "and", pred2, "---\n")

        strata         <- expand.grid(p1 = c(0, 1), p2 = c(0, 1))
        strata_results <- data.frame()

        for (i in 1:nrow(strata)) {
          p1_val <- strata$p1[i]
          p2_val <- strata$p2[i]

          subset_idx <- data[[pred1]] == p1_val & data[[pred2]] == p2_val
          n_stratum  <- sum(subset_idx)
          n_events   <- sum(data[[outcome]][subset_idx] == 1)
          p_event    <- ifelse(n_stratum > 0, n_events / n_stratum, NA)

          strata_results <- rbind(strata_results, data.frame(
            stratum  = paste0(pred1, "=", p1_val, ", ", pred2, "=", p2_val),
            n_total  = n_stratum,
            n_events = n_events,
            p_event  = round(p_event, 4)
          ))
        }

        print(strata_results, row.names = FALSE)

        # Flag likely problem strata
        problem <- strata_results[strata_results$n_events < 10, ]
        if (nrow(problem) > 0) {
          cat("\n*** LIKELY PROBLEM: Strata with < 10 events ***\n")
          print(problem, row.names = FALSE)
        }
      }

      cat("\n", paste(rep("=", 70), collapse = ""), "\n\n")

      # Re-throw the error to stop execution
      stop(e$message, call. = FALSE)
    })

    return(result)
  }

# primary function to run a single realization
PBA.MAIN <- function(sim.grps,
                     measure,
                     n,
                     m,
                     Prevalence.C,
                     intercept.X,
                     intercept.Y,
                     Effect.X_Y,
                     Effect.C_Y,
                     Effect.C_X,
                     sensitivity.X,
                     specificity.X,
                     se.beta.97.5,
                     se.beta.02.5,
                     sp.beta.97.5,
                     sp.beta.02.5,
                     prob.checks,
                     send.to.env,
                     detail
                     ) {

  #=============================================================================
  # STEP 1: GENERATE THE DATASET
  #=============================================================================
  # Create one realization of the "observed" data with n observations.
  # Variables are generated in causal order (exogenous -> endogenous).
  #
  # Note: Effects should already be on ADDITIVE scale when passed to this
  # function. The transformation happens in 00_PBA_Execution_Multiple.R
  # via trans.efct() before calling PBA.MAIN().
  #_____________________________________________________________________________

  #---------------------------------------------------------------------------
  # Generate random binary variables
  #---------------------------------------------------------------------------

  # C: Confounder (exogenous - no parents)
  C <- rbinom(n, 1, prob = Prevalence.C)

  # X: True exposure (caused by C)
  # P(X=1|C) = inv.logit(intercept.X + Effect.C_X * C)
  X <- rbinom(n, 1, prob = trans.prob(intercept.X + Effect.C_X * C))

  # Y: Outcome (caused by X and C)
  # P(Y=1|X,C) = inv.logit(intercept.Y + Effect.X_Y * X + Effect.C_Y * C)
  Y <- rbinom(n, 1, prob = trans.prob(intercept.Y + Effect.C_Y * C + Effect.X_Y * X))

  #---------------------------------------------------------------------------
  # Generate misclassified exposure (S = X*)
  #---------------------------------------------------------------------------
  # S is generated from X based on sensitivity and specificity:
  #   P(S=1|X=1) = sensitivity
  #   P(S=1|X=0) = 1 - specificity (false positive rate)
  #
  # If sensitivity = specificity = 1, then S ≡ X (no misclassification)

  prX <- X                           # Initialize with X values
  prX[X == 1] <- sensitivity.X       # P(S=1|X=1) = sensitivity
  prX[X == 0] <- 1 - specificity.X   # P(S=1|X=0) = 1 - specificity

  S <- rbinom(n, 1, prob = prX)

  dset <- data.frame(C, X, Y, S)


  #=============================================================================
  # STEP 2: ESTIMATE EFFECTS WHEN MISCLASSIFICATION DOES NOT EXIST
  #=============================================================================
  # These estimates use the TRUE exposure (X), which we only know in simulation.
  # In real studies, X is unobserved - we only have S.
  #_____________________________________________________________________________

  #-----------------------------------------------------------------------------
  # B1: Y ~ X + C (Gold standard - true exposure, adjusted for confounding)
  #-----------------------------------------------------------------------------
  # This is the target: what we would estimate if we had perfect exposure
  # measurement and properly adjusted for confounding.

  Bmod1.glm <- safe_glm(Y ~ X + C, data = dset, family = binomial(link = lnk), model_name = "B1: Y ~ X + C (true exposure, adjusted)")
  B1.glm.95 <- suppressMessages(stats::confint(Bmod1.glm, parm = "X")) # Wald CIs by default

  #-----------------------------------------------------------------------------
  # B2: Y ~ X (True exposure, unadjusted for confounding)
  #-----------------------------------------------------------------------------
  # This estimate has CONFOUNDING BIAS only (no misclassification).
  # Comparing B2 to B1 isolates the confounding bias when MC does not exist.

  Bmod2.glm <- safe_glm(Y ~ X, data = dset, family = binomial(link = lnk), model_name = "B2: Y ~ X (true exposure, unadjusted)")
  B2.glm.95 <- suppressMessages(stats::confint(Bmod2.glm, parm = "X"))


  #=============================================================================
  # STEP 3: ESTIMATE EFFECTS WHEN MISCLASSIFICATION EXISTS (UNADJUSTED)
  #=============================================================================
  # These estimates use the MISCLASSIFIED exposure (S = X*).
  # This is what researchers would actually estimate in practice.
  #_____________________________________________________________________________

  #-----------------------------------------------------------------------------
  # B3: Y ~ S + C (Misclassified exposure, adjusted for confounding)
  #-----------------------------------------------------------------------------
  # This estimate has MISCLASSIFICATION BIAS only.
  # Comparing B3 to B1 isolates the misclassification bias when confounding
  # is properly adjusted.

  Bmod3.glm <- safe_glm(Y ~ S + C, data = dset, family = binomial(link = lnk),model_name = "B3: Y ~ S + C (misclassified, adjusted)")
  B3.glm.95 <- suppressMessages(stats::confint(Bmod3.glm, parm = "S"))

  #-----------------------------------------------------------------------------
  # B4: Y ~ S (Misclassified exposure, unadjusted for confounding)
  #-----------------------------------------------------------------------------
  # This estimate has BOTH misclassification AND confounding bias.
  # This is the "naive" estimate a researcher would get in practice.

  Bmod4.glm <- safe_glm(Y ~ S, data = dset, family = binomial(link = lnk),model_name = "B4: Y ~ S (misclassified, unadjusted)")
  B4.glm.95 <- suppressMessages(stats::confint(Bmod4.glm, parm = "S"))

  # Confounding bias when misclassification exists but is unadjusted
  BiasConf1 <- Bmod4.glm[["coefficients"]][["S"]] - Bmod3.glm[["coefficients"]][["S"]]


  #=============================================================================
  # STEP 4: UNCERTAINTY IN CONFOUNDING BIAS
  #=============================================================================
  # Simulate the distribution of confounding bias (m iterations).
  # SD formula derived from Greenland & Mickey (1988): "Closed Form and Dually
  # Consistent Methods for Inference on Strict Collapsibility in 2x2xK Tables"
  #_____________________________________________________________________________

  vec.BiasConf1 <- quantile(
    rnorm(
      n    = m,
      mean = BiasConf1,
      sd   = abs(summary(Bmod3.glm)[["coefficients"]]["S", "Std. Error"] -
                 summary(Bmod4.glm)[["coefficients"]]["S", "Std. Error"])
    ),
    c(0.025, 0.50, 0.975)
  )


  #=============================================================================
  # STEP 5: CONSTRUCT THE OBSERVED 2x2 TABLE
  #=============================================================================
  # This is the misclassified 2x2 table (using S, not X).
  # Cell notation follows ME4 page 450 Table 19-2.
  #_____________________________________________________________________________

  a <- sum(dset$Y == 1 & dset$S == 1)  # Cases, classified as exposed
  b <- sum(dset$Y == 1 & dset$S == 0)  # Cases, classified as unexposed
  c <- sum(dset$Y == 0 & dset$S == 1)  # Controls, classified as exposed
  d <- sum(dset$Y == 0 & dset$S == 0)  # Controls, classified as unexposed

  n_case <- a + b  # Total cases
  n_ctrl <- c + d  # Total controls


  #=============================================================================
  # STEP 6: FIXED-PARAMETER MISCLASSIFICATION ADJUSTMENT
  #=============================================================================
  # Adjust cells using the point estimates of sensitivity and specificity.
  # This is NOT the PBA - just a single adjustment with fixed parameters.
  # Provides estimate B5.2x2 for comparison.
  #_____________________________________________________________________________

  mc.adj.cells <- mc.nd.ind.adjust(
    a  = a,
    b  = b,
    c  = c,
    d  = d,
    se = sensitivity.X,
    sp = specificity.X
  )

  # effect estimate and standard error from adjusted 2x2 table
  B5.2x2_Y_S.adj <- get.effect(
    A = mc.adj.cells[["A"]],
    B = mc.adj.cells[["B"]],
    C = mc.adj.cells[["C"]],
    D = mc.adj.cells[["D"]]
  )

  B5.2x2_Y_S.adj.ste <- get.stderr(
    A = mc.adj.cells[["A"]],
    B = mc.adj.cells[["B"]],
    C = mc.adj.cells[["C"]],
    D = mc.adj.cells[["D"]]
  )


  #=============================================================================
  # STEP 7: PBA - SOURCE 1: BIAS PARAMETER UNCERTAINTY
  #=============================================================================
  # Draw m values of sensitivity and specificity from Beta distributions.
  # The Beta parameters are estimated from the user's point estimate and 95% CI.
  #
  # Formula: SD = (upper_95 - lower_95) / 3.92, where 3.92 = 2 * 1.96
  # Then use method of moments to get Beta shape parameters (alpha, beta).
  #_____________________________________________________________________________

  #-----------------------------------------------------------------------------
  # Calculate SD from 95% CI width
  #-----------------------------------------------------------------------------
  se.sd <- (sensitivity.X + se.beta.97.5 - (sensitivity.X - se.beta.02.5)) / 3.92
  sp.sd <- (specificity.X + sp.beta.97.5 - (specificity.X - sp.beta.02.5)) / 3.92

  #-----------------------------------------------------------------------------
  # Generate Beta distribution draws for sensitivity
  #-----------------------------------------------------------------------------
  if (sensitivity.X >= 1) {
    # force perfect sensitivity - no uncertainty
    se.beta.params <- list(alpha = 1, beta = 0)
    se1 <- se0 <- rep(1, m)
  } else {
    se.beta.params <- estBetaParams(mu = sensitivity.X, var = se.sd^2)
    se1.a <- se0.a <- se.beta.params$alpha
    se1.b <- se0.b <- se.beta.params$beta
    se0 <- se1 <- rbeta(m, se1.a, se1.b)
  }

  #-----------------------------------------------------------------------------
  # Generate Beta distribution draws for specificity
  #-----------------------------------------------------------------------------
  if (specificity.X >= 1) {
    # force perfect specificity - no uncertainty
    sp.beta.params <- list(alpha = 1, beta = 0)
    sp0 <- sp1 <- rep(1, m)
  } else {
    sp.beta.params <- estBetaParams(mu = specificity.X, var = sp.sd^2)
    sp1.a <- sp0.a <- sp.beta.params$alpha
    sp1.b <- sp0.b <- sp.beta.params$beta
    sp0 <- sp1 <- rbeta(m, sp1.a, sp1.b)
  }

  #-----------------------------------------------------------------------------
  # Apply misclassification correction formulas (ME4, pages 300-302)
  #-----------------------------------------------------------------------------
  # These formulas adjust the observed (misclassified) cells back to the
  # "true" cells using the drawn sensitivity and specificity values.
  #
  # ac, bc = bias-adjusted cases (exposed, unexposed)
  # cc, dc = bias-adjusted controls (exposed, unexposed)
  #
  # Note: These are vectors of length m (one value per PBA iteration)

  ac <- (a - n_case * (1 - sp1)) / (se1 - (1 - sp1))  # Adjusted cases, exposed
  bc <- n_case - ac                                   # Adjusted cases, unexposed
  cc <- (c - n_ctrl * (1 - sp0)) / (se0 - (1 - sp0))  # Adjusted controls, exposed
  dc <- n_ctrl - cc                                   # Adjusted controls, unexposed


  #=============================================================================
  # STEP 8: PBA - SOURCE 2: SAMPLING ERROR IN EXPECTED CELL COUNTS
  #=============================================================================
  # Even with known se/sp, we don't know the exact "true" cell counts.
  # Use a Beta-binomial model to account for this uncertainty.
  #
  # 1. Draw exposure prevalence in cases/controls from Beta(ac, bc) and Beta(cc, dc)
  # 2. Calculate PPV and NPV for exposure classification
  # 3. Redistribute observed cells using binomial draws weighted by PPV/NPV
  #_____________________________________________________________________________

  #-----------------------------------------------------------------------------
  # Draw exposure prevalences from Beta distributions
  #-----------------------------------------------------------------------------
  # These represent uncertainty in the true exposure prevalence given the
  # adjusted cell counts from Step 7.

  PrevE_cases <- rbeta(m, ac, bc)  # Exposure prevalence among cases
  PrevE_ctrls <- rbeta(m, cc, dc)  # Exposure prevalence among controls

  #-----------------------------------------------------------------------------
  # Calculate PPV and NPV of exposure classification
  #-----------------------------------------------------------------------------
  # PPV = P(truly exposed | classified as exposed)
  # NPV = P(truly unexposed | classified as unexposed)

  PPV_case <- (se1 * PrevE_cases) / ((se1 * PrevE_cases) + (1 - sp1) * (1 - PrevE_cases))
  PPV_ctrl <- (se0 * PrevE_ctrls) / ((se0 * PrevE_ctrls) + (1 - sp0) * (1 - PrevE_ctrls))

  NPV_case <- (sp1 * (1 - PrevE_cases)) / ((1 - se1) * PrevE_cases + sp1 * (1 - PrevE_cases))
  NPV_ctrl <- (sp0 * (1 - PrevE_ctrls)) / ((1 - se0) * PrevE_ctrls + sp0 * (1 - PrevE_ctrls))

  #-----------------------------------------------------------------------------
  # Generate expected cell counts using binomial draws
  #-----------------------------------------------------------------------------
  # ab, bb = expected cases (exposed, unexposed)
  # cb, db = expected controls (exposed, unexposed)
  #
  # CAUTION: These MUST be stored as numeric (not integer) to avoid NA values
  # when used in subsequent calculations within user-defined functions.

  ab <- as.numeric(rbinom(m, a, PPV_case) + rbinom(m, b, (1 - NPV_case)))  # Cases, exposed
  bb <- as.numeric(n_case - ab)                                            # Cases, unexposed
  cb <- as.numeric(rbinom(m, c, PPV_ctrl) + rbinom(m, d, (1 - NPV_ctrl)))  # Controls, exposed
  db <- as.numeric(n_ctrl - cb)                                            # Controls, unexposed


  #=============================================================================
  # STEP 9: CALCULATE PBA ESTIMATES (after sources 1 and 2)
  #=============================================================================
  # Compute effect estimates from the expected cell counts.
  # B5 = misclassification-adjusted only
  # B6 = misclassification-adjusted AND confounding-adjusted
  #_____________________________________________________________________________

  # effect estimates on additive scale (log for RR/OR)
  vec.B5.est.2.pba <- get.effect(A = ab, B = bb, C = cb, D = db)
  vec.B5.ste.2.pba <- get.stderr(A = ab, B = bb, C = cb, D = db)

  # Subtract confounding bias to get B6
  # Note: conf.bias is already on additive scale, never transform it
  vec.B6.est.2.pba <- vec.B5.est.2.pba - vec.BiasConf1[["50%"]]


  #=============================================================================
  # STEP 10: PBA - SOURCE 3: CONVENTIONAL RANDOM ERROR
  #=============================================================================
  # Add normal random error to account for statistical uncertainty in the
  # effect estimate itself.
  #_____________________________________________________________________________

  z <- rnorm(m, mean = 0, sd = vec.B5.ste.2.pba)

  vec.B5.est.3.pba <- vec.B5.est.2.pba - z  # final B5 estimates
  vec.B6.est.3.pba <- vec.B6.est.2.pba - z  # final B6 estimates


  #=============================================================================
  # STEP 11: REMOVE IMPOSSIBLE VALUES
  #=============================================================================
  # Some PBA iterations may produce impossible values (negative cell counts).
  # These arise when the drawn se/sp values are incompatible with the observed
  # cell distribution. We remove these iterations.
  #
  # Note: Negative effect estimates (vec.B5, vec.B6) are FINE because they're
  # on the log scale for RR/OR. We only filter on cell counts.
  #_____________________________________________________________________________

  summary_pba <- data.frame(
    ac, bc, cc, dc,
    ab, bb, cb, db,
    vec.B5.est.3.pba,
    vec.B6.est.3.pba,
    vec.B5.ste.2.pba
  ) %>%
    dplyr::filter(
      ac > 0 & bc > 0 & cc > 0 & dc > 0 &
      ab > 0 & bb > 0 & cb > 0 & db > 0
    )


  #=============================================================================
  # STEP 12: SUMMARIZE PBA RESULTS
  #=============================================================================
  # Extract median and 95% interval from the distribution of estimates.
  #_____________________________________________________________________________

  # B5: Misclassification-adjusted only (with PBA)
  B5.3.pba.est <- quantile(summary_pba$vec.B5.est.3.pba, c(0.025, 0.50, 0.975))

  # B6: Misclassification AND confounding adjusted (with PBA)
  B6.3.pba.est <- quantile(summary_pba$vec.B6.est.3.pba, c(0.025, 0.50, 0.975))


  #=============================================================================
  # STEP 13: ADDITIONAL MODELS FOR QC
  #=============================================================================
  # Fit auxiliary models to track confounding associations for diagnostics.
  #_____________________________________________________________________________

  BX.C.glm <- safe_glm(X ~ C, data = dset, family = binomial(link = lnk),model_name = "QC: X ~ C (confounder -> true exposure)")
  BY.C.glm <- safe_glm(Y ~ C, data = dset, family = binomial(link = lnk),model_name = "QC: Y ~ C (confounder -> outcome)")
  BS.C.glm <- safe_glm(S ~ C, data = dset, family = binomial(link = lnk),model_name = "QC: S ~ C (confounder -> misclassified)")


  #=============================================================================
  # OUTPUT: ALL REALIZATIONS
  #=============================================================================
  # Compile all estimates, standard errors, and CIs into a list.
  # This is returned for each realization and later aggregated across r realizations.
  #_____________________________________________________________________________

  all.realizations <- list(

    #---------------------------------------------------------------------------
    # Simulation identifier
    #---------------------------------------------------------------------------
    sim.grps = sim.grps,

    #---------------------------------------------------------------------------
    # Effect estimates (all on additive scale)
    #---------------------------------------------------------------------------
    # B1-B4: GLM estimates
    # B5.2x2: Fixed-parameter 2x2 adjustment
    # B5.pba, B6.pba: PBA median estimates

    B1.glm_Y_X.C = Bmod1.glm[["coefficients"]][["X"]],
    B2.glm_Y_X   = Bmod2.glm[["coefficients"]][["X"]],
    B3.glm_Y_S.C = Bmod3.glm[["coefficients"]][["S"]],
    B4.glm_Y_S   = Bmod4.glm[["coefficients"]][["S"]],
    B5.2x2_adj   = B5.2x2_Y_S.adj,
    B5.pba.est   = B5.3.pba.est[["50%"]],
    B6.pba.est   = B6.3.pba.est[["50%"]],

    #---------------------------------------------------------------------------
    # Standard errors
    #---------------------------------------------------------------------------
    # B1-B4: Asymptotic SE from likelihood theory
    # B5.2x2: Closed-form SE from ME4
    # B5.pba, B6.pba: Empirical SD from PBA iterations
    #
    # Note on PBA SE interpretation:
    # The SD across m iterations reflects uncertainty from ALL THREE sources:
    # bias parameters, sampling error, and conventional random error.
    # But this is variability CONDITIONAL on one specific dataset.

    B1.glm.ste = summary(Bmod1.glm)[["coefficients"]]["X", "Std. Error"],
    B2.glm.ste = summary(Bmod2.glm)[["coefficients"]]["X", "Std. Error"],
    B3.glm.ste = summary(Bmod3.glm)[["coefficients"]]["S", "Std. Error"],
    B4.glm.ste = summary(Bmod4.glm)[["coefficients"]]["S", "Std. Error"],
    B5.2x2.ste = B5.2x2_Y_S.adj.ste,
    B5.pba.ste = sd(summary_pba$vec.B5.est.3.pba),
    B6.pba.ste = sd(summary_pba$vec.B6.est.3.pba),

    #---------------------------------------------------------------------------
    # Monte Carlo Standard Error (MCSE)
    #---------------------------------------------------------------------------
    # MCSE = SD / sqrt(m)
    # This measures how precisely we've estimated the MEAN of the PBA distribution.
    # As m increases, MCSE shrinks toward zero.
    # This is QC for simulation precision, not substantive uncertainty.

    B5.pba.mcse = sd(summary_pba$vec.B5.est.3.pba) / sqrt(nrow(summary_pba)),
    B6.pba.mcse = sd(summary_pba$vec.B6.est.3.pba) / sqrt(nrow(summary_pba)),

    #---------------------------------------------------------------------------
    # 95% Confidence/Credible Intervals
    #---------------------------------------------------------------------------
    # B1-B4: Wald CIs
    # B5.2x2: Wald CI (estimate ± 1.96 * SE from 2x2 table)
    # B5.pba, B6.pba: 2.5th and 97.5th percentiles of PBA distribution

    B1.glm.LCI = B1.glm.95[["2.5 %"]],
    B1.glm.UCI = B1.glm.95[["97.5 %"]],
    B2.glm.LCI = B2.glm.95[["2.5 %"]],
    B2.glm.UCI = B2.glm.95[["97.5 %"]],
    B3.glm.LCI = B3.glm.95[["2.5 %"]],
    B3.glm.UCI = B3.glm.95[["97.5 %"]],
    B4.glm.LCI = B4.glm.95[["2.5 %"]],
    B4.glm.UCI = B4.glm.95[["97.5 %"]],
    B5.2x2.LCI = B5.2x2_Y_S.adj - 1.96 * B5.2x2_Y_S.adj.ste,
    B5.2x2.UCI = B5.2x2_Y_S.adj + 1.96 * B5.2x2_Y_S.adj.ste,
    B5.pba.LCI = B5.3.pba.est[["2.5%"]],
    B5.pba.UCI = B5.3.pba.est[["97.5%"]],
    B6.pba.LCI = B6.3.pba.est[["2.5%"]],
    B6.pba.UCI = B6.3.pba.est[["97.5%"]],

    #---------------------------------------------------------------------------
    # Bias estimates (on additive scale)
    #---------------------------------------------------------------------------
    # BC = Confounding Bias, MC = Misclassification Bias
    # DNE = Does Not Exist, Unadj = Unadjusted, Adj = Adjusted

    BC_if.MC.DNE   = Bmod2.glm[["coefficients"]][["X"]] - Bmod1.glm[["coefficients"]][["X"]],
    BC_if.MC.Unadj = BiasConf1, # Bmod4.glm[["coefficients"]][["S"]] - Bmod3.glm[["coefficients"]][["S"]],
    MC_if.BC.Adj   = Bmod3.glm[["coefficients"]][["S"]] - Bmod1.glm[["coefficients"]][["X"]],
    MC_if.BC.Unadj = Bmod4.glm[["coefficients"]][["S"]] - Bmod2.glm[["coefficients"]][["X"]],

    #---------------------------------------------------------------------------
    # QC: Observed vs Set parameter comparison
    #---------------------------------------------------------------------------
    # These are used in the PDF report (Table 3.1.1) to verify the data
    # generation is working correctly.

    # Intercepts and prevalences
    obs_intercept.Y  = Bmod1.glm[["coefficients"]][["(Intercept)"]],
    obs_intercept.X  = BX.C.glm[["coefficients"]][["(Intercept)"]],
    obs_Prev.C       = mean(dset[["C"]]),

    # Confounder associations
    obs_Effect.C_Y.X = Bmod1.glm[["coefficients"]][["C"]],
    obs_Effect.C_X   = BX.C.glm[["coefficients"]][["C"]],
    obs_Effect.C_Y   = BY.C.glm[["coefficients"]][["C"]],
    obs_Effect.C_S   = BS.C.glm[["coefficients"]][["C"]],

    # Sensitivity parameters (observed from data and from Beta draws)
    obs_se.X       = mean(dset[dset$X == 1, "S"]),
    obs_se.beta.sd = sd(se1),
    mean.se1       = mean(se1),
    median.se1     = median(se1),
    min.se1        = min(se1),
    max.se1        = max(se1),
    obs_se.a       = estBetaParams(mean(se1), sd(se1)^2)$alpha,
    obs_se.b       = estBetaParams(mean(se1), sd(se1)^2)$beta,

    # Specificity parameters
    obs_sp.X       = 1 - mean(dset[dset$X == 0, "S"]),
    obs_sp.beta.sd = sd(sp1),
    mean.sp1       = mean(sp1),
    median.sp1     = median(sp1),
    min.sp1        = min(sp1),
    max.sp1        = max(sp1),
    obs_sp.a       = estBetaParams(mean(sp1), sd(sp1)^2)$alpha,
    obs_sp.b       = estBetaParams(mean(sp1), sd(sp1)^2)$beta,

    # Number of valid PBA iterations (after removing impossible values)
    obs.m = nrow(summary_pba)

  )


  #=============================================================================
  # OUTPUT: OPTIONAL DETAIL
  #=============================================================================

  if (detail == 1) {
    sim.other.checks <- list(
      sim.grps = sim.grps,
      link.B1  = Bmod1.glm[["family"]][["link"]],
      link.B2  = Bmod2.glm[["family"]][["link"]],
      link.B3  = Bmod3.glm[["family"]][["link"]],
      link.B4  = Bmod4.glm[["family"]][["link"]],
      link.B5  = lnk,
      link.B6  = lnk
    )
  }


  #=============================================================================
  # OUTPUT: PBA QUALITY CONTROL
  #=============================================================================

  # Track impossible bias parameters (NA, > 1, etc.)
  PBA.parameters <- QC.PBA.params(sim.grps = sim.grps, list(se = se1, sp = sp1))

  # Track impossible cell values
  PBA.impossibles <- QC.impossible(
    sim.grps = sim.grps,
    list(ac = ac, bc = bc, cc = cc, dc = dc,
         ab = ab, bb = bb, cb = cb, db = db)
  )


  #=============================================================================
  # OUTPUT: OBSERVED PROBABILITIES
  #=============================================================================

  if (prob.checks == 1) {
    observed.probs <- probs.obs(dset, sim.grps)
  }


  #=============================================================================
  # RETURN
  #=============================================================================
  # Return all output lists matching the pattern.
  # These are aggregated across realizations in 00_PBA_Execution_Multiple.R

  return(
    mget(
      x = grep("realizations$|ved.probs$|impossibles$|parameters$", ls(sorted = FALSE), value = TRUE),
      mode = "list",
      inherits = FALSE
    )
  )

}


message("EXECUTED R.script: 04_PBA_main_iterations.R")
