
#===============================================================================
# 05_PBA_smry_iterations.R
#
# SUMMARIZE RESULTS ACROSS REALIZATIONS
#
# This script aggregates the results from PBA.MAIN() across all r realizations.
# It computes summary statistics (means, SDs, coverage, MSE, bias) for each
# estimator (B1-B6) on both additive and multiplicative scales.
#
#===============================================================================
#
# CONTEXT:
#
# PBA.MAIN() (from 04_) runs ONE realization and returns estimates for that
# single simulated dataset. We run PBA.MAIN() r times via replicate() in
# 00_PBA_Execution_Multiple.R, producing r sets of estimates.
#
# This function (PBA.SMRY) takes those r realizations and computes:
#   - Mean estimate across realizations (point estimate)
#   - Bias (mean estimate - true value)
#   - Standard deviation across realizations (empirical SE)
#   - Mean squared error (MSE)
#   - Coverage probability (proportion of CIs containing truth)
#
#===============================================================================
#
# ESTIMATORS SUMMARIZED:
#
# Each "B" of B1:B6 refers the the effect of X on Y in the model. For example,
# B1 refers to the B_x in Y ~ alpha + B_x(X) + B_c(C) for whatever type of model this is,
# i.e. linear probability, log binomial or logit. We just ignore the intercept for ease
# of rewriting the models i.e. Y ~ alpha + B_x(X) + B_c(C) is just Y ~ X + C.
#
#   B1: Y ~ X + C   (true exposure, adjusted) - GOLD STANDARD
#   B2: Y ~ X       (true exposure, unadjusted) - confounding bias only
#   B3: Y ~ S + C   (misclassified, adjusted) - misclassification bias only
#   B4: Y ~ S       (misclassified, unadjusted) - BOTH biases
#   B5: PBA-adjusted for misclassification only
#   B6: PBA-adjusted for both misclassification and confounding
#
# For B5, we also track B5.2x2 (fixed-parameter adjustment without PBA).
#
#===============================================================================
#
# SCALE NOTES:
#
# - ADDITIVE SCALE: All estimates from PBA.MAIN() are on additive scale
#   (RD for risk difference, log-RR for risk ratio, log-OR for odds ratio)
#
# - MULTIPLICATIVE SCALE: For RR and OR, we also compute summaries on the
#   multiplicative (exponentiated) scale. These use ALGEBRAIC means, not
#   geometric means: mean(exp(x)), not exp(mean(x)).
#
#   Why algebraic mean? It preserves the interpretation of "average effect"
#   across realizations, though it's more sensitive to outliers.
#
#===============================================================================
#
# INPUTS:
#
#   df.replicates : Data frame with one row per realization (from PBA.MAIN)
#   perm.mod.vars : Parameter settings for this simulation group (one row)
#
# OUTPUT:
#
#   Data frame with summary statistics across all realizations
#
#===============================================================================


PBA.SMRY <- function(df.replicates, perm.mod.vars) {

  #=============================================================================
  # PREPARE PARAMETER DATA
  #=============================================================================
  # Transform set effects to additive scale (matching how they were used in sim)
  # and compute Beta distribution parameters for se/sp.
  #_____________________________________________________________________________

  pmv <- perm.mod.vars %>%
    dplyr::mutate(
      set.intercept.X = trans.efct(set.intercept.X),
      set.intercept.Y = trans.efct(set.intercept.Y),
      set.Effect.X_Y  = trans.efct(set.Effect.X_Y),
      set.Effect.C_Y  = trans.efct(set.Effect.C_Y),
      set.Effect.C_X  = trans.efct(set.Effect.C_X)
    )

  #-----------------------------------------------------------------------------
  # Calculate Beta distribution parameters for sensitivity/specificity
  #-----------------------------------------------------------------------------
  # These are the "set" parameters - what we intended to use in the simulation.
  # Useful for QC comparison with observed parameters.
  #
  # SD formula: (upper_95 - lower_95) / 3.92, where 3.92 = 2 * 1.96

  q.2sided <- 3.92
  se.sd <- with(pmv, (set.se.X + set.se.beta.97.5 - (set.se.X - set.se.beta.02.5)) / q.2sided)
  sp.sd <- with(pmv, (set.sp.X + set.sp.beta.97.5 - (set.sp.X - set.sp.beta.02.5)) / q.2sided)

  # Estimate Beta shape parameters
  if (pmv$set.se.X >= 1) {
    se.beta.params <- list(alpha = 1, beta = 0)
  } else {
    se.beta.params <- estBetaParams(mu = pmv$set.se.X, var = se.sd^2)
  }

  if (pmv$set.sp.X >= 1) {
    sp.beta.params <- list(alpha = 1, beta = 0)
  } else {
    sp.beta.params <- estBetaParams(mu = pmv$set.sp.X, var = sp.sd^2)
  }

  # Add Beta parameters to pmv
  pmv <- pmv %>%
    dplyr::mutate(
      set.se.beta.sd = se.sd,
      set.sp.beta.sd = sp.sd,
      set.se.alpha   = se.beta.params$alpha,
      set.se.beta    = se.beta.params$beta,
      set.sp.alpha   = sp.beta.params$alpha,
      set.sp.beta    = sp.beta.params$beta
    ) %>%
    dplyr::select(-dplyr::matches("5$"))  # Remove .97.5 and .02.5 columns

  # Merge parameters with realization results
  df.reps <- merge(pmv, df.replicates, by = "sim.grps")


  #=============================================================================
  # SUMMARIZE ON ADDITIVE SCALE
  #=============================================================================
  # Compute summary statistics across all r realizations.
  # All computations here are on the additive scale (RD, log-RR, or log-OR).
  #_____________________________________________________________________________

  df.means.reps <- df.reps %>%
    dplyr::summarise(

      sim.grps = mean(sim.grps),

      #-------------------------------------------------------------------------
      # Simulation metadata
      #-------------------------------------------------------------------------

      m.set.PBA.iters = mean(set.m),                # set number of PBA iterations
      m.obs.PBA.iters = mean(obs.m),                # observed (after removing impossible)
      m.prc.PBA.iters = mean(obs.m) / mean(set.m),  # proportion retained
      m.rmv.PBA.iters = mean(set.m - obs.m),        # average number removed
      realizations    = dplyr::n(),                 # number of realizations

      #-------------------------------------------------------------------------
      # Mean estimates (across realizations)
      #-------------------------------------------------------------------------

      B1.Estmr  = mean(B1.glm_Y_X.C),
      B2.Estmr  = mean(B2.glm_Y_X),
      B3.Estmr  = mean(B3.glm_Y_S.C),
      B4.Estmr  = mean(B4.glm_Y_S),
      B5.Estmr2 = mean(B5.2x2_adj),    # fixed-parameter 2x2 adjustment
      B5.Estmr  = mean(B5.pba.est),    # PBA median
      B6.Estmr  = mean(B6.pba.est),

      #-------------------------------------------------------------------------
      # Bias (mean estimate - true value)
      #-------------------------------------------------------------------------
      # Note: set.Effect.X_Y is constant, so mean() just ensures scalar output

      B1.Estmr.bias  = mean(B1.glm_Y_X.C - set.Effect.X_Y),
      B2.Estmr.bias  = mean(B2.glm_Y_X   - set.Effect.X_Y),
      B3.Estmr.bias  = mean(B3.glm_Y_S.C - set.Effect.X_Y),
      B4.Estmr.bias  = mean(B4.glm_Y_S   - set.Effect.X_Y),
      B5.Estmr.bias2 = mean(B5.2x2_adj   - set.Effect.X_Y),
      B5.Estmr.bias  = mean(B5.pba.est   - set.Effect.X_Y),
      B6.Estmr.bias  = mean(B6.pba.est   - set.Effect.X_Y),

      #-------------------------------------------------------------------------
      # Coverage probability (proportion of CIs containing truth)
      #-------------------------------------------------------------------------
      # Should be ~0.95 for unbiased estimators with correct variance

      B1.Estmr.Coverage  = mean(contained(tru = set.Effect.X_Y, lci = B1.glm.LCI, uci = B1.glm.UCI)),
      B2.Estmr.Coverage  = mean(contained(tru = set.Effect.X_Y, lci = B2.glm.LCI, uci = B2.glm.UCI)),
      B3.Estmr.Coverage  = mean(contained(tru = set.Effect.X_Y, lci = B3.glm.LCI, uci = B3.glm.UCI)),
      B4.Estmr.Coverage  = mean(contained(tru = set.Effect.X_Y, lci = B4.glm.LCI, uci = B4.glm.UCI)),
      B5.Estmr.Coverage2 = mean(contained(tru = set.Effect.X_Y, lci = B5.2x2.LCI, uci = B5.2x2.UCI)),
      B5.Estmr.Coverage  = mean(contained(tru = set.Effect.X_Y, lci = B5.pba.LCI, uci = B5.pba.UCI)),
      B6.Estmr.Coverage  = mean(contained(tru = set.Effect.X_Y, lci = B6.pba.LCI, uci = B6.pba.UCI)),

      #-------------------------------------------------------------------------
      # Mean Squared Error (MSE)
      #-------------------------------------------------------------------------
      # MSE = E[(estimate - truth)^2] = Variance + Bias^2

      B1.Estmr.MSE  = mean((B1.glm_Y_X.C - set.Effect.X_Y)^2),
      B2.Estmr.MSE  = mean((B2.glm_Y_X   - set.Effect.X_Y)^2),
      B3.Estmr.MSE  = mean((B3.glm_Y_S.C - set.Effect.X_Y)^2),
      B4.Estmr.MSE  = mean((B4.glm_Y_S   - set.Effect.X_Y)^2),
      B5.Estmr.MSE2 = mean((B5.2x2_adj   - set.Effect.X_Y)^2),
      B5.Estmr.MSE  = mean((B5.pba.est   - set.Effect.X_Y)^2),
      B6.Estmr.MSE  = mean((B6.pba.est   - set.Effect.X_Y)^2),

      #-------------------------------------------------------------------------
      # Standard deviation (empirical SE across realizations)
      #-------------------------------------------------------------------------

      B1.Estmr.sd  = sd(B1.glm_Y_X.C),
      B2.Estmr.sd  = sd(B2.glm_Y_X),
      B3.Estmr.sd  = sd(B3.glm_Y_S.C),
      B4.Estmr.sd  = sd(B4.glm_Y_S),
      B5.Estmr.sd2 = sd(B5.2x2_adj),
      B5.Estmr.sd  = sd(B5.pba.est),
      B6.Estmr.sd  = sd(B6.pba.est),

      #-------------------------------------------------------------------------
      # Confounding bias (mean and SD across realizations)
      #-------------------------------------------------------------------------

      BC_if.MC.DNE.mean   = mean(BC_if.MC.DNE),    # when MC does not exist
      BC_if.MC.Unadj.mean = mean(BC_if.MC.Unadj),  # when MC exists but unadjusted
      BC_if.MC.DNE.sd     = sd(BC_if.MC.DNE),
      BC_if.MC.Unadj.sd   = sd(BC_if.MC.Unadj),

      #-------------------------------------------------------------------------
      # Misclassification bias (mean and SD across realizations)
      #-------------------------------------------------------------------------

      MC_if.BC.Adj.mean   = mean(MC_if.BC.Adj),    # when confounding is adjusted
      MC_if.BC.Unadj.mean = mean(MC_if.BC.Unadj),  # when confounding is unadjusted
      MC_if.BC.Adj.sd     = sd(MC_if.BC.Adj),
      MC_if.BC.Unadj.sd   = sd(MC_if.BC.Unadj),

      #-------------------------------------------------------------------------
      # QC: Observed intercepts and prevalences
      #-------------------------------------------------------------------------

      obs_intercept.Y.mean = mean(obs_intercept.Y),
      obs_intercept.X.mean = mean(obs_intercept.X),
      obs_Prev.C.mean      = mean(obs_Prev.C),

      #-------------------------------------------------------------------------
      # QC: Observed confounder associations
      #-------------------------------------------------------------------------

      obs_Effect.C_Y.X.mean = mean(obs_Effect.C_Y.X),
      obs_Effect.C_X.mean   = mean(obs_Effect.C_X),
      obs_Effect.C_Y.mean   = mean(obs_Effect.C_Y),
      obs_Effect.C_S.mean   = mean(obs_Effect.C_S),

      #-------------------------------------------------------------------------
      # QC: Observed sensitivity parameters
      #-------------------------------------------------------------------------

      obs_se.X.mean   = mean(obs_se.X),       # mean observed sensitivity
      obs_se.beta.sd  = sd(obs_se.X),         # SD across realizations
      mean.se1.mean   = mean(mean.se1),       # mean of Beta draw means
      median.se1.mean = mean(median.se1),
      min.se1.mean    = mean(min.se1),
      max.se1.mean    = mean(max.se1),
      obs_se.a.mean   = mean(obs_se.a),       # observed alpha parameter
      obs_se.b.mean   = mean(obs_se.b),       # observed beta parameter

      #-------------------------------------------------------------------------
      # QC: Observed specificity parameters
      #-------------------------------------------------------------------------

      obs_sp.X.mean   = mean(obs_sp.X),
      obs_sp.beta.sd  = sd(obs_sp.X),
      mean.sp1.mean   = mean(mean.sp1),
      median.sp1.mean = mean(median.sp1),
      min.sp1.mean    = mean(min.sp1),
      max.sp1.mean    = mean(max.sp1),
      obs_sp.a.mean   = mean(obs_sp.a),
      obs_sp.b.mean   = mean(obs_sp.b)

    ) %>%
    dplyr::ungroup() %>%
    as.data.frame()


  #=============================================================================
  # ALTERNATIVE MSE COMPUTATION (for QC)
  #=============================================================================
  # MSE = Variance + Bias^2
  # This should match the direct computation above (Table 4.2.1 in PDF report)
  #_____________________________________________________________________________

  df.means.reps <- df.means.reps %>%
    dplyr::mutate(
      sim.grps = mean(sim.grps),

      # MSE via variance + bias^2 (should match MSE computed directly)
      B1.Estmr.MSE.vb  = B1.Estmr.sd^2  + B1.Estmr.bias^2,
      B2.Estmr.MSE.vb  = B2.Estmr.sd^2  + B2.Estmr.bias^2,
      B3.Estmr.MSE.vb  = B3.Estmr.sd^2  + B3.Estmr.bias^2,
      B4.Estmr.MSE.vb  = B4.Estmr.sd^2  + B4.Estmr.bias^2,
      B5.Estmr.MSE.vb2 = B5.Estmr.sd2^2 + B5.Estmr.bias2^2,
      B5.Estmr.MSE.vb  = B5.Estmr.sd^2  + B5.Estmr.bias^2,
      B6.Estmr.MSE.vb  = B6.Estmr.sd^2  + B6.Estmr.bias^2,

      # alternative confounding bias computation (should match above)
      BC_if.MC.Unadj.mean.alt = B4.Estmr - B3.Estmr,  # Relative to S
      BC_if.MC.DNE.mean.alt   = B2.Estmr - B1.Estmr   # Relative to X

    ) %>%
    dplyr::ungroup() %>%
    as.data.frame()

  # merge parameter settings back in
  df.means.reps <- merge(pmv, df.means.reps, by = "sim.grps")
  df.means.reps <- df.means.reps %>%
    dplyr::select(dplyr::matches("^set."), dplyr::everything()) %>%
    dplyr::select(
      sim.grps, realizations,
      m.set.PBA.iters, m.obs.PBA.iters, m.prc.PBA.iters, m.rmv.PBA.iters,
      dplyr::everything()
    )


  #=============================================================================
  # SUMMARIZE ON MULTIPLICATIVE SCALE (RR and OR only)
  #=============================================================================
  # For ratio measures, also compute summaries on the exponentiated scale.
  # Uses algebraic mean: mean(exp(x)), not geometric mean: exp(mean(x))
  #_____________________________________________________________________________

  if (perm.mod.vars[, "set.outcome.measure"] != "RD") {

    df.means.exp.reps <- df.reps %>%
      dplyr::summarise(

        sim.grps = mean(sim.grps),

        #-----------------------------------------------------------------------
        # Set parameters on multiplicative scale
        #-----------------------------------------------------------------------

        expset.intercept.X = mean(exp(set.intercept.X)),
        expset.intercept.Y = mean(exp(set.intercept.Y)),
        expset.Effect.C_X  = mean(exp(set.Effect.C_X)),
        expset.Effect.C_Y  = mean(exp(set.Effect.C_Y)),
        expset.Effect.X_Y  = mean(exp(set.Effect.X_Y)),

        #-----------------------------------------------------------------------
        # Mean estimates (multiplicative scale)
        #-----------------------------------------------------------------------
        # Note: These are algebraic means of exponentiated values

        expB1.Estmr  = mean(exp(B1.glm_Y_X.C)),
        expB2.Estmr  = mean(exp(B2.glm_Y_X)),
        expB3.Estmr  = mean(exp(B3.glm_Y_S.C)),
        expB4.Estmr  = mean(exp(B4.glm_Y_S)),
        expB5.Estmr2 = mean(exp(B5.2x2_adj)),
        expB5.Estmr  = mean(exp(B5.pba.est)),
        expB6.Estmr  = mean(exp(B6.pba.est)),

        #-----------------------------------------------------------------------
        # Bias (multiplicative scale)
        #-----------------------------------------------------------------------

        expB1.Estmr.bias  = mean(exp(B1.glm_Y_X.C) - exp(set.Effect.X_Y)),
        expB2.Estmr.bias  = mean(exp(B2.glm_Y_X)   - exp(set.Effect.X_Y)),
        expB3.Estmr.bias  = mean(exp(B3.glm_Y_S.C) - exp(set.Effect.X_Y)),
        expB4.Estmr.bias  = mean(exp(B4.glm_Y_S)   - exp(set.Effect.X_Y)),
        expB5.Estmr.bias2 = mean(exp(B5.2x2_adj)   - exp(set.Effect.X_Y)),
        expB5.Estmr.bias  = mean(exp(B5.pba.est)   - exp(set.Effect.X_Y)),
        expB6.Estmr.bias  = mean(exp(B6.pba.est)   - exp(set.Effect.X_Y)),

        #-----------------------------------------------------------------------
        # Standard deviation (multiplicative scale)
        #-----------------------------------------------------------------------

        expB1.Estmr.sd  = sd(exp(B1.glm_Y_X.C)),
        expB2.Estmr.sd  = sd(exp(B2.glm_Y_X)),
        expB3.Estmr.sd  = sd(exp(B3.glm_Y_S.C)),
        expB4.Estmr.sd  = sd(exp(B4.glm_Y_S)),
        expB5.Estmr.sd2 = sd(exp(B5.2x2_adj)),
        expB5.Estmr.sd  = sd(exp(B5.pba.est)),
        expB6.Estmr.sd  = sd(exp(B6.pba.est)),

        #-----------------------------------------------------------------------
        # Mean 95% CIs (multiplicative scale)
        #-----------------------------------------------------------------------

        expB1.glm.LCI = mean(exp(B1.glm.LCI)),
        expB1.glm.UCI = mean(exp(B1.glm.UCI)),
        expB2.glm.LCI = mean(exp(B2.glm.LCI)),
        expB2.glm.UCI = mean(exp(B2.glm.UCI)),
        expB3.glm.LCI = mean(exp(B3.glm.LCI)),
        expB3.glm.UCI = mean(exp(B3.glm.UCI)),
        expB4.glm.LCI = mean(exp(B4.glm.LCI)),
        expB4.glm.UCI = mean(exp(B4.glm.UCI)),
        expB5.2x2.LCI = mean(exp(B5.2x2.LCI)),
        expB5.2x2.UCI = mean(exp(B5.2x2.UCI)),
        expB5.pba.LCI = mean(exp(B5.pba.LCI)),
        expB5.pba.UCI = mean(exp(B5.pba.UCI)),
        expB6.pba.LCI = mean(exp(B6.pba.LCI)),
        expB6.pba.UCI = mean(exp(B6.pba.UCI)),

        #-----------------------------------------------------------------------
        # Confounding bias (multiplicative scale)
        #-----------------------------------------------------------------------

        expBC_if.MC.DNE.mean   = mean(exp(BC_if.MC.DNE)),
        expBC_if.MC.Unadj.mean = mean(exp(BC_if.MC.Unadj)),
        expBC_if.MC.DNE.sd     = sd(exp(BC_if.MC.DNE)),
        expBC_if.MC.Unadj.sd   = sd(exp(BC_if.MC.Unadj)),

        #-----------------------------------------------------------------------
        # Misclassification bias (multiplicative scale)
        #-----------------------------------------------------------------------
        expMC_if.BC.Adj.mean   = mean(exp(MC_if.BC.Adj)),
        expMC_if.BC.Unadj.mean = mean(exp(MC_if.BC.Unadj)),
        expMC_if.BC.Adj.sd     = sd(exp(MC_if.BC.Adj)),
        expMC_if.BC.Unadj.sd   = sd(exp(MC_if.BC.Unadj)),

        #-----------------------------------------------------------------------
        # Coverage (multiplicative scale)
        #-----------------------------------------------------------------------
        # Note: Coverage should be identical to additive scale since
        # exponentiation is monotonic (if truth is in CI on log scale,
        # exp(truth) is in exp(CI) on multiplicative scale)

        expB1.Estmr.Coverage  = mean(contained(tru = exp(set.Effect.X_Y), lci = exp(B1.glm.LCI), uci = exp(B1.glm.UCI))),
        expB2.Estmr.Coverage  = mean(contained(tru = exp(set.Effect.X_Y), lci = exp(B2.glm.LCI), uci = exp(B2.glm.UCI))),
        expB3.Estmr.Coverage  = mean(contained(tru = exp(set.Effect.X_Y), lci = exp(B3.glm.LCI), uci = exp(B3.glm.UCI))),
        expB4.Estmr.Coverage  = mean(contained(tru = exp(set.Effect.X_Y), lci = exp(B4.glm.LCI), uci = exp(B4.glm.UCI))),
        expB5.Estmr.Coverage2 = mean(contained(tru = exp(set.Effect.X_Y), lci = exp(B5.2x2.LCI), uci = exp(B5.2x2.UCI))),
        expB5.Estmr.Coverage  = mean(contained(tru = exp(set.Effect.X_Y), lci = exp(B5.pba.LCI), uci = exp(B5.pba.UCI))),
        expB6.Estmr.Coverage  = mean(contained(tru = exp(set.Effect.X_Y), lci = exp(B6.pba.LCI), uci = exp(B6.pba.UCI))),

        #-----------------------------------------------------------------------
        # MSE (multiplicative scale)
        #-----------------------------------------------------------------------

        expB1.Estmr.MSE  = mean((exp(B1.glm_Y_X.C) - exp(set.Effect.X_Y))^2),
        expB2.Estmr.MSE  = mean((exp(B2.glm_Y_X)   - exp(set.Effect.X_Y))^2),
        expB3.Estmr.MSE  = mean((exp(B3.glm_Y_S.C) - exp(set.Effect.X_Y))^2),
        expB4.Estmr.MSE  = mean((exp(B4.glm_Y_S)   - exp(set.Effect.X_Y))^2),
        expB5.Estmr.MSE2 = mean((exp(B5.2x2_adj)   - exp(set.Effect.X_Y))^2),
        expB5.Estmr.MSE  = mean((exp(B5.pba.est)   - exp(set.Effect.X_Y))^2),
        expB6.Estmr.MSE  = mean((exp(B6.pba.est)   - exp(set.Effect.X_Y))^2)

      ) %>%
      dplyr::ungroup() %>%
      dplyr::select(dplyr::matches("sim.grps|^exp")) %>%
      as.data.frame()

    # merge multiplicative results with additive results
    df.means.reps <- merge(df.means.exp.reps, df.means.reps, by = "sim.grps") %>%
      dplyr::select(
        dplyr::matches("^set.se|^set.sp|^set.Prev|expset.i|expset.E|PBA.iters$"),
        dplyr::everything()
      ) %>%
      dplyr::select(
        c("sim.grps", "set.outcome.measure", "set.n", "set.r", "set.m"),
        dplyr::everything()
      ) %>%
      dplyr::relocate(dplyr::matches("sd$|CI$"), .after = dplyr::last_col())

  }

  message("05_ function(s) run: PBA.SMRY()")

  return(df.means.reps)

}


message("EXECUTED R.script: 05_PBA_smry_iterations.R")
