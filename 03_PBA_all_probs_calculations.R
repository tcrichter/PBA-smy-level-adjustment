
#===============================================================================
# 03_PBA_all_probs_calculations.R
#
# Computes theoretical (set) and observed probabilities for simulation QC,
# as well as theoretical true effects for each model given the data-generating
# process
#
#===============================================================================
#
# FUNCTIONS IN THIS FILE:
#
#-------------------------------------------------------------------------------
# 1. probs.set()
#-------------------------------------------------------------------------------
#    PURPOSE: Computes theoretical (set) probabilities from input parameters,
#             and theoretical true effects for each model (B1-B4).
#
#    RETURNS: A list with two data frames:
#      $df.theprobs.out  - Data frame of all theoretical probabilities
#                          (marginal, joint, conditional) with columns:
#                          sim.grps, Pr.Type, Probs, Theoretical
#      $df.theo.effects  - Data frame of theoretical true effects for models:
#                          sim.grps, Model (B1-B4), Theo_Add, Theo_Mult
#                          - B1: Causal effect (Y~X+C) = set.Effect.X_Y
#                          - B2: Marginal effect (Y~X) = confounded
#                          - B3: Conditional effect (Y~X*+C) = MC attenuated
#                          - B4: Marginal effect (Y~X*) = confounded + MC
#
#    USAGE:
#      probs_result    <- probs.set(sim.grps, n, measure, Effect.X_Y, ...)
#      df.set.probs    <- probs_result$df.theprobs.out
#      df.theo.effects <- probs_result$df.theo.effects
#
#-------------------------------------------------------------------------------
# 2. probs.obs()
#-------------------------------------------------------------------------------
#    PURPOSE: Computes observed probabilities from simulated data using
#             vectorized table() operations.
#
#    RETURNS: A data frame (df.obsprobs.out) with columns:
#             sim.grps, Pr.Type, Probs, Observed
#
#    USAGE:
#      df.obs.probs <- probs.obs(sim.grps, C, X, S, Y)
#
#-------------------------------------------------------------------------------
# 3. probs.tables()
#-------------------------------------------------------------------------------
#    PURPOSE: Creates formatted kable tables comparing set vs observed
#             probabilities for the PDF report.
#
#    RETURNS: Nothing directly. Exports kable objects to send.to.env:
#             - kbl.margn.probs  : Marginal probabilities table
#             - kbl.joint.probs  : Joint probabilities table
#             - kbl.condt.probs  : Conditional probabilities table
#             - kbl.margn.odds   : Marginal odds table (if measure == "OR")
#             - kbl.joint.odds   : Joint odds table (if measure == "OR")
#             - kbl.condt.odds   : Conditional odds table (if measure == "OR")
#
#    USAGE:
#      probs.tables(obs.pr = df.obs.probs,
#                   set.pr = df.set.probs,
#                   sim.grps = v,
#                   send.to.env = .GlobalEnv,
#                   measure = "OR")
#      # Tables are now available in .GlobalEnv as kbl.margn.probs, etc.
#
#===============================================================================
#
# TYPICAL WORKFLOW IN 00_PBA_execution_multiple.R:
#
#   # 1. Get theoretical probabilities and effects
#   probs_result    <- probs.set(sim.grps = v, n = n, measure = measure, ...)
#   df.set.probs    <- probs_result$df.theprobs.out
#   df.theo.effects <- probs_result$df.theo.effects
#
#   # 2. Get observed probabilities (inside PBA.MAIN or after simulation)
#   df.obs.probs <- probs.obs(sim.grps = v, C = C, X = X, S = S, Y = Y)
#
#   # 3. Create comparison tables for PDF (if prob.checks == 1)
#   probs.tables(obs.pr = df.obs.probs, set.pr = df.set.probs,
#                sim.grps = v, send.to.env = .GlobalEnv, measure = measure)
#
#   # 4. Pass df.theo.effects to PBA.plots() for model-specific true effects
#   PBA.plots(..., df.theo.effects = df.theo.effects, ...)
#
#===============================================================================
#
# NOTES:
#   - trans.efct() and trans.prob() must exist in .GlobalEnv (from 01_PBA_simple_functions.R)
#   - probs.obs() uses vectorized table() for ~10x faster computation
#   - All probabilities derived from single cross-tabulation pass
#
#===============================================================================


#===============================================================================
# Theoretical True Probabilities
#===============================================================================

probs.set <- function(sim.grps,
                      n,
                      measure,
                      Effect.X_Y,
                      Effect.C_Y,
                      Effect.C_X,
                      Prevalence.C,
                      intercept.X,
                      intercept.Y,
                      sensitivity.X,
                      specificity.X,
                      effect.scale
) {

  #-----------------------------------------------------------------------------
  # Setup
  #-----------------------------------------------------------------------------

  if (!exists("fl.width")) {
    fl.width <- function(pcnt) { paste0(6 * pcnt, "in") }
  }

  # transform effects to additive scale if needed
  if (effect.scale == 1) {
    tEffect.X_Y  <- trans.efct(Effect.X_Y) # trans.efct will be in .GlobalEnv from 01_PBA_simple_functions.R
    tEffect.C_Y  <- trans.efct(Effect.C_Y)
    tEffect.C_X  <- trans.efct(Effect.C_X)
    tintercept.X <- trans.efct(intercept.X)
    tintercept.Y <- trans.efct(intercept.Y)
  } else {
    tEffect.X_Y  <- Effect.X_Y
    tEffect.C_Y  <- Effect.C_Y
    tEffect.C_X  <- Effect.C_X
    tintercept.X <- intercept.X
    tintercept.Y <- intercept.Y
  }

  #-----------------------------------------------------------------------------
  # WITHOUT MISCLASSIFICATION
  #-----------------------------------------------------------------------------

  # C: confounder (exogenous) - Marginal
  pr.C1 = Prevalence.C

  # X: exposure (endogenous by C)

  # Conditionals P(X|C)
  pr.X1_C1 = trans.prob(tintercept.X + tEffect.C_X * 1)
  pr.X1_C0 = trans.prob(tintercept.X + tEffect.C_X * 0)
  pr.X0_C1 = 1 - pr.X1_C1
  pr.X0_C0 = 1 - pr.X1_C0

  # Joints P(X,C)
  pr.X1.C1 = pr.X1_C1 * pr.C1
  pr.X1.C0 = pr.X1_C0 * (1 - pr.C1)
  pr.X0.C1 = pr.X0_C1 * pr.C1
  pr.X0.C0 = pr.X0_C0 * (1 - pr.C1)

  # Marginal P(X)
  pr.X1 = pr.X1.C1 + pr.X1.C0

  # Y: outcome (endogenous by C and X)

  # Conditionals P(Y|X,C)
  pr.Y1_X1.C1 = trans.prob(tintercept.Y + tEffect.C_Y * 1 + tEffect.X_Y * 1)
  pr.Y1_X1.C0 = trans.prob(tintercept.Y + tEffect.C_Y * 0 + tEffect.X_Y * 1)
  pr.Y1_X0.C1 = trans.prob(tintercept.Y + tEffect.C_Y * 1 + tEffect.X_Y * 0)
  pr.Y1_X0.C0 = trans.prob(tintercept.Y + tEffect.C_Y * 0 + tEffect.X_Y * 0)
  pr.Y0_X1.C1 = 1 - pr.Y1_X1.C1
  pr.Y0_X1.C0 = 1 - pr.Y1_X1.C0
  pr.Y0_X0.C1 = 1 - pr.Y1_X0.C1
  pr.Y0_X0.C0 = 1 - pr.Y1_X0.C0

  # Joints P(Y,X,C)
  pr.Y1.X1.C1 = pr.Y1_X1.C1 * pr.X1.C1
  pr.Y1.X1.C0 = pr.Y1_X1.C0 * pr.X1.C0
  pr.Y1.X0.C1 = pr.Y1_X0.C1 * pr.X0.C1
  pr.Y1.X0.C0 = pr.Y1_X0.C0 * pr.X0.C0
  pr.Y0.X1.C1 = pr.Y0_X1.C1 * pr.X1.C1
  pr.Y0.X1.C0 = pr.Y0_X1.C0 * pr.X1.C0
  pr.Y0.X0.C1 = pr.Y0_X0.C1 * pr.X0.C1
  pr.Y0.X0.C0 = pr.Y0_X0.C0 * pr.X0.C0

  # Joints P(Y,X)
  pr.Y1.X1 = pr.Y1.X1.C1 + pr.Y1.X1.C0
  pr.Y1.X0 = pr.Y1.X0.C1 + pr.Y1.X0.C0
  pr.Y0.X1 = pr.Y0.X1.C1 + pr.Y0.X1.C0
  pr.Y0.X0 = pr.Y0.X0.C1 + pr.Y0.X0.C0

  # Conditionals P(Y|X)
  pr.Y1_X1 = pr.Y1.X1 / pr.X1
  pr.Y1_X0 = pr.Y1.X0 / (1 - pr.X1)
  pr.Y0_X1 = 1 - pr.Y1_X1
  pr.Y0_X0 = 1 - pr.Y1_X0

  # Joints P(Y,C)
  pr.Y1.C1 = pr.Y1.X1.C1 + pr.Y1.X0.C1
  pr.Y1.C0 = pr.Y1.X1.C0 + pr.Y1.X0.C0
  pr.Y0.C1 = pr.Y0.X1.C1 + pr.Y0.X0.C1
  pr.Y0.C0 = pr.Y0.X1.C0 + pr.Y0.X0.C0

  # Conditionals P(Y|C)
  pr.Y1_C1 = pr.Y1.C1 / pr.C1
  pr.Y1_C0 = pr.Y1.C0 / (1 - pr.C1)
  pr.Y0_C1 = 1 - pr.Y1_C1
  pr.Y0_C0 = 1 - pr.Y1_C0

  # Marginal P(Y)
  pr.Y1 = pr.Y1.C1 + pr.Y1.C0

  #-----------------------------------------------------------------------------
  # WITH MISCLASSIFICATION
  #-----------------------------------------------------------------------------

  # S (X*): misclassified exposure
  se = sensitivity.X
  sp = specificity.X

  # Joints P(S,C) - derived from P(X,C)
  pr.S1.C1 = pr.X1.C1 * se + pr.X0.C1 * (1 - sp)
  pr.S1.C0 = pr.X1.C0 * se + pr.X0.C0 * (1 - sp)
  pr.S0.C1 = pr.X1.C1 * (1 - se) + pr.X0.C1 * sp
  pr.S0.C0 = pr.X1.C0 * (1 - se) + pr.X0.C0 * sp

  # Conditionals P(S|C)
  pr.S1_C1 = pr.S1.C1 / pr.C1
  pr.S1_C0 = pr.S1.C0 / (1 - pr.C1)
  pr.S0_C1 = 1 - pr.S1_C1
  pr.S0_C0 = 1 - pr.S1_C0

  # Joints P(S,X)
  pr.S1.X1 = se * pr.X1
  pr.S1.X0 = (1 - sp) * (1 - pr.X1)
  pr.S0.X1 = (1 - se) * pr.X1
  pr.S0.X0 = sp * (1 - pr.X1)

  # Conditionals P(S|X) - these are just se and sp by definition
  pr.S1_X1 = se
  pr.S1_X0 = 1 - sp
  pr.S0_X1 = 1 - se
  pr.S0_X0 = sp

  # Marginal P(S)
  pr.S1 = se * pr.X1 + (1 - sp) * (1 - pr.X1)

  # Joints P(Y,S)
  pr.Y1.S1 = se * pr.Y1.X1 + (1 - sp) * pr.Y1.X0
  pr.Y1.S0 = (1 - se) * pr.Y1.X1 + sp * pr.Y1.X0
  pr.Y0.S1 = se * pr.Y0.X1 + (1 - sp) * pr.Y0.X0
  pr.Y0.S0 = (1 - se) * pr.Y0.X1 + sp * pr.Y0.X0

  # Conditionals P(Y|S)
  pr.Y1_S1 = pr.Y1.S1 / pr.S1
  pr.Y1_S0 = pr.Y1.S0 / (1 - pr.S1)
  pr.Y0_S1 = pr.Y0.S1 / pr.S1
  pr.Y0_S0 = pr.Y0.S0 / (1 - pr.S1)

  # Joints P(Y,S,C)
  pr.Y1.S1.C1 = se * pr.Y1.X1.C1 + (1 - sp) * pr.Y1.X0.C1
  pr.Y1.S1.C0 = se * pr.Y1.X1.C0 + (1 - sp) * pr.Y1.X0.C0
  pr.Y1.S0.C1 = sp * pr.Y1.X0.C1 + (1 - se) * pr.Y1.X1.C1
  pr.Y1.S0.C0 = sp * pr.Y1.X0.C0 + (1 - se) * pr.Y1.X1.C0
  pr.Y0.S1.C1 = se * pr.Y0.X1.C1 + (1 - sp) * pr.Y0.X0.C1
  pr.Y0.S1.C0 = se * pr.Y0.X1.C0 + (1 - sp) * pr.Y0.X0.C0
  pr.Y0.S0.C1 = sp * pr.Y0.X0.C1 + (1 - se) * pr.Y0.X1.C1
  pr.Y0.S0.C0 = sp * pr.Y0.X0.C0 + (1 - se) * pr.Y0.X1.C0

  # Conditionals P(Y|S,C)
  pr.Y1_S1.C1 = pr.Y1.S1.C1 / pr.S1.C1
  pr.Y1_S1.C0 = pr.Y1.S1.C0 / pr.S1.C0
  pr.Y1_S0.C1 = pr.Y1.S0.C1 / pr.S0.C1
  pr.Y1_S0.C0 = pr.Y1.S0.C0 / pr.S0.C0
  pr.Y0_S1.C1 = 1 - pr.Y1_S1.C1
  pr.Y0_S1.C0 = 1 - pr.Y1_S1.C0
  pr.Y0_S0.C1 = 1 - pr.Y1_S0.C1
  pr.Y0_S0.C0 = 1 - pr.Y1_S0.C0

  #-----------------------------------------------------------------------------
  # THEORETICAL TRUE EFFECTS FOR EACH MODEL
  #-----------------------------------------------------------------------------
  # These are the "set true" effects that each model is estimating, given the DGP.
  # B1 estimates the causal effect; B2-B4 estimate biased quantities by design.

  if (measure == "OR") {
    # B1 (Y~X+C): Causal OR - this is the set effect directly
    theo_B1_mult <- exp(tEffect.X_Y)

    # B2 (Y~X): Marginal OR - confounded by C
    # OR = [P(Y=1|X=1)/P(Y=0|X=1)] / [P(Y=1|X=0)/P(Y=0|X=0)]
    #    = [P(Y=1|X=1) * P(Y=0|X=0)] / [P(Y=1|X=0) * P(Y=0|X=1)]
    theo_B2_mult <- (pr.Y1_X1 * pr.Y0_X0) / (pr.Y1_X0 * pr.Y0_X1)

    # B3 (Y~X*+C): Conditional OR for S given C - misclassification attenuated
    # This is trickier because it's a weighted average across C strata
    # OR_S|C=1 and OR_S|C=0, then pooled (approximately via Mantel-Haenszel or similar)
    # For simplicity, we compute stratum-specific and take weighted average
    OR_S_C1 <- (pr.Y1_S1.C1 * pr.Y0_S0.C1) / (pr.Y1_S0.C1 * pr.Y0_S1.C1)
    OR_S_C0 <- (pr.Y1_S1.C0 * pr.Y0_S0.C0) / (pr.Y1_S0.C0 * pr.Y0_S1.C0)

    # Mantel-Haenszel style weighting (using stratum sizes as weights)
    theo_B3_mult <- (OR_S_C1 * pr.C1 + OR_S_C0 * (1 - pr.C1))

    # B4 (Y~X*): Marginal OR for S - confounded + misclassified
    theo_B4_mult <- (pr.Y1_S1 * pr.Y0_S0) / (pr.Y1_S0 * pr.Y0_S1)

    # On additive (log) scale
    theo_B1_add <- log(theo_B1_mult)
    theo_B2_add <- log(theo_B2_mult)
    theo_B3_add <- log(theo_B3_mult)
    theo_B4_add <- log(theo_B4_mult)

  } else if (measure == "RR") {

    # B1 (Y~X+C): Causal RR
    theo_B1_mult <- exp(tEffect.X_Y)

    # B2 (Y~X): Marginal RR - confounded
    theo_B2_mult <- pr.Y1_X1 / pr.Y1_X0

    # B3 (Y~X*+C): Conditional RR for S given C
    RR_S_C1 <- pr.Y1_S1.C1 / pr.Y1_S0.C1
    RR_S_C0 <- pr.Y1_S1.C0 / pr.Y1_S0.C0
    theo_B3_mult <- (RR_S_C1 * pr.C1 + RR_S_C0 * (1 - pr.C1))

    # B4 (Y~X*): Marginal RR for S
    theo_B4_mult <- pr.Y1_S1 / pr.Y1_S0

    # On additive (log) scale
    theo_B1_add <- log(theo_B1_mult)
    theo_B2_add <- log(theo_B2_mult)
    theo_B3_add <- log(theo_B3_mult)
    theo_B4_add <- log(theo_B4_mult)

  } else if (measure == "RD") {

    # B1 (Y~X+C): Causal RD
    theo_B1_add <- tEffect.X_Y

    # B2 (Y~X): Marginal RD - confounded
    theo_B2_add <- pr.Y1_X1 - pr.Y1_X0

    # B3 (Y~X*+C): Conditional RD for S given C
    RD_S_C1 <- pr.Y1_S1.C1 - pr.Y1_S0.C1
    RD_S_C0 <- pr.Y1_S1.C0 - pr.Y1_S0.C0
    theo_B3_add <- (RD_S_C1 * pr.C1 + RD_S_C0 * (1 - pr.C1))

    # B4 (Y~X*): Marginal RD for S
    theo_B4_add <- pr.Y1_S1 - pr.Y1_S0

    # no multiplicative scale for RD
    theo_B1_mult <- NA
    theo_B2_mult <- NA
    theo_B3_mult <- NA
    theo_B4_mult <- NA
  }

  # create data frame of theoretical effects
  df.theo.effects <- data.frame(
    sim.grps   = sim.grps,
    Model      = c("B1", "B2", "B3", "B4"),
    Theo_Add   = c(theo_B1_add,  theo_B2_add,  theo_B3_add,  theo_B4_add),
    Theo_Mult  = c(theo_B1_mult, theo_B2_mult, theo_B3_mult, theo_B4_mult)
  )

  #-----------------------------------------------------------------------------
  # FINALIZE OUTPUT DATAFRAME
  #-----------------------------------------------------------------------------

  # collect all probabilities by type
  objs     <- ls(pattern = "^pr\\.")
  cond.nms <- objs[grep("_", objs)]
  mrgn.nms <- objs[stringr::str_count(objs, "\\.") == 1 & !objs %in% cond.nms]
  jnts.nms <- objs[!objs %in% c(cond.nms, mrgn.nms)]

  # Marginal
  df.theory.pr.margin <- data.frame(pr.C1, pr.X1, pr.S1, pr.Y1)

  # Joint
  df.theory.pr.joints <- data.frame(mget(jnts.nms)) %>%
    select(c(
      grep("pr.X[0-1].C[0-1]", jnts.nms, value = T),
      grep("pr.Y[0-1].C[0-1]", jnts.nms, value = T),
      grep("pr.Y[0-1].X[0-1]", jnts.nms, value = T),
      grep("pr.Y[0-1].X[0-1].C[0-1]", jnts.nms, value = T),
      grep("pr.S[0-1].X[0-1]", jnts.nms, value = T),
      grep("pr.S[0-1].C[0-1]", jnts.nms, value = T),
      grep("pr.Y[0-1].S[0-1]", jnts.nms, value = T),
      grep("pr.Y[0-1].S[0-1].C[0-1]", jnts.nms, value = T)
    ))

  # Conditional
  df.theory.pr.condts <- data.frame(mget(cond.nms)) %>%
    select(c(
      grep("pr.X[0-1]_C[0-1]", cond.nms, value = T),
      grep("pr.Y[0-1]_C[0-1]", cond.nms, value = T),
      grep("pr.Y[0-1]_X[0-1]", cond.nms, value = T),
      grep("pr.Y[0-1]_X[0-1].C[0-1]", cond.nms, value = T),
      grep("pr.S[0-1]_X[0-1]", cond.nms, value = T),
      grep("pr.S[0-1]_C[0-1]", cond.nms, value = T),
      grep("pr.Y[0-1]_S[0-1]", cond.nms, value = T),
      grep("pr.Y[0-1]_S[0-1].C[0-1]", cond.nms, value = T)
    ))

  # Combine
  df.theory.binded <- cbind.data.frame(
    df.theory.pr.margin,
    df.theory.pr.joints,
    df.theory.pr.condts
  )

  df.theprobs.out <- data.frame(
    sim.grps    = rep(sim.grps, ncol(df.theory.binded)),
    Pr.Type     = c(rep("Marginal", ncol(df.theory.pr.margin)),
                    rep("Joint", ncol(df.theory.pr.joints)),
                    rep("Conditional", ncol(df.theory.pr.condts))),
    Probs       = colnames(df.theory.binded),
    Theoretical = as.numeric(t(df.theory.binded))
  )

  rownames(df.theprobs.out) <- NULL

  return(
    list(df.theprobs.out = df.theprobs.out,
         df.theo.effects = df.theo.effects )
  )

} # end of probs.set


#===============================================================================
# Observed True Probabilities
#
# 1. Compute full cross-tabulation once using table()
# 2. Derive all marginals, joints, and conditionals from counts
#===============================================================================

probs.obs <- function(dta, sim.grps) {

  n <- nrow(dta)

  #-----------------------------------------------------------------------------
  # Compute all cross-tabulations in one pass
  # Convert to factors first to ensure all levels exist
  #-----------------------------------------------------------------------------

  dta$C <- factor(dta$C, levels = c(0, 1))
  dta$X <- factor(dta$X, levels = c(0, 1))
  dta$S <- factor(dta$S, levels = c(0, 1))
  dta$Y <- factor(dta$Y, levels = c(0, 1))

  # Full 3-way tables (as arrays)
  tbl_CXY <- table(C = dta$C, X = dta$X, Y = dta$Y) # for C, X, Y
  tbl_CSY <- table(C = dta$C, S = dta$S, Y = dta$Y) # for C, S, Y
  tbl_SX  <- table(S = dta$S, X = dta$X)            # for S, X (to get se/sp)

  #-----------------------------------------------------------------------------
  # Helper function to safely extract from table (handles missing combinations)
  #-----------------------------------------------------------------------------

  safe_extract <- function(tbl, ...) {
    idx <- list(...)
    # convert indices to character for named access
    idx <- lapply(idx, as.character)
    tryCatch(
      tbl[idx[[1]], idx[[2]], if(length(idx) > 2) idx[[3]] else TRUE],
      error = function(e) 0
    )
  }

  # proportions
  prop_CXY <- prop.table(tbl_CXY)
  prop_CSY <- prop.table(tbl_CSY)
  prop_SX  <- prop.table(tbl_SX)

  #-----------------------------------------------------------------------------
  # MARGINALS - sum over appropriate dimensions
  #-----------------------------------------------------------------------------

  # P(C), P(X), P(S), P(Y)
  pr.C1 <- sum(prop_CXY["1", , ])
  pr.X1 <- sum(prop_CXY[, "1", ])
  pr.S1 <- sum(prop_CSY[, "1", ])
  pr.Y1 <- sum(prop_CXY[, , "1"])

  df.obsrvd.pr.margin <- data.frame(
    pr.C1 = pr.C1,
    pr.X1 = pr.X1,
    pr.S1 = pr.S1,
    pr.Y1 = pr.Y1
  )

  #-----------------------------------------------------------------------------
  # JOINTS - extract from proportional tables
  #-----------------------------------------------------------------------------

  # 2-way marginals from 3-way table
  prop_CX <- margin.table(prop_CXY, c(1, 2))  # P(C,X)
  prop_CY <- margin.table(prop_CXY, c(1, 3))  # P(C,Y)
  prop_XY <- margin.table(prop_CXY, c(2, 3))  # P(X,Y)
  prop_CS <- margin.table(prop_CSY, c(1, 2))  # P(C,S)
  prop_SY <- margin.table(prop_CSY, c(2, 3))  # P(S,Y)

  df.obsrvd.pr.joints <- data.frame(

    # P(X,C)
    pr.X0.C0 = prop_CX["0", "0"],
    pr.X0.C1 = prop_CX["1", "0"],
    pr.X1.C0 = prop_CX["0", "1"],
    pr.X1.C1 = prop_CX["1", "1"],

    # P(Y,C)
    pr.Y0.C0 = prop_CY["0", "0"],
    pr.Y0.C1 = prop_CY["1", "0"],
    pr.Y1.C0 = prop_CY["0", "1"],
    pr.Y1.C1 = prop_CY["1", "1"],

    # P(Y,X)
    pr.Y0.X0 = prop_XY["0", "0"],
    pr.Y0.X1 = prop_XY["1", "0"],
    pr.Y1.X0 = prop_XY["0", "1"],
    pr.Y1.X1 = prop_XY["1", "1"],

    # P(Y,X,C) - from full 3-way table
    pr.Y0.X0.C0 = prop_CXY["0", "0", "0"],
    pr.Y0.X0.C1 = prop_CXY["1", "0", "0"],
    pr.Y0.X1.C0 = prop_CXY["0", "1", "0"],
    pr.Y0.X1.C1 = prop_CXY["1", "1", "0"],
    pr.Y1.X0.C0 = prop_CXY["0", "0", "1"],
    pr.Y1.X0.C1 = prop_CXY["1", "0", "1"],
    pr.Y1.X1.C0 = prop_CXY["0", "1", "1"],
    pr.Y1.X1.C1 = prop_CXY["1", "1", "1"],

    # P(S,X)
    pr.S0.X0 = prop_SX["0", "0"],
    pr.S0.X1 = prop_SX["0", "1"],
    pr.S1.X0 = prop_SX["1", "0"],
    pr.S1.X1 = prop_SX["1", "1"],

    # P(S,C)
    pr.S0.C0 = prop_CS["0", "0"],
    pr.S0.C1 = prop_CS["1", "0"],
    pr.S1.C0 = prop_CS["0", "1"],
    pr.S1.C1 = prop_CS["1", "1"],

    # P(Y,S)
    pr.Y0.S0 = prop_SY["0", "0"],
    pr.Y0.S1 = prop_SY["1", "0"],
    pr.Y1.S0 = prop_SY["0", "1"],
    pr.Y1.S1 = prop_SY["1", "1"],

    # P(Y,S,C) - from full 3-way table
    pr.Y0.S0.C0 = prop_CSY["0", "0", "0"],
    pr.Y0.S0.C1 = prop_CSY["1", "0", "0"],
    pr.Y0.S1.C0 = prop_CSY["0", "1", "0"],
    pr.Y0.S1.C1 = prop_CSY["1", "1", "0"],
    pr.Y1.S0.C0 = prop_CSY["0", "0", "1"],
    pr.Y1.S0.C1 = prop_CSY["1", "0", "1"],
    pr.Y1.S1.C0 = prop_CSY["0", "1", "1"],
    pr.Y1.S1.C1 = prop_CSY["1", "1", "1"]
  )

  #-----------------------------------------------------------------------------
  # CONDITIONALS - compute from joints and marginals
  #-----------------------------------------------------------------------------

  # Get counts for denominators
  n_C0 <- sum(dta$C == 0)
  n_C1 <- sum(dta$C == 1)
  n_X0 <- sum(dta$X == 0)
  n_X1 <- sum(dta$X == 1)
  n_S0 <- sum(dta$S == 0)
  n_S1 <- sum(dta$S == 1)

  # Counts for 2-way conditioning
  cnt_CX <- table(C = dta$C, X = dta$X)
  cnt_CS <- table(C = dta$C, S = dta$S)

  df.obsrvd.pr.condts <- data.frame(

    # P(X|C)
    pr.X0_C0 = sum(dta$X == 0 & dta$C == 0) / n_C0,
    pr.X0_C1 = sum(dta$X == 0 & dta$C == 1) / n_C1,
    pr.X1_C0 = sum(dta$X == 1 & dta$C == 0) / n_C0,
    pr.X1_C1 = sum(dta$X == 1 & dta$C == 1) / n_C1,

    # P(Y|C)
    pr.Y0_C0 = sum(dta$Y == 0 & dta$C == 0) / n_C0,
    pr.Y0_C1 = sum(dta$Y == 0 & dta$C == 1) / n_C1,
    pr.Y1_C0 = sum(dta$Y == 1 & dta$C == 0) / n_C0,
    pr.Y1_C1 = sum(dta$Y == 1 & dta$C == 1) / n_C1,

    # P(Y|X)
    pr.Y0_X0 = sum(dta$Y == 0 & dta$X == 0) / n_X0,
    pr.Y0_X1 = sum(dta$Y == 0 & dta$X == 1) / n_X1,
    pr.Y1_X0 = sum(dta$Y == 1 & dta$X == 0) / n_X0,
    pr.Y1_X1 = sum(dta$Y == 1 & dta$X == 1) / n_X1,

    # P(Y|X,C) - need 2-way denominators
    pr.Y0_X0.C0 = tbl_CXY["0", "0", "0"] / cnt_CX["0", "0"],
    pr.Y0_X0.C1 = tbl_CXY["1", "0", "0"] / cnt_CX["1", "0"],
    pr.Y0_X1.C0 = tbl_CXY["0", "1", "0"] / cnt_CX["0", "1"],
    pr.Y0_X1.C1 = tbl_CXY["1", "1", "0"] / cnt_CX["1", "1"],
    pr.Y1_X0.C0 = tbl_CXY["0", "0", "1"] / cnt_CX["0", "0"],
    pr.Y1_X0.C1 = tbl_CXY["1", "0", "1"] / cnt_CX["1", "0"],
    pr.Y1_X1.C0 = tbl_CXY["0", "1", "1"] / cnt_CX["0", "1"],
    pr.Y1_X1.C1 = tbl_CXY["1", "1", "1"] / cnt_CX["1", "1"],

    # P(S|X) - sensitivity and specificity
    pr.S0_X0 = tbl_SX["0", "0"] / n_X0,
    pr.S0_X1 = tbl_SX["0", "1"] / n_X1,
    pr.S1_X0 = tbl_SX["1", "0"] / n_X0,
    pr.S1_X1 = tbl_SX["1", "1"] / n_X1,

    # P(S|C)
    pr.S0_C0 = sum(dta$S == 0 & dta$C == 0) / n_C0,
    pr.S0_C1 = sum(dta$S == 0 & dta$C == 1) / n_C1,
    pr.S1_C0 = sum(dta$S == 1 & dta$C == 0) / n_C0,
    pr.S1_C1 = sum(dta$S == 1 & dta$C == 1) / n_C1,

    # P(Y|S)
    pr.Y0_S0 = sum(dta$Y == 0 & dta$S == 0) / n_S0,
    pr.Y0_S1 = sum(dta$Y == 0 & dta$S == 1) / n_S1,
    pr.Y1_S0 = sum(dta$Y == 1 & dta$S == 0) / n_S0,
    pr.Y1_S1 = sum(dta$Y == 1 & dta$S == 1) / n_S1,

    # P(Y|S,C)
    pr.Y0_S0.C0 = tbl_CSY["0", "0", "0"] / cnt_CS["0", "0"],
    pr.Y0_S0.C1 = tbl_CSY["1", "0", "0"] / cnt_CS["1", "0"],
    pr.Y0_S1.C0 = tbl_CSY["0", "1", "0"] / cnt_CS["0", "1"],
    pr.Y0_S1.C1 = tbl_CSY["1", "1", "0"] / cnt_CS["1", "1"],
    pr.Y1_S0.C0 = tbl_CSY["0", "0", "1"] / cnt_CS["0", "0"],
    pr.Y1_S0.C1 = tbl_CSY["1", "0", "1"] / cnt_CS["1", "0"],
    pr.Y1_S1.C0 = tbl_CSY["0", "1", "1"] / cnt_CS["0", "1"],
    pr.Y1_S1.C1 = tbl_CSY["1", "1", "1"] / cnt_CS["1", "1"]
  )

  #-----------------------------------------------------------------------------
  # Reorder columns to match theoretical df order
  #-----------------------------------------------------------------------------

  js <- sort(names(df.obsrvd.pr.joints))

  df.obsrvd.pr.joints <- df.obsrvd.pr.joints %>%
    select(c(
      grep("pr.X[0-1].C[0-1]", js, value = T),
      grep("pr.Y[0-1].C[0-1]", js, value = T),
      grep("pr.Y[0-1].X[0-1]", js, value = T),
      grep("pr.Y[0-1].X[0-1].C[0-1]", js, value = T),
      grep("pr.S[0-1].X[0-1]", js, value = T),
      grep("pr.S[0-1].C[0-1]", js, value = T),
      grep("pr.Y[0-1].S[0-1]", js, value = T),
      grep("pr.Y[0-1].S[0-1].C[0-1]", js, value = T)
    ))

  cs <- sort(names(df.obsrvd.pr.condts))
  df.obsrvd.pr.condts <- df.obsrvd.pr.condts %>%
    select(c(
      grep("pr.X[0-1]_C[0-1]", cs, value = T),
      grep("pr.Y[0-1]_C[0-1]", cs, value = T),
      grep("pr.Y[0-1]_X[0-1]", cs, value = T),
      grep("pr.Y[0-1]_X[0-1].C[0-1]", cs, value = T),
      grep("pr.S[0-1]_X[0-1]", cs, value = T),
      grep("pr.S[0-1]_C[0-1]", cs, value = T),
      grep("pr.Y[0-1]_S[0-1]", cs, value = T),
      grep("pr.Y[0-1]_S[0-1].C[0-1]", cs, value = T)
    ))

  #-----------------------------------------------------------------------------
  # Combine and output
  #-----------------------------------------------------------------------------

  df.obsrvd.binded <- cbind.data.frame(
    df.obsrvd.pr.margin,
    df.obsrvd.pr.joints,
    df.obsrvd.pr.condts
  )

  df.obsprobs.out <- data.frame(
    sim.grps = rep(sim.grps, ncol(df.obsrvd.binded)),
    Pr.Type  = c(rep("Marginal", ncol(df.obsrvd.pr.margin)),
                 rep("Joint", ncol(df.obsrvd.pr.joints)),
                 rep("Conditional", ncol(df.obsrvd.pr.condts))),
    Probs    = colnames(df.obsrvd.binded),
    Observed = as.numeric(t(df.obsrvd.binded))
  )

  rownames(df.obsprobs.out) <- NULL

  return(df.obsprobs.out)

} # end of probs.obs


#===============================================================================
# KABLES FOR PDF
#===============================================================================

probs.tables <- function(obs.pr, set.pr, sim.grps, send.to.env, measure) {

  suppressMessages(library(kableExtra))

  #-----------------------------------------------------------------------------
  # Merge theoretical and observed
  #-----------------------------------------------------------------------------

  df.allbinded <- merge(set.pr, obs.pr, by = c("sim.grps", "Pr.Type", "Probs")) %>%
    mutate(
      absdiff = Theoretical - Observed,
      prcdiff = 100 * abs(absdiff) / Theoretical
    )

  df.allbinded$misclas <- grepl("S", df.allbinded$Probs)
  df.allprobs <- df.allbinded
  rownames(df.allprobs) <- NULL

  #-----------------------------------------------------------------------------
  # Helper: Create kable for a probability type
  #-----------------------------------------------------------------------------

  kbl.probs <- function(dfp, cptn, type, ftnote, n, sim.grps, msr) {

    dfp <- dfp %>%
      dplyr::filter(sim.grps == .env$sim.grps) %>%
      select(-c(sim.grps))

    # MARGINALS
    if (type == "Marginal") {
      tbl.out <- cbind.data.frame(
        dfp[dfp$misclas == 0 & dfp$Pr.Type == type, ],
        rbind(rep(NA, 7),
              dfp[dfp$misclas == 1 & dfp$Pr.Type == type, ],
              rep(NA, 7))
      )
      tbl.out  <- tbl.out[, !names(tbl.out) %in% c("Pr.Type", "misclas")]
      fnt.size <- 6
      ltex.ops <- c("hold_position", "striped", "scale_up")
    }

    # JOINTS
    if (type == "Joint") {
      tbl.out <- cbind.data.frame(
        rbind.data.frame(
          dfp %>% filter(Pr.Type == "Joint" & Probs %in% grep("pr.X[0-1].C[0-1]", dfp$Probs, value = T)),
          dfp %>% filter(Pr.Type == "Joint" & Probs %in% grep("pr.Y[0-1].C[0-1]", dfp$Probs, value = T)),
          dfp %>% filter(Pr.Type == "Joint" & Probs %in% grep("pr.Y[0-1].X[0-1]", grep("C", dfp$Probs, invert = T, value = T), value = T)),
          data.frame(matrix(NA, ncol = 7, nrow = 4)) %>% setNames(names(dfp)),
          dfp %>% filter(Pr.Type == "Joint" & Probs %in% grep("pr.Y[0-1].X[0-1].C[0-1]", dfp$Probs, value = T))
        ),
        rbind.data.frame(
          dfp %>% filter(Pr.Type == "Joint" & Probs %in% grep("pr.S[0-1].C[0-1]", dfp$Probs, value = T)),
          data.frame(matrix(NA, ncol = 7, nrow = 4)) %>% setNames(names(dfp)),
          dfp %>% filter(Pr.Type == "Joint" & Probs %in% grep("pr.Y[0-1].S[0-1]", grep("C", dfp$Probs, invert = T, value = T), value = T)),
          dfp %>% filter(Pr.Type == "Joint" & Probs %in% grep("pr.S[0-1].X[0-1]", dfp$Probs, value = T)),
          dfp %>% filter(Pr.Type == "Joint" & Probs %in% grep("pr.Y[0-1].S[0-1].C[0-1]", dfp$Probs, value = T))
        )
      )
      fnt.size <- 6
      ltex.ops <- c("hold_position", "striped", "scale_up")
      tbl.out  <- tbl.out[, !names(tbl.out) %in% c("sim.grps", "Pr.Type", "misclas")]
    }

    # CONDITIONALS
    if (type == "Conditional") {
      tbl.out <- cbind.data.frame(
        rbind.data.frame(
          dfp %>% filter(Pr.Type == "Conditional" & Probs %in% grep("pr.X[0-1]_C[0-1]", dfp$Probs, value = T)),
          dfp %>% filter(Pr.Type == "Conditional" & Probs %in% grep("pr.Y[0-1]_C[0-1]", dfp$Probs, value = T)),
          dfp %>% filter(Pr.Type == "Conditional" & Probs %in% grep("pr.Y[0-1]_X[0-1]", grep("C", dfp$Probs, invert = T, value = T), value = T)),
          data.frame(matrix(NA, ncol = 7, nrow = 4)) %>% setNames(names(dfp)),
          dfp %>% filter(Pr.Type == "Conditional" & Probs %in% grep("pr.Y[0-1]_X[0-1].C[0-1]", dfp$Probs, value = T))
        ),
        rbind.data.frame(
          dfp %>% filter(Pr.Type == "Conditional" & Probs %in% grep("pr.S[0-1]_C[0-1]", dfp$Probs, value = T)),
          data.frame(matrix(NA, ncol = 7, nrow = 4)) %>% setNames(names(dfp)),
          dfp %>% filter(Pr.Type == "Conditional" & Probs %in% grep("pr.Y[0-1]_S[0-1]", grep("C", dfp$Probs, invert = T, value = T), value = T)),
          dfp %>% filter(Pr.Type == "Conditional" & Probs %in% grep("pr.S[0-1]_X[0-1]", dfp$Probs, value = T)),
          dfp %>% filter(Pr.Type == "Conditional" & Probs %in% grep("pr.Y[0-1]_S[0-1].C[0-1]", dfp$Probs, value = T))
        )
      )
      fnt.size <- 6
      ltex.ops <- c("hold_position", "striped", "scale_up")
      tbl.out  <- tbl.out[, !names(tbl.out) %in% c("sim.grps", "Pr.Type", "misclas")]
    }

    # format probability labels
    lbl <- ifelse(identical(msr, "OR"), "$Odds(", "$P(")
    for (i in c("Probs", "Probs.1")) {
      tbl.out[, i] <- sub(tbl.out[, i], pattern = "pr.", replacement = lbl, fixed = T)
      tbl.out[, i] <- sub(tbl.out[, i], pattern = "_", replacement = "|", fixed = T)
      tbl.out[, i] <- gsub(tbl.out[, i], pattern = ".", replacement = ",", fixed = T)
      tbl.out[, i] <- gsub(tbl.out[, i], pattern = "1", replacement = "=1", fixed = T)
      tbl.out[, i] <- gsub(tbl.out[, i], pattern = "0", replacement = "=0", fixed = T)
      tbl.out[, i] <- gsub(tbl.out[, i], pattern = "S", replacement = "X^*", fixed = T)
      tbl.out[, i] <- ifelse(!is.na(tbl.out[, i]), paste0(tbl.out[, i], ")$"), NA)
    }

    dfp2 <- tbl.out %>% mutate(
      diffYM = ifelse(!is.na(absdiff),   paste0(sprintf("%.4f", absdiff),   " (", sprintf("%.4f", prcdiff),   ")"), NA),
      diffNM = ifelse(!is.na(absdiff.1), paste0(sprintf("%.4f", absdiff.1), " (", sprintf("%.4f", prcdiff.1), ")"), NA)
    ) %>% relocate(diffYM, .after = "Observed")

    kbl.out.cnames <- rep(c("Probabilities", "Set", "Obs", "difference (\\%)"), 2)

    if (identical(msr, "OR")) {
      if ("Pr.Type" %in% names(dfp2)) {
        dfp2 <- dfp2 %>% rename(Odds.Type = "Pr.Type", Odds = "Probs")
      }
      kbl.out.cnames <- rep(c("Odds", "Set", "Obs", "difference (\\%)"), 2)
    }

    # create kable
    kbl.out <- knitr::kable(
      dfp2[, grep("^absdiff|^prcdiff", names(dfp2), value = T, invert = T)],
      format      = "latex",
      booktabs    = T,
      escape      = F,
      align       = "lccrlccr",
      linesep     = c("", "", "", "\\addlinespace"),
      digits      = 4,
      row.names   = F,
      col.names   = kbl.out.cnames,
      format.args = list(big.mark = ",", scientific = FALSE)
    ) %>%
      add_header_above(c("No Misclassification" = 4, "Misclassification" = 4), bold = T) %>%
      kableExtra::kable_styling(
        font_size     = fnt.size,
        html_font     = NULL,
        position      = "center",
        latex_options = ltex.ops,
        stripe_index  = seq(from = 2, to = nrow(dfp2), by = 2)
      ) %>%
      kableExtra::footnote(
        general          = ftnote,
        threeparttable   = TRUE,
        escape           = FALSE,
        fixed_small_size = TRUE
      )

    return(kbl.out)

  } # end kbl.probs


  #-----------------------------------------------------------------------------
  # Footnotes for probability/odds tables
  #-----------------------------------------------------------------------------

  # define a smaller font for these footnotes
  ftnote.small <- "\\\\fontsize{6pt}{8pt}\\\\selectfont"

  # Marginal footnotes
  margn.ftnote <- c(
    paste0(ftnote.small, " Marginal probabilities are unconditional on other variables."),
    paste0(ftnote.small, " $P(X^*=1) = P(X^*=1|X=1) \\\\cdot P(X=1) + P(X^*=1|X=0) \\\\cdot P(X=0) = Se_X \\\\cdot P(X=1) + (1-Sp_X) \\\\cdot P(X=0)$.")
  )

  # Joint footnotes
  joint.ftnote <- c(
    paste0(ftnote.small, " Joint probabilities represent $P(A \\\\cap B)$, the probability of both events occurring."),
    paste0(ftnote.small, " For example, $P(X^*=1, X=1) = P(X^*=1|X=1) \\\\cdot P(X=1) = Se_X \\\\cdot P(X=1)$.")
  )

  # Conditional footnotes
  condt.ftnote <- c(
    paste0(ftnote.small, " $P(X^*=1|X=1)$ is the sensitivity or the true positive proportion."),
    paste0(ftnote.small, " $P(X^*=0|X=1)$ is the false negative proportion, or type 1 error ($1-Se_X$)."),
    paste0(ftnote.small, " $P(X^*=0|X=0)$ is the specificity or the true negative proportion."),
    paste0(ftnote.small, " $P(X^*=1|X=0)$ is the false positive proportion, or type 2 error ($1-Sp_X$).")
  )

  # Odds-specific footnotes (for OR measure)
  margn.odds.ftnote <- c(
    paste0(ftnote.small, " Marginal odds are computed as $\\\\frac{P}{1-P}$ from the corresponding marginal probabilities."),
    paste0(ftnote.small, " For example, $Odds(X^*=1) = \\\\frac{P(X^*=1)}{1-P(X^*=1)}$.")
  )

  joint.odds.ftnote <- c(
    paste0(ftnote.small, " Joint odds are computed as $\\\\frac{P}{1-P}$ from the corresponding joint probabilities."),
    paste0(ftnote.small, " Note: Joint odds have limited interpretability; joint probabilities (Table 5.3.2) may be more informative.")
  )

  condt.odds.ftnote <- c(
    paste0(ftnote.small, " $Odds(X^*=1|X=1) = \\\\frac{Se_X}{1-Se_X}$, the odds of a true positive."),
    paste0(ftnote.small, " $Odds(X^*=0|X=1) = \\\\frac{1-Se_X}{Se_X}$, the odds of a false negative."),
    paste0(ftnote.small, " $Odds(X^*=0|X=0) = \\\\frac{Sp_X}{1-Sp_X}$, the odds of a true negative."),
    paste0(ftnote.small, " $Odds(X^*=1|X=0) = \\\\frac{1-Sp_X}{Sp_X}$, the odds of a false positive.")
  )

  #-----------------------------------------------------------------------------
  # Generate tables
  #-----------------------------------------------------------------------------

  ttle <- paste0(" set versus observed ",ifelse(identical(measure, "OR"), "odds", "probabilities")," across misclassification status")

  invisible(
    list2env(
      envir = send.to.env,
      x = list(
        kbl.margn.probs = kbl.probs(dfp = df.allprobs, n = n, type = "Marginal",   cptn = paste0("Table 2.1.", type, ttle),ftnote = margn.ftnote, sim.grps = sim.grps, msr = NA),
        kbl.joint.probs = kbl.probs(dfp = df.allprobs, n = n, type = "Joint",      cptn = paste0("Table 2.2.", type, ttle),ftnote = joint.ftnote, sim.grps = sim.grps, msr = NA),
        kbl.condt.probs = kbl.probs(dfp = df.allprobs, n = n, type = "Conditional",cptn = paste0("Table 2.3.", type, ttle),ftnote = condt.ftnote, sim.grps = sim.grps, msr = NA)
      )
    )
  )

  # odds tables for OR measure
  if (identical(measure, "OR")) {
    df.allodds <- df.allprobs %>%
      mutate(
        Theoretical = Theoretical / (1 - Theoretical),
        Observed    = Observed / (1 - Observed)
      ) %>%
      mutate(
        absdiff = Theoretical - Observed,
        prcdiff = 100 * abs(absdiff) / Theoretical
      )

    invisible(
      list2env(
        envir = send.to.env,
        x = list(
          kbl.margn.odds = kbl.probs(dfp = df.allodds, n = n, type = "Marginal",   cptn = paste0("Table 2.1.", type, ttle),ftnote = margn.odds.ftnote, sim.grps = sim.grps, msr = "OR"),
          kbl.joint.odds = kbl.probs(dfp = df.allodds, n = n, type = "Joint",      cptn = paste0("Table 2.2.", type, ttle),ftnote = joint.odds.ftnote, sim.grps = sim.grps, msr = "OR"),
          kbl.condt.odds = kbl.probs(dfp = df.allodds, n = n, type = "Conditional",cptn = paste0("Table 2.3.", type, ttle),ftnote = condt.odds.ftnote, sim.grps = sim.grps, msr = "OR")
        )
      )
    )
  }

} # end of probs.tables


message("EXECUTED R.script: 03_PBA_all_probs_calculations.R")
