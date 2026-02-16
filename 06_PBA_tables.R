
#===============================================================================
# 06_PBA_Tables.R
#
# Tables and Figures after running the Main function
#   - centralized variable extraction at top of function
#   - reusable helper functions
#   - dynamic interpretation text for bias decomposition
#===============================================================================

PBA.tables <- function(measure,
                       df.all.realizations,
                       df.smy.realizations,
                       df.PBA.impossibles,
                       df.PBA.parameters,
                       df.observed.probs,
                       effect.scale,
                       prob.checks,
                       seed.chosen,
                       MisclasType = 1,
                       xlsx.outpath,
                       rprt.outpath,
                       file.index.n,
                       send.to.env
) {

################################################################################
#
# SETUP: Libraries, options, and helper functions
#
################################################################################

  suppressMessages(library(kableExtra))
  # options(dplyr.summarise.inform = FALSE)

  #-----------------------------------------------------------------------------
  # Helper functions
  #-----------------------------------------------------------------------------

  # rounding and formatting
  rnd.txt <- function(f, v, d) { sprintf(fmt = f, round(x = v, digits = d)) }
  tf1 <- function(r, v) { sprintf(paste0("%.", r, "f"), v) }
  tf2 <- function(x) { format(x, big.mark = ",", scientific = FALSE) }
  fmt.prnt <- function(v) { format(v, big.mark = ",", scientific = FALSE) }

  # column width helper (for 6.5in text width with 1in margins on 8.5in page)
  fl.width <- function(p, i = 6.5) { paste0(p * i, "in") }

  # Standard font size for footnotes
  fontsmall <- c("\\\\fontsize{7pt}{11pt}\\\\selectfont")

  # Standard rounding digits
  tr1 <- 3

  #-----------------------------------------------------------------------------
  # Measure-specific settings
  #-----------------------------------------------------------------------------

  r.var <- "$Y$"
  if (measure == "RD") {
    r.var2 <- expression("$\\Pr(Y)$")
    measure2 <- "RD"
    mrgn.msr.efct <- function(x) { mean(x) }
  }
  if (measure == "RR") {
    r.var2 <- paste0(expression("$\\hat{\\ln(\\Pr(Y)}$"))
    measure2 <- "lnRR"
    mrgn.msr.efct <- function(x) { mean(x) }
  }
  if (measure == "OR") {
    r.var2 <- paste0(expression("$\\hat{\\text{logit}\\Pr(Y)}$"))
    measure2 <- "lnOR"
    mrgn.msr.efct <- function(x) { mean(x) / (1 - mean(x)) }
  }

  # response variable labels for tables
  if (measure == "RD") { resp <- paste0("$\\hat{\\Pr(Y)}$") }
  if (measure == "RR") { resp <- paste0("$\\hat{\\ln(RR_y)}$"); resp.exp <- paste0("$\\hat{RR_{y}}$") }
  if (measure == "OR") { resp <- paste0("$\\hat{\\ln(OR_y)}$"); resp.exp <- paste0("$\\hat{OR_{y}}$") }

################################################################################
#
# CENTRALIZED VARIABLE EXTRACTION
# Extract commonly used values once to avoid repetition
#
################################################################################

  #-----------------------------------------------------------------------------
  # Filter to current simulation group
  #-----------------------------------------------------------------------------

  smry <- df.smy.realizations %>% filter(sim.grps == file.index.n)
  all_real <- df.all.realizations %>% filter(sim.grps == file.index.n)

  #-----------------------------------------------------------------------------
  # Model estimates (additive scale)
  #-----------------------------------------------------------------------------

  B1 <- smry[, "B1.Estmr"]         # Y ~ X + C (true, adjusted)
  B2 <- smry[, "B2.Estmr"]         # Y ~ X     (true, unadjusted)
  B3 <- smry[, "B3.Estmr"]         # Y ~ S + C (misclassified, adjusted)
  B4 <- smry[, "B4.Estmr"]         # Y ~ S     (misclassified, unadjusted)
  B5 <- smry[, "B5.Estmr"]         # PBA adjusted (MC only)
  B5_noPBA <- smry[, "B5.Estmr2"]  # Fixed se/sp (no PBA)
  B6 <- smry[, "B6.Estmr"]         # PBA adjusted + confounding

  #-----------------------------------------------------------------------------
  # Model estimates (multiplicative scale, if applicable)
  #-----------------------------------------------------------------------------

  if (measure != "RD") {
    expB1 <- smry[, "expB1.Estmr"]
    expB2 <- smry[, "expB2.Estmr"]
    expB3 <- smry[, "expB3.Estmr"]
    expB4 <- smry[, "expB4.Estmr"]
    expB5 <- smry[, "expB5.Estmr"]
    expB5_noPBA <- smry[, "expB5.Estmr2"]
    expB6 <- smry[, "expB6.Estmr"]
  }

  #-----------------------------------------------------------------------------
  # Bias components (additive scale)
  #-----------------------------------------------------------------------------

  # confounding bias
  BC_if_MC_DNE   <- B2 - B1  # confounding bias when MC does not exist
  BC_if_MC_Unadj <- B4 - B3  # confounding bias when MC exists but unadjusted

  # misclassification bias
  MC_if_BC_Adj   <- B3 - B1  # MC bias when confounding adjusted
  MC_if_BC_Unadj <- B4 - B2  # MC bias when confounding unadjusted

  # total bias
  Total_Bias_Add <- B4 - B1

  #-----------------------------------------------------------------------------
  # Bias components (multiplicative scale)
  #-----------------------------------------------------------------------------

  if (measure != "RD") {
    # arithmetic
    BC_if_MC_DNE_mult   <- mean(exp(all_real$B2.glm_Y_X)   / exp(all_real$B1.glm_Y_X.C))
    BC_if_MC_Unadj_mult <- mean(exp(all_real$B4.glm_Y_S)   / exp(all_real$B3.glm_Y_S.C))
    MC_if_BC_Adj_mult   <- mean(exp(all_real$B3.glm_Y_S.C) / exp(all_real$B1.glm_Y_X.C))
    MC_if_BC_Unadj_mult <- mean(exp(all_real$B4.glm_Y_S)   / exp(all_real$B2.glm_Y_X))
    Total_Bias_Mult     <- mean(exp(all_real$B4.glm_Y_S)   / exp(all_real$B1.glm_Y_X.C))
    # geometric
    # BC_if_MC_DNE_mult   <- expB2 / expB1
    # BC_if_MC_Unadj_mult <- expB4 / expB3
    # MC_if_BC_Adj_mult   <- expB3 / expB1
    # MC_if_BC_Unadj_mult <- expB4 / expB2
    # Total_Bias_Mult     <- expB4 / expB1
  }

  #-----------------------------------------------------------------------------
  # Set parameters
  #-----------------------------------------------------------------------------

  set_Effect_X_Y  <- smry[, "set.Effect.X_Y"]
  set_Effect_C_Y  <- smry[, "set.Effect.C_Y"]
  set_Effect_C_X  <- smry[, "set.Effect.C_X"]
  set_intercept_X <- smry[, "set.intercept.X"]
  set_intercept_Y <- smry[, "set.intercept.Y"]
  set_Prev_C      <- smry[, "set.Prev.C"]
  set_se_X        <- smry[, "set.se.X"]
  set_sp_X        <- smry[, "set.sp.X"]

  #-----------------------------------------------------------------------------
  # Simulation parameters
  #-----------------------------------------------------------------------------

  n_realizations      <- smry[, "realizations"]
  n_pba_iters         <- smry[, "m.set.PBA.iters"] # set PBA iters
  n_sample            <- smry[, "set.n"]
  n_pba_imposs        <- df.PBA.impossibles$total_row_dropped
  mean_pba_imposs     <- smry[, "m.obs.PBA.iters"] # mean observed PBA iters

  fmt_reps            <- fmt.prnt(n_realizations)
  fmt_pba_iters       <- fmt.prnt(n_pba_iters)
  fmt_total_iters     <- fmt.prnt(n_realizations * n_pba_iters)
  fmt_pba_imposs      <- fmt.prnt(n_pba_imposs)
  fmt_mean_pba_imposs <- fmt.prnt(mean_pba_imposs)

################################################################################
#
# DYNAMIC INTERPRETATION TEXT (for Table 3.1.4)
#
################################################################################

  #-----------------------------------------------------------------------------
  # Determine direction of each bias component
  #-----------------------------------------------------------------------------

  # on additive scale
  BC_direction_add <- ifelse(BC_if_MC_DNE < 0,
                             "away from the null (negative)",
                             "toward the null (positive)")

  MC_direction_add <- ifelse(MC_if_BC_Adj > 0,
                             "toward the null (positive)",
                             "away from the null (negative)")

  # check if biases are in opposite directions
  biases_opposite <- (BC_if_MC_DNE < 0 & MC_if_BC_Adj > 0) |
                     (BC_if_MC_DNE > 0 & MC_if_BC_Adj < 0)



  #-----------------------------------------------------------------------------
  # Build interpretation strings
  #-----------------------------------------------------------------------------

  interp_path1 <- paste0(
    "Path 1: Confounding bias (", sprintf("%.3f", BC_if_MC_DNE),
    ") + Misclassification bias (", sprintf("%.3f", MC_if_BC_Unadj),
    ") = ", sprintf("%.3f", Total_Bias_Add)
  )

  interp_path2 <- paste0(
    "Path 2: Misclassification bias (", sprintf("%.3f", MC_if_BC_Adj),
    ") + Confounding bias (", sprintf("%.3f", BC_if_MC_Unadj),
    ") = ", sprintf("%.3f", Total_Bias_Add)
  )

  interp_additive <- paste0(
    "On the additive scale, confounding bias pulls the estimate ", BC_direction_add,
    ", while misclassification bias pulls ", MC_direction_add, "."
  )

  # multiplicative interpretation (if applicable)
  if (measure != "RD") {
    BC_mult_direction <- ifelse(BC_if_MC_DNE_mult < 1,
                                "away from the null (ratio $<$ 1)",
                                "toward the null (ratio $>$ 1)")
    MC_mult_direction <- ifelse(MC_if_BC_Adj_mult > 1,
                                "toward the null (ratio $>$ 1)",
                                "away from the null (ratio $<$ 1)")

    interp_multiplicative <- paste0(
      "On the multiplicative scale, confounding bias has ratios of ",
      sprintf("%.3f", BC_if_MC_DNE_mult), " and ", sprintf("%.3f", BC_if_MC_Unadj_mult),
      " (ratio ", ifelse(BC_if_MC_DNE_mult < 1, "$<$ 1 indicates the estimate is scaled down",
                                                "$>$ 1 indicates the estimate is scaled up"),
      "). Misclassification bias has ratios of ",
      sprintf("%.3f", MC_if_BC_Adj_mult), " and ", sprintf("%.3f", MC_if_BC_Unadj_mult),
      " (ratio ", ifelse(MC_if_BC_Adj_mult < 1, "$<$ 1 indicates the estimate is scaled down",
                                                "$>$ 1 indicates the estimate is scaled up"),
      "). Because these ratios act in opposite directions (one $<$ 1, one $>$ 1), they partially offset."
    )
  } else {
    interp_multiplicative <- ""
  }

  # opposing biases interpretation
  if (biases_opposite) {
    # calculate magnitudes
    abs_total <- abs(Total_Bias_Add)
    abs_BC <- abs(BC_if_MC_DNE)
    abs_MC <- abs(MC_if_BC_Adj)
    sum_abs <- abs_BC + abs_MC

    interp_opposing <- paste0(
      "Because confounding and misclassification biases act in opposite directions in this simulation, ",
      "they partially cancel each other out. The total bias magnitude (",
      sprintf("%.3f", abs_total),
      ") is smaller than the sum of the individual bias magnitudes (",
      sprintf("%.3f", abs_BC), " + ", sprintf("%.3f", abs_MC), " = ", sprintf("%.3f", sum_abs),
      "). This is an important consideration: correcting for only one source of bias without addressing the other ",
      "can paradoxically increase the total bias in the estimate, as demonstrated by comparing Models 4 and 5 in Table 2.1.1."
    )
  } else {
    interp_opposing <- paste0(
      "In this simulation, confounding and misclassification biases act in the same direction, ",
      "so the total bias magnitude (", sprintf("%.3f", abs(Total_Bias_Add)),
      ") is approximately the sum of the individual component magnitudes."
    )
  }

################################################################################
#
# SECTION 1. SIMULATION PARAMETERS
#
################################################################################

  #=============================================================================
  # TABLE 1.1.1 PARAMETERS TABLE
  #=============================================================================

  # parameters for the simulated realizations of true effects
  tbl.param.prep <- rbind.data.frame(
    # column 1 (The 'set' values)
    smry %>%
      reframe(
        type        = "set.vals",
        sim.grps    = sim.grps,
        reps        = tf2(realizations),
        iters       = tf2(m.set.PBA.iters),
        n           = tf2(set.n),
        Prev.C      = set.Prev.C,
        Effect.X_Y  = set.Effect.X_Y,
        Effect.C_Y  = set.Effect.C_Y,
        Effect.C_X  = set.Effect.C_X,
        intercept.X = set.intercept.X,
        intercept.Y = set.intercept.Y,
        se.X        = set.se.X,
        se.dist     = "$Beta(\\alpha_{Se},\\beta_{Se})$",
        se.alpha    = mean(set.se.alpha),
        se.beta     = mean(set.se.beta),
        se.dist.msd = mean(set.se.beta.sd),
        sp.X        = set.sp.X,
        sp.dist     = "$Beta(\\alpha_{Sp},\\beta_{Sp})$",
        sp.alpha    = mean(set.sp.alpha),
        sp.beta     = mean(set.sp.beta),
        sp.dist.msd = mean(set.sp.beta.sd)
      ),
    # column 2 (The 'observed' values)
    all_real %>%
      reframe(
        type        = "obs.vals",
        sim.grps    = mean(sim.grps),
        reps        = tf2(nrow(df.all.realizations)),
        iters       = tf2(mean(df.all.realizations[, "obs.m"])),
        n           = tf2(smry[, "set.n"]),
        Prev.C      = mean(obs_Prev.C),
        Effect.X_Y  = mean(B1.glm_Y_X.C),
        Effect.C_Y  = mean(obs_Effect.C_Y.X),
        Effect.C_X  = mean(obs_Effect.C_X),
        intercept.X = mean(obs_intercept.X),
        intercept.Y = mean(obs_intercept.Y),
        se.X        = mean(obs_se.X),
        se.dist     = "$Beta(\\alpha_{Se},\\beta_{Se})$",
        se.alpha    = mean(obs_se.a),
        se.beta     = mean(obs_se.b),
        se.dist.msd = mean(obs_se.beta.sd),
        sp.X        = mean(obs_sp.X),
        sp.dist     = "$Beta(\\alpha_{Sp},\\beta_{Sp})$",
        sp.alpha    = mean(obs_sp.a),
        sp.beta     = mean(obs_sp.b),
        sp.dist.msd = mean(obs_sp.beta.sd)
      )
  )

  if (measure != "RD") {
    tbl.param.prep1 <- tbl.param.prep %>%
      mutate(
        Effect.X_Y  = paste0(tf1(tr1, Effect.X_Y),  " (", tf1(tr1, trans.mult(Effect.X_Y)),  ")"),
        Effect.C_Y  = paste0(tf1(tr1, Effect.C_Y),  " (", tf1(tr1, trans.mult(Effect.C_Y)),  ")"),
        Effect.C_X  = paste0(tf1(tr1, Effect.C_X),  " (", tf1(tr1, trans.mult(Effect.C_X)),  ")"),
        intercept.X = paste0(tf1(tr1, intercept.X), " (", tf1(tr1, trans.mult(intercept.X)), ")"),
        intercept.Y = paste0(tf1(tr1, intercept.Y), " (", tf1(tr1, trans.mult(intercept.Y)), ")")
      ) %>% as.data.frame()
  } else {
    tbl.param.prep1 <- tbl.param.prep
  }

  # transpose and format
  cnames.params1  <- colnames(tbl.param.prep1)
  tbl.param.prep2 <- tbl.param.prep1 %>% mutate(across(where(is.numeric), ~ tf1(tr1, .x)))
  tbl.param.prep2 <- as.data.frame(t(tbl.param.prep2))
  tbl.param.prep2 <- cbind.data.frame(params = cnames.params1, tbl.param.prep2)
  rownames(tbl.param.prep2) <- NULL

  # row names for display
  rnames.tbl.params <- c(
    "realizations ($r=1,2,...,k$)",
    "bias parameter iterations ($m$)",
    "sample size ($n$) for each $r$",
    "prevalence\\textsubscript{c}",
    paste0(measure2, "\\textsubscript{xy}"),
    paste0(measure2, "\\textsubscript{cy}"),
    paste0(measure2, "\\textsubscript{cx}"),
    "intercept\\textsubscript{x}",
    "intercept\\textsubscript{y}",
    "sensitivity\\textsubscript{x} (Se)",
    "distribution\\textsubscript{Se}",
    "$\\alpha_{Se}$",
    "$\\beta_{Se}$",
    "sd(Se)",
    "specificity\\textsubscript{x} (Sp)",
    "distribution\\textsubscript{Sp}",
    "$\\alpha_{Sp}$",
    "$\\beta_{Sp}$",
    "sd(Sp)"
  )

  # column names and width based on measure
  if (measure == "RD") {
    clnames   <- c("Set true value", "Observed true value")
    kw1.1prop <- 0.65
  } else {
    clnames   <- c("Set value $(\\exp{})$", "Observed value $(\\exp{})$")
    kw1.1prop <- 0.60
  }

  # misclassification type footnote
  tbl.param.ftnote1 <- ifelse(MisclasType == 1, "non-differential", "differential")

  # generate the table
  tbl.param.prep3 <- tbl.param.prep2 %>% filter(!params %in% c("type", "sim.grps"))
  tbl.params1 <- cbind(rnames.tbl.params, tbl.param.prep3 %>% select(-c("params")))
  colnames(tbl.params1) <- c(" ", clnames)

  # kable column widths
  kw1.1 <- kw1.1prop
  kw1.2 <- (1 - kw1.1) / 2

  col1.1 <- 1
  col1.2 <- c(2:(ncol(tbl.param.prep3) - 1))

  # footnote text
  ft_note_1.1.1 <- paste0(fontsmall, " Misclassification: exposure, ", tbl.param.ftnote1, "; random seed: ", seed.chosen)

  # generate kable
  kbl.params1 <- knitr::kable(
    tbl.params1,
    align       = 'lrr',
    booktabs    = TRUE,
    format      = "latex",
    format.args = list(big.mark = ",", scientific = FALSE),
    row.names   = FALSE,
    escape      = FALSE,
    linesep     = "\\addlinespace"
  ) %>%
    pack_rows("Sampling and Iterations", 1, 3,   background = "#E2E2E2") %>%
    pack_rows("Effect Sizes",            4, 9,   background = "#E2E2E2") %>%
    pack_rows("Bias Parameters",         10, 19, background = "#E2E2E2") %>%
    column_spec(column = col1.1, width = fl.width(p = 0.582, i = 6.02)) %>%
    column_spec(column = col1.2, width = fl.width(p = kw1.2, i = 6.02)) %>%
    kable_styling(
      font_size     = 10,
      html_font     = NULL,
      position      = "left",
      latex_options = c("hold_position")
    ) %>%
    kableExtra::footnote(
      symbol         = ft_note_1.1.1,
      symbol_manual  = rep("- ",length(ft_note_1.1.1)),
      threeparttable = TRUE,
      escape         = FALSE)

  if (exists("kbl.params1")) { message("04_ TABLE 1.1.1 complete") }


  #=============================================================================
  # TABLE 1.1.2 VARIABLE DEFINITIONS
  #=============================================================================

  if (measure == "RD") { set.dist <- "Bern$(p="; kw2.1 <- 0.28 }
  if (measure == "RR") { set.dist <- "Bern$(p=\\text{exp}("; kw2.1 <- 0.265 }
  if (measure == "OR") { set.dist <- "Bern$(p=\\text{expit}("; kw2.1 <- 0.26 }

  df.var.def1 <- smry %>%
    select(matches("^sim|iter|realiz|^set|^m.")) %>%
    select(-matches(".alpha$|.beta$|.msd$"))

  tbl.vardef.prep <- cbind.data.frame(
    Variable = c(
      "$C$ : confounder",
      "$X$ : exposure",
      "$Y$ : outcome",
      "$X^{*}$ : exposure"
    ),
Distribution = c(
  # C: Confounder
  paste0("Bern($p=", sprintf("%.2f", df.var.def1[["set.Prev.C"]]), "$)"),

  # X: True exposure
  paste0(set.dist, sprintf("%.2f", df.var.def1[["set.intercept.X"]]), " + ",
         sprintf("%.2f", df.var.def1[["set.Effect.C_X"]]), "\\cdot C))$"),

  # Y: Outcome
  paste0(set.dist, sprintf("%.2f", df.var.def1[["set.intercept.Y"]]), " + ",
         sprintf("%.2f", df.var.def1[["set.Effect.C_Y"]]), "\\cdot C + ",
         sprintf("%.2f", df.var.def1[["set.Effect.X_Y"]]), "\\cdot X))$"),

  # X*: Misclassified exposure
  paste0("Bern($p = ", sprintf("%.2f", df.var.def1[["set.se.X"]]),
         "\\cdot X + ", sprintf("%.2f", 1 - df.var.def1[["set.sp.X"]]),
         "\\cdot (1-X)$)")
)
  )
  rownames(tbl.vardef.prep) <- NULL

  ftnote1.tbl.vardef <- paste(fontsmall, "$X$ is a vector such that $X=[1, 1, 0, ...]$, which is used to set Pr$(X^*=1|X) = [Se_x, Se_x, (1-Sp_x), ...]$")
  mc.header          <- paste("Misclassification")
  ftnote2.tbl.vardef <- ifelse(MisclasType == 1,
                               paste(fontsmall, "Non-differential misclassification of the exposure"),
                               paste(fontsmall, "Differential misclassification of the exposure"))

  ft_note_1.1.2 <- c(ftnote1.tbl.vardef, ftnote2.tbl.vardef)

  kw2.2 <- (1 - kw2.1)

  kbl.vardefs1 <- knitr::kable(
    tbl.vardef.prep,
    booktabs  = TRUE,
    digits    = 2,
    row.names = FALSE,
    escape    = FALSE,
    align     = "ll",
    linesep   = "\\addlinespace",
    format    = "latex",
    col.names = c("Variable", "Generating process")
  ) %>%
    pack_rows("No misclassification", 1, 3, background = "#E2E2E2") %>%
    pack_rows(mc.header, 4, 4, background = "#E2E2E2", escape = FALSE) %>%
    column_spec(1, width = fl.width(p = kw2.1, i = 6.15)) %>%
    column_spec(2, width = fl.width(p = kw2.2, i = 6.15)) %>%
    kable_styling(
      font_size     = 10,
      html_font     = NULL,
      position      = "left",
      latex_options = c("hold_position")
    ) %>%
    kableExtra::footnote(
      symbol         = ft_note_1.1.2,
      symbol_manual  = rep("- ",length(ft_note_1.1.2)),
      threeparttable = TRUE,
      escape         = FALSE)

  if (exists("kbl.vardefs1")) { message("04_ TABLE 1.1.2 complete") }


################################################################################
#
# SECTION 2. SIMULATION RESULTS AND EVALUATIONS
#
################################################################################

  #=============================================================================
  # TABLE 2.1.1 EVALUATION RESULTS - ADDITIVE SCALE
  #=============================================================================

  mods.additive <- c(
    paste("1: ", resp, "=", expression("$\\hat{\\beta_0}+\\hat{\\beta_{1}}X+\\hat{\\beta_{2}}C$")),
    paste("2: ", resp, "=", expression("$\\hat{\\beta_0}+\\hat{\\beta_{1}}X$")),
    paste("3: ", resp, "=", expression("$\\hat{\\beta_0}+\\hat{\\beta_{1}}X^{*}+\\hat{\\beta_{2}}C$")),
    paste("4: ", resp, "=", expression("$\\hat{\\beta_0}+\\hat{\\beta_{1}}X^{*}$")),
    paste("5: ", resp, "=", expression("$\\hat{\\beta_{1}}X_{adj}^{*}$ (no PBA)")),
    paste("5: ", resp, "=", expression("$\\hat{\\beta_{1}}X_{adj}^{*}$")),
    paste("6: ", resp, "=", expression("$\\hat{\\beta_{1}}X_{adj}^{*}+\\hat{Bias_{conf}}$"))
  )

  results.tbl <- data.frame(
    Models   = mods.additive,
    Estimate = as.numeric(smry[c("B1.Estmr",          "B2.Estmr",          "B3.Estmr",          "B4.Estmr",          "B5.Estmr2",          "B5.Estmr",          "B6.Estmr")]),
    Variance = as.numeric(smry[c("B1.Estmr.sd",       "B2.Estmr.sd",       "B3.Estmr.sd",       "B4.Estmr.sd",       "B5.Estmr.sd2",       "B5.Estmr.sd",       "B6.Estmr.sd")]^2),
    Bias     = as.numeric(smry[c("B1.Estmr.bias",     "B2.Estmr.bias",     "B3.Estmr.bias",     "B4.Estmr.bias",     "B5.Estmr.bias2",     "B5.Estmr.bias",     "B6.Estmr.bias")]),
    MSE      = as.numeric(smry[c("B1.Estmr.MSE",      "B2.Estmr.MSE",      "B3.Estmr.MSE",      "B4.Estmr.MSE",      "B5.Estmr.MSE2",      "B5.Estmr.MSE",      "B6.Estmr.MSE")]),
    Coverage = as.numeric(smry[c("B1.Estmr.Coverage", "B2.Estmr.Coverage", "B3.Estmr.Coverage", "B4.Estmr.Coverage", "B5.Estmr.Coverage2", "B5.Estmr.Coverage", "B6.Estmr.Coverage")])
  )

  result.ftnote1 <- paste(fontsmall, "Model 1 represents the additive observed truth (parameters), whereas model 6 represents the proposed model to estimate the parameters.")
  result.ftnote2 <- paste0(fontsmall, " Values \\\\textit{set} in the simulation are in Table 2, column: Set value. For example the set true effect of X on Y was $\\\\beta_1$=",
                           measure2, "=", round(set_Effect_X_Y, 3), ".")

  ft_note_2.1.1 <- c(result.ftnote1, result.ftnote2)

  kw4.1 <- 0.42

  kbl.results1 <- knitr::kable(
    results.tbl %>% mutate(across(where(is.numeric), ~ tf1(tr1, .x))),
    booktabs  = TRUE,
    digits    = 5,
    row.names = FALSE,
    col.names = c("Models", paste0("Estimate (", expression("$\\hat{\\beta_{1}}$"), ")"), names(results.tbl)[3:ncol(results.tbl)]),
    escape    = FALSE,
    format    = "latex",
    align     = "lccccc",
    linesep   = "\\addlinespace"
  ) %>%
    column_spec(1, width = fl.width(p = kw4.1, i = 7)) %>%
    kable_styling(
      font_size     = 10,
      html_font     = NULL,
      position      = "left",
      latex_options = c("hold_position", "striped")
    ) %>%
    kableExtra::footnote(
      symbol         = ft_note_2.1.1,
      symbol_manual  = rep("- ",length(ft_note_2.1.1)),
      threeparttable = TRUE,
      escape         = FALSE)


  if (exists("kbl.results1")) { message("04_ TABLE 2.1.1 complete") }


  #=============================================================================
  # TABLE 2.1.2 EVALUATION RESULTS - MULTIPLICATIVE SCALE
  #=============================================================================

  if (measure != "RD") {
    trans.txt <- "exp("

    mods.multiplicative <- c(
      paste0("1: ", resp.exp, "=", trans.txt, expression("$\\hat{\\beta_0}+\\hat{\\beta_{1}}X+\\hat{\\beta_{2}}C$"), ")"),
      paste0("2: ", resp.exp, "=", trans.txt, expression("$\\hat{\\beta_0}+\\hat{\\beta_{1}}X$"), ")"),
      paste0("3: ", resp.exp, "=", trans.txt, expression("$\\hat{\\beta_0}+\\hat{\\beta_{1}}X^{*}+\\hat{\\beta_{2}}C$"), ")"),
      paste0("4: ", resp.exp, "=", trans.txt, expression("$\\hat{\\beta_0}+\\hat{\\beta_{1}}X^{*}$"), ")"),
      paste0("5: ", resp.exp, "=", trans.txt, expression("$\\hat{\\beta_{1}}X_{adj}^{*}$"), ") (no PBA)"),
      paste0("5: ", resp.exp, "=", trans.txt, expression("$\\hat{\\beta_{1}}X_{adj}^{*}$"), ")"),
      paste0("6: ", resp.exp, "=", trans.txt, expression("$\\hat{\\beta_{1}}X_{adj}^{*}+$"), expression("$\\hat{Bias_{conf}}$"), ")")
    )

    resultsexp.tbl <- data.frame(
      Models   = mods.multiplicative,
      Estimate = as.numeric(smry[c("expB1.Estmr",          "expB2.Estmr",          "expB3.Estmr",          "expB4.Estmr",          "expB5.Estmr2",          "expB5.Estmr",          "expB6.Estmr")]),
      Variance = as.numeric(smry[c("expB1.Estmr.sd",       "expB2.Estmr.sd",       "expB3.Estmr.sd",       "expB4.Estmr.sd",       "expB5.Estmr.sd2",       "expB5.Estmr.sd",       "expB6.Estmr.sd")]^2),
      Bias     = as.numeric(smry[c("expB1.Estmr.bias",     "expB2.Estmr.bias",     "expB3.Estmr.bias",     "expB4.Estmr.bias",     "expB5.Estmr.bias2",     "expB5.Estmr.bias",     "expB6.Estmr.bias")]),
      MSE      = as.numeric(smry[c("expB1.Estmr.MSE",      "expB2.Estmr.MSE",      "expB3.Estmr.MSE",      "expB4.Estmr.MSE",      "expB5.Estmr.MSE2",      "expB5.Estmr.MSE",      "expB6.Estmr.MSE")]),
      Coverage = as.numeric(smry[c("expB1.Estmr.Coverage", "expB2.Estmr.Coverage", "expB3.Estmr.Coverage", "expB4.Estmr.Coverage", "expB5.Estmr.Coverage2", "expB5.Estmr.Coverage", "expB6.Estmr.Coverage")])
    )

    resultexp.ftnote1 <- paste(fontsmall,  "Model 1 represents the multiplicative observed truth (parameters), whereas model 6 represents the proposed model to estimate the parameters.")
    resultexp.ftnote2 <- paste0(fontsmall, " Values \\\\textit{set} in the simulation are in Table 2, column: Set value. For example the set true effect of X on Y was exp($\\\\beta_1$)=",measure, "=", round(exp(set_Effect_X_Y), 3), ".")
    resultexp.ftnote3 <- paste0(fontsmall, " Estimates in this table are not the exponentiated values of the additive table (2.1.1). Each estimate of the ", fmt_reps, " produced, is exponentiated and then the overall mean is calculated.")

    ft_note_2.1.2 <- c(resultexp.ftnote1, resultexp.ftnote2, resultexp.ftnote3)

    kw4.1exp <- 0.412

    resultsexp.tbl2 <- resultsexp.tbl %>% mutate(across(where(is.numeric), ~ sprintf("%.3f", .x)))

    kbl.resultsexp1 <- knitr::kable(
      resultsexp.tbl2,
      booktabs  = TRUE,
      digits    = 5,
      row.names = FALSE,
      col.names = c("Models", "Estimate", names(resultsexp.tbl2)[3:ncol(resultsexp.tbl2)]),
      escape    = FALSE,
      format    = "latex",
      align     = "lccccc",
      linesep   = "\\addlinespace"
    ) %>%
      column_spec(1, width = fl.width(p = kw4.1exp, i = 7)) %>%
      kable_styling(
        font_size     = 10,
        html_font     = NULL,
        position      = "left",
        latex_options = c("hold_position", "striped")
      ) %>%
      kableExtra::footnote(
        symbol         = ft_note_2.1.2,
        symbol_manual  = rep("- ",length(ft_note_2.1.2)),
        threeparttable = TRUE,
        escape         = FALSE)
  }

  if (exists("kbl.resultsexp1")) { message("04_ TABLE 2.1.2 complete") }


  #=============================================================================
  # TABLE 2.1.3 ARITHMETIC MEAN - DELTA METHOD METRICS
  #=============================================================================

  if (measure != "RD") {

    # Arithmetic mean estimates (same as 2.1.2)
    arith_est <- as.numeric(smry[c("expB1.Estmr", "expB2.Estmr",  "expB3.Estmr",
                                   "expB4.Estmr", "expB5.Estmr2", "expB5.Estmr",
                                   "expB6.Estmr")])

    # Delta method variance: Var(exp(beta)) ~ exp(2*beta) * Var(beta)
    # Using the mean additive estimate as the expansion point
    arithDM.B1.var  <- exp(2 * as.numeric(smry["B1.Estmr"]))  * as.numeric(smry["B1.Estmr.sd"])^2
    arithDM.B2.var  <- exp(2 * as.numeric(smry["B2.Estmr"]))  * as.numeric(smry["B2.Estmr.sd"])^2
    arithDM.B3.var  <- exp(2 * as.numeric(smry["B3.Estmr"]))  * as.numeric(smry["B3.Estmr.sd"])^2
    arithDM.B4.var  <- exp(2 * as.numeric(smry["B4.Estmr"]))  * as.numeric(smry["B4.Estmr.sd"])^2
    arithDM.B5.var2 <- exp(2 * as.numeric(smry["B5.Estmr2"])) * as.numeric(smry["B5.Estmr.sd2"])^2
    arithDM.B5.var  <- exp(2 * as.numeric(smry["B5.Estmr"]))  * as.numeric(smry["B5.Estmr.sd"])^2
    arithDM.B6.var  <- exp(2 * as.numeric(smry["B6.Estmr"]))  * as.numeric(smry["B6.Estmr.sd"])^2

    # Delta method MSE: exp(2 * truth) * MSE_log
    arithDM.B1.mse  <- exp(2 * set_Effect_X_Y) * as.numeric(smry["B1.Estmr.MSE"])
    arithDM.B2.mse  <- exp(2 * set_Effect_X_Y) * as.numeric(smry["B2.Estmr.MSE"])
    arithDM.B3.mse  <- exp(2 * set_Effect_X_Y) * as.numeric(smry["B3.Estmr.MSE"])
    arithDM.B4.mse  <- exp(2 * set_Effect_X_Y) * as.numeric(smry["B4.Estmr.MSE"])
    arithDM.B5.mse2 <- exp(2 * set_Effect_X_Y) * as.numeric(smry["B5.Estmr.MSE2"])
    arithDM.B5.mse  <- exp(2 * set_Effect_X_Y) * as.numeric(smry["B5.Estmr.MSE"])
    arithDM.B6.mse  <- exp(2 * set_Effect_X_Y) * as.numeric(smry["B6.Estmr.MSE"])

    # Bias: arithmetic mean - exp(truth)
    exp_truth <- exp(set_Effect_X_Y)
    arithDM_bias <- arith_est - exp_truth

    resultsarithDM.tbl <- data.frame(
      Models   = mods.multiplicative,
      Estimate = arith_est,
      Variance = c(arithDM.B1.var, arithDM.B2.var, arithDM.B3.var, arithDM.B4.var, arithDM.B5.var2, arithDM.B5.var, arithDM.B6.var),
      Bias     = arithDM_bias,
      MSE      = c(arithDM.B1.mse, arithDM.B2.mse, arithDM.B3.mse, arithDM.B4.mse, arithDM.B5.mse2, arithDM.B5.mse, arithDM.B6.mse),
      Coverage = as.numeric(smry[c("expB1.Estmr.Coverage",  "expB2.Estmr.Coverage",
                                   "expB3.Estmr.Coverage",  "expB4.Estmr.Coverage",
                                   "expB5.Estmr.Coverage2", "expB5.Estmr.Coverage",
                                   "expB6.Estmr.Coverage")])
    )

    resultarithDM.ftnote1 <- paste(fontsmall, "Arithmetic mean: $\\\\frac{1}{r}\\\\sum_{i=1}^{r} e^{\\\\hat{\\\\beta}_{1,i}}$, the mean of exponentiated estimates")
    resultarithDM.ftnote2 <- paste(fontsmall, "Variance via delta method: $\\\\textrm{Var}(e^{\\\\beta}) \\\\approx e^{2\\\\bar{\\\\beta}} \\\\cdot \\\\textrm{Var}(\\\\beta)$")
    resultarithDM.ftnote3 <- paste(fontsmall, "Bias is additive: $\\\\frac{1}{r}\\\\sum e^{\\\\hat{\\\\beta}_{1,i}} - e^{\\\\beta^0}$ ($\\\\beta^{0}$ is the set truth)")
    resultarithDM.ftnote4 <- paste(fontsmall, "MSE via delta method: $\\\\textrm{MSE}_{mult} \\\\approx e^{2\\\\beta^0} \\\\cdot \\\\textrm{MSE}_{add}$")
    ft_note_2.1.3 <- c(resultarithDM.ftnote1, resultarithDM.ftnote2, resultarithDM.ftnote3, resultarithDM.ftnote4)

    kbl.resultsarithDM1 <- knitr::kable(
      resultsarithDM.tbl %>% mutate(across(where(is.numeric), ~ sprintf("%.3f", .x))),
      booktabs  = TRUE,
      digits    = 5,
      row.names = FALSE,
      col.names = c("Models", "Estimate", "Variance", "Bias", "MSE", "Coverage"),
      escape    = FALSE,
      format    = "latex",
      align     = "lccccc",
      linesep   = "\\addlinespace"
    ) %>%
      column_spec(1, width = fl.width(p = kw4.1exp, i = 7)) %>%
      kable_styling(
        font_size     = 10,
        html_font     = NULL,
        position      = "left",
        latex_options = c("hold_position", "striped")
      ) %>%
      kableExtra::footnote(
        symbol         = ft_note_2.1.3,
        symbol_manual  = rep("- ", length(ft_note_2.1.3)),
        threeparttable = TRUE,
        escape         = FALSE)
  }

  if (exists("kbl.resultsarithDM1")) { message("04_ TABLE 2.1.3 complete") }


  #=============================================================================
  # TABLE 2.1.4 GEOMETRIC MEAN - EMPIRICAL METRICS
  #=============================================================================

  if (measure != "RD") {

    # Geometric mean estimates: exp(mean of log-scale estimates)
    exp_truth <- exp(set_Effect_X_Y)

    geo_est <- c(
      exp(as.numeric(smry["B1.Estmr"])),
      exp(as.numeric(smry["B2.Estmr"])),
      exp(as.numeric(smry["B3.Estmr"])),
      exp(as.numeric(smry["B4.Estmr"])),
      exp(as.numeric(smry["B5.Estmr2"])),
      exp(as.numeric(smry["B5.Estmr"])),
      exp(as.numeric(smry["B6.Estmr"]))
    )

    # Empirical variance: Var(exp(theta_i)) computed directly
    # these come from the summary file: expB*.Estmr.sd^2
    geoEmp_var <- as.numeric(smry[c("expB1.Estmr.sd", "expB2.Estmr.sd", "expB3.Estmr.sd",
                                    "expB4.Estmr.sd", "expB5.Estmr.sd2", "expB5.Estmr.sd",
                                    "expB6.Estmr.sd")])^2

    # Empirical bias: geometric mean - exp(truth)
    # Note: This is the difference, not ratio
    geoEmp_bias <- geo_est - exp_truth

    # Empirical MSE: mean((exp(theta_i) - exp(truth))^2)
    # these come from the summary file
    geoEmp_mse <- as.numeric(smry[c("expB1.Estmr.MSE", "expB2.Estmr.MSE", "expB3.Estmr.MSE",
                                    "expB4.Estmr.MSE", "expB5.Estmr.MSE2", "expB5.Estmr.MSE",
                                    "expB6.Estmr.MSE")])

    resultsgeoEmp.tbl <- data.frame(
      Models   = mods.multiplicative,
      Estimate = geo_est,
      Variance = geoEmp_var,
      Bias     = geoEmp_bias,
      MSE      = geoEmp_mse,
      Coverage = as.numeric(smry[c("B1.Estmr.Coverage", "B2.Estmr.Coverage", "B3.Estmr.Coverage",
                                   "B4.Estmr.Coverage", "B5.Estmr.Coverage2", "B5.Estmr.Coverage",
                                   "B6.Estmr.Coverage")])
    )

    resultgeoEmp.ftnote1 <- paste(fontsmall, "Geometric mean: $e^{\\\\bar{\\\\beta}_1}$ where $\\\\bar{\\\\beta}_1$ is the mean of log-scale estimates from Table 2.1.1")
    resultgeoEmp.ftnote2 <- paste(fontsmall, "Variance computed empirically: $\\\\textrm{Var}(e^{\\\\hat{\\\\beta}_{1,1}},...,e^{\\\\hat{\\\\beta}_{1,r}})$")
    resultgeoEmp.ftnote3 <- paste(fontsmall, "Bias is additive: $e^{\\\\bar{\\\\beta}_1} - e^{\\\\beta^0}$ ($\\\\beta^{0}$ is the set truth)")
    resultgeoEmp.ftnote4 <- paste(fontsmall, "MSE computed empirically: $\\\\frac{1}{r}\\\\sum_{i=1}^{r}(e^{\\\\hat{\\\\beta}_{1,i}} - e^{\\\\beta^{0}})^2$")
    resultgeoEmp.ftnote5 <- paste(fontsmall, "Coverage is identical to Table 2.1.1; exponentiation preserves interval containment")
    ft_note_2.1.4 <- c(resultgeoEmp.ftnote1, resultgeoEmp.ftnote2, resultgeoEmp.ftnote3, resultgeoEmp.ftnote4, resultgeoEmp.ftnote5)

    kbl.resultsgeoEmp1 <- knitr::kable(
      resultsgeoEmp.tbl %>% mutate(across(where(is.numeric), ~ sprintf("%.3f", .x))),
      booktabs  = TRUE,
      digits    = 5,
      row.names = FALSE,
      col.names = c("Models", "Estimate", "Variance", "Bias", "MSE", "Coverage"),
      escape    = FALSE,
      format    = "latex",
      align     = "lccccc",
      linesep   = "\\addlinespace"
    ) %>%
      column_spec(1, width = fl.width(p = kw4.1exp, i = 7)) %>%
      kable_styling(
        font_size     = 10,
        html_font     = NULL,
        position      = "left",
        latex_options = c("hold_position", "striped")
      ) %>%
      kableExtra::footnote(
        symbol         = ft_note_2.1.4,
        symbol_manual  = rep("- ", length(ft_note_2.1.4)),
        threeparttable = TRUE,
        escape         = FALSE)
  }

  if (exists("kbl.resultsgeoEmp1")) { message("04_ TABLE 2.1.4 complete") }


  #=============================================================================
  # TABLE 2.1.5 EVALUATION RESULTS - GEOMETRIC MEAN (MULTIPLICATIVE SCALE)
  #=============================================================================

  if (measure != "RD") {

    # Geometric mean estimate: exp(mean of log-scale estimates)
    # This equals exp(B1.Estmr), exp(B2.Estmr), etc. from the additive table

    # For geometric mean evaluation:
    # - Estimate: exp(mean(log_estimates)) = exp(additive estimate)
    # - Bias:     exp(mean(log_estimates)) - exp(true) = exp(additive estimate) - exp(true)
    # - Variance: no clean closed-form; we use delta method approximation Var(exp(X)) ~ exp(mu)^2 * Var(X) where mu = E[X]
    # - MSE:      mean((exp(log_estimate) - exp(true))^2) ; same as algebraic since we're comparing individual exponentiated estimates to truth

    exp_truth <- exp(set_Effect_X_Y)

    # Delta method variance: Var(exp(beta)) \approx exp(beta)^2 * Var(beta)
    geoB1.var  <- exp(as.numeric(smry["B1.Estmr"]))^2  * as.numeric(smry["B1.Estmr.sd"])^2
    geoB2.var  <- exp(as.numeric(smry["B2.Estmr"]))^2  * as.numeric(smry["B2.Estmr.sd"])^2
    geoB3.var  <- exp(as.numeric(smry["B3.Estmr"]))^2  * as.numeric(smry["B3.Estmr.sd"])^2
    geoB4.var  <- exp(as.numeric(smry["B4.Estmr"]))^2  * as.numeric(smry["B4.Estmr.sd"])^2
    geoB5.var2 <- exp(as.numeric(smry["B5.Estmr2"]))^2 * as.numeric(smry["B5.Estmr.sd2"])^2
    geoB5.var  <- exp(as.numeric(smry["B5.Estmr"]))^2  * as.numeric(smry["B5.Estmr.sd"])^2
    geoB6.var  <- exp(as.numeric(smry["B6.Estmr"]))^2  * as.numeric(smry["B6.Estmr.sd"])^2

    # Delta method MSE: exp(2 * truth) * MSE_log
    geoB1.mse  <- exp(2 * set_Effect_X_Y) * as.numeric(smry["B1.Estmr.MSE"])
    geoB2.mse  <- exp(2 * set_Effect_X_Y) * as.numeric(smry["B2.Estmr.MSE"])
    geoB3.mse  <- exp(2 * set_Effect_X_Y) * as.numeric(smry["B3.Estmr.MSE"])
    geoB4.mse  <- exp(2 * set_Effect_X_Y) * as.numeric(smry["B4.Estmr.MSE"])
    geoB5.mse2 <- exp(2 * set_Effect_X_Y) * as.numeric(smry["B5.Estmr.MSE2"])
    geoB5.mse  <- exp(2 * set_Effect_X_Y) * as.numeric(smry["B5.Estmr.MSE"])
    geoB6.mse  <- exp(2 * set_Effect_X_Y) * as.numeric(smry["B6.Estmr.MSE"])

    resultsgeo.tbl <- data.frame(
      Models   = mods.multiplicative,
      Estimate = c(
        exp(as.numeric(smry["B1.Estmr"])),
        exp(as.numeric(smry["B2.Estmr"])),
        exp(as.numeric(smry["B3.Estmr"])),
        exp(as.numeric(smry["B4.Estmr"])),
        exp(as.numeric(smry["B5.Estmr2"])),
        exp(as.numeric(smry["B5.Estmr"])),
        exp(as.numeric(smry["B6.Estmr"]))
      ),
      Variance = c(geoB1.var, geoB2.var, geoB3.var, geoB4.var, geoB5.var2, geoB5.var, geoB6.var),
      Bias     = c(
        exp(as.numeric(smry["B1.Estmr"]))  / exp_truth,
        exp(as.numeric(smry["B2.Estmr"]))  / exp_truth,
        exp(as.numeric(smry["B3.Estmr"]))  / exp_truth,
        exp(as.numeric(smry["B4.Estmr"]))  / exp_truth,
        exp(as.numeric(smry["B5.Estmr2"])) / exp_truth,
        exp(as.numeric(smry["B5.Estmr"]))  / exp_truth,
        exp(as.numeric(smry["B6.Estmr"]))  / exp_truth
      ),
      MSE      = c(geoB1.mse, geoB2.mse, geoB3.mse, geoB4.mse, geoB5.mse2, geoB5.mse, geoB6.mse),
      Coverage = as.numeric(smry[c("B1.Estmr.Coverage", "B2.Estmr.Coverage",  "B3.Estmr.Coverage",
                                   "B4.Estmr.Coverage", "B5.Estmr.Coverage2", "B5.Estmr.Coverage",
                                   "B6.Estmr.Coverage")])
    )

    resultgeo.ftnote1 <- paste(fontsmall, "Geometric mean: $e^{\\\\bar{\\\\beta}_1}$ where $\\\\bar{\\\\beta}_1$ is the mean of the log-scale estimates from Table 2.1.1")
    resultgeo.ftnote2 <- paste(fontsmall, "Variance via delta method: $\\\\textrm{Var}(e^{\\\\beta}) \\\\approx e^{2\\\\bar{\\\\beta}} \\\\cdot \\\\textrm{Var}(\\\\beta)$")
    resultgeo.ftnote3 <- paste(fontsmall, "Bias is a ratio: $e^{\\\\bar{\\\\beta}_1}/e^{\\\\beta^0}$; a value of 1 indicates no bias ($\\\\beta^{0}$ is the set truth)")
    resultgeo.ftnote4 <- paste(fontsmall, "Coverage is identical to Table 2.1.1; exponentiation preserves interval containment")

    ft_note_2.1.5 <- c(resultgeo.ftnote1, resultgeo.ftnote2, resultgeo.ftnote3, resultgeo.ftnote4)

    kbl.resultsgeo1 <- knitr::kable(
      resultsgeo.tbl %>% mutate(across(where(is.numeric), ~ sprintf("%.3f", .x))),
      booktabs  = TRUE,
      digits    = 5,
      row.names = FALSE,
      col.names = c("Models", "Estimate","Variance", "Bias", "MSE", "Coverage"),
      escape    = FALSE,
      format    = "latex",
      align     = "lccccc",
      linesep   = "\\addlinespace"
    ) %>%
      column_spec(1, width = fl.width(p = kw4.1exp, i = 7)) %>%
      kable_styling(
        font_size     = 10,
        html_font     = NULL,
        position      = "left",
        latex_options = c("hold_position", "striped")
      ) %>%
      kableExtra::footnote(
        symbol         = ft_note_2.1.5,
        symbol_manual  = rep("- ",length(ft_note_2.1.5)),
        threeparttable = TRUE,
        escape         = FALSE)
  }

  if (exists("kbl.resultsgeo1")) { message("04_ TABLE 2.1.5 complete") }

################################################################################
#
# SECTION 3. EVALUATION OF CHOSEN UNCERTAINTY PARAMETERS
#
################################################################################

  #=============================================================================
  # TABLE 3.1.1 -- summary of bias parameters throughout reps and PBA iters
  #=============================================================================

  se_cols <- c("sim.grps", "obs_se.X", "obs_se.beta.sd", "mean.se1", "median.se1", "min.se1", "max.se1", "obs_se.a", "obs_se.b")
  sp_cols <- c("sim.grps", "obs_sp.X", "obs_sp.beta.sd", "mean.sp1", "median.sp1", "min.sp1", "max.sp1", "obs_sp.a", "obs_sp.b")

  Beta.cnames <- c("sim.grps", "var", "Observed", "sd", "Mean", "Median", "Min", "Max", "$\\alpha$", "$\\beta$")

  df.smry.Beta.Dparams <- rbind.data.frame(
    df.all.realizations %>%
      select(all_of(se_cols)) %>%
      mutate(var = "sensitivity") %>%
      select(sim.grps, var, everything()) %>% setNames(Beta.cnames),
    df.all.realizations %>%
      select(all_of(sp_cols)) %>%
      mutate(var = "specificity") %>%
      select(sim.grps, var, everything()) %>% setNames(Beta.cnames)
  )

  df.smry.Beta.Dparams2 <- df.smry.Beta.Dparams %>%
    group_by(sim.grps, var) %>%
    summarise(across(where(is.numeric), mean)) %>%
    mutate(Min = c(min(df.smry.Beta.Dparams[df.smry.Beta.Dparams$var == "sensitivity", "Min"]),
                   min(df.smry.Beta.Dparams[df.smry.Beta.Dparams$var == "specificity", "Min"])),
           Max = c(max(df.smry.Beta.Dparams[df.smry.Beta.Dparams$var == "sensitivity", "Max"]),
                   max(df.smry.Beta.Dparams[df.smry.Beta.Dparams$var == "specificity", "Max"]))) %>%
    relocate(c("$\\alpha$", "$\\beta$"), .after = last_col())

  nBeta.nams <- c("Bias Parameter", Beta.cnames[3:length(Beta.cnames)])

  ft_note_3.1.1 <- c(paste0(fontsmall, " The mean number of Beta distribution draws was ", fmt_pba_iters, " with a mean ",fmt_mean_pba_imposs," impossible value per realization (of ", fmt_reps, " realizations)"),
                     paste0(fontsmall, " Observed parameter is computed from the actual data (not PBA) in a single dataset (rep); in the code, that is the df 'dset'"),
                     paste0(fontsmall, " sd, Mean, Median, Min, Max are of the bias parameters drawn from a Beta distribution"),
                     paste0(fontsmall, " mean of $\\\\alpha$ and $\\\\beta$ shape parameter among all Beta distribution draws and reps (non-impossible $m \\\\times r = $", fmt_total_iters, ")")
                     )

  df.smry.Beta.Dparams3 <- df.smry.Beta.Dparams2 %>%
    mutate(across(where(is.numeric), ~ sprintf(fmt = "%0.4f", .x))) %>%
    ungroup() %>%
    select(-c(sim.grps)) %>%
    as.data.frame() %>%
    `colnames<-`(nBeta.nams)

  kbl.Beta <- knitr::kable(
    df.smry.Beta.Dparams3,
    align       = 'lccccccc',
    booktabs    = TRUE,
    format.args = list(big.mark = ",", scientific = FALSE),
    row.names   = FALSE,
    longtable   = TRUE,
    escape      = FALSE,
    format      = "latex",
    linesep     = "\\addlinespace"
  ) %>%
    column_spec(1, width = fl.width(p = 0.20, i = 7)) %>%
    add_header_above(
      header   = c(" " = 2, "Beta distributions from bias parameters" = (length(nBeta.nams) - 2)),
      escape   = FALSE,
      bold     = TRUE,
      line_sep = 0
    ) %>%
    kable_styling(
      html_font     = NULL,
      position      = "left",
      latex_options = c("hold_position")
    ) %>%
    kableExtra::footnote(
      symbol           = ft_note_3.1.1,
      symbol_manual    = rep("-", length(ft_note_3.1.1)),
      threeparttable   = TRUE,
      escape           = FALSE,
      fixed_small_size = TRUE
      )

  if (exists("kbl.Beta")) { message("04_ TABLE 3.1.1 complete") }


  #=============================================================================
  # TABLE 3.1.2 BIAS DUE TO CONFOUNDING
  #=============================================================================

  df.conf.bias <- data.frame(
    scale   = rep("Additive", 2),
    type.MC = c("Does not exist", "Exists, unadjusted"),
    mean.BC = c(smry[, "BC_if.MC.DNE.mean"],
                smry[, "BC_if.MC.Unadj.mean"]),
    estr.BC = c(BC_if_MC_DNE, BC_if_MC_Unadj)
  )

  df.conf.bias2 <- rbind(
    df.conf.bias %>% mutate(across(where(is.numeric), ~ sprintf("%.5f", .x))),
    c("Additive", "Difference",
      nprcnt(n = df.conf.bias[1, "mean.BC"] - df.conf.bias[2, "mean.BC"],
             d = df.conf.bias[1, "mean.BC"], rnd = "%.5f"),
      nprcnt(n = df.conf.bias[1, "estr.BC"] - df.conf.bias[2, "estr.BC"],
             d = df.conf.bias[1, "estr.BC"], rnd = "%.5f"))
  )

  bias.cnames <- c("\\textbf{Exposure Misclassification Status}",
                   expression("mean$(\\hat{Bias}_{conf_{1}} ,..., \\hat{Bias}_{conf_{k}})$"),
                   expression("$\\hat{\\delta}_{c}$"))

  conf.bias.ftnote1 <- paste(fontsmall, "The Does not exist (i.e. absent) row refers to the models where there is no misclassification, whereas Exists, unadjusted refers to the models that have unadjusted exposure misclassification")
  conf.bias.ftnote2 <- paste(fontsmall, "The estimated bias due to confounding is the difference (additive scale) or ratio (multiplicative scale) of the effect estimate adjusted for confounding, compared to the effect estimate not adjusted for confounding")
  conf.bias.ftnote3 <- paste(fontsmall, "On the additive scale, both columns compute the mean of individual realization biases, i.e., $\\\\frac{1}{r}\\\\sum_{i=1}^{r}(\\\\hat{\\\\theta}_{i,\\\\text{unadj}} - \\\\hat{\\\\theta}_{i,\\\\text{adj}})$")
  conf.bias.ftnote4 <- paste(fontsmall, "On the multiplicative scale, both columns compute the mean of individual realization ratios, i.e., $\\\\frac{1}{r}\\\\sum_{i=1}^{r}\\\\frac{\\\\exp(\\\\hat{\\\\theta}_{i,\\\\text{unadj}})}{\\\\exp(\\\\hat{\\\\theta}_{i,\\\\text{adj}})}$")

  ft_note_3.1.2 = c(conf.bias.ftnote1, conf.bias.ftnote2, conf.bias.ftnote3, conf.bias.ftnote4)

  # base table (additive only)
  kbl.BC1 <- knitr::kable(
    df.conf.bias2 %>% select(-matches("scale")),
    digits      = 5,
    align       = c("lcc"),
    longtable   = TRUE,
    booktabs    = TRUE,
    format.args = list(big.mark = ",", scientific = FALSE),
    row.names   = FALSE,
    format      = "latex",
    escape      = FALSE,
    linesep     = "\\addlinespace",
    col.names   = bias.cnames
  ) %>%
    column_spec(1, width = fl.width(p = 0.406, i = 7)) %>%
    row_spec(3, background = "#E2E2E2") %>%
    kableExtra::footnote(
      symbol         = ft_note_3.1.2,
      symbol_manual  = rep("- ",length(ft_note_3.1.2)),
      escape         = FALSE,
      threeparttable = TRUE
    ) %>%
    group_rows(group_label = "Scale: additive ", start_row = 1, end_row = 3) %>%
    add_header_above(
      header   = c(" " = 1, "Amount of bias due to confounding" = 2),
      escape   = FALSE,
      bold     = TRUE,
      line_sep = 0
    ) %>%
    kable_styling(
      font_size     = 10,
      html_font     = NULL,
      position      = "left",
      latex_options = c("hold_position")
      )

  # add multiplicative scale if applicable
  if (measure != "RD") {
    df.cb.temp <- data.frame(
      scale   = rep("Multiplicative", 2),
      type.MC = c("Does not exist", "Exists, unadjusted"),
      mean.BC = c(smry[, "expBC_if.MC.DNE.mean"],
                  smry[, "expBC_if.MC.Unadj.mean"]),
      estr.BC = c(BC_if_MC_DNE_mult, BC_if_MC_Unadj_mult)
    )

    tbl.BC1 <- rbind(
      df.conf.bias2,
      df.cb.temp %>% mutate(across(where(is.numeric), ~ sprintf("%.5f", .x))),
      c("Multiplicative", "Difference",
        nprcnt(n = as.numeric(df.cb.temp[1, "mean.BC"]) - as.numeric(df.cb.temp[2, "mean.BC"]),
               d = as.numeric(df.cb.temp[1, "mean.BC"]), rnd = "%.5f"),
        nprcnt(n = as.numeric(df.cb.temp[1, "estr.BC"]) - as.numeric(df.cb.temp[2, "estr.BC"]),
               d = as.numeric(df.cb.temp[1, "estr.BC"]), rnd = "%.5f"))
    )

    kbl.BC1 <- knitr::kable(
      tbl.BC1 %>% select(-matches("scale")),
      digits      = 5,
      align       = c("lcc"),
      longtable   = TRUE,
      booktabs    = TRUE,
      format.args = list(big.mark = ",", scientific = FALSE),
      row.names   = FALSE,
      format      = "latex",
      escape      = FALSE,
      linesep     = "\\addlinespace",
      col.names   = bias.cnames
    ) %>%
      column_spec(1, width = fl.width(p = 0.406, i = 7)) %>%
      row_spec(c(3, 6), background = "#E2E2E2") %>%
      kable_styling(
        font_size     = 10,
        html_font     = NULL,
        position      = "left",
        latex_options = c("hold_position")
      ) %>%
      kableExtra::footnote(
        symbol         = ft_note_3.1.2,
        symbol_manual  = rep("- ",length(ft_note_3.1.2)),
        escape         = FALSE,
        threeparttable = TRUE
      ) %>%
      add_header_above(
        header   = c(" " = 1, "Amount of bias due to confounding" = 2),
        escape   = FALSE,
        bold     = TRUE,
        line_sep = 0
      ) %>%
      group_rows(group_label = "Scale: additive ",      start_row = 1, end_row = 3) %>%
      group_rows(group_label = "Scale: multiplicative", start_row = 4, end_row = 6)
  }

  if (exists("kbl.BC1")) { message("04_ TABLE 3.1.2 complete") }


  #=============================================================================
  # TABLE 3.1.3 BIAS DUE TO MISCLASSIFICATION
  #=============================================================================

  df.misc.bias <- data.frame(
    scale    = rep("Additive", 2),
    confbias = c("Adjusted", "Unadjusted"),
    mean.MC  = c(smry[, "MC_if.BC.Adj.mean"],
                 smry[, "MC_if.BC.Unadj.mean"]),
    estr.MC  = c(MC_if_BC_Adj, MC_if_BC_Unadj)
  )

  df.misc.bias2 <- rbind(
    df.misc.bias %>% mutate(across(where(is.numeric), ~ sprintf("%.5f", .x))),
    c("Additive", "Difference",
      nprcnt(n = df.misc.bias[1, "mean.MC"] - df.misc.bias[2, "mean.MC"],
             d = df.misc.bias[1, "mean.MC"], rnd = "%.5f"),
      nprcnt(n = df.misc.bias[1, "estr.MC"] - df.misc.bias[2, "estr.MC"],
             d = df.misc.bias[1, "estr.MC"], rnd = "%.5f"))
  )

  bias.mnames <- c("\\textbf{Confounding Bias Status}",
                   expression("mean$(\\hat{Bias}_{misc_{1}} ,..., \\hat{Bias}_{misc_{k}})$"),
                   expression("$\\hat{\\delta}_{m}$"))

  misc.bias.ftnote1 <- paste(fontsmall, "The Adjusted and Unadjusted terms refer to the adjustment status of the confounding bias")
  misc.bias.ftnote2 <- paste(fontsmall, "The estimated bias due to misclassification of the exposure is the difference (additive scale) or ratio (multiplicative scale) of the effect where misclassification does not exist, compared to the effect estimate that is unadjusted for misclassification")
  misc.bias.ftnote3 <- paste(fontsmall, "On the additive scale, both columns compute the mean of individual realization biases, i.e., $\\\\frac{1}{r}\\\\sum_{i=1}^{r}(\\\\hat{\\\\theta}_{i,\\\\text{w/ MC}} - \\\\hat{\\\\theta}_{i,\\\\text{w/o MC}})$")
  misc.bias.ftnote4 <- paste(fontsmall, "On the multiplicative scale, both columns compute the mean of individual realization ratios, i.e., $\\\\frac{1}{r}\\\\sum_{i=1}^{r}\\\\frac{\\\\exp(\\\\hat{\\\\theta}_{i,\\\\text{w/ MC}})}{\\\\exp(\\\\hat{\\\\theta}_{i,\\\\text{w/o MC}})}$")

  ft_note_3.1.3 = c(misc.bias.ftnote1, misc.bias.ftnote2, misc.bias.ftnote3, misc.bias.ftnote4)

  # base table (additive only)
  kbl.MC1 <- knitr::kable(
    df.misc.bias2 %>% select(-matches("scale")),
    digits      = 5,
    align       = c("lcc"),
    longtable   = TRUE,
    booktabs    = TRUE,
    format.args = list(big.mark = ",", scientific = FALSE),
    row.names   = FALSE,
    format      = "latex",
    escape      = FALSE,
    linesep     = "\\addlinespace",
    col.names  = bias.mnames
  ) %>%
    column_spec(1, width = fl.width(p = 0.406, i = 7)) %>%
    row_spec(3, background = "#E2E2E2") %>%
    kableExtra::footnote(
      symbol         = ft_note_3.1.3,
      symbol_manual  = rep("- ",length(ft_note_3.1.3)),
      escape         = FALSE,
      threeparttable = TRUE
    ) %>%
    group_rows(group_label = "Scale: additive ", start_row = 1, end_row = 3) %>%
    add_header_above(
      header   = c(" " = 1, "Amount of bias due to misclassification" = 2),
      escape   = FALSE,
      bold     = TRUE,
      line_sep = 0
    ) %>%
    kable_styling(
      font_size     = 10,
      html_font     = NULL,
      position      = "left",
      latex_options = c("hold_position")
      )

  # add multiplicative scale if applicable
  if (measure != "RD") {
    df.mb.temp <- data.frame(
      scale    = rep("Multiplicative", 2),
      confbias = c("Adjusted", "Unadjusted"),
      mean.MC  = c(smry[, "expMC_if.BC.Adj.mean"],
                   smry[, "expMC_if.BC.Unadj.mean"]),
      estr.MC = c(MC_if_BC_Adj_mult, MC_if_BC_Unadj_mult)
    )

    tbl.MC1 <- rbind(
      df.misc.bias2,
      df.mb.temp %>% mutate(across(where(is.numeric), ~ sprintf("%.5f", .x))),
      c("Multiplicative", "Difference",
        nprcnt(n = as.numeric(df.mb.temp[1, "mean.MC"]) - as.numeric(df.mb.temp[2, "mean.MC"]),
               d = as.numeric(df.mb.temp[1, "mean.MC"]), rnd = "%.5f"),
        nprcnt(n = as.numeric(df.mb.temp[1, "estr.MC"]) - as.numeric(df.mb.temp[2, "estr.MC"]),
               d = as.numeric(df.mb.temp[1, "estr.MC"]), rnd = "%.5f"))
    )

    kbl.MC1 <- knitr::kable(
      tbl.MC1 %>% select(-matches("scale")),
      digits      = 5,
      align       = c("lcc"),
      longtable   = TRUE,
      booktabs    = TRUE,
      format.args = list(big.mark = ",", scientific = FALSE),
      row.names   = FALSE,
      format      = "latex",
      escape      = FALSE,
      linesep     = "\\addlinespace",
      col.names   = bias.mnames
    ) %>%
      column_spec(1, width = fl.width(p = 0.406, i = 7)) %>%
      row_spec(c(3, 6), background = "#E2E2E2") %>%
      kable_styling(
        font_size     = 10,
        html_font     = NULL,
        position      = "left",
        latex_options = c("hold_position")
      ) %>%
      kableExtra::footnote(
        symbol         = ft_note_3.1.3,
        symbol_manual  = rep("- ",length(ft_note_3.1.3)),
        escape         = FALSE,
        threeparttable = TRUE
      ) %>%
      add_header_above(
        header   = c(" " = 1, "Amount of bias due to misclassification" = 2),
        escape   = FALSE,
        bold     = TRUE,
        line_sep = 0
      ) %>%
      group_rows(group_label = "Scale: additive ",      start_row = 1, end_row = 3) %>%
      group_rows(group_label = "Scale: multiplicative", start_row = 4, end_row = 6)
  }

  if (exists("kbl.MC1")) { message("04_ TABLE 3.1.3 complete") }


  #=============================================================================
  # TABLE 3.1.4 TOTAL BIAS - ADDITIVE SCALE
  #=============================================================================

  # build additive scale data frame
  df.totl.bias.add <- data.frame(
    Decomposition = c(
      "Confounding bias (MC does not exist)",
      "Misclassification bias (BC unadjusted)",
      "Sum (Path 1)",
      "",
      "Misclassification bias (BC adjusted)",
      "Confounding bias (MC unadjusted)",
      "Sum (Path 2)",
      "",
      "Total bias (Model 4 $-$ Model 1)"
    ),
    Formula = c(
      "$\\hat{\\beta}_{1}^{(2)} - \\hat{\\beta}_{1}^{(1)}$",
      "$\\hat{\\beta}_{1}^{(4)} - \\hat{\\beta}_{1}^{(2)}$",
      "", "",
      "$\\hat{\\beta}_{1}^{(3)} - \\hat{\\beta}_{1}^{(1)}$",
      "$\\hat{\\beta}_{1}^{(4)} - \\hat{\\beta}_{1}^{(3)}$",
      "", "",
      "$\\hat{\\beta}_{1}^{(4)} - \\hat{\\beta}_{1}^{(1)}$"
    ),
    Estimate = c(
      sprintf("%.5f", BC_if_MC_DNE),
      sprintf("%.5f", MC_if_BC_Unadj),
      sprintf("%.5f", BC_if_MC_DNE + MC_if_BC_Unadj),
      "",
      sprintf("%.5f", MC_if_BC_Adj),
      sprintf("%.5f", BC_if_MC_Unadj),
      sprintf("%.5f", MC_if_BC_Adj + BC_if_MC_Unadj),
      "",
      sprintf("%.5f", Total_Bias_Add)
    )
  )

  # footnotes for additive table
  totl.bias.add.ftnote1 <- paste(fontsmall, "Path 1: Start with true model (Model 1), add confounding bias (Model 2), then add misclassification bias (Model 4)")
  totl.bias.add.ftnote2 <- paste(fontsmall, "Path 2: Start with true model (Model 1), add misclassification bias (Model 3), then add confounding bias (Model 4)")
  totl.bias.add.ftnote3 <- paste(fontsmall, "Both decomposition paths yield identical total bias; the individual components differ based on the order of adjustment")
  totl.bias.add.ftnote4 <- paste(fontsmall, "On the additive scale, biases combine as sums (differences)")

  ft_note_3.1.4 <- c(totl.bias.add.ftnote1, totl.bias.add.ftnote2, totl.bias.add.ftnote3, totl.bias.add.ftnote4)

  kbl.totl.bias.add <- knitr::kable(
    df.totl.bias.add,
    booktabs  = TRUE,
    escape    = FALSE,
    format    = "latex",
    align     = "llr",
    linesep   = "",
    row.names = FALSE,
    col.names = c("Bias Component", "Formula", "Estimate")
  ) %>%
    pack_rows("Path 1: Confounding first, then Misclassification", 1, 3, bold = TRUE) %>%
    pack_rows("Path 2: Misclassification first, then Confounding", 5, 7, bold = TRUE) %>%
    pack_rows("Total", 9, 9, bold = TRUE) %>%
    column_spec(1, width = fl.width(p = 0.68, i = 7)) %>%
    # column_spec(2, width = fl.width(p = 0.35, i = 6.5)) %>%
    # column_spec(3, width = fl.width(p = 0.15, i = 6.5)) %>%
    row_spec(c(3, 7, 9), background = "#E8E8E8") %>%
    kable_styling(
      font_size     = 10,
      html_font     = NULL,
      position      = "left",
      latex_options = c("hold_position")
    ) %>%
    kableExtra::footnote(
      symbol         = ft_note_3.1.4,
      symbol_manual  = rep("- ", length(ft_note_3.1.4)),
      threeparttable = TRUE,
      escape         = FALSE
    )

  if (exists("kbl.totl.bias.add")) { message("04_ TABLE 3.1.4 complete") }

  #=============================================================================
  # TABLE 3.1.4b MODEL REFERENCE TABLE (ADDITIVE)
  #=============================================================================

  # create a reference table with just Models and Estimates (B1-B4 only)
  df.model.ref.add <- data.frame(
    Models          = mods.additive[1:4],
    `Bias Statuses` = c(
    "Confounding adjusted; Misclassification absent",
    "Confounding unadjusted; Misclassification absent",
    "Confounding adjusted; Misclassification unadjusted",
    "Confounding unadjusted; Misclassification unadjusted"
    # "Confounding unadjusted; Misclassification adjusted",
    # "Confounding adjusted; Misclassification adjusted",
    ),
    Estimate        = sprintf("%.5f", as.numeric(smry[c("B1.Estmr", "B2.Estmr", "B3.Estmr", "B4.Estmr")]))
  )

  kbl.model.ref.add <- knitr::kable(
    df.model.ref.add,
    booktabs  = TRUE,
    escape    = FALSE,
    format    = "latex",
    align     = "llr",
    linesep   = "\\addlinespace",
    row.names = FALSE,
    col.names = c("Model", "Bias Statuses", paste0("Estimate ($\\hat{\\beta}_1$)"))
  ) %>%
    column_spec(1, width = fl.width(p = 0.315, i = 7)) %>%
    # column_spec(2, width = fl.width(p = 0.25, i = 6.5)) %>%
    kable_styling(
      font_size     = 9,
      html_font     = NULL,
      position      = "left",
      latex_options = c("hold_position")
    )

  if (exists("kbl.model.ref.add")) { message("04_ TABLE 3.1.4b complete") }

  #=============================================================================
  # TABLE 3.1.5 TOTAL BIAS - MULTIPLICATIVE SCALE (if measure != "RD")
  #=============================================================================

  if (measure != "RD") {

    # build multiplicative scale data frame
    df.totl.bias.mult <- data.frame(
      Decomposition = c(
        "Confounding bias (MC does not exist)",
        "Misclassification bias (BC unadjusted)",
        "Product (Path 1)",
        "",
        "Misclassification bias (BC adjusted)",
        "Confounding bias (MC unadjusted)",
        "Product (Path 2)",
        "",
        "Total bias (Model 4 / Model 1)"
      ),
      Formula = c(
        "$e^{\\hat{\\beta}_{1}^{(2)}} / e^{\\hat{\\beta}_{1}^{(1)}}$",
        "$e^{\\hat{\\beta}_{1}^{(4)}} / e^{\\hat{\\beta}_{1}^{(2)}}$",
        "", "",
        "$e^{\\hat{\\beta}_{1}^{(3)}} / e^{\\hat{\\beta}_{1}^{(1)}}$",
        "$e^{\\hat{\\beta}_{1}^{(4)}} / e^{\\hat{\\beta}_{1}^{(3)}}$",
        "", "",
        "$e^{\\hat{\\beta}_{1}^{(4)}} / e^{\\hat{\\beta}_{1}^{(1)}}$"
      ),
      Estimate = c(
        sprintf("%.5f", BC_if_MC_DNE_mult),
        sprintf("%.5f", MC_if_BC_Unadj_mult),
        sprintf("%.5f", BC_if_MC_DNE_mult * MC_if_BC_Unadj_mult),
        "",
        sprintf("%.5f", MC_if_BC_Adj_mult),
        sprintf("%.5f", BC_if_MC_Unadj_mult),
        sprintf("%.5f", MC_if_BC_Adj_mult * BC_if_MC_Unadj_mult),
        "",
        sprintf("%.5f", Total_Bias_Mult)
      )
    )

    # footnotes for multiplicative table
    totl.bias.mult.ftnote1 <- paste(fontsmall, "Path 1: Start with true model (Model 1), add confounding bias (Model 2), then add misclassification bias (Model 4)")
    totl.bias.mult.ftnote2 <- paste(fontsmall, "Path 2: Start with true model (Model 1), add misclassification bias (Model 3), then add confounding bias (Model 4)")
    totl.bias.mult.ftnote3 <- paste(fontsmall, "Both decomposition paths yield identical total bias; the individual components differ based on the order of adjustment")
    totl.bias.mult.ftnote4 <- paste(fontsmall, "On the multiplicative scale, biases combine as products (ratios) rather than sums")
    totl.bias.mult.ftnote5 <- paste(fontsmall, "A bias ratio $<1$ scales the estimate down; $>1$ scales it up. Whether this moves toward or away from the null depends on the direction of the true effect")

    ft_note_3.1.5 <- c(totl.bias.mult.ftnote1, totl.bias.mult.ftnote2, totl.bias.mult.ftnote3, totl.bias.mult.ftnote4, totl.bias.mult.ftnote5)

    kbl.totl.bias.mult <- knitr::kable(
      df.totl.bias.mult,
      booktabs  = TRUE,
      escape    = FALSE,
      format    = "latex",
      align     = "llr",
      linesep   = "",
      row.names = FALSE,
      col.names = c("Bias Component", "Formula", "Estimate")
    ) %>%
      pack_rows("Path 1: Confounding first, then Misclassification", 1, 3, bold = TRUE) %>%
      pack_rows("Path 2: Misclassification first, then Confounding", 5, 7, bold = TRUE) %>%
      pack_rows("Total", 9, 9, bold = TRUE) %>%
      column_spec(1, width = fl.width(p = 0.68, i = 7)) %>%
      # column_spec(2, width = fl.width(p = 0.35, i = 6.5)) %>%
      # column_spec(3, width = fl.width(p = 0.15, i = 6.5)) %>%
      row_spec(c(3, 7, 9), background = "#E8E8E8") %>%
      kable_styling(
        font_size     = 10,
        html_font     = NULL,
        position      = "left",
        latex_options = c("hold_position")
      ) %>%
      kableExtra::footnote(
        symbol         = ft_note_3.1.5,
        symbol_manual  = rep("- ", length(ft_note_3.1.5)),
        threeparttable = TRUE,
        escape         = FALSE
      )

    if (exists("kbl.totl.bias.mult")) { message("04_ TABLE 3.1.5 complete") }

    #=============================================================================
    # TABLE 3.1.5b MODEL REFERENCE TABLE (MULTIPLICATIVE)
    #=============================================================================

    # use geometric mean estimates for the reference table
    df.model.ref.mult <- data.frame(
      Models          = mods.multiplicative[1:4],
      `Bias Statuses` = c(
        "Confounding adjusted; Misclassification absent",
        "Confounding unadjusted; Misclassification absent",
        "Confounding adjusted; Misclassification unadjusted",
        "Confounding unadjusted; Misclassification unadjusted"
        # "Confounding unadjusted; Misclassification adjusted",
        # "Confounding adjusted; Misclassification adjusted",
      ),
      Estimate        = sprintf("%.5f", c(
        exp(as.numeric(smry["B1.Estmr"])),
        exp(as.numeric(smry["B2.Estmr"])),
        exp(as.numeric(smry["B3.Estmr"])),
        exp(as.numeric(smry["B4.Estmr"]))
      ))
    )

    kbl.model.ref.mult <- knitr::kable(
      df.model.ref.mult,
      booktabs  = TRUE,
      escape    = FALSE,
      format    = "latex",
      align     = "llc",
      linesep   = "\\addlinespace",
      row.names = FALSE,
      col.names = c("Model", "Bias Statuses", paste0("Estimate ($e^{\\hat{\\beta}_1}$)"))
    ) %>%
      column_spec(1, width = fl.width(p = 0.315, i = 7)) %>%
      # column_spec(2, width = fl.width(p = 0.25, i = 6.5)) %>%
      kable_styling(
        font_size     = 9,
        html_font     = NULL,
        position      = "left",
        latex_options = c("hold_position")
      )

    if (exists("kbl.model.ref.mult")) { message("04_ TABLE 3.1.5b complete") }
  }


  #=============================================================================
  # BIAS COMPARISON INTERPRETATION TEXT (for Rmd)
  #=============================================================================

  # pure biases (both relative to Model 1)
  BC_pure <- BC_if_MC_DNE      # B2 - B1 (confounding bias when MC doesn't exist)
  MC_pure <- MC_if_BC_Adj      # B3 - B1 (MC bias when BC is adjusted)

  # direction text
  BC_direction <- ifelse(BC_pure > 0, "away from the null (positive)",
                         ifelse(BC_pure < 0, "toward the null (negative)", "no bias"))
  MC_direction <- ifelse(MC_pure > 0, "away from the null (positive)",
                         ifelse(MC_pure < 0, "toward the null (negative)", "no bias"))

  # same or opposite direction?
  same_direction <- (BC_pure * MC_pure) > 0

  if (same_direction) {
    direction_text <- paste0(
      "act in the **same direction** (both ",
      ifelse(BC_pure > 0, "away from", "toward"),
      " the null), so the biases **compound**. The total bias (",
      sprintf("%.3f", Total_Bias_Add),
      ") is approximately the sum of the individual biases (",
      sprintf("%.3f", BC_pure), " + ", sprintf("%.3f", MC_pure), " = ",
      sprintf("%.3f", BC_pure + MC_pure), ")."
    )
  } else {
    direction_text <- paste0(
      "act in **opposite directions** (confounding bias is ",
      sprintf("%.3f", BC_pure),
      ", misclassification bias is ",
      sprintf("%.3f", MC_pure),
      "), so they **partially offset**. The total bias (",
      sprintf("%.3f", Total_Bias_Add),
      ") reflects the net of these opposing effects (",
      sprintf("%.3f", BC_pure), " + ", sprintf("%.3f", MC_pure), " = ",
      sprintf("%.3f", BC_pure + MC_pure), ")."
    )
  }

  # create interpretation object for export
  bias_interpretation <- list(
    # pure biases (relative to Model 1)
    BC_pure          = BC_pure,
    MC_pure          = MC_pure,
    # path 1 values
    BC_if_MC_DNE     = BC_if_MC_DNE,
    MC_if_BC_Unadj   = MC_if_BC_Unadj,
    # path 2 values
    MC_if_BC_Adj     = MC_if_BC_Adj,
    BC_if_MC_Unadj   = BC_if_MC_Unadj,
    # total
    Total_Bias_Add   = Total_Bias_Add,
    # direction
    BC_direction     = BC_direction,
    MC_direction     = MC_direction,
    same_direction   = same_direction,
    direction_text   = direction_text
  )

  # add multiplicative if applicable
  if (measure != "RD") {
    BC_pure_mult <- BC_if_MC_DNE_mult
    MC_pure_mult <- MC_if_BC_Adj_mult

    # on multiplicative scale: <1 scales down, >1 scales up
    BC_direction_mult <- ifelse(BC_pure_mult < 1, "scales the estimate down (ratio < 1)",
                                ifelse(BC_pure_mult > 1, "scales the estimate up (ratio > 1)", "no scaling"))
    MC_direction_mult <- ifelse(MC_pure_mult < 1, "scales the estimate down (ratio < 1)",
                                ifelse(MC_pure_mult > 1, "scales the estimate up (ratio > 1)", "no scaling"))

    # same direction on multiplicative = both <1 or both >1
    same_direction_mult <- ((BC_pure_mult < 1) & (MC_pure_mult < 1)) |
                           ((BC_pure_mult > 1) & (MC_pure_mult > 1))

    if (same_direction_mult) {
      direction_text_mult <- paste0(
        "act in the **same direction** (both ",
        ifelse(BC_pure_mult < 1, "scale down", "scale up"),
        "), so the biases **compound** multiplicatively."
      )
    } else {
      direction_text_mult <- paste0(
        "act in **opposite directions** (one scales up, one scales down), ",
        "so they **partially offset** multiplicatively."
      )
    }

    bias_interpretation$BC_pure_mult        <- BC_pure_mult
    bias_interpretation$MC_pure_mult        <- MC_pure_mult
    bias_interpretation$BC_direction_mult   <- BC_direction_mult
    bias_interpretation$MC_direction_mult   <- MC_direction_mult
    bias_interpretation$same_direction_mult <- same_direction_mult
    bias_interpretation$direction_text_mult <- direction_text_mult
    bias_interpretation$Total_Bias_Mult     <- Total_Bias_Mult
  }


  #=============================================================================
  # TABLE 3.1.6 PBA EFFECTIVENESS - BIAS CORRECTION EVALUATION
  #=============================================================================

  # PBA model estimates
  B5_est <- as.numeric(smry["B5.Estmr"])   # PBA, confounding unadjusted
  B6_est <- as.numeric(smry["B6.Estmr"])   # PBA, confounding adjusted

  # target estimates (what PBA should recover)
  B1_est <- as.numeric(smry["B1.Estmr"])   # Causal effect (target for B6)
  B2_est <- as.numeric(smry["B2.Estmr"])   # Marginal effect (target for B5)

  # biased estimates (before PBA)
  B3_est <- as.numeric(smry["B3.Estmr"])   # MC present, BC adjusted
  B4_est <- as.numeric(smry["B4.Estmr"])   # MC present, BC unadjusted

  # compute bias components
  # original MC bias (what PBA should remove)
  MC_bias_BC_adj   <- B3_est - B1_est      # MC bias when confounding adjusted
  MC_bias_BC_unadj <- B4_est - B2_est      # MC bias when confounding unadjusted

  # residual bias after PBA (how much bias remains)
  PBA_residual_BC_adj   <- B6_est - B1_est # Should be ≈ 0 if PBA fully corrects
  PBA_residual_BC_unadj <- B5_est - B2_est # Should be ≈ 0 if PBA fully corrects

  # bias removed by PBA
  MC_bias_removed_BC_adj   <- B3_est - B6_est  # How much MC bias PBA removed (conf adj)
  MC_bias_removed_BC_unadj <- B4_est - B5_est  # How much MC bias PBA removed (conf unadj)

  # percent of MC bias corrected
  pct_corrected_BC_adj   <- ifelse(MC_bias_BC_adj != 0,   100 * MC_bias_removed_BC_adj   / abs(MC_bias_BC_adj),   NA)
  pct_corrected_BC_unadj <- ifelse(MC_bias_BC_unadj != 0, 100 * MC_bias_removed_BC_unadj / abs(MC_bias_BC_unadj), NA)

  # build additive scale data frame
  df.pba.effect.add <- data.frame(
    Component = c(
      "Original MC bias (before PBA)",
      "Bias removed by PBA",
      "Residual bias (after PBA)",
      "Percent of MC bias corrected",
      "",
      "Original MC bias (before PBA)",
      "Bias removed by PBA",
      "Residual bias (after PBA)",
      "Percent of MC bias corrected"
    ),
    Formula = c(
      "$\\hat{\\beta}_{1}^{(3)} - \\hat{\\beta}_{1}^{(1)}$",
      "$\\hat{\\beta}_{1}^{(3)} - \\hat{\\beta}_{1}^{(6)}$",
      "$\\hat{\\beta}_{1}^{(6)} - \\hat{\\beta}_{1}^{(1)}$",
      "",
      "",
      "$\\hat{\\beta}_{1}^{(4)} - \\hat{\\beta}_{1}^{(2)}$",
      "$\\hat{\\beta}_{1}^{(4)} - \\hat{\\beta}_{1}^{(5)}$",
      "$\\hat{\\beta}_{1}^{(5)} - \\hat{\\beta}_{1}^{(2)}$",
      ""
    ),
    Estimate = c(
      sprintf("%.5f", MC_bias_BC_adj),
      sprintf("%.5f", MC_bias_removed_BC_adj),
      sprintf("%.5f", PBA_residual_BC_adj),
      sprintf("%.1f\\%%", pct_corrected_BC_adj),
      "",
      sprintf("%.5f", MC_bias_BC_unadj),
      sprintf("%.5f", MC_bias_removed_BC_unadj),
      sprintf("%.5f", PBA_residual_BC_unadj),
      sprintf("%.1f\\%%", pct_corrected_BC_unadj)
    )
  )

  pba.effect.ftnote1 <- paste(fontsmall, "Confounding adjusted: Model 6 (PBA + C) attempts to recover Model 1 (true causal effect)")
  pba.effect.ftnote2 <- paste(fontsmall, "Confounding unadjusted: Model 5 (PBA only) attempts to recover Model 2 (marginal/confounded effect)")
  pba.effect.ftnote3 <- paste(fontsmall, "Residual bias near zero indicates successful bias correction; large residual indicates incomplete correction")
  pba.effect.ftnote4 <- paste(fontsmall, "Percent corrected $>$ 100\\\\% indicates over-correction; $<$ 100\\\\% indicates under-correction")

  ft_note_3.1.6 <- c(pba.effect.ftnote1, pba.effect.ftnote2, pba.effect.ftnote3, pba.effect.ftnote4)

  kbl.pba.effect.add <- knitr::kable(
    df.pba.effect.add,
    booktabs  = TRUE,
    escape    = FALSE,
    format    = "latex",
    align     = "lcc",
    linesep   = "",
    row.names = FALSE,
    col.names = c("Component", "Formula", "Estimate")
  ) %>%
    pack_rows("Confounding Adjusted: Model 6 vs Model 1 (target)",   1, 4, bold = TRUE) %>%
    pack_rows("Confounding Unadjusted: Model 5 vs Model 2 (target)", 6, 9, bold = TRUE) %>%
    column_spec(1, width = fl.width(p = 0.68, i = 7)) %>%
    # column_spec(2, width = fl.width(p = 0.35, i = 6.5)) %>%
    # column_spec(3, width = fl.width(p = 0.20, i = 6.5)) %>%
    row_spec(c(3, 4, 8, 9), background = "#E8E8E8") %>%
    kable_styling(
      font_size     = 10,
      html_font     = NULL,
      position      = "left",
      latex_options = c("hold_position")
    ) %>%
    kableExtra::footnote(
      symbol         = ft_note_3.1.6,
      symbol_manual  = rep("- ", length(ft_note_3.1.6)),
      threeparttable = TRUE,
      escape         = FALSE
    )

  if (exists("kbl.pba.effect.add")) { message("04_ TABLE 3.1.6 complete") }


  #=============================================================================
  # TABLE 3.1.7 PBA EFFECTIVENESS - MULTIPLICATIVE SCALE (if measure != "RD")
  #=============================================================================

  if (measure != "RD") {

    # multiplicative estimates (geometric means)
    B1_mult <- exp(B1_est)
    B2_mult <- exp(B2_est)
    B3_mult <- exp(B3_est)
    B4_mult <- exp(B4_est)
    B5_mult <- exp(B5_est)
    B6_mult <- exp(B6_est)

    # original MC bias (as ratios)
    MC_bias_BC_adj_mult   <- B3_mult / B1_mult
    MC_bias_BC_unadj_mult <- B4_mult / B2_mult

    # residual bias after PBA (as ratios)
    PBA_residual_BC_adj_mult   <- B6_mult / B1_mult  # should be ~ 1 if fully corrected
    PBA_residual_BC_unadj_mult <- B5_mult / B2_mult  # should be ~ 1 if fully corrected

    # bias removed by PBA (as ratios)
    MC_bias_removed_BC_adj_mult   <- B3_mult / B6_mult
    MC_bias_removed_BC_unadj_mult <- B4_mult / B5_mult

    # build multiplicative scale data frame
    df.pba.effect.mult <- data.frame(
      Component = c(
        "Original MC bias (before PBA)",
        "Bias removed by PBA",
        "Residual bias (after PBA)",
        "",
        "Original MC bias (before PBA)",
        "Bias removed by PBA",
        "Residual bias (after PBA)"
      ),
      Formula = c(
        "$e^{\\hat{\\beta}_{1}^{(3)}} / e^{\\hat{\\beta}_{1}^{(1)}}$",
        "$e^{\\hat{\\beta}_{1}^{(3)}} / e^{\\hat{\\beta}_{1}^{(6)}}$",
        "$e^{\\hat{\\beta}_{1}^{(6)}} / e^{\\hat{\\beta}_{1}^{(1)}}$",
        "",
        "$e^{\\hat{\\beta}_{1}^{(4)}} / e^{\\hat{\\beta}_{1}^{(2)}}$",
        "$e^{\\hat{\\beta}_{1}^{(4)}} / e^{\\hat{\\beta}_{1}^{(5)}}$",
        "$e^{\\hat{\\beta}_{1}^{(5)}} / e^{\\hat{\\beta}_{1}^{(2)}}$"
      ),
      Estimate = c(
        sprintf("%.5f", MC_bias_BC_adj_mult),
        sprintf("%.5f", MC_bias_removed_BC_adj_mult),
        sprintf("%.5f", PBA_residual_BC_adj_mult),
        "",
        sprintf("%.5f", MC_bias_BC_unadj_mult),
        sprintf("%.5f", MC_bias_removed_BC_unadj_mult),
        sprintf("%.5f", PBA_residual_BC_unadj_mult)
      )
    )

    pba.effect.mult.ftnote1 <- paste(fontsmall, "Confounding adjusted: Model 6 (PBA + C) attempts to recover Model 1 (true causal effect)")
    pba.effect.mult.ftnote2 <- paste(fontsmall, "Confounding unadjusted: Model 5 (PBA only) attempts to recover Model 2 (marginal/confounded effect)")
    pba.effect.mult.ftnote3 <- paste(fontsmall, "Residual bias ratio near 1.0 indicates successful bias correction")
    pba.effect.mult.ftnote4 <- paste(fontsmall, "Ratio $>$ 1 indicates over-correction (PBA estimate too high); $<$ 1 indicates under-correction (PBA estimate too low)")

    ft_note_3.1.7 <- c(pba.effect.mult.ftnote1, pba.effect.mult.ftnote2, pba.effect.mult.ftnote3, pba.effect.mult.ftnote4)

    kbl.pba.effect.mult <- knitr::kable(
      df.pba.effect.mult,
      booktabs  = TRUE,
      escape    = FALSE,
      format    = "latex",
      align     = "lcc",
      linesep   = "",
      row.names = FALSE,
      col.names = c("Component", "Formula", "Estimate")
    ) %>%
      pack_rows("Confounding Adjusted: Model 6 vs Model 1 (target)", 1, 3, bold = TRUE) %>%
      pack_rows("Confounding Unadjusted: Model 5 vs Model 2 (target)", 5, 7, bold = TRUE) %>%
      column_spec(1, width = fl.width(p = 0.68, i = 7)) %>%
      # column_spec(2, width = fl.width(p = 0.35, i = 6.5)) %>%
      # column_spec(3, width = fl.width(p = 0.20, i = 6.5)) %>%
      row_spec(c(3, 7), background = "#E8E8E8") %>%
      kable_styling(
        font_size     = 10,
        html_font     = NULL,
        position      = "left",
        latex_options = c("hold_position")
      ) %>%
      kableExtra::footnote(
        symbol         = ft_note_3.1.7,
        symbol_manual  = rep("- ", length(ft_note_3.1.7)),
        threeparttable = TRUE,
        escape         = FALSE
      )

    if (exists("kbl.pba.effect.mult")) { message("04_ TABLE 3.1.7 complete") }
  }


  #=============================================================================
  # PBA EFFECTIVENESS INTERPRETATION (for Rmd)
  #=============================================================================

  pba_interpretation <- list(
    # additive scale
    MC_bias_BC_adj           = MC_bias_BC_adj,
    MC_bias_BC_unadj         = MC_bias_BC_unadj,
    MC_bias_removed_BC_adj   = MC_bias_removed_BC_adj,
    MC_bias_removed_BC_unadj = MC_bias_removed_BC_unadj,
    PBA_residual_BC_adj      = PBA_residual_BC_adj,
    PBA_residual_BC_unadj    = PBA_residual_BC_unadj,
    pct_corrected_BC_adj     = pct_corrected_BC_adj,
    pct_corrected_BC_unadj   = pct_corrected_BC_unadj,
    # estimates
    B1_est = B1_est, B2_est = B2_est, B3_est = B3_est,
    B4_est = B4_est, B5_est = B5_est, B6_est = B6_est
  )

  # add multiplicative if applicable
  if (measure != "RD") {
    pba_interpretation$MC_bias_BC_adj_mult        <- MC_bias_BC_adj_mult
    pba_interpretation$MC_bias_BC_unadj_mult      <- MC_bias_BC_unadj_mult
    pba_interpretation$PBA_residual_BC_adj_mult   <- PBA_residual_BC_adj_mult
    pba_interpretation$PBA_residual_BC_unadj_mult <- PBA_residual_BC_unadj_mult
  }


  #=============================================================================
  # TABLE 3.2.1 Impossible values for se and sp bias parameters
  #=============================================================================

  tot <- n_pba_iters * n_realizations

  df.smry.PBA.parameters <- with(df.PBA.parameters,
                                 data.frame(
                                   Bias.Parameters = c("sensitivity", "specificity"),
                                   NAs = c(nprcnt(se.NAs,   tot, "%.4f"), nprcnt(sp.NAs,   tot, "%.4f")),
                                   gt1 = c(nprcnt(se.gt1,   tot, "%.4f"), nprcnt(sp.gt1,   tot, "%.4f")),
                                   Tot = c(nprcnt(se.total, tot, "%.4f"), nprcnt(sp.total, tot, "%.4f"))
                                 ))

  imp1.cnames <- c("\\textbf{Bias Parameters}",
                   linebreak("\\textbf{NA} \n (freq, \\%)",    align = "c"),
                   linebreak("\\textbf{> 1} \n (freq, \\%)",   align = "c"),
                   linebreak("\\textbf{Total} \n (freq, \\%)", align = "c"))

  ft_note_3.2.1 <- c(paste(fontsmall, "Impossible cells values are any of the following, NA, NaN, ( - ), or ( 0 )"),
                     paste(fontsmall, "All rounded to three decimals places"))

  kbl.imp1 <- knitr::kable(
    df.smry.PBA.parameters,
    align       = 'lccc',
    longtable   = TRUE,
    booktabs    = TRUE,
    format.args = list(big.mark = ",", scientific = FALSE),
    row.names   = FALSE,
    escape      = FALSE,
    col.names   = imp1.cnames,
    format      = "latex",
    linesep     = "\\addlinespace"
  ) %>%
    column_spec(1, width = fl.width(p = 0.20, i = 7)) %>%
    kableExtra::footnote(
      symbol         = ft_note_3.2.1,
      symbol_manual  = rep("- ",length(ft_note_3.2.1)),
      threeparttable = TRUE,
      escape         = FALSE
      )

  if (exists("kbl.imp1")) { message("04_ TABLE 3.2.1 complete") }


  #=============================================================================
  # TABLE 3.2.2 Impossible cell counts/values for adjusted cells within PBA
  #=============================================================================

  ba.counts <- df.PBA.impossibles[, paste0(c("a", "b", "c", "d"), "c")]
  ec.counts <- df.PBA.impossibles[, paste0(c("a", "b", "c", "d"), "b")]
  denom.cts <- n_pba_iters * n_realizations

  df.smry.imposs.cells <- cbind.data.frame(

    type = c("frequency", "percent"),

    # bias-adjusted cells (subscript c)
    a1 = c(ba.counts$ac, sprintf("%.3f", 100 * ba.counts$ac / denom.cts)),
    b1 = c(ba.counts$bc, sprintf("%.3f", 100 * ba.counts$bc / denom.cts)),
    c1 = c(ba.counts$cc, sprintf("%.3f", 100 * ba.counts$cc / denom.cts)),
    d1 = c(ba.counts$dc, sprintf("%.3f", 100 * ba.counts$dc / denom.cts)),
    T1 = c(df.PBA.impossibles$bc_rows_dropped, sprintf("%.3f", 100 * df.PBA.impossibles$bc_rows_dropped / denom.cts)),

    # expected cells (subscript b)
    a2 = c(ec.counts$ab, sprintf("%.3f", 100 * ec.counts$ab / denom.cts)),
    b2 = c(ec.counts$bb, sprintf("%.3f", 100 * ec.counts$bb / denom.cts)),
    c2 = c(ec.counts$cb, sprintf("%.3f", 100 * ec.counts$cb / denom.cts)),
    d2 = c(ec.counts$db, sprintf("%.3f", 100 * ec.counts$db / denom.cts)),
    T2 = c(df.PBA.impossibles$ec_rows_dropped, sprintf("%.3f", 100 * df.PBA.impossibles$ec_rows_dropped / denom.cts))
  )

  imp2.cnames <- c("\\textbf{Impossible cells}",
                   "a\\textsubscript{1}", "b\\textsubscript{1}", "c\\textsubscript{1}", "d\\textsubscript{1}", "Rows\\textsubscript{1}",
                   "a\\textsubscript{2}", "b\\textsubscript{2}", "c\\textsubscript{2}", "d\\textsubscript{2}", "Rows\\textsubscript{2}")

  ft_note_3.2.2_num <- c(
    paste(fontsmall, "$a_1$-$d_1$ represent cells in a 2x2 table after including the uncertainty around the bias parameters"),
    paste(fontsmall, "$a_3$-$d_2$ represent cells in a 2x2 table after including the uncertainty from the expected cell counts"),
    paste(fontsmall, "a cells: cases, exposed; b cells: cases, unexposed; c cells: non-cases, exposed; d cells: non-cases, unexposed") )

  ft_note_3.2.2_sym <- c(
    paste0(fontsmall, " Each cell or measure was generated to be a vector (without NA/NaNs) of length ", fmt_total_iters, " ($k * m$)"),
    paste0(fontsmall, " PBA observations dropped (rows with $\\\\ge 1$ impossible cell): ",fmt_pba_imposs, " (", sprintf("%.4f", 100 * n_pba_imposs / denom.cts), "\\\\%) among $k * m$"),
    paste(fontsmall,  "Removed observations (rows) include those where any of $a_1:d_1 \\\\le 0$ or any of $a_2:d_2 \\\\le 0$"),
    paste(fontsmall,  "The 2x2 table arrangement (case status as rows) from: Modern Epidemiology 4th, Ed") )

  kbl.imp2 <- knitr::kable(
    df.smry.imposs.cells,
    align       = 'lcccccccccc',
    longtable   = TRUE,
    booktabs    = TRUE,
    format.args = list(big.mark = ",", scientific = FALSE),
    row.names   = FALSE,
    escape      = FALSE,
    col.names   = imp2.cnames,
    format      = "latex",
    linesep     = "\\addlinespace"
  ) %>%
    column_spec(1, width = fl.width(p = 0.20, i = 7)) %>%
    add_header_above(
      header   = c(" " = 1, "Bias-adjusted cell frequencies" = 5, "Expected cells and cell counts" = 5),
      escape   = FALSE,
      bold     = TRUE,
      line_sep = 0,
    ) %>%
    kable_styling(
      font_size     = 10,
      html_font     = NULL,
      position      = "left",
      latex_options = c("hold_position")
    ) %>%
    kableExtra::footnote(
      number         = ft_note_3.2.2_num,
      symbol         = ft_note_3.2.2_sym,
      symbol_manual  = rep("- ",length(ft_note_3.2.2_sym)),
      escape         = FALSE,
      threeparttable = TRUE
    )

  if (exists("kbl.imp2")) { message("04_ TABLE 3.2.2 complete") }


################################################################################
#
# SECTION 4. SIMULATION QUALITY CONTROL
#
################################################################################

  #=============================================================================
  # TABLE 4.1.1 COMPARISON OF COMPUTATION TYPES OF MSE
  #=============================================================================

  df.comp.MSE.comps <- data.frame(
    Models    = c(mods.additive),
    MSE.defn  = as.numeric(smry[c("B1.Estmr.MSE",  "B2.Estmr.MSE",  "B3.Estmr.MSE",  "B4.Estmr.MSE",  "B5.Estmr.MSE2",  "B5.Estmr.MSE",  "B6.Estmr.MSE")]),
    MSE.defn2 = as.numeric(smry[c("B1.Estmr.sd",   "B2.Estmr.sd",   "B3.Estmr.sd",   "B4.Estmr.sd",   "B5.Estmr.sd2",   "B5.Estmr.sd",   "B6.Estmr.sd")])^2 +
                as.numeric(smry[c("B1.Estmr.bias", "B2.Estmr.bias", "B3.Estmr.bias", "B4.Estmr.bias", "B5.Estmr.bias2", "B5.Estmr.bias", "B6.Estmr.bias")])^2
  )
  df.comp.MSE.comps$Difference <- df.comp.MSE.comps$MSE.defn - df.comp.MSE.comps$MSE.defn2

  MSE.ftnote1 <- paste(fontsmall, "MSE computed as $\\\\frac{1}{k}\\\\sum_{j=1}^{k} (\\\\bar{\\\\theta}_j - \\\\theta)^2$")
  MSE.ftnote2 <- paste(fontsmall, "MSE computed as $sd(\\\\hat{\\\\theta}_k)^2 + bias(\\\\hat{\\\\theta}_k)^2$")

  ft_note_4.1.1 <- c(MSE.ftnote1, MSE.ftnote2)

  kbl.MSE1 <- knitr::kable(
    df.comp.MSE.comps %>% mutate(across(where(is.numeric), ~ sprintf("%.5f", .x))),
    align       = 'lccc',
    longtable   = TRUE,
    booktabs    = TRUE,
    format.args = list(big.mark = ",", scientific = FALSE),
    row.names   = FALSE,
    escape      = FALSE,
    format      = "latex",
    linesep     = "\\addlinespace",
    col.names   = c(" ",
                  expression("$\\frac{1}{k}\\sum_{j=1}^{k}(\\bar{\\theta}_j - \\theta)^{2}$"),
                  expression("$sd(\\hat{\\theta}_{k})^{2} + bias(\\hat{\\theta}_{k})^{2}$"),
                  "Difference")
  ) %>%
    column_spec(1, width = fl.width(p = 0.42, i = 7)) %>%
    kableExtra::footnote(
      symbol         = ft_note_4.1.1,
      symbol_manual  = rep("- ",length(ft_note_4.1.1)),
      escape         = FALSE,
      threeparttable = TRUE
    ) %>%
    kable_styling(
      font_size     = 10,
      html_font     = NULL,
      position      = "left",
      latex_options = c("hold_position", "striped")
      )

  if (exists("kbl.MSE1")) { message("04_ TABLE 4.1.1 complete") }


  #=============================================================================
  # TABLE 4.2.1 MEAN SD VS STANDARD ERROR OF ESTIMATES
  #=============================================================================

  # get SD of estimates (additive scale only, exclude exponentiated)
  sd.ste.add.means <- smry %>%
    select(contains("Estmr.sd")) %>%
    select(!contains("exp"))

  # get mean of standard errors from all realizations
  sd.ste.add.rslts <- all_real %>%
    select(ends_with("ste")) %>%
    select(!contains("exp")) %>%
    summarise(across(everything(), ~ mean(.x)))

  df.stderrs <- data.frame(
    stderr.of.ests  = matrix(as.numeric(sd.ste.add.means), ncol = 1),
    mean.of.stderrs = matrix(as.numeric(sd.ste.add.rslts), ncol = 1)
  )

  df.stderrs <- df.stderrs %>%
    mutate(
      raw   = stderr.of.ests - mean.of.stderrs,
      prcnt = ((stderr.of.ests - mean.of.stderrs) / stderr.of.ests) * 100
    ) %>%
    mutate(across(where(is.numeric), ~ sprintf("%.5f", .x)))

  rownames(df.stderrs) <- mods.additive

  sd.cnames <- c(
    expression("sd$(\\hat{\\beta_1}_j ,..., \\hat{\\beta_1}_k)$"),
    expression("mean$(\\hat{\\sigma}_j ,..., \\hat{\\sigma}_k)$"),
    "raw",
    "$\\%$"
  )

  kbl.sd1 <- knitr::kable(
    df.stderrs,
    digits      = 5,
    align       = 'cccr',
    longtable   = TRUE,
    booktabs    = TRUE,
    format.args = list(big.mark = ",", scientific = FALSE),
    row.names   = TRUE,
    escape      = FALSE,
    format      = "latex",
    linesep     = "\\addlinespace",
    col.names   = sd.cnames
  ) %>%
    column_spec(1, width = fl.width(p = 0.41, i = 7)) %>%
    kable_styling(
      font_size     = 10,
      html_font     = NULL,
      position      = "left",
      latex_options = c("hold_position", "striped")
    ) %>%
    add_header_above(
      header   = c(" " = 3, "Difference" = 2),
      escape   = FALSE,
      bold     = TRUE,
      line_sep = 0
      )

  if (exists("kbl.sd1")) { message("04_ TABLE 4.2.1 complete") }


################################################################################
#
# SECTION 5. APPENDIX
#
################################################################################

  #=============================================================================
  # TABLE 5.1.1 KEYWORDS AND PHRASES
  #=============================================================================

  seed.track.only <- if(!is.integer(seed.chosen)) "not tracked" else seed.chosen

  df.appendix <- data.frame(
    define = c("Bern", "seed"),
    explain = c(
      "Bernoulli",
      paste0("The seed was randomly set using R code \\texttt{sample.int(.Machine\\$integer.max,1)}. For reproduction, the recorded value was ", seed.track.only)
    )
  )
  rownames(df.appendix) <- paste0(1:nrow(df.appendix), ":")
  kwApp1.1 <- 0.27

  kbl.keywords <- knitr::kable(
    df.appendix,
    format      = "latex",
    digits      = 5,
    align       = c("ll"),
    longtable   = TRUE,
    booktabs    = TRUE,
    format.args = list(big.mark = ",", scientific = FALSE),
    row.names   = FALSE,
    escape      = FALSE,
    linesep     = "\\addlinespace",
    col.names   = c("Term or Phrase", "Description, Explanation, or Full-form")
  ) %>%
    row_spec(0, bold = TRUE) %>%
    column_spec(1, width = fl.width(p = kwApp1.1, i = 6.02), italic = TRUE) %>%
    column_spec(2, width = fl.width(p = (1 + 0.021 - kwApp1.1), i = 6.02)) %>%
    kable_styling(
      font_size     = 10,
      html_font     = NULL,
      position      = "left",
      latex_options = c("hold_position")
    )

  if (exists("kbl.keywords")) { message("04_ TABLE 5.1.1 complete") }


  #=============================================================================
  # TABLE 5.2.1 EVALUATION CRITERIA AND EQUATIONS
  #=============================================================================

  criteria.df <- data.frame(
    Criterion  = c("Estimate", "Bias", "Variance", "MSE", "Coverage"),
    Definition = c(
      '$E(\\bar{\\theta}_{k}) = \\theta$',
      '$E(\\bar{\\theta}_{k}) - \\theta$',
      '$E[(\\hat{\\theta}_{r} - \\bar{\\theta}_{k})^{2}]$',
      '$E[(\\hat{\\theta}_{r} - \\theta)^{2}]$',
      '$P(\\theta \\in CI_{1-\\alpha})$'
    ),
    Equation = c(
      '$\\frac{1}{k} \\sum_{r=1}^{k} \\hat{\\theta}_{r} = \\bar{\\theta}_{k}$',
      '$\\frac{1}{k} \\sum_{r=1}^{k} \\hat{\\theta}_{r} - \\theta = \\bar{\\theta}_{k} - \\theta$',
      '$\\frac{1}{k} \\sum_{r=1}^{k} (\\hat{\\theta}_{r} - \\bar{\\theta}_{k})^{2} = \\hat{\\sigma}_{\\bar{\\theta}_k}^{2}$',
      '$\\frac{1}{k} \\sum_{r=1}^{k} (\\hat{\\theta}_{r} - \\theta)^{2}$',
      '$\\frac{1}{k} \\sum_{r=1}^{k} I(\\theta \\in CI_{r})$'
    )
  )
  cr.ftnote1 <- paste0(fontsmall, " $k$: total number of realizations ($r$) of the effect of interest, $\\\\theta$ (or $\\\\beta_1$ or true ", measure2, ")")
  cr.ftnote2 <- paste0(fontsmall, " $I(\\\\theta \\\\in CI_r)$: indicator function equal to 1 if the $(1-\\\\alpha)$ confidence interval $[\\\\hat{\\\\theta}_{L,r}, \\\\hat{\\\\theta}_{U,r}]$ contains $\\\\theta$, and 0 otherwise")
  cr.ftnote3 <- paste0(fontsmall, " For geometric mean evaluation (Table 2.1.5), Bias is a ratio ($e^{\\\\bar{\\\\beta}_k} / e^{\\\\beta^0}$; 1 = no bias; $\\\\beta^0$ is the set truth), and Variance/MSE are computed via delta method")

  ft_note_5.2.1 <- c(cr.ftnote1, cr.ftnote2, cr.ftnote3)

  kw3.1 <- 0.32
  kw3.2 <- (1 - kw3.1) / 2

  kbl.criteria1 <- kable(
    criteria.df,
    booktabs  = TRUE,
    escape    = FALSE,
    longtable = TRUE,
    format    = "latex",
    linesep   = "\\addlinespace"
  ) %>%
    kable_styling(
      font_size     = 10,
      html_font     = NULL,
      position      = "left",
      latex_options = c("hold_position")
    ) %>%
    column_spec(1,   width = fl.width(p = kw3.1, i = 6.01)) %>%
    column_spec(2:3, width = fl.width(p = kw3.2, i = 6.01)) %>%
    kableExtra::footnote(
      symbol         = ft_note_5.2.1,
      symbol_manual  = rep("- ",length(ft_note_5.2.1)),
      threeparttable = TRUE,
      escape         = FALSE
    )

  if (exists("kbl.criteria1")) { message("04_ TABLE 5.2.1 complete") }


  #=============================================================================
  # TABLES 5.3.x SET VS. OBSERVED PROBABILITIES FOR DAG VARIABLES
  #=============================================================================

  if (prob.checks) {

    # get list of theoretical probabilities and effects
    theor <- probs.set(
        sim.grps      = smry[1, "sim.grps"],
        measure       = smry[1, "set.outcome.measure"],
        n             = smry[1, "set.n"],
        Effect.X_Y    = trans.mult(smry[1, "set.Effect.X_Y"]),
        Effect.C_Y    = trans.mult(smry[1, "set.Effect.C_Y"]),
        Effect.C_X    = trans.mult(smry[1, "set.Effect.C_X"]),
        Prevalence.C  = smry[1, "set.Prev.C"],
        intercept.X   = trans.mult(smry[1, "set.intercept.X"]),
        intercept.Y   = trans.mult(smry[1, "set.intercept.Y"]),
        sensitivity.X = smry[1, "set.se.X"],
        specificity.X = smry[1, "set.sp.X"],
        effect.scale  = effect.scale
      )

    # send effects to global env for barplot 2.2.11 in 09_PBA_render.Rmd file
    assign("df.theo.effects", theor$df.theo.effects, envir = send.to.env)

    probs.tables(
      measure     = measure,
      send.to.env = send.to.env,
      sim.grps    = file.index.n,
      obs.pr      = df.observed.probs,
      set.pr      = theor$df.theprobs.out
    )
  }

  if (exists("kbl.margn.probs", envir = send.to.env)) { message("04_ TABLE 5.3.1 complete") }
  if (exists("kbl.condt.probs", envir = send.to.env)) { message("04_ TABLE 5.3.2 complete") }
  if (exists("kbl.joint.probs", envir = send.to.env)) { message("04_ TABLE 5.3.3 complete") }


################################################################################
#
# WRAPUP: send all generated tables and interpretation text to environment
#
################################################################################

  # get all kbl objects
  tbl.names <- grep("^kbl.", ls(), value = TRUE)

  # also include interpretation strings (used in render .rmd file)
  interp.names <- c("interp_path1", "interp_path2", "interp_additive", "interp_multiplicative", "interp_opposing",
                    "bias_interpretation","pba_interpretation")

  # export tables
  invisible(list2env(envir = send.to.env, x = mget(x = tbl.names)))

  # export interpretation strings
  invisible(list2env(envir = send.to.env, x = mget(x = interp.names)))

  message("06_ function(s) run: PBA.tables()")
  message("\n", length(tbl.names), " results tables generated.")

} # end PBA.tables function

message("EXECUTED R.script: 06_PBA_Tables.R")
