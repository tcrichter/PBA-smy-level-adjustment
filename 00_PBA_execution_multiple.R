
#===============================================================================
# 00_PBA_execution_multiple.R
#
# MASTER EXECUTION SCRIPT for Probabilistic Bias Analysis (PBA) Simulation
#
# This script orchestrates the entire PBA simulation pipeline:
#   1. Sets user-configurable parameters
#   2. Sources all required function files
#   3. Runs simulations across parameter combinations
#   4. Generates summary tables, plots, and PDF reports
#
#===============================================================================
#
# IMPORTANT NOTES ON ARCHITECTURE:
#
# 1. FUNCTION ENVIRONMENTS (send.to.env)
#
#    Several functions in this framework create OTHER functions and objects
#    dynamically, then export them to a specified environment. By default,
#    this is .GlobalEnv, but can be changed via the `send.to.env` parameter.
#
#    Functions that export to an environment:
#      - PBA.reqFuns()    : Creates measure-specific transformation functions
#                           (trans.efct, trans.prob, get.effect, etc.)
#      - PBA.MAIN()       : Exports realization results
#      - PBA.tables()     : Exports kable objects for the PDF report
#      - PBA.plots()      : Exports sim_plot_list containing ggplot objects
#      - probs.tables()   : Exports probability/odds comparison kables
#                           (kbl.margn.probs, kbl.joint.probs, kbl.condt.probs,
#                           and some df's e.g. df.theo.effects, etc.)
#
#    IMPORTANT: These dynamically-created functions are used throughout
#    the pipeline. If you change send.to.env, ensure all downstream code can
#    access them (e.g., by attaching the environment or using explicit references).
#
#
# 2. EFFECT SCALE (effect.scale parameter)
#
#    This parameter is CRITICAL for correct table and probability calculations.
#
#    effect.scale = 0 : Effects input by the user are on ADDITIVE scale (ln[OR],
#                       ln[RR], or RD) and then get transformed for calculations
#                       later on appropriately.
#    effect.scale = 1 : Effects are input and used on the MULTIPLICATIVE scale
#                       (OR, RR)
#
#    The perm.mod.vars data frame stores effects on the scale you specify.
#    When effect.scale = 1 (multiplicative), the code uses trans.efct() to
#    convert to additive scale before data generation (since GLMs work on
#    additive/link scale), then trans.mult() to convert back for reporting.
#
#    If effect.scale is set incorrectly:
#      - Probability tables will show large discrepancies between set/observed
#      - Bias calculations will be wrong
#      - Coverage estimates will be misleading
#
#
# 3. MEASURE-SPECIFIC FUNCTIONS
#
#    PBA.reqFuns() creates different functions depending on `measure`:
#      - RD: identity link, no transformations performed
#      - RR: log link, exp() transformations
#      - OR: logit link, exp()/(1+exp()) transformations
#
#    These functions MUST be created before running PBA.MAIN() or any
#    downstream code that uses trans.efct(), trans.prob(), get.effect(), etc.
#
#===============================================================================


#-------------------------------------------------------------------------------
# CLEAR ENVIRONMENT
#-------------------------------------------------------------------------------

rm(list = ls()) # CAUTION: clears .GlobalEnv

library(tidyverse)


#===============================================================================
# USER CONFIGURATION
#===============================================================================

#-------------------------------------------------------------------------------
# File paths
#-------------------------------------------------------------------------------

PBA.path   <-  # user must set
out.Folder <-  # user must set
rprt.send  <- paste0(out.Folder, format(Sys.time(), "%Y%m%d"), "/")
xlsx.send  <- rprt.send

# create output directory if it doesn't exist
if (!dir.exists(rprt.send)) { dir.create(rprt.send) }

#-------------------------------------------------------------------------------
# Simulation options
#-------------------------------------------------------------------------------

measure      <- "OR"   # effect measure: "RD", "RR", or "OR"
export.smry  <- 1      # Export summary Excel file? (1 = yes, 0 = no)
prob.checks  <- 1      # Generate probability QC tables? (1 = yes, 0 = no)
detail       <- 0      # Additional simulation info (1 = yes, 0 = no); use for
                       # adding more info to the output/QC checks

# CRITICAL: Scale of effect inputs in perm.mod.vars
#   0 = additive scale (e.g., ln[OR], ln[RR], RD)
#   1 = multiplicative scale (e.g., OR, RR)

effect.scale <- 1 # DEFAULT is 1 (recommended). EX: if 1, then the input set.Effect.X_Y = 2 is the true OR for X on Y

# random seed options
seed.chosen <- NA # NA = random seed (tracked), or specify integer (used once at start)
fixed.seed  <- 0  # 1 = use same seed for each parameter set (for reproducibility comparisons); default 0



#===============================================================================
# SIMULATION PARAMETERS
#===============================================================================

#-------------------------------------------------------------------------------
# Set parameters directly
#-------------------------------------------------------------------------------

# all effect values should be on the scale specified by effect.scale

# expand.grid creates all combinations if any parameter has multiple values
perm.mod.vars <- expand.grid(
  stringsAsFactors = FALSE,

  # Simulation structure
  set.outcome.measure = measure,
  set.r = 1 * 10^4,              # Number of realizations (replications)
  set.n = 10^3,                  # Sample size per realization
  set.m = 10^4,                  # PBA iterations per realization

  # Model parameters (on scale specified by effect.scale)
  set.Prev.C      = 0.500,       # Prevalence of confounder C
  set.intercept.X = 0.180,       # Intercept for X model (P(X|C=0))
  set.intercept.Y = 0.140,       # Intercept for Y model (P(Y|X=0,C=0))
  set.Effect.X_Y  = 2.000,       # Effect of X on Y (adjusted for C)
  set.Effect.C_Y  = 0.400,       # Effect of C on Y (adjusted for X)
  set.Effect.C_X  = 2.500,       # Effect of C on X 1.350, 0.228

  # Misclassification parameters
  set.se.X = c(0.89),            # Sensitivity of exposure classification
  set.sp.X = c(0.95),            # Specificity of exposure classification

  # Beta distribution uncertainty (for PBA)
  # These define the spread: 95% CI is approximately [se.X - set.se.beta.02.5, se.X + set.se.beta.97.5]
  set.se.beta.97.5 = 0.0228,     # Distance from se.X to 97.5th percentile
  set.se.beta.02.5 = 0.0228,     # Distance from se.X to 2.5th percentile
  set.sp.beta.97.5 = 0.0181,     # Distance from sp.X to 97.5th percentile
  set.sp.beta.02.5 = 0.0181      # Distance from sp.X to 2.5th percentile

  ) %>%
    mutate(sim.grps = row_number()) %>%
    relocate(sim.grps) %>%
    as.data.frame()



#===============================================================================
# LOAD REQUIRED FUNCTIONS
#===============================================================================

# Source all prerequisite files
# NOTE: Order matters - some files depend on functions defined in earlier files

prereq.files <- c(

  "01_PBA_simple_functions.R",        # PBA.reqFuns() - creates measure-specific functions
  "02_PBA_warn_err_fatal_check.R",    # Input validation
  "03_PBA_all_probs_calculations.R",  # probs.set(), probs.obs(), probs.tables()
  "04_PBA_main_iterations.R",         # PBA.MAIN() - runs single realization
  "05_PBA_smry_iterations.R",         # PBA.SMRY() - summarizes across realizations
  "06_PBA_tables.R",                  # PBA.tables() - creates kable output
  "07_PBA_exports.R",                 # PBA.export() - exports to Excel
  "08_PBA_plots.R"                    # PBA.plots() - create ggplots
)

for (f in prereq.files) {
  source(file.path(paste0(PBA.path, f)))
}

# Create measure-specific functions and export to global environment
# This creates: lnk, measure2, msr.name, get.effect, get.stderr,
#               trans.efct, trans.prob, trans.mult, mc.nd.ind.adjust, etc.
PBA.reqFuns(
  measure     = measure,
  send.to.env = .GlobalEnv
)



#===============================================================================
# VALIDATE USER INPUTS
#===============================================================================
#
# Checks parameters in perm.mod.vars for conditions that would cause the
# simulation to fail or produce unreliable results:
#
#   - Sensitivity + Specificity > 1 (required for misclassification adjustment)
#   - Sensitivity and Specificity within [0, 1]
#   - Beta distribution parameters > 0 (for PBA uncertainty)
#   - No zero-variance variables (probabilities of exactly 0 or 1)
#
# If fatal errors are found, execution stops with diagnostic messages.
# Warnings are printed but allow the simulation to continue.
#
# OUTPUTS: warn.err.list, bias.eff.list (exported to .GlobalEnv)
#
# See 02_PBA_warn_err_fatal_check.R for implementation details.
#
#_______________________________________________________________________________

warn.err.fatal(perm.mod.vars, send.to.env = .GlobalEnv, effect.scale = effect.scale)

  # Example QC: check ALL conditional probabilities, sorted by value
  # warn.err.list$prob_details[[1]] %>%
  #    filter(Pr.Type == "Conditional") %>%
  #    select(Probs, Theoretical) %>%
  #    arrange(Theoretical)

  # warn.err.list$prob_details[[1]] %>%
  #   filter(Pr.Type == "Conditional") %>%
  #   filter(Theoretical < 0.05 | Theoretical > 0.95) %>%
  #   select(Probs, Theoretical) %>%
  #   arrange(Theoretical)

#===============================================================================
# RUN SIMULATIONS
#===============================================================================

# initialize random seed
if (is.na(seed.chosen)) {
  seed.chosen <- sample.int(.Machine$integer.max, 1)
}


# helper function for list binding
rb <- function(x) {
  data.table::rbindlist(x, fill = FALSE, idcol = NULL)
}

#-------------------------------------------------------------------------------
# Loop over parameter combinations
#-------------------------------------------------------------------------------

for (v in seq_len(nrow(perm.mod.vars))) {

  # run seed once at the start, only
  if (fixed.seed != 1 && v == 1) { set.seed(seed.chosen) }

  # set fixed seed for all parameter sets (if requested)
  # - each row of perm.mod.vars will then start from the same random number sequence
  # - useful for isolating the effect of parameter changes from random variation
  if (fixed.seed == 1) { set.seed(seed.chosen) }

  # replace measure if within the read-in file
  if (!is.null(read_in_params)) {
    measure <- read_in_params[v, "set.outcome.measure"]
    # must rerun if measure is changed
    PBA.reqFuns(
      measure     = measure,
      send.to.env = .GlobalEnv
    )
  }


  #-----------------------------------------------------------------------------
  # STEP 1a: Run realizations
  #-----------------------------------------------------------------------------

  # NOTE: trans.efct() converts effects to additive scale for data generation
  # This is necessary because GLMs operate on the link (additive) scale

  all.list <- replicate(
    n        = perm.mod.vars[v, "set.r"],
    simplify = FALSE,
    expr     = PBA.MAIN(
      sim.grps      = v,
      measure       = perm.mod.vars[v, "set.outcome.measure"],
      n             = perm.mod.vars[v, "set.n"],
      m             = perm.mod.vars[v, "set.m"],
      Prevalence.C  = perm.mod.vars[v, "set.Prev.C"],
      intercept.X   = trans.efct(perm.mod.vars[v, "set.intercept.X"]),
      intercept.Y   = trans.efct(perm.mod.vars[v, "set.intercept.Y"]),
      Effect.X_Y    = trans.efct(perm.mod.vars[v, "set.Effect.X_Y"]),
      Effect.C_Y    = trans.efct(perm.mod.vars[v, "set.Effect.C_Y"]),
      Effect.C_X    = trans.efct(perm.mod.vars[v, "set.Effect.C_X"]),
      sensitivity.X = perm.mod.vars[v, "set.se.X"],
      specificity.X = perm.mod.vars[v, "set.sp.X"],
      se.beta.97.5  = perm.mod.vars[v, "set.se.beta.97.5"],
      se.beta.02.5  = perm.mod.vars[v, "set.se.beta.02.5"],
      sp.beta.97.5  = perm.mod.vars[v, "set.sp.beta.97.5"],
      sp.beta.02.5  = perm.mod.vars[v, "set.sp.beta.02.5"],
      prob.checks   = prob.checks,
      detail        = detail,
      send.to.env   = .GlobalEnv
    )
  )

  #-----------------------------------------------------------------------------
  # STEP 1b: Organize results from list structure to data frames
  #-----------------------------------------------------------------------------

  complete.list <- split(
    unlist(all.list, recursive = FALSE),
    unique(names(all.list[[1]]))
  )

  # all realization-level results (always on additive scale)
  df.all.realizations <- rb(complete.list[["all.realizations"]]) %>%
    as.data.frame()

  # observed probabilities (averaged across realizations)
  df.observed.probs <- rb(complete.list[["observed.probs"]]) %>%
    filter(sim.grps == v) %>%
    group_by(sim.grps, Pr.Type, Probs) %>%
    summarise(Observed = mean(Observed), .groups = "drop") %>%
    as.data.frame()

  # PBA parameter quality control (impossible values)
  df.PBA.parameters <- rb(complete.list[["PBA.parameters"]]) %>%
    filter(sim.grps == v) %>%
    summarise(across(everything(), ~ mean(.x))) %>%
    as.data.frame()

  # PBA cell count quality control (impossible values)
  df.PBA.impossibles <- rb(complete.list[["PBA.impossibles"]]) %>%
    filter(sim.grps == v) %>%
    mutate(
      total_row_dropped = as.integer(rowSums(across(-c(sim.grps)))   >= 1),
      bc_rows_dropped   = as.integer(rowSums(across(c(ac,bc,cc,dc))) >= 1),
      ec_rows_dropped   = as.integer(rowSums(across(c(ab,bb,cb,db))) >= 1)
    ) %>%
    summarise(across(-c(sim.grps), ~ sum(.x))) %>%
    as.data.frame()

  #-----------------------------------------------------------------------------
  # STEP 1c: Summarize across realizations
  #-----------------------------------------------------------------------------

  # NOTE: perm.mod.vars is on the original scale (specified by effect.scale)
  df.smy.realizations <- PBA.SMRY(
    df.replicates = df.all.realizations,
    perm.mod.vars = perm.mod.vars[v, ]
  )

  #-----------------------------------------------------------------------------
  # STEP 2a: Generate summary tables
  #-----------------------------------------------------------------------------

  PBA.tables(
    measure             = perm.mod.vars[v, "set.outcome.measure"],
    df.all.realizations = df.all.realizations,
    df.smy.realizations = df.smy.realizations,
    df.PBA.impossibles  = df.PBA.impossibles,
    df.PBA.parameters   = df.PBA.parameters,
    df.observed.probs   = df.observed.probs,
    effect.scale        = effect.scale, # passed to ensure correct transformations for display
    prob.checks         = prob.checks,
    seed.chosen         = seed.chosen,
    MisclasType         = 1, # 1 = non-differential (differential not constructed)
    xlsx.outpath        = xlsx.send,
    rprt.outpath        = rprt.send,
    file.index.n        = v,
    send.to.env         = .GlobalEnv
  )

  # export to Excel if requested
  if (export.smry == 1) {
    PBA.export(
      xpath               = xlsx.send,
      file.index.n        = v,
      perm.mod.vars       = perm.mod.vars,
      df.smy.realizations = df.smy.realizations,
      df.all.realizations = df.all.realizations
    )
  }

  #-----------------------------------------------------------------------------
  # STEP 2b: Generate plots
  #-----------------------------------------------------------------------------

  # create plots for report and standalone pdf images
  PBA.plots(
    measure             = perm.mod.vars[v, "set.outcome.measure"],
    df.all.realizations = df.all.realizations,
    df.smy.realizations = df.smy.realizations,
    df.theo.effects     = if (prob.checks == 1) df.theo.effects else NULL,
    effect.scale        = effect.scale,
    seed.chosen         = seed.chosen,
    file.index.n        = v,
    send.to.env         = .GlobalEnv
  )

  #-----------------------------------------------------------------------------
  # STEP 3: Render PDF report
  #-----------------------------------------------------------------------------

  report.name <- paste0("PBA_Report_",v,"of",nrow(perm.mod.vars),"_",measure,"s_",format(Sys.time(),"%Y%m%d_%Hh%Mm"))

  rmarkdown::render(
    input         = paste0(PBA.path, "09_PBA_render.Rmd"),
    output_format = "pdf_document",
    output_file   = report.name,
    output_dir    = rprt.send,
    envir         = .GlobalEnv,
    params        = list(PBAtitle = "Simulation using Probabalistic Bias Analysis",
                         subtitle = "Adjusting for confounding and misclassification bias at the summary-level",
                         file.index.n = v )
  )

} # end simulation for loop


#===============================================================================
# COMPLETION
#===============================================================================

message("EXECUTED R.script: 00_PBA_execution_multiple.R")
message("ALL FILES EXECUTED ... simulation study complete")
message("Random seed used: ", seed.chosen)

# -- If warning messages occur, check `warn.err.list` --

