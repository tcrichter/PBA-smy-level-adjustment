
#===============================================================================
# 01_PBA_simple_functions.R
#
# Core utility functions required for the PBA simulation framework.
# These functions are exported to the specified environment for use
# throughout the simulation pipeline.
#
# Contents:
#   1. Measure-specific transformation functions (RD, RR, OR)
#   2. Misclassification bias adjustment
#   3. Beta distribution parameter estimation
#   4. Confidence interval and MSE functions
#   5. Quality control functions for impossible values
#   6. List manipulation utilities
#   7. String manipulation utilities
#===============================================================================


PBA.reqFuns <- function(measure, send.to.env) {

  #=============================================================================
  # 1. MEASURE-SPECIFIC TRANSFORMATION FUNCTIONS
  #=============================================================================
  # These functions adapt based on the effect measure of interest.
  #
  #
  # Cell notation (2x2 table):
  #   A = cases, exposed
  #   B = cases, unexposed
  #   C = non-cases, exposed
  #   D = non-cases, unexposed
  #
  #   functions based on measure type (eq's from ME4 page 358)
  #
  # Functions created:
  #   lnk        : GLM link function name
  #   measure2   : Measure label for additive scale (e.g., "lnOR")
  #   msr.name   : Full measure name for display
  #   get.effect : Computes effect estimate from 2x2 cell counts
  #   get.stderr : Computes standard error from 2x2 cell counts
  #   trans.efct : Transforms effect to additive scale (log for RR/OR)
  #   trans.prob : Inverse link function for probability generation
  #   trans.mult : Transforms from additive to multiplicative scale
  #_____________________________________________________________________________

  if (identical(measure, "RD")) {

    lnk        <- "identity"
    measure2   <- measure
    msr.name   <- "Risk Differences"

    get.effect <- function(A, B, C, D) { as.numeric((A / (A + C)) - (B / (B + D))) }

    # SD of RD (TLF formula, differs slightly from ME4)
    get.stderr <- function(A, B, C, D) {
      as.numeric(sqrt((A * C) / ((A + C - 1) * (A + C)^2) +
                      (B * D) / ((B + D - 1) * (B + D)^2)))
    }

    trans.efct <- function(set.effect) { as.numeric(set.effect) }
    trans.prob <- function(set.prob)   { as.numeric(set.prob) }
    trans.mult <- function(abs.effect) { as.numeric(abs.effect) }
  }

  if (identical(measure, "RR")) {

    lnk        <- "log"
    measure2   <- paste0("ln", measure)
    msr.name   <- "Risk Ratios"

    get.effect <- function(A, B, C, D) { as.numeric(log((A / (A + C)) / (B / (B + D)))) }

    # SD of ln(RR) from ME4
    get.stderr <- function(A, B, C, D) { as.numeric(sqrt((1 / A) - (1 / (A + C)) + (1 / B) - (1 / (B + D)))) }

    trans.efct <- function(set.effect) { as.numeric(log(set.effect)) }
    trans.prob <- function(set.prob)   { as.numeric(exp(set.prob)) }
    trans.mult <- function(abs.effect) { as.numeric(exp(abs.effect)) }
  }

  if (identical(measure, "OR")) {

    lnk        <- "logit"
    measure2   <- paste0("ln", measure)
    msr.name   <- "Odds Ratios"

    get.effect <- function(A, B, C, D) { as.numeric(log((A * D) / (B * C))) }

    # SD of ln(OR) from ME4
    get.stderr <- function(A, B, C, D) { as.numeric(sqrt((1 / A) + (1 / C) + (1 / B) + (1 / D))) }

    trans.efct <- function(set.effect) { as.numeric(log(set.effect)) }
    trans.prob <- function(set.prob)   { as.numeric(exp(set.prob) / (1 + exp(set.prob))) }
    trans.mult <- function(abs.effect) { as.numeric(exp(abs.effect)) }
  }


  #=============================================================================
  # 2. MISCLASSIFICATION BIAS ADJUSTMENT
  #=============================================================================
  # Adjusts 2x2 cell counts for non-differential exposure misclassification.
  # Reference: ME4 page 450, Table 19-2
  #
  # Parameters:
  #   a, b, c, d : Observed cell counts (with misclassification)
  #   se         : Sensitivity of exposure classification
  #   sp         : Specificity of exposure classification
  #
  # Returns:
  #   List with adjusted cell counts A, B, C, D
  #_____________________________________________________________________________

  mc.nd.ind.adjust <- function(a, b, c, d, se, sp) {
    A <- (a - (1 - sp) * (a + b)) / (se - (1 - sp))
    B <- (a + b) - A
    C <- (c - (1 - sp) * (c + d)) / (se - (1 - sp))
    D <- (c + d) - C
    return(list(A = A, B = B, C = C, D = D))
  }


  #=============================================================================
  # 3. BETA DISTRIBUTION PARAMETER ESTIMATION
  #=============================================================================
  # Method of moments estimator for Beta distribution parameters.
  # Reference: https://en.wikipedia.org/wiki/Beta_distribution
  #
  # Given a desired mean (mu) and variance (var), returns the
  # corresponding alpha and beta shape parameters.
  #_____________________________________________________________________________

  estBetaParams <- function(mu, var) {
    alpha <- ((1 - mu) / var - 1 / mu) * (mu)^2
    beta  <- alpha * (1 / mu - 1)
    return(list(alpha = alpha, beta = beta))
  }


  #=============================================================================
  # 4. CONFIDENCE INTERVAL AND MSE FUNCTIONS
  #=============================================================================

  # Binary indicator: does CI contain the true value?
  # Returns 1 if true value is within [lci, uci], 0 otherwise
  contained <- function(tru, lci, uci) {
    dplyr::case_when(
      tru >= lci & tru <= uci ~ 1,
      tru <  lci | tru >  uci ~ 0
    )
  }

  # Coverage: proportion of CIs containing the true value
  # Parameters are column names (strings) in df
  coverage <- function(df, tru, lci, uci) {
    mean(dplyr::case_when(
      df[, tru] >= df[, lci] & df[, tru] <= df[, uci] ~ 1,
      df[, tru] <  df[, lci] | df[, tru] >  df[, uci] ~ 0
    ))
  }

  # Mean Squared Error
  # For use with dplyr: MSE(true_value, estimated_value)
  MSE <- function(tru, est) {
    mean((est - tru)^2, na.rm = TRUE)
  }


  #=============================================================================
  # 5. QUALITY CONTROL FUNCTIONS
  #=============================================================================

  # Count impossible values in bias parameters
  # Checks for: NA, > 1 (impossible for probabilities)
  QC.PBA.params <- function(sim.grps, mc.list) {
    L <- list(sim.grps = sim.grps)
    mc.names <- names(mc.list)

    for (k in mc.names) {
      L[[paste0(k, ".NAs")]] <- sum(is.na(mc.list[[k]]))
      L[[paste0(k, ".gt1")]] <- sum(mc.list[[k]] > 1)
    }

    for (m in mc.names) {
      L[[paste0(m, ".total")]] <- sum(unlist(L[grep(paste0("^", m), names(L), value = TRUE)]))
    }

    return(L)
  }

  # Count impossible values in cell counts
  # Checks for: <= 0, NA, non-numeric
  QC.impossible <- function(sim.grps, list.vecs) {
    tmp.list.vecs <- list()

    for (elmt in seq_along(list.vecs)) {
      vec <- list.vecs[[elmt]]
      tmp.list.vecs[[elmt]] <- vec[vec <= 0 | is.na(vec) | !is.numeric(vec)]
    }

    names(tmp.list.vecs) <- names(list.vecs)
    out.list.vecs <- lapply(tmp.list.vecs, function(x) sum(x <= 0 | is.na(x)))
    out.list.vecs <- c(out.list.vecs, list(sim.grps = rep(sim.grps, length(out.list.vecs))))

    return(out.list.vecs)
  }


  #=============================================================================
  # 6. LIST MANIPULATION UTILITIES
  #=============================================================================
  # Functions for processing simulation results stored in lists.
  #
  # get.df1 : Convert list of replicate results to data.frame (rows = reps)
  # get.df2 : Aggregate observed probabilities across realizations
  # get.df3 : Compute column means for impossible cell values
  # get.df4 : Compute column means for impossible bias parameter values
  #_____________________________________________________________________________

  # Convert list to data.frame where each unique element name becomes a column
  get.df1 <- function(LST) {
    data.frame(sapply(unique(names(LST)),
                      function(x) unname(unlist(LST[names(LST) == x])),
                      simplify = FALSE))
  }

  # Aggregate observed probabilities: group by sim.grps, Pr.Type, Probs and take mean
  get.df2 <- function(LST) {
    df <- setNames(
      data.frame(sapply(unique(names(LST)),
                        function(x) data.frame(unlist(LST[grep(x, names(LST))])))),
      unique(names(LST))
    )
    df <- df %>%
      dplyr::select(sim.grps, Pr.Type, Probs, everything()) %>%
      dplyr::arrange(sim.grps, Pr.Type, Probs) %>%
      dplyr::group_by(sim.grps, Pr.Type, Probs) %>%
      dplyr::summarise(Observed = mean(Observed), .groups = "drop") %>%
      as.data.frame()
    return(df)
  }

  # Column means for impossible cell values
  get.df3 <- function(LST) {
    df <- setNames(
      data.frame(sapply(unique(names(LST)),
                        function(x) data.frame(unlist(LST[grep(x, names(LST))])))),
      unique(names(LST))
    )
    df <- dplyr::bind_rows(colMeans(df)) %>% as.data.frame()
    return(df)
  }

  # Column means for impossible bias parameter values (get.df1 with colMeans)
  get.df4 <- function(LST) {
    df <- data.frame(sapply(unique(names(LST)),
                            function(x) unname(unlist(LST[names(LST) == x])),
                            simplify = FALSE))
    df <- dplyr::bind_rows(colMeans(df)) %>% as.data.frame()
    return(df)
  }


  #=============================================================================
  # 7. STRING AND FORMATTING UTILITIES
  #=============================================================================

  # Extract all numeric characters from a string
  extr.num <- function(x) {
    paste(unlist(stringr::str_extract_all(c(x), "[0-9]")), collapse = "")
  }

  # Format number with leading zeros and fixed decimal places
  # x: number, t: decimal places, d: total integer digits
  num.char <- function(x, t, d) {
    paste0(sprintf(paste0("%0", d, ".0f"), x),
           stringr::str_remove(sprintf(paste0("%.", t, "f"), x - floor(x)), "^0+"))
  }

  # Percent missing for a variable in a data.frame
  vprcnt <- function(df, var) {
    paste0("missing obs from var ", var, ": ",sum(is.na(df[, var])) / nrow(df) * 100, "%")
  }

  # Format count with percentage (for LaTeX output)
  nprcnt <- function(n, d, rnd) {
    paste0(sprintf(fmt = rnd, n), " (", sprintf(fmt = rnd, (n / d) * 100), "\\%)")
  }

  # Generate kable of execution filenames for documentation
  exec.fnames <- function(DirPath) {
    knitr::kable(
      col.names = NULL,
      data.frame(fl = unlist(list.files(
        path = DirPath,
        pattern = "^0",
        all.files = FALSE,
        full.names = FALSE,
        recursive = FALSE,
        include.dirs = FALSE
      )))
    )
  }


  #=============================================================================
  # EXPORT ALL FUNCTIONS TO SPECIFIED ENVIRONMENT
  #=============================================================================

  export_list <- list(

    # Measure-specific functions
    lnk            = lnk,
    measure2       = measure2,
    msr.name       = msr.name,
    get.effect     = get.effect,
    get.stderr     = get.stderr,
    trans.efct     = trans.efct,
    trans.prob     = trans.prob,
    trans.mult     = trans.mult,

    # Bias adjustment
    mc.nd.ind.adjust = mc.nd.ind.adjust,

    # Beta distribution
    estBetaParams  = estBetaParams,

    # CI and MSE
    contained      = contained,
    coverage       = coverage,
    MSE            = MSE,

    # Quality control
    QC.PBA.params  = QC.PBA.params,
    QC.impossible  = QC.impossible,

    # List utilities
    get.df1        = get.df1,
    get.df2        = get.df2,
    get.df3        = get.df3,
    get.df4        = get.df4,

    # String/formatting utilities
    extr.num       = extr.num,
    num.char       = num.char,
    vprcnt         = vprcnt,
    nprcnt         = nprcnt,
    exec.fnames    = exec.fnames
  )

  invisible(list2env(envir = send.to.env, x = export_list))

  message("01_ function(s) run: PBA.reqFuns()")

} # end PBA.reqFuns


message("EXECUTED R.script: 01_PBA_simple_functions.R")
