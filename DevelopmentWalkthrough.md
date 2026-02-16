
# Probabilistic Bias Analysis (PBA) Simulation Framework

A comprehensive R-based simulation framework for evaluating probabilistic bias analysis methods that adjust for **exposure misclassification** and **unmeasured confounding** in epidemiological studies.

## Overview

This framework simulates cohort studies with known data-generating mechanisms, applies various estimation strategies (including PBA), and evaluates their performance through Monte Carlo simulation. It supports three effect measures:

- **Risk Difference (RD)**  (additive scale)
- **Risk Ratio (RR)** (multiplicative scale) 
- **Odds Ratio (OR)** (multiplicative scale)

## Features

- Simulates binary outcome, binary exposure, and binary confounder
- Implements non-differential exposure misclassification
- Performs probabilistic bias analysis with Beta-distributed sensitivity/specificity
- Compares 6 estimation models across thousands of realizations
- Generates publication-ready PDF reports with tables and figures
- Exports results to Excel for further analysis

## File Structure

├── 00_PBA_execution_multiple.R      # Master execution script
├── 01_PBA_simple_functions.R        # Measure-specific utility functions
├── 02_PBA_warn_err_fatal_check.R    # Input validation and parameter checking
├── 03_PBA_all_probs_calculations.R  # Probability calculations and QC tables
├── 04_PBA_main_iterations.R         # Core simulation engine (single realization)
├── 05_PBA_smry_iterations.R         # Summary statistics across realizations
├── 06_PBA_tables.R                  # LaTeX/kable table generation
├── 07_PBA_exports.R                 # Excel export functionality
├── 08_PBA_plots.R                   # ggplot2 visualization functions
├── 09_PBA_render.Rmd                # R Markdown PDF report template
└── TEXT_*.Rmd                       # Supplementary text sections for report


## File Descriptions

### `00_PBA_execution_multiple.R`
**Master execution script** that orchestrates the entire simulation pipeline.

- Sets user-configurable parameters (sample size, number of realizations, effect sizes, etc.)
- Sources all required function files
- Loops over parameter combinations (supports factorial designs via `expand.grid`)
- Coordinates data generation, analysis, summarization, and reporting

**Key parameters:**
- `measure`: Effect measure of interest (`"RD"`, `"RR"`, or `"OR"`)
- `effect.scale`: Scale of input parameters (`0` = additive, `1` = multiplicative)
- `set.r`: Number of realizations (Monte Carlo replications)
- `set.n`: Sample size per realization
- `set.m`: Number of PBA iterations per realization

---

### `01_PBA_simple_functions.R`
**Measure-specific utility functions** created dynamically based on the chosen effect measure.

Contains `PBA.reqFuns()` which creates and exports:
- `trans.efct()`: Transforms effects between scales (e.g., OR ↔ ln(OR))
- `trans.prob()`: Transforms intercepts to probabilities
- `trans.mult()`: Back-transforms to multiplicative scale
- `get.effect()`: Extracts coefficients from GLM objects
- `get.stderr()`: Extracts standard errors from GLM objects
- `mc.nd.ind.adjust()`: Applies misclassification adjustment formula
- Link function specifications for GLMs

---

### `02_PBA_warn_err_fatal_check.R`
**Input validation and parameter checking** to catch problematic configurations before simulation.

Contains `warn.err.fatal()` which checks:
- Sensitivity + Specificity > 1 (required for identifiability)
- All probabilities within valid bounds [0, 1]
- Beta distribution parameters are positive
- No degenerate distributions (probabilities of exactly 0 or 1)
- Expected cell counts sufficient for stable estimation

Produces warnings for concerning (but runnable) configurations and fatal errors for invalid inputs.

---

### `03_PBA_all_probs_calculations.R`
**Probability calculations and quality control tables** for validating the data-generating mechanism.

Contains:
- `probs.set()`: Computes theoretical (set) probabilities from input parameters
- `probs.obs()`: Computes observed probabilities from simulated data
- `probs.tables()`: Creates comparison tables (marginal, joint, conditional probabilities)

Generates QC tables comparing set vs. observed probabilities to verify correct data generation.

---

### `04_PBA_main_iterations.R`
**Core simulation engine** that executes a single realization of the simulation.

Contains `PBA.MAIN()` which:
1. Generates confounders C from Bernoulli(Prev.C)
2. Generates true exposure X from logistic model given C
3. Generates outcome Y from logistic model given X and C
4. Creates misclassified exposure X* using sensitivity/specificity
5. Fits 6 models:
   - **B1**: Y ~ X + C (truth: no MC, confounding adjusted)
   - **B2**: Y ~ X (no MC, confounding unadjusted)
   - **B3**: Y ~ X* + C (MC present, confounding adjusted)
   - **B4**: Y ~ X* (MC present, confounding unadjusted)
   - **B5**: PBA-adjusted (MC adjusted, confounding unadjusted)
   - **B6**: PBA-adjusted (MC adjusted, confounding adjusted)
6. Performs PBA with `m` iterations sampling from Beta distributions
7. Returns estimates, standard errors, confidence intervals, and diagnostics

---

### `05_PBA_smry_iterations.R`
**Summary statistics across realizations** computed after all replications complete.

Contains `PBA.SMRY()` which calculates:
- Mean estimates and empirical standard errors
- Bias (mean estimate − true value)
- Mean squared error (MSE)
- Coverage probability (proportion of CIs containing truth)
- Variance decomposition (MSE = Variance + Bias²)
- Summaries on both additive and multiplicative scales

---

### `06_PBA_tables.R`
**LaTeX/kable table generation** for the PDF report.

Contains `PBA.tables()` which creates publication-ready tables:
- **Table 1.1.1**: Set vs. observed simulation parameters
- **Table 1.1.2**: Variable definitions
- **Tables 2.1.1–2.1.3**: Model evaluation (bias, coverage, MSE)
- **Tables 3.1.1–3.1.4**: Bias decomposition (confounding vs. misclassification)
- **Tables 3.2.1–3.2.2**: Impossible values during PBA
- **Tables 4.1.1–4.2.1**: Quality control (MSE verification, SE comparison)
- **Table 5.1.1**: Keywords and definitions
- **Table 5.2.1**: Evaluation criteria formulas

Also generates probability/odds comparison tables when `prob.checks = 1`.

---

### `07_PBA_exports.R`
**Excel export functionality** for simulation results.

Contains `PBA.export()` which saves:
- Summary statistics to Excel workbook
- All realization-level data (optional)
- Parameter configurations

---

### `08_PBA_plots.R`
**ggplot2 visualization functions** for displaying simulation results.

Contains `PBA.plots()` which creates:

**Additive scale (all measures):**
- Density plots of effect estimates
- Faceted histograms by model
- Boxplot comparisons
- Violin plots with jittered points
- Bias distribution plots
- Coverage bar charts
- CI width comparisons

**Multiplicative scale (RR and OR only):**
- Exponentiated estimate distributions
- Geometric vs. arithmetic mean comparison
- Bias ratio plots

All plots use a consistent color scheme and theme for publication quality.

---

### `09_PBA_render.Rmd`
**R Markdown template** for generating the PDF report.

Structures the report into sections:
1. **Simulation Parameters**: Input configuration and variable definitions
2. **Results and Evaluation**: 
   - 2.1 Summary tables (bias, coverage, MSE)
   - 2.2 Distribution figures
3. **Bias Parameter Evaluation**: Decomposition of bias sources
4. **Quality Control**: MSE verification and SE calibration checks
5. **Appendix**: Keywords, formulas, probability tables, methodology notes

Uses conditional rendering for multiplicative scale results and probability tables.

---

### `TEXT_*.Rmd` files
**Supplementary explanatory text** included as child documents in the report:
- `TEXT_01_BiasDueToConfounding_Explanations.Rmd`
- `TEXT_02_BiasDueToMisclassification_Explanations.Rmd`
- `TEXT_03_MultiplicativeExplanations.Rmd`
- `TEXT_TBL_01_ProbabilityInfo_DAG_Variables.Rmd`
- `TEXT_TBL_02_OddsInfo_DAG_Variables.Rmd`

## Models Compared

| Model | Formula | Confounding | Misclassification |
|-------|---------|-------------|-------------------|
| B1 | Y ~ X + C | Adjusted | Absent |
| B2 | Y ~ X | Unadjusted | Absent |
| B3 | Y ~ X* + C | Adjusted | Present, unadjusted |
| B4 | Y ~ X* | Unadjusted | Present, unadjusted |
| B5 | PBA | Unadjusted | Present, PBA-adjusted |
| B6 | PBA + C | Adjusted | Present, PBA-adjusted |

Where:
- X = true exposure
- X* = misclassified exposure
- C = confounder (W in correspond paper)
- PBA = Probabilistic Bias Analysis adjustment

## Installation

### Requirements

```r
# Core packages
install.packages(c("tidyverse", "data.table", "knitr", "rmarkdown"))

# Table formatting
install.packages(c("kableExtra"))

# Visualization
install.packages(c("ggplot2", "scales"))

# Excel export
install.packages(c("openxlsx"))

# PDF rendering (requires LaTeX installation)
install.packages("tinytex")
tinytex::install_tinytex()
```

### Setup

1. Clone or download all `.R` and `.Rmd` files to a single directory
2. Update `PBA.path` in `00_PBA_execution_multiple.R` to point to this directory
3. Update `out.Folder` to specify where outputs should be saved

## Usage

### Basic Execution

```r
# Open and modify parameters in 00_PBA_execution_multiple.R, then:
source("00_PBA_execution_multiple.R")
```

### Key Configuration Options

```r
# Effect measure
measure <- "OR"  # "RD", "RR", or "OR"

# Scale of input parameters
effect.scale <- 1  # 0 = additive (ln scale), 1 = multiplicative

# Simulation size
set.r <- 10000     # Number of realizations
set.n <- 1000      # Sample size per realization
set.m <- 10000     # PBA iterations per realization

# Misclassification parameters
set.se.X <- 0.89   # Sensitivity
set.sp.X <- 0.95   # Specificity

# Beta distribution uncertainty (for PBA)
set.se.beta.97.5 <- 0.0228  # 95% CI half-width for sensitivity
set.sp.beta.97.5 <- 0.0181  # 95% CI half-width for specificity
```

### Running Multiple Scenarios

Use `expand.grid()` in `perm.mod.vars` to run factorial designs:

```r
perm.mod.vars <- expand.grid(
  set.outcome.measure = "OR",
  set.r = 10000,
  set.n = c(500, 1000, 2000),        # Multiple sample sizes
  set.se.X = c(0.80, 0.90, 0.95),    # Multiple sensitivity values
  set.sp.X = 0.95,
  # ... other parameters
)
```

## Output

Each simulation run produces:

1. **PDF Report** (`PBA_Report_*.pdf`): Comprehensive summary with tables and figures
2. **Excel File** (`PBA_Results_*.xlsx`): Numeric results for further analysis (if `export.smry = 1`)
3. **Console Messages**: Progress updates and completion confirmation

## Evaluation Metrics

The framework evaluates estimators (arithmetically) using:

- **Bias**: $E[\hat{\theta}] - \theta$ (systematic deviation from truth)
- **Empirical SE**: $SD(\hat{\theta}_1, ..., \hat{\theta}_r)$ (variability across realizations)
- **MSE**: $E[(\hat{\theta} - \theta)^2] = Var(\hat{\theta}) + Bias^2$
- **Coverage**: Proportion of 95% CIs containing the true value
- **CI Width**: Average width of confidence intervals

## Methodological Notes

### Probabilistic Bias Analysis (PBA)

PBA adjusts for misclassification by:
1. Specifying prior distributions for sensitivity and specificity (Beta distributions)
2. Sampling from these distributions in each iteration
3. Applying the misclassification adjustment formula to obtain corrected cell counts
4. Computing the bias-adjusted estimate
5. Using quantiles of the adjusted estimates as the confidence interval

### Non-Differential Misclassification

The framework assumes non-differential misclassification:
- Sensitivity: P(X* = 1 | X = 1); (same regardless of Y)
- Specificity: P(X* = 0 | X = 0); (same regardless of Y)

This typically biases associations toward the null.

### Effect Scale Considerations

- **Additive scale**: Effects are differences (RD) or log-transformed (ln(RR), ln(OR))
- **Multiplicative scale**: Effects are ratios (RR, OR)

GLMs operate on the additive (link) scale internally. The `effect.scale` parameter controls whether user inputs are pre-transformed.

## Citation

If you use this framework, please cite:

```
[Citation information to be added]
```

## License

[License information to be added]

## Contact

[Contact information to be added]
