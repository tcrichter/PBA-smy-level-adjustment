# Adjusting Summary-Level Data for Confounding and Misclassification Bias

Companion code for:

> Richter TC, Lash TL, Ahern TP, Collin LJ, Domingues A, MacLehose RF. A simulation study to evaluate a method to adjust summary-level data for both confounding and misclassification bias. *Epidemiology*. [submitted]

## Overview

This repository contains the R code to replicate the simulation study and applied example described in the paper. The procedure uses probabilistic bias analysis (PBA) to jointly adjust summary-level data for exposure misclassification and confounding by a measured variable when individual-level data are not available.

Four estimation strategies are compared:

| Model | Description |
|-------|-------------|
| Model 1 | No adjustment (crude) |
| Model 2 | Adjustment for confounding only |
| Model 3 | Adjustment for misclassification only |
| Model 4 | Adjustment for both confounding and misclassification (proposed) |

## Replication

### Requirements

- **R** ≥ 4.0
- **LaTeX** distribution (for PDF report generation)
- R packages:

```r
install.packages(c(
  "tidyverse", "data.table",
  "knitr", "rmarkdown", "kableExtra",
  "ggplot2", "scales",
  "openxlsx"
))

# If you do not have a LaTeX installation:
install.packages("tinytex")
tinytex::install_tinytex()
```

### Steps to replicate

1. Clone or download this repository as a single folder.
2. Open `00_PBA_execution_multiple.R`.
3. Set the two file paths at the top of the script:

```r
PBA.path   <- "path/to/this/repository/"   # where the R and Rmd files are
out.Folder <- "path/to/desired/output/"    # where results will be saved
```

4. Run the script:

```r
source("00_PBA_execution_multiple.R")
```

The script will create a dated subfolder within `out.Folder` containing a PDF report with tables and figures, and (optionally) an Excel file with simulation results.

### Reproducing specific tables from the paper

Tables 1–3 in the paper correspond to three simulation scenarios that vary the relative magnitude of misclassification and confounding bias. All scenarios use:

| Setting | Value |
|---------|-------|
| Realizations (`set.r`) | 10,000 |
| Sample size (`set.n`) | 1,000 |
| PBA iterations (`set.m`) | 10,000 |
| Effect measure (`measure`) | `"OR"` |
| Effect scale (`effect.scale`) | `1` (multiplicative) |

The scenario-specific parameters (sensitivity, specificity, confounder prevalence, and effect sizes) are listed in the footnotes of each table in the paper. Enter these values in the `perm.mod.vars` section of `00_PBA_execution_multiple.R`:

```r
perm.mod.vars <- expand.grid(
  stringsAsFactors = FALSE,
  set.outcome.measure = measure,
  set.r           = 1 * 10^4,
  set.n           = 10^3,
  set.m           = 10^4,
  set.Prev.C      = ...,          # confounder prevalence
  set.intercept.X = ...,          # P(X=1 | C=0)
  set.intercept.Y = ...,          # P(Y=1 | X=0, C=0)
  set.Effect.X_Y  = ...,          # OR for X on Y (adjusted for C)
  set.Effect.C_Y  = ...,          # OR for C on Y (adjusted for X)
  set.Effect.C_X  = ...,          # OR for C on X
  set.se.X        = ...,          # sensitivity
  set.sp.X        = ...,          # specificity
  set.se.beta.97.5 = ...,         # beta distribution spread for Se
  set.se.beta.02.5 = ...,
  set.sp.beta.97.5 = ...,         # beta distribution spread for Sp
  set.sp.beta.02.5 = ...
)
```

Appendix Tables 5–6 replicate the primary scenario for the risk ratio and risk difference. To run these, change `measure` to `"RR"` or `"RD"`.

### Other options in `00_PBA_execution_multiple.R`

| Option | Default | Description |
|--------|---------|-------------|
| `export.smry` | `1` | Export results to Excel (`1` = yes, `0` = no) |
| `prob.checks` | `1` | Generate probability QC tables (`1` = yes, `0` = no) |
| `detail` | `0` | Additional diagnostics (`1` = yes) |
| `seed.chosen` | `NA` | Random seed (`NA` = random but tracked; set integer for exact replication) |
| `fixed.seed` | `0` | Use same seed for each parameter set (`1` = yes) |

## Repository structure

```
├── 00_PBA_execution_multiple.R       # Master script (start here)
├── 01_PBA_simple_functions.R         # Measure-specific utility functions
├── 02_PBA_warn_err_fatal_check.R     # Input validation
├── 03_PBA_all_probs_calculations.R   # Probability calculations
├── 04_PBA_main_iterations.R          # Core simulation engine
├── 05_PBA_smry_iterations.R          # Summary statistics across realizations
├── 06_PBA_tables.R                   # Table generation for PDF report
├── 07_PBA_exports.R                  # Excel export
├── 08_PBA_plots.R                    # Figures
├── 09_PBA_render.Rmd                 # R Markdown report template
├── TEXT_*.Rmd                        # Supplementary text for report
├── README.md                         # This file
└── DevelopmentWalkthrough.md         # Detailed developer documentation
```

## Output

Each run produces:

- **PDF report** — tables, figures, and diagnostics for the simulation scenario
- **Excel workbook** (optional) — numeric results for further analysis

## Citation

```
[To be updated]
```

## License

This project is licensed under the [MIT License](LICENSE).

## Contact

Tyler C. Richter — tyler.c.richter@gmail.com
