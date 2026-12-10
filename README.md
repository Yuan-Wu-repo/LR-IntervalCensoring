## Overview

This repository provides R and SAS code for two related works
on interval-censored survival data:

- Research article: "A Likelihood Ratio Testing Approach for
  Interval-Censored Data."
- Book chapter: "Interval Censoring."

The following sections describe the corresponding code, data,
software requirements, and instructions for reproducing the results.

## Research Article

# A Likelihood Ratio Testing Approach for Interval-Censored Data

Yuan Wu and Susan Halabi

This repository provides the R code and data for reproducing the simulation studies and real-data analyses presented in our manuscript, **A Likelihood Ratio Testing Approach for Interval-Censored Data**.

## Software Requirements

The following R packages are required:

- MASS
- pracma
- splines
- survival
- ICsurv
- PenIC
- readxl
- Rcpp
- RcppArmadillo

The additional packages can be installed using:

```r
install.packages(c("MASS", "pracma", "survival", "ICsurv",
                   "PenIC", "readxl", "Rcpp", "RcppArmadillo"))
```

The comparisons with the method of Zeng, Mao, and Lin (2016) require the `unireg` executable from the IntCens software:

https://dlin.web.unc.edu/software/IntCens/

Download the Linux executable and place it in the repository directory with the filename `unireg`.

The proportional hazards diagnostic scripts automatically download the C++ code provided by Xu, Zeng, and Lin (2026) from:

https://github.com/yangjc-xu/check-cox-int

A working C++ compiler is required for these diagnostics.

All scripts should be executed from the repository directory.

## Functions

### `functions.R`

Contains the supporting functions for:

- Computing the spline-based sieve maximum likelihood estimator (MLE) using the unconstrained maximization (UM) approach.
- Computing variance estimates for the Cox regression coefficients.
- Constructing spline bases and knot sequences.
- Implementing the comparison with the Zeng method.

## Simulation Studies

### `simulation_estimation.R`

Compares the estimation accuracy, computational efficiency, and numerical stability of four estimation methods: UM, Lu, Zeng, and ICsurv.

The script performs 1,000 simulation replications for each sample size and generates the numerical results for Table 1 and the baseline survival curves for Figure 1.

Run the following commands from a terminal:

```bash
Rscript simulation_estimation.R 50
Rscript simulation_estimation.R 100
Rscript simulation_estimation.R 200
Rscript simulation_estimation.R 500
```

The output includes bias, standard deviation, mean squared error, computing time, failure rate, integrated squared error, and estimated baseline survival curves.

The survival curve output files for the four sample sizes can be combined to construct Figure 1.

### `simulation_bootstrap.R`

Compares the proposed likelihood ratio test (LRT) with model-based bootstrap inference and four Wald testing approaches: Lu, Zeng, UM Wald, and ICsurv.

For each sample size and simulation setting, 2,000 simulation replications are divided into four chunks of 500 replications. The LRT uses 100 bootstrap replications for each simulated dataset.

The script takes three command-line arguments:

- Sample size: 50, 100, 200, or 500.
- Simulation setting: `power` or `type1`.
- Chunk number: 1, 2, 3, or 4.

For example:

```bash
Rscript simulation_bootstrap.R 50 power 1
Rscript simulation_bootstrap.R 50 type1 1
```

To reproduce all simulation results for Tables 2 and 3, run:

```bash
for n in 50 100 200 500; do
  for setting in power type1; do
    for chunk in 1 2 3 4; do
      Rscript simulation_bootstrap.R $n $setting $chunk
    done
  done
done
```

Each chunk produces a CSV file containing rejection rates, rejection counts, and the corresponding numbers of valid replications.

The final rejection rates are obtained by dividing the total rejection counts across the four chunks by the corresponding total numbers of valid replications.

## Real-Data Analyses

### `Trial98_interval_censored_451.xlsx`

Contains the processed interval-censored data for 451 participants from Trial 98, a randomized placebo-controlled trial of primaquine for preventing Plasmodium vivax infection in Papua New Guinean children.

The workbook includes the analysis-ready dataset and individual assessment schedules used in the model-based bootstrap procedure.

The data were obtained from publicly available longitudinal data associated with Robinson et al. (2015) and Hofmann et al. (2017).

### `Trial98_analysis.R`

Performs the Trial 98 data analysis, including:

- Estimation of Cox regression coefficients and their standard errors.
- Individual and global hypothesis tests using the proposed LRT and four Wald testing approaches.
- Model-based bootstrap inference using 1,000 bootstrap replications.
- Comparison of estimated baseline survival functions.
- Assessment of the proportional hazards assumption using the method of Xu, Zeng, and Lin (2026).

Run:

```bash
Rscript Trial98_analysis.R
```

The script generates the numerical results, estimated baseline survival curves, and proportional hazards diagnostic results reported in the manuscript.

### `hemophilia_PH_diagnostic.R`

Assesses the proportional hazards assumption for the Hemophilia dataset available in the R package ICsurv, using the method of Xu, Zeng, and Lin (2026).

Run:

```bash
Rscript hemophilia_PH_diagnostic.R
```

## Reproducibility

## Book chapter: Interval Censoring

The following additional programs reproduce the Hemophilia and Trial 98 analyses in the book chapter. Run the R scripts from the repository directory. The chapter uses the same `functions.R`, `Trial98_interval_censored_451.xlsx`, and Linux `unireg` executable as the paper. In addition to the R packages listed above, install `interval`, `icenReg`, and `ggplot2`. SAS analyses require SAS/STAT with `PROC ICLIFETEST` and `PROC ICPHREG`.

### Hemophilia: nonparametric survival analysis

1. Run `Hemophilia_R_analysis.R` to fit the interval-censored NPMLE, compute Sun's score test, and fit the Kaplan–Meier curves and ordinary log-rank test after naive conversion using right endpoints. The script creates `Hemophilia_R_fits.RData` and `hemophilia_SAS_input.csv`.
2. Run `Hemophilia_ICLIFETEST.sas` in SAS to obtain the interval-censored survival estimates and generalized log-rank test. It creates `hemophilia_SAS_survival.csv`.
3. Run `Hemophilia_ggplot.R` to generate `Hemophilia_Figure1_3.pdf` (and PNG) from the R fits and SAS survival estimates.

```bash
Rscript Hemophilia_R_analysis.R
# Run Hemophilia_ICLIFETEST.sas in SAS, then:
Rscript Hemophilia_ggplot.R
```

The chi-square reference p-values in the chapter can be calculated using `pchisq(c(287.4916, 388.8765, 434), df = 3, lower.tail = FALSE)` in R. These are based on the displayed (rounded) test statistics. The Hemophilia proportional hazards diagnostic is reproduced by the existing `hemophilia_PH_diagnostic.R` script.

### Trial 98: Cox PH regression

1. Run `Trial98_comparison.R` for the bootstrap LRT (1,000 replications), UM, ICsurv, Zeng, Lu, icenReg (500 bootstrap samples for standard errors), and Weibull regression. The script also performs the proportional hazards diagnostic and creates `trial98_SAS_input.csv`. Regression estimates, standard errors, and p-values are saved in `trial98_chapter_estimates.csv`, `trial98_chapter_SEs.csv`, and `trial98_chapter_pvalues.csv`, respectively.
2. Run `Trial98_ICPHREG.sas` in SAS for the interval-censored Cox PH regression with seven regression covariates. It creates `trial98_SAS_estimates.csv` and `trial98_SAS_covariance.csv`.
3. Run `Trial98_SAS_Wald.R` to obtain the SAS individual and global Wald p-values reported in the chapter. The global test uses the seven regression coefficients and their covariance matrix; the spline coefficients are excluded.

```bash
Rscript Trial98_comparison.R
# Run Trial98_ICPHREG.sas in SAS, then:
Rscript Trial98_SAS_Wald.R
```

The SAS programs assume that the SAS working directory contains the input CSV files. If using a different working directory, specify full paths in their import and export statements. The SAS input and exported result CSV files are included for convenience; the supplied SAS outputs can also be used to reproduce the Hemophilia figure and the SAS Wald p-values without rerunning SAS.


Random seeds are specified in the scripts. The simulation studies may require substantial computing time, particularly for the bootstrap procedure and the Lu and Zeng methods.

Computing times and numerical convergence may vary across computing environments.
