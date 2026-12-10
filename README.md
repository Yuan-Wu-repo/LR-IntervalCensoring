# Interval-Censored Survival Analysis

This repository provides R and SAS code and data for two related works on interval-censored survival data:

- Research article: **A Likelihood Ratio Testing Approach for Interval-Censored Data**, by Yuan Wu and Susan Halabi.
- Book chapter: **Interval Censoring**.

## Software Requirements

The following R packages are used in the research article and book chapter:

- MASS
- pracma
- splines
- survival
- ICsurv
- PenIC
- readxl
- Rcpp
- RcppArmadillo
- ggplot2
- interval (book chapter)
- icenReg (book chapter)

The additional packages can be installed using:

```r
install.packages(c("MASS", "pracma", "survival", "ICsurv",
                   "PenIC", "readxl", "Rcpp", "RcppArmadillo",
                   "ggplot2", "interval", "icenReg"))
```

The comparisons with the method of Zeng, Mao, and Lin (2016) require the `unireg` executable from the IntCens software:

https://dlin.web.unc.edu/software/IntCens/

Download the Linux executable and place it in the repository directory with the filename `unireg`.

The proportional hazards diagnostic scripts automatically download and compile the required C++ code provided by Xu, Zeng, and Lin
(2026) from:

https://github.com/yangjc-xu/check-cox-int

No manual download is required. However, an internet connection for the initial download and a working C++ compiler are required. 

SAS analyses in the book chapter require SAS/STAT with `PROC ICLIFETEST` and `PROC ICPHREG`.

Run all R scripts with the repository directory as the working directory. For example, after cloning the repository, use:

```bash
cd LR-IntervalCensoring
```

The scripts use relative paths and generate their output files in this directory. The simulation and Trial 98 regression scripts that use the Linux `unireg` executable must be run in a compatible Linux environment.

## Shared Functions and Data

### `functions.R`

Contains the supporting functions for:

- Computing the spline-based sieve maximum likelihood estimator (MLE) using the unconstrained maximization (UM) approach.
- Computing variance estimates for the Cox regression coefficients.
- Constructing spline bases and knot sequences.
- Implementing the comparison with the Zeng method.

### `Trial98_interval_censored_451.xlsx`

Contains the processed interval-censored data for 451 participants from Trial 98, a randomized placebo-controlled trial of primaquine for preventing *Plasmodium vivax* infection in Papua New Guinean children.

The workbook includes the analysis-ready dataset and individual assessment schedules used in the model-based bootstrap procedure. The data were obtained from publicly available longitudinal data associated with Robinson et al. (2015) and Hofmann et al. (2017).

The Hemophilia dataset used in both works is available in the R package ICsurv.

## Research Article: A Likelihood Ratio Testing Approach for Interval-Censored Data

### Simulation Studies

#### `simulation_estimation.R`

Compares the estimation accuracy, computational efficiency, and numerical stability of four estimation methods: UM, Lu, Zeng, and ICsurv.

The script performs 1,000 simulation replications for each sample size and generates the numerical results for Table 1 and the estimated baseline survival curves for Figure 1.

Run the following commands from a terminal:

```bash
Rscript simulation_estimation.R 50
Rscript simulation_estimation.R 100
Rscript simulation_estimation.R 200
Rscript simulation_estimation.R 500
```

The output includes bias, standard deviation, mean squared error, computing time, failure rate, integrated squared error, censoring rates, and estimated baseline survival curves.

The sample-size-specific results for Table 1 and the censoring rates are saved in `Table1_n<size>.csv` and `Censoring_n<size>.csv`, respectively.

#### `make_Figure1_ggplot.R`

After completing the estimation simulations for all four sample sizes, run:

```bash
Rscript make_Figure1_ggplot.R
```

The script reads `Figure1_curves_n50.csv`, `Figure1_curves_n100.csv`, `Figure1_curves_n200.csv`, and `Figure1_curves_n500.csv` and generates the four-panel Figure 1 in `Figure1_survival_all_sizes.pdf` and `Figure1_survival_all_sizes.png`.

#### `simulation_bootstrap.R`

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

### Real-Data Analyses

#### `Trial98_analysis.R`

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

#### `hemophilia_PH_diagnostic.R`

Assesses the proportional hazards assumption for the Hemophilia dataset using the method of Xu, Zeng, and Lin (2026). This script also reproduces the Hemophilia proportional hazards diagnostic reported in the book chapter.

Run:

```bash
Rscript hemophilia_PH_diagnostic.R
```

## Book Chapter: Interval Censoring

The following additional programs reproduce the Hemophilia and Trial 98 analyses in the book chapter. The chapter uses the same supporting functions, datasets, and IntCens executable described above.

### Hemophilia: Nonparametric Survival Analysis

1. Run `Hemophilia_R_analysis.R` to fit the interval-censored NPMLE, compute Sun's score test, and fit the Kaplan–Meier curves and ordinary log-rank test after naive conversion using right endpoints. The script creates `Hemophilia_R_fits.RData` and `hemophilia_SAS_input.csv`.
2. Run `Hemophilia_ICLIFETEST.sas` in SAS to obtain the interval-censored survival estimates and generalized log-rank test. It creates `hemophilia_SAS_survival.csv`.
3. Run `Hemophilia_ggplot.R` to generate `Hemophilia_Figure1_3.pdf` and `Hemophilia_Figure1_3.png` from the R fits and SAS survival estimates.

```bash
Rscript Hemophilia_R_analysis.R
# Run Hemophilia_ICLIFETEST.sas in SAS, then:
Rscript Hemophilia_ggplot.R
```

The chi-square reference p-values in the chapter can be calculated using `pchisq(c(287.4916, 388.8765, 434), df = 3, lower.tail = FALSE)` in R. These are based on the displayed (rounded) test statistics. The Hemophilia proportional hazards diagnostic is reproduced by `hemophilia_PH_diagnostic.R`, as described above.

### Trial 98: Cox PH Regression

1. Run `Trial98_comparison.R` for the bootstrap LRT (1,000 bootstrap replications), UM, ICsurv, Zeng, Lu, icenReg (500 bootstrap samples for standard errors), and Weibull regression. The script also performs the proportional hazards diagnostic and creates `trial98_SAS_input.csv`. Regression estimates, standard errors, and p-values are saved in `trial98_chapter_estimates.csv`, `trial98_chapter_SEs.csv`, and `trial98_chapter_pvalues.csv`, respectively.
2. Run `Trial98_ICPHREG.sas` in SAS for the interval-censored Cox PH regression with seven regression covariates. It creates `trial98_SAS_estimates.csv` and `trial98_SAS_covariance.csv`.
3. Run `Trial98_SAS_Wald.R` to obtain the SAS individual and global Wald p-values reported in the chapter. The global test uses the seven regression coefficients and their covariance matrix; the spline coefficients are excluded. The individual and global p-values are saved in `trial98_SAS_pvalues.csv`.

```bash
Rscript Trial98_comparison.R
# Run Trial98_ICPHREG.sas in SAS, then:
Rscript Trial98_SAS_Wald.R
```

Run the SAS programs with the repository directory as the SAS working directory, or specify full paths in the SAS import and export statements. If R and SAS are run on different systems, transfer the generated input CSV files to the SAS working directory and the exported CSV files back to the R working directory before running the subsequent R scripts.

## Reproducibility

Intermediate CSV files, saved R objects, and figures are generated by the supplied programs and are not included in the repository. Run the programs in the order described above.

Random seeds for the simulations, bootstrap procedures, and proportional hazards diagnostics are specified in the corresponding scripts. The simulation studies may require substantial computing time, particularly for the bootstrap procedure and the Lu and Zeng methods.

Computing times and numerical convergence may vary across computing environments.
