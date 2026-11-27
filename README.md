# TransCR-LS

**Semiparametric Transfer Learning for Competing Risks under Label Shift**

![Language](https://img.shields.io/badge/Language-R-276DC3?logo=r&logoColor=white)

This repository provides the R implementation of the proposed semiparametric transformation model for competing risks data under label shift.

---

## Repository Structure

```text
TransCR-LS/
├── cr_estimator.R      # Model fitting
├── utility_functions.R # Helper and supporting functions
├── source.csv          # Simulated source data
├── target.csv          # Simulated target data
└── README.md
```

## Requirements

The implementation requires R and the [`nloptr`](https://cran.r-project.org/package=nloptr) package for numerical optimization:

```r
install.packages("nloptr")
```

## Quick Start

### Simulated Data
The included example dataset contains **1,200** source observations and **800** target observations:
* `source.csv`: Follow-up times, covariates, and event indicators (`cause = 0` for censoring; `cause = 1` or `2` for competing event types).
* `target.csv`: Target population covariates.

### Example Usage
The following example fits a competing risks transformation model using **proportional odds (`PO`)** for cause 1 and **proportional hazards (`PH`)** for cause 2:

```r
source("cr_estimator.R")

# Load simulated source and target datasets
source_data <- read.csv("source.csv")
target_data <- read.csv("target.csv")

# Fit the competing risks transformation model
fit <- fit_cr(source_data, target_data, links = c("PO", "PH"))

# Compute variance-covariance estimates and confidence intervals
variance <- vcov_cr(fit, source_data, target_data, merge_equal = TRUE)
print(variance$coefficients)
```

### Example Output
The output reports the estimated regression coefficients, standard errors, and 95% confidence intervals for each event type:

```text
            estimate         se      lower      upper
cause1.z1  0.7615770 0.10776627  0.5503590  0.9727950
cause1.z2 -0.8690746 0.11205312 -1.0886947 -0.6494545
cause2.z1  0.8905324 0.09966999  0.6951828  1.0858820
cause2.z2  0.9191866 0.11466696  0.6944435  1.1439298
```
