# FARS: Factor-Augmented Regression Scenarios <img src="man/figures/logo.png" align="right" height="139" alt="FARS logo" />

<!-- badges: start -->
[![R-CMD-check](https://github.com/GPEBellocca/FARS/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/GPEBellocca/FARS/actions/workflows/R-CMD-check.yaml)
[![CRAN status](https://www.r-pkg.org/badges/version/FARS)](https://CRAN.R-project.org/package=FARS)
[![CRAN downloads](https://cranlogs.r-pkg.org/badges/grand-total/FARS)](https://CRAN.R-project.org/package=FARS)
[![arXiv](https://img.shields.io/badge/arXiv-2507.10679-b31b1b.svg)](https://arxiv.org/abs/2507.10679)
<!-- badges: end -->

`FARS` provides a comprehensive framework in R for modelling and forecasting economic scenarios based on **multi-level dynamic factor models (ML-DFMs)** and **factor-augmented quantile regressions (FA-QRs)**.

With `FARS` you can:

1. Extract global and group-specific factors using a flexible multi-level factor structure.
2. Compute asymptotically valid confidence regions for the estimated factors, accounting for uncertainty in the factor loadings.
3. Estimate factor-augmented quantile regressions, together with their standard errors.
4. Recover full predictive conditional densities from the estimated quantiles.
5. Obtain risk measures based on extreme quantiles of the conditional densities.
6. Estimate the conditional density and its extreme quantiles when the factors are stressed.

## Installation

Install the released version from CRAN:

```r
install.packages("FARS")
```

Or the development version from GitHub:

```r
# install.packages("devtools")
devtools::install_github("GPEBellocca/FARS")
```

## Getting started

The best place to start is the [package vignette](https://arxiv.org/abs/2507.10679), which explains the methodology and walks through the full workflow (factor extraction, quantile regressions, predictive densities and stressed scenarios) in two applications:

- **Inflation in Europe**: extracting factors, estimating conditional densities and building stressed scenarios.
- **Growth-at-risk in the United States**: replicating González-Rivera, Rodríguez-Caballero and Ruiz (2024), *Expecting the unexpected: Stressed scenarios for economic growth*, Journal of Applied Econometrics, 39(5), 926–942. [doi:10.1002/jae.3060](https://doi.org/10.1002/jae.3060)

In R, run `browseVignettes("FARS")` or browse the help pages with `help(package = "FARS")`.

## Citation

If you use `FARS` in your research, please cite:

> Bellocca, G. P., Garrón, I., Rodríguez-Caballero, C. V., & Ruiz, E. (2026). FARS: Factor Augmented Regression Scenarios in R. *arXiv preprint* arXiv:2507.10679.

## Authors

- **Gian Pietro Bellocca** (maintainer)
- Ignacio Garrón
- C. Vladimir Rodríguez-Caballero
- Esther Ruiz

Bug reports and suggestions are welcome on the [issue tracker](https://github.com/GPEBellocca/FARS/issues).
