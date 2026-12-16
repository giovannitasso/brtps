
<!-- README.md is generated from README.Rmd: edit README.Rmd and run devtools::build_readme() -->
<p align="center">
<img src="man/figures/logo.png" alt="brtps logo" width="200">
</p>

# brtps: Bayesian Regularized Thin Plate Splines

<!-- badges: start -->

[![R-CMD-check](https://github.com/giovannitasso/brtps/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/giovannitasso/brtps/actions/workflows/R-CMD-check.yaml)
[![Lifecycle:
experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
[![License: GPL
v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0)
<!-- badges: end -->

**Bayesian spatial models with regularized thin plate splines.**

`brtps` fits spatial regression models in which the spatial random field
is approximated with **regTPS** (Cavieres & Krumscheid, 2026). Instead
of a mesh or a covariance function, the field is written in the
eigenfunctions of the thin plate spline penalty: the smooth, large-scale
patterns are kept and the roughest ones are dropped. In practice this
gives

- **a small model**: in the paper, regTPS needed 43–52% fewer parameters
  than the SPDE approach for large samples;
- **only two hyperparameters**: the smoothing parameter α and the noise
  σ, with no range parameter to tune;
- **full Bayesian inference**: models are written in
  [TMB](https://github.com/kaskr/adcomp) and sampled with the no-U-turn
  sampler of [SparseNUTS](https://noaa-afsc.github.io/SparseNUTS/).

<picture>
<source media="(prefers-color-scheme: dark)" srcset="man/figures/README-hero-dark.png">
<img alt="Posterior mean and uncertainty of a spatial field fitted with brtps" src="man/figures/README-hero-light.png">
</picture>

<sup>**Left:** posterior mean of the spatial field u(s) for the
simulated data set `brtps_sim`, with shaded relief and contour lines.
**Right:** posterior standard deviation; the lines are the zero level of
30 posterior draws, tightly bundled where the sign of the field is clear
and spread out where it is not. Dots mark the 150 observed sites. Fitted
with the code in [Quick start](#quick-start).</sup>

> **Status:** experimental. The spatial model with a Gaussian response
> works and has been checked against the authors’ own code. Other
> response families and the spatio-temporal model are on the way; see
> [What works today](#what-works-today).

## Installation

1.  **Compiler.** `brtps` compiles C++ code. On Windows install
    [Rtools](https://cran.r-project.org/bin/windows/Rtools/); on macOS,
    the Xcode command line tools (`xcode-select --install` in the
    Terminal).

2.  **The package**, from GitHub:

    ``` r
    install.packages("remotes")
    remotes::install_github("giovannitasso/brtps")
    ```

3.  **The sampler.** Needed for MCMC, the default; not needed for the
    quick Laplace approximation.

    ``` r
    install.packages("StanEstimators",
                     repos = c("https://andrjohns.r-universe.dev", "https://cloud.r-project.org"))
    remotes::install_github("noaa-afsc/SparseNUTS")
    install.packages(c("future", "callr"))   # optional: run chains in parallel
    ```

## Quick start

The package includes a simulated data set: 150 locations on the unit
square, two covariates and a smooth spatial field.

``` r
library(brtps)
head(brtps_sim)
#>           s1         s2         x1         x2         y          u
#> 1 0.69867347 0.16424758 -0.1485921  0.3961734 0.7634286 0.02432675
#> 2 0.55653051 0.04851261 -0.1829528  0.2161905 0.8031647 0.26726357
#> 3 0.14013996 0.98318545 -0.8581478  0.7437891 1.1031194 0.99224376
#> 4 0.28572331 0.53546831  0.9581592 -0.4791441 2.4313903 0.73340758
#> 5 0.55536901 0.75417881 -0.8390769  0.2452669 1.8525011 0.91117196
#> 6 0.02513115 0.73895138 -0.7597243 -0.7554149 2.9069318 1.56183864
```

A model is a formula for the covariates plus a spatial component built
with `regtps_s()`, which takes the two coordinate columns:

``` r
fit <- brtps(y ~ x1 + x2, data = brtps_sim,
             model = regtps_s(s1, s2, k_s = 100, m_s_trunc = 0.95),
             chains = 4, num_samples = 1000, seed = 2026)
```

``` r
summary(fit)
#> Bayesian regularized thin plate spline model (brtps)
#>  Formula: y ~ x1 + x2
#>  Family:  gaussian (identity link)
#>  Spatial: regTPS, k = 100, M = 82 (95.3% of the prior variance), null space 2 (centred)
#>  Data:    150 observations
#>  Engine:  SparseNUTS (dense metric); 4000 draws from 4 chain(s); 45.7 seconds
#> 
#> Regression coefficients:
#>               mean     sd   q2.5    q50  q97.5 rhat ess_bulk ess_tail
#> (Intercept)  1.540 0.0230  1.490  1.540  1.580    1     4530     2650
#> x1           0.519 0.0281  0.464  0.519  0.573    1     4760     2640
#> x2          -0.920 0.0484 -1.020 -0.920 -0.827    1     4260     2720
#> 
#> Hyperparameters:
#>        mean     sd  q2.5   q50 q97.5 rhat ess_bulk ess_tail
#> sigma 0.279 0.0211 0.242 0.277 0.324    1     2410     2620
#> alpha 0.449 0.1090 0.264 0.440 0.697    1     1180     1640
#> 
#> Priors:
#>   beta      ~ flat (improper)
#>   intercept ~ flat (improper)
#>   alpha     ~ lognormal(-7.05, 0.75), centred at log(alpha_ref / median(v))
#>   sigma     ~ PC prior, P(> 1) = 0.05 [exponential(rate = 2.996)]
```

The data were simulated with an intercept of 1, coefficients 0.5 and
−0.8 and a noise standard deviation of 0.3; with a single simulated data
set the estimates scatter around these values. The intercept also
absorbs the average of the simulated field, which is 0.53 here.

### Maps

`predict()` gives posterior summaries at any set of locations. With
`type = "spatial"` it returns the field alone, so no covariates are
needed:

``` r
grid <- expand.grid(s1 = seq(0, 1, length.out = 60),
                    s2 = seq(0, 1, length.out = 60))
field <- cbind(grid, predict(fit, newdata = grid, type = "spatial"))
head(field, 3)
#>           s1 s2      mean        sd        q2.5       q50    q97.5
#> 1 0.00000000  0 0.7201267 0.3298333  0.07713128 0.7161409 1.383506
#> 2 0.01694915  0 0.6434595 0.3192648  0.01602399 0.6408577 1.277007
#> 3 0.03389831  0 0.5646297 0.3098494 -0.05021752 0.5629569 1.168699
```

``` r
library(ggplot2)
ggplot(field, aes(s1, s2, fill = mean)) +
  geom_raster() +
  scale_fill_gradient2(low = "#257de0", mid = "#efefef", high = "#ec4647") +
  coord_equal()
```

### Diagnostics and model comparison

The draws work with [posterior](https://mc-stan.org/posterior/),
[bayesplot](https://mc-stan.org/bayesplot/) and
[loo](https://mc-stan.org/loo/):

``` r
draws <- posterior::as_draws_array(fit, variable = c("x1", "x2", "sigma", "alpha"))
bayesplot::mcmc_trace(draws)
loo::loo(fit)
```

For a quick check before running MCMC, `engine = "laplace"` fits a
Gaussian approximation at the posterior mode in a second or two.

## Main options

| Argument           | What it does                                                                                                                                                                                                                                        | Default                   |
|--------------------|-----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|---------------------------|
| `regtps_s(s1, s2)` | Coordinates of the spatial field (column names in `data`).                                                                                                                                                                                          | required                  |
| `k_s`              | Number of thin plate spline basis functions (knots), smaller than the number of distinct locations.                                                                                                                                                 | `min(floor(0.95 n), 450)` |
| `m_s_trunc`        | Share of the prior variance to keep, between 0.5 and 1.                                                                                                                                                                                             | `0.95`                    |
| `alpha_ref`        | Reference α used only to choose the truncation.                                                                                                                                                                                                     | `1`                       |
| `priors`           | Priors set with `brtps_priors()`. The defaults are `sigma = prior_pc(1, 0.05)` and `alpha = prior_lognormal_ref(0.75)`, a lognormal centred at the reference α of the truncation rule; the paper’s simulations use `alpha = prior_lognormal(0, 1)`. | see text                  |
| `engine`           | `"snuts"` (SparseNUTS), `"tmbstan"` or `"laplace"`.                                                                                                                                                                                                 | `"snuts"`                 |

The formula decides how the mean is handled. With `y ~ 0` the model is
the one in the paper, where the spline null space {1, s1, s2} carries
the mean. With an intercept (`y ~ 1 + ...`) the field gets a sum-to-zero
constraint so the two do not compete.

## What works today

| Feature                                                 | Status      |
|---------------------------------------------------------|-------------|
| Spatial model, Gaussian response                        | Available   |
| Poisson, binomial, Gamma and lognormal responses        | In progress |
| Spatio-temporal model (`regtps_st()`)                   | Planned     |
| Samplers: SparseNUTS, tmbstan and Laplace approximation | Available   |
| Predictions, posterior predictive draws, PSIS-LOO       | Available   |

## Validation

- With the simulation locations of the paper, the basis gives the
  truncation levels of Tables 1 and 3 (M = 45, 90, 131, 177; and 83, 93,
  107, 131).
- On the German NO2 data of Section 5 (386 stations), `brtps` and the
  authors’ own TMB code give the same posterior mode (log α = 2.4583,
  log σ = 0.1642) and the same field (differences below 1e-6).
- The Gaussian likelihood uses sufficient statistics, so memory grows
  with M² instead of N·M²: a fit with N = 400 and M ≈ 300 needs about
  0.5 GB.

## Citation

If you use `brtps`, please cite the paper (`citation("brtps")` gives
both entries):

> Cavieres, J. and Krumscheid, S. (2026). regTPS: a novel approach to
> approximate a Gaussian random field for Bayesian spatial modeling.
> *Statistics and Computing*, 36, 261.
> <https://doi.org/10.1007/s11222-026-10990-x>

## For developers

    R/regtps_s.R          spatial component: TPS basis, eigendecomposition, truncation
    R/brtps.R             brtps(): formula -> TMB object -> engine -> fit
    R/families.R          observation models (one entry per family)
    R/priors.R            prior constructors and brtps_priors()
    R/engines.R           SparseNUTS, tmbstan and Laplace
    R/methods.R           summary, predict, coef, loo, posterior draws
    src/brtps.cpp         one TMB library; dispatches on the model name
    src/brtps/*.hpp       regtps_s model, families and priors in C++
    tests/testthat/       tests, including the truncation levels of the paper

Adding a family means one entry in `R/families.R` and one `case` in
`src/brtps/families.hpp`. Adding a model, such as `regtps_st`, means a
constructor in `R/`, a header in `src/brtps/` and one line in the
dispatcher of `src/brtps.cpp`. This README is generated from
`README.Rmd`; edit that file and run `devtools::build_readme()`.
