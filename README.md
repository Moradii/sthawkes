# sthawkes

<!-- badges: start -->
[![Lifecycle: experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
[![License: GPL (>= 2)](https://img.shields.io/badge/License-GPL%20(%3E%3D%202)-blue.svg)](https://www.gnu.org/licenses/gpl-2.0)
[![R-CMD-check](https://github.com/Moradii/sthawkes/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/Moradii/sthawkes/actions)
<!-- badges: end -->

**sthawkes** is an R package for efficient simulation and parameter estimation
of univariate unmarked parametric spatio-temporal Hawkes point processes.
It provides a clean S3 interface built around the `sth` object class, with
computationally intensive routines implemented in C++ via
[Rcpp](https://www.rcpp.org/) and
[RcppEigen](https://cran.r-project.org/package=RcppEigen).

---

## Model

A spatio-temporal Hawkes process is a self-exciting point process whose
conditional intensity at location $\mathbf{s} \in S \subseteq \mathbb{R}^2$
and time $t \in T \subseteq \mathbb{R}^+$ is:

$$\lambda(\mathbf{s}, t \mid \mathcal{H}_t) = \mu(\mathbf{s}) + k \sum_{(s_i, t_i) \in \mathcal{H}_t} g(\mathbf{s} - \mathbf{s}_i, t - t_i)$$

where $\mu(\mathbf{s}) \geq 0$ is the background intensity, $k \in [0, 1)$
is the branching ratio, and $g$ is the triggering kernel governing how each
event excites future events in space and time.

The current release implements the **exponential-Gaussian** kernel:

$$g(\Delta\mathbf{s}, \Delta t) = \underbrace{\alpha e^{-\alpha \Delta t}}_{\text{temporal}} \cdot \underbrace{\frac{1}{2\pi\sigma^2} e^{-\lVert\Delta\mathbf{s}\rVert^2 / (2\sigma^2)}}_{\text{spatial}}$$

parametrised by $k \in [0,1)$ (branching ratio), $\alpha > 0$ (temporal decay
rate), and $\sigma > 0$ (spatial spread, as a standard deviation). The package
is designed for extensibility: support for additional triggering kernels is 
planned for future releases.

<p align="center">
  <img src="man/figures/pretty_plot.png" width="70%" alt="Simulated spatio-temporal Hawkes process"/>
  <br>
  <em>Hawkes point patterns often exhibit clustering behaviour.<br>Simulated realisation coloured by generation (k = 0.999, α = 1.5, σ = 0.08, T = [0, 10]).</em>
</p>

---

## Installation

### Prerequisites

This package requires compilation of C++ code.

- **Windows:** download and install Rtools from [here](https://cran.r-project.org/bin/windows/Rtools/), then restart R.
- **macOS:** install the Xcode Command Line Tools (`xcode-select --install` in a terminal).
- **Linux:** a C++ compiler (e.g. `g++`) is typically available by default.

### Install from GitHub

```r
# Using remotes:
install.packages("remotes")
remotes::install_github("Moradii/sthawkes")

# Or using pak:
install.packages("pak")
pak::pkg_install("Moradii/sthawkes")
```

A CRAN submission is planned for a future release.

---

## Quick Start

### Simulation

```r
library(sthawkes)
library(spatstat.geom)

# Constant background intensity, rectangular region (PO method):
sim <- rsthawkes(
  mu     = 0.3,
  kernel = c("exponential", "gaussian"),
  params = list(k = 0.7, alpha = 1.0, sigma = 0.05),
  t_region = c(0, 10),
  s_region = owin(xrange = c(-3, 3), yrange = c(-3, 3)),
  method = "PO"
)

print(sim)
plot(sim)
plot(sim, generations = TRUE)
```

```r
# Spatially varying background intensity, polygonal region:
mu_fn <- function(x, y) {
  5 * (exp(-(x^2 + y^2) / 0.3) +
       exp(-((x - 1)^2 + (y - sqrt(3))^2) / 0.3) +
       exp(-((x + 1)^2 + (y - sqrt(3))^2) / 0.3))
}

poly <- matrix(c(
   4,  0,  2,  3.46, -2,  3.46,
  -4,  0, -2, -3.46,  2, -3.46
), ncol = 2, byrow = TRUE)

sim2 <- rsthawkes(
  mu       = mu_fn,
  kernel   = c("exponential", "gaussian"),
  params   = list(k = 0.5, alpha = 1.0, sigma = 0.05),
  t_region = c(0, 10),
  s_region = poly,
  method   = "PO"
)
```

### Parameter Estimation

```r
# Simulate a pattern to fit:
sim <- rsthawkes(
  mu = 0.15,
  params = list(k = 0.5, alpha = 1, sigma = 0.1),
  t_region = c(0, 10),
  s_region = owin(xrange = c(-3, 3), yrange = c(-3, 3))
)

# Provide initial values (optional but recommended):
initval <- c(mu = 0.1, k = 0.5, alpha = 1.0, sigma = 0.1)

# Maximum Likelihood Estimation:
fit_mle <- stppm(sim, method = "MLE", initval = initval)

# Expectation-Maximisation:
fit_em <- stppm(sim, method = "EM", initval = initval)
```

---

## Key Features

- **Two simulation algorithms:**
  - *Parents-and-Offspring (PO)*: directly simulates the branching structure,
    tracking event generations. Generally faster, especially for large $k$.
  - *Acceptance-Rejection (AR)*: Ogata's modified thinning algorithm (1981).
    Does not track generations.

- **Two estimation methods:**
  - *MLE*: maximises the log-likelihood via numerical optimisation. Supports
    multiple optimisers (`"Nelder-Mead"`, `"BFGS"`, `"L-BFGS-B"`, and others
    via `optim`, plus a custom `"fletcher_powell"` implementation).
  - *EM*: exploits the latent branching structure for faster convergence and
    greater robustness to initial values.
  - *INLA*: Bayesian inference via Integrated Nested Laplace Approximations
    (planned for a future release).

- **S3 class `sth`** with `print`, `summary`, `plot`, and `st_volume` methods,
  plus `as.sth` for importing external point pattern data.

- **Efficient C++ backend** via Rcpp and RcppEigen, including:
  - Analytical evaluation of the log-likelihood integral using the Gauss error
    function (`std::erf`), avoiding numerical quadrature.
  - SIMD-level vectorisation of `std::erf` via RcppEigen's `unaryExpr`.
  - Pre-computation of iteration-invariant terms in the EM M-step.

- **Spatial and temporal edge-effect mitigation** via spatial buffering
  ($4\sigma$ beyond the observation window) and optional `past_points`.

---

## The `sth` Class

Simulated or imported point patterns are stored as objects of class `sth`:

```r
print(sim)
#> Object of class 'sth' (Spatio-Temporal Hawkes Pattern)
#> ------------------------------------------------------
#> Number of events:  427
#> Temporal range:    [0, 10]
#> Spatial region:    [−3, 3] x [−3, 3] (area: 36)
#> Mu:                0.3
#> Temporal Kernel:   exponential
#> Spatial Kernel:    gaussian
#> Parameters:        k=0.7, alpha=1, sigma=0.05
#> Simulation method: PO (Parents-and-Offspring)
#>
#> Preview (first 6 rows):
#>           t          x          y generation
#> 1 0.0078811  0.3979932 -0.5365828          0
#> 2 0.0112491 -1.0234567  0.1234890          1
#> ...
```

External data can be imported via `as.sth()`.

---

## Related Packages

Several R packages address spatio-temporal Hawkes processes with different
scope. `stelfi` fits self-exciting models via maximum likelihood using Template
Model Builder, but provides no simulation and no EM. `stpphawkes` offers
simulation and MLE but lacks EM and INLA. `stopp` supports simulation and MLE 
for ETAS and Poisson processes on both  Euclidean space and linear networks. 
`inlabru` provides flexible Bayesian inference via INLA but requires 
self-exciting intensities to be reformulated within the log-Gaussian Cox process 
framework, which may not naturally accommodate the recursive structure of 
Hawkes-type models.

Unlike existing alternatives, **sthawkes** combines two simulation algorithms
(PO and AR), three estimation methods (MLE, EM, and INLA in development), and
a fast C++/Eigen backend in a single unified framework. It is also designed
with a flexible kernel system intended to host multiple triggering kernels in
future releases.

---

## References

- Bernabeu, A., Zhuang, J., and Mateu, J. (2025). Spatio-temporal Hawkes point
  processes: A review. *Journal of Agricultural, Biological and Environmental
  Statistics*, 30(1), 89–119.
  <https://doi.org/10.1007/s13253-024-00653-7>

- Ogata, Y. (1981). On Lewis' simulation method for point processes. *IEEE
  Transactions on Information Theory*, 27(1), 23–31.
  <https://doi.org/10.1109/TIT.1981.1056305>

- Veen, A. and Schoenberg, F.P. (2008). Estimation of space–time branching
  process models in seismology using an EM-type algorithm. *Journal of the
  American Statistical Association*, 103(482), 614–624.

---

## Authors

Omar Haddad, Alba Bernabeu, Jorge Mateu, Mehdi Moradi.

*Maintainer:* Mehdi Moradi <m2.moradi@yahoo.com>
