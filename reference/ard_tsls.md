# ARD-based two-stage least squares (TSLS) for peer effects

By default, estimates the linear-in-means model without contextual
effects, \$\$y_i = \beta_0 + W_i \beta_W + x_i^\top \beta_X +
\beta\_{gy} G\_{i\cdot} y + \epsilon_i,\$\$ where \\G = D^{-1} A\\
averages over neighbors, using only ARD, degrees, traits, and outcomes.
With observed degrees, nodes with no neighbors have zero peer averages
and remain in the regression. The inverse degree is defined as zero at
these nodes.

## Usage

``` r
ard_tsls(
  object,
  y,
  traits,
  degrees = NULL,
  normalization = c("observed", "fitted"),
  vcov_type = c("HC1", "HC0", "classical"),
  contextual = NULL
)
```

## Arguments

- object:

  A `SpectralArdEstimate` object from
  [`estimate_spectrum()`](https://alexpghayes.github.io/spectralard/reference/estimate_spectrum.md).

- y:

  A numeric vector of outcomes of length `n`.

- traits:

  The `n` by `p` matrix of node-level traits entering the outcome model,
  usually the traits used to construct the ARD. Must not contain a
  constant column, since the intercept is included separately.

- degrees:

  A numeric vector of the observed degrees, of length `n`. Use finite,
  nonnegative degrees. Required when `normalization = "observed"` and
  ignored otherwise.

- normalization:

  How to normalize \\\tilde P\\ into an averaging operator: `"observed"`
  (the default, as in the paper) divides by the observed degrees, and
  `"fitted"` divides by the fitted degrees \\\tilde P 1\\, which must
  all be positive.

- vcov_type:

  The covariance estimator: `"HC1"` (the default) or `"HC0"` for
  heteroskedasticity-robust standard errors, or `"classical"` for the
  homoskedastic formula from the paper.

- contextual:

  Optional numeric vector or matrix of additional node characteristics,
  one row per node. Supply these separately from `traits`. Both own
  values and their estimated peer averages enter the regressors and
  instruments. The higher-order instruments still use the original
  `traits` and latent positions. Peer averages use the same
  normalization as the outcome. The coefficient names have prefixes
  `own_` and `peer_`. Each contextual average needs independent
  variation after controlling for the other regressors.

## Value

An `ArdTsls` object, a list with elements

- `coefficients`: named vector of estimates. `peer_effect` is the
  endogenous peer coefficient \\\beta\_{gy}\\.

- `vcov`: the estimated covariance matrix, of the type given by
  `vcov_type`.

- `vcov_type`: the covariance estimator used.

- `normalization`: the degrees used to normalize \\\tilde P\\.

- `sigma2`: the residual variance estimate \\\hat\sigma^2\\.

- `residuals`, `n`.

Use [`stats::coef()`](https://rdrr.io/r/stats/coef.html),
[`stats::vcov()`](https://rdrr.io/r/stats/vcov.html), and
[`stats::confint()`](https://rdrr.io/r/stats/confint.html) to extract
results.

## Details

The unknown averaging operator is replaced by \\\tilde G = \tilde D^{-1}
\tilde P\\, where \\\tilde P\\ is the estimated edge-probability matrix
(see
[`edge_probabilities()`](https://alexpghayes.github.io/spectralard/reference/edge_probabilities.md)).
With `normalization = "observed"`, \\\tilde D\\ holds the observed
degrees, as in the paper. With `normalization = "fitted"`, it holds the
fitted degrees \\\tilde P 1\\ (see
[`estimate_degrees()`](https://alexpghayes.github.io/spectralard/reference/estimate_degrees.md)),
so that the rows of \\\tilde G\\ sum to one. With \\\tilde X\\ the
estimated latent positions, the regressor and instrument matrices are
\$\$\tilde Z = \[1, W, \tilde X, \tilde G y\], \qquad \tilde H = \[1, W,
\tilde G W, \tilde X, \tilde G \tilde X, \tilde G^2 W, \tilde G^2 \tilde
X, \tilde G^3 W\],\$\$ and the estimator is \\\tilde\theta = (\tilde
Z^\top P_H \tilde Z)^{-1} \tilde Z^\top P_H y\\, with \\P_H\\ the
orthogonal projection onto the column space of \\\tilde H\\. Redundant
instrument columns are allowed.

## Matching degrees to the edge probabilities

The operator \\\tilde D^{-1} \tilde P\\ should pair a smooth numerator
with a smooth denominator. The true peer average \\(A y)\_i / d_i\\
pairs a noisy numerator with a noisy denominator, and because both come
from node \\i\\'s realized edges, much of their noise cancels in the
ratio. Dividing the smooth \\(\tilde P y)\_i\\ by the observed degree
\\d_i\\ breaks that pairing: the regressor becomes \$\$\frac{(\tilde P
y)\_i}{d_i} = \frac{(\tilde P y)\_i}{\bar d_i} \cdot \frac{\bar
d_i}{d_i},\$\$ where \\\bar d_i\\ is node \\i\\'s expected degree. The
factor \\\bar d_i / d_i\\ is measurement error with no counterpart in
the true peer average. Every instrument (\\\tilde G W\\, \\\tilde G
\tilde X\\, and so on) carries the same \\1 / d_i\\ factor, so the
instruments are correlated with that error and 2SLS cannot remove it.
The estimated peer effect is then pulled towards zero.

This bias does not come from estimating \\P\\: it appears even when
\\\tilde P\\ is the true expected adjacency matrix, and it shrinks only
slowly as the network grows. In simulations with the true \\P\\,
dividing by observed degrees pulled a peer effect of 0.8 to between 0.02
and 0.08 at every sample size tried, while dividing by expected degrees
gave essentially unbiased estimates. With estimated \\\tilde P\\,
`normalization = "fitted"` removes most of this bias in sparse networks,
though confidence intervals can still undercover. Other sources of
error, such as imperfect latent controls, remain.

[`ard_tsls_calibrated()`](https://alexpghayes.github.io/spectralard/reference/ard_tsls_calibrated.md)
fits the calibrated specification with a chosen network rank, optionally
correcting both moment blocks.
[`ard_tsls_corrected()`](https://alexpghayes.github.io/spectralard/reference/ard_tsls_corrected.md)
calibrates the peer average using observed degrees and corrects the
latent controls. Its joint estimators also correct the peer column.
Debiased joint TSLS accounts for noise in mean peer traits and uses
observed outcomes for the peer correction in a single TSLS fit.

By default, standard errors are heteroskedasticity-robust. With \\\hat Z
= P_H \tilde Z\\ and residuals \\\hat\epsilon = y - \tilde Z
\tilde\theta\\, the HC0 covariance is \$\$(\hat Z^\top \hat Z)^{-1} \hat
Z^\top \mathrm{diag}(\hat\epsilon^2) \hat Z (\hat Z^\top \hat
Z)^{-1},\$\$ and HC1 multiplies it by \\n / (n - q)\\, where \\q\\ is
the number of coefficients. `vcov_type = "classical"` instead uses the
homoskedastic formula from the paper, \\\hat\sigma^2 (\tilde Z^\top
\tilde Z)^{-1}\\ with \\\hat\sigma^2 = n^{-1} \\\hat\epsilon\\^2\\. Only
the peer effect, intercept, and trait coefficients have a direct
interpretation: the latent-position coefficients are identified only up
to the rotation of \\\tilde X\\.

\\\tilde G\\ is never formed. Each product \\\tilde G M\\ is computed as
\\D^{-1} \tilde U \tilde\Sigma \tilde U^\top M\\, so memory and time are
linear in `n`.

## See also

[`ard_tsls_corrected()`](https://alexpghayes.github.io/spectralard/reference/ard_tsls_corrected.md)
for a variant that corrects the moment equations for measurement error
in the ARD-based regressors.

## Examples

``` r
set.seed(1)
n <- 1000
sim <- simulate_ard_data(
  n = n, k = 2, corr = 0.8,
  num_good_traits = 3, num_bad_traits = 0,
  expected_degree = 0.15 * n
)
A <- sim$A
W <- sim$traits
degrees <- Matrix::rowSums(A)
G <- A / replace(degrees, degrees == 0, Inf)

# Simulate outcomes with a peer effect of 0.4
X <- sim$s_pop$u %*% diag(sqrt(sim$s_pop$d) / sqrt(mean(sim$s_pop$d) / n))
rhs <- 1 + W %*% c(0.5, -0.5, 0.2) + X %*% c(0.5, -0.5) + rnorm(n, sd = 0.5)
y <- as.numeric(Matrix::solve(Matrix::Diagonal(n) - 0.4 * G, rhs))

estimate <- estimate_spectrum(sim$ard, W, khat = 2)
fit <- ard_tsls(estimate, y, W, degrees)
fit
#> 
#> ── ARD-based TSLS (linear-in-means) ────────────────────────────────────────────
#> ℹ Estimator: TSLS
#> ℹ Nodes: 1000
#> ℹ Standard errors: HC1
#> ℹ Degrees: observed
#> ℹ Peer effect: 0.4494 (SE 0.0718)
#> ℹ 95% CI: [0.3087, 0.5902]
confint(fit, "peer_effect")
#>                2.5 %    97.5 %
#> peer_effect 0.308679 0.5901626

# Normalize by fitted rather than observed degrees
ard_tsls(estimate, y, W, normalization = "fitted")
#> 
#> ── ARD-based TSLS (linear-in-means) ────────────────────────────────────────────
#> ℹ Estimator: TSLS
#> ℹ Nodes: 1000
#> ℹ Standard errors: HC1
#> ℹ Degrees: fitted
#> ℹ Peer effect: 0.4746 (SE 0.0743)
#> ℹ 95% CI: [0.329, 0.6202]
```
