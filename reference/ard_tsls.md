# ARD-based two-stage least squares for peer effects

Estimates the linear-in-means model without contextual peer effects,
\$\$y_i = \beta_0 + W_i \beta_W + x_i^\top \beta_X + \beta\_{gy}
G\_{i\cdot} y + \epsilon_i,\$\$ where \\G = D^{-1} A\\ averages over
neighbors, using only ARD, observed degrees, traits, and outcomes.

## Usage

``` r
ard_tsls(object, y, traits, degrees, vcov_type = c("HC1", "HC0", "classical"))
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

  A numeric vector of the observed degrees, of length `n`. All degrees
  must be positive.

- vcov_type:

  The covariance estimator: `"HC1"` (the default) or `"HC0"` for
  heteroskedasticity-robust standard errors, or `"classical"` for the
  homoskedastic formula from the paper.

## Value

An `ArdTsls` object, a list with elements

- `coefficients`: named vector of estimates. `peer_effect` is the
  endogenous peer coefficient \\\beta\_{gy}\\.

- `vcov`: the estimated covariance matrix, of the type given by
  `vcov_type`.

- `vcov_type`: the covariance estimator used.

- `sigma2`: the residual variance estimate \\\hat\sigma^2\\.

- `residuals`, `n`.

Use [`stats::coef()`](https://rdrr.io/r/stats/coef.html),
[`stats::vcov()`](https://rdrr.io/r/stats/vcov.html), and
[`stats::confint()`](https://rdrr.io/r/stats/confint.html) to extract
results.

## Details

The unknown averaging operator is replaced by \\\tilde G = D^{-1} \tilde
P\\, where \\\tilde P\\ is the estimated edge-probability matrix (see
[`edge_probabilities()`](https://alexpghayes.github.io/spectralard/reference/edge_probabilities.md))
and \\D\\ holds the observed degrees. With \\\tilde X\\ the estimated
latent positions, the regressor and instrument matrices are \$\$\tilde Z
= \[1, W, \tilde X, \tilde G y\], \qquad \tilde H = \[1, W, \tilde G W,
\tilde X, \tilde G \tilde X, \tilde G^2 W, \tilde G^2 \tilde X, \tilde
G^3 W\],\$\$ and the estimator is \\\tilde\theta = (\tilde Z^\top P_H
\tilde Z)^{-1} \tilde Z^\top P_H y\\, with \\P_H\\ the orthogonal
projection onto the column space of \\\tilde H\\. Redundant instrument
columns are allowed.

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
G <- A / degrees

# Simulate outcomes with a peer effect of 0.4
X <- sim$s_pop$u %*% diag(sqrt(sim$s_pop$d) / sqrt(mean(sim$s_pop$d) / n))
rhs <- 1 + W %*% c(0.5, -0.5, 0.2) + X %*% c(0.5, -0.5) + rnorm(n, sd = 0.5)
y <- as.numeric(Matrix::solve(Matrix::Diagonal(n) - 0.4 * G, rhs))

estimate <- estimate_spectrum(sim$ard, W, khat = 2)
fit <- ard_tsls(estimate, y, W, degrees)
fit
#> 
#> ── ARD-based 2SLS (linear-in-means) ────────────────────────────────────────────
#> ℹ Estimator: baseline
#> ℹ Nodes: 1000
#> ℹ Standard errors: HC1
#> ℹ Peer effect: 0.4494 (SE 0.0718)
#> ℹ 95% CI: [0.3087, 0.5902]
confint(fit, "peer_effect")
#>                2.5 %    97.5 %
#> peer_effect 0.308679 0.5901626
```
