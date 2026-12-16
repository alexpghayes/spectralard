# Measurement-error-corrected ARD 2SLS for peer effects

A variant of
[`ard_tsls()`](https://alexpghayes.github.io/spectralard/reference/ard_tsls.md)
that corrects the two-stage least squares moment equations for the
estimation error in the ARD-based regressors and instruments, following
the paper's appendix on joint correction for measurement error. The
correction is first order, and its theoretical justification is left to
future work in the paper.

## Usage

``` r
ard_tsls_corrected(
  ard,
  traits,
  y,
  degrees,
  edges = c("bernoulli", "poisson"),
  correction = c("full", "none")
)
```

## Arguments

- ard:

  An `n` by `p` matrix of ARD counts, including self-loops.

- traits:

  The `n` by `p` matrix of traits used to construct `ard`. Must not
  contain a constant column.

- y:

  A numeric vector of outcomes of length `n`.

- degrees:

  A numeric vector of `n` positive observed degrees, counting each
  self-loop once.

- edges:

  The edge distribution used for edge variances: `"bernoulli"` (the
  default) or `"poisson"`.

- correction:

  `"full"` (the default) for the measurement-error correction, or
  `"none"` for uncorrected 2SLS with the same regressors and
  instruments.

## Value

An `ArdTsls` object, a list with elements `coefficients`, `vcov`
(sandwich covariance), `residuals`, `n`, and `method`. The coefficient
`peer_effect` is the endogenous peer effect. Coefficients named
`latent_*` are on the latent-position controls `ard / mean(degrees)`.
Use [`stats::coef()`](https://rdrr.io/r/stats/coef.html),
[`stats::vcov()`](https://rdrr.io/r/stats/vcov.html), and
[`stats::confint()`](https://rdrr.io/r/stats/confint.html) to extract
results.

## Details

The estimator assumes that the number of traits equals the rank of the
network model (`p = k`), that every degree is positive, that ARD counts
and degrees include self-loops (each counted once), and that
\\\mathrm{sym}(W^\top Y)\\ is positive definite. Unlike
[`ard_tsls()`](https://alexpghayes.github.io/spectralard/reference/ard_tsls.md),
it does not use
[`estimate_spectrum()`](https://alexpghayes.github.io/spectralard/reference/estimate_spectrum.md):
it estimates the mean network as \\\hat P = Y M^{-1} Y^\top\\ with \\M =
(W^\top Y + Y^\top W) / 2\\.

Both estimators use the same regressors and instruments. The peer
regressor is calibrated: it averages the part of `y` explained by an
intercept and the traits exactly, using the observed mean peer traits
`ard / degrees`, and averages the remaining residuals with \\D^{-1} \hat
P\\. The controls are an intercept, the traits, and the latent-position
proxies `ard / mean(degrees)`. The instruments are the controls and the
mean peer traits.

- `correction = "none"` is ordinary 2SLS with these regressors.

- `correction = "full"` (the default) first subtracts, from the
  instrument-regressor cross-products, the estimated covariance between
  the errors in the instruments and the errors in the latent-position
  proxies, which share the same edges. At the fitted mean outcome and
  peer effect from that fit, it then also subtracts the covariance
  between the instrument errors and the error in the peer regressor.
  That covariance includes a feedback term, because the outcome \\y =
  (I - \beta G)^{-1} \eta\\ itself depends on the realized edges.
  Finally it refits once.

The feedback term matters most in sparse networks with large peer
effects, where the correction without it leaves a bias that grows with
`n`. In dense networks it can slightly overcorrect. Its derivation has
not been verified.

Covariances are computed by linearizing the errors in the conditionally
independent edges, using edge variances from \\\hat P\\ truncated at
zero (and, for Bernoulli edges, capped at one). Standard errors are
sandwich standard errors from the centered moment contributions.

The computation forms several dense `n` by `n` matrices, so memory grows
with \\n^2\\.

## Matching degrees to the edge probabilities

Dividing smooth estimated edge probabilities by noisy observed degrees
creates measurement error that every instrument shares, which biases
plain 2SLS towards zero (see the section with the same name in
[`ard_tsls()`](https://alexpghayes.github.io/spectralard/reference/ard_tsls.md)).
This estimator uses the observed degrees but accounts for the mismatch
in two ways:

- **Calibration.** The part of `y` explained by an intercept and the
  traits is averaged with the observed mean peer traits `ard / degrees`.
  Their numerator and denominator come from the same realized edges, as
  in the true peer average, so their noise largely cancels. Only the
  residual part of `y` is averaged with \\D^{-1} \hat P\\.

- **Covariance correction.** The first-order error in the remaining
  \\D^{-1} \hat P\\ term is linearized in the edges, including the
  derivative of \\1 / d_i\\ with respect to node \\i\\'s own edges, and
  its covariance with the instruments is subtracted from the moment
  equations.

Both steps assume that `degrees` are the observed degrees, the row sums
of the same network that produced `ard`. Do not substitute other
degrees:

- Fitted degrees \\\hat P 1\\ make `ard / degrees` span the intercept,
  so the instruments are collinear and the estimator stops with an
  error.

- Expected degrees run, but the covariance correction then models the
  wrong error. In sparse simulations with a peer effect of 0.8, expected
  degrees left a bias of -0.1 to -0.16 with near-zero coverage, while
  observed degrees gave a bias below 0.01 and nominal coverage.

## See also

[`ard_tsls()`](https://alexpghayes.github.io/spectralard/reference/ard_tsls.md)
for the estimator analyzed in the paper's main text.

## Examples

``` r
set.seed(1)
n <- 400
sim <- simulate_ard_data(
  n = n, k = 2, corr = 0.8,
  num_good_traits = 2, num_bad_traits = 0,
  expected_degree = 0.15 * n
)
A <- sim$A
Matrix::diag(A) <- 1 # self-loop convention
W <- sim$traits
degrees <- Matrix::rowSums(A)
ard <- as.matrix(A %*% W)

X <- sim$s_pop$u %*% diag(sqrt(sim$s_pop$d) / sqrt(mean(sim$s_pop$d) / n))
rhs <- 0.5 + W %*% c(0.1, 0.1) + X %*% c(-1, 1) + rnorm(n, sd = 0.1)
y <- as.numeric(Matrix::solve(Matrix::Diagonal(n) - 0.4 * A / degrees, rhs))

fit <- ard_tsls_corrected(ard, W, y, degrees)
fit
#> 
#> ── ARD-based 2SLS (linear-in-means) ────────────────────────────────────────────
#> ℹ Estimator: corrected
#> ℹ Nodes: 400
#> ℹ Standard errors: sandwich
#> ℹ Peer effect: 0.3584 (SE 0.0525)
#> ℹ 95% CI: [0.2554, 0.4613]
confint(fit, "peer_effect")
#>                 2.5 %    97.5 %
#> peer_effect 0.2553801 0.4613358
```
