# Covariance-corrected TSLS for peer effects

These estimators calibrate the peer average and correct the two-stage
least squares (TSLS) moments for measurement error in the latent
controls. The joint estimators also correct the peer column. Use
[`ard_tsls_calibrated()`](https://alexpghayes.github.io/spectralard/reference/ard_tsls_calibrated.md)
to fit calibrated TSLS with or without both corrections at a specified
rank. The theoretical justification of the corrections remains open.

## Usage

``` r
ard_tsls_corrected(
  ard,
  traits,
  y,
  degrees,
  edges = c("bernoulli", "poisson"),
  correction = c("pilot", "full", "debiased"),
  clip = TRUE,
  clip_peer = clip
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

  A numeric vector of `n` finite, nonnegative observed degrees, counting
  each self-loop once. At least one degree must be positive.

- edges:

  The edge distribution used for edge variances: `"bernoulli"` (the
  default) or `"poisson"`.

- correction:

  Use `"pilot"` (the default) for latent-corrected TSLS or `"full"` for
  jointly corrected TSLS. For Bernoulli networks, `"debiased"` fits
  debiased joint TSLS.

- clip:

  Logical. With the default `TRUE`, replace negative reconstructed
  entries by zero. For Bernoulli edges, also cap entries at one. Use
  these values for fitted degrees, fitted peer traits and edge variances
  in the moment corrections. Set `FALSE` to use raw entries, which can
  produce negative variances and negative or nearly zero fitted degrees.
  This can destabilize the fit. The calibrated peer regressor is
  unchanged.

- clip_peer:

  Logical. Defaults to `clip`. Override it to change only the
  peer-outcome correction. For example, `clip = FALSE, clip_peer = TRUE`
  removes clipping only from the latent-control correction. Ignored when
  the peer outcome is uncorrected.

## Value

An `ArdTsls` object, a list with elements `coefficients`, `vcov`
(sandwich covariance), `vcov_type`, `residuals`, `n`, and `method`
(`"pilot"`, `"full"`, or `"debiased"`). The coefficient `peer_effect` is
the endogenous peer effect. Coefficients named `latent_*` are on the
latent-position controls `ard / mean(degrees)`. Use
[`stats::coef()`](https://rdrr.io/r/stats/coef.html),
[`stats::vcov()`](https://rdrr.io/r/stats/vcov.html), and
[`stats::confint()`](https://rdrr.io/r/stats/confint.html) to extract
results.

## Details

All variants assume that the number of traits equals the rank of the
network model (`p = k`), that ARD counts and degrees include any
self-loops (each counted once), and that \\\mathrm{sym}(W^\top Y)\\ is
positive definite. They estimate the mean network directly as \\\hat P =
Y M^{-1} Y^\top\\ with \\M = (W^\top Y + Y^\top W) / 2\\.

The controls are an intercept, the traits, and the latent-position
proxies `ard / mean(degrees)`. The instruments are the controls and the
observed mean peer traits `ard / degrees`.

- **Latent-corrected TSLS** (`correction = "pilot"`, the default)
  subtracts the estimated covariance between instrument errors and
  latent-control errors from the latent columns of the
  instrument-regressor cross-product. This requires one TSLS fit.

- **Jointly corrected TSLS** (`correction = "full"`) first fits
  latent-corrected TSLS. Holding its fitted outcomes fixed, it estimates
  the covariance between instrument errors and the error in the peer
  average. It subtracts this covariance from the peer column, keeps the
  latent-control correction, and refits once.

- **Debiased joint TSLS** (`correction = "debiased"`, experimental) uses
  one TSLS fit for Bernoulli networks. It adds the estimated variance of
  mean peer traits to the covariance between peer-trait instruments and
  latent controls. It evaluates the peer covariance at the observed
  outcomes `y`, so both corrections are available before fitting TSLS.

Covariances are computed by linearizing the errors in the conditionally
independent edges. Clipping applies only when estimating the
corrections. The calibrated peer regressor uses the original
reconstruction and observed degrees. We compute sandwich standard errors
from the centered moment contributions.

The computation forms several dense `n` by `n` matrices, so memory grows
with \\n^2\\.

## Matching degrees to the edge probabilities

All variants regress `y` on an intercept and the traits. They average
the fitted part exactly using the observed mean peer traits
`ard / degrees`. Only the residuals are averaged with \\D^{-1} \hat P\\.
This calibration takes place before either covariance correction.

Supply the observed degrees from the same network that produced `ard`.
Nodes with zero observed degree must have zero ARD counts. They remain
in the regression and calibration. All their peer averages are zero,
including the average of the intercept. A row with zero fitted edge mass
contributes zero to the edge covariance corrections.

When all fitted degrees are positive, using \\\hat P 1\\ as the divisor
makes the mean peer traits span the intercept, so the instruments are
collinear. Using expected degrees would invalidate the calibration and
the covariance calculations.

## See also

[`ard_tsls()`](https://alexpghayes.github.io/spectralard/reference/ard_tsls.md)
for TSLS without peer calibration.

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
G <- A / replace(degrees, degrees == 0, Inf)
y <- as.numeric(Matrix::solve(Matrix::Diagonal(n) - 0.4 * G, rhs))

latent <- ard_tsls_corrected(ard, W, y, degrees)
joint <- ard_tsls_corrected(ard, W, y, degrees, correction = "full")
confint(latent, "peer_effect")
#>                 2.5 %    97.5 %
#> peer_effect 0.2518341 0.4518261
confint(joint, "peer_effect")
#>                 2.5 %    97.5 %
#> peer_effect 0.2541506 0.4596138
debiased <- ard_tsls_corrected(ard, W, y, degrees, correction = "debiased")
confint(debiased, "peer_effect")
#>                 2.5 %    97.5 %
#> peer_effect 0.2623557 0.4653722
```
