# Calibrated TSLS for peer effects

Fit the linear-in-means model using observed peer traits as instruments.
Optionally subtract the two estimated measurement-error cross-products
before fitting. The same survey can be used for several outcomes.

## Usage

``` r
ard_tsls_calibrated(
  ard,
  traits,
  y,
  degrees,
  khat = NULL,
  corrected = FALSE,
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

  Numeric outcome vector of length `n` or a numeric matrix with one
  outcome per column. Matrix columns share a network reconstruction and
  are fitted separately.

- degrees:

  A numeric vector of `n` finite, nonnegative observed degrees, counting
  each self-loop once. At least one degree must be positive.

- khat:

  Network rank passed to
  [`estimate_spectrum()`](https://alexpghayes.github.io/spectralard/reference/estimate_spectrum.md).
  Defaults to the number of traits. A smaller rank retains all
  peer-trait instruments.

- corrected:

  Logical. Apply both moment corrections? Defaults to `FALSE`.

- clip:

  Logical. With the default `TRUE`, bound the reconstructed edge
  probabilities to `[0, 1]` when computing fitted degrees, fitted peer
  traits and Bernoulli variances for the moment corrections. Set `FALSE`
  to use raw entries, which can yield negative variances and negative or
  nearly zero fitted degrees. This can destabilize the fit. The
  calibrated peer regressor and spectral projection are unchanged.

- clip_peer:

  Logical. Defaults to `clip`. Override it to change only the
  peer-outcome correction. For example, `clip = FALSE, clip_peer = TRUE`
  removes clipping only from the latent-control correction. Ignored when
  the peer outcome is uncorrected.

## Value

An `ArdTsls` fit for a vector, or a list of such fits in column order
for a matrix. Each fit contains `coefficients`, `vcov` (centered
sandwich), `vcov_type`, `residuals`, `n` and `method` (`"calibrated"` or
`"debiased"`). The coefficient `peer_effect` is the peer effect. The
latent coefficients refer to the projected counts described above.

## Details

The controls are an intercept, own traits and the ARD counts projected
onto the leading `khat` right singular vectors and divided by the mean
observed degree. The instruments add the observed mean peer traits.
Calibration averages the fitted part of each outcome regression on the
intercept and traits exactly. It averages the residuals using the
reconstructed network and observed degrees. Isolates have zero peer
means.

With `corrected = TRUE`, the latent-control correction uses fitted peer
traits and adjusts for their estimation variance. The peer-outcome
correction uses observed peer traits and outcomes. Both use fitted
degrees and Bernoulli edge variances. They require quadratic memory in
the number of nodes. With `corrected = FALSE`, neither correction is
computed and the clipping options have no effect.

## See also

[`ard_tsls_corrected()`](https://alexpghayes.github.io/spectralard/reference/ard_tsls_corrected.md)
for the square, direct-inversion variants.

## Examples

``` r
set.seed(42)
sim <- simulate_ard_data(300, 2, 0.8, 3, 0, expected_degree = 45)
d <- Matrix::rowSums(sim$A)
y <- rnorm(300)
fit <- ard_tsls_calibrated(sim$ard, sim$traits, y, d, khat = 2,
                           corrected = TRUE)
confint(fit, "peer_effect")
#>                 2.5 %   97.5 %
#> peer_effect -6.590609 5.700513
```
