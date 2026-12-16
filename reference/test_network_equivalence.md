# Test equality of two latent position distributions

Aligns the first embedding to the second with seedless Procrustes and
runs the two-sample latent distribution test from Python's graspologic.
The null hypothesis is equality up to orthogonal alignment. A large
p-value does not establish equivalence within a tolerance. The networks
may differ in size and do not require known node correspondences.

## Usage

``` r
test_network_equivalence(
  x,
  y,
  n_bootstraps = 300L,
  workers = 1L,
  random_state = NULL
)
```

## Arguments

- x, y:

  Two `SpectralArdEstimate` objects from
  [`estimate_spectrum()`](https://alexpghayes.github.io/spectralard/reference/estimate_spectrum.md)
  or numeric matrices of latent positions with equal column counts. For
  matrices, rows correspond to nodes. Supply embeddings, not adjacency
  matrices.

- n_bootstraps:

  Number of resamples for the distribution test.

- workers:

  Number of Python workers.

- random_state:

  Optional integer seed from 0 through 4294967295.

## Value

A list containing the test statistic `stat`, `pvalue`, the orthogonal
`alignment` applied to the first embedding, and the simulated
`null_distribution`.

## Details

Uses the R package reticulate and a Python environment with graspologic
(tested with 3.4.4), numpy, scikit-learn, joblib and threadpoolctl.
Choose that environment with
[`reticulate::use_virtualenv()`](https://rstudio.github.io/reticulate/reference/use_python.html)
before use. Exhaustive alignment tries two to the power of the embedding
dimension sign initializations, so use low-dimensional fits.

## Examples

``` r
if (FALSE) { # \dontrun{
set.seed(42)
a <- simulate_ard_data(100, 2, 0.8, 3, 1)
b <- simulate_ard_data(120, 2, 0.8, 3, 1)
test_network_equivalence(
  estimate_spectrum(a$ard, a$traits, 2),
  estimate_spectrum(b$ard, b$traits, 2),
  random_state = 42
)
} # }
```
