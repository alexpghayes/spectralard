# Estimated edge-probability matrix

Computes \\\tilde P = \tilde U \tilde \Sigma \tilde U^\top\\, the
estimated matrix of edge probabilities. By default entries are not
clipped, so estimates can fall below zero or above one. With
`clip = TRUE`, entries are clipped to \\\[0, 1\]\\.

## Usage

``` r
edge_probabilities(object, clip = FALSE)
```

## Arguments

- object:

  A `SpectralArdEstimate` object from
  [`estimate_spectrum()`](https://alexpghayes.github.io/spectralard/reference/estimate_spectrum.md).

- clip:

  Logical. Should entries be clipped to \\\[0, 1\]\\? Defaults to
  `FALSE`, which returns \\\tilde P\\ as defined in the paper.

## Value

An `n` by `n` symmetric numeric matrix.

## Details

The result is a dense `n` by `n` matrix. For large networks, prefer
functions that use the low-rank factors directly, such as
[`estimate_degrees()`](https://alexpghayes.github.io/spectralard/reference/estimate_degrees.md).

## Examples

``` r
set.seed(1)
sim <- simulate_ard_data(
  n = 100, k = 2, corr = 0.7,
  num_good_traits = 3, num_bad_traits = 0
)
estimate <- estimate_spectrum(sim$ard, sim$traits, khat = 2)
P <- edge_probabilities(estimate)
P[1:5, 1:5]
#>            [,1]        [,2]        [,3]         [,4]        [,5]
#> [1,] 0.13427734  0.03935997 0.031745140  0.096143536  0.03653325
#> [2,] 0.03935997  0.47816277 0.212684624 -0.019830370  0.46943762
#> [3,] 0.03174514  0.21268462 0.096148198  0.001803478  0.20857462
#> [4,] 0.09614354 -0.01983037 0.001803478  0.073779590 -0.02104182
#> [5,] 0.03653325  0.46943762 0.208574616 -0.021041823  0.46090561
range(P)
#> [1] -0.2709208  0.7696017
range(edge_probabilities(estimate, clip = TRUE))
#> [1] 0.0000000 0.7696017
```
