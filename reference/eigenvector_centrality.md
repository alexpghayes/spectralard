# Estimate eigenvector centrality from ARD

Estimates eigenvector centrality as \\\|\tilde U v\|\\, where \\v\\ is a
unit leading eigenvector of \\\tilde \Sigma\\ and the absolute value is
taken entrywise. This equals the absolute value of a unit leading
eigenvector of \\\tilde P\\.

## Usage

``` r
eigenvector_centrality(object)
```

## Arguments

- object:

  A `SpectralArdEstimate` object from
  [`estimate_spectrum()`](https://alexpghayes.github.io/spectralard/reference/estimate_spectrum.md).

## Value

A nonnegative numeric vector of length `n` with unit Euclidean norm.

## Examples

``` r
set.seed(1)
sim <- simulate_ard_data(
  n = 100, k = 2, corr = 0.7,
  num_good_traits = 3, num_bad_traits = 0
)
estimate <- estimate_spectrum(sim$ard, sim$traits, khat = 2)
head(eigenvector_centrality(estimate))
#> [1] 0.07231437 0.14925932 0.07291228 0.03860093 0.14556985 0.08850371
```
