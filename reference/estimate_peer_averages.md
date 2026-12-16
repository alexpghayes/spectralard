# Estimate peer averages in a network without self-loops

Clips estimated edge probabilities to the unit interval, zeroes the
diagonal, and divides each row by its sum. A row with no remaining mass
receives uniform weights across all nodes (including itself) and
triggers a warning. This constructs a dense matrix. The clipping and
diagonal removal differ from the low-rank operator in
[`ard_tsls()`](https://alexpghayes.github.io/spectralard/reference/ard_tsls.md).

## Usage

``` r
estimate_peer_averages(object, values = NULL)
```

## Arguments

- object:

  A `SpectralArdEstimate` from
  [`estimate_spectrum()`](https://alexpghayes.github.io/spectralard/reference/estimate_spectrum.md).

- values:

  Optional numeric node vector or matrix, with one row per node in the
  order used to fit the model.

## Value

The estimated row-normalized matrix if `values` is omitted, or a vector
or matrix of peer averages with the same shape as `values`.

## Examples

``` r
set.seed(42)
sim <- simulate_ard_data(100, 2, 0.8, 3, 1)
fit <- estimate_spectrum(sim$ard, sim$traits, khat = 2)
head(estimate_peer_averages(fit, sim$traits))
#>           good1      good2      good3        bad1
#> [1,] -0.5267492  0.4294555 -0.5536050  0.21676771
#> [2,] -0.5037190  0.5508813 -0.5372087  0.29507396
#> [3,] -0.5631209  0.2289593 -0.5843005  0.14779639
#> [4,] -0.6711636 -0.4422752 -0.6817593 -0.13447134
#> [5,] -0.6538358 -0.3141822 -0.6668182 -0.09538617
#> [6,] -0.6279457 -0.1656702 -0.6394152 -0.01895629
```
