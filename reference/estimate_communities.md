# Estimate communities from an ARD fit

Applies k-means to the rows of the estimated left singular vectors. The
number of groups can differ from the fitted rank. Use
[`set.seed()`](https://rdrr.io/r/base/Random.html) to reproduce random
starts. Group numbers are arbitrary.

## Usage

``` r
estimate_communities(object, centers, nstart = 25L)
```

## Arguments

- object:

  A `SpectralArdEstimate` from
  [`estimate_spectrum()`](https://alexpghayes.github.io/spectralard/reference/estimate_spectrum.md).

- centers:

  Number of communities.

- nstart:

  Number of random initializations for
  [`stats::kmeans()`](https://rdrr.io/r/stats/kmeans.html).

## Value

A `kmeans` fit. Its `cluster` vector gives membership in node order.

## Examples

``` r
set.seed(42)
sim <- simulate_ard_data(100, 2, 0.8, 3, 1)
fit <- estimate_spectrum(sim$ard, sim$traits, khat = 2)
table(estimate_communities(fit, centers = 2)$cluster, sim$z)
#>    
#>      1  2
#>   1  1 49
#>   2 49  1
```
