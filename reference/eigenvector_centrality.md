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

## Details

The estimate follows the centrality of the realized network, because the
ARD aggregate each node's realized edges.

## Examples

``` r
set.seed(1)
sim <- simulate_ard_data(
  n = 500, k = 3, corr = 0.8,
  num_good_traits = 4, num_bad_traits = 2
)
estimate <- estimate_spectrum(sim$ard, sim$traits, khat = 3)
centrality <- eigenvector_centrality(estimate)

# Compare with eigenvector centrality of the network itself, which ARD
# surveys do not observe
graph <- igraph::graph_from_adjacency_matrix(sim$A, mode = "undirected")
network_centrality <- igraph::eigen_centrality(graph)$vector
cor(centrality, network_centrality, method = "spearman")
#> [1] 0.9905943

# How many of the ten most central nodes does ARD identify?
top_ten <- function(x) order(x, decreasing = TRUE)[1:10]
length(intersect(top_ten(centrality), top_ten(network_centrality)))
#> [1] 8
```
