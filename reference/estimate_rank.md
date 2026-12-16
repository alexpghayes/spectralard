# Estimate the dimension captured by traits in a pilot network

Tests consecutive canonical correlations between a fully observed
network and its traits. This requires the adjacency matrix of the pilot
network. The result measures the association with the available traits
and may differ from the rank that minimizes error for a particular
application.

## Usage

``` r
estimate_rank(A, traits, num_perms = 300L, regu = NULL, alpha = 0.05)
```

## Arguments

- A:

  A numeric square adjacency matrix of a fully observed pilot network.
  Base and Matrix package matrices are accepted.

- traits:

  A numeric matrix of candidate traits in the same node order.

- num_perms:

  Number of independent random row permutations.

- regu:

  Nonnegative ridge penalty on the network covariance after centering
  and dividing the network matrix by the square root of the number of
  nodes. Defaults to `sqrt(nrow(A))`. Zero uses only the independent
  centered network directions.

- alpha:

  Significance threshold strictly between zero and one.

## Value

A list with `rank_estimate`, the `cca_spectrum_pvalues` and observed
`correlations` for testable directions, the centered `trait_rank`, and
`regu`. If either matrix has no variation, the estimated rank is zero.

## Details

The trait factor is an orthonormal basis for the centered trait columns.
Singular values at or below the largest singular value times the larger
matrix dimension times machine epsilon are discarded with a warning.
Each permutation shuffles the rows of this basis together. At each rank,
the p-value is the fraction of permuted correlations at least as large
as observed, counting ties within `n * .Machine$double.eps`. Screening
stops at the first p-value above `alpha`. Set the R seed for
reproducibility.

## See also

[`select_traits()`](https://alexpghayes.github.io/spectralard/reference/select_traits.md)

## Examples

``` r
set.seed(42)
sim <- simulate_ard_data(80, 2, 0.8, 3, 1)
estimate_rank(sim$A, sim$traits, num_perms = 49)$rank_estimate
#> [1] 2
```
