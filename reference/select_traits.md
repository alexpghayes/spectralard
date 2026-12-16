# Select the first traits to enter a pilot group-lasso path

Uses the dimension from
[`estimate_rank()`](https://alexpghayes.github.io/spectralard/reference/estimate_rank.md)
as the embedding dimension and the target rank of the selected traits.
Regress the adjacency spectral embedding on the original trait columns
without an intercept. Starting at the largest penalty, count a trait
once, the first time its coefficient vector is nonzero in any
coordinate. Break ties at the same penalty in input column order. For a
single coordinate this is ordinary lasso.

## Usage

``` r
select_traits(A, traits, khat, selection = c("span_k", "first_k"))
```

## Arguments

- A:

  A numeric square adjacency matrix of a fully observed pilot network.
  Base and Matrix package matrices are accepted.

- traits:

  A numeric matrix of candidate traits in the same node order.

- khat:

  Number of embedding coordinates, from zero through the smaller of the
  number of traits and the number of nodes minus one. Zero returns an
  empty selection without fitting a model.

- selection:

  By default, `"span_k"` takes traits in entry order until the selected
  columns span `khat` dimensions. This can take more than `khat` traits.
  Use `"first_k"` to keep exactly the first `khat` distinct entrants and
  warn if they have insufficient rank.

## Value

A list with `selected` (the retained names in entry order),
`selected_rank` (uncentered rank), `entry_order` for all entrants,
`entry_step` for each column (`NA` for nonentrants), `group_norms` (one
row per trait and column per penalty), and the decreasing penalty
sequence `lambda`. Unnamed columns receive names such as `trait1`.
Repeated names are disambiguated by
[`make.unique()`](https://rdrr.io/r/base/make.unique.html).

## Details

Both rules retain all earlier entrants, including linearly dependent
columns. The span rule uses the uncentered trait matrix and the same
singular value tolerance as
[`estimate_spectrum()`](https://alexpghayes.github.io/spectralard/reference/estimate_spectrum.md).
Reaching the target trait rank does not guarantee a nonsingular
projection onto the estimated network subspace. If the path ends before
the requested count or rank is reached, the function raises a
`spectralard_short_path` error. Set the R seed for reproducibility.

## Examples

``` r
if (requireNamespace("glmnet", quietly = TRUE) &&
    requireNamespace("RSpectra", quietly = TRUE)) {
  set.seed(42)
  sim <- simulate_ard_data(100, 2, 0.8, 3, 1)
  select_traits(sim$A, sim$traits, khat = 2)$selected
  select_traits(sim$A, sim$traits, khat = 2, selection = "first_k")$selected
}
#> [1] "good1" "good3"
```
