# Estimate a low-rank network model from Aggregated Relational Data (ARD)

Computes the spectral estimator of a random dot product graph from
aggregated relational data. Writing \\Y = A W\\ for the ARD matrix, the
estimator takes \\\tilde U\\ to be the leading `khat` left singular
vectors of \\Y\\, forms \$\$\tilde N = \tilde U^\top Y W^\top \tilde U,
\qquad \tilde D = \tilde U^\top W W^\top \tilde U, \qquad \tilde M =
\tilde N \tilde D^{-1},\$\$ and returns the spectrum estimate \\\tilde
\Sigma = \[(\tilde M + \tilde M^\top) / 2\]\_+\\, where \\\[\cdot\]\_+\\
projects onto the positive semi-definite cone by setting negative
eigenvalues to zero. The estimated edge-probability matrix is \\\tilde P
= \tilde U \tilde \Sigma \tilde U^\top\\.

## Usage

``` r
estimate_spectrum(ard, traits, khat = NULL)
```

## Arguments

- ard:

  An `n` by `p` numeric matrix of Aggregated Relational Data. Entry
  `[i, l]` counts (or sums) trait `l` over the neighbors of node `i`.
  Rows correspond to nodes and columns to traits, in the same order as
  `traits`. Missing data is not allowed. Base matrices and objects from
  the 'Matrix' package are accepted.

- traits:

  An `n` by `p` numeric matrix of node-level traits, aligned with `ard`.
  Missing data is not allowed. Redundant columns trigger a warning when
  the uncentered matrix still supports `khat`. All columns enter the
  fit, so repeating a trait can change its weight.

- khat:

  The rank of the network model, a single positive integer no larger
  than the rank of `traits`. Defaults to `ncol(traits)`. If the network
  model has lower rank than this, the extra dimensions are noise, so
  supplying the rank is recommended when it is known or can be
  estimated, for instance from a scree plot of `svd(ard)$d` or by
  applying
  [`estimate_rank()`](https://alexpghayes.github.io/spectralard/reference/estimate_rank.md)
  to a fully observed pilot network.

## Value

A `SpectralArdEstimate` object, a list with elements

- `Utilde`: `n` by `khat` matrix of estimated eigenvectors.

- `Sigmatilde`: `khat` by `khat` symmetric positive semi-definite
  spectrum estimate, identified up to the same orthogonal rotation as
  `Utilde`.

- `Mtilde`: the unsymmetrized estimate \\\tilde N \tilde D^{-1}\\.

- `singular_values`: all singular values of `ard`, useful for choosing
  `khat` with a scree plot.

- `trait_coverage`: the plug-in estimate \\\sigma_k(\tilde U^\top W) /
  \sigma_1(W)\\ of the trait coverage ratio. Values near zero indicate
  that the traits fail to represent some latent direction.

## Conditions

An insufficient trait rank raises a
`spectralard_insufficient_trait_rank` error. A numerically singular
projected Gram matrix raises a `spectralard_singular_projection` error.
When the estimate exists, redundant columns trigger a
`spectralard_redundant_traits` warning and clipping negative eigenvalues
triggers a `spectralard_clipped_spectrum` warning.

## See also

[`latent_positions()`](https://alexpghayes.github.io/spectralard/reference/latent_positions.md),
[`edge_probabilities()`](https://alexpghayes.github.io/spectralard/reference/edge_probabilities.md),
[`estimate_degrees()`](https://alexpghayes.github.io/spectralard/reference/estimate_degrees.md),
[`eigenvector_centrality()`](https://alexpghayes.github.io/spectralard/reference/eigenvector_centrality.md),
[`ard_tsls()`](https://alexpghayes.github.io/spectralard/reference/ard_tsls.md),
[`sample_graph()`](https://alexpghayes.github.io/spectralard/reference/sample_graph.md)

## Examples

``` r
set.seed(42)

# 1. Simulate ARD data
sim <- simulate_ard_data(
  n = 200, k = 2, corr = 0.7,
  num_good_traits = 2, num_bad_traits = 2
)

# 2. Estimate the network model
estimate <- estimate_spectrum(sim$ard, sim$traits, khat = 2)
estimate
#> 
#> ── Spectral ARD Estimate ───────────────────────────────────────────────────────
#> ℹ Nodes: 200
#> ℹ Latent dimensions: 2
#> ℹ Estimated eigenvalues: 21.24 and 18.64
#> ℹ Trait coverage sigma_k(U'W) / sigma_1(W): 0.431
#> ✔ Estimated components (access with `$`):
#> • Utilde: 200 x 2 matrix
#> • Sigmatilde: 2 x 2 matrix

# 3. Derived quantities
head(latent_positions(estimate))
#>            [,1]       [,2]
#> [1,] -0.2758397  0.2186592
#> [2,] -0.3559655  0.1721290
#> [3,] -0.3119287  0.2235834
#> [4,] -0.1314857 -0.1888986
#> [5,] -0.2146279 -0.5305975
#> [6,] -0.2604887 -0.3213263
head(estimate_degrees(estimate))
#> [1] 13.63417 19.10433 15.74289 10.52045 20.22189 20.11646

# 4. Sample a new graph from the estimate
g <- sample_graph(estimate)
g
#> IGRAPH 3d530d7 U--- 200 2059 -- 
#> + edges from 3d530d7:
#>  [1]  5-- 6  1-- 9  1--11  5--12  8--12  2--13  9--13  6--15  8--15  1--16
#> [11]  6--16  5--17 10--17  5--18  7--18 17--18  2--19  9--19  3--20 13--20
#> [21] 16--20 19--20  9--21 13--21 14--21  1--23  5--24  6--24 17--24 14--25
#> [31]  1--26  9--26 18--26 15--28  5--29  7--29 17--29  2--30 13--30 20--30
#> [41] 23--30 10--31 12--31  4--32 10--32 15--32 30--32  8--33 21--33 25--33
#> [51]  5--34 10--34 18--34 24--34 28--34 29--34 32--34 13--35 14--35 15--35
#> [61] 17--35 21--35  9--36 15--36  6--37  8--37 10--37 15--37  2--38 21--38
#> [71] 22--38 35--38  5--39 13--39 16--39 31--39 37--39  4--40  8--40 11--40
#> [81] 39--40 12--41 34--41  8--42 10--42 13--42 31--42 36--42 39--42 41--42
#> + ... omitted several edges
```
