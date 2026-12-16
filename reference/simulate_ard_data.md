# Simulate Aggregated Relational Data (ARD)

Samples a network from a degree-corrected stochastic blockmodel and
forms ARD by aggregating node-level traits over each node's neighbors.
The blockmodel has `k` balanced blocks, block matrix `B` with 0.5 on the
diagonal and 0.05 off the diagonal (scaled to give the requested
expected degree), and degree parameters drawn uniformly from \\\[1,
2\]\\. Given the block memberships and degree parameters, each edge
\\A\_{ij}\\, \\i \< j\\, is an independent Bernoulli draw with mean
\\P\_{ij}\\, and the adjacency matrix is symmetric. The expected
adjacency matrix \\P = X X^\top\\ is exactly rank `k`, so the network is
a random dot product graph.

## Usage

``` r
simulate_ard_data(
  n,
  k,
  corr,
  num_good_traits,
  num_bad_traits,
  expected_degree = 0.8 * n^0.6
)
```

## Arguments

- n:

  Number of nodes.

- k:

  Number of blocks, which is the rank of the expected adjacency matrix.

- corr:

  Correlation between informative traits and latent positions. Either a
  scalar, or a vector with one entry per informative trait.

- num_good_traits:

  Number of traits correlated with latent positions.

- num_bad_traits:

  Number of traits uncorrelated with latent positions.

- expected_degree:

  Expected average degree of the network. Must be small enough that all
  edge probabilities are at most one. The default, `0.8 * n^0.6`, keeps
  every probability below one for `k` up to 5 and `n` of at least 100.
  Larger `k` or smaller `n` may need a smaller value.

## Value

A list with the following elements:

- `A`: The `n` by `n` symmetric sparse adjacency matrix.

- `ard`: The `n` by `p` ARD matrix `A %*% traits`.

- `traits`: The `n` by `p` matrix of node-level traits.

- `s_pop`: The eigendecomposition of the expected adjacency matrix
  \\P\\, a list with eigenvectors `u` (`n` by `k`) and eigenvalues `d`.

- `X`: The `n` by `k` latent positions,
  `s_pop$u %*% diag(sqrt(s_pop$d))`, so that \\P = X X^\top\\.

- `X_star`: The unscaled latent positions `X / sqrt(rho)`, from which
  the informative traits are generated.

- `rho`: The sparsity factor.

- `z`: Integer vector of block memberships.

- `theta`: Numeric vector of degree parameters.

- `B`: The scaled `k` by `k` block probability matrix, so that \\P\_{ij}
  = \theta_i \theta_j B\_{z_i z_j}\\.

## Details

Write \\P = \rho X\_\star X\_\star^\top\\, where \\\rho\\ is the
sparsity factor that sets the expected degree and \\X\_\star\\ are the
unscaled latent positions, whose scale does not change with `n` or the
density. Informative traits are Gaussian and correlated with a column of
\\X\_\star\\, so they stay on a fixed scale as the network grows or
becomes sparser. Uninformative traits are independent standard Gaussian
noise.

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
#> IGRAPH 116be7d U--- 200 2059 -- 
#> + edges from 116be7d:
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
