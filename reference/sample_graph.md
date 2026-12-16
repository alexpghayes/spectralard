# Sample a graph from an estimated spectral ARD model

Samples an undirected graph whose edges are independent given the
estimated edge-probability matrix \\\tilde P = \tilde U \tilde \Sigma
\tilde U^\top\\. Each pair \\i \le j\\ is sampled once, so the adjacency
matrix is symmetric. Estimated probabilities below zero are set to zero,
and, for Bernoulli edges, probabilities above one are set to one.

## Usage

``` r
sample_graph(object, allow_self_loops = FALSE, poisson_edges = FALSE, ...)
```

## Arguments

- object:

  A `SpectralArdEstimate` object.

- allow_self_loops:

  Logical. Should self-loops be allowed? Defaults to `FALSE`.

- poisson_edges:

  Logical. Should the number of edges between nodes be sampled from a
  Poisson distribution, giving a multigraph? If `FALSE` (the default),
  edges are sampled from a Bernoulli distribution.

- ...:

  Currently ignored.

## Value

An undirected `igraph` object with `n` vertices.

## Details

Sampling takes time proportional to \\n^2\\, but memory is bounded by
processing \\\tilde P\\ in row chunks.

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
#> IGRAPH b19dcd1 U--- 200 2059 -- 
#> + edges from b19dcd1:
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
