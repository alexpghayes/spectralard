
<!-- README.md is generated from README.Rmd. Please edit that file -->

# spectralard

<!-- badges: start -->

<!-- badges: end -->

The goal of `spectralard` is to provide efficient spectral estimation of
low-rank network models from Aggregated Relational Data (ARD).

## Installation

Once the package is on CRAN, install it with:

``` r
install.packages("spectralard")
```

You can install the development version from
[GitHub](https://github.com/alexpghayes/spectralard) with:

``` r
# install.packages("pak")
pak::pak("alexpghayes/spectralard")
```

## Features

- `estimate_spectrum()` estimates the eigenvectors and eigenvalues of
  the expected adjacency matrix of a random dot product graph from ARD.
- `latent_positions()`, `edge_probabilities()`, `estimate_degrees()`,
  and `eigenvector_centrality()` compute quantities derived from the
  estimate.
- `ard_tsls()` estimates endogenous peer effects in the linear-in-means
  model by two-stage least squares, with standard errors.
- `sample_graph()` samples undirected networks from an estimate, in
  memory-bounded chunks.
- `simulate_ard_data()` samples a network from a degree-corrected
  stochastic blockmodel, generates traits correlated with the latent
  positions, and aggregates them into ARD.

## Quick start

We simulate ARD from a three-block degree-corrected blockmodel, with
four informative traits and two uninformative traits.

``` r
library(spectralard)

set.seed(1)

sim <- simulate_ard_data(
  n = 600,
  k = 3,
  corr = 0.8,
  num_good_traits = 4,
  num_bad_traits = 2
)
```

The rank of the network model must be chosen. Here we use the true rank,
three. Note that the singular values of the ARD matrix do not reveal the
rank cleanly: noise from the uninformative traits gives the ARD matrix
more than three large singular values.

``` r
round(svd(sim$ard)$d, 1)
#> [1] 382.6 208.3 177.3 150.1 128.7   5.1
```

``` r
estimate <- estimate_spectrum(sim$ard, sim$traits, khat = 3)
estimate
#> 
#> ── Spectral ARD Estimate ───────────────────────────────────────────────────────
#> ℹ Nodes: 600
#> ℹ Latent dimensions: 3
#> ℹ Estimated eigenvalues: 49.49, 40.58, and 39.43
#> ℹ Trait coverage sigma_k(U'W) / sigma_1(W): 0.171
#> ✔ Estimated components (access with `$`):
#> • Utilde: 600 x 3 matrix
#> • Sigmatilde: 3 x 3 matrix
```

The estimated eigenvalues are close to the eigenvalues of the expected
adjacency matrix.

``` r
sim$s_pop$d
#> [1] 48.30086 36.38652 36.04843
```

Clustering the estimated latent positions recovers the blocks.

``` r
X <- latent_positions(estimate)
clusters <- kmeans(X, centers = 3, nstart = 10)$cluster
table(clusters, sim$z)
#>         
#> clusters   1   2   3
#>        1   1 200   0
#>        2   2   0 197
#>        3 197   0   3
```

The estimated degrees track the observed degrees.

``` r
cor(estimate_degrees(estimate), Matrix::rowSums(sim$A))
#> [1] 0.9589348
```

We can also sample new networks from the estimate.

``` r
sample_graph(estimate)
#> IGRAPH 96750d4 U--- 600 15303 -- 
#> + edges from 96750d4:
#>  [1]  3-- 7  5-- 7  1-- 9  4-- 9  5--10  6--14  2--15 13--15  1--16 15--16
#> [11]  1--18  3--19 18--20  4--22 10--23  6--24  7--25 20--26 23--26  1--28
#> [21]  2--28  9--28 16--28 15--29  1--30 11--30  3--31 13--31 21--32 28--33
#> [31] 10--34  6--35 11--35 20--35 26--35  8--36 10--36 14--36 24--36 11--37
#> [41]  5--38 13--38 33--38  1--39 24--39 33--39 35--39 36--39  7--40 14--40
#> [51] 26--40 35--40  8--41  9--41 13--41 29--41 35--42 39--42  4--43 18--43
#> [61] 20--43 28--43 32--43 38--43  5--44  6--44 26--44 36--44  3--45  5--45
#> [71] 10--45 24--45 25--45 30--45 31--45 33--45 38--45 19--46 30--47 31--47
#> [81] 32--47  1--48 15--48 19--48 20--48 29--48  7--49 11--49 18--49 22--49
#> + ... omitted several edges
```

See `vignette("two-stage-least-squares")` for estimation of peer
effects.

## Related work

- [mpleung/ARD](https://github.com/mpleung/ARD)
- [PartialNetwork](https://github.com/ahoundetoungan/PartialNetwork)
- [Replication
  package](https://www.aeaweb.org/articles?id=10.1257/aer.20170861) for
  Breza, Chandrasekhar, McCormick, and Pan (2020), American Economic
  Review
