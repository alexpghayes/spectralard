# spectralard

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

- [`estimate_spectrum()`](https://alexpghayes.github.io/spectralard/reference/estimate_spectrum.md)
  estimates the eigenvectors and eigenvalues of the expected adjacency
  matrix of a random dot product graph from ARD.
- [`latent_positions()`](https://alexpghayes.github.io/spectralard/reference/latent_positions.md),
  [`edge_probabilities()`](https://alexpghayes.github.io/spectralard/reference/edge_probabilities.md),
  [`estimate_degrees()`](https://alexpghayes.github.io/spectralard/reference/estimate_degrees.md),
  and
  [`eigenvector_centrality()`](https://alexpghayes.github.io/spectralard/reference/eigenvector_centrality.md)
  compute quantities derived from the estimate.
- [`ard_tsls()`](https://alexpghayes.github.io/spectralard/reference/ard_tsls.md)
  estimates endogenous peer effects in the linear-in-means model by
  two-stage least squares, with standard errors.
  [`ard_tsls_corrected()`](https://alexpghayes.github.io/spectralard/reference/ard_tsls_corrected.md)
  additionally corrects the moment equations for measurement error in
  the ARD-based regressors.
- [`sample_graph()`](https://alexpghayes.github.io/spectralard/reference/sample_graph.md)
  samples undirected networks from an estimate, in memory-bounded
  chunks.
- [`simulate_ard_data()`](https://alexpghayes.github.io/spectralard/reference/simulate_ard_data.md)
  samples a network from a degree-corrected stochastic blockmodel,
  generates traits correlated with the latent positions, and aggregates
  them into ARD.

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
#> [1] 716.1 374.8 320.5 145.1 123.7  11.1
```

``` r

estimate <- estimate_spectrum(sim$ard, sim$traits, khat = 3)
estimate
#> 
#> ── Spectral ARD Estimate ───────────────────────────────────────────────────────
#> ℹ Nodes: 600
#> ℹ Latent dimensions: 3
#> ℹ Estimated eigenvalues: 39.74, 31.35, and 30.1
#> ℹ Trait coverage sigma_k(U'W) / sigma_1(W): 0.427
#> ✔ Estimated components (access with `$`):
#> • Utilde: 600 x 3 matrix
#> • Sigmatilde: 3 x 3 matrix
```

The estimated eigenvalues are close to the eigenvalues of the expected
adjacency matrix.

``` r

sim$s_pop$d
#> [1] 38.64069 29.10922 28.83874
```

Clustering the estimated latent positions recovers the blocks.

``` r

X <- latent_positions(estimate)
clusters <- kmeans(X, centers = 3, nstart = 10)$cluster
table(clusters, sim$z)
#>         
#> clusters   1   2   3
#>        1   0 200   0
#>        2   0   0 200
#>        3 200   0   0
```

The estimated degrees track the observed degrees.

``` r

cor(estimate_degrees(estimate), Matrix::rowSums(sim$A))
#> [1] 0.9885303
```

We can also sample new networks from the estimate.

``` r

sample_graph(estimate)
#> IGRAPH 9317703 U--- 600 11385 -- 
#> + edges from 9317703:
#>  [1]  3--10  9--13  8--14  2--15  3--16 15--17  9--18 15--18  3--19 17--21
#> [11]  2--22 17--22  8--23 14--24 11--26 21--26 25--26 15--29 16--31  5--32
#> [21] 10--32 30--32 31--32  1--33 11--33 12--33 28--33 22--34 30--34 32--34
#> [31] 33--34  8--36 11--36 29--36 35--36 17--37 34--37 16--38 34--38  4--39
#> [41] 36--39 14--40 21--40 36--40 15--41 39--42  1--43  5--43 15--43 18--43
#> [51]  7--44 10--45 16--45 30--45 32--45 38--46 44--46  9--47 11--47 12--47
#> [61] 21--47 32--48 43--48 45--48 16--49 30--49 48--49  1--50  4--50 22--50
#> [71] 43--50 10--51  4--52 17--52 29--52 36--52 32--53 51--53 12--54 27--54
#> [81] 38--54  7--55 22--55 26--55 35--55 44--55 22--56 35--56 52--56 55--56
#> + ... omitted several edges
```

See
[`vignette("two-stage-least-squares")`](https://alexpghayes.github.io/spectralard/articles/two-stage-least-squares.md)
for estimation of peer effects.

## Related work

- [mpleung/ARD](https://github.com/mpleung/ARD)
- [PartialNetwork](https://github.com/ahoundetoungan/PartialNetwork)
- [Replication
  package](https://www.aeaweb.org/articles?id=10.1257/aer.20170861) for
  Breza, Chandrasekhar, McCormick, and Pan (2020), American Economic
  Review
