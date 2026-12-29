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

- [`estimate_rank()`](https://alexpghayes.github.io/spectralard/reference/estimate_rank.md)
  estimates the dimension captured by candidate traits in a fully
  observed pilot network.
  [`select_traits()`](https://alexpghayes.github.io/spectralard/reference/select_traits.md)
  uses group lasso to choose survey questions.
- [`estimate_communities()`](https://alexpghayes.github.io/spectralard/reference/estimate_communities.md)
  clusters estimated singular vectors.
  [`estimate_peer_averages()`](https://alexpghayes.github.io/spectralard/reference/estimate_peer_averages.md)
  averages node characteristics over estimated neighbors.
- [`test_network_equivalence()`](https://alexpghayes.github.io/spectralard/reference/test_network_equivalence.md)
  tests equality of latent position distributions after seedless
  alignment.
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
  two-stage least squares (TSLS), with standard errors. Its optional
  `contextual` argument adds own characteristics and their estimated
  peer averages.
- [`ard_tsls_calibrated()`](https://alexpghayes.github.io/spectralard/reference/ard_tsls_calibrated.md)
  fits calibrated TSLS using observed peer traits. Set
  `corrected = TRUE` to apply both moment corrections. Pass a matrix of
  outcomes to reuse the survey across fits. The network rank `khat` may
  be smaller than the number of traits.
- [`ard_tsls_corrected()`](https://alexpghayes.github.io/spectralard/reference/ard_tsls_corrected.md)
  fits latent-corrected TSLS by default (`correction = "pilot"`). Use
  `correction = "full"` for jointly corrected TSLS, which adds the peer
  covariance correction. For Bernoulli networks,
  `correction = "debiased"` adjusts for noise in mean peer traits and
  uses observed outcomes for the peer correction in a single TSLS fit.
- [`sample_graph()`](https://alexpghayes.github.io/spectralard/reference/sample_graph.md)
  samples undirected networks from an estimate, in memory-bounded
  chunks.
- [`simulate_ard_data()`](https://alexpghayes.github.io/spectralard/reference/simulate_ard_data.md)
  samples a network from a degree-corrected stochastic blockmodel,
  generates traits correlated with the latent positions, and aggregates
  them into ARD.

For the moment corrections, both functions default to `clip = TRUE`.
They bound reconstructed Bernoulli probabilities to the unit interval
before computing fitted degrees, fitted peer traits and edge variances.
For Poisson edges only the lower bound of zero applies. The calibrated
peer regressor always uses the original reconstruction and observed
degrees. Setting `clip = FALSE` uses raw entries in both corrections,
which can produce negative variances and unstable fits. Use
`clip = FALSE, clip_peer = TRUE` to disable clipping only for the latent
controls.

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

Clustering the estimated singular vectors recovers the blocks.

``` r

clusters <- estimate_communities(estimate, centers = 3, nstart = 10)$cluster
table(clusters, sim$z)
#>         
#> clusters   1   2   3
#>        1   0 200   0
#>        2 200   0   0
#>        3   0   0 200
```

The estimated degrees track the observed degrees.

``` r

cor(estimate_degrees(estimate), Matrix::rowSums(sim$A))
#> [1] 0.9885303
```

Eigenvector centrality from ARD ranks nodes almost exactly as the full
network would, without observing any edges.

``` r

centrality <- eigenvector_centrality(estimate)

graph <- igraph::graph_from_adjacency_matrix(sim$A, mode = "undirected")
network_centrality <- igraph::eigen_centrality(graph)$vector
cor(centrality, network_centrality, method = "spearman")
#> [1] 0.9896997

# Overlap between the ten most central nodes by each measure
top_ten <- function(x) order(x, decreasing = TRUE)[1:10]
length(intersect(top_ten(centrality), top_ten(network_centrality)))
#> [1] 9
```

We can also sample new networks from the estimate.

``` r

sample_graph(estimate)
#> IGRAPH baf9d15 U--- 600 11370 -- 
#> + edges from baf9d15:
#>  [1]  1--10  5--10  1--12 13--17 15--20 11--21 17--22 20--22 11--25 14--26
#> [11]  1--28  9--29 15--29 18--29 20--29  3--30  5--33 10--33 12--33 16--33
#> [21] 27--33  3--34 27--34 32--34 33--34 21--35 26--35  7--36  8--36 21--36
#> [31] 23--36 20--37 34--37 34--38  5--39  7--39 21--39 26--39 35--39 26--40
#> [41]  9--41 20--41 25--41 27--41 36--42  2--43 15--43 17--43 41--43 21--44
#> [51] 24--44 42--44 16--45 23--45 31--45 32--45 33--45 34--45 28--46 10--47
#> [61] 32--47  2--48 18--48 22--48 31--48 10--49 18--49 22--50 28--51 47--51
#> [71]  2--52 20--52 43--52  2--53  5--54 31--54 47--54  6--55  7--55  8--55
#> [81] 26--55 18--56 35--56 36--56 16--57 17--57 43--57 49--57 25--58 35--58
#> + ... omitted several edges
```

See
[`vignette("two-stage-least-squares")`](https://alexpghayes.github.io/spectralard/articles/two-stage-least-squares.md)
for estimation of peer effects.

## Choosing traits in a pilot network

With a fully observed network, screen the dimensions associated with a
candidate survey before fitting the group lasso. The latter requires
`glmnet` and `RSpectra`.

``` r

set.seed(42)
screen <- estimate_rank(sim$A, sim$traits)
survey <- select_traits(sim$A, sim$traits, khat = screen$rank_estimate)
survey$selected
```

The rank test discards redundant directions after centering. The group
lasso orders traits by first entry, breaking ties by input column order.
The warning class `spectralard_redundant_traits` flags redundant inputs
in the pilot and spectrum estimators.

By default, `selection = "span_k"` keeps taking traits until their
uncentered columns span `khat` dimensions. This keeps every earlier
entrant, so the survey can contain more than `khat` traits. If the path
runs out first, the function reports an error. Use
`selection = "first_k"` for a fixed budget of `khat` traits.

``` r

fixed <- select_traits(sim$A, sim$traits, khat = screen$rank_estimate,
                       selection = "first_k")
fixed$selected_rank
```

For network comparisons, install `reticulate` and select a Python
environment containing `graspologic`, `joblib`, `numpy`, `scikit-learn`,
and `threadpoolctl`. The pilot and ARD estimators run entirely in R.

## Related work

- [mpleung/ARD](https://github.com/mpleung/ARD)
- [PartialNetwork](https://github.com/ahoundetoungan/PartialNetwork)
- [Replication
  package](https://www.aeaweb.org/articles?id=10.1257/aer.20170861) for
  Breza, Chandrasekhar, McCormick, and Pan (2020), American Economic
  Review
