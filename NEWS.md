# spectralard 0.1.0

* Initial CRAN submission.
* `estimate_spectrum()` now symmetrizes the spectrum estimate and projects it
  onto the positive semi-definite cone, as in the paper. The rank `khat` must
  be given explicitly, and the function checks that the traits have rank at
  least `khat` and that the projected trait Gram matrix is invertible.
* New `latent_positions()`, `edge_probabilities()`, `estimate_degrees()`, and
  `eigenvector_centrality()`.
* New `ard_tsls()` for ARD-based two-stage least squares estimation of peer
  effects in the linear-in-means model.
* `sample_graph()` now returns an undirected graph with a symmetric adjacency
  matrix.
* `simulate_ard_data()` now samples Bernoulli edges directly from an exactly
  low-rank degree-corrected blockmodel, so `s_pop` is the eigendecomposition
  of the expected adjacency matrix. It no longer depends on 'fastRG'.
