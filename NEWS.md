# spectralard (development version)

## Pilot survey design

* `estimate_rank()` estimates how many network dimensions the candidate
  traits capture in a fully observed pilot. Its permutation test uses
  canonical correlation analysis on the independent directions of the
  centered traits. Duplicate, constant and collinear columns no longer
  contribute spurious directions. Numerical ties count as exceedances.
* `select_traits()` follows the group-lasso path in order of first entry.
  The default, `selection = "span_k"`, retains every entrant until the
  uncentered trait matrix has rank `khat`. This can take more than `khat`
  traits. Use `selection = "first_k"` for a fixed number of questions.
  Ties follow input column order and rank zero returns an empty survey.
  Both rules require the optional packages glmnet and RSpectra.

## Network estimation and inference

* `ard_tsls()` and `ard_tsls_corrected()` retain nodes with zero observed
  degree. Their peer averages are zero, including the average of the intercept.
  The corrected estimators require zero counts for those nodes.

* `ard_tsls()` and `ard_tsls_corrected()` now print the estimator name as
  TSLS, Latent-corrected TSLS or Jointly corrected TSLS.
* `ard_tsls_calibrated()` fits the calibrated peer model with or without
  moment corrections, including when the number of traits exceeds the
  network rank. A matrix of outcomes reuses the same network reconstruction.
* `ard_tsls_calibrated()` and `ard_tsls_corrected()` clip reconstructed entries
  by default when computing the moment corrections. Set `clip = FALSE` to
  disable clipping, or override `clip_peer` for the peer correction alone.
* `ard_tsls_corrected()` now defaults to latent-corrected TSLS
  (`correction = "pilot"`), which calibrates the peer average and corrects
  the latent controls. Jointly corrected TSLS (`correction = "full"`)
  adds the peer covariance correction. It no longer
  includes the outcome feedback term, so previous results will change.
  The returned `method` records the selected correction. The calibration-only
  option `"none"` has been removed.
* `ard_tsls_corrected(correction = "debiased")` adds experimental debiased
  joint TSLS for Bernoulli networks. It adjusts for noise in mean peer
  traits and evaluates the peer correction at observed outcomes, requiring
  only one TSLS fit.
* `estimate_spectrum()` uses the same numerical rank tolerance as the pilot
  and warns about redundant trait columns even when the requested rank is
  feasible. Separate condition classes identify insufficient trait rank,
  singular projections and eigenvalue clipping.
* `estimate_communities()` clusters the estimated singular vectors by k-means.
* `estimate_peer_averages()` computes peer weights or applies them to node
  characteristics or outcomes. Nodes with zero fitted degree receive the
  overall mean and trigger a warning.
* `ard_tsls()` accepts additional `contextual` characteristics and includes
  both their own values and estimated peer averages.
* `test_network_equivalence()` tests equality of latent position
  distributions after seedless Procrustes alignment. It uses reticulate
  and a Python environment with graspologic.

# spectralard 0.1.1

* `ard_tsls()` gains `normalization = c("observed", "fitted")`. With
  `"fitted"`, the estimated edge probabilities are divided by the fitted
  degrees rather than the observed ones, and `degrees` is no longer needed.
  Observed degrees can bias the peer effect towards zero even when the edge
  probabilities are known exactly. Both help pages now explain how a mismatch
  between degrees and edge probabilities biases plain 2SLS and how
  `ard_tsls_corrected()` accounts for it.
* `ard_tsls()` and `ard_tsls_corrected()` explain numerically singular
  systems instead of failing with base R's "computationally singular" error.
  `ard_tsls_corrected()` stops early if `degrees` make the instruments
  collinear, as fitted degrees do.
* `ard_tsls()` now reports heteroskedasticity-robust standard errors by
  default. The new `vcov_type` argument chooses `"HC1"` (the default),
  `"HC0"`, or `"classical"`, the homoskedastic formula used previously.
* The raw Wave 2 Karnataka microfinance survey files are now in
  `data-raw/MicroFinance Wave 2/` in the source repository, together with the
  script that builds `karnataka_villages`, so you can clean them yourself.
  They are not part of the built package.

# spectralard 0.1.0

* Initial CRAN submission.
* `estimate_spectrum()` now symmetrizes the spectrum estimate and projects it
  onto the positive semi-definite cone, as in the paper. `khat` still
  defaults to `ncol(traits)`. The function now checks that the traits have
  rank at least `khat` and that the projected trait Gram matrix is
  invertible.
* New `latent_positions()`, `edge_probabilities()`, `estimate_degrees()`, and
  `eigenvector_centrality()`. `edge_probabilities(clip = TRUE)` clips the
  estimated probabilities to [0, 1].
* New `ard_tsls()` for ARD-based two-stage least squares estimation of peer
  effects in the linear-in-means model, and `ard_tsls_corrected()` for the
  variant that corrects its moment equations for measurement error,
  including an outcome-feedback term that reduces bias in sparse networks.
* New dataset `karnataka_villages`: household networks in 75 Karnataka
  villages as a simple 'tidygraph' graph, with one edge per household pair
  and a logical edge column for each relationship type.
* `sample_graph()` now returns an undirected graph with a symmetric adjacency
  matrix.
* `simulate_ard_data()` now samples Bernoulli edges directly from an exactly
  low-rank degree-corrected blockmodel, so `s_pop` is the eigendecomposition
  of the expected adjacency matrix. Degree parameters are uniform on [1, 2],
  and the expected degree defaults to `0.8 * n^0.6`, so that every edge
  probability is below one. Informative traits are generated from the
  unscaled latent positions, so their scale does not shrink as the network
  grows or becomes sparser. It no longer depends on 'fastRG'.
