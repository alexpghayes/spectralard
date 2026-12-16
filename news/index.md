# Changelog

## spectralard 0.1.1

- [`ard_tsls()`](https://alexpghayes.github.io/spectralard/reference/ard_tsls.md)
  gains `normalization = c("observed", "fitted")`. With `"fitted"`, the
  estimated edge probabilities are divided by the fitted degrees rather
  than the observed ones, and `degrees` is no longer needed. Observed
  degrees can bias the peer effect towards zero even when the edge
  probabilities are known exactly. Both help pages now explain how a
  mismatch between degrees and edge probabilities biases plain 2SLS and
  how
  [`ard_tsls_corrected()`](https://alexpghayes.github.io/spectralard/reference/ard_tsls_corrected.md)
  accounts for it.
- [`ard_tsls()`](https://alexpghayes.github.io/spectralard/reference/ard_tsls.md)
  and
  [`ard_tsls_corrected()`](https://alexpghayes.github.io/spectralard/reference/ard_tsls_corrected.md)
  explain numerically singular systems instead of failing with base R’s
  “computationally singular” error.
  [`ard_tsls_corrected()`](https://alexpghayes.github.io/spectralard/reference/ard_tsls_corrected.md)
  stops early if `degrees` make the instruments collinear, as fitted
  degrees do.
- [`ard_tsls()`](https://alexpghayes.github.io/spectralard/reference/ard_tsls.md)
  now reports heteroskedasticity-robust standard errors by default. The
  new `vcov_type` argument chooses `"HC1"` (the default), `"HC0"`, or
  `"classical"`, the homoskedastic formula used previously.
- The raw Wave 2 Karnataka microfinance survey files are now in
  `data-raw/MicroFinance Wave 2/` in the source repository, together
  with the script that builds `karnataka_villages`, so you can clean
  them yourself. They are not part of the built package.

## spectralard 0.1.0

- Initial CRAN submission.
- [`estimate_spectrum()`](https://alexpghayes.github.io/spectralard/reference/estimate_spectrum.md)
  now symmetrizes the spectrum estimate and projects it onto the
  positive semi-definite cone, as in the paper. `khat` still defaults to
  `ncol(traits)`. The function now checks that the traits have rank at
  least `khat` and that the projected trait Gram matrix is invertible.
- New
  [`latent_positions()`](https://alexpghayes.github.io/spectralard/reference/latent_positions.md),
  [`edge_probabilities()`](https://alexpghayes.github.io/spectralard/reference/edge_probabilities.md),
  [`estimate_degrees()`](https://alexpghayes.github.io/spectralard/reference/estimate_degrees.md),
  and
  [`eigenvector_centrality()`](https://alexpghayes.github.io/spectralard/reference/eigenvector_centrality.md).
  `edge_probabilities(clip = TRUE)` clips the estimated probabilities to
  \[0, 1\].
- New
  [`ard_tsls()`](https://alexpghayes.github.io/spectralard/reference/ard_tsls.md)
  for ARD-based two-stage least squares estimation of peer effects in
  the linear-in-means model, and
  [`ard_tsls_corrected()`](https://alexpghayes.github.io/spectralard/reference/ard_tsls_corrected.md)
  for the variant that corrects its moment equations for measurement
  error, including an outcome-feedback term that reduces bias in sparse
  networks.
- New dataset `karnataka_villages`: household networks in 75 Karnataka
  villages as a simple ‘tidygraph’ graph, with one edge per household
  pair and a logical edge column for each relationship type.
- [`sample_graph()`](https://alexpghayes.github.io/spectralard/reference/sample_graph.md)
  now returns an undirected graph with a symmetric adjacency matrix.
- [`simulate_ard_data()`](https://alexpghayes.github.io/spectralard/reference/simulate_ard_data.md)
  now samples Bernoulli edges directly from an exactly low-rank
  degree-corrected blockmodel, so `s_pop` is the eigendecomposition of
  the expected adjacency matrix. Degree parameters are uniform on \[1,
  2\], and the expected degree defaults to `0.8 * n^0.6`, so that every
  edge probability is below one. Informative traits are generated from
  the unscaled latent positions, so their scale does not shrink as the
  network grows or becomes sparser. It no longer depends on ‘fastRG’.
