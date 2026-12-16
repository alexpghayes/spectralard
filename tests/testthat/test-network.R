test_that("communities cluster the singular vectors at the requested group count", {
  set.seed(1)
  sim <- simulate_ard_data(100, 2, 0.8, 3, 1)
  fit <- estimate_spectrum(sim$ard, sim$traits, 2)
  actual <- withr::with_seed(12, estimate_communities(fit, 3))
  expected <- withr::with_seed(12, stats::kmeans(fit$Utilde, 3, nstart = 25))
  expect_identical(actual$cluster, expected$cluster)
  expect_equal(actual$centers, expected$centers)
  expect_snapshot(cran = TRUE, error = TRUE, estimate_communities(fit, 0))
})

test_that("peer averages clip edges, drop loops, and handle zero degrees", {
  W <- diag(4)
  fit <- estimate_spectrum(tcrossprod(c(2, 1, 0.25, 0)), W, 1)
  expected <- rbind(
    c(0, 2 / 3, 1 / 3, 0),
    c(4 / 5, 0, 1 / 5, 0),
    c(2 / 3, 1 / 3, 0, 0),
    rep(1 / 4, 4)
  )
  expect_snapshot(cran = TRUE, {
    weights <- estimate_peer_averages(fit)
  })
  expect_equal(weights, expected)
  expect_equal(rowSums(weights), rep(1, 4))
  values <- matrix(1:8, 4)
  expect_equal(
    suppressWarnings(estimate_peer_averages(fit, values)),
    expected %*% values
  )
  expect_equal(
    suppressWarnings(estimate_peer_averages(fit, 1:4)),
    as.numeric(expected %*% (1:4))
  )
  expect_snapshot(cran = TRUE, error = TRUE, estimate_peer_averages(fit, 1:2))
})

test_that("network test validates inputs before starting Python", {
  x <- diag(4)
  expect_snapshot(
    cran = TRUE,
    error = TRUE,
    test_network_equivalence(x, x[, 1:2])
  )
  expect_snapshot(
    cran = TRUE,
    error = TRUE,
    test_network_equivalence(x, x, workers = 0)
  )
  expect_snapshot(
    cran = TRUE,
    error = TRUE,
    test_network_equivalence(x, x, random_state = 2^32)
  )
})

test_that("network test reproduces graspologic on aligned latent positions", {
  skip_if_not_installed("reticulate")
  skip_if_not(
    nzchar(Sys.getenv("RETICULATE_PYTHON")),
    "Select a Python environment for this integration test."
  )
  skip_if_not(reticulate::py_module_available("graspologic"))
  set.seed(42)
  sim <- simulate_ard_data(80, 2, 0.8, 3, 1)
  fit <- estimate_spectrum(sim$ard, sim$traits, 2)
  x <- latent_positions(fit)
  y <- x[, 2:1] + matrix(rnorm(160, sd = 0.02), 80)
  actual <- test_network_equivalence(fit, y, 19, random_state = 17)
  upstream <- reticulate::import(
    "graspologic.inference"
  )$latent_distribution_test(
    x,
    y,
    input_graph = FALSE,
    align_type = "seedless_procrustes",
    n_bootstraps = 19L,
    workers = 1L,
    random_state = 17L
  )
  expect_equal(actual$stat, as.numeric(upstream$stat))
  expect_equal(actual$pvalue, as.numeric(upstream$pvalue))
  expect_equal(actual$alignment, upstream$misc_dict$Q)
  expect_equal(
    actual$null_distribution,
    as.numeric(upstream$misc_dict$null_distribution)
  )
})
