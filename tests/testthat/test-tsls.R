test_that("contextual effects include both own characteristics and peer averages", {
  set.seed(12)
  sim <- simulate_ard_data(180, 3, 0.8, 4, 1)
  W <- sim$traits
  fit <- estimate_spectrum(sim$ard, W, 3)
  d <- pmax(Matrix::rowSums(sim$A), 1)
  C <- cbind(group = rnorm(nrow(W)))
  y <- as.numeric(C) + rnorm(nrow(W))
  G <- edge_probabilities(fit) / d
  X <- latent_positions(fit)
  Z <- cbind(1, W, C, G %*% C, X, G %*% y)
  # The higher-order instruments lie in the span of G X here.
  H <- cbind(1, W, C, G %*% C, X, G %*% X)
  s <- svd(H)
  Q <- s$u[, s$d > max(s$d) * 1e-10, drop = FALSE]
  projected <- Q %*% crossprod(Q, Z)
  expected <- qr.solve(projected, y)
  result <- ard_tsls(fit, y, W, d, contextual = C)
  expect_equal(unname(coef(result)), as.numeric(expected), tolerance = 1e-6)
  expect_contains(names(coef(result)), c("own_group", "peer_group"))
  expect_identical(colnames(vcov(result)), names(coef(result)))
  expect_equal(
    unname(coef(ard_tsls(fit, y, W, d, contextual = C[, 1]))),
    unname(coef(result))
  )
  expect_snapshot(
    cran = TRUE,
    error = TRUE,
    ard_tsls(fit, y, W, d, contextual = W[, 1])
  )
})
