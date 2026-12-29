calibrated_data <- function() {
  withr::local_seed(42)
  sim <- simulate_ard_data(300, 2, 0.8, 3, 0, expected_degree = 45)
  list(
    Y = rbind(as.matrix(sim$ard), 0),
    W = rbind(sim$traits, c(0.3, 0.4, 0.6)),
    d = c(Matrix::rowSums(sim$A), 0),
    y = cbind(first = rnorm(301), second = rnorm(301))
  )
}

test_that("calibrated TSLS agrees with direct moments and centered sandwich", {
  dat <- calibrated_data()
  n <- nrow(dat$W)
  own <- cbind(1, dat$W)
  for (corrected in c(FALSE, TRUE)) {
    f <- calibrated_frame(dat$Y, dat$W, dat$d, 2, corrected, TRUE, TRUE)
    H <- f$instruments
    G <- f$left %*% f$right
    expect_equal(
      G %*% own,
      cbind(dat$d > 0, dat$Y / degree_divisor(dat$d)),
      ignore_attr = TRUE
    )
    expect_equal(unname(G[n, ]), numeric(n))
    if (corrected) {
      expect_lt(max(abs(f$peer %*% own)), 1e-10)
    }
    fits <- ard_tsls_calibrated(dat$Y, dat$W, dat$y, dat$d, 2, corrected)
    expect_named(fits, colnames(dat$y))
    for (j in seq_len(ncol(dat$y))) {
      y <- dat$y[, j]
      fit <- fits[[j]]
      one <- ard_tsls_calibrated(dat$Y, dat$W, y, dat$d, 2, corrected)
      expect_s3_class(one, "ArdTsls")
      expect_equal(fit, one, tolerance = 1e-9)
      Z <- cbind(f$controls, G %*% y)
      M <- crossprod(H, Z) / n
      if (corrected) {
        M <- M - cbind(f$K, f$peer %*% y)
      }
      weighted <- solve(crossprod(H) / n, M)
      Tmap <- solve(crossprod(M, weighted), t(weighted))
      theta <- Tmap %*% crossprod(H, y) / n
      scores <- scale(H * drop(y - Z %*% theta), scale = FALSE)
      variance <- Tmap %*% crossprod(scores) %*% t(Tmap) / n^2
      expect_equal(unname(coef(fit)), as.numeric(theta), tolerance = 1e-8)
      expect_equal(vcov(fit), variance, ignore_attr = TRUE, tolerance = 1e-8)
    }
  }
})

test_that("clipping can change either correction without changing calibration", {
  dat <- calibrated_data()
  frame <- function(clip, peer) {
    calibrated_frame(dat$Y, dat$W, dat$d, 2, TRUE, clip, peer)
  }
  bounded <- frame(TRUE, TRUE)
  raw <- frame(FALSE, FALSE)
  mixed <- frame(FALSE, TRUE)
  expect_identical(raw$left, bounded$left)
  expect_identical(raw$right, bounded$right)
  expect_identical(raw$instruments, bounded$instruments)
  expect_identical(mixed$K, raw$K)
  expect_identical(mixed$peer, bounded$peer)
  expect_gt(max(abs(raw$K - bounded$K)), 1e-10)
  expect_gt(max(abs(raw$peer - bounded$peer)), 1e-10)
  fit <- function(...) ard_tsls_calibrated(dat$Y, dat$W, dat$y, dat$d, 2, ...)
  expect_identical(fit(), fit(clip = FALSE))
  expect_identical(
    fit(corrected = TRUE),
    fit(corrected = TRUE, clip = TRUE, clip_peer = TRUE)
  )
  expect_identical(
    fit(corrected = TRUE, clip = FALSE),
    fit(corrected = TRUE, clip = FALSE, clip_peer = FALSE)
  )
  expect_equal(
    coef(fit(corrected = TRUE, clip = FALSE, clip_peer = TRUE)[[1]]),
    coef(calibrated_fits(mixed, dat$y, TRUE)[[1]])
  )
})

test_that("clipping respects the edge model and zero rows", {
  P <- matrix(c(1.4, -0.1, -0.1, 0), 2)
  bern <- correction_edges(P, "bernoulli", TRUE)
  pois <- correction_edges(P, "poisson", TRUE)
  expect_equal(bern$mean_network, diag(c(1, 0)))
  expect_equal(bern$variance, matrix(0, 2, 2))
  expect_equal(pois$mean_network, diag(c(1.4, 0)))
  expect_equal(pois$variance, pois$mean_network)
  expect_equal(correction_edges(P, "bernoulli", FALSE)$variance, P * (1 - P))
  expect_equal(correction_edges(P, "poisson", FALSE)$variance, P)
  expect_equal(correction_edges(P, "bernoulli", FALSE)$mean_degree, rowSums(P))
})

test_that("TSLS flags must be single nonmissing logical values", {
  expect_snapshot(
    error = TRUE,
    ard_tsls_calibrated(NULL, NULL, NULL, NULL, clip = NA)
  )
  expect_snapshot(
    error = TRUE,
    ard_tsls_corrected(NULL, NULL, NULL, NULL, clip_peer = 0)
  )
  expect_snapshot(
    error = TRUE,
    ard_tsls_calibrated(NULL, NULL, NULL, NULL, corrected = c(TRUE, FALSE))
  )
})
