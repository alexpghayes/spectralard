MASS_ginv <- function(H) {
  s <- svd(H)
  keep <- s$d > max(dim(H)) * max(s$d) * .Machine$double.eps
  s$v[, keep] %*% (t(s$u[, keep]) / s$d[keep])
}

simulate_small <- function(n = 300, k = 2, good = 3, bad = 1) {
  set.seed(1)
  simulate_ard_data(
    n = n,
    k = k,
    corr = 0.8,
    num_good_traits = good,
    num_bad_traits = bad
  )
}

test_that("estimate_spectrum implements the paper's estimator", {
  sim <- simulate_small()
  Y <- sim$ard
  W <- sim$traits
  k <- 2

  est <- estimate_spectrum(Y, W, khat = k)
  expect_s3_class(est, "SpectralArdEstimate")
  expect_equal(dim(est$Utilde), c(nrow(Y), k))
  expect_equal(dim(est$Sigmatilde), c(k, k))

  # Utilde spans the leading left singular subspace of Y
  U <- svd(Y, nu = k)$u
  expect_equal(tcrossprod(est$Utilde), tcrossprod(U), tolerance = 1e-8)

  # M = N D^{-1}, Sigma = [(M + M') / 2]_+
  N <- crossprod(est$Utilde, Y) %*% crossprod(W, est$Utilde)
  D <- crossprod(est$Utilde, W) %*% crossprod(W, est$Utilde)
  M <- N %*% solve(D)
  expect_equal(est$Mtilde, M, tolerance = 1e-8)

  e <- eigen((M + t(M)) / 2, symmetric = TRUE)
  S <- e$vectors %*% diag(pmax(e$values, 0)) %*% t(e$vectors)
  expect_equal(est$Sigmatilde, S, tolerance = 1e-8)
  expect_true(isSymmetric(est$Sigmatilde))
})

test_that("estimated eigenvalues are close to the population eigenvalues", {
  set.seed(2)
  sim <- simulate_ard_data(
    n = 1500,
    k = 2,
    corr = 0.8,
    num_good_traits = 4,
    num_bad_traits = 0
  )
  est <- estimate_spectrum(sim$ard, sim$traits, khat = 2)
  lambda <- eigen(est$Sigmatilde, symmetric = TRUE)$values
  expect_equal(lambda, sim$s_pop$d, tolerance = 0.15)
})

test_that("simulated networks are symmetric and match s_pop in expectation", {
  sim <- simulate_small()
  expect_true(Matrix::isSymmetric(sim$A))
  expect_equal(sum(Matrix::diag(sim$A)), 0)
  expect_equal(as.matrix(sim$A %*% sim$traits), sim$ard, ignore_attr = TRUE)

  P <- sim$theta * t(sim$theta * t(sim$B[sim$z, sim$z]))
  P_pop <- sim$s_pop$u %*% diag(sim$s_pop$d) %*% t(sim$s_pop$u)
  expect_equal(P_pop, P, tolerance = 1e-8)
  expect_lte(max(P), 1)
})

test_that("simulate_ard_data rejects infeasible expected degrees", {
  expect_error(
    simulate_ard_data(
      n = 50,
      k = 2,
      corr = 0.5,
      num_good_traits = 2,
      num_bad_traits = 0,
      expected_degree = 45
    ),
    "too large"
  )
})

test_that("derived quantities follow from Utilde and Sigmatilde", {
  sim <- simulate_small()
  est <- estimate_spectrum(sim$ard, sim$traits, khat = 2)
  P <- edge_probabilities(est)
  X <- latent_positions(est)

  expect_equal(tcrossprod(X), P, tolerance = 1e-8)
  expect_equal(estimate_degrees(est), rowSums(P), tolerance = 1e-8)

  centrality <- eigenvector_centrality(est)
  v1 <- abs(eigen(P, symmetric = TRUE)$vectors[, 1])
  expect_equal(centrality, v1, tolerance = 1e-6)
  expect_equal(sum(centrality^2), 1)
})

test_that("sample_graph returns undirected graphs", {
  sim <- simulate_small(n = 100)
  est <- estimate_spectrum(sim$ard, sim$traits, khat = 2)

  g <- sample_graph(est)
  expect_s3_class(g, "igraph")
  expect_false(igraph::is_directed(g))
  expect_equal(igraph::vcount(g), 100)
  expect_false(igraph::any_loop(g))

  g_pois <- sample_graph(est, allow_self_loops = TRUE, poisson_edges = TRUE)
  expect_false(igraph::is_directed(g_pois))
  expect_equal(igraph::vcount(g_pois), 100)
})

test_that("estimate_spectrum validates inputs", {
  expect_error(estimate_spectrum(matrix(NA), matrix(1), 1), "NA")
  expect_error(estimate_spectrum(matrix(1), matrix(NA), 1), "NA")
  expect_error(
    estimate_spectrum(matrix(1, 2, 2), matrix(1, 2, 3), 1),
    "same number"
  )

  sim <- simulate_small()
  expect_equal(
    ncol(suppressWarnings(estimate_spectrum(sim$ard, sim$traits))$Utilde),
    ncol(sim$traits)
  )
  expect_error(estimate_spectrum(sim$ard, sim$traits, khat = 1.5), "integer")
  expect_error(estimate_spectrum(sim$ard, sim$traits, khat = 5), "exceeds")

  W <- cbind(sim$traits[, 1], sim$traits[, 1])
  expect_error(estimate_spectrum(sim$A %*% W, W, khat = 2), "exceeds")
})

test_that("ard_tsls implements Definition 5.1 and recovers the peer effect", {
  set.seed(3)
  n <- 1500
  sim <- simulate_ard_data(
    n = n,
    k = 2,
    corr = 0.8,
    num_good_traits = 3,
    num_bad_traits = 0,
    expected_degree = 0.15 * n
  )
  A <- sim$A
  W <- sim$traits
  d <- Matrix::rowSums(A)
  G <- A / d
  # Latent positions on a fixed scale, as in the paper's Assumption 5.1
  X <- sim$s_pop$u %*% diag(sqrt(sim$s_pop$d)) / sqrt(mean(sim$s_pop$d) / n)
  rhs <- 1 + W %*% c(0.5, -0.5, 0.2) + X %*% c(0.5, -0.5) + rnorm(n, sd = 0.5)
  y <- as.numeric(Matrix::solve(Matrix::Diagonal(n) - 0.4 * G, rhs))

  est <- estimate_spectrum(sim$ard, W, khat = 2)
  fit <- ard_tsls(est, y, W, d)
  expect_match(cli::cli_fmt(print(fit), collapse = TRUE), "Estimator: TSLS")

  # Reference implementation with dense matrices
  Gt <- edge_probabilities(est) / d
  Xt <- latent_positions(est)
  Z <- cbind(1, W, Xt, Gt %*% y)
  H <- cbind(1, W, Gt %*% W, Xt, Gt %*% Xt, Gt %*% Gt %*% W)
  H <- cbind(H, Gt %*% Gt %*% Xt, Gt %*% Gt %*% Gt %*% W)
  PH <- H %*% MASS_ginv(H)
  theta <- solve(t(Z) %*% PH %*% Z, t(Z) %*% PH %*% y)
  expect_equal(unname(coef(fit)), as.numeric(theta), tolerance = 1e-6)

  ci <- confint(fit, "peer_effect")
  expect_equal(dim(ci), c(1, 2))
  se <- sqrt(vcov(fit)["peer_effect", "peer_effect"])
  expect_lt(abs(coef(fit)[["peer_effect"]] - 0.4), 3 * se)
  expect_lt(se, 0.2)

  # Robust and classical covariances, against dense reference formulas
  Zhat <- PH %*% Z
  e <- as.numeric(y - Z %*% theta)
  bread <- solve(crossprod(Zhat))
  hc0 <- bread %*% crossprod(Zhat * e) %*% bread
  q <- ncol(Z)

  expect_equal(fit$vcov_type, "HC1")
  expect_equal(unname(vcov(fit)), unname(hc0 * n / (n - q)), tolerance = 1e-6)

  fit_hc0 <- ard_tsls(est, y, W, d, vcov_type = "HC0")
  expect_equal(unname(vcov(fit_hc0)), unname(hc0), tolerance = 1e-6)
  expect_equal(coef(fit_hc0), coef(fit))

  fit_classical <- ard_tsls(est, y, W, d, vcov_type = "classical")
  expect_equal(
    unname(vcov(fit_classical)),
    unname(mean(e^2) * solve(crossprod(Z))),
    tolerance = 1e-6
  )

  expect_error(ard_tsls(est, y, W, d, vcov_type = "HC3"), "should be one of")

  # Fitted-degree normalization, against a dense reference
  Pt <- edge_probabilities(est)
  Gf <- Pt / rowSums(Pt)
  Zf <- cbind(1, W, Xt, Gf %*% y)
  Hf <- cbind(1, W, Gf %*% W, Xt, Gf %*% Xt, Gf %*% Gf %*% W)
  Hf <- cbind(Hf, Gf %*% Gf %*% Xt, Gf %*% Gf %*% Gf %*% W)
  PHf <- Hf %*% MASS_ginv(Hf)
  theta_f <- solve(t(Zf) %*% PHf %*% Zf, t(Zf) %*% PHf %*% y)

  fit_fitted <- ard_tsls(est, y, W, normalization = "fitted")
  expect_equal(unname(coef(fit_fitted)), as.numeric(theta_f), tolerance = 1e-6)
  expect_equal(fit_fitted$normalization, "fitted")
  expect_equal(fit$normalization, "observed")
  # Degrees are ignored with fitted normalization
  expect_equal(
    coef(ard_tsls(est, y, W, degrees = d * 2, normalization = "fitted")),
    coef(fit_fitted)
  )
})

test_that("ard_tsls checks the degrees it normalizes by", {
  sim <- simulate_small()
  est <- estimate_spectrum(sim$ard, sim$traits, khat = 2)
  y <- rnorm(nrow(sim$traits))
  expect_error(ard_tsls(est, y, sim$traits), "is required")

  # Make every fitted degree negative
  bad <- est
  bad$Utilde[, 1] <- -bad$Utilde[, 1]
  bad$Sigmatilde <- -abs(bad$Sigmatilde)
  expect_error(
    ard_tsls(bad, y, sim$traits, normalization = "fitted"),
    "not positive"
  )
})

test_that("ard_tsls rejects an intercept column in traits", {
  sim <- simulate_small()
  est <- estimate_spectrum(sim$ard, sim$traits, khat = 2)
  W <- cbind(1, sim$traits)
  d <- pmax(Matrix::rowSums(sim$A), 1)
  expect_error(ard_tsls(est, rnorm(300), W, d), "rank deficient")
})

test_that("edge_probabilities clips only when asked", {
  set.seed(4)
  sim <- simulate_ard_data(
    n = 150,
    k = 2,
    corr = 0.7,
    num_good_traits = 3,
    num_bad_traits = 0
  )
  est <- estimate_spectrum(sim$ard, sim$traits, khat = 2)
  P <- edge_probabilities(est)
  P_clip <- edge_probabilities(est, clip = TRUE)
  expect_equal(P_clip, pmin(pmax(P, 0), 1))
  expect_true(all(P_clip >= 0 & P_clip <= 1))
  expect_true(isSymmetric(P_clip))
  expect_error(edge_probabilities(est, clip = NA), "clip")
})

corrected_data <- function(seed = 5, n = 300) {
  set.seed(seed)
  sim <- simulate_ard_data(
    n = n,
    k = 2,
    corr = 0.8,
    num_good_traits = 2,
    num_bad_traits = 0,
    expected_degree = 0.15 * n
  )
  A <- sim$A
  Matrix::diag(A) <- 1
  W <- sim$traits
  d <- Matrix::rowSums(A)
  X <- sim$s_pop$u %*% diag(sqrt(sim$s_pop$d) / sqrt(mean(sim$s_pop$d) / n))
  rhs <- 0.5 + W %*% c(0.1, 0.1) + X %*% c(-1, 1) + rnorm(n, sd = 0.1)
  y <- as.numeric(Matrix::solve(Matrix::Diagonal(n) - 0.4 * A / d, rhs))
  list(ard = as.matrix(A %*% W), W = W, y = y, d = d)
}

test_that("ard_tsls_corrected corrects latent columns and optionally the peer column", {
  dat <- corrected_data()
  pilot <- ard_tsls_corrected(dat$ard, dat$W, dat$y, dat$d)
  full <- ard_tsls_corrected(dat$ard, dat$W, dat$y, dat$d, correction = "full")
  expect_identical(pilot$method, "pilot")
  expect_match(
    cli::cli_fmt(print(pilot), collapse = TRUE),
    "Estimator: Latent-corrected TSLS"
  )
  expect_match(
    cli::cli_fmt(print(full), collapse = TRUE),
    "Estimator: Jointly corrected TSLS"
  )

  # Rebuild the calibrated design and solve the corrected moments directly.
  Q <- dat$ard
  W <- dat$W
  d <- dat$d
  M <- crossprod(W, Q)
  M <- (M + t(M)) / 2
  P_hat <- Q %*% solve(M, t(Q))
  B <- cbind(1, W)
  b <- qr.coef(qr(B), dat$y)
  r <- qr.resid(qr(B), dat$y)
  peer <- (P_hat %*% r) / d + cbind(1, Q / d) %*% b
  X <- cbind(1, W, Q / mean(d), peer)
  R <- cbind(1, W, Q / mean(d), Q / d)
  estimate <- function(K) {
    H <- crossprod(R, X) - nrow(R) * K
    L <- t(H) %*% solve(crossprod(R))
    as.numeric(solve(L %*% H, L %*% crossprod(R, dat$y)))
  }

  frame <- corrected_frame(Q, d, W, "bernoulli")
  K <- corrected_latent_covariance(frame)
  theta <- estimate(K)
  expect_equal(unname(coef(pilot)), theta, tolerance = 1e-8)

  mu <- as.numeric(X %*% theta)
  K[, ncol(K)] <- corrected_peer_covariance(frame, mu)
  expect_equal(unname(coef(full)), estimate(K), tolerance = 1e-8)
})

test_that("debiased joint TSLS uses observed outcomes and adjusts for peer-trait noise", {
  dat <- corrected_data(n = 60)
  W <- dat$W
  Y <- dat$ard
  n <- nrow(W)
  p <- ncol(W)
  f <- corrected_frame(Y, dat$d, W, "bernoulli")
  v <- f$variance
  d <- f$mean_degree
  t_mean <- (f$mean_network %*% W) / d
  R <- diag(n) - tcrossprod(qr.Q(qr(cbind(1, W))))
  total <- matrix(0, p, p)
  for (i in seq_len(n)) {
    centered <- sweep(W, 2, t_mean[i, ], "-")
    total <- total + crossprod(centered, centered * v[i, ]) / d[i]^2
  }

  K <- corrected_latent_covariance(f)
  latent <- (1 + p) + seq_len(p)
  K[latent + p, latent] <- K[latent + p, latent] + total / (n * f$scale)
  expect_equal(corrected_latent_covariance(f, debiased = TRUE), K)

  X <- cbind(f$controls, corrected_peer(f, dat$y))
  F <- diag(n) - tcrossprod(f$h, W)
  z <- drop(crossprod(F, R %*% dat$y))
  for (i in seq_len(n)) {
    for (j in seq_len(n)) {
      dz <- F[i, i] * z[j]
      if (i != j) {
        dz <- dz + F[i, j] * z[i]
      }
      instrument <- c(
        rep(0, p + 1),
        W[j, ] / f$scale,
        (W[j, ] - Y[i, ] / dat$d[i]) / d[i]
      )
      K[, ncol(K)] <- K[, ncol(K)] - v[i, j] * instrument * dz / (d[i] * n)
    }
  }
  expected <- corrected_tsls(dat$y, X, f$instruments, K)
  fit <- ard_tsls_corrected(Y, W, dat$y, dat$d, correction = "debiased")
  expect_identical(fit$method, "debiased")
  expect_match(cli::cli_fmt(print(fit), collapse = TRUE), "Debiased joint TSLS")
  expect_equal(
    unname(coef(fit)),
    unname(expected$coefficients),
    tolerance = 1e-8
  )
  expect_equal(unname(vcov(fit)), unname(expected$vcov), tolerance = 1e-8)
})

test_that("ard_tsls_corrected returns labelled, symmetric output", {
  dat <- corrected_data()
  for (correction in c("pilot", "full")) {
    for (edges in c("bernoulli", "poisson")) {
      fit <- ard_tsls_corrected(dat$ard, dat$W, dat$y, dat$d, edges, correction)
      expect_s3_class(fit, "ArdTsls")
      expect_equal(names(coef(fit))[length(coef(fit))], "peer_effect")
      expect_true(isSymmetric(unname(vcov(fit))))
      expect_identical(fit$method, correction)
    }
  }
  fit <- ard_tsls_corrected(dat$ard, dat$W, dat$y, dat$d)
  expect_lt(abs(coef(fit)[["peer_effect"]] - 0.4), 0.2)
})

test_that("isolates stay in TSLS but never enter peer averages", {
  dat <- corrected_data()
  W <- rbind(dat$W, c(0.3, 0.4))
  y <- c(dat$y, 1.25)
  d <- c(dat$d, 0)
  Y <- rbind(dat$ard, c(0, 0))
  i <- length(d)
  spec <- estimate_spectrum(Y, W, khat = 2)
  fit <- ard_tsls(spec, y, W, d)
  expect_equal(fit$n, i)
  expect_equal(length(residuals(fit)), i)
  expect_equal(sum(is.finite(vcov(fit))), length(vcov(fit)))

  f <- corrected_frame(Y, d, W, "bernoulli")
  expect_equal(f$scale, mean(d))
  expect_equal(f$mean_degree[i], 0)
  expect_equal(unname(f$peer_traits[i, ]), c(0, 0))
  expect_equal(corrected_peer(f, rep(1, i)), as.numeric(d > 0))
  expect_equal(corrected_peer(f, W[, 1]), unname(f$peer_traits[, 1]))
  expect_equal(corrected_peer(f, y)[i], 0)
  expect_equal(unname(f$variance[i, ]), numeric(i))
  expect_equal(
    corrected_peer_covariance(f, rep(1, i)),
    numeric(ncol(f$instruments)),
    tolerance = 1e-10
  )
  for (method in c("pilot", "full", "debiased")) {
    fit <- ard_tsls_corrected(Y, W, y, d, correction = method)
    expect_equal(fit$n, i)
    expect_equal(sum(is.finite(vcov(fit))), length(vcov(fit)))
    expect_equal(sum(is.finite(coef(fit))), length(coef(fit)))
    expect_equal(
      residuals(fit)[i],
      unname(y[i] - sum(c(1, W[i, ]) * coef(fit)[1:3]))
    )
  }
})

test_that("ard_tsls_corrected validates inputs", {
  dat <- corrected_data()
  expect_snapshot(
    cran = TRUE,
    error = TRUE,
    ard_tsls_corrected(dat$ard, dat$W, dat$y, dat$d, correction = "none")
  )
  expect_snapshot(
    cran = TRUE,
    error = TRUE,
    ard_tsls_corrected(
      dat$ard,
      dat$W,
      dat$y,
      dat$d,
      edges = "poisson",
      correction = "debiased"
    )
  )
  expect_snapshot(
    cran = TRUE,
    error = TRUE,
    ard_tsls_corrected(dat$ard, dat$W, dat$y, replace(dat$d, 1, 0))
  )
  expect_snapshot(
    cran = TRUE,
    error = TRUE,
    ard_tsls_corrected(dat$ard, dat$W, dat$y, replace(dat$d, 1, -1))
  )
  expect_snapshot(
    cran = TRUE,
    error = TRUE,
    ard_tsls_corrected(dat$ard, dat$W, dat$y, dat$d * 0)
  )
  expect_error(ard_tsls_corrected(dat$ard, dat$W, dat$y[-1], dat$d), "length")
  expect_error(
    ard_tsls_corrected(-dat$ard, dat$W, dat$y, dat$d),
    "positive definite"
  )
})

test_that("simulate_ard_data defaults are feasible for k up to 5", {
  for (seed in 1:20) {
    set.seed(seed)
    expect_no_error(simulate_ard_data(100, 5, 0.75, 5, 0))
  }
})

test_that("karnataka_villages is a simple graph with one edge per pair", {
  g <- karnataka_villages
  expect_false(igraph::is_directed(g))
  expect_true(igraph::is_simple(g))
  expect_equal(igraph::vcount(g), 16228)
  expect_equal(igraph::ecount(g), 141218)

  edges <- igraph::as_data_frame(g, what = "edges")
  types <- as.matrix(edges[, 5:16])
  expect_equal(edges$relationships, as.integer(rowSums(types)))
  expect_true(all(edges$relationships >= 1))

  village_3 <- igraph::induced_subgraph(g, which(igraph::V(g)$village == 3))
  expect_equal(range(igraph::as_adjacency_matrix(village_3)@x), c(1, 1))
})

test_that("simulated traits stay on a fixed scale as n grows", {
  trait_sd <- function(n) {
    set.seed(6)
    sim <- simulate_ard_data(n, 3, 0.8, 3, 0)
    expect_equal(sim$X, sqrt(sim$rho) * sim$X_star)
    expect_equal(
      tcrossprod(sim$X),
      sim$s_pop$u %*% diag(sim$s_pop$d) %*% t(sim$s_pop$u)
    )
    mean(apply(sim$traits, 2, stats::sd))
  }
  small <- trait_sd(200)
  large <- trait_sd(2000)
  expect_lt(abs(log(large / small)), log(1.25))
})

test_that("singular systems give an informative error", {
  expect_error(
    solve_or_abort(
      matrix(0, 2, 2),
      message = "Singular test system.",
      call = NULL
    ),
    "Reciprocal condition number"
  )
  expect_equal(solve_or_abort(diag(2), c(1, 2), "unused", call = NULL), c(1, 2))
})

test_that("ard_tsls_corrected rejects fitted degrees", {
  dat <- corrected_data()
  M <- crossprod(dat$W, dat$ard)
  M <- (M + t(M)) / 2
  fitted <- as.numeric(dat$ard %*% solve(M, colSums(dat$ard)))
  expect_error(
    ard_tsls_corrected(dat$ard, dat$W, dat$y, fitted),
    "instruments are collinear"
  )
})

test_that("spectrum conditions distinguish rank, projection and clipping", {
  W <- diag(3)[, 1:2]
  expect_error(
    estimate_spectrum(W, W, khat = 3),
    class = "spectralard_insufficient_trait_rank"
  )
  expect_error(
    estimate_spectrum(diag(3)[, 2:3], W, khat = 2),
    class = "spectralard_singular_projection"
  )
  expect_warning(
    estimate_spectrum(-W, W, khat = 2),
    class = "spectralard_clipped_spectrum"
  )
})

test_that("redundant raw traits warn when supported and fail otherwise", {
  W <- cbind(diag(3), rep(1, 3))
  expect_snapshot(cran = TRUE, {
    fit <- estimate_spectrum(W, W, khat = 3)
  })
  expect_equal(edge_probabilities(fit), diag(3))
  expect_snapshot(cran = TRUE, error = TRUE, estimate_spectrum(W, W, khat = 4))
  # A complete set of indicators is dependent only after centering.
  expect_silent(estimate_spectrum(diag(3), diag(3), khat = 3))
})

test_that("the direct and spectral corrections agree for a square positive fit", {
  dat <- corrected_data()
  fit <- function(...) {
    ard_tsls_corrected(
      dat$ard,
      dat$W,
      dat$y,
      dat$d,
      correction = "debiased",
      ...
    )
  }
  expect_identical(fit(), fit(clip = TRUE, clip_peer = TRUE))
  for (clip in c(FALSE, TRUE)) {
    for (peer in c(FALSE, TRUE)) {
      direct <- fit(clip = clip, clip_peer = peer)
      spectral <- ard_tsls_calibrated(
        dat$ard,
        dat$W,
        dat$y,
        dat$d,
        corrected = TRUE,
        clip = clip,
        clip_peer = peer
      )
      expect_equal(
        coef(direct)[["peer_effect"]],
        coef(spectral)[["peer_effect"]],
        tolerance = 1e-8
      )
      expect_equal(
        vcov(direct)["peer_effect", "peer_effect"],
        vcov(spectral)["peer_effect", "peer_effect"],
        tolerance = 1e-8
      )
    }
  }
})
