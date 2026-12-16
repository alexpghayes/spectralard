test_that("redundant columns leave the full permutation screen unchanged", {
  set.seed(17)
  n <- 60L
  group <- rep(1:3, each = n / 3)
  indicators <- diag(3)[group, ]
  x <- rnorm(n)
  W <- cbind(indicators[, 1:2], x)
  A <- tcrossprod(W) + diag(runif(n))
  redundant <- cbind(indicators, x, x, 2 * x + W[, 1], 1)
  run <- function(w) withr::with_seed(87, estimate_rank(A, w, 49))
  reference <- run(W)

  expect_snapshot(cran = TRUE, {
    actual <- run(redundant)
  })
  expect_equal(actual, reference, tolerance = 1e-12)
  expect_identical(actual$trait_rank, 3L)
  expect_length(actual$cca_spectrum_pvalues, 3)
  expect_identical(actual$rank_estimate, reference$rank_estimate)
  expect_equal(run(W[, 3:1] + 100), reference, tolerance = 1e-12)
})

test_that("CCA keeps only testable directions even when all pass", {
  x <- rep(c(0, 1), each = 25)
  A <- outer(x, x, "==") * 1
  W <- cbind(x, 1 - x)
  wide <- W[, rep(1:2, 35)]
  result <- withr::with_seed(23, suppressWarnings(estimate_rank(A, wide, 49)))
  expect_identical(result$rank_estimate, 1L)
  expect_equal(result$cca_spectrum_pvalues, 0)
  expect_equal(result, withr::with_seed(23, estimate_rank(A, cbind(x), 49)))
  expect_snapshot(cran = TRUE, {
    empty <- estimate_rank(A, matrix(3, 50, 4))
  })
  expect_identical(empty$rank_estimate, 0L)
  expect_length(empty$cca_spectrum_pvalues, 0)
})

test_that("numerical ties count as exceedances", {
  set.seed(23)
  w <- matrix(rnorm(40), ncol = 2)
  for (penalty in c(0, sqrt(20))) {
    tied <- estimate_rank(diag(20), w, 19, regu = penalty)
    expect_equal(tied$cca_spectrum_pvalues, c(1, 1))
    expect_identical(tied$rank_estimate, 0L)
    empty <- estimate_rank(matrix(0, 20, 20), w, 19, regu = penalty)
    expect_identical(empty$rank_estimate, 0L)
  }
})

test_that("regularized correlations agree with direct covariance whitening", {
  set.seed(31)
  A <- matrix(rnorm(144), 12)
  W <- matrix(rnorm(36), 12)
  whiten <- function(x, penalty) {
    centered <- scale(x, scale = FALSE) / sqrt(nrow(x))
    root <- eigen(
      crossprod(centered) + diag(penalty, ncol(x)),
      symmetric = TRUE
    )
    centered %*% root$vectors %*% diag(1 / sqrt(root$values))
  }
  actual <- estimate_rank(A, W, 19L, regu = 0.6)
  expected <- svd(crossprod(whiten(A, 0.6), whiten(W, 0)))$d
  expect_equal(actual$correlations, expected, tolerance = 1e-12)
})

test_that("validation catches misaligned pilot data and invalid settings", {
  A <- diag(8)
  W <- matrix(1:16, 8)
  expect_snapshot(cran = TRUE, error = TRUE, estimate_rank(A, W[-1, ]))
  expect_snapshot(cran = TRUE, error = TRUE, estimate_rank(A, W, regu = -1))
  expect_snapshot(cran = TRUE, error = TRUE, estimate_rank(A, W, num_perms = 0))
  expect_snapshot(cran = TRUE, error = TRUE, estimate_rank(A, W, alpha = 1))
  expect_snapshot(cran = TRUE, error = TRUE, select_traits(A, W, khat = 3))
})

test_that("the first K distinct entrants determine the survey", {
  norms <- rbind(
    never = c(0, 0, 0, 0),
    tied_first = c(0, 0, 2, 3),
    early = c(0, 1, 0, 1),
    tied_second = c(0, 0, 8, 9)
  )
  result <- first_entrants(norms, 2)
  expect_identical(result$selected, c("early", "tied_first"))
  expect_identical(result$entry_order, c("early", "tied_first", "tied_second"))
  expect_equal(unname(result$entry_step), c(NA, 3, 2, 3))
  expect_snapshot(cran = TRUE, error = TRUE, first_entrants(norms, 4))
})

test_that("group entry agrees with the multivariate glmnet path", {
  skip_if_not_installed("glmnet")
  skip_if_not_installed("RSpectra")
  set.seed(35)
  sim <- simulate_ard_data(100, 2, 0.8, 3, 1)
  W <- sim$traits
  A <- sim$A
  actual <- withr::with_seed(123, select_traits(A, W, 2))
  reference <- withr::with_seed(123, {
    s <- RSpectra::svds(A, 2)
    y <- s$u %*% diag(sqrt(s$d))
    glmnet::glmnet(W, y, family = "mgaussian", intercept = FALSE)
  })
  squares <- Reduce("+", lapply(reference$beta, function(b) as.matrix(b)^2))
  entries <- unique(unlist(lapply(seq_len(ncol(squares)), function(j) {
    rownames(squares)[squares[, j] > 0]
  })))
  expect_identical(actual$selected, entries[1:2])
  expect_equal(actual$group_norms^2, squares)
  expect_equal(actual$lambda, reference$lambda)
  expect_identical(actual$selected_rank, 2L)
})

test_that("zero and one-dimensional pilots return exactly zero and one traits", {
  skip_if_not_installed("glmnet")
  skip_if_not_installed("RSpectra")
  set.seed(41)
  W <- cbind(signal = runif(30))
  A <- tcrossprod(W)
  expect_identical(select_traits(A, W, 0)$selected, character())
  expect_identical(select_traits(A, W, 1)$selected, "signal")
  expect_identical(
    select_traits(A, W, 0, selection = "first_k")$selected,
    character()
  )
  expect_identical(
    select_traits(A, W, 1, selection = "first_k")$selected,
    "signal"
  )
})

test_that("span_k keeps the shortest full-rank prefix of the same path", {
  skip_if_not_installed("glmnet")
  skip_if_not_installed("RSpectra")
  set.seed(40)
  a <- runif(80)
  b <- runif(80)
  A <- tcrossprod(cbind(a, b, rnorm(80)))
  W <- cbind(a, b, sum = a + b, extra = rnorm(80), later = rnorm(80))
  run <- function(...) {
    withr::with_seed(8, suppressWarnings(select_traits(A, W, 3, ...)))
  }
  first <- run(selection = "first_k")
  expect_identical(first$selected_rank, 2L)
  expanded <- run()
  expect_identical(expanded, run(selection = "span_k"))
  expect_identical(expanded$entry_order, first$entry_order)
  expect_equal(expanded$group_norms, first$group_norms)
  expect_identical(expanded$selected, c(first$selected, "extra"))
  expect_identical(expanded$selected_rank, 3L)
  expect_equal(qr(W[, expanded$selected])$rank, 3L)
  expect_error(run(selection = "unknown"), "arg")
})

test_that("collinear first entrants are retained with a warning", {
  skip_if_not_installed("glmnet")
  skip_if_not_installed("RSpectra")
  set.seed(40)
  a <- runif(80)
  b <- runif(80)
  W <- cbind(a, b, sum = a + b)
  A <- tcrossprod(cbind(a, b, rnorm(80)))
  expect_snapshot(cran = TRUE, {
    fit <- select_traits(A, W, 3, selection = "first_k")
  })
  expect_setequal(fit$selected, colnames(W))
  expect_identical(fit$selected_rank, 2L)
  expect_error(
    suppressWarnings(select_traits(A, W, 3)),
    class = "spectralard_short_path"
  )
})

test_that("duplicated questions are diagnosed even when names are repeated", {
  skip_if_not_installed("glmnet")
  skip_if_not_installed("RSpectra")
  set.seed(57)
  sim <- simulate_ard_data(80, 2, 0.8, 3, 1)
  W <- cbind(sim$traits, sim$traits[, 1, drop = FALSE])
  seen <- 0L
  fit <- withCallingHandlers(
    select_traits(sim$A, W, khat = 2),
    spectralard_redundant_traits = function(w) {
      seen <<- seen + 1L
      invokeRestart("muffleWarning")
    }
  )
  expect_identical(seen, 1L)
  expect_identical(rownames(fit$group_norms), make.unique(colnames(W)))
})
