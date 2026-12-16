#' Left-pad an integer sequence with zeros
#'
#' @param x A vector of positive integers.
#' @return A character vector of the same length as `x`, left-padded with zeros.
#' @noRd
left_padded_sequence <- function(x) {
  width <- nchar(format(max(x), scientific = FALSE))
  formatC(x, width = width, format = "d", flag = "0")
}

#' Generate data with specified correlation to a vector
#'
#' @param y A numeric vector.
#' @param corr Target correlation value (between -1 and 1).
#' @return A vector with the specified correlation to `y`.
#' @noRd
complement <- function(y, corr = 0.5) {
  x <- stats::rnorm(length(y))
  y.perp <- stats::residuals(stats::lm(x ~ y))
  corr * stats::sd(y.perp) * y + y.perp * stats::sd(y) * sqrt(1 - corr^2)
}

#' Generate traits correlated with latent positions
#'
#' @param U A matrix of latent positions.
#' @param corr A numeric vector (or scalar) of correlations.
#' @param num_traits The number of traits to generate.
#' @return A matrix of traits. Trait `l` is correlated with column
#'   `((l - 1) %% k) + 1` of `U`.
#' @noRd
generate_traits <- function(U, corr, num_traits) {
  k <- ncol(U)

  if (length(corr) == 1) {
    corr <- rep(corr, num_traits)
  } else if (length(corr) != num_traits) {
    cli::cli_abort(
      "{.arg corr} must be a scalar or have one entry per informative trait."
    )
  }

  traits <- matrix(0, nrow = nrow(U), ncol = num_traits)

  for (trait in seq_len(num_traits)) {
    u <- U[, ((trait - 1) %% k) + 1]
    traits[, trait] <- complement(u, corr = corr[trait])
  }

  traits
}

#' Simulate Aggregated Relational Data (ARD)
#'
#' Samples a network from a degree-corrected stochastic blockmodel and forms
#' ARD by aggregating node-level traits over each node's neighbors. The
#' blockmodel has `k` balanced blocks, block matrix `B` with 0.5 on the
#' diagonal and 0.05 off the diagonal (scaled to give the requested expected
#' degree), and degree parameters drawn uniformly from \eqn{[1, 2]}. Given the
#' block memberships and degree parameters, each edge \eqn{A_{ij}},
#' \eqn{i < j}, is an independent Bernoulli draw with mean \eqn{P_{ij}}, and
#' the adjacency matrix is symmetric. The expected adjacency matrix
#' \eqn{P = X X^\top} is exactly rank `k`, so the network is a random dot
#' product graph.
#'
#' Write \eqn{P = \rho X_\star X_\star^\top}, where \eqn{\rho} is the
#' sparsity factor that sets the expected degree and \eqn{X_\star} are the
#' unscaled latent positions, whose scale does not change with `n` or the
#' density. Informative traits are Gaussian and correlated with a column of
#' \eqn{X_\star}, so they stay on a fixed scale as the network grows or
#' becomes sparser. Uninformative traits are independent standard Gaussian
#' noise.
#'
#' @param n Number of nodes.
#' @param k Number of blocks, which is the rank of the expected adjacency matrix.
#' @param corr Correlation between informative traits and latent positions.
#'   Either a scalar, or a vector with one entry per informative trait.
#' @param num_good_traits Number of traits correlated with latent positions.
#' @param num_bad_traits Number of traits uncorrelated with latent positions.
#' @param expected_degree Expected average degree of the network. Must be
#'   small enough that all edge probabilities are at most one. The default,
#'   `0.8 * n^0.6`, keeps every probability below one for `k` up to 5 and
#'   `n` of at least 100. Larger `k` or smaller `n` may need a smaller value.
#' @return A list with the following elements:
#'   - `A`: The `n` by `n` symmetric sparse adjacency matrix.
#'   - `ard`: The `n` by `p` ARD matrix `A %*% traits`.
#'   - `traits`: The `n` by `p` matrix of node-level traits.
#'   - `s_pop`: The eigendecomposition of the expected adjacency matrix
#'     \eqn{P}, a list with eigenvectors `u` (`n` by `k`) and eigenvalues `d`.
#'   - `X`: The `n` by `k` latent positions, `s_pop$u %*% diag(sqrt(s_pop$d))`,
#'     so that \eqn{P = X X^\top}.
#'   - `X_star`: The unscaled latent positions `X / sqrt(rho)`, from which the
#'     informative traits are generated.
#'   - `rho`: The sparsity factor.
#'   - `z`: Integer vector of block memberships.
#'   - `theta`: Numeric vector of degree parameters.
#'   - `B`: The scaled `k` by `k` block probability matrix, so that
#'     \eqn{P_{ij} = \theta_i \theta_j B_{z_i z_j}}.
#' @export
#' @inherit estimate_spectrum examples
simulate_ard_data <- function(
  n,
  k,
  corr,
  num_good_traits,
  num_bad_traits,
  expected_degree = 0.8 * n^0.6
) {
  if (num_good_traits + num_bad_traits < 1) {
    cli::cli_abort("There must be at least one trait.")
  }

  B <- matrix(0.05, nrow = k, ncol = k)
  diag(B) <- 0.5

  z <- sample(rep_len(seq_len(k), n))
  theta <- stats::runif(n, min = 1, max = 2)

  Z <- matrix(0, nrow = n, ncol = k)
  Z[cbind(seq_len(n), z)] <- 1
  L <- theta * Z

  # Scale B by the sparsity factor rho so that the average expected degree
  # is `expected_degree`
  total <- sum(colSums(L) * (B %*% colSums(L)))
  rho <- expected_degree * n / total
  B <- rho * B

  max_theta <- vapply(seq_len(k), function(b) max(theta[z == b]), numeric(1))
  max_prob <- max(outer(max_theta, max_theta) * B)
  if (max_prob > 1) {
    cli::cli_abort(c(
      "{.arg expected_degree} is too large: the largest edge probability is {signif(max_prob, 3)}.",
      "i" = "Use a smaller {.arg expected_degree} or a larger {.arg n}."
    ))
  }

  # Eigendecomposition of P = L B L^T via the QR decomposition of L
  qr_F <- qr(L)
  Q <- qr.Q(qr_F)
  R <- qr.R(qr_F)[, order(qr_F$pivot), drop = FALSE]
  e <- eigen(R %*% tcrossprod(B, R), symmetric = TRUE)
  s_pop <- list(u = Q %*% e$vectors, d = e$values)

  X <- s_pop$u %*% diag(sqrt(s_pop$d), nrow = k)
  X_star <- X / sqrt(rho)

  traits <- matrix(nrow = n, ncol = 0)

  if (num_good_traits > 0) {
    good_traits <- generate_traits(
      X_star,
      corr = corr,
      num_traits = num_good_traits
    )
    colnames(good_traits) <- paste0(
      "good",
      left_padded_sequence(seq_len(num_good_traits))
    )
    traits <- cbind(traits, good_traits)
  }

  if (num_bad_traits > 0) {
    bad_traits <- matrix(
      stats::rnorm(n * num_bad_traits),
      nrow = n,
      ncol = num_bad_traits
    )
    colnames(bad_traits) <- paste0(
      "bad",
      left_padded_sequence(seq_len(num_bad_traits))
    )
    traits <- cbind(traits, bad_traits)
  }

  edges <- sample_edges(L, B, allow_self_loops = FALSE, poisson_edges = FALSE)
  A <- Matrix::sparseMatrix(
    i = edges[, 1],
    j = edges[, 2],
    x = 1,
    dims = c(n, n),
    symmetric = TRUE
  )

  ard <- as.matrix(A %*% traits)
  colnames(ard) <- colnames(traits)

  list(
    A = A,
    ard = ard,
    traits = traits,
    s_pop = s_pop,
    X = X,
    X_star = X_star,
    rho = rho,
    z = z,
    theta = theta,
    B = B
  )
}
