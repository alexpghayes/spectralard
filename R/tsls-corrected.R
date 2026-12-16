# Port of R/lim-phase2-corrected.R from the paper repository, which implements
# the appendix section "Joint correction for measurement error"
# (lim_phase2c_estimate) and the outcome-feedback term
# (lim_phase2c_feedback_covariance, lim_phase2c_estimate_feedback).

#' Measurement-error-corrected ARD 2SLS for peer effects
#'
#' A variant of [ard_tsls()] that corrects the two-stage least squares moment
#' equations for the estimation error in the ARD-based regressors and
#' instruments, following the paper's appendix on joint correction for
#' measurement error. The correction is first order, and its theoretical
#' justification is left to future work in the paper.
#'
#' The estimator assumes that the number of traits equals the rank of the
#' network model (`p = k`), that every degree is positive, that ARD counts and
#' degrees include self-loops (each counted once), and that
#' \eqn{\mathrm{sym}(W^\top Y)} is positive definite. Unlike [ard_tsls()], it
#' does not use [estimate_spectrum()]: it estimates the mean network as
#' \eqn{\hat P = Y M^{-1} Y^\top} with \eqn{M = (W^\top Y + Y^\top W) / 2}.
#'
#' Both estimators use the same regressors and instruments. The peer
#' regressor is calibrated: it averages the part of `y` explained by an
#' intercept and the traits exactly, using the observed mean peer traits
#' `ard / degrees`, and averages the remaining residuals with
#' \eqn{D^{-1} \hat P}. The controls are an intercept, the traits, and the
#' latent-position proxies `ard / mean(degrees)`. The instruments are the
#' controls and the mean peer traits.
#'
#' - `correction = "none"` is ordinary 2SLS with these regressors.
#' - `correction = "full"` (the default) first subtracts, from the
#'   instrument-regressor cross-products, the estimated covariance between the
#'   errors in the instruments and the errors in the latent-position proxies,
#'   which share the same edges. At the fitted mean outcome and peer effect
#'   from that fit, it then also subtracts the covariance between the
#'   instrument errors and the error in the peer regressor. That covariance
#'   includes a feedback term, because the outcome
#'   \eqn{y = (I - \beta G)^{-1} \eta} itself depends on the realized edges.
#'   Finally it refits once.
#'
#' The feedback term matters most in sparse networks with large peer effects,
#' where the correction without it leaves a bias that grows with `n`. In dense
#' networks it can slightly overcorrect. Its derivation has not been
#' verified.
#'
#' Covariances are computed by linearizing the errors in the conditionally
#' independent edges, using edge variances from \eqn{\hat P} truncated at zero
#' (and, for Bernoulli edges, capped at one). Standard errors are sandwich
#' standard errors from the centered moment contributions.
#'
#' The computation forms several dense `n` by `n` matrices, so memory grows
#' with \eqn{n^2}.
#'
#' @section Matching degrees to the edge probabilities:
#' Dividing smooth estimated edge probabilities by noisy observed degrees
#' creates measurement error that every instrument shares, which biases plain
#' 2SLS towards zero (see the section with the same name in [ard_tsls()]).
#' This estimator uses the observed degrees but accounts for the mismatch in
#' two ways:
#'
#' - **Calibration.** The part of `y` explained by an intercept and the
#'   traits is averaged with the observed mean peer traits `ard / degrees`.
#'   Their numerator and denominator come from the same realized edges, as in
#'   the true peer average, so their noise largely cancels. Only the residual
#'   part of `y` is averaged with \eqn{D^{-1} \hat P}.
#' - **Covariance correction.** The first-order error in the remaining
#'   \eqn{D^{-1} \hat P} term is linearized in the edges, including the
#'   derivative of \eqn{1 / d_i} with respect to node \eqn{i}'s own edges,
#'   and its covariance with the instruments is subtracted from the moment
#'   equations.
#'
#' Both steps assume that `degrees` are the observed degrees, the row sums of
#' the same network that produced `ard`. Do not substitute other degrees:
#' - Fitted degrees \eqn{\hat P 1} make `ard / degrees` span the intercept,
#'   so the instruments are collinear and the estimator stops with an error.
#' - Expected degrees run, but the covariance correction then models the wrong
#'   error. In sparse simulations with a peer effect of 0.8, expected degrees
#'   left a bias of -0.1 to -0.16 with near-zero coverage, while observed degrees
#'   gave a bias below 0.01 and nominal coverage.
#'
#' @param ard An `n` by `p` matrix of ARD counts, including self-loops.
#' @param traits The `n` by `p` matrix of traits used to construct `ard`. Must
#'   not contain a constant column.
#' @param y A numeric vector of outcomes of length `n`.
#' @param degrees A numeric vector of `n` positive observed degrees, counting
#'   each self-loop once.
#' @param edges The edge distribution used for edge variances: `"bernoulli"`
#'   (the default) or `"poisson"`.
#' @param correction `"full"` (the default) for the measurement-error
#'   correction, or `"none"` for uncorrected 2SLS with the same regressors and
#'   instruments.
#'
#' @return An `ArdTsls` object, a list with elements `coefficients`, `vcov`
#'   (sandwich covariance), `residuals`, `n`, and `method`. The coefficient
#'   `peer_effect` is the endogenous peer effect. Coefficients named
#'   `latent_*` are on the latent-position controls `ard / mean(degrees)`.
#'   Use [stats::coef()], [stats::vcov()], and [stats::confint()] to extract
#'   results.
#' @seealso [ard_tsls()] for the estimator analyzed in the paper's main text.
#' @export
#' @examples
#' set.seed(1)
#' n <- 400
#' sim <- simulate_ard_data(
#'   n = n, k = 2, corr = 0.8,
#'   num_good_traits = 2, num_bad_traits = 0,
#'   expected_degree = 0.15 * n
#' )
#' A <- sim$A
#' Matrix::diag(A) <- 1 # self-loop convention
#' W <- sim$traits
#' degrees <- Matrix::rowSums(A)
#' ard <- as.matrix(A %*% W)
#'
#' X <- sim$s_pop$u %*% diag(sqrt(sim$s_pop$d) / sqrt(mean(sim$s_pop$d) / n))
#' rhs <- 0.5 + W %*% c(0.1, 0.1) + X %*% c(-1, 1) + rnorm(n, sd = 0.1)
#' y <- as.numeric(Matrix::solve(Matrix::Diagonal(n) - 0.4 * A / degrees, rhs))
#'
#' fit <- ard_tsls_corrected(ard, W, y, degrees)
#' fit
#' confint(fit, "peer_effect")
ard_tsls_corrected <- function(
  ard,
  traits,
  y,
  degrees,
  edges = c("bernoulli", "poisson"),
  correction = c("full", "none")
) {
  edges <- match.arg(edges)
  correction <- match.arg(correction)

  ard <- as_numeric_matrix(ard, "ard")
  traits <- as_numeric_matrix(traits, "traits")
  n <- nrow(traits)

  if (!identical(dim(ard), dim(traits))) {
    cli::cli_abort(
      "{.arg ard} and {.arg traits} must have the same number of rows and columns."
    )
  }
  if (!is.numeric(y) || length(y) != n || anyNA(y)) {
    cli::cli_abort(
      "{.arg y} must be a numeric vector of length {n} without {.code NA} entries."
    )
  }
  degrees <- as.numeric(degrees)
  if (length(degrees) != n || anyNA(degrees) || any(degrees <= 0)) {
    cli::cli_abort(
      "{.arg degrees} must be a vector of {n} positive observed degrees."
    )
  }
  y <- as.numeric(y)

  if (is.null(colnames(traits))) {
    colnames(traits) <- paste0("trait", seq_len(ncol(traits)))
  }

  frame <- corrected_frame(ard, degrees, traits, edges)
  X <- cbind(frame$controls, peer_effect = corrected_peer(frame, y))

  if (qr(X)$rank < ncol(X)) {
    cli::cli_abort(c(
      "The regressor matrix is rank deficient.",
      "i" = "Remove constant or collinear columns from {.arg traits}."
    ))
  }

  R <- frame$instruments
  if (qr(R)$rank < ncol(R)) {
    cli::cli_abort(c(
      "The instruments are collinear.",
      "i" = "This happens when {.arg degrees} are the row sums of the fitted mean network {.code ard %*% solve(M) %*% t(ard)}: then {.code ard / degrees} spans the intercept.",
      "i" = "Pass the observed degrees."
    ))
  }
  K <- corrected_latent_covariance(frame)

  fit <- if (correction == "none") {
    corrected_tsls(y, X, R, 0 * K)
  } else {
    # Pilot fit with only the latent-proxy columns corrected
    pilot <- corrected_tsls(y, X, R, K)
    mu <- as.numeric(X %*% pilot$coefficients)
    K[, ncol(K)] <- corrected_peer_covariance(frame, mu) +
      corrected_feedback_covariance(frame, mu, pilot$coefficients[ncol(X)])
    corrected_tsls(y, X, R, K)
  }

  names(fit$coefficients) <- colnames(X)
  dimnames(fit$vcov) <- list(colnames(X), colnames(X))

  structure(
    list(
      coefficients = fit$coefficients,
      vcov = fit$vcov,
      vcov_type = "sandwich",
      residuals = fit$residuals,
      n = n,
      method = if (correction == "full") "corrected" else "uncorrected"
    ),
    class = "ArdTsls"
  )
}

corrected_frame <- function(counts, degree, W, edges) {
  n <- nrow(W)
  p <- ncol(W)

  M <- crossprod(W, counts)
  M <- (M + t(M)) / 2
  if (min(eigen(M, symmetric = TRUE, only.values = TRUE)$values) <= 0) {
    cli::cli_abort(
      "The ARD Gram matrix {.code sym(t(traits) %*% ard)} is not positive definite.",
      call = NULL
    )
  }

  h <- counts %*% solve(M) # P-hat = h Q'
  mean_network <- pmax(tcrossprod(h, counts), 0)
  if (edges == "bernoulli") {
    mean_network <- pmin(mean_network, 1)
  }
  variance <- if (edges == "poisson") {
    mean_network
  } else {
    mean_network * (1 - mean_network)
  }

  scale <- mean(degree)
  basis <- cbind(1, W)
  latent <- counts / scale
  colnames(latent) <- paste0("latent_", colnames(W))

  list(
    n = n,
    p = p,
    counts = counts,
    degree = degree,
    W = W,
    h = h,
    mean_network = mean_network,
    variance = variance,
    mean_degree = rowSums(mean_network),
    scale = scale,
    basis_qr = qr(basis),
    controls = cbind(intercept = 1, W, latent),
    instruments = cbind(1, W, counts / scale, counts / degree),
    peer_traits = counts / degree
  )
}

# Calibrated ARD peer regressor S v = D^{-1} P-hat r_v + [1, Q/d] b_v
corrected_peer <- function(frame, v) {
  b <- qr.coef(frame$basis_qr, v)
  r <- as.numeric(qr.resid(frame$basis_qr, v))
  as.numeric(frame$h %*% crossprod(frame$counts, r)) /
    frame$degree +
    as.numeric(cbind(1, frame$peer_traits) %*% b)
}

# First-order covariance of the instruments with the latent-control errors.
# Rows are instruments; columns are regressors [1, W, Q/c, peer].
corrected_latent_covariance <- function(frame) {
  n <- frame$n
  p <- frame$p
  W <- frame$W
  v <- frame$variance
  c0 <- frame$scale
  d_bar <- frame$mean_degree
  ell <- 1 + 2 * p
  m <- 1 + 3 * p
  K <- matrix(0, m, ell + 1)
  latent <- (1 + p) + seq_len(p)
  K[latent, latent] <- crossprod(W, W * colSums(v)) / (n * c0^2)
  mean_peer_traits <- (frame$mean_network %*% W) / d_bar
  K[(1 + 2 * p) + seq_len(p), latent] <-
    (crossprod(W, W * as.numeric(crossprod(1 / d_bar, v))) -
      crossprod(mean_peer_traits / d_bar, v %*% W)) /
    (n * c0)
  K
}

# Edge-derivative weights for the peer-regressor error at a mean outcome mu
corrected_peer_weights <- function(frame, mu) {
  r <- as.numeric(qr.resid(frame$basis_qr, mu))
  Hm <- tcrossprod(frame$h, frame$W)
  rho <- r - as.numeric(crossprod(Hm, r))
  hm_diag <- diag(Hm)
  gamma <- -matrix(rho, frame$n, frame$n, byrow = TRUE) +
    Hm * rho +
    outer(hm_diag, rho)
  diag(gamma) <- -rho + rho * hm_diag
  frame$variance * gamma / frame$mean_degree
}

# First-order covariance of the instruments with the peer-regressor error
corrected_peer_covariance <- function(frame, mu) {
  Wt <- corrected_peer_weights(frame, mu)
  p <- frame$p
  n <- frame$n
  out <- numeric(1 + 3 * p)
  out[(1 + p) + seq_len(p)] <- colSums(Wt %*% frame$W) / (n * frame$scale)
  out[(1 + 2 * p) + seq_len(p)] <- colSums(
    (Wt %*% frame$W - rowSums(Wt) * frame$peer_traits) / frame$mean_degree
  ) /
    n
  out
}

# Outcome-feedback covariance for the peer column:
#   K_fb = -(beta / n) R' D-bar^{-1} (I - Hm) psi,
#   psi_k = sum_j v_kj (mu_k - (S mu)_j) / d-bar_j,
# evaluated at a pilot mean mu and pilot peer effect beta
corrected_feedback_covariance <- function(frame, mu, beta_GY) {
  d_bar <- frame$mean_degree
  v <- frame$variance
  peer_mean <- corrected_peer(frame, mu)
  psi <- mu *
    as.numeric(v %*% (1 / d_bar)) -
    as.numeric(v %*% (peer_mean / d_bar))
  projected <- psi - as.numeric(frame$h %*% crossprod(frame$W, psi))
  -beta_GY *
    as.numeric(crossprod(frame$instruments, projected / d_bar)) /
    frame$n
}

# Corrected-moment 2SLS: solve H' Gamma^{-1} (g - H b) = 0 with
# H = R'X/n - K, and a sandwich covariance from centered R_i u_i
corrected_tsls <- function(Y, X, R, K, call = parent.frame()) {
  n <- length(Y)
  gram <- crossprod(R) / n
  H <- crossprod(R, X) / n - K
  g <- as.numeric(crossprod(R, Y)) / n
  weighted <- solve_or_abort(
    gram,
    H,
    "The instrument Gram matrix is numerically singular.",
    call = call
  )
  bread <- solve_or_abort(
    crossprod(H, weighted),
    message = "The corrected 2SLS system is numerically singular, so the coefficients are not identified in this sample.",
    hints = c(
      "i" = "This is most common in small or sparse networks, where the covariance correction can cancel most of the instrument signal."
    ),
    call = call
  )
  b <- as.numeric(bread %*% crossprod(weighted, g))
  u <- as.numeric(Y - X %*% b)
  psi <- R * u
  psi <- sweep(psi, 2, colMeans(psi))
  map <- bread %*% t(weighted)
  covariance <- map %*% (crossprod(psi) / n^2) %*% t(map)
  covariance <- (covariance + t(covariance)) / 2
  list(coefficients = b, vcov = covariance, residuals = u)
}
