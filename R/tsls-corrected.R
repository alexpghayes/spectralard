#' Covariance-corrected TSLS for peer effects
#'
#' These estimators calibrate the peer average and correct the two-stage least
#' squares (TSLS) moments for measurement error in the latent controls. The
#' joint estimators also correct the peer column. Use [ard_tsls_calibrated()]
#' to fit calibrated TSLS with or without both corrections at a specified
#' rank. The theoretical justification of the corrections remains open.
#'
#' All variants assume that the number of traits equals the rank of the
#' network model (`p = k`), that ARD counts and degrees include any
#' self-loops (each counted once), and that
#' \eqn{\mathrm{sym}(W^\top Y)} is positive definite. They estimate the mean
#' network directly as
#' \eqn{\hat P = Y M^{-1} Y^\top} with \eqn{M = (W^\top Y + Y^\top W) / 2}.
#'
#' The controls are an intercept, the traits, and the latent-position proxies
#' `ard / mean(degrees)`. The instruments are the controls and the observed
#' mean peer traits `ard / degrees`.
#'
#' - **Latent-corrected TSLS** (`correction = "pilot"`, the default) subtracts
#'   the estimated covariance between instrument errors and latent-control
#'   errors from the latent columns of the instrument-regressor cross-product.
#'   This requires one TSLS fit.
#' - **Jointly corrected TSLS** (`correction = "full"`) first fits
#'   latent-corrected TSLS. Holding its fitted outcomes fixed, it estimates
#'   the covariance between instrument errors and the error in the peer
#'   average. It subtracts this covariance from the peer column, keeps the
#'   latent-control correction, and refits once.
#' - **Debiased joint TSLS** (`correction = "debiased"`, experimental) uses
#'   one TSLS fit for Bernoulli networks. It adds the estimated variance of
#'   mean peer traits to the covariance between peer-trait instruments and
#'   latent controls. It evaluates the peer covariance at the observed
#'   outcomes `y`, so both corrections are available before fitting TSLS.
#'
#' Covariances are computed by linearizing the errors in the conditionally
#' independent edges. Clipping applies only when estimating the corrections.
#' The calibrated peer regressor uses the original reconstruction and
#' observed degrees. We compute sandwich standard errors from the centered
#' moment contributions.
#'
#' The computation forms several dense `n` by `n` matrices, so memory grows
#' with \eqn{n^2}.
#'
#' @section Matching degrees to the edge probabilities:
#' All variants regress `y` on an intercept and the traits. They average
#' the fitted part exactly using the observed mean peer traits `ard / degrees`.
#' Only the residuals are averaged with \eqn{D^{-1} \hat P}. This calibration
#' takes place before either covariance correction.
#'
#' Supply the observed degrees from the same network that produced `ard`.
#' Nodes with zero observed degree must have zero ARD counts. They remain
#' in the regression and calibration. All their peer averages are zero,
#' including the average of the intercept. A row with zero fitted edge
#' mass contributes zero to the edge covariance corrections.
#'
#' When all fitted degrees are positive, using \eqn{\hat P 1} as the divisor
#' makes the mean peer traits span the intercept, so the instruments are
#' collinear. Using expected degrees would invalidate the
#' calibration and the covariance calculations.
#'
#' @param ard An `n` by `p` matrix of ARD counts, including self-loops.
#' @param traits The `n` by `p` matrix of traits used to construct `ard`. Must
#'   not contain a constant column.
#' @param y A numeric vector of outcomes of length `n`.
#' @param degrees A numeric vector of `n` finite, nonnegative observed degrees,
#'   counting each self-loop once. At least one degree must be positive.
#' @param edges The edge distribution used for edge variances: `"bernoulli"`
#'   (the default) or `"poisson"`.
#' @param clip Logical. With the default `TRUE`, replace negative reconstructed
#'   entries by zero. For Bernoulli edges, also cap entries at one. Use these
#'   values for fitted degrees, fitted peer traits and edge variances in the
#'   moment corrections. Set `FALSE` to use raw entries, which can produce
#'   negative variances and negative or nearly zero fitted degrees. This can
#'   destabilize the fit. The calibrated peer regressor is unchanged.
#' @param clip_peer Logical. Defaults to `clip`. Override it to change only the
#'   peer-outcome correction. For example, `clip = FALSE, clip_peer = TRUE`
#'   removes clipping only from the latent-control correction. Ignored when
#'   the peer outcome is uncorrected.
#' @param correction Use `"pilot"` (the default) for latent-corrected TSLS
#'   or `"full"` for jointly corrected TSLS. For Bernoulli networks,
#'   `"debiased"` fits debiased joint TSLS.
#'
#' @return An `ArdTsls` object, a list with elements `coefficients`, `vcov`
#'   (sandwich covariance), `vcov_type`, `residuals`, `n`, and `method`
#'   (`"pilot"`, `"full"`, or `"debiased"`). The coefficient
#'   `peer_effect` is the endogenous peer effect. Coefficients named
#'   `latent_*` are on the latent-position controls `ard / mean(degrees)`.
#'   Use [stats::coef()], [stats::vcov()], and [stats::confint()] to extract
#'   results.
#' @seealso [ard_tsls()] for TSLS without peer calibration.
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
#' G <- A / replace(degrees, degrees == 0, Inf)
#' y <- as.numeric(Matrix::solve(Matrix::Diagonal(n) - 0.4 * G, rhs))
#'
#' latent <- ard_tsls_corrected(ard, W, y, degrees)
#' joint <- ard_tsls_corrected(ard, W, y, degrees, correction = "full")
#' confint(latent, "peer_effect")
#' confint(joint, "peer_effect")
#' debiased <- ard_tsls_corrected(ard, W, y, degrees, correction = "debiased")
#' confint(debiased, "peer_effect")
ard_tsls_corrected <- function(
  ard,
  traits,
  y,
  degrees,
  edges = c("bernoulli", "poisson"),
  correction = c("pilot", "full", "debiased"),
  clip = TRUE,
  clip_peer = clip
) {
  check_tsls_flag(clip, "clip")
  check_tsls_flag(clip_peer, "clip_peer")
  edges <- match.arg(edges)
  correction <- match.arg(correction)
  debiased <- correction == "debiased"
  if (debiased && edges != "bernoulli") {
    cli::cli_abort(
      'Debiased joint TSLS requires {.code edges = "bernoulli"}.'
    )
  }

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
  degrees <- observed_degrees(degrees, n)
  if (any(ard[degrees == 0, , drop = FALSE] != 0)) {
    cli::cli_abort(
      "Every row of {.arg ard} with zero observed degree must be zero."
    )
  }
  y <- as.numeric(y)

  if (is.null(colnames(traits))) {
    colnames(traits) <- paste0("trait", seq_len(ncol(traits)))
  }

  frame <- corrected_frame(ard, degrees, traits, edges, clip)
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
  K <- corrected_latent_covariance(frame, debiased = debiased)

  if (correction != "pilot" && clip_peer != clip) {
    P <- tcrossprod(frame$h, frame$counts)
    peer_edges <- correction_edges(P, edges, clip_peer)
    frame[names(peer_edges)] <- peer_edges
  }
  if (debiased) {
    K[, ncol(K)] <- corrected_peer_covariance(frame, y)
  } else if (correction == "full") {
    pilot <- corrected_tsls(y, X, R, K)
    mu <- as.numeric(X %*% pilot$coefficients)
    K[, ncol(K)] <- corrected_peer_covariance(frame, mu)
  }
  fit <- corrected_tsls(y, X, R, K)

  names(fit$coefficients) <- colnames(X)
  dimnames(fit$vcov) <- list(colnames(X), colnames(X))

  structure(
    list(
      coefficients = fit$coefficients,
      vcov = fit$vcov,
      vcov_type = "sandwich",
      residuals = fit$residuals,
      n = n,
      method = correction
    ),
    class = "ArdTsls"
  )
}

corrected_frame <- function(counts, degree, W, edges, clip = TRUE) {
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
  moments <- correction_edges(tcrossprod(h, counts), edges, clip)

  scale <- mean(degree)
  peer_traits <- counts / degree_divisor(degree)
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
    mean_network = moments$mean_network,
    variance = moments$variance,
    mean_degree = moments$mean_degree,
    scale = scale,
    basis_qr = qr(basis),
    controls = cbind(intercept = 1, W, latent),
    instruments = cbind(1, W, latent, peer_traits),
    peer_traits = peer_traits
  )
}

# Calibrate the intercept via G 1 = 1{degree > 0}.
corrected_peer <- function(frame, v) {
  b <- qr.coef(frame$basis_qr, v)
  r <- as.numeric(qr.resid(frame$basis_qr, v))
  as.numeric(frame$h %*% crossprod(frame$counts, r)) /
    degree_divisor(frame$degree) +
    as.numeric(cbind(frame$degree > 0, frame$peer_traits) %*% b)
}

# The square model uses the identity basis for the ARD controls.
corrected_latent_covariance <- function(frame, debiased = FALSE) {
  K <- latent_correction(frame$W, diag(frame$p), frame$scale, frame, debiased)
  cbind(K, 0)
}

corrected_peer_covariance <- function(frame, outcomes) {
  map <- peer_correction_map(
    frame$W,
    diag(frame$p),
    frame$scale,
    frame$peer_traits,
    frame$basis_qr,
    frame$h,
    frame$W,
    frame
  )
  as.numeric(map %*% outcomes)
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
