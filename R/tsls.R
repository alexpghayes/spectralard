#' ARD-based two-stage least squares for peer effects
#'
#' Estimates the linear-in-means model without contextual peer effects,
#' \deqn{y_i = \beta_0 + W_i \beta_W + x_i^\top \beta_X + \beta_{gy} G_{i\cdot} y + \epsilon_i,}
#' where \eqn{G = D^{-1} A} averages over neighbors, using only ARD, observed
#' degrees, traits, and outcomes.
#'
#' The unknown averaging operator is replaced by
#' \eqn{\tilde G = D^{-1} \tilde P}, where \eqn{\tilde P} is the estimated
#' edge-probability matrix (see [edge_probabilities()]) and \eqn{D} holds the
#' observed degrees. With \eqn{\tilde X} the estimated latent positions, the
#' regressor and instrument matrices are
#' \deqn{\tilde Z = [1, W, \tilde X, \tilde G y], \qquad
#'   \tilde H = [1, W, \tilde G W, \tilde X, \tilde G \tilde X, \tilde G^2 W,
#'   \tilde G^2 \tilde X, \tilde G^3 W],}
#' and the estimator is
#' \eqn{\tilde\theta = (\tilde Z^\top P_H \tilde Z)^{-1} \tilde Z^\top P_H y},
#' with \eqn{P_H} the orthogonal projection onto the column space of
#' \eqn{\tilde H}. Redundant instrument columns are allowed.
#'
#' By default, standard errors are heteroskedasticity-robust. With
#' \eqn{\hat Z = P_H \tilde Z} and residuals
#' \eqn{\hat\epsilon = y - \tilde Z \tilde\theta}, the HC0 covariance is
#' \deqn{(\hat Z^\top \hat Z)^{-1} \hat Z^\top \mathrm{diag}(\hat\epsilon^2)
#'   \hat Z (\hat Z^\top \hat Z)^{-1},}
#' and HC1 multiplies it by \eqn{n / (n - q)}, where \eqn{q} is the number of
#' coefficients. `vcov_type = "classical"` instead uses the homoskedastic
#' formula from the paper, \eqn{\hat\sigma^2 (\tilde Z^\top \tilde Z)^{-1}}
#' with \eqn{\hat\sigma^2 = n^{-1} \|\hat\epsilon\|^2}. Only the
#' peer effect, intercept, and trait coefficients have a direct
#' interpretation: the latent-position coefficients are identified only up to
#' the rotation of \eqn{\tilde X}.
#'
#' \eqn{\tilde G} is never formed. Each product \eqn{\tilde G M} is computed
#' as \eqn{D^{-1} \tilde U \tilde\Sigma \tilde U^\top M}, so memory and time
#' are linear in `n`.
#'
#' @param object A `SpectralArdEstimate` object from [estimate_spectrum()].
#' @param y A numeric vector of outcomes of length `n`.
#' @param traits The `n` by `p` matrix of node-level traits entering the
#'   outcome model, usually the traits used to construct the ARD. Must not
#'   contain a constant column, since the intercept is included separately.
#' @param degrees A numeric vector of the observed degrees, of length `n`.
#'   All degrees must be positive.
#' @param vcov_type The covariance estimator: `"HC1"` (the default) or
#'   `"HC0"` for heteroskedasticity-robust standard errors, or `"classical"`
#'   for the homoskedastic formula from the paper.
#'
#' @return An `ArdTsls` object, a list with elements
#'   - `coefficients`: named vector of estimates. `peer_effect` is the
#'     endogenous peer coefficient \eqn{\beta_{gy}}.
#'   - `vcov`: the estimated covariance matrix, of the type given by
#'     `vcov_type`.
#'   - `vcov_type`: the covariance estimator used.
#'   - `sigma2`: the residual variance estimate \eqn{\hat\sigma^2}.
#'   - `residuals`, `n`.
#'
#'   Use [stats::coef()], [stats::vcov()], and [stats::confint()] to extract
#'   results.
#' @seealso [ard_tsls_corrected()] for a variant that corrects the moment
#'   equations for measurement error in the ARD-based regressors.
#' @export
#' @examples
#' set.seed(1)
#' n <- 1000
#' sim <- simulate_ard_data(
#'   n = n, k = 2, corr = 0.8,
#'   num_good_traits = 3, num_bad_traits = 0,
#'   expected_degree = 0.15 * n
#' )
#' A <- sim$A
#' W <- sim$traits
#' degrees <- Matrix::rowSums(A)
#' G <- A / degrees
#'
#' # Simulate outcomes with a peer effect of 0.4
#' X <- sim$s_pop$u %*% diag(sqrt(sim$s_pop$d) / sqrt(mean(sim$s_pop$d) / n))
#' rhs <- 1 + W %*% c(0.5, -0.5, 0.2) + X %*% c(0.5, -0.5) + rnorm(n, sd = 0.5)
#' y <- as.numeric(Matrix::solve(Matrix::Diagonal(n) - 0.4 * G, rhs))
#'
#' estimate <- estimate_spectrum(sim$ard, W, khat = 2)
#' fit <- ard_tsls(estimate, y, W, degrees)
#' fit
#' confint(fit, "peer_effect")
ard_tsls <- function(
  object,
  y,
  traits,
  degrees,
  vcov_type = c("HC1", "HC0", "classical")
) {
  check_estimate(object)
  vcov_type <- match.arg(vcov_type)

  U <- object$Utilde
  n <- nrow(U)

  traits <- as_numeric_matrix(traits, "traits")

  if (!is.numeric(y) || length(y) != n || anyNA(y)) {
    cli::cli_abort(
      "{.arg y} must be a numeric vector of length {n} without {.code NA} entries."
    )
  }
  if (nrow(traits) != n) {
    cli::cli_abort("{.arg traits} must have {n} rows.")
  }
  degrees <- as.numeric(degrees)
  if (length(degrees) != n || anyNA(degrees) || any(degrees <= 0)) {
    cli::cli_abort(
      "{.arg degrees} must be a vector of {n} positive observed degrees."
    )
  }

  y <- as.numeric(y)
  US <- U %*% object$Sigmatilde
  Gtilde <- function(M) (US %*% crossprod(U, M)) / degrees

  Xtilde <- latent_positions(object)

  if (is.null(colnames(traits))) {
    colnames(traits) <- paste0("trait", seq_len(ncol(traits)))
  }
  colnames(Xtilde) <- paste0("latent", seq_len(ncol(Xtilde)))

  Gy <- Gtilde(y)
  GW <- Gtilde(traits)
  GX <- Gtilde(Xtilde)
  G2W <- Gtilde(GW)

  Z <- cbind(intercept = 1, traits, Xtilde, peer_effect = as.numeric(Gy))
  H <- cbind(1, traits, GW, Xtilde, GX, G2W, Gtilde(GX), Gtilde(G2W))

  if (qr(Z)$rank < ncol(Z)) {
    cli::cli_abort(c(
      "The regressor matrix {.code [1, W, Xtilde, Gtilde y]} is rank deficient.",
      "i" = "Remove constant or collinear columns from {.arg traits}."
    ))
  }

  # P_H Z via a rank-revealing QR, so redundant instruments are allowed
  qr_H <- qr(H)
  Q_H <- qr.Q(qr_H)[, seq_len(qr_H$rank), drop = FALSE]
  PZ <- Q_H %*% crossprod(Q_H, Z)

  if (qr(PZ)$rank < ncol(Z)) {
    cli::cli_abort(
      "The instruments do not identify all coefficients: {.code t(Z) %*% P_H %*% Z} is singular."
    )
  }

  theta <- as.numeric(solve(crossprod(PZ, Z), crossprod(PZ, y)))
  names(theta) <- colnames(Z)

  residuals <- as.numeric(y - Z %*% theta)
  sigma2 <- sum(residuals^2) / n

  if (vcov_type == "classical") {
    V <- sigma2 * solve(crossprod(Z))
  } else {
    bread <- solve(crossprod(PZ))
    V <- bread %*% crossprod(PZ * residuals) %*% bread
    if (vcov_type == "HC1") {
      V <- V * n / (n - ncol(Z))
    }
    V <- (V + t(V)) / 2
  }
  dimnames(V) <- list(colnames(Z), colnames(Z))

  structure(
    list(
      coefficients = theta,
      vcov = V,
      vcov_type = vcov_type,
      sigma2 = sigma2,
      residuals = residuals,
      n = n,
      method = "baseline"
    ),
    class = "ArdTsls"
  )
}

#' @export
print.ArdTsls <- function(x, ...) {
  se <- sqrt(x$vcov["peer_effect", "peer_effect"])
  est <- x$coefficients[["peer_effect"]]
  ci <- est + c(-1, 1) * stats::qnorm(0.975) * se
  cli::cli_h1("ARD-based 2SLS (linear-in-means)")
  cli::cli_bullets(c(
    "i" = "Estimator: {x$method}",
    "i" = "Nodes: {.val {x$n}}",
    "i" = "Standard errors: {x$vcov_type}",
    "i" = "Peer effect: {.val {signif(est, 4)}} (SE {.val {signif(se, 3)}})",
    "i" = "95% CI: [{.val {signif(ci[1], 4)}}, {.val {signif(ci[2], 4)}}]"
  ))
  invisible(x)
}

#' @export
coef.ArdTsls <- function(object, ...) {
  object$coefficients
}

#' @export
vcov.ArdTsls <- function(object, ...) {
  object$vcov
}

#' @export
confint.ArdTsls <- function(object, parm, level = 0.95, ...) {
  est <- object$coefficients
  if (missing(parm)) {
    parm <- names(est)
  }
  se <- sqrt(diag(object$vcov))[parm]
  z <- stats::qnorm(1 - (1 - level) / 2)
  out <- cbind(est[parm] - z * se, est[parm] + z * se)
  pct <- paste(format(100 * c(1 - level, 1 + level) / 2, trim = TRUE), "%")
  dimnames(out) <- list(parm, pct)
  out
}
