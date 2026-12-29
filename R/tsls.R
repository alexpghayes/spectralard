#' ARD-based two-stage least squares (TSLS) for peer effects
#'
#' By default, estimates the linear-in-means model without contextual effects,
#' \deqn{y_i = \beta_0 + W_i \beta_W + x_i^\top \beta_X + \beta_{gy} G_{i\cdot} y + \epsilon_i,}
#' where \eqn{G = D^{-1} A} averages over neighbors, using only ARD, degrees,
#' traits, and outcomes. With observed degrees, nodes with no neighbors
#' have zero peer averages and remain in the regression. The inverse degree
#' is defined as zero at these nodes.
#'
#' The unknown averaging operator is replaced by
#' \eqn{\tilde G = \tilde D^{-1} \tilde P}, where \eqn{\tilde P} is the
#' estimated edge-probability matrix (see [edge_probabilities()]). With
#' `normalization = "observed"`, \eqn{\tilde D} holds the observed degrees, as
#' in the paper. With `normalization = "fitted"`, it holds the fitted degrees
#' \eqn{\tilde P 1} (see [estimate_degrees()]), so that the rows of
#' \eqn{\tilde G} sum to one. With \eqn{\tilde X} the estimated latent
#' positions, the
#' regressor and instrument matrices are
#' \deqn{\tilde Z = [1, W, \tilde X, \tilde G y], \qquad
#'   \tilde H = [1, W, \tilde G W, \tilde X, \tilde G \tilde X, \tilde G^2 W,
#'   \tilde G^2 \tilde X, \tilde G^3 W],}
#' and the estimator is
#' \eqn{\tilde\theta = (\tilde Z^\top P_H \tilde Z)^{-1} \tilde Z^\top P_H y},
#' with \eqn{P_H} the orthogonal projection onto the column space of
#' \eqn{\tilde H}. Redundant instrument columns are allowed.
#'
#' @section Matching degrees to the edge probabilities:
#' The operator \eqn{\tilde D^{-1} \tilde P} should pair a smooth numerator
#' with a smooth denominator. The true peer average
#' \eqn{(A y)_i / d_i} pairs a noisy numerator with a noisy denominator, and
#' because both come from node \eqn{i}'s realized edges, much of their noise
#' cancels in the ratio. Dividing the smooth \eqn{(\tilde P y)_i} by the
#' observed degree \eqn{d_i} breaks that pairing: the regressor becomes
#' \deqn{\frac{(\tilde P y)_i}{d_i} =
#'   \frac{(\tilde P y)_i}{\bar d_i} \cdot \frac{\bar d_i}{d_i},}
#' where \eqn{\bar d_i} is node \eqn{i}'s expected degree. The factor
#' \eqn{\bar d_i / d_i} is measurement error with no counterpart in the true
#' peer average. Every instrument (\eqn{\tilde G W}, \eqn{\tilde G \tilde X},
#' and so on) carries the same \eqn{1 / d_i} factor, so the instruments are
#' correlated with that error and 2SLS cannot remove it. The estimated peer
#' effect is then pulled towards zero.
#'
#' This bias does not come from estimating \eqn{P}: it appears even when
#' \eqn{\tilde P} is the true expected adjacency matrix, and it shrinks only
#' slowly as the network grows. In simulations with the true \eqn{P},
#' dividing by observed degrees pulled a peer effect of 0.8 to between 0.02
#' and 0.08 at every sample size tried, while dividing by expected degrees gave
#' essentially unbiased estimates. With estimated \eqn{\tilde P},
#' `normalization = "fitted"` removes most of this bias in sparse networks,
#' though confidence intervals can still undercover. Other sources of error,
#' such as imperfect latent controls, remain.
#'
#' [ard_tsls_calibrated()] fits the calibrated specification with a chosen
#' network rank, optionally correcting both moment blocks.
#' [ard_tsls_corrected()] calibrates the peer average using observed degrees
#' and corrects the latent controls. Its joint estimators also correct the peer
#' column. Debiased joint TSLS accounts for noise in mean peer traits and
#' uses observed outcomes for the peer correction in a single TSLS fit.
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
#'   Use finite, nonnegative degrees. Required when
#'   `normalization = "observed"` and ignored otherwise.
#' @param normalization How to normalize \eqn{\tilde P} into an averaging
#'   operator: `"observed"` (the default, as in the paper) divides by the
#'   observed degrees, and `"fitted"` divides by the fitted degrees
#'   \eqn{\tilde P 1}, which must all be positive.
#' @param vcov_type The covariance estimator: `"HC1"` (the default) or
#'   `"HC0"` for heteroskedasticity-robust standard errors, or `"classical"`
#'   for the homoskedastic formula from the paper.
#' @param contextual Optional numeric vector or matrix of additional node
#'   characteristics, one row per node. Supply these separately from
#'   `traits`. Both own values and their estimated peer averages enter the
#'   regressors and instruments. The higher-order instruments still use the
#'   original `traits` and latent positions. Peer averages use the same
#'   normalization as the outcome. The coefficient names have prefixes
#'   `own_` and `peer_`. Each contextual average needs independent
#'   variation after controlling for the other regressors.
#'
#' @return An `ArdTsls` object, a list with elements
#'   - `coefficients`: named vector of estimates. `peer_effect` is the
#'     endogenous peer coefficient \eqn{\beta_{gy}}.
#'   - `vcov`: the estimated covariance matrix, of the type given by
#'     `vcov_type`.
#'   - `vcov_type`: the covariance estimator used.
#'   - `normalization`: the degrees used to normalize \eqn{\tilde P}.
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
#' G <- A / replace(degrees, degrees == 0, Inf)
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
#'
#' # Normalize by fitted rather than observed degrees
#' ard_tsls(estimate, y, W, normalization = "fitted")
ard_tsls <- function(
  object,
  y,
  traits,
  degrees = NULL,
  normalization = c("observed", "fitted"),
  vcov_type = c("HC1", "HC0", "classical"),
  contextual = NULL
) {
  check_estimate(object)
  normalization <- match.arg(normalization)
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

  y <- as.numeric(y)
  US <- U %*% object$Sigmatilde

  if (normalization == "observed") {
    if (is.null(degrees)) {
      cli::cli_abort(
        "{.arg degrees} is required when {.code normalization = \"observed\"}."
      )
    }
    degrees <- observed_degrees(degrees, n)
    # An isolate neither contributes to nor receives a peer average.
    U[degrees == 0, ] <- 0
    US[degrees == 0, ] <- 0
    degrees <- degree_divisor(degrees)
  } else {
    degrees <- as.numeric(US %*% colSums(U))
    if (any(degrees <= 0)) {
      cli::cli_abort(c(
        "{sum(degrees <= 0)} fitted degree{?s} {?is/are} not positive.",
        "i" = "Use {.code normalization = \"observed\"} with observed degrees."
      ))
    }
  }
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

  controls <- traits
  if (!is.null(contextual)) {
    if (is.numeric(contextual) && is.null(dim(contextual))) {
      contextual <- matrix(contextual, ncol = 1L)
    }
    own <- as_numeric_matrix(contextual, "contextual")
    if (nrow(own) != n || !ncol(own)) {
      cli::cli_abort(
        "{.arg contextual} must have {n} rows and at least one column."
      )
    }
    labels <- colnames(own)
    if (is.null(labels)) {
      labels <- paste0("context", seq_len(ncol(own)))
    }
    peer <- Gtilde(own)
    colnames(own) <- paste0("own_", labels)
    colnames(peer) <- paste0("peer_", labels)
    controls <- cbind(traits, own, peer)
    if (
      anyNA(labels) ||
        any(!nzchar(labels)) ||
        anyDuplicated(c(
          "intercept",
          colnames(controls),
          colnames(Xtilde),
          "peer_effect"
        ))
    ) {
      cli::cli_abort(
        "Choose unique, nonempty trait and contextual names that avoid coefficient name conflicts."
      )
    }
  }

  Z <- cbind(intercept = 1, controls, Xtilde, peer_effect = as.numeric(Gy))
  H <- cbind(1, controls, GW, Xtilde, GX, G2W, Gtilde(GX), Gtilde(G2W))

  if (qr(Z)$rank < ncol(Z)) {
    cli::cli_abort(c(
      "The regressor matrix is rank deficient.",
      "i" = "Check {.arg traits} and any contextual effects for constant or collinear columns."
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

  theta <- as.numeric(solve_or_abort(
    crossprod(PZ, Z),
    crossprod(PZ, y),
    "The 2SLS system is numerically singular, so the coefficients are not identified in this sample.",
    c(
      "i" = "The instruments barely move the peer average {.code Gtilde y} beyond the other regressors.",
      "i" = "This is most common in small or sparse networks. Fewer latent dimensions ({.arg khat}) or more informative traits can help."
    ),
    call = environment()
  ))
  names(theta) <- colnames(Z)

  residuals <- as.numeric(y - Z %*% theta)
  sigma2 <- sum(residuals^2) / n

  if (vcov_type == "classical") {
    V <- sigma2 *
      solve_or_abort(
        crossprod(Z),
        message = "The regressor matrix is numerically singular.",
        call = environment()
      )
  } else {
    bread <- solve_or_abort(
      crossprod(PZ),
      message = "The projected regressor matrix is numerically singular.",
      call = environment()
    )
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
      normalization = normalization,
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
  estimator <- switch(
    x$method,
    baseline = "TSLS",
    calibrated = "Calibrated TSLS",
    pilot = "Latent-corrected TSLS",
    full = "Jointly corrected TSLS",
    debiased = "Debiased joint TSLS",
    x$method
  )
  cli::cli_h1("ARD-based TSLS (linear-in-means)")
  cli::cli_bullets(c(
    "i" = "Estimator: {estimator}",
    "i" = "Nodes: {.val {x$n}}",
    "i" = "Standard errors: {x$vcov_type}",
    "i" = if (!is.null(x$normalization)) "Degrees: {x$normalization}",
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

# solve(), with an informative error instead of base R's "computationally
# singular" message
solve_or_abort <- function(a, b, message, hints = character(), call) {
  tryCatch(
    if (missing(b)) solve(a) else solve(a, b),
    error = function(e) {
      rcond_text <- format(signif(rcond(a), 2))
      cli::cli_abort(
        c(message, hints, "i" = "Reciprocal condition number: {rcond_text}."),
        call = call
      )
    }
  )
}


observed_degrees <- function(degrees, n, call = parent.frame()) {
  if (
    !is.numeric(degrees) ||
      length(degrees) != n ||
      any(!is.finite(degrees)) ||
      any(degrees < 0)
  ) {
    cli::cli_abort(
      "{.arg degrees} must be a vector of {n} finite, nonnegative observed degrees.",
      call = call
    )
  }
  if (!any(degrees > 0)) {
    cli::cli_abort(
      "The peer effect is unidentified when every degree is zero.",
      call = call
    )
  }
  as.numeric(degrees)
}

# Use only as a divisor. Keep zeros in the original degrees and their mean.
degree_divisor <- function(d) replace(d, d == 0, Inf)
