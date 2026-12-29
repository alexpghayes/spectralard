#' Calibrated TSLS for peer effects
#'
#' Fit the linear-in-means model using observed peer traits as instruments.
#' Optionally subtract the two estimated measurement-error cross-products
#' before fitting. The same survey can be used for several outcomes.
#'
#' The controls are an intercept, own traits and the ARD counts projected
#' onto the leading `khat` right singular vectors and divided by the mean
#' observed degree. The instruments add the observed mean peer traits.
#' Calibration averages the fitted part of each outcome regression on the
#' intercept and traits exactly. It averages the residuals using the
#' reconstructed network and observed degrees. Isolates have zero peer means.
#'
#' With `corrected = TRUE`, the latent-control correction uses fitted peer
#' traits and adjusts for their estimation variance. The peer-outcome
#' correction uses observed peer traits and outcomes. Both use fitted
#' degrees and Bernoulli edge variances. They require quadratic memory in
#' the number of nodes. With `corrected = FALSE`, neither correction is
#' computed and the clipping options have no effect.
#'
#' @inheritParams ard_tsls_corrected
#' @param clip Logical. With the default `TRUE`, bound the reconstructed edge
#'   probabilities to `[0, 1]` when computing fitted degrees, fitted peer
#'   traits and Bernoulli variances for the moment corrections. Set `FALSE`
#'   to use raw entries, which can yield negative variances and negative
#'   or nearly zero fitted degrees. This can destabilize the fit. The
#'   calibrated peer regressor and spectral projection are unchanged.
#' @param y Numeric outcome vector of length `n` or a numeric matrix with
#'   one outcome per column. Matrix columns share a network reconstruction
#'   and are fitted separately.
#' @param khat Network rank passed to [estimate_spectrum()]. Defaults to
#'   the number of traits. A smaller rank retains all peer-trait instruments.
#' @param corrected Logical. Apply both moment corrections? Defaults to
#'   `FALSE`.
#' @return An `ArdTsls` fit for a vector, or a list of such fits in column
#'   order for a matrix. Each fit contains `coefficients`, `vcov` (centered
#'   sandwich), `vcov_type`, `residuals`, `n` and `method` (`"calibrated"`
#'   or `"debiased"`). The coefficient `peer_effect` is the peer effect.
#'   The latent coefficients refer to the projected counts described above.
#' @seealso [ard_tsls_corrected()] for the square, direct-inversion variants.
#' @export
#' @examples
#' set.seed(42)
#' sim <- simulate_ard_data(300, 2, 0.8, 3, 0, expected_degree = 45)
#' d <- Matrix::rowSums(sim$A)
#' y <- rnorm(300)
#' fit <- ard_tsls_calibrated(sim$ard, sim$traits, y, d, khat = 2,
#'                            corrected = TRUE)
#' confint(fit, "peer_effect")
ard_tsls_calibrated <- function(
  ard,
  traits,
  y,
  degrees,
  khat = NULL,
  corrected = FALSE,
  clip = TRUE,
  clip_peer = clip
) {
  check_tsls_flag(corrected, "corrected")
  check_tsls_flag(clip, "clip")
  check_tsls_flag(clip_peer, "clip_peer")
  ard <- as_numeric_matrix(ard, "ard")
  traits <- as_numeric_matrix(traits, "traits")
  n <- nrow(traits)
  degrees <- observed_degrees(degrees, n)
  if (!identical(dim(ard), dim(traits))) {
    cli::cli_abort(
      "{.arg ard} and {.arg traits} must have the same dimensions."
    )
  }
  if (any(ard[degrees == 0, , drop = FALSE] != 0)) {
    cli::cli_abort(
      "Every row of {.arg ard} with zero observed degree must be zero."
    )
  }
  single <- is.null(dim(y))
  if (single) {
    y <- matrix(y, ncol = 1L)
  }
  y <- as_numeric_matrix(y, "y")
  if (nrow(y) != n || ncol(y) == 0L) {
    cli::cli_abort(
      "Supply at least one outcome with {n} observations in {.arg y}."
    )
  }
  if (is.null(colnames(traits))) {
    colnames(traits) <- paste0("trait", seq_len(ncol(traits)))
  }
  frame <- calibrated_frame(
    ard,
    traits,
    degrees,
    khat,
    corrected,
    clip,
    clip_peer
  )
  fits <- calibrated_fits(frame, y, corrected)
  if (single) {
    return(fits[[1L]])
  }
  names(fits) <- colnames(y)
  fits
}

check_tsls_flag <- function(x, arg, call = parent.frame()) {
  if (!is.logical(x) || length(x) != 1L || is.na(x)) {
    cli::cli_abort(
      "{.arg {arg}} must be {.code TRUE} or {.code FALSE}.",
      call = call
    )
  }
}

calibrated_frame <- function(Y, W, d, khat, corrected, clip, clip_peer) {
  fit <- estimate_spectrum(Y, W, khat)
  U <- fit$Utilde
  k <- ncol(U)
  s <- fit$singular_values[seq_len(k)]
  if (any(!retained_directions(s, dim(Y)))) {
    cli::cli_abort("The rank of {.arg ard} is below {.arg khat}.")
  }
  V <- sweep(crossprod(Y, U), 2, s, "/")
  own <- cbind(intercept = 1, W)
  survey <- qr(own)
  if (survey$rank < ncol(own)) {
    cli::cli_abort("The intercept and own traits are collinear.")
  }
  latent <- Y %*% V / mean(d)
  colnames(latent) <- paste0("latent_", seq_len(k))
  controls <- cbind(own, latent)
  shares <- Y / degree_divisor(d)
  # Apply the calibrated operator as left %*% (right %*% y). Its
  # reconstruction always uses the original, unbounded spectral factors.
  inverse <- backsolve(qr.R(survey), t(qr.Q(survey)))
  frame <- list(
    controls = controls,
    instruments = cbind(controls, shares),
    left = cbind(d > 0, shares, (U %*% fit$Sigmatilde) / degree_divisor(d)),
    right = rbind(inverse, t(qr.resid(survey, U)))
  )
  if (!corrected) {
    return(frame)
  }

  # Remove SVD roundoff on isolates before computing fitted degrees.
  U[d == 0, ] <- 0
  P <- tcrossprod(U %*% fit$Sigmatilde, U)
  edges <- correction_edges(P, "bernoulli", clip)
  frame$K <- latent_correction(W, V, mean(d), edges, debiased = TRUE)
  if (clip_peer != clip) {
    edges <- correction_edges(P, "bernoulli", clip_peer)
  }
  B <- crossprod(U, W)
  C <- W %*% t(B) %*% solve(tcrossprod(B))
  frame$peer <- peer_correction_map(W, V, mean(d), shares, survey, U, C, edges)
  frame
}

# Work in the orthonormal instrument basis. The control block and the
# outcome-to-peer-moment map are common to all columns of y.
calibrated_fits <- function(frame, y, corrected) {
  h <- qr(frame$instruments, tol = 1e-9)
  if (h$rank < ncol(frame$instruments)) {
    cli::cli_abort("The calibrated instruments are collinear.")
  }
  U <- qr.Q(h)
  n <- nrow(U)
  controls <- frame$controls
  gy <- frame$left %*% (frame$right %*% y)
  moments <- crossprod(U, controls)
  if (corrected) {
    correct <- function(m) n * backsolve(qr.R(h), m, transpose = TRUE)
    moments <- moments - correct(frame$K)
    peer <- crossprod(U, frame$left) %*% frame$right - correct(frame$peer)
    g <- peer %*% y
  } else {
    g <- crossprod(U, gy)
  }
  q <- qr(moments, tol = 1e-10)
  if (q$rank < ncol(controls) || ncol(U) <= q$rank) {
    cli::cli_abort("The calibrated control moments are rank deficient.")
  }
  rhs <- crossprod(U, y)
  a <- qr.resid(q, g)
  den <- colSums(a^2)
  if (any(!is.finite(den) | den <= .Machine$double.eps * colSums(g^2))) {
    cli::cli_abort(
      "The instruments do not identify the peer effect for every outcome."
    )
  }
  estimate <- colSums(a * rhs) / den
  slopes <- qr.coef(q, rhs - sweep(g, 2, estimate, "*"))
  residuals <- y - controls %*% slopes - sweep(gy, 2, estimate, "*")
  labels <- c(colnames(controls), "peer_effect")
  # The last row of the coefficient map is the residualized peer
  # instrument divided by its squared norm. Partial it out of the other rows.
  control_map <- backsolve(qr.R(q), t(qr.Q(q)))
  lapply(seq_len(ncol(y)), function(j) {
    last <- a[, j] / den[j]
    map <- rbind(control_map - tcrossprod(control_map %*% g[, j], last), last)
    influence <- (U %*% t(map)) * residuals[, j]
    covariance <- crossprod(sweep(influence, 2, colMeans(influence), "-"))
    dimnames(covariance) <- list(labels, labels)
    coefficients <- c(slopes[, j], estimate[j])
    names(coefficients) <- labels
    structure(
      list(
        coefficients = coefficients,
        vcov = covariance,
        vcov_type = "sandwich",
        residuals = residuals[, j],
        n = n,
        method = if (corrected) "debiased" else "calibrated"
      ),
      class = "ArdTsls"
    )
  })
}
