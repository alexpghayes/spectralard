# Only the inputs to the correction sums are bounded. Do not reuse them
# for calibration or for the observed-degree normalization.
correction_edges <- function(P, edges, clip) {
  if (clip) {
    P <- pmax(P, 0)
    if (edges == "bernoulli") P <- pmin(P, 1)
  }
  list(
    mean_network = P,
    variance = if (edges == "bernoulli") P * (1 - P) else P,
    mean_degree = rowSums(P)
  )
}

# Rows are intercept, own traits, latent controls and peer traits. The
# first two blocks have zero derivatives. Rotate the edge sums only once.
latent_correction <- function(W, V, scale, edges, debiased) {
  n <- nrow(W)
  p <- ncol(W)
  k <- ncol(V)
  v <- edges$variance
  dh <- degree_divisor(edges$mean_degree)
  fitted <- (edges$mean_network %*% W) / dh
  vw <- v %*% W
  count <- crossprod(W, W * colSums(v)) / scale
  share <- crossprod(W, W * drop(crossprod(1 / dh, v))) -
    crossprod(fitted / dh, vw)
  if (debiased) {
    # Add the linearized variance of the peer average to the last p rows.
    mix <- crossprod(fitted / dh^2, vw)
    share <- share +
      crossprod(W, W * drop(crossprod(1 / dh^2, v))) -
      mix -
      t(mix) +
      crossprod(fitted, fitted * (rowSums(v) / dh^2))
  }
  K <- matrix(0, 1 + 2 * p + k, 1 + p + k)
  latent <- 1 + p + seq_len(k)
  K[c(latent, 1 + p + k + seq_len(p)), latent] <-
    rbind(crossprod(V, count), share) %*% V / (n * scale)
  K
}

# The peer correction is linear in the outcomes. With F = I - U C',
# handle the diagonal separately to count each self-loop only once.
peer_correction_map <- function(W, V, scale, observed, survey, U, C, edges) {
  n <- nrow(W)
  v <- edges$variance
  dh <- degree_divisor(edges$mean_degree)
  J <- tcrossprod(U, C)
  a <- (diag(J) - 1) / dh
  diag(J) <- 0
  u <- crossprod(v, cbind(a, a / dh, observed * (a / dh)))
  z <- (J * v) %*% cbind(1, W)
  low <- (W * u[, 1] + z[, -1, drop = FALSE] / dh) / scale
  high <- W *
    u[, 2] -
    u[, -(1:2), drop = FALSE] +
    (z[, -1, drop = FALSE] - observed * z[, 1]) / dh^2
  map <- cbind(low %*% V, high)
  map <- map - U %*% crossprod(C, map)
  # Calibration applies the peer operator to the regression residuals.
  rbind(matrix(0, 1 + ncol(W), n), t(qr.resid(survey, map)) / n)
}
