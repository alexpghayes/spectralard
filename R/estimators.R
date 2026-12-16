SpectralArdEstimate <- function(
  Utilde,
  Sigmatilde,
  Mtilde,
  singular_values,
  trait_coverage
) {
  structure(
    list(
      Utilde = Utilde,
      Sigmatilde = Sigmatilde,
      Mtilde = Mtilde,
      singular_values = singular_values,
      trait_coverage = trait_coverage
    ),
    class = "SpectralArdEstimate"
  )
}

#' @export
print.SpectralArdEstimate <- function(x, ...) {
  k <- ncol(x$Utilde)
  cli::cli_h1("Spectral ARD Estimate")
  cli::cli_bullets(c(
    "i" = "Nodes: {.val {nrow(x$Utilde)}}",
    "i" = "Latent dimensions: {.val {k}}",
    "i" = "Estimated eigenvalues: {.val {signif(eigen(x$Sigmatilde, symmetric = TRUE, only.values = TRUE)$values, 4)}}",
    "i" = "Trait coverage sigma_k(U'W) / sigma_1(W): {.val {signif(x$trait_coverage, 3)}}",
    "v" = "Estimated components (access with {.code $}):",
    "*" = "{.field Utilde}: {.val {nrow(x$Utilde)}} x {.val {k}} matrix",
    "*" = "{.field Sigmatilde}: {.val {k}} x {.val {k}} matrix"
  ))
  invisible(x)
}

as_numeric_matrix <- function(x, arg, call = parent.frame()) {
  if (!(is.matrix(x) || inherits(x, "Matrix"))) {
    cli::cli_abort("{.arg {arg}} must be a matrix.", call = call)
  }
  x <- as.matrix(x)
  if (!is.numeric(x) || any(!is.finite(x))) {
    cli::cli_abort(
      "{.arg {arg}} must be a numeric matrix without {.code NA} or infinite entries.",
      call = call
    )
  }
  x
}

psd_project <- function(S) {
  S <- (S + t(S)) / 2
  e <- eigen(S, symmetric = TRUE)
  values <- pmax(e$values, 0)
  out <- e$vectors %*% (values * t(e$vectors))
  out <- (out + t(out)) / 2
  attr(out, "num_clipped") <- sum(e$values < 0)
  out
}

psd_sqrt <- function(S) {
  e <- eigen(S, symmetric = TRUE)
  e$vectors %*% (sqrt(pmax(e$values, 0)) * t(e$vectors))
}

#' Estimate a low-rank network model from Aggregated Relational Data (ARD)
#'
#' Computes the spectral estimator of a random dot product graph from
#' aggregated relational data. Writing \eqn{Y = A W} for the ARD matrix, the
#' estimator takes \eqn{\tilde U} to be the leading `khat` left singular
#' vectors of \eqn{Y}, forms
#' \deqn{\tilde N = \tilde U^\top Y W^\top \tilde U, \qquad
#'   \tilde D = \tilde U^\top W W^\top \tilde U, \qquad
#'   \tilde M = \tilde N \tilde D^{-1},}
#' and returns the spectrum estimate
#' \eqn{\tilde \Sigma = [(\tilde M + \tilde M^\top) / 2]_+}, where
#' \eqn{[\cdot]_+} projects onto the positive semi-definite cone by setting
#' negative eigenvalues to zero. The estimated edge-probability matrix is
#' \eqn{\tilde P = \tilde U \tilde \Sigma \tilde U^\top}.
#'
#' @param ard An `n` by `p` numeric matrix of Aggregated Relational Data.
#'   Entry `[i, l]` counts (or sums) trait `l` over the neighbors of node `i`.
#'   Rows correspond to nodes and columns to traits, in the same order as
#'   `traits`. Missing data is not allowed. Base matrices and objects from the
#'   'Matrix' package are accepted.
#' @param traits An `n` by `p` numeric matrix of node-level traits, aligned
#'   with `ard`. Missing data is not allowed. Redundant columns trigger a
#'   warning when the uncentered matrix still supports `khat`. All columns
#'   enter the fit, so repeating a trait can change its weight.
#' @param khat The rank of the network model, a single positive integer no
#'   larger than the rank of `traits`. Defaults to `ncol(traits)`. If the
#'   network model has lower rank than this, the extra dimensions are noise,
#'   so supplying the rank is recommended when it is known or can be
#'   estimated, for instance from a scree plot of `svd(ard)$d` or by
#'   applying [estimate_rank()] to a fully observed pilot network.
#'
#' @section Conditions:
#' An insufficient trait rank raises a `spectralard_insufficient_trait_rank`
#' error. A numerically singular projected Gram matrix raises a
#' `spectralard_singular_projection` error. When the estimate exists,
#' redundant columns trigger a `spectralard_redundant_traits` warning and
#' clipping negative eigenvalues triggers a `spectralard_clipped_spectrum`
#' warning.
#'
#' @returns A `SpectralArdEstimate` object, a list with elements
#'   - `Utilde`: `n` by `khat` matrix of estimated eigenvectors.
#'   - `Sigmatilde`: `khat` by `khat` symmetric positive semi-definite
#'     spectrum estimate, identified up to the same orthogonal rotation as
#'     `Utilde`.
#'   - `Mtilde`: the unsymmetrized estimate \eqn{\tilde N \tilde D^{-1}}.
#'   - `singular_values`: all singular values of `ard`, useful for choosing
#'     `khat` with a scree plot.
#'   - `trait_coverage`: the plug-in estimate
#'     \eqn{\sigma_k(\tilde U^\top W) / \sigma_1(W)} of the trait coverage
#'     ratio. Values near zero indicate that the traits fail to represent some
#'     latent direction.
#'
#' @seealso [latent_positions()], [edge_probabilities()], [estimate_degrees()],
#'   [eigenvector_centrality()], [ard_tsls()], [sample_graph()]
#' @export
#' @examples
#' set.seed(42)
#'
#' # 1. Simulate ARD data
#' sim <- simulate_ard_data(
#'   n = 200, k = 2, corr = 0.7,
#'   num_good_traits = 2, num_bad_traits = 2
#' )
#'
#' # 2. Estimate the network model
#' estimate <- estimate_spectrum(sim$ard, sim$traits, khat = 2)
#' estimate
#'
#' # 3. Derived quantities
#' head(latent_positions(estimate))
#' head(estimate_degrees(estimate))
#'
#' # 4. Sample a new graph from the estimate
#' g <- sample_graph(estimate)
#' g
estimate_spectrum <- function(ard, traits, khat = NULL) {
  ard <- as_numeric_matrix(ard, "ard")
  traits <- as_numeric_matrix(traits, "traits")

  if (ncol(ard) != ncol(traits) || nrow(ard) != nrow(traits)) {
    cli::cli_abort(
      "{.arg ard} and {.arg traits} must have the same number of rows and columns."
    )
  }

  if (is.null(khat)) {
    khat <- ncol(traits)
  }

  if (
    !is.numeric(khat) ||
      length(khat) != 1 ||
      !is.finite(khat) ||
      khat > .Machine$integer.max ||
      khat < 1 ||
      khat != round(khat)
  ) {
    cli::cli_abort("{.arg khat} must be a single positive integer.")
  }
  khat <- as.integer(khat)

  if (!nrow(traits) || !ncol(traits)) {
    cli::cli_abort("Supply at least one node and one trait.")
  }
  sv_W <- svd(traits, nu = 0, nv = 0)$d
  trait_rank <- sum(retained_directions(sv_W, dim(traits)))
  if (khat > trait_rank) {
    cli::cli_abort(
      c(
        "{.arg khat} ({khat}) exceeds the rank of {.arg traits} ({trait_rank}).",
        "i" = "Identification requires at least {.arg khat} linearly independent traits."
      ),
      class = "spectralard_insufficient_trait_rank"
    )
  }

  warn_redundant_traits(trait_rank, ncol(traits), "spectrum")
  s_ard <- svd(ard, nu = khat, nv = 0)
  Utilde <- s_ard$u

  UtY <- crossprod(Utilde, ard)
  UtW <- crossprod(Utilde, traits)

  Ntilde <- tcrossprod(UtY, UtW)
  Dtilde <- tcrossprod(UtW)

  if (rcond(Dtilde) < sqrt(.Machine$double.eps)) {
    cli::cli_abort(
      c(
        "The projected trait Gram matrix {.code t(Utilde) %*% W %*% t(W) %*% Utilde} is numerically singular.",
        "i" = "The traits may not cover every latent direction, or {.arg khat} may be too large."
      ),
      class = "spectralard_singular_projection"
    )
  }

  # M = N D^{-1}, and D is symmetric, so M^T = D^{-1} N^T
  Mtilde <- t(solve(Dtilde, t(Ntilde)))

  Sigmatilde <- psd_project(Mtilde)
  num_clipped <- attr(Sigmatilde, "num_clipped")
  attr(Sigmatilde, "num_clipped") <- NULL

  if (num_clipped > 0) {
    cli::cli_warn(
      c(
        "{num_clipped} of {khat} eigenvalue{?s} of the symmetrized spectrum estimate {?was/were} negative and set to zero.",
        "i" = "This can indicate that {.arg khat} exceeds the rank of the network model."
      ),
      class = "spectralard_clipped_spectrum"
    )
  }

  sv_UtW <- svd(UtW, nu = 0, nv = 0)$d
  trait_coverage <- sv_UtW[khat] / sv_W[1]

  SpectralArdEstimate(
    Utilde = Utilde,
    Sigmatilde = Sigmatilde,
    Mtilde = Mtilde,
    singular_values = svd(ard, nu = 0, nv = 0)$d,
    trait_coverage = trait_coverage
  )
}

check_estimate <- function(object, call = parent.frame()) {
  if (!inherits(object, "SpectralArdEstimate")) {
    cli::cli_abort(
      "{.arg object} must be a {.cls SpectralArdEstimate} from {.fn estimate_spectrum}.",
      call = call
    )
  }
}

#' Estimated latent positions
#'
#' Computes \eqn{\tilde X = \tilde U \tilde \Sigma^{1/2}}, the estimated
#' latent positions of the random dot product graph. The latent positions are
#' identified only up to an orthogonal rotation. Clustering the rows of
#' \eqn{\tilde X}, for instance with [stats::kmeans()], estimates block
#' memberships in a stochastic blockmodel.
#'
#' @param object A `SpectralArdEstimate` object from [estimate_spectrum()].
#'
#' @return An `n` by `khat` numeric matrix.
#' @export
#' @inherit estimate_spectrum examples
latent_positions <- function(object) {
  check_estimate(object)
  object$Utilde %*% psd_sqrt(object$Sigmatilde)
}

#' Estimated edge-probability matrix
#'
#' Computes \eqn{\tilde P = \tilde U \tilde \Sigma \tilde U^\top}, the
#' estimated matrix of edge probabilities. By default entries are not
#' clipped, so estimates can fall below zero or above one. With
#' `clip = TRUE`, entries are clipped to \eqn{[0, 1]}.
#'
#' The result is a dense `n` by `n` matrix. For large networks, prefer
#' functions that use the low-rank factors directly, such as
#' [estimate_degrees()].
#'
#' @inheritParams latent_positions
#' @param clip Logical. Should entries be clipped to \eqn{[0, 1]}? Defaults to
#'   `FALSE`, which returns \eqn{\tilde P} as defined in the paper.
#'
#' @return An `n` by `n` symmetric numeric matrix.
#' @export
#' @examples
#' set.seed(1)
#' sim <- simulate_ard_data(
#'   n = 100, k = 2, corr = 0.7,
#'   num_good_traits = 3, num_bad_traits = 0
#' )
#' estimate <- estimate_spectrum(sim$ard, sim$traits, khat = 2)
#' P <- edge_probabilities(estimate)
#' P[1:5, 1:5]
#' range(P)
#' range(edge_probabilities(estimate, clip = TRUE))
edge_probabilities <- function(object, clip = FALSE) {
  check_estimate(object)
  if (!is.logical(clip) || length(clip) != 1 || is.na(clip)) {
    cli::cli_abort("{.arg clip} must be {.code TRUE} or {.code FALSE}.")
  }
  P <- object$Utilde %*% tcrossprod(object$Sigmatilde, object$Utilde)
  P <- (P + t(P)) / 2
  if (clip) {
    P <- pmin(pmax(P, 0), 1)
  }
  P
}

#' Estimate node degrees from ARD
#'
#' Computes the estimated degrees \eqn{\tilde d = \tilde P \mathbf{1}_n}
#' without forming the `n` by `n` matrix \eqn{\tilde P}.
#'
#' @inheritParams latent_positions
#'
#' @return A numeric vector of length `n`.
#' @export
#' @inherit estimate_spectrum examples
estimate_degrees <- function(object) {
  check_estimate(object)
  U <- object$Utilde
  as.numeric(U %*% (object$Sigmatilde %*% colSums(U)))
}

#' Estimate eigenvector centrality from ARD
#'
#' Estimates eigenvector centrality as \eqn{|\tilde U v|}, where \eqn{v} is a
#' unit leading eigenvector of \eqn{\tilde \Sigma} and the absolute value is
#' taken entrywise. This equals the absolute value of a unit leading
#' eigenvector of \eqn{\tilde P}.
#'
#' The estimate follows the centrality of the realized network, because the
#' ARD aggregate each node's realized edges.
#'
#' @inheritParams latent_positions
#'
#' @return A nonnegative numeric vector of length `n` with unit Euclidean norm.
#' @export
#' @examples
#' set.seed(1)
#' sim <- simulate_ard_data(
#'   n = 500, k = 3, corr = 0.8,
#'   num_good_traits = 4, num_bad_traits = 2
#' )
#' estimate <- estimate_spectrum(sim$ard, sim$traits, khat = 3)
#' centrality <- eigenvector_centrality(estimate)
#'
#' # Compare with eigenvector centrality of the network itself, which ARD
#' # surveys do not observe
#' graph <- igraph::graph_from_adjacency_matrix(sim$A, mode = "undirected")
#' network_centrality <- igraph::eigen_centrality(graph)$vector
#' cor(centrality, network_centrality, method = "spearman")
#'
#' # How many of the ten most central nodes does ARD identify?
#' top_ten <- function(x) order(x, decreasing = TRUE)[1:10]
#' length(intersect(top_ten(centrality), top_ten(network_centrality)))
eigenvector_centrality <- function(object) {
  check_estimate(object)
  v <- eigen(object$Sigmatilde, symmetric = TRUE)$vectors[, 1]
  abs(as.numeric(object$Utilde %*% v))
}
