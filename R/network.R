#' Estimate communities from an ARD fit
#'
#' Applies k-means to the rows of the estimated left singular vectors.
#' The number of groups can differ from the fitted rank. Use `set.seed()`
#' to reproduce random starts. Group numbers are arbitrary.
#'
#' @param object A `SpectralArdEstimate` from [estimate_spectrum()].
#' @param centers Number of communities.
#' @param nstart Number of random initializations for [stats::kmeans()].
#' @returns A `kmeans` fit. Its `cluster` vector gives membership in node order.
#' @export
#' @examples
#' set.seed(42)
#' sim <- simulate_ard_data(100, 2, 0.8, 3, 1)
#' fit <- estimate_spectrum(sim$ard, sim$traits, khat = 2)
#' table(estimate_communities(fit, centers = 2)$cluster, sim$z)
estimate_communities <- function(object, centers, nstart = 25L) {
  check_estimate(object)
  centers <- check_count(centers, "centers", 1L, nrow(object$Utilde) - 1L)
  nstart <- check_count(nstart, "nstart")
  stats::kmeans(object$Utilde, centers = centers, nstart = nstart)
}

#' Estimate peer averages in a network without self-loops
#'
#' Clips estimated edge probabilities to the unit interval, zeroes the
#' diagonal, and divides each row by its sum. A row with no remaining
#' mass receives uniform weights across all nodes (including itself) and
#' triggers a warning. This constructs a dense matrix. The clipping and
#' diagonal removal differ from the low-rank operator in [ard_tsls()].
#'
#' @inheritParams estimate_communities
#' @param values Optional numeric node vector or matrix, with one row per
#'   node in the order used to fit the model.
#' @returns The estimated row-normalized matrix if `values` is omitted,
#'   or a vector or matrix of peer averages with the same shape as `values`.
#' @export
#' @examples
#' set.seed(42)
#' sim <- simulate_ard_data(100, 2, 0.8, 3, 1)
#' fit <- estimate_spectrum(sim$ard, sim$traits, khat = 2)
#' head(estimate_peer_averages(fit, sim$traits))
estimate_peer_averages <- function(object, values = NULL) {
  check_estimate(object)
  n <- nrow(object$Utilde)
  vector_input <- is.numeric(values) && is.null(dim(values))
  if (!is.null(values)) {
    if (vector_input) {
      values <- matrix(values, ncol = 1L)
    }
    values <- as_numeric_matrix(values, "values")
    if (nrow(values) != n) {
      cli::cli_abort("{.arg values} must have one row per node.")
    }
  }

  weights <- edge_probabilities(object, clip = TRUE)
  diag(weights) <- 0
  mass <- rowSums(weights)
  empty <- mass == 0
  if (any(empty)) {
    cli::cli_warn(
      "Using the overall mean for {sum(empty)} node{?s} with zero fitted degree.",
      class = "spectralard_zero_degree"
    )
    weights[empty, ] <- 1 / n
    mass[empty] <- 1
  }
  weights <- weights / mass
  if (is.null(values)) {
    return(weights)
  }
  result <- weights %*% values
  if (vector_input) as.numeric(result) else result
}

network_positions <- function(x, arg, call = parent.frame()) {
  if (inherits(x, "SpectralArdEstimate")) {
    return(latent_positions(x))
  }
  as_numeric_matrix(x, arg, call)
}

#' Test equality of two latent position distributions
#'
#' Aligns the first embedding to the second with seedless Procrustes and
#' runs the two-sample latent distribution test from Python's graspologic.
#' The null hypothesis is equality up to orthogonal alignment. A large
#' p-value does not establish equivalence within a tolerance. The networks
#' may differ in size and do not require known node correspondences.
#'
#' Uses the R package reticulate and a Python environment with graspologic
#' (tested with 3.4.4), numpy, scikit-learn, joblib and threadpoolctl.
#' Choose that environment with `reticulate::use_virtualenv()` before use.
#' Exhaustive alignment tries two to the power of the embedding dimension
#' sign initializations, so use low-dimensional fits.
#'
#' @param x,y Two `SpectralArdEstimate` objects from [estimate_spectrum()]
#'   or numeric matrices of latent positions with equal column counts.
#'   For matrices, rows correspond to nodes. Supply embeddings, not
#'   adjacency matrices.
#' @param n_bootstraps Number of resamples for the distribution test.
#' @param workers Number of Python workers.
#' @param random_state Optional integer seed from 0 through 4294967295.
#' @return A list containing the test statistic `stat`, `pvalue`, the
#'   orthogonal `alignment` applied to the first embedding, and the
#'   simulated `null_distribution`.
#' @export
#' @examples
#' \dontrun{
#' set.seed(42)
#' a <- simulate_ard_data(100, 2, 0.8, 3, 1)
#' b <- simulate_ard_data(120, 2, 0.8, 3, 1)
#' test_network_equivalence(
#'   estimate_spectrum(a$ard, a$traits, 2),
#'   estimate_spectrum(b$ard, b$traits, 2),
#'   random_state = 42
#' )
#' }
test_network_equivalence <- function(
  x,
  y,
  n_bootstraps = 300L,
  workers = 1L,
  random_state = NULL
) {
  x <- network_positions(x, "x")
  y <- network_positions(y, "y")
  if (!ncol(x) || ncol(x) != ncol(y) || min(nrow(x), nrow(y)) < 2L) {
    cli::cli_abort(
      "Embeddings need at least two rows and the same positive number of columns."
    )
  }
  n_bootstraps <- check_count(n_bootstraps, "n_bootstraps")
  workers <- check_count(workers, "workers")
  if (
    !is.null(random_state) &&
      (!is.numeric(random_state) ||
        length(random_state) != 1L ||
        !is.finite(random_state) ||
        random_state != trunc(random_state) ||
        random_state < 0 ||
        random_state >= 2^32)
  ) {
    cli::cli_abort("{.arg random_state} must be an unsigned 32-bit integer.")
  }
  if (!requireNamespace("reticulate", quietly = TRUE)) {
    cli::cli_abort("Install {.pkg reticulate} to run the network test.")
  }
  module <- tryCatch(
    reticulate::import_from_path(
      "spectralard_alignment",
      path = system.file("python", package = "spectralard", mustWork = TRUE)
    ),
    error = function(e) {
      cli::cli_abort(
        "Select a Python environment with graspologic and its dependencies.",
        parent = e
      )
    }
  )
  result <- module$latent_distribution_test_parallel(
    x,
    y,
    n_bootstraps = n_bootstraps,
    workers = workers,
    random_state = random_state
  )
  list(
    stat = as.numeric(result$stat),
    pvalue = as.numeric(result$pvalue),
    alignment = result$misc_dict$Q,
    null_distribution = as.numeric(result$misc_dict$null_distribution)
  )
}
