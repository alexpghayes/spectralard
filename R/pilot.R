# Keep one tolerance for the numerical rank of a matrix, including wide W.
retained_directions <- function(d, size) {
  d > max(size) * .Machine$double.eps * d[1L]
}

warn_redundant_traits <- function(rank, p, method, call = parent.frame()) {
  if (rank == p) {
    return(invisible(NULL))
  }
  where <- if (method == "cca") "centered" else "uncentered"
  action <- switch(
    method,
    cca = "The permutation test uses only independent trait directions.",
    lasso = "Collinear predictors can make individual trait selections unstable.",
    spectrum = "All columns enter the estimate. Repeated traits can change their weight."
  )
  cli::cli_warn(
    c(
      "The {where} trait matrix has rank {rank} with {p} columns.",
      "i" = "{action}"
    ),
    class = "spectralard_redundant_traits",
    call = call
  )
}

check_count <- function(
  x,
  arg,
  lower = 1L,
  upper = .Machine$integer.max,
  call = parent.frame()
) {
  if (
    !is.numeric(x) ||
      length(x) != 1L ||
      !is.finite(x) ||
      x != trunc(x) ||
      x < lower ||
      x > upper
  ) {
    cli::cli_abort(
      "{.arg {arg}} must be a single integer between {lower} and {upper}.",
      call = call
    )
  }
  as.integer(x)
}

pilot_matrices <- function(A, traits, call = parent.frame()) {
  A <- as_numeric_matrix(A, "A", call)
  traits <- as_numeric_matrix(traits, "traits", call)
  if (nrow(A) != ncol(A) || nrow(A) < 2L || nrow(A) != nrow(traits)) {
    cli::cli_abort(
      "{.arg A} must be square with at least two rows and as many rows as {.arg traits}.",
      call = call
    )
  }
  if (!ncol(traits)) {
    cli::cli_abort("{.arg traits} must have at least one column.", call = call)
  }
  list(A = A, traits = traits)
}

# Right orthogonal factors have no effect on canonical correlations.
# In particular, never evaluate d / d at a numerical zero.
cca_factor <- function(x, regu) {
  centered <- sweep(x, 2L, colMeans(x), "-") / sqrt(nrow(x))
  s <- svd(centered, nv = 0L)
  if (regu == 0) {
    keep <- retained_directions(s$d, dim(x))
    return(s$u[, keep, drop = FALSE])
  }
  sweep(s$u, 2L, s$d / sqrt(s$d^2 + regu), "*")
}

#' Estimate the dimension captured by traits in a pilot network
#'
#' Tests consecutive canonical correlations between a fully observed network
#' and its traits. This requires the adjacency matrix of the pilot network.
#' The result measures the association with the available traits and may
#' differ from the rank that minimizes error for a particular application.
#'
#' The trait factor is an orthonormal basis for the centered trait columns.
#' Singular values at or below the largest singular value times the larger
#' matrix dimension times machine epsilon are discarded with a warning.
#' Each permutation shuffles the rows of this basis together. At each rank,
#' the p-value is the fraction of permuted correlations at least as large as
#' observed, counting ties within `n * .Machine$double.eps`. Screening stops
#' at the first p-value above `alpha`. Set the R seed for reproducibility.
#'
#' @param A A numeric square adjacency matrix of a fully observed pilot
#'   network. Base and Matrix package matrices are accepted.
#' @param traits A numeric matrix of candidate traits in the same node order.
#' @param num_perms Number of independent random row permutations.
#' @param regu Nonnegative ridge penalty on the network covariance after
#'   centering and dividing the network matrix by the square root of the
#'   number of nodes. Defaults to `sqrt(nrow(A))`. Zero uses only the
#'   independent centered network directions.
#' @param alpha Significance threshold strictly between zero and one.
#' @return A list with `rank_estimate`, the `cca_spectrum_pvalues` and
#'   observed `correlations` for testable directions, the centered
#'   `trait_rank`, and `regu`. If either matrix has no variation, the
#'   estimated rank is zero.
#' @seealso [select_traits()]
#' @export
#' @examples
#' set.seed(42)
#' sim <- simulate_ard_data(80, 2, 0.8, 3, 1)
#' estimate_rank(sim$A, sim$traits, num_perms = 49)$rank_estimate
estimate_rank <- function(
  A,
  traits,
  num_perms = 300L,
  regu = NULL,
  alpha = 0.05
) {
  data <- pilot_matrices(A, traits)
  n <- nrow(data$A)
  num_perms <- check_count(num_perms, "num_perms")
  if (is.null(regu)) {
    regu <- sqrt(n)
  }
  if (!is.numeric(regu) || length(regu) != 1L || !is.finite(regu) || regu < 0) {
    cli::cli_abort("{.arg regu} must be a finite nonnegative number.")
  }
  if (
    !is.numeric(alpha) ||
      length(alpha) != 1L ||
      !is.finite(alpha) ||
      alpha <= 0 ||
      alpha >= 1
  ) {
    cli::cli_abort("{.arg alpha} must be strictly between zero and one.")
  }

  Q <- cca_factor(data$traits, 0)
  warn_redundant_traits(ncol(Q), ncol(data$traits), "cca")
  observed <- p <- numeric()
  if (ncol(Q)) {
    X <- cca_factor(data$A, regu)
    if (ncol(X)) {
      correlations <- function(z) svd(crossprod(X, z), nu = 0L, nv = 0L)$d
      observed <- correlations(Q)
      counts <- numeric(length(observed))
      cutoff <- observed - n * .Machine$double.eps
      for (i in seq_len(num_perms)) {
        permuted <- Q[sample.int(n), , drop = FALSE]
        counts <- counts + (correlations(permuted) >= cutoff)
      }
      p <- counts / num_perms
    }
  }

  list(
    rank_estimate = match(TRUE, p > alpha, nomatch = length(p) + 1L) - 1L,
    cca_spectrum_pvalues = p,
    correlations = observed,
    trait_rank = ncol(Q),
    regu = regu
  )
}

# Order each group by its first nonzero coefficient across all coordinates.
# A never-active column has no entry time, even when the entire row is zero.
first_entrants <- function(norms, khat, call = parent.frame()) {
  first <- apply(norms, 1L, function(path) match(TRUE, path > 0))
  index <- order(first, seq_along(first), na.last = NA)
  if (length(index) < khat) {
    cli::cli_abort(
      "Only {length(index)} distinct traits entered the path for {.arg khat} = {khat}.",
      class = "spectralard_short_path",
      call = call
    )
  }
  list(
    selected = rownames(norms)[index[seq_len(khat)]],
    entry_order = rownames(norms)[index],
    entry_step = first
  )
}

#' Select the first traits to enter a pilot group-lasso path
#'
#' Uses the dimension from [estimate_rank()] as the embedding dimension
#' and the target rank of the selected traits. Regress the adjacency spectral
#' embedding on the original trait columns without an intercept. Starting at
#' the largest penalty, count a trait once, the first time its coefficient
#' vector is nonzero in any coordinate. Break ties at the same penalty in
#' input column order. For a single coordinate this is ordinary lasso.
#'
#' Both rules retain all earlier entrants, including linearly dependent
#' columns. The span rule uses the uncentered trait matrix and the same
#' singular value tolerance as [estimate_spectrum()]. Reaching the target
#' trait rank does not guarantee a nonsingular projection onto the estimated
#' network subspace. If the path ends before the requested count or rank
#' is reached, the function raises a `spectralard_short_path` error.
#' Set the R seed for reproducibility.
#'
#' @inheritParams estimate_rank
#' @param khat Number of embedding coordinates, from zero
#'   through the smaller of the number of traits and the number of nodes
#'   minus one. Zero returns an empty selection without fitting a model.
#' @param selection By default, `"span_k"` takes traits in entry order until
#'   the selected columns span `khat` dimensions. This can take more than
#'   `khat` traits. Use `"first_k"` to keep exactly the first `khat` distinct
#'   entrants and warn if they have insufficient rank.
#' @return A list with `selected` (the retained names in entry order),
#'   `selected_rank` (uncentered rank), `entry_order` for all entrants,
#'   `entry_step` for each column (`NA` for nonentrants), `group_norms`
#'   (one row per trait and column per penalty), and the decreasing penalty
#'   sequence `lambda`. Unnamed columns receive names such as `trait1`.
#'   Repeated names are disambiguated by [make.unique()].
#' @export
#' @examples
#' if (requireNamespace("glmnet", quietly = TRUE) &&
#'     requireNamespace("RSpectra", quietly = TRUE)) {
#'   set.seed(42)
#'   sim <- simulate_ard_data(100, 2, 0.8, 3, 1)
#'   select_traits(sim$A, sim$traits, khat = 2)$selected
#'   select_traits(sim$A, sim$traits, khat = 2, selection = "first_k")$selected
#' }
select_traits <- function(A, traits, khat, selection = c("span_k", "first_k")) {
  selection <- match.arg(selection)
  data <- pilot_matrices(A, traits)
  W <- data$traits
  khat <- check_count(khat, "khat", 0L, min(ncol(W), nrow(W) - 1L))
  labels <- colnames(W)
  if (is.null(labels)) {
    labels <- rep("", ncol(W))
  }
  blank <- is.na(labels) | !nzchar(labels)
  if (any(blank)) {
    labels[blank] <- paste0("trait", which(blank))
  }
  colnames(W) <- make.unique(labels)
  if (khat == 0L) {
    return(list(
      selected = character(),
      selected_rank = 0L,
      entry_order = character(),
      entry_step = stats::setNames(rep(NA_integer_, ncol(W)), colnames(W)),
      group_norms = matrix(
        numeric(),
        ncol(W),
        0L,
        dimnames = list(colnames(W), NULL)
      ),
      lambda = numeric()
    ))
  }
  if (!any(apply(W, 2L, function(x) any(x != x[1L])))) {
    cli::cli_abort(
      "No trait varies across nodes.",
      class = "spectralard_short_path"
    )
  }
  if (!any(data$A != 0)) {
    cli::cli_abort("Cannot fit an embedding to an empty network.")
  }
  if (
    !requireNamespace("glmnet", quietly = TRUE) ||
      !requireNamespace("RSpectra", quietly = TRUE)
  ) {
    cli::cli_abort(
      "Install {.pkg glmnet} and {.pkg RSpectra} to select traits."
    )
  }
  d <- svd(W, nu = 0L, nv = 0L)$d
  warn_redundant_traits(sum(retained_directions(d, dim(W))), ncol(W), "lasso")

  embedding <- RSpectra::svds(A, khat)
  y <- sweep(embedding$u, 2L, sqrt(pmax(embedding$d, 0)), "*")
  # glmnet requires two columns. A constant placeholder cannot enter.
  predictors <- if (ncol(W) == 1L) cbind(W, 0) else W
  fit <- glmnet::glmnet(
    x = predictors,
    y = y,
    family = if (khat == 1L) "gaussian" else "mgaussian",
    alpha = 1,
    intercept = FALSE
  )
  coefficients <- if (khat == 1L) list(fit$beta) else fit$beta
  norms <- sqrt(Reduce(
    function(total, b) total + as.matrix(b)^2,
    coefficients,
    init = 0
  ))[seq_len(ncol(W)), , drop = FALSE]
  entries <- first_entrants(norms, khat)
  repeat {
    selected <- W[, entries$selected, drop = FALSE]
    d <- svd(selected, nu = 0L, nv = 0L)$d
    rank <- sum(retained_directions(d, dim(selected)))
    if (selection == "first_k" || rank >= khat) {
      break
    }
    size <- ncol(selected)
    if (size == length(entries$entry_order)) {
      cli::cli_abort(
        "All {size} entrants together have rank {rank}, below {.arg khat} = {khat}.",
        class = "spectralard_short_path"
      )
    }
    entries$selected <- entries$entry_order[seq_len(size + 1L)]
  }
  if (rank < khat) {
    cli::cli_warn(
      c(
        "The first {khat} traits have rank {rank}.",
        "i" = "These traits cannot support the requested dimension in {.fn estimate_spectrum}."
      ),
      class = "spectralard_insufficient_selection"
    )
  }
  c(
    entries,
    list(selected_rank = rank, group_norms = norms, lambda = fit$lambda)
  )
}
