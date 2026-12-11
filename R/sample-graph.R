#' Sample undirected edges from a low-rank expectation
#'
#' Samples the upper triangle of a symmetric random matrix with expectation
#' `L %*% S %*% t(L)`, in row chunks to avoid forming an `n` by `n` matrix in
#' full.
#'
#' @param L An `n` by `k` factor matrix.
#' @param S A `k` by `k` symmetric matrix.
#' @return A two-column integer matrix of edges `(i, j)` with `i <= j`,
#'   repeated according to multiplicity when `poisson_edges = TRUE`.
#' @noRd
sample_edges <- function(L, S, allow_self_loops, poisson_edges) {
  n <- nrow(L)
  FS <- L %*% S

  # Keep each chunk of probabilities near 65 million entries (~500MB)
  chunk_size <- max(1, floor(65e6 / n))

  edge_list <- list()

  for (start in seq(1, n, by = chunk_size)) {
    end <- min(start + chunk_size - 1, n)
    rows <- start:end
    n_chunk <- length(rows)

    P_chunk <- tcrossprod(FS[rows, , drop = FALSE], L)
    P_chunk[P_chunk < 0] <- 0

    if (poisson_edges) {
      counts <- stats::rpois(n_chunk * n, lambda = P_chunk)
    } else {
      P_chunk[P_chunk > 1] <- 1
      counts <- stats::rbinom(n_chunk * n, size = 1, prob = P_chunk)
    }
    rm(P_chunk)

    hits <- which(counts > 0)
    if (length(hits) == 0) {
      next
    }

    # Column-major: index = (col - 1) * n_chunk + row
    i <- rows[((hits - 1) %% n_chunk) + 1]
    j <- ((hits - 1) %/% n_chunk) + 1
    counts <- counts[hits]

    # Keep the upper triangle only, so A[i, j] and A[j, i] are one draw
    keep <- if (allow_self_loops) i <= j else i < j

    edge_list[[length(edge_list) + 1]] <- cbind(
      rep(i[keep], times = counts[keep]),
      rep(j[keep], times = counts[keep])
    )
  }

  if (length(edge_list) == 0) {
    return(matrix(integer(0), ncol = 2))
  }

  do.call(rbind, edge_list)
}

#' Sample a graph from an estimated spectral ARD model
#'
#' Samples an undirected graph whose edges are independent given the
#' estimated edge-probability matrix
#' \eqn{\tilde P = \tilde U \tilde \Sigma \tilde U^\top}. Each pair
#' \eqn{i \le j} is sampled once, so the adjacency matrix is symmetric.
#' Estimated probabilities below zero are set to zero, and, for Bernoulli
#' edges, probabilities above one are set to one.
#'
#' Sampling takes time proportional to \eqn{n^2}, but memory is bounded by
#' processing \eqn{\tilde P} in row chunks.
#'
#' @param object A `SpectralArdEstimate` object.
#' @param allow_self_loops Logical. Should self-loops be allowed? Defaults to `FALSE`.
#' @param poisson_edges Logical. Should the number of edges between nodes be
#'   sampled from a Poisson distribution, giving a multigraph? If `FALSE` (the
#'   default), edges are sampled from a Bernoulli distribution.
#' @param ... Currently ignored.
#'
#' @return An undirected `igraph` object with `n` vertices.
#' @export
#' @inherit estimate_spectrum examples
sample_graph <- function(
  object,
  allow_self_loops = FALSE,
  poisson_edges = FALSE,
  ...
) {
  UseMethod("sample_graph")
}

#' @export
sample_graph.SpectralArdEstimate <- function(
  object,
  allow_self_loops = FALSE,
  poisson_edges = FALSE,
  ...
) {
  n <- nrow(object$Utilde)
  edges <- sample_edges(
    object$Utilde,
    object$Sigmatilde,
    allow_self_loops = allow_self_loops,
    poisson_edges = poisson_edges
  )

  g <- igraph::make_empty_graph(n, directed = FALSE)
  if (nrow(edges) > 0) {
    g <- igraph::add_edges(g, as.vector(t(edges)))
  }
  g
}
