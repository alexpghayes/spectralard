# communities cluster the singular vectors at the requested group count

    Code
      estimate_communities(fit, 0)
    Condition
      Error in `estimate_communities()`:
      ! `centers` must be a single integer between 1 and 99.

# peer averages clip edges, drop loops, and handle zero degrees

    Code
      weights <- estimate_peer_averages(fit)
    Condition
      Warning:
      Using the overall mean for 1 node with zero fitted degree.

---

    Code
      estimate_peer_averages(fit, 1:2)
    Condition
      Error in `estimate_peer_averages()`:
      ! `values` must have one row per node.

# network test validates inputs before starting Python

    Code
      test_network_equivalence(x, x[, 1:2])
    Condition
      Error in `test_network_equivalence()`:
      ! Embeddings need at least two rows and the same positive number of columns.

---

    Code
      test_network_equivalence(x, x, workers = 0)
    Condition
      Error in `test_network_equivalence()`:
      ! `workers` must be a single integer between 1 and 2147483647.

---

    Code
      test_network_equivalence(x, x, random_state = 2^32)
    Condition
      Error in `test_network_equivalence()`:
      ! `random_state` must be an unsigned 32-bit integer.
