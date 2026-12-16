# redundant columns leave the full permutation screen unchanged

    Code
      actual <- run(redundant)
    Condition
      Warning in `estimate_rank()`:
      The centered trait matrix has rank 3 with 7 columns.
      i The permutation test uses only independent trait directions.

# CCA keeps only testable directions even when all pass

    Code
      empty <- estimate_rank(A, matrix(3, 50, 4))
    Condition
      Warning in `estimate_rank()`:
      The centered trait matrix has rank 0 with 4 columns.
      i The permutation test uses only independent trait directions.

# validation catches misaligned pilot data and invalid settings

    Code
      estimate_rank(A, W[-1, ])
    Condition
      Error in `estimate_rank()`:
      ! `A` must be square with at least two rows and as many rows as `traits`.

---

    Code
      estimate_rank(A, W, regu = -1)
    Condition
      Error in `estimate_rank()`:
      ! `regu` must be a finite nonnegative number.

---

    Code
      estimate_rank(A, W, num_perms = 0)
    Condition
      Error in `estimate_rank()`:
      ! `num_perms` must be a single integer between 1 and 2147483647.

---

    Code
      estimate_rank(A, W, alpha = 1)
    Condition
      Error in `estimate_rank()`:
      ! `alpha` must be strictly between zero and one.

---

    Code
      select_traits(A, W, khat = 3)
    Condition
      Error in `select_traits()`:
      ! `khat` must be a single integer between 0 and 2.

# the first K distinct entrants determine the survey

    Code
      first_entrants(norms, 4)
    Condition
      Error:
      ! Only 3 distinct traits entered the path for `khat` = 4.

# collinear first entrants are retained with a warning

    Code
      fit <- select_traits(A, W, 3, selection = "first_k")
    Condition
      Warning in `select_traits()`:
      The uncentered trait matrix has rank 2 with 3 columns.
      i Collinear predictors can make individual trait selections unstable.
      Warning:
      The first 3 traits have rank 2.
      i These traits cannot support the requested dimension in `estimate_spectrum()`.
