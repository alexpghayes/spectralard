# redundant raw traits warn when supported and fail otherwise

    Code
      fit <- estimate_spectrum(W, W, khat = 3)
    Condition
      Warning in `estimate_spectrum()`:
      The uncentered trait matrix has rank 3 with 4 columns.
      i All columns enter the estimate. Repeated traits can change their weight.

---

    Code
      estimate_spectrum(W, W, khat = 4)
    Condition
      Error in `estimate_spectrum()`:
      ! `khat` (4) exceeds the rank of `traits` (3).
      i Identification requires at least `khat` linearly independent traits.
