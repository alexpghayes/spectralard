# ard_tsls_corrected validates inputs

    Code
      ard_tsls_corrected(dat$ard, dat$W, dat$y, dat$d, correction = "none")
    Condition
      Error in `match.arg()`:
      ! 'arg' should be one of "pilot", "full", "debiased"

---

    Code
      ard_tsls_corrected(dat$ard, dat$W, dat$y, dat$d, edges = "poisson", correction = "debiased")
    Condition
      Error in `ard_tsls_corrected()`:
      ! Debiased joint TSLS requires `edges = "bernoulli"`.

---

    Code
      ard_tsls_corrected(dat$ard, dat$W, dat$y, replace(dat$d, 1, 0))
    Condition
      Error in `ard_tsls_corrected()`:
      ! Every row of `ard` with zero observed degree must be zero.

---

    Code
      ard_tsls_corrected(dat$ard, dat$W, dat$y, replace(dat$d, 1, -1))
    Condition
      Error in `ard_tsls_corrected()`:
      ! `degrees` must be a vector of 300 finite, nonnegative observed degrees.

---

    Code
      ard_tsls_corrected(dat$ard, dat$W, dat$y, dat$d * 0)
    Condition
      Error in `ard_tsls_corrected()`:
      ! The peer effect is unidentified when every degree is zero.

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
