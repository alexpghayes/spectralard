# TSLS flags must be single nonmissing logical values

    Code
      ard_tsls_calibrated(NULL, NULL, NULL, NULL, clip = NA)
    Condition
      Error in `ard_tsls_calibrated()`:
      ! `clip` must be `TRUE` or `FALSE`.

---

    Code
      ard_tsls_corrected(NULL, NULL, NULL, NULL, clip_peer = 0)
    Condition
      Error in `ard_tsls_corrected()`:
      ! `clip_peer` must be `TRUE` or `FALSE`.

---

    Code
      ard_tsls_calibrated(NULL, NULL, NULL, NULL, corrected = c(TRUE, FALSE))
    Condition
      Error in `ard_tsls_calibrated()`:
      ! `corrected` must be `TRUE` or `FALSE`.
