# -----------------------------------------------------------------------------
# Component C: leave-one-variable-out (variable-level localizer).
#
# For each variable k, drop its row/column and run the base box-inconsistency
# check on the (p-1)x(p-1) submatrix with the same rounding. A variable "restores"
# feasibility if its removal makes the submatrix consistent-given-rounding.
# Reuses the base package's rigorous machinery directly: "still inconsistent" is a
# witness-certified claim; "restored" is a Rump-verified consistency.
# -----------------------------------------------------------------------------

# Returns a list with:
#   restoring : integer vector of variables whose removal restores consistency
#   detail    : per-variable verdict on the leave-one-out submatrix
.lofo_restoring <- function(R, box) {
  p <- nrow(R)
  verdicts <- character(p)
  restoring <- integer(0)
  for (k in seq_len(p)) {
    sub <- R[-k, -k, drop = FALSE]
    if (nrow(sub) < 2L) {
      # A single remaining variable is trivially a valid correlation matrix.
      verdicts[k] <- "consistent"
      restoring <- c(restoring, k)
      next
    }
    res <- if (identical(box$rounding, "nearest") && !box$mixed) {
      .muffle_input_warnings(check_corr_psd(sub, delta = box$delta))
    } else {
      .check_general_box(sub, .drop_variable(box, k), box$rounding)
    }
    verdicts[k] <- res$verdict
    if (identical(res$verdict, "consistent")) restoring <- c(restoring, k)
  }
  list(restoring = restoring, verdicts = verdicts)
}
