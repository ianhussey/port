# -----------------------------------------------------------------------------
# Batch / vectorized screening helper.
# -----------------------------------------------------------------------------

#' Screen a corpus of correlation matrices
#'
#' Run [check_corr_psd()] over a list of matrices and collect the verdicts in a
#' tidy table, for screening a corpus of reported correlation matrices. The
#' `pocs` escalation tier is expected to fire rarely; its frequency is logged
#' (as a message) so you can monitor how often the cheap rigorous tiers were
#' insufficient.
#'
#' @param mats A list of matrices (each a candidate correlation matrix). May be
#'   named; names become the `id` column (otherwise a positional index is used).
#' @param decimals,delta,tau,rounding,sdp,boundary_tol Passed through to
#'   [check_corr_psd()]. `decimals`, `delta` and `rounding` can be one
#'   value for all tables, or a vector or list with one per table, in the order of
#'   `mats` or with its names. A matrix with decimals per cell for each table goes
#'   in a list.
#' @param on_error How to handle a matrix that fails validation: `"row"`
#'   (default) records a verdict of `"error"` with the message; `"stop"`
#'   re-raises the error.
#' @param quiet If `TRUE`, suppress the escalation-frequency message.
#'
#' @return A [tibble][tibble::tibble] with one row per input matrix and columns
#'   `id`, `verdict`, `tier`, `certified`, `boundary`, `margin`, `b_upper`, `delta`, `p`,
#'   the off-diagonal correlation summary `r_min`, `r_max`, `r_mean`, `r_sd`
#'   (excluding the diagonal and any `NA` cells), `t_hat` (the SDP estimate of
#'   the attainable minimum eigenvalue, when the SDP tier ran), and `message`.
#'
#' @examples
#' good <- matrix(c(1, 0.3, 0.2, 0.3, 1, 0.4, 0.2, 0.4, 1), 3, 3)
#' bad  <- matrix(c(1, 0.9, 0.9, 0.9, 1, -0.9, 0.9, -0.9, 1), 3, 3)
#' check_corr_psd_batch(list(good = good, bad = bad), decimals = 2)
#'
#' @seealso [check_corr_psd()]
#' @export
check_corr_psd_batch <- function(
  mats,
  decimals = NULL,
  delta = NULL,
  tau = NULL,
  rounding = c("nearest", "truncate", "floor", "ceiling"),
  sdp = c("fallback", "never", "always"),
  boundary_tol = 1e-8,
  on_error = c("row", "stop"),
  quiet = FALSE
) {
  on_error <- match.arg(on_error)
  sdp <- match.arg(sdp)
  if (!is.list(mats)) {
    stop("`mats` must be a list of matrices.", call. = FALSE)
  }
  # Before the loop: on_error = "row" would turn this into one error per table.
  .require_decimals(decimals, delta)
  n <- length(mats)
  ids <- names(mats)
  if (is.null(ids)) {
    ids <- as.character(seq_len(n))
  }
  ids[ids == "" | is.na(ids)] <- as.character(which(ids == "" | is.na(ids)))
  decimals <- .per_table(decimals, ids, "decimals")
  delta <- .per_table(delta, ids, "delta")
  rounding <- .rounding_per_table(if (missing(rounding)) "nearest" else rounding, ids)

  verdict <- character(n)
  tier <- character(n)
  certified <- rep(NA, n)
  boundary <- rep(NA, n)
  t_hat <- rep(NA_real_, n)
  margin <- rep(NA_real_, n)
  b_upper <- rep(NA_real_, n)
  del <- rep(NA_real_, n)
  pp <- rep(NA_integer_, n)
  r_min <- rep(NA_real_, n)
  r_max <- rep(NA_real_, n)
  r_mean <- rep(NA_real_, n)
  r_sd <- rep(NA_real_, n)
  msg <- rep(NA_character_, n)

  for (i in seq_len(n)) {
    res <- tryCatch(
      .warn_with_id(
        check_corr_psd(
          mats[[i]],
          decimals = decimals[[i]],
          delta = delta[[i]],
          tau = tau,
          rounding = rounding[[i]],
          sdp = sdp,
          boundary_tol = boundary_tol
        ),
        ids[i]
      ),
      error = function(e) e
    )
    if (inherits(res, "error")) {
      if (on_error == "stop") {
        stop(res)
      }
      verdict[i] <- "error"
      tier[i] <- NA_character_
      msg[i] <- conditionMessage(res)
      next
    }
    verdict[i] <- res$verdict
    tier[i] <- res$tier
    certified[i] <- res$certified
    boundary[i] <- isTRUE(res$boundary)
    t_hat[i] <- res$t_hat %||% NA_real_
    margin[i] <- res$margin
    b_upper[i] <- res$b_upper
    del[i] <- res$delta
    pp[i] <- res$p
    r_min[i] <- res$r_min
    r_max[i] <- res$r_max
    r_mean[i] <- res$r_mean
    r_sd[i] <- res$r_sd
    msg[i] <- paste(res$note %||% NA_character_, collapse = " ")
  }

  n_pocs <- sum(tier == "pocs", na.rm = TRUE)
  n_sdp <- sum(tier == "sdp", na.rm = TRUE)
  if (!quiet && n > 0L) {
    message(sprintf(
      "POCS escalation tier fired on %d of %d matrices (%.1f%%); SDP tier on %d.",
      n_pocs,
      n,
      100 * n_pocs / n,
      n_sdp
    ))
  }

  tibble::tibble(
    id = ids,
    verdict = verdict,
    tier = tier,
    certified = certified,
    boundary = boundary,
    margin = margin,
    b_upper = b_upper,
    delta = del,
    p = pp,
    r_min = r_min,
    r_max = r_max,
    r_mean = r_mean,
    r_sd = r_sd,
    t_hat = t_hat,
    message = msg
  )
}
