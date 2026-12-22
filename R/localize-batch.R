# -----------------------------------------------------------------------------
# Batch fault-localization over a corpus.
# -----------------------------------------------------------------------------

.implicated_str <- function(lf) {
  cells <- lf$implicated$cells
  var <- lf$implicated$variable
  parts <- character(0)
  if (!is.null(var)) {
    parts <- c(parts, paste("var", .var_label(var, lf$vars)))
  }
  if (!is.null(cells) && nrow(cells) > 0L) {
    parts <- c(
      parts,
      paste(
        .cell_label(cells, lf$vars),
        collapse = if (is.null(lf$vars)) " " else ", "
      )
    )
  }
  if (length(parts) == 0L) NA_character_ else paste(parts, collapse = "; ")
}

#' Batch fault localization over a list of matrices
#'
#' Run [localize_psd_fault()] over a corpus and collect the localization
#' verdicts in a tidy table. A per-class summary of how often each verdict
#' occurs is logged as a message.
#'
#' @param mats A (optionally named) list of correlation matrices.
#' @param decimals,delta,verify,sparse_k,rounding Passed to
#'   [localize_psd_fault()]. `decimals`, `delta` and `rounding` can be one
#'   value for all tables, or a vector or list with one per table, in the order of
#'   `mats` or with its names. A matrix with decimals per cell for each table goes
#'   in a list.
#' @param on_error How to handle a matrix that fails: `"row"` (default)
#'   records a verdict of `"error"` with the message; `"stop"` re-raises the
#'   error. As in [check_corr_psd_batch()].
#' @param quiet If `TRUE`, suppress the verdict-class summary message.
#'
#' @return A [tibble][tibble::tibble] with columns `id`, `verdict`,
#'   `implicated`, `severity_max`, `severity_frob`, and `message`.
#' @examples
#' triad <- matrix(c(1, 0.9, 0.9, 0.9, 1, -0.9, 0.9, -0.9, 1), 3, 3)
#' ok <- matrix(c(1, 0.3, 0.2, 0.3, 1, 0.4, 0.2, 0.4, 1), 3, 3)
#' localize_psd_fault_batch(list(triad = triad, ok = ok), decimals = 2)
#' @seealso [localize_psd_fault()]
#' @export
localize_psd_fault_batch <- function(
  mats,
  decimals = NULL,
  delta = NULL,
  verify = TRUE,
  sparse_k = 3L,
  rounding = c("nearest", "truncate", "floor", "ceiling"),
  on_error = c("row", "stop"),
  quiet = FALSE
) {
  on_error <- match.arg(on_error)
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
  implicated <- character(n)
  smax <- rep(NA_real_, n)
  sfrob <- rep(NA_real_, n)
  msg <- rep(NA_character_, n)

  for (i in seq_len(n)) {
    lf <- tryCatch(
      .warn_with_id(
        localize_psd_fault(
          mats[[i]],
          decimals = decimals[[i]],
          delta = delta[[i]],
          verify = verify,
          sparse_k = sparse_k,
          rounding = rounding[[i]]
        ),
        ids[i]
      ),
      error = function(e) e
    )
    if (inherits(lf, "error")) {
      if (on_error == "stop") {
        stop(lf)
      }
      verdict[i] <- "error"
      msg[i] <- conditionMessage(lf)
      next
    }
    verdict[i] <- lf$verdict
    implicated[i] <- .implicated_str(lf)
    smax[i] <- lf$severity$severity_max
    sfrob[i] <- lf$severity$severity_frob
    msg[i] <- if (length(lf$notes)) lf$notes[1] else NA_character_
  }

  if (!quiet && n > 0L) {
    tab <- table(verdict)
    message(
      "Localization verdict classes: ",
      paste(sprintf("%s=%d", names(tab), as.integer(tab)), collapse = ", ")
    )
  }

  tibble::tibble(
    id = ids,
    verdict = verdict,
    implicated = implicated,
    severity_max = smax,
    severity_frob = sfrob,
    message = msg
  )
}
