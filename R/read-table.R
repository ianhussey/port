# -----------------------------------------------------------------------------
# Taking in a table of numbers, for every function that tests one, and naming its
# variables. Text is refused here; parse_corr_table() turns it into numbers.
# -----------------------------------------------------------------------------

# Returns the table as a numeric matrix with its names, and the variable names for
# the output (NULL if it has none).
.numeric_table <- function(R) {
  if (inherits(R, "corr_table")) {
    stop("Give the correlations themselves: for `x <- parse_corr_table(...)`, use ",
      "`x$R`, with `decimals = x$decimals`.", call. = FALSE)
  }
  text <- .text_problem(R)
  if (!is.null(text)) {
    stop(text$message, if (nzchar(text$cells)) sprintf(" Cells: %s.", text$cells),
      call. = FALSE)
  }
  if (is.data.frame(R)) {
    R <- as.matrix(R)
  }
  if (is.matrix(R) && is.logical(R) && all(is.na(R))) {
    storage.mode(R) <- "double"
  }
  list(R = R, vars = if (is.matrix(R)) .table_vars(R))
}

# A constant matrix of decimals (or half-widths) is the same as one number, for
# which there are quicker methods.
.one_if_equal <- function(x) {
  if (is.matrix(x) && is.numeric(x) && nrow(x) > 1L && !anyNA(x) &&
    all(x == x[1L])) {
    x[[1L]]
  } else {
    x
  }
}

# Names worth printing: the row names, usually the longer labels, or else the column
# names. Names that only repeat the position (1, V1, X1) and incomplete names are not
# used.
.table_vars <- function(R) {
  for (v in list(rownames(R), colnames(R))) {
    if (is.null(v)) next
    v <- trimws(v)
    if (!anyNA(v) && all(v != "") && any(sub("^[VX]", "", v) != seq_along(v))) {
      return(v)
    }
  }
  NULL
}

# "(1,2)", or "(1,2) age & income" for a table with names. `idx` has one cell per row.
.cell_label <- function(idx, vars = NULL) {
  out <- sprintf("(%d,%d)", as.integer(idx[, 1L]), as.integer(idx[, 2L]))
  if (is.null(vars)) out else paste(out, vars[idx[, 1L]], "&", vars[idx[, 2L]])
}

# "3", or "3 (income)".
.var_label <- function(k, vars = NULL) {
  if (is.null(vars)) as.character(k) else sprintf("%d (%s)", as.integer(k), vars[k])
}

# Names for result columns, NA for a table without names.
.var_names <- function(k, vars = NULL) {
  if (is.null(vars)) rep(NA_character_, length(k)) else vars[k]
}

# Cells given by position or by variable name, as positions.
.match_cells <- function(cells, R) {
  if (!is.character(cells)) {
    return(cells)
  }
  at <- match(cells, rownames(R))
  at[is.na(at)] <- match(cells, colnames(R))[is.na(at)]
  if (anyNA(at)) {
    stop(sprintf("`cells`: no variable is named \"%s\".", cells[is.na(at)][1L]),
      call. = FALSE)
  }
  dim(at) <- dim(cells)
  at
}

# --- settings per table, for the batch functions -----------------------------

# One value for all tables (a single value or a matrix), or a vector or list with
# one per table. Returns a list with one per table.
.per_table <- function(x, ids, arg) {
  n <- length(ids)
  if (is.null(x) || is.matrix(x) || (length(x) == 1L && !is.list(x))) {
    return(rep(list(x), n))
  }
  if (length(x) != n) {
    stop(
      sprintf(
        "`%s` must be one value for all tables, or one per table (%d); got %d.",
        arg, n, length(x)
      ),
      call. = FALSE
    )
  }
  if (!is.null(names(x)) && !identical(names(x), ids)) {
    if (anyDuplicated(names(x)) || !setequal(names(x), ids)) {
      stop(sprintf("The names of `%s` are not those of `mats`.", arg), call. = FALSE)
    }
    x <- x[ids]
  }
  unname(as.list(x))
}

.rounding_per_table <- function(rounding, ids) {
  rules <- c("nearest", "truncate", "floor", "ceiling")
  out <- .per_table(rounding, ids, "rounding")
  ok <- vapply(out, function(x) is.character(x) && length(x) == 1L && x %in% rules,
    logical(1))
  if (!all(ok)) {
    stop("`rounding` must be ", paste0("\"", rules, "\"", collapse = ", "), ".",
      call. = FALSE)
  }
  out
}
