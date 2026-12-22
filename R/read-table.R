# -----------------------------------------------------------------------------
# Reading a table as it is printed, for every function that tests one: numbers or
# text, one triangle or both, with or without names and a filled diagonal.
# -----------------------------------------------------------------------------

# Returns a list with
#   R         the table as a numeric matrix, with its names
#   text      the values as typed (a character matrix), or NULL for numbers. Its
#             attribute "false_digits" marks the values .round_false_digits() changed
#   vars      variable names for the output, or NULL
#   decimals  the number of decimals typed, for text: one number, or a matrix if
#             the cells differ; otherwise NULL
#   diagonal_decimals  the same for reliabilities typed on the diagonal, `Inf` for
#             variables without one
# Input that is not a table is returned as it is, for the validation to refuse.
.read_table <- function(R) {
  typed_everywhere <- TRUE
  if (is.data.frame(R)) {
    is_text <- vapply(R, function(x) is.character(x) || is.factor(x), logical(1))
    if (any(is_text)) {
      # as.matrix() would pad the numeric columns with zeros
      blank <- vapply(R, function(x) all(is.na(x)), logical(1))
      typed_everywhere <- all(is_text | blank)
      rows <- if (.row_names_info(R) > 0L) rownames(R)
      R <- matrix(
        unlist(lapply(R, as.character), use.names = FALSE), nrow(R), ncol(R),
        dimnames = list(rows, names(R))
      )
    } else {
      R <- as.matrix(R)
    }
  }
  out <- list(R = R, text = NULL, vars = NULL, decimals = NULL,
    diagonal_decimals = NULL)
  if (!is.matrix(R)) {
    return(out)
  }
  text <- NULL
  if (is.character(R)) {
    R <- .names_column(R)
    text <- .round_false_digits(.clean_text(R))
    num <- suppressWarnings(as.numeric(text))
    bad <- !is.na(text) & is.na(num)
    if (any(bad)) {
      stop(
        sprintf("`R` contains a value that is not a number: \"%s\".",
          R[bad][1L]),
        call. = FALSE
      )
    }
    R <- matrix(num, nrow(R), ncol(R), dimnames = dimnames(R))
  } else if (all(is.na(R))) {
    storage.mode(R) <- "double"
  }
  out$R <- R
  if (!is.numeric(R) || nrow(R) != ncol(R) || nrow(R) < 2L) {
    return(out)
  }

  if (!is.null(text) && typed_everywhere) {
    out[c("decimals", "diagonal_decimals")] <- .decimals_from_text(text)
  }
  # One triangle is enough, and an empty diagonal means 1. NaN is not an empty cell.
  empty <- is.na(R) & !is.nan(R)
  up <- upper.tri(R)
  low <- lower.tri(R)
  fill <- if (all(empty[up]) && !all(empty[low])) {
    up
  } else if (all(empty[low]) && !all(empty[up])) {
    low
  }
  if (!is.null(fill)) {
    R[fill] <- t(R)[fill]
    if (!is.null(text)) text[fill] <- t(text)[fill]
  }
  if (all(diag(empty))) {
    diag(R) <- 1
  }
  out$R <- R
  out$text <- text
  out$vars <- .table_vars(R)
  out
}

# A first column with the variable names, as a table read from a file has it.
.names_column <- function(R) {
  if (ncol(R) != nrow(R) + 1L) {
    return(R)
  }
  first <- .clean_text(R[, 1L, drop = FALSE])
  if (anyNA(first) || !all(is.na(suppressWarnings(as.numeric(first))))) {
    return(R)
  }
  rows <- trimws(R[, 1L])
  R <- R[, -1L, drop = FALSE]
  rownames(R) <- rows
  R
}

# Marks that printed tables put around numbers: a typographic minus sign,
# significance stars, and a dash for an empty cell.
.clean_text <- function(R) {
  # Text read in a session without a UTF-8 locale does not say that it is UTF-8.
  x <- as.vector(R)
  utf8 <- !is.na(x) & validUTF8(x)
  Encoding(x[utf8]) <- "UTF-8"
  x <- enc2utf8(x)
  x <- gsub("\u00a0", " ", x, fixed = TRUE)
  for (dash in c("\u2212", "\u2013", "\u2014")) {
    x <- gsub(dash, "-", x, fixed = TRUE)
  }
  x <- trimws(sub("[ *]+$", "", x))
  x[x %in% c("", "-", "--", "NA")] <- NA
  matrix(x, nrow(R), ncol(R))
}

# Spreadsheets store .29 as 0.28999999999999998, and that is what they pass on as
# text. A double holds 15 decimal digits reliably, so digits beyond the 15th are
# not part of what was typed, and counting them would give 17 decimals for .29. The
# value is rounded, not cut off: cutting would turn .29 into .289999999999999.
.round_false_digits <- function(text) {
  digits <- gsub("[^0-9]", "", sub("e.*$", "", text, ignore.case = TRUE))
  long <- !is.na(text) & nchar(sub("^0+", "", digits)) > 15L
  num <- suppressWarnings(as.numeric(text[long]))
  long[long] <- !is.na(num)
  text[long] <- vapply(num[!is.na(num)], format, character(1),
    digits = 15L, scientific = FALSE, decimal.mark = ".")
  attr(text, "false_digits") <- if (any(long)) long
  text
}

# Decimals per cell. If a value is typed in both triangles with a different number
# of decimals, the smaller one is used: the wider range cannot flag a valid table.
.decimals_from_text <- function(text) {
  if (any(grepl("e", text, ignore.case = TRUE))) {
    return(list(NULL, NULL))
  }
  D <- matrix(.typed_decimals(text), nrow(text))
  D[is.na(text)] <- NA
  on_diagonal <- diag(D)
  on_diagonal[is.na(on_diagonal) | as.numeric(diag(text)) == 1] <- Inf
  off <- upper.tri(D) | lower.tri(D)
  D <- pmin(D, t(D), na.rm = TRUE)
  used <- D[off & !is.na(D)]
  if (!length(used)) {
    return(list(NULL, on_diagonal))
  }
  D[!off | is.na(D)] <- max(used)
  list(if (length(unique(used)) == 1L) used[1L] else D, on_diagonal)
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

# The precision to use: what the caller declared, or else what was typed.
.table_decimals <- function(tab, decimals, delta = NULL) {
  if (is.null(decimals) && is.null(delta)) tab$decimals else decimals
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

# Without `decimals` and `delta` only tables given as text can be tested.
.require_batch_decimals <- function(mats, decimals, delta) {
  typed <- vapply(mats, function(R) {
    is.character(R) || (is.data.frame(R) && !all(vapply(R, is.numeric, logical(1))))
  }, logical(1))
  if (!any(typed)) {
    .require_decimals(decimals, delta)
  }
  invisible()
}
