# -----------------------------------------------------------------------------
# From a table as it is printed to numbers.
#
# All tidying of tables happens here, and only here: the functions that test a
# table take numbers and stop at everything else. Every change to a cell is listed
# in `changes`, so that it can be compared with the article. Whatever has more than
# one reading (an unknown symbol, a 2 that may be a minus sign, triangles that
# differ) is an error or is left as it is, not guessed.
# -----------------------------------------------------------------------------

.apa_key <- c("*" = 0.05, "**" = 0.01, "***" = 0.001)

# Characters that stand for the same symbol: the first of each is the form used here,
# the others are replaced by it. (Not as names of a list: R would translate those to
# the encoding of the session.) Copied text exchanges daggers and crosses freely.
.symbol_forms <- list(
  c("*", "\u2217", "\u204e", "\uff0a", "\u2731", "\u2732", "\ufe61", "\u22c6",
    "\u2605", "\u2606", "\u066d", "\u2055"),
  c("**", "\u2051"),
  c("***", "\u2042"),
  c("\u2020", "\u271d", "\u271e", "\u271f", "\u2670", "\u2671", "\u2e38", "\u16ed",
    "\u2e36", "\u2e37"),
  c("\u2021", "\u2628", "\u2e4b"),
  c("+", "\u207a", "\uff0b", "\ufe62"),
  c("#", "\uff03", "\ufe5f")
)

.minus_forms <- c("\u2212", "\u2010", "\u2011", "\u2012", "\u2013", "\u2014",
  "\u2015", "\ufe63", "\uff0d", "\u207b", "\u00ad")
.space_forms <- c("\u00a0", "\u2002", "\u2003", "\u2007", "\u2008", "\u2009",
  "\u200a", "\u202f", "\u200b", "\ufeff", "\t")
.point_forms <- c("\u00b7", "\u2219", "\u22c5", "\u2024", "\uff0e")

# One spelling for a symbol: "* *" and two asterisk operators are both "**".
.plain_symbol <- function(x) {
  x <- gsub("[[:space:]^]", "", x)
  for (forms in .symbol_forms) {
    x <- .replace_all(x, forms[-1L], forms[1L])
  }
  x[tolower(x) %in% c("ns", "n.s.", "n.s", "ns.")] <- "ns"
  x
}

# The key with plain symbols. A `+` and a dagger are the same symbol unless the key
# has both. Returns the levels, named by symbol.
.plain_key <- function(key) {
  ok <- is.numeric(key) && length(key) && !is.null(names(key)) &&
    !anyNA(key) && all(key > 0 & key < 1) && !anyNA(names(key)) &&
    all(nzchar(trimws(names(key))))
  if (!ok) {
    stop(
      "`key` must be a named vector with the significance level of each symbol, ",
      "such as c(\"*\" = .05, \"**\" = .01), or \"ignore\".",
      call. = FALSE
    )
  }
  names(key) <- .plain_symbol(enc2utf8(names(key)))
  if (anyDuplicated(names(key))) {
    stop(
      sprintf("`key` has the symbol \"%s\" more than once.",
        names(key)[duplicated(names(key))][1L]),
      call. = FALSE
    )
  }
  same <- c("+", "\u2020")
  given <- same %in% names(key)
  if (sum(given) == 1L) {
    key <- c(key, stats::setNames(key[match(same[given], names(key))], same[!given]))
  }
  key
}

# A matrix of strings, and which cells were text (numbers have lost their zeros).
.as_text <- function(table) {
  if (is.data.frame(table)) {
    is_num <- vapply(table, is.numeric, logical(1))
    rows <- if (.row_names_info(table) > 0L) rownames(table)
    text <- matrix(
      unlist(lapply(table, .as_strings), use.names = FALSE), nrow(table),
      ncol(table), dimnames = list(rows, names(table))
    )
    typed <- matrix(rep(!is_num, each = nrow(table)), nrow(table), ncol(table))
  } else if (is.matrix(table) && (is.numeric(table) || is.character(table) ||
    is.logical(table))) {
    text <- matrix(.as_strings(as.vector(table)), nrow(table), ncol(table),
      dimnames = dimnames(table))
    typed <- matrix(is.character(table), nrow(table), ncol(table))
  } else {
    stop("`table` must be a data frame or a matrix.", call. = FALSE)
  }
  list(text = text, typed = typed)
}

.as_strings <- function(x) {
  if (is.numeric(x)) {
    out <- vapply(x, format, character(1), digits = 15L, scientific = FALSE,
      decimal.mark = ".", trim = TRUE)
    out[is.na(x)] <- NA
    return(out)
  }
  x <- as.character(x)
  # Text read in a session without a UTF-8 locale does not say that it is UTF-8.
  utf8 <- !is.na(x) & validUTF8(x)
  Encoding(x[utf8]) <- "UTF-8"
  enc2utf8(x)
}

.replace_all <- function(x, forms, by) {
  for (f in forms) x <- gsub(f, by, x, fixed = TRUE)
  x
}

.is_blank <- function(x) {
  x <- trimws(.replace_all(.replace_all(x, .space_forms, " "), .minus_forms, "-"))
  is.na(x) | toupper(x) %in% c("", "-", "--", "---", ".", "NA", "N/A")
}

# Takes the variable names out of the first column, and adds the last column if it
# was left out because a lower triangle has nothing in it.
.table_layout <- function(text, typed) {
  given <- ncol(text)
  first <- if (given) text[, 1L] else character()
  words <- length(first) > 0L && !any(.is_blank(first)) &&
    all(is.na(suppressWarnings(as.numeric(first))))
  numbered <- given == nrow(text) + 1L &&
    identical(trimws(first), as.character(seq_len(nrow(text))))
  added <- FALSE
  if (numbered || (words && given %in% (nrow(text) + 0:1))) {
    rows <- trimws(first)
    short <- ncol(text) == nrow(text)
    text <- text[, -1L, drop = FALSE]
    typed <- typed[, -1L, drop = FALSE]
    rownames(text) <- rows
    if (short && all(.is_blank(text[col(text) > row(text)]))) {
      heads <- colnames(text)
      text <- cbind(text, NA_character_)
      typed <- cbind(typed, TRUE)
      if (!is.null(heads)) colnames(text) <- c(heads, rows[length(rows)])
      added <- TRUE
    }
  }
  if (nrow(text) != ncol(text) || nrow(text) < 2L) {
    stop(
      sprintf(
        paste0(
          "The table must have one column per row, apart from the variable names in ",
          "the first column; got %d rows and %d columns. Remove other ",
          "columns and rows, such as means, standard deviations and notes."
        ),
        nrow(text), given
      ),
      call. = FALSE
    )
  }
  list(text = text, typed = typed, added = added)
}

.change <- function(row, col, from, to, change) {
  if (!length(row)) {
    return(NULL)
  }
  data.frame(row = row, col = col, from = from, to = to, change = change,
    stringsAsFactors = FALSE)
}

# Splits every cell into a number and a symbol. `cells` has the row and column of
# each value of `x`. Returns the numbers as text, the symbols and the changes.
.split_cells <- function(x, cells) {
  raw <- x
  diagonal <- cells[, 1L] == cells[, 2L]
  changes <- NULL
  note <- function(which, from, to, change) {
    changes <<- rbind(changes, .change(
      cells[which, 1L], cells[which, 2L], from[which], to[which], change
    ))
  }
  blank <- .is_blank(x)
  mark <- blank & !is.na(x) & nzchar(trimws(.replace_all(x, .space_forms, " ")))
  note(mark, raw, rep("", length(x)), "read as an empty cell")
  x[blank] <- NA
  x <- trimws(.replace_all(x, .space_forms, " "))

  y <- .replace_all(x, .minus_forms, "-")
  note(!blank & y != x, x, y, "another character for the minus sign")
  x <- y
  y <- .replace_all(x, .point_forms, ".")
  y <- sub("^([-+(]*[0-9]*),([0-9])", "\\1.\\2", y)
  note(!blank & y != x, x, y, "another character for the decimal point")
  x <- y
  y <- sub("^([-+]) +(?=[0-9.])", "\\1", x, perl = TRUE)
  y <- sub("^([-+]?[0-9]*) *\\. +(?=[0-9])", "\\1.", y, perl = TRUE)
  y <- sub("^([-+]?[0-9]+) +(?=\\.[0-9])", "\\1", y, perl = TRUE)
  note(!blank & y != x, x, y, "space inside the number removed")
  x <- y
  y <- ifelse(diagonal, sub("^[(\\[] *([^])]*?) *[])]", "\\1", x, perl = TRUE), x)
  note(!blank & y != x, x, y, "parentheses removed")
  x <- y

  number <- "^[-+]?([0-9]+\\.?[0-9]*|\\.[0-9]+)([eE][-+]?[0-9]+)?"
  at <- regexpr(number, x, perl = TRUE)
  has <- !blank & at == 1L
  num <- rep(NA_character_, length(x))
  num[has] <- regmatches(x, at)[at[!is.na(at) & at > 0L] == 1L]
  symbol <- rep("", length(x))
  symbol[has] <- .plain_symbol(substring(x[has], attr(at, "match.length")[has] + 1L))
  # "ns" in place of the value
  only_ns <- !blank & !has & .plain_symbol(ifelse(blank, "", x)) == "ns"
  note(only_ns, raw, rep("", length(x)), "\"ns\" without a value, read as an empty cell")
  bad <- !blank & !has & !only_ns

  y <- sub("^\\+", "", num)
  note(has & y != num, num, y, "plus sign removed")
  num <- y
  sci <- has & grepl("e", num, ignore.case = TRUE)
  y <- num
  y[sci] <- .plain_number(num[sci])
  y <- .round_false_digits(y)
  long <- !is.na(y) & attr(y, "false_digits")
  y <- as.vector(y)
  note(sci & !long, num, y, "written without an exponent")
  note(long, num, y, "rounded to 15 significant digits")
  list(number = y, symbol = symbol, bad = bad, long = long, changes = changes)
}

.plain_number <- function(x) {
  vapply(as.numeric(x), format, character(1), digits = 15L, scientific = FALSE,
    decimal.mark = ".")
}

# Spreadsheets store .29 as 0.28999999999999998, and that is what they pass on as
# text. A double holds 15 decimal digits reliably, so digits beyond the 15th are
# not part of what was typed, and counting them would give 17 decimals for .29. The
# value is rounded, not cut off: cutting would turn .29 into .289999999999999.
.round_false_digits <- function(text) {
  digits <- gsub("[^0-9]", "", sub("e.*$", "", text, ignore.case = TRUE))
  long <- !is.na(text) & nchar(sub("^0+", "", digits)) > 15L
  text[long] <- .plain_number(text[long])
  attr(text, "false_digits") <- long
  text
}

# Number of decimals in values typed as text.
.typed_decimals <- function(text) {
  nchar(sub("^[^.]*\\.?", "", trimws(text)))
}

# One value per cell from the two triangles. `keep` is "both", "lower" or "upper".
# With "both", a cell given twice must have the same value and the same symbol.
.fold_triangles <- function(value, decimals, sig, keep, vars) {
  low <- lower.tri(value)
  if (keep != "both") {
    drop <- if (keep == "lower") upper.tri(value) else low
    value[drop] <- NA
    sig[drop] <- NA
  }
  twice <- upper.tri(value) & !is.na(value) & !is.na(t(value))
  differ <- which(twice & abs(value - t(value)) > 1e-9, arr.ind = TRUE)
  if (nrow(differ)) {
    stop(.triangles_message(value, .name_cells(differ, vars)), " Cells: ",
      .fmt_cells(.name_cells(differ, vars)),
      ". Use `triangle = \"lower\"` or \"upper\" to read one of them.",
      call. = FALSE)
  }
  marks <- which(twice & !is.na(sig) & !is.na(t(sig)) & sig != t(sig), arr.ind = TRUE)
  if (nrow(marks)) {
    stop("The two triangles have different significance symbols in cells ",
      .fmt_cells(.name_cells(marks, vars)),
      ". Use `triangle = \"lower\"` or \"upper\" to read one of them.",
      call. = FALSE)
  }
  decimals[is.na(value)] <- NA
  # Typed with a different number of decimals: the smaller one, because the wider
  # range cannot flag a valid table.
  decimals <- pmin(decimals, t(decimals), na.rm = TRUE)
  empty <- is.na(value) & !is.na(t(value)) & row(value) != col(value)
  value[empty] <- t(value)[empty]
  unmarked <- is.na(sig)
  sig[unmarked] <- t(sig)[unmarked]
  list(value = value, decimals = decimals, sig = sig, filled = empty)
}

#' Read a correlation table as it is printed
#'
#' Turns a printed correlation table into numbers: the correlations, the number of
#' decimals of each cell, and the significance level that each cell claims. The
#' functions that test a table, such as [check_corr_psd()], take only numbers, so a
#' table with text, symbols or one empty triangle goes through this function first.
#'
#' Every change to a cell is listed in `changes`. Compare it with the article
#' before you use the result.
#'
#' @section What it changes:
#' * Significance symbols after a value are removed, and their level goes to `sig`.
#' * Characters that look like a minus sign, a decimal point or a space are replaced.
#' * Dashes and `NA` are read as empty cells, and so is "ns" without a value.
#' * Values with more than 15 significant digits are rounded to 15, with a warning.
#'   Excel stores .29 as `0.28999999999999998`.
#' * An empty triangle is filled from the other one.
#' * The diagonal is set to 1. Other values there, such as reliabilities, go to
#'   `diagonal`.
#'
#' It does not guess. A cell that is not a number, or a symbol that is not in the
#' key, is an error. Impossible values such as 35 (for .35) or 2.12 (for -.12, in the
#' text of some PDFs) stay as they are, and the functions that test a table stop at
#' them.
#'
#' @section Significance symbols:
#' The default key is that of the APA: `*` for p < .05, `**` for p < .01 and `***`
#' for p < .001. A message says so when it was used, because some articles use other
#' levels, and a wrong key makes correct tables look wrong in [check_corr_stars()].
#' Take the key from the note under the table.
#'
#' Different characters for the same symbol count as one: the many Unicode asterisks
#' as `*`, and crosses as a dagger. A `+` is read as a dagger, unless the key has both.
#'
#' A value without a symbol says nothing by itself, because some tables mark only
#' selected results. With `unmarked = "ns"` you state that the table marks all
#' significant correlations. Values without a symbol are then claimed to be not
#' significant.
#'
#' @section Decimals:
#' The decimals are counted in each cell, so the values must be text: use
#' `read.csv(file, colClasses = "character")`. Numbers have lost the zeros at their
#' end. Excel drops these zeros too (.50 becomes 0.5). If no value ends in zero, the
#' count is probably too low, and a warning says so. Then use the number of decimals
#' printed in the article.
#'
#' @param table The table, as a data frame or matrix, with text or numbers. The
#'   variable names can be in the first column. Remove other columns, such as means and
#'   standard deviations.
#' @param key The significance level of each symbol, as a named vector such as
#'   `c("+" = .10, "*" = .05, "**" = .01)`. `NULL` (default) uses the APA levels.
#'   `"ignore"` removes all symbols without reading them; `sig` is then empty.
#' @param unmarked What a value without a symbol means: `"unknown"` (default), or
#'   `"ns"` if the table marks all significant correlations.
#' @param triangle Which triangle to read. `"both"` (default) uses the one that is
#'   filled, and stops if both are filled and differ. Use `"lower"` or `"upper"`
#'   if they hold different things, such as two samples.
#' @return A list of class `corr_table`:
#'   * `R`: the correlations, a symmetric matrix with ones on the diagonal and `NA`
#'     for empty cells;
#'   * `decimals`: the number of decimals of each cell, a matrix, or `NULL` if the
#'     table has numbers rather than text;
#'   * `sig`: the significance level of each cell, a matrix: the level of its symbol,
#'     1 for "not significant", and `NA` if the table does not say;
#'   * `diagonal`, `diagonal_decimals`: the values printed on the diagonal and their
#'     decimals, with 1 and `Inf` for empty cells. `NULL` if there are only ones;
#'   * `changes`: a data frame with every change (`row`, `col`, `from`, `to`,
#'     `change`). Changes to a whole triangle have `NA` as `row` and `col`;
#'   * `key`: the levels used, and `key_assumed`: whether the APA default was used;
#'   * `notes`: what to check in the article.
#' @examples
#' printed <- data.frame(
#'   variable = c("1. Stress", "2. Mood", "3. Sleep"),
#'   `1` = c("(.85)", "-.42***", ".10"),
#'   `2` = c("", "(.79)", ".25*"),
#'   `3` = c("", "", "-"),
#'   check.names = FALSE
#' )
#' tab <- parse_corr_table(printed)
#' tab
#' check_corr_psd(tab$R, decimals = tab$decimals)
#'
#' # The reliabilities on the diagonal
#' check_disattenuated_psd(tab$R, tab$diagonal, decimals = tab$decimals,
#'                         reliability_decimals = tab$diagonal_decimals)
#'
#' # Do the stars fit the correlations and the sample size?
#' check_corr_stars(tab$R, tab$sig, n = 80, tails = 2, decimals = tab$decimals)
#' @seealso [check_corr_psd()], [check_corr_stars()], [check_corr_input()]. The tutorial
#'   [Checking a printed table, step by step](https://ianhussey.github.io/port/articles/checking-a-printed-table.html).
#' @export
parse_corr_table <- function(table, key = NULL, unmarked = c("unknown", "ns"),
                             triangle = c("both", "lower", "upper")) {
  unmarked <- match.arg(unmarked)
  triangle <- match.arg(triangle)
  ignore <- identical(key, "ignore")
  assumed <- is.null(key)
  levels <- if (!ignore) .plain_key(if (assumed) .apa_key else key)
  if (ignore && unmarked == "ns") {
    stop("`unmarked = \"ns\"` needs the significance symbols, so it cannot be used ",
      "with `key = \"ignore\"`.", call. = FALSE)
  }

  table <- .as_text(table)
  layout <- .table_layout(table$text, table$typed)
  text <- layout$text
  p <- nrow(text)
  vars <- .table_vars(text)
  if (.same_set_other_order(rownames(text), colnames(text))) {
    stop("The rows are in another order than the columns. Use the same order for both.",
      call. = FALSE)
  }

  used <- switch(triangle, both = matrix(TRUE, p, p),
    lower = row(text) >= col(text), upper = row(text) <= col(text))
  text[!used] <- NA
  cells <- cbind(as.vector(row(text)), as.vector(col(text)))
  parts <- .split_cells(as.vector(text), cells)
  if (any(parts$bad)) {
    .stop_cells("not a number", text, parts$bad, cells, vars,
      " Put one value in each cell, with at most a significance symbol after it.")
  }
  as_table <- function(x) matrix(x, p, p)
  value <- as_table(as.numeric(parts$number))
  symbol <- parts$symbol

  # --- symbols ---------------------------------------------------------------
  marked <- nzchar(symbol)
  known <- c(levels, ns = 1)
  if (!ignore && any(marked & !symbol %in% names(known))) {
    unknown <- marked & !symbol %in% names(known)
    .stop_cells("a number with something that is not in the key", text, unknown,
      cells, vars, paste0(
        " Give the level of each symbol, from the note under the table, for example ",
        "`key = c(\"*\" = .05, \"**\" = .01)`. `key = \"ignore\"` removes all symbols."
      ))
  }
  sig <- as_table(if (ignore) NA_real_ else unname(known[match(symbol, names(known))]))
  symbols <- .change(cells[marked, 1L], cells[marked, 2L], as.vector(text)[marked],
    parts$number[marked],
    if (ignore) "symbol removed" else "significance symbol moved to `sig`")

  # --- triangles and diagonal ------------------------------------------------
  decimals <- as_table(.typed_decimals(parts$number))
  printed <- diag(value)
  printed_decimals <- diag(decimals)
  diag(value) <- diag(sig) <- NA
  folded <- .fold_triangles(value, decimals, sig, triangle, vars)
  R <- folded$value
  if (all(is.na(R))) {
    stop("The table has no correlations off the diagonal.", call. = FALSE)
  }
  sig <- folded$sig
  sig[is.na(R)] <- NA
  if (unmarked == "ns") {
    sig[is.na(sig) & !is.na(R)] <- 1
  }
  diag(sig) <- NA
  diag(R) <- 1
  other <- which(!is.na(printed) & printed != 1)
  fill <- .fill_changes(folded$filled, R)
  changes <- rbind(
    if (layout$added) {
      .change(NA_integer_, p, "", "", "empty last column added")
    },
    parts$changes, symbols, fill,
    .change(other, other, parts$number[cells[, 1L] == cells[, 2L]][other],
      rep("1", length(other)), "value on the diagonal moved to `diagonal`"),
    if (anyNA(printed)) {
      .change(NA_integer_, NA_integer_, "", "1", "empty cells on the diagonal set to 1")
    }
  )
  changes <- changes %||% data.frame(row = integer(), col = integer(),
    from = character(), to = character(), change = character(),
    stringsAsFactors = FALSE)
  rownames(changes) <- NULL

  # --- decimals --------------------------------------------------------------
  is_typed <- layout$typed & !is.na(as_table(parts$number)) & row(R) != col(R)
  is_number <- !layout$typed & !is.na(as_table(parts$number)) & row(R) != col(R)
  D <- NULL
  if (any(is_typed) && !any(is_number)) {
    D <- folded$decimals
    diag(D) <- NA
    D[is.na(D)] <- max(D, na.rm = TRUE)
  }
  out_diagonal <- out_decimals <- NULL
  if (length(other)) {
    out_diagonal <- ifelse(is.na(printed), 1, printed)
    typed <- diag(layout$typed)
    if (all(typed[other])) {
      out_decimals <- ifelse(out_diagonal == 1, Inf, printed_decimals)
    }
  }

  notes <- c(
    .number_note(any(is_number)),
    .false_digits_note(as_table(parts$long), vars),
    .lost_zeros_note(as_table(parts$number), is_typed, R, D, vars),
    if (unmarked == "ns" && !any(sig < 1, na.rm = TRUE)) {
      paste0(
        "No value has a significance symbol, so `unmarked = \"ns\"` claims that no ",
        "correlation is significant."
      )
    }
  )
  names_out <- .table_names(text)
  dimnames(R) <- dimnames(sig) <- names_out
  if (!is.null(D)) dimnames(D) <- names_out
  assumed <- assumed && any(!is.na(sig) & sig < 1)
  out <- structure(
    list(
      R = R, decimals = D, sig = sig, diagonal = out_diagonal,
      diagonal_decimals = out_decimals, changes = changes, key = levels,
      key_assumed = assumed, notes = notes %||% character()
    ),
    class = "corr_table"
  )
  if (assumed) {
    message(
      "Significance symbols read with the APA levels: * p < .05, ** p < .01, ",
      "*** p < .001. Check the note under the table, and set `key` if it differs."
    )
  }
  if (length(notes)) {
    warning(structure(
      class = c("corr_input_warning", "warning", "condition"),
      list(message = paste0("Check the table. ", paste(notes, collapse = "\n")),
        call = NULL)
    ))
  }
  out
}

.stop_cells <- function(what, text, which, cells, vars, advice) {
  bad <- unique(as.vector(text)[which])
  idx <- .name_cells(cells[which, , drop = FALSE], vars)
  stop(
    sprintf(
      "%d %s %s: %s. Cells (row, column): %s.%s", sum(which),
      if (sum(which) == 1L) "cell is" else "cells are", what,
      paste0("\"", utils::head(bad, 5L), "\"", collapse = ", "),
      .fmt_cells(idx), advice
    ),
    call. = FALSE
  )
}

# A whole triangle that was empty is one change, single cells are listed.
.fill_changes <- function(filled, R) {
  whole <- "filled from the other triangle"
  given <- !is.na(R)
  for (side in c("upper", "lower")) {
    tri <- if (side == "upper") upper.tri(R) else lower.tri(R)
    if (any(filled & tri) && all(filled[tri & given])) {
      return(.change(NA_integer_, NA_integer_, "", "",
        sprintf("empty %s triangle %s", side, whole)))
    }
  }
  at <- which(filled, arr.ind = TRUE)
  .change(unname(at[, 1L]), unname(at[, 2L]), rep("", nrow(at)),
    as.character(R[at]), whole)
}

.table_names <- function(text) {
  if (is.null(.table_vars(text))) {
    return(NULL)
  }
  heads <- colnames(text)
  rows <- rownames(text)
  list(rows %||% heads, heads %||% rows)
}

# --- notes -------------------------------------------------------------------

.number_note <- function(any_number) {
  if (any_number) {
    paste0(
      "The table has numbers rather than text, and numbers have lost the zeros at ",
      "their end, so the decimals were not counted. Set `decimals` to the number ",
      "printed in the article."
    )
  }
}

.false_digits_note <- function(long, vars) {
  if (!any(long)) {
    return(NULL)
  }
  long <- long | t(long)
  at <- which(long & upper.tri(long, diag = TRUE), arr.ind = TRUE)
  paste0(
    "Values with more than 15 digits, as Excel stores them (0.28999999999999998 for ",
    ".29), were rounded to 15 digits. Cells: ", .fmt_cells(.name_cells(at, vars)),
    ". Excel also drops zeros at the end, so take the decimals from the article."
  )
}

# .5 among values with two decimals: a zero was lost at the end (.50) or after the
# point (.05). If no value ends in zero, a spreadsheet has dropped them all.
.lost_zeros_note <- function(number, typed, R, D, vars) {
  if (is.null(D)) {
    return(NULL)
  }
  up <- upper.tri(R)
  use <- up & !is.na(R) & R != 0 & abs(R) != 1 & abs(R) < 2
  if (sum(use) < 4L) {
    return(NULL)
  }
  usual <- stats::median(D[use])
  short <- use & D < usual
  if (!any(short)) {
    return(NULL)
  }
  keeps_zeros <- any(typed & grepl("\\.[0-9]*0$", number))
  at <- .fmt_cells(.name_cells(which(short, arr.ind = TRUE), vars))
  if (keeps_zeros) {
    sprintf(
      paste0(
        "Values typed with fewer decimals than the others, such as %s. A zero may be ",
        "missing at the end (.5 for .50) or after the point (.5 for .05). Cells: %s."
      ),
      format(R[short][1L]), at
    )
  } else {
    sprintf(
      paste0(
        "Some values have fewer decimals than the others, and none ends in zero. ",
        "Spreadsheets drop such zeros (.50 becomes 0.5), so the count is probably too ",
        "low there, and errors can be missed. Set `decimals` to the number printed in ",
        "the article. Cells: %s."
      ),
      at
    )
  }
}

.n_cells <- function(n) sprintf(" (%d %s)", as.integer(n), ifelse(n == 1, "cell", "cells"))

#' @export
print.corr_table <- function(x, ...) {
  cat(sprintf("<corr_table>  %d variables\n", nrow(x$R)))
  off <- upper.tri(x$R)
  cat(sprintf("  correlations : %d of %d cells\n", sum(!is.na(x$R[off])), sum(off)))
  cat("  decimals     :", if (is.null(x$decimals)) {
    "not known (numbers, not text)"
  } else {
    d <- table(x$decimals[off & !is.na(x$R)])
    if (length(d) == 1L) names(d) else {
      paste(paste0(names(d), .n_cells(d)), collapse = ", ")
    }
  }, "\n")
  s <- table(x$sig[off])
  if (length(s)) {
    label <- ifelse(names(s) == "1", "not significant", paste("p <", names(s)))
    cat("  significance :",
      paste(paste0(label, .n_cells(s)), collapse = ", "), "\n")
    if (isTRUE(x$key_assumed)) {
      cat("                 APA levels assumed, check the note under the table\n")
    }
  }
  if (!is.null(x$diagonal)) {
    cat("  diagonal     :", paste(utils::head(format(x$diagonal), 8L), collapse = " "),
      if (length(x$diagonal) > 8L) "...", "\n")
  }
  if (nrow(x$changes)) {
    cat("  changes, listed in `$changes`:\n")
    n <- table(factor(x$changes$change, unique(x$changes$change)))
    single <- is.na(x$changes$row[match(names(n), x$changes$change)])
    cat(sprintf("    %s%s\n", names(n),
      ifelse(single, "", sprintf(" (%d)", as.integer(n)))), sep = "")
  } else {
    cat("  changes      : none\n")
  }
  for (note in x$notes) {
    cat(strwrap(note, width = 76, initial = "  ! ", prefix = "    "), sep = "\n")
  }
  invisible(x)
}
