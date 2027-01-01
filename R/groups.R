#' Match the groups of new data to the fitted groups
#'
#' `bt_group_text()` gives each group label one text and `bt_group_key()` each
#' combination of grouping variables.
#' `bt_match_groups()` finds the group of every row of new data. Packages use
#' them to decide which rows of `predict(newdata = )` have a fitted random effect.
#'
#' @param data A data frame.
#' @param columns Names of the grouping variables. Nested groups have several,
#'   such as `c("study", "estimate")`.
#' @param fitted Keys of the fitted groups from `bt_group_key()`, without duplicates.
#' @param new_groups Labels of new groups that several rows of `data` share.
#' @param x A vector of group labels.
#'
#' @details
#' Each row of `data` follows one rule:
#'
#' * A fitted group keeps its number.
#' * With `NA` in a grouping variable, or without its column, the row has a new
#'   group of its own.
#' * Rows with the same label from `new_groups` share one new group. In nested
#'   groups, one new label makes the combination new. A label in `new_groups` is
#'   new in every grouping variable, so do not use a label of a fitted group.
#' * Any other label is an error, because it can be a typing mistake.
#'
#' Labels are compared as text. Whole numbers below 2^53 have all of their
#' digits and other numbers up to 15, so `100` and `1e+02` are one label. Elapsed times are compared in seconds and
#' clock times as instants.
#'
#' @returns `bt_group_text()` and `bt_group_key()` return a character vector with
#'   `NA` for missing labels. `bt_match_groups()` returns one integer per row. The values up
#'   to `length(fitted)` are fitted groups and larger values number the new groups.
#' @examples
#' fitted <- data.frame(study = c("A", "A", "B"), estimate = c(1, 2, 1))
#' keys <- bt_group_key(fitted, c("study", "estimate"))
#' new <- data.frame(study = c("A", "A", NA, "C", "C"), estimate = c(2, NA, 1, 1, 1))
#' bt_match_groups(new, c("study", "estimate"), keys, new_groups = "C")
bt_group_key <- function(data, columns) {
  .check_groups(data, columns)
  if (!all(columns %in% names(data))) {
    .model_stop(sprintf("Unknown grouping variable '%s'.", setdiff(columns, names(data))[1L]), "BayesTools_invalid_group")
  }
  if (!nrow(data)) return(character())
  parts <- lapply(columns, function(name) bt_group_text(data[[name]]))
  key <- do.call(paste, c(lapply(parts, function(x) paste0(nchar(x), ":", x)), list(sep = "|")))
  key[Reduce(`|`, lapply(parts, is.na))] <- NA_character_
  key
}

# Text to 15 digits, and to 16 for whole numbers such as long IDs: elapsed times in seconds, times as instants, and the digits
# of a number such as 1e+05, which R writes for a double and not for an integer.
#' @rdname bt_group_key
bt_group_text <- function(x) {
  if (!is.atomic(x) || !is.null(dim(x))) .model_stop("Supply a vector of group labels.", "BayesTools_invalid_group")
  if (inherits(x, "difftime")) x <- as.numeric(x, units = "secs")
  if (inherits(x, "POSIXct")) x <- as.numeric(x)
  # The options scipen and OutDec change as.character().
  text <- if (is.double(x) && !is.object(x)) {
    whole <- is.finite(x) & x == trunc(x) & abs(x) < 2^53
    sprintf(c("%.15g", "%.0f")[1L + whole], x)
  } else as.character(x)
  text[is.na(x)] <- NA_character_
  power <- grep("^-?[0-9]+([.][0-9]+)?e[+-][0-9]+$", text)
  number <- as.numeric(text[power])
  text[power] <- sprintf(c("%.15g", "%.0f")[1L + (number == trunc(number))], number)
  text
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Shared random effects in prediction
#'
#' Identify the fitted or new group of each prediction row.
#'
#' @section Model and estimand of group membership:
#' At a grouping level used in prediction, let \eqn{u_1,\ldots,u_K} be the
#' fitted effects. Return indices \eqn{g_i} so that row \eqn{i} uses
#' \eqn{u_{g_i}}. An index above \eqn{K} denotes one new effect shared
#' by exactly the rows assigned that index. The consumer draws the effects.
#'
#' @section Derivation:
#' 1. Match the complete tuple from `bt_group_key()` against `fitted`.
#'    A match keeps its index. An unmatched complete tuple needs at least
#'    one label in `new_groups`. Reject conflicting declarations.
#' 2. Number distinct declared new tuples by first occurrence, starting
#'    at \eqn{K+1}. If there are \eqn{M} such tuples, the \eqn{j}th row
#'    with an incomplete tuple gets \eqn{K+M+j}.
#'
#' @section What must not change:
#' A missing column makes each tuple incomplete. Equal partial tuples
#' never share a new effect. Nested groups use the whole key.
#'
#' @section Decisions:
#' 2026-12-31-groups-in-new-data
#'
#' @section Checks:
#' `tests/testthat/test-groups.R`.
#' @name bt_match_groups
#' @noRd
NULL
#' @rdname bt_group_key
bt_match_groups <- function(data, columns, fitted, new_groups = NULL) {
  .check_groups(data, columns)
  if (!is.character(fitted) || anyNA(fitted) || anyDuplicated(fitted)) {
    .model_stop("Supply the distinct keys of the fitted groups.", "BayesTools_invalid_group")
  }
  new_groups <- if (is.null(new_groups)) character() else bt_group_text(new_groups)
  if (anyNA(new_groups)) .model_stop("'new_groups' lists labels. Use NA in the data for a new group per row.", "BayesTools_invalid_group")
  if (!nrow(data)) return(integer())
  data[setdiff(columns, names(data))] <- NA
  key <- bt_group_key(data, columns)
  labels <- vapply(columns, function(name) bt_group_text(data[[name]]), character(nrow(data)))
  dim(labels) <- c(nrow(data), length(columns))
  declared <- rowSums(matrix(labels %in% new_groups, nrow(data))) > 0L
  index <- match(key, fitted)
  show <- function(row) paste(sprintf("%s = \"%s\"", columns, labels[row, ]), collapse = ", ")
  wrong <- which(!is.na(index) & declared)
  if (length(wrong)) {
    .model_stop(sprintf("The group %s is in 'new_groups' and in the fitted data.", show(wrong[1L])), "BayesTools_invalid_group")
  }
  unknown <- which(is.na(index) & !is.na(key) & !declared)
  if (length(unknown)) {
    .model_stop(sprintf(paste("The fitted data have no group %s. Use NA for a new group,",
                              "or list the label in 'new_groups' if several rows share the new group."), show(unknown[1L])),
                "BayesTools_unknown_group")
  }
  shared <- which(is.na(index) & !is.na(key))
  index[shared] <- length(fitted) + match(key[shared], unique(key[shared]))
  single <- which(is.na(key))
  index[single] <- max(length(fitted), index, na.rm = TRUE) + seq_along(single)
  index
}

.check_groups <- function(data, columns) {
  if (!is.data.frame(data) || !is.character(columns) || !length(columns) || anyNA(columns) || anyDuplicated(columns)) {
    .model_stop("Supply a data frame and the names of its grouping variables.", "BayesTools_invalid_group")
  }
}
