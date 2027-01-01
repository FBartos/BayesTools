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
#' @param x A vector of group labels.
#' @param expr An expression that calls `bt_match_groups()`, such as a prediction with several grouping variables.
#' @param quiet Omit the warning.
#'
#' @details
#' Each row of `data` follows one rule:
#'
#' * A fitted group keeps its number.
#' * With `NA` in a grouping variable, or without its column, the row has a new
#'   group of its own.
#' * Any other label is a new group too, and its rows share it. In nested groups,
#'   one new label makes the combination new. A warning of class
#'   `BayesTools_new_groups` names these groups, because a label can be a typing mistake.
#'
#' `bt_collect_new_groups()` evaluates `expr` and gives one warning for all
#' groups instead of one per call of `bt_match_groups()`. It omits `study = "C", estimate = "1"` if
#' `study = "C"` is new.
#'
#' Labels are compared as text. Whole numbers below 2^53 have all of their
#' digits and other numbers up to 15, so `100` and `1e+02` are one label. Elapsed times are compared in seconds and
#' clock times as instants.
#'
#' @returns `bt_group_text()` and `bt_group_key()` return a character vector with
#'   `NA` for missing labels. `bt_match_groups()` returns one integer per row. The values up
#'   to `length(fitted)` are fitted groups and larger values number the new groups.
#'   `bt_collect_new_groups()` returns the value of `expr`.
#' @examples
#' fitted <- data.frame(study = c("A", "A", "B"), estimate = c(1, 2, 1))
#' keys <- bt_group_key(fitted, c("study", "estimate"))
#' new <- data.frame(study = c("A", "A", NA, "C", "C"), estimate = c(2, NA, 1, 1, 1))
#' # warns that study C is new
#' suppressWarnings(bt_match_groups(new, c("study", "estimate"), keys))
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
#'    A match keeps its index. An unmatched complete tuple is a new group.
#' 2. Number distinct new tuples by first occurrence, starting
#'    at \eqn{K+1}. If there are \eqn{M} such tuples, the \eqn{j}th row
#'    with an incomplete tuple gets \eqn{K+M+j}.
#'
#' @section What must not change:
#' A missing column makes each tuple incomplete. Equal partial tuples
#' never share a new effect. Nested groups use the whole key.
#'
#' @section Decisions:
#' 2026-12-31-groups-in-new-data, 2027-01-01-unknown-labels-are-new-groups
#'
#' @section Checks:
#' `tests/testthat/test-groups.R`.
#' @name bt_match_groups
#' @noRd
NULL
#' @rdname bt_group_key
bt_match_groups <- function(data, columns, fitted) {
  .check_groups(data, columns)
  if (!is.character(fitted) || anyNA(fitted) || anyDuplicated(fitted)) {
    .model_stop("Supply the distinct keys of the fitted groups.", "BayesTools_invalid_group")
  }
  if (!nrow(data)) return(integer())
  data[setdiff(columns, names(data))] <- NA
  key <- bt_group_key(data, columns)
  index <- match(key, fitted)
  shared <- which(is.na(index) & !is.na(key))
  first <- shared[!duplicated(key[shared])]
  index[shared] <- length(fitted) + match(key[shared], key[first])
  if (length(first)) {
    labels <- lapply(columns, function(name) sprintf("%s = \"%s\"", name, .group_label(data[[name]][first])))
    .warn_new_groups(lapply(seq_along(first), function(i) vapply(labels, `[[`, "", i)))
  }
  single <- which(is.na(key))
  index[single] <- max(length(fitted), index, na.rm = TRUE) + seq_along(single)
  index
}

# Times as people read them. bt_group_text() gives their number of seconds.
# format() of several times adds spaces and clock times that depend on the others.
.group_label <- function(x) {
  if (inherits(x, "POSIXct")) return(vapply(seq_along(x), function(i) format(x[i], usetz = TRUE), ""))
  if (inherits(x, "difftime")) return(vapply(seq_along(x), function(i) format(x[i]), ""))
  bt_group_text(x)
}

# `groups` has the labels of each new group, one per grouping variable.
.warn_new_groups <- function(groups) {
  text <- vapply(groups, paste, "", collapse = ", ")
  shown <- paste(utils::head(text, 5L), collapse = "; ")
  if (length(text) > 5L) shown <- sprintf("%s; and %d more", shown, length(text) - 5L)
  message <- sprintf(if (length(text) == 1L) "The fitted data have no group %s. Its effect is a new draw." else
    "The fitted data have no groups %s. Their effects are new draws.", shown)
  warning(warningCondition(message, class = "BayesTools_new_groups", groups = groups, call = NULL))
}

#' @rdname bt_group_key
bt_collect_new_groups <- function(expr, quiet = FALSE) {
  groups <- list()
  value <- withCallingHandlers(expr, BayesTools_new_groups = function(w) {
    if (!quiet) groups <<- c(groups, w$groups)
    invokeRestart("muffleWarning")
  })
  if (!length(groups)) return(value)
  groups <- unique(groups)
  # a new study makes all of its estimates new
  key <- function(labels) paste(sort(labels), collapse = "\r")
  sizes <- unique(lengths(groups))
  parts <- lapply(groups, function(group) {
    unlist(lapply(sizes[sizes < length(group)], function(size) utils::combn(group, size, key)))
  })
  within <- rep(seq_along(groups), lengths(parts))[unlist(parts) %in% vapply(groups, key, "")]
  .warn_new_groups(groups[setdiff(seq_along(groups), within)])
  value
}

.check_groups <- function(data, columns) {
  if (!is.data.frame(data) || !is.character(columns) || !length(columns) || anyNA(columns) || anyDuplicated(columns)) {
    .model_stop("Supply a data frame and the names of its grouping variables.", "BayesTools_invalid_group")
  }
}
