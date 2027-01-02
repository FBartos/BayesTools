.hypothesis_invalid <- function(message) {
  stop(errorCondition(message, class = c("BayesTools_hypothesis_statement","bt_error"), call = NULL))
}

#' @rdname bt_affine
#' @order 4
bt_hypothesis_error <- function(message) .hypothesis_invalid(message)

# Find operators outside level selectors and quoted display labels. In
# particular the equals sign in g:h[g=A,h=B] belongs to the selector.
#' @rdname bt_affine
#' @order 2
bt_tokens <- function(statement, pattern, outside = FALSE, labels = NULL) {
  if (!is.character(statement) || length(statement)!=1L || is.na(statement) || !nzchar(trimws(statement)) ||
      !is.character(pattern) || length(pattern)!=1L || is.na(pattern) || !nzchar(pattern) ||
      (!isTRUE(outside) && !isFALSE(outside))) .hypothesis_invalid("Supply one statement and operator pattern.")
  chars <- strsplit(statement, "", fixed = TRUE)[[1L]]
  masked <- chars
  # an operator within a printed name such as I(x > 0)[TRUE] is not one
  named <- .label_matches(statement, labels)
  quote <- ""
  depth <- parentheses <- 0L
  i <- 1L
  n <- length(chars)
  while (i <= n) {
    ch <- chars[i]
    if (i %in% named$start) {
      end <- i + named$length[match(i, named$start)]
      masked[seq(i, end - 1L)] <- "_"
      i <- end
      next
    }
    if (nzchar(quote)) {
      masked[i] <- "_"
      if (ch == "\\" && i < n) {
        masked[i + 1L] <- "_"
        i <- i + 2L
        next
      }
      if (ch == quote) quote <- ""
      i <- i + 1L
      next
    }
    if (depth > 0L) {
      # A quoted level starts a selector, as in f['a b'], or follows its key.
      before <- trimws(paste(chars[seq_len(i - 1L)], collapse = ""))
      if (ch %in% c("'", '"') && grepl("[[,=]$|dif:$", before)) {
        quote <- ch
        masked[i] <- "_"
      } else if (ch == "[") {
        depth <- depth + 1L
        masked[i] <- "_"
      } else if (ch == "]") {
        depth <- depth - 1L
        if (depth > 0L) masked[i] <- "_"
      } else {
        masked[i] <- "_"
      }
      i <- i + 1L
      next
    }
    if (ch %in% c("'", '"', "\u0060")) {
      quote <- ch
      masked[i] <- "_"
    } else if (ch == "[") {
      depth <- depth + 1L
    } else if (ch == "]") {
      .hypothesis_invalid("Unmatched level selector.")
    } else if (outside) {
      if (ch == "(") parentheses <- parentheses + 1L
      if (ch == ")") parentheses <- parentheses - 1L
      if (parentheses < 0L) .hypothesis_invalid("Unmatched parenthesis.")
      if (parentheses) masked[i] <- "_"
    }
    i <- i + 1L
  }
  if (depth || parentheses || nzchar(quote)) .hypothesis_invalid("Unclosed selector or quoted parameter.")
  pos <- gregexpr(pattern, paste0(masked, collapse = ""), perl = TRUE)[[1L]]
  if (pos[1L] < 0L) return(list(op = character(), terms = trimws(statement)))
  end <- as.integer(pos) + attr(pos, "match.length")
  list(op = substring(statement, pos, end - 1L),
       terms = trimws(substring(statement, c(1L, end), c(pos - 1L, nchar(statement)))))
}

# See bt_affine() for the scaling of both coordinates and offset.
.expression_scale <- function(x, multiple) {
  x$weights <- x$weights * multiple
  x$offset <- x$offset * multiple
  x
}

# See bt_affine() for addition on the union of coordinate names.
.expression_add <- function(x, y) {
  ids <- union(names(x$weights), names(y$weights))
  out <- setNames(numeric(length(ids)),ids)
  if (length(x$weights)) out[names(x$weights)] <- x$weights
  if (length(y$weights)) out[names(y$weights)] <- out[names(y$weights)] + y$weights
  list(weights=out, offset=bt_add_constants(x$offset,y$offset))
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Affine coordinates of a hypothesis
#'
#' Reduce one side of a comparison to a scalar function of named parameters.
#'
#' @section Model and estimand of an affine expression:
#' For a parameter vector \eqn{\theta}, let `resolve` map each label
#' \eqn{j} to \eqn{a_j+w_j^\top\theta}. Return `offset` \eqn{a} and
#' `weights` \eqn{w} such that the expression is \eqn{a+w^\top\theta}
#' for every \eqn{\theta}. A repeated name denotes the same coordinate.
#'
#' @section Derivation:
#' 1. `visit` starts with \eqn{(c,0)} for a literal and the resolved pair
#'    for a label. Parentheses keep the pair.
#' 2. On the union of names, fill absent weights with zero. Distribute
#'    addition and multiplication by a scalar through the two parts.
#' \deqn{(a,w)+(b,v)=(a+b,w+v),\qquad c(a,w)=(ca,cw).}
#' 3. Subtraction uses `scale` by \eqn{-1} then `add`. Division scales
#'    by \eqn{1/c} for a nonzero constant. Domain helpers can retain
#'    extra information about terms and gates.
#'
#' @section What must not change:
#' A scalar operand has no weights. Named zero weights can survive addition.
#' Only the offset sum uses the cancellation rule of `bt_add_constants()`
#' in `bt_continuous_support()`. Resolve labels without evaluating calls.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-backend-portability.R`, `tests/testthat/test-cells.R`
#' and `tests/testthat/test-maths-gaussian-joint.R`.
#' @name bt_affine
#' @noRd
NULL
#' Parse an affine hypothesis without evaluating user code
#'
#' Separate comparison operators outside quoted labels and selectors.
#' Resolve scalar arithmetic to named coordinates using domain-supplied functions.
#'
#' @param text,statement One character expression or hypothesis.
#' @param x,y Numbers to add.
#' @param message Character error message for a classed hypothesis statement error.
#' @param resolve Function from a label to a list containing a named numeric
#'   vector of weights and a scalar offset.
#' @param scale,add Functions for scalar multiplication and addition of
#'   resolved expressions. Domain implementations can preserve extra metadata.
#' @param calls Names of function-like parameter labels. Their text goes
#'   to the resolver without evaluation.
#' @param pattern Regular expression for the operators.
#' @param outside Only split operators outside parentheses.
#' @param labels Printed names of the parameters. Those that are not R names, such as
#'   `factor(k)[dif: 4]`, are written in backticks where `text` contains them.
#'   `bt_tokens()` does not split `statement` within them.
#'
#' @returns `bt_affine()` returns `weights` and `offset`. It supports
#' sums, differences, multiplication by a constant and division by a
#' nonzero constant. `bt_tokens()` returns the operators `op` and the
#' intervening `terms`. `bt_quote_labels()` returns text with quoted
#' names. `bt_hypothesis_error()` signals `BayesTools_hypothesis_statement`.
#' `bt_add_constants()` returns a sum that is exactly zero if the terms cancel
#' up to rounding.
#'
#' @examples
#' bt_tokens("g[a=1] > 0", ">|=")
#' bt_quote_labels("factor(k)[dif: 4] > 0", "factor(k)[dif: 4]")
#' bt_affine("2*x - y", function(id) list(weights = setNames(1, id), offset = 0))
#' @rdname bt_affine
#' @order 1
bt_affine <- function(text, resolve, scale = .expression_scale, add = .expression_add, calls = character()) {
  if (!is.character(text) || length(text)!=1L || is.na(text) || !is.function(resolve) ||
      !is.function(scale) || !is.function(add) || !is.character(calls) || anyNA(calls)) {
    .hypothesis_invalid("Supply one expression and a label resolver.")
  }
  scalar <- function(value) list(weights=numeric(),offset=value)
  label <- function(name) {
    value <- resolve(name)
    if (!is.list(value)) .hypothesis_invalid("The resolver must return a coordinate list.")
    w <- value$weights
    if (!is.numeric(w) || !is.null(dim(w)) || (length(w) && !.valid_ids(names(w))) ||
        any(!is.finite(w)) || !.law_scalar(value$offset)) .hypothesis_invalid("Invalid affine coordinates.")
    value
  }
  visit <- function(node) {
    if (is.numeric(node) && length(node) == 1L && is.finite(node)) return(scalar(node))
    if (is.symbol(node)) return(label(as.character(node)))
    if (!is.call(node) || !is.symbol(node[[1L]])) .hypothesis_invalid("Use a parameter or an affine expression.")
    operator <- as.character(node[[1L]])
    if (operator %in% calls) {
      # without the spaces that deparse() adds after commas, but as written in quotes
      return(label(gsub("(?:\"(?:[^\"\\\\]|\\\\.)*\"|\u0060[^\u0060]*\u0060)(*SKIP)(*F)|, ", ",", deparse1(node), perl = TRUE)))
    }
    if (operator == "(" && length(node) == 2L) return(visit(node[[2L]]))
    if (operator == ":" && length(node) == 3L) return(label(deparse1(node)))
    # (x > 1)[TRUE] is a level of the term x > 1.
    if (operator == "[" && is.call(node[[2L]]) && identical(node[[2L]][[1L]], quote(`(`))) {
      node[[2L]] <- node[[2L]][[2L]]
      calls <- c(calls, "<", "<=", ">", ">=", "==", "!=")
    }
    if (operator == "[" && length(node) == 3L && is.call(node[[3L]]) && identical(node[[3L]][[1L]], quote(`-`)) &&
        length(node[[3L]]) == 2L && is.numeric(node[[3L]][[2L]])) node[[3L]] <- -node[[3L]][[2L]]
    named <- is.symbol(node[[2L]]) || is.call(node[[2L]]) && deparse1(node[[2L]][[1L]], backtick = FALSE) %in% calls
    if (operator == "[" && length(node) == 3L && named &&
        (is.symbol(node[[3L]]) || is.character(node[[3L]]) || is.numeric(node[[3L]]) || is.logical(node[[3L]]))) {
      return(label(paste0(deparse1(node[[2L]], backtick = FALSE), "[", .bt_quote_cell_token(node[[3L]]), "]")))
    }
    if (length(node) == 2L && !operator %in% c("+","-")) .hypothesis_invalid("Invalid unary operator.")
    if (!operator %in% c("+", "-", "*", "/") || !length(node) %in% 2:3) {
      .hypothesis_invalid("Only affine expressions are supported in this comparison.")
    }
    a <- visit(node[[2L]])
    if (length(node) == 2L) return(scale(a, if (operator == "-") -1 else 1))
    b <- visit(node[[3L]])
    if (operator == "+") return(add(a, b))
    if (operator == "-") return(add(a, scale(b, -1)))
    if (!length(b$weights)) {
      if (operator == "/" && b$offset == 0) .hypothesis_invalid("Cannot divide by zero.")
      return(scale(a, if (operator == "/") 1 / b$offset else b$offset))
    }
    if (!length(a$weights) && operator == "*") return(scale(b, a$offset))
    .hypothesis_invalid("One factor must be a scalar constant.")
  }
  text <- trimws(text)
  if (grepl("[\\[\\]]", text) && !grepl("[\"']", text) &&
      grepl("^(?:[[:alpha:]_.][[:alnum:]_.]*(?:\\[[^][]+\\])?)(?::[[:alpha:]_.][[:alnum:]_.]*(?:\\[[^][]+\\])?)*$", text, perl = TRUE)) {
    return(label(text))
  }
  # the columns of a product, as f{1}:x or f{1}:h{2}
  if (grepl("{", text, fixed = TRUE) && grepl("^(?:[[:alnum:]_.]+(?:\\{[1-9][0-9]*\\})?)(?::[[:alnum:]_.]+(?:\\{[1-9][0-9]*\\})?)*$", text, perl = TRUE)) return(label(text))
  has_comment <- grepl("#", text, fixed = TRUE) &&
    length(bt_tokens(text, "#", outside = FALSE)$op) > 0L
  if (has_comment) .hypothesis_invalid("Specify a single expression on each side.")
  expr <- tryCatch(parse(text = .affine_labels(text), keep.source = FALSE), error = function(e) {
    .hypothesis_invalid(c(.renamed_columns(text), "Invalid hypothesis expression.")[1L])
  })
  if (length(expr) != 1L) .hypothesis_invalid("Specify a single expression on each side.")
  result <- visit(expr[[1L]])
  if (any(!is.finite(result$weights)) || !.law_scalar(result$offset)) {
    .hypothesis_invalid("The affine expression cannot be represented. Rescale its coefficients.")
  }
  result
}

# Printed names such as factor(k)[dif: 4], or visitpost-1 of a level post-1,
# are not R expressions. Each one that the statement contains is written in
# backticks, the longest first. x - 1 with spaces remains a difference.
#' @rdname bt_affine
#' @order 3
bt_quote_labels <- function(text, labels) {
  if (!is.character(text) || length(text) != 1L || is.na(text)) {
    .hypothesis_invalid("Supply one expression and the printed names of its parameters.")
  }
  found <- .label_matches(text, labels)
  if (length(found$start)) {
    regmatches(text, list(structure(found$start, match.length = found$length))) <-
      list(paste0("\u0060", gsub("([\\\\\u0060])", "\\\\\\1", found$label), "\u0060"))
  }
  text
}

# The printed names in the text that are not R names, outside of quotes.
.label_matches <- function(text, labels) {
  if (!(is.null(labels) || is.character(labels)) || anyNA(labels)) {
    .hypothesis_invalid("Supply one expression and the printed names of its parameters.")
  }
  none <- list(start = integer(), length = integer(), label = character())
  labels <- unique(labels[labels != make.names(labels)])
  labels <- labels[vapply(labels, function(label) nzchar(label) && grepl(label, text, fixed = TRUE), NA)]
  if (!length(labels)) return(none)
  labels <- labels[order(-nchar(labels))]
  literal <- gsub("([][{}()+*^$|\\\\?.#-])", "\\\\\\1", labels)
  # not within quotes, a selector, a longer name, or another call such as sd(log(x) | g)
  pattern <- paste0("(?:\u0060(?:\\\\.|[^\u0060\\\\])*\u0060|\"(?:\\\\.|[^\"\\\\])*\"|(?<![[:alnum:]])'(?:\\\\.|[^'\\\\])*')(*SKIP)(*F)|(?<![[:alnum:]_.:\\[])(?:",
                    paste(literal, collapse = "|"), ")(?![[:alnum:]_.\\[{(]|:[^ ])|[[:alpha:]_.][[:alnum:]_.]*(\\((?:[^()]++|(?1))*\\))(*SKIP)(*F)")
  at <- gregexpr(pattern, text, perl = TRUE)
  if (at[[1L]][1L] < 0L) return(none)
  list(start = as.integer(at[[1L]]), length = attr(at[[1L]], "match.length"), label = regmatches(text, at)[[1L]])
}

# Write a quoted level, as in f['a b'], with the quotes of bt_format_cell(),
# which only levels with special characters have.
.quoted_levels <- function(labels) {
  pattern <- '\\[(?:dif:\\s*)?(?:"(?:\\\\.|[^"\\\\])*"|\'(?:\\\\.|[^\'\\\\])*\')\\]'
  at <- gregexpr(pattern, labels, perl = TRUE)
  regmatches(labels, at) <- lapply(regmatches(labels, at), function(found) {
    dif <- grepl("^\\[dif:", found)
    quoted <- sub("^\\[(?:dif:\\s*)?", "", sub("\\]$", "", found), perl = TRUE)
    level <- vapply(quoted, function(x) .bt_unquote_token(paste0('"', substr(x, 2L, nchar(x) - 1L), '"'))$value, "")
    paste0(ifelse(dif, "[dif: ", "["), .bt_quote_cell_token(level, is_dif = dif), "]", recycle0 = TRUE)
  })
  labels
}

# Protect literal labels before parsing arithmetic. R otherwise treats
# a named selector such as g[a=1] as an argument and drops the key.
.affine_labels <- function(text) {
  br <- '\\[(?:"(?:\\\\.|[^"\\\\])*"|\'(?:\\\\.|[^\'\\\\])*\'(?=\\])|[^][])*\\]'
  id_seg <- paste0('[[:alpha:]_.][[:alnum:]_.]*(?:', br, '|\\{[1-9][0-9]*\\})?')
  pattern <- paste0("(\u0060(?:\\\\.|[^\u0060\\\\])*\u0060)|(",
    id_seg, "(?:\\s*:\\s*", id_seg, ")*)")
  at <- gregexpr(pattern, text, perl = TRUE)
  tokens <- regmatches(text, at)[[1L]]
  if (!length(tokens)) return(text)
  wrap <- !startsWith(tokens, "\u0060") & grepl("[\\[\\{]", tokens)
  if (any(wrap)) {
    tokens[wrap] <- .quoted_levels(tokens[wrap])
    esc <- gsub("\\", "\\\\", tokens[wrap], fixed = TRUE)
    esc <- gsub("\u0060", "\\\u0060", esc, fixed = TRUE)
    tokens[wrap] <- paste0("\u0060", esc, "\u0060")
  }
  regmatches(text, at) <- list(tokens)
  text
}
