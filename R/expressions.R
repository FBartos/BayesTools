.hypothesis_invalid <- function(message) {
  stop(errorCondition(message, class = c("BayesTools_hypothesis_statement","bt_error"), call = NULL))
}

bt_hypothesis_error <- function(message) .hypothesis_invalid(message)

# Find operators outside level selectors and quoted display labels. In
# particular the equals sign in g:h[g=A,h=B] belongs to the selector.
bt_tokens <- function(statement, pattern, outside = FALSE) {
  if (!is.character(statement) || length(statement)!=1L || is.na(statement) || !nzchar(trimws(statement)) ||
      !is.character(pattern) || length(pattern)!=1L || is.na(pattern) || !nzchar(pattern) ||
      (!isTRUE(outside) && !isFALSE(outside))) .hypothesis_invalid("Supply one statement and operator pattern.")
  chars <- strsplit(statement, "", fixed = TRUE)[[1L]]
  masked <- chars
  quote <- ""
  depth <- parentheses <- 0L
  for (i in seq_along(chars)) {
    ch <- chars[i]
    if (nzchar(quote)) {
      masked[i] <- "_"
      if (ch == quote) quote <- ""
    } else if (ch %in% c("'", '"', "\u0060")) {
      # A selector can quote its level, as in f['a b'].
      if (depth == 0L || endsWith(trimws(paste(chars[seq_len(i - 1L)], collapse = "")), "[")) quote <- ch
      masked[i] <- "_"
    } else if (ch == "[") {
      depth <- depth + 1L
    } else if (ch == "]") {
      depth <- depth - 1L
      if (depth < 0L) .hypothesis_invalid("Unmatched level selector.")
    } else if (depth) masked[i] <- "_" else if (outside) {
      if (ch == "(") parentheses <- parentheses + 1L
      if (ch == ")") parentheses <- parentheses - 1L
      if (parentheses < 0L) .hypothesis_invalid("Unmatched parenthesis.")
      if (parentheses) masked[i] <- "_"
    }
  }
  if (depth || parentheses || nzchar(quote)) .hypothesis_invalid("Unclosed selector or quoted parameter.")
  pos <- gregexpr(pattern, paste0(masked, collapse = ""), perl = TRUE)[[1L]]
  if (pos[1L] < 0L) return(list(op = character(), terms = trimws(statement)))
  end <- as.integer(pos) + attr(pos, "match.length")
  list(op = substring(statement, pos, end - 1L),
       terms = trimws(substring(statement, c(1L, end), c(pos - 1L, nchar(statement)))))
}

.expression_scale <- function(x, multiple) {
  x$weights <- x$weights * multiple
  x$offset <- x$offset * multiple
  x
}

.expression_add <- function(x, y) {
  ids <- union(names(x$weights), names(y$weights))
  out <- setNames(numeric(length(ids)),ids)
  if (length(x$weights)) out[names(x$weights)] <- x$weights
  if (length(y$weights)) out[names(y$weights)] <- out[names(y$weights)] + y$weights
  list(weights=out, offset=x$offset+y$offset)
}

# Domain resolvers can retain additional term and inclusion provenance.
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
      return(label(paste0(deparse1(node[[2L]], backtick = FALSE), "[", node[[3L]], "]")))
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
  if (grepl("^[[:alnum:]_.:]+\\{[1-9][0-9]*\\}$", text)) return(label(text))
  expr <- tryCatch(parse(text = .affine_labels(text), keep.source = FALSE), error = function(e) .hypothesis_invalid("Invalid hypothesis expression."))
  if (length(expr) != 1L || grepl("#", text, fixed = TRUE)) .hypothesis_invalid("Specify a single expression on each side.")
  result <- visit(expr[[1L]])
  if (any(!is.finite(result$weights)) || !.law_scalar(result$offset)) {
    .hypothesis_invalid("The affine expression cannot be represented. Rescale its coefficients.")
  }
  result
}

# Protect literal labels before parsing arithmetic. R otherwise treats
# a named selector such as g[a=1] as an argument and drops the key.
.affine_labels <- function(text) {
  name <- "[[:alpha:]_.][[:alnum:]_.]*(?:\\[(?:\"[^\"]*\"|'[^']*'|[^][]+)\\])?"
  pattern <- paste0("(\u0060[^\u0060]*\u0060)|(", name, "(?::", name, ")*(?:\\{[1-9][0-9]*\\})?)")
  at <- gregexpr(pattern, text, perl = TRUE)
  tokens <- regmatches(text, at)[[1L]]
  if (!length(tokens)) return(text)
  wrap <- !startsWith(tokens, "\u0060") & grepl("[\\[\\{]", tokens)
  if (any(grepl("[\u0060\\\\]", tokens[wrap]))) .hypothesis_invalid("Invalid quoted selector.")
  tokens[wrap] <- gsub("\\[(?:\"([^\"]*)\"|'([^']*)')\\]", "[\\1\\2]", tokens[wrap], perl = TRUE)
  if (any(wrap)) tokens[wrap] <- paste0("\u0060", tokens[wrap], "\u0060")
  regmatches(text, at) <- list(tokens)
  text
}
