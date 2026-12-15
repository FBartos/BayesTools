.hypothesis_invalid <- function(message) {
  stop(errorCondition(message, class = c("BayesTools_hypothesis_statement","bt_error"), call = NULL))
}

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
      if (depth == 0L) quote <- ch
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
      return(label(gsub(", ", ",", deparse1(node), fixed = TRUE)))
    }
    if (operator == "(" && length(node) == 2L) return(visit(node[[2L]]))
    if (operator == ":" && length(node) == 3L) return(label(deparse1(node)))
    if (operator == "[" && length(node) == 3L && is.symbol(node[[2L]]) &&
        (is.symbol(node[[3L]]) || is.character(node[[3L]]) || is.numeric(node[[3L]]))) {
      return(label(paste0(node[[2L]], "[", node[[3L]], "]")))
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
    is_plain_scalar <- function(z) {
      !length(z$weights) &&
        (is.null(z$offset_w) || (length(z$offset_w) == 1L && abs(z$offset_w[1L]) == 1))
    }
    mul_by_const <- function(expr, const) {
      if (is_plain_scalar(const)) return(scale(expr, const$offset))
      if (!is.null(const$offset_w) && length(const$offset_w)) {
        return(Reduce(add, lapply(seq_along(const$offset_w), function(k) {
          scale(scale(expr, const$offset_w[k]), const$offset_x[k])
        })))
      }
      scale(expr, const$offset)
    }
    if (operator == "*" && !length(a$weights) && !length(b$weights)) {
      if (is_plain_scalar(b) && abs(b$offset) == 1) return(scale(a, b$offset))
      if (is_plain_scalar(a)) return(scale(b, a$offset))
      if (is_plain_scalar(b)) return(scale(a, b$offset))
      return(mul_by_const(a, b))
    }
    if (!length(b$weights)) {
      if (operator == "/") {
        if (!is_plain_scalar(b) && !is.null(b$offset_w) && length(b$offset_w)) {
          d_exp <- .exact_sum_prods_exp(b$offset_w, b$offset_x)
          d_hi <- d_exp[length(d_exp)]
          if (d_hi == 0) .hypothesis_invalid("Cannot divide by zero.")
          if (length(d_exp) == 1L) return(scale(a, 1 / d_hi))
          r_hi <- 1 / d_hi
          rem <- -.exact_sum_prods(c(d_exp, -1), c(rep(r_hi, length(d_exp)), 1))
          r_lo <- rem / d_hi
          if (is.finite(r_lo) && r_lo != 0) return(add(scale(a, r_hi), scale(a, r_lo)))
          return(scale(a, r_hi))
        }
        if (b$offset == 0) .hypothesis_invalid("Cannot divide by zero.")
        return(scale(a, 1 / b$offset))
      }
      return(mul_by_const(a, b))
    }
    if (!length(a$weights) && operator == "*") return(mul_by_const(b, a))
    .hypothesis_invalid("One factor must be a scalar constant.")
  }
  text <- trimws(text)
  if (grepl("^[[:alnum:]_.:]+\\[[^][]+\\]$", text) && !grepl("[\"']", text)) return(label(text))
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
  pattern <- paste0("(\u0060[^\u0060]*\u0060)|",
    "([[:alpha:]_.][[:alnum:]_.:]*(?:\\[[^][]+\\]|\\{[1-9][0-9]*\\}))")
  at <- gregexpr(pattern,text,perl=TRUE)
  tokens <- regmatches(text,at)[[1L]]
  if (!length(tokens)) return(text)
  wrap <- !startsWith(tokens,"\u0060")
  if (any(grepl("[\u0060\\\\]",tokens[wrap]))) .hypothesis_invalid("Invalid quoted selector.")
  tokens[wrap] <- gsub("\\[(['\"])([^'\"]+)\\1\\]$","[\\2]",tokens[wrap],perl=TRUE)
  if (any(wrap)) tokens[wrap] <- paste0("\u0060",tokens[wrap],"\u0060")
  regmatches(text,at) <- list(tokens)
  text
}
