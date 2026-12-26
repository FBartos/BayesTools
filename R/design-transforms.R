# Predictors written as calls, such as log(x) or poly(x, 2). Each distinct call
# is one axis of the design, like a data column. The call is bound to the
# training data once: every quantity that depends on more than one row, such
# as a mean, the coefficients of a polynomial basis or the levels of a factor,
# is replaced by its training value. The bound call acts on each row alone, so
# that a row has the same coordinates in any data.
.transform_rows <- c("(", "+", "-", "*", "/", "^", "%%", "%/%", "<", "<=", ">", ">=", "==", "!=", "I", "ifelse",
  "log", "log2", "log10", "log1p", "exp", "expm1", "sqrt", "abs", "sign", "round", "floor", "ceiling",
  "sin", "cos", "tan", "asin", "acos", "atan", "sinh", "cosh", "tanh", "plogis", "qlogis", "pnorm", "qnorm",
  "pmin", "pmax", "cut")
.transform_jumps <- c("%/%", "<", "<=", ">", ">=", "==", "!=", "sign", "round", "floor", "ceiling", "cut", "factor", "as.factor")
.transform_summaries <- c("mean", "median", "sd", "min", "max", "quantile")
.transform_vectors <- c("c", "seq")
.transform_bound <- c("poly", "scale", "factor", "as.factor")
# Names with these values, unless the data have such a column
.transform_constants <- list(pi = pi, T = TRUE, F = FALSE)

.transform_functions <- function() {
  names <- c(.transform_rows, .transform_summaries, .transform_vectors, .transform_bound, "polym")
  in_stats <- names %in% getNamespaceExports("stats")
  out <- lapply(seq_along(names), function(i) get(names[i], envir = if (in_stats[i]) asNamespace("stats") else baseenv()))
  list2env(c(stats::setNames(out, names), typed = .transform_typed), parent = emptyenv())
}

# ifelse() has the type of the branches that the rows select. Its values take
# the type that they have in the training data.
.transform_typed <- function(value, type) {
  if (type == "character") return(as.character(value))
  if (is.character(value) || type == "logical" && !is.logical(value)) {
    stop("ifelse() has ", type, " values in the training data and other values in the new data.", call. = FALSE)
  }
  if (type == "numeric") as.double(value) else value
}

.transform_eval <- function(call, data) {
  value <- suppressWarnings(eval(call, data, .transform_functions()))
  if (inherits(value, "AsIs")) class(value) <- setdiff(class(value), "AsIs")
  value
}

.transform_stop <- function(label, ...) .design_stop(paste0("Cannot use '", label, "' as a predictor. ", ...))

# The data columns of a call. Nothing else is looked up. 'columns' are the
# names of the data, when known.
.transform_sources <- function(call, label, columns = NULL) {
  sources <- character()
  visit <- function(node) {
    if (is.symbol(node)) {
      name <- as.character(node)
      if (!name %in% setdiff(names(.transform_constants), columns)) sources <<- union(sources, name)
      return(invisible())
    }
    if (!is.call(node)) return(invisible())
    name <- if (is.symbol(node[[1L]])) as.character(node[[1L]]) else deparse1(node[[1L]])
    if (!name %in% c(.transform_rows, .transform_summaries, .transform_vectors, .transform_bound)) {
      .design_stop(paste0("The function '", name, "' in '", label, "' is not available in a formula. Add its values as a column of the data."),
                   "BayesTools_design_function")
    }
    arguments <- as.list(node)[-1L]
    if (any(vapply(arguments, identical, NA, quote(expr = )))) .transform_stop(label, "An argument is missing.")
    lapply(arguments, visit)
  }
  visit(call)
  if (grepl("[]|`:[]|__xXx__", label)) {
    .transform_stop(label, "Its label cannot contain any of : [ ] | `. Add its values as a column of the data.")
  }
  if (!length(sources)) .transform_stop(label, "It names no column of the data.")
  sources
}

.transform_arguments <- function(node, definition, allowed, label) {
  node <- tryCatch(match.call(definition, node), error = function(e) .transform_stop(label, conditionMessage(e)))
  if (!all(names(node)[-1L] %in% allowed)) {
    .transform_stop(label, "Use only the arguments ", paste(allowed, collapse = ", "), " of ", as.character(node[[1L]]), "().")
  }
  node
}

.transform_bind <- function(call, label, data, sources) {
  evaluate <- function(node) {
    tryCatch(.transform_eval(node, data), error = function(e) .transform_stop(label, conditionMessage(e)))
  }
  # Returns the bound call and whether it has a value for each row
  visit <- function(node, top = FALSE) {
    if (is.symbol(node)) {
      name <- as.character(node)
      if (!name %in% sources) return(list(call = .transform_constants[[name]], rows = FALSE))
      return(list(call = node, rows = TRUE))
    }
    if (!is.call(node)) return(list(call = node, rows = FALSE))
    name <- as.character(node[[1L]])
    if (name == "scale") node <- .transform_arguments(node, base::scale, c("x", "center", "scale"), label)
    if (name %in% c("factor", "as.factor")) {
      node <- .transform_arguments(node, get(name, baseenv()), c("x", "levels", "labels"), label)
    }
    if (name == "cut") node <- .transform_arguments(node, base::cut.default, c("x", "breaks", "labels", "include.lowest", "right", "dig.lab"), label)
    if (name == "ifelse") node <- .transform_arguments(node, base::ifelse, c("test", "yes", "no"), label)
    if (name %in% c("pnorm", "qnorm", "plogis", "qlogis")) {
      node <- .transform_arguments(node, get(name, asNamespace("stats")), c("p", "q", "mean", "sd", "location", "scale", "lower.tail", "log.p"), label)
    }
    if (name == "poly") {
      if (!top) .transform_stop(label, "poly() is a term of its own.")
      node <- .transform_arguments(node, stats::poly, c("", "x", "degree", "raw"), label)
      names(node)[names(node) == "x"] <- ""
    }
    parts <- lapply(as.list(node)[-1L], visit)
    rows <- vapply(parts, `[[`, NA, "rows")
    node <- as.call(c(node[[1L]], lapply(parts, `[[`, "call")))
    if (name %in% .transform_vectors && any(rows)) {
      .transform_stop(label, "Use only constants in ", name, "().")
    }
    if (name %in% .transform_summaries) return(list(call = unname(evaluate(node)), rows = FALSE))
    if (!any(rows)) return(list(call = evaluate(node), rows = FALSE))
    if (name %in% .transform_bound && !rows[1L] || name == "cut" && !rows[["x"]]) .transform_stop(label, "Supply a predictor as the first argument of ", name, "().")
    vectors <- rep(FALSE, length(parts))
    if (name %in% c("factor", "as.factor", "cut")) vectors <- names(parts) %in% c("levels", "labels", "breaks")
    if (any(rows[vectors])) .transform_stop(label, "Use constant levels, labels and breaks.")
    # These functions read only the first value of these arguments.
    first <- names(parts) %in% c("lower.tail", "log.p")
    if (any(rows[first])) .transform_stop(label, "Use a constant lower.tail and log.p.")
    if (name == "ifelse" && !rows[["test"]]) .transform_stop(label, "The test of ifelse() needs a value for each row.")
    if (any(vapply(parts[!rows & !vectors], function(part) length(part$call) != 1L, NA))) {
      # Recycled along the rows, a vector would depend on their order.
      .transform_stop(label, "Combine a predictor with single numbers or with other predictors.")
    }
    if (name == "cut" && length(node$breaks) < 2L) .transform_stop(label, "Supply the break points of cut(), not their number.")
    if (name == "ifelse") {
      value <- evaluate(node)
      node <- call("typed", node, if (is.character(value)) "character" else if (is.numeric(value)) "numeric" else "logical")
    } else if (name == "poly") {
      # poly() reads a second predictor with one row as the degree.
      if (sum(rows) > 1L) node[[1L]] <- quote(polym)
      node$coefs <- attr(evaluate(node), "coefs", exact = TRUE)
    } else if (name == "scale") {
      value <- evaluate(node)
      center <- attr(value, "scaled:center", exact = TRUE)
      scale <- attr(value, "scaled:scale", exact = TRUE)
      node <- node$x
      if (!is.null(center)) node <- call("(", call("-", node, unname(center)))
      if (!is.null(scale)) node <- call("/", node, unname(scale))
      node <- call("(", node)
    } else if (name %in% c("factor", "as.factor") && is.null(node$levels)) {
      labels <- node$labels
      node$labels <- NULL
      node <- call("factor", node$x, levels = levels(evaluate(node)))
      node$labels <- labels
    }
    list(call = node, rows = TRUE)
  }
  bound <- visit(call, top = TRUE)
  if (!bound$rows) .transform_stop(label, "It has the same value in every row.")
  bound$call
}

.transform_type <- function(x) {
  if (!is.null(dim(x))) "other" else if (is.ordered(x)) "ordered" else if (is.factor(x)) "factor" else if (is.character(x)) "character" else
    if (is.logical(x)) "logical" else if (is.numeric(x) && (!is.object(x) || inherits(x, "AsIs"))) "numeric" else "other"
}

# The data columns of a call with the types and levels of the training data. A
# comparison or poly() of an ordered factor depends on all of its levels, and
# not on those of the new data.
.transform_restore <- function(transform, data) {
  missing <- setdiff(transform$sources, names(data))
  if (length(missing)) .design_stop(paste("Missing design columns:", paste(missing, collapse = ", ")))
  lapply(stats::setNames(nm = transform$sources), function(name) {
    x <- data[[name]]
    now <- .transform_type(x)
    type <- if (is.null(transform$types)) now else transform$types[[name]]
    if (now == "other" || anyNA(x) || (now == "numeric") != (type == "numeric")) {
      .transform_stop(transform$label, "Supply complete ", if (is.null(transform$types)) "numeric or categorical" else
        if (type == "numeric") "numeric" else "categorical", " values of ", name, ".")
    }
    levels <- transform$levels[[name]]
    if (is.null(levels)) return(x)
    x <- as.character(x)
    if (!all(x %in% levels)) .design_stop(paste("Missing or unknown factor level for", name), "BayesTools_design_level")
    switch(type, character = x, logical = x == "TRUE", factor(x, levels = levels, ordered = type == "ordered"))
  })
}

# Coordinates of one transformed predictor: a numeric vector or matrix, or a
# categorical vector
.transform_values <- function(transform, data) {
  columns <- .transform_restore(transform, data)
  label <- transform$label
  n <- nrow(data)
  value <- tryCatch(.transform_eval(transform$bound, columns), error = function(e) .transform_stop(label, conditionMessage(e)))
  if (is.logical(value) && anyNA(value)) value <- as.double(value)
  if (is.numeric(value)) {
    if (length(dim(value)) == 2L && ncol(value) > 1L) {
      value <- matrix(value, nrow(value), dimnames = list(NULL, colnames(value)))
    } else value <- as.double(value)
    if (NROW(value) != n) .transform_stop(label, "It needs one value per row.")
    bad <- sum(rowSums(!is.finite(as.matrix(value))) > 0)
    if (bad) .transform_stop(label, "It has no finite value in ", bad, " of ", n, " rows.")
  } else {
    if (!.design_categorical(value) || length(value) != n) .transform_stop(label, "It needs one value per row.")
    if (anyNA(value)) .design_stop(paste("Missing or unknown factor level for", label), "BayesTools_design_level")
  }
  value
}

# The value of a transformation of the predictors in 'shaken' in which 'shake'
# changes the result of every operation. Jumps stay where they are in 'data':
# they take the original arguments. 'known' has the values of expressions.
.transform_shaken <- function(transform, data, shaken, shake, known) {
  original <- .transform_restore(transform, data)
  shaken <- .transform_restore(transform, shaken)
  functions <- .transform_functions()
  visit <- function(node) {
    if (is.symbol(node)) return(list(original = original[[as.character(node)]], shaken = shaken[[as.character(node)]]))
    if (!is.call(node)) return(list(original = node, shaken = node))
    key <- paste(deparse(node, control = c("keepNA", "keepInteger", "niceNames", "showAttributes", "hexNumeric")), collapse = "")
    if (!is.null(known[[key]])) return(known[[key]])
    name <- as.character(node[[1L]])
    parts <- lapply(as.list(node)[-1L], visit)
    first <- lapply(parts, `[[`, "original")
    second <- lapply(parts, `[[`, "shaken")
    evaluate <- function(name, arguments) suppressWarnings(do.call(functions[[name]], arguments, quote = TRUE))
    old <- evaluate(name, first)
    new <- if (name %in% .transform_jumps) old else if (name == "%%") {
      second[[1L]] - evaluate("%/%", first)*second[[2L]]
    } else if (name == "ifelse") evaluate(name, c(first["test"], second[c("yes", "no")])) else evaluate(name, second)
    if (is.numeric(new)) {
      new <- shake(new)
      # Values that only the original numbers have, such as sqrt(0)
      outside <- !is.finite(new)
      new[outside] <- old[outside]
    }
    known[[key]] <- list(original = old, shaken = new)
  }
  visit(transform$bound)$shaken
}

.transform_design <- function(call, label, data) {
  transform <- list(label = label, call = call, sources = .transform_sources(call, label, names(data)))
  columns <- .transform_restore(transform, data)
  transform$types <- vapply(columns, .transform_type, "")
  # New rows with a level that the training data do not have are refused, as
  # for a factor that is a predictor itself.
  transform$levels <- lapply(columns[transform$types != "numeric"], function(x) {
    if (is.factor(x)) levels(x) else if (is.logical(x)) c("FALSE", "TRUE") else unique(x)
  })
  transform$bound <- .transform_bind(call, label, columns, transform$sources)
  transform$categorical <- .design_categorical(.transform_values(transform, data))
  transform
}

# The predictors of a formula as calls or data columns. Without data, only the
# data columns that each of them needs.
bt_formula_axes <- function(formula, data = NULL, columns = names(data)) {
  if (!is.null(data)) .design_data(data)
  spec <- .design_terms(formula, data, columns)
  lapply(stats::setNames(nm = spec$variables), function(v) {
    call <- spec$calls[[v]]
    out <- list(sources = if (is.null(call)) v else spec$sources[[v]], categorical = NA, columns = NA_integer_)
    if (!is.null(data)) {
      x <- if (is.null(call)) data[[v]] else .transform_values(.transform_design(call, v, data), data)
      out$categorical <- .design_categorical(x)
      out$columns <- if (out$categorical) length(if (is.factor(x)) levels(x) else unique(x)) else NCOL(x)
    }
    out
  })
}

# The names in 'known' of terms that a user wrote with another order of the
# variables or other spaces, also with the suffix of a coefficient, as in
# poly(x,2)1. Terms without a match keep their names.
bt_match_terms <- function(terms, known) {
  if (!is.character(terms) || !is.character(known) || anyNA(c(terms, known))) .design_stop("Supply character term names.")
  # as in the labels of terms(), which have no 2L and no outer parentheses
  plain <- function(node) {
    if (is.integer(node)) return(as.double(node))
    if (is.call(node)) node[-1L] <- lapply(as.list(node)[-1L], plain)
    node
  }
  written <- function(part) {
    # the whole name, or else the longest call before the suffix of a coefficient
    for (end in unique(c(nchar(part), rev(gregexpr(")", part, fixed = TRUE)[[1L]])))) {
      node <- tryCatch(plain(str2lang(substr(part, 1L, end))), error = function(e) NULL)
      if (is.null(node)) next
      while (is.call(node) && identical(node[[1L]], quote(`(`))) node <- node[[2L]]
      return(paste0(deparse1(node), substring(part, end + 1L)))
    }
    part
  }
  key <- function(x) vapply(strsplit(x, ":", fixed = TRUE), function(parts) {
    parts <- trimws(parts)
    calls <- grepl("[^[:alnum:]._]", parts)
    parts[calls] <- vapply(parts[calls], written, "")
    paste(sort(parts), collapse = ":")
  }, "")
  same <- match(key(terms), key(known))
  same[terms %in% known] <- NA
  terms[!is.na(same)] <- known[same[!is.na(same)]]
  terms
}
