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
.transform_summaries <- c("mean", "median", "sd", "min", "max", "quantile")
.transform_vectors <- c("c", "seq")
.transform_splines <- c("ns", "bs")
.transform_bound <- c("poly", .transform_splines, "scale", "factor", "as.factor")
# Names with these values, unless the data have such a column
.transform_constants <- list(pi = pi, T = TRUE, F = FALSE)

.transform_functions <- function() {
  names <- c(.transform_rows, .transform_summaries, .transform_vectors, .transform_bound, "polym")
  in_stats <- names %in% getNamespaceExports("stats")
  out <- lapply(seq_along(names), function(i) {
    get(names[i], envir = if (names[i] %in% .transform_splines) asNamespace("splines") else if (in_stats[i]) asNamespace("stats") else baseenv())
  })
  own <- list("+" = .transform_double(`+`), "-" = .transform_double(`-`), "*" = .transform_double(`*`), typed = .transform_typed, smooth_part = .smooth_part)
  list2env(utils::modifyList(stats::setNames(out, names), own), parent = emptyenv())
}

# Sums and products of integers, which can overflow
.transform_double <- function(operator) {
  function(e1, e2) {
    if (missing(e2)) return(operator(e1))
    if (is.integer(e1) && is.integer(e2)) e1 <- as.double(e1)
    operator(e1, e2)
  }
}

# ifelse() has the type of the branches that the rows select. Its values take
# the type that they have in the training data.
.transform_typed <- function(value, type) {
  if (type == "character") return(as.character(value))
  if (is.character(value) || type == "logical" && !is.logical(value)) {
    stop("ifelse() has ", type, " values in the training data and other values in the new data.", call. = FALSE)
  }
  if (type == "logical") return(value)
  if (type == "integer" && all(.transform_whole(value), na.rm = TRUE)) as.integer(value) else as.double(value)
}

# See `.transform_bind()` for evaluation of the trained expression.
.transform_eval <- function(call, data) {
  value <- suppressWarnings(eval(call, data, .transform_functions()))
  if (inherits(value, "AsIs")) class(value) <- setdiff(class(value), "AsIs")
  value
}

# Values of a bound call with bounds of their rounding errors. Sums, products and powers have the usual bounds, and other functions change by as much
# as they do if their arguments move by their own errors. Functions with steps stay on the step of the value.
# See `bt_design_rounding()` for the model and derivation.
.transform_error <- function(call, data) {
  eps <- .Machine$double.eps
  value <- .transform_eval(call, data)
  # Whole numbers are exact up to 2^53. Values that do not exist, as in a branch of ifelse() that a row does not select, have no error.
  whole <- if (is.numeric(value)) !is.finite(value) | value == round(value) & abs(value) < 2^53
  size  <- if (is.numeric(value)) ifelse(is.finite(value), abs(value), 0)
  none  <- function(steps) list(value = value, error = if (is.numeric(value)) steps * eps * size * !whole else 0 * seq_along(value))
  if (is.symbol(call)) return(none(4))
  name <- if (is.call(call)) as.character(call[[1L]]) else ""
  # These functions are constant next to almost every value.
  steps <- c("<", "<=", ">", ">=", "==", "!=", "sign", "round", "floor", "ceiling", "%/%", "cut", "factor", "as.factor")
  if (!is.numeric(value) || name %in% c("", steps)) return(none(1))
  parts <- lapply(as.list(call)[-1L], function(x) if (is.numeric(x) || is.symbol(x) || is.call(x)) .transform_error(x, data) else list(value = x, error = 0))
  if (name %in% c("(", "I", "typed")) return(list(value = value, error = parts[[1L]]$error))
  if (name == "ifelse") return(list(value = value, error = ifelse(is.finite(value), ifelse(parts[[1L]]$value, parts[[2L]]$error, parts[[3L]]$error), 0)))
  basis <- name %in% c(.transform_bound, "polym", "smooth_part")
  exact <- lapply(parts, function(x) x$error == 0)
  exact <- if (basis) all(unlist(exact), whole) else Reduce(`&`, exact) & whole
  a <- parts[[1L]]
  b <- if (length(parts) > 1L) parts[[2L]] else list(value = 0, error = 0)
  error <- if (name == "%%") a$error + abs(a$value %/% b$value) * b$error else if (name %in% c("+", "-")) a$error + b$error else if (name == "*") {
    abs(a$value) * b$error + abs(b$value) * a$error + a$error * b$error
  } else if (name == "/") (a$error + abs(value) * b$error) / pmax(abs(b$value) - b$error, .Machine$double.xmin) else {
    # Each argument with an error moves to both sides.
    Reduce(`+`, lapply(which(vapply(parts, function(x) any(x$error > 0), TRUE)), function(i) {
      moved <- lapply(c(-1, 1), function(side) {
        at <- lapply(parts, `[[`, "value")
        at[[i]] <- at[[i]] + side * parts[[i]]$error
        names(at) <- sprintf(".%d", seq_along(at))
        own <- call
        for (j in seq_along(at)) if (is.symbol(call[[j + 1L]]) || is.call(call[[j + 1L]])) own[[j + 1L]] <- as.name(names(at)[j])
        now <- abs(.transform_eval(own, at) - value)
        ifelse(is.finite(now), now, 0)
      })
      pmax(moved[[1L]], moved[[2L]])
    }), 0)
  }
  # the error of the operation, which for the basis of a polynomial or spline has the size of its columns
  size <- if (basis) 16 * rep(apply(as.matrix(size), 2L, max), each = NROW(value)) else (if (name %in% c("+", "-", "*", "/", "%%")) 1 else 2) * size
  list(value = value, error = ifelse(exact | !is.finite(value), 0, error + eps * size))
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
    if (!name %in% c(.transform_rows, .transform_summaries, .transform_vectors, .transform_bound, .transform_smooths, "s")) {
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

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Predictor calls conditional on the training data
#'
#' `.transform_design()` binds the call for `.transform_values()` before
#' `bt_design()` applies outer centering and scaling.
#'
#' @section Model and estimand of transformed predictors:
#' For training data \eqn{D} and call \eqn{f} the predictor at a row \eqn{x}
#' is \eqn{f(x;\theta_D)}, where \eqn{\theta_D} contains all quantities
#' learned from other rows. It must have the same coordinates whether
#' evaluated alone or with any other prediction rows.
#'
#' @section Derivation:
#' 1. `visit` replaces constants and summaries by their training values.
#'    For example a centered square becomes \eqn{(x-\bar x_D)^2}.
#'    Remaining pointwise operations combine row values with fixed arguments.
#' 2. For `scale()` store \eqn{(x-c_D)/s_D} using the training attributes.
#'    The defaults are the mean and sample SD. Without centering the default
#'    divisor is \eqn{\sqrt{\sum_i x_i^2/\max(1,n-1)}}. Omitted operations
#'    contribute zero center or unit divisor. Factor calls keep fitted levels.
#' 3. Before outer scaling, a single predictor's orthogonal polynomials of
#'    degrees one through \eqn{k} are orthonormal under the unweighted training
#'    sum and orthogonal to the constant. `coefs` stores the recurrence.
#'    For several predictors, `polym()` forms products of the marginal bases
#'    up to total degree \eqn{k}. These need not be jointly orthogonal.
#'    Raw polynomials use powers and their products.
#'    For `ns()` and `bs()` store interior and boundary knots and the basis
#'    options. Penalized terms use `.smooth_basis()`.
#' 4. `.transform_restore()` restores input types and levels. Evaluating
#'    `bound` gives a row per input in the saved coordinate order. Each
#'    numeric output column then follows the outer design rule.
#'
#' @section What must not change:
#' Compute calls on original inputs. Design frequencies do not refit
#' polynomial or regression spline knots or enter ordinary summary calls.
#' They can affect the separate smooth projection and outer standardization.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-design-transforms.R` and `tests/testthat/test-design-smooths.R`.
#'
#' @param call Predictor expression.
#' @param label Written predictor name.
#' @param data Training inputs.
#' @param sources Input column names.
#' @param parsing Formula coding mode.
#' @param weights Optional frequencies for the smooth projection.
#' @return A call with its training constants and basis parameters fixed.
#' @noRd
.transform_bind <- function(call, label, data, sources, parsing, weights = NULL) {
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
    if (name == "s" || name %in% .transform_smooths) {
      if (!top || name == "s") .transform_stop(label, "s() is a term of its own.")
      return(list(call = .smooth_bind(node, label, visit, evaluate, orthogonal = parsing != "R", weights), rows = TRUE))
    }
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
    if (name %in% .transform_splines) {
      if (!top) .transform_stop(label, name, "() is a term of its own.")
      node <- .transform_arguments(node, if (name == "bs") splines::bs else splines::ns, c("x", "df", "knots", if (name == "bs") "degree", "intercept", "Boundary.knots"), label)
    }
    parts <- lapply(as.list(node)[-1L], visit)
    rows <- vapply(parts, `[[`, NA, "rows")
    node <- as.call(c(node[[1L]], lapply(parts, `[[`, "call")))
    if (name %in% .transform_vectors && any(rows)) {
      .transform_stop(label, "Use only constants in ", name, "().")
    }
    if (name %in% .transform_summaries) return(list(call = unname(evaluate(node)), rows = FALSE))
    if (!any(rows)) return(list(call = evaluate(node), rows = FALSE))
    named <- c("cut", .transform_splines)
    if (name %in% setdiff(.transform_bound, named) && !rows[1L] || name %in% named && !rows[["x"]]) .transform_stop(label, "Supply a predictor as the first argument of ", name, "().")
    vectors <- rep(FALSE, length(parts))
    if (name %in% c("factor", "as.factor", "cut")) vectors <- names(parts) %in% c("levels", "labels", "breaks")
    if (any(rows[vectors])) .transform_stop(label, "Use constant levels, labels and breaks.")
    if (name %in% .transform_splines) {
      if (any(rows[names(parts) != "x"])) .transform_stop(label, "Use constant arguments of ", name, "() besides its predictor.")
      vectors <- names(parts) %in% c("knots", "Boundary.knots")
    }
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
      node <- call("typed", node, if (is.character(value)) "character" else if (is.integer(value)) "integer" else if (is.numeric(value)) "numeric" else "logical")
    } else if (name == "poly") {
      # poly() reads a second predictor with one row as the degree.
      if (sum(rows) > 1L) node[[1L]] <- quote(polym)
      node$coefs <- attr(evaluate(node), "coefs", exact = TRUE)
    } else if (name %in% .transform_splines) {
      # the knots of the training data
      basis <- attributes(evaluate(node))[c("knots", "Boundary.knots", "intercept", if (name == "bs") "degree")]
      node <- as.call(c(node[[1L]], node$x, lapply(basis, unname)))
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

# Values that an integer column can have
.transform_whole <- function(x) x == trunc(x) & abs(x) <= .Machine$integer.max

# The data columns of a call with the types and levels of the training data. A
# comparison or poly() of an ordered factor depends on all of its levels, and
# not on those of the new data. As text, 100000 is "100000" in an integer column
# and "1e+05" in a double one.
# See `.transform_bind()` for restoration of fitted types and levels.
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
    if (is.null(levels)) {
      if (now != "numeric") return(x)
      integer <- if (is.null(transform$types)) is.integer(x) else name %in% transform$integer && all(.transform_whole(x))
      return(if (integer) as.integer(x) else as.double(x))
    }
    x <- as.character(x)
    if (!all(x %in% levels)) .design_stop(paste("Missing or unknown factor level for", name), "BayesTools_design_level")
    switch(type, character = x, logical = x == "TRUE", factor(x, levels = levels, ordered = type == "ordered"))
  })
}

# Coordinates of one transformed predictor: a numeric vector or matrix, or a
# categorical vector. With 'unknown', a value without a fitted level is missing.
# See `.transform_bind()` for evaluation with training quantities held fixed.
.transform_values <- function(transform, data, unknown = FALSE) {
  columns <- .transform_restore(transform, data)
  label <- transform$label
  n <- nrow(data)
  # Numbers as text have the format of the session that built the design.
  old <- options(transform$text)
  on.exit(options(old))
  evaluate <- function(columns) {
    tryCatch(.transform_eval(transform$bound, columns), error = function(e) .transform_stop(label, conditionMessage(e)))
  }
  # Fractions in an integer column do not change the text of its other rows.
  groups <- if (n && length(transform$integer)) split(seq_len(n), lapply(data[transform$integer], .transform_whole), drop = TRUE)
  if (length(groups) > 1L) {
    parts <- lapply(unname(groups), function(rows) evaluate(.transform_restore(transform, data[rows, , drop = FALSE])))
    back <- order(unlist(groups))
    value <- if (is.matrix(parts[[1L]])) do.call(rbind, parts)[back, , drop = FALSE] else do.call(c, parts)[back]
  } else value <- evaluate(columns)
  if (!unknown && is.logical(value) && anyNA(value)) value <- as.double(value)
  if (is.numeric(value)) {
    if (length(dim(value)) == 2L && ncol(value) > 1L) {
      value <- matrix(value, nrow(value), dimnames = list(NULL, colnames(value)))
    } else value <- as.double(value)
    if (NROW(value) != n) .transform_stop(label, "It needs one value per row.")
    bad <- sum(rowSums(!is.finite(as.matrix(value))) > 0)
    if (bad) .transform_stop(label, "It has no finite value in ", bad, " of ", n, " rows.")
  } else {
    if (!.design_categorical(value) || length(value) != n) .transform_stop(label, "It needs one value per row.")
    if (!unknown && anyNA(value)) {
      given <- identical(transform$call[[1L]], quote(factor)) && "levels" %in% names(match.call(base::factor, transform$call))
      .design_stop(paste0("Missing or unknown factor level for ", label, if (given)
        ". If the value is one of the stated levels, use its spelling in as.character(), by default \"100000\" for an integer and \"1e+05\" for another number"),
        "BayesTools_design_level")
    }
  }
  value
}

# See `.transform_bind()` for the fitted predictor stored in the design.
.transform_design <- function(call, label, data, parsing = "declared", weights = NULL) {
  transform <- list(label = label, call = call, sources = .transform_sources(call, label, names(data)))
  columns <- .transform_restore(transform, data)
  transform$types <- vapply(columns, .transform_type, "")
  transform$integer <- names(columns)[vapply(columns, is.integer, NA)]
  transform$text <- options("scipen", "OutDec")
  # New rows with a level that the training data do not have are refused, as
  # for a factor that is a predictor itself.
  transform$levels <- lapply(columns[transform$types != "numeric"], function(x) {
    if (is.factor(x)) levels(x) else if (is.logical(x)) c("FALSE", "TRUE") else unique(x)
  })
  transform$bound <- .transform_bind(call, label, columns, transform$sources, parsing, weights)
  transform$categorical <- .design_categorical(.transform_values(transform, data))
  transform
}

# The predictors of a formula as calls or data columns. Without data, only the
# data columns that each of them needs.
# See `.transform_bind()` for the calls whose levels or numeric columns are counted.
#' @rdname design
#' @order 7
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
#' @rdname design
#' @order 9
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
