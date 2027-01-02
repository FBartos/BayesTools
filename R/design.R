# Each row of the column specification identifies one product of predictor
# coordinates. Zero means that the axis is absent. Interactions, prediction
# and changes of basis use these same coordinates, irrespective of labels.
.design_stop <- function(message, class = "BayesTools_design_input") {

  stop(errorCondition(message, class = c(class, "BayesTools_design_error", "bt_error"), call = NULL))
}

.design_check <- function(design) {

  if (!inherits(design, "bt_design") || !is.environment(design) ||
      !environmentIsLocked(design) || !identical(design$version, 2L) ||
      !is.matrix(design$matrix) || !identical(colnames(design$matrix), design$ids) ||
      !identical(rownames(design$columns), design$ids) ||
      length(design$terms) != length(design$ids)) {
    .design_stop("Expected a design created by bt_design().")
  }
}

.design_data <- function(data) {

  if (!is.data.frame(data) || anyNA(names(data)) || any(!nzchar(names(data))) ||
      anyDuplicated(names(data))) {
    .design_stop("Use a data frame with distinct, nonempty column names.")
  }
}

.design_names <- function(x) {

  is.character(x) && !anyNA(x) && all(grepl("^[A-Za-z][A-Za-z0-9._]*$", x)) &&
    !any(grepl("__xXx__", x, fixed = TRUE))
}

.design_terms <- function(formula, data, columns = names(data)) {

  if (!inherits(formula, "formula") || length(formula) != 2L) {
    .design_stop("Use a one-sided formula such as ~ x * group.")
  }
  formula <- bt_expand_smooths(formula)
  parsed <- tryCatch(stats::terms(formula, data = data), error = function(e) {
    .design_stop(paste("Cannot resolve the design formula.", conditionMessage(e)))
  })
  if (!is.null(attr(parsed, "offset"))) .design_stop("Offsets are not part of a design.")
  labels <- attr(parsed, "term.labels")
  expressions <- as.list(attr(parsed, "variables"))[-1L]
  if (length(labels)) names(expressions) <- rownames(attr(parsed, "factors"))
  # A predictor is a data column or a call such as log(x).
  calls <- expressions[!vapply(expressions, is.symbol, logical(1))]
  sources <- Map(.transform_sources, calls, names(calls), MoreArgs = list(columns = columns))
  parts <- strsplit(labels, ":", fixed = TRUE)
  variables <- unique(as.character(unlist(parts, use.names = FALSE)))
  calls <- calls[names(calls) %in% variables]
  inputs <- unique(unlist(lapply(variables, function(v) if (is.null(calls[[v]])) v else sources[[v]])))
  if (!.design_names(c(setdiff(variables, names(calls)), inputs)) || "intercept" %in% variables) {
    .design_stop("Predictors must have simple names. 'intercept' and '__xXx__' are reserved.")
  }
  missing <- if (!is.null(columns)) setdiff(inputs, columns)
  if (length(missing)) {
    .design_stop(paste("Missing design columns:", paste(missing, collapse = ", ")))
  }
  if (attr(parsed, "intercept") == 1L) {
    labels <- c("intercept", labels)
    parts <- c(list(character()), parts)
  }
  if (!length(labels)) .design_stop("The formula has no design columns.")
  list(variables = variables, labels = labels, parts = parts, factors = attr(parsed, "factors"),
       calls = calls, sources = sources[names(calls)], inputs = as.character(inputs), terms = parsed)
}

.design_contrasts <- function(levels, contrast) {

  choices <- c("meandif", "orthonormal", "treatment", "independent", "cumulative", "cumulative_levels")
  if (!is.character(contrast) || !is.vector(contrast) || !length(contrast) ||
      !all(contrast %in% choices)) {
    .design_stop(paste("Choose a contrast from", paste(choices, collapse = ", ")))
  }
  if (length(contrast) == 1L && is.null(names(contrast))) {
    contrast <- stats::setNames(rep(contrast, length(levels)), names(levels))
  } else if (anyDuplicated(names(contrast)) || !setequal(names(contrast), names(levels))) {
    .design_stop("Name exactly one contrast for each categorical predictor.")
  }
  contrast[names(levels)]
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Factor coefficients in the declared basis
#'
#' `bt_design()` and the exported contrast constructors use these matrices.
#'
#' @section Model and estimand of factor effects:
#' For \eqn{k} levels, let \eqn{f=C\beta} be the unshifted effects, or slopes
#' per unit of the other coordinate in an interaction. Centered contrasts give
#' \eqn{\sum_i f_i=0}. In an additive model with other unshifted terms zero,
#' the equal-level mean is \eqn{b_0-q^\top b} for column shifts \eqn{q} and
#' coefficients \eqn{b}. It equals the intercept \eqn{b_0} when shifts vanish.
#'
#' @section Derivation:
#' 1. Independent coding takes \eqn{C=I_k}, so \eqn{\beta_i=f_i}.
#'    Treatment drops column one, giving \eqn{f_1=0} and
#'    \eqn{\beta_j=f_{j+1}-f_1}. A separate intercept adds to every level.
#' 2. Cumulative levels use \eqn{C_{ij}=1[i\ge j]}.
#'    Hence \eqn{\beta_1=f_1} and \eqn{\beta_j=f_j-f_{j-1}} thereafter.
#'    Cumulative coding drops column one, fixing \eqn{f_1=0} and leaving
#'    \eqn{\beta_j=f_{j+1}-f_j}. `prior_ordered()` constrains the increments.
#' 3. Helmert column \eqn{h_j} has \eqn{-1} in rows one through \eqn{j},
#'    \eqn{j} in the next row and zeros below. It sums to zero, is orthogonal
#'    to later columns (constant on its support), and has squared norm
#'    \eqn{j(j+1)}. For `diagonal` \eqn{\delta} the centered matrix is
#'    \deqn{C_j=h_j/\sqrt{\delta j(j+1)},\quad C^\top C=I/\delta,\quad CC^\top=(I-\mathbf1\mathbf1^\top/k)/\delta.}
#'    The last identity follows because the normalized columns span the
#'    centered space. Thus \eqn{\beta=\delta C^\top f}, or
#'    \deqn{\beta_j=\sqrt{\frac{\delta j}{j+1}}\left(f_{j+1}-\frac{1}{j}\sum_{i=1}^j f_i\right).}
#' 4. Orthonormal coding uses \eqn{\delta=1}. Mean-difference coding uses
#'    \eqn{\delta=1-1/k}, giving row norm one. For covariance
#'    \eqn{\tau^2 I} on coefficients the level variance is
#'    \eqn{\tau^2(1-1/k)/\delta}. Binary mean-difference coding gives
#'    \eqn{(-1,1)^\top}, so the slope is half the level difference.
#'
#' @section What must not change:
#' Preserve the level order, signs and normalization. With an intercept and
#' full indicators the term coefficients need not be separately identified
#' by the likelihood. Disabling contrasts gives indicators. Only independent
#' and cumulative-levels coding allow a single level.
#'
#' @section Decisions:
#' `2026-10-31-centered-contrasts-have-a-fixed-basis`
#'
#' @section Checks:
#' `tests/testthat/test-design.R` and `tests/testthat/test-maths-factor-maps.R`.
#'
#' @param levels Ordered list of labels.
#' @param contrast Coding for this axis.
#' @return A numeric matrix with one row per level.
#' @noRd
.design_codes <- function(levels, contrast) {

  k <- length(levels)
  if (contrast == "independent") return(diag(k))
  if (k < 2L && contrast != "cumulative_levels") .design_stop("A factor contrast requires at least two levels.")
  if (contrast == "treatment") return(diag(k)[, -1L, drop = FALSE])
  if (contrast %in% c("cumulative", "cumulative_levels")) {
    code <- 1 * outer(seq_len(k), seq_len(k), ">=")
    return(if (contrast == "cumulative") code[, -1L, drop = FALSE] else code)
  }

  # Helmert column j has squared length j(j+1). The orthonormal basis
  # projects onto the centred space with diagonal 1 - 1/k. Normalizing
  # that diagonal gives unit prior variance on every level deviation.
  j <- seq_len(k - 1L)
  diagonal <- if (contrast == "meandif") (k - 1) / k else 1
  sweep(unname(stats::contr.helmert(k)), 2L, sqrt(j * (j + 1) * diagonal), "/")
}

# See `.design_codes()` for coefficient meanings and the indicator fallback.
.factor_contrast <- function(n, contrasts, type) {

  if (!isTRUE(contrasts) && !isFALSE(contrasts)) {
    .design_stop("Set 'contrasts' to TRUE or FALSE.")
  }
  if (!is.null(dim(n))) .design_stop("Supply a level count or a vector of levels.")
  k <- if (length(n) == 1L && is.numeric(n)) n else length(n)
  min_k <- if (type %in% c("independent", "cumulative_levels")) 1L else 2L
  if (!is.numeric(k) || !is.finite(k) || k != floor(k) || k < min_k) {
    .design_stop("Not enough degrees of freedom to define contrasts.")
  }
  k <- as.integer(k)
  if (!contrasts || type == "independent") return(diag(k))
  .design_codes(seq_len(k), type)
}

# See `.design_codes()` for unit row norms.
#' @rdname contr.BayesTools
#' @order 2
contr.meandif <- function(n, contrasts = TRUE) .factor_contrast(n, contrasts, "meandif")

# See `.design_codes()` for unit column norms.
#' Contrast matrices for factor effects
#'
#' Construct the coding of one categorical predictor for [bt_design()].
#'
#' @param n A level count or a vector of levels. Supply at least two levels
#'   except for `contr.independent()` and `contr.monotonic()`, which allow one.
#' @param contrasts Return the requested coding. With `FALSE` return the
#'   identity matrix.
#'
#' @details
#' `contr.orthonormal()` normalizes the Helmert basis. Each column sums
#' to zero and has unit length. Under a spherical coefficient prior any
#' orthonormal basis of this centered space gives the same exchangeable
#' law for the level deviations \insertCite{rouder2012default}{BayesTools}.
#'
#' `contr.meandif()` divides these columns by \eqn{\sqrt{1-1/k}} for `k`
#' levels. Each row then has unit length. Under a spherical prior each
#' deviation from the unweighted grand mean has the same marginal law as
#' one coded coefficient, regardless of the number of levels.
#'
#' `contr.independent()` uses one indicator per level.
#' `contr.cumulative()` sums increments from a first level fixed at zero.
#' `contr.monotonic()` includes a first increment for that level too.
#' These last two matrices implement `"cumulative"` and `"cumulative_levels"`
#' respectively. The last row sums all increments in either coding.
#'
#' @returns An unnamed numeric matrix with one row per level. The centered
#' and cumulative contrasts have `k - 1` columns. Independent and
#' cumulative-levels coding and the identity matrix have `k` columns.
#' @references
#' \insertAllCited{}
#' @seealso [prior_factor()], [prior_ordered()]
#' @examples
#' contr.orthonormal(c(1, 2))
#' contr.orthonormal(c(1, 2, 3))
#' contr.meandif(c(1, 2))
#' contr.meandif(c(1, 2, 3))
#' contr.independent(c(1, 2))
#' contr.independent(c(1, 2, 3))
#' contr.cumulative(c("low", "mid", "high"))
#' contr.monotonic(c("low", "mid", "high"))
#' @name contr.BayesTools
#' @aliases contr.orthonormal
#' @rdname contr.BayesTools
#' @order 1
contr.orthonormal <- function(n, contrasts = TRUE) .factor_contrast(n, contrasts, "orthonormal")

# See `.design_codes()` for the indicator basis.
#' @rdname contr.BayesTools
#' @order 3
contr.independent <- function(n, contrasts = TRUE) .factor_contrast(n, contrasts, "independent")

# See `.design_codes()` for successive differences from a zero baseline.
#' @rdname contr.BayesTools
#' @order 4
contr.cumulative <- function(n, contrasts = TRUE) .factor_contrast(n, contrasts, "cumulative")

# See `.design_codes()` for cumulative levels including the first increment.
#' @rdname contr.BayesTools
#' @order 5
contr.monotonic <- function(n, contrasts = TRUE) .factor_contrast(n, contrasts, "cumulative_levels")

#' @rdname design
#' @order 10
bt_term_id <- function(term, prefix = NULL) {
  if (!is.character(term) || anyNA(term)) {
    .design_stop("Supply character term names.")
  }
  encoded <- gsub(":", "__xXx__", term, fixed = TRUE)
  if (is.null(prefix)) return(encoded)
  if (!is.character(prefix) || length(prefix) != 1L || is.na(prefix) || !.design_names(prefix)) {
    .design_stop("Supply a valid single prefix.")
  }
  paste0(prefix, "_", encoded)
}

#' @rdname design
#' @order 11
bt_term_label <- function(id) {
  if (!is.character(id) || anyNA(id)) {
    .design_stop("Supply character term identifiers.")
  }
  gsub("__xXx__", ":", id, fixed = TRUE)
}

# The predictors of a term with several numeric columns
.design_wide <- function(design, term) {
  own <- design$columns[match(term, design$terms), names(design$numeric)] > 0L
  names(design$numeric)[own & vapply(names(design$numeric), .design_columned, NA, design = design)]
}

# Whether the columns of a numeric predictor have numbers, as in poly(x, 2)[1]
.design_columned <- function(design, v) !identical(unname(design$numeric[[v]]), v)

# See `bt_design()` for the ordering of product coordinates.
.design_layout <- function(spec, codes, numeric, prefix, positions = NULL) {

  blocks <- lapply(seq_along(spec$parts), function(j) {
    part <- spec$parts[[j]]
    axes <- lapply(part, function(v) {
      if (!is.null(positions) && !is.null(positions[[j]][[v]])) return(positions[[j]][[v]])
      if (is.null(codes[[v]])) seq_along(numeric[[v]]) else seq_len(ncol(codes[[v]]))
    })
    # As in a model matrix, the first axis varies fastest within a term.
    indices <- if (length(axes)) expand.grid(axes, KEEP.OUT.ATTRS = FALSE)
    n <- if (length(axes)) nrow(indices) else 1L
    block <- matrix(0L, n, length(spec$variables), dimnames = list(NULL, spec$variables))
    if (length(part)) block[, part] <- as.matrix(indices)
    block
  })
  widths <- vapply(blocks, nrow, integer(1))
  terms <- rep(spec$labels, widths)
  ids <- bt_term_id(terms, prefix)
  multi <- rep(widths > 1L, widths)
  ids[multi] <- paste0(ids[multi], "[", sequence(widths)[multi], "]")
  if (anyDuplicated(ids)) .design_stop("Several terms resolve to the same coefficient ID.")
  columns <- do.call(rbind, blocks)
  rownames(columns) <- ids
  list(terms = terms, ids = ids, columns = columns)
}

.design_categorical <- function(x) {

  is.null(dim(x)) && (is.factor(x) || is.character(x) || is.logical(x))
}

.design_numeric <- function(x) {

  is.numeric(x) && is.null(dim(x)) && (!is.object(x) || identical(class(x), "AsIs")) && all(is.finite(x))
}

.factor_levels <- function(x) {

  if (is.logical(x)) c("FALSE", "TRUE") else if (is.factor(x)) levels(x) else levels(factor(x))
}

# The values of the predictors, with one matrix for a polynomial
# See `.transform_bind()` for prediction from bound inputs.
.design_inputs <- function(variables, transforms, data) {

  lapply(stats::setNames(nm = variables), function(v) {
    if (is.null(transforms[[v]])) data[[v]] else .transform_values(transforms[[v]], data)
  })
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Product columns and averages over factor levels
#'
#' `bt_design()` and `bt_design_at()` evaluate the same basis on any rows.
#'
#' @section Model and estimand of design evaluation:
#' Conditional on training data and coefficients \eqn{b}, the linear predictor
#' is \eqn{\eta_i=\sum_j X_{ij}b_j}. For the factors in `average` return
#' columns whose product with \eqn{b} equals the uniform mean of \eqn{\eta_i}
#' over their full Cartesian level grid, holding other axes fixed.
#'
#' @section Derivation:
#' 1. For axis \eqn{v}, the position `rank` \eqn{r_{jv}=0} contributes one.
#'    Otherwise `values` is the selected numeric column
#'    \eqn{(x_{iv,r}-c_{vr})/s_{vr}} or the level entry
#'    \eqn{C_v[\ell_{iv},r]}. Here \eqn{x} includes trained calls,
#'    \eqn{c} is `center` and \eqn{s} is `scale`.
#' 2. Write these entries as \eqn{a_{ijv}}. Each product contains at most one
#'    column per axis, so finite summation over the grid separates:
#'    \deqn{X_{ij}=\prod_{v\notin A}a_{ijv}\prod_{v\in A}\left[\frac1{k_v}\sum_{\ell=1}^{k_v}a_{ijv}(\ell)\right]-q_j.}
#'    `out` accumulates the products. Centered contrast means are exactly zero.
#'    Subtract the saved column `shift` \eqn{q_j} last (zero when absent).
#'
#' @section What must not change:
#' Average on the linear predictor scale, with equal mass on every declared
#' level including unobserved levels. Preserve the shift even for a zero product.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-design-R.R` and `tests/testthat/test-maths-factor-maps.R`.
#'
#' @param design Fitted basis or training fields.
#' @param data Rows to evaluate.
#' @param average Names of factors to average.
#' @return Matrix in coefficient order.
#' @noRd
.design_matrix <- function(design, data, average = character()) {

  missing <- setdiff(design$inputs, names(data))
  if (length(missing)) {
    .design_stop(paste("Missing design columns:", paste(missing, collapse = ", ")))
  }
  inputs <- .design_inputs(setdiff(design$variables, average), design$transforms, data)
  out <- matrix(1, nrow(data), length(design$ids), dimnames = list(rownames(data), design$ids))
  for (v in design$variables) {
    x <- inputs[[v]]
    rank <- design$columns[, v]
    active <- which(rank != 0L)
    if (v %in% average) {
      # Equal weights over the full Cartesian product factor by axis.
      # Use the structural zero for a centered contrast, so cancellation
      # cannot introduce a spurious inclusion event through roundoff.
      means <- colMeans(design$contrasts[[v]])[rank[active]]
      centered <- vapply(design$terms[active], function(term) {
        design$term_contrast[[term]][[v]] %in% c("meandif", "orthonormal")
      }, logical(1))
      means[centered] <- 0
      values <- matrix(means, nrow(data), length(active), byrow = TRUE)
    } else if (is.null(design$levels[[v]])) {
      if (is.null(design$transforms[[v]]) && !.design_numeric(x)) .design_stop(paste("Expected finite numeric values for", v))
      columns <- design$numeric[[v]][rank[active]]
      values <- matrix(as.double(x), nrow(data))[, rank[active], drop = FALSE]
      values <- sweep(sweep(values, 2L, design$center[columns]), 2L, design$scale[columns], "/")
    } else {
      if (!.design_categorical(x)) .design_stop(paste("Expected categorical values for", v))
      rows <- match(as.character(x), design$levels[[v]])
      if (anyNA(rows)) {
        .design_stop(paste("Missing or unknown factor level for", v), "BayesTools_design_level")
      }
      values <- design$contrasts[[v]][rows, rank[active], drop = FALSE]
    }
    out[, active] <- out[, active, drop = FALSE] * values
  }
  if (any(!is.finite(out))) {
    .design_stop("The design matrix is outside numeric range.", "BayesTools_design_numeric")
  }
  if (is.null(design$shift)) out else sweep(out, 2L, design$shift)
}

# The means of the columns, which make the intercept the linear predictor at
# these means, as in brms. The columns of splines stay as they are.
# See `bt_design()` for centering after forming products.
.design_shift <- function(design, weights) {
  if (!"intercept" %in% design$terms) .design_stop("Centering the columns needs an intercept in the formula.")
  splines <- names(Filter(function(transform) as.character(transform$call[[1L]])[1L] %in% c("linear", "smooth"), design$transforms))
  own <- design$terms != "intercept" & rowSums(design$columns[, splines, drop = FALSE] != 0L) == 0
  out <- .design_moments(design$matrix, weights)$means
  replace(out, !own, 0)
}

# One TRUE or FALSE for all numeric predictors, or one named setting for each
.design_switch <- function(value, axes, name) {
  if (is.list(value) && all(lengths(value) == 1L)) value <- unlist(value)
  if (!is.logical(value) || !length(value) || anyNA(value) || is.null(names(value)) && length(value) != 1L) {
    .design_stop(paste0("'", name, "' must be TRUE, FALSE", if (name == "center") ", \"columns\"",
                        " or one of them for each numeric predictor, such as list(x = TRUE, z = FALSE)."))
  }
  if (is.null(names(value))) return(stats::setNames(rep(value, length(axes)), axes))
  names(value) <- bt_match_terms(names(value), axes)
  if (anyDuplicated(names(value)) || !setequal(names(value), axes)) {
    .design_stop(paste0("Name each numeric predictor once in '", name, "': ", paste(axes, collapse = ", "), "."))
  }
  value[axes]
}

.valid_weights <- function(weights, n) {
  is.numeric(weights) && is.null(dim(weights)) && length(weights) == n && all(is.finite(weights) & weights >= 0) &&
    is.finite(sum(weights)) && sum(weights) > 0
}

# The mean and SD of each column, with optional frequencies of the rows
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Training means and sample standard deviations
#'
#' `bt_design()` uses these moments for scaling, shifts and reference grids.
#'
#' @section Model and estimand of frequency moments:
#' For training values \eqn{x_{ij}} with nonnegative frequencies \eqn{w_i}
#' (default one) and \eqn{N=\sum_i w_i}, the targets are
#' \deqn{\bar x_j=\frac{\sum_i w_i x_{ij}}{N},\qquad s_j=\sqrt{\frac{\sum_i w_i(x_{ij}-\bar x_j)^2}{N-1}}.}
#'
#' @section Derivation:
#' 1. Repeating each row an integer number of times gives these two sums.
#'    The same formulas define fractional frequencies. `n` is the total mass.
#' 2. `keep` excludes zero weights. For constant supported values the mean
#'    equals that value exactly. `sds` is undefined for \eqn{N\le1}.
#'
#' @section What must not change:
#' Normalizing the frequencies changes the sample variance. They do not
#' multiply the likelihood.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-maths-factor-maps.R`.
#'
#' @param x Numeric training columns.
#' @param weights Optional row frequencies.
#' @return Column means and sample SDs.
#' @noRd
.design_moments <- function(x, weights = NULL) {

  columns <- stats::setNames(seq_len(ncol(x)), colnames(x))
  # A mean that only rounding moves from zero would make the original units of a centered predictor differ
  exact <- function(mean, x) if (isTRUE(abs(mean) <= 4 * .Machine$double.eps * max(abs(x)))) 0 else mean
  if (is.null(weights)) {
    return(list(means = vapply(columns, function(j) exact(mean(x[, j]), x[, j]), numeric(1)),
                sds = vapply(columns, function(j) stats::sd(x[, j]), numeric(1))))
  }
  n <- sum(weights)
  keep <- weights > 0
  means <- vapply(columns, function(j) {
    if (all(x[keep, j] == x[keep, j][1L])) return(as.numeric(x[keep, j][1L]))
    exact(stats::weighted.mean(x[, j], weights), x[keep, j])
  }, numeric(1))
  sds <- vapply(columns, function(j) {
    if (n <= 1) return(NA_real_)
    sqrt(sum(weights[keep] * (x[keep, j] - means[[j]])^2) / (n - 1))
  }, numeric(1))
  list(means = means, sds = sds)
}

# Reference settings of the data columns that a transformation reads: the
# levels of a categorical column or of factor(x), and otherwise the moments and
# the range of the training values. A logical column has both levels and a mean. 'examples' has values with every level of
# each categorical transformation.
# See `bt_grid()` for reference settings of transformed predictors.
.design_references <- function(input, transforms, data, weights) {

  sources <- unique(unlist(lapply(transforms, `[[`, "sources"), use.names = FALSE))
  lapply(stats::setNames(nm = sources), function(name) {
    x <- data[[name]]
    if (is.logical(x)) return(list(values = c(FALSE, TRUE), mean = .design_moments(cbind(as.double(x)), weights)$means[[1L]]))
    if (.design_categorical(x)) {
      # Some transformations, such as factor(x), have no value at a level without data.
      levels <- levels(factor(x))
      accepted <- function(t, level) {
        setting <- data[1L, , drop = FALSE]
        setting[[name]] <- factor(level, levels(x))
        value <- tryCatch(.transform_values(t, setting), error = function(e) NULL)
        fitted <- input[[t$label]]
        !is.null(value) && (!.design_categorical(fitted) || as.character(value) %in% c(levels(fitted), as.character(fitted)))
      }
      readers <- Filter(function(t) name %in% t$sources, transforms)
      for (level in setdiff(levels(x), levels)) {
        if (all(vapply(readers, accepted, NA, level))) levels <- c(levels, level)
      }
      if (is.factor(x)) levels <- intersect(levels(x), levels)
      return(list(values = factor(levels, levels = levels)))
    }
    x <- as.double(x)
    users <- Filter(function(t) name %in% t$sources && .design_categorical(input[[t$label]]), transforms)
    examples <- lapply(users, function(t) sort(unique(x[!duplicated(as.character(input[[t$label]]))])))
    # factor(x) and factor(x - 1) have a level for each value of x.
    levels <- any(vapply(users, function(t) {
      identical(t$bound[[1L]], quote(factor)) && identical(t$sources, name) && length(examples[[t$label]]) == length(unique(x))
    }, NA))
    moments <- .design_moments(cbind(x), weights)
    list(values = if (levels) sort(unique(x)), examples = examples, mean = moments$means[[1L]],
         sd = moments$sds[[1L]], range = range(x))
  })
}

# The data columns of each predictor
# See `bt_grid()` for reference settings of transformed predictors.
.design_reads <- function(variables, transforms) {
  lapply(stats::setNames(nm = variables), function(v) if (is.null(transforms[[v]])) v else transforms[[v]]$sources)
}

# Sets of predictors that share data columns, of which at least one reads several
# See `bt_grid()` for reference settings of transformed predictors.
.design_joint <- function(reads) {
  sets <- list()
  for (v in names(reads)) {
    shared <- vapply(sets, function(set) any(reads[[v]] %in% unlist(reads[set])), NA)
    sets <- c(sets[!shared], list(c(unlist(sets[shared]), v)))
  }
  Filter(function(set) any(lengths(reads[set]) > 1L), sets)
}

# One observed row for each combination of the levels of categorical predictors
# that share data columns, such as cut(x - z, breaks) and factor(x)
# See `bt_grid()` for reference settings of transformed predictors.
.design_combinations <- function(input, transforms, data) {

  reads <- .design_reads(names(Filter(.design_categorical, input)), transforms)
  lapply(.design_joint(reads), function(set) {
    levels <- as.data.frame(lapply(input[set], as.character), optional = TRUE)
    rows <- !duplicated(levels)
    list(levels = levels[rows, , drop = FALSE], data = data[rows, unique(unlist(reads[set])), drop = FALSE])
  })
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Training basis for a regression predictor
#'
#' Freezes the axes used in prediction and the coefficient map `bt_basis()`.
#'
#' @section Model and estimand of the fitted design:
#' For a fixed training sample and coefficient vector \eqn{b}, the model uses
#' the linear predictor \eqn{Xb} with one column for each product specified by
#' the formula. Its basis depends on the predictors alone. The outcome law
#' and coefficient priors belong to the calling model.
#'
#' @section Derivation:
#' 1. Bind transformed calls on original data and record the levels and numeric
#'    columns. A logical predictor is a factor with the levels FALSE and TRUE.
#' 2. `.design_codes()` or `.r_coding()` supplies the categorical columns.
#'    `.design_layout()` enumerates products with the first axis varying
#'    fastest. The empty product is the intercept.
#' 3. Given means and SDs from `.design_moments()`, use for each numeric axis
#'    \eqn{c=\bar x} when centering it (zero otherwise), and \eqn{s}
#'    equal to the sample SD when scaling it (one otherwise). A transformed
#'    mean within \eqn{10^{-14}n\max_i|x_i|} of zero for \eqn{n} rows is
#'    treated as zero. The penalized columns of `.smooth_basis()` keep divisor one.
#' 4. `.design_matrix()` forms products \eqn{P_{ij}}. With `center = "columns"`
#'    use zero axis centers and `.design_shift()` to set
#'    \deqn{X_{ij}=P_{ij}-q_j,\qquad q_j=\frac{\sum_i w_i P_{ij}}{\sum_i w_i}.}
#'    Set \eqn{q_j=0} for the intercept and products involving `linear()` or
#'    `smooth()`. Other centering modes use zero column shifts throughout.
#'
#' @section What must not change:
#' Centering a product differs from multiplying centered axes. Keep all
#' training choices fixed when evaluating new rows. The contrast belongs to the
#' factor and holds in every term. Scaling and parsing are independent options.
#'
#' @section Decisions:
#' `2027-01-01-formula-parsing-changes-treatment-factors-only`
#'
#' @section Checks:
#' `tests/testthat/test-design.R`, `tests/testthat/test-design-R.R` and
#' `tests/testthat/test-maths-factor-maps.R`.
#'
#' @param formula One-sided predictor formula.
#' @param data Training rows.
#' @param prefix Coefficient prefix.
#' @param scale Divide numeric predictors by their training SDs, for all or by name.
#' @param contrast Factor coding.
#' @param formula_parsing Declared or R term coding.
#' @param random Whether constructing random-coefficient columns.
#' @param weights Optional training frequencies.
#' @param center Center predictors, for all or by name, or center columns.
#' @return A locked design with its fitted matrix and training settings.
#' @name bt_design
#' @noRd
NULL
#' Build and reuse a fixed-effect design
#'
#' Resolve the coding of a formula on training data. Reuse its predictor
#' levels, contrasts, scaling and column order to evaluate new rows or
#' express fitted coefficients in the original predictor units.
#'
#' @param weights Optional finite nonnegative frequencies with positive sum for training means
#'   and SDs. The variance divisor is the sum of frequencies minus one.
#'   A weighted SD needs a sum above one. These weights do not change the likelihood or drop factor levels.
#' @param average Distinct factor names. Average the basis equally over all
#'   combinations of their recorded levels, including unused levels.
#'   Keep all input columns in `newdata` even for averaged factors.
#' @param formula A one-sided formula with an optional intercept, predictors
#'   and interactions. For example, `~ x * g` includes both main effects
#'   and their interaction. A predictor is a data column or a function of data
#'   columns such as `log(x)` or `poly(x, 2)`, see Details.
#' @param data A training data frame with at least one row. Continuous
#'   predictors must be finite numeric or integer vectors. Factors, characters and
#'   logical predictors are categorical, the last with the levels `FALSE` and `TRUE`. Supply complete predictor values.
#'   `bt_formula_axes()` reads only the formula without data.
#' @param prefix A coefficient name prefix starting with a letter. Names can
#'   contain letters, digits, underscores and periods. The predictor name
#'   `intercept` and the interaction separator `__xXx__` are reserved.
#' @param formula_parsing Use `"declared"` for the same columns of a factor
#'   in every term or `"R"` for one column per level of a factor with treatment
#'   contrasts in the terms where \code{\link[stats]{lm}} uses them. Other
#'   contrasts have the same columns with both options.
#' @param random Logical. Designs of random coefficients
#'   cannot use `center = "columns"` or a penalized `smooth()` term.
#' @param scale `TRUE` or `FALSE` for all continuous predictors, or a named list
#'   with one of them for each, such as `list(x = TRUE, z = FALSE)`. If true, divide the
#'   predictor by its sample standard deviation before forming interactions. It then
#'   needs a positive finite standard deviation.
#' @param center As `scale`, or `"columns"`. If true, subtract the
#'   training mean of the predictor before forming interactions. The default centers the predictors
#'   that are scaled. `"columns"` instead subtracts the training mean of every
#'   non-intercept column of the design, including factors and interactions,
#'   except terms containing
#'   `linear(s())` or `smooth(s())`. The intercept is then the linear predictor at these means, as in the
#'   brms package. It needs an intercept in the formula.
#'   The applied column shifts are stored in `shift`.
#' @param columns Names of the data columns, if known. A call that reads
#'   another name is refused.
#' @param contrast A single coding for all categorical predictors or a character
#'   vector naming one coding per categorical predictor. Choices are
#'   `"meandif"`, `"orthonormal"`, `"treatment"` and
#'   `"independent"`, or ordered `"cumulative"` and
#'   `"cumulative_levels"`. See \code{\link{prior_ordered}}.
#' @param design A design record returned by `bt_design()`.
#' @param designs A list of such records, of effects that add up.
#' @param newdata A data frame with the data columns in `design$inputs`. Extra
#'   columns are ignored. Categorical labels must belong to the recorded levels.
#'   A predictor-free design needs only the requested number of rows.
#' @param term A term label from `design$terms`, such as `"g"`,
#'   `"x:g"` or `"intercept"`.
#' @param terms,known Term labels as a user wrote them, and the labels to match.
#' @param id Character vector of encoded term or coefficient identifiers.
#' @details
#' A penalized spline `s(x)` with one penalty from \pkg{mgcv}, with optional
#' constants `k`, `bs` and `m`, stands for two terms.
#' `linear(s(x))` is the part of the spline without a penalty, by default a
#' straight line, and `smooth(s(x))` the deviation from it, whose columns are
#' orthogonal to the straight line over the observations in `data` with their `weights`. With
#' `formula_parsing = "R"`, they are those of \pkg{mgcv} and \pkg{brms}, which can leave
#' a substantial linear component in the penalized columns. The columns are
#' scaled so that the penalty is the sum of the squared coefficients. A sample of
#' normal coefficients with one standard deviation,
#' `prior_regularized("ridge", scale)`, is thus the prior of the smooth
#' as a mixed model. Its columns are not standardized. A formula can also have one of the parts, as
#' `x + smooth(s(x))`. `bt_expand_smooths()` writes both parts of
#' additive `s()` terms on the right side of the formula.
#'
#' With `formula_parsing = "declared"` the design uses declared contrasts throughout. Omitting an intercept or a
#' main effect leaves the coding of a factor unchanged. With treatment coding
#' this fixes a coefficient of the reference level at zero. For example,
#' `~ f + f:x` has no slope of `x` for the first level of `f`. With centered
#' coding the average slope over the levels is zero.
#' `bt_restrictions()` lists these consequences of a formula. The mean-difference
#' coding divides an orthonormal Helmert basis by \eqn{\sqrt{1-1/k}} for
#' \eqn{k} levels, giving unit row norms. The first and second levels of a
#' binary factor have codes \eqn{-1} and \eqn{1}. Treatment coding uses the
#' first level as the reference. Independent coding uses one indicator per
#' level. Independent and cumulative-levels coding also permit a single level.
#' All other codings require at least two levels.
#' See [contr.meandif()] for the full contrast matrices. The design keeps
#' declared factor levels, including unused levels, and uses the order of
#' `factor()` for character and logical predictors.
#'
#' A predictor can be a call to the arithmetic and comparison operators,
#' `round()`, `floor()`, `ceiling()`, `I()`, `log()`, `log2()`,
#' `log10()`, `log1p()`, `exp()`, `expm1()`,
#' `sqrt()`, `abs()`, `sign()`, `sin()`, `cos()`, `tan()`, `asin()`, `acos()`,
#' `atan()`, `sinh()`, `cosh()`, `tanh()`, `plogis()`, `qlogis()`, `pnorm()`,
#' `qnorm()`, `pmin()`, `pmax()`, `ifelse()`,
#' `cut()` with break points, `factor()`, `as.factor()`,
#' `scale()`, `poly()`, and `ns()` and `bs()` of the
#' \pkg{splines} package. The calls read data columns, constants and,
#' unless the data have a column of this name, `pi`, `T` and `F`. They do not read
#' variables of the calling environment. As in \code{\link[stats]{lm}}, use
#' `I(x^2)` for a power, because `x^2` equals `x` in a formula.
#' Use `c()` or `seq()` with constants to specify breaks, levels or
#' knots. Use `poly()`, `ns()` and `bs()` as predictors in their own right.
#' Compute other functions in the data before building the design.
#'
#' Each distinct call is a predictor of its own. It is evaluated on the
#' original values, and its result is then centered and scaled like a data
#' column. All quantities that depend on more than one row keep their training
#' values for new data: the types and levels of the columns, how R writes numbers as text, the coefficients of `poly()`, the knots of `ns()` and `bs()`, the center and scale
#' of `scale()`, the levels of `factor()` and the values of
#' `mean()`, `median()`, `sd()`, `min()`, `max()` and
#' `quantile()`. A call without a finite value in any row is refused.
#'
#' `poly(x, k)` is one term with `k` coefficients, which share a prior
#' declaration and a gate. The `center` and `scale` options apply to each column. So are
#' the splines `ns(x, k)` and `bs(x, k)`, without the prefix
#' `splines::`. Basis construction ignores `weights`, as in \code{\link[stats]{lm}}. With an
#' intercept, the columns of `poly(x, 2)` span those of `x + I(x^2)`, but do not
#' depend on the origin of `x`. `I((x - mean(x))^2)` is a centered
#' square.
#'
#' Offsets, response terms and random effects are not part of a design. The
#' formula expression is retained without its calling environment. Prediction
#' uses the resolved columns, so changes to the original data or global
#' contrast settings cannot affect the result.
#'
#' With `formula_parsing = "R"`, a factor with treatment contrasts becomes
#' independent in the terms where \code{\link[stats]{lm}} has one coefficient per
#' level: the first factor of a formula without an intercept, and a term without
#' its lower-order terms. For example, `~ g + g:x` uses contrasts for `g` and one
#' slope per level for `g:x`. Mean-difference, orthonormal, independent and
#' ordered contrasts hold in every term.
#'
#' The coefficient map expands each standardized product algebraically,
#' independently of the rank of the training matrix. For example, centering a
#' slope shifts the intercept, and centering a numeric predictor crossed with
#' a factor shifts the factor coefficients. A complete set of independent
#' level indicators can absorb a missing common shift. Otherwise, when a
#' centered slope induces a constant in a model without a fitted intercept,
#' the last row of `bt_basis()` represents that derived intercept. Append
#' a column of ones to the original-unit design to evaluate those coefficients.
#' Unresolved shifts into other missing terms, such as a factor main effect
#' in `~ x:g`, raise a `BayesTools_design_basis_unavailable` error.
#' Prediction on the fitted basis remains available. The map does not multiply coefficients by
#' any model-specific scale.
#'
#' @returns `bt_design()` returns a locked `bt_design` record. Its
#' `matrix` has one row per training row and one column per coefficient.
#' The character vectors `ids` and `terms` identify each column and
#' its term. Multiple columns of a term receive one-based suffixes such as
#' `mu_g[1]`. Interaction IDs use `__xXx__` between predictor names.
#' The record also stores the `formula`, `prefix`, `variables`,
#' `levels`, `contrast` names, `contrasts` matrices, training
#' `means` and `sds`, applied `center` and `scale`, and
#' the integer coordinate layout `columns`. The columns of each numeric
#' predictor in `numeric`, such as `poly(x, 2)[1]`, name the elements of `means`, `sds`,
#' `center` and `scale`. `centered` and `scaled` have one setting per numeric predictor. `sources` lists the data columns that
#' each term comes from, `inputs` those of the whole design, and
#' `transforms` the predictors that are calls. `references` has the
#' levels, or the mean, SD and range, of the data columns that calls read. The `coding` field
#' records the parser. The `term_contrast` list identifies the effective
#' basis for each categorical axis of each term. With R parsing `promoted` lists
#' the treatment factors that are independent in a term.
#'
#' `bt_design_at()` returns a numeric matrix in the same column order.
#' `bt_design_levels()` returns a data frame with the levels of the categorical
#' predictors at each row of `newdata`, including those that are calls. A value
#' without a level in the training data is missing, but an unknown label of a
#' categorical column that a call reads is an error.
#' `bt_grid()` returns a predictor data frame varying the selected
#' factors over their levels and selected continuous predictors over their
#' training mean and one standard deviation either side. Other predictors
#' take their first level or training mean. It varies the data columns of a
#' predictor that is a call, within the range of the training data.
#' For categorical calls on numeric inputs it uses observed examples of
#' the resulting levels, for several inputs from the same row. Factors that
#' share a column with such a call take one row for each combination of their
#' levels. Combinations that the data do not have are taken from crossed
#' settings of the columns. A numeric predictor of the term that reads such a
#' column is crossed over its values in the observed rows. A term is refused
#' if these settings do not give every combination of the levels in the data.
#' A level without data is left out unless they give all of its combinations.
#' A term is also refused if its settings have more than 100,000 combinations.
#' A numeric grid requires distinct finite settings.
#'
#' `bt_formula_axes()` returns a list with one element per predictor of
#' the formula, with its data columns `sources`, whether it is
#' `categorical`, and its number of numeric `columns` or levels. The
#' latter two are missing without data. `bt_match_terms()` returns the
#' labels in `known` that name the same term up to spaces and the order of
#' an interaction, and other labels unchanged.
#'
#' `bt_original_designs()` returns a list with a record for each set of designs
#' that have one basis: their positions in `blocks`, and the `design` and the `basis`
#' of `bt_original_design()`, whose columns are the coefficients of these designs in turn.
#' `bt_expand_smooths()` returns a formula. `bt_term_id()` replaces colons by `__xXx__` and optionally
#' prepends the prefix and an underscore. `bt_term_label()` reverses the
#' separator substitution and keeps any prefix and index.
#'
#' `bt_basis()` returns a numeric matrix with output coefficient
#' IDs on the rows and fitted IDs on the columns. For a fitted coefficient
#' column vector `b`, the original-unit vector is
#' `bt_basis(design) %*% b`.
#'
#' `bt_original_design()` takes a design and its training
#' `data` and returns a list with the unscaled `design` and the
#' `basis` to its coefficients. It adds the intercept and the lower-order terms
#' that a formula such as `~ x:z` omits but the centering of its predictors
#' induces, where `bt_basis()` has no result or an additional row. The fitted
#' model keeps its coefficients. Data that do not reproduce the design are refused.
#'
#' @examples
#' d <- data.frame(x = c(1, 3, 5, 7), g = factor(c("a", "b", "b", "a")))
#' design <- bt_design(~ x * g, d)
#' bt_design_at(design, bt_grid(design, "g"))
#' raw <- bt_design(~ x * g, d, scale = FALSE)
#' curve <- bt_design(~ poly(x, 2) + log(x), d)
#' bt_design_at(curve, data.frame(x = 4))
#' groups <- bt_design(~ cut(x, c(0, 4, 8)), d)
#' bt_design_levels(groups, data.frame(x = c(2, 6, 10)))
#' all.equal(raw$matrix %*% bt_basis(design), design$matrix)
#' @aliases design
#' @rdname design
#' @order 1
bt_design <- function(formula, data, prefix = "mu", scale = TRUE, contrast = "meandif",
                      formula_parsing = "declared", random = FALSE, weights = NULL, center = scale) {

  .design_data(data)
  if (!nrow(data)) .design_stop("Training data must contain at least one row.")
  if (length(prefix) != 1L || !.design_names(prefix)) .design_stop("Invalid coefficient prefix.")
  by_column <- identical(center, "columns")
  if (by_column) center <- FALSE
  if (!is.character(formula_parsing) || length(formula_parsing) != 1L ||
      !formula_parsing %in% c("declared", "R") || !(isTRUE(random) || isFALSE(random))) {
    .design_stop("Use formula_parsing = 'declared' or 'R' and a logical random flag.")
  }
  if (by_column && random) .design_stop("Random effects have no centered columns.")
  if (!is.null(weights) && !.valid_weights(weights, nrow(data))) {
    .design_stop("Supply a nonnegative frequency per training row with a finite positive sum.")
  }
  spec <- .design_terms(formula, data)
  transforms <- Map(.transform_design, spec$calls, names(spec$calls), MoreArgs = list(data = data, parsing = formula_parsing, weights = weights))
  input <- .design_inputs(spec$variables, transforms, data)
  factor_axes <- vapply(input, .design_categorical, logical(1))
  # Only a transformation such as poly(x, 2) can have several columns.
  numeric_axes <- vapply(names(input), function(v) {
    if (is.null(transforms[[v]])) .design_numeric(input[[v]]) else is.numeric(input[[v]])
  }, logical(1))
  invalid <- names(input)[!(factor_axes | numeric_axes)]
  if (length(invalid)) {
    .design_stop(paste("Expected complete numeric or categorical columns:", paste(invalid, collapse = ", ")))
  }
  levels <- lapply(input[factor_axes], .factor_levels)
  for (v in names(levels)) {
    if (!length(levels[[v]]) || anyNA(levels[[v]]) || anyNA(input[[v]])) {
      .design_stop(paste("Missing or invalid factor levels for", v), "BayesTools_design_level")
    }
  }
  coding <- .design_contrasts(levels, contrast)
  # The columns of each numeric predictor
  # The columns of a basis have numbers, also if it has only one.
  numeric <- lapply(stats::setNames(nm = names(input)[numeric_axes]), function(v) {
    basis <- !is.null(transforms[[v]]) && grepl("^([[:alnum:].]+::)?(poly|ns|bs)$", deparse1(transforms[[v]]$call[[1L]]))
    if (basis || is.matrix(input[[v]])) paste0(v, "[", seq_len(NCOL(input[[v]])), "]") else v
  })
  scale <- .design_switch(scale, names(numeric), "scale")
  center <- .design_switch(center, names(numeric), "center")
  if (formula_parsing == "R") {
    parsed <- .r_coding(spec, levels, coding)
    codes <- parsed$codes
    term_coding <- parsed$terms
    layout <- .design_layout(spec, codes, numeric, prefix, parsed$positions)
  } else {
    codes <- Map(.design_codes, levels, coding)
    term_coding <- setNames(lapply(spec$parts, function(v) coding[intersect(v, names(coding))]), spec$labels)
    layout <- .design_layout(spec, codes, numeric, prefix)
  }
  continuous <- do.call(cbind, unname(lapply(input[numeric_axes], function(x) matrix(as.double(x), nrow(data)))))
  if (is.null(continuous)) continuous <- matrix(0, nrow(data), 0L)
  colnames(continuous) <- as.character(unlist(numeric, use.names = FALSE))
  moments <- .design_moments(continuous, weights)
  means <- moments$means
  sds <- moments$sds
  # The columns of these predictors can have a mean of zero by construction,
  # as those of poly(x, 2). Rounding error is not a shift.
  own <- colnames(continuous) %in% unlist(numeric[names(transforms)], use.names = FALSE)
  means[own & abs(means) <= 1e-14 * nrow(data) * apply(abs(continuous), 2L, max)] <- 0
  # The coefficients of smooth(s(x)) have one standard deviation as they are.
  for (v in names(Filter(function(transform) identical(transform$call[[1L]], quote(smooth)), transforms))) {
    if (random) .design_stop("A random-effect term cannot have a smooth().")
    sds[numeric[[v]]] <- 1
  }
  scaled <- rep(scale, lengths(numeric))
  invalid <- names(sds)[scaled & !(is.finite(sds) & sds > 0)]
  if (length(invalid)) {
    .design_stop(paste("Cannot standardize columns without a positive finite SD:", paste(invalid, collapse = ", ")))
  }
  # The formula is descriptive. All input axes and codings are frozen here,
  # so a prediction never reads a variable from the caller's environment.
  formula <- bt_expand_smooths(formula)
  environment(formula) <- baseenv()
  fields <- c(layout, list(formula = formula, prefix = prefix, variables = spec$variables,
    coding = formula_parsing, term_contrast = term_coding, promoted = if (formula_parsing == "R") parsed$promoted else list(),
    inputs = spec$inputs, transforms = transforms, numeric = numeric,
    sources = stats::setNames(lapply(spec$parts, function(part) {
      as.character(unique(unlist(lapply(part, function(v) if (is.null(spec$sources[[v]])) v else spec$sources[[v]]))))
    }), spec$labels),
    references = .design_references(input, transforms, data, weights),
    combinations = .design_combinations(input, transforms, data),
    levels = levels, contrast = coding, contrasts = codes, means = means, sds = sds, weights = weights,
    random = random, scaled = scale, centered = center,
    # A predictor that is centered in the data has a mean of zero up to rounding.
    center = replace(means, !rep(center, lengths(numeric)) | abs(means) <= 1e-8 * sds, 0), scale = replace(1 + 0 * means, scaled, sds[scaled]),
    version = 2L))
  if (random) for (term in names(term_coding)) .stop_ordered_centered(fields, term)
  fields$matrix <- .design_matrix(fields, data)
  if (by_column) {
    fields$shift <- .design_shift(fields, weights)
    fields$matrix <- sweep(fields$matrix, 2L, fields$shift)
  }
  bt_record("bt_design", fields)
}

# See `.design_matrix()` for the fitted basis and level averages.
#' @rdname design
#' @order 2
bt_design_at <- function(design, newdata, average = character()) {

  .design_check(design)
  .design_single(design)
  .design_data(newdata)
  if (!is.character(average) || anyDuplicated(average) || !all(average %in% names(design$levels))) {
    .design_stop("Only distinct declared factors can be averaged.")
  }
  .design_matrix(design, newdata, average)
}

# See `.transform_bind()` for evaluation with training quantities held fixed.
#' @rdname design
#' @order 2
bt_design_levels <- function(design, newdata) {

  .design_check(design)
  .design_single(design)
  .design_data(newdata)
  .design_levels(design, newdata, names(design$levels))
}

# See `bt_design_levels()` for the levels at new rows.
.design_levels <- function(design, data, factors) {
  out <- lapply(stats::setNames(nm = factors), function(v) {
    transform <- design$transforms[[v]]
    if (is.null(transform) && is.null(data[[v]])) .design_stop(paste("Missing design columns:", v))
    value <- if (is.null(transform)) data[[v]] else .transform_values(transform, data, unknown = TRUE)
    levels <- design$levels[[v]]
    factor(as.character(value), levels = if (is.null(levels)) c("FALSE", "TRUE") else levels)
  })
  as.data.frame(out, optional = TRUE, row.names = seq_len(nrow(data)))
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Reference rows for a term
#'
#' Provides data for `bt_design_at()` in the units of the original inputs.
#'
#' @section Model and estimand of the reference grid:
#' For each input used by the term, vary a factor over its levels or a
#' continuous predictor over \eqn{\bar x+s j} for \eqn{j=-1,0,1}.
#' Hold other inputs at the first level or training mean. Return the Cartesian
#' product of the settings.
#'
#' @section Derivation:
#' 1. `.design_references()` records source moments from `.design_moments()`
#'    and ranges for calls. Clamp their numeric settings to
#'    \eqn{[\min_i x_i,\max_i x_i]} before evaluating a transformation.
#' 2. For numeric inputs to categorical calls, combine distinct first examples
#'    per output label across the selected calls. Logical inputs use FALSE
#'    and TRUE. Keep unused factor levels only if all their calls accept them
#'    with the remaining inputs set to the first training row. A categorical
#'    call on several inputs takes them together from one observed row per
#'    level, because other combinations may give no fitted level. Categorical
#'    predictors that share an input with it take one row for each combination
#'    of their levels, observed if possible. A level that the data do not have
#'    is kept if the settings give it in every combination. Inputs that a
#'    numeric predictor of the term reads as well are crossed over their
#'    values in these rows. The grid is refused if a row has no fitted level
#'    or a combination of observed levels is missing.
#' 3. `expand.grid()` crosses `settings` once per input, including a shared
#'    source only once. An intercept-only formula gives one empty row.
#'
#' @section What must not change:
#' A mean of transformed values need not equal the transform of the mean.
#' These are evaluation points, with no probability weights.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-design-transforms.R` and `tests/testthat/test-design.R`.
#'
#' @param design Fitted design.
#' @param term Exact term label.
#' @return A data frame of reference settings.
#' @name bt_grid
#' @noRd
NULL
#' @rdname design
#' @order 3
bt_grid <- function(design, term) {

  .design_check(design)
  .design_single(design)
  if (!is.character(term) || length(term) != 1L || !term %in% design$terms) {
    .design_stop("Select an exact term from the design.")
  }
  if (!length(design$variables)) return(data.frame(row.names = 1L))
  axes <- design$variables[design$columns[match(term, design$terms), ] > 0L]
  shared <- list()
  settings <- function(v) {
    if (length(shared[[v]])) return(shared[[v]])
    vary <- v %in% design$sources[[term]]
    reference <- design$references[[v]]
    # A categorical predictor such as cut(x, breaks) varies over its levels.
    examples <- unlist(reference$examples[intersect(axes, names(reference$examples))], use.names = FALSE)
    if (vary && length(examples)) return(sort(unique(examples)))
    if (!is.null(reference$values)) return(if (vary) reference$values else reference$values[1L])
    levels <- design$levels[[v]]
    if (!is.null(levels)) {
      return(factor(if (vary) levels else levels[1L], levels = levels))
    }
    center <- if (is.null(reference)) design$means[[v]] else reference$mean
    if (!vary) return(center)
    values <- center + c(-1, 0, 1) * if (is.null(reference)) design$sds[[v]] else reference$sd
    # A function such as log(x) may not exist outside the observed range.
    if (!is.null(reference)) values <- pmin(pmax(values, reference$range[1L]), reference$range[2L])
    if (any(!is.finite(values)) || anyDuplicated(values)) {
      .design_stop(paste("Cannot construct distinct numeric reference settings for", v),
                   "BayesTools_design_numeric")
    }
    values
  }
  cross <- function(columns, rows = list()) {
    values <- c(lapply(stats::setNames(nm = columns), settings), rows)
    if (prod(lengths(values)) > 1e5) .design_stop(paste0("Cannot construct reference settings for '", term, "'. Its columns have more than 100,000 combinations."))
    expand.grid(values, KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  }
  complete <- function(levels) nrow(unique(levels)) == prod(vapply(levels, function(x) length(unique(x)), 1L))
  observed <- function(set) {
    x <- Filter(function(x) all(set %in% names(x$levels)), design$combinations)[[1L]]
    rows <- !duplicated(x$levels[set])
    x$data[rows, unique(unlist(reads[set])), drop = FALSE]
  }
  refuse <- function(set) {
    .design_stop(paste0("Cannot construct reference settings for '", term, "'. The columns of ", paste(set, collapse = " and "),
                        " do not give every combination of its predictors."))
  }

  # Factors of several columns take them together, see `.design_combinations()`.
  # A numeric predictor of the term needs its own settings of a column.
  reads <- .design_reads(axes, design$transforms)
  factors <- intersect(axes, unlist(lapply(design$combinations, function(x) names(x$levels))))
  numeric <- unlist(reads[setdiff(axes, factors)])
  sets <- .design_joint(reads[factors])
  crossed <- vapply(sets, function(set) any(unlist(reads[set]) %in% numeric), NA)
  combinations <- lapply(sets[!crossed], function(set) {
    data <- observed(set)
    levels <- seen <- .design_levels(design, data, set)
    if (nrow(seen) < prod(vapply(seen, nlevels, 1L))) {
      # Columns that were not observed together can also give a combination of
      # levels, and a level that the data do not have.
      other <- tryCatch({
        rows <- cross(names(data))
        list(data = rows, levels = .design_levels(design, rows, set))
      }, BayesTools_design_error = function(e) NULL)
      data <- rbind(data, other$data)
      levels <- rbind(levels, other$levels)
      keep <- !duplicated(levels) & stats::complete.cases(levels)
      data <- data[keep, , drop = FALSE]
      levels <- levels[keep, , drop = FALSE]
    }
    # Leave out the levels without data that lack a combination, those that
    # lack the most first.
    while (!complete(levels)) {
      share <- lapply(set, function(v) {
        count <- table(as.character(levels[[v]]))
        count[!names(count) %in% seen[[v]]] / prod(vapply(levels[set != v], function(x) length(unique(x)), 1L))
      })
      if (!length(unlist(share))) refuse(set)
      i <- which.min(vapply(share, function(x) min(x, Inf), 1))
      keep <- levels[[set[i]]] != names(which.min(share[[i]]))
      data <- data[keep, , drop = FALSE]
      levels <- levels[keep, , drop = FALSE]
    }
    data[do.call(order, unname(rev(as.list(levels)))), , drop = FALSE]
  })
  # The settings of a crossed column are those of the observed combinations.
  for (set in sets[crossed]) for (v in names(rows <- observed(set))) {
    if (is.numeric(rows[[v]])) shared[[v]] <- sort(unique(c(shared[[v]], rows[[v]])))
  }
  together <- unlist(lapply(combinations, names))
  rows <- lapply(combinations, function(x) seq_len(nrow(x)))
  names(rows) <- sprintf(".row%d", seq_along(rows))
  grid <- cross(setdiff(design$inputs, together), rows)
  for (i in seq_along(combinations)) grid[names(combinations[[i]])] <- combinations[[i]][grid[[paste0(".row", i)]], , drop = FALSE]
  for (set in sets[crossed]) {
    levels <- .design_levels(design, grid, set)
    if (anyNA(levels) || !complete(levels)) refuse(set)
  }
  grid[design$inputs]
}

# Translate one standardized coordinate into a raw variable and a constant.
# The constant multiplies the remaining axes of the product. A complete
# independent factor spans a missing direction by its sum of level indicators.
# See `bt_basis()` for representation of lower products in declared coding.
.design_shift_rows <- function(design, target, keys, id) {

  lower <- match(paste(target, collapse = ","), keys)
  if (!is.na(lower)) return(lower)
  candidates <- list()
  for (v in names(design$contrast)[design$contrast %in% c("independent", "cumulative_levels")]) {
    if (target[[v]] != 0L) next
    basis <- if (design$contrast[[v]] == "cumulative_levels") 1L else seq_along(design$levels[[v]])
    rows <- vapply(basis, function(i) {
      cell <- target
      cell[[v]] <- i
      match(paste(cell, collapse = ","), keys)
    }, integer(1))
    if (!anyNA(rows)) candidates[[v]] <- rows
  }
  # A constant offset can always be reported as a derived intercept,
  # without introducing an extra stochastic dimension into the fit.
  if (!length(candidates) && !any(target != 0L)) return(integer())
  if (length(candidates) != 1L) {
    .design_stop(paste0("No unique lower-order term for the centering shift of '", id,
                        "'. Include its missing lower-order terms or fit without centering."),
                 "BayesTools_design_basis_unavailable")
  }
  candidates[[1L]]
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Coefficients in original predictor units
#'
#' Used by `bt_original_design()` and coefficient summaries.
#'
#' @section Model and estimand of the coefficient map:
#' Given the fitted design \eqn{X} and its uncentered, unscaled counterpart
#' \eqn{X_0}, find \eqn{M} such that \eqn{Xb=X_0Mb} for every coefficient
#' vector and every admissible predictor row. Include a derived constant in
#' \eqn{X_0} if needed. The map acts on the outputs of trained calls.
#'
#' @section Derivation:
#' 1. For a product with numeric axes \eqn{A} and factor product \eqn{F},
#'    distribute the constants in each centered coordinate:
#'    \deqn{F\prod_{v\in A}\frac{x_v-c_v}{s_v}=\frac{F}{\prod_{v\in A}s_v}\sum_{B\subseteq A}\prod_{v\in B}x_v\prod_{v\in A\setminus B}(-c_v).}
#'    Start `map` at the identity. For each axis divide its active rows
#'    by `scale` and subtract `center` times each divided row from its lower
#'    product. Later axes act on these updated rows. Thus a two-way slope
#'    contributes \eqn{c_1c_2 b_{12}/(s_1s_2)} to the intercept.
#' 2. `.design_shift_rows()` finds that lower product by its positions.
#'    A missing factor can supply one by summing all indicators or using
#'    the first cumulative-levels column. For R coding `.r_shift()` supplies
#'    expansion weights. A missing constant can use the `induced` row.
#'    Other unresolved shifts require `bt_original_design()`.
#' 3. For column shift \eqn{q} the predictor loses the constant
#'    \eqn{q^\top b}. With fitted intercept selector \eqn{e_0},
#'    `.design_unshift()` replaces \eqn{M} by \eqn{M-(Me_0)q^\top}.
#'    A joined design assigns each map to a square diagonal block, so it
#'    fails if a component adds a derived intercept row.
#'
#' @section What must not change:
#' Preserve the predictor off the training support. A derived intercept
#' is determined by fitted coefficients. This deterministic map changes
#' no density and applies no model-specific multiplier.
#'
#' @section Decisions:
#' `2026-10-26-one-predictor-scale-per-summary`
#'
#' @section Checks:
#' `tests/testthat/test-design.R` and `tests/testthat/test-maths-factor-maps.R`.
#'
#' @param design Fitted predictor basis.
#' @return Matrix mapping fitted coefficients to coefficients in original units.
#' @name bt_basis
#' @noRd
NULL
#' @rdname design
#' @order 4
bt_basis <- function(design) {

  .design_check(design)
  map <- diag(length(design$ids))
  dimnames(map) <- list(design$ids, design$ids)
  if (!is.null(design$parts)) {
    for (part in design$parts) map[part$ids, part$ids] <- bt_basis(part)
    return(map)
  }
  if (!length(design$center)) return(.design_unshift(design, map))
  induced <- numeric(length(design$ids))
  keys <- apply(design$columns, 1L, paste, collapse = ",")
  # Updating one axis at a time propagates its shifts into every lower
  # product, including the intercept of an interaction of numeric slopes.
  for (v in names(design$numeric)) {
    active <- which(design$columns[, v] != 0L)
    column <- design$numeric[[v]][design$columns[active, v]]
    map[active, ] <- map[active, , drop = FALSE] / design$scale[column]
    center <- stats::setNames(design$center[column], active)
    for (j in active[center != 0]) {
      target <- stats::setNames(design$columns[j, ], design$variables)
      target[[v]] <- 0L
      if (design$coding == "R") {
        expansion <- .r_shift(design, target)
        rows <- expansion$rows
      } else rows <- .design_shift_rows(design, target, keys, design$ids[j])
      shift <- center[[as.character(j)]] * map[j, ]
      if (!length(rows)) {
        induced <- induced - shift
      } else if (design$coding == "R") {
        map[rows, ] <- map[rows, , drop = FALSE] - outer(expansion$weights, shift)
      } else {
        map[rows, ] <- sweep(map[rows, , drop = FALSE], 2L, shift, "-")
      }
    }
  }
  if (any(induced != 0)) {
    id <- paste0(design$prefix, "_intercept")
    if (id %in% design$ids) .design_stop("A moderator name collides with the induced intercept.")
    map <- rbind(map, induced)
    rownames(map)[nrow(map)] <- id
  }
  if (any(!is.finite(map)) || any(diag(map) == 0)) {
    .design_stop("The coefficient map is outside numeric range.", "BayesTools_design_numeric")
  }
  .design_unshift(design, map)
}

# The map of the coefficients of columns with 'shift' subtracted, given that of
# the coefficients of the columns without it
# See `bt_basis()` for the intercept correction after column centering.
.design_unshift <- function(design, map) {
  if (is.null(design$shift)) return(map)
  map - tcrossprod(map[, which(design$terms == "intercept")], design$shift)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Effects that a formula fixes at zero
#'
#' `bt_restrictions()` lists them and words the messages of the packages.
#'
#' @section Model and estimand of restricted effects:
#' Write a term as the product of an axis \eqn{v} and the remaining axes, whose
#' product is the lower-order term \eqn{L}, the intercept if there are none. If
#' \eqn{L} is not in the formula, its effect is zero at the origin of
#' \eqn{v}. This is the average of the levels for a centered contrast, the first level for
#' treatment and ordered contrasts, and the training mean for a centered
#' numeric predictor.
#'
#' @section Derivation:
#' 1. The columns of \eqn{v} vanish at this origin. Their average over the levels
#'    is zero for centered contrasts, the entries of the first level are zero for
#'    treatment and cumulative contrasts, and \eqn{(x-\bar x)/s=0} at the mean.
#' 2. Independent and cumulative-levels contrasts span the constant. A term
#'    with such factors in addition to \eqn{L} therefore contains \eqn{L}, and no
#'    effect is fixed. This is also why R parsing avoids the restriction.
#' 3. A numeric predictor with a mean of zero has its origin at zero
#'    also without centering, so it is not listed.
#'
#' @section What must not change:
#' The messages inform. They name the alternative and do not ask for a change.
#'
#' @section Decisions:
#' `2027-01-01-formula-parsing-changes-treatment-factors-only`
#'
#' @section Checks:
#' `tests/testthat/test-design.R`.
#' @name bt_restrictions
#' @noRd
NULL
#' Effects that the formula of a design fixes at zero
#'
#' List the lower-order terms that a formula leaves out, and where their effects are zero.
#'
#' @param design A design from [bt_design()].
#' @param group Name of the groups of a random-effect design, or `NULL` for a
#'   design of fixed effects.
#' @param correlated Whether the random coefficients are correlated.
#' @param parsing Whether the messages offer `formula_parsing = "R"`.
#' @param others Designs of other random-effect terms of the same group. The effects in
#'   them are not fixed, and have no correlation with those of `design`.
#' @param uncentered The setting that the messages offer to fit predictors that are not centered.
#'
#' @details
#' A formula such as `~ 1 + f:x` has no slope of `x` of its own. With
#' treatment contrasts this slope is then zero in the reference level of `f`, and
#' with mean-difference or orthonormal contrasts it is zero on average. A
#' centered `x` also fixes the effect of `f` at the mean of `x`. Uncorrelated random
#' intercepts and slopes of a centered predictor are uncorrelated at its mean.
#' Complete formulas such as `~ f * x` have no such consequence.
#'
#' @returns A data frame with a row for each effect at zero: its `term` in the
#'   formula, the predictor `axis`, the `omitted` lower-order term, the `type`
#'   (`"average"`, `"reference"`, `"mean"` or `"uncorrelated"`), the `reference` level and the
#'   `message`. Rows of the same message share it.
#' @seealso [bt_design()]
#' @examples
#' data <- expand.grid(f = factor(c("a", "b", "c")), x = 1:4)
#' bt_restrictions(bt_design(~ f:x, data, contrast = "treatment"))$message
bt_restrictions <- function(design, group = NULL, correlated = TRUE, parsing = TRUE, uncentered = "center = FALSE", others = list()) {

  .design_check(design)
  .design_single(design)
  terms <- unique(design$terms)
  axes <- lapply(stats::setNames(nm = terms), function(term) if (term != "intercept") strsplit(term, ":", fixed = TRUE)[[1L]])
  coding <- function(term, v, own = design) if (v %in% names(own$levels)) own$term_contrast[[term]][[v]] else "numeric"
  shifted <- names(Filter(function(own) any(design$center[own] != 0), design$numeric))
  # Whether a term of a design spans the product of 'lower'
  contains <- function(own, lower) {
    any(vapply(unique(own$terms), function(term) {
      all <- if (term != "intercept") strsplit(term, ":", fixed = TRUE)[[1L]]
      all(lower %in% all) && all(vapply(setdiff(all, lower), function(v) coding(term, v, own) %in% c("independent", "cumulative_levels"), NA))
    }, NA))
  }
  every <- c(list(design), others)
  rows <- do.call(rbind, lapply(setdiff(terms, "intercept"), function(term) {
    do.call(rbind, lapply(axes[[term]], function(v) {
      lower <- setdiff(axes[[term]], v)
      type <- switch(coding(term, v), meandif = , orthonormal = "average", treatment = , cumulative = "reference",
                     numeric = if (v %in% shifted) "mean")
      if (is.null(type) || any(vapply(every, contains, NA, lower))) return(NULL)
      data.frame(term = term, axis = v, omitted = if (length(lower)) paste(lower, collapse = ":") else "intercept", type = type,
                 reference = if (type == "reference") design$levels[[v]][1L] else NA_character_, message = NA_character_)
    }))
  }))
  if (is.null(rows)) {
    rows <- data.frame(term = character(), axis = character(), omitted = character(), type = character(), reference = character(), message = character())
  }
  effect <- function(omitted) {
    own <- if (omitted != "intercept") strsplit(omitted, ":", fixed = TRUE)[[1L]]
    if (!length(own)) return("intercept")
    if (length(own) == 1L && own %in% names(design$numeric)) paste("slope of", own) else paste("effect of", omitted)
  }
  and <- function(x) paste0(paste(utils::head(x, -1L), collapse = ", "), if (length(x) > 1L) " and ", utils::tail(x, 1L))
  where <- if (!is.null(group)) paste0("In the random effects of ", group, ", ") else ""
  start <- function(text) if (nzchar(where)) paste0(where, tolower(substr(text, 1L, 1L)), substring(text, 2L)) else text
  # R gives indicators to a factor of an incomplete product, and to the first factor without an intercept.
  first <- Filter(function(term) length(axes[[term]]) == 1L && axes[[term]] %in% names(design$levels), terms)[1L]
  offer <- function(axis, effect, r) {
    r <- r && parsing && !identical(design$coding, "R") && (effect != "intercept" || identical(axis, first))
    paste0("If you wish to estimate an independent ", effect, " for each level, specify independent contrasts for ", axis,
           if (r) " or formula_parsing = \"R\"", ".")
  }
  intercept <- if (any(vapply(every, function(own) "intercept" %in% own$terms, NA))) " The intercept and its prior then also refer to "
  for (i in which(rows$type == "average")) {
    contrast <- coding(rows$term[i], rows$axis[i])
    rows$message[i] <- start(if (rows$omitted[i] == "intercept") {
      paste0("The formula has no intercept and ", rows$axis[i], " has ", contrast, " contrasts, so the average of its levels is fixed at zero. ",
             offer(rows$axis[i], "intercept", FALSE))
    } else {
      paste0("The formula has ", rows$term[i], " without ", rows$omitted[i], " and ", rows$axis[i], " has ", contrast, " contrasts, so the average ",
             effect(rows$omitted[i]), " over the levels of ", rows$axis[i], " is fixed at zero. ", offer(rows$axis[i], effect(rows$omitted[i]), FALSE))
    })
  }
  for (i in which(rows$type == "reference")) {
    own <- effect(rows$omitted[i])
    ordered <- coding(rows$term[i], rows$axis[i]) != "treatment"
    rows$message[i] <- start(paste0("The ", own, " is fixed at zero in the ", if (ordered) "first" else "reference", " level ", rows$reference[i], " of ", rows$axis[i],
      ", so the model depends on the ", if (ordered) "order of the levels. If you wish to estimate it, add " else "reference level. ",
      if (ordered) paste0(if (rows$omitted[i] == "intercept") "an intercept" else rows$omitted[i], " to the formula.") else offer(rows$axis[i], own, TRUE)))
  }
  # One message for all lower-order terms that one term leaves out
  mean <- rows$type == "mean"
  for (term in unique(rows$term[mean])) {
    own <- which(mean & rows$term == term)
    all <- paste0(and(unique(rows$axis[own])), if (length(unique(rows$axis[own])) > 1L) " are" else " is")
    zero <- paste(unique(rows$axis[own]), "= 0")
    rows$message[own] <- start(if (identical(rows$omitted[own], "intercept")) {
      paste0("The formula has no intercept, and ", term, " is centered. The intercept is therefore fixed at zero at the mean of ", term,
             ". If you wish to fix it at ", zero, ", as in lm() with unscaled predictors, specify ", uncentered, ".")
    } else {
      paste0("The formula has ", term, " without ", and(unique(rows$omitted[own])), ", and ", all, " centered. ",
             paste0("The effect of ", rows$omitted[own], " is ", if (length(own) == 1L) "therefore ", "fixed at zero at the mean of ", rows$axis[own], ".", collapse = " "),
             " If you wish to fix ", if (length(own) > 1L) "them" else "it", " at ", and(zero), ", as in lm() with unscaled predictors, specify ", uncentered,
             ".", if (!is.null(intercept)) paste0(intercept, and(zero), "."))
    })
  }
  if (!is.null(group) && (!isTRUE(correlated) || length(others))) {
    # The coefficients of a product and of the product without a centered predictor
    beside <- lapply(unlist(lapply(others, function(own) unique(own$terms))), function(term) if (term != "intercept") strsplit(term, ":", fixed = TRUE)[[1L]])
    present <- function(lower) any(vapply(c(if (!isTRUE(correlated)) axes, beside), setequal, NA, lower))
    at <- lapply(stats::setNames(nm = terms), function(term) {
      Filter(function(v) present(setdiff(axes[[term]], v)), intersect(axes[[term]], shifted))
    })
    slopes <- names(Filter(length, at))
    at <- unique(unlist(at, use.names = FALSE))
    if (length(at)) {
      simple <- length(slopes) == 1L && identical(slopes, at)
      zero <- and(paste(at, "= 0"))
      rows <- rbind(rows, data.frame(term = slopes, axis = at[1L], omitted = NA_character_, type = "uncorrelated", reference = NA_character_, message = paste0(
        if (simple) paste("The intercept and the slope of", at) else "The coefficients", " are uncorrelated in ", group, ", and ", and(at),
        if (length(at) > 1L) " are" else " is", " centered. They are therefore uncorrelated at the mean of ", and(at),
        ". If you wish them to be uncorrelated at ", zero, ", as in lme4 with unscaled predictors, specify ", uncentered,
        ".", if (!is.null(intercept)) paste0(intercept, zero, "."))))
    }
  }
  rows
}

# Centering an interaction shifts the coefficients of its lower-order terms.
# The design in original units has columns for those that the formula omits, so
# that the map keeps the linear predictor. The fitted model is unchanged.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Completion of the original predictor basis
#'
#' Extends `bt_basis()` when centering induces missing products.
#'
#' @section Model and estimand of the completed design:
#' Given fitted columns \eqn{X}, return original-unit columns \eqn{X_0}
#' and a possibly rectangular map \eqn{B} with \eqn{X_0 B=X} for all rows.
#' The model still has only the original fitted coordinates.
#'
#' @section Derivation:
#' 1. Use `bt_basis()` directly when it needs no extra rows. Otherwise,
#'    delete centered numeric axes in all combinations, keeping the other
#'    axes in each product. Include an intercept only for an empty product. Under R coding
#'    a level indicator can need the margins of its product or the order of the stated
#'    terms, too. Both are used if the shift has no representation without them.
#' 2. Rebuild the centered `source` on these terms. Write \eqn{E} for the
#'    representation of the old products in the completed basis. Match
#'    `keys` in declared coding. In R coding an added margin can change a
#'    contrast, so `.r_shift()` supplies each column of `express`.
#' 3. For completed coefficient map \eqn{M_*}, compose \eqn{B=M_* E}
#'    and apply any column correction from `.design_unshift()`. Rebuild
#'    without outer centering or scaling and check the training identity.
#'
#' @section What must not change:
#' Preserve the trained transformations, levels and coefficient order.
#' Completion introduces no new parameters or priors. Designs of independent
#' random effects of the same groups add up. They need a common reporting basis
#' only if the shift of one of them changes a coefficient of another one. For
#' example, `(1 | g) + (0 + x | g)` has the coefficients of `(1 + x || g)`.
#'
#' @section Decisions:
#' * `2026-10-26-one-predictor-scale-per-summary`
#' * `2027-01-01-formula-parsing-changes-treatment-factors-only`
#'
#' @section Checks:
#' `tests/testthat/test-design.R` and `tests/testthat/test-maths-factor-maps.R`.
#'
#' @param design,designs Fitted design, or those of effects that add up.
#' @param data Training rows.
#' @return The original-unit design and coefficient map.
#' @name bt_original_design
#' @noRd
NULL
#' @rdname design
#' @order 5
bt_original_design <- function(design, data) {

  .design_check(design)
  .design_single(design)
  .complete_designs(list(design), data)
}

# The products of the predictors in a design, with those that a shift by the
# centers adds, and the products that receive a shift
# See `bt_original_design()` for the completed basis.
.design_products <- function(design) {
  columns <- design$columns[, design$variables, drop = FALSE]
  fitted <- parts <- unique(lapply(seq_len(nrow(columns)), function(j) design$variables[columns[j, ] != 0L]))
  shifted <- list()
  for (v in names(Filter(function(own) any(design$center[own] != 0), design$numeric))) {
    less <- lapply(Filter(function(part) v %in% part, parts), setdiff, v)
    shifted <- unique(c(shifted, less))
    parts <- unique(c(parts, less))
  }
  list(all = parts, shifted = shifted)
}

# The designs with one reporting basis, whose columns are those of all designs in
# turn. One design without missing products keeps its formula.
# See `bt_original_design()` for the model and derivation.
.complete_designs <- function(designs, data) {
  design <- designs[[1L]]
  # Numbers as text have the format of the session that built the design.
  transforms <- do.call(c, lapply(designs, `[[`, "transforms"))
  old <- options(if (length(transforms)) transforms[[1L]]$text)
  on.exit(options(old))
  # The settings of each predictor, which all designs share
  merged <- function(field) {
    values <- do.call(c, unname(lapply(designs, `[[`, field)))
    first <- values[!duplicated(names(values))]
    if (!identical(unname(values), unname(first[names(values)]))) {
      .design_stop(paste("The designs have different settings of", paste(names(first), collapse = ", ")), "BayesTools_design_basis_unavailable")
    }
    first
  }
  contrast <- merged("contrast")
  scaled <- merged("scaled")
  centered <- merged("centered")
  calls <- transforms[!duplicated(names(transforms))]
  column <- function(v) if (is.null(calls[[v]])) as.name(v) else calls[[v]]$call
  build <- function(formula, scale, center) {
    bt_design(formula, data, design$prefix, scale = scale, contrast = if (length(contrast)) contrast else "meandif", formula_parsing = design$coding,
              random = design$random, weights = design$weights, center = center)
  }
  settings <- function(x) if (length(x)) x else FALSE
  source <- design
  basis <- if (length(designs) == 1L) tryCatch(bt_basis(design), BayesTools_design_basis_unavailable = function(e) NULL)
  if (is.null(basis) || nrow(basis) > ncol(basis)) {
    products <- lapply(designs, .design_products)
    variables <- unique(unlist(lapply(designs, `[[`, "variables")))
    fill <- function(parts, stated) {
      parts <- lapply(unique(lapply(parts, sort)), function(part) variables[variables %in% part])
      by <- if (stated) list(seq_along(parts)) else lapply(seq_along(variables), function(k) {
        vapply(parts, function(part) match(part[k], variables, nomatch = 0L), 0L)
      })
      parts <- parts[do.call(order, c(list(lengths(parts)), by))]
      terms <- lapply(parts[lengths(parts) > 0L], function(part) Reduce(function(a, b) call(":", a, b), lapply(part, column)))
      # Names of products keep the order of the variables, also of those without a term of their own.
      absent <- lapply(setdiff(variables, unlist(parts[lengths(parts) == 1L])), column)
      formula <- Reduce(function(a, b) call("+", a, b), c(if (length(absent)) lapply(variables, column), terms), as.numeric(any(lengths(parts) == 0L)))
      formula <- Reduce(function(a, b) call("-", a, b), absent, formula)
      source <- build(stats::as.formula(call("~", formula)), settings(scaled), settings(centered))
      basis <- do.call(cbind, lapply(designs, function(own) {
        columns <- matrix(0L, nrow(own$columns), length(source$variables), dimnames = list(NULL, source$variables))
        columns[, own$variables] <- own$columns[, own$variables]
        if (own$coding == "R") {
          # A term can have other contrasts once its lower-order terms are there.
          express <- vapply(seq_len(nrow(columns)), function(j) {
            expansion <- .r_shift(source, columns[j, ], own$contrasts)
            replace(numeric(length(source$ids)), expansion$rows, expansion$weights)
          }, numeric(length(source$ids)))
          map <- bt_basis(source) %*% matrix(express, length(source$ids))
        } else {
          keys <- function(x) apply(x, 1L, paste, collapse = ",")
          map <- bt_basis(source)[, match(keys(columns), keys(source$columns[, source$variables, drop = FALSE])), drop = FALSE]
        }
        colnames(map) <- own$ids
        .design_unshift(own, map)
      }))
      list(source = source, basis = basis)
    }
    parts <- do.call(c, lapply(products, `[[`, "all"))
    # A level indicator that a shift adds needs the terms below it if its factor has contrasts
    # elsewhere, as h[u] of ~ 0 + f + h + x:h. The indicators of R also depend on the order of
    # the terms: only the first factor has them in ~ f:x + h:x.
    below <- lapply(unlist(lapply(products, `[[`, "shifted"), recursive = FALSE), function(part) {
      drop <- expand.grid(rep(list(c(TRUE, FALSE)), length(part)))
      lapply(seq_len(nrow(drop)), function(i) part[unlist(drop[i, ])])
    })
    filled <- NULL
    for (own in list(parts, c(parts, unlist(below, recursive = FALSE)))) for (stated in c(FALSE, TRUE)) {
      if (is.null(filled)) filled <- tryCatch(fill(own, stated), BayesTools_design_basis_unavailable = function(e) NULL)
    }
    if (is.null(filled)) {
      .design_stop("The formula has no coefficients in the original units of its predictors. Use standardized coefficients.",
                   "BayesTools_design_basis_unavailable")
    }
    source <- filled$source
    basis <- filled$basis
  }
  original <- build(source$formula, FALSE, FALSE)
  # A completed basis is a new one of these data, with their centers and levels.
  same <- function(field, built) all(vapply(designs, function(own) {
    !length(own[[field]]) || isTRUE(all.equal(own[[field]], built[[field]][names(own[[field]])], tolerance = 1e-8))
  }, NA))
  if (nrow(original$matrix) != nrow(design$matrix) ||
      !same("levels", original) || !same("center", source) || !same("scale", source) ||
      !isTRUE(all.equal(unname(original$matrix %*% basis), unname(do.call(cbind, lapply(designs, `[[`, "matrix"))), tolerance = 1e-8))) {
    .design_stop("Supply the training data of the design.")
  }
  list(design = original, basis = basis)
}

#' @rdname design
#' @order 6
bt_original_designs <- function(designs, data) {

  if (!is.list(designs) || inherits(designs, "bt_design") || !length(designs)) .design_stop("Supply a list of designs.")
  for (design in designs) {
    .design_check(design)
    .design_single(design)
  }
  products <- lapply(designs, .design_products)
  key <- function(parts) vapply(parts, function(part) paste(sort(part), collapse = ":"), "")
  fitted <- lapply(designs, function(design) key(unique(lapply(seq_along(design$ids), function(j) design$variables[design$columns[j, design$variables] != 0L]))))
  # The products that a shift needs and the design does not have. Levels that are coded by
  # indicators also move the products without this factor.
  missing <- lapply(seq_along(designs), function(i) {
    design <- designs[[i]]
    independent <- names(design$contrast)[design$contrast == "independent" | design$contrast == "treatment" & design$coding == "R"]
    parts <- products[[i]]$shifted
    parts <- parts[!key(parts) %in% fitted[[i]]]
    for (v in independent) parts <- unique(c(parts, lapply(Filter(function(part) v %in% part, parts), setdiff, v)))
    setdiff(key(parts), fitted[[i]])
  })
  group <- seq_along(designs)
  for (i in seq_along(designs)) for (j in seq_along(designs)) {
    if (i != j && any(missing[[i]] %in% c(fitted[[j]], missing[[j]]))) group[group == group[j]] <- group[i]
  }
  lapply(unname(split(seq_along(designs), factor(group, unique(group)))), function(own) {
    c(list(blocks = own), .complete_designs(unname(designs[own]), data))
  })
}

#' Note on the terms that a conversion to original units adds
#'
#' Describe the coefficients in original units of terms that the formula does not have.
#'
#' @param original A record of [bt_original_designs()], or the result of [bt_original_design()].
#' @param designs List of the fitted designs of the columns of its `basis`, or a single design.
#' @param subject Start of the sentence, such as `"The random effects of g leave out"`.
#'
#' @details
#' Predictors that are centered for the fit move a part of an interaction to
#' its lower-order terms, as in \eqn{(x-m)(z-k)=xz-kx-mz+mk}. The original units therefore have
#' coefficients of `x` and `z` for `~ 1 + x:z`. If each of them is a multiple of one fitted coefficient, their
#' tests are the same.
#'
#' @returns A list with the names of the `added` terms, those of the fitted `sources`
#'   and the `note`, or `NULL` if the conversion adds no term.
#' @seealso [bt_original_design()], [bt_restrictions()]
#' @examples
#' data <- data.frame(x = 1:6, z = c(2, 5, 3, 7, 1, 4))
#' design <- bt_design(~ x:z, data)
#' bt_added_terms(bt_original_design(design, data), design)$note
bt_added_terms <- function(original, designs, subject = "The formula leaves out") {
  if (inherits(designs, "bt_design")) designs <- list(designs)
  basis <- original$basis
  key <- function(terms) vapply(strsplit(terms, ":", fixed = TRUE), function(axes) paste(sort(axes), collapse = ":"), "")
  rows <- original$design$terms
  columns <- unlist(lapply(designs, `[[`, "terms"))
  if (!is.matrix(basis) || nrow(basis) != length(rows) || ncol(basis) != length(columns)) .design_stop("Supply the fitted designs of the basis.")
  new <- !key(rows) %in% key(columns) & rowSums(basis != 0) > 0
  if (!any(new)) return(NULL)
  added <- unique(rows[new])
  sources <- unique(columns[colSums(basis[new, , drop = FALSE] != 0) > 0])
  # One fitted coefficient decides each added row, and no other row of its term has a part of another one.
  own <- key(rows) %in% key(sources)
  single <- length(sources) == 1L && all(rowSums(basis[new | own, , drop = FALSE] != 0) <= 1)
  and <- function(x) paste0(paste(utils::head(x, -1L), collapse = ", "), if (length(x) > 1L) " and ", utils::tail(x, 1L))
  named <- function(terms) and(c(setdiff(terms, "intercept"), if ("intercept" %in% terms) "the intercept"))
  centered <- unique(unlist(lapply(designs, function(own) names(Filter(function(columns) any(own$center[columns] != 0), own$numeric)))))
  centered <- intersect(centered, unlist(strsplit(sources, ":", fixed = TRUE)))
  note <- paste0(subject, " ", named(added), ". In original units ", if (length(added) > 1L) "they follow" else "it follows", " from ", and(sources), ", because ",
                 and(centered), if (length(centered) > 1L) " were" else " was", " centered for the fit.",
                 if (single) paste0(" The tests of ", named(c(added, sources)), " are the same test."))
  list(added = added, sources = sources, note = note)
}
