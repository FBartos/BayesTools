# The two codings of reported coefficients, shared by the packages: the effects
# of levels and the columns of the design.

# The metadata of one axis in one row of reported coefficients
.coefficient_axis <- function(row, axis, term, predictor, role, contrast = NA_character_, level = NA_character_) {
  data.frame(row = row, axis = axis, term = term, predictor = predictor,
             type = if (role %in% c("slope", "basis")) "numeric" else "factor", role = role, contrast = contrast,
             level = as.character(level), value = NA_real_, reference = FALSE, stringsAsFactors = FALSE)
}

# One design column of a term. Columns of treatment and independent codings belong
# to a level. Other codings number their columns. `replace` states the axes that
# are not a single column.
.column_axes <- function(design, term, id, row, replace = list()) {
  if (identical(term, "intercept")) return(.coefficient_axis(row, 1L, term, "intercept", "slope"))
  codes <- design$term_contrast[[term]]
  columns <- design$columns[design$terms == term, , drop = FALSE]
  axes <- strsplit(term, ":", fixed = TRUE)[[1L]]
  do.call(rbind, lapply(seq_along(axes), function(k) {
    v <- axes[k]
    if (v %in% names(replace)) {
      own <- replace[[v]]
      return(.coefficient_axis(row, k, term, v, own$role, if (v %in% names(codes)) codes[[v]] else NA_character_, own$level))
    }
    column <- design$columns[id, v]
    if (!v %in% names(design$levels)) {
      wide <- .design_columned(design, v)
      return(.coefficient_axis(row, k, term, v, if (wide) "basis" else "slope", level = if (wide) column else NA))
    }
    if (codes[[v]] %in% c("treatment", "independent")) {
      level <- design$levels[[v]][design$contrasts[[v]][, column] == 1]
      return(.coefficient_axis(row, k, term, v, "level", codes[[v]], level))
    }
    # The same factor can have other codings in other terms.
    .coefficient_axis(row, k, term, v, "column", codes[[v]], match(column, sort(unique(columns[, v]))))
  }))
}

# The sampled shares of the totals of ordered terms, which are not linear in the
# coefficients. An allocation that the units of a term share occurs once.
.ordered_share_rows <- function(design, term, units) {
  axes <- strsplit(term, ":", fixed = TRUE)[[1L]]
  rows <- list()
  seen <- character()
  for (unit in units) {
    ordered <- vapply(unit$factors, function(own) own$axis, "")
    for (own in unit$factors) {
      if (is.null(own$shares) || own$split %in% seen) next
      seen <- c(seen, own$split)
      plain <- if (own$shared) setdiff(axes, own$axis) else setdiff(ordered, own$axis)
      levels <- design$levels[[own$axis]]
      levels <- utils::tail(levels, length(own$shares))
      for (k in seq_along(own$shares)) {
        replace <- stats::setNames(rep(list(list(role = "slope", level = NA_character_)), length(plain)), plain)
        replace[[own$axis]] <- list(role = "share", level = levels[k])
        rows[[length(rows) + 1L]] <- data.frame(
          term = term, label = bt_format_cell(.column_axes(design, term, unit$ids[1L], 1L, replace)),
          id = own$shares[k], stringsAsFactors = FALSE)
      }
    }
  }
  do.call(rbind, rows)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Reported coefficients of a design
#'
#' Gives the linear map, names and axes of fixed and random coefficients for
#' tables, draws and tests in every package.
#'
#' @section Model and estimand of reported coefficients:
#' For coefficients \eqn{\beta} of `design` return \eqn{L} such that
#' \eqn{L\beta} holds the reported quantities. With `"effects"` a row is the
#' contribution of a term at one combination of factor levels, per unit of its
#' numeric predictors. It is the deviation of a level from the average for
#' centered contrasts and its difference from the reference level for treatment
#' contrasts. With `"raw"` the rows are the coefficients themselves, except that
#' an ordered term has the total and the shares that its prior declares.
#'
#' @section Derivation:
#' 1. `"effects"` stacks the blocks of `bt_term_cells()` without reference rows.
#'    Columns of other terms are zero.
#' 2. `"raw"` is the identity. A treatment or independent column is the
#'    indicator of one level, so its coefficient belongs to that level.
#'    Columns of other codings have no level and are numbered.
#' 3. Rows multiply `basis`, so that they apply to the fitted coefficients.
#' 4. An ordered unit has increments \eqn{\beta_j=T s_j} with
#'    \eqn{\sum_j s_j=1} in `units`. The row of ones gives the total
#'    \eqn{\sum_j\beta_j=T}. The sampled shares \eqn{s_j} are listed in `shares`
#'    with their monitors, because they are ratios of coefficients. A basis that
#'    only multiplies a unit by a constant keeps its shares. A change of the origin
#'    adds other coefficients to the increments. They are then neither
#'    \eqn{T s_j} nor shares of a total, and the unit reports its columns.
#'
#' @section What must not change:
#' Multiply the draws of all coefficients jointly. A change of the origin moves
#' coefficients between terms.
#'
#' @section Decisions:
#' `2027-01-01-two-modes-of-factor-summaries`
#'
#' @section Checks:
#' `tests/testthat/test-coefficient-coding.R`
#' @name bt_coefficients
#' @noRd
NULL
#' Coefficients of factors as effects or design columns
#'
#' Map the coefficients of a design to the quantities that summaries report.
#'
#' @param design A design from [bt_design()].
#' @param coding Use `"effects"` for the effects of factor levels or `"raw"` for
#'   the coefficients of the design columns. This changes the reported
#'   quantities only. The contrasts and priors of the model stay the same.
#' @param units Structured prior units of these terms from `fit$model$structured$units`.
#'   With `coding = "raw"` ordered terms have their total and shares.
#' @param basis Matrix that maps fitted coefficients, its columns, to those of
#'   `design`, its rows, such as the basis of [bt_original_design()]. By default
#'   `design` is the fitted one.
#'
#' @details
#' Square brackets contain a level and braces a design column. Centered
#' contrasts report each level as `f[dif: a]`, its deviation from the average
#' of all levels, and their columns as `f{1}`. Treatment and independent
#' contrasts have `f[b]` in both codings. Ordered factors report the effects of
#' their levels, `o[b]`, or the total `o{total}` and the shares `o[share: b]`.
#' Interactions join the names of their predictors, as in `f[dif: a]:x`.
#'
#' In original units of centered predictors the coefficients of an ordered factor
#' can include those of its interactions. They have no total and shares then, and
#' the raw coding has the columns `o{1}`, the steps between adjacent levels.
#'
#' @returns A list with the `matrix` of reported rows by fitted coefficients,
#'   their `labels` and `terms`, and the `cells` metadata of [bt_term_cells()].
#'   `shares` lists the sampled shares of ordered terms with the names of their
#'   draws, or is `NULL`.
#' @seealso [bt_term_cells()], [bt_random_coefficients()]
#' @examples
#' data <- expand.grid(f = factor(c("a", "b", "c")), x = 1:4)
#' design <- bt_design(~ f * x, data, contrast = c(f = "meandif"))
#' bt_coefficients(design)$labels
#' bt_coefficients(design, "raw")$labels
bt_coefficients <- function(design, coding = c("effects", "raw"), units = NULL, basis = NULL) {
  .design_check(design)
  coding <- match.arg(coding)
  ids <- design$ids
  if (is.null(basis)) {
    basis <- diag(length(ids))
    dimnames(basis) <- list(ids, ids)
  }
  if (!is.matrix(basis) || !is.numeric(basis) || any(!is.finite(basis)) || is.null(colnames(basis)) || !identical(rownames(basis), ids)) {
    .model_stop("Supply a finite 'basis' with a named row for each coefficient of 'design' and a named column for each fitted coefficient.")
  }
  # Whether the basis multiplies the increments of a unit by one constant
  scaled <- function(unit) {
    own <- basis[unit$ids, , drop = FALSE]
    inside <- colnames(basis) %in% unit$ids
    if (sum(inside) != length(unit$ids) || any(own[, !inside] != 0)) return(FALSE)
    own <- own[, unit$ids, drop = FALSE]
    all(abs(own - diag(own[1L, 1L], length(unit$ids))) <= 1e-10 * abs(own[1L, 1L]))
  }
  blocks <- lapply(unique(design$terms), function(term) {
    own <- ids[design$terms == term]
    if (coding == "effects") {
      term_cells <- bt_term_cells(design, term)
      return(list(matrix = term_cells$block, cells = term_cells$cells))
    }
    ordered <- Filter(function(unit) unit$law$distribution == "ordered" && all(unit$ids %in% own), units)
    if (!length(ordered) || !all(vapply(ordered, scaled, NA))) {
      return(list(matrix = diag(length(own)),
                  cells = do.call(rbind, Map(.column_axes, id = own, row = seq_along(own),
                                             MoreArgs = list(design = design, term = term)))))
    }
    list(matrix = do.call(rbind, lapply(ordered, function(unit) 1 * (own %in% unit$ids))),
         cells = do.call(rbind, lapply(seq_along(ordered), function(i) {
           axes <- vapply(ordered[[i]]$factors, function(factor) factor$axis, "")
           total <- stats::setNames(rep(list(list(role = "column", level = "total")), length(axes)), axes)
           .column_axes(design, term, ordered[[i]]$ids[1L], i, total)
         })),
         shares = .ordered_share_rows(design, term, ordered))
  })
  size <- vapply(blocks, function(block) nrow(block$matrix), 0L)
  terms <- rep(unique(design$terms), size)
  offset <- cumsum(c(0L, size))[seq_along(size)]
  cells <- do.call(rbind, Map(function(block, first) {
    block$cells$row <- block$cells$row + first
    block$cells
  }, blocks, offset))
  rownames(cells) <- NULL
  matrix <- matrix(0, length(terms), length(ids))
  for (i in seq_along(blocks)) {
    matrix[offset[i] + seq_len(size[i]), design$terms == unique(design$terms)[i]] <- blocks[[i]]$matrix
  }
  matrix <- matrix %*% basis
  labels <- bt_format_cell(cells)
  rownames(matrix) <- labels
  list(matrix = matrix, labels = labels, terms = terms, cells = cells,
       shares = do.call(rbind, lapply(blocks, `[[`, "shares")))
}

# The columns of a random coefficient design by the SD that they can share: the
# columns of centered contrasts for one combination of all other predictors of
# their term. Each of the other columns is on its own.
.random_elements <- function(design) {
  ids <- design$ids
  out <- lapply(unique(design$terms), function(term) {
    columns <- which(design$terms == term)
    codes <- design$term_contrast[[term]]
    centered <- names(codes)[codes %in% c("meandif", "orthonormal")]
    others <- setdiff(strsplit(term, ":", fixed = TRUE)[[1L]], centered)
    key <- if (!length(centered)) columns else if (identical(term, "intercept") || !length(others)) rep(1L, length(columns)) else
      do.call(paste, lapply(others, function(v) design$columns[columns, v]))
    term_cells <- if (length(centered)) bt_term_cells(design, term)
    lapply(split(columns, factor(key, unique(key))), function(own) {
      plain <- stats::setNames(rep(list(list(role = "slope", level = NA_character_)), length(centered)), centered)
      label <- bt_format_cell(.column_axes(design, term, ids[own[1L]], 1L, plain))
      if (!length(centered)) return(list(columns = own, label = label, cells = label, weights = matrix(1), centered = FALSE))
      weights <- term_cells$block[, ids[own], drop = FALSE]
      used <- rowSums(abs(weights)) > 0
      list(columns = own, label = label, cells = term_cells$labels[used],
           weights = unname(weights[used, , drop = FALSE]), centered = TRUE)
    })
  })
  unname(unlist(out, recursive = FALSE))
}

# The SD unit of each coefficient of some random blocks, and the block of each
# unit in which it is correlated with others. Other units have a block of their own.
# See `bt_random_coefficients()` for the covariances of these units.
.random_units <- function(designs, structures) {
  unit <- block <- integer()
  for (i in seq_along(designs)) {
    own <- integer(length(designs[[i]]$ids))
    if (structures[i] == "id") own[] <- 1L else {
      elements <- .random_elements(designs[[i]])
      for (k in seq_along(elements)) own[elements[[k]]$columns] <- k
    }
    blocks <- length(block) + if (structures[i] == "us") rep(1L, max(own)) else seq_len(max(own))
    unit <- c(unit, length(block) + own)
    block <- c(block, blocks)
  }
  list(unit = unit, block = block)
}

# The covariance of two rows of weights as a linear form of the free parameters:
# the variance of each unit and the covariances of the columns of two units.
# See `bt_random_coefficients()` for the covariances of these units.
.covariance_form <- function(x, y, units) {
  columns <- split(seq_along(units$unit), units$unit)
  variance <- vapply(columns, function(own) sum(x[own] * y[own]), 0)
  size <- vapply(columns, function(own) sqrt(sum(x[own]^2) * sum(y[own]^2)), 0)
  variance[abs(variance) <= 1e-12 * size] <- 0
  used <- which(vapply(columns, function(own) any(x[own] != 0 | y[own] != 0), NA))
  cross <- lapply(used, function(v) lapply(used[used < v & units$block[used] == units$block[v]], function(w) {
    outer(x[columns[[w]]], y[columns[[v]]]) + outer(y[columns[[w]]], x[columns[[v]]])
  }))
  c(variance, unlist(cross))
}

# Whether all rows of weights have one variance under every covariance
# See `bt_random_coefficients()` for the quantities that need this.
.same_variance <- function(rows, units) {
  forms <- lapply(seq_len(nrow(rows)), function(k) .covariance_form(rows[k, ], rows[k, ], units))
  all(vapply(forms, function(form) length(form) == length(forms[[1L]]) && all(abs(form - forms[[1L]]) <= 1e-10 * max(abs(forms[[1L]]))), NA))
}

# See `bt_random_coefficients()` for the quantities of these units.
#' @rdname bt_random_coefficients
#' @order 2
bt_random_units <- function(design) {
  .design_check(design)
  Filter(function(unit) unit$centered, .random_elements(design))
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Reported SDs and correlations of random coefficients
#'
#' Lists the contrasts whose covariances the packages report, test and plot.
#'
#' @section Model and estimand of reported random coefficients:
#' The fitted coefficients of a group are \eqn{u\sim N(0,G)}. The columns of a centered
#' factor have covariance \eqn{\sigma^2 I} for one combination of the other
#' predictors of its term. The reported coefficients are \eqn{v=Bu} with the
#' `basis` \eqn{B}, which can have more rows than columns. With `"effects"` report
#' the SD of the deviation \eqn{w_l^\top v} of a level from the average of the
#' levels, the correlation of each deviation with the other coefficients, and the
#' multiple correlation of a coefficient with all deviations. With `"raw"` report
#' the SDs and correlations of the coefficients \eqn{v_j}.
#'
#' @section Derivation:
#' 1. `.random_elements()` groups the columns. The rows \eqn{w_l} of
#'    `bt_term_cells()` have the same length within a group because the rows of a
#'    centered contrast matrix have one length, and a Kronecker product
#'    multiplies lengths. In the fitted units \eqn{\mathrm{SD}(w_l^\top u)=\sigma\|w_l\|}
#'    is then the same for all levels. It is \eqn{\sigma} for mean differences and
#'    \eqn{\sigma\sqrt{(K-1)/K}} for an orthonormal contrast of \eqn{K} levels.
#' 2. Rows `left` and `right` multiply `basis`, so that they apply to the fitted
#'    coefficients. `bt_random_values()` evaluates
#'    \eqn{\mathrm{Cor}(xu,yu)=xGy^\top/\sqrt{xGx^\top yGy^\top}}.
#' 3. `.covariance_form()` writes \eqn{xGy^\top} as a linear form of the free
#'    parameters of \eqn{G}, the variances of the units and the covariances
#'    between two units of a correlated block. A zero form is a correlation that the
#'    structure sets to zero. Levels with equal forms of their variances have one SD.
#'    Their correlations are then fixed by the contrast at \eqn{-1/(K-1)}. Both are
#'    left out.
#'    An ordered factor has a row for the sum of its steps up to each level.
#' 4. In other units the slope deviations of `f:x` add to those of `f`. With a
#'    correlation between the two, the SDs differ between the levels, and each
#'    level has a row. The correlation of two levels is then estimated and listed.
#' 5. The multiple correlation \eqn{R} of \eqn{x^\top u} with the columns \eqn{Yu} of a factor is
#'    \deqn{R^2=\frac{c^\top V^+c}{x^\top Gx},\quad c=YGx,\quad V=YGY^\top.}
#'    It does not depend on the contrast. Gaussian elimination of \eqn{V} adds the squared
#'    covariance with each new direction over its variance and skips directions
#'    without variance.
#'
#' @section What must not change:
#' The prior of \eqn{\sigma} belongs to the contrast columns in both codings. The root
#' of the sum of squared correlations is the multiple correlation only for
#' uncorrelated columns.
#'
#' @section Decisions:
#' `2027-01-01-two-modes-of-factor-summaries`,
#' `2027-01-01-formula-parsing-changes-treatment-factors-only`,
#' `2026-10-30-centered-factors-are-exchangeable-units`
#'
#' @section Checks:
#' `tests/testthat/test-coefficient-coding.R`
#' @name bt_random_coefficients
#' @noRd
NULL
#' Standard deviations and correlations of random coefficients
#'
#' List the quantities that summaries report for the random coefficients of a
#' design, evaluate them in posterior draws and obtain their priors.
#'
#' @param design A design from [bt_design()] of the reported random coefficients.
#' @param structure Use `"us"` for correlated coefficients, `"diag"` for
#'   uncorrelated ones and `"id"` for uncorrelated ones with one SD, one value
#'   for each design in `fitted`.
#' @param coding Use `"effects"` for the deviations of factor levels or `"raw"`
#'   for the coefficients of the design columns.
#' @param basis Matrix that maps the fitted coefficients, its columns, to those of
#'   `design`, its rows, such as the basis of [bt_original_design()]. By default
#'   `design` is the fitted one.
#' @param fitted List of the designs of the fitted random effects, whose
#'   coefficients are the columns of `basis` in turn. Effects of different designs are
#'   independent.
#'
#' @details
#' The levels of a centered factor have one standard deviation `f` of their
#' deviations from the average, and a correlation with each other coefficient for
#' every level, `f[dif: a]`. The `total` correlation of a coefficient with `f` is
#' the multiple correlation with all deviations, between zero and one. The
#' correlations between the deviations of two levels are fixed by the contrast at
#' `-1/(K-1)` for `K` levels and are not listed. The levels of an ordered factor have the
#' standard deviations and correlations of their differences from the first level, `o[b]`. The raw
#' coding has those of each design column, `f{1}`, such as the steps between the ordered levels.
#'
#' In original units of centered predictors, a coefficient is its value where the predictors
#' are zero. This adds the fitted coefficients of interactions to those of lower-order
#' terms. The levels of a factor can then have different standard deviations. Each level has
#' its own, `f[dif: a]`, and the correlations between the levels are listed.
#' Uncorrelated effects can be correlated in these units.
#'
#' @returns `bt_random_coefficients()` returns a list with a record for each
#'   quantity: its type (`"sd"`, `"cor"` or `"total"`), the names of the
#'   coefficients in `term`, the weights `left` and `right` of the fitted
#'   coefficients, for each name in `term` the fitted coefficients `own` of this name, or
#'   those that contribute to it if it was `added` by a change of units, and the `support`, the range
#'   of values that the structure allows.
#'   `bt_random_units()` returns the units of centered factors for
#'   the argument `units` of [bt_covariance()].
#' @seealso [bt_coefficients()], [bt_covariance()], [bt_derived_law()]
#' @examples
#' data <- expand.grid(f = factor(c("a", "b", "c")), x = 1:4)
#' design <- bt_design(~ f, data, contrast = "meandif", random = TRUE)
#' quantities <- bt_random_coefficients(design)
#' vapply(quantities, function(q) paste0(q$type, "(", toString(q$term), ")"), "")
#' # In original units with independent intercepts and slopes
#' fitted <- list(bt_design(~ 1, data, random = TRUE), bt_design(~ 0 + x, data, random = TRUE))
#' original <- bt_original_designs(fitted, data)[[1]]
#' quantities <- bt_random_coefficients(original$design, c("us", "us"), basis = original$basis,
#'   fitted = fitted)
#' vapply(quantities, function(q) paste0(q$type, "(", toString(q$term), ")"), "")
#' @rdname bt_random_coefficients
#' @order 1
bt_random_coefficients <- function(design, structure = "us", coding = c("effects", "raw"), basis = NULL, fitted = list(design)) {
  .design_check(design)
  coding <- match.arg(coding)
  if (!is.list(fitted) || inherits(fitted, "bt_design") || !length(fitted)) .model_stop("Supply a list of the fitted designs.")
  for (own in fitted) .design_check(own)
  if (!is.character(structure) || length(structure) != length(fitted) || !all(structure %in% c("us", "diag", "id"))) {
    .model_stop("Use the structure 'us', 'diag' or 'id' for each fitted design.")
  }
  size <- sum(lengths(lapply(fitted, `[[`, "ids")))
  if (is.null(basis)) basis <- diag(size)
  if (!is.matrix(basis) || !is.numeric(basis) || ncol(basis) != size || nrow(basis) != length(design$ids) || any(!is.finite(basis))) {
    .model_stop("Supply a finite 'basis' with a row for each coefficient of 'design' and a column for each fitted coefficient.")
  }
  basis <- unname(basis)
  units <- .random_units(fitted, structure)
  zero <- function(x, y) all(.covariance_form(x, y, units) == 0)
  # The fitted coefficients with the predictors and levels of a reported one
  keys <- function(design) {
    cells <- bt_coefficients(design, "raw")$cells
    unname(vapply(split(paste(cells$predictor, cells$level), cells$row), function(axes) paste(sort(axes), collapse = ":"), ""))
  }
  names <- keys(design)
  known <- unlist(lapply(fitted, keys))
  elements <- .random_elements(design)
  if (coding == "raw") {
    labels <- bt_coefficients(design, "raw")$labels
    elements <- lapply(seq_along(design$ids), function(j) {
      list(columns = j, label = labels[j], cells = labels[j], weights = matrix(1), centered = FALSE)
    })
  } else {
    # The columns of an ordered factor are steps. Its levels are sums of them.
    terms <- vapply(elements, function(own) design$terms[own$columns[1L]], "")
    elements <- unlist(lapply(unique(terms), function(term) {
      codes <- design$term_contrast[[term]]
      if (!any(codes %in% c("cumulative", "cumulative_levels")) || any(codes %in% c("meandif", "orthonormal"))) return(elements[terms == term])
      cells <- bt_term_cells(design, term)
      lapply(seq_along(cells$labels), function(k) {
        # A level has the steps up to it.
        steps <- cells$block[k, ] != 0
        list(columns = which(design$terms == term)[steps], label = cells$labels[k], cells = cells$labels[k],
             weights = unname(cells$block[k, steps, drop = FALSE]), centered = FALSE)
      })
    }), recursive = FALSE)
  }
  elements <- lapply(elements, function(own) {
    own$rows <- own$weights %*% basis[own$columns, , drop = FALSE]
    own$single <- .same_variance(own$rows, units)
    own$fitted <- which(known %in% names[own$columns])
    own$added <- !length(own$fitted)
    if (own$added) own$fitted <- which(colSums(basis[own$columns, , drop = FALSE] != 0) > 0)
    own
  })
  sds <- do.call(c, lapply(elements, function(own) {
    lapply(if (own$single) 1L else seq_along(own$cells), function(k) {
      list(type = "sd", term = if (own$single) own$label else own$cells[k], left = own$rows[k, , drop = FALSE],
           own = list(own$fitted), added = own$added, support = c(0, Inf))
    })
  }))
  pairs <- list()
  # Without a fitted correlation, all variances can act in one direction.
  range <- function(x, y) {
    form <- .covariance_form(x, y, units)
    variance <- form[seq_along(units$block)]
    both <- any(form[-seq_along(units$block)] != 0)
    c(if (both || any(variance < 0)) -1 else 0, if (both || any(variance > 0)) 1 else 0)
  }
  add <- function(type, term, left, right, sides) {
    pairs[[length(pairs) + 1L]] <<- list(type = type, term = term, left = left, right = right,
                                         own = lapply(sides, `[[`, "fitted"), added = any(vapply(sides, `[[`, NA, "added")),
                                         support = if (type == "total") c(0, 1) else range(left[1L, ], right[1L, ]))
  }
  for (j in seq_along(elements)) for (i in seq_len(j)) {
    left <- elements[[i]]
    right <- elements[[j]]
    if (i == j && left$single) next
    # The factor with more columns comes second, as in the multiple correlation.
    if (left$centered && (!right$centered || length(left$columns) > length(right$columns))) {
      left <- elements[[j]]
      right <- elements[[i]]
    }
    for (a in seq_along(left$cells)) for (b in seq_along(right$cells)) {
      if (i == j && a >= b || zero(left$rows[a, ], right$rows[b, ])) next
      add("cor", c(left$cells[a], right$cells[b]), left$rows[a, , drop = FALSE], right$rows[b, , drop = FALSE], list(left, right))
    }
    if (i != j && right$centered && (!left$centered || length(left$columns) == 1L)) {
      x <- if (left$centered) basis[left$columns, , drop = FALSE] else left$rows
      directions <- basis[right$columns, , drop = FALSE]
      if (all(apply(directions, 1L, zero, y = x[1L, ]))) next
      add("total", c(left$label, right$label), x, directions, list(left, right))
    }
  }
  c(sds, pairs)
}

#' @param quantity One record of `bt_random_coefficients()`.
#' @param covariance Function of two weight vectors that returns their covariance
#'   in each draw.
#' @rdname bt_random_coefficients
#' @order 3
bt_random_values <- function(quantity, covariance) {
  x <- quantity$left[1L, ]
  variance <- covariance(x, x)
  if (any(variance < 0, na.rm = TRUE)) .model_stop("Negative variance of a random coefficient.", "BayesTools_numerical_error")
  if (quantity$type == "sd") return(sqrt(variance))
  defined <- variance > 0
  if (quantity$type == "cor") {
    y <- quantity$right[1L, ]
    other <- covariance(y, y)
    value <- covariance(x, y) / (sqrt(variance) * sqrt(other))
    # Rounding can move a correlation of one past it.
    return(ifelse(defined & other > 0, pmin(1, pmax(-1, value)), NA_real_))
  }
  rows <- quantity$right
  k <- nrow(rows)
  cross <- lapply(seq_len(k), function(i) covariance(x, rows[i, ]))
  V <- lapply(seq_len(k), function(i) lapply(seq_len(k), function(j) if (j >= i) covariance(rows[i, ], rows[j, ])))
  size <- lapply(seq_len(k), function(i) V[[i]][[i]])
  explained <- numeric(length(variance))
  for (i in seq_len(k)) {
    pivot <- V[[i]][[i]]
    keep <- pivot > 1e-12 * size[[i]]
    by <- ifelse(keep, 1 / ifelse(keep, pivot, 1), 0)
    explained <- explained + cross[[i]]^2 * by
    for (j in seq_len(k)[seq_len(k) > i]) {
      cross[[j]] <- cross[[j]] - V[[i]][[j]] * cross[[i]] * by
      for (m in j:k) V[[j]][[m]] <- V[[j]][[m]] - V[[i]][[j]] * V[[i]][[m]] * by
    }
  }
  ifelse(defined & Reduce(`+`, size) > 0, sqrt(pmin(1, explained / variance)), NA_real_)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Priors of reported random coefficients
#'
#' Maps the declared laws of a random block to the quantities of
#' `bt_random_coefficients()` for tests and prior plots.
#'
#' @section Model and estimand of projected priors:
#' For an SD of one unit return the SD component \eqn{\sigma_j} of the plan and the factor
#' \eqn{\|w\|} of the reported SD \eqn{\sigma_j\|w\|}. For correlations consider a
#' \eqn{p}-column LKJ law of shape \eqn{\eta} in which the columns of each factor form an
#' identity block. The targets are the signed correlation of two linear combinations
#' without a common unit and the multiple correlation \eqn{T=\|r\|} of such a
#' combination with \eqn{k} others.
#'
#' @section Derivation:
#' 1. The joint density does not depend on the order of the columns. Put the
#'    factor and then the coefficient first. In vine order write \eqn{r_j=z_j\prod_{h<j}\sqrt{1-z_h^2}}. The independent
#'    partial correlations have densities proportional to
#'    \eqn{(1-z_j^2)^{\eta+(p-j-1)/2-1}}. The triangular Jacobian
#'    \eqn{\prod_j(1-z_j^2)^{(k-j)/2}} divides the joint density. Since
#'    \eqn{1-r^\top r=\prod_j(1-z_j^2)}, the density on the unit ball is
#'    proportional to \eqn{(1-r^\top r)^{b-1}}, \eqn{b=\eta+(p-k-1)/2}.
#' 2. Radial integration gives \eqn{T^2\sim\mathrm{Beta}(k/2,b)}.
#' 3. The density depends on the length of \eqn{r} only, so a projection on any
#'    unit vector has the law of one coordinate, \eqn{2U-1} with
#'    \eqn{U\sim\mathrm{Beta}(a,a)}, \eqn{a=\eta+(p-2)/2}.
#' 4. Integrating out a column of a unit adds 1/2 to the shape, as for other columns. The
#'    directions of different units therefore act as independent uniform directions in
#'    \eqn{p+2\eta-1} dimensions. A combination of some of them is again a uniform direction
#'    that is independent of the others, whatever the SDs are. Steps 2 and 3
#'    hold for it with \eqn{k} the rank of `right`.
#' 5. Two coefficients without an LKJ law have a scalar correlation. The signs of
#'    the weights reverse it. Its absolute value is uniform on \eqn{[0,1]} for a
#'    uniform law on \eqn{[-1,1]}, and a point stays a point.
#' 6. All other quantities depend on the ratio of SDs. Their laws come from
#'    `bt_derived_law()` with the SDs of the package.
#'
#' @section What must not change:
#' Use the coefficient dimension \eqn{p} for the LKJ law and \eqn{k} for the
#' radial law. Two quantities with a common unit have no law that is free of the SDs.
#'
#' @section Decisions:
#' `2026-10-30-centered-factors-are-exchangeable-units`,
#' `2027-01-01-two-modes-of-factor-summaries`,
#' `2027-01-01-formula-parsing-changes-treatment-factors-only`
#'
#' @section Checks:
#' `tests/testthat/test-coefficient-coding.R`,
#' `research/converted-random-effects` of BayesToolsVerse
#' @name bt_random_law
#' @noRd
NULL
#' @param plans List with the [bt_covariance()] plan of each fitted design, or the plan
#'   of a single one.
#' @param zero Optional logical vector of the fitted coefficients without variance in every model.
#'   They contribute to no quantity.
#' @returns `bt_random_values()` returns a vector of draws. Undefined
#'   correlations are missing. `bt_random_law()` returns for a standard deviation of one unit the
#'   `plan` in `plans`, the `component` of its `sd_labels` and the `multiplier`. For a
#'   correlation with a prior that does not depend on the standard deviations, it returns a
#'   `law` with a `slope` and a `shift`, and `root = TRUE` if the quantity is the
#'   square root of a variable with this law. It returns `NULL` for the other
#'   quantities. [bt_derived_law()] computes their priors.
#' @rdname bt_random_coefficients
#' @order 4
bt_random_law <- function(quantity, plans, zero = logical(ncol(quantity$left))) {
  if (inherits(plans, "bt_covariance")) plans <- list(plans)
  if (!is.logical(zero) || length(zero) != ncol(quantity$left) || anyNA(zero)) .model_stop("Supply 'zero' for each fitted coefficient.")
  quantity$left[, zero] <- 0
  if (!is.null(quantity$right)) quantity$right[, zero] <- 0
  size <- vapply(plans, function(plan) length(plan$labels), 0L)
  owner <- rep(seq_along(plans), size)
  # A homogeneous block has one SD.
  component <- unlist(lapply(plans, function(plan) if (plan$type == "id") rep(1L, length(plan$labels)) else plan$sd_index))
  used <- function(weights) which(colSums(weights != 0) > 0)
  units <- function(weights) unique(data.frame(plan = owner, component = component)[used(weights), ])
  left <- units(quantity$left)
  if (quantity$type == "sd") {
    if (nrow(left) != 1L) return(NULL)
    return(list(plan = left$plan, component = left$component, multiplier = sqrt(sum(quantity$left^2))))
  }
  right <- units(quantity$right)
  if (!nrow(left) || !nrow(right) || length(unique(c(left$plan, right$plan))) != 1L || any(left$component %in% right$component)) return(NULL)
  plan <- plans[[left$plan[1L]]]
  inside <- owner == left$plan[1L]
  p <- sum(inside)
  eta <- plan$lkj_eta
  if (is.null(eta)) {
    if (is.null(plan$cor_id) || p != 2L) return(NULL)
    law <- plan$laws[[plan$cor_id]]
    if (quantity$type == "cor") {
      return(list(law = law, slope = sign(sum(quantity$left) * sum(quantity$right)), shift = 0, root = FALSE))
    }
    if (identical(law$distribution, "point")) {
      law <- prior("point", list(abs(law$parameters$location)))
    } else if (identical(law$distribution, "uniform") && law$lower == -1 && law$upper == 1) {
      law <- prior("uniform", list(0, 1))
    } else return(NULL)
    return(list(law = law, slope = 1, shift = 0, root = FALSE))
  }
  if (quantity$type == "total") {
    k <- qr(quantity$right)$rank
    return(list(law = prior("beta", list(k / 2, eta + (p - k - 1) / 2)), slope = 1, shift = 0, root = TRUE))
  }
  list(law = prior("beta", as.list(rep(eta + (p - 2) / 2, 2L))), slope = 2, shift = -1, root = FALSE)
}

#' @param quantities Records of standard deviations from `bt_random_coefficients()`.
#' @returns `bt_random_shares()` returns the `total` standard deviation of the
#'   coefficients, the root of the average of their variances, and the matrix `shares` of
#'   the part of each in the sum of the variances, with a row per draw.
#' @rdname bt_random_coefficients
#' @order 5
bt_random_shares <- function(quantities, covariance) {
  if (!length(quantities) || !all(vapply(quantities, function(quantity) identical(quantity$type, "sd"), NA))) {
    .model_stop("Supply the records of standard deviations.")
  }
  variance <- vapply(quantities, function(quantity) bt_random_values(quantity, covariance)^2,
                     numeric(length(covariance(quantities[[1L]]$left[1L, ], quantities[[1L]]$left[1L, ]))))
  variance <- matrix(variance, ncol = length(quantities), dimnames = list(NULL, vapply(quantities, function(quantity) quantity$term, "")))
  sum <- rowSums(variance)
  list(total = sqrt(sum / ncol(variance)), shares = variance / ifelse(sum > 0, sum, NA_real_))
}
