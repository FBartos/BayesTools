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
      wide <- length(design$numeric[[v]]) > 1L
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

# Whether all rows of weights have the same variance under every covariance of the
# structure, and with `directions` whether they are also uncorrelated. `groups`
# are the columns with one SD and no correlations.
# See `bt_random_coefficients()` for the quantities that need this.
.same_variance <- function(rows, groups, structure, directions = FALSE) {
  close <- function(x, y) all(abs(x - y) <= 1e-10 * max(1, abs(y)))
  if (nrow(rows) < 2L) return(TRUE)
  used <- vapply(groups, function(own) any(rows[, own] != 0), NA)
  if (structure == "us" && sum(used) > 1L) {
    return(!directions && all(vapply(seq_len(nrow(rows)), function(k) {
      close(rows[k, ], rows[1L, ]) || close(rows[k, ], -rows[1L, ])
    }, NA)))
  }
  all(vapply(groups[used], function(own) {
    products <- tcrossprod(rows[, own, drop = FALSE])
    close(diag(products), products[1L, 1L]) && (!directions || close(products, diag(diag(products))))
  }, NA))
}

# Whether the structure sets the covariance of two rows of weights to zero
.zero_covariance <- function(x, y, groups, structure) {
  used <- function(weights) which(vapply(groups, function(own) any(weights[own] != 0), NA))
  if (structure == "us" && length(unique(c(used(x), used(y)))) > 1L) return(FALSE)
  all(vapply(groups, function(own) abs(sum(x[own] * y[own])) <= 1e-12 * sqrt(sum(x[own]^2) * sum(y[own]^2)), NA))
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
#' The coefficients of a group are \eqn{u\sim N(0,G)}. The columns of a centered
#' factor have covariance \eqn{\sigma^2 I} for one combination of the other
#' predictors of its term. With `"effects"` report the SD of the deviation
#' \eqn{w_l^\top u} of a level from the average of the levels, the correlation of
#' each deviation with the other coefficients, and the multiple correlation of a
#' coefficient with all deviations. With `"raw"` report the SDs and correlations of
#' the coefficients \eqn{u_j}.
#'
#' @section Derivation:
#' 1. `.random_elements()` groups the columns. The rows \eqn{w_l} of
#'    `bt_term_cells()` have the same length within a group because the rows of a
#'    centered contrast matrix have one length, and a Kronecker product
#'    multiplies lengths. Hence \eqn{\mathrm{SD}(w_l^\top u)=\sigma\|w_l\|} is the
#'    same for all levels. It is \eqn{\sigma} for mean differences and
#'    \eqn{\sigma\sqrt{(K-1)/K}} for an orthonormal contrast of \eqn{K} levels.
#' 2. Rows `left` and `right` multiply `basis`, so that they apply to the fitted
#'    coefficients. `bt_random_values()` evaluates
#'    \eqn{\mathrm{Cor}(xu,yu)=xGy^\top/\sqrt{xGx^\top yGy^\top}}.
#' 3. The multiple correlation is \eqn{\sqrt{\sum_k r_k^2}}, with \eqn{r_k} the
#'    correlations with the uncorrelated columns of the factor. This is the
#'    square root of the explained variance and does not depend on the contrast.
#' 4. Correlations within a centered factor are fixed by the contrast,
#'    \eqn{-1/(K-1)} for two of \eqn{K} levels. They are not listed, and neither
#'    are correlations that the structure sets to zero.
#' 5. A change of the origin adds the coefficients of other terms to a level. In
#'    `.same_variance()` the levels keep one SD if their weights have equal
#'    lengths in every group of columns with a common SD and no covariances
#'    between these groups enter. Otherwise the SD and the multiple correlation are
#'    in `omitted`.
#'
#' @section What must not change:
#' The prior of \eqn{\sigma} belongs to the contrast columns in both codings.
#'
#' @section Decisions:
#' `2027-01-01-two-modes-of-factor-summaries`,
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
#' @param design A design from [bt_design()] of the random coefficients.
#' @param structure Use `"us"` for correlated coefficients, `"diag"` for
#'   uncorrelated ones and `"id"` for uncorrelated ones with one SD.
#' @param coding Use `"effects"` for the deviations of factor levels or `"raw"`
#'   for the coefficients of the design columns.
#' @param basis Matrix that maps the fitted coefficients to the reported units,
#'   such as [bt_basis()]. The default keeps the fitted coefficients.
#'
#' @details
#' The levels of a centered factor have one standard deviation `f` of their
#' deviations from the average, and a correlation with each other coefficient for
#' every level, `f[dif: a]`. The `total` correlation of a coefficient with `f` is
#' the multiple correlation with all deviations, between zero and one. The
#' correlations between the deviations of two levels are fixed by the contrast at
#' `-1/(K-1)` for `K` levels and are not listed. The raw coding has the standard
#' deviation and the correlations of each design column, `f{1}`.
#'
#' In other units the levels of a factor can have different standard deviations,
#' because a change of the origin adds the coefficients of an interaction to them.
#' The factor then has no standard deviation or multiple correlation of its own.
#'
#' @returns `bt_random_coefficients()` returns a list with a record for each
#'   quantity: its type (`"sd"`, `"cor"` or `"total"`), the names of the
#'   coefficients in `term`, the weights `left` and `right` of the fitted
#'   coefficients, and the fitted columns `own` of each coefficient in `term`. Its
#'   attribute `omitted` has the type and the names of the standard deviations and
#'   multiple correlations that have no single value in these units. `bt_random_units()` returns the units of centered factors for
#'   the argument `units` of [bt_covariance()].
#' @seealso [bt_coefficients()], [bt_covariance()]
#' @examples
#' data <- expand.grid(f = factor(c("a", "b", "c")), x = 1:4)
#' design <- bt_design(~ f, data, contrast = "meandif", random = TRUE)
#' quantities <- bt_random_coefficients(design)
#' vapply(quantities, function(q) paste0(q$type, "(", toString(q$term), ")"), "")
#' @rdname bt_random_coefficients
#' @order 1
bt_random_coefficients <- function(design, structure = c("us", "diag", "id"), coding = c("effects", "raw"),
                                   basis = diag(length(design$ids))) {
  .design_check(design)
  structure <- match.arg(structure)
  coding <- match.arg(coding)
  p <- length(design$ids)
  if (!is.matrix(basis) || !is.numeric(basis) || ncol(basis) != p || nrow(basis) < p || any(!is.finite(basis))) {
    .model_stop("Supply one finite row of 'basis' per random coefficient.")
  }
  basis <- unname(basis[seq_len(p), , drop = FALSE])
  elements <- .random_elements(design)
  groups <- if (structure == "id") list(seq_len(p)) else lapply(elements, `[[`, "columns")
  if (coding == "raw") {
    labels <- bt_coefficients(design, "raw")$labels
    elements <- lapply(seq_len(p), function(j) {
      list(columns = j, label = labels[j], cells = labels[j], weights = matrix(1), centered = FALSE)
    })
  }
  elements <- lapply(elements, function(own) {
    own$rows <- own$weights %*% basis[own$columns, , drop = FALSE]
    own
  })
  single <- vapply(elements, function(own) .same_variance(own$rows, groups, structure), NA)
  sds <- lapply(elements[single], function(own) {
    list(type = "sd", term = own$label, left = own$rows[1L, , drop = FALSE], own = list(own$columns))
  })
  omitted <- lapply(elements[!single], function(own) list(type = "sd", term = own$label))
  pairs <- list()
  for (j in seq_along(elements)) for (i in seq_len(j - 1L)) {
    left <- elements[[i]]
    right <- elements[[j]]
    # The factor with more columns comes second, as in the multiple correlation.
    if (left$centered && (!right$centered || length(left$columns) > length(right$columns))) {
      left <- elements[[j]]
      right <- elements[[i]]
    }
    for (a in seq_along(left$cells)) for (b in seq_along(right$cells)) {
      if (.zero_covariance(left$rows[a, ], right$rows[b, ], groups, structure)) next
      pairs[[length(pairs) + 1L]] <- list(type = "cor", term = c(left$cells[a], right$cells[b]),
                                          left = left$rows[a, , drop = FALSE], right = right$rows[b, , drop = FALSE],
                                          own = list(left$columns, right$columns))
    }
    if (right$centered && length(left$columns) == 1L) {
      x <- basis[left$columns, , drop = FALSE]
      directions <- basis[right$columns, , drop = FALSE]
      if (all(apply(directions, 1L, .zero_covariance, y = x[1L, ], groups = groups, structure = structure))) next
      total <- list(type = "total", term = c(left$label, right$label))
      if (.same_variance(directions, groups, structure, TRUE)) {
        pairs[[length(pairs) + 1L]] <- c(total, list(left = x, right = directions, own = list(left$columns, right$columns)))
      } else omitted[[length(omitted) + 1L]] <- total
    }
  }
  structure(c(sds, pairs), omitted = omitted)
}

#' @param quantity One record of `bt_random_coefficients()`.
#' @param covariance Function of two weight vectors that returns their covariance
#'   in each draw.
#' @rdname bt_random_coefficients
#' @order 3
bt_random_values <- function(quantity, covariance) {
  correlation <- function(x, y) {
    vx <- covariance(x, x)
    vy <- covariance(y, y)
    out <- rep(NA_real_, length(vx))
    defined <- vx > 0 & vy > 0
    out[defined] <- covariance(x, y)[defined] / (sqrt(vx[defined]) * sqrt(vy[defined]))
    out
  }
  switch(quantity$type,
    sd = {
      variance <- covariance(quantity$left[1L, ], quantity$left[1L, ])
      if (any(variance < 0, na.rm = TRUE)) .model_stop("Negative variance of a random coefficient.", "BayesTools_numerical_error")
      sqrt(variance)
    },
    cor = correlation(quantity$left[1L, ], quantity$right[1L, ]),
    total = sqrt(Reduce(`+`, lapply(seq_len(nrow(quantity$right)), function(k) {
      correlation(quantity$left[1L, ], quantity$right[k, ])^2
    }))))
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Priors of reported random coefficients
#'
#' Maps the declared laws of a random block to the quantities of
#' `bt_random_coefficients()` for tests and prior plots.
#'
#' @section Model and estimand of projected priors:
#' For an SD return the SD component \eqn{\sigma_j} of the plan and the factor
#' \eqn{\|w\|} of the reported SD \eqn{\sigma_j\|w\|}. For correlations consider a
#' \eqn{p}-column LKJ law of shape \eqn{\eta} whose columns of a factor form an
#' identity block of size \eqn{k}. The targets are the signed correlation of a
#' coefficient with one direction of the factor and its multiple correlation
#' \eqn{T=\|r\|} with the whole factor.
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
#' 4. Two coefficients without an LKJ law have a scalar correlation. The signs of
#'    the weights reverse it. Its absolute value is uniform on \eqn{[0,1]} for a
#'    uniform law on \eqn{[-1,1]}, and a point stays a point.
#'
#' @section What must not change:
#' Use the coefficient dimension \eqn{p} for the LKJ law and \eqn{k} for the
#' radial law. Refuse weights that mix SD components, because their prior depends
#' on the ratio of the SDs.
#'
#' @section Decisions:
#' `2026-10-30-centered-factors-are-exchangeable-units`,
#' `2027-01-01-two-modes-of-factor-summaries`
#'
#' @section Checks:
#' `tests/testthat/test-coefficient-coding.R`
#' @name bt_random_law
#' @noRd
NULL
#' @param plan A [bt_covariance()] plan of the same design.
#' @returns `bt_random_values()` returns a vector of draws. Undefined
#'   correlations are missing. `bt_random_law()` returns for a standard deviation the `component`
#'   of `plan$sd_labels` and its `multiplier`. For a correlation it returns a
#'   `law` with a `slope` and a `shift`, and `root = TRUE` if the quantity is the
#'   square root of a variable with this law. It signals
#'   `BayesTools_random_prior_unavailable` if the prior is not available.
#' @rdname bt_random_coefficients
#' @order 4
bt_random_law <- function(quantity, plan) {
  refuse <- function(...) .model_stop(paste0(...), "BayesTools_random_prior_unavailable")
  component <- function(weights) {
    own <- unique(plan$sd_index[colSums(weights != 0) > 0])
    if (length(own) != 1L) {
      refuse("The quantity ", quantity$type, "(", toString(quantity$term),
             ") combines coefficients with different standard deviations and has no prior of its own in these units.")
    }
    own
  }
  if (quantity$type == "sd") {
    return(list(component = component(quantity$left), multiplier = sqrt(sum(quantity$left^2))))
  }
  if (component(quantity$left) == component(quantity$right)) {
    refuse("The correlation of ", toString(quantity$term), " is fixed by the contrast.")
  }
  eta <- plan$lkj_eta
  p <- length(plan$labels)
  if (is.null(eta)) {
    if (is.null(plan$cor_id)) refuse("The coefficients ", toString(quantity$term), " have no correlation parameter.")
    law <- plan$laws[[plan$cor_id]]
    if (quantity$type == "cor") {
      return(list(law = law, slope = sign(sum(quantity$left) * sum(quantity$right)), shift = 0, root = FALSE))
    }
    if (identical(law$distribution, "point")) {
      law <- prior("point", list(abs(law$parameters$location)))
    } else if (identical(law$distribution, "uniform") && law$lower == -1 && law$upper == 1) {
      law <- prior("uniform", list(0, 1))
    } else refuse("The multiple correlation has no simple prior for this law of the correlation.")
    return(list(law = law, slope = 1, shift = 0, root = FALSE))
  }
  if (quantity$type == "total") {
    k <- nrow(quantity$right)
    return(list(law = prior("beta", list(k / 2, eta + (p - k - 1) / 2)), slope = 1, shift = 0, root = TRUE))
  }
  list(law = prior("beta", as.list(rep(eta + (p - 2) / 2, 2L))), slope = 2, shift = -1, root = FALSE)
}
