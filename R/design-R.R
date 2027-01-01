# R assigns factor coding to factor-by-term incidences. In particular a
# lower-order omission can give the same axis contrasts in one column
# block and level indicators in another. Store both bases once per axis.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Term-specific factor columns in R formulas
#'
#' `bt_design()` uses this layout to reproduce the training model matrix.
#'
#' @section Model and estimand of R factor coding:
#' In R mode the product columns for a term must equal those assigned by
#' `model.matrix()` under its requested contrasts and indicator promotions.
#' The same factor can therefore encode differences in one term and separate
#' level coefficients in another.
#'
#' @section Derivation:
#' 1. For axis \eqn{v} and term \eqn{t}, `incidence` zero omits the axis,
#'    one requests contrasts and two requests all indicators. Without an
#'    intercept promote the first factor occurrence in term order.
#' 2. With the term override or default matrix \eqn{C_v} from `.design_codes()`,
#'    the corresponding entry at level \eqn{\ell} is
#'    \deqn{a_{vtj}(\ell)=C_v[\ell,j]\quad\text{for code 1},\qquad a_{vtj}(\ell)=1[\ell=j]\quad\text{for code 2}.}
#'    Thus in a formula with only a factor main effect and its interaction
#'    with a numeric predictor, each promoted interaction coefficient is the
#'    slope for that level. Promotion of a fixed logical axis requires
#'    conversion to a factor or standardized numeric predictor. Random logical
#'    axes keep just TRUE even after overrides and promotion.
#' 3. Append each required matrix once to `codes`. `positions` selects its
#'    columns per term. `.check_r_matrix()` compares products to `model.matrix()`
#'    after numeric axis transformations and before column shifts, dropping
#'    promoted random FALSE cells.
#'
#' @section What must not change:
#' Promotion takes precedence over term overrides. Prediction must retain
#' the selected positions even when a level disappears.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-design-R.R`.
#'
#' @param spec Parsed formula.
#' @param levels Factor levels by axis.
#' @param coding Default contrasts.
#' @param term_contrasts Optional term overrides.
#' @param logical_axes Logical input names.
#' @param random Whether constructing random coefficients.
#' @return Matrices, term positions, promoted axes and effective codings.
#' @noRd
.r_coding <- function(spec, levels, coding, term_contrasts, logical_axes, random) {
  factors <- names(levels)
  incidence <- spec$factors
  if (length(term_contrasts) && (!is.character(term_contrasts) ||
      !.valid_ids(names(term_contrasts)) || any(!names(term_contrasts) %in% spec$labels) ||
      !all(term_contrasts %in% c("orthonormal","meandif","independent","treatment","cumulative","cumulative_levels")))) {
    .design_stop("Specify at most one valid contrast per formula term.")
  }
  if (!"intercept" %in% spec$labels && length(factors)) {
    # model.matrix promotes the first factor it encounters in the
    # column-major term incidence table, before expanding the products.
    indexes <- which(incidence != 0L & rownames(incidence) %in% factors, arr.ind = TRUE)
    if (nrow(indexes)) incidence[indexes[1L, 1L], indexes[1L, 2L]] <- 2L
  }
  term_codes <- promoted <- positions <- setNames(vector("list", length(spec$labels)), spec$labels)
  codes <- modes <- setNames(vector("list", length(factors)), factors)
  for (j in seq_along(spec$labels)) {
    term <- spec$labels[j]
    axes <- intersect(spec$parts[[j]], factors)
    rule <- coding[axes]
    if (length(axes)) {
      indicators <- axes[incidence[axes, term] == 2L]
      if (!random && length(intersect(indicators, logical_axes))) {
        .design_stop(paste("R codes a logical predictor by level in", term,
                           "Convert it to a factor or standardize it as numeric."),
                     "BayesTools_formula_logical_indicator")
      }
      if (term %in% names(term_contrasts)) rule[] <- term_contrasts[[term]]
      rule[indicators] <- "independent"
      promoted[[j]] <- indicators
      if (random) rule[intersect(axes, logical_axes)] <- "treatment"
    }
    term_codes[[j]] <- rule
    index <- list()
    for (v in axes) {
      mode <- rule[[v]]
      if (is.null(modes[[v]][[mode]])) {
        code <- .design_codes(levels[[v]], mode)
        first <- if (is.null(codes[[v]])) 0L else ncol(codes[[v]])
        modes[[v]][[mode]] <- first + seq_len(ncol(code))
        codes[[v]] <- cbind(codes[[v]], code)
      }
      index[[v]] <- modes[[v]][[mode]]
    }
    positions[[j]] <- index
  }
  list(codes = codes, positions = positions, promoted = promoted, terms = term_codes)
}

# Check the authoritative model.matrix result once, at binding. Term-local
# overrides may require different contrast matrices for the same factor.
# For those terms evaluate R with the corresponding named contrast list.
# See `.r_coding()` for the model matrix used as the reference.
.check_r_matrix <- function(fields, data, spec, random) {
  # A model frame has a column for each variable as the formula writes it, such
  # as poly(x, 2L), also for a variable that no term uses.
  written <- vapply(as.list(attr(spec$terms, "variables"))[-1L], deparse1, "", width.cutoff = 500L)
  frame <- as.data.frame(stats::setNames(rep(list(numeric(nrow(data))), length(written)), written),
                         optional = TRUE, row.names = seq_len(nrow(data)))
  if (length(written)) names(written) <- rownames(attr(spec$terms, "factors"))
  inputs <- .design_inputs(fields$variables, fields$transforms, data)
  for (name in fields$variables) {
    x <- inputs[[name]]
    if (is.null(fields$levels[[name]])) {
      columns <- fields$numeric[[name]]
      labels <- colnames(x)
      x <- matrix(as.numeric(x), nrow(data))
      x <- sweep(sweep(x, 2L, fields$center[columns]), 2L, fields$scale[columns], "/")
      frame[[written[[name]]]] <- if (is.null(labels)) x[, 1L] else structure(x, dimnames = list(NULL, labels))
    } else frame[[written[[name]]]] <- factor(x, levels = fields$levels[[name]])
  }
  attr(frame, "terms") <- spec$terms
  raw_names <- character(length(fields$ids))
  cache <- list()
  for (j in seq_along(spec$labels)) {
    term <- spec$labels[j]
    coding <- fields$contrast
    rule <- fields$term_contrast[[term]]
    # model.matrix itself supplies all promoted indicators.
    change <- setdiff(names(rule), fields$promoted[[term]])
    coding[change] <- rule[change]
    key <- paste(c("R", coding), collapse = "/")
    if (is.null(cache[[key]])) {
      args <- lapply(names(coding), function(name) {
        lev <- fields$levels[[name]]
        code <- coding[[name]]
        if (code == "treatment") return(stats::contr.treatment(lev))
        if (code == "independent") return(matrix(diag(length(lev)), length(lev), dimnames = list(lev, lev)))
        .design_codes(lev, code)
      })
      names(args) <- written[names(coding)]
      matrix <- tryCatch(stats::model.matrix(spec$terms, frame,
        contrasts.arg = if (length(args)) args else NULL), error = function(e) {
          .design_stop(paste("R cannot construct this model matrix.", conditionMessage(e)))
        })
      cache[[key]] <- matrix
    }
    matrix <- cache[[key]]
    index <- j - as.integer("intercept" %in% spec$labels)
    ref <- matrix[, attr(matrix, "assign") == index, drop = FALSE]
    rows <- fields$terms == term
    if (random && length(intersect(fields$promoted[[term]], fields$logical_axes))) {
      # A random logical axis retains its TRUE column. Drop exactly the
      # FALSE coordinates by their declared Cartesian product positions.
      lengths <- lapply(spec$parts[[j]], function(v) {
        if (v %in% fields$logical_axes && v %in% fields$promoted[[term]]) return(1:2)
        if (!v %in% names(rule)) return(seq_along(fields$numeric[[v]]))
        seq_len(ncol(.design_codes(fields$levels[[v]], rule[[v]])))
      })
      cells <- expand.grid(lengths, KEEP.OUT.ATTRS = FALSE)
      use <- spec$parts[[j]] %in% intersect(fields$logical_axes, fields$promoted[[term]])
      ref <- ref[, rowSums(cells[, use, drop = FALSE] == 1L) == 0L, drop = FALSE]
    }
    actual <- fields$matrix[, rows, drop = FALSE]
    if (!identical(dim(actual), dim(ref)) || !isTRUE(all.equal(as.numeric(actual), as.numeric(ref),
                                                               tolerance = 1e-12))) {
      .design_stop(paste("Could not verify R's coding of term", term),
                   "BayesTools_design_basis_unavailable")
    }
    raw_names[rows] <- colnames(ref)
  }
  raw_names
}

# Change basis on the full declared factor product, independently of
# which cells happened to be observed. Inner products separate by axis,
# so a Cartesian row grid is unnecessary. 'contrasts' are the codes that the
# factor coordinates of the target refer to.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Expressing a lower product across R contrast bases
#'
#' `bt_basis()` and `bt_original_design()` use these weights to carry
#' centering shifts between terms with different columns.
#'
#' @section Model and estimand of a factor expansion:
#' After matching numeric positions, write \eqn{t(\ell)} for the target
#' factor product and \eqn{A_j(\ell)} for a candidate product at joint level
#' \eqn{\ell}. Seek weights \eqn{w} satisfying \eqn{Aw=t} on every declared
#' cell, including cells absent from training.
#'
#' @section Derivation:
#' 1. Use uniform mass on each factor grid. For product columns \eqn{f,g}
#'    (one on absent axes) the inner product separates:
#'    \deqn{\langle f,g\rangle=\prod_v\left[\frac1{k_v}\sum_{\ell=1}^{k_v} f_v(\ell)g_v(\ell)\right].}
#'    Multiply the axis cross-products to form `metric` for \eqn{[A,t]}.
#' 2. Write its blocks as `gram` \eqn{G}, `rhs` \eqn{r} and
#'    \eqn{q=\langle t,t\rangle}. An exact match has
#'    \eqn{G_{jj}=r_j=q}. Accept a single column if
#'    \eqn{|r_j-q|+|G_{jj}-q|\le 10^{-12}q}. Otherwise minimizing
#'    \eqn{q-2r^\top w+w^\top G w} gives \eqn{Gw=r}. The remaining squared
#'    error is \eqn{q-r^\top w}. Accept a solve only within \eqn{10^{-10}q}
#'    of zero. Every cell has positive weight, so exact zero means equality
#'    throughout the grid.
#' 3. Prefer a single matching column, then the target axes alone, then
#'    their margins, then all eligible columns. This permits an exact local
#'    representation even when unrelated terms duplicate columns.
#'
#' @section What must not change:
#' Training-row agreement alone cannot establish this identity. Only an
#' unrepresented constant may fall back to a derived intercept.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-design-R.R` and `tests/testthat/test-maths-factor-maps.R`.
#'
#' @param design Destination design.
#' @param target Named positions of the product to express.
#' @param contrasts Factor matrices indexed by the target.
#' @return Destination rows and expansion weights.
#' @noRd
.r_shift <- function(design, target, contrasts = design$contrasts) {
  numeric <- names(design$numeric)
  rows <- seq_along(design$ids)
  for (v in numeric) rows <- rows[design$columns[rows, v] == target[[v]]]
  factors <- names(design$levels)
  if (length(rows)) {
    metric <- matrix(1, length(rows) + 1L, length(rows) + 1L)
    for (v in factors) {
      axis <- cbind(cbind(1, design$contrasts[[v]])[, 1L + design$columns[rows, v], drop = FALSE],
                    cbind(1, contrasts[[v]])[, 1L + target[[v]]])
      metric <- metric * (crossprod(axis) / nrow(axis))
    }
    n <- length(rows) + 1L
    gram <- metric[-n, -n, drop = FALSE]
    rhs <- metric[-n, n]
    # A column of its own represents the target, also in a singular design.
    same <- which(abs(rhs - metric[n, n]) + abs(diag(gram) - metric[n, n]) <= 1e-12 * metric[n, n])
    if (length(same)) return(list(rows = rows[same[1L]], weights = 1))
    # So does the term of the target, or it with its margins, when the columns
    # of other terms make the design singular.
    active <- design$columns[rows, factors, drop = FALSE] != 0L
    inside <- target[factors] != 0L
    extra <- rowSums(active[, !inside, drop = FALSE])
    for (use in list(which(extra == 0 & rowSums(active) == sum(inside)), which(extra == 0), seq_along(rows))) {
      weights <- if (length(use)) tryCatch(solve(gram[use, use, drop = FALSE], rhs[use]), error = function(e) NULL)
      if (length(weights) && abs(metric[n,n] - sum(rhs[use] * weights)) <= 1e-10 * metric[n,n]) {
        return(list(rows = rows[use], weights = weights))
      }
    }
  }
  if (!any(target != 0L)) return(list(rows = integer(), weights = numeric()))
  .design_stop("The centering shift is not represented uniquely. Use standardized coefficients.",
               "BayesTools_design_basis_unavailable")
}
