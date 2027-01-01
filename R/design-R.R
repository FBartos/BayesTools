# lm() uses one coefficient per level of a factor in a term whose lower-order
# term is not in the formula. A treatment factor does the same with R parsing,
# and the other contrasts keep their columns. A factor can thus have two bases
# in one formula. Store both once per axis.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Term-specific factor columns in R formulas
#'
#' `bt_design()` uses this layout for `formula_parsing = "R"`.
#'
#' @section Model and estimand of R factor coding:
#' With treatment contrasts the product columns of every term equal those of
#' `model.matrix()`. A treatment factor can encode differences from its reference
#' level in one term and separate levels in another. Mean-difference,
#' orthonormal, independent and ordered factors have the same columns in every
#' term, as with declared parsing.
#'
#' @section Derivation:
#' 1. For axis \eqn{v} and term \eqn{t}, the incidence of `terms()` is zero if
#'    the axis is absent, one if R uses contrasts and two if R uses all
#'    indicators. Without an intercept R also has indicators for the first factor in
#'    term order, whatever its contrast.
#' 2. With the matrix \eqn{C_v} of `.design_codes()` for the contrast of the
#'    factor, the entry at level \eqn{\ell} is
#'    \deqn{a_{vtj}(\ell)=1[\ell=j]\quad\text{for treatment factors with code 2},\qquad a_{vtj}(\ell)=C_v[\ell,j]\quad\text{otherwise}.}
#'    Thus `1 + f:x` has the slope of every level of a treatment factor.
#' 3. Append each required matrix once to `codes`. `positions` selects its
#'    columns per term and `promoted` lists the factors with a changed contrast.
#'
#' @section What must not change:
#' Parsing changes treatment factors only. A prior, an argument or a default
#' sets the contrast before the formula is read. An enforced factor that R would
#' expand does not pass this expansion to another factor. Prediction retains
#' the selected positions even when a level disappears.
#'
#' @section Decisions:
#' `2027-01-01-formula-parsing-changes-treatment-factors-only`
#'
#' @section Checks:
#' `tests/testthat/test-design-R.R`.
#'
#' @param spec Parsed formula.
#' @param levels Factor levels by axis.
#' @param coding Contrast of each factor.
#' @return Matrices, term positions, changed axes and effective codings.
#' @noRd
.r_coding <- function(spec, levels, coding) {
  factors <- names(levels)
  incidence <- spec$factors
  if (!"intercept" %in% spec$labels && length(factors)) {
    # model.matrix promotes the first factor it encounters in the
    # column-major term incidence table, before expanding the products.
    indexes <- which(incidence != 0L & rownames(incidence) %in% factors, arr.ind = TRUE)
    if (nrow(indexes)) incidence[indexes[1L, 1L], indexes[1L, 2L]] <- 2L
  }
  term_codes <- promoted <- positions <- setNames(vector("list", length(spec$labels)), spec$labels)
  codes <- modes <- setNames(vector("list", length(factors)), factors)
  for (j in seq_along(spec$labels)) {
    axes <- intersect(spec$parts[[j]], factors)
    rule <- coding[axes]
    if (length(axes)) {
      promoted[[j]] <- axes[incidence[axes, spec$labels[j]] == 2L & rule == "treatment"]
      rule[promoted[[j]]] <- "independent"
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
