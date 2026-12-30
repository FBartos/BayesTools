# Penalized splines, s(x) of mgcv, as two terms with one basis: linear(s(x)) is
# the part that the penalty leaves free, for the usual bases a straight line,
# and smooth(s(x)) the deviation from it. In the coordinates of mgcv's
# smooth2random() the penalty is the sum of the squared coefficients of
# smooth(s(x)), which are thus a normal sample with one standard deviation, the
# prior prior_regularized("ridge", scale). Both have a prior and an inclusion.
# In the coordinates of mgcv, which R parsing keeps, a straight line has most of the
# variance of the penalized columns, so that smooth(s(x)) could replace a
# straight line. Declared parsing moves this line to linear(s(x)): over the
# fitted observations with their weights, the columns of smooth(s(x)) are orthogonal to those of
# linear(s(x)). The penalty and the space of functions remain the same.
.transform_smooths <- c("linear", "smooth")

# The formula with both parts of every s()
# See `.smooth_basis()` for the two additive parts of a smooth.
#' @rdname design
#' @order 8
bt_expand_smooths <- function(formula) {
  if (!inherits(formula, "formula")) .design_stop("Supply a formula.")
  part <- function(name, node) as.call(list(as.name(name), node))
  visit <- function(node) {
    if (!is.call(node) || !is.symbol(node[[1L]])) return(node)
    name <- as.character(node[[1L]])
    if (name == "s") return(call("+", part("linear", node), part("smooth", node)))
    if (name %in% c("+", "(")) node[-1L] <- lapply(as.list(node)[-1L], visit)
    if (name == "-") node[[2L]] <- visit(node[[2L]])
    node
  }
  right <- length(formula)
  formula[[right]] <- visit(formula[[right]])
  formula
}

# The bound call of one part. 'visit' binds an argument, see .transform_bind().
# See `.smooth_basis()` for the fitted basis stored in each call.
.smooth_bind <- function(node, label, visit, evaluate, orthogonal, weights) {
  inner <- if (length(node) == 2L) node[[2L]]
  if (!is.call(inner) || !identical(inner[[1L]], quote(s))) .transform_stop(label, "Use ", node[[1L]], "() of s(), as in ", node[[1L]], "(s(x)).")
  if (!requireNamespace("mgcv", quietly = TRUE)) .transform_stop(label, "Install the package mgcv.")
  arguments <- as.list(inner)[-1L]
  named <- if (is.null(names(arguments))) rep(FALSE, length(arguments)) else nzchar(names(arguments))
  if (!all(names(arguments)[named] %in% c("k", "bs", "m")) || anyDuplicated(names(arguments)[named])) {
    .transform_stop(label, "Use only the arguments k, bs and m of s() besides its predictors.")
  }
  parts <- lapply(arguments, visit)
  rows <- vapply(parts, `[[`, NA, "rows")
  if (any(rows == named)) .transform_stop(label, "Use predictors and constant arguments k, bs and m in s().")
  predictors <- lapply(unname(parts[!named]), `[[`, "call")
  basis <- .smooth_basis(lapply(predictors, evaluate), lapply(parts[named], function(part) evaluate(part$call)), label, orthogonal, weights)
  part <- as.character(node[[1L]])
  if (!any(basis$penalized == (part == "smooth"))) {
    .transform_stop(label, "This s() has no ", if (part == "linear") "part without a penalty. Use smooth(s()) instead of s()." else "penalty.")
  }
  as.call(c(quote(smooth_part), list(basis), part, predictors))
}

.smooth_names <- function(count) paste0("x", seq_len(count))

# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Penalized and unpenalized spline coordinates
#'
#' `.smooth_bind()` stores one constrained spline basis per call for
#' `.smooth_part()` to evaluate at training or prediction rows.
#'
#' @section Model and estimand of a penalized smooth:
#' For a single penalty \eqn{S} and constrained spline basis \eqn{B},
#' write the fitted function as an unpenalized part plus a deviation.
#' The target is a representation of \eqn{B\theta} whose penalty
#' \eqn{\theta^\top S\theta} equals \eqn{u^\top u} on the deviation
#' coefficients. In declared mode the deviation is also orthogonal to the
#' constant and the unpenalized columns under the training frequencies.
#' In R mode keep the mixed-model columns of mgcv. With a ridge prior of
#' SD \eqn{\tau} the \eqn{r} penalized coefficients have density
#' \deqn{p(u\mid\tau)=(2\pi\tau^2)^{-r/2}\exp[-u^\top u/(2\tau^2)].}
#'
#' @section Derivation:
#' 1. `smoothCon()` absorbs the constraints and diagonalizes the penalty.
#'    In the coordinates supplied by `smooth2random()`, `.smooth_columns()`
#'    applies `rotation` and column `scale` to `PredictMat()`. Call their
#'    combined map \eqn{T}. Scaling positive penalty directions by their
#'    inverse square roots gives
#'    \deqn{T^\top S T=\mathrm{diag}(1[\mathrm{penalized}]),\qquad BT\gamma=L\alpha+Zu.}
#'    `penalized` selects \eqn{Z}. The other columns \eqn{L} span the null
#'    space in function values. An absent rotation or scale acts as identity.
#' 2. In declared mode put \eqn{A=[\mathbf1,L]} and
#'    \eqn{W=\mathrm{diag}(w_i)} with unit weights by default. `root` applies
#'    \eqn{W^{1/2}} to both matrices. QR least squares computes `projection`
#'    \eqn{P} from
#'    \deqn{P=\arg\min_H\|W^{1/2}(Z-AH)\|_F^2,\qquad A^\top W(Z-AP)=0.}
#' 3. Return \eqn{Z_*=Z-AP}. When the full unpenalized block is present,
#'    \eqn{Aa+Zu=A(a+Pu)+Z_*u}, so the penalty and span are preserved.
#'    For new rows use \eqn{Z_{\rm new}-A_{\rm new}P}. R mode uses \eqn{P=0}.
#'
#' @section What must not change:
#' Keep the penalty scale on the deviation. A separate prior on the
#' unpenalized coefficients need not be invariant to the shift \eqn{Pu}.
#' Do not recompute the projection from prediction rows.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-design-smooths.R` and `tests/testthat/test-maths-t2.R`.
#'
#' @param values Numeric training predictors.
#' @param settings Constant basis settings.
#' @param label Written term.
#' @param orthogonal Remove the training projection.
#' @param weights Optional row frequencies.
#' @return The constrained smooth, coordinate map, penalty flags and optional projection.
#' @noRd
.smooth_basis <- function(values, settings, label, orthogonal, weights) {
  if (!all(vapply(values, function(x) is.numeric(x) && is.null(dim(x)), NA))) .transform_stop(label, "s() needs numeric predictors.")
  names <- .smooth_names(length(values))
  built <- tryCatch({
    declared <- eval(as.call(c(quote(mgcv::s), lapply(names, as.name), settings)), baseenv())
    mgcv::smoothCon(declared, as.data.frame(stats::setNames(values, names)), absorb.cons = TRUE, diagonal.penalty = TRUE)
  }, error = function(e) .transform_stop(label, "mgcv reports: ", conditionMessage(e)))
  if (length(built) != 1L || length(built[[1L]]$S) != 1L) .transform_stop(label, "Only a basis with one penalty is available.")
  random <- mgcv::smooth2random(built[[1L]], "", type = 2L)
  basis <- list(smooth = built[[1L]], rotation = random$trans.U, scale = random$trans.D, penalized = random$pen.ind != 0)
  if (orthogonal) {
    X <- .smooth_columns(basis, values)
    root <- if (is.null(weights)) 1 else sqrt(weights)
    basis$projection <- qr.coef(qr(root * cbind(1, X[, !basis$penalized, drop = FALSE])), root * X[, basis$penalized, drop = FALSE])
  }
  basis
}

# See `.smooth_basis()` for the transformation of the prediction matrix.
.smooth_columns <- function(basis, values) {
  X <- mgcv::PredictMat(basis$smooth, as.data.frame(stats::setNames(values, .smooth_names(length(values)))))
  if (!is.null(basis$rotation)) X <- X %*% basis$rotation
  if (!is.null(basis$scale)) X <- sweep(X, 2L, basis$scale, "*")
  X
}

# See `.smooth_basis()` for selection and projection of the two parts.
.smooth_part <- function(basis, part, ...) {
  X <- .smooth_columns(basis, list(...))
  linear <- X[, !basis$penalized, drop = FALSE]
  X <- if (part == "linear") linear else X[, basis$penalized, drop = FALSE]
  if (part == "smooth" && !is.null(basis$projection)) X <- X - cbind(1, linear) %*% basis$projection
  matrix(X, nrow(X), dimnames = list(NULL, seq_len(ncol(X))))
}
