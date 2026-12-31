# Shared native density utilities exposed across BayesTools and domain packages.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Reflected Gaussian kernel on a grid
#'
#' Evaluates the kernel of `bt_draws_log_density()` in `reflect_kde()`.
#'
#' @section Model and estimand of bounded kernel heights:
#' Estimate a continuous density on \eqn{[L,U]} from \eqn{n} draws
#' with bandwidth \eqn{h} (`bw`, default `bw.nrd0()`).
#'
#' @section Derivation:
#' 1. Let \eqn{\varphi} be the standard normal density and \eqn{B} the
#'    finite ends. Reflecting across \eqn{b} sends \eqn{x_i} to \eqn{2b-x_i}
#'    with unit absolute derivative. Thus for each `eval_x` in support use
#'
#' \deqn{\widehat f(t)=\frac{1}{nh}\sum_i\left[\varphi((t-x_i)/h)+\sum_{b\in B}\varphi((t-2b+x_i)/h)\right].}
#'
#' 2. Set the result to zero off support. One reflection recovers all
#'    mass on a half-line. With two finite ends the integral can fall short of one.
#'
#' @section What must not change:
#' Retain the original sample size and only the first image at each end.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-density-ratio.R`
#' * `tests/testthat/test-maths-hypotheses.R`
#'
#' @param x Draws.
#' @param eval_x Evaluation points.
#' @param bounds Support limits.
#' @param bw Optional bandwidth.
#' @return Estimated heights.
#' @name bt_reflect_kde
#' @noRd
NULL

#' Native bounded KDE and nested Beta-product density kernels
#'
#' Shared C++20 density kernels for bounded boundary-reflected Gaussian kernel density estimation and numerical log-density evaluation of independent Beta products.
#'
#' @param x Nonempty finite numeric vector. Automatic bandwidth needs at least two draws.
#' @param eval_x Numeric vector of points where the reflected KDE is evaluated.
#' @param bounds Length-two numeric vector giving the lower and upper support limits.
#' @param bw Optional positive finite Gaussian kernel bandwidth; defaults to `stats::bw.nrd0(x)` when `NULL`.
#' @param alpha,beta Matching vectors of strictly positive Beta shape parameters.
#' @param u Evaluation points for the product `U`, or for `S = -log(U)`
#'   when `log_scale = TRUE`. The log density is `-Inf` outside the open
#'   unit interval for `U` and outside the positive half-line for `S`.
#' @param rel_tol,abs_tol A positive and a nonnegative tolerance of the quadrature for multi-factor convolutions. The larger one limits the error relative to the integral.
#' @param log_scale Logical; if `TRUE`, evaluate the log density of `S = -log(U)` at `u` directly, preserving upper-tail precision near `U = 1`.
#'
#' @returns A numeric vector of KDE values or log densities at the requested evaluation points.
#' @rdname bt_reflect_kde
bt_reflect_kde <- function(x, eval_x, bounds = c(-Inf, Inf), bw = NULL) {
  if (!is.numeric(x) || !length(x) || any(!is.finite(x))) {
    .model_stop("Supply finite numeric draws for KDE evaluation.")
  }
  if (!is.numeric(eval_x) || anyNA(eval_x)) {
    .model_stop("Supply numeric evaluation points for KDE.")
  }
  if (!is.numeric(bounds) || length(bounds) != 2L || anyNA(bounds) || bounds[1L] >= bounds[2L]) {
    .model_stop("Supply ordered lower and upper support bounds.")
  }
  if (is.null(bw)) {
    if (length(x) < 2L) {
      .model_stop("Automatic KDE bandwidth requires at least two finite draws.")
    }
    bw <- stats::bw.nrd0(x)
  }
  if (!is.numeric(bw) || length(bw) != 1L || !is.finite(bw) || bw <= 0) {
    .model_stop("Supply a positive finite KDE bandwidth.")
  }
  .Call(C_bt_reflect_kde_cpp, as.numeric(x), as.numeric(bounds[1L]), as.numeric(bounds[2L]),
        as.numeric(bw), as.numeric(eval_x))
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Log densities of nested beta shares
#'
#' Calls `beta_product_log_pdf()` for independent allocation fractions.
#'
#' @section Model and estimand of a beta product:
#' For independent \eqn{X_j\sim\mathrm{Beta}(a_j,b_j)}, return the log
#' density of \eqn{U=\prod_j X_j} or of \eqn{S=-\log U}.
#'
#' @section Derivation:
#' 1. `beta_product_log_pdf()` convolves the densities of \eqn{-\log X_j}
#'    to obtain \eqn{f_S}. With `log_scale` true, `u` already contains
#'    values of \eqn{S}.
#' 2. Otherwise \eqn{|ds/du|=1/u} gives
#'    \eqn{\log f_U(u)=\log f_S(-\log u)-\log u}.
#'
#' @section What must not change:
#' Change the density and the argument together. Both modes return logs.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-astra-final-fixes.R`
#' * `tests/testthat/test-maths-hypotheses.R`
#'
#' @param alpha,beta Shape vectors.
#' @param u Points in the requested units.
#' @param rel_tol,abs_tol The larger tolerance multiplies the absolute
#'   scaled integral in the final error check.
#' @param log_scale Use the negative log product.
#' @return Log heights, with negative infinity outside the open support.
#' @name bt_beta_product_log_pdf
#' @noRd
NULL

#' @rdname bt_reflect_kde
bt_beta_product_log_pdf <- function(alpha, beta, u, rel_tol = 1e-10, abs_tol = 1e-14, log_scale = FALSE) {
  if (!is.numeric(alpha) || !is.numeric(beta) || !length(alpha) ||
      length(alpha) != length(beta) || any(!is.finite(alpha) | alpha <= 0) ||
      any(!is.finite(beta) | beta <= 0)) {
    .model_stop("Supply matching vectors of positive finite Beta shape parameters.")
  }
  if (!is.numeric(u) || anyNA(u)) {
    .model_stop("Supply numeric evaluation points.")
  }
  if (!is.numeric(rel_tol) || length(rel_tol) != 1L || !is.finite(rel_tol) || rel_tol <= 0 ||
      !is.numeric(abs_tol) || length(abs_tol) != 1L || !is.finite(abs_tol) || abs_tol < 0) {
    .model_stop("Supply positive finite numerical tolerances.")
  }
  if (!is.logical(log_scale) || length(log_scale) != 1L || is.na(log_scale)) {
    .model_stop("Use TRUE or FALSE for log_scale.")
  }
  .Call(C_bt_beta_product_log_pdf_cpp, as.numeric(alpha), as.numeric(beta),
        as.numeric(u), as.numeric(rel_tol), as.numeric(abs_tol), as.logical(log_scale))
}
