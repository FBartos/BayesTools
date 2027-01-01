# The posterior density of a point hypothesis from draws, and its ratio to the
# exact height of the prior.

# One reflection restores the lost kernel mass on a half-line. With two
# finite ends, some mass can still fall outside the interval.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Posterior height from continuous draws
#'
#' Estimates the log ordinate used by `bt_test()` and `bt_density_ratio()`.
#'
#' @section Model and estimand of the posterior ordinate:
#' For draws \eqn{x_i} from a continuous posterior on \eqn{[L,U]},
#' estimate \eqn{\log f(t\mid y)} at `at` using a Gaussian kernel or a
#' normal approximation.
#'
#' @section Derivation:
#' 1. For the normal approximation insert the sample mean and sample SD
#'    into the normal log density. For KDE take \eqn{h} from `bw.nrd0()`.
#' 2. Reflect once in each finite end. `images` contains each original and
#'    each reflection, counting coincidences. A reflected kernel has the
#'    same height as the original at the mirror point.
#'
#' \deqn{\widehat f(t)=\frac{1}{nh\sqrt{2\pi}}\sum_{z\in\mathrm{images}}\exp\left[-\frac{(t-z)^2}{2h^2}\right].}
#'
#' 3. `.kernel_log_density()` subtracts the largest exponent `top` before
#' summing and adds it back after taking logs.
#'
#' @section What must not change:
#' Divide by the original draw count. With two finite ends the first reflections alone can leave mass outside the interval.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-density-ratio.R`
#' * `tests/testthat/test-maths-hypotheses.R`
#'
#' @param x Continuous draws.
#' @param at Evaluation point.
#' @param method KDE or normal approximation.
#' @param bounds Support limits.
#' @return One estimated log density.
#' @name bt_draws_log_density
#' @noRd
NULL

#' @rdname bt_density_ratio
#' @order 2
bt_draws_log_density <- function(x, at, method = "KDE", bounds = c(-Inf, Inf)) {
  if (!is.numeric(x) || length(x) < 2L || any(!is.finite(x)) || !isTRUE(stats::sd(x) > 0)) {
    .ordinate_error("Supply finite draws that vary.")
  }
  if (!is.character(method) || length(method) != 1L || !method %in% c("KDE", "normal")) {
    .ordinate_error("Choose 'KDE' or 'normal' for the density method.")
  }
  if (!is.numeric(at) || length(at) != 1L || !is.finite(at)) .ordinate_error("Supply one finite null value.")
  if (!is.numeric(bounds) || length(bounds) != 2L || anyNA(bounds) || bounds[1L] >= bounds[2L]) .ordinate_error("Supply a lower and an upper bound.")
  if (at < bounds[1L] || at > bounds[2L]) .ordinate_error("The null value is outside the prior support.")
  if (method == "normal") return(stats::dnorm(at, mean(x), stats::sd(x), log = TRUE))
  .kernel_log_density(x, at, stats::bw.nrd0(x), bounds)
}

# See bt_draws_log_density() for the model and derivation.
.kernel_log_density <- function(x, at, bw, bounds) {
  images <- c(list(x), lapply(bounds[is.finite(bounds)], function(bound) 2 * bound - x))
  height <- -((at - unlist(images)) / bw)^2 / 2
  top <- max(height)
  top + log(sum(exp(height - top))) - log(length(x) * bw * sqrt(2 * pi))
}

# The interval around a point where a density is not zero, within a distance, for
# laws without declared ends, such as those of shares. The steps are no round
# numbers, because a density can be zero or missing at a single point.
# See bt_density_ratio() for the model and derivation.
.density_interval <- function(density, at, reach) {
  # A height that cannot be calculated, such as that next to zero, is not known to be zero.
  empty <- function(x) vapply(x, function(point) tryCatch(density(point) %in% 0, bt_ordinate_error = function(e) FALSE), NA)
  steps <- reach * (seq_len(8L) - 1 / pi) / 8
  vapply(c(-1, 1), function(side) {
    outside <- which(empty(at + side * steps))
    if (!length(outside)) return(side * Inf)
    outer <- steps[outside[1L]]
    inner <- if (outside[1L] > 1L) steps[outside[1L] - 1L] else 0
    for (i in seq_len(14L)) {
      middle <- (inner + outer) / 2
      if (empty(at + side * middle)) outer <- middle else inner <- middle
    }
    # The empty end keeps every draw.
    at + side * outer
  }, 0)
}

# The Savage-Dickey ratio in favor of the null, with the exact height of the
# prior. 'prior' is a declared prior or a function that returns its density.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Savage-Dickey evidence for a point null
#'
#' Compares a posterior estimate with the exact continuous prior height.
#'
#' @section Model and estimand of the null against the encompassing model:
#' Let \eqn{T} have continuous prior density contribution \eqn{f} and
#' posterior contribution \eqn{f_y} under the encompassing model. At an
#' atom-free point \eqn{t} with positive finite prior height, use the same
#' likelihood and nuisance prior conditional on \eqn{T=t} under the null.
#' The target is \eqn{BF_{01}=p(y\mid T=t)/p(y)}.
#'
#' @section Derivation:
#' 1. Integrate the likelihood over that conditional nuisance prior. Bayes'
#'    rule gives \eqn{f_y(t)=f(t)p(y\mid T=t)/p(y)}. Thus `height` is
#'    `prior(at)`, including any prior weight of the continuous part.
#'    A declared law must be atom-free. For atoms away from the null
#'    use a density callback and a posterior `continuous` mask.
#' 2. For KDE select the connected support around `at`. With only a density
#'    callback, `.density_interval()` probes eight distances on each side
#'    within four bandwidths and bisects the first observed zero crossing.
#'    This can miss gaps. Use the original bandwidth for searched bounds
#'    and recompute it on `inside` draws for known bounds. Pooling draws
#'    across an interior component boundary can smooth a jump and give
#'    a different height from the prior's one-sided component convention
#'    even when prior and posterior laws coincide.
#' 3. For \eqn{n} draws, \eqn{n_c} continuous and \eqn{n_I} of those inside,
#'    the posterior height estimate is
#'    \eqn{\widehat f_y(t)=\frac{n_c}{n}\frac{n_I}{n_c}\widehat f_{I}(t)}.
#'    `.kernel_log_density()` gives the last factor on the log scale. Warn
#'    if original kernel weights give \eqn{(\sum_i K_i)^2\le 10\sum_i K_i^2}.
#'    The normal option uses all continuous draws and refuses a nearby bound.
#' 4. Exponentiate the log height difference. The outer call supplies
#'    `mean(continuous)` when a mask is present.
#'
#' @section What must not change:
#' Keep prior and posterior in the same units. Smoothing the denominator changes the ratio. An atom at the null needs a mass comparison.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-density-ratio.R`
#' * `tests/testthat/test-maths-hypotheses.R`
#'
#' @param x Posterior draws.
#' @param at Null value.
#' @param prior Declared law or density function.
#' @param method Posterior estimator.
#' @param support Optional connected bounds.
#' @param continuous Optional continuous membership mask.
#' @return Estimated Bayes factor in favor of the null.
#' @name bt_density_ratio
#' @noRd
NULL

#' Density of posterior draws at a point
#'
#' `bt_draws_log_density()` estimates the log density of posterior
#' draws at a point. `bt_density_ratio()` divides the posterior density by the
#' prior density of the continuous part at a null value without an atom. This is the
#' Savage-Dickey Bayes factor in favor of the null against the full model if the null has the
#' likelihood of the full model at the null value and the conditional prior of the other
#' parameters given that value.
#' For an atom at the null compare its posterior and prior probabilities instead.
#'
#' @param x At least two finite, varying posterior draws of the tested quantity.
#' @param at The point, or the null value.
#' @param prior A prior from \code{\link{prior}}, or a vectorized function that returns the
#'   prior density. The density must be finite and positive at the null.
#'   It may be missing elsewhere where it can be infinite. For a prior
#'   with atoms supply a function for the continuous part.
#' @param method `"KDE"` is a kernel density estimate. `"normal"` uses a
#'   Normal approximation of the posterior, which does not hold at a bound of the prior.
#' @param bounds The ends of the support, at which the kernel is reflected.
#' @param support The ends of the part of the prior that contains the null, such as those of
#'   [bt_continuous_support()]. The kernel is reflected there, and only the draws
#'   between them are smoothed. By default, they are those of the declared prior, or the
#'   nearest places where the density of the function becomes zero. That search does not go
#'   beyond the window of the kernel and can miss a gap that is narrow relative to it.
#' @param continuous `TRUE` for the draws of the continuous part of a law with
#'   atoms, such as the draws that include a coefficient. Only these draws are
#'   smoothed. `prior` is then the density of the continuous part, which
#'   integrates to its probability.
#'
#' @details
#' The prior has its exact density at the null. Only the posterior is
#' estimated, and a kernel density estimate is too low at a peak or a cusp of the
#' posterior and too high where the density is almost zero. Prefer a likelihood-based density, such as that of
#' [bt_ordinate()], wherever the model has one.
#'
#' @returns `bt_draws_log_density()` returns one natural log density.
#' `bt_density_ratio()` returns a positive ratio on the original scale.
#' A continuous mask multiplies the estimate by the fraction of draws
#' retained. For KDE the estimate also includes the fraction of these
#' draws in the selected support interval. The normal approximation uses
#' all retained draws. A KDE with few draws near the null signals
#' `bt_ordinate_warning`.
#'
#' @seealso \code{\link{bt_ordinate}}, \code{\link{bt_reflect_kde}}
#'
#' @examples
#' set.seed(1)
#' draws <- rnorm(10000, 0.2, 0.3)
#' exp(bt_draws_log_density(draws, 0))
#' bt_density_ratio(draws, 0, prior("normal", list(0, 1)))
#' dnorm(0, 0.2, 0.3) / dnorm(0)
#' @rdname bt_density_ratio
#' @order 1
bt_density_ratio <- function(x, at, prior, method = "KDE", support = NULL, continuous = NULL) {
  if (!is.null(continuous)) {
    if (!is.logical(continuous) || length(continuous) != length(x) || anyNA(continuous)) {
      .ordinate_error("State for every draw whether it has a continuous law.")
    }
    return(mean(continuous) * bt_density_ratio(x[continuous], at, prior, method, support))
  }
  declared <- inherits(prior, "bt_law")
  if (declared) {
    if (prior$distribution == "point" || .has_atom(prior)) .ordinate_error("A prior with a point mass has no density.")
    law <- prior
    prior <- function(x) exp(bt_log_density(law, x))
  }
  if (!is.function(prior)) .ordinate_error("Supply a prior or a function that returns its density.")
  # This checks the draws, the null, the method and the support.
  posterior <- bt_draws_log_density(x, at, method, if (is.null(support)) c(-Inf, Inf) else support)
  height <- prior(at)
  if (!isTRUE(is.finite(height) && height > 0)) .ordinate_error("The prior needs a positive finite density at the null.")
  reach <- if (method == "normal") 1e-6 * stats::sd(x) else 4 * stats::bw.nrd0(x)
  searched <- is.null(support) && !declared
  if (is.null(support)) {
    support <- if (!declared) .density_interval(prior, at, reach) else
      .connected_support(do.call(rbind, lapply(bt_components(list(law)), function(case) unlist(case$laws[[1L]][c("lower", "upper")]))), at)
  }
  if (method == "normal") {
    if (any(abs(support - at) <= reach)) .ordinate_error("The normal approximation does not hold at a bound of the prior.")
  } else {
    # Draws of another part of the prior do not count here, and do not widen the
    # kernel. An end that was searched for changes no bandwidth, so that the ratio
    # is continuous where the search ends.
    inside <- x >= support[1L] & x <= support[2L]
    if (sum(inside) < 2L) .ordinate_error("No posterior draws are in the part of the prior around the null.")
    bw <- stats::bw.nrd0(if (searched) x else x[inside])
    posterior <- .kernel_log_density(x[inside], at, bw, support) + log(mean(inside))
    kernel <- exp(-((x[inside] - at) / bw)^2 / 2)
    # No height is representable far from the draws.
    if (sum(kernel)^2 <= 10 * sum(kernel^2)) {
      warning(warningCondition("Few posterior draws lie near the null value, so that the density ratio is imprecise.",
                               class = "bt_ordinate_warning"))
    }
  }
  ratio <- exp(posterior - log(height))
  if (!is.finite(ratio) || ratio <= 0) .ordinate_error("The posterior needs a positive finite density at the null.")
  ratio
}
