# On a whitened draw let ell be log(target / standard Normal).
# With equally many posterior and proposal draws the bridge identity
# balances mean logistic(ell_q - b) against mean logistic(b - ell_p),
# where b is the log normalizing constant. The log ratio of these
# means decreases monotonically. Its derivative never requires exp(b).
# See `solve_bridge_core()` for the model and derivation.
.bridge_balance <- function(x) {
  log_weight <- stats::plogis(x, log.p = TRUE)
  peak <- max(log_weight)
  if (!is.finite(peak)) .bridge_error("A bridge sum has no positive terms.")
  w <- exp(log_weight - peak)
  list(log_mean = peak + log(mean(w)), score = w / mean(w),
       transition = mean(stats::plogis(x) * stats::plogis(-x)),
       slope = sum(w * stats::plogis(-x)) / sum(w))
}

# See `solve_bridge_core()` for the model and derivation.
.bridge_uncertainty <- function(posterior, proposal, chain, slope) {
  n <- length(posterior)
  if (n < 2L || !is.finite(slope) || slope <= 0) {
    return(list(error = NA_real_, posterior_ess = NA_real_))
  }
  first <- bt_mean_mcse(posterior, chain)^2
  ess <- if (first == 0) n else min(n, stats::var(posterior) / first)
  second <- stats::var(proposal) / length(proposal)
  list(error = sqrt(first + second) / slope, posterior_ess = ess)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Report a bridge root and its relative error
#'
#' Passes held-out and proposal scores to `solve_bridge_core()` for one repetition.
#'
#' @section Model and estimand of relative evidence error:
#' For a model with marginal likelihood \eqn{Z=\int p(y\mid x)\pi(x)\,dx},
#' the normal bridge reports \eqn{\mathrm{SD}(\widehat Z)/Z} to first order,
#' conditional on the trained proposal.
#'
#' @section Derivation:
#' 1. The native solver returns `mcse_logml` for \eqn{\log\widehat Z}.
#'    Since \eqn{d\log Z/dZ=1/Z}, use this error as `cv` and multiply
#'    by 100 for `percentage`. Warp-III exposes only the log error of these three.
#' 2. `.bridge_balance()` expresses one logistic mean, normalized scores,
#'    mean transition and log slope in R. `.bridge_uncertainty()` combines
#'    the two normalized score variances as in `solve_bridge_core()` for
#'    samples of at least two rows each.
#'
#' @section What must not change:
#' A missing overlap gives no estimate. A failed sampling check can leave a
#' converged root that comparisons must reject.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-bridge-native.R`
#' * `tests/testthat/test-maths-t7.R`
#'
#' @param posterior,proposal Log density ratios on the two samples.
#' @param chain Chain of each posterior row.
#' @param method Normal or Warp-III.
#' @param maxiter Solver update budget.
#' @param post_covered Optional posterior proposal-support mask.
#' @return One estimate and its diagnostics, with `coverage_rate` the fraction covered.
#' @noRd
.bridge_solve <- function(posterior, proposal, chain, method, maxiter, post_covered = NULL) {
  n_post <- length(posterior)
  n_prop <- length(proposal)
  if (!n_post || !n_prop || length(chain) != n_post || anyNA(chain)) {
    .bridge_error("The posterior and proposal bridge scores are invalid or misaligned.")
  }
  if (is.null(post_covered)) {
    if (n_prop != n_post) {
      .bridge_error("The posterior and proposal bridge scores are invalid or misaligned.")
    }
    post_covered <- rep(TRUE, n_post)
  } else {
    if (!is.logical(post_covered) || length(post_covered) != n_post || anyNA(post_covered)) {
      .bridge_error("Invalid posterior coverage mask.")
    }
  }
  if (any(!is.finite(posterior[post_covered])) || anyNA(proposal) || any(proposal == Inf)) {
    .bridge_error("The posterior and proposal bridge scores are invalid or misaligned.")
  }
  if (!any(post_covered) || !any(is.finite(proposal))) {
    return(list(logml = NA_real_, niter = 0L, converged = FALSE, root_converged = FALSE,
                overlap_adequate = FALSE, sampling_adequate = FALSE, usable_evidence = FALSE,
                residual = NA_real_, overlap = 0, overlap_count = 0,
                posterior_ess = NA_real_, mcse_logml = NA_real_,
                coverage_rate = mean(post_covered),
                cv = NA_real_, percentage = NA_real_))
  }
  post_num <- as.numeric(posterior)
  post_num[!post_covered] <- 0
  chain_int <- as.integer(match(chain, unique(chain)))
  res <- tryCatch(
    .Call(C_bt_bridge_solve_cpp, post_num, as.logical(post_covered),
          as.numeric(proposal), chain_int, as.integer(maxiter), 1e-10),
    error = function(e) .bridge_error(conditionMessage(e))
  )
  cv <- if (identical(method, "normal")) res$mcse_logml else NA_real_
  list(logml = res$logml,
       niter = res$niter,
       converged = isTRUE(res$root_converged && res$overlap_adequate),
       root_converged = isTRUE(res$root_converged),
       overlap_adequate = isTRUE(res$overlap_adequate),
       sampling_adequate = isTRUE(res$sampling_adequate),
       usable_evidence = isTRUE(res$usable_evidence),
       residual = res$residual,
       overlap = res$overlap,
       overlap_count = res$overlap_count,
       posterior_ess = res$posterior_ess,
       mcse_logml = res$mcse_logml,
       coverage_rate = res$coverage_rate,
       cv = cv,
       percentage = 100 * cv)
}
