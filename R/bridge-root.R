# On a whitened draw let ell be log(target / standard Normal).
# With equally many posterior and proposal draws the bridge identity
# balances mean logistic(ell_q - b) against mean logistic(b - ell_p),
# where b is the log normalizing constant. The log ratio of these
# means decreases monotonically. Its derivative never requires exp(b).
.bridge_balance <- function(x) {
  log_weight <- stats::plogis(x, log.p = TRUE)
  peak <- max(log_weight)
  if (!is.finite(peak)) .bridge_error("A bridge sum has no positive terms.")
  w <- exp(log_weight - peak)
  list(log_mean = peak + log(mean(w)), score = w / mean(w),
       transition = mean(stats::plogis(x) * stats::plogis(-x)),
       slope = sum(w * stats::plogis(-x)) / sum(w))
}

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
