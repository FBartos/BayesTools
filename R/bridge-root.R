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

.bridge_solve <- function(posterior, proposal, chain, method, maxiter) {
  n <- length(posterior)
  if (length(proposal) != n || length(chain) != n || !n ||
      any(!is.finite(posterior)) || anyNA(proposal) || any(proposal == Inf)) {
    .bridge_error("The posterior and proposal bridge scores are invalid or misaligned.")
  }
  if (!any(is.finite(proposal))) {
    return(list(logml = NA_real_, niter = 0L, converged = FALSE, root_converged = FALSE,
                overlap_adequate = FALSE, sampling_adequate = FALSE, usable_evidence = FALSE,
                residual = NA_real_, overlap = 0, overlap_count = 0,
                posterior_ess = NA_real_, mcse_logml = NA_real_,
                cv = NA_real_, percentage = NA_real_))
  }
  offset <- stats::median(posterior)
  posterior <- posterior - offset
  proposal <- proposal - offset
  limits <- range(posterior, proposal[is.finite(proposal)])
  margin <- log(n) + 2
  lo <- limits[1L] - margin
  hi <- limits[2L] + margin
  b <- 0
  iteration <- 0L
  repeat {
    left <- .bridge_balance(proposal - b)
    right <- .bridge_balance(b - posterior)
    residual <- left$log_mean - right$log_mean
    slope <- left$slope + right$slope
    root_converged <- abs(residual) <= 1e-10
    if (root_converged || iteration == maxiter) break
    if (residual > 0) lo <- b else hi <- b
    next_b <- b + residual / slope
    b <- if (is.finite(next_b) && next_b > lo && next_b < hi) next_b else lo / 2 + hi / 2
    iteration <- iteration + 1L
  }
  # For A = p / (p + q), the pooled expectation of 4 A(1 - A) is
  # the integral of 2pq/(p + q), with each summand in [0, 1].
  overlap <- 2 * (left$transition + right$transition)
  overlap_count <- n * overlap / 2
  overlap_adequate <- overlap_count >= 1 && slope > 0
  uncertainty <- .bridge_uncertainty(right$score, left$score, chain, slope)
  chain_ids <- unique(chain)
  chain_covered <- length(chain_ids) <= 1L ||
    all(vapply(chain_ids, function(cid) sum(right$score[chain == cid]) > 0, logical(1)))
  min_ess <- min(10, 0.25 * n)
  sampling_adequate <- isTRUE(overlap_adequate) &&
    is.finite(uncertainty$posterior_ess) && uncertainty$posterior_ess >= min_ess &&
    is.finite(uncertainty$error) && chain_covered
  usable_evidence <- isTRUE(root_converged && overlap_adequate && sampling_adequate)
  mcse <- if (root_converged && overlap_adequate) uncertainty$error else NA_real_
  cv <- if (method == "normal") mcse else NA_real_
  list(logml = if (overlap_adequate) offset + b else NA_real_, niter = iteration,
       converged = root_converged && overlap_adequate,
       root_converged = root_converged,
       overlap_adequate = overlap_adequate,
       sampling_adequate = sampling_adequate,
       usable_evidence = usable_evidence,
       residual = abs(residual),
       overlap = overlap, overlap_count = overlap_count, posterior_ess = uncertainty$posterior_ess,
       mcse_logml = mcse, cv = cv, percentage = 100 * cv)
}
