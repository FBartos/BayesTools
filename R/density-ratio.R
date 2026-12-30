# The posterior density of a point hypothesis from draws, and its ratio to the
# exact height of the prior.

# The log density of the draws at a point. The kernel is reflected at the
# bounds, so that no mass is lost there.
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
  bw <- stats::bw.nrd0(x)
  images <- c(list(x), lapply(bounds[is.finite(bounds)], function(bound) 2 * bound - x))
  height <- -((at - unlist(images)) / bw)^2 / 2
  top <- max(height)
  top + log(sum(exp(height - top))) - log(length(x) * bw * sqrt(2 * pi))
}

# The Savage-Dickey ratio in favor of the null. 'prior' is a declared prior or
# its density at the null.
bt_density_ratio <- function(x, at, prior, method = "KDE", bounds = c(-Inf, Inf), continuous = NULL) {
  if (!is.null(continuous)) {
    if (!is.logical(continuous) || length(continuous) != length(x) || anyNA(continuous)) {
      .ordinate_error("State for every draw whether it has a continuous law.")
    }
    return(mean(continuous) * bt_density_ratio(x[continuous], at, prior, method, bounds))
  }
  declared <- inherits(prior, "bt_law")
  if (declared) bounds <- c(prior$lower, prior$upper)
  posterior <- bt_draws_log_density(x, at, method, bounds)
  if (method == "normal" && at %in% bounds) .ordinate_error("The normal approximation does not hold at a bound of the prior.")
  if (declared && (prior$distribution == "point" || .has_atom(prior))) .ordinate_error("A prior with a point mass has no density.")
  if (!declared && (!is.numeric(prior) || length(prior) != 1L)) .ordinate_error("Supply a prior or its density at the null value.")
  ratio <- exp(posterior - if (declared) bt_log_density(prior, at) else log(prior))
  if (!is.finite(ratio) || ratio <= 0) .ordinate_error("The prior and the posterior need a positive finite density at the null.")
  if (method == "KDE") {
    height <- exp(-((x - at) / stats::bw.nrd0(x))^2 / 2)
    # No height is representable far from the draws.
    if (sum(height)^2 <= 10 * sum(height^2)) {
      warning(warningCondition("Few posterior draws lie near the null value, so that the density ratio is imprecise.",
                               class = "bt_ordinate_warning"))
    }
  }
  ratio
}
