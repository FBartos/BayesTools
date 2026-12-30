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
  .kernel_log_density(x, at, stats::bw.nrd0(x), bounds)
}

.kernel_log_density <- function(x, at, bw, bounds) {
  images <- c(list(x), lapply(bounds[is.finite(bounds)], function(bound) 2 * bound - x))
  height <- -((at - unlist(images)) / bw)^2 / 2
  top <- max(height)
  top + log(sum(exp(height - top))) - log(length(x) * bw * sqrt(2 * pi))
}

# The interval around a point where a prior has a density, within a distance.
# A kernel must not pass its ends, whether they are bounds of the prior, of one
# of its components or of a share. The steps are no round numbers, because a
# density can be zero, or infinite and missing, at a single point.
.density_interval <- function(density, at, reach) {
  empty <- function(x) density(x) %in% 0
  steps <- reach * (seq_len(8L) - 1 / pi) / 8
  vapply(c(-1, 1), function(side) {
    outside <- which(empty(at + side * steps))
    if (!length(outside)) return(side * Inf)
    outer <- steps[outside[1L]]
    inner <- if (outside[1L] > 1L) steps[outside[1L] - 1L] else 0
    for (i in seq_len(25L)) {
      middle <- (inner + outer) / 2
      if (empty(at + side * middle)) outer <- middle else inner <- middle
    }
    at + side * inner
  }, 0)
}

# The Savage-Dickey ratio in favor of the null, with the exact height of the
# prior. 'prior' is a declared prior or a function that returns its density.
bt_density_ratio <- function(x, at, prior, method = "KDE", continuous = NULL) {
  if (!is.null(continuous)) {
    if (!is.logical(continuous) || length(continuous) != length(x) || anyNA(continuous)) {
      .ordinate_error("State for every draw whether it has a continuous law.")
    }
    return(mean(continuous) * bt_density_ratio(x[continuous], at, prior, method))
  }
  if (inherits(prior, "bt_law")) {
    if (prior$distribution == "point" || .has_atom(prior)) .ordinate_error("A prior with a point mass has no density.")
    law <- prior
    prior <- function(x) exp(bt_log_density(law, x))
  }
  if (!is.function(prior)) .ordinate_error("Supply a prior or a function that returns its density.")
  posterior <- bt_draws_log_density(x, at, method)
  height <- prior(at)
  if (!isTRUE(is.finite(height) && height > 0)) .ordinate_error("The prior needs a positive finite density at the null.")
  if (method == "normal") {
    if (any(prior(at + c(-1, 1) * 1e-6 * stats::sd(x)) %in% 0)) .ordinate_error("The normal approximation does not hold at a bound of the prior.")
  } else {
    bw <- stats::bw.nrd0(x)
    bounds <- .density_interval(prior, at, 4 * bw)
    inside <- x >= bounds[1L] & x <= bounds[2L]
    kernel <- exp(-((x - at) / bw)^2 / 2)
    # No height is representable far from the draws.
    if (sum(kernel)^2 <= 10 * sum(kernel^2)) {
      warning(warningCondition("Few posterior draws lie near the null value, so that the density ratio is imprecise.",
                               class = "bt_ordinate_warning"))
    }
    if (any(is.finite(bounds))) {
      if (!any(inside)) .ordinate_error("No posterior draws are in the part of the prior around the null.")
      posterior <- .kernel_log_density(x[inside], at, bw, bounds) + log(mean(inside))
    }
  }
  ratio <- exp(posterior - log(height))
  if (!is.finite(ratio) || ratio <= 0) .ordinate_error("The posterior needs a positive finite density at the null.")
  ratio
}
