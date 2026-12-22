# Densities averaged over a Normal window, and the density ratio of a point
# hypothesis from posterior draws.

bt_smoothed_density <- function(prior, at, sd, nodes = 40L, breaks = NULL) {
  declared <- inherits(prior, "bt_law")
  if (!declared && !is.function(prior)) .ordinate_error("Supply a prior or a function that returns its density.")
  if (!is.numeric(at) || !length(at) || any(!is.finite(at)) || !is.numeric(sd) || !length(sd) %in% c(1L, length(at)) ||
      any(!is.finite(sd) | sd <= 0) || (length(breaks) && (!is.numeric(breaks) || any(!is.finite(breaks))))) {
    .ordinate_error("Supply finite points and breaks and positive SDs of the window.")
  }
  rule <- bt_gl_rule(nodes)
  sd <- rep_len(sd, length(at))
  value <- numeric(length(at))
  # Integrate over the narrower factor: the window, or the prior quantiles.
  narrow <- if (declared) sd <= diff(bt_quantile(prior, c(.25, .75))) / 2 else rep(TRUE, length(at))
  if (any(!narrow)) {
    points <- bt_quantile(prior, rule$x)
    kernel <- stats::dnorm(outer(at[!narrow], points, `-`) / sd[!narrow]) / sd[!narrow]
    value[!narrow] <- drop(kernel %*% rule$w)
  }
  if (any(narrow)) {
    density <- if (declared) function(x) exp(bt_log_density(prior, x)) else prior
    center <- at[narrow]
    width <- sd[narrow]
    ends <- sort(unique(c(if (declared) c(prior$lower, prior$upper) else c(-Inf, Inf), breaks)))
    total <- numeric(length(center))
    for (j in seq_len(length(ends) - 1L)) {
      from <- pmax(center - 8 * width, ends[j])
      to <- pmin(center + 8 * width, ends[j + 1L])
      open <- to > from
      if (!any(open)) next
      half <- (to - from)[open] / 2
      # A prior density can have an integrable pole at a break. The fourth
      # power removes it and leaves the smooth part easy to integrate.
      for (side in c(1, -1)) {
        end <- (if (side > 0) from else to)[open]
        power <- ifelse(end == ends[if (side > 0) j else j + 1L], 4, 1)
        t <- outer(power, rule$x, function(p, x) x^p)
        points <- end + side * half * t
        height <- matrix(density(as.vector(points)), nrow(points)) * stats::dnorm((points - center[open]) / width[open])
        height[points == end] <- 0   # points that round to a pole
        height <- height * power * outer(power - 1, rule$x, function(p, x) x^p)
        total[open] <- total[open] + half / width[open] * drop(height %*% rule$w)
      }
    }
    value[narrow] <- total
  }
  value
}

# The posterior draws inherit every cusp of the prior at the null. The KDE
# smooths it, so that the prior is averaged over the same window.
bt_density_ratio <- function(x, at, prior, method = "KDE", breaks = NULL, continuous = NULL) {
  if (!is.null(continuous)) {
    if (!is.logical(continuous) || length(continuous) != length(x) || anyNA(continuous)) {
      .ordinate_error("State for every draw whether it has a continuous law.")
    }
    return(mean(continuous) * bt_density_ratio(x[continuous], at, prior, method, breaks))
  }
  if (!is.numeric(x) || length(x) < 2L || any(!is.finite(x)) || !isTRUE(stats::sd(x) > 0)) {
    .ordinate_error("Supply finite draws that vary.")
  }
  if (!is.character(method) || length(method) != 1L || !method %in% c("KDE", "normal")) {
    .ordinate_error("Choose 'KDE' or 'normal' for the density method.")
  }
  if (!is.numeric(at) || length(at) != 1L || !is.finite(at)) .ordinate_error("Supply one finite null value.")
  outside <- if (inherits(prior, "bt_law")) at < prior$lower || at > prior$upper else !at %in% breaks && !isTRUE(prior(at) > 0)
  if (outside) .ordinate_error("The null value is outside the prior support.")
  if (method == "KDE") {
    window <- stats::bw.nrd0(x)
    ratio <- bt_reflect_kde(x, at, bw = window) / bt_smoothed_density(prior, at, window, breaks = breaks)
  } else {
    if (inherits(prior, "bt_law") && at %in% c(prior$lower, prior$upper)) {
      .ordinate_error("The normal approximation does not hold at a bound of the prior.")
    }
    height <- if (inherits(prior, "bt_law")) exp(bt_log_density(prior, at)) else prior(at)
    ratio <- stats::dnorm(at, mean(x), stats::sd(x)) / height
  }
  if (!is.finite(ratio) || ratio <= 0) .ordinate_error("The prior and the posterior need a positive finite density at the null.")
  if (method == "KDE") {
    height <- exp(-((x - at) / window)^2 / 2)
    if (sum(height)^2 < 10 * sum(height^2)) {
      warning(warningCondition("Few posterior draws lie near the null value, so that the density ratio is imprecise.",
                               class = "bt_ordinate_warning"))
    }
  }
  ratio
}
