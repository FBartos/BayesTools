# Densities averaged over a Normal window, and the density ratio of a point
# hypothesis from posterior draws.

bt_smoothed_density <- function(prior, at, sd, nodes = 80L, breaks = NULL) {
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
      size <- pmin(center + 8 * width, ends[j + 1L]) - from
      open <- size > 0
      if (!any(open)) next
      points <- from[open] + outer(size[open], rule$x)
      height <- matrix(density(as.vector(points)), nrow(points)) * stats::dnorm((points - center[open]) / width[open])
      total[open] <- total[open] + size[open] / width[open] * drop(height %*% rule$w)
    }
    value[narrow] <- total
  }
  value
}

# The posterior draws inherit every cusp of the prior at the null. The KDE
# smooths it, so that the prior is averaged over the same window.
bt_density_ratio <- function(x, at, prior, method = "KDE", breaks = NULL, atom = NULL) {
  if (length(atom)) {
    # Smooth only the draws of the continuous part.
    if (!is.numeric(atom) || length(atom) != 1L || !is.finite(atom) || atom == at) .ordinate_error("Supply one atom away from the null.")
    open <- x != atom
    return(mean(open) * bt_density_ratio(x[open], at, prior, method, breaks))
  }
  if (!is.numeric(x) || length(x) < 2L || any(!is.finite(x)) || !isTRUE(stats::sd(x) > 0)) {
    .ordinate_error("Supply finite draws that vary.")
  }
  if (!is.character(method) || length(method) != 1L || !method %in% c("KDE", "normal")) {
    .ordinate_error("Choose 'KDE' or 'normal' for the density method.")
  }
  if (!is.numeric(at) || length(at) != 1L || !is.finite(at)) .ordinate_error("Supply one finite null value.")
  if (method == "KDE") {
    window <- stats::bw.nrd0(x)
    ratio <- bt_reflect_kde(x, at, bw = window) / bt_smoothed_density(prior, at, window, breaks = breaks)
  } else {
    height <- if (inherits(prior, "bt_law")) exp(bt_log_density(prior, at)) else prior(at)
    ratio <- stats::dnorm(at, mean(x), stats::sd(x)) / height
  }
  if (!is.finite(ratio) || ratio <= 0) .ordinate_error("The prior and the posterior need a positive finite density at the null.")
  ratio
}
