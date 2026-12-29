# Densities averaged over a Normal window, and the density ratio of a point
# hypothesis from posterior draws.

bt_smoothed_density <- function(prior, at, sd, nodes = 40L, breaks = NULL) {
  exp(.log_smoothed_density(prior, at, sd, nodes, breaks))
}

# A Gauss-Legendre rule on panels that resolve the window and a declared
# prior. The mass can lie between the two, or at a bound of the support, from
# where the window decays like an exponential function. A component of a
# mixture can be much narrower than the others and has panels of its own.
.log_smoothed_density <- function(prior, at, sd, nodes = 40L, breaks = NULL) {
  declared <- inherits(prior, "bt_law")
  if (!declared && !is.function(prior)) .ordinate_error("Supply a prior or a function that returns its density.")
  if (!is.numeric(at) || !length(at) || any(!is.finite(at)) || !is.numeric(sd) || !length(sd) %in% c(1L, length(at)) ||
      any(!is.finite(sd) | sd <= 0) || (length(breaks) && (!is.numeric(breaks) || any(!is.finite(breaks))))) {
    .ordinate_error("Supply finite points and breaks and positive SDs of the window.")
  }
  if (!.draw_integer(nodes, 1L)) .ordinate_error("Supply a positive number of quadrature nodes.")
  sd <- rep_len(sd, length(at))
  if (declared && (prior$distribution == "point" || .has_atom(prior))) .ordinate_error("A prior with a point mass has no density.")
  if (inherits(prior, "bt_mixture")) {
    return(Reduce(.law_logadd, Map(function(law, p) log(p) + .log_smoothed_density(law, at, sd, nodes, breaks),
                                   prior$laws, prior$probability)))
  }
  if (declared) {
    if (prior$distribution == "normal" && prior$lower == -Inf && prior$upper == Inf) {
      return(stats::dnorm(at, prior$parameters[[1L]], sqrt(prior$parameters[[2L]]^2 + sd^2), log = TRUE))
    }
    # Double precision has no small distances from one. The upper half of a Beta
    # prior with a pole there is the lower half of its reflection.
    if (prior$distribution == "beta" && prior$parameters[[2L]] < 1 && prior$upper == 1) {
      shapes <- unname(prior$parameters)
      cut <- max(prior$lower, .5)
      above <- .log_smoothed_density(prior("beta", rev(shapes), list(0, 1 - cut)), 1 - at, sd, nodes, 1 - breaks)
      if (cut == prior$lower) return(above)
      inside <- bt_law_probability(prior, cut)
      return(.law_logadd(log(inside$below) + .log_smoothed_density(prior("beta", shapes, list(prior$lower, cut)), at, sd, nodes, breaks),
                         log(inside$above) + above))
    }
    if (prior$distribution == "laplace") breaks <- c(breaks, prior$parameters[[1L]])
    breaks <- breaks[breaks > prior$lower & breaks < prior$upper]
  }
  # A function without a break in the window is smooth there, and rules with
  # three and five points usually agree.
  if (!declared && !any(abs(outer(at, breaks, "-")) < 8 * sd)) {
    points <- c(0, 1.3556261799742659, 2.8569700138728056, sqrt(3))
    points <- c(points, -points[-1L])
    height <- matrix(prior(as.vector(at + outer(sd, points))), length(at))
    five <- drop(height %*% c(8 / 15, rep(c(.22207592200561264, .011257411327720689, 0), 2L)))
    three <- drop(height %*% c(2 / 3, rep(c(0, 0, 1 / 6), 2L)))
    if (all(is.finite(five) & five > 0 & abs(three - five) <= 1e-3 * five)) return(log(five))
  }
  # Panels at a break have all nodes, the others a fifth of them. The rules
  # differ from those with half the nodes, which measure the error.
  rules <- lapply(c(max(2L, as.integer(nodes) %/% 5L), nodes), bt_gl_rule)
  density <- if (declared) function(x) exp(bt_log_density(prior, x)) else prior
  ends <- sort(unique(c(if (declared) c(prior$lower, prior$upper) else c(-Inf, Inf), breaks)))
  center <- pmin(pmax(at, ends[1L]), ends[length(ends)])
  width <- sd^2 / (sd + abs(at - center))
  steps <- if (declared) c(2, 5, 9, 15, 25) else c(2, 5, 8)
  window <- center + outer(width, c(-rev(steps), steps))
  ends <- ends[is.finite(ends)]
  fixed <- c(ends, ends[-1L] - diff(ends) / 2)
  if (declared) {
    tail <- c(1e-10, 1e-6, 1e-3, .02, .15)
    fixed <- c(fixed, bt_quantile(prior, c(tail, .5, 1 - tail)))
  }
  edges <- cbind(window, matrix(fixed, length(at), length(fixed), byrow = TRUE))
  edges <- if (declared) pmin(pmax(edges, prior$lower), prior$upper) else
    pmin(pmax(edges, window[, 1L]), window[, ncol(window)])
  edges <- matrix(edges[order(row(edges), edges)], length(at), byrow = TRUE)
  total <- numeric(length(at))
  for (j in seq_len(ncol(edges) - 1L)) {
    wide <- edges[, j + 1L] > edges[, j]
    touches <- edges[, j] %in% ends | edges[, j + 1L] %in% ends
    for (side in 1:2) {
      open <- which(wide & touches == (side == 2L))
      if (!length(open)) next
      rule <- rules[[side]]
      from <- edges[open, j]
      to <- edges[open, j + 1L]
      # A prior density can have an integrable pole at a break. In a panel that
      # touches it, the fourth power of the distance removes the pole. In a
      # panel that spans a large ratio of distances, a power of the distance is
      # an exponential function of its logarithm.
      size <- to - from
      end <- if (length(ends)) ends[max.col(-abs(outer((from + to) / 2, ends, "-")), ties.method = "first")] else from
      right <- to <= end
      near <- ifelse(right, end - to, from - end)
      if (side == 2L) {
        distance <- outer(size, rule$x^4)
        slope <- outer(size, 4 * rule$x^3)
      } else {
        distance <- near + outer(size, rule$x)
        slope <- matrix(size, length(open), length(rule$x))
        k <- which(near > 0 & size > near)
        span <- log1p(size[k] / near[k])
        distance[k, ] <- near[k] * exp(outer(span, rule$x))
        slope[k, ] <- distance[k, ] * span
      }
      points <- end + ifelse(right, -1, 1) * distance
      c0 <- center[open]
      height <- matrix(density(as.vector(points)), nrow(points)) *
        exp(-(points - c0) * (points + c0 - 2 * at[open]) / (2 * sd[open]^2)) * slope
      height[points == end] <- 0   # points that round to a pole
      total[open] <- total[open] + drop(height %*% rule$w)
    }
  }
  log(total) + stats::dnorm(center, at, sd, log = TRUE)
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
    # No height is representable far from the draws.
    if (sum(height)^2 <= 10 * sum(height^2)) {
      warning(warningCondition("Few posterior draws lie near the null value, so that the density ratio is imprecise.",
                               class = "bt_ordinate_warning"))
    }
  }
  ratio
}
