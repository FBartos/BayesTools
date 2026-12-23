# Densities averaged over a Normal window, and the density ratio of a point
# hypothesis from posterior draws.

bt_smoothed_density <- function(prior, at, sd, nodes = 40L, breaks = NULL) {
  exp(.log_smoothed_density(prior, at, sd, nodes, breaks))
}

# A Gauss-Legendre rule on panels that resolve the window and a declared
# prior. The mass can lie between the two, or at a bound of the support, from
# where the window decays like an exponential function.
.log_smoothed_density <- function(prior, at, sd, nodes = 40L, breaks = NULL) {
  declared <- inherits(prior, "bt_law")
  if (!declared && !is.function(prior)) .ordinate_error("Supply a prior or a function that returns its density.")
  if (!is.numeric(at) || !length(at) || any(!is.finite(at)) || !is.numeric(sd) || !length(sd) %in% c(1L, length(at)) ||
      any(!is.finite(sd) | sd <= 0) || (length(breaks) && (!is.numeric(breaks) || any(!is.finite(breaks))))) {
    .ordinate_error("Supply finite points and breaks and positive SDs of the window.")
  }
  if (!.draw_integer(nodes, 1L)) .ordinate_error("Supply a positive number of quadrature nodes.")
  # Panels at a break have all nodes, the others a fifth of them.
  rules <- lapply(c(max(5L, as.integer(nodes) %/% 5L), nodes), bt_gl_rule)
  sd <- rep_len(sd, length(at))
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
      # A prior density can have an integrable pole at a break. The fourth
      # power removes it and leaves the smooth part easy to integrate.
      power <- if (side == 2L) 4 else 1
      right <- to %in% ends
      end <- ifelse(right, to, from)
      points <- end + ifelse(right, -1, 1) * outer(to - from, rule$x^power)
      c0 <- center[open]
      height <- matrix(density(as.vector(points)), nrow(points)) *
        exp(-(points - c0) * (points + c0 - 2 * at[open]) / (2 * sd[open]^2))
      height[points == end] <- 0   # points that round to a pole
      total[open] <- total[open] + (to - from) * drop(height %*% (rule$w * power * rule$x^(power - 1)))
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
    if (sum(height)^2 < 10 * sum(height^2)) {
      warning(warningCondition("Few posterior draws lie near the null value, so that the density ratio is imprecise.",
                               class = "bt_ordinate_warning"))
    }
  }
  ratio
}
