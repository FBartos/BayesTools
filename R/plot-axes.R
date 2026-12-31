# Numerical axis, range, transformation support, y-cap, and Cue-4 curve
# clipping primitives shared across BayesTools and domain packages.

.bt_plot_error <- function(message, class = "BayesTools_plot_error") {
  stop(errorCondition(message, class = unique(c(class, "BayesTools_plot_error", "bt_error")),
                      call = NULL))
}

.bt_format_ticks <- function(ticks) {
  if (!length(ticks)) return(character(0))
  fin_raw <- ticks[is.finite(ticks)]
  uniq_raw <- sort(unique(fin_raw))
  min_gap <- if (length(uniq_raw) >= 2L) min(diff(uniq_raw)) else NA_real_
  zero_tol <- if (is.finite(min_gap) && min_gap > 0) 1e-12 * min_gap else 1e-12 * max(1, max(abs(fin_raw), 0))
  cleaned <- ifelse(abs(ticks) < zero_tol, 0, ticks)
  fin <- cleaned[is.finite(cleaned)]
  uniq_fin <- sort(unique(fin))
  if (length(uniq_fin) >= 2L) min_gap <- min(diff(uniq_fin))

  fmt_one <- function(v, dig) {
    if (!is.finite(v)) return(as.character(v))
    if (v == 0) return("0")
    if (abs(v) >= 1e-4 && abs(v) < 1e6) {
      s <- formatC(v, digits = dig, format = "fg", flag = "#")
      s <- sub("0+$", "", s)
      s <- sub("\\.$", "", s)
      return(s)
    }
    format(v, trim = TRUE, digits = dig)
  }

  for (dig in 5L:15L) {
    out <- vapply(cleaned, fmt_one, character(1), dig = dig)
    if (length(uniq_fin) < 2L) return(out)
    out_u <- vapply(uniq_fin, fmt_one, character(1), dig = dig)
    if (!anyDuplicated(out_u)) {
      parsed <- suppressWarnings(as.numeric(out_u))
      if (!anyNA(parsed) && max(abs(parsed - uniq_fin)) <= 0.01 * min_gap + 1e-15 * max(1, max(abs(uniq_fin)))) {
        return(out)
      }
    }
  }
  vapply(cleaned, function(v) format(v, trim = TRUE, digits = 15L), character(1))
}

#' Declarative plotting core, range engine, and unified renderers
#'
#' Plain-data plotting specification (`bt_plot_spec`), range-enclosing pretty
#' axes (`bt_pretty_axes`), calibrated distribution range and two-regime y-cap
#' primitives, multi-trace composition (`combine_plots`), multi-panel
#' collections (`bt_plot_collection`), and unified Base R and \pkg{ggplot2}
#' renderers with floating enclosing axes (`theme_bayestools`).
#'
#' @param range Numeric length-two data range.
#' @param n Target tick count of at least two or positive integer palette size.
#'   The model palette always returns its four named colors.
#' @param support Numeric length-two mathematical support bounds.
#' @param include_zero Expand the requested range to include zero before applying support limits.
#' @param enclose With `TRUE` use enclosing ticks subject to `support`.
#'   With `FALSE` choose ticks within the requested limits and keep those limits.
#' @param transform Transformation name. Use `"identity"`, `"exp"`, `"log"`,
#'   `"sqrt"`, `"negate"`, `"tanh"` (also `"z_to_r"`), `"atanh"`
#'   (also `"r_to_z"`), `"d_to_r"`, `"r_to_d"`, `"d_to_logor"`,
#'   `"logor_to_d"`, `"d_to_or"`, `"inv_logit"` (also `"plogis"`)
#'   or `"logit"` (also `"qlogis"`).
#' @param q_fn Optional quantile function for the continuous component.
#'   It takes a probability vector and takes precedence over `draws`.
#' @param draws Optional numeric vector of posterior draws.
#' @param weights Optional nonnegative weights matching `draws`.
#' @param atoms Optional numeric vector of declared structural point-mass locations.
#' @param atom_mask Optional logical vector marking structural atom draws in `draws`.
#' @param coverage Target central coverage before half-IQR tail capping.
#' @param tail_iqr Positive half-IQR tail multiplier (default `4`). Use `Inf` to disable capping.
#' @param law A `bt_law` object.
#' @param curves Data frame with numeric columns `x`, `y`, and character `group`.
#' @param poles Optional data frame of declared density singularities (`x`, `side`, `kind`).
#' @param max_width_frac,max_excess_mass,tower_ratio,pole_headroom Limits on the
#'   fraction of the horizontal range and the area clipped per curve,
#'   minimum peak-to-cap ratio for a finite peak and multiplier for the
#'   height away from a declared pole.
#' @param y_cap `"auto"`, `FALSE`, or a positive numeric cap height.
#' @param x_limits Optional visible horizontal range.
#' @param central_x Optional named list with the 25% and 75% quantiles of each group. The default computes them from the curves.
#' @param y_floor The lower end of the vertical axis. `fade_frac` is a share of the height above it.
#' @param cap_height Numeric clipping height, or `NULL` for no clipping.
#' @param fade_frac Fraction of cap height rendered dotted near clipped exits.
#' @param kind For a plot use `"distribution"`, `"band"`, `"series"`,
#'   `"scatter"`, `"models"`, `"interval"` or `"custom"`. Palette families
#'   are `"categorical"`, `"continuous"` and `"model"`.
#' @param layers,axes,metadata,id,title,legend,clipping,layout Plain data
#'   describing the plot. Supply a list of layers and axes named `x`, `y`
#'   and optionally `y2`. For layout resolution `legend` is a logical
#'   override. For plot construction it is a list of legend settings.
#'   With fixed tick positions, `gap` in the axis `x` gives two positions
#'   between which the axis line is not drawn, for example before a tick
#'   labelled `"Inf"`. The labels `"Inf"` and `"-Inf"` show the infinity sign.
#' @param spec,x,data A `bt_plot_spec`, `bt_plot_collection`, or coercible object.
#' @param xlim,ylim,ylim2 Optional explicit horizontal, primary vertical, and secondary probability limits.
#' @param x_range Default x-window policy: `"union"` (default) or `"posterior"`.
#' @param labels Optional nonempty character label per plot being combined.
#' @param panels,ids Nonempty list of panels and optional distinct nonempty IDs.
#' @param base_size,base_family,legend_position Theme typography and legend placement.
#' @param plot_type Graphics backend: `"base"` or `"ggplot"`.
#' @param add Logical; overlay onto an active device or return ggplot layers.
#' @param main,xlab,ylab,ylab2,par_name Plot and axis titles.
#' @param col,lty,lwd,pch,bg,cex,cex.axis,cex.lab,cex.main,las,bty Graphical style overrides.
#' @param legend_title,legend_labels,dots_prior Legend and prior-layer style overrides.
#' @param theme Optional \pkg{ggplot2} theme replacing `theme_bayestools()`.
#' @param frame Axis frame style: `"floating"` (default), `"box"`, or `"none"`.
#' @param ... For `combine_plots()`, two or more objects coercible to plots
#'   of one kind, separately or in a list. Fixed horizontal tick positions,
#'   labels and axis gaps must agree. For rendering, supply named style options
#'   such as `alpha`, `colour`, `linetype`, `linewidth`, `shape`,
#'   `fill` and `size`. For the theme, additional theme elements.
#' @param i Panel indices or names in a plot collection.
#' @param object A BayesTools overlay to add to a plot.
#' @param plot The receiving ggplot.
#'
#' @details
#' Without weights, ranges use ordinary sample quantiles of finite draws.
#' With weights they use the inverse empirical CDF of draws with positive
#' finite weight. Marked atoms are taken out before computing the central
#' interval. Each tail is capped separately using its median-to-quartile
#' distance. The display then includes declared atoms. A mixture prior
#' spans its component windows. When `x_range = "posterior"` the posterior
#' and all spikes determine the distribution window if a posterior exists.
#'
#' @returns `bt_pretty_axes()` returns `ticks`, `limits` and `labels`.
#' `bt_transform_support()` returns `support` and `increasing`.
#' `bt_transform_poles()` gives `x`, `side` and `kind` on the display scale.
#' Range summaries contain `limits`, `continuous_limits`, `quantiles`,
#' `atoms`, `support`, `requested_coverage` and `tail_iqr`.
#' `bt_resolve_ycap()` reports `capped`, `cap_height`, `reason`,
#' `raw_ymax`, `omitted_mass` and `affected_groups`. Horizontal clipping
#' interpolates at the limits. `bt_clip_cue4()` returns visible segments
#' with `segment_id` and `cue` (`"solid"` or `"dotted"`).
#'
#' `bt_palette()` returns colors and `theme_bayestools()` a ggplot2 theme.
#' Construction, coercion, layout and combination return `bt_plot_spec`
#' objects. A `bt_plot_collection` is a named list with a title attribute.
#' Base drawing returns the rendered specification or list invisibly.
#' The ggplot backend returns a plot, an overlay when adding to an existing
#' plot, or a collection. `bt_device_state()` returns the saved base plot
#' state or `NULL` when the active device or its coordinates do not match.
#' Selecting panels preserves the collection and title for nonempty subsets.
#' Adding an overlay returns the updated plot.
#' @examples
#' bt_pretty_axes(c(0.13, 0.87), support = c(0, 1))
#' bt_distribution_range(draws = c(-1, 0, 1, 5), atom_mask = c(FALSE, TRUE, FALSE, FALSE))
#' a <- prior("normal", list(0, 1))
#' b <- prior("normal", list(0, 2))
#' panel <- combine_plots(a, b, labels = c("Unit SD", "Double SD"))
#' panel$axes$x$limits
#' @name bt_plot_core
#' @aliases bt_pretty_axes
#' @rdname bt_plot_core
#' @order 1
bt_pretty_axes <- function(range, n = 5L, support = c(-Inf, Inf), include_zero = FALSE, enclose = TRUE) {
  if (!is.numeric(range) || length(range) != 2L || any(!is.finite(range))) {
    .bt_plot_error("Supply two finite numeric range endpoints to bt_pretty_axes().",
                   "BayesTools_plot_input")
  }
  if (!is.numeric(support) || length(support) != 2L || anyNA(support) || support[1L] >= support[2L]) {
    .bt_plot_error("Supply ordered support bounds to bt_pretty_axes().",
                   "BayesTools_plot_input")
  }
  if (!is.numeric(n) || length(n) != 1L || !is.finite(n) || n < 2) {
    .bt_plot_error("Supply target tick count n >= 2.", "BayesTools_plot_input")
  }
  if (!is.logical(enclose) || length(enclose) != 1L || is.na(enclose)) {
    .bt_plot_error("Supply TRUE or FALSE for 'enclose'.", "BayesTools_plot_input")
  }
  lo <- min(range)
  hi <- max(range)
  if (isTRUE(include_zero)) {
    lo <- min(lo, 0)
    hi <- max(hi, 0)
  }
  if (isTRUE(enclose)) {
    lo <- max(lo, support[1L])
    hi <- min(hi, support[2L])
  }
  if (lo > hi) {
    tmp <- lo
    lo <- hi
    hi <- tmp
  }

  # Handle degenerate zero-span ranges cleanly within support
  span <- hi - lo
  if (span <= 1e-12 * max(1, abs(lo), abs(hi))) {
    if (isTRUE(enclose) && is.finite(support[1L]) && is.finite(support[2L])) {
      lo <- support[1L]
      hi <- support[2L]
    } else if (isTRUE(enclose)) {
      pad <- if (lo == 0) 1 else max(0.25 * abs(lo), 0.1)
      lo <- max(support[1L], lo - pad)
      hi <- min(support[2L], hi + pad)
      if (hi - lo <= 1e-12) {
        if (is.finite(support[1L])) hi <- lo + pad else lo <- hi - pad
      }
    } else {
      return(list(
        ticks = as.numeric(lo),
        limits = c(lo, hi),
        labels = .bt_format_ticks(lo)
      ))
    }
    span <- hi - lo
  }

  # Search nice steps {1, 2, 2.5, 5} * 10^k
  raw_step <- span / max(1, n - 1)
  mag <- floor(log10(raw_step))
  bases <- c(1, 2, 2.5, 5)
  candidates <- as.numeric(outer(bases, 10^(seq(mag - 2L, mag + 2L)), `*`))
  candidates <- sort(unique(candidates[is.finite(candidates) & candidates > 0]))

  best <- NULL
  best_score <- Inf
  tol_rel <- 1e-9

  if (!isTRUE(enclose)) {
    # Interior nice ticks strictly inside explicit [lo, hi], preserving exact limits
    for (step in candidates) {
      k_start <- ceiling((lo - tol_rel * step) / step)
      k_end <- floor((hi + tol_rel * step) / step)
      if (k_end < k_start || (k_end - k_start) > 50L) next
      ticks <- seq(k_start, k_end) * step
      ticks <- sort(unique(ifelse(abs(ticks) < 1e-12 * step, 0, ticks)))
      ticks <- ticks[ticks >= lo - tol_rel * max(1, span) & ticks <= hi + tol_rel * max(1, span)]
      m <- length(ticks)
      if (m < 2L || m > 12L) next

      cov <- (max(ticks) - min(ticks)) / max(span, 1e-12)
      uncovered <- max(0, 1 - cov)
      count_pen <- if (m >= 4L && m <= 7L) {
        0.25 * abs(m - n)
      } else if (m < 4L) {
        1.5 * (4L - m) + 0.5
      } else {
        0.6 * (m - 7L) + 0.5
      }
      norm_step <- step / (10^floor(log10(step)))
      base_pen <- if (abs(norm_step - 2.5) < 1e-6) 0.08 else 0
      score <- count_pen + 4.0 * uncovered + base_pen
      if (score < best_score) {
        best_score <- score
        best <- ticks
      }
    }
    if (is.null(best)) best <- unique(c(lo, hi))
    return(list(
      ticks = as.numeric(best),
      limits = c(lo, hi),
      labels = .bt_format_ticks(best)
    ))
  }

  for (step in candidates) {
    t_lo <- floor((lo + tol_rel * step) / step) * step
    t_hi <- ceiling((hi - tol_rel * step) / step) * step
    if (abs(t_lo) < 1e-12 * step) t_lo <- 0
    if (abs(t_hi) < 1e-12 * step) t_hi <- 0

    # Clamp to mathematical support when finite
    clamped_lo <- FALSE
    clamped_hi <- FALSE
    if (is.finite(support[1L]) && t_lo < support[1L] - tol_rel * step) {
      t_lo <- support[1L]
      clamped_lo <- TRUE
    }
    if (is.finite(support[2L]) && t_hi > support[2L] + tol_rel * step) {
      t_hi <- support[2L]
      clamped_hi <- TRUE
    }
    if (t_lo > lo + tol_rel * max(1, span) || t_hi < hi - tol_rel * max(1, span)) next
    if (t_hi <= t_lo) next

    # Build grid on step multiples inside [t_lo, t_hi]
    k_start <- ceiling((t_lo - tol_rel * step) / step)
    k_end <- floor((t_hi + tol_rel * step) / step)
    if (k_end - k_start > 50L) next
    ticks <- if (k_end >= k_start) seq(k_start, k_end) * step else numeric(0)
    if (clamped_lo && (!length(ticks) || ticks[1L] > t_lo + 1e-6 * step)) {
      # Drop tick too close to finite boundary to avoid overlapping labels
      if (length(ticks) && (ticks[1L] - t_lo) < 0.35 * step) ticks <- ticks[-1L]
      ticks <- c(t_lo, ticks)
    }
    if (clamped_hi && (!length(ticks) || ticks[length(ticks)] < t_hi - 1e-6 * step)) {
      if (length(ticks) && (t_hi - ticks[length(ticks)]) < 0.35 * step) ticks <- ticks[-length(ticks)]
      ticks <- c(ticks, t_hi)
    }
    ticks <- sort(unique(ifelse(abs(ticks) < 1e-12 * step, 0, ticks)))
    m <- length(ticks)
    if (m < 2L || m > 12L) next
    if (min(ticks) > lo + 1e-9 * max(1, span) || max(ticks) < hi - 1e-9 * max(1, span)) next
    if (is.finite(support[1L]) && min(ticks) < support[1L] - 1e-9 * max(1, span)) next
    if (is.finite(support[2L]) && max(ticks) > support[2L] + 1e-9 * max(1, span)) next

    overshoot <- ((max(ticks) - min(ticks)) - span) / max(span, 1e-12)
    count_pen <- if (m >= 4L && m <= 7L) {
      0.25 * abs(m - n)
    } else if (m < 4L) {
      1.5 * (4L - m) + 0.5
    } else {
      0.6 * (m - 7L) + 0.5
    }
    clamp_pen <- 0.4 * (clamped_lo + clamped_hi)
    score <- count_pen + 4.0 * overshoot + clamp_pen
    if (score < best_score) {
      best_score <- score
      best <- ticks
    }
  }

  if (is.null(best)) {
    best <- unique(c(lo, hi))
  }
  list(
    ticks = as.numeric(best),
    limits = range(best),
    labels = .bt_format_ticks(best)
  )
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Support and Jacobian of a display transformation
#'
#' Supplies transformed bounds to prior plots. `.bt_transform_eval()`
#' and `.bt_transform_inv()` evaluate the same map in either direction.
#'
#' @section Model and estimand of a transformed law:
#' For a monotone map \eqn{Y=g(X)} valid on the source support, the
#' target bounds are the ordered one-sided images of its endpoints.
#' A continuous density satisfies \eqn{f_Y(y)=f_X(x)J} with
#' \eqn{x=g^{-1}(y)} and \eqn{J=|dx/dy|}. A point keeps its mass.
#'
#' @section Derivation:
#' 1. Sort the two limiting images. Only `negate` reverses the order.
#'    Equality of masses in corresponding small intervals gives
#'    `jac` \eqn{=1/|g'(x)|}. Identity and negation have unit Jacobian.
#' 2. Exponentiation gives \eqn{J=1/y} and logarithm gives \eqn{J=x}.
#'    For square root \eqn{x=y^2} gives \eqn{J=2y} in the interior.
#'    For `tanh` (`z_to_r`) use \eqn{J=1/(1-y^2)} and for `atanh`
#'    (`r_to_z`) use \eqn{J=1-x^2}.
#' 3. For `inv_logit` (`plogis`), \eqn{y=1/(1+e^{-x})} gives
#'    \eqn{J=1/[y(1-y)]}. For `logit` (`qlogis`) use \eqn{J=x(1-x)}.
#' 4. For `d_to_r`, solving for the inverse with the sign preserved gives
#'    \deqn{r=d/\sqrt{d^2+4},\quad d=2r/\sqrt{1-r^2},\quad |dd/dr|=2/(1-r^2)^{3/2}=(d^2+4)^{3/2}/4.}
#'    `r_to_d` takes the reciprocal derivative. These are display conventions.
#' 5. For `d_to_logor`, \eqn{y=cx} with `c_or` \eqn{c=\pi/\sqrt3}
#'    gives \eqn{J=1/c}. `logor_to_d` uses \eqn{J=c}.
#'    `d_to_or` exponentiates that log odds ratio, so \eqn{J=1/(cy)}.
#'
#' @section What must not change:
#' Apply the absolute inverse derivative once. A limiting support image
#' does not make the transformation defined at an atom on an open boundary.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-plotting-core.R`, `maths/checks/scalar-laws.wl`, `tests/testthat/test-maths-laws.R`
#'
#' @param support Source endpoints.
#' @param transform Monotone display map.
#' @return Ordered bounds and the direction of the map.
#' @name bt_transform_support
#' @noRd
NULL

#' @rdname bt_plot_core
#' @order 2
bt_transform_support <- function(support, transform = "identity") {
  if (!is.numeric(support) || length(support) != 2L || anyNA(support)) {
    .bt_plot_error("Supply two support bounds.", "BayesTools_plot_input")
  }
  lo <- support[1L]
  hi <- support[2L]
  if (is.null(transform) || identical(tolower(transform), "identity")) {
    return(list(support = c(lo, hi), increasing = TRUE))
  }
  key <- tolower(as.character(transform)[1L])
  map_end <- function(fn, x, neg_inf, pos_inf) {
    if (is.infinite(x)) return(if (x < 0) neg_inf else pos_inf)
    fn(x)
  }
  res <- switch(key,
    exp = list(
      support = c(map_end(exp, lo, 0, Inf), map_end(exp, hi, 0, Inf)),
      increasing = TRUE
    ),
    log = list(
      support = c(if (lo <= 0) -Inf else log(lo), if (hi <= 0) -Inf else map_end(log, hi, -Inf, Inf)),
      increasing = TRUE
    ),
    tanh = , z_to_r = list(
      support = c(map_end(tanh, lo, -1, 1), map_end(tanh, hi, -1, 1)),
      increasing = TRUE
    ),
    atanh = , r_to_z = list(
      support = c(if (lo <= -1) -Inf else if (lo >= 1) Inf else atanh(lo),
                  if (hi >= 1) Inf else if (hi <= -1) -Inf else atanh(hi)),
      increasing = TRUE
    ),
    d_to_r = {
      f <- function(x) x / sqrt(x^2 + 4)
      list(support = c(map_end(f, lo, -1, 1), map_end(f, hi, -1, 1)), increasing = TRUE)
    },
    r_to_d = {
      f <- function(x) 2 * x / sqrt(pmax(0, 1 - x^2))
      list(support = c(if (lo <= -1) -Inf else if (lo >= 1) Inf else f(lo),
                       if (hi >= 1) Inf else if (hi <= -1) -Inf else f(hi)), increasing = TRUE)
    },
    d_to_logor = {
      c0 <- pi / sqrt(3)
      list(support = c(lo * c0, hi * c0), increasing = TRUE)
    },
    logor_to_d = {
      c0 <- sqrt(3) / pi
      list(support = c(lo * c0, hi * c0), increasing = TRUE)
    },
    d_to_or = {
      c0 <- pi / sqrt(3)
      list(support = c(map_end(function(d) exp(d * c0), lo, 0, Inf),
                       map_end(function(d) exp(d * c0), hi, 0, Inf)), increasing = TRUE)
    },
    inv_logit = , plogis = list(
      support = c(map_end(stats::plogis, lo, 0, 1), map_end(stats::plogis, hi, 0, 1)),
      increasing = TRUE
    ),
    logit = , qlogis = list(
      support = c(if (lo <= 0) -Inf else if (lo >= 1) Inf else stats::qlogis(lo),
                  if (hi >= 1) Inf else if (hi <= 0) -Inf else stats::qlogis(hi)),
      increasing = TRUE
    ),
    sqrt = list(
      support = c(if (lo <= 0) 0 else sqrt(lo), if (hi <= 0) 0 else sqrt(hi)),
      increasing = TRUE
    ),
    negate = list(
      support = c(-hi, -lo),
      increasing = FALSE
    ),
    list(support = c(-Inf, Inf), increasing = TRUE)
  )
  res$support <- sort(res$support)
  res
}

.bt_validate_range_controls <- function(coverage = 0.999, tail_iqr = 4) {
  if (!is.numeric(coverage) || length(coverage) != 1L || !is.finite(coverage) ||
      coverage <= 0 || coverage >= 1) {
    .bt_plot_error("Supply coverage strictly between 0 and 1.", "BayesTools_plot_input")
  }
  if (!is.numeric(tail_iqr) || length(tail_iqr) != 1L || is.na(tail_iqr) || tail_iqr <= 0) {
    .bt_plot_error("Supply a positive numeric tail_iqr (or Inf to disable IQR capping).",
                   "BayesTools_plot_input")
  }
  invisible(TRUE)
}

# Forward monotone transform and |dx/dy| = 1 / |g'(x)| for analytic density Jacobian
# See `bt_transform_support()` for the model and derivation.
.bt_transform_eval <- function(x, transform = "identity") {
  if (is.null(transform) || identical(tolower(as.character(transform)[1L]), "identity")) {
    return(list(y = as.numeric(x), jac = rep(1, length(x)), name = "identity"))
  }
  if (!is.character(transform) || length(transform) != 1L || is.na(transform) || !nzchar(transform)) {
    .bt_plot_error("Supply a single transform name.", "BayesTools_plot_input")
  }
  key <- tolower(transform)
  c_or <- pi / sqrt(3)
  res <- switch(key,
    exp = list(y = exp(x), jac = exp(-x)),
    log = list(y = ifelse(x > 0, log(x), NA_real_), jac = ifelse(x > 0, x, NA_real_)),
    tanh = , z_to_r = {
      th <- tanh(x)
      d <- pmax(1 - th^2, .Machine$double.xmin)
      list(y = th, jac = 1 / d)
    },
    atanh = , r_to_z = list(
      y = ifelse(abs(x) < 1, atanh(x), NA_real_),
      jac = ifelse(abs(x) < 1, 1 - x^2, NA_real_)
    ),
    d_to_r = list(
      y = x / sqrt(x^2 + 4),
      jac = (x^2 + 4)^1.5 / 4
    ),
    r_to_d = list(
      y = ifelse(abs(x) < 1, 2 * x / sqrt(pmax(0, 1 - x^2)), NA_real_),
      jac = ifelse(abs(x) < 1, (1 - x^2)^1.5 / 2, NA_real_)
    ),
    d_to_logor = list(y = x * c_or, jac = rep(1 / c_or, length(x))),
    logor_to_d = list(y = x / c_or, jac = rep(c_or, length(x))),
    d_to_or = list(y = exp(x * c_or), jac = exp(-x * c_or) / c_or),
    inv_logit = , plogis = {
      p <- stats::plogis(x)
      list(y = p, jac = 1 / pmax(p * (1 - p), .Machine$double.xmin))
    },
    logit = , qlogis = list(
      y = ifelse(x > 0 & x < 1, stats::qlogis(x), NA_real_),
      jac = ifelse(x > 0 & x < 1, x * (1 - x), NA_real_)
    ),
    sqrt = list(
      y = ifelse(x >= 0, sqrt(x), NA_real_),
      jac = ifelse(x > 0, 2 * sqrt(x), NA_real_)
    ),
    negate = list(y = -x, jac = rep(1, length(x))),
    .bt_plot_error(paste0("Unsupported transform '", transform, "'."), "BayesTools_plot_input")
  )
  res$name <- key
  res
}

# Inverse monotone transform x = g^{-1}(y) and |dx/dy| for target-scale density evaluation
# See `bt_transform_support()` for the model and derivation.
.bt_transform_inv <- function(y, transform = "identity") {
  if (is.null(transform) || identical(tolower(as.character(transform)[1L]), "identity")) {
    return(list(x = as.numeric(y), jac = rep(1, length(y)), name = "identity"))
  }
  key <- tolower(as.character(transform)[1L])
  c_or <- pi / sqrt(3)
  res <- switch(key,
    exp = list(
      x = ifelse(y > 0, log(y), NA_real_),
      jac = ifelse(y > 0, 1 / y, NA_real_)
    ),
    log = {
      ex <- exp(y)
      list(x = ex, jac = ex)
    },
    tanh = , z_to_r = {
      ok <- is.finite(y) & abs(y) < 1
      d <- pmax(1 - y^2, .Machine$double.xmin)
      list(x = ifelse(ok, atanh(ifelse(ok, y, 0)), NA_real_),
           jac = ifelse(ok, 1 / d, NA_real_))
    },
    atanh = , r_to_z = {
      th <- tanh(y)
      list(x = th, jac = pmax(1 - th^2, 0))
    },
    d_to_r = {
      ok <- is.finite(y) & abs(y) < 1
      d <- pmax(1 - y^2, .Machine$double.xmin)
      list(x = ifelse(ok, 2 * y / sqrt(d), NA_real_),
           jac = ifelse(ok, 2 / (d^1.5), NA_real_))
    },
    r_to_d = {
      q <- y^2 + 4
      list(x = y / sqrt(q), jac = 4 / (q^1.5))
    },
    d_to_logor = list(x = y / c_or, jac = rep(1 / c_or, length(y))),
    logor_to_d = list(x = y * c_or, jac = rep(c_or, length(y))),
    d_to_or = list(
      x = ifelse(y > 0, log(y) / c_or, NA_real_),
      jac = ifelse(y > 0, 1 / (c_or * y), NA_real_)
    ),
    inv_logit = , plogis = {
      ok <- is.finite(y) & y > 0 & y < 1
      list(x = ifelse(ok, stats::qlogis(ifelse(ok, y, 0.5)), NA_real_),
           jac = ifelse(ok, 1 / pmax(y * (1 - y), .Machine$double.xmin), NA_real_))
    },
    logit = , qlogis = {
      p <- stats::plogis(y)
      list(x = p, jac = p * (1 - p))
    },
    sqrt = list(
      x = ifelse(y >= 0, y^2, NA_real_),
      jac = ifelse(y >= 0, 2 * y, NA_real_)
    ),
    negate = list(x = -y, jac = rep(1, length(y))),
    .bt_plot_error(paste0("Unsupported transform '", transform, "'."), "BayesTools_plot_input")
  )
  res$name <- key
  res
}

# Clip polyline(s) strictly to x_limits = c(x_lo, x_hi) with exact boundary interpolation
# so curves never extend into axis padding margins outside the floating axis ticks.
.bt_clip_curve_x <- function(df, x_limits) {
  if (is.null(df) || !nrow(df) || is.null(x_limits) || length(x_limits) != 2L ||
      any(!is.finite(x_limits))) {
    return(df)
  }
  x_lo <- min(x_limits)
  x_hi <- max(x_limits)
  if (x_hi <= x_lo) return(df)
  tol_lo <- 1e-12 * max(1, abs(x_lo))
  tol_hi <- 1e-12 * max(1, abs(x_hi))
  has_grp <- "group" %in% names(df)
  groups <- if (has_grp) unique(df$group) else "__all__"
  extra_cols <- setdiff(names(df), c("x", "y", "group"))

  clip_run <- function(xs, ys) {
    n <- length(xs)
    if (n == 0L) return(list(x = numeric(0), y = numeric(0)))
    if (n == 1L) {
      if (is.finite(xs[1L]) && xs[1L] >= x_lo - tol_lo && xs[1L] <= x_hi + tol_hi) {
        return(list(x = min(max(xs[1L], x_lo), x_hi), y = ys[1L]))
      }
      return(list(x = numeric(0), y = numeric(0)))
    }
    out_x <- numeric(0)
    out_y <- numeric(0)
    need_sep <- FALSE
    append_pt <- function(px, py) {
      m <- length(out_x)
      local_tol <- 1e-12 * max(1e-300, abs(px), if (m > 0L && is.finite(out_x[m])) abs(out_x[m]) else 0)
      if (m > 0L && !is.na(out_x[m]) && abs(out_x[m] - px) <= local_tol &&
          ((is.na(out_y[m]) && is.na(py)) ||
           (is.finite(out_y[m]) && is.finite(py) && abs(out_y[m] - py) <= 1e-12 * max(1, abs(py))) ||
           (is.infinite(out_y[m]) && is.infinite(py) && sign(out_y[m]) == sign(py)))) {
        return()
      }
      out_x <<- c(out_x, px)
      out_y <<- c(out_y, py)
    }
    interp_y <- function(y0, y1, t) {
      if (t <= 0) return(y0)
      if (t >= 1) return(y1)
      if (is.finite(y0) && is.finite(y1)) return(y0 + t * (y1 - y0))
      if (is.finite(y0)) y0 else y1
    }
    for (i in seq_len(n - 1L)) {
      x0 <- xs[i]; x1 <- xs[i + 1L]
      y0 <- ys[i]; y1 <- ys[i + 1L]
      if (!is.finite(x0) || !is.finite(x1)) {
        if (length(out_x) && !is.na(out_x[length(out_x)])) need_sep <- TRUE
        next
      }
      if ((x0 < x_lo - tol_lo && x1 < x_lo - tol_lo) || (x0 > x_hi + tol_hi && x1 > x_hi + tol_hi)) {
        if (length(out_x) && !is.na(out_x[length(out_x)])) need_sep <- TRUE
        next
      }
      dx <- x1 - x0
      local_dx_tol <- 1e-12 * max(1e-300, abs(x0), abs(x1))
      if (abs(dx) <= local_dx_tol) {
        if (x0 >= x_lo - tol_lo && x0 <= x_hi + tol_hi) {
          xc <- min(max(x0, x_lo), x_hi)
          if (need_sep) { out_x <- c(out_x, NA_real_); out_y <- c(out_y, NA_real_); need_sep <- FALSE }
          append_pt(xc, y0)
          append_pt(xc, y1)
        }
        next
      }
      t_a <- (x_lo - x0) / dx
      t_b <- (x_hi - x0) / dx
      t0 <- max(0, min(t_a, t_b))
      t1 <- min(1, max(t_a, t_b))
      if (t0 > t1 + 1e-12) {
        if (length(out_x) && !is.na(out_x[length(out_x)])) need_sep <- TRUE
        next
      }
      t0 <- min(max(t0, 0), 1)
      t1 <- min(max(t1, 0), 1)
      xa <- min(max(x0 + t0 * dx, x_lo), x_hi)
      xb <- min(max(x0 + t1 * dx, x_lo), x_hi)
      ya <- interp_y(y0, y1, t0)
      yb <- interp_y(y0, y1, t1)
      if (need_sep) { out_x <- c(out_x, NA_real_); out_y <- c(out_y, NA_real_); need_sep <- FALSE }
      append_pt(xa, ya)
      append_pt(xb, yb)
      if (t1 < 1 - 1e-12) need_sep <- TRUE
    }
    list(x = out_x, y = out_y)
  }

  parts <- lapply(groups, function(g) {
    sub <- if (has_grp) df[df$group == g, , drop = FALSE] else df
    na_pos <- which(is.na(sub$x) | is.na(sub$y))
    starts <- c(1L, na_pos + 1L)
    ends <- c(na_pos - 1L, nrow(sub))
    gx <- numeric(0); gy <- numeric(0)
    for (k in seq_along(starts)) {
      if (starts[k] > ends[k]) next
      idx <- seq.int(starts[k], ends[k])
      cr <- clip_run(as.numeric(sub$x[idx]), as.numeric(sub$y[idx]))
      if (!length(cr$x)) next
      if (length(gx)) { gx <- c(gx, NA_real_); gy <- c(gy, NA_real_) }
      gx <- c(gx, cr$x); gy <- c(gy, cr$y)
    }
    if (!length(gx)) return(NULL)
    res <- data.frame(x = gx, y = gy, stringsAsFactors = FALSE)
    if (has_grp) res$group <- g
    for (col_nm in extra_cols) res[[col_nm]] <- sub[[col_nm]][1L]
    res[names(df)]
  })
  parts <- Filter(Negate(is.null), parts)
  if (!length(parts)) return(df[0L, , drop = FALSE])
  out <- do.call(rbind, parts)
  rownames(out) <- NULL
  out
}

# Estimate quantiles directly from an evaluated density curve via trapezoidal CDF
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Approximate quartiles of a displayed curve
#'
#' Locates the central part of a trace for `bt_resolve_ycap()`.
#'
#' @section Model and estimand of a quantile from grid ordinates:
#' Approximate a quantile of the normalized displayed curve. Interpolation
#' is Not stated in the help. The implementation spreads each trapezoid's
#' mass uniformly across its interval.
#'
#' @section Derivation:
#' 1. Keep finite pairs with \eqn{y\ge0} and sort by \eqn{x}. Each segment gives
#'    `area` \eqn{A_i=(x_{i+1}-x_i)(y_i+y_{i+1})/2}.
#' 2. Divide cumulative areas by `total`. In the first crossing interval
#'    interpolate the tabulated CDF linearly between `c0` and `c1`,
#'    giving \eqn{x_i+(x_{i+1}-x_i)(p-c_0)/(c_1-c_0)}.
#'
#' @section What must not change:
#' Interpolate cumulative area. Integrating a sloping density within
#' the crossing interval gives a different quantile.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-plotting-core.R`, `tests/testthat/test-maths-laws-identities.R`
#'
#' @param df Curve coordinates.
#' @param probs Requested levels.
#' @return Approximate quantiles or `NULL`.
#' @noRd
.bt_curve_quantiles <- function(df, probs) {
  if (is.null(df) || !nrow(df) || !"x" %in% names(df) || !"y" %in% names(df)) return(NULL)
  ok <- is.finite(df$x) & is.finite(df$y) & df$y >= 0
  if (sum(ok) < 2L) return(NULL)
  x <- as.numeric(df$x[ok])
  y <- as.numeric(df$y[ok])
  ord <- order(x)
  x <- x[ord]
  y <- y[ord]
  dx <- diff(x)
  area <- 0.5 * (y[-1L] + y[-length(y)]) * dx
  total <- sum(area)
  if (!is.finite(total) || total <= 0) return(NULL)
  cdf <- c(0, cumsum(area) / total)
  vapply(probs, function(p) {
    if (p <= 0) return(x[1L])
    if (p >= 1) return(x[length(x)])
    idx <- which(cdf >= p)[1L]
    if (is.na(idx) || idx <= 1L) return(x[1L])
    c0 <- cdf[idx - 1L]
    c1 <- cdf[idx]
    if (c1 <= c0) return(x[idx])
    x[idx - 1L] + (p - c0) / (c1 - c0) * (x[idx] - x[idx - 1L])
  }, numeric(1))
}

# See `bt_distribution_range()` for the model and derivation.
.bt_weighted_quantiles <- function(x, probs, weights = NULL) {
  if (!length(x)) return(rep(NA_real_, length(probs)))
  if (is.null(weights)) {
    return(as.numeric(stats::quantile(x, probs = probs, names = FALSE, type = 7L)))
  }
  ok <- is.finite(x) & is.finite(weights) & weights > 0
  x <- x[ok]
  w <- weights[ok]
  if (!length(x)) return(rep(NA_real_, length(probs)))
  ord <- order(x)
  x <- x[ord]
  w <- w[ord]
  cw <- cumsum(w) / sum(w)
  vapply(probs, function(p) {
    if (p <= cw[1L]) return(x[1L])
    if (p >= cw[length(cw)]) return(x[length(x)])
    idx <- which(cw >= p)[1L]
    x[idx]
  }, numeric(1))
}

# See `bt_distribution_range()` for the model and derivation.
.bt_half_iqr_window <- function(q5, support = c(-Inf, Inf), tail_iqr = 4) {
  # q5 = c(q_lo, q25, q50, q75, q_hi); outer quantiles may be nonfinite when
  # transformed extreme tails overflow while central quartiles remain finite.
  q_lo <- if (is.na(q5[1L])) -Inf else q5[1L]
  q25 <- q5[2L]
  q50 <- q5[3L]
  q75 <- q5[4L]
  q_hi <- if (is.na(q5[5L])) Inf else q5[5L]

  # Handle zero one-sided half-IQR explicitly (ties / boundary concentration)
  left_iqr <- q50 - q25
  right_iqr <- q75 - q50
  lo <- if (is.finite(left_iqr) && left_iqr > 0 && is.finite(tail_iqr)) {
    max(q_lo, q50 - tail_iqr * left_iqr)
  } else if (is.finite(q_lo)) {
    q_lo
  } else {
    q25
  }
  hi <- if (is.finite(right_iqr) && right_iqr > 0 && is.finite(tail_iqr)) {
    min(q_hi, q50 + tail_iqr * right_iqr)
  } else if (is.finite(q_hi)) {
    q_hi
  } else {
    q75
  }
  lo <- max(support[1L], lo)
  hi <- min(support[2L], hi)

  # Snap tiny gaps to a finite mathematical support boundary (e.g., Exp(1) -> 0)
  span <- hi - lo
  if (is.finite(span) && span > 0) {
    if (is.finite(support[1L]) && lo > support[1L] && (lo - support[1L]) <= 0.02 * (hi - support[1L])) {
      lo <- support[1L]
    }
    if (is.finite(support[2L]) && hi < support[2L] && (support[2L] - hi) <= 0.02 * (support[2L] - lo)) {
      hi <- support[2L]
    }
  }
  c(lo, hi)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Quantiles for a display window
#'
#' Provides central windows to `bt_law_range()` and posterior plots.
#'
#' @section Model and estimand of central coverage before tail capping:
#' For coverage \eqn{c} let \eqn{\alpha=(1-c)/2}. Compute the continuous
#' quantiles at \eqn{\alpha,1/4,1/2,3/4,1-\alpha}. Include the declared
#' atoms separately. Explicit weights use the empirical inverse, even for equal weights.
#' Unweighted draws use type 7.
#'
#' @section Derivation:
#' 1. `q_fn` supplies the five values directly. Otherwise exclude `atom_mask`
#'    rows. With weights, sort the remaining positive-weight values and
#'    take the first reaching \eqn{\sum_{i\le j}w_i/\sum_i w_i\ge p}.
#'    Without weights interpolate adjacent order statistics at
#'    \eqn{1+(n-1)p} (type 7).
#' 2. With `q5` quartiles \eqn{l,m,u} and `tail_iqr` \eqn{t}, intersect
#'    the outer quantile interval and support with
#'    \deqn{[m-t(m-l),\ m+t(u-m)].}
#'    Omit a one-sided cap for a zero half-width. A gap to a finite
#'    endpoint within two percent of the expanded span closes to it.
#' 3. Enclose the continuous window and all atoms, padding a degenerate
#'    range when needed. `bt_law_range()` encloses component windows
#'    separately for mixtures and uses `factor_law` for a Student term.
#'
#' @section What must not change:
#' Capping changes visible coverage. Mixture windows retain even rare
#' components. No repeated sample value can declare an atom.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-plotting-core.R`, `tests/testthat/test-maths-laws.R`
#'
#' @param q_fn Optional quantile function.
#' @param draws Optional empirical values.
#' @param weights Row weights.
#' @param atoms Known point locations.
#' @param support Bounds.
#' @param coverage Central probability.
#' @param tail_iqr Half-IQR multiplier.
#' @param atom_mask Declared point rows.
#' @return Window, quantiles and atom locations.
#' @name bt_distribution_range
#' @noRd
NULL

#' @rdname bt_plot_core
#' @order 3
bt_distribution_range <- function(q_fn = NULL, draws = NULL, weights = NULL,
                                  atoms = numeric(0), support = c(-Inf, Inf),
                                  coverage = 0.999, tail_iqr = 4, atom_mask = NULL) {
  if (!is.numeric(coverage) || length(coverage) != 1L || !is.finite(coverage) ||
      coverage <= 0 || coverage >= 1) {
    .bt_plot_error("Supply coverage strictly between 0 and 1.", "BayesTools_plot_input")
  }
  if (!is.numeric(tail_iqr) || length(tail_iqr) != 1L || is.na(tail_iqr) || tail_iqr <= 0) {
    .bt_plot_error("Supply a positive numeric tail_iqr (or Inf to disable IQR capping).",
                   "BayesTools_plot_input")
  }
  alpha <- (1 - coverage) / 2
  probs <- c(alpha, 0.25, 0.50, 0.75, 1 - alpha)
  atoms <- as.numeric(atoms[is.finite(atoms)])

  cont_lim <- NULL
  q5 <- NULL
  if (!is.null(q_fn)) {
    q5 <- as.numeric(q_fn(probs))
    if (all(is.finite(q5))) {
      cont_lim <- .bt_half_iqr_window(q5, support = support, tail_iqr = tail_iqr)
    }
  } else if (!is.null(draws)) {
    x <- as.numeric(draws)
    w <- weights
    if (!is.null(atom_mask)) {
      keep <- !as.logical(atom_mask) & is.finite(x)
      atom_vals <- x[as.logical(atom_mask) & is.finite(x)]
      if (length(atom_vals)) atoms <- unique(c(atoms, atom_vals))
      x <- x[keep]
      if (!is.null(w)) w <- w[keep]
    } else {
      keep <- is.finite(x)
      x <- x[keep]
      if (!is.null(w)) w <- w[keep]
    }
    if (length(x)) {
      q5 <- .bt_weighted_quantiles(x, probs, weights = w)
      if (all(is.finite(q5))) {
        cont_lim <- .bt_half_iqr_window(q5, support = support, tail_iqr = tail_iqr)
      }
    }
  }

  # Combine continuous window with all declared atom locations
  all_pts <- c(cont_lim, atoms)
  if (!length(all_pts)) {
    lim <- if (all(is.finite(support))) support else c(-1, 1)
  } else {
    lim <- range(all_pts)
    if (diff(lim) <= 1e-12 * max(1, abs(lim[1L]))) {
      # Atom-only or degenerate continuous range: construct deterministic finite window
      center <- lim[1L]
      if (is.finite(support[1L]) && is.finite(support[2L])) {
        lim <- support
      } else {
        pad <- if (center == 0) 1 else max(0.5, 0.25 * abs(center))
        lim <- c(max(support[1L], center - pad), min(support[2L], center + pad))
        if (diff(lim) <= 1e-12) {
          lim <- if (is.finite(support[1L])) c(support[1L], support[1L] + pad) else c(support[2L] - pad, support[2L])
        }
      }
    }
  }

  list(
    limits = as.numeric(lim),
    continuous_limits = cont_lim,
    quantiles = if (!is.null(q5)) stats::setNames(q5, c("q_lo", "q25", "q50", "q75", "q_hi")) else NULL,
    atoms = unique(atoms),
    support = support,
    requested_coverage = coverage,
    tail_iqr = tail_iqr
  )
}

# See `bt_distribution_range()` for the model and derivation.
#' @rdname bt_plot_core
#' @order 4
bt_law_range <- function(law, coverage = 0.999, tail_iqr = 4) {
  if (!inherits(law, "bt_law")) .law_error("Supply a bt_law object.")
  if (inherits(law, "bt_mixture")) {
    parts <- bt_components(list(law))
    sub <- lapply(parts, function(p) bt_law_range(p$laws[[1L]], coverage = coverage, tail_iqr = tail_iqr))
    atoms <- unique(unlist(lapply(sub, `[[`, "atoms"), use.names = FALSE))
    conts <- Filter(Negate(is.null), lapply(sub, `[[`, "continuous_limits"))
    sup <- c(min(vapply(sub, function(s) s$support[1L], numeric(1))),
             max(vapply(sub, function(s) s$support[2L], numeric(1))))
    all_pts <- c(unlist(conts, use.names = FALSE), atoms)
    lim <- if (length(all_pts)) range(all_pts) else c(-1, 1)
    if (diff(lim) <= 1e-12) {
      lim <- bt_distribution_range(atoms = atoms, support = sup,
                                   coverage = coverage, tail_iqr = tail_iqr)$limits
    }
    return(list(
      limits = lim,
      continuous_limits = if (length(conts)) range(unlist(conts, use.names = FALSE)) else NULL,
      quantiles = NULL,
      atoms = atoms,
      support = sup,
      requested_coverage = coverage,
      tail_iqr = tail_iqr
    ))
  }
  if (!is.null(law$factor_law)) {
    return(bt_law_range(law$factor_law, coverage = coverage, tail_iqr = tail_iqr))
  }
  if (identical(law$distribution, "point")) {
    loc <- as.numeric(law$parameters$location)
    return(bt_distribution_range(atoms = loc, support = c(-Inf, Inf),
                                 coverage = coverage, tail_iqr = tail_iqr))
  }
  sup <- c(as.numeric(law$lower), as.numeric(law$upper))
  q_fn <- function(p) bt_quantile(law, p)
  bt_distribution_range(q_fn = q_fn, support = sup, coverage = coverage, tail_iqr = tail_iqr)
}

# Exact piecewise-linear excess width and excess area above height h on a
# single sorted polyline (splitting cleanly at NA breaks).
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Area hidden above a display cap
#'
#' Checks the width and mass limits for finite peaks in `bt_resolve_ycap()`.
#'
#' @section Model and estimand of the excess of a piecewise linear curve:
#' For displayed ordinate \eqn{f} and candidate height \eqn{h}, measure
#' \deqn{W=\int 1[f(x)>h]\,dx,\qquad A=\int\max(f(x)-h,0)\,dx.}
#'
#' @section Derivation:
#' 1. On a segment of width `dx`, let `e1` and `e2` be endpoint excesses.
#'    Skip breaks and wholly nonpositive segments. A full segment above
#'    the cap contributes `dx` and \eqn{\Delta x(e_1+e_2)/2}.
#' 2. For a crossing, solving \eqn{(1-t)e_1+te_2=0} gives
#'    \eqn{t=e_1/(e_1-e_2)}. Take width `seg` equal to \eqn{t\Delta x}
#'    or \eqn{(1-t)\Delta x} on the positive side and half that width
#'    times the positive excess for the triangular area.
#' 3. For automatic caps, first allow headroom above the maximum outside
#'    declared pole neighborhoods while protecting other groups' peaks.
#'    Otherwise try 80 log-spaced heights in ascending order. Take the
#'    first with peak strictly above `tower_ratio` times the height and
#'    with width fraction and area within limits for every clipped group.
#'    Report the largest group excess.
#'
#' @section What must not change:
#' Only the finite-peak rule estimates omitted area. Active manual and
#' pole caps report `NA` for omitted mass.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-plotting-core.R`, `tests/testthat/test-maths-laws.R`
#'
#' @param x,y Ordered grid and heights.
#' @param h Cap height.
#' @return Excess width and area.
#' @noRd
.bt_excess_metrics <- function(x, y, h) {
  n <- length(x)
  if (n < 2L) return(list(width = 0, area = 0))
  width <- 0
  area <- 0
  for (i in seq_len(n - 1L)) {
    x1 <- x[i]; x2 <- x[i + 1L]
    y1 <- y[i]; y2 <- y[i + 1L]
    if (!is.finite(x1) || !is.finite(x2) || !is.finite(y1) || !is.finite(y2)) next
    dx <- x2 - x1
    if (dx <= 0) next
    e1 <- y1 - h
    e2 <- y2 - h
    if (e1 <= 0 && e2 <= 0) next
    if (e1 >= 0 && e2 >= 0) {
      width <- width + dx
      area <- area + 0.5 * (e1 + e2) * dx
    } else if (e1 > 0 && e2 < 0) {
      t <- e1 / (e1 - e2)
      seg <- dx * t
      width <- width + seg
      area <- area + 0.5 * e1 * seg
    } else {
      t <- -e1 / (e2 - e1)
      seg <- dx * (1 - t)
      width <- width + seg
      area <- area + 0.5 * e2 * seg
    }
  }
  list(width = width, area = area)
}

# See `.bt_excess_metrics()` for the model and derivation.
#' @rdname bt_plot_core
#' @order 5
bt_resolve_ycap <- function(curves, poles = NULL, max_width_frac = 0.02,
                            max_excess_mass = 0.01, tower_ratio = 10,
                            pole_headroom = 1.25, y_cap = "auto", x_limits = NULL,
                            central_x = NULL) {
  no_cap <- function(raw_ymax = NA_real_) {
    list(capped = FALSE, cap_height = NULL, reason = NULL,
         raw_ymax = raw_ymax, omitted_mass = 0, affected_groups = character(0))
  }
  if (is.null(curves) || !nrow(curves)) return(no_cap())
  fin_y <- curves$y[is.finite(curves$y)]
  raw_ymax <- if (length(fin_y)) max(fin_y) else NA_real_
  if (isFALSE(y_cap) || is.null(y_cap) || identical(y_cap, "none")) {
    return(no_cap(raw_ymax))
  }
  if (is.numeric(y_cap)) {
    if (length(y_cap) != 1L || !is.finite(y_cap) || y_cap <= 0) {
      .bt_plot_error("Supply a positive finite number, 'auto', or FALSE for 'y_cap'.",
                     "BayesTools_plot_input")
    }
    capped <- is.finite(raw_ymax) && raw_ymax > y_cap
    if (!capped) return(no_cap(raw_ymax))
    affected <- unique(curves$group[is.finite(curves$y) & curves$y > y_cap])
    return(list(capped = TRUE, cap_height = as.numeric(y_cap), reason = "manual",
                raw_ymax = raw_ymax, omitted_mass = NA_real_, affected_groups = affected))
  }
  if (!identical(y_cap, "auto")) {
    .bt_plot_error("Use 'auto', FALSE, or a positive numeric cap for 'y_cap'.",
                   "BayesTools_plot_input")
  }
  if (!is.finite(raw_ymax) || raw_ymax <= 0) return(no_cap(raw_ymax))

  x_all <- curves$x[is.finite(curves$x)]
  if (!length(x_all)) return(no_cap(raw_ymax))
  xlim <- if (!is.null(x_limits)) x_limits else range(x_all)
  x_span <- diff(xlim)
  if (!is.finite(x_span) || x_span <= 0) return(no_cap(raw_ymax))

  groups <- unique(curves$group)

  # Regime 1: Declared density singularities (poles where f(x) -> Inf)
  pole_cap <- NULL
  pole_groups <- character(0)
  if (!is.null(poles) && is.data.frame(poles) && nrow(poles) > 0L) {
    active_poles <- poles[is.finite(poles$x) & poles$x >= xlim[1L] - 1e-6 * x_span &
                            poles$x <= xlim[2L] + 1e-6 * x_span, , drop = FALSE]
    if (nrow(active_poles)) {
      # Allocate total max_width_frac across active pole sides
      n_sides <- sum(ifelse(active_poles$side == "both", 2L, 1L))
      side_w <- (max_width_frac * x_span) / max(1L, n_sides)
      singular_groups <- if ("group" %in% names(active_poles)) {
        unique(active_poles$group[!is.na(active_poles$group)])
      } else groups

      # Find max density outside pole exclusions for singular groups, and full max for non-singular groups
      safe_max <- 0
      for (g in groups) {
        sub <- curves[curves$group == g & is.finite(curves$x) & is.finite(curves$y), , drop = FALSE]
        if (!nrow(sub)) next
        if (g %in% singular_groups) {
          g_poles <- if ("group" %in% names(active_poles)) {
            active_poles[is.na(active_poles$group) | active_poles$group == g, , drop = FALSE]
          } else active_poles
          c_rng <- if (!is.null(central_x) && g %in% names(central_x)) central_x[[g]] else NULL
          if (is.null(c_rng) || length(c_rng) != 2L || any(!is.finite(c_rng))) {
            c_rng <- tryCatch(.bt_curve_quantiles(sub, c(0.25, 0.75)), error = function(e) NULL)
          }
          in_pole <- rep(FALSE, nrow(sub))
          for (k in seq_len(nrow(g_poles))) {
            px <- g_poles$x[k]
            ps <- g_poles$side[k]
            sw_k <- side_w
            if (!is.null(c_rng) && length(c_rng) == 2L && all(is.finite(c_rng))) {
              if (ps == "right" && px < c_rng[1L]) {
                sw_k <- min(sw_k, 0.5 * (c_rng[1L] - px))
              } else if (ps == "left" && px > c_rng[2L]) {
                sw_k <- min(sw_k, 0.5 * (px - c_rng[2L]))
              } else if (ps == "both" && (px < c_rng[1L] || px > c_rng[2L])) {
                sw_k <- min(sw_k, 0.5 * min(abs(px - c_rng[1L]), abs(px - c_rng[2L])))
              }
            }
            if (ps == "right") in_pole <- in_pole | (sub$x >= px & sub$x <= px + sw_k)
            else if (ps == "left") in_pole <- in_pole | (sub$x <= px & sub$x >= px - sw_k)
            else in_pole <- in_pole | (abs(sub$x - px) <= sw_k)
          }
          outside <- sub$y[!in_pole]
          if (length(outside)) {
            cand <- max(outside) * pole_headroom
            if (is.finite(cand)) safe_max <- max(safe_max, cand)
          }
          if (any(sub$y[in_pole] > safe_max)) pole_groups <- union(pole_groups, g)
        } else {
          # Never clip an unrelated finite overlay/curve below its peak due to another curve's pole
          safe_max <- max(safe_max, max(sub$y))
        }
      }
      if (is.finite(safe_max) && safe_max > 0 && raw_ymax > safe_max) {
        pole_cap <- safe_max
      }
    }
  }
  if (!is.null(pole_cap)) {
    affected <- unique(curves$group[is.finite(curves$y) & curves$y > pole_cap])
    return(list(
      capped = TRUE,
      cap_height = pole_cap,
      reason = "declared_pole",
      raw_ymax = raw_ymax,
      omitted_mass = NA_real_,
      affected_groups = affected
    ))
  }

  # Regime 2: Finite density with an extreme narrow needle
  # Cap only if the lowest admissible h satisfies ALL three criteria:
  #   1) total clipped x-width <= max_width_frac * x_span (2%)
  #   2) excess mass above h <= max_excess_mass (1%)
  #   3) raw_ymax > tower_ratio * h (10x)
  max_h_allowed <- raw_ymax / tower_ratio
  # Build deterministic candidate heights on log scale up to max_h_allowed
  pos_y <- fin_y[fin_y > 0]
  if (!length(pos_y)) return(no_cap(raw_ymax))
  y_min_pos <- max(min(pos_y), raw_ymax * 1e-6)
  if (max_h_allowed <= y_min_pos) return(no_cap(raw_ymax))
  cands <- exp(seq(log(y_min_pos), log(max_h_allowed), length.out = 80L))
  # Check each group independently; require every curve that would be clipped to satisfy the budgets
  for (h in cands) {
    if (raw_ymax <= tower_ratio * h) break
    ok_all <- TRUE
    total_excess <- 0
    affected <- character(0)
    for (g in groups) {
      sub <- curves[curves$group == g, , drop = FALSE]
      gy <- sub$y[is.finite(sub$y)]
      if (!length(gy) || max(gy) <= h) next
      m <- .bt_excess_metrics(sub$x, sub$y, h)
      if ((m$width / x_span) > max_width_frac || m$area > max_excess_mass) {
        ok_all <- FALSE
        break
      }
      total_excess <- max(total_excess, m$area)
      affected <- c(affected, g)
    }
    if (ok_all && length(affected)) {
      return(list(
        capped = TRUE,
        cap_height = h,
        reason = "finite_needle",
        raw_ymax = raw_ymax,
        omitted_mass = total_excess,
        affected_groups = affected
      ))
    }
  }
  no_cap(raw_ymax)
}

# Pre-split curve segments for Cue 4 (local dotted fade on top ~12% of rising
# and falling exits into the clipping ceiling). Uncapped peaks below cap_height
# remain completely solid; clipped peaks split cleanly without a flat plateau.
#' @rdname bt_plot_core
#' @order 6
bt_clip_cue4 <- function(curves, cap_height, fade_frac = 0.12, y_floor = 0) {
  if (is.null(curves) || !nrow(curves)) {
    return(data.frame(x = numeric(0), y = numeric(0), group = character(0),
                      segment_id = integer(0), cue = character(0), stringsAsFactors = FALSE))
  }
  if (is.null(cap_height) || !is.finite(cap_height) || cap_height <= 0) {
    out <- curves[, c("x", "y", "group"), drop = FALSE]
    out$segment_id <- match(out$group, unique(out$group))
    out$cue <- "solid"
    return(out)
  }

  y_lo <- if (is.numeric(y_floor) && length(y_floor) == 1L && is.finite(y_floor) && y_floor < cap_height) {
    y_floor
  } else {
    0
  }
  y_fade <- cap_height - fade_frac * (cap_height - y_lo)
  segs <- list()
  seg_counter <- 0L
  emit_seg <- function(xs, ys, grp, cue) {
    if (length(xs) < 2L) return(invisible(NULL))
    seg_counter <<- seg_counter + 1L
    segs[[length(segs) + 1L]] <<- data.frame(
      x = xs, y = ys, group = grp, segment_id = seg_counter, cue = cue,
      stringsAsFactors = FALSE
    )
  }

  interp_x <- function(x1, y1, x2, y2, yt) {
    if (y2 == y1) return(0.5 * (x1 + x2))
    x1 + (yt - y1) / (y2 - y1) * (x2 - x1)
  }

  for (grp in unique(curves$group)) {
    sub <- curves[curves$group == grp, , drop = FALSE]
    # Split on existing NA breaks first
    valid <- is.finite(sub$x) & !is.na(sub$y)
    # Replace +Inf y with 2 * cap_height so crossings interpolate steeply & cleanly
    yv <- sub$y
    yv[is.infinite(yv) & yv > 0] <- cap_height * 10
    r <- rle(valid)
    ends <- cumsum(r$lengths)
    starts <- ends - r$lengths + 1L

    for (b in which(r$values)) {
      xs <- sub$x[starts[b]:ends[b]]
      ys <- yv[starts[b]:ends[b]]
      n <- length(xs)
      if (n < 2L) next

      # Fast path: if this entire contiguous run never exceeds cap_height, stay 100% solid
      if (max(ys) <= cap_height) {
        emit_seg(xs, ys, grp, "solid")
        next
      }

      # Insert exact crossings at y_fade and cap_height so every sub-segment lies
      # cleanly in one zone: below y_fade (0), fade band [y_fade, cap] (1), or above cap (2).
      px <- xs[1L]
      py <- ys[1L]
      for (i in seq_len(n - 1L)) {
        x1 <- xs[i]; y1 <- ys[i]
        x2 <- xs[i + 1L]; y2 <- ys[i + 1L]
        cross_ts <- numeric(0)
        for (lvl in c(y_fade, cap_height)) {
          if ((y1 < lvl && y2 > lvl) || (y1 > lvl && y2 < lvl)) {
            t <- (lvl - y1) / (y2 - y1)
            if (t > 1e-12 && t < 1 - 1e-12) cross_ts <- c(cross_ts, t)
          }
        }
        if (length(cross_ts)) {
          cross_ts <- sort(unique(cross_ts))
          for (t in cross_ts) {
            px <- c(px, x1 + t * (x2 - x1))
            py <- c(py, y1 + t * (y2 - y1))
          }
        }
        px <- c(px, x2)
        py <- c(py, y2)
      }

      # Classify each elementary edge between consecutive points
      m <- length(px) - 1L
      ymid <- 0.5 * (py[-length(py)] + py[-1L])
      zone <- ifelse(ymid > cap_height, 2L, ifelse(ymid > y_fade, 1L, 0L))

      # Only fade-band (zone == 1) runs that actually touch an exceedance (zone == 2)
      # turn dotted; isolated peaks inside [y_fade, cap_height] stay solid!
      rz <- rle(zone)
      z_ends <- cumsum(rz$lengths)
      z_starts <- z_ends - rz$lengths + 1L
      edge_cue <- rep("solid", m)
      edge_cue[zone == 2L] <- "clipped"
      for (k in seq_along(rz$values)) {
        if (rz$values[k] == 1L) {
          touches_left <- k > 1L && rz$values[k - 1L] == 2L
          touches_right <- k < length(rz$values) && rz$values[k + 1L] == 2L
          if (touches_left || touches_right) {
            edge_cue[z_starts[k]:z_ends[k]] <- "dotted"
          }
        }
      }

      # Emit contiguous non-clipped runs preserving cue identity
      rc <- rle(edge_cue)
      c_ends <- cumsum(rc$lengths)
      c_starts <- c_ends - rc$lengths + 1L
      for (k in seq_along(rc$values)) {
        if (rc$values[k] == "clipped") next
        idx <- c_starts[k]:(c_ends[k] + 1L)
        emit_seg(px[idx], pmin(py[idx], cap_height), grp, rc$values[k])
      }
    }
  }

  if (!length(segs)) {
    return(data.frame(x = numeric(0), y = numeric(0), group = character(0),
                      segment_id = integer(0), cue = character(0), stringsAsFactors = FALSE))
  }
  out <- do.call(rbind, segs)
  rownames(out) <- NULL
  out
}

#' @rdname bt_plot_core
#' @order 7
bt_clip_curve_x <- function(curves, x_limits) {
  .bt_clip_curve_x(curves, x_limits)
}
