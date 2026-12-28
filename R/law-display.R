# Canonical scalar prior metadata, formatting, and plot/print dispatch owned by
# BayesTools so domain packages share one source of truth for bt_law objects.

.bt_fmt_law_num <- function(x, digits = 2L) {
  vapply(x, function(v) {
    if (!is.finite(v) || v == 0) return(format(v, trim = TRUE))
    threshold <- 10^(-(digits - 1L))
    val <- if (abs(v) >= threshold) round(v, digits) else signif(v, digits)
    format(val, trim = TRUE)
  }, "")
}

.bt_law_natural_support <- function(law) {
  if (inherits(law, "bt_dirichlet")) return(c(0, 1))
  if (inherits(law, "bt_correlation")) return(c(-1, 1))
  if (inherits(law, "structured_law")) return(c(law$lower, law$upper))
  if (inherits(law, "bt_mixture")) {
    bounds <- lapply(law$laws, .bt_law_natural_support)
    return(c(min(vapply(bounds, `[[`, numeric(1), 1L)),
             max(vapply(bounds, `[[`, numeric(1), 2L))))
  }
  dist <- law$distribution
  if (identical(dist, "point")) {
    loc <- as.numeric(law$parameters$location)
    return(c(loc, loc))
  }
  reg <- .law_registry[[dist]]
  if (!is.null(reg)) return(as.numeric(reg$support(law$parameters)))
  c(-Inf, Inf)
}

.bt_law_poles <- function(law) {
  empty <- data.frame(x = numeric(0), side = character(0), kind = character(0),
                      stringsAsFactors = FALSE)
  if (!inherits(law, "bt_law")) return(empty)
  if (inherits(law, "bt_mixture")) {
    parts <- lapply(law$laws, .bt_law_poles)
    out <- do.call(rbind, parts)
    if (is.null(out) || !nrow(out)) return(empty)
    keep <- !duplicated(paste(out$x, out$side, sep = "|"))
    rownames(out) <- NULL
    return(out[keep, , drop = FALSE])
  }
  if (inherits(law, "structured_law")) {
    if (identical(law$distribution, "regularized") && identical(law$family, "horseshoe")) {
      return(data.frame(x = 0, side = "both", kind = "declared_pole", stringsAsFactors = FALSE))
    }
    return(empty)
  }
  if (inherits(law, "bt_dirichlet") || inherits(law, "bt_correlation") ||
      identical(law$distribution, "point")) {
    return(empty)
  }
  dist <- law$distribution
  p <- law$parameters
  lo <- law$lower
  hi <- law$upper
  rows <- list()
  add_pole <- function(x, side) {
    rows[[length(rows) + 1L]] <<- data.frame(x = as.numeric(x), side = side,
                                             kind = "declared_pole", stringsAsFactors = FALSE)
  }
  # Use declared endpoint asymptotics where available (order < 1 => f(x) -> Inf)
  ctx <- tryCatch(.law_context(law), error = function(e) NULL)
  if (!is.null(ctx)) {
    if (is.finite(lo)) {
      asym <- tryCatch(.conv_end_asymp(law, ctx, "lower"), error = function(e) NULL)
      if (!is.null(asym) && is.finite(asym$order) && asym$order < 1) add_pole(lo, "right")
    }
    if (is.finite(hi)) {
      asym <- tryCatch(.conv_end_asymp(law, ctx, "upper"), error = function(e) NULL)
      if (!is.null(asym) && is.finite(asym$order) && asym$order < 1) add_pole(hi, "left")
    }
  }
  # Additional families with analytical poles at 0
  if (identical(dist, "betaprime") && lo == 0 && p$alpha < 1) add_pole(0, "right")
  if (identical(dist, "weibull") && is.finite(lo) && lo == 0 && !is.null(p$shape) && p$shape < 1) {
    add_pole(0, "right")
  }
  if (identical(dist, "f") && is.finite(lo) && lo == 0 && !is.null(p$df1) && p$df1 < 2) {
    add_pole(0, "right")
  }
  if (!length(rows)) return(empty)
  out <- do.call(rbind, rows)
  out <- out[!duplicated(paste(out$x, out$side, sep = "|")), , drop = FALSE]
  rownames(out) <- NULL
  out
}

bt_law_info <- function(law, digits = 2L, show_contrast = TRUE) {
  if (!inherits(law, "bt_law")) {
    .law_error("Supply a prior law created by prior(), prior_factor(), prior_ordered(), prior_regularized(), or bt_mixture().")
  }
  if (!is.numeric(digits) || length(digits) != 1L || !is.finite(digits) || digits < 1 || digits != floor(digits)) {
    .law_error("Use a positive integer for 'digits'.")
  }
  digits <- as.integer(digits)
  num <- function(x) .bt_fmt_law_num(x, digits)

  if (inherits(law, "bt_mixture")) {
    sub_info <- lapply(law$laws, bt_law_info, digits = digits, show_contrast = show_contrast)
    nat <- .bt_law_natural_support(law)
    sup <- c(min(vapply(sub_info, function(s) s$support[1L], numeric(1))),
             max(vapply(sub_info, function(s) s$support[2L], numeric(1))))
    lbl <- paste(vapply(sub_info, `[[`, character(1), "label"), collapse = " / ")
    return(list(
      distribution = "mixture",
      family_label = "Mixture",
      parameters = list(probability = law$probability),
      natural_support = nat,
      support = sup,
      truncated = any(vapply(sub_info, `[[`, logical(1), "truncated")),
      is_point = all(vapply(sub_info, `[[`, logical(1), "is_point")),
      point_location = NULL,
      poles = .bt_law_poles(law),
      contrast = law$contrast,
      label = lbl,
      short_label = lbl,
      components = sub_info
    ))
  }

  if (inherits(law, "bt_correlation")) {
    base_info <- bt_law_info(law$parameters$base, digits = digits, show_contrast = FALSE)
    lbl <- paste(law$parameters$link, base_info$label)
    return(list(
      distribution = law$distribution,
      family_label = "Correlation",
      parameters = list(link = law$parameters$link),
      natural_support = c(-1, 1),
      support = c(law$lower, law$upper),
      truncated = isTRUE(law$lower > -1 + 1e-12 || law$upper < 1 - 1e-12),
      is_point = base_info$is_point,
      point_location = NULL,
      poles = .bt_law_poles(law),
      contrast = law$contrast,
      label = lbl,
      short_label = lbl
    ))
  }

  if (inherits(law, "bt_dirichlet")) {
    lbl <- paste0("Dirichlet(", paste(num(law$parameters$alpha), collapse = ", "), ")")
    return(list(
      distribution = "dirichlet",
      family_label = "Dirichlet",
      parameters = law$parameters,
      natural_support = c(0, 1),
      support = c(0, 1),
      truncated = FALSE,
      is_point = FALSE,
      point_location = NULL,
      poles = .bt_law_poles(law),
      contrast = NULL,
      label = lbl,
      short_label = lbl
    ))
  }

  if (inherits(law, "structured_law")) {
    if (identical(law$distribution, "ordered")) {
      alloc <- if (is.null(law$allocation)) "flat Dirichlet" else if (is.numeric(law$allocation)) {
        paste("fixed shares", paste(num(law$allocation), collapse = ", "))
      } else paste0("Dirichlet(", paste(num(law$allocation$alpha), collapse = ", "), ")")
      total_lbl <- bt_law_info(law$total, digits = digits, show_contrast = FALSE)$label
      lbl <- paste(law$contrast, "total", total_lbl, alloc)
      short <- "Ordered"
    } else if (!is.null(law$factor_law)) {
      scalar <- law$factor_law
      scalar$parameters$scale <- scalar$parameters$scale * law$multiplier
      lbl <- paste(law$contrast, "multivariate", bt_law_info(scalar, digits = digits, show_contrast = FALSE)$label)
      short <- law$family
    } else if (law$family == "g") {
      lbl <- paste("shared g", if (is.numeric(law$g)) num(law$g) else bt_law_info(law$g, digits = digits, show_contrast = FALSE)$label)
      if (law$multiplier != 1) lbl <- paste(lbl, "coefficient multiplier", num(law$multiplier))
      short <- "g"
    } else {
      sc <- if (is.numeric(law$scale)) num(law$scale) else bt_law_info(law$scale, digits = digits, show_contrast = FALSE)$label
      if (!is.null(law$multiplier) && law$multiplier != 1) {
        sc <- paste(sc, "coefficient multiplier", num(law$multiplier))
      }
      slab <- if (!is.null(law$slab_scale)) {
        paste("slab scale", num(law$slab_scale), "df", num(law$slab_df))
      } else ""
      lbl <- trimws(paste(law$family, "global scale", sc, slab))
      short <- law$family
    }
    return(list(
      distribution = law$distribution,
      family_label = short,
      parameters = list(),
      natural_support = c(law$lower, law$upper),
      support = c(law$lower, law$upper),
      truncated = FALSE,
      is_point = FALSE,
      point_location = NULL,
      poles = .bt_law_poles(law),
      contrast = law$contrast,
      label = lbl,
      short_label = short
    ))
  }

  dist <- law$distribution
  params <- law$parameters
  improper <- .law_improper(law)
  if (identical(dist, "t") && isTRUE(all.equal(params$df, 1))) {
    dist <- "cauchy"
    params <- params[setdiff(names(params), "df")]
  }
  family_label <- switch(dist,
    point = "Spike", normal = "Normal", t = "Student-t",
    cauchy = "Cauchy", laplace = "Laplace", lognormal = "Lognormal",
    gamma = "Gamma", invgamma = "InvGamma", exponential = , exp = "Exp",
    beta = "Beta", uniform = "Uniform", moment = "MOM",
    invmoment = "iMOM", invchi = "InvChi", betaprime = "BetaPrime", weibull = "Weibull", f = "F",
    flat = "Flat", reciprocal = "Jeffreys(scale)", gammashape = "Jeffreys(gamma shape)", dist
  )
  nat <- .bt_law_natural_support(law)
  sup <- c(as.numeric(law$lower), as.numeric(law$upper))
  is_pt <- identical(law$distribution, "point")
  truncated <- FALSE
  if (!is_pt && length(sup) == 2L && !anyNA(sup) && length(nat) == 2L && !anyNA(nat)) {
    lo_diff <- !identical(sup[1L], nat[1L]) &&
      !(is.finite(sup[1L]) && is.finite(nat[1L]) && abs(sup[1L] - nat[1L]) <= 1e-12)
    hi_diff <- !identical(sup[2L], nat[2L]) &&
      !(is.finite(sup[2L]) && is.finite(nat[2L]) && abs(sup[2L] - nat[2L]) <= 1e-12)
    truncated <- lo_diff || hi_diff
  }
  prefix <- if (!isTRUE(show_contrast) || is.null(law$contrast)) "" else switch(law$contrast,
    meandif = "mean difference contrast: m",
    orthonormal = "orthonormal contrast: m",
    paste0(law$contrast, " contrast: ")
  )
  bounds_txt <- if (truncated) paste0("[", num(sup[1L]), ", ", num(sup[2L]), "]") else ""
  param_txt <- paste(vapply(params, num, ""), collapse = ", ")
  short <- if (improper) family_label else paste0(family_label, "(", param_txt, ")", bounds_txt)
  lbl <- paste0(prefix, short)
  list(
    distribution = dist,
    family_label = family_label,
    parameters = params,
    params_text = param_txt,
    natural_support = nat,
    support = sup,
    truncated = truncated,
    is_point = is_pt,
    point_location = if (is_pt) as.numeric(law$parameters$location) else NULL,
    poles = .bt_law_poles(law),
    contrast = law$contrast,
    label = lbl,
    short_label = short,
    lower_text = if (truncated) num(sup[1L]) else "",
    upper_text = if (truncated) num(sup[2L]) else ""
  )
}

print.bt_law <- function(x, digits = 2L, silent = FALSE, ...) {
  if (...length()) {
    .law_error("Unsupported arguments passed to print.bt_law().")
  }
  if (!isTRUE(silent) && !isFALSE(silent)) .law_error("Supply TRUE or FALSE for 'silent'.")
  info <- bt_law_info(x, digits = digits)
  if (!silent) cat(info$label, "\n")
  invisible(x)
}

bt_prepare_plot.bt_law <- function(object, kind = "prior", n = 1000L, xlim = NULL,
                                   coverage = 0.999, tail_iqr = 4,
                                   transform = NULL, prior_range = NULL, n_points = NULL, ...) {
  if (...length() > 0L) {
    bad <- names(list(...))
    bad_txt <- if (length(bad) && any(nzchar(bad))) paste(bad[nzchar(bad)], collapse = ", ") else "unnamed arguments"
    .model_stop(paste0("Unknown arguments for bt_prepare_plot.bt_law(): ", bad_txt), "BayesTools_plot_input")
  }
  if (!identical(kind, "prior")) {
    .model_stop("Scalar prior laws support only kind = 'prior'.", "BayesTools_plot_method")
  }
  if (inherits(object, "bt_dirichlet") ||
      (inherits(object, "structured_law") && is.null(object$factor_law))) {
    .model_stop("An unbound structured or Dirichlet prior cannot be plotted directly.",
                "BayesTools_plot_method")
  }
  if (!is.null(n_points)) n <- n_points
  if (!is.numeric(n) || length(n) != 1L || !is.finite(n) || n < 16 || n != floor(n)) {
    .model_stop("Use an integer grid size of at least 16.", "BayesTools_plot_input")
  }
  n <- as.integer(n)
  .bt_validate_range_controls(coverage, tail_iqr)
  if (!is.null(prior_range)) {
    if (!is.numeric(prior_range) || length(prior_range) != 2L || any(!is.finite(prior_range)) ||
        prior_range[1L] >= prior_range[2L]) {
      .model_stop("Supply two increasing finite limits for 'prior_range'.", "BayesTools_plot_input")
    }
  }
  has_transform <- !is.null(transform) && !identical(tolower(as.character(transform)[1L]), "identity")
  if (has_transform) {
    .bt_transform_eval(numeric(0), transform)
  }
  info <- bt_law_info(object)

  # Unpack mixture or single law into weighted components
  comps <- if (inherits(object, "bt_mixture")) {
    parts <- bt_components(list(object))
    lapply(parts, function(p) list(law = p$laws[[1L]], mass = p$probability))
  } else if (!is.null(object$factor_law)) {
    list(list(law = object$factor_law, mass = 1))
  } else {
    list(list(law = object, mass = 1))
  }

  # Separate point masses from continuous components
  spike_x <- numeric(0)
  spike_m <- numeric(0)
  cont <- list()
  for (c in comps) {
    if (identical(c$law$distribution, "point")) {
      spike_x <- c(spike_x, as.numeric(c$law$parameters$location))
      spike_m <- c(spike_m, as.numeric(c$mass))
    } else {
      cont[[length(cont) + 1L]] <- c
    }
  }

  # Continuous support vs axis support (structural atoms outside continuous bounds stay visible)
  cont_support <- if (length(cont)) {
    sups <- lapply(cont, function(c) bt_law_info(c$law)$support)
    c(min(vapply(sups, `[[`, numeric(1), 1L)), max(vapply(sups, `[[`, numeric(1), 2L)))
  } else {
    info$support
  }

  # Validate transform domain against every structural atom and the continuous support
  # before evaluation so display transforms never silently drop probability mass.
  if (has_transform) {
    t_key <- tolower(as.character(transform)[1L])
    dom <- switch(t_key,
      log = list(lo = 0, hi = Inf, open_lo = TRUE, open_hi = TRUE),
      sqrt = list(lo = 0, hi = Inf, open_lo = FALSE, open_hi = TRUE),
      atanh = , r_to_z = , r_to_d = list(lo = -1, hi = 1, open_lo = TRUE, open_hi = TRUE),
      logit = , qlogis = list(lo = 0, hi = 1, open_lo = TRUE, open_hi = TRUE),
      list(lo = -Inf, hi = Inf, open_lo = TRUE, open_hi = TRUE)
    )
    bad_atom <- length(spike_x) > 0L && any(
      (if (dom$open_lo) spike_x <= dom$lo else spike_x < dom$lo) |
      (if (dom$open_hi) spike_x >= dom$hi else spike_x > dom$hi)
    )
    bad_cont <- length(cont) > 0L && (cont_support[1L] < dom$lo - 1e-12 || cont_support[2L] > dom$hi + 1e-12)
    if (bad_atom || bad_cont) {
      .model_stop(
        paste0("Transform '", transform, "' is undefined on part of the prior support or a point-mass location."),
        "BayesTools_plot_input"
      )
    }
  }

  spikes <- NULL
  if (length(spike_x)) {
    ux <- unique(spike_x)
    um <- vapply(ux, function(v) sum(spike_m[spike_x == v]), numeric(1))
    if (has_transform) {
      ux <- .bt_transform_eval(ux, transform)$y
    }
    if (length(ux)) {
      ux_u <- unique(ux)
      um_u <- vapply(ux_u, function(v) sum(um[ux == v]), numeric(1))
      spikes <- data.frame(x = ux_u, mass = um_u, group = "prior", stringsAsFactors = FALSE)
    }
  }

  axis_support <- cont_support
  if (length(spike_x)) {
    axis_support <- c(min(axis_support[1L], min(spike_x)), max(axis_support[2L], max(spike_x)))
  }
  if (length(axis_support) != 2L || axis_support[1L] >= axis_support[2L]) {
    axis_support <- c(-Inf, Inf)
  }

  # Compute source-scale evaluation window
  rng_info <- bt_law_range(object, coverage = coverage, tail_iqr = tail_iqr)
  source_xlim <- if (!is.null(prior_range)) {
    prior_range
  } else if (!is.null(xlim) && !has_transform) {
    if (!is.numeric(xlim) || length(xlim) != 2L || any(!is.finite(xlim)) || xlim[1L] >= xlim[2L]) {
      .model_stop("Supply two increasing finite limits for 'xlim'.", "BayesTools_plot_input")
    }
    xlim
  } else {
    bt_pretty_axes(rng_info$limits, support = axis_support)$limits
  }

  # Component-aware grid so narrow continuous components inside a mixture are always resolved
  curves <- NULL
  if (length(cont)) {
    lo <- max(source_xlim[1L], cont_support[1L])
    hi <- min(source_xlim[2L], cont_support[2L])
    if (lo < hi) {
      if (length(cont) == 1L) {
        grid <- seq(lo, hi, length.out = n)
      } else {
        k_c <- length(cont)
        n_base <- max(32L, as.integer(floor(n / (k_c + 1L))))
        pts <- list(seq(lo, hi, length.out = n_base))
        n_each <- max(24L, as.integer(floor((n - n_base) / k_c)))
        for (c in cont) {
          c_sup <- bt_law_info(c$law)$support
          c_lo <- max(lo, c_sup[1L])
          c_hi <- min(hi, c_sup[2L])
          if (!is.finite(c_lo) || !is.finite(c_hi) || c_lo >= c_hi) next
          # Bracket internal finite component boundaries on both sides to preserve
          # discontinuities cleanly without inflating trapezoidal mass.
          eps_b <- max(1e-9, 1e-6 * (c_hi - c_lo))
          b_pts <- numeric(0)
          if (is.finite(c_sup[1L]) && c_sup[1L] > lo && c_sup[1L] < hi) {
            b_pts <- c(b_pts, max(lo, c_sup[1L] - eps_b), min(hi, c_sup[1L] + eps_b))
          }
          if (is.finite(c_sup[2L]) && c_sup[2L] > lo && c_sup[2L] < hi) {
            b_pts <- c(b_pts, max(lo, c_sup[2L] - eps_b), min(hi, c_sup[2L] + eps_b))
          }
          if (length(b_pts)) pts[[length(pts) + 1L]] <- b_pts
          q_loc <- tryCatch(
            bt_quantile(c$law, c(0.001, 0.025, 0.25, 0.5, 0.75, 0.975, 0.999)),
            error = function(e) numeric(0)
          )
          q_loc <- q_loc[is.finite(q_loc) & q_loc >= c_lo & q_loc <= c_hi]
          if (length(q_loc) >= 2L) {
            w_lo <- max(c_lo, min(q_loc))
            w_hi <- min(c_hi, max(q_loc))
            n_outer <- max(10L, as.integer(floor(n_each / 2L)))
            n_inner <- max(10L, n_each - n_outer)
            pts[[length(pts) + 1L]] <- c(
              q_loc,
              if (w_hi > w_lo) seq(w_lo, w_hi, length.out = n_outer) else numeric(0)
            )
            if (length(q_loc) >= 5L && q_loc[5L] > q_loc[3L]) {
              pts[[length(pts) + 1L]] <- seq(q_loc[3L], q_loc[5L], length.out = n_inner)
            }
          } else {
            pts[[length(pts) + 1L]] <- seq(c_lo, c_hi, length.out = n_each)
          }
        }
        grid <- sort(unique(unlist(pts, use.names = FALSE)))
        grid <- grid[grid >= lo & grid <= hi]
        if (!is.null(n_points) && length(grid) > n) {
          keep_idx <- unique(round(seq(1, length(grid), length.out = n)))
          grid <- grid[keep_idx]
        }
      }
      # Nudge exact pole endpoints inward slightly so finite neighbor values exist
      poles <- info$poles
      eps <- (hi - lo) * 1e-6
      if (nrow(poles)) {
        for (k in seq_len(nrow(poles))) {
          px <- poles$x[k]
          if (abs(grid[1L] - px) <= eps) grid[1L] <- px + eps
          if (abs(grid[length(grid)] - px) <= eps) grid[length(grid)] <- px - eps
          mid_hit <- which(abs(grid - px) < eps)
          if (length(mid_hit)) {
            grid <- sort(unique(c(grid[-mid_hit], px - eps, px + eps)))
          }
        }
      }
      y <- numeric(length(grid))
      for (c in cont) {
        ld <- tryCatch(bt_log_density(c$law, grid), error = function(e) rep(-Inf, length(grid)))
        val <- ifelse(is.finite(ld), exp(ld), ifelse(ld > 0, Inf, 0))
        y <- y + c$mass * val
      }
      if (has_transform) {
        tr <- .bt_transform_eval(grid, transform)
        ok <- is.finite(tr$y) & is.finite(tr$jac) & tr$jac > 0 & !is.na(y)
        grid <- tr$y[ok]
        y <- y[ok] * tr$jac[ok]
        ord <- order(grid)
        grid <- grid[ord]
        y <- y[ord]
      } else {
        ok <- !is.na(y)
        grid <- grid[ok]
        y <- y[ok]
      }
      if (length(grid)) {
        curves <- data.frame(x = grid, y = y, group = "prior", stringsAsFactors = FALSE)
      }
    }
  }

  out_cont_support <- cont_support
  out_axis_support <- axis_support
  out_poles <- info$poles
  out_rng <- rng_info$limits
  out_q5 <- rng_info$quantiles
  if (has_transform) {
    out_cont_support <- bt_transform_support(cont_support, transform)$support
    out_axis_support <- bt_transform_support(axis_support, transform)$support
    if (!is.null(spikes) && nrow(spikes)) {
      out_axis_support <- c(min(out_axis_support[1L], min(spikes$x)),
                            max(out_axis_support[2L], max(spikes$x)))
    }
    if (nrow(out_poles)) {
      px_t <- .bt_transform_eval(out_poles$x, transform)$y
      keep_p <- is.finite(px_t)
      out_poles <- out_poles[keep_p, , drop = FALSE]
      if (nrow(out_poles)) out_poles$x <- px_t[keep_p]
    }
    if (!is.null(prior_range)) {
      pr_t <- sort(.bt_transform_eval(prior_range, transform)$y)
      if (all(is.finite(pr_t)) && pr_t[1L] < pr_t[2L]) out_rng <- pr_t
      out_q5 <- NULL
    } else {
      if (!is.null(curves) && nrow(curves)) {
        out_rng <- range(c(curves$x[is.finite(curves$x)], if (!is.null(spikes)) spikes$x))
      }
      if (!is.null(out_q5) && all(is.finite(out_q5))) {
        q5_t <- .bt_transform_eval(out_q5, transform)$y
        out_q5 <- if (all(is.finite(q5_t))) sort(q5_t) else NULL
      } else {
        out_q5 <- NULL
      }
    }
  } else if (!is.null(prior_range)) {
    out_rng <- prior_range
    out_q5 <- NULL
  }

  xlab_txt <- if (has_transform) paste0(info$short_label, " (", tolower(transform), ")") else info$short_label
  cont_mass_expected <- if (length(cont)) sum(vapply(cont, function(c) as.numeric(c$mass), numeric(1))) else 0
  grid_mass <- if (!is.null(curves) && nrow(curves) >= 2L) {
    ok_m <- is.finite(curves$x) & is.finite(curves$y) & curves$y >= 0
    if (sum(ok_m) >= 2L) {
      xm <- curves$x[ok_m]; ym <- curves$y[ok_m]
      sum(0.5 * (ym[-1L] + ym[-length(ym)]) * diff(xm))
    } else NA_real_
  } else NA_real_

  layers <- list()
  if (!is.null(curves)) {
    layers[[length(layers) + 1L]] <- list(
      type = "line",
      role = "prior",
      group = "prior",
      label = info$short_label,
      data = curves,
      support = out_cont_support,
      truncated = isTRUE(info$truncated),
      poles = out_poles,
      range_window = out_rng,
      quantiles = out_q5,
      quantiles_coverage = coverage,
      grid_mass = grid_mass,
      expected_mass = cont_mass_expected,
      style = list(col = "black", lty = 1L, lwd = NULL)
    )
  }
  if (!is.null(spikes)) {
    layers[[length(layers) + 1L]] <- list(
      type = "spike",
      role = "prior",
      group = "prior",
      label = info$short_label,
      data = spikes,
      support = out_axis_support,
      style = list(col = "black", lty = 1L, lwd = NULL)
    )
  }

  pure_spike <- is.null(curves) && !is.null(spikes)
  eff_xlim <- if (!is.null(xlim)) xlim else if (!is.null(prior_range)) out_rng else NULL
  spec <- bt_plot_spec(
    kind = "distribution",
    id = paste0("prior:", info$distribution),
    title = NULL,
    layers = layers,
    axes = list(
      x = list(title = xlab_txt, support = out_axis_support, limits = eff_xlim),
      y = list(title = if (pure_spike) "Probability" else "Density",
               support = if (pure_spike) c(0, 1) else c(0, Inf)),
      y2 = if (!pure_spike && !is.null(spikes)) list(title = "Probability", support = c(0, 1)) else NULL
    ),
    metadata = list(
      source = "bt_law",
      law_info = info,
      transform = if (has_transform) tolower(transform) else "identity",
      pure_spike = pure_spike,
      coverage = coverage,
      tail_iqr = tail_iqr,
      range_info = rng_info
    )
  )
  bt_resolve_layout(spec, xlim = eff_xlim, coverage = coverage, tail_iqr = tail_iqr)
}

plot.bt_law <- function(x, plot_type = "base", ..., as_data = FALSE,
                        xlim = NULL, coverage = 0.999, tail_iqr = 4, n = 1000L,
                        transform = NULL, prior_range = NULL, n_points = NULL) {
  spec <- bt_prepare_plot(x, kind = "prior", n = n, xlim = xlim,
                          coverage = coverage, tail_iqr = tail_iqr,
                          transform = transform, prior_range = prior_range,
                          n_points = n_points)
  if (isTRUE(as_data)) return(spec)
  bt_draw_plot(spec, plot_type = plot_type, ...)
}

lines.bt_law <- function(x, plot_type = "base", ..., as_data = FALSE, xlim = NULL,
                         coverage = 0.999, tail_iqr = 4, n = 1000L,
                         transform = NULL, prior_range = NULL, n_points = NULL) {
  spec <- bt_prepare_plot(x, kind = "prior", n = n, xlim = xlim,
                          coverage = coverage, tail_iqr = tail_iqr,
                          transform = transform, prior_range = prior_range,
                          n_points = n_points)
  if (isTRUE(as_data)) return(spec)
  bt_draw_plot(spec, plot_type = plot_type, ..., add = TRUE)
}
