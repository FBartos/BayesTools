# Declarative, plain-data plot specification (bt_plot_spec), multi-trace
# layout composition (combine_plots), and multi-panel collection
# (bt_plot_collection), forward-compatible with JASP NEO / plotRecipes.

.bt_okabe_ito <- c("#E69F00", "#56B4E9", "#009E73", "#F0E442",
                   "#0072B2", "#D55E00", "#CC79A7", "#999999")

.bt_model_colours <- c(positive = "#3173A2", negative = "#C44932",
                       included = "#303D49", excluded = "#F2F4F6")

#' @rdname bt_plot_core
#' @order 9
bt_palette <- function(n, kind = c("categorical", "continuous", "model")) {
  kind <- match.arg(kind)
  if (kind == "model") return(.bt_model_colours)
  if (!is.numeric(n) || length(n) != 1L || !is.finite(n) || n < 1 || n != floor(n)) {
    .bt_plot_error("Supply a positive integer palette length.", "BayesTools_plot_input")
  }
  n <- as.integer(n)
  if (kind == "continuous") return(grDevices::hcl.colors(n, "Viridis", rev = TRUE))
  if (n == 1L) return("black")
  if (n <= length(.bt_okabe_ito)) return(.bt_okabe_ito[seq_len(n)])
  grDevices::hcl.colors(n, "Dark 3")
}

# Verify that a plot specification contains only plain serializable data:
# no environments, closures, external pointers, language/expression objects,
# S4/S7 objects, or ggplot handles — including recursively across attributes.
.bt_check_plain_data <- function(x, path = "spec") {
  if (is.null(x)) return(invisible(TRUE))
  if (is.environment(x) || is.function(x) || typeof(x) %in% c("externalptr", "pairlist", "bytecode", "promise", "weakref") ||
      is.language(x) || is.expression(x) || is.symbol(x) ||
      isS4(x) || inherits(x, c("ggplot", "S7_object", "formula", "terms"))) {
    .bt_plot_error(paste0("Plot specification field '", path, "' must contain only plain serializable data."),
                   "BayesTools_plot_spec_error")
  }
  at <- attributes(x)
  if (length(at)) {
    for (nm in names(at)) {
      if (nm %in% c("terms", ".Environment")) {
        .bt_plot_error(paste0("Plot specification attribute '", path, "@", nm, "' must contain only plain serializable data."),
                       "BayesTools_plot_spec_error")
      }
      .bt_check_plain_data(at[[nm]], paste0(path, "@", nm))
    }
  }
  if (is.list(x)) {
    raw <- unclass(x)
    nms <- names(raw)
    for (i in seq_along(raw)) {
      child <- if (!is.null(nms) && nzchar(nms[i])) paste0(path, "$", nms[i]) else paste0(path, "[[", i, "]]")
      .bt_check_plain_data(raw[[i]], child)
    }
  }
  invisible(TRUE)
}

.bt_axis_defaults <- function(axis, default_title = NULL, default_support = c(-Inf, Inf)) {
  if (is.null(axis)) axis <- list()
  if (!is.null(axis$gap) && (!is.numeric(axis$gap) || length(axis$gap) != 2L || any(!is.finite(axis$gap)) || axis$gap[1L] >= axis$gap[2L])) {
    .bt_plot_error("Supply the gap of an axis as two increasing finite positions.", "BayesTools_plot_input")
  }
  list(
    title       = if (!is.null(axis$title)) axis$title else default_title,
    support     = if (!is.null(axis$support)) as.numeric(axis$support) else default_support,
    limits      = if (!is.null(axis$limits)) as.numeric(axis$limits) else NULL,
    explicit    = isTRUE(axis$explicit) || !is.null(axis$limits),
    ticks        = if (!is.null(axis$ticks)) as.numeric(axis$ticks) else NULL,
    labels       = if (!is.null(axis$labels)) axis$labels else NULL,
    fixed_ticks  = if (!is.null(axis$fixed_ticks)) as.numeric(axis$fixed_ticks) else NULL,
    fixed_labels = if (!is.null(axis$fixed_labels)) axis$fixed_labels else NULL,
    gap         = if (!is.null(axis$gap)) as.numeric(axis$gap) else NULL,
    scale       = if (!is.null(axis$scale)) as.character(axis$scale)[1L] else "linear",
    transform   = if (!is.null(axis$transform)) as.character(axis$transform)[1L] else "identity",
    reverse     = isTRUE(axis$reverse),
    enclosing      = if (is.null(axis$enclosing)) TRUE else isTRUE(axis$enclosing),
    include_zero   = isTRUE(axis$include_zero),
    include_bounds = if (!is.null(axis$include_bounds)) as.numeric(axis$include_bounds) else NULL,
    range_frame    = if (is.null(axis$range_frame)) TRUE else isTRUE(axis$range_frame),
    categorical = isTRUE(axis$categorical),
    ratio       = if (!is.null(axis$ratio)) as.numeric(axis$ratio) else NULL
  )
}

#' @rdname bt_plot_core
#' @order 10
bt_plot_spec <- function(kind, layers, axes = list(), metadata = list(),
                         id = NULL, title = NULL, legend = NULL,
                         clipping = NULL, layout = NULL) {
  allowed_kinds <- c("distribution", "band", "series", "scatter", "models", "interval", "custom")
  if (!is.character(kind) || length(kind) != 1L || !kind %in% allowed_kinds) {
    .bt_plot_error(paste("Supported plot spec kinds are:", paste(allowed_kinds, collapse = ", ")),
                   "BayesTools_plot_input")
  }
  if (!is.list(layers)) .bt_plot_error("Supply a list of declarative layers.", "BayesTools_plot_input")
  .bt_check_plain_data(title, "title")
  .bt_check_plain_data(layers, "layers")
  .bt_check_plain_data(axes, "axes")
  .bt_check_plain_data(legend, "legend")
  .bt_check_plain_data(clipping, "clipping")
  .bt_check_plain_data(metadata, "metadata")
  .bt_check_plain_data(layout, "layout")

  ax_x <- .bt_axis_defaults(axes$x, default_title = NULL, default_support = c(-Inf, Inf))
  ax_y <- .bt_axis_defaults(axes$y, default_title = NULL, default_support = c(-Inf, Inf))
  ax_y2 <- if (!is.null(axes$y2)) .bt_axis_defaults(axes$y2, default_title = "Probability", default_support = c(0, 1)) else NULL

  if (is.null(legend)) {
    legend <- list(show = NULL, position = "bottom", title = NULL, entries = list())
  }
  if (is.null(clipping)) {
    clipping <- list(y_capped = FALSE, cap_height = NULL, reason = NULL,
                     raw_ymax = NULL, omitted_mass = 0, affected_groups = character(0),
                     cue = "local_dotted")
  }
  if (is.null(layout)) {
    layout <- list(resolved = FALSE, aspect = NULL, preferred_size = NULL)
  }

  structure(list(
    schema   = "bt_plot_spec",
    version  = 1L,
    id       = if (is.null(id)) paste0("bt:", kind) else as.character(id)[1L],
    kind     = kind,
    title    = title,
    layers   = layers,
    axes     = list(x = ax_x, y = ax_y, y2 = ax_y2),
    clipping = clipping,
    legend   = legend,
    metadata = metadata,
    layout   = layout
  ), class = "bt_plot_spec")
}

#' @rdname bt_plot_core
#' @order 11
as_bt_plot_spec <- function(x, ...) UseMethod("as_bt_plot_spec")

#' @rdname bt_plot_core
#' @order 23
as_bt_plot_spec.bt_plot_spec <- function(x, ...) x

#' @rdname bt_plot_core
#' @order 24
as_bt_plot_spec.bt_law <- function(x, ...) bt_prepare_plot(x, kind = "prior", ...)

#' @rdname bt_plot_core
#' @order 25
as_bt_plot_spec.default <- function(x, ...) {
  .bt_plot_error(paste0("Cannot coerce object of class '", paste(class(x), collapse = "', '"),
                        "' to bt_plot_spec."), "BayesTools_plot_method")
}

# Add vertical boundary drops to y = 0 at declared finite truncation endpoints
# when the density at the boundary is strictly positive and within the window.
.bt_add_truncation_drops <- function(df, support, x_limits = NULL) {
  if (is.null(df) || !nrow(df) || is.null(support) || length(support) != 2L) return(df)
  lo <- support[1L]
  hi <- support[2L]
  if (!is.finite(lo) && !is.finite(hi)) return(df)
  groups <- unique(df$group)
  parts <- lapply(groups, function(g) {
    sub <- df[df$group == g, , drop = FALSE]
    if (!nrow(sub)) return(sub)
    fin_x <- sub$x[is.finite(sub$x)]
    if (!length(fin_x)) return(sub)
    span <- diff(range(fin_x))
    tol <- max(1e-6, 2e-3 * max(1, span))
    fin_y <- sub$y[is.finite(sub$y)]
    y_max <- if (length(fin_y)) max(fin_y) else 0
    y_tol <- if (is.finite(y_max) && y_max > 0) 1e-6 * y_max else 0
    if (is.finite(lo) && abs(sub$x[1L] - lo) <= tol && is.finite(sub$y[1L]) && sub$y[1L] > y_tol) {
      if (is.null(x_limits) || lo >= x_limits[1L] - tol) {
        sub <- rbind(data.frame(x = lo, y = 0, group = g, stringsAsFactors = FALSE), sub)
      }
    }
    n <- nrow(sub)
    if (is.finite(hi) && abs(sub$x[n] - hi) <= tol && is.finite(sub$y[n]) && sub$y[n] > y_tol) {
      if (is.null(x_limits) || hi <= x_limits[2L] + tol) {
        sub <- rbind(sub, data.frame(x = hi, y = 0, group = g, stringsAsFactors = FALSE))
      }
    }
    sub
  })
  out <- do.call(rbind, parts)
  rownames(out) <- NULL
  out
}

# Filter declared poles to those visible inside x_vis with an active side entering x_vis.
.bt_visible_poles <- function(poles, x_vis) {
  if (is.null(poles) || !is.data.frame(poles) || !nrow(poles) ||
      is.null(x_vis) || length(x_vis) != 2L || any(!is.finite(x_vis))) {
    return(NULL)
  }
  x_vis <- sort(as.numeric(x_vis))
  x_span <- diff(x_vis)
  if (!is.finite(x_span) || x_span <= 0) return(NULL)
  x_tol <- 1e-6 * max(1, x_span)
  px <- as.numeric(poles$x)
  ps <- if ("side" %in% names(poles)) as.character(poles$side) else rep("both", nrow(poles))
  in_range <- is.finite(px) & px >= x_vis[1L] - x_tol & px <= x_vis[2L] + x_tol
  enters <- ifelse(
    ps == "right", px < x_vis[2L] - x_tol,
    ifelse(ps == "left", px > x_vis[1L] + x_tol,
           (px < x_vis[2L] - x_tol) | (px > x_vis[1L] + x_tol))
  )
  keep <- in_range & enters
  if (!any(keep)) return(NULL)
  out <- poles[keep, , drop = FALSE]
  if (!"side" %in% names(out)) out$side <- "both"
  out
}

# Anchor a curve to (px, Inf) on an active pole side when a finite evaluation grid
# stopped just short of pole_cap so high explicit ylim still renders a clean Cue 4 fade.
.bt_anchor_pole_curve <- function(sub_g, g_poles, pole_cap, x_vis) {
  if (!nrow(sub_g) || is.null(g_poles) || !nrow(g_poles)) return(sub_g)
  x_span <- diff(range(x_vis))
  if (!is.finite(x_span) || x_span <= 0) return(sub_g)
  near_tol <- 0.05 * x_span
  grp <- as.character(sub_g$group[1L])
  for (k in seq_len(nrow(g_poles))) {
    px <- as.numeric(g_poles$x[k])
    ps <- as.character(g_poles$side[k])
    if (ps %in% c("right", "both")) {
      r_idx <- which(is.finite(sub_g$x) & is.finite(sub_g$y) & sub_g$x >= px & sub_g$x <= px + near_tol)
      if (length(r_idx)) {
        r_near <- r_idx[which.min(sub_g$x[r_idx] - px)]
        if (max(sub_g$y[r_idx]) <= pole_cap && sub_g$y[r_near] > 0 && sub_g$x[r_near] > px) {
          ins <- data.frame(x = px, y = Inf, group = grp, stringsAsFactors = FALSE)
          for (nm in setdiff(names(sub_g), names(ins))) ins[[nm]] <- sub_g[[nm]][r_near]
          ins <- ins[names(sub_g)]
          if (r_near == 1L) {
            sub_g <- rbind(ins, sub_g)
          } else {
            sub_g <- rbind(sub_g[seq_len(r_near - 1L), , drop = FALSE], ins, sub_g[r_near:nrow(sub_g), , drop = FALSE])
          }
        }
      }
    }
    if (ps %in% c("left", "both")) {
      l_idx <- which(is.finite(sub_g$x) & is.finite(sub_g$y) & sub_g$x <= px & sub_g$x >= px - near_tol)
      if (length(l_idx)) {
        l_near <- l_idx[which.max(sub_g$x[l_idx])]
        if (max(sub_g$y[l_idx]) <= pole_cap && sub_g$y[l_near] > 0 && sub_g$x[l_near] < px) {
          ins <- data.frame(x = px, y = Inf, group = grp, stringsAsFactors = FALSE)
          for (nm in setdiff(names(sub_g), names(ins))) ins[[nm]] <- sub_g[[nm]][l_near]
          ins <- ins[names(sub_g)]
          if (l_near == nrow(sub_g)) {
            sub_g <- rbind(sub_g, ins)
          } else {
            sub_g <- rbind(sub_g[seq_len(l_near), , drop = FALSE], ins, sub_g[(l_near + 1L):nrow(sub_g), , drop = FALSE])
          }
        }
      }
    }
  }
  rownames(sub_g) <- NULL
  sub_g
}

# Apply Cue 4 clipping to a single distribution line layer.
# - Global cap_h (auto y-cap or numeric y_cap): clips all groups in the layer.
# - Explicit user ylim with default y_cap = "auto" (cap_h = NULL, pole_cap = ylim[2]):
#   keeps smooth non-pole groups solid while fading any group with a visible pole.
.bt_clip_layer_cue4 <- function(draw_df, poles = NULL, x_vis = NULL, cap_h = NULL,
                                pole_cap = NULL, y_floor = 0) {
  if (is.null(draw_df) || !nrow(draw_df)) {
    return(list(data = bt_clip_cue4(NULL, NULL), pole_capped = FALSE))
  }
  if (!"group" %in% names(draw_df)) draw_df$group <- "series"
  if (!is.null(cap_h) && is.finite(cap_h) && cap_h > 0) {
    return(list(data = bt_clip_cue4(draw_df, cap_h, y_floor = y_floor), pole_capped = FALSE))
  }
  vis_poles <- if (!is.null(pole_cap) && is.finite(pole_cap) && pole_cap > 0) {
    .bt_visible_poles(poles, x_vis)
  } else NULL
  if (is.null(vis_poles) || !nrow(vis_poles)) {
    return(list(data = bt_clip_cue4(draw_df, NULL), pole_capped = FALSE))
  }
  has_p_grp <- "group" %in% names(vis_poles)
  groups <- unique(draw_df$group)
  parts <- list()
  seg_offset <- 0L
  any_dotted <- FALSE
  for (g in groups) {
    sub_g <- draw_df[draw_df$group == g, , drop = FALSE]
    g_poles <- if (has_p_grp) {
      vis_poles[is.na(vis_poles$group) | vis_poles$group == g, , drop = FALSE]
    } else {
      vis_poles
    }
    if (nrow(g_poles)) {
      sub_a <- .bt_anchor_pole_curve(sub_g, g_poles, pole_cap, x_vis)
      cg <- bt_clip_cue4(sub_a, pole_cap, y_floor = y_floor)
      if (any(cg$cue == "dotted")) any_dotted <- TRUE
    } else {
      cg <- bt_clip_cue4(sub_g, NULL)
    }
    if (nrow(cg)) {
      cg$segment_id <- as.integer(cg$segment_id) + seg_offset
      seg_offset <- max(cg$segment_id)
      parts[[length(parts) + 1L]] <- cg
    }
  }
  out <- if (length(parts)) {
    res <- do.call(rbind, parts)
    rownames(res) <- NULL
    res
  } else {
    bt_clip_cue4(NULL, NULL)
  }
  list(data = out, pole_capped = any_dotted)
}

# Compute light support-boundary guides (P3) strictly for visible one-sided poles
# located at a finite endpoint of that curve's own continuous support.
# Interior poles (e.g. two-sided ordered-factor poles or interior mixture poles)
# and boundaries outside the explicit x-window receive no guide.
.bt_boundary_guides <- function(layers, x_vis, y_lim, cap_height = NULL, y_cap_disabled = FALSE,
                                fallback_support = c(-Inf, Inf)) {
  empty <- data.frame(x = numeric(0), ymin = numeric(0), ymax = numeric(0),
                      side = character(0), stringsAsFactors = FALSE)
  if (isTRUE(y_cap_disabled) || is.null(x_vis) || length(x_vis) != 2L || any(!is.finite(x_vis)) ||
      is.null(y_lim) || length(y_lim) != 2L || any(!is.finite(y_lim))) {
    return(empty)
  }
  x_vis <- sort(as.numeric(x_vis))
  y_lim <- sort(as.numeric(y_lim))
  y_lo <- max(0, y_lim[1L])
  y_hi <- if (!is.null(cap_height) && is.finite(cap_height) && cap_height > y_lo) {
    min(y_lim[2L], cap_height)
  } else {
    y_lim[2L]
  }
  if (!is.finite(y_hi) || y_hi <= y_lo) return(empty)

  rows <- list()
  for (lay in layers) {
    if (!identical(lay$type, "line")) next
    poles <- lay$poles
    cd <- lay$clipped_data
    if (is.null(poles) || !is.data.frame(poles) || !nrow(poles) ||
        is.null(cd) || !is.data.frame(cd) || !nrow(cd)) next
    sup_l <- if (!is.null(lay$support) && length(lay$support) == 2L) as.numeric(lay$support) else fallback_support
    has_p_grp <- "group" %in% names(poles)
    groups <- unique(cd$group)
    for (g in groups) {
      sub_cd <- cd[cd$group == g, , drop = FALSE]
      if (!any(sub_cd$cue == "dotted")) next
      g_poles <- if (has_p_grp) {
        poles[is.na(poles$group) | poles$group == g, , drop = FALSE]
      } else {
        poles
      }
      if (!nrow(g_poles)) next
      for (k in seq_len(nrow(g_poles))) {
        px <- as.numeric(g_poles$x[k])
        ps <- if ("side" %in% names(g_poles)) as.character(g_poles$side[k]) else "both"
        if (!is.finite(px)) next
        tol_lo <- 1e-9 * max(1, abs(sup_l[1L]))
        tol_hi <- 1e-9 * max(1, abs(sup_l[2L]))
        lower_pole <- identical(ps, "right") && is.finite(sup_l[1L]) && abs(px - sup_l[1L]) <= tol_lo
        upper_pole <- identical(ps, "left")  && is.finite(sup_l[2L]) && abs(px - sup_l[2L]) <= tol_hi
        if (!lower_pole && !upper_pole) next
        # Strict visibility inside mathematical x_vis (never draw outside explicit xlim)
        visible <- if (lower_pole) {
          x_vis[1L] <= px && px < x_vis[2L]
        } else {
          x_vis[1L] < px && px <= x_vis[2L]
        }
        if (!visible) next
        rows[[length(rows) + 1L]] <- data.frame(
          x = px, ymin = y_lo, ymax = y_hi, side = ps, stringsAsFactors = FALSE
        )
      }
    }
  }
  if (!length(rows)) return(empty)
  out <- do.call(rbind, rows)
  # Deduplicate coincident guides within the panel
  x_tol <- 1e-9 * max(1, diff(x_vis))
  keep <- rep(TRUE, nrow(out))
  if (nrow(out) > 1L) {
    for (i in 2:nrow(out)) {
      dup <- which(keep[seq_len(i - 1L)] & abs(out$x[seq_len(i - 1L)] - out$x[i]) <= x_tol)
      if (length(dup)) {
        d0 <- dup[1L]
        out$ymin[d0] <- min(out$ymin[d0], out$ymin[i])
        out$ymax[d0] <- max(out$ymax[d0], out$ymax[i])
        keep[i] <- FALSE
      }
    }
  }
  out <- out[keep, , drop = FALSE]
  rownames(out) <- NULL
  out
}

# Collect layer extents for layout resolution
.bt_layer_x_extent <- function(layer, coverage = NULL, tail_iqr = 4) {
  d <- layer$data
  if (is.null(d) || !nrow(d)) return(numeric(0))
  stored_cov <- if (!is.null(layer$quantiles_coverage)) as.numeric(layer$quantiles_coverage)[1L] else 0.999
  cov_changed <- !is.null(coverage) && abs(coverage - stored_cov) > 1e-12
  sup <- if (!is.null(layer$support)) layer$support else c(-Inf, Inf)

  if (identical(layer$type, "line") && !is.null(d) && nrow(d)) {
    data_rng <- range(d$x[is.finite(d$x)])
    if (cov_changed) {
      if (coverage > stored_cov + 1e-12) {
        .bt_plot_error(
          "Requested coverage exceeds the prepared grid; re-prepare the plot with the desired 'coverage'.",
          "BayesTools_plot_input"
        )
      }
      # Verify the evaluated grid actually retains nearly all continuous probability mass
      # (tail-truncated heavy-tailed grids like Cauchy[-4, 4] cannot be re-integrated accurately).
      exp_m <- if (!is.null(layer$expected_mass) && is.finite(layer$expected_mass) && layer$expected_mass > 0) {
        as.numeric(layer$expected_mass)[1L]
      } else NULL
      obs_m <- if (!is.null(layer$grid_mass) && is.finite(layer$grid_mass)) {
        as.numeric(layer$grid_mass)[1L]
      } else NULL
      if (!is.null(exp_m) && !is.null(obs_m) && obs_m < 0.97 * exp_m) {
        .bt_plot_error(
          "Re-prepare the plot with the desired 'coverage' because this distribution's grid is already tail-truncated.",
          "BayesTools_plot_input"
        )
      }
      alpha <- (1 - coverage) / 2
      q_dyn <- .bt_curve_quantiles(d, c(alpha, 0.25, 0.50, 0.75, 1 - alpha))
      if (!is.null(q_dyn) && all(is.finite(q_dyn))) {
        win <- .bt_half_iqr_window(q_dyn, support = sup, tail_iqr = tail_iqr)
        return(c(max(data_rng[1L], win[1L]), min(data_rng[2L], win[2L])))
      }
    }
    if (!is.null(layer$quantiles) && length(layer$quantiles) == 5L && all(is.finite(layer$quantiles[2:4]))) {
      win <- .bt_half_iqr_window(as.numeric(layer$quantiles), support = sup, tail_iqr = tail_iqr)
      # Never widen display beyond the evaluated curve extent into empty space
      return(c(max(data_rng[1L], win[1L]), min(data_rng[2L], win[2L])))
    }
  }
  if (!is.null(layer$range_window) && length(layer$range_window) == 2L && all(is.finite(layer$range_window))) {
    return(as.numeric(layer$range_window))
  }
  xs <- numeric(0)
  for (col_nm in c("x", "xmin", "xmax", "xend")) {
    if (col_nm %in% names(d)) xs <- c(xs, as.numeric(d[[col_nm]]))
  }
  xs <- xs[is.finite(xs)]
  if (!length(xs)) numeric(0) else range(xs)
}

.bt_layer_y_extent <- function(layer, x_limits = NULL) {
  d <- layer$data
  if (is.null(d) || !nrow(d)) return(numeric(0))
  if (identical(layer$type, "spike") || identical(layer$type, "rug")) return(numeric(0))
  if (!is.null(x_limits) && "x" %in% names(d)) {
    pad <- 1e-6 * max(1, diff(x_limits))
    keep <- is.na(d$x) | (d$x >= x_limits[1L] - pad & d$x <= x_limits[2L] + pad)
    d <- d[keep, , drop = FALSE]
    if (!nrow(d)) return(numeric(0))
  }
  ys <- numeric(0)
  for (col_nm in c("y", "ymin", "ymax", "yend", "low", "high", "lower", "upper", "y_lCI", "y_uCI")) {
    if (col_nm %in% names(d)) ys <- c(ys, as.numeric(d[[col_nm]]))
  }
  ys <- ys[is.finite(ys)]
  if (!length(ys)) numeric(0) else range(ys)
}

#' @rdname bt_plot_core
#' @order 12
bt_resolve_layout <- function(spec, xlim = NULL, ylim = NULL, ylim2 = NULL,
                              y_cap = "auto", coverage = NULL, tail_iqr = 4,
                              x_range = c("union", "posterior"), legend = NULL) {
  spec <- as_bt_plot_spec(spec)
  x_range <- match.arg(x_range)
  if (!is.null(coverage)) .bt_validate_range_controls(coverage, tail_iqr)
  else .bt_validate_range_controls(0.999, tail_iqr)

  layers <- spec$layers
  line_idx <- which(vapply(layers, function(l) identical(l$type, "line"), logical(1)))
  spike_idx <- which(vapply(layers, function(l) identical(l$type, "spike"), logical(1)))
  any_curves <- length(line_idx) > 0L
  any_spikes <- length(spike_idx) > 0L
  is_dist <- identical(spec$kind, "distribution")
  pure_spike <- is_dist && !any_curves && any_spikes
  dual <- is_dist && any_curves && any_spikes

  # 1. Resolve x-axis support, limits, and enclosing pretty ticks
  x_ax <- spec$axes$x
  x_sup <- x_ax$support
  if (is.null(x_sup) || length(x_sup) != 2L) x_sup <- c(-Inf, Inf)
  # Ensure all declared structural atoms lie within the effective axis support
  if (any_spikes) {
    sp_xs <- unlist(lapply(layers[spike_idx], function(l) as.numeric(l$data$x)), use.names = FALSE)
    sp_xs <- sp_xs[is.finite(sp_xs)]
    if (length(sp_xs)) {
      x_sup <- c(min(x_sup[1L], min(sp_xs)), max(x_sup[2L], max(sp_xs)))
      x_ax$support <- x_sup
    }
  }

  user_xlim <- !is.null(xlim)
  if (user_xlim) {
    if (!is.numeric(xlim) || length(xlim) != 2L || any(!is.finite(xlim)) || xlim[1L] == xlim[2L]) {
      .bt_plot_error("Supply two distinct finite numeric values for 'xlim'.", "BayesTools_plot_input")
    }
    x_ax$reverse <- xlim[1L] > xlim[2L]
    x_window <- sort(as.numeric(xlim))
    x_ax$explicit <- TRUE
  } else if (isTRUE(x_ax$explicit) && !is.null(x_ax$limits)) {
    x_window <- sort(as.numeric(x_ax$limits))
  } else if (is_dist) {
    # Union of IQR-capped prior and posterior windows by default ("posterior"
    # remains explicit opt-in), ALWAYS unioned with ALL spike/atom locations
    # (so prior point-null spikes at 0 are never dropped off-window).
    roles <- vapply(layers, function(l) if (!is.null(l$role)) l$role else "primary", character(1))
    has_post <- any(roles == "posterior")
    anchor_idx <- if (x_range == "posterior" && has_post) {
      union(which(roles == "posterior"), spike_idx)
    } else {
      seq_along(layers)
    }
    xs <- unlist(lapply(layers[anchor_idx], .bt_layer_x_extent, coverage = coverage, tail_iqr = tail_iqr),
                 use.names = FALSE)
    xs <- xs[is.finite(xs)]
    if (!length(xs)) {
      xs <- unlist(lapply(layers, .bt_layer_x_extent, coverage = coverage, tail_iqr = tail_iqr),
                   use.names = FALSE)
      xs <- xs[is.finite(xs)]
    }
    if (!length(xs)) {
      x_window <- if (all(is.finite(x_sup))) x_sup else c(-1, 1)
    } else {
      x_window <- range(xs)
      if (diff(x_window) <= 1e-12 * max(1, abs(x_window[1L]))) {
        x_window <- bt_distribution_range(atoms = x_window[1L], support = x_sup,
                                          coverage = if (is.null(coverage)) 0.999 else coverage,
                                          tail_iqr = tail_iqr)$limits
      }
    }
  } else {
    xs <- unlist(lapply(layers, .bt_layer_x_extent, coverage = coverage, tail_iqr = tail_iqr),
                 use.names = FALSE)
    xs <- xs[is.finite(xs)]
    x_window <- if (length(xs)) range(xs) else c(0, 1)
  }

  if (isTRUE(x_ax$categorical) || (isTRUE(spec$metadata$fixed_x_ticks) && (!is.null(x_ax$fixed_ticks) || !is.null(x_ax$ticks)))) {
    # Persist full fixed tick mapping separately from zoomed visible ticks
    if (is.null(x_ax$fixed_ticks) && !is.null(x_ax$ticks)) {
      x_ax$fixed_ticks <- x_ax$ticks
      x_ax$fixed_labels <- if (!is.null(x_ax$labels)) x_ax$labels else .bt_format_ticks(x_ax$ticks)
    }
    full_t <- if (!is.null(x_ax$fixed_ticks)) x_ax$fixed_ticks else x_ax$ticks
    full_l <- if (!is.null(x_ax$fixed_labels)) x_ax$fixed_labels else .bt_format_ticks(full_t)
    if (user_xlim) {
      keep_t <- full_t >= x_window[1L] - 1e-9 * max(1, diff(x_window)) &
        full_t <= x_window[2L] + 1e-9 * max(1, diff(x_window))
      if (any(keep_t)) {
        x_ax$ticks <- full_t[keep_t]
        x_ax$labels <- full_l[keep_t]
      } else {
        x_ax$ticks <- numeric(0)
        x_ax$labels <- character(0)
      }
      x_ax$limits <- x_window
    } else {
      x_ax$ticks <- full_t
      x_ax$labels <- full_l
      if (is.null(x_ax$limits)) x_ax$limits <- x_window
    }
  } else if (user_xlim || isTRUE(x_ax$explicit)) {
    # User explicitly pinned xlim: keep exact user limits and compute nice interior ticks
    x_pretty <- bt_pretty_axes(x_window, support = c(-Inf, Inf), enclose = FALSE)
    x_ax$ticks <- x_pretty$ticks
    x_ax$labels <- x_pretty$labels
    x_ax$limits <- x_window
  } else {
    x_pretty <- bt_pretty_axes(x_window, support = x_sup, include_zero = isTRUE(x_ax$include_zero))
    x_ax$ticks <- x_pretty$ticks
    x_ax$labels <- x_pretty$labels
    x_ax$limits <- x_pretty$limits
  }

  # 2. Prepare distribution curves: add truncation drops at finite support boundaries
  # and collect visible curves + declared poles for y-cap resolution.
  x_vis <- range(x_ax$limits)
  all_curves <- list()
  all_poles <- list()
  central_x <- list()
  for (idx in seq_along(layers)) {
    lay <- layers[[idx]]
    if (identical(lay$type, "line") && is_dist && !is.null(lay$data) && nrow(lay$data)) {
      raw_df <- lay$data
      # Ensure group column exists
      if (!"group" %in% names(raw_df)) {
        raw_df$group <- if (!is.null(lay$group)) lay$group else paste0("layer_", idx)
      }
      if (!isTRUE(lay$skip_drops)) {
        sup_l <- if (!is.null(lay$support)) lay$support else x_sup
        # Only drop when actually truncated or finite support boundary has positive density
        # (and not at a declared pole where density -> Inf)
        drop_sup <- sup_l
        if (!is.null(lay$poles) && is.data.frame(lay$poles) && nrow(lay$poles)) {
          if (is.finite(drop_sup[1L]) && any(abs(lay$poles$x - drop_sup[1L]) < 1e-9)) drop_sup[1L] <- -Inf
          if (is.finite(drop_sup[2L]) && any(abs(lay$poles$x - drop_sup[2L]) < 1e-9)) drop_sup[2L] <- Inf
        }
        draw_df <- .bt_add_truncation_drops(raw_df, drop_sup, x_limits = x_vis)
      } else {
        draw_df <- raw_df
      }
      draw_df <- .bt_clip_curve_x(draw_df, x_vis)
      layers[[idx]]$draw_data <- draw_df
      vis <- draw_df
      if (nrow(vis)) {
        vis$group <- paste0("L", idx, "::", vis$group)
        all_curves[[length(all_curves) + 1L]] <- vis[, c("x", "y", "group"), drop = FALSE]
        if (!is.null(lay$quantiles) && length(lay$quantiles) == 5L && all(is.finite(lay$quantiles[c(2L, 4L)]))) {
          central_x[[vis$group[1L]]] <- as.numeric(lay$quantiles[c(2L, 4L)])
        }
      }
      if (!is.null(lay$poles) && is.data.frame(lay$poles) && nrow(lay$poles)) {
        p_df <- lay$poles
        p_grp <- if ("group" %in% names(p_df) && !anyNA(p_df$group)) p_df$group else unique(draw_df$group)[1L]
        p_df$group <- paste0("L", idx, "::", p_grp)
        all_poles[[length(all_poles) + 1L]] <- p_df
      }
    }
  }
  combined_curves <- if (length(all_curves)) do.call(rbind, all_curves) else NULL
  combined_poles <- if (length(all_poles)) do.call(rbind, all_poles) else NULL

  # 3. Resolve primary y-axis and two-regime y-cap (BEFORE secondary probability axis)
  y_ax <- spec$axes$y
  y_sup <- if (!is.null(y_ax$support)) y_ax$support else if (is_dist) c(0, Inf) else c(-Inf, Inf)
  user_ylim <- !is.null(ylim)
  clip_info <- list(y_capped = FALSE, cap_height = NULL, reason = NULL,
                    raw_ymax = NULL, omitted_mass = 0, affected_groups = character(0),
                    cue = "local_dotted")

  if (pure_spike) {
    y_ax$title <- if (!is.null(y_ax$title) && !identical(y_ax$title, "Density")) y_ax$title else "Probability"
    y_ax$support <- c(0, 1)
    lim_use <- if (!is.null(ylim2)) ylim2 else if (user_ylim) ylim else c(0, 1)
    if (!is.numeric(lim_use) || length(lim_use) != 2L || any(!is.finite(lim_use)) || lim_use[1L] >= lim_use[2L]) {
      .bt_plot_error("Supply increasing finite probability limits.", "BayesTools_plot_input")
    }
    y_pretty <- bt_pretty_axes(lim_use, support = c(0, 1), enclose = !(user_ylim || !is.null(ylim2)))
    y_ax$ticks <- y_pretty$ticks
    y_ax$labels <- y_pretty$labels
    y_ax$limits <- if (user_ylim || !is.null(ylim2)) lim_use else y_pretty$limits
    if (user_ylim || !is.null(ylim2)) y_ax$explicit <- TRUE
    spec$axes$y2 <- NULL
    x_tol <- 1e-9 * max(1, diff(x_vis))
    for (idx in spike_idx) {
      d <- layers[[idx]]$data
      if (!is.null(d) && nrow(d) && "x" %in% names(d)) {
        d <- d[is.finite(d$x) & d$x >= x_vis[1L] - x_tol & d$x <= x_vis[2L] + x_tol, , drop = FALSE]
      }
      d$y <- d$mass
      layers[[idx]]$draw_data <- d
    }
  } else if (is_dist) {
    raw_ymax <- if (!is.null(combined_curves) && any(is.finite(combined_curves$y))) {
      max(combined_curves$y[is.finite(combined_curves$y)])
    } else 1
    clip_info$raw_ymax <- raw_ymax

    if (user_ylim) {
      if (!is.numeric(ylim) || length(ylim) != 2L || any(!is.finite(ylim)) || ylim[1L] >= ylim[2L]) {
        .bt_plot_error("Supply two increasing finite values for 'ylim'.", "BayesTools_plot_input")
      }
      y_pretty <- bt_pretty_axes(ylim, support = c(-Inf, Inf), enclose = FALSE)
      y_ax$ticks <- y_pretty$ticks
      y_ax$labels <- y_pretty$labels
      y_ax$limits <- as.numeric(ylim)
      y_ax$explicit <- TRUE
      if (is.numeric(y_cap) && length(y_cap) == 1L && is.finite(y_cap) &&
          is.finite(raw_ymax) && raw_ymax > min(ylim[2L], y_cap)) {
        clip_info$y_capped <- TRUE
        clip_info$cap_height <- min(ylim[2L], y_cap)
        clip_info$reason <- "user_cap"
      }
    } else {
      cap <- bt_resolve_ycap(combined_curves, poles = combined_poles, y_cap = y_cap,
                             x_limits = x_vis, central_x = if (length(central_x)) central_x else NULL)
      if (isTRUE(cap$capped)) {
        y_pretty <- bt_pretty_axes(c(0, cap$cap_height), support = c(0, Inf), include_zero = TRUE)
        final_cap <- max(y_pretty$ticks)
        # Snap cap flush to max(y_ticks); if raw_ymax is actually <= final_cap, no clip needed
        if (is.finite(raw_ymax) && raw_ymax > final_cap) {
          clip_info$y_capped <- TRUE
          clip_info$cap_height <- final_cap
          clip_info$reason <- cap$reason
          clip_info$omitted_mass <- cap$omitted_mass
          clip_info$affected_groups <- cap$affected_groups
        }
        y_ax$ticks <- y_pretty$ticks
        y_ax$labels <- y_pretty$labels
        y_ax$limits <- y_pretty$limits
      } else {
        # Ensure at least a tiny headroom so curves stay cleanly enclosed by pretty ticks
        y_hi <- if (is.finite(raw_ymax) && raw_ymax > 0) raw_ymax else 1
        y_pretty <- bt_pretty_axes(c(0, y_hi), support = c(0, Inf), include_zero = TRUE)
        y_ax$ticks <- y_pretty$ticks
        y_ax$labels <- y_pretty$labels
        y_ax$limits <- y_pretty$limits
      }
    }

    # Apply Cue 4 pre-splitting unconditionally so re-resolving outside support
    # clears any stale clipped_data from an earlier layout pass.
    # Under explicit user ylim with default y_cap = "auto", keep smooth curves
    # solid while still fading genuine visible poles that diverge past ylim[2].
    cap_h <- if (isTRUE(clip_info$y_capped)) clip_info$cap_height else NULL
    pole_ylim_cap <- if (user_ylim && identical(y_cap, "auto") && y_ax$limits[2L] > 0) y_ax$limits[2L] else NULL
    y_floor_use <- y_ax$limits[1L]
    any_pole_ylim <- FALSE
    for (idx in line_idx) {
      draw_df <- layers[[idx]]$draw_data
      res_clip <- .bt_clip_layer_cue4(
        draw_df,
        poles = layers[[idx]]$poles,
        x_vis = x_vis,
        cap_h = cap_h,
        pole_cap = pole_ylim_cap,
        y_floor = y_floor_use
      )
      layers[[idx]]$clipped_data <- res_clip$data
      if (isTRUE(res_clip$pole_capped)) any_pole_ylim <- TRUE
    }
    if (any_pole_ylim && !isTRUE(clip_info$y_capped)) {
      clip_info$y_capped <- TRUE
      clip_info$cap_height <- pole_ylim_cap
      clip_info$reason <- "pole_ylim"
      clip_info$pole_only <- TRUE
    }
  } else {
    # Non-distribution plots (band, series, scatter, interval, etc.)
    if (user_ylim) {
      y_window <- as.numeric(ylim)
      y_ax$reverse <- y_window[1L] > y_window[2L]
      y_rng <- sort(y_window)
      if (isTRUE(y_ax$categorical) && !is.null(y_ax$ticks)) {
        # the visible categories keep their labels, also after another zoom
        if (is.null(y_ax$fixed_ticks)) {
          y_ax$fixed_ticks <- y_ax$ticks
          y_ax$fixed_labels <- if (!is.null(y_ax$labels)) y_ax$labels else .bt_format_ticks(y_ax$ticks)
        }
        shown <- y_ax$fixed_ticks >= y_rng[1L] & y_ax$fixed_ticks <= y_rng[2L]
        y_ax$ticks <- y_ax$fixed_ticks[shown]
        y_ax$labels <- y_ax$fixed_labels[shown]
      } else {
        y_pretty <- bt_pretty_axes(y_rng, support = c(-Inf, Inf), enclose = FALSE)
        y_ax$ticks <- y_pretty$ticks
        y_ax$labels <- y_pretty$labels
      }
      y_ax$limits <- y_rng
      y_ax$explicit <- TRUE
    } else if (isTRUE(y_ax$explicit) && !is.null(y_ax$limits)) {
      y_rng <- sort(as.numeric(y_ax$limits))
      if (is.null(y_ax$ticks)) {
        y_pretty <- bt_pretty_axes(y_rng, support = y_sup, enclose = FALSE)
        y_ax$ticks <- y_pretty$ticks
        y_ax$labels <- y_pretty$labels
        y_ax$limits <- y_rng
      }
    } else {
      y_layers <- if (identical(spec$metadata$y_anchor, "primary")) {
        non_prior <- layers[!vapply(layers, function(l) identical(l$role, "prior"), logical(1))]
        if (length(non_prior)) non_prior else layers
      } else {
        layers
      }
      ys <- unlist(lapply(y_layers, .bt_layer_y_extent, x_limits = x_vis), use.names = FALSE)
      if (!is.null(y_ax$include_bounds) && length(y_ax$include_bounds) >= 2L) {
        ys <- c(ys, y_ax$include_bounds[is.finite(y_ax$include_bounds)])
      }
      ys <- ys[is.finite(ys)]
      y_rng <- if (length(ys)) range(ys) else c(0, 1)
      y_pretty <- bt_pretty_axes(y_rng, support = y_sup,
                                 include_zero = is.finite(y_sup[1L]) && y_sup[1L] == 0)
      y_ax$ticks <- y_pretty$ticks
      y_ax$labels <- y_pretty$labels
      y_ax$limits <- y_pretty$limits
    }
    for (idx in line_idx) {
      d <- layers[[idx]]$data
      if (!is.null(d) && nrow(d)) {
        if (!"group" %in% names(d)) d$group <- if (!is.null(layers[[idx]]$group)) layers[[idx]]$group else paste0("layer_", idx)
        layers[[idx]]$clipped_data <- bt_clip_cue4(d, NULL)
      } else {
        layers[[idx]]$clipped_data <- bt_clip_cue4(NULL, NULL)
      }
    }
  }

  # 4. Resolve secondary probability axis AFTER primary y ticks are finalized.
  # Unless ylim2 is explicitly pinned (e.g. ylim2 = c(0, 1)), scale the right
  # probability axis to enclose the highest visible spike mass and position that
  # spike ~10% above the highest displayed density (so infinite point-mass spikes
  # visibly clear the continuous curve).
  y2_ax <- spec$axes$y2
  if (dual) {
    if (is.null(y2_ax)) y2_ax <- .bt_axis_defaults(NULL, default_title = "Probability", default_support = c(0, 1))
    y_top <- max(y_ax$ticks, y_ax$limits[2L])
    x_tol <- 1e-9 * max(1, diff(x_vis))
    vis_spikes <- lapply(spike_idx, function(idx) {
      d <- layers[[idx]]$data
      if (!is.null(d) && nrow(d) && "x" %in% names(d)) {
        d <- d[is.finite(d$x) & d$x >= x_vis[1L] - x_tol & d$x <= x_vis[2L] + x_tol, , drop = FALSE]
      }
      d
    })
    if (!is.null(ylim2)) {
      if (!is.numeric(ylim2) || length(ylim2) != 2L || any(!is.finite(ylim2)) || ylim2[1L] >= ylim2[2L]) {
        .bt_plot_error("Supply increasing finite limits for 'ylim2'.", "BayesTools_plot_input")
      }
      n_y <- length(y_ax$ticks)
      if (abs(ylim2[1L]) < 1e-9 && abs(ylim2[2L] - 1) < 1e-9 &&
          n_y >= 2L && n_y %in% c(2L, 3L, 5L, 6L, 9L, 11L) &&
          abs(y_ax$limits[1L]) < 1e-9 && abs(max(y_ax$ticks) - y_ax$limits[2L]) < 1e-9) {
        y2_ax$ticks <- as.numeric(seq(0, 1, length.out = n_y))
      } else {
        y2_pretty <- bt_pretty_axes(ylim2, support = c(0, 1), enclose = FALSE)
        y2_ax$ticks <- y2_pretty$ticks
      }
      y2_ax$labels <- .bt_format_ticks(y2_ax$ticks)
      y2_ax$limits <- as.numeric(ylim2)
      y2_ax$explicit <- TRUE
      p_top <- max(y2_ax$ticks, y2_ax$limits[2L])
      ratio <- if (is.finite(y_top) && is.finite(p_top) && p_top > 0) y_top / p_top else 1
    } else {
      spike_masses <- unlist(lapply(vis_spikes, function(d) as.numeric(d$mass)), use.names = FALSE)
      spike_masses <- spike_masses[is.finite(spike_masses) & spike_masses > 0]
      p_max <- if (length(spike_masses)) max(spike_masses) else 0
      d_vis <- if (isTRUE(clip_info$y_capped) && is.finite(clip_info$cap_height)) {
        clip_info$cap_height
      } else if (is.finite(raw_ymax) && raw_ymax > 0) {
        min(raw_ymax, y_top)
      } else {
        y_top
      }
      if (p_max > 0) {
        y2_pretty <- bt_pretty_axes(c(0, p_max), support = c(0, 1), include_zero = TRUE)
        y2_ax$ticks <- y2_pretty$ticks
        y2_ax$labels <- y2_pretty$labels
        y2_ax$limits <- y2_pretty$limits
        p_top <- max(y2_ax$ticks, y2_ax$limits[2L])
        # When ylim was explicitly pinned by the user, map [0, p_top] strictly
        # inside [0, y_top] so explicit ylim is never expanded past the user's cap.
        ratio <- if (user_ylim) {
          if (is.finite(y_top) && is.finite(p_top) && p_top > 0) y_top / p_top else 1
        } else {
          max(1.10 * d_vis / p_max, 1.10 * y_top / p_top)
        }
      } else {
        y2_pretty <- bt_pretty_axes(c(0, 1), support = c(0, 1), include_zero = TRUE)
        y2_ax$ticks <- y2_pretty$ticks
        y2_ax$labels <- y2_pretty$labels
        y2_ax$limits <- y2_pretty$limits
        ratio <- if (is.finite(y_top) && y_top > 0) y_top else 1
      }
    }
    y2_ax$ratio <- ratio
    for (k in seq_along(spike_idx)) {
      idx <- spike_idx[k]
      d <- vis_spikes[[k]]
      d$y <- d$mass * ratio
      layers[[idx]]$draw_data <- d
    }
  } else if (!pure_spike) {
    y2_ax <- NULL
  }

  # 5. Resolve legend defaults (off for single-series even with prior; on for multi-series)
  leg <- spec$legend
  primary_groups <- unique(unlist(lapply(layers, function(l) {
    if (identical(l$role, "prior") || identical(l$type, "reference") || identical(l$type, "rug")) return(character(0))
    if (!is.null(l$data) && "group" %in% names(l$data)) as.character(unique(l$data$group)) else l$group
  }), use.names = FALSE))
  has_prior <- any(vapply(layers, function(l) identical(l$role, "prior"), logical(1)))
  if (!is.null(legend)) {
    leg$show <- isTRUE(legend)
  } else if (is.null(leg$show)) {
    leg$show <- length(primary_groups) > 1L
  }
  if (!length(leg$entries)) {
    if (length(primary_groups) > 1L) {
      # Build entries from primary layers
      pal <- bt_palette(length(primary_groups), "categorical")
      leg$entries <- lapply(seq_along(primary_groups), function(i) {
        g <- primary_groups[i]
        # Look up colour from matching layer style if set
        col_g <- pal[i]
        lty_g <- 1L
        for (l in layers) {
          if (!identical(l$role, "prior") && identical(l$group, g) && !is.null(l$style$col)) {
            col_g <- l$style$col[1L]
            if (!is.null(l$style$lty)) lty_g <- l$style$lty[1L]
            break
          }
        }
        list(label = g, col = col_g, lty = lty_g, role = "primary")
      })
    } else if (isTRUE(leg$show) && has_prior && length(primary_groups) == 1L) {
      post_col <- "black"
      prior_col <- "grey55"
      prior_lty <- 1L
      for (l in layers) {
        if (identical(l$role, "posterior") && !is.null(l$style$col)) post_col <- l$style$col[1L]
        if (identical(l$role, "prior") && !is.null(l$style$col)) {
          prior_col <- l$style$col[1L]
          if (!is.null(l$style$lty)) prior_lty <- l$style$lty[1L]
        }
      }
      leg$entries <- list(
        list(label = "Posterior", col = post_col, lty = 1L, role = "posterior"),
        list(label = "Prior", col = prior_col, lty = prior_lty, role = "prior")
      )
    }
  }

  spec$layers <- layers
  spec$guides <- if (is_dist) {
    .bt_boundary_guides(
      layers = layers,
      x_vis = x_vis,
      y_lim = y_ax$limits,
      cap_height = if (isTRUE(clip_info$y_capped)) clip_info$cap_height else NULL,
      y_cap_disabled = isFALSE(y_cap) || identical(y_cap, "none"),
      fallback_support = x_sup
    )
  } else {
    data.frame(x = numeric(0), ymin = numeric(0), ymax = numeric(0),
               side = character(0), stringsAsFactors = FALSE)
  }
  spec$axes <- list(x = x_ax, y = y_ax, y2 = y2_ax)
  spec$clipping <- clip_info
  spec$legend <- leg
  spec$metadata$pure_spike <- pure_spike
  spec$metadata$dual_axis <- dual
  spec$layout$resolved <- TRUE
  spec$layout$request <- list(
    xlim = if (user_xlim) as.numeric(xlim) else NULL,
    ylim = if (user_ylim) as.numeric(ylim) else NULL,
    ylim2 = if (!is.null(ylim2)) as.numeric(ylim2) else NULL,
    y_cap = y_cap,
    coverage = coverage,
    tail_iqr = tail_iqr,
    x_range = x_range
  )
  spec
}

#' @rdname bt_plot_core
#' @order 13
combine_plots <- function(..., x_range = "union", y_cap = "auto",
                          xlim = NULL, ylim = NULL, ylim2 = NULL, labels = NULL) {
  inputs <- list(...)
  if (length(inputs) == 1L && is.list(inputs[[1L]]) && !inherits(inputs[[1L]], "bt_plot_spec") &&
      !inherits(inputs[[1L]], "bt_law") && !inherits(inputs[[1L]], "RoBMA_plot_data")) {
    inputs <- inputs[[1L]]
  }
  if (length(inputs) < 2L) {
    .bt_plot_error("Supply at least two plot objects to combine_plots().", "BayesTools_plot_input")
  }
  specs <- lapply(inputs, as_bt_plot_spec)
  kinds <- unique(vapply(specs, `[[`, character(1), "kind"))
  if (length(kinds) != 1L) {
    .bt_plot_error(paste("Cannot combine incompatible plot kinds:", paste(kinds, collapse = ", ")),
                   "BayesTools_plot_input")
  }

  # Fixed non-linear x-axes (e.g., rescaled weightfunction cutoffs) must agree exactly across inputs
  fixed_flags <- vapply(specs, function(s) isTRUE(s$metadata$fixed_x_ticks), logical(1))
  fixed_x <- any(fixed_flags)
  if (fixed_x) {
    if (!all(fixed_flags)) {
      .bt_plot_error("Cannot combine plots with fixed x-axis coordinate mappings and linear x-axis plots.",
                     "BayesTools_plot_input")
    }
    ref_ticks <- if (!is.null(specs[[1L]]$axes$x$fixed_ticks)) specs[[1L]]$axes$x$fixed_ticks else specs[[1L]]$axes$x$ticks
    ref_labels <- if (!is.null(specs[[1L]]$axes$x$fixed_labels)) specs[[1L]]$axes$x$fixed_labels else specs[[1L]]$axes$x$labels
    for (i in seq_along(specs)[-1L]) {
      ti <- if (!is.null(specs[[i]]$axes$x$fixed_ticks)) specs[[i]]$axes$x$fixed_ticks else specs[[i]]$axes$x$ticks
      li <- if (!is.null(specs[[i]]$axes$x$fixed_labels)) specs[[i]]$axes$x$fixed_labels else specs[[i]]$axes$x$labels
      if (length(ti) != length(ref_ticks) || any(abs(ti - ref_ticks) > 1e-9) ||
          !identical(as.character(li), as.character(ref_labels)) ||
          !isTRUE(all.equal(specs[[i]]$axes$x$gap, specs[[1L]]$axes$x$gap))) {
        .bt_plot_error("Cannot combine plots with different fixed x-axis coordinate mappings (e.g., different cutoffs).",
                       "BayesTools_plot_input")
      }
    }
  }

  if (!is.null(labels)) {
    if (!is.character(labels) || length(labels) != length(specs) || anyNA(labels) || any(!nzchar(labels))) {
      .bt_plot_error("Supply one nonempty character label per combined plot.", "BayesTools_plot_input")
    }
  } else {
    raw_lbls <- vapply(seq_along(specs), function(i) {
      s <- specs[[i]]
      if (!is.null(s$title) && is.character(s$title) && nzchar(s$title[1L])) return(s$title[1L])
      if (!is.null(s$axes$x$title) && is.character(s$axes$x$title) && nzchar(s$axes$x$title[1L])) {
        return(s$axes$x$title[1L])
      }
      paste0("Series ", i)
    }, character(1))
    labels <- make.unique(raw_lbls, sep = " ")
  }

  # Discover distinct primary series per input so multi-series inputs preserve identity
  spec_groups <- lapply(specs, function(s) {
    has_post <- any(vapply(s$layers, function(z) identical(z$role, "posterior"), logical(1)))
    grps <- unique(unlist(lapply(s$layers, function(l) {
      r <- if (is.null(l$role) || (identical(l$role, "prior") && !has_post)) "primary" else l$role
      if (identical(r, "prior") || identical(l$type, "reference") || identical(l$type, "rug")) return(character(0))
      if (!is.null(l$data) && "group" %in% names(l$data)) as.character(unique(l$data$group))
      else if (!is.null(l$group)) as.character(l$group)[1L]
      else "series"
    }), use.names = FALSE))
    if (!length(grps)) "series" else grps
  })
  series_keys <- unlist(lapply(seq_along(specs), function(i) {
    gs <- spec_groups[[i]]
    if (length(gs) == 1L) labels[i] else paste0(labels[i], ": ", gs)
  }), use.names = FALSE)
  pal <- stats::setNames(bt_palette(length(series_keys), "categorical"), series_keys)

  merged_layers <- list()
  leg_entries <- list()
  seen_leg <- character(0)
  x_sups <- lapply(specs, function(s) s$axes$x$support)
  y_sups <- lapply(specs, function(s) s$axes$y$support)
  merged_x_sup <- c(min(vapply(x_sups, `[[`, numeric(1), 1L)),
                    max(vapply(x_sups, `[[`, numeric(1), 2L)))
  merged_y_sup <- c(min(vapply(y_sups, `[[`, numeric(1), 1L)),
                    max(vapply(y_sups, `[[`, numeric(1), 2L)))

  for (i in seq_along(specs)) {
    s <- specs[[i]]
    has_post <- any(vapply(s$layers, function(z) identical(z$role, "posterior"), logical(1)))
    gs <- spec_groups[[i]]
    multi_g <- length(gs) > 1L
    map_grp <- if (multi_g) stats::setNames(paste0(labels[i], ": ", gs), gs) else stats::setNames(labels[i], gs)

    for (lay in s$layers) {
      lay$draw_data <- NULL
      lay$clipped_data <- NULL
      if (is.null(lay$role) || (identical(lay$role, "prior") && !has_post)) {
        lay$role <- "primary"
      }
      if (identical(lay$type, "reference") || identical(lay$type, "rug")) {
        merged_layers[[length(merged_layers) + 1L]] <- lay
        next
      }
      if (!identical(lay$role, "prior")) {
        if (!is.null(lay$data) && nrow(lay$data) && "group" %in% names(lay$data)) {
          old_g <- as.character(lay$data$group)
          new_g <- ifelse(old_g %in% names(map_grp), unname(map_grp[old_g]), labels[i])
          lay$data$group <- new_g
          u_new <- unique(new_g)
          lay$group <- if (length(u_new) == 1L) u_new[1L] else NULL
          col_map <- pal[u_new]
        } else {
          old_g <- if (!is.null(lay$group)) as.character(lay$group)[1L] else gs[1L]
          new_g <- if (old_g %in% names(map_grp)) unname(map_grp[old_g]) else labels[i]
          lay$group <- new_g
          if (!is.null(lay$data) && nrow(lay$data)) lay$data$group <- new_g
          col_map <- pal[new_g]
        }
        if (is.null(lay$style)) lay$style <- list()
        raw_col <- if (!is.null(lay$style$col)) unname(as.character(lay$style$col)) else NULL
        if (multi_g || is.null(raw_col) || all(raw_col == "black")) {
          lay$style$col <- if (length(col_map) == 1L) unname(col_map[1L]) else col_map
        }
        lay_lty <- if (!is.null(lay$style$lty)) unname(lay$style$lty)[1L] else 1L
        for (nm in names(col_map)) {
          if (!nm %in% seen_leg) {
            seen_leg <- c(seen_leg, nm)
            c_use <- if (is.character(lay$style$col) && !is.null(names(lay$style$col)) && nm %in% names(lay$style$col)) {
              unname(lay$style$col[nm])
            } else if (length(lay$style$col) == 1L) {
              unname(as.character(lay$style$col)[1L])
            } else {
              unname(col_map[nm])
            }
            leg_entries[[length(leg_entries) + 1L]] <- list(label = nm, col = c_use, lty = lay_lty, role = "primary")
          }
        }
      } else {
        if (!is.null(lay$data) && nrow(lay$data) && "group" %in% names(lay$data)) {
          old_g <- as.character(lay$data$group)
          base_g <- ifelse(old_g %in% names(map_grp), unname(map_grp[old_g]), labels[i])
          new_g <- paste0(base_g, " (prior)")
          lay$data$group <- new_g
          u_base <- unique(base_g)
          u_new <- paste0(u_base, " (prior)")
          lay$group <- if (length(u_new) == 1L) u_new[1L] else NULL
          pcols <- stats::setNames(unname(pal[u_base]), u_new)
        } else {
          old_g <- if (!is.null(lay$group)) as.character(lay$group)[1L] else gs[1L]
          base_g <- if (old_g %in% names(map_grp)) unname(map_grp[old_g]) else labels[i]
          new_g <- paste0(base_g, " (prior)")
          lay$group <- new_g
          if (!is.null(lay$data) && nrow(lay$data)) lay$data$group <- new_g
          pcols <- unname(pal[base_g])
        }
        if (is.null(lay$style)) lay$style <- list()
        lay$style$col <- if (length(pcols) == 1L) unname(pcols[1L]) else pcols
        lay$style$lty <- 2L
      }
      merged_layers[[length(merged_layers) + 1L]] <- lay
    }
  }

  has_any_spike <- any(vapply(merged_layers, function(l) identical(l$type, "spike"), logical(1)))
  has_any_line <- any(vapply(merged_layers, function(l) identical(l$type, "line"), logical(1)))
  # Reuse x-axis title only when all combined specs agree on it
  x_titles <- lapply(specs, function(s) s$axes$x$title)
  shared_x_title <- if (all(vapply(x_titles, identical, logical(1), x_titles[[1L]]))) x_titles[[1L]] else NULL
  # Determine distribution y-title from combined measure types (independent of input order)
  y_title <- if (kinds[1L] == "distribution") {
    if (has_any_line) "Density" else if (has_any_spike) "Probability" else specs[[1L]]$axes$y$title
  } else {
    y_titles <- lapply(specs, function(s) s$axes$y$title)
    if (all(vapply(y_titles, identical, logical(1), y_titles[[1L]]))) y_titles[[1L]] else NULL
  }
  y_anchor <- if (any(vapply(specs, function(s) identical(s$metadata$y_anchor, "primary"), logical(1)))) {
    "primary"
  } else NULL

  x_axis_spec <- if (fixed_x) {
    ft <- if (!is.null(specs[[1L]]$axes$x$fixed_ticks)) specs[[1L]]$axes$x$fixed_ticks else specs[[1L]]$axes$x$ticks
    fl <- if (!is.null(specs[[1L]]$axes$x$fixed_labels)) specs[[1L]]$axes$x$fixed_labels else specs[[1L]]$axes$x$labels
    list(title = shared_x_title, support = specs[[1L]]$axes$x$support,
         ticks = ft, labels = fl, fixed_ticks = ft, fixed_labels = fl,
         gap = specs[[1L]]$axes$x$gap, limits = range(ft), explicit = TRUE)
  } else {
    list(title = shared_x_title, support = merged_x_sup)
  }
  combined <- bt_plot_spec(
    kind = kinds[1L],
    id = paste0("combined:", paste(vapply(specs, `[[`, character(1), "id"), collapse = "+")),
    layers = merged_layers,
    axes = list(
      x = x_axis_spec,
      y = list(title = y_title,
               support = if (kinds[1L] == "distribution" && has_any_line) c(0, Inf) else merged_y_sup),
      y2 = if (kinds[1L] == "distribution" && has_any_line && has_any_spike) {
        list(title = "Probability", support = c(0, 1))
      } else NULL
    ),
    legend = list(show = TRUE, position = "bottom", title = NULL, entries = leg_entries),
    metadata = list(combined = TRUE, fixed_x_ticks = fixed_x, y_anchor = y_anchor,
                    source_ids = vapply(specs, `[[`, character(1), "id"))
  )
  bt_resolve_layout(combined, xlim = xlim, ylim = ylim, ylim2 = ylim2,
                    y_cap = y_cap, x_range = x_range, legend = TRUE)
}

# Coherent multi-panel collection (list-compatible for JASP & patchwork)
#' @rdname bt_plot_core
#' @order 14
bt_plot_collection <- function(panels, title = NULL, ids = NULL) {
  if (!is.list(panels) || !length(panels)) {
    .bt_plot_error("Supply a nonempty list of panels to bt_plot_collection().", "BayesTools_plot_input")
  }
  if (!is.null(ids)) {
    if (!is.character(ids) || length(ids) != length(panels) || anyNA(ids) || any(!nzchar(ids))) {
      .bt_plot_error("Supply one nonempty character ID per panel.", "BayesTools_plot_input")
    }
    if (anyDuplicated(ids)) {
      .bt_plot_error("Panel IDs in bt_plot_collection() must be unique.", "BayesTools_plot_input")
    }
    names(panels) <- ids
  } else if (is.null(names(panels))) {
    raw_ids <- vapply(seq_along(panels), function(i) {
      p <- panels[[i]]
      if (inherits(p, "bt_plot_spec") && !is.null(p$id)) p$id else paste0("panel_", i)
    }, character(1))
    names(panels) <- make.unique(raw_ids, sep = "_")
  } else if (anyDuplicated(names(panels)) || any(!nzchar(names(panels))) || anyNA(names(panels))) {
    .bt_plot_error("Panel names in bt_plot_collection() must be unique and nonempty.", "BayesTools_plot_input")
  }
  structure(panels, title = title, class = c("bt_plot_collection", "list"))
}

#' @rdname bt_plot_core
#' @order 26
`[.bt_plot_collection` <- function(x, i, ...) {
  sub <- NextMethod("[")
  if (!length(sub)) return(sub)
  structure(sub, title = attr(x, "title", exact = TRUE), class = c("bt_plot_collection", "list"))
}

#' @rdname bt_plot_core
#' @order 21
print.bt_plot_collection <- function(x, ...) {
  n <- length(x)
  is_gg <- all(vapply(x, function(el) inherits(el, "ggplot"), logical(1)))
  if (is_gg) {
    for (i in seq_len(n)) print(x[[i]])
    return(invisible(x))
  }
  is_spec <- all(vapply(x, function(el) inherits(el, "bt_plot_spec"), logical(1)))
  if (is_spec) {
    title <- attr(x, "title", exact = TRUE)
    cat(sprintf("BayesTools plot collection (%d panel%s)%s\n",
                n, if (n == 1L) "" else "s",
                if (!is.null(title) && nzchar(title)) paste0(": ", title) else ""))
    nms <- names(x)
    for (i in seq_len(n)) {
      cat(sprintf("  [%d] %s (%s)\n", i, if (!is.null(nms)) nms[i] else x[[i]]$id, x[[i]]$kind))
    }
    return(invisible(x))
  }
  invisible(x)
}

#' @rdname bt_plot_core
#' @order 22
plot.bt_plot_collection <- function(x, plot_type = "base", ...) {
  bt_draw_plot(x, plot_type = plot_type, ...)
}

#' @rdname bt_plot_core
#' @order 18
bt_draw_plot.bt_plot_collection <- function(data, plot_type = "base", ...) {
  if (!plot_type %in% c("base", "ggplot")) {
    .bt_plot_error("Choose plot_type = 'base' or 'ggplot'.", "BayesTools_plot_input")
  }
  rendered <- lapply(data, function(panel) {
    if (inherits(panel, "bt_plot_spec")) bt_draw_plot(panel, plot_type = plot_type, ...)
    else if (inherits(panel, "ggplot")) panel
    else bt_draw_plot(panel, plot_type = plot_type, ...)
  })
  names(rendered) <- names(data)
  if (plot_type == "base") return(invisible(rendered))
  bt_plot_collection(rendered, title = attr(data, "title", exact = TRUE), ids = names(rendered))
}

#' @rdname bt_plot_core
#' @order 19
print.bt_plot_spec <- function(x, ...) {
  cat(sprintf("BayesTools plot spec [%s] (%s, %d layer%s)\n",
              x$id, x$kind, length(x$layers), if (length(x$layers) == 1L) "" else "s"))
  if (isTRUE(x$layout$resolved)) {
    cat(sprintf("  x: [%s, %s]  y: [%s, %s]%s\n",
                .bt_format_ticks(x$axes$x$limits[1L]), .bt_format_ticks(x$axes$x$limits[2L]),
                .bt_format_ticks(x$axes$y$limits[1L]), .bt_format_ticks(x$axes$y$limits[2L]),
                if (isTRUE(x$clipping$y_capped)) sprintf("  (y-capped at %s: %s)",
                  .bt_format_ticks(x$clipping$cap_height), x$clipping$reason) else ""))
  }
  invisible(x)
}

#' @rdname bt_plot_core
#' @order 20
plot.bt_plot_spec <- function(x, plot_type = "base", ...) {
  bt_draw_plot(x, plot_type = plot_type, ...)
}
