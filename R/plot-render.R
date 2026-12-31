# Unified Base R and ggplot2 renderers and publication theme for bt_plot_spec,
# with floating JASP-style enclosing axes, Cue-4 local dotted fade, and clean
# JASP / jaspGraphs theme handoff (no double-drawn frames).

.bt_or <- function(x, y) if (is.null(x)) y else x

.bt_plot_state <- new.env(parent = emptyenv())

.bt_norm_colour <- function(col) {
  if (is.null(col)) return(NULL)
  nms <- names(col)
  if (is.numeric(col)) {
    if (any(!is.finite(col)) || any(col < 1) || any(col != floor(col))) {
      .bt_plot_error("Numeric colour indices must be positive integers.", "BayesTools_plot_input")
    }
    pal <- grDevices::palette()
    out <- pal[((as.integer(col) - 1L) %% length(pal)) + 1L]
    if (!is.null(nms)) names(out) <- nms
    return(out)
  }
  if (is.character(col)) {
    return(col)
  }
  if (is.logical(col) && all(is.na(col))) {
    out <- rep(NA_character_, length(col))
    if (!is.null(nms)) names(out) <- nms
    return(out)
  }
  .bt_plot_error("Supply colour values as character names/hex codes or positive palette indices.",
                 "BayesTools_plot_input")
}

.bt_title_to_r <- function(x) {
  if (is.null(x)) return(NULL)
  if (is.list(x) && identical(x$format, "plotmath") && is.character(x$text) && length(x$text) == 1L) {
    return(parse(text = x$text)[[1L]])
  }
  x
}

#' @rdname bt_plot_core
#' @order 15
theme_bayestools <- function(base_size = 11, base_family = "",
                             legend_position = "bottom", ...) {
  ggplot2::theme_classic(base_size = base_size, base_family = base_family) +
    ggplot2::theme(
      panel.background   = ggplot2::element_rect(fill = "transparent", colour = NA),
      plot.background    = ggplot2::element_rect(fill = "transparent", colour = NA),
      panel.border       = ggplot2::element_blank(),
      panel.grid         = ggplot2::element_blank(),
      axis.line          = ggplot2::element_line(colour = "black", linewidth = 0.45),
      axis.ticks         = ggplot2::element_line(colour = "black", linewidth = 0.45),
      axis.ticks.length  = grid::unit(4, "pt"),
      axis.text          = ggplot2::element_text(colour = "black", size = ggplot2::rel(0.9)),
      axis.title         = ggplot2::element_text(colour = "black", size = ggplot2::rel(1.0)),
      axis.title.x       = ggplot2::element_text(margin = ggplot2::margin(t = 8)),
      axis.title.y       = ggplot2::element_text(margin = ggplot2::margin(r = 8)),
      axis.title.y.right = ggplot2::element_text(margin = ggplot2::margin(l = 8)),
      plot.title         = ggplot2::element_text(colour = "black", size = ggplot2::rel(1.1),
                                                 hjust = 0.5, margin = ggplot2::margin(b = 8)),
      legend.position    = legend_position,
      legend.background  = ggplot2::element_rect(fill = "transparent", colour = NA),
      legend.key         = ggplot2::element_rect(fill = "transparent", colour = NA),
      legend.title       = ggplot2::element_text(colour = "black", size = ggplot2::rel(0.9)),
      legend.text        = ggplot2::element_text(colour = "black", size = ggplot2::rel(0.85)),
      plot.margin        = ggplot2::margin(t = 8, r = 10, b = 8, l = 8),
      ...
    )
}

.bt_lty_to_gg <- function(lty) {
  if (is.null(lty)) return("solid")
  if (is.character(lty)) return(lty)
  map <- c("blank", "solid", "dashed", "dotted", "dotdash", "longdash", "twodash")
  idx <- as.integer(lty) + 1L
  ifelse(idx >= 1L & idx <= length(map), map[idx], "solid")
}

.bt_lty_to_base <- function(lty) {
  if (is.null(lty)) return(1L)
  if (is.numeric(lty)) return(as.integer(lty))
  map <- c(blank = 0L, solid = 1L, dashed = 2L, dotted = 3L, dotdash = 4L, longdash = 5L, twodash = 6L)
  out <- unname(map[as.character(lty)])
  ifelse(is.na(out), 1L, out)
}

.bt_as_spec_title <- function(x) {
  if (is.null(x)) return(NULL)
  if (is.list(x) && identical(x$format, "plotmath")) return(x)
  if (is.expression(x) && length(x) == 1L) {
    return(list(text = paste(deparse(x[[1L]]), collapse = " "), format = "plotmath"))
  }
  if (is.call(x) || is.symbol(x)) {
    return(list(text = paste(deparse(x), collapse = " "), format = "plotmath"))
  }
  x
}

.bt_apply_style_overrides <- function(spec, col = NULL, lty = NULL, lwd = NULL,
                                      alpha = NULL, fill = NULL, size = NULL,
                                      dots_prior = NULL, main = NULL, xlab = NULL,
                                      ylab = NULL, ylab2 = NULL, legend = NULL,
                                      legend_position = NULL, legend_title = NULL,
                                      legend_labels = NULL) {
  if (!is.null(main)) spec$title <- .bt_as_spec_title(main)
  if (!is.null(xlab)) spec$axes$x$title <- .bt_as_spec_title(xlab)
  if (!is.null(ylab)) spec$axes$y$title <- .bt_as_spec_title(ylab)
  if (!is.null(ylab2) && !is.null(spec$axes$y2)) spec$axes$y2$title <- .bt_as_spec_title(ylab2)
  if (!is.null(legend)) spec$legend$show <- isTRUE(legend)
  if (!is.null(legend_position)) spec$legend$position <- legend_position
  if (!is.null(legend_title)) spec$legend$title <- .bt_as_spec_title(legend_title)

  has_non_prior <- any(vapply(spec$layers, function(l) {
    !identical(l$role, "prior") && !identical(l$type, "reference") && !identical(l$type, "rug")
  }, logical(1)))
  primary_groups <- unique(unlist(lapply(spec$layers, function(l) {
    if ((has_non_prior && identical(l$role, "prior")) || identical(l$type, "reference") || identical(l$type, "rug")) {
      return(character(0))
    }
    if (!is.null(l$data) && "group" %in% names(l$data)) as.character(unique(l$data$group)) else l$group
  }), use.names = FALSE))

  if (!is.null(col) && length(primary_groups)) {
    col <- .bt_norm_colour(col)
    if (!length(col) %in% c(1L, length(primary_groups))) {
      .bt_plot_error("Supply one colour or one per series.", "BayesTools_plot_input")
    }
    col_map <- stats::setNames(rep_len(col, length(primary_groups)), primary_groups)
    for (i in seq_along(spec$layers)) {
      l <- spec$layers[[i]]
      if ((has_non_prior && identical(l$role, "prior")) || identical(l$type, "reference") || identical(l$type, "rug")) next
      if (is.null(l$style)) l$style <- list()
      if (!is.null(l$group) && l$group %in% names(col_map)) {
        l$style$col <- unname(col_map[l$group])
      } else {
        l$style$col <- col_map
      }
      spec$layers[[i]] <- l
    }
    if (length(spec$legend$entries)) {
      for (k in seq_along(spec$legend$entries)) {
        e <- spec$legend$entries[[k]]
        if (!has_non_prior || !identical(e$role, "prior")) {
          if (is.character(e$label) && e$label %in% names(col_map)) spec$legend$entries[[k]]$col <- unname(col_map[e$label])
          else if (length(col) == 1L) spec$legend$entries[[k]]$col <- col
        }
      }
    }
  }
  if (!is.null(lty) || !is.null(lwd) || !is.null(alpha) || !is.null(fill) || !is.null(size)) {
    for (i in seq_along(spec$layers)) {
      l <- spec$layers[[i]]
      if (has_non_prior && identical(l$role, "prior")) next
      if (is.null(l$style)) l$style <- list()
      if (!is.null(lty)) l$style$lty <- lty
      if (!is.null(lwd)) l$style$lwd <- lwd
      if (!is.null(alpha)) l$style$alpha <- alpha
      if (!is.null(fill)) l$style$fill <- fill
      if (!is.null(size)) l$style$size <- size
      spec$layers[[i]] <- l
    }
    if (!is.null(lty) && length(spec$legend$entries)) {
      for (k in seq_along(spec$legend$entries)) {
        if (!has_non_prior || !identical(spec$legend$entries[[k]]$role, "prior")) {
          spec$legend$entries[[k]]$lty <- lty[1L]
        }
      }
    }
  }
  if (!is.null(dots_prior) && is.list(dots_prior) && length(dots_prior)) {
    dp_nms <- names(dots_prior)
    if (is.null(dp_nms) || any(!nzchar(dp_nms)) || anyDuplicated(dp_nms)) {
      .bt_plot_error("Specify each 'dots_prior' graphical option once by name.", "BayesTools_plot_input")
    }
    dp_aliases <- list(col = c("col", "color", "colour"), lty = c("lty", "linetype"),
                       lwd = c("lwd", "linewidth"), fill = c("fill", "col.fill"))
    dp_allowed <- c(unlist(dp_aliases, use.names = FALSE), "alpha")
    bad_dp <- setdiff(dp_nms, dp_allowed)
    if (length(bad_dp)) {
      .bt_plot_error(paste0("Unknown 'dots_prior' option(s): ", paste(bad_dp, collapse = ", ")),
                     "BayesTools_plot_input")
    }
    for (al in dp_aliases) {
      hits <- intersect(al, dp_nms)
      if (length(hits) > 1L) {
        .bt_plot_error(paste0("Conflicting 'dots_prior' aliases supplied: ", paste(hits, collapse = ", "), "."),
                       "BayesTools_plot_input")
      }
    }
    p_col <- .bt_norm_colour(.bt_or(.bt_or(dots_prior[["col"]], dots_prior[["color"]]), dots_prior[["colour"]]))
    p_lty <- .bt_or(dots_prior[["lty"]], dots_prior[["linetype"]])
    p_lwd <- .bt_or(dots_prior[["lwd"]], dots_prior[["linewidth"]])
    p_fill <- .bt_or(dots_prior[["col.fill"]], dots_prior[["fill"]])
    p_alpha <- dots_prior[["alpha"]]
    for (i in seq_along(spec$layers)) {
      l <- spec$layers[[i]]
      if (!identical(l$role, "prior")) next
      if (is.null(l$style)) l$style <- list()
      if (!is.null(p_col)) l$style$col <- p_col
      if (!is.null(p_lty)) l$style$lty <- p_lty
      if (!is.null(p_lwd)) l$style$lwd <- p_lwd
      if (!is.null(p_fill)) l$style$fill <- p_fill
      if (!is.null(p_alpha)) l$style$alpha <- p_alpha
      spec$layers[[i]] <- l
    }
    if (length(spec$legend$entries)) {
      for (k in seq_along(spec$legend$entries)) {
        if (identical(spec$legend$entries[[k]]$role, "prior")) {
          if (!is.null(p_col)) spec$legend$entries[[k]]$col <- p_col[1L]
          if (!is.null(p_lty)) spec$legend$entries[[k]]$lty <- p_lty[1L]
        }
      }
    }
  }
  if (!is.null(legend_labels) && length(spec$legend$entries) == length(legend_labels)) {
    for (k in seq_along(spec$legend$entries)) {
      lbl_k <- if (is.expression(legend_labels)) .bt_as_spec_title(legend_labels[[k]])
               else if (is.list(legend_labels)) .bt_as_spec_title(legend_labels[[k]])
               else .bt_as_spec_title(legend_labels[k])
      spec$legend$entries[[k]]$label <- lbl_k
    }
  }
  if (isTRUE(spec$legend$show) && !length(spec$legend$entries)) {
    if (length(primary_groups) >= 1L) {
      spec$legend$entries <- lapply(primary_groups, function(g) {
        c_g <- "black"
        l_g <- 1L
        for (l in spec$layers) {
          if (has_non_prior && identical(l$role, "prior")) next
          if (identical(l$group, g) || (!is.null(l$data) && "group" %in% names(l$data) && g %in% l$data$group)) {
            c_g <- .bt_group_colour(l, g, fallback = c_g)
            if (!is.null(l$style$lty)) l_g <- .bt_group_val(l$style$lty, g, fallback = l_g)
            break
          }
        }
        lbl_g <- if (!has_non_prior && identical(g, "prior") && !is.null(spec$axes$x$title)) {
          spec$axes$x$title
        } else g
        list(label = lbl_g, col = c_g, lty = l_g, role = if (has_non_prior) "primary" else "prior")
      })
    } else {
      spec$legend$entries <- list(list(label = .bt_or(spec$axes$x$title, "Prior"), col = "black", lty = 1L, role = "prior"))
    }
  }
  spec
}

.bt_base_plot_params <- c(
  "sub", "cex.sub", "col.axis", "col.lab", "col.main", "col.sub",
  "font", "font.axis", "font.lab", "font.main", "font.sub", "family",
  "mgp", "tcl", "tck", "xaxs", "yaxs", "xaxt", "yaxt", "axes", "asp",
  "ann", "fg", "xpd", "lend", "ljoin", "lmitre", "lwd.ticks"
)

#' @rdname bt_plot_core
#' @order 17
bt_draw_plot.bt_plot_spec <- function(data, plot_type = "base", ...,
                                      add = FALSE, xlim = NULL, ylim = NULL, ylim2 = NULL,
                                      main = NULL, xlab = NULL, ylab = NULL, ylab2 = NULL,
                                      par_name = NULL,
                                      col = NULL, lty = NULL, lwd = NULL, pch = 21, bg = "grey70",
                                      cex = 1, cex.axis = NULL, cex.lab = NULL, cex.main = NULL,
                                      las = 1, bty = "n", legend = NULL, legend_position = NULL,
                                      legend_title = NULL, legend_labels = NULL, dots_prior = NULL,
                                      y_cap = "auto", coverage = NULL, tail_iqr = NULL,
                                      x_range = NULL, theme = NULL,
                                      frame = c("floating", "box", "none")) {
  if (!is.character(plot_type) || length(plot_type) != 1L || !plot_type %in% c("base", "ggplot")) {
    .bt_plot_error("Supported plot_type values are 'base' and 'ggplot'.", "BayesTools_plot_input")
  }
  dots <- list(...)
  alpha_opt <- NULL
  fill_opt <- NULL
  size_opt <- NULL
  base_extra <- list()
  if (length(dots)) {
    nms <- names(dots)
    if (is.null(nms) || any(!nzchar(nms))) {
      .bt_plot_error("Unknown unnamed graphical option(s) in bt_draw_plot().", "BayesTools_plot_input")
    }
    check_alias <- function(formal_supplied, formal_nm, aliases) {
      hits <- intersect(aliases, names(dots))
      all_hits <- c(if (formal_supplied) formal_nm else character(0), hits)
      if (length(all_hits) > 1L) {
        .bt_plot_error(
          paste0("Conflicting graphical aliases supplied: ", paste(all_hits, collapse = ", "), "."),
          "BayesTools_plot_input"
        )
      }
      if (length(hits) == 1L) {
        val <- dots[[hits]]
        dots[[hits]] <<- NULL
        return(val)
      }
      NULL
    }
    v <- check_alias(!missing(col) && !is.null(col), "col", c("color", "colour"))
    if (!is.null(v)) col <- v
    v <- check_alias(!missing(lty) && !is.null(lty), "lty", "linetype")
    if (!is.null(v)) lty <- v
    v <- check_alias(!missing(lwd) && !is.null(lwd), "lwd", "linewidth")
    if (!is.null(v)) lwd <- v
    v <- check_alias(!missing(pch), "pch", "shape")
    if (!is.null(v)) pch <- v
    v <- check_alias(!missing(bg), "bg", c("fill", "col.fill"))
    if (!is.null(v)) { fill_opt <- v; bg <- v }
    v <- check_alias(!missing(cex), "cex", "size")
    if (!is.null(v)) { size_opt <- v; cex <- v }
    if ("alpha" %in% names(dots)) { alpha_opt <- dots$alpha; dots$alpha <- NULL }
    if (identical(plot_type, "base") && length(dots)) {
      keep_base <- intersect(names(dots), .bt_base_plot_params)
      if (length(keep_base)) {
        base_extra <- dots[keep_base]
        dots[keep_base] <- NULL
      }
    }
    if (length(dots)) {
      .bt_plot_error(paste0("Unknown graphical option(s): ", paste(names(dots), collapse = ", ")),
                     "BayesTools_plot_input")
    }
  }
  if (!is.null(par_name) && is.null(xlab)) xlab <- par_name
  frame <- match.arg(frame)
  if (!identical(bty, "n") && missing(frame)) {
    frame <- if (bty %in% c("o", "l", "7", "c", "u", "]")) "box" else "floating"
  }

  explicit_overlay_ratio <- if (isTRUE(add) && !is.null(ylim) && !is.null(ylim2) &&
                                is.numeric(ylim) && length(ylim) == 2L && ylim[1L] == 0 && ylim[2L] > 0 &&
                                is.numeric(ylim2) && length(ylim2) == 2L && ylim2[1L] == 0 && ylim2[2L] > 0) {
    ylim[2L] / ylim2[2L]
  } else NULL

  req <- .bt_or(data$layout$request, list())
  needs_resolve <- !isTRUE(data$layout$resolved) ||
    !is.null(xlim) || !is.null(ylim) || !is.null(ylim2) ||
    !missing(y_cap) || !is.null(coverage) || !is.null(tail_iqr) ||
    !is.null(x_range)
  spec <- if (needs_resolve) {
    bt_resolve_layout(
      data,
      xlim = if (!is.null(xlim)) xlim else req$xlim,
      ylim = if (!is.null(ylim)) ylim else req$ylim,
      ylim2 = if (!is.null(ylim2)) ylim2 else req$ylim2,
      y_cap = if (!missing(y_cap)) y_cap else .bt_or(req$y_cap, "auto"),
      coverage = if (!is.null(coverage)) coverage else req$coverage,
      tail_iqr = .bt_or(tail_iqr, .bt_or(req$tail_iqr, .bt_or(data$metadata$tail_iqr, 4))),
      x_range = .bt_or(x_range, .bt_or(req$x_range, .bt_or(data$metadata$x_range, "union"))),
      legend = if (!is.null(legend)) legend else data$legend$show
    )
  } else {
    data
  }
  spec <- .bt_apply_style_overrides(
    spec, col = col, lty = lty, lwd = lwd, alpha = alpha_opt, fill = fill_opt, size = size_opt,
    dots_prior = dots_prior, main = main, xlab = xlab, ylab = ylab, ylab2 = ylab2, legend = legend,
    legend_position = legend_position, legend_title = legend_title,
    legend_labels = legend_labels
  )

  if (plot_type == "ggplot") {
    return(.bt_render_ggplot(
      spec, add = add, pch = pch, bg = bg, cex = cex, size = size_opt,
      cex.axis = cex.axis, cex.lab = cex.lab, cex.main = cex.main,
      las = las, theme = theme, frame = frame,
      explicit_ratio = explicit_overlay_ratio
    ))
  }
  .bt_render_base(
    spec, add = add, pch = pch, bg = bg, cex = cex,
    cex.axis = cex.axis, cex.lab = cex.lab, cex.main = cex.main,
    las = las, bty = bty, frame = frame,
    explicit_ratio = explicit_overlay_ratio, base_extra = base_extra
  )
}

.bt_group_val <- function(vals, group_val, fallback) {
  if (is.null(vals) || !length(vals)) return(fallback)
  if (!is.null(names(vals)) && group_val %in% names(vals)) return(unname(vals[group_val]))
  unname(vals[1L])
}

.bt_group_colour <- function(layer, group_val, fallback = "black") {
  val <- .bt_group_val(layer$style$col, group_val, fallback)
  as.character(.bt_norm_colour(val))[1L]
}

#' @rdname bt_plot_core
#' @order 16
bt_device_state <- function() .bt_active_base_state()

.bt_active_base_state <- function() {
  dev <- grDevices::dev.cur()
  if (dev <= 1L) return(NULL)
  st <- .bt_plot_state[[as.character(dev)]]
  if (is.null(st) || is.null(st$usr)) return(NULL)
  cur_usr <- tryCatch(graphics::par("usr"), error = function(e) NULL)
  if (is.null(cur_usr) || length(cur_usr) != 4L || any(abs(cur_usr - st$usr) > 1e-6 * pmax(1, abs(st$usr)))) {
    return(NULL)
  }
  st
}

.bt_prepare_overlay_layers <- function(spec, host_ratio = NULL, host_cap = NULL,
                                       host_pure_spike = FALSE, host_dual = FALSE,
                                       explicit_ratio = NULL, host_xlim = NULL,
                                       host_ylim = NULL, host_ylim2 = NULL,
                                       host_y_cap_disabled = FALSE) {
  has_spikes <- any(vapply(spec$layers, function(l) identical(l$type, "spike"), logical(1)))
  has_lines <- any(vapply(spec$layers, function(l) identical(l$type, "line"), logical(1)))
  if (has_lines && isTRUE(host_pure_spike) && !isTRUE(host_dual)) {
    .bt_plot_error(
      "Cannot overlay a continuous density onto a probability-only plot.",
      "BayesTools_plot_input"
    )
  }
  if (has_spikes && !is.null(explicit_ratio) && !isTRUE(host_pure_spike) && !is.null(host_ratio) &&
      is.finite(explicit_ratio) && is.finite(host_ratio) &&
      abs(explicit_ratio - host_ratio) > 1e-6 * max(1, abs(host_ratio))) {
    .bt_plot_error(
      "Explicit overlay ylim/ylim2 ratio conflicts with the host plot's probability axis.",
      "BayesTools_plot_input"
    )
  }
  ratio <- if (!is.null(host_ratio)) host_ratio else explicit_ratio
  if (has_spikes) {
    if (is.null(ratio)) {
      if (isTRUE(host_pure_spike)) {
        ratio <- 1
      } else {
        .bt_plot_error(
          "Overlaying point masses requires a host plot with a probability axis or matching explicit ylim and ylim2.",
          "BayesTools_plot_input"
        )
      }
    }
  }
  p_limit <- if (!is.null(explicit_ratio) && is.null(host_ratio) &&
                 !is.null(host_ylim) && length(host_ylim) == 2L && all(is.finite(host_ylim)) &&
                 is.finite(ratio) && ratio > 0) {
    max(host_ylim) / ratio
  } else if (!is.null(host_ylim2) && length(host_ylim2) == 2L && all(is.finite(host_ylim2))) {
    max(host_ylim2)
  } else if (isTRUE(host_pure_spike) && !is.null(host_ylim) && length(host_ylim) == 2L && all(is.finite(host_ylim))) {
    max(host_ylim)
  } else if (!is.null(host_ylim) && length(host_ylim) == 2L && all(is.finite(host_ylim)) &&
             !is.null(ratio) && is.finite(ratio) && ratio > 0) {
    max(host_ylim) / ratio
  } else {
    NULL
  }
  warned_spike <- FALSE
  layers <- spec$layers
  for (i in seq_along(layers)) {
    lay <- layers[[i]]
    if (identical(lay$type, "spike")) {
      d <- .bt_or(lay$draw_data, lay$data)
      if (!is.null(d) && nrow(d) && !is.null(host_xlim) && "x" %in% names(d)) {
        x_tol <- 1e-9 * max(1, diff(range(host_xlim)))
        d <- d[is.finite(d$x) & d$x >= min(host_xlim) - x_tol & d$x <= max(host_xlim) + x_tol, , drop = FALSE]
      }
      if (!is.null(d) && nrow(d) && "mass" %in% names(d)) {
        if (!warned_spike && !is.null(p_limit) && is.finite(p_limit) &&
            any(is.finite(d$mass) & d$mass > p_limit * (1 + 1e-9))) {
          warning(
            sprintf(
              "Overlaid point-mass probability (%.4g) exceeds the host probability axis maximum (%.4g); supply matching ylim and ylim2 or combine plots before drawing.",
              max(d$mass[is.finite(d$mass)]), p_limit
            ),
            call. = FALSE
          )
          warned_spike <- TRUE
        }
        d$y <- d$mass * ratio
      }
      lay$draw_data <- d
    } else if (identical(lay$type, "line")) {
      # Always recompute overlay clipping from the host x-limits and host cap (NULL means uncapped!).
      # When host has explicit ylim without a global cap (host_cap = NULL), keep smooth
      # overlays solid while still fading genuine visible poles on the overlay itself.
      d <- .bt_or(lay$draw_data, lay$data)
      if (!is.null(d) && nrow(d)) {
        if (!is.null(host_xlim)) d <- .bt_clip_curve_x(d, host_xlim)
        y_fl <- if (!is.null(host_ylim) && length(host_ylim) >= 1L && is.finite(host_ylim[1L])) host_ylim[1L] else 0
        pole_cap <- if (is.null(host_cap) && !isTRUE(host_y_cap_disabled) &&
                        !is.null(host_ylim) && length(host_ylim) == 2L && is.finite(host_ylim[2L]) && host_ylim[2L] > 0) {
          host_ylim[2L]
        } else NULL
        lay$clipped_data <- .bt_clip_layer_cue4(
          d,
          poles = lay$poles,
          x_vis = host_xlim,
          cap_h = host_cap,
          pole_cap = pole_cap,
          y_floor = y_fl
        )$data
      } else {
        lay$clipped_data <- bt_clip_cue4(NULL, host_cap)
      }
    }
    layers[[i]] <- lay
  }
  layers
}

.bt_legend_labels_to_r <- function(ents) {
  raw <- lapply(ents, function(e) .bt_or(e$label, ""))
  has_pm <- any(vapply(raw, function(z) is.list(z) && identical(z$format, "plotmath"), logical(1)))
  if (!has_pm) {
    return(vapply(raw, function(z) as.character(z)[1L], character(1)))
  }
  as.expression(lapply(raw, function(z) {
    if (is.list(z) && identical(z$format, "plotmath")) parse(text = z$text)[[1L]]
    else as.character(z)[1L]
  }))
}

.bt_legend_keys <- function(ents) {
  keys <- vapply(seq_along(ents), function(i) {
    lbl <- .bt_or(ents[[i]]$label, paste0("series_", i))
    if (is.list(lbl) && identical(lbl$format, "plotmath")) lbl$text[1L] else as.character(lbl)[1L]
  }, character(1))
  make.unique(keys, sep = "_")
}

# Ticks labelled 'Inf' show the infinity sign. Plotmath has it on every graphics device.
.bt_axis_labels <- function(labels) {
  if (!is.character(labels) || !any(labels %in% c("Inf", "-Inf"))) return(labels)
  as.expression(lapply(labels, function(label) {
    switch(label, `Inf` = quote(infinity), `-Inf` = quote(-infinity), label)
  }))
}

# The parts of the x-axis line around a gap, which is not drawn. A tick that is alone
# on one side of the gap, such as 'Inf', has a short line of its own.
.bt_axis_parts <- function(ax) {
  gap <- ax$gap
  limits <- range(ax$limits)
  tolerance <- 1e-9 * diff(limits)
  if (length(gap) != 2L || gap[1L] < limits[1L] - tolerance || gap[2L] > limits[2L] + tolerance) return(NULL)
  inside <- ax$ticks[ax$ticks >= limits[1L] - tolerance & ax$ticks <= limits[2L] + tolerance]
  below <- inside[inside <= gap[1L] + tolerance]
  above <- inside[inside >= gap[2L] - tolerance]
  if (!length(below) || !length(above)) return(NULL)
  parts <- rbind(c(min(below), gap[1L]), c(gap[2L], max(above)))
  alone <- c(-1, 1) * min(.012 * diff(limits), .25 * diff(gap))
  for (i in 1:2) if (diff(parts[i, ]) <= tolerance) parts[i, ] <- gap[i] + alone
  parts
}

.bt_draw_base_axis <- function(side, ax, las, cex.axis, axis_extra = list()) {
  # Default axes use floating pretty enclosing ticks.
  # Once xlim/ylim is specified explicitly (non-categorical / non-fixed ticks),
  # behave like standard Base R (standard axTicks inside the explicit window)
  # with a spine spanning the full explicit limits so clipped data never
  # overhangs the axis line and no tick sits outside the spine.
  is_fixed <- isTRUE(ax$categorical) || !is.null(ax$fixed_ticks)
  ax_las <- if (side == 1L && las %in% c(0, 1)) 1 else las
  lwd_ticks_val <- .bt_or(axis_extra$lwd.ticks, 1)
  ax_clean <- axis_extra[setdiff(names(axis_extra), "lwd.ticks")]
  if (isTRUE(ax$explicit) && !is_fixed && !is.null(ax$limits)) {
    rng <- range(ax$limits)
    tol <- 1e-9 * max(1, diff(rng))
    std_ticks <- graphics::axTicks(side)
    std_ticks <- std_ticks[std_ticks >= rng[1L] - tol & std_ticks <= rng[2L] + tol]
    if (length(std_ticks) < 2L) std_ticks <- .bt_or(ax$ticks, rng)
    do.call(graphics::axis, c(list(side = side, at = rng, labels = FALSE, lwd.ticks = 0), ax_clean), quote = TRUE)
    do.call(graphics::axis, c(list(side = side, at = std_ticks, lwd = 0, lwd.ticks = lwd_ticks_val,
                                   las = ax_las, cex.axis = cex.axis), ax_clean), quote = TRUE)
  } else {
    ticks <- .bt_or(ax$ticks, graphics::axTicks(side))
    labs <- .bt_axis_labels(.bt_or(ax$labels, .bt_format_ticks(ticks)))
    parts <- .bt_axis_parts(ax)
    if (is.null(parts)) {
      do.call(graphics::axis, c(list(side = side, at = ticks, labels = labs,
                                     las = ax_las, cex.axis = cex.axis), axis_extra), quote = TRUE)
    } else {
      for (i in 1:2) do.call(graphics::axis, c(list(side = side, at = parts[i, ], labels = FALSE, lwd.ticks = 0), ax_clean), quote = TRUE)
      do.call(graphics::axis, c(list(side = side, at = ticks, labels = labs, lwd = 0, lwd.ticks = lwd_ticks_val,
                                     las = ax_las, cex.axis = cex.axis), ax_clean), quote = TRUE)
    }
  }
}

.bt_render_base <- function(spec, add = FALSE, pch = 21, bg = "grey70", cex = 1,
                            cex.axis = NULL, cex.lab = NULL, cex.main = NULL,
                            las = 1, bty = "n", frame = "floating",
                            explicit_ratio = NULL, base_extra = list()) {
  had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  old_seed <- if (had_seed) get(".Random.seed", envir = globalenv(), inherits = FALSE) else NULL
  on.exit({
    if (had_seed) assign(".Random.seed", old_seed, envir = globalenv())
    else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) rm(".Random.seed", envir = globalenv())
  }, add = TRUE)

  ax_x <- spec$axes$x
  ax_y <- spec$axes$y
  ax_y2 <- spec$axes$y2
  dual <- !is.null(ax_y2)

  use_cex_axis <- .bt_or(cex.axis, graphics::par("cex.axis"))
  use_cex_lab  <- .bt_or(cex.lab,  graphics::par("cex.lab"))
  use_cex_main <- .bt_or(cex.main, graphics::par("cex.main"))

  if (!isTRUE(add)) {
    old_mar <- graphics::par("mar")
    new_mar <- old_mar
    if (dual && new_mar[4L] < 4.2) new_mar[4L] <- 4.2
    if (!identical(new_mar, old_mar)) {
      graphics::par(mar = new_mar)
      on.exit(graphics::par(mar = old_mar), add = TRUE)
    }

    xlim_use <- if (isTRUE(ax_x$reverse)) rev(ax_x$limits) else ax_x$limits
    y_lim_draw <- if (dual) {
      c(ax_y$limits[1L], max(ax_y$limits[2L], max(ax_y2$ticks, ax_y2$limits[2L]) * ax_y2$ratio))
    } else ax_y$limits
    ylim_use <- if (isTRUE(ax_y$reverse)) rev(y_lim_draw) else y_lim_draw

    axis_keys <- intersect(names(base_extra), c("col.axis", "font.axis", "family", "mgp", "tcl", "tck", "fg", "lwd.ticks"))
    axis_extra <- base_extra[axis_keys]
    plot_args <- list(
      x = NA_real_, y = NA_real_,
      xlim = xlim_use, ylim = ylim_use,
      type = "n",
      xaxt = .bt_or(base_extra$xaxt, "n"),
      yaxt = .bt_or(base_extra$yaxt, "n"),
      bty = "n",
      xaxs = .bt_or(base_extra$xaxs, "r"),
      yaxs = .bt_or(base_extra$yaxs, "r"),
      main = .bt_or(.bt_title_to_r(spec$title), ""),
      xlab = .bt_or(.bt_title_to_r(ax_x$title), ""),
      ylab = .bt_or(.bt_title_to_r(ax_y$title), ""),
      las = las, cex.lab = use_cex_lab, cex.main = use_cex_main
    )
    extra_plot_keys <- setdiff(names(base_extra), c("xaxt", "yaxt", "xaxs", "yaxs", "lwd.ticks"))
    if (length(extra_plot_keys)) plot_args[extra_plot_keys] <- base_extra[extra_plot_keys]
    do.call(graphics::plot, plot_args, quote = TRUE)

    draw_axes <- !identical(frame, "none") && !isFALSE(base_extra$axes)
    if (draw_axes) {
      if (!identical(base_extra$xaxt, "n") || is.null(base_extra$xaxt)) {
        if (is.null(base_extra$xaxt)) .bt_draw_base_axis(1L, ax_x, las, use_cex_axis, axis_extra)
      }
      if (!identical(base_extra$yaxt, "n") || is.null(base_extra$yaxt)) {
        if (is.null(base_extra$yaxt)) .bt_draw_base_axis(2L, ax_y, las, use_cex_axis, axis_extra)
      }
      if (dual && !identical(base_extra$yaxt, "n")) {
        y2_ticks <- ax_y2$ticks
        y2_labs <- .bt_or(ax_y2$labels, .bt_format_ticks(y2_ticks))
        do.call(graphics::axis, c(list(side = 4L, at = y2_ticks * ax_y2$ratio, labels = y2_labs,
                                       las = las, cex.axis = use_cex_axis), axis_extra), quote = TRUE)
        if (!is.null(ax_y2$title)) {
          y2_t <- .bt_title_to_r(ax_y2$title)
          if (!is.character(y2_t) || nzchar(y2_t)) {
            # mtext() does not follow the size that par(mfrow) sets for the other titles
            graphics::mtext(y2_t, side = 4, line = 2.8, cex = use_cex_lab * graphics::par("cex"))
          }
        }
      }
      if (identical(frame, "box")) {
        graphics::box(bty = if (bty == "n") "o" else bty)
      }
    }
  }

  draw_layers <- if (isTRUE(add)) {
    host <- .bt_active_base_state()
    .bt_prepare_overlay_layers(
      spec,
      host_ratio = if (!is.null(host)) host$ratio else NULL,
      host_cap = if (!is.null(host)) host$cap_height else NULL,
      host_pure_spike = !is.null(host) && isTRUE(host$pure_spike),
      host_dual = !is.null(host) && isTRUE(host$dual),
      explicit_ratio = explicit_ratio,
      host_xlim = if (!is.null(host)) host$xlim else NULL,
      host_ylim = if (!is.null(host)) host$ylim else NULL,
      host_ylim2 = if (!is.null(host)) host$ylim2 else NULL,
      host_y_cap_disabled = !is.null(host) && isTRUE(host$y_cap_disabled)
    )
  } else {
    spec$layers
  }

  draw_guides <- if (isTRUE(add)) {
    host <- .bt_active_base_state()
    if (!is.null(host)) {
      .bt_boundary_guides(
        layers = draw_layers,
        x_vis = host$xlim,
        y_lim = host$ylim,
        cap_height = host$cap_height,
        y_cap_disabled = isTRUE(host$y_cap_disabled)
      )
    } else NULL
  } else {
    spec$guides
  }
  if (!is.null(draw_guides) && is.data.frame(draw_guides) && nrow(draw_guides)) {
    graphics::segments(draw_guides$x, draw_guides$ymin, draw_guides$x, draw_guides$ymax,
                       col = "grey75", lty = 3L, lwd = 0.8)
  }

  for (lay in draw_layers) {
    tp <- lay$type
    st <- .bt_or(lay$style, list())
    base_lwd <- .bt_or(st$lwd, 1.5)
    base_lty <- .bt_lty_to_base(.bt_or(st$lty, 1L))
    if (identical(tp, "ribbon")) {
      d <- lay$data
      if (is.null(d) || !nrow(d)) next
      col_line <- .bt_or(st$col, "black")
      alpha <- .bt_or(st$alpha, 0.25)
      fill_col <- .bt_or(st$fill, grDevices::adjustcolor(col_line, alpha.f = alpha))
      ymin_col <- if ("ymin" %in% names(d)) d$ymin else if ("low" %in% names(d)) d$low else d$y_lCI
      ymax_col <- if ("ymax" %in% names(d)) d$ymax else if ("high" %in% names(d)) d$high else d$y_uCI
      graphics::polygon(c(d$x, rev(d$x)), c(ymin_col, rev(ymax_col)), col = fill_col, border = NA)
    } else if (identical(tp, "polygon")) {
      d <- lay$data
      if (is.null(d) || !nrow(d)) next
      graphics::polygon(d$x, d$y, col = .bt_or(st$fill, "grey90"), border = .bt_or(st$border, NA))
    } else if (identical(tp, "reference")) {
      d <- lay$data
      if (is.null(d) || !nrow(d)) next
      graphics::lines(d$x, d$y, col = .bt_or(st$col, "grey50"), lty = .bt_lty_to_base(.bt_or(st$lty, 2L)),
                      lwd = .bt_or(st$lwd, 1))
    } else if (identical(tp, "line")) {
      cd <- .bt_or(.bt_or(lay$clipped_data, lay$draw_data), lay$data)
      if (is.null(cd) || !nrow(cd)) next
      if (!"segment_id" %in% names(cd)) {
        cd$segment_id <- if ("group" %in% names(cd)) match(cd$group, unique(cd$group)) else 1L
        cd$cue <- "solid"
      }
      for (sid in unique(cd$segment_id)) {
        seg <- cd[cd$segment_id == sid, , drop = FALSE]
        if (nrow(seg) < 1L) next
        grp <- if ("group" %in% names(seg)) seg$group[1L] else .bt_or(lay$group, "series")
        seg_col <- .bt_group_colour(lay, grp, fallback = if (identical(lay$role, "prior")) "grey55" else "black")
        if (!is.null(st$alpha) && is.finite(st$alpha) && st$alpha < 1) {
          seg_col <- grDevices::adjustcolor(seg_col, alpha.f = st$alpha)
        }
        seg_lty <- if (identical(seg$cue[1L], "dotted")) 3L else base_lty
        graphics::lines(seg$x, seg$y, col = seg_col, lwd = base_lwd, lty = seg_lty,
                        type = if (nrow(seg) == 1L) "p" else "l")
      }
    } else if (identical(tp, "spike")) {
      d <- .bt_or(lay$draw_data, lay$data)
      if (is.null(d) || !nrow(d)) next
      ys <- if ("y" %in% names(d)) d$y else d$mass
      for (k in seq_len(nrow(d))) {
        grp <- if ("group" %in% names(d)) as.character(d$group[k]) else .bt_or(lay$group, "series")
        scol <- .bt_group_colour(lay, grp, fallback = if (identical(lay$role, "prior")) "grey55" else "black")
        if (!is.null(st$alpha) && is.finite(st$alpha) && st$alpha < 1) {
          scol <- grDevices::adjustcolor(scol, alpha.f = st$alpha)
        }
        slty <- .bt_lty_to_base(.bt_group_val(st$lty, grp, fallback = 1L))
        slwd <- as.numeric(.bt_group_val(st$lwd, grp, fallback = 1.5))
        graphics::arrows(d$x[k], 0, d$x[k], ys[k], col = scol, lty = slty,
                         lwd = max(slwd, 1.5), length = 0.08)
      }
    } else if (identical(tp, "point")) {
      d <- lay$data
      if (is.null(d) || !nrow(d)) next
      graphics::points(d$x, d$y, pch = .bt_or(st$pch, pch), col = .bt_or(st$col, "black"),
                       bg = .bt_or(st$bg, bg), cex = .bt_or(st$cex, cex))
    } else if (identical(tp, "rug")) {
      d <- lay$data
      if (is.null(d) || !nrow(d)) next
      side <- if (identical(st$side, "top")) 3L else 1L
      rcol <- grDevices::adjustcolor(.bt_or(st$col, "black"), alpha.f = .bt_or(st$alpha, 1))
      graphics::rug(d$x, side = side, col = rcol, lty = .bt_lty_to_base(.bt_or(st$lty, 1L)),
                    lwd = .bt_or(st$lwd, 1))
    } else if (identical(tp, "rect")) {
      d <- lay$data
      if (is.null(d) || !nrow(d)) next
      graphics::rect(d$xmin, d$ymin, d$xmax, d$ymax, col = .bt_or(.bt_or(d$fill, st$fill), "grey80"),
                     border = .bt_or(st$border, NA))
    } else if (identical(tp, "segment")) {
      d <- lay$data
      if (is.null(d) || !nrow(d)) next
      graphics::segments(d$x, d$y, d$xend, d$yend, col = .bt_or(st$col, "black"),
                         lty = .bt_lty_to_base(.bt_or(st$lty, 1L)), lwd = .bt_or(st$lwd, 1))
    }
  }

  if (!isTRUE(add) && isTRUE(spec$legend$show) && length(spec$legend$entries)) {
    ents <- spec$legend$entries
    pos <- .bt_or(spec$legend$position, "topright")
    if (pos == "bottom") pos <- "topright"
    graphics::legend(
      pos,
      legend = .bt_legend_labels_to_r(ents),
      col    = vapply(ents, function(e) as.character(.bt_norm_colour(.bt_or(e$col, "black")))[1L], character(1)),
      lty    = vapply(ents, function(e) .bt_lty_to_base(.bt_or(e$lty, 1L))[1L], integer(1)),
      lwd    = 1.5,
      title  = .bt_title_to_r(spec$legend$title),
      bty    = "n",
      cex    = 0.85 * use_cex_axis
    )
  }

  if (!isTRUE(add) && grDevices::dev.cur() > 1L) {
    .bt_plot_state[[as.character(grDevices::dev.cur())]] <- list(
      usr = graphics::par("usr"),
      xlim = ax_x$limits,
      ylim = ax_y$limits,
      ylim2 = if (dual) ax_y2$limits else NULL,
      ratio = if (dual) ax_y2$ratio else if (isTRUE(spec$metadata$pure_spike)) 1 else NULL,
      pure_spike = isTRUE(spec$metadata$pure_spike),
      dual = dual,
      cap_height = if (isTRUE(spec$clipping$y_capped) && !isTRUE(spec$clipping$pole_only)) spec$clipping$cap_height else NULL,
      y_cap_disabled = isFALSE(spec$layout$request$y_cap) || identical(spec$layout$request$y_cap, "none")
    )
  }

  invisible(spec)
}

.bt_build_gg_layers <- function(layers, pch = 21, bg = "grey70", cex = 1, size = NULL) {
  .data <- NULL
  gg_layers <- list()
  for (lay in layers) {
    tp <- lay$type
    st <- .bt_or(lay$style, list())
    gg_lwd <- .bt_or(st$lwd, 0.7)
    gg_lty <- .bt_or(st$lty, 1L)
    gg_alpha <- .bt_or(st$alpha, 1)

    if (identical(tp, "ribbon")) {
      d <- lay$data
      if (is.null(d) || !nrow(d)) next
      col_line <- as.character(.bt_norm_colour(.bt_or(st$col, "black")))[1L]
      alpha <- .bt_or(st$alpha, 0.25)
      fill_col <- .bt_or(st$fill, grDevices::adjustcolor(col_line, alpha.f = alpha))
      dd <- data.frame(
        x = d$x,
        ymin = if ("ymin" %in% names(d)) d$ymin else if ("low" %in% names(d)) d$low else d$y_lCI,
        ymax = if ("ymax" %in% names(d)) d$ymax else if ("high" %in% names(d)) d$high else d$y_uCI
      )
      gg_layers[[length(gg_layers) + 1L]] <- ggplot2::geom_ribbon(
        data = dd, mapping = ggplot2::aes(x = .data$x, ymin = .data$ymin, ymax = .data$ymax),
        fill = fill_col, inherit.aes = FALSE
      )
    } else if (identical(tp, "polygon")) {
      d <- lay$data
      if (is.null(d) || !nrow(d)) next
      gg_layers[[length(gg_layers) + 1L]] <- ggplot2::geom_polygon(
        data = d, mapping = ggplot2::aes(x = .data$x, y = .data$y),
        fill = .bt_or(st$fill, "grey90"), colour = .bt_or(st$border, NA), inherit.aes = FALSE
      )
    } else if (identical(tp, "reference")) {
      d <- lay$data
      if (is.null(d) || !nrow(d)) next
      gg_layers[[length(gg_layers) + 1L]] <- ggplot2::geom_path(
        data = d, mapping = ggplot2::aes(x = .data$x, y = .data$y),
        colour = as.character(.bt_norm_colour(.bt_or(st$col, "grey50")))[1L],
        linetype = .bt_lty_to_gg(.bt_or(st$lty, 2L)),
        linewidth = .bt_or(st$lwd, 1) * 0.5, inherit.aes = FALSE
      )
    } else if (identical(tp, "line")) {
      cd <- .bt_or(.bt_or(lay$clipped_data, lay$draw_data), lay$data)
      if (is.null(cd) || !nrow(cd)) next
      if (!"segment_id" %in% names(cd)) {
        cd$segment_id <- if ("group" %in% names(cd)) match(cd$group, unique(cd$group)) else 1L
        cd$cue <- "solid"
      }
      if (!"group" %in% names(cd)) cd$group <- .bt_or(lay$group, "series")
      for (grp in unique(cd$group)) {
        sub_g <- cd[cd$group == grp, , drop = FALSE]
        gcol <- .bt_group_colour(lay, grp, fallback = if (identical(lay$role, "prior")) "grey55" else "black")
        for (cue_val in c("solid", "dotted")) {
          sub_c <- sub_g[sub_g$cue == cue_val, , drop = FALSE]
          if (!nrow(sub_c)) next
          use_lty <- if (identical(cue_val, "dotted")) "dotted" else gg_lty
          gg_layers[[length(gg_layers) + 1L]] <- ggplot2::geom_path(
            data = sub_c,
            mapping = ggplot2::aes(x = .data$x, y = .data$y, group = .data$segment_id),
            colour = gcol, linetype = use_lty, linewidth = gg_lwd, alpha = gg_alpha, inherit.aes = FALSE
          )
        }
      }
    } else if (identical(tp, "spike")) {
      d <- .bt_or(lay$draw_data, lay$data)
      if (is.null(d) || !nrow(d)) next
      if (!"y" %in% names(d)) d$y <- d$mass
      if (!"group" %in% names(d)) d$group <- .bt_or(lay$group, "series")
      grps <- as.character(d$group)
      gcols <- vapply(grps, function(g) {
        .bt_group_colour(lay, g, fallback = if (identical(lay$role, "prior")) "grey55" else "black")
      }, character(1), USE.NAMES = FALSE)
      gltys_raw <- lapply(grps, function(g) .bt_group_val(st$lty, g, fallback = 1L))
      glwds <- vapply(grps, function(g) as.numeric(.bt_group_val(st$lwd, g, fallback = 0.7)),
                      numeric(1), USE.NAMES = FALSE)
      col_arg <- if (length(unique(gcols)) == 1L) gcols[1L] else gcols
      lty_arg <- if (length(unique(unlist(gltys_raw))) == 1L) gltys_raw[[1L]] else unlist(gltys_raw)
      lwd_arg <- if (length(unique(glwds)) == 1L) glwds[1L] else glwds
      gg_layers[[length(gg_layers) + 1L]] <- ggplot2::geom_segment(
        data = d,
        mapping = ggplot2::aes(x = .data$x, xend = .data$x, y = 0, yend = .data$y),
        colour = col_arg, linetype = lty_arg, linewidth = lwd_arg, alpha = gg_alpha,
        arrow = grid::arrow(length = grid::unit(2, "mm")), inherit.aes = FALSE
      )
    } else if (identical(tp, "point")) {
      d <- lay$data
      if (is.null(d) || !nrow(d)) next
      pt_size <- .bt_or(st$size, .bt_or(size, .bt_or(st$cex, cex) * 1.8))
      gg_layers[[length(gg_layers) + 1L]] <- ggplot2::geom_point(
        data = d, mapping = ggplot2::aes(x = .data$x, y = .data$y),
        shape = .bt_or(st$pch, pch),
        colour = as.character(.bt_norm_colour(.bt_or(st$col, "black")))[1L],
        fill = .bt_or(.bt_or(st$fill, st$bg), bg), size = pt_size, alpha = gg_alpha, inherit.aes = FALSE
      )
    } else if (identical(tp, "rug")) {
      d <- lay$data
      if (is.null(d) || !nrow(d)) next
      gg_layers[[length(gg_layers) + 1L]] <- ggplot2::geom_rug(
        data = d, mapping = ggplot2::aes(x = .data$x),
        sides = if (identical(st$side, "top")) "t" else "b",
        colour = as.character(.bt_norm_colour(.bt_or(st$col, "black")))[1L],
        alpha = .bt_or(st$alpha, 1),
        linetype = .bt_lty_to_gg(.bt_or(st$lty, 1L)), linewidth = .bt_or(st$lwd, 1) * 0.45,
        inherit.aes = FALSE
      )
    } else if (identical(tp, "rect")) {
      d <- lay$data
      if (is.null(d) || !nrow(d)) next
      gg_layers[[length(gg_layers) + 1L]] <- ggplot2::geom_rect(
        data = d,
        mapping = ggplot2::aes(xmin = .data$xmin, xmax = .data$xmax, ymin = .data$ymin, ymax = .data$ymax),
        fill = .bt_or(.bt_or(d$fill, st$fill), "grey80"), colour = .bt_or(st$border, NA), inherit.aes = FALSE
      )
    } else if (identical(tp, "segment")) {
      d <- lay$data
      if (is.null(d) || !nrow(d)) next
      gg_layers[[length(gg_layers) + 1L]] <- ggplot2::geom_segment(
        data = d,
        mapping = ggplot2::aes(x = .data$x, y = .data$y, xend = .data$xend, yend = .data$yend),
        colour = as.character(.bt_norm_colour(.bt_or(st$col, "black")))[1L],
        linetype = .bt_lty_to_gg(.bt_or(st$lty, 1L)),
        linewidth = .bt_or(st$lwd, 1) * 0.5, inherit.aes = FALSE
      )
    }
  }
  gg_layers
}

#' @rdname bt_plot_core
#' @order 27
#' @method ggplot_add bt_gg_overlay
ggplot_add.bt_gg_overlay <- function(object, plot, ...) {
  host_ratio <- attr(plot, "bt_spike_ratio", exact = TRUE)
  if (is.null(host_ratio)) host_ratio <- attr(plot, "robma_spike_ratio", exact = TRUE)
  host_pure <- isTRUE(attr(plot, "bt_pure_spike", exact = TRUE)) ||
    isTRUE(attr(plot, "robma_probability_only", exact = TRUE))
  host_dual <- isTRUE(attr(plot, "bt_dual_axis", exact = TRUE)) || isTRUE(attr(plot, "sec_axis", exact = TRUE))
  host_cap <- attr(plot, "bt_cap_height", exact = TRUE)
  host_xlim <- attr(plot, "bt_xlim", exact = TRUE)
  host_ylim <- attr(plot, "bt_ylim", exact = TRUE)
  host_ylim2 <- attr(plot, "bt_ylim2", exact = TRUE)
  host_y_cap_disabled <- isTRUE(attr(plot, "bt_y_cap_disabled", exact = TRUE))
  layers <- .bt_prepare_overlay_layers(
    object$spec,
    host_ratio = host_ratio,
    host_cap = host_cap,
    host_pure_spike = host_pure,
    host_dual = host_dual,
    explicit_ratio = object$explicit_ratio,
    host_xlim = host_xlim,
    host_ylim = host_ylim,
    host_ylim2 = host_ylim2,
    host_y_cap_disabled = host_y_cap_disabled
  )
  ov_guides <- .bt_boundary_guides(
    layers = layers,
    x_vis = host_xlim,
    y_lim = host_ylim,
    cap_height = host_cap,
    y_cap_disabled = host_y_cap_disabled
  )
  if (!is.null(ov_guides) && nrow(ov_guides)) {
    .data <- NULL
    plot <- plot + ggplot2::geom_segment(
      data = ov_guides,
      mapping = ggplot2::aes(x = .data$x, xend = .data$x, y = .data$ymin, yend = .data$ymax),
      colour = "grey75", linetype = "dotted", linewidth = 0.4, inherit.aes = FALSE
    )
  }
  gg_layers <- .bt_build_gg_layers(layers, pch = object$pch, bg = object$bg, cex = object$cex, size = object$size)
  for (gl in gg_layers) plot <- plot + gl
  plot
}

.bt_render_ggplot <- function(spec, add = FALSE, pch = 21, bg = "grey70", cex = 1, size = NULL,
                              cex.axis = NULL, cex.lab = NULL, cex.main = NULL,
                              las = 1, theme = NULL, frame = "floating",
                              explicit_ratio = NULL) {
  .data <- NULL
  ax_x <- spec$axes$x
  ax_y <- spec$axes$y
  ax_y2 <- spec$axes$y2
  dual <- !is.null(ax_y2)

  if (isTRUE(add)) {
    return(structure(
      list(spec = spec, pch = pch, bg = bg, cex = cex, size = size, explicit_ratio = explicit_ratio),
      class = "bt_gg_overlay"
    ))
  }

  gg_layers <- .bt_build_gg_layers(spec$layers, pch = pch, bg = bg, cex = cex, size = size)

  chart <- ggplot2::ggplot()
  if (!is.null(spec$guides) && is.data.frame(spec$guides) && nrow(spec$guides)) {
    chart <- chart + ggplot2::geom_segment(
      data = spec$guides,
      mapping = ggplot2::aes(x = .data$x, xend = .data$x, y = .data$ymin, yend = .data$ymax),
      colour = "grey75", linetype = "dotted", linewidth = 0.4, inherit.aes = FALSE
    )
  }
  for (gl in gg_layers) chart <- chart + gl

  # Render accurate legend keys via invisible anchored dummy paths + override.aes
  has_legend <- isTRUE(spec$legend$show) && length(spec$legend$entries) > 0L
  if (has_legend) {
    ents <- spec$legend$entries
    keys <- .bt_legend_keys(ents)
    disp_labs <- .bt_legend_labels_to_r(ents)
    leg_df <- data.frame(
      x = rep(ax_x$limits[1L], length(ents) * 2L),
      y = rep(ax_y$limits[1L], length(ents) * 2L),
      label = factor(rep(keys, each = 2L), levels = keys),
      stringsAsFactors = FALSE
    )
    col_vals <- stats::setNames(vapply(ents, function(e) as.character(.bt_norm_colour(.bt_or(e$col, "black")))[1L], character(1)), keys)
    lty_vals <- stats::setNames(vapply(ents, function(e) .bt_lty_to_gg(.bt_or(e$lty, 1L))[1L], character(1)), keys)
    leg_title <- .bt_title_to_r(spec$legend$title)
    chart <- chart +
      ggplot2::geom_path(
        data = leg_df,
        mapping = ggplot2::aes(x = .data$x, y = .data$y, group = .data$label,
                               colour = .data$label, linetype = .data$label),
        alpha = 0, linewidth = 0.7, show.legend = TRUE, inherit.aes = FALSE
      ) +
      ggplot2::scale_colour_manual(values = col_vals, breaks = keys, labels = disp_labs, name = leg_title) +
      ggplot2::scale_linetype_manual(values = lty_vals, breaks = keys, labels = disp_labs, name = leg_title) +
      ggplot2::guides(
        colour = ggplot2::guide_legend(override.aes = list(alpha = 1))
      )
  }

  x_is_std <- isTRUE(ax_x$explicit) && !isTRUE(ax_x$categorical) && is.null(ax_x$fixed_ticks)
  y_is_std <- isTRUE(ax_y$explicit) && !isTRUE(ax_y$categorical) && is.null(ax_y$fixed_ticks)
  x_breaks <- if (x_is_std) ggplot2::waiver() else ax_x$ticks
  x_labels <- if (x_is_std) ggplot2::waiver() else .bt_axis_labels(.bt_or(ax_x$labels, ggplot2::waiver()))
  y_breaks <- if (y_is_std) ggplot2::waiver() else ax_y$ticks
  y_labels <- if (y_is_std) ggplot2::waiver() else .bt_axis_labels(.bt_or(ax_y$labels, ggplot2::waiver()))

  x_scale <- if (isTRUE(ax_x$reverse)) {
    ggplot2::scale_x_reverse(breaks = x_breaks, labels = x_labels,
                             expand = ggplot2::expansion(mult = 0.04))
  } else {
    ggplot2::scale_x_continuous(breaks = x_breaks, labels = x_labels,
                                expand = ggplot2::expansion(mult = 0.04))
  }
  sec_ax <- if (dual) {
    ggplot2::sec_axis(~ . / ax_y2$ratio,
                      breaks = ax_y2$ticks,
                      labels = .bt_or(ax_y2$labels, ggplot2::waiver()),
                      name = .bt_title_to_r(ax_y2$title))
  } else {
    ggplot2::waiver()
  }
  y_scale <- if (isTRUE(ax_y$reverse)) {
    ggplot2::scale_y_reverse(breaks = y_breaks, labels = y_labels,
                             expand = ggplot2::expansion(mult = 0.04), sec.axis = sec_ax)
  } else {
    ggplot2::scale_y_continuous(breaks = y_breaks, labels = y_labels,
                                expand = ggplot2::expansion(mult = 0.04), sec.axis = sec_ax)
  }

  y_lim_draw <- if (dual) {
    c(ax_y$limits[1L], max(ax_y$limits[2L], max(ax_y2$ticks, ax_y2$limits[2L]) * ax_y2$ratio))
  } else ax_y$limits
  chart <- chart +
    x_scale +
    y_scale +
    ggplot2::coord_cartesian(xlim = ax_x$limits, ylim = y_lim_draw, expand = TRUE) +
    ggplot2::labs(title = .bt_title_to_r(spec$title),
                  x = .bt_title_to_r(ax_x$title),
                  y = .bt_title_to_r(ax_y$title))

  if (identical(frame, "floating")) {
    x_cap <- if (x_is_std) "none" else "both"
    y_cap_guide <- if (y_is_std) "none" else "both"
    if (dual) {
      y2_cap <- if (isTRUE(ax_y2$explicit)) "none" else "both"
      chart <- chart + ggplot2::guides(
        x = ggplot2::guide_axis(cap = x_cap),
        y = ggplot2::guide_axis(cap = y_cap_guide),
        y.sec = ggplot2::guide_axis(cap = y2_cap)
      )
    } else {
      chart <- chart + ggplot2::guides(
        x = ggplot2::guide_axis(cap = x_cap),
        y = ggplot2::guide_axis(cap = y_cap_guide)
      )
    }
  }

  x_parts <- if (identical(frame, "floating")) .bt_axis_parts(ax_x)
  if (!is.null(x_parts)) {
    # The guide cannot leave out a part of the line.
    edge <- if (isTRUE(ax_y$reverse)) Inf else -Inf
    chart <- chart + ggplot2::annotate("segment", x = x_parts[, 1L], xend = x_parts[, 2L], y = edge, yend = edge, linewidth = 0.9)
  }

  leg_pos <- if (has_legend) .bt_or(spec$legend$position, "bottom") else "none"
  use_theme <- if (!is.null(theme)) theme else theme_bayestools(legend_position = leg_pos)
  chart <- chart + use_theme

  extra_theme <- list(legend.position = leg_pos)
  if (!is.null(cex.axis)) extra_theme$axis.text <- ggplot2::element_text(size = ggplot2::rel(0.9 * cex.axis))
  if (!is.null(cex.lab))  extra_theme$axis.title <- ggplot2::element_text(size = ggplot2::rel(cex.lab))
  if (!is.null(cex.main)) extra_theme$plot.title <- ggplot2::element_text(size = ggplot2::rel(cex.main))
  if (!is.null(x_parts)) extra_theme$axis.line.x <- ggplot2::element_blank()
  if (identical(frame, "box")) {
    extra_theme$panel.border <- ggplot2::element_rect(colour = "black", fill = NA, linewidth = 0.45)
    extra_theme$axis.line <- ggplot2::element_blank()
  } else if (identical(frame, "none")) {
    extra_theme$axis.line <- ggplot2::element_blank()
    extra_theme$axis.ticks <- ggplot2::element_blank()
    extra_theme$axis.text <- ggplot2::element_blank()
  }
  chart <- chart + do.call(ggplot2::theme, extra_theme)

  attr(chart, "sec_axis") <- dual
  attr(chart, "bt_plot_spec") <- spec
  attr(chart, "bt_pure_spike") <- isTRUE(spec$metadata$pure_spike)
  attr(chart, "bt_dual_axis") <- dual
  attr(chart, "bt_spike_ratio") <- if (dual) ax_y2$ratio else if (isTRUE(spec$metadata$pure_spike)) 1 else NULL
  attr(chart, "bt_cap_height") <- if (isTRUE(spec$clipping$y_capped) && !isTRUE(spec$clipping$pole_only)) spec$clipping$cap_height else NULL
  attr(chart, "bt_y_cap_disabled") <- isFALSE(spec$layout$request$y_cap) || identical(spec$layout$request$y_cap, "none")
  attr(chart, "bt_xlim") <- ax_x$limits
  attr(chart, "bt_ylim") <- ax_y$limits
  if (dual) attr(chart, "bt_ylim2") <- ax_y2$limits
  attr(chart, "robma_probability_only") <- isTRUE(spec$metadata$pure_spike)
  if (dual) attr(chart, "robma_spike_ratio") <- ax_y2$ratio
  chart
}
