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
  if (!is.null(lty) || !is.null(lwd)) {
    for (i in seq_along(spec$layers)) {
      l <- spec$layers[[i]]
      if (has_non_prior && identical(l$role, "prior")) next
      if (is.null(l$style)) l$style <- list()
      if (!is.null(lty)) l$style$lty <- lty
      if (!is.null(lwd)) l$style$lwd <- lwd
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
  if (!is.null(dots_prior) && is.list(dots_prior)) {
    p_col <- .bt_norm_colour(.bt_or(.bt_or(dots_prior$col, dots_prior$color), dots_prior$colour))
    p_lty <- .bt_or(dots_prior$lty, dots_prior$linetype)
    p_lwd <- .bt_or(dots_prior$lwd, dots_prior$linewidth)
    p_fill <- .bt_or(dots_prior$col.fill, dots_prior$fill)
    p_alpha <- dots_prior$alpha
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

bt_draw_plot.bt_plot_spec <- function(data, plot_type = "base", ...,
                                      add = FALSE, xlim = NULL, ylim = NULL, ylim2 = NULL,
                                      main = NULL, xlab = NULL, ylab = NULL, ylab2 = NULL,
                                      par_name = NULL,
                                      col = NULL, lty = NULL, lwd = NULL, pch = 21, bg = "grey70",
                                      cex = 1, cex.axis = 1, cex.lab = 1, cex.main = 1.1,
                                      las = 1, bty = "n", legend = NULL, legend_position = NULL,
                                      legend_title = NULL, legend_labels = NULL, dots_prior = NULL,
                                      y_cap = "auto", coverage = NULL, tail_iqr = NULL,
                                      x_range = NULL, theme = NULL,
                                      frame = c("floating", "box", "none")) {
  dots <- list(...)
  if (length(dots)) {
    nms <- names(dots)
    if (is.null(nms) || any(!nzchar(nms))) {
      .bt_plot_error("Unknown unnamed graphical option(s) in bt_draw_plot().", "BayesTools_plot_input")
    }
    if ("color" %in% nms && is.null(col)) { col <- dots$color; dots$color <- NULL }
    if ("colour" %in% nms && is.null(col)) { col <- dots$colour; dots$colour <- NULL }
    if ("linetype" %in% nms && is.null(lty)) { lty <- dots$linetype; dots$linetype <- NULL }
    if ("linewidth" %in% nms && is.null(lwd)) { lwd <- dots$linewidth; dots$linewidth <- NULL }
    if (length(dots)) {
      .bt_plot_error(paste0("Unknown graphical option(s): ", paste(names(dots), collapse = ", ")),
                     "BayesTools_plot_input")
    }
  }
  if (!is.character(plot_type) || length(plot_type) != 1L || !plot_type %in% c("base", "ggplot")) {
    .bt_plot_error("Supported plot_type values are 'base' and 'ggplot'.", "BayesTools_plot_input")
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
      x_range = .bt_or(x_range, .bt_or(req$x_range, .bt_or(data$metadata$x_range, "posterior"))),
      legend = if (!is.null(legend)) legend else data$legend$show
    )
  } else {
    data
  }
  spec <- .bt_apply_style_overrides(
    spec, col = col, lty = lty, lwd = lwd, dots_prior = dots_prior,
    main = main, xlab = xlab, ylab = ylab, ylab2 = ylab2, legend = legend,
    legend_position = legend_position, legend_title = legend_title,
    legend_labels = legend_labels
  )

  if (plot_type == "ggplot") {
    return(.bt_render_ggplot(
      spec, add = add, pch = pch, bg = bg, cex = cex,
      cex.axis = cex.axis, cex.lab = cex.lab, cex.main = cex.main,
      las = las, theme = theme, frame = frame,
      explicit_ratio = explicit_overlay_ratio
    ))
  }
  .bt_render_base(
    spec, add = add, pch = pch, bg = bg, cex = cex,
    cex.axis = cex.axis, cex.lab = cex.lab, cex.main = cex.main,
    las = las, bty = bty, frame = frame,
    explicit_ratio = explicit_overlay_ratio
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
                                       explicit_ratio = NULL) {
  has_spikes <- any(vapply(spec$layers, function(l) identical(l$type, "spike"), logical(1)))
  has_lines <- any(vapply(spec$layers, function(l) identical(l$type, "line"), logical(1)))
  if (has_lines && isTRUE(host_pure_spike) && !isTRUE(host_dual) && is.null(explicit_ratio)) {
    .bt_plot_error(
      "Cannot overlay a continuous density onto a probability-only plot.",
      "BayesTools_plot_input"
    )
  }
  ratio <- if (!is.null(explicit_ratio)) explicit_ratio else host_ratio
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
  layers <- spec$layers
  for (i in seq_along(layers)) {
    lay <- layers[[i]]
    if (identical(lay$type, "spike")) {
      d <- .bt_or(lay$draw_data, lay$data)
      if (!is.null(d) && nrow(d) && "mass" %in% names(d)) {
        d$y <- d$mass * ratio
        lay$draw_data <- d
      }
    } else if (identical(lay$type, "line")) {
      # Always recompute overlay clipping from the host cap (NULL means uncapped!)
      d <- .bt_or(lay$draw_data, lay$data)
      if (!is.null(d) && nrow(d)) {
        lay$clipped_data <- bt_clip_cue4(d, host_cap)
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

.bt_render_base <- function(spec, add = FALSE, pch = 21, bg = "grey70", cex = 1,
                            cex.axis = 1, cex.lab = 1, cex.main = 1.1,
                            las = 1, bty = "n", frame = "floating",
                            explicit_ratio = NULL) {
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

  if (!isTRUE(add)) {
    old_mar <- graphics::par("mar")
    new_mar <- old_mar
    if (dual && new_mar[4L] < 4.2) new_mar[4L] <- 4.2
    if (!identical(new_mar, old_mar)) {
      graphics::par(mar = new_mar)
      on.exit(graphics::par(mar = old_mar), add = TRUE)
    }

    xlim_use <- if (isTRUE(ax_x$reverse)) rev(ax_x$limits) else ax_x$limits
    ylim_use <- if (isTRUE(ax_y$reverse)) rev(ax_y$limits) else ax_y$limits

    graphics::plot(
      NA_real_, NA_real_,
      xlim = xlim_use, ylim = ylim_use,
      type = "n", xaxt = "n", yaxt = "n", bty = "n",
      xaxs = "r", yaxs = "r",
      main = .bt_or(.bt_title_to_r(spec$title), ""),
      xlab = .bt_or(.bt_title_to_r(ax_x$title), ""),
      ylab = .bt_or(.bt_title_to_r(ax_y$title), ""),
      las = las, cex.lab = cex.lab, cex.main = cex.main
    )

    if (!identical(frame, "none")) {
      x_ticks <- .bt_or(ax_x$ticks, graphics::axTicks(1))
      x_labs <- .bt_or(ax_x$labels, .bt_format_ticks(x_ticks))
      y_ticks <- .bt_or(ax_y$ticks, graphics::axTicks(2))
      y_labs <- .bt_or(ax_y$labels, .bt_format_ticks(y_ticks))
      graphics::axis(1, at = x_ticks, labels = x_labs, las = if (las %in% c(0, 1)) 1 else las,
                     cex.axis = cex.axis)
      graphics::axis(2, at = y_ticks, labels = y_labs, las = las, cex.axis = cex.axis)
      if (dual) {
        y2_ticks <- ax_y2$ticks
        y2_labs <- .bt_or(ax_y2$labels, .bt_format_ticks(y2_ticks))
        graphics::axis(4, at = y2_ticks * ax_y2$ratio, labels = y2_labs,
                       las = las, cex.axis = cex.axis)
        if (!is.null(ax_y2$title)) {
          y2_t <- .bt_title_to_r(ax_y2$title)
          if (!is.character(y2_t) || nzchar(y2_t)) {
            graphics::mtext(y2_t, side = 4, line = 2.8, cex = cex.lab)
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
      explicit_ratio = explicit_ratio
    )
  } else {
    spec$layers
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
      cex    = 0.85 * cex.axis
    )
  }

  if (!isTRUE(add) && grDevices::dev.cur() > 1L) {
    .bt_plot_state[[as.character(grDevices::dev.cur())]] <- list(
      usr = graphics::par("usr"),
      ylim = ax_y$limits,
      ylim2 = if (dual) ax_y2$limits else NULL,
      ratio = if (dual) ax_y2$ratio else if (isTRUE(spec$metadata$pure_spike)) 1 else NULL,
      pure_spike = isTRUE(spec$metadata$pure_spike),
      dual = dual,
      cap_height = if (isTRUE(spec$clipping$y_capped)) spec$clipping$cap_height else NULL
    )
  }

  invisible(spec)
}

.bt_build_gg_layers <- function(layers, pch = 21, bg = "grey70", cex = 1) {
  .data <- NULL
  gg_layers <- list()
  for (lay in layers) {
    tp <- lay$type
    st <- .bt_or(lay$style, list())
    gg_lwd <- .bt_or(st$lwd, 0.7)
    gg_lty <- .bt_or(st$lty, 1L)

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
            colour = gcol, linetype = use_lty, linewidth = gg_lwd, inherit.aes = FALSE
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
        colour = col_arg, linetype = lty_arg, linewidth = lwd_arg,
        arrow = grid::arrow(length = grid::unit(2, "mm")), inherit.aes = FALSE
      )
    } else if (identical(tp, "point")) {
      d <- lay$data
      if (is.null(d) || !nrow(d)) next
      gg_layers[[length(gg_layers) + 1L]] <- ggplot2::geom_point(
        data = d, mapping = ggplot2::aes(x = .data$x, y = .data$y),
        shape = .bt_or(st$pch, pch),
        colour = as.character(.bt_norm_colour(.bt_or(st$col, "black")))[1L],
        fill = .bt_or(st$bg, bg), size = .bt_or(st$cex, cex) * 1.8, inherit.aes = FALSE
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

ggplot_add.bt_gg_overlay <- function(object, plot, ...) {
  host_ratio <- attr(plot, "bt_spike_ratio", exact = TRUE)
  if (is.null(host_ratio)) host_ratio <- attr(plot, "robma_spike_ratio", exact = TRUE)
  host_pure <- isTRUE(attr(plot, "bt_pure_spike", exact = TRUE)) ||
    isTRUE(attr(plot, "robma_probability_only", exact = TRUE))
  host_dual <- isTRUE(attr(plot, "bt_dual_axis", exact = TRUE)) || isTRUE(attr(plot, "sec_axis", exact = TRUE))
  host_cap <- attr(plot, "bt_cap_height", exact = TRUE)
  layers <- .bt_prepare_overlay_layers(
    object$spec,
    host_ratio = host_ratio,
    host_cap = host_cap,
    host_pure_spike = host_pure,
    host_dual = host_dual,
    explicit_ratio = object$explicit_ratio
  )
  gg_layers <- .bt_build_gg_layers(layers, pch = object$pch, bg = object$bg, cex = object$cex)
  for (gl in gg_layers) plot <- plot + gl
  plot
}

.bt_render_ggplot <- function(spec, add = FALSE, pch = 21, bg = "grey70", cex = 1,
                              cex.axis = 1, cex.lab = 1, cex.main = 1.1,
                              las = 1, theme = NULL, frame = "floating",
                              explicit_ratio = NULL) {
  .data <- NULL
  ax_x <- spec$axes$x
  ax_y <- spec$axes$y
  ax_y2 <- spec$axes$y2
  dual <- !is.null(ax_y2)

  if (isTRUE(add)) {
    return(structure(
      list(spec = spec, pch = pch, bg = bg, cex = cex, explicit_ratio = explicit_ratio),
      class = "bt_gg_overlay"
    ))
  }

  gg_layers <- .bt_build_gg_layers(spec$layers, pch = pch, bg = bg, cex = cex)

  chart <- ggplot2::ggplot()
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

  x_scale <- if (isTRUE(ax_x$reverse)) {
    ggplot2::scale_x_reverse(breaks = ax_x$ticks, labels = .bt_or(ax_x$labels, ggplot2::waiver()),
                             expand = ggplot2::expansion(mult = 0.04))
  } else {
    ggplot2::scale_x_continuous(breaks = ax_x$ticks, labels = .bt_or(ax_x$labels, ggplot2::waiver()),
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
    ggplot2::scale_y_reverse(breaks = ax_y$ticks, labels = .bt_or(ax_y$labels, ggplot2::waiver()),
                             expand = ggplot2::expansion(mult = 0.04), sec.axis = sec_ax)
  } else {
    ggplot2::scale_y_continuous(breaks = ax_y$ticks, labels = .bt_or(ax_y$labels, ggplot2::waiver()),
                                expand = ggplot2::expansion(mult = 0.04), sec.axis = sec_ax)
  }

  chart <- chart +
    x_scale +
    y_scale +
    ggplot2::coord_cartesian(xlim = ax_x$limits, ylim = ax_y$limits, expand = TRUE) +
    ggplot2::labs(title = .bt_title_to_r(spec$title),
                  x = .bt_title_to_r(ax_x$title),
                  y = .bt_title_to_r(ax_y$title))

  if (identical(frame, "floating")) {
    if (dual) {
      chart <- chart + ggplot2::guides(
        x = ggplot2::guide_axis(cap = "both"),
        y = ggplot2::guide_axis(cap = "both"),
        y.sec = ggplot2::guide_axis(cap = "both")
      )
    } else {
      chart <- chart + ggplot2::guides(
        x = ggplot2::guide_axis(cap = "both"),
        y = ggplot2::guide_axis(cap = "both")
      )
    }
  }

  leg_pos <- if (has_legend) .bt_or(spec$legend$position, "bottom") else "none"
  use_theme <- if (!is.null(theme)) theme else theme_bayestools(legend_position = leg_pos)
  chart <- chart + use_theme

  extra_theme <- list(legend.position = leg_pos)
  if (!identical(cex.axis, 1)) extra_theme$axis.text <- ggplot2::element_text(size = ggplot2::rel(0.9 * cex.axis))
  if (!identical(cex.lab, 1)) extra_theme$axis.title <- ggplot2::element_text(size = ggplot2::rel(cex.lab))
  if (!identical(cex.main, 1.1)) extra_theme$plot.title <- ggplot2::element_text(size = ggplot2::rel(cex.main))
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
  attr(chart, "bt_cap_height") <- if (isTRUE(spec$clipping$y_capped)) spec$clipping$cap_height else NULL
  attr(chart, "robma_probability_only") <- isTRUE(spec$metadata$pure_spike)
  if (dual) attr(chart, "robma_spike_ratio") <- ax_y2$ratio
  chart
}
