#' Plot posterior model probabilities
#'
#' Draw aligned strips whose widths are the posterior probabilities of the
#' models. Each row uses colour to show the supplied state of each model.
#'
#' @param model_probabilities Named numeric vector of posterior model
#'   probabilities. The names must be unique model IDs and the probabilities
#'   must sum to one up to numerical tolerance.
#' @param cells Data frame with character columns `model` (model ID), `row`
#'   (row ID), `label` (row label), and `state`. The optional character column
#'   `group` provides group labels, with `""` for ungrouped rows. Supply
#'   exactly one cell per model and row, with the same label and group for
#'   every cell of a row. Rows appear from top to bottom in order of first
#'   occurrence in `cells`.
#' @param plot_type Either `"base"` or `"ggplot"`.
#' @param ... Reserved for future use.
#' @param group_labels Whether to label consecutive groups of rows in the left
#'   margin. A group that reappears later has its label repeated.
#' @param labels Named character vector of optional label overrides, keyed
#'   by row ID.
#' @param decreasing Whether to sort models from highest to lowest probability.
#'   Set to `FALSE` to sort from lowest to highest. Ties retain the order in
#'   `model_probabilities`.
#' @param separator_probability Minimum posterior probability of a model whose
#'   boundaries with its neighbours are drawn as dotted separators within the
#'   rows, for example `0` for all models. Omit it to draw no separators.
#' @param model_ticks Whether to mark each boundary between models with a tick
#'   on the probability axis, half as long as the axis ticks.
#' @param col Named character vector of colours keyed by state. Built-in states
#'   are `"positive"` (blue), `"negative"` (red), `"included"` (black), and
#'   `"excluded"` (white). Supply a colour for each other state used in
#'   `cells`.
#' @param legend Whether to show a legend for visible states.
#' @param legend_position Place the legend in one row at `"bottom"` or `"top"`,
#'   or in one column at `"left"` or `"right"`.
#' @param state_labels Named character vector of optional legend labels keyed
#'   by state. Use `NA_character_` to omit an entry from the legend. Custom
#'   states use their keys as labels by default.
#'
#' @details
#' The caller supplies the model states. For example, directional states can
#' describe the sign of a within-model estimate, while inclusion states can
#' describe components without a signed estimate. Cells in a model share their
#' probability interval across all rows. Models with zero probability have
#' no visible cells. To select or reorder rows, pass the corresponding cells
#' in the desired row order.
#'
#' @return With `plot_type = "base"`, draws a plot and returns `NULL`
#'   invisibly. With `plot_type = "ggplot"`, returns a ggplot object with an
#'   integer `"n_rows"` attribute giving the number of displayed rows.
#' @seealso [plot_models()]
#' @examples
#' probabilities <- c(null = 0.2, effect = 0.5, full = 0.3)
#' cells <- data.frame(
#'   model = rep(names(probabilities), 2),
#'   row = rep(c("effect", "heterogeneity"), each = 3),
#'   label = rep(c("Effect", "Heterogeneity"), each = 3),
#'   state = c("excluded", "positive", "positive",
#'             "excluded", "excluded", "included")
#' )
#' plot_model_probabilities(probabilities, cells, legend = TRUE)
#' @md
#' @export
plot_model_probabilities <- function(model_probabilities, cells, plot_type = "base", ..., group_labels = FALSE,
                                     labels = NULL, decreasing = TRUE, separator_probability, model_ticks = TRUE,
                                     col = NULL, legend = FALSE, legend_position = "bottom", state_labels = NULL){

  rlang::check_dots_empty()
  check_bool(group_labels)
  check_bool(decreasing)
  if(missing(separator_probability)){
    separator_probability <- NULL
  }else{
    check_real(separator_probability, lower = 0, upper = 1, allow_NA = FALSE)
  }
  check_bool(model_ticks)
  check_bool(legend)
  check_char(legend_position, allow_values = c("bottom", "top", "left", "right"), allow_NA = FALSE)
  check_char(plot_type, allow_values = c("base", "ggplot"), allow_NA = FALSE)

  data <- .model_probability_plot_data(
    model_probabilities, cells, group_labels, labels, decreasing, col, state_labels,
    separator_probability = separator_probability, model_ticks = model_ticks
  )
  legend_at <- if(legend && length(data$legend_labels)) legend_position else "none"
  if(plot_type == "ggplot"){
    return(.model_probability_plot_ggplot(data, legend_at))
  }
  .model_probability_plot_base(data, legend_at)
  invisible(NULL)
}

.model_probability_check_names <- function(x, name){

  keys <- names(x)
  if(length(x) && (is.null(keys) || anyNA(keys) || any(!nzchar(keys)) || anyDuplicated(keys))){
    stop("The '", name, "' argument must have unique, nonempty names.", call. = FALSE)
  }
}

.model_probability_plot_data <- function(model_probabilities, cells, group_labels, labels,
                                        decreasing, col, state_labels,
                                        separator_probability = NULL, model_ticks = TRUE){

  check_real(model_probabilities, lower = 0, upper = 1, check_length = 0, allow_NA = FALSE)
  .model_probability_check_names(model_probabilities, "model_probabilities")
  if(abs(sum(model_probabilities) - 1) > sqrt(.Machine$double.eps)){
    stop("The 'model_probabilities' argument must sum to one.", call. = FALSE)
  }

  columns <- c("model", "row", "label", "state")
  if(!is.data.frame(cells) || !nrow(cells) ||
     !all(columns %in% names(cells)) || anyDuplicated(names(cells))){
    stop("The 'cells' argument must be a nonempty data frame with 'model', 'row', 'label', and 'state' columns.",
         call. = FALSE)
  }
  cells <- as.data.frame(cells)
  if(!"group" %in% names(cells)){
    cells$group <- ""
  }
  cells <- cells[c(columns, "group")]
  for(column in names(cells)){
    check_char(cells[[column]], paste0("cells$", column), check_length = 0, allow_NA = FALSE)
  }
  if(any(!nzchar(cells$row)) || any(!nzchar(cells$label)) || any(!nzchar(cells$state))){
    stop("The 'row', 'label', and 'state' columns in 'cells' must contain nonempty strings.", call. = FALSE)
  }
  rows <- cells[!duplicated(cells$row), c("row", "label", "group")]
  if(any(!cells$model %in% names(model_probabilities)) ||
     nrow(cells) != length(model_probabilities) * nrow(rows) || anyDuplicated(cells[c("row", "model")])){
    stop("The 'cells' argument must contain exactly one cell for each model and row.", call. = FALSE)
  }
  row_index <- match(cells$row, rows$row)
  if(any(cells$label != rows$label[row_index]) || any(cells$group != rows$group[row_index])){
    stop("The 'label' and 'group' in 'cells' must be constant within each row.", call. = FALSE)
  }

  check_char(labels, check_length = 0, allow_NULL = TRUE, allow_NA = FALSE)
  .model_probability_check_names(labels, "labels")
  label_rows <- match(names(labels), rows$row)
  if(anyNA(label_rows) || any(!nzchar(labels))){
    stop("The 'labels' argument must contain nonempty labels keyed by displayed row IDs.", call. = FALSE)
  }
  if(length(labels)){
    rows$label[label_rows] <- unname(labels)
  }

  palette <- c(excluded = "#FFFFFF", positive = "#316DA4", negative = "#BD4E48", included = "#252525")
  legend_labels <- c(positive = "Positive", negative = "Negative", included = "Included", excluded = "Excluded")
  check_char(col, check_length = 0, allow_NULL = TRUE, allow_NA = FALSE)
  .model_probability_check_names(col, "col")
  palette[names(col)] <- col
  missing_colors <- setdiff(unique(cells$state), names(palette))
  if(length(missing_colors)){
    stop("Supply a colour in 'col' for each state without a default: '", paste(missing_colors, collapse = "', '"),
         "'.", call. = FALSE)
  }
  rgba <- tryCatch(grDevices::col2rgb(palette, alpha = TRUE), error = function(e){
    stop("The 'col' argument must contain valid R colours.", call. = FALSE)
  })
  check_char(state_labels, check_length = 0, allow_NULL = TRUE)
  .model_probability_check_names(state_labels, "state_labels")
  if(any(!names(state_labels) %in% names(palette)) || any(!is.na(state_labels) & !nzchar(state_labels))){
    stop("The 'state_labels' argument must contain nonempty labels keyed by states with a colour.", call. = FALSE)
  }
  custom_states <- setdiff(names(palette), names(legend_labels))
  legend_labels[custom_states] <- custom_states
  legend_labels[names(state_labels)] <- state_labels

  n_rows <- nrow(rows)
  rows$y <- rev(seq_len(n_rows))
  groups <- rle(if(group_labels) rows$group else rep("", n_rows))
  rows$run <- factor(rep(seq_along(groups$lengths), groups$lengths))
  runs <- data.frame(
    run = levels(rows$run),
    label = groups$values,
    y = rows$y[cumsum(groups$lengths)] + (groups$lengths - 1) / 2
  )
  row_rules <- rows[seq_len(n_rows - 1L), c("run", "y")]
  row_rules$y <- row_rules$y - 0.5
  row_rules$group_boundary <- diff(as.integer(rows$run)) != 0L
  line_colour <- "#939DA5"
  row_rules$colour <- ifelse(row_rules$group_boundary, "#737D86", "#A6AFB685")

  model_probabilities <- model_probabilities[order(model_probabilities, decreasing = decreasing, method = "radix")]
  ends <- c(0, cumsum(model_probabilities))
  model_index <- match(cells$model, names(model_probabilities))
  cells$xmin <- ends[model_index]
  cells$xmax <- ends[model_index + 1L]
  cells$ymin <- rows$y[row_index] - 0.5
  cells$ymax <- rows$y[row_index] + 0.5
  cells$run <- rows$run[row_index]
  cells <- cells[order(row_index, model_index), ]
  cells <- cells[cells$xmax > cells$xmin & cells$xmin < 1, ]
  # One axis tick at each boundary between displayed models.
  positive <- model_probabilities[model_probabilities > 0]
  splits <- unname(cumsum(positive)[-length(positive)])
  split_ticks <- if(model_ticks) splits[splits < 1] else numeric()

  # Separators bound the models with at least 'separator_probability'.
  boundaries <- cells[0L, c("xmin", "ymin", "ymax", "run")]
  boundaries$colour <- character()
  if(!is.null(separator_probability)){
    left <- seq_len(nrow(cells) - 1L)
    right <- left + 1L
    neighbour <- pmax(model_probabilities[cells$model[left]], model_probabilities[cells$model[right]])
    adjacent <- cells$row[left] == cells$row[right] & neighbour >= separator_probability
    boundaries <- cells[right[adjacent], c("xmin", "ymin", "ymax", "run")]
    left_states <- cells$state[left[adjacent]]
    right_states <- cells$state[right[adjacent]]
    # Use pale dots where both neighbouring fills (as they appear on a white
    # panel) are dark. Each separator is a half-transparent stroke. Between two
    # opaque fills it is composited over them and drawn opaque: the Windows
    # graphics device draws each translucent stroke about 200 times slower, and
    # a plot of thousands of models has one separator per cell. Over a
    # translucent fill the background is unknown, so the stroke stays translucent.
    brightness <- drop(c(0.21, 0.72, 0.07) %*% rgba[1:3, , drop = FALSE])
    dark <- stats::setNames(255 + (brightness - 255) * rgba[4L, ] / 255 < 145, names(palette))
    strokes <- ifelse(dark[left_states] & dark[right_states], "#FFFFFF", "#68747E")
    opaque <- rgba[4L, left_states] == 255L & rgba[4L, right_states] == 255L
    background <- (rgba[1:3, left_states, drop = FALSE] + rgba[1:3, right_states, drop = FALSE]) / 2
    stroke_alpha <- 128 / 255
    composite <- stroke_alpha * grDevices::col2rgb(strokes) + (1 - stroke_alpha) * background
    colour <- paste0(strokes, "80", recycle0 = TRUE)
    colour[opaque] <- grDevices::rgb(t(round(composite[, opaque, drop = FALSE])), maxColorValue = 255)
    boundaries$colour <- colour
  }

  visible_states <- names(palette)[names(palette) %in% cells$state]
  # A row-labelled active state can share the excluded fill (e.g., a no-bias prior).
  # Outline its cells so that they remain distinguishable from inactive cells.
  same_fill <- colSums(rgba != rgba[, "excluded"]) == 0L
  outlined_states <- names(palette)[same_fill & is.na(legend_labels[names(palette)])]
  outlined <- cells[cells$state %in% outlined_states, ]
  legend_labels <- legend_labels[visible_states]
  list(
    cells = cells, rows = rows, runs = runs, row_rules = row_rules, boundaries = boundaries,
    outlined = outlined, model_ticks = split_ticks,
    palette = palette[visible_states], legend_labels = legend_labels[!is.na(legend_labels)],
    ticks = c(0, 0.25, 0.50, 0.75, 1), tick_labels = c("0", "0.25", "0.50", "0.75", "1"),
    axis_title = "Posterior Probability", line_colour = line_colour
  )
}

.model_probability_plot_base <- function(data, legend_at){

  # Advance to the next layout panel before measuring its figure dimensions.
  old_par <- graphics::par(mai = rep(0, 4L))
  on.exit(graphics::par(old_par))
  graphics::plot.new()

  rows <- data$rows
  runs <- data$runs[nzchar(data$runs$label), ]
  cells <- data$cells
  boundaries <- data$boundaries
  row_rules <- data$row_rules
  line_inches <- graphics::par("csi") * graphics::par("mex")
  figure_inches <- graphics::par("fin")
  axis_cex <- 0.8 * graphics::par("cex.axis")
  group_cex <- axis_cex * 0.9
  left_margin <- max(graphics::strwidth(rows$label, units = "inches", cex = axis_cex)) + 0.2
  if(nrow(runs)){
    group_width <- graphics::strwidth(runs$label, units = "inches", cex = group_cex, font = 2)
    left_margin <- left_margin + max(group_width) + 0.2
  }

  legend_cex <- 0.85
  margins <- c(3 * line_inches, left_margin, 0.15, 0.2)
  if(legend_at != "none"){
    horizontal <- legend_at %in% c("bottom", "top")
    legend_fill <- unname(data$palette[names(data$legend_labels)])
    # plot.new() has a full-figure panel here. Measure the same legend that will be drawn.
    measure <- graphics::legend(0, 0, legend = unname(data$legend_labels), fill = legend_fill,
                                horiz = horizontal, cex = legend_cex, plot = FALSE)$rect
    legend_width <- diff(graphics::grconvertX(c(0, measure$w), "user", "inches"))
    legend_height <- diff(graphics::grconvertY(c(0, measure$h), "user", "inches"))
    scale <- min(1, figure_inches[1L] / legend_width, figure_inches[2L] / legend_height)
    legend_cex <- legend_cex * scale
    side <- match(legend_at, c("bottom", "left", "top", "right"))
    margins[side] <- margins[side] + scale * (if(horizontal) legend_height else legend_width)
  }
  plot_inches <- figure_inches - c(margins[2L] + margins[4L], margins[1L] + margins[3L])
  if(any(plot_inches <= 0)){
    stop("The current figure is too small for the plot margins. Enlarge the graphics device or shorten the labels.",
         call. = FALSE)
  }
  graphics::par(mai = margins)
  graphics::plot.window(c(0, 1), c(0.5, nrow(rows) + 0.5), xaxs = "i", yaxs = "i")
  graphics::rect(cells$xmin, cells$ymin, cells$xmax, cells$ymax, col = data$palette[cells$state], border = NA)
  outlined <- data$outlined
  if(nrow(outlined)){
    graphics::rect(outlined$xmin, outlined$ymin, outlined$xmax, outlined$ymax,
                   border = "#525B63", lwd = 1)
  }
  if(nrow(boundaries)){
    graphics::segments(boundaries$xmin, boundaries$ymin, boundaries$xmin, boundaries$ymax,
                       col = boundaries$colour, lty = 3, lwd = 0.7)
  }
  group_rules <- row_rules[row_rules$group_boundary, ]
  row_rules <- row_rules[!row_rules$group_boundary, ]
  gutter_x <- graphics::grconvertX((margins[2L] - left_margin + 0.1) / figure_inches[1L], "nfc", "user")
  if(nrow(row_rules)){
    graphics::segments(0, row_rules$y, 1, row_rules$y, lwd = 0.7, col = row_rules$colour)
  }
  if(nrow(group_rules)){
    graphics::segments(gutter_x, group_rules$y, 1, group_rules$y, lwd = 0.95, col = group_rules$colour, xpd = NA)
  }
  graphics::box(col = data$line_colour, lwd = 0.7)
  if(length(data$model_ticks)){
    graphics::axis(1L, at = data$model_ticks, labels = FALSE, lwd = 0, lwd.ticks = 0.7,
                   col.ticks = data$line_colour, tcl = -0.1)
  }
  graphics::axis(1L, at = data$ticks, labels = data$tick_labels, lwd = 0, lwd.ticks = 0.7,
                 col.ticks = data$line_colour, cex.axis = axis_cex, tcl = -0.2, mgp = c(2, 0.55, 0))
  graphics::title(xlab = data$axis_title, line = 1.85, cex.lab = 0.95 * graphics::par("cex.lab"))

  label_x <- graphics::grconvertX((margins[2L] - 0.1) / figure_inches[1L], "nfc", "user")
  graphics::text(label_x, rows$y, rows$label, adj = c(1, 0.5), xpd = NA, cex = axis_cex)
  if(nrow(runs)){
    graphics::text(gutter_x, runs$y, runs$label, adj = c(0, 0.5), xpd = NA, cex = group_cex, font = 2)
  }
  if(legend_at != "none"){
    xjust <- switch(legend_at, left = 0, right = 1, 0.5)
    yjust <- switch(legend_at, bottom = 0, top = 1, 0.5)
    graphics::legend(
      graphics::grconvertX(xjust, "nfc", "user"), graphics::grconvertY(yjust, "nfc", "user"),
      legend = unname(data$legend_labels), horiz = horizontal, fill = legend_fill,
      border = data$line_colour, bty = "n", xpd = NA, xjust = xjust, yjust = yjust, cex = legend_cex
    )
  }
}

.model_probability_plot_ggplot <- function(data, legend_at){

  horizontal <- legend_at %in% c("bottom", "top")
  row_rules <- data$row_rules
  group_rules <- row_rules[row_rules$group_boundary, ]
  # Each facet clips strokes at its edge. Draw both halves of the separator.
  lower_rules <- group_rules
  lower_rules$run <- factor(as.integer(group_rules$run) + 1L, levels = levels(row_rules$run))
  rule_mapping <- ggplot2::aes(x = 0, xend = 1, y = .data$y, yend = .data$y, colour = .data$colour)
  p <- ggplot2::ggplot(data$cells) +
    ggplot2::geom_rect(
      ggplot2::aes(xmin = .data$xmin, xmax = .data$xmax, ymin = .data$ymin,
                   ymax = .data$ymax, fill = .data$state)
    ) +
    ggplot2::geom_segment(
      ggplot2::aes(x = .data$xmin, xend = .data$xmin, y = .data$ymin, yend = .data$ymax,
                   colour = .data$colour),
      data = data$boundaries, linewidth = 0.25, linetype = "dotted", show.legend = FALSE
    ) +
    ggplot2::geom_segment(
      rule_mapping, data = row_rules[!row_rules$group_boundary, ], linewidth = 0.25, show.legend = FALSE
    ) +
    ggplot2::geom_segment(
      rule_mapping, data = rbind(group_rules, lower_rules), linewidth = 0.65, show.legend = FALSE
    ) +
    ggplot2::scale_colour_identity() +
    ggplot2::scale_fill_manual(
      values = data$palette, breaks = names(data$legend_labels), labels = unname(data$legend_labels),
      guide = ggplot2::guide_legend(
        nrow = if(horizontal) 1L, ncol = if(!horizontal) 1L, order = 1L,
        override.aes = list(colour = data$line_colour, linewidth = 0.25)
      )
    ) +
    ggplot2::scale_x_continuous(
      breaks = data$ticks, labels = data$tick_labels,
      minor_breaks = if(length(data$model_ticks)) data$model_ticks,
      guide = ggplot2::guide_axis(minor.ticks = length(data$model_ticks) > 0L)
    ) +
    ggplot2::scale_y_continuous(breaks = data$rows$y, labels = data$rows$label) +
    ggplot2::coord_cartesian(xlim = c(0, 1), expand = FALSE) +
    ggplot2::labs(x = data$axis_title, y = NULL, fill = NULL) +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      axis.text.y = ggplot2::element_text(hjust = 1, margin = ggplot2::margin(r = 6)),
      axis.ticks.x = ggplot2::element_line(colour = data$line_colour, linewidth = 0.25),
      axis.ticks.y = ggplot2::element_blank(),
      axis.ticks.length = grid::unit(2.5, "pt"),
      axis.minor.ticks.length.x = grid::unit(1.25, "pt"),
      panel.border = ggplot2::element_rect(fill = NA, colour = data$line_colour, linewidth = 0.25),
      panel.grid = ggplot2::element_blank(),
      legend.position = legend_at,
      legend.key = ggplot2::element_blank(),
      legend.key.size = grid::unit(0.9, "lines")
    )

  if(nrow(data$outlined)){
    p <- p + ggplot2::geom_rect(
      ggplot2::aes(xmin = .data$xmin, xmax = .data$xmax, ymin = .data$ymin, ymax = .data$ymax),
      data = data$outlined, fill = NA, colour = "#525B63", linewidth = 0.35, show.legend = FALSE
    )
  }
  if(any(nzchar(data$runs$label))){
    group_names <- stats::setNames(data$runs$label, data$runs$run)
    p <- p + ggplot2::facet_grid(
      rows = ggplot2::vars(run = .data$run), scales = "free_y", space = "free_y", switch = "y",
      labeller = ggplot2::labeller(run = ggplot2::as_labeller(group_names))
    ) +
      ggplot2::theme(
        panel.spacing.y = grid::unit(0, "pt"),
        strip.background = ggplot2::element_blank(),
        strip.placement = "outside",
        strip.text.y.left = ggplot2::element_text(angle = 0, face = "bold", hjust = 0)
      )
  }
  attr(p, "n_rows") <- nrow(data$rows)
  p
}
