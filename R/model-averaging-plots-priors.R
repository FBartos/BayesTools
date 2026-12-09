#' @title Plot a list of prior distributions
#'
#' @param prior_list list of prior distributions
#' @param prior_list_mu list of priors for the mu parameter, required for the
#' PET-PEESE regression bands (\code{individual = FALSE}) and refused otherwise:
#' an individual plot shows the density of one coefficient and does not use it
#' @param effect_direction direction of the effect for PET-PEESE
#' regression. Use \code{"positive"} (default) for
#' \code{mu + PET*se + PEESE*se^2} or \code{"negative"} for
#' \code{mu - PET*se - PEESE*se^2}.
#' @param legend whether factor legends should be drawn.
#' @param legend_title optional title for factor legends.
#' @param legend_labels optional labels for factor legend levels.
#' @param legend_position optional legend position for factor legends.
#' @param ... additional graphical arguments. For mixed continuous and point
#' distributions, \code{ylim} controls the density axis, \code{ylim2} controls
#' the probability-mass axis, and \code{ylab2} controls its label.
#' @inheritParams density.prior
#' @inheritParams plot.prior
#'
#' @return \code{plot_prior_list} returns either \code{NULL} or
#' an object of class 'ggplot' if plot_type is \code{plot_type = "ggplot"}.
#'
#' @details Automatic prior-coordinate ranges use a common source grid before
#' transformation, regardless of \code{transformation_settings}. An endpoint
#' with an infinite image uses the union of participating component marginal tail
#' quantiles, as described in [density.prior()]. This display convention keeps
#' exact atoms, mixture weights and prior support; explicit coordinates retain
#' their supplied interpretation. The nonindividual PET/PEESE and weightfunction
#' axes keep their standard-error and p-value meanings.
#'
#' @seealso [prior()] [lines_prior_list()]  [geom_prior_list()]
#' @export
plot_prior_list <- function(prior_list, plot_type = "base",
                            x_seq = NULL, xlim = NULL, x_range_quant = NULL, n_points = 500,
                            n_samples = 10000, force_samples = FALSE,
                            individual = FALSE, show_figures = if(individual) 1 else NULL,
                            transformation = NULL, transformation_arguments = NULL, transformation_settings = FALSE,
                            rescale_x = FALSE, par_name = NULL, prior_list_mu = NULL, effect_direction = "positive",
                            legend = TRUE, legend_title = NULL, legend_labels = NULL, legend_position = NULL, ...){

  # check input (most arguments are checked within density)
  check_list(prior_list, "prior_list")
  if(is.prior(prior_list) | !all(sapply(prior_list, is.prior)))
    stop("'prior_list' must be a list of priors.")
  check_char(plot_type, "plot_type", allow_values = c("base", "ggplot"))
  check_bool(individual, "individual")
  check_bool(rescale_x, "rescale_x")
  .check_transformation_input(transformation, transformation_arguments, transformation_settings)
  check_bool(legend, "legend", allow_NA = FALSE)
  check_int(show_figures, "show_figures", allow_NULL = TRUE)
  check_char(effect_direction, "effect_direction", allow_values = c("positive", "negative"))
  # check that there is no mixing of PET-PEESE and weightfunctions
  if(any(sapply(prior_list, is.prior.weightfunction)) & (any(sapply(prior_list, is.prior.PET)) | any(sapply(prior_list, is.prior.PEESE))))
    stop("weightfunction and PET-PEESE priors cannot be mixed within a 'prior_list'.")


  # get the plotting type
  if(any(sapply(prior_list, is.prior.weightfunction))){
    prior_type <- "weightfunction"
  }else if(any(sapply(prior_list, is.prior.PET)) | any(sapply(prior_list, is.prior.PEESE))){
    prior_type <- "PETPEESE"
  }else if(any(sapply(prior_list, is.prior.orthonormal))){
    prior_type <- "orthonormal"
  }else if(any(sapply(prior_list, is.prior.meandif))){
    prior_type <- "meandif"
  }else{
    prior_type <- "simple"

  }

  .plot_prior_list_check_mu(prior_type, individual, prior_list, prior_list_mu)

  # an individual PET-PEESE plot shows the density of one coefficient
  if(prior_type == "PETPEESE" && individual){
    prior_list <- .plot_prior_list_individual_bias(prior_list)
  }


  # automatic ranges are source coordinates: .plot_data_prior_list.simple() applies the convention
  automatic_range <- .density.prior_automatic_range(prior_list, xlim, x_seq, individual)
  # get the plotting range
  if(is.null(xlim) & is.null(x_seq)){
    if(prior_type %in% c("weightfunction", "PETPEESE") & !individual){
      xlim      <- c(0, 1)
    }else if(prior_type %in% c("simple", "orthonormal", "meandif")){
      # a term of a gated R-squared budget spans the window of plot() of the
      # term: that of its continuous part and its atom at zero; the total of
      # a core that of its prior law
      window_list <- unlist(lapply(prior_list, function(prior){
        if(.plot_prior_is_R2_gated_term(prior)) .bt_R2_gated_plot_components(prior) else
          if(is.prior.R2_budget(prior)) .plot_prior_R2_core_components(prior) else list(prior)
      }), recursive = FALSE)
      xlim   <- do.call(rbind, lapply(window_list, range, quantiles = x_range_quant))
      xlim   <- range(pretty(range(as.vector(xlim))))
    }
  }


  # get the plotting data
  if(prior_type == "weightfunction" && individual){
    stop("'individual = TRUE' is not supported for weightfunction prior lists. Plot a single weightfunction prior, or the full mapped weightfunction.", call. = FALSE)
  }

  if(prior_type == "weightfunction" && !individual){
    # special dispatching for visualizing the whole weightfunction

    # use analytical marginal summaries of the mapped cumulative Dirichlet weights
    plot_data <- .plot_data_prior_list.weightfunction(prior_list, x_seq = x_seq, x_range = xlim, x_range_quant = x_range_quant,
                                                      n_points = n_points, n_samples = n_samples)
    plot <- .plot.prior.weightfunction(prior_list, plot_type = plot_type, plot_data = plot_data, rescale_x = rescale_x, par_name = par_name, ...)

  }else if(prior_type == "PETPEESE" && !individual){
    # special dispatching for visualizing the PET-PEESE regression

    # use deterministic linear-combination summaries when supported, with a sampling fallback
    plot_data <- .plot_data_prior_list.PETPEESE(prior_list, x_seq = x_seq, x_range = xlim, x_range_quant = x_range_quant,
                                                n_points = n_points, n_samples = n_samples,
                                                transformation = transformation, transformation_arguments = transformation_arguments,
                                                transformation_settings = transformation_settings, prior_list_mu = prior_list_mu,
                                                effect_direction = effect_direction, force_samples = force_samples)
    plot <- .plot.prior.PETPEESE(prior_list, plot_type = plot_type, plot_data = plot_data, par_name = par_name, ...)

  }else if(prior_type %in% c("simple", "orthonormal", "meandif") ||
           (individual && prior_type == "PETPEESE")){
    # regular prior distributions (or individual plots for parameters from PET-PEESE)

    # solve analytically
    plot_data <- .plot_data_prior_list.simple(prior_list, x_seq = x_seq, x_range = xlim, x_range_quant = x_range_quant,
                                              n_points = n_points, n_samples = n_samples, force_samples = force_samples, individual = individual,
                                              transformation = transformation, transformation_arguments = transformation_arguments,
                                              transformation_settings = transformation_settings, automatic_range = automatic_range)
    if(any(sapply(plot_data, inherits, what = "density.prior.factor"))){
      plot <- .plot_prior_list.factor(
        plot_data = plot_data, plot_type = plot_type, par_name = par_name,
        legend = legend, legend_title = legend_title, legend_labels = legend_labels,
        legend_position = legend_position, ...
      )
    }else{
      plot <- .plot_prior_list.both(plot_data = plot_data, plot_type = plot_type, par_name = par_name, ...)
    }

  }else{
    stop("Unable to dispatch plot_prior_list() for this prior combination.", call. = FALSE)
  }


  if(plot_type == "ggplot"){
    return(plot)
  }else{
    return(invisible())
  }
}

# The mu priors of the prior-list plots: the PET-PEESE regression bands need
# them, every other plot does not use them.
.plot_prior_list_check_mu <- function(prior_type, individual, prior_list, prior_list_mu){

  if(prior_type == "PETPEESE" && !individual){
    check_list(prior_list_mu, "prior_list_mu", check_length = length(prior_list))
    if(is.prior(prior_list_mu) | !all(sapply(prior_list_mu, is.prior)))
      stop("'prior_list_mu' must be a list of priors (priors for the mu parameter are required for plotting PET-PEESE).")
  }else if(!is.null(prior_list_mu)){
    if(prior_type == "PETPEESE"){
      stop("'prior_list_mu' is used only by the PET-PEESE regression bands ('individual = FALSE'): ",
           "an individual plot ('individual = TRUE') shows the density of one coefficient and does not use it.",
           call. = FALSE)
    }
    stop("'prior_list_mu' is required only for PET-PEESE plots.")
  }

  invisible(NULL)
}

# The individual density of a PET-PEESE prior list is the density of one
# coefficient: a list with both PET and PEESE priors has no such law, and the
# models without the coefficient (prior_none()) fix it at zero.
.plot_prior_list_individual_bias <- function(prior_list){

  if(any(vapply(prior_list, is.prior.PET, logical(1))) &&
     any(vapply(prior_list, is.prior.PEESE, logical(1)))){
    stop("'individual = TRUE' is unavailable for prior lists that contain both PET and PEESE priors: ",
         "the two priors belong to different coefficients. ",
         "Plot the PET priors and the PEESE priors (each with its 'prior_none()' models) in separate lists, ",
         "or use 'individual = FALSE' with 'prior_list_mu' for the combined regression.", call. = FALSE)
  }

  for(i in seq_along(prior_list)){
    if(is.prior.none(prior_list[[i]])){
      parent <- prior_list[[i]]
      spike  <- .prior_density_copy_parent_attributes(prior("point", parameters = list(location = 0)), parent)
      if(is.null(attr(spike, "model_probability_declaration", exact = TRUE))){
        spike <- .set_prior_model_weight(spike, .prior_model_weight(parent))
      }
      prior_list[[i]] <- spike
    }
  }

  prior_list
}
.plot_prior_scaled_overlay <- function(renderer, plot_data, axis_data, par_name, dots){

  # The receiving plot is known only when ggplot2 adds these layers.
  args <- c(list(plot_data = plot_data, axis_data = axis_data, par_name = par_name,
                 plot_type = "ggplot", add = TRUE), dots)
  .bt_ggplot_prior_overlay(function(scale){
    args$scale_y2 <- scale
    do.call(renderer, args)$geoms
  }, plot_data, scale_y2 = .plot_scale_y2_resolve(axis_data, dots))
}

.plot_prior_axes <- function(plot_data, par_name, dots){

  xlim      <- range(as.vector(sapply(plot_data, attr, which = "x_range")))

  main      <- ""
  xlab      <- if(!is.null(par_name)) par_name else ""

  has_simple <- any(sapply(plot_data, inherits, what = "density.prior.simple"))
  has_point  <- any(sapply(plot_data, inherits, what = "density.prior.point"))

  if(has_simple && (has_point || !is.null(dots[["ylim2"]]))){
    type  <- "both"
    ylab  <- "Density"
    ylab2 <- "Probability"
    ylim  <- range(as.vector(sapply(plot_data[sapply(plot_data, inherits, what = "density.prior.simple")], attr, which = "y_range", exact = TRUE)))
    ylim2 <- if(has_point){
      range(as.vector(sapply(plot_data[sapply(plot_data, inherits, what = "density.prior.point")], attr, which = "y_range", exact = TRUE)))
    }else{
      dots[["ylim2"]]
    }
  }else if(has_simple){
    type  <- "simple"
    ylab  <- "Density"
    ylim  <- range(as.vector(sapply(plot_data[sapply(plot_data, inherits, what = "density.prior.simple")], attr, which = "y_range", exact = TRUE)))
    ylab2 <- NULL
    ylim2 <- NULL
  }else if(has_point){
    type  <- "point"
    ylab  <- "Probability"
    ylim  <- range(as.vector(sapply(plot_data[sapply(plot_data, inherits, what = "density.prior.point")],  attr, which = "y_range", exact = TRUE)))
    ylab2 <- NULL
    ylim2 <- NULL
  }


  # add it to the user input if desired
  if(is.null(dots[["main"]]))  dots$main  <-  main
  if(is.null(dots[["xlab"]]))  dots$xlab  <-  xlab
  if(is.null(dots[["ylab"]]))  dots$ylab  <-  ylab
  if(is.null(dots[["ylab2"]])) dots$ylab2 <-  ylab2
  if(is.null(dots[["xlim"]]))  dots$xlim  <-  xlim
  if(is.null(dots[["ylim"]]))  dots$ylim  <-  ylim
  if(is.null(dots[["ylim2"]])) dots$ylim2 <-  ylim2
  list(dots = dots, type = type)
}
.plot_prior_list.both <- function(plot_data, plot_type, par_name = NULL, scale_y2 = NULL, add = FALSE,
                                  axis_data = plot_data, ...){

  if(plot_type == "ggplot" && add && is.null(scale_y2)){
    return(.plot_prior_scaled_overlay(.plot_prior_list.both, plot_data, axis_data, par_name, list(...)))
  }

  axes <- .plot_prior_axes(axis_data, par_name, list(...))
  dots <- axes$dots
  type <- axes$type

  scale_y2_supplied <- !is.null(scale_y2)
  scale_y2_state    <- NULL
  if(!scale_y2_supplied && plot_type == "base" && add){
    scale_y2_state <- .plot_scale_y2_state_current()
    if(!is.null(scale_y2_state)){
      scale_y2 <- scale_y2_state[["scale_y2"]]
    }
  }
  if(is.null(scale_y2)){
    scale_y2 <- .plot_scale_y2_resolve(plot_data, dots)
  }
  if(type == "both"){
    dots$.scale_y2_resolved <- scale_y2
  }
  if(!scale_y2_supplied && !is.null(scale_y2_state)){
    .plot_point_mass_warn_outside(plot_data, scale_y2_state)
  }


  if(plot_type == "base"){

    if(!add){
      .plot.prior_empty(type, dots)
    }

    for(i in seq_along(plot_data)){
      if(inherits(plot_data[[i]], what = "density.prior.simple")){
        args           <- dots
        args$plot_data <- plot_data[[i]]
        do.call(.lines.prior.simple, args)
      }else if(inherits(plot_data[[i]], what = "density.prior.point")){
        args           <- dots
        args$scale_y2  <- scale_y2
        args$plot_data <- plot_data[[i]]
        do.call(.lines.prior.point, args)
      }
    }
    plot <- list(scale_y2 = scale_y2)

  }else if(plot_type == "ggplot"){

    plot <- list()

    for(i in seq_along(plot_data)){
      if(inherits(plot_data[[i]], what = "density.prior.simple")){
        args           <- dots
        args$plot_data <- plot_data[[i]]
        plot           <- c(plot, do.call(.geom_prior.simple, args))
      }else if(inherits(plot_data[[i]], what = "density.prior.point")){
        args           <- dots
        args$scale_y2  <- scale_y2
        args$plot_data <- plot_data[[i]]
        plot           <- c(plot, do.call(.geom_prior.point, args))
      }
    }

    if(!add){
      empty <- .ggplot.prior_empty(type, dots)
      state <- empty$bt_scale_y2_state
      plot <- empty + plot
      plot$bt_scale_y2_state <- state
    }else{
      plot <- .bt_ggplot_prior_overlay(plot, plot_data, scale_y2)
    }

  }

  # return the plots
  if(plot_type == "base"){
    return(invisible(plot))
  }else if(plot_type == "ggplot"){
    return(plot)
  }
}
.plot_prior_factor_component_level_name <- function(component){

  level_name <- attr(component, "level_name", exact = TRUE)
  if(!is.null(level_name) && length(level_name) == 1L && !is.na(level_name)){
    return(as.character(level_name))
  }

  if(inherits(component, "density.prior.factor")){
    level <- attr(component, "level", exact = TRUE)
    if(!is.null(level) && length(level) == 1L && !is.na(level)){
      return(as.character(level))
    }
  }

  NA_character_
}
# The legend label of each level: the rendered plot label its components
# carry ('level_legend', the level text of the level cell), otherwise the
# level name itself.
.plot_prior_factor_level_legends <- function(plot_data, component_levels,
                                             level_names_raw){

  legends <- vapply(plot_data, function(component){
    legend <- attr(component, "level_legend", exact = TRUE)
    if(is.character(legend) && length(legend) == 1L && !is.na(legend)) legend else NA_character_
  }, character(1))
  vapply(level_names_raw, function(level_name){
    level_legends <- legends[!is.na(component_levels) & component_levels == level_name &
                               !is.na(legends)]
    if(length(level_legends) > 0L) level_legends[[1L]] else level_name
  }, character(1), USE.NAMES = FALSE)
}
.plot_prior_factor_normalize_data <- function(plot_data){

  is_point  <- vapply(plot_data, inherits, logical(1), what = "density.prior.point")
  is_factor <- vapply(plot_data, inherits, logical(1), what = "density.prior.factor")

  component_levels <- vapply(plot_data, .plot_prior_factor_component_level_name, character(1))
  universe <- attr(plot_data, "factor_level_universe", exact = TRUE)
  if(is.null(universe)){
    for(component in plot_data){
      universe <- attr(component, "factor_level_universe", exact = TRUE)
      if(!is.null(universe)) break
    }
  }
  level_names_raw <- if(is.null(universe)){
    unique(component_levels[!is.na(component_levels)])
  }else{
    universe$name
  }
  level_names <- if(is.null(universe)){
    .plot_prior_factor_level_legends(plot_data, component_levels, level_names_raw)
  }else{
    universe$label
  }

  plot_data <- lapply(seq_along(plot_data), function(i){
    component <- plot_data[[i]]
    level_id  <- match(component_levels[i], level_names_raw)

    if(is.na(level_id)){
      level_id <- NA_integer_
    }

    attr(component, "plot_component") <- if(is_point[i]) "point" else if(is_factor[i]) "density" else "other"
    attr(component, "component_id")    <- i
    attr(component, "level_id")       <- level_id
    attr(component, "level_label")    <- if(!is.na(level_id)) level_names[level_id] else NA_character_

    component
  })
  names(plot_data) <- names(is_point)

  list(
    plot_data       = plot_data,
    points          = plot_data[is_point],
    densities       = plot_data[is_factor & !is_point],
    level_names_raw = level_names_raw,
    level_names     = level_names,
    universe        = universe
  )
}
.plot_factor_level_universe <- function(plot_data, level_names, labels = level_names,
                                        ordered = FALSE){

  universe <- data.frame(id = seq_along(level_names), name = as.character(level_names),
    label = as.character(labels), style_index = seq_along(level_names))
  attr(universe, "ordered") <- ordered
  for(i in seq_along(plot_data)){
    attr(plot_data[[i]], "factor_level_universe") <- universe
  }
  attr(plot_data, "factor_level_universe") <- universe
  plot_data
}
.plot_factor_palette <- function(n_levels){

  colors <- grDevices::palette.colors(palette = "Okabe-Ito")[-1L]
  if(n_levels <= length(colors)) return(colors[seq_len(n_levels)])
  c(colors, grDevices::hcl.colors(n_levels - length(colors), palette = "Dark 3"))
}
.plot_ordered_overlay_styles <- function(dots_prior, plot_data, dots){

  universe <- attr(plot_data, "factor_level_universe", exact = TRUE)
  if(is.null(universe) && length(plot_data) > 0L){
    universe <- attr(plot_data[[1L]], "factor_level_universe", exact = TRUE)
  }
  if(!isTRUE(attr(universe, "ordered", exact = TRUE))) return(dots_prior)
  if(is.null(dots_prior[["col"]])){
    dots_prior[["col"]] <- if(!is.null(dots[["col"]])) dots[["col"]] else if(
      is.null(dots[["lty"]]) || is.null(dots[["linetype"]])){
      .plot_factor_palette(nrow(universe))
    }else .plot.prior_settings()[["col"]]
  }
  if(is.null(dots_prior[["lty"]]) && is.null(dots_prior[["linetype"]])) dots_prior[["lty"]] <- 2
  dots_prior
}
.plot_prior_factor_style_value <- function(values, level_id, component_id, n_levels, default = NULL){

  if(is.null(values)){
    return(default)
  }

  if(length(values) == 1L){
    value <- values[[1L]]
  }else if(length(values) <= n_levels && length(level_id) == 1L && !is.na(level_id)){
    # A short level palette leaves later levels at their default, including
    # when a selected level is the first component being drawn.
    if(level_id > length(values)) return(default)
    value <- values[[level_id]]
  }else if(length(component_id) == 1L && !is.na(component_id) && is.finite(component_id) && component_id >= 1L && length(values) >= component_id){
    value <- values[[component_id]]
  }else if(length(level_id) == 1L && !is.na(level_id) && is.finite(level_id) && level_id >= 1L && length(values) >= level_id){
    value <- values[[level_id]]
  }else{
    return(default)
  }

  if(is.null(value) || length(value) == 0L || all(is.na(value))){
    return(default)
  }

  value
}
.plot_prior_factor_level_style_values <- function(values, plot_data, n_levels, default = NULL){

  out <- rep(default, n_levels)
  if(n_levels == 0L){
    return(out)
  }

  for(level_id in seq_len(n_levels)){
    component_ind <- which(vapply(plot_data, function(component){
      identical(attr(component, "level_id"), level_id)
    }, logical(1)))[1]

    component_id <- if(!is.na(component_ind)) attr(plot_data[[component_ind]], "component_id") else NA_integer_
    out[level_id] <- .plot_prior_factor_style_value(
      values       = values,
      level_id     = level_id,
      component_id = component_id,
      n_levels     = n_levels,
      default      = default
    )
  }

  out
}
.plot_prior_list.factor <- function(plot_data, plot_type, par_name = NULL, scale_y2 = NULL, add = FALSE,
                                  axis_data = plot_data, ...){

  if(plot_type == "ggplot" && add && is.null(scale_y2)){
    return(.plot_prior_scaled_overlay(.plot_prior_list.factor, plot_data, axis_data, par_name, list(...)))
  }

  axes <- .plot_prior_axes(axis_data, par_name, list(...))
  dots <- axes$dots
  type <- axes$type

  scale_y2_supplied <- !is.null(scale_y2)
  scale_y2_state    <- NULL
  if(!scale_y2_supplied && plot_type == "base" && add){
    scale_y2_state <- .plot_scale_y2_state_current()
    if(!is.null(scale_y2_state)){
      scale_y2 <- scale_y2_state[["scale_y2"]]
    }
  }
  if(is.null(scale_y2)){
    scale_y2 <- .plot_scale_y2_resolve(plot_data, dots)
  }
  if(type == "both"){
    dots$.scale_y2_resolved <- scale_y2
  }
  if(!scale_y2_supplied && !is.null(scale_y2_state)){
    .plot_point_mass_warn_outside(plot_data, scale_y2_state)
  }

  # normalize factor component metadata before rendering
  plot_data_normalized <- .plot_prior_factor_normalize_data(plot_data)
  level_names          <- plot_data_normalized[["level_names"]]
  if(!is.null(dots[["legend_labels"]])){
    if(length(dots[["legend_labels"]]) != length(level_names)){
      stop("'legend_labels' must have the same length as the number of factor levels.", call. = FALSE)
    }
    level_names <- as.character(dots[["legend_labels"]])
    plot_data_normalized[["level_names"]] <- level_names
    plot_data_normalized[["plot_data"]] <- lapply(plot_data_normalized[["plot_data"]], function(component){
      level_id <- attr(component, "level_id")
      if(length(level_id) == 1L && !is.na(level_id)){
        attr(component, "level_label") <- level_names[level_id]
      }
      component
    })
    plot_data_normalized[["points"]] <- plot_data_normalized[["plot_data"]][
      vapply(plot_data_normalized[["plot_data"]], inherits, logical(1), what = "density.prior.point")
    ]
    plot_data_normalized[["densities"]] <- plot_data_normalized[["plot_data"]][
      vapply(plot_data_normalized[["plot_data"]], function(component){
        inherits(component, "density.prior.factor") && !inherits(component, "density.prior.point")
      }, logical(1))
    ]
  }
  visible <- attr(plot_data, "visible_levels", exact = TRUE)
  if(is.null(visible)) visible <- seq_along(level_names)
  plot_data_points     <- plot_data_normalized[["points"]]
  plot_data_factors    <- plot_data_normalized[["densities"]]
  curve_levels         <- vapply(plot_data_factors, attr, integer(1), "level_id")
  ordered              <- isTRUE(attr(plot_data_normalized$universe, "ordered", exact = TRUE))
  style_components     <- if(length(plot_data_factors) > 0L) plot_data_factors else plot_data_points


  # prepare legend information
  if(is.null(dots[["legend"]])){
    dots[["legend"]] <- TRUE
  }else{
    check_bool(dots[["legend"]], "legend", allow_NA = FALSE)
  }
  draw_legend <- isTRUE(dots[["legend"]])
  if(identical(dots[["legend_position"]], "none")){
    draw_legend <- FALSE
  }
  dots[["legend"]] <- draw_legend

  if(is.null(dots[["col"]]) & (is.null(dots[["lty"]]) | is.null(dots[["linetype"]]))){
    dots$col <- .plot_factor_palette(length(level_names))
  }
  # Posterior styles index the fitted levels. A longer palette must not be
  # interpreted as one colour per density or spike after selecting a subset.
  if(!is.null(plot_data_normalized$universe)){
    for(style in c("col", "lty", "linetype")){
      if(length(dots[[style]]) > length(level_names)) dots[[style]] <- dots[[style]][seq_along(level_names)]
    }
  }
  if(length(dots[["col"]]) == 1)      dots[["col"]]      <- rep(dots[["col"]],      length(level_names))
  if(length(dots[["lty"]]) == 1)      dots[["lty"]]      <- rep(dots[["lty"]],      length(level_names))
  if(length(dots[["linetype"]]) == 1) dots[["linetype"]] <- rep(dots[["linetype"]], length(level_names))

  level_col <- .plot_prior_factor_level_style_values(
    dots[["col"]],
    style_components,
    length(level_names),
    .plot.prior_settings()[["col"]]
  )
  level_lty <- .plot_prior_factor_level_style_values(
    dots[["lty"]],
    style_components,
    length(level_names),
    .plot.prior_settings()[["lty"]]
  )
  level_linetype <- .plot_prior_factor_level_style_values(
    dots[["linetype"]],
    style_components,
    length(level_names),
    .plot.prior_settings()[["lty"]]
  )


  if(plot_type == "base"){

    if(!add){
      .plot.prior_empty(type, dots)
    }

    # plot points
    for(i in seq_along(plot_data_points)){
      args           <- dots
      args$scale_y2  <- scale_y2
      args$plot_data <- plot_data_points[[i]]
      point_level    <- attr(plot_data_points[[i]], "level_id")
      point_component <- attr(plot_data_points[[i]], "component_id")
      args$col       <- .plot_prior_factor_style_value(
        values       = dots[["col"]],
        level_id     = point_level,
        component_id = point_component,
        n_levels     = length(level_names),
        default      = if(length(dots[["col"]]) > 1) .plot.prior_settings()[["col"]]
      )
      args$lty <- .plot_prior_factor_style_value(
        values       = dots[["lty"]],
        level_id     = point_level,
        component_id = point_component,
        n_levels     = length(level_names),
        default      = if(length(dots[["lty"]]) > 1) .plot.prior_settings()[["lty"]]
      )
      do.call(.lines.prior.point, args)
    }

    # plot factor levels
    for(i in seq_along(plot_data_factors)){
      args           <- dots
      args$plot_data <- plot_data_factors[[i]]
      args$level     <- attr(plot_data_factors[[i]], "level_id")
      if(is.na(args$level)) args$level <- i
      args$col       <- level_col
      args$lty       <- level_lty
      do.call(.lines.prior.factor, args)
    }

    if(draw_legend && length(level_names) > 0){
      graphics::legend(
        if(is.null(dots[["legend_position"]])) "topright" else dots[["legend_position"]],
        legend = level_names[visible],
        col    = level_col[visible],
        lty    = level_lty[visible],
        lwd    = if(!is.null(dots[["lwd"]])) dots[["lwd"]] else rep(.plot.prior_settings()[["lwd"]], length(level_names)),
        title  = dots[["legend_title"]],
        bty    = "n")
    }

    plot <- list(scale_y2 = scale_y2)

  }else if(plot_type == "ggplot"){

    plot <- list()

    # plot points
    for(i in seq_along(plot_data_points)){
      args           <- dots
      args$scale_y2  <- scale_y2
      args$plot_data <- plot_data_points[[i]]
      point_level    <- attr(plot_data_points[[i]], "level_id")
      point_component <- attr(plot_data_points[[i]], "component_id")
      args$col       <- .plot_prior_factor_style_value(
        values       = dots[["col"]],
        level_id     = point_level,
        component_id = point_component,
        n_levels     = length(level_names),
        default      = if(length(dots[["col"]]) > 1) .plot.prior_settings()[["col"]]
      )
      args$lty <- .plot_prior_factor_style_value(
        values       = if(!is.null(dots[["linetype"]])) dots[["linetype"]] else dots[["lty"]],
        level_id     = point_level,
        component_id = point_component,
        n_levels     = length(level_names),
        default      = .plot.prior_settings()[["lty"]]
      )
      args$.factor_level_mapped <- !isTRUE(args$hardcode) && !is.na(point_level) &&
        (ordered || (!is.null(plot_data_normalized$universe) && !point_level %in% curve_levels))
      plot           <- c(plot, do.call(.geom_prior.point, args))
    }

    if(length(plot_data_factors) == 0L &&
       !is.null(plot_data_normalized$universe) &&
       !isTRUE(dots$hardcode)){
      plot <- c(plot, list(
        ggplot2::scale_color_manual(name = dots$legend_title,
          values = stats::setNames(level_col[visible], level_names[visible]), breaks = level_names[visible],
          labels = level_names[visible], limits = level_names[visible], drop = FALSE),
        ggplot2::scale_linetype_manual(name = dots$legend_title,
          values = stats::setNames(level_lty[visible], level_names[visible]), breaks = level_names[visible],
          labels = level_names[visible], limits = level_names[visible], drop = FALSE)))
    }

    # plot factor levels
    if(length(plot_data_factors) > 0){
      plot_data_factors <- data.frame(
        x     = do.call(c, lapply(plot_data_factors, function(x) x$x)),
        y     = do.call(c, lapply(plot_data_factors, function(x) x$y)),
        level = do.call(c, lapply(seq_along(plot_data_factors), function(i) {
          level <- attr(plot_data_factors[[i]], "level_label")
          if(length(level) != 1L || is.na(level)){
            level <- as.character(i)
          }
          rep(level, length(plot_data_factors[[i]]$x))
        }))
      )

      args             <- dots
      args$level_names <- level_names[visible]
      args$plot_data   <- plot_data_factors
      args$col         <- level_col[visible]
      args$lty         <- if(!is.null(dots[["linetype"]])) level_linetype[visible] else level_lty[visible]
      args$linetype    <- if(!is.null(dots[["linetype"]])) level_linetype[visible] else NULL
      args$.factor_universe_ordered <- ordered

      plot <- c(plot, do.call(.geom_prior.factors, args))
    }


    if(draw_legend && length(level_names) > 0){
      plot <- c(plot, list(ggplot2::theme(
        legend.position = if(is.null(dots[["legend_position"]])) "right" else dots[["legend_position"]])))
    }

    if(!add){
      empty <- .ggplot.prior_empty(type, dots)
      state <- empty$bt_scale_y2_state
      plot <- empty + plot
      plot$bt_scale_y2_state <- state
    }else{
      plot <- .bt_ggplot_prior_overlay(plot, plot_data, scale_y2)
    }

  }

  # return the plots
  if(plot_type == "base"){
    return(invisible(plot))
  }else if(plot_type == "ggplot"){
    return(plot)
  }
}
