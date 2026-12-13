#' Prepare and draw continuous densities and discrete masses
#'
#' @description Prepare a numerical curve without mixed posterior objects. Supply
#' either continuous draws and their probability mass, or a precomputed density
#' whose heights already include that mass. Atoms are separate in either case.
#' @param draws Numeric vector of the continuous draws only.
#' @param atoms Data frame with numeric columns `x` and `mass`.
#' @param bounds Lower and upper support limits used for KDE reflection.
#' @param range_bounds Optional limits on the KDE evaluation grid before
#'   transformation. These limits do not introduce reflection.
#' @param n_points Number of evaluation points for KDE or a prior law.
#' @param density A precomputed list with `x` and `y`, a `prior_linear_density` with its own atoms, or `NULL` for KDE.
#' @param prior_range Optional display interval for evaluating a prior law.
#' @param transformation Optional named transformation or a list with `fun`, `inv` and `jac`.
#' @param transformation_arguments Named arguments for the transformation.
#' @param transformation_settings Whether `prior_range` is in the displayed
#'   units (the default). Set to `FALSE` for the law's original units.
#' @param curves List of numerical curves returned by `posterior_curve()`.
#' @param priors Optional list of matching prior curves.
#' @param levels All labels for a factor, in fitted order, or `NULL` for a scalar.
#' @param selected Fitted level indices corresponding to `curves`.
#' @param individual Draw separate factor panels.
#' @param plot_type Graphics backend, `"base"` or `"ggplot"`.
#' @param par_name Parameter label.
#' @param dots_prior Graphical options for prior overlays.
#' @param ordered Whether the levels belong to an ordered term. Prior
#'   overlays then default to the posterior level colours and dashed lines.
#' @param share_atoms Draw identical point masses once across levels. Set to
#'   `FALSE` when each level needs its own point markers, as for marginal means.
#' @param ... Other graphical options as in [plot_posterior()].
#' @return `posterior_curve()` returns a plain list of coordinates, atoms and
#' continuous mass. `draw_density_curves()` returns a ggplot or a named list of
#' ggplots for the ggplot backend and invisible NULL for the base backend.
#' @export
posterior_curve <- function(draws = numeric(), atoms = NULL, bounds = c(-Inf, Inf),
                            n_points = 1000L, density = NULL, transformation = NULL, prior_range = NULL,
                            transformation_arguments = NULL, transformation_settings = TRUE,
                            range_bounds = NULL){

  check_int(n_points, "n_points", lower = 2L)
  check_bool(transformation_settings, "transformation_settings", allow_NA = FALSE)
  check_list(transformation_arguments, "transformation_arguments", allow_NULL = TRUE)
  if(!is.null(range_bounds) && (!is.null(density) || !is.numeric(range_bounds) ||
     !is.null(dim(range_bounds)) || length(range_bounds) != 2L || anyNA(range_bounds) ||
     range_bounds[1L] >= range_bounds[2L])){
    stop("'range_bounds' requires two increasing limits for a KDE.", call. = FALSE)
  }
  if(inherits(density, "prior_linear_density")){
    if(!is.null(atoms) || length(draws)) stop("A prior law declares its own atoms.", call. = FALSE)
    # The display interval only changes the continuous grid. All atoms retain
    # their full probabilities, including those outside the visible window.
    law <- density
    display <- .prior_linear_density_to_plot_data(law, n_points = n_points, x_range = prior_range,
      transformation = transformation, transformation_arguments = transformation_arguments,
      transformation_settings = transformation_settings)
    density <- display[["density"]]
    # A decreasing transformation reverses a source-coordinate grid. Reverse
    # both vectors together so vertical edges keep the correct orientation.
    if(!is.null(density) && !is.null(transformation) && is.unsorted(density$x) &&
       !is.unsorted(rev(density$x))){
      density$x <- rev(density$x)
      density$y <- rev(density$y)
    }
    atoms <- data.frame(x = as.numeric(law$points$x), mass = as.numeric(law$points$p))
    atoms <- atoms[atoms$mass > 0, , drop = FALSE]
    if(!is.null(transformation) && nrow(atoms)){
      atoms$x <- .density.prior_transformation_checked_x(atoms$x, transformation, transformation_arguments)
    }
    transformation <- NULL
    if(is.null(density) && !nrow(atoms)){
      stop(errorCondition("The prior has no available curve or point masses.",
        class = "BayesTools_prior_display_unavailable", call = NULL))
    }
    if(is.null(density) && isTRUE(law$density$mass > 0)){
      stop(errorCondition("A continuous prior curve is unavailable for this display.",
        class = "BayesTools_prior_display_unavailable", call = NULL))
    }
  }else if(!is.null(prior_range)){
    stop("'prior_range' requires a prior law.", call. = FALSE)
  }
  if(is.null(atoms)) atoms <- data.frame(x = numeric(), mass = numeric())
  if(!is.data.frame(atoms) || !identical(names(atoms), c("x", "mass")) ||
     !is.numeric(atoms$x) || !is.numeric(atoms$mass) || any(!is.finite(atoms$x)) ||
     any(!is.finite(atoms$mass)) || any(atoms$mass <= 0) || anyDuplicated(atoms$x) ||
     sum(atoms$mass) > 1 + 1e-12){
    stop("Invalid atom table.", call. = FALSE)
  }
  if(!is.numeric(draws) || any(!is.finite(draws)) || !is.numeric(bounds) ||
     length(bounds) != 2L || anyNA(bounds) || bounds[1] > bounds[2]){
    stop("Invalid continuous draws or bounds.", call. = FALSE)
  }
  if(!is.null(density) && (!is.list(density) || !is.numeric(density$x) ||
     !is.numeric(density$y) || length(density$x) != length(density$y) ||
     length(density$x) < 2L || any(!is.finite(density$x)) || any(!is.finite(density$y)) ||
     any(density$y < 0) || is.unsorted(density$x))){
    stop("Invalid density coordinates.", call. = FALSE)
  }
  mass <- 1 - sum(atoms$mass)
  if(!is.null(transformation) && nrow(atoms)){
    atoms$x <- .density.prior_transformation_checked_x(atoms$x, transformation, transformation_arguments)
  }
  curve <- NULL
  if(length(draws) || !is.null(density) || mass > 1e-12){
    if(mass <= 0) stop("The continuous component has no mass.", call. = FALSE)
    if(!is.null(range_bounds) && max(range_bounds[1L], bounds[1L]) >= min(range_bounds[2L], bounds[2L])){
      stop("The KDE evaluation grid must overlap the support.", call. = FALSE)
    }
    curve <- .plot_data_posterior_curve(density, draws, mass, n_points, function() bounds,
                                       transformation, transformation_arguments, range_bounds = range_bounds)
    if(is.null(curve)) .plot_data_stop_posterior_curve_unavailable()
  }else{
    mass <- 0
  }
  list(x = as.numeric(curve$x), y = as.numeric(curve$y),
       atoms = data.frame(x = as.numeric(atoms$x), mass = as.numeric(atoms$mass)),
       continuous_mass = mass, reflected = isTRUE(curve$boundary_reflection))
}

# Translate numeric layers to the existing renderer's internal format only at draw time.
.bt_curve_layers <- function(curves, levels, selected, ordered = FALSE, share_atoms = TRUE){

  out <- list()
  common <- share_atoms && !is.null(levels) && length(curves) > 1L &&
    all(vapply(curves, function(x) identical(x$atoms, curves[[1L]]$atoms), logical(1)))
  for(i in seq_along(curves)){
    value <- curves[[i]]
    level <- selected[[i]]
    layers <- if(!common || i == 1L){
      .plot_data_factor_points(value$atoms$x, value$atoms$mass, length(value$x))
    }else list()
    if(length(value$x)){
      line <- list(x = value$x, y = value$y, n = length(value$x))
      class(line) <- c("density", "density.prior", if(!is.null(levels)) "density.prior.factor",
                       "density.prior.simple")
      attr(line, "x_range") <- range(value$x)
      attr(line, "y_range") <- c(0, max(value$y))
      # Draw the curve first so spikes and their arrowheads remain visible.
      layers <- c(list(density = line), layers)
    }
    for(j in seq_along(layers)){
      layer <- layers[[j]]
      if(!is.null(levels) && !(common && inherits(layer, "density.prior.point"))){
        attr(layer, "level") <- level
        attr(layer, "level_name") <- attr(layer, "level_legend") <- levels[level]
      }
      out[[length(out) + 1L]] <- layer
    }
  }
  if(!is.null(levels)) out <- .plot_factor_level_universe(out, levels, ordered = ordered)
  out
}

#' @rdname posterior_curve
#' @export
draw_density_curves <- function(curves, priors = NULL, levels = NULL, selected = seq_along(curves),
                                individual = FALSE, plot_type = "base", par_name = NULL,
                                dots_prior = list(), ordered = FALSE, share_atoms = TRUE, ...){

  check_char(plot_type, "plot_type", allow_values = c("base", "ggplot"))
  check_bool(individual, "individual", allow_NA = FALSE)
  check_bool(ordered, "ordered", allow_NA = FALSE)
  check_bool(share_atoms, "share_atoms", allow_NA = FALSE)
  if(ordered && is.null(levels)) .bt_request_error("An ordered term requires explicit level labels.")
  if(!length(curves) || length(selected) != length(curves) || anyDuplicated(selected) ||
     (!is.null(priors) && length(priors) != length(curves)) ||
     (is.null(levels) && (individual || length(curves) != 1L)) ||
     (!is.null(levels) && (!is.character(levels) || anyNA(levels) || anyDuplicated(levels) ||
       !all(selected %in% seq_along(levels))))){
    stop("Invalid curve layout.", call. = FALSE)
  }
  data <- .bt_curve_layers(curves, levels, selected, ordered, share_atoms)
  prior <- if(!is.null(priors)){
    # Draw coincident curves once when every graphical option is shared.
    # This leaves the separate numerical records of each level intact.
    shared <- !ordered && length(priors) > 1L && (share_atoms || !nrow(priors[[1L]]$atoms)) &&
      all(lengths(dots_prior) <= 1L) &&
      all(vapply(priors, identical, logical(1), priors[[1L]]))
    if(shared) .bt_curve_layers(priors[1L], NULL, 1L) else
      .bt_curve_layers(priors, levels, selected, ordered, share_atoms)
  }
  # A plotmath call is one label. Keep it inert when a layer later forwards
  # its options through do.call(), including in the factor and prior paths.
  label <- function(value){
    if(is.call(value) || is.name(value)) as.expression(list(value)) else value
  }
  labels <- function(dots){
    fields <- intersect(names(dots), c("main", "xlab", "ylab", "ylab2", "legend_title"))
    for(field in fields) dots[[field]] <- label(dots[[field]])
    dots
  }
  par_name <- label(par_name)
  dots <- labels(list(...))
  dots_prior <- labels(dots_prior)
  if(!is.null(levels)){
    plot <- .plot_posterior_factor_levels(data, prior, levels[selected], individual, plot_type,
      par_name, dots, dots_prior, if(is.null(dots[["legend"]])) TRUE else dots[["legend"]],
      dots$legend_title, dots$legend_labels, dots$legend_position)
  }else if(is.null(prior)){
    plot <- do.call(.plot_prior_list.both, c(list(data, plot_type, par_name), dots), quote = TRUE)
  }else{
    axes <- c(prior, data)
    scale <- .plot_scale_y2_resolve(axes, dots)
    first <- do.call(.transfer_dots, c(list(dots_prior), dots), quote = TRUE)
    first$plot_data <- prior
    first$axis_data <- axes
    first$plot_type <- plot_type
    first$par_name <- par_name
    first$legend <- FALSE
    first$scale_y2 <- scale
    if(plot_type == "ggplot") first$hardcode <- TRUE
    plot <- do.call(.plot_prior_list.both, first, quote = TRUE)
    dots$plot_data <- data
    dots$plot_type <- plot_type
    dots$par_name <- par_name
    dots$scale_y2 <- scale
    dots$add <- TRUE
    overlay <- do.call(.plot_prior_list.both, dots, quote = TRUE)
    if(plot_type == "ggplot") plot <- plot + overlay
  }
  if(plot_type == "base") return(invisible(NULL))
  plot
}
