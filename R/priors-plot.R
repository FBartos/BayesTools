#' @title Plots a prior object
#'
#' @details Declared point locations whose transformation images are not
#' representable stop with \code{BayesTools_transformation_image_unavailable},
#' parent \code{BayesTools_transformation}. Its \code{call} is \code{NULL} and
#' its \code{transformation}, \code{source_values} and \code{images} fields
#' identify the matched failing finite entries; see [posterior_transform()].
#' Automatic prior-coordinate limits are selected on the source scale before
#' transformation, regardless of \code{transformation_settings}. An endpoint
#' with an infinite image uses the existing marginal tail convention described
#' in [density.prior()]. Explicit \code{xlim} and \code{x_seq} retain their
#' supplied source or transformed interpretation.
#'
#' @param x a prior
#' @param plot_type whether to use a base plot \code{"base"}
#' or ggplot2 \code{"ggplot"} for plotting.
#' @param xlim x plotting range
#' @param par_name a type of parameter for which the prior is
#' specified. Only relevant if the prior corresponds to a mu
#' parameter that needs to be transformed.
#' @param rescale_x allows to rescale x-axis in case a
#' weightfunction is plotted.
#' @param show_figures which figures should be returned in case of
#' multiple plots are generated. Useful when priors for the omega
#' parameter are plotted and \code{individual = TRUE}. For weight functions
#' plotted individually by \code{plot.prior()} and \code{plot_posterior()},
#' figure \code{k} shows the publication weight omega of the \code{k}-th
#' p-value interval in ascending order, the order in which summary tables
#' (including RoBMA's) print the omegas; figure 1 is the reference weight of
#' the most significant interval. In \code{plot.prior()}, a negative \code{k}
#' omits figure \code{-k} (the default \code{-1} omits the reference weight
#' fixed at 1). For a two-sided weight function prior, the intervals are its
#' two-sided p-value bins; tables on the one-sided p-value scale print these
#' weights first and then repeat them for the mirrored intervals.
#' @param ... additional graphical arguments. For mixed continuous and point
#' distributions, \code{ylim} controls the density axis, \code{ylim2} controls
#' the probability-mass axis, and \code{ylab2} controls its label.
#' @inheritParams density.prior
#'
#' @examples
#' # create some prior distributions
#' p0 <- prior(distribution = "point",  parameters = list(location = 0))
#' p1 <- prior(distribution = "normal", parameters = list(mean = 0, sd = 1))
#' p2 <- prior(distribution = "normal", parameters = list(mean = 0, sd = 1), truncation = list(0, Inf))
#'
#' # a default plot
#' plot(p0)
#'
#' # manipulate line thickness and color, change the parameter name
#' plot(p1, lwd = 2, col = "blue", par_name = bquote(mu))
#'
#' # use ggplot
#' plot(p2, plot_type = "ggplot")
#'
#' # utilize the ggplot prior geom
#' plot(p2, plot_type = "ggplot", xlim = c(-2, 2)) + geom_prior(p1, col = "red", lty = 2)
#'
#' # apply transformation
#' plot(p1, transformation = "exp")
#'
#' @return \code{plot.prior} returns either \code{NULL} or
#' an object of class 'ggplot' if plot_type is \code{plot_type = "ggplot"}.
#' Dirichlet simplex priors are plotted as one beta marginal per coordinate;
#' the ggplot method returns a list unless a single figure is selected. Ordered
#' ggplot results use the original figure indices: a multiple-figure selection
#' returns a list through the largest selected index, with \code{NULL} entries
#' for unselected figures, including the default reference level. A bare
#' ggplot is returned only when exactly one figure is selected; a selection of
#' several figures always returns a positional list, even if one figure is visible. For an
#' ordered level with mixed probability measure, the continuous density and
#' exact probability-mass arrows are drawn together without rescaling either
#' component. For ordered and Dirichlet simplex priors, \code{show_figures}
#' holds non-zero integers within the number of figures that are all positive
#' (select) or all negative (omit); other values stop with an error before any
#' figure is drawn. Individual weight functions take a single figure.
#'
#' @details Ordered prior plots retain the continuous density of every
#' non-reference level, including priors with an infinite density at an exact
#' point. Only nonfinite plotting ordinates are omitted; finite ordinates and
#' declared point masses are unchanged. An infinite density point is not a
#' probability mass. This display rule also applies to [lines.prior()] and
#' [geom_prior()] and leaves [density.prior()] and [prior_density_ordinate()]
#' unchanged. Unknown or unsupported density routes keep their existing
#' limitations.
#' Simple priors, the marginals of simplex priors and individual omegas follow
#' the same rule: nonfinite ordinates (such as the infinite density of a
#' Gamma(0.5, 1) prior at zero) are not drawn, and the density axis ends at the
#' largest finite ordinate. A curve without any finite ordinate stops with class
#' \code{BayesTools_prior_curve_unavailable}; choose another \code{xlim}.
#' Direct ordered plots and layers omit persisted zero-design reference levels
#' from the default selection. Explicit selectors retain the original level
#' numbering and can select a reference level. Genuine non-reference zero and
#' point levels remain visible.
#' Finite displayed peak heights depend on the evaluation grid and do not
#' represent an infinite mathematical peak. A direct ordered curve with no
#' finite plotting ordinate stops with class \code{BayesTools_prior_curve_unavailable}
#' (also \code{BayesTools_plot_condition}); supply \code{x_seq} containing
#' finite density ordinates. Probability-axis mapping and clipping checks use
#' selected components only, including an explicitly selected reference.
#'
#' @seealso [prior()] [lines.prior()]  [geom_prior()]
#' @rdname plot.prior
#' @export
plot.prior <- function(x, plot_type = "base",
                       x_seq = NULL, xlim = NULL, x_range_quant = NULL, n_points = 1000,
                       n_samples = 10000, force_samples = FALSE,
                       transformation = NULL, transformation_arguments = NULL, transformation_settings = FALSE,
                       show_figures = if(individual) -1 else NULL, individual = FALSE, rescale_x = FALSE, par_name = NULL, ...){

  # check input (most arguments are checked within density)
  .check_prior(x)
  if(is.prior.improper(x)) .bt_prior_improper_stop(x, "plot()")
  check_char(plot_type, "plot_type", allow_values = c("base", "ggplot"))
  check_bool(individual, "individual")
  check_bool(rescale_x, "rescale_x")
  .check_transformation_input(transformation, transformation_arguments, transformation_settings)
  # ordered and simplex priors select several figures, others a single one
  check_int(show_figures, "show_figures", check_length = if(is.prior.ordered(x) || is.prior.simplex(x)) 0 else 1, allow_NULL = TRUE)

  # the total of a gated R-squared budget: its prior law (atom at zero); a
  # component of that law (the realized total of open sets) plots as a
  # continuous prior
  if(is.prior.R2_budget(x) && !.bt_R2_is_total_state(x)){
    return(plot(.bt_R2_core_total_law(x), plot_type = plot_type, x_seq = x_seq, xlim = xlim,
                x_range_quant = x_range_quant, n_points = n_points, n_samples = n_samples,
                force_samples = force_samples, transformation = transformation,
                transformation_arguments = transformation_arguments, transformation_settings = transformation_settings,
                show_figures = show_figures, individual = individual, rescale_x = rescale_x, par_name = par_name, ...))
  }
  # a term of a gated R-squared budget: its continuous part and the atom at
  # zero of the closed term
  if(is.prior.R2(x) && .bt_R2_term_has_core(x) && !isTRUE(x$gated_slab)){
    return(plot_prior_list(.bt_R2_gated_plot_components(x), plot_type = plot_type, x_seq = x_seq, xlim = xlim,
                           x_range_quant = x_range_quant, n_points = n_points,
                           n_samples = n_samples, force_samples = force_samples, transformation = transformation,
                           transformation_arguments = transformation_arguments, transformation_settings = transformation_settings,
                           show_figures = show_figures, individual = individual, rescale_x = rescale_x, par_name = par_name, ...))
  }
  # spike-and-slab priors are mixtures whose components carry unit weights;
  # plot them with the inclusion probability
  if(is.prior.spike_and_slab(x)){
    x <- .plot_prior_spike_and_slab_components(x)
    return(plot_prior_list(x, plot_type = plot_type, x_seq = x_seq, xlim = xlim, x_range_quant = x_range_quant, n_points = n_points,
                           n_samples = n_samples, force_samples = force_samples, transformation = transformation,
                           transformation_arguments = transformation_arguments, transformation_settings = transformation_settings,
                           show_figures = show_figures, individual = individual, rescale_x = rescale_x, par_name = par_name, ...))
  }
  if(is.prior.mixture(x)){
    class(x) <- NULL
    return(plot_prior_list(x, plot_type = plot_type, x_seq = x_seq, xlim = xlim, x_range_quant = x_range_quant, n_points = n_points,
                           n_samples = n_samples, force_samples = force_samples, transformation = transformation,
                           transformation_arguments = transformation_arguments, transformation_settings = transformation_settings,
                           show_figures = show_figures, individual = individual, rescale_x = rescale_x, par_name = par_name, ...))
  }


  # get the plotting data
  plot_data <- .plot_data_prior.single(x, xlim = xlim, x_seq = x_seq, x_range_quant = x_range_quant,
                                       n_points = n_points, n_samples = n_samples, force_samples = force_samples,
                                       transformation = transformation, transformation_arguments = transformation_arguments,
                                       transformation_settings = transformation_settings, individual = individual)


  # plot a weightfunction
  if(is.prior.weightfunction(x)){

    if(!individual){
      plot <- .plot.prior.weightfunction(x = x, plot_type = plot_type, plot_data = plot_data, rescale_x = rescale_x, par_name = par_name, ...)
      if(plot_type == "ggplot"){
        return(plot)
      }else{
        return(invisible())
      }
    }

    # plot individual weights; figure k is the weight of the k-th p-value
    # interval in ascending order, as printed in the summary tables
    if(individual){
      # deal with the multiple figures
      .weightfunction_check_individual_index(show_figures, length(plot_data), "show_figures")
      if(is.null(show_figures)){
        plots_ind <- c(1:length(plot_data))
      }else{
        plots_ind <- c(1:length(plot_data))[show_figures]
      }

      plots <- list()
      for(figure in plots_ind){
        if(inherits(plot_data[[figure]], "density.prior.simple")){
          plots[[figure]] <- .plot.prior.simple(x = x, plot_type = plot_type, plot_data = plot_data[[figure]], par_name = par_name, ...)
        }else if(inherits(plot_data[[figure]], "density.prior.point")){
          plots[[figure]] <- .plot.prior.point( x = x, plot_type = plot_type, plot_data = plot_data[[figure]], par_name = par_name, ...)
        }
      }
      if(plot_type == "ggplot"){
        if(length(plots_ind) == 1){
          plots <- plots[[plots_ind]]
        }
      }

      if(plot_type == "ggplot"){
        return(plots)
      }else{
        return(invisible())
      }
    }

  }

  # plot PET-PEESE
  if((is.prior.PET(x) | is.prior.PEESE(x)) & !individual){
    plots <- .plot.prior.PETPEESE(x = x, plot_type = plot_type, plot_data = plot_data, par_name = par_name, ...)
    if(plot_type == "ggplot"){
      return(plots)
    }else{
      return(invisible())
    }
  }

  # point prior plots
  if(is.prior.point(x)){
    plots <- .plot.prior.point( x = x, plot_type = plot_type, plot_data = plot_data, par_name = par_name, ...)
    if(plot_type == "ggplot"){
      return(plots)
    }else{
      return(invisible())
    }
  }

  # ordered factor prior plots
  if(is.prior.ordered(x)){
    .prior_check_figure_index(show_figures, length(plot_data), "show_figures")
    selected <- if(is.null(show_figures)) .plot_ordered_prior_default_figures(x) else seq_along(plot_data)[show_figures]
    plot_data <- .plot_data_ordered_prior_display(plot_data, selected)
    plots <- .plot.prior.simplex(x = x, plot_type = plot_type, plot_data = plot_data, show_figures = show_figures, par_name = par_name, ...)
    if(plot_type == "ggplot"){
      return(plots)
    }else{
      return(invisible())
    }
  }

  # plot orthonormal and meandif priors
  if(is.prior.orthonormal(x) | is.prior.meandif(x)){
    plots <- .plot.prior.orthonormal_or_meandif(x = x, plot_type = plot_type, plot_data = plot_data, par_name = par_name, ...)
    if(plot_type == "ggplot"){
      return(plots)
    }else{
      return(invisible())
    }
  }

  # simplex prior plots
  if(is.prior.simplex(x)){
    .prior_check_figure_index(show_figures, length(plot_data), "show_figures")
    plots <- .plot.prior.simplex(x = x, plot_type = plot_type, plot_data = plot_data, show_figures = show_figures, par_name = par_name, ...)
    if(plot_type == "ggplot"){
      return(plots)
    }else{
      return(invisible())
    }
  }

  # discrete prior plots
  if(is.prior.discrete(x)){
    plots <- .plot.prior.discrete(x = x, plot_type = plot_type, plot_data = plot_data, par_name = par_name, ...)
    if(plot_type == "ggplot"){
      return(plots)
    }else{
      return(invisible())
    }
  }

  # default prior plots
  if(is.prior.simple(x)){
    plots <- .plot.prior.simple(x = x, plot_type = plot_type, plot_data = plot_data, par_name = par_name, ...)
    if(plot_type == "ggplot"){
      return(plots)
    }else{
      return(invisible())
    }
  }
}

#' @title Plot a prior linear density
#'
#' @description Plots the prior density of a quantity that is a linear
#' combination of fitted coordinates, as returned by [parameter_prior_density()]
#' and [JAGS_formula_prior_density()]: the continuous part as a curve, and
#' the point masses as arrows on a secondary probability axis.
#'
#' @details Continuous parts are drawn as curves and point masses as arrows
#' on the probability axis, as for the priors of [plot.prior()]. A continuous
#' part without an exact route that cannot be resolved is omitted with a
#' warning of class \code{BayesTools_prior_curve_unavailable} (also
#' \code{BayesTools_plot_condition}), and the declared point masses are still
#' drawn. A density with neither a curve nor a point mass in the plotted range
#' stops with an error.
#'
#' @param x a \code{prior_linear_density} object.
#' @param plot_type whether to use a base plot \code{"base"} or ggplot2
#' \code{"ggplot"} for plotting.
#' @param n_points number of plotting points. A density that needs numerical
#' integration (a Gaussian convolution, a scale mixture, or a sum of two
#' non-normal terms) is plotted at no more than 200 equally spaced points plus
#' its support bounds, jumps, peaks and atoms.
#' @param xlim optional plotting range of length two, on the untransformed
#' scale (on the transformed scale when \code{transformation_settings = TRUE}).
#' @param transformation optional transformation applied to the density: one of
#' the prepared transformations of [density.prior()] (\code{"lin"},
#' \code{"tanh"}, \code{"exp"}, \code{"exp_lin"}), or a list with the functions \code{fun},
#' \code{inv}, and \code{jac}.
#' @param transformation_arguments optional list with named arguments for the
#' \code{transformation}.
#' @param transformation_settings whether \code{xlim} is supplied on the
#' transformed scale.
#' @param par_name optional label of the x-axis.
#' @param ... additional graphical arguments, as in [plot.prior()]. For
#' mixed continuous and point densities, \code{ylim} controls the density axis,
#' \code{ylim2} the probability axis, \code{ylab2} its label, and
#' \code{scale_y2} the scaling factor of the probability axis. \code{add = TRUE}
#' adds the density to the current base plot, which keeps the scaling of its
#' probability axis, or, for \code{plot_type = "ggplot"}, returns an overlay
#' that is added to an existing prior plot with \code{+}.
#'
#' @return \code{plot.prior_linear_density()} returns an object of class
#' 'ggplot' if \code{plot_type = "ggplot"} (an overlay of class
#' \code{BayesTools_prior_overlay} if \code{add = TRUE}), and otherwise
#' draws the base plot and returns \code{NULL} invisibly.
#'
#' @seealso [plot.prior()] [parameter_prior_density()]
#' [JAGS_formula_prior_density()] [prior_density_ordinate()]
#'
#' @export
plot.prior_linear_density <- function(x, plot_type = "base", n_points = 1000, xlim = NULL,
                                      transformation = NULL, transformation_arguments = NULL,
                                      transformation_settings = FALSE, par_name = NULL, ...){

  check_char(plot_type, "plot_type", allow_values = c("base", "ggplot"))
  check_int(n_points, "n_points", lower = 2)
  check_real(xlim, "xlim", check_length = 2, allow_NULL = TRUE)

  plot_data <- .prior_linear_density_to_plot_data(
    x,
    n_points                 = n_points,
    x_range                  = xlim,
    transformation           = transformation,
    transformation_arguments = transformation_arguments,
    transformation_settings  = transformation_settings
  )
  if(length(plot_data) == 0L){
    stop("The prior density has neither a continuous curve nor a point mass to plot.", call. = FALSE)
  }

  plot <- .plot_prior_list.both(plot_data, plot_type = plot_type, par_name = par_name, ...)

  if(plot_type == "ggplot"){
    return(plot)
  }else{
    return(invisible())
  }
}

# Plot data of one prior for plot(), lines() and geom_prior(). Mixtures
# (spike-and-slab priors among them) are dispatched to the prior-list functions
# before this point. A display range that is neither supplied nor specialized is
# automatic: it is a window of source coordinates, so 'transformation_settings'
# does not apply to it (see .density.prior_automatic_range()).
.plot_data_prior.single <- function(x, xlim, x_seq, x_range_quant, n_points, n_samples, force_samples,
                                    transformation, transformation_arguments, transformation_settings, individual){

  automatic_range <- .density.prior_automatic_range(list(x), xlim, x_seq, individual)
  if(is.null(xlim) & is.null(x_seq)){
    if((is.prior.PET(x) | is.prior.PEESE(x) | is.prior.weightfunction(x)) & !individual){
      xlim   <- c(0, 1)
    }else{
      xlim   <- range(x, quantiles = x_range_quant)
      xlim   <- range(pretty(xlim))
    }
  }
  if(automatic_range){
    transformation_settings <- FALSE
    xlim <- .density.prior_automatic_source_range(x, xlim, x_range_quant,
                                                 transformation, transformation_arguments)
    if(!force_samples && identical(x[["distribution"]], "hyper_g")){
      x_seq <- .density.prior_hyper_g_grid(x, xlim, n_points)
    }
  }
  plot_data <- density(x = x, x_seq = x_seq, x_range = xlim, x_range_quant = x_range_quant,
                       n_points = n_points, n_samples = n_samples, force_samples = force_samples,
                       transformation = transformation, transformation_arguments = transformation_arguments,
                       transformation_settings = transformation_settings, individual = individual)
  if(automatic_range && !is.null(transformation)){
    plot_data <- .density.prior_automatic_bounds(plot_data)
  }

  plot_data
}

# Individual weight-function indices refer to the publication weights of the
# p-value intervals in ascending order (the reference weight first).
.weightfunction_check_individual_index <- function(index, n_weights, name, select_one = FALSE){

  valid <- if(select_one){
    !is.null(index) && index >= 1 && index <= n_weights
  }else{
    is.null(index) || (index != 0 && abs(index) <= n_weights)
  }
  if(!valid){
    stop(
      "'", name, "' must be ",
      if(select_one) paste0("between 1 and ", n_weights) else paste0("between -", n_weights, " and ", n_weights, ", excluding 0,"),
      " for a weight function with ", n_weights, " publication weights.",
      call. = FALSE
    )
  }

  invisible(TRUE)
}

# The figure selections of ordered and simplex prior plots are validated against
# the number of figures before any indexing: 'show_figures' holds non-zero
# indices of one sign (negative indices omit figures) within the number of
# figures, the overlays of lines() and geom_prior() one positive index.
.prior_check_figure_index <- function(index, n_figures, name, select_one = FALSE){

  if(is.null(index)){
    return(invisible(TRUE))
  }
  valid <- if(select_one){
    length(index) == 1L && !is.na(index) && index >= 1 && index <= n_figures
  }else{
    length(index) >= 1L && !anyNA(index) && all(index != 0) &&
      (all(index > 0) || all(index < 0)) && all(abs(index) <= n_figures)
  }
  if(!valid){
    stop(
      "'", name, "' must be ",
      if(select_one){
        paste0("a single index between 1 and ", n_figures)
      }else{
        paste0("between -", n_figures, " and ", n_figures, ", excluding 0, with all indices of one sign,")
      },
      " for a prior with ", n_figures, " figures.",
      call. = FALSE
    )
  }

  invisible(TRUE)
}

.plot.prior.simplex       <- function(x, plot_type, plot_data, show_figures = NULL, par_name = NULL, ...){

  if(is.null(show_figures)){
    plots_ind <- if(is.prior.ordered(x)) .plot_ordered_prior_default_figures(x) else seq_along(plot_data)
  }else{
    plots_ind <- seq_along(plot_data)[show_figures]
  }
  selected_ind <- plots_ind
  plots <- if(is.prior.ordered(x) && plot_type == "ggplot" && length(selected_ind) > 1L){
    vector("list", max(selected_ind))
  }else{
    list()
  }
  for(figure in plots_ind){
    component_name <- if(is.null(par_name)){
      names(plot_data)[figure]
    }else{
      paste0(par_name, "[", figure, "]")
    }
    if(inherits(plot_data[[figure]], "density.prior.mixed_measure")){
      plots[[figure]] <- .plot_prior_mixed_measure(
        x = x,
        plot_type = plot_type,
        plot_data = plot_data[[figure]],
        par_name = component_name,
        ...
      )
    }else if(inherits(plot_data[[figure]], "density.prior.point")){
      plots[[figure]] <- .plot.prior.point(
        x = x,
        plot_type = plot_type,
        plot_data = plot_data[[figure]],
        par_name = component_name,
        ...
      )
    }else{
      plots[[figure]] <- .plot.prior.simple(
        x = x,
        plot_type = plot_type,
        plot_data = plot_data[[figure]],
        par_name = component_name,
        ...
      )
    }
  }

  if(plot_type == "ggplot" && length(selected_ind) == 1L){
    plots <- plots[[plots_ind]]
  }

  return(plots)
}

# Direct selectors retain declared level numbering. Only the default selection
# omits rows that the persisted contrast design fixes at the reference zero.
.plot_ordered_prior_default_figures <- function(prior){

  prior <- .prior_ordered_default_bound(prior)
  design <- as.matrix(.factor_term_design_from_metadata(prior)$design)
  which(rowSums(design != 0) > 0)
}

# Keep the actual finite ordinates of every non-reference continuous curve.
# Infinite density at one point is not a probability mass.
.plot_data_ordered_prior_display <- function(plot_data, selected = seq_along(plot_data)){

  for(i in selected){
    plot_data[[i]] <- .plot_data_curve_display(plot_data[[i]], ordered = TRUE)
  }
  plot_data
}

# The display rule of one directly rendered continuous curve (an ordered
# level, a simple prior, a simplex marginal or an individual omega): omit the
# nonfinite ordinates from the drawn curve and take the display y range from
# the finite ones. The density object returned by density() is not changed.
.plot_data_curve_display <- function(component, ordered = FALSE){

  if(!inherits(component, "density.prior.simple") ||
     inherits(component, "density.prior.mixed_measure")){
    return(component)
  }

  keep <- is.finite(component$x) & is.finite(component$y)
  if(!any(keep)){
    stop(structure(
      list(message = if(ordered){
        paste0(
          "The ordered prior density curve is unavailable: the requested 'x_seq' ",
          "contains no finite plotting ordinate. Supply 'x_seq' with finite density ordinates."
        )
      }else{
        paste0(
          "The prior density curve is unavailable: the plotting range contains no ",
          "finite density ordinate. Choose a plotting range with 'xlim' where the density is finite."
        )
      }, call = NULL),
      class = c("BayesTools_prior_curve_unavailable", "BayesTools_plot_condition", "error", "condition")
    ))
  }
  if(all(keep)){
    return(component)
  }

  component$x <- component$x[keep]
  component$y <- component$y[keep]
  if(ordered){
    attr(component, "x_range") <- range(component$x)
  }
  attr(component, "y_range") <- c(0, max(component$y))

  component
}

.plot_prior_mixed_measure  <- function(x, plot_type, plot_data,
                                      par_name = NULL, ...){

  dots <- list(...)
  xlim <- attr(plot_data, "x_range")
  ylim <- attr(plot_data, "y_range", exact = TRUE)

  short_name <- if(is.null(dots[["short_name"]])) FALSE else dots[["short_name"]]
  parameter_names <- if(is.null(dots[["parameter_names"]])) FALSE else dots[["parameter_names"]]
  prior_label <- .plot.prior_label(x, plot_data, short_name, parameter_names)

  main <- ""
  xlab <- bquote(
    .(if(!is.null(par_name)) bquote(.(par_name)~"~"))~.(prior_label)
  )
  has_atoms <- !is.null(plot_data$atoms) && nrow(plot_data$atoms) > 0L
  has_continuous <- !is.null(plot_data$continuous) && nrow(plot_data$continuous) > 0L
  # 'ylim2' maps the probability masses on a secondary axis, as in the mixed
  # plots of density and point priors; the default draws masses at unit scale
  mapped <- has_atoms && has_continuous && !is.null(dots[["ylim2"]])
  ylab <- if(mapped) "Density" else if(has_atoms && has_continuous) "Density / probability mass" else if(has_atoms) "Probability" else "Density"

  if(is.null(dots[["main"]])) dots$main <- main
  if(is.null(dots[["xlab"]])) dots$xlab <- xlab
  if(is.null(dots[["ylab"]])) dots$ylab <- ylab
  if(is.null(dots[["xlim"]])) dots$xlim <- xlim
  if(is.null(dots[["ylim"]])) dots$ylim <- ylim
  scale_y2 <- 1
  if(mapped){
    if(is.null(dots[["ylab2"]])) dots$ylab2 <- "Probability"
    scale_y2 <- if(!is.null(dots[["scale_y2"]])) dots[["scale_y2"]] else .plot_scale_y2_from_limits(dots[["ylim"]], dots[["ylim2"]])
    dots$.scale_y2_resolved <- scale_y2
  }
  dots_layers <- list(...)
  if(mapped) dots_layers$scale_y2 <- scale_y2

  if(plot_type == "base"){
    .plot.prior_empty(if(mapped) "both" else "simple", dots)
    do.call(.lines_prior_mixed_measure, c(list(plot_data), dots_layers))
    return(invisible())
  }

  plot <- .ggplot.prior_empty(if(mapped) "both" else "simple", dots)
  state <- plot$bt_scale_y2_state
  geoms <- do.call(.geom_prior_mixed_measure, c(list(plot_data), dots_layers))
  if(length(geoms) > 0L){
    plot <- plot + geoms
  }
  if(mapped){
    plot$bt_scale_y2_state <- state
  }
  plot
}

.plot.prior.point          <- function(x, plot_type, plot_data, par_name = NULL, ...){

  # get default plot settings
  dots      <- list(...)

  xlim      <- attr(plot_data, "x_range")
  ylim      <- c(0, 1)

  short_name      <- if(is.null(dots[["short_name"]]))      FALSE else dots[["short_name"]]
  parameter_names <- if(is.null(dots[["parameter_names"]])) FALSE else dots[["parameter_names"]]
  prior_label     <- .plot.prior_label(x, plot_data, short_name, parameter_names)

  main      <- if(!is.null(attr(plot_data, "steps"))) prior_label else ""
  xlab      <- if(!is.null(attr(plot_data, "steps"))) bquote(omega["["*.(attr(plot_data, "steps")[1])*","~.(attr(plot_data, "steps")[2])*"]"]) else bquote(.(if(is.prior.orthonormal(x) | is.prior.meandif(x))"dif")*.(if(!is.null(par_name)){bquote(.(par_name)~"~")})~.(prior_label))
  ylab      <- if(!is.null(dots[["ylab"]])) dots[["ylab"]] else "Probability"

  # add it to the user input if desired
  if(is.null(dots[["main"]])) dots$main <-  main
  if(is.null(dots[["xlab"]])) dots$xlab <-  xlab
  if(is.null(dots[["ylab"]])) dots$ylab <-  ylab
  if(is.null(dots[["xlim"]])) dots$xlim <-  xlim
  if(is.null(dots[["ylim"]])) dots$ylim <-  ylim


  if(plot_type == "base"){

    .plot.prior_empty("point", dots)
    .lines.prior.point(plot_data, ...)

    plot <- NULL

  }else if(plot_type == "ggplot"){

    plot <- .ggplot.prior_empty("point", dots)
    plot <- plot + .geom_prior.point(plot_data, ...)

  }

  # return the plots
  if(plot_type == "base"){
    return(invisible())
  }else if(plot_type == "ggplot"){
    return(plot)
  }
}
.plot.prior.simple         <- function(x, plot_type, plot_data, par_name = NULL, ...){

  # nonfinite ordinates are not drawn and do not set the y range
  plot_data <- .plot_data_curve_display(plot_data)

  # get default plot settings
  dots      <- list(...)

  xlim      <- attr(plot_data, "x_range")
  ylim      <- attr(plot_data, "y_range", exact = TRUE)

  short_name      <- if(is.null(dots[["short_name"]]))      FALSE else dots[["short_name"]]
  parameter_names <- if(is.null(dots[["parameter_names"]])) FALSE else dots[["parameter_names"]]
  prior_label     <- .plot.prior_label(x, plot_data, short_name, parameter_names)

  main      <- if(!is.null(attr(plot_data, "steps"))) prior_label else ""
  xlab      <- if(!is.null(attr(plot_data, "steps"))) bquote(omega["["*.(attr(plot_data, "steps")[1])*","~.(attr(plot_data, "steps")[2])*"]"])  else bquote(.(if(!is.null(par_name)){bquote(.(par_name)~"~")})~.(prior_label))
  ylab      <- "Density"

  # add it to the user input if desired
  if(is.null(dots[["main"]])) dots$main <-  main
  if(is.null(dots[["xlab"]])) dots$xlab <-  xlab
  if(is.null(dots[["ylab"]])) dots$ylab <-  ylab
  if(is.null(dots[["xlim"]])) dots$xlim <-  xlim
  if(is.null(dots[["ylim"]])) dots$ylim <-  ylim


  if(plot_type == "base"){

    .plot.prior_empty("simple", dots)
    .lines.prior.simple(plot_data, ...)
    plot <- NULL

  }else if(plot_type == "ggplot"){

    plot <- .ggplot.prior_empty("simple", dots)
    plot <- plot + .geom_prior.simple(plot_data, ...)

  }

  # return the plots
  if(plot_type == "base"){
    return(invisible())
  }else if(plot_type == "ggplot"){
    return(plot)
  }
}
.plot.prior.discrete       <- function(x, plot_type, plot_data, par_name = NULL, ...){

  # get default plot settings
  dots      <- list(...)

  xlim      <- attr(plot_data, "x_range")
  ylim      <- attr(plot_data, "y_range", exact = TRUE)

  short_name      <- if(is.null(dots[["short_name"]]))      FALSE else dots[["short_name"]]
  parameter_names <- if(is.null(dots[["parameter_names"]])) FALSE else dots[["parameter_names"]]
  prior_label     <- .plot.prior_label(x, plot_data, short_name, parameter_names)

  main      <- if(!is.null(attr(plot_data, "steps"))) prior_label else ""
  xlab      <- if(!is.null(attr(plot_data, "steps"))) bquote(omega["["*.(attr(plot_data, "steps")[1])*","~.(attr(plot_data, "steps")[2])*"]"])  else bquote(.(if(!is.null(par_name)){bquote(.(par_name)~"~")})~.(prior_label))
  ylab      <- "Probability"

  # add it to the user input if desired
  if(is.null(dots[["main"]])) dots$main <-  main
  if(is.null(dots[["xlab"]])) dots$xlab <-  xlab
  if(is.null(dots[["ylab"]])) dots$ylab <-  ylab
  if(is.null(dots[["xlim"]])) dots$xlim <-  xlim
  if(is.null(dots[["ylim"]])) dots$ylim <-  ylim


  if(plot_type == "base"){

    .plot.prior_empty("simple", dots)
    .lines.prior.discrete(plot_data, ...)
    plot <- NULL

  }else if(plot_type == "ggplot"){

    plot <- .ggplot.prior_empty("simple", dots)
    plot <- plot + .geom_prior.discrete(plot_data, ...)

  }

  # return the plots
  if(plot_type == "base"){
    return(invisible())
  }else if(plot_type == "ggplot"){
    return(plot)
  }
}
.plot.prior.weightfunction <- function(x, plot_type, plot_data, rescale_x, par_name = NULL, ...){

  # get default plot settings
  dots      <- list(...)

  short_name      <- if(is.null(dots[["short_name"]]))      FALSE else dots[["short_name"]]
  parameter_names <- if(is.null(dots[["parameter_names"]])) FALSE else dots[["parameter_names"]]
  prior_label     <- .plot.prior_label(x, plot_data, short_name, parameter_names)

  xlab      <- if(!is.null(dots[["xlab"]])) dots[["xlab"]] else bquote(italic(p)*"-value")
  main      <- if(!is.null(dots[["main"]])) dots[["main"]] else if(is.prior(x)) bquote(.(if(!is.null(par_name)){bquote(.(par_name)~"~")})~.(prior_label)) else if(!is.null(par_name)) bquote(.(par_name)) else "Selection Models"
  ylab      <- if(!is.null(dots[["ylab"]])) dots[["ylab"]] else "Probability"

  xlim      <- attr(plot_data, "x_range")
  ylim      <- if(!is.null(dots[["ylim"]])) dots[["ylim"]] else attr(plot_data, "y_range", exact = TRUE)

  # weightfunction specific stuff (required for axes)
  x_cuts <- plot_data$x
  x_at   <- .weightfunction_plot_x_at(plot_data, rescale_x)

  # add it to the user input if desired
  if(is.null(dots[["main"]])) dots$main <-  main
  if(is.null(dots[["xlab"]])) dots$xlab <-  xlab
  if(is.null(dots[["ylab"]])) dots$ylab <-  ylab
  if(is.null(dots[["xlim"]])) dots$xlim <-  xlim
  if(is.null(dots[["ylim"]])) dots$ylim <-  ylim
  dots$x_at     <- unique(x_at)
  dots$x_labels <- unique(x_cuts)


  if(plot_type == "base"){

    .plot.prior_empty("weightfunction", dots)
    .lines.prior.weightfunction(plot_data, rescale_x, ...)

    plot <- NULL

  }else if(plot_type == "ggplot"){

    plot <- .ggplot.prior_empty("weightfunction", dots)
    plot <- plot + .geom_prior.weightfunction(plot_data, rescale_x, ...)

  }

  # return the plots
  if(plot_type == "base"){
    return(invisible())
  }else if(plot_type == "ggplot"){
    return(plot)
  }
}
.plot.prior.PETPEESE       <- function(x, plot_type, plot_data, par_name = NULL, ...){

  # get default plot settings
  dots      <- list(...)

  short_name      <- if(is.null(dots[["short_name"]]))      FALSE else dots[["short_name"]]
  parameter_names <- if(is.null(dots[["parameter_names"]])) FALSE else dots[["parameter_names"]]
  prior_label     <- .plot.prior_label(x, plot_data, short_name, parameter_names)

  xlab      <- if(!is.null(dots[["xlab"]])) dots[["xlab"]] else "Standard error"
  main      <- if(!is.null(dots[["main"]])) dots[["main"]] else if(is.prior(x)) bquote(.(if(!is.null(par_name)){bquote(.(par_name)~"~")})~.(prior_label)) else if(!is.null(par_name)) bquote(.(par_name)) else "PET-PEESE"
  ylab      <- if(!is.null(dots[["ylab"]])) dots[["ylab"]] else "Effect size"

  xlim      <- attr(plot_data, "x_range")
  ylim      <- if(!is.null(dots[["ylim"]])) dots[["ylim"]] else attr(plot_data, "y_range", exact = TRUE)

  # add it to the user input if desired
  if(is.null(dots[["main"]])) dots$main <-  main
  if(is.null(dots[["xlab"]])) dots$xlab <-  xlab
  if(is.null(dots[["ylab"]])) dots$ylab <-  ylab
  if(is.null(dots[["xlim"]])) dots$xlim <-  xlim
  if(is.null(dots[["ylim"]])) dots$ylim <-  ylim


  if(plot_type == "base"){

    .plot.prior_empty("PETPEESE", dots)
    .lines.prior.PETPEESE(plot_data, ...)

    plot <- NULL

  }else if(plot_type == "ggplot"){


    plot <- .ggplot.prior_empty("PETPEESE", dots)
    plot <- plot + .geom_prior.PETPEESE(plot_data, ...)

  }

  # return the plots
  if(plot_type == "base"){
    return(invisible())
  }else if(plot_type == "ggplot"){
    return(plot)
  }
}
.plot.prior.orthonormal_or_meandif <- function(x, plot_type, plot_data, par_name = NULL, ...){

  # get default plot settings
  dots      <- list(...)

  xlim      <- attr(plot_data, "x_range")
  ylim      <- attr(plot_data, "y_range", exact = TRUE)

  short_name      <- if(is.null(dots[["short_name"]]))      FALSE else dots[["short_name"]]
  parameter_names <- if(is.null(dots[["parameter_names"]])) FALSE else dots[["parameter_names"]]
  prior_label     <- .plot.prior_label(x, plot_data, short_name, parameter_names)

  main      <- if(!is.null(attr(plot_data, "steps"))) prior_label else ""
  xlab      <- if(!is.null(attr(plot_data, "steps"))) bquote(omega["["*.(attr(plot_data, "steps")[1])*","~.(attr(plot_data, "steps")[2])*"]"])  else bquote("dif"*.(if(!is.null(par_name)){bquote(" "*.(par_name)~"~")})~.(prior_label))
  ylab      <- "Density"

  # add it to the user input if desired
  if(is.null(dots[["main"]])) dots$main <-  main
  if(is.null(dots[["xlab"]])) dots$xlab <-  xlab
  if(is.null(dots[["ylab"]])) dots$ylab <-  ylab
  if(is.null(dots[["xlim"]])) dots$xlim <-  xlim
  if(is.null(dots[["ylim"]])) dots$ylim <-  ylim


  if(plot_type == "base"){

    .plot.prior_empty("simple", dots)
    .lines.prior.orthonormal_or_meandif(plot_data, ...)
    plot <- NULL

  }else if(plot_type == "ggplot"){

    plot <- .ggplot.prior_empty("simple", dots)
    plot <- plot + .geom_prior.orthonormal_or_meandif(plot_data, ...)

  }

  # return the plots
  if(plot_type == "base"){
    return(invisible())
  }else if(plot_type == "ggplot"){
    return(plot)
  }
}

.plot.prior_empty    <- function(type, dots = list(), ...){

  dots      <- c(dots, list(...))

  main      <- if(!is.null(dots[["main"]]))     dots[["main"]]     else ""
  xlab      <- if(!is.null(dots[["xlab"]]))     dots[["xlab"]]     else ""
  ylab      <- if(!is.null(dots[["ylab"]]))     dots[["ylab"]]     else ""
  xlim      <- if(!is.null(dots[["xlim"]]))     dots[["xlim"]]     else c(0, 1)
  ylim      <- if(!is.null(dots[["ylim"]]))     dots[["ylim"]]     else c(0, 1)
  col.main  <- if(!is.null(dots[["col.main"]])) dots[["col.main"]] else .plot.prior_settings()[["col.main"]]
  cex.axis  <- if(!is.null(dots[["cex.axis"]])) dots[["cex.axis"]] else .plot.prior_settings()[["cex.axis"]]
  cex.lab   <- if(!is.null(dots[["cex.lab"]]))  dots[["cex.lab"]]  else .plot.prior_settings()[["cex.lab"]]
  cex.main  <- if(!is.null(dots[["cex.main"]])) dots[["cex.main"]] else .plot.prior_settings()[["cex.main"]]
  col.axis  <- if(!is.null(dots[["col.axis"]])) dots[["col.axis"]] else .plot.prior_settings()[["col.axis"]]
  col.lab   <- if(!is.null(dots[["col.lab"]]))  dots[["col.lab"]]  else .plot.prior_settings()[["col.lab"]]
  x_at      <- if(!is.null(dots[["x_at"]]))     dots[["x_at"]]     else NULL
  x_labels  <- if(!is.null(dots[["x_labels"]])) dots[["x_labels"]] else NULL

  if(type == "point"){

    graphics::plot(NA, type = "n", bty  = "n", las = 1, xlab = xlab, ylab = ylab, main = main,
                   xlim = xlim, ylim = ylim, axes = FALSE,
                   cex.axis = cex.axis, cex.lab = cex.lab, cex.main = cex.main,
                   col.axis = col.axis, col.lab = col.lab, col.main = col.main)
    graphics::axis(1, col = col.axis, cex = cex.axis)
    graphics::axis(2, at = ylim, labels = ylim, col = col.axis, cex = cex.axis, las = 1)

  }else if(type == "simple"){

    graphics::plot(NA, type = "n", bty  = "n", las = 1, xlab = xlab, ylab = ylab, main = main,
                   xlim = xlim, ylim = ylim,
                   cex.axis = cex.axis, cex.lab = cex.lab, cex.main = cex.main,
                   col.axis = col.axis, col.lab = col.lab, col.main = col.main)

  }else if(type == "weightfunction"){

    graphics::plot(NA, type = "n", bty  = "n", las = 1, xlab = xlab, ylab = ylab, main = main,
                   xlim = xlim, ylim = ylim, axes = FALSE,
                   cex.axis = cex.axis, cex.lab = cex.lab, cex.main = cex.main,
                   col.axis = col.axis, col.lab = col.lab, col.main = col.main)
    graphics::axis(1, at = x_at, labels = x_labels, col = col.axis, cex = cex.axis)
    graphics::axis(2, at = pretty(ylim), col = col.axis, cex = cex.axis, las = 1)

  }else if(type == "PETPEESE"){

    graphics::plot(NA, type = "n", bty  = "n", las = 1, xlab = xlab, ylab = ylab, main = main,
                   xlim = xlim, ylim = ylim,
                   cex.axis = cex.axis, cex.lab = cex.lab, cex.main = cex.main,
                   col.axis = col.axis, col.lab = col.lab, col.main = col.main)

  }else if(type == "both"){

    ylim2    <- if(!is.null(dots[["ylim2"]]))     dots[["ylim2"]]     else ylim
    ylab2    <- if(!is.null(dots[["ylab2"]]))     dots[["ylab2"]]     else ""
    scale_y2 <- if(!is.null(dots[[".scale_y2_resolved"]])){
      dots[[".scale_y2_resolved"]]
    }else{
      .plot_scale_y2_from_limits(ylim, ylim2, dots[["scale_y2"]])
    }

    # Reserve the same space as an ordinary labelled y axis for this panel.
    mar <- graphics::par("mar")
    if(mar[[4L]] < 4.1){
      plot_mar <- mar
      plot_mar[[4L]] <- 4.1
      graphics::par(mar = plot_mar)
      on.exit(graphics::par(mar = mar), add = TRUE)
    }

    graphics::plot(NA, type = "n", bty  = "n", las = 1, xlab = xlab, ylab = ylab, main = main,
                   xlim = xlim, ylim = range(c(pretty(ylim), pretty(ylim2) * scale_y2)), axes = FALSE,
                   cex.axis = cex.axis, cex.lab = cex.lab, cex.main = cex.main,
                   col.axis = col.axis, col.lab = col.lab, col.main = col.main)
    graphics::axis(1, at = x_at, labels = x_labels, col = col.axis, cex = cex.axis)
    graphics::axis(2, at = pretty(ylim),             labels = pretty(ylim),  col = col.axis, cex = cex.axis, las = 1)
    graphics::axis(4, at = pretty(ylim2) * scale_y2, labels = pretty(ylim2), col = col.axis, cex = cex.axis, las = 1)
    graphics::mtext(ylab2, side = 4, line = 3,
                    cex = cex.lab * graphics::par("cex"), col = col.lab,
                    font = graphics::par("font.lab"))

    .plot_scale_y2_remember(scale_y2, ylim2)
    return(invisible(list(scale_y2 = scale_y2)))
  }

  .plot_scale_y2_remember(if(type == "point") 1, if(type == "point") ylim)
  return(invisible())
}
# Out-of-bounds handling of the axis scales that keeps the values outside the
# limits (as scales::oob_keep()), so that lines leaving the plotted range are
# clipped by the panel rather than removed.
.bt_oob_keep <- function(x, range = c(0, 1)){

  x
}
.ggplot.prior_empty  <- function(type, dots = list(), ...){

  dots      <- c(dots, list(...))

  main      <- if(!is.null(dots[["main"]]))     dots[["main"]]     else ""
  xlab      <- if(!is.null(dots[["xlab"]]))     dots[["xlab"]]     else ""
  ylab      <- if(!is.null(dots[["ylab"]]))     dots[["ylab"]]     else ""
  xlim      <- if(!is.null(dots[["xlim"]]))     dots[["xlim"]]     else c(0, 1)
  ylim      <- if(!is.null(dots[["ylim"]]))     dots[["ylim"]]     else c(0, 1)
  col.main  <- if(!is.null(dots[["col.main"]])) dots[["col.main"]] else .plot.prior_settings()[["col.main"]]
  cex.axis  <- if(!is.null(dots[["cex.axis"]])) dots[["cex.axis"]] else .plot.prior_settings()[["cex.axis"]]
  cex.lab   <- if(!is.null(dots[["cex.lab"]]))  dots[["cex.lab"]]  else .plot.prior_settings()[["cex.lab"]]
  cex.main  <- if(!is.null(dots[["cex.main"]])) dots[["cex.main"]] else .plot.prior_settings()[["cex.main"]]
  col.axis  <- if(!is.null(dots[["col.axis"]])) dots[["col.axis"]] else .plot.prior_settings()[["col.axis"]]
  col.lab   <- if(!is.null(dots[["col.lab"]]))  dots[["col.lab"]]  else .plot.prior_settings()[["col.lab"]]
  x_at      <- if(!is.null(dots[["x_at"]]))     dots[["x_at"]]     else NULL
  x_labels  <- if(!is.null(dots[["x_labels"]])) dots[["x_labels"]] else NULL

  if(type == "point"){

    plot <- ggplot2::ggplot()
    plot <- plot + ggplot2::ggtitle(main)
    plot <- plot + ggplot2::scale_x_continuous(name = xlab, breaks = pretty(xlim), limits = range(pretty(xlim)), oob = .bt_oob_keep)
    plot <- plot + ggplot2::scale_y_continuous(name = ylab, breaks = pretty(ylim), limits = range(pretty(ylim)), oob = .bt_oob_keep)

    attr(plot, "sec_axis") <- FALSE
    plot$bt_scale_y2_state <- list(scale_y2 = 1, ylim2 = ylim,
      usr = c(NA_real_, NA_real_, range(pretty(ylim))))

  }else if(type == "simple"){

    plot <- ggplot2::ggplot()
    plot <- plot + ggplot2::ggtitle(main)
    plot <- plot + ggplot2::scale_x_continuous(name = xlab, breaks = pretty(xlim), limits = range(pretty(xlim)), oob = .bt_oob_keep)
    plot <- plot + ggplot2::scale_y_continuous(name = ylab, breaks = pretty(ylim), limits = range(pretty(ylim)), oob = .bt_oob_keep)

    attr(plot, "sec_axis") <- FALSE

  }else if(type == "weightfunction"){

    plot <- ggplot2::ggplot()
    plot <- plot + ggplot2::ggtitle(main)
    plot <- plot + ggplot2::scale_x_continuous(name = xlab, breaks = x_at, labels = x_labels, limits = xlim, oob = .bt_oob_keep)
    plot <- plot + ggplot2::scale_y_continuous(name = ylab, breaks = pretty(ylim), limits = ylim,            oob = .bt_oob_keep)

    attr(plot, "sec_axis") <- FALSE

  }else if(type == "PETPEESE"){

    plot <- ggplot2::ggplot()
    plot <- plot + ggplot2::ggtitle(main)
    plot <- plot + ggplot2::scale_x_continuous(name = xlab, breaks = pretty(xlim), limits = range(pretty(xlim)), oob = .bt_oob_keep)
    plot <- plot + ggplot2::scale_y_continuous(name = ylab, breaks = pretty(ylim), limits = range(pretty(ylim)), oob = .bt_oob_keep)

    attr(plot, "sec_axis") <- FALSE

  }else if(type == "both"){

    ylim2    <- if(!is.null(dots[["ylim2"]]))     dots[["ylim2"]]     else ylim
    ylab2    <- if(!is.null(dots[["ylab2"]]))     dots[["ylab2"]]     else ""
    scale_y2 <- if(!is.null(dots[[".scale_y2_resolved"]])){
      dots[[".scale_y2_resolved"]]
    }else{
      .plot_scale_y2_from_limits(ylim, ylim2, dots[["scale_y2"]])
    }

    plot <- ggplot2::ggplot()
    plot <- plot + ggplot2::ggtitle(main)
    plot <- plot + ggplot2::scale_x_continuous(name = xlab, breaks = pretty(xlim), limits = range(pretty(xlim)), oob = .bt_oob_keep)
    plot <- plot + ggplot2::scale_y_continuous(name = ylab, breaks = pretty(ylim), limits = range(c(pretty(ylim), pretty(ylim2) * scale_y2)), oob = .bt_oob_keep, sec.axis = ggplot2::sec_axis(~ ., name = ylab2, breaks = pretty(ylim2) * scale_y2, labels = pretty(ylim2)))

    attr(plot, "scale_y2") <- scale_y2
    attr(plot, "sec_axis") <- TRUE
    plot$bt_scale_y2_state <- list(
      scale_y2 = scale_y2,
      ylim2    = ylim2,
      usr      = c(NA_real_, NA_real_,
                   range(c(pretty(ylim), pretty(ylim2) * scale_y2)))
    )

  }

  plot <- plot + ggplot2::theme(
    axis.text  = ggplot2::element_text(size = 10 * cex.axis, color = col.axis),
    axis.title = ggplot2::element_text(size = 10 * cex.lab,  color = col.lab),
    title      = ggplot2::element_text(size = 10 * cex.main, color = col.main))

  return(plot)
}

.plot.prior_label <- function(x, plot_data, short_name = FALSE, parameter_names = FALSE){

  if(!is.prior(x)){
    return(NULL)
  }

  label <- print(x, plot = TRUE, short_name = short_name, parameter_names = parameter_names)
  transformation <- attr(plot_data, "transformation")

  if(is.null(transformation)){
    return(label)
  }

  paste0(.plot.prior_transformation_label(transformation), "(", print(x, silent = TRUE), ")")
}
.plot.prior_transformation_label <- function(transformation){

  if(is.character(transformation) && length(transformation) == 1){
    return(switch(
      transformation,
      "lin"     = "linear",
      "exp_lin" = "exp-linear",
      "tanh"    = "tanh",
      "exp"     = "exp",
      "transformed"
    ))
  }

  "transformed"
}

.plot.prior_settings <- function(){
  return(list(
  cex       = 1,
  cex.axis  = 1,
  cex.lab   = 1,
  cex.main  = 1,
  col       = "black",
  col.axis  = "black",
  col.lab   = "black",
  col.main  = "black",
  col.fill  = "grey80",
  lwd       = 1,
  lty       = 1,
  scale_y2  = 1.10,
  width     = 0.20
  ))
}
.weightfunction_plot_x_at <- function(plot_data, rescale_x){

  x_cuts <- plot_data$x
  if(!isTRUE(rescale_x)){
    return(x_cuts)
  }

  x_at <- seq(0, 1, length.out = length(unique(x_cuts)))
  if(length(x_at) > 2L){
    x_at <- x_at[c(1, sort(rep(2:(length(x_at) - 1L), 2)), length(x_at))]
  }

  x_at
}
.plot_scale_y2_overlay <- function(plot_data, scale_y2 = NULL){

  if(!is.null(scale_y2)){
    return(scale_y2)
  }

  scale_y2_state <- .plot_scale_y2_state_current()
  if(!is.null(scale_y2_state)){
    .plot_point_mass_warn_outside(plot_data, scale_y2_state)
    return(scale_y2_state[["scale_y2"]])
  }

  1
}
.plot_scale_y2_from_limits <- function(ylim, ylim2, scale_y2 = NULL){

  if(is.null(scale_y2)){
    scale_y2 <- .plot.prior_settings()[["scale_y2"]]
  }

  return(scale_y2 * max(pretty(ylim)) / max(pretty(ylim2)))
}
.plot_scale_y2_resolve <- function(plot_data, dots = list()){

  is_simple <- sapply(plot_data, inherits, what = "density.prior.simple")
  is_point  <- sapply(plot_data, inherits, what = "density.prior.point")

  if(any(is_simple) && (any(is_point) || !is.null(dots[["ylim2"]]))){
    ylim <- if(!is.null(dots[["ylim"]])){
      dots[["ylim"]]
    }else{
      range(as.vector(sapply(plot_data[is_simple], attr, which = "y_range", exact = TRUE)))
    }
    ylim2 <- if(!is.null(dots[["ylim2"]])){
      dots[["ylim2"]]
    }else{
      range(as.vector(sapply(plot_data[is_point], attr, which = "y_range", exact = TRUE)))
    }
    return(.plot_scale_y2_from_limits(ylim, ylim2, dots[["scale_y2"]]))
  }

  return(1)
}
.get_scale_y2        <- function(plot_data, ...){

  return(.plot_scale_y2_resolve(plot_data, list(...)))
}

.plot_scale_y2_remember <- function(scale_y2, ylim2 = NULL){

  device <- as.integer(grDevices::dev.cur())
  if(device == 1L){
    return(invisible(NULL))
  }

  states <- .BayesTools_private$plot_scale_y2_states
  if(is.null(states)){
    states <- list()
  }
  key <- as.character(device)

  if(is.null(scale_y2)){
    states[[key]] <- NULL
  }else{
    states[[key]] <- list(
      scale_y2 = scale_y2,
      ylim2    = ylim2,
      usr      = unname(graphics::par("usr"))
    )
  }
  .BayesTools_private$plot_scale_y2_states <- states

  return(invisible(NULL))
}

.plot_scale_y2_state_current <- function(){

  device <- as.integer(grDevices::dev.cur())
  if(device == 1L){
    return(NULL)
  }

  states <- .BayesTools_private$plot_scale_y2_states
  state  <- states[[as.character(device)]]
  if(is.null(state)){
    return(NULL)
  }

  usr <- tryCatch(
    unname(graphics::par("usr")),
    error = function(error) NULL
  )
  if(!isTRUE(all.equal(usr, state[["usr"]], tolerance = 1e-12))){
    .plot_scale_y2_remember(NULL)
    return(NULL)
  }

  return(state)
}
.plot_point_mass_warn_outside <- function(plot_data, scale_y2_state){

  if(is.null(scale_y2_state)){
    return(invisible(NULL))
  }

  if(inherits(plot_data, "density.prior.point")){
    plot_data <- list(plot_data)
  }

  probabilities <- unlist(lapply(plot_data, function(component){
    if(inherits(component, "density.prior.point")) component$y else
      if(inherits(component, "density.prior.mixed_measure")) component$atoms$mass
  }))
  if(length(probabilities) == 0L){
    return(invisible(NULL))
  }

  ylim2 <- scale_y2_state[["usr"]][3:4] / scale_y2_state[["scale_y2"]]
  if(any(probabilities < min(ylim2) | probabilities > max(ylim2))){
    warning(
      "Point-mass probabilities outside the active secondary-axis limits ",
      "will be clipped. Redraw the initial plot with a wider 'ylim2'.",
      call. = FALSE
    )
  }

  return(invisible(NULL))
}

.plot_scale_y2_state_from_ggplot <- function(plot){

  state <- plot$bt_scale_y2_state
  if(!is.null(state)){
    return(state)
  }

  scale_y2 <- attr(plot, "scale_y2")
  y_scale <- tryCatch(plot$scales$get_scales("y"), error = function(e) NULL)
  limits <- if(!is.null(y_scale)) y_scale$limits else NULL
  if(is.null(scale_y2) || is.null(limits) || length(limits) != 2L ||
     any(!is.finite(limits))){
    return(NULL)
  }

  list(
    scale_y2 = scale_y2,
    ylim2    = limits / scale_y2,
    usr      = c(NA_real_, NA_real_, limits)
  )
}

.bt_ggplot_prior_overlay <- function(geoms, plot_data, scale_y2 = NULL,
                                     point_builders = NULL,
                                     other_geoms = NULL){

  if(inherits(geoms, "BayesTools_prior_overlay")){
    return(geoms)
  }

  structure(
    list(
      geoms = geoms,
      plot_data = plot_data,
      scale_y2 = scale_y2,
      point_builders = point_builders,
      other_geoms = other_geoms
    ),
    class = "BayesTools_prior_overlay"
  )
}

.bt_geom_prior_point_overlay <- function(plot_data, scale_y2 = NULL, ...){

  built_scale <- if(is.null(scale_y2)) 1 else scale_y2
  .bt_ggplot_prior_overlay(
    geoms = .geom_prior.point(plot_data, scale_y2 = built_scale, ...),
    plot_data = plot_data,
    scale_y2 = scale_y2,
    point_builders = list(list(
      fun = .geom_prior.point,
      plot_data = plot_data,
      dots = list(...)
    ))
  )
}

#' @exportS3Method ggplot2::ggplot_add
ggplot_add.BayesTools_prior_overlay <- function(object, plot, object_name){

  state <- .plot_scale_y2_state_from_ggplot(plot)
  scale_y2 <- object[["scale_y2"]]
  geoms <- object[["geoms"]]
  if(is.function(geoms)){
    geoms <- geoms(if(is.null(state)) scale_y2 else state[["scale_y2"]])
  }
  if(is.null(scale_y2) && !is.null(state) &&
     is.list(object[["point_builders"]]) &&
     length(object[["point_builders"]]) > 0L){
    scale_y2 <- state[["scale_y2"]]
    rebuilt <- lapply(object[["point_builders"]], function(builder){
      do.call(builder$fun, c(list(plot_data = builder$plot_data,
                                  scale_y2 = scale_y2), builder$dots))
    })
    geoms <- c(object[["other_geoms"]], rebuilt)
  }
  if(!is.null(state)){
    .plot_point_mass_warn_outside(object[["plot_data"]], state)
  }
  if(is.null(geoms)){
    return(plot)
  }
  if(inherits(geoms, "ggproto") || inherits(geoms, "Layer")){
    geoms <- list(geoms)
  }
  geoms <- geoms[!vapply(geoms, is.null, logical(1))]
  if(length(geoms) == 0L){
    return(plot)
  }
  plot <- ggplot2::ggplot_add(geoms, plot, object_name)
  if(!is.null(state)){
    plot$bt_scale_y2_state <- state
  }
  plot
}

.transfer_dots       <- function(dots, ...){

  dots_main <- list(...)

  dots$main      <- if(!is.null(dots_main[["main"]]))     dots_main[["main"]]
  dots$xlab      <- if(!is.null(dots_main[["xlab"]]))     dots_main[["xlab"]]
  dots$ylab      <- if(!is.null(dots_main[["ylab"]]))     dots_main[["ylab"]]
  dots$ylab2     <- if(!is.null(dots_main[["ylab2"]]))    dots_main[["ylab2"]]
  dots$xlim      <- if(!is.null(dots_main[["xlim"]]))     dots_main[["xlim"]]
  dots$ylim      <- if(!is.null(dots_main[["ylim"]]))     dots_main[["ylim"]]
  dots$ylim2     <- if(!is.null(dots_main[["ylim2"]]))    dots_main[["ylim2"]]
  dots$col.main  <- if(!is.null(dots_main[["col.main"]])) dots_main[["col.main"]]
  dots$cex.axis  <- if(!is.null(dots_main[["cex.axis"]])) dots_main[["cex.axis"]]
  dots$cex.lab   <- if(!is.null(dots_main[["cex.lab"]]))  dots_main[["cex.lab"]]
  dots$cex.main  <- if(!is.null(dots_main[["cex.main"]])) dots_main[["cex.main"]]
  dots$col.axis  <- if(!is.null(dots_main[["col.axis"]])) dots_main[["col.axis"]]
  dots$col.lab   <- if(!is.null(dots_main[["col.lab"]]))  dots_main[["col.lab"]]
  dots$x_at      <- if(!is.null(dots_main[["x_at"]]))     dots_main[["x_at"]]
  dots$x_labels  <- if(!is.null(dots_main[["x_labels"]])) dots_main[["x_labels"]]

  return(dots)
}
