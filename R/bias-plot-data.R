# Retain the plotted coordinates and limits, including shared overlay limits.
# Density objects also contain calls and sometimes the complete sample matrix.
.bias_plot_data <- function(kind, posterior, prior, rescale_x, par_name, data_p,
                            dots_data, dots_prior, dots){

  if(!is.null(prior)){
    attr(prior, "x_range") <- range(attr(prior, "x_range"), attr(posterior, "x_range"))
    ylim <- range(attr(prior, "y_range"), attr(posterior, "y_range"))
    if(kind == "pet_peese" && diff(ylim) < .01){
      ylim <- if(all(ylim >= 0 & ylim < .01)) c(0, 1) else mean(ylim) + c(-.5, .5)
    }
    attr(prior, "y_range") <- ylim
  }
  curve <- function(value){
    if(is.null(value)) return(NULL)
    out <- lapply(value[c("x", "y", "y_lCI", "y_uCI")], as.numeric)
    attr(out, "x_range") <- attr(value, "x_range", exact = TRUE)
    attr(out, "y_range") <- attr(value, "y_range", exact = TRUE)
    out
  }
  list(version = 1L, kind = kind, posterior = curve(posterior), prior = curve(prior),
       rescale_x = rescale_x, par_name = par_name, data_p = data_p,
       dots_data = dots_data, dots_prior = dots_prior, style = dots)
}


# Preserve the fitted convention when reducing repeated prior branches.
.weightfunction_overlay <- function(prior_list, xlim, n_points, n_samples){
  omega_context <- attr(prior_list, "omega_context", exact = TRUE)
  prior_list <- .simplify_prior_list(prior_list)
  attr(prior_list, "omega_context") <- omega_context
  .plot_data_prior_list.weightfunction(prior_list, x_seq = NULL, x_range = xlim,
    x_range_quant = NULL, n_points = n_points, n_samples = n_samples)
}

# The portable form deliberately excludes calls, fitted objects and callbacks.
.portable_bias_plot <- function(data){

  plain <- function(x){
    if(is.null(x)) return(TRUE)
    if(is.object(x) || !typeof(x) %in% c("list", "logical", "integer", "double", "character")){
      return(FALSE)
    }
    if(is.list(x) && !all(vapply(x, plain, logical(1)))) return(FALSE)
    all(vapply(attributes(x), plain, logical(1)))
  }
  if(!plain(data)){
    stop(errorCondition("Prepared bias plots require plain numeric or text data and styles.",
                        class = "BayesTools_plot_condition", call = NULL))
  }
  data
}


#' Draw prepared publication bias curves
#'
#' @param data Combined weightfunction or PET-PEESE data from
#'   [plot_posterior()] with `as_data = TRUE` or the `curves` element
#'   returned by [bt_bias_plot_data()].
#' @param plot_type Either `"base"` or `"ggplot"`.
#' @param ... Named graphical overrides such as `col` and `lwd`.
#' @return An invisible result for base graphics or a ggplot object.
#'   `validate_bias_plot_data()` checks the stored data without drawing
#'   and returns them invisibly.
#' @md
#' @export
draw_bias_plot <- function(data, plot_type = "base", ...){

  validate_bias_plot_data(data)
  .draw_bias_plot(data, plot_type, ...)
}


.draw_bias_plot <- function(data, plot_type, ...){

  check_char(plot_type, "plot_type", allow_values = c("base", "ggplot"), allow_NA = FALSE)
  dots <- data$style
  overrides <- list(...)
  if(length(overrides)){
    if(is.null(names(overrides)) || any(!nzchar(names(overrides))) ||
       anyDuplicated(names(overrides)) ||
       any(names(overrides) %in% c("plot_data", "x", "rescale_x", "prior", "show_data"))){
      stop("Use named graphical overrides to redraw bias curves.", call. = FALSE)
    }
    if("par_name" %in% names(overrides)){
      data$par_name <- overrides$par_name
      overrides$par_name <- NULL
    }
    if(length(overrides)) dots[names(overrides)] <- overrides
  }
  weightfunction <- identical(data$kind, "weightfunction")
  base_layer <- if(weightfunction) .plot.prior.weightfunction else .plot.prior.PETPEESE
  with_prior <- !is.null(data$prior)
  style <- if(with_prior) do.call(.transfer_dots, c(list(data$dots_prior), dots), quote = TRUE) else dots
  args <- list(x = NULL, plot_type = plot_type, par_name = data$par_name,
               plot_data = if(with_prior) data$prior else data$posterior)
  if(weightfunction) args$rescale_x <- data$rescale_x
  plot <- do.call(base_layer, c(args, style), quote = TRUE)

  if(with_prior){
    layer_args <- list(plot_data = data$posterior)
    if(weightfunction) layer_args$rescale_x <- data$rescale_x
    if(plot_type == "ggplot"){
      layer <- if(weightfunction) .geom_prior.weightfunction else .geom_prior.PETPEESE
      plot <- plot + do.call(layer, c(layer_args, dots), quote = TRUE)
    }else{
      layer <- if(weightfunction) .lines.prior.weightfunction else .lines.prior.PETPEESE
      do.call(layer, c(layer_args, dots), quote = TRUE)
    }
  }
  if(weightfunction && length(data$data_p)){
    if(plot_type == "ggplot"){
      plot <- plot + .geom.weightfunction_data(data$data_p, data$posterior, data$rescale_x, data$dots_data)
    }else{
      .lines.weightfunction_data(data$data_p, data$posterior, data$rescale_x, data$dots_data)
    }
  }
  if(plot_type == "base") return(invisible())
  plot
}


#' @rdname draw_bias_plot
#' @export
validate_bias_plot_data <- function(data){

  .portable_bias_plot(data)
  invalid <- function(message){
    stop(errorCondition(message, class = "BayesTools_plot_condition", call = NULL))
  }
  fields <- c("version", "kind", "posterior", "prior", "rescale_x", "par_name",
              "data_p", "dots_data", "dots_prior", "style")
  if(!is.list(data) || !identical(names(data), fields) || !identical(data$version, 1L) ||
     !(identical(data$kind, "weightfunction") || identical(data$kind, "pet_peese"))){
    invalid("Expected bias plot data from a fitted model or a combined posterior plot.")
  }
  weights <- data$kind == "weightfunction"
  if(!is.logical(data$rescale_x) || length(data$rescale_x) != 1L || is.na(data$rescale_x) ||
     (!weights && data$rescale_x) || !is.list(data$style) ||
     any(names(data$style) %in% c("par_name", "plot_data", "x", "rescale_x", "plot_type")) ||
     (!is.null(data$dots_prior) && !is.list(data$dots_prior)) ||
     (!is.null(data$dots_data) && !is.list(data$dots_data))){
    invalid("Invalid prepared bias plot options.")
  }
  vector <- function(x) is.numeric(x) && is.null(dim(x))
  if(!is.null(data$data_p) && (!weights || !vector(data$data_p) ||
     any(!is.finite(data$data_p) | data$data_p < 0 | data$data_p > 1))){
    invalid("Invalid observed p-values for a weightfunction plot.")
  }
  for(layer in c("posterior", "prior")){
    curve <- data[[layer]]
    if(layer == "prior" && is.null(curve)) next
    # Some heavy-tailed weight priors have no finite mean for a bin.
    # The renderer omits +Inf means. Intervals must still be finite.
    gap <- weights && layer == "prior"
    if(!is.list(curve) || !identical(names(curve), c("x", "y", "y_lCI", "y_uCI")) ||
       !all(vapply(curve, vector, logical(1))) || !length(curve$x) ||
       any(lengths(curve) != length(curve$x)) || any(!is.finite(curve$x)) ||
       any(diff(curve$x) < 0) || anyNA(curve$y) || any(curve$y == -Inf) ||
       (!gap && any(is.infinite(curve$y))) || any(!is.finite(curve$y_lCI) | !is.finite(curve$y_uCI)) ||
       any(curve$y_lCI > curve$y_uCI)){
      invalid("Invalid prepared publication bias curve.")
    }
    for(axis in c("x_range", "y_range")){
      limits <- attr(curve, axis, exact = TRUE)
      if(!vector(limits) || length(limits) != 2L || !all(is.finite(limits)) || limits[1] > limits[2]){
        invalid("Invalid prepared bias plot range.")
      }
    }
  }
  if(!is.null(data$prior) && !identical(data$posterior$x, data$prior$x)){
    invalid("Invalid prepared bias overlay. Both curves must use the same grid.")
  }
  invisible(data)
}
