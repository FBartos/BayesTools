# Retain the plotted coordinates and limits, including shared overlay limits.
# Density objects also contain calls and sometimes the complete sample matrix.
.bias_plot_data <- function(kind, posterior, prior, rescale_x, par_name, data_p,
                            dots_data, dots_prior, dots){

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
#'   [plot_posterior()] with `as_data = TRUE`.
#' @param plot_type Either `"base"` or `"ggplot"`.
#' @param ... Named graphical overrides such as `col` and `lwd`.
#' @return An invisible result for base graphics or a ggplot object.
#' @export
draw_bias_plot <- function(data, plot_type = "base", ...){

  .draw_bias_plot(.portable_bias_plot(data), plot_type, ...)
}


.draw_bias_plot <- function(data, plot_type, ...){

  check_char(plot_type, "plot_type", allow_values = c("base", "ggplot"), allow_NA = FALSE)
  if(!is.list(data) || !identical(data$version, 1L) ||
     !(identical(data$kind, "weightfunction") || identical(data$kind, "pet_peese"))){
    stop("Expected bias plot data from 'plot_posterior(..., as_data = TRUE)'.", call. = FALSE)
  }
  check_bool(data$rescale_x, "rescale_x", allow_NA = FALSE)
  if(!is.list(data$style)){
    stop("Missing prepared bias plot options.", call. = FALSE)
  }
  for(curve in c(list(data$posterior), if(!is.null(data$prior)) list(data$prior))){
    if(!is.list(curve) || !identical(names(curve), c("x", "y", "y_lCI", "y_uCI")) ||
       !length(curve$x) || !all(vapply(curve, is.numeric, logical(1))) ||
       any(lengths(curve) != length(curve$x))){
      stop("Invalid prepared publication bias curve.", call. = FALSE)
    }
  }

  dots <- data$style
  overrides <- list(...)
  if(length(overrides)){
    if(is.null(names(overrides)) || any(!nzchar(names(overrides))) ||
       anyDuplicated(names(overrides)) ||
       any(names(overrides) %in% c("plot_data", "x", "rescale_x", "par_name", "prior", "show_data"))){
      stop("Use named graphical overrides to redraw bias curves.", call. = FALSE)
    }
    dots[names(overrides)] <- overrides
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
