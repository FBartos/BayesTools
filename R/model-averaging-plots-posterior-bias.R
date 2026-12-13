.plot_data_samples.PETPEESE       <- function(samples, x_seq, x_range, x_range_quant, n_points, transformation, transformation_arguments, transformation_settings, effect_direction = "positive"){

  check_list(samples, "samples")
  if (is.null(samples[["mu"]]) && is.null(samples[["mu_intercept"]]))
    stop("'mu' or 'mu_intercept' samples need to be present.")

  if (!is.null(samples[["bias"]])) {

    if(!any(c("PET", "PEESE") %in% colnames(samples[["bias"]])))
      stop("At least one 'PET' or 'PEESE' model needs to be specified.")

    # create mu-PET-PEESE samples matrix
    new_samples <- matrix(if(!is.null(samples[["mu"]])) samples[["mu"]] else samples[["mu_intercept"]], ncol = 1)
    for (par in c("PET", "PEESE")) {
      if (is.element(par, colnames(samples[["bias"]]))) {
        new_samples <- cbind(new_samples, samples[["bias"]][,par])
      } else {
        new_samples <- cbind(new_samples, 0)
      }
    }

  } else {

    if(is.null(samples[["PET"]]) & is.null(samples[["PEESE"]]))
      stop("At least one 'PET' or 'PEESE' model needs to be specified.")

    # create mu-PET-PEESE samples matrix
    new_samples <- matrix(if(!is.null(samples[["mu"]])) samples[["mu"]] else samples[["mu_intercept"]], ncol = 1)
    for (par in c("PET", "PEESE")) {
      if (!is.null(samples[[par]])) {
        new_samples <- cbind(new_samples, samples[[par]])
      } else {
        new_samples <- cbind(new_samples, 0)
      }
    }
  }

  .petpeese_posterior_curve(new_samples, x_seq, x_range, n_points, transformation,
                             transformation_arguments, effect_direction)
}

.petpeese_posterior_curve <- function(new_samples, x_seq, x_range, n_points, transformation,
                                       transformation_arguments, effect_direction, keep_samples = TRUE){

  # get the plotting range
  if(is.null(x_range)){
    x_range <- c(0, 1)
  }
  if(is.null(x_seq)){
    x_seq   <- seq(x_range[1], x_range[2], length.out = n_points)
  }

  summary <- .petpeese_line_summary_from_samples(
    samples                  = new_samples,
    x_seq                    = x_seq,
    transformation           = transformation,
    transformation_arguments = transformation_arguments,
    effect_direction         = effect_direction,
    quantile_method          = "harrell_davis",
    keep_samples             = keep_samples
  )


  out <- list(
    call    = call("density", "PET-PEESE list"),
    bw      = NULL,
    n       = n_points,
    x       = x_seq,
    y       = summary$median,
    y_lCI   = summary$lCI,
    y_uCI   = summary$uCI,
    samples = summary$samples
  )


  class(out) <- c("density", "density.prior", "density.prior.PETPEESE")
  attr(out, "x_range") <- range(x_seq)
  attr(out, "y_range") <- range(out$y, out$y_lCI, out$y_uCI)

  return(out)
}
# The pointwise median and 95% band of the PET-PEESE line: by the Harrell-Davis
# quantiles of the draws (posterior lines). Their nondecreasing order places
# the median inside the band; batching the probabilities shares computation.
# Prior draws use empirical quantiles.
.petpeese_line_summary_from_samples <- function(samples, x_seq, transformation, transformation_arguments,
                                                effect_direction = "positive",
                                                quantile_method = c("harrell_davis", "empirical"),
                                                keep_samples = TRUE){

  quantile_method <- match.arg(quantile_method)
  samples <- as.matrix(samples)
  if(ncol(samples) != 3){
    stop("'samples' must contain mu, PET, and PEESE columns.", call. = FALSE)
  }

  direction_sign <- if(effect_direction == "negative") -1 else 1
  n_samples <- nrow(samples)

  # A display needs three ordinates per x, regardless of chain length.
  # Bound temporary draw matrices. A user function still sees the whole grid.
  width <- if(keep_samples || is.list(transformation)) length(x_seq) else max(1L, floor(2^19 / n_samples))
  quantiles <- matrix(NA_real_, 3L, length(x_seq))
  for(first in seq.int(1L, length(x_seq), by = width)){
    index <- seq.int(first, min(length(x_seq), first + width - 1L))
    x <- x_seq[index]
    x_sam <- samples[, 1L] + outer(direction_sign * samples[, 2L], x) +
      outer(direction_sign * samples[, 3L], x^2)
    if(!is.null(transformation)){
      x_sam <- .petpeese_transform_values(x_sam, transformation, transformation_arguments)
    }
    quantiles[, index] <- if(quantile_method == "harrell_davis"){
      harrell_davis_quantile(x_sam, probs = c(.500, .025, .975))
    }else{
      apply(x_sam, 2, stats::quantile, probs = c(.500, .025, .975), names = FALSE)
    }
  }

  list(
    median  = quantiles[1,],
    lCI     = quantiles[2,],
    uCI     = quantiles[3,],
    samples = if(keep_samples) x_sam
  )
}

# Vectorized display functions may drop matrix dimensions. A vector of the
# correct length still has the original draw-within-grid ordering. A different
# shape cannot be recycled into independent pointwise intervals.
.petpeese_transform_values <- function(x, transformation, arguments){
  image <- .density.prior_transformation_x(x, transformation, arguments)
  if(!is.numeric(image) || length(image) != length(x) ||
     (!is.null(dim(image)) && !identical(dim(image), dim(x))) || any(!is.finite(image))){
    .bt_request_error("A PET-PEESE display transform must return one finite value per input in the original order.")
  }
  if(is.null(dim(image)) && !is.null(dim(x))) dim(image) <- dim(x)
  image
}

.plot_data_samples.weightfunction <- function(samples, x_seq, x_range, x_range_quant, n_points){

  check_list(samples, "samples", check_names = "omega", allow_other = TRUE)
  if(!is.null(samples[["omega"]])){
    samples <- samples[["omega"]]
  }else if(!is.null(samples[["bias"]])){
    samples <- samples[["bias"]]
  }else{
    stop("No 'omega' or 'bias' samples found.")
  }

  mapping <- attr(samples, "omega_context", exact = TRUE)
  prior_list <- attr(samples, "prior_list")
  if (!(is.prior.mixture(prior_list) || is.prior.spike_and_slab(prior_list)) && is.prior(prior_list))
    prior_list <- list(prior_list)

  omega_columns <- grepl("^omega\\[", colnames(samples))
  if(any(omega_columns)){
    samples <- samples[, omega_columns, drop = FALSE]
  }

  # Use recorded cuts before trying legacy labels, which can lose digits.
  omega_cuts <- if(!is.null(mapping) && identical(colnames(samples), mapping$names)){
    mapping$cuts
  }else .weightfunction_omega_column_cuts(colnames(samples))
  if(is.null(omega_cuts)){
    omega_cuts <- .weightfunction_prior_list_context(prior_list)$omega_cuts
  }
  .weightfunction_posterior_curve(samples, omega_cuts, n_points)
}

.weightfunction_posterior_curve <- function(samples, omega_cuts, n_points){

  if(length(omega_cuts) - 1L != ncol(samples)){
    stop("The weightfunction posterior columns do not match the weightfunction bins.", call. = FALSE)
  }

  x_lCI  <- apply(samples, 2, stats::quantile, probs = .025)
  x_uCI  <- apply(samples, 2, stats::quantile, probs = .975)
  x_mean <- apply(samples, 2, mean)

  x_seq     <- omega_cuts
  step_idx  <- .weightfunction_step_indices(length(x_seq))
  x_seq_rep <- step_idx$x
  x_val_rep <- step_idx$y


  out <- list(
    call    = call("density", "weightfunction list"),
    bw      = NULL,
    n       = n_points,
    x       = x_seq[x_seq_rep],
    y       = x_mean[x_val_rep],
    y_lCI   = x_lCI[x_val_rep],
    y_uCI   = x_uCI[x_val_rep],
    samples = samples
  )


  class(out) <- c("density", "density.prior", "density.prior.weightfunction")
  attr(out, "x_range") <- c(0, 1)
  attr(out, "y_range") <- c(0, max(1, x_mean, x_lCI, x_uCI, na.rm = TRUE))

  return(out)
}
.weightfunction_omega_column_cuts <- function(column_names){

  pattern <- "^omega\\[([^],]+),([^],]+)\\]$"
  if(length(column_names) == 0L || !all(grepl(pattern, column_names))){
    return(NULL)
  }

  lower <- suppressWarnings(as.numeric(sub(pattern, "\\1", column_names)))
  upper <- suppressWarnings(as.numeric(sub(pattern, "\\2", column_names)))
  n     <- length(column_names)
  if(anyNA(lower) || anyNA(upper) || any(upper <= lower) ||
     lower[1L] != 0 || upper[n] != 1 || any(lower[-1L] != upper[-n])){
    return(NULL)
  }

  c(lower, upper[n])
}

.weightfunction_plot_data_pvalues <- function(data, show_data){

  if(!show_data){
    return(numeric())
  }
  if(is.null(data)){
    stop("'data' must be supplied when 'show_data = TRUE'.", call. = FALSE)
  }

  if(is.data.frame(data)){
    if(!"p" %in% names(data)){
      stop("'data' must be a numeric vector of p-values or a data frame with a 'p' column.", call. = FALSE)
    }
    data <- data[["p"]]
  }

  check_real(data, "data", lower = 0, upper = 1, check_length = 0, allow_NA = FALSE)
  data <- data[is.finite(data)]

  return(data)
}

.weightfunction_plot_data_x <- function(p, plot_data, rescale_x){

  if(length(p) == 0L || !rescale_x){
    return(p)
  }

  cuts <- unique(plot_data$x)
  scaled_cuts <- seq(0, 1, length.out = length(cuts))

  stats::approx(
    x    = cuts,
    y    = scaled_cuts,
    xout = p,
    rule = 2,
    ties = "ordered"
  )$y
}

.weightfunction_data_col <- function(dots_data){

  col <- if(!is.null(dots_data[["col"]])){
    dots_data[["col"]]
  }else if(!is.null(dots_data[["color"]])){
    dots_data[["color"]]
  }else{
    "black"
  }

  if(!is.null(dots_data[["alpha"]])){
    col <- grDevices::adjustcolor(col, alpha.f = dots_data[["alpha"]])
  }

  col
}

.weightfunction_data_lwd <- function(dots_data){

  if(!is.null(dots_data[["lwd"]])){
    dots_data[["lwd"]]
  }else if(!is.null(dots_data[["linewidth"]])){
    dots_data[["linewidth"]]
  }else if(!is.null(dots_data[["size"]])){
    dots_data[["size"]]
  }else{
    .5
  }
}

.weightfunction_data_side <- function(dots_data, ggplot = FALSE){

  side <- if(!is.null(dots_data[["side"]])){
    dots_data[["side"]]
  }else if(!is.null(dots_data[["rug_side"]])){
    dots_data[["rug_side"]]
  }else{
    if(ggplot) "b" else 1
  }

  if(ggplot){
    side <- as.character(side)
    if(side %in% c("1", "bottom", "b")){
      return("b")
    }
    if(side %in% c("3", "top", "t")){
      return("t")
    }
    return(side)
  }

  if(is.character(side)){
    if(side %in% c("bottom", "b")){
      return(1)
    }
    if(side %in% c("top", "t")){
      return(3)
    }
  }

  side
}

.weightfunction_data_height <- function(dots_data){

  if(!is.null(dots_data[["height"]])){
    dots_data[["height"]]
  }else if(!is.null(dots_data[["rug_height"]])){
    dots_data[["rug_height"]]
  }else if(!is.null(dots_data[["ticksize"]])){
    dots_data[["ticksize"]]
  }else{
    .03
  }
}

.lines.weightfunction_data <- function(p, plot_data, rescale_x, dots_data = list()){

  if(length(p) == 0L){
    return(invisible())
  }

  p <- .weightfunction_plot_data_x(p, plot_data, rescale_x)

  graphics::rug(
    p,
    side     = .weightfunction_data_side(dots_data, ggplot = FALSE),
    ticksize = .weightfunction_data_height(dots_data),
    col      = .weightfunction_data_col(dots_data),
    lwd      = .weightfunction_data_lwd(dots_data)
  )

  return(invisible())
}

.geom.weightfunction_data <- function(p, plot_data, rescale_x, dots_data = list()){

  if(length(p) == 0L){
    return(NULL)
  }

  p <- .weightfunction_plot_data_x(p, plot_data, rescale_x)

  ggplot2::geom_rug(
    data        = data.frame(p = p),
    mapping     = ggplot2::aes(x = .data[["p"]]),
    inherit.aes = FALSE,
    sides       = .weightfunction_data_side(dots_data, ggplot = TRUE),
    length      = grid::unit(.weightfunction_data_height(dots_data), "npc"),
    color       = .weightfunction_data_col(dots_data),
    linewidth   = .weightfunction_data_lwd(dots_data)
  )
}
