#' @title Prior density
#'
#' @description Computes density of a prior
#' distribution across a range of values.
#'
#' @param x a prior
#' @param x_seq sequence of x coordinates
#' @param x_range vector of length two with
#' lower and upper display limits
#' (used if \code{x_seq} is unspecified)
#' @param x_range_quant quantile used for
#' automatically obtaining \code{x_range}
#' if both \code{x_range} and \code{x_seq}
#' are unspecified. A number in the open interval \code{(0, 0.5)};
#' other values are refused. Defaults to \code{0.005}
#' for all but Cauchy, Student-t, Gamma, inverse-gamma,
#' moment, inverse-moment, hyper-g and shared-g normal mixtures that use
#' \code{0.010}.
#' @param n_points number of points in the \code{x_range} if \code{x_seq}
#' is unspecified.
#' @param n_samples number of samples from the prior
#' distribution if the density cannot be obtained
#' analytically (or if samples are forced with
#' \code{force_samples = TRUE})
#' @param force_samples should prior be sampled instead
#' of obtaining analytic solution whenever possible. For supported ordered
#' mixed measures, exact analytic curves and atoms are retained and the
#' requested samples are attached to each component. Supported scalar ordered
#' literal point totals and mixtures whose total components are all literal
#' points do not sample, store draws, or advance the RNG when
#' \code{force_samples = FALSE}. With \code{force_samples = TRUE}, their
#' original seeded draws are attached without replacing the analytic measure.
#' Other ordered families retain their existing sampling fallback.
#' @param individual should individual densities be returned
#' (e.g., in case of weightfunction)
#' @param transformation transformation to be applied
#' to the prior distribution. Either a character
#' specifying one of the prepared transformations:
#' \describe{
#'   \item{lin}{linear transformation in form of \code{a + b*x}}
#'   \item{tanh}{hyperbolic tangent transformation}
#'   \item{exp}{exponential transformation}
#' }, or a list containing the transformation function \code{fun},
#' inverse transformation function \code{inv}, and derivative of the
#' transformation \code{jac}, evaluated on the original support. A custom
#' transformation can also declare \code{output_support = c(lower, upper)}.
#' Display grids on the transformed scale are evaluated only within these
#' bounds; a wider plotting range is retained without extending the density.
#' Infinite inverse values at support boundaries are omitted from continuous
#' density grids. Point masses retain their transformed locations.
#' @param transformation_arguments a list with named arguments for
#' the \code{transformation}
#' @param transformation_settings boolean indicating whether the
#' explicitly supplied \code{x_seq} or \code{x_range} is on
#' the transformed scale. Automatically selected prior-coordinate ranges
#' are always obtained on the source scale before the density family's
#' existing transformation handling.
#' @param truncate_end whether the density should be set to zero
#' for endpoints of truncated distributions
#' @param ... additional arguments
#'
#' @return \code{density.prior} returns an object of class 'density'. For
#' Dirichlet simplex priors it returns a named list of beta-marginal density
#' objects, one for each simplex coordinate. Ordered priors return one component
#' per factor level. When a level has both discrete and continuous probability,
#' its \code{atoms} table stores exact \code{location} and \code{mass} values,
#' while its \code{continuous} table stores a density already weighted to
#' integrate to the remaining continuous mass over its full support. A clipped
#' plotting grid preserves density heights;
#' \code{diagnostics$continuous_integral} reports its numerical trapezoid
#' integral, which can differ from the exact continuous mass because of
#' clipping and grid discretization. Nonfinite continuous ordinates are omitted
#' by the structural mixed-measure route; the curve is not renormalized.
#' A supported scalar point total times a random allocation share has a
#' continuous scaled-Beta distribution at intermediate levels, with declared
#' atoms retained for zero-total branches, reference levels, fixed shares,
#' and the full-total level.
#' A spike-and-slab prior returns a list of class
#' \code{density.prior.spike_and_slab} with the slab density (\code{variable})
#' and the density of the spike at zero (\code{inclusion}), each scaled by its
#' prior mass. Under a \code{transformation}, a prior with inclusion probability
#' 1 has no prior mass in the spike, returns \code{inclusion = NULL}, and does
#' not require a representable image of the spike location (for example
#' \code{log(0)}); any other inclusion probability does.
#'
#' @details Sample-based density estimates for continuous priors with finite
#' support use boundary-reflected kernel density estimates. The plotting range
#' controls the evaluation grid, while reflection is based on the prior's true
#' truncation bounds.
#' The automatic analytic hyper-g curve spaces its points equally on
#' \eqn{\log(1 + n g)} to resolve the peak near zero. Explicit ranges use
#' equally spaced points on the requested scale.
#' Automatic transformed prior-coordinate ranges keep the existing source
#' range and source grid. Where the existing marginal and
#' transformed density route supports it, a source display endpoint with an
#' infinite transformed image uses the prior's existing marginal
#' tail quantile, controlled by \code{x_range_quant}. Prior-list plots use the
#' union of participating component marginal quantiles. This is a finite display window;
#' the prior support, density, probability masses and mixture weights are unchanged.
#' Invalid atom images remain unavailable. When an endpoint quantile is
#' unavailable or its transformed image is still not finite (for example the 0.995
#' quantile of a very wide prior under \code{"exp"}), the automatic display range
#' of the transformed prior is unavailable: \code{density()} stops with
#' \code{BayesTools_prior_range_unavailable}, parent
#' \code{BayesTools_transformation_domain} and \code{BayesTools_transformation},
#' with \code{call = NULL}, and the message names the remedy of explicit display
#' limits (\code{x_range} or \code{x_seq}; \code{xlim} in the plotting functions).
#' In [plot_posterior()] only the prior curve is omitted, with a warning of
#' class \code{BayesTools_prior_curve_unavailable} (see there), and the posterior
#' is drawn alone. Explicit source or transformed coordinates keep
#' their supplied interpretation. Individual weightfunction and ordered routes
#' retain their existing transformation behavior and conditions.
#' Nonindividual PET/PEESE standard-error axes
#' and weightfunction p-value axes retain their specialized interpretation.
#' Declared point locations and finite builtin support bounds must have
#' representable images. Finite-source exponential underflow, tanh saturation,
#' positive-power underflow and nonfinite point images stop with
#' \code{BayesTools_transformation_image_unavailable}, parent
#' \code{BayesTools_transformation}, with \code{call = NULL} and fields
#' \code{transformation}, \code{source_values}, and \code{images} for the
#' matched failing finite sources. True zero under positive powers and infinite
#' mathematical support limits retain their meaning. Continuous display grids
#' retain their existing handling.
#' Direct ordered Dirichlet-product densities use stable log-share arithmetic
#' for literal, untruncated Normal totals with mean zero and finite positive SD,
#' retaining the existing quadrature budget and tolerances. This guarded route
#' does not certify tiny or nonrepresentable ranges. Every other total takes
#' the same quadrature at each display value and accepts it when it converges
#' within its tolerances and exceeds the absolute tolerance (the integral of a
#' total concentrated away from zero can miss the band where the integrand is
#' positive and give zero); the display values it does not accept take the
#' structural route of the level (its total times a Beta share), built without
#' a numerical grid. A quadrature that does not converge is not repeated for the
#' rest of the level. Small second Beta shapes remain a numerical risk of the
#' quadrature. A display value whose density neither the quadrature nor the route
#' resolves (an \code{NA} height inside the support) is left out of the level and
#' reported by a warning of class
#' \code{BayesTools_prior_curve_unavailable} with the fields
#' \code{unresolved_values}, \code{structural_values} (the limits at support
#' ends without a structural classification, which are not warned about) and
#' \code{levels}.
#'
#' @importFrom stats density
#' @seealso [prior()]
#' @rdname density.prior
#' @export
density.prior <- function(x,
                          x_seq = NULL, x_range = NULL, x_range_quant = NULL, n_points = 1000,
                          n_samples = 10000, force_samples = FALSE, individual = FALSE,
                          transformation = NULL, transformation_arguments = NULL, transformation_settings = FALSE, truncate_end = TRUE, ...){

  # input check
  .check_prior(x, "x")
  if(is.prior.improper(x)) .bt_prior_improper_stop(x, "density()")
  check_real(x_seq, "x_seq", check_length = 0, allow_NULL = TRUE)
  check_real(x_range, "x_range", check_length = 2, allow_NULL = TRUE)
  if(!is.null(x_range) && x_range[1] > x_range[2])
    stop("The lower range limit must be lower than the upper range limit.")
  check_real(x_range_quant, "x_range_quant", lower = 0, upper = 0.5, allow_bound = FALSE, allow_NULL = TRUE)
  check_int(n_points, "n_points",  lower = 2)
  check_int(n_samples, "n_samples", lower = 1)
  check_bool(force_samples, "force_samples")
  check_bool(individual, "individual")
  .check_transformation_input(transformation, transformation_arguments, transformation_settings)
  check_bool(truncate_end, "truncate_end")
  if(is.prior.none(x) || (is.prior.mixture(x) && !is.prior.spike_and_slab(x))){
    .prior_stop_unsupported_method("density", x)
  }

  automatic_range <- .density.prior_automatic_range(list(x), x_range, x_seq, individual)

  ### setting the range
  # get plotting range if not specified
  if(is.null(x_range)){
    if(!is.null(x_seq)){
      x_range <- range(x_seq)
    }else{
      if(is_prior_phacking(x) || is_prior_bias(x)){
        .selection_prior_stop_unsupported_generic("density", x)
      }else if(!individual & (is.prior.PET(x) | is.prior.PEESE(x))){
        x_range <- c(0, 1)
      }else if(!individual & is.prior.weightfunction(x)){
        x_range <- c(0, 1)
      }else if(is.prior.spike_and_slab(x)){
        x_range <- range(c(range(.get_spike_and_slab_variable(x), if(is.null(x_range_quant)) .range.prior_quantile_default(.get_spike_and_slab_variable(x)) else x_range_quant), 0))
      }else if(is.prior.ordered(x)){
        x_range <- .prior_ordered_range(x, quantiles = x_range_quant)
      }else if(is.prior.discrete(x)){
        x_range <- c(x[["truncation"]][["lower"]], x[["truncation"]][["upper"]])
      }else{
        x_range <- range(x, if(is.null(x_range_quant)) .range.prior_quantile_default(x) else x_range_quant)
      }
    }
  }

  if(automatic_range){
    # automatic limits are source coordinates, regardless of the explicit-setting flag
    transformation_settings <- FALSE
    x_range <- .density.prior_automatic_source_range(x, x_range, x_range_quant,
                                                   transformation, transformation_arguments)
  }

  # get the x_seq for plotting
  if(is.null(x_seq)){
    if(automatic_range && !force_samples && identical(x[["distribution"]], "hyper_g")){
      x_seq <- .density.prior_hyper_g_grid(x, x_range, n_points)
    }else if(is.prior.discrete(x)){
      x_seq <- seq(x_range[1], x_range[2], by = 1)
    }else{
      x_seq <- seq(x_range[1], x_range[2], length.out = n_points)
    }
  }

  # Keep display limits distinct from the domain of the inverse transformation.
  transformed_x_range <- NULL
  # specify it on the transformed range if requested
  if(transformation_settings & !is.null(transformation)){
    transformed_x_range <- x_range
    x_seq <- suppressWarnings(.density.prior_transformation_inv_grid(
      x_seq,
      transformation,
      transformation_arguments
    ))
    x_seq <- x_seq[is.finite(x_seq)]
    if(length(x_seq) == 0L){
      stop(
        "The transformed plotting range does not contain values in the ",
        "transformation domain.",
        call. = FALSE
      )
    }
    x_range <- range(x_seq)
  }


  # use the corresponding density subfunction
  if(is.prior.weightfunction(x)){
    out <- .density.prior.weightfunction(x, x_seq, x_range, n_points, n_samples, force_samples, individual)
  }else if(is_prior_phacking(x) || is_prior_bias(x)){
    .selection_prior_stop_unsupported_generic("density", x)
  }else if(is.prior.PET(x) | is.prior.PEESE(x)){
    out <- .density.prior.PETPEESE(x, x_seq, x_range, n_points, n_samples, force_samples, individual, transformation, transformation_arguments, truncate_end)
  }else if(is.prior.spike_and_slab(x)){
    out <- .density.prior.spike_and_slab(x, x_seq, x_range, n_points, n_samples, force_samples, transformation, transformation_arguments, truncate_end)
  }else if(is.prior.point(x)){
    out <- .density.prior.point(x, x_seq, x_range, n_points, n_samples, force_samples, transformation, transformation_arguments)
  }else if(is.prior.ordered(x)){
    out <- .density.prior.ordered(x, x_seq, x_range, n_points, n_samples, force_samples, transformation, transformation_arguments, truncate_end)
  }else if(is.prior.orthonormal(x) | is.prior.meandif(x)){
    out <- .density.prior.orthonormal_or_meandif(x, x_seq, x_range, n_points, n_samples, force_samples, transformation, transformation_arguments, truncate_end)
  }else if(is.prior.simplex(x)){
    out <- .density.prior.simplex(x, x_seq, x_range, n_points, n_samples, force_samples, transformation, transformation_arguments, truncate_end)
  }else if(is.prior.simple(x)){
    out <- .density.prior.simple(x, x_seq, x_range, n_points, n_samples, force_samples, transformation, transformation_arguments, truncate_end)
  }else{
    .prior_stop_unsupported_method("density", x)
  }

  if(!is.null(transformation)){
    attr(out, "transformation") <- transformation
  }
  if(!is.null(transformed_x_range)){
    attr(out, "x_range") <- transformed_x_range
    if(!inherits(out, "density")){
      for(i in seq_along(out)){
        if(inherits(out[[i]], "density")){
          attr(out[[i]], "x_range") <- transformed_x_range
        }
      }
    }
  }
  if(automatic_range && !is.null(transformation)){
    out <- .density.prior_automatic_bounds(out)
  }

  return(out)
}

# The heavy right tail of hyper-g can leave most of the displayed mass
# in the first linear interval. Resolve the peak at the natural scale 1/n.
.density.prior_hyper_g_grid <- function(prior, limits, n_points){

  check_int(n_points, "n_points", lower = 2)
  n <- prior$parameters$n
  bounds <- log1p(n * limits)
  if(any(!is.finite(bounds))) .density.prior_range_unavailable_stop()
  grid <- expm1(seq(bounds[1], bounds[2], length.out = n_points)) / n
  grid[c(1L, n_points)] <- limits
  grid
}

# A display range is automatic when neither coordinates (x_range, x_seq) nor a
# specialized axis fix it: the standard-error axis of a nonindividual PET/PEESE
# and the p-value axis of a weightfunction keep their own meaning. 'priors' is the
# list of priors the display range belongs to (list(x) for a single prior). The
# prior plots and density() share this decision.
.density.prior_automatic_range <- function(priors, x_range, x_seq, individual){

  if(!is.null(x_range) || !is.null(x_seq)){
    return(FALSE)
  }
  specialized <- !individual && any(vapply(priors, function(prior){
    is.prior.PET(prior) || is.prior.PEESE(prior) || is.prior.weightfunction(prior)
  }, logical(1)))

  !specialized
}

# Automatic display ranges retain their source grid. Only an infinite image
# of a display endpoint calls for the existing marginal tail convention.
.density.prior_automatic_source_range <- function(priors, x_range, x_range_quant,
                                                  transformation, transformation_arguments){

  if(is.null(transformation)){
    return(x_range)
  }
  if(is.prior(priors)) priors <- list(priors)
  priors <- .plot_prior_list_bernoulli_atoms(.simplify_prior_list(priors))
  if(any(vapply(priors, function(prior) is.prior.weightfunction(prior) || is.prior.ordered(prior), logical(1)))){
    return(x_range)
  }

  # An atom's original image is authoritative, even outside the display window.
  for(prior in priors){
    if(is.prior.point(prior)){
      .density.prior_transformation_checked_x(prior$parameters[["location"]],
                                               transformation, transformation_arguments)
    }
  }

  images <- .density.prior_transformation_x(x_range, transformation, transformation_arguments)
  if(anyNA(images) || !any(is.infinite(images))){
    return(x_range)
  }
  for(side in which(is.infinite(images))){
    endpoints <- vapply(priors, function(prior){
      alpha <- if(is.null(x_range_quant)) .range.prior_quantile_default(prior) else x_range_quant
      endpoint <- mquant(prior, if(side == 1L) alpha else 1 - alpha)
      if(length(endpoint) == 0L || any(!is.finite(endpoint))){
        .density.prior_range_unavailable_stop()
      }
      if(side == 1L) min(endpoint) else max(endpoint)
    }, numeric(1))
    x_range[side] <- if(side == 1L) min(endpoints) else max(endpoints)
  }
  images <- .density.prior_transformation_x(x_range, transformation, transformation_arguments)
  if(any(!is.finite(x_range)) || x_range[1L] > x_range[2L] || any(!is.finite(images))){
    .density.prior_range_unavailable_stop()
  }
  x_range
}

# The automatic display range of a transformed prior needs finite images of its
# marginal-quantile endpoints. Callers that can draw without the prior
# (plot_posterior()) branch on the subclass; explicit limits avoid the refusal.
.density.prior_range_unavailable_stop <- function(){

  stop(errorCondition(
    paste0(
      "The automatic display range of the transformed prior is unavailable because the ",
      "marginal-quantile endpoint(s) of the prior have no finite transformed image. ",
      "Supply explicit display limits: 'xlim' in the plotting functions, 'x_range' or ",
      "'x_seq' in 'density()'."
    ),
    class = c("BayesTools_prior_range_unavailable", "BayesTools_transformation_domain",
              "BayesTools_transformation"),
    call  = NULL
  ))
}

# Sort display metadata only: decreasing curves keep their paired source order.
.density.prior_automatic_bounds <- function(out){

  bounds <- attr(out, "x_range", exact = TRUE)
  if(!is.null(bounds)) attr(out, "x_range") <- sort(bounds)
  if(!inherits(out, "density") || inherits(out, "density.prior.spike_and_slab")){
    for(i in seq_along(out)){
      if(inherits(out[[i]], "density") || is.list(out[[i]])){
        out[[i]] <- .density.prior_automatic_bounds(out[[i]])
      }
    }
  }
  out
}

.density.prior.simple                 <- function(x, x_seq, x_range, n_points, n_samples, force_samples, transformation, transformation_arguments, truncate_end){

  boundary_reflection <- FALSE

  # get the samples to estimate density / obtain the density directly
  if(force_samples){
    x_sam <- .prior_numerical_finite(rng(x, n_samples), x$distribution)
    if(is.prior.discrete(x)){
      x_seq <- unique(round(x_seq))
      x_den <- vapply(x_seq, function(x_i) mean(x_sam == x_i), numeric(1))
    }else{
      x_density <- .density_kde_boundary(
        x      = x_sam,
        n      = n_points,
        from   = x_range[1],
        to     = x_range[2],
        bounds = c(x$truncation[["lower"]], x$truncation[["upper"]])
      )
      x_seq               <- x_density$x
      x_den               <- x_density$y
      boundary_reflection <- isTRUE(attr(x_density, "boundary_reflection"))
    }
  }else{

    if(is.prior.discrete(x)){
      x_seq <- unique(round(x_seq))
    }

    x_den <- mpdf(x, x_seq)
    x_sam <- NULL
  }


  # set the endpoints to zero if they correspond to truncation
  if(truncate_end){
    if(isTRUE(all.equal(x$truncation[["lower"]], x_seq[1])) | x$truncation[["lower"]] >= x_seq[1]){
      x_den <- c(0, x_den)
      x_seq <- c(x_seq[1], x_seq)
    }
    if(isTRUE(all.equal(x$truncation[["upper"]], x_seq[length(x_seq)])) | x$truncation[["upper"]] <= x_seq[length(x_seq)]){
      x_den <- c(x_den, 0)
      x_seq <- c(x_seq, x_seq[length(x_seq)])
    }
  }



  # transform the output, if requested
  source_indices <- seq_along(x_seq)
  if(!is.null(transformation)){
    if(is.prior.discrete(x)){
      # probability masses, not densities: the support points move, the masses stay
      transformed <- .density.prior_transformation_masses(x_seq, x_den, transformation, transformation_arguments)
      x_seq   <- transformed$x
      x_den   <- transformed$y
      source_indices <- source_indices[transformed$source_indices]
    }else{
      transformed <- .density.prior_transformation_grid(x_seq, x_den, transformation, transformation_arguments)
      x_seq   <- transformed$x[!transformed$drop]
      x_den   <- transformed$y[!transformed$drop]
      source_indices <- source_indices[!transformed$drop]
    }
    x_range <- .density.prior_transformation_x(x_range, transformation, transformation_arguments)
    if(!is.null(x_sam)){
      x_sam <- .density.prior_transformation_x(x_sam,   transformation, transformation_arguments)
    }
  }


  # create the output object
  out <- list(
    call    = call("density", print(x, silent = TRUE)),
    bw      = NULL,
    n       = n_points,
    x       = x_seq,
    y       = x_den,
    samples = x_sam
  )


  class(out) <- c("density", "density.prior", "density.prior.simple")
  attr(out, "x_range") <- x_range
  attr(out, "source_indices") <- source_indices
  attr(out, "y_range") <- c(0, max(x_den))
  if(boundary_reflection){
    attr(out, "boundary_reflection") <- TRUE
  }

  return(out)
}

.density.prior.ordered                <- function(x, x_seq, x_range, n_points, n_samples, force_samples, transformation, transformation_arguments, truncate_end){

  mixed <- .density.prior.ordered_mixed(
    x = x,
    x_seq = x_seq,
    x_range = x_range,
    n_points = n_points,
    n_samples = n_samples,
    force_samples = force_samples,
    transformation = transformation,
    transformation_arguments = transformation_arguments
  )
  if(!is.null(mixed)){
    return(mixed)
  }

  if(!force_samples && is.null(transformation)){
    direct <- .density.prior.ordered_direct(x, x_seq, n_points, transformation, transformation_arguments, truncate_end)
    if(!is.null(direct)){
      return(direct)
    }
  }

  samples <- rng(x, n_samples, transform_factor_samples = TRUE)
  if(!is.matrix(samples)){
    samples <- matrix(samples, ncol = 1L)
  }
  level_bounds <- .density.prior.ordered_level_bounds(x, ncol(samples))

  out <- vector("list", ncol(samples))
  names(out) <- colnames(samples)

  for(i in seq_len(ncol(samples))){
    component_samples <- samples[, i]

    if(all(component_samples == component_samples[1])){
      out[[i]] <- .density.prior.point(
        prior("point", list(location = component_samples[1])),
        x_seq,
        x_range,
        n_points,
        n_samples,
        force_samples = TRUE,
        transformation,
        transformation_arguments
      )
    }else{
      x_density <- .density_kde_boundary(
        x      = component_samples,
        n      = n_points,
        from   = x_range[1],
        to     = x_range[2],
        bounds = level_bounds[[i]]
      )
      x_values <- x_density$x
      y_values <- x_density$y

      if(!is.null(transformation)){
        transformed       <- .density.prior_transformation_grid(x_values, y_values, transformation, transformation_arguments)
        x_values          <- transformed$x[!transformed$drop]
        y_values          <- transformed$y[!transformed$drop]
        component_samples <- .density.prior_transformation_x(component_samples, transformation, transformation_arguments)
      }

      out[[i]] <- list(
        call    = call("density", print(x, silent = TRUE)),
        bw      = x_density$bw,
        n       = n_points,
        x       = x_values,
        y       = y_values,
        samples = component_samples
      )
      class(out[[i]]) <- c("density", "density.prior", "density.prior.simple")
      attr(out[[i]], "x_range") <- range(x_values)
      attr(out[[i]], "y_range") <- range(y_values)
      if(isTRUE(attr(x_density, "boundary_reflection"))){
        attr(out[[i]], "boundary_reflection") <- TRUE
      }
    }

    if(inherits(out[[i]], "density.prior.point")){
      attr(out[[i]], "x_range") <- range(c(attr(out[[i]], "x_range"), out[[i]]$x), na.rm = TRUE)
    }
    class(out[[i]]) <- c("density.prior.ordered_component", class(out[[i]]))
    attr(out[[i]], "component") <- i
    attr(out[[i]], "component_name") <- names(out)[i]
  }

  attr(out, "x_range")        <- range(unlist(lapply(out, attr, which = "x_range")), na.rm = TRUE)
  attr(out, "y_range")        <- range(unlist(lapply(out, attr, which = "y_range", exact = TRUE)), na.rm = TRUE)
  attr(out, "parameter_name") <- names(out)
  class(out) <- c("density.prior.ordered", "list")

  out
}

.density.prior.ordered_level_bounds <- function(x, n_levels){

  # Exact support of each ordered level (total times its allocation share),
  # used as KDE reflection bounds; c(-Inf, Inf) when it is not known exactly.
  unbounded <- rep(list(c(-Inf, Inf)), n_levels)
  bounds <- tryCatch({
    x <- .prior_ordered_default_bound(x)
    total_hull <- .prior_linear_group_support_hull(list(
      prior = x$total, weights = c(.ordered_total = 1)
    ))
    design <- .factor_term_design_from_metadata(x)$design
    if(is.null(total_hull) || nrow(design) != n_levels){
      unbounded
    }else{
      lapply(seq_len(nrow(design)), function(i){
        # a level without an allocation share has no known exact support
        tryCatch({
          share <- .prior_ordered_linear_share(
            ordered_prior = x,
            weights       = design[i, ],
            indices       = seq_len(ncol(design))
          )
          # A scaled Beta share lies in [0, scale].
          shares <- if(identical(share$type, "point")) share$scale else c(0, share$scale)
          # A zero share gives an exact zero level whatever the total.
          products <- as.vector(outer(total_hull, shares, function(total, share){
            ifelse(share == 0, 0, total * share)
          }))
          range(products)
        }, error = function(e) c(-Inf, Inf))
      })
    }
  }, error = function(e) unbounded)

  bounds
}

# Whether an ordered total has atoms by its structure: a point (or none)
# prior, a discrete prior, a spike-and-slab prior (its spike), or a mixture
# with such a component, recursively. A continuous total has none, whatever
# its parameters.
.density.prior_ordered_total_has_atoms <- function(total){

  if(is.prior.point(total) || is.prior.none(total) || is.prior.discrete(total) ||
     is.prior.spike_and_slab(total)){
    return(TRUE)
  }

  is.prior.mixture(total) &&
    any(vapply(total, .density.prior_ordered_total_has_atoms, logical(1)))
}

.density.prior.ordered_mixed <- function(x, x_seq, x_range, n_points,
                                         n_samples, force_samples,
                                         transformation,
                                         transformation_arguments){

  x <- .prior_ordered_default_bound(x)
  # whether the total has atoms follows from its structure: a continuous total
  # has no mixed measure, and no numerical distribution of it is built to find out
  if(!.density.prior_ordered_total_has_atoms(x$total)){
    return(NULL)
  }
  target_dx <- diff(range(x_seq)) / max(1, length(x_seq) - 1L)
  if(!is.finite(target_dx) || target_dx <= 0){
    target_dx <- NA_real_
  }
  # the total at its own resolution (its default grid), not at the display
  # spacing: the cost of the display spacing grows like 1 / dx
  # (only its atoms and the presence of a continuous part are read: the
  # unrefined grid of its range is enough)
  total <- .prior_ordered_total_linear_distribution(
    total = x$total,
    dx = NA_real_,
    n_grid = n_points,
    tail_prob = .prior_linear_density_tail_prob(),
    refine = FALSE
  )
  if(is.null(total) || is.null(total$points) || nrow(total$points) == 0L){
    return(NULL)
  }
  if(is.null(total$density)){
    literal_points <- function(prior){
      if(is.prior.point(prior)){
        return(!.is_prior_expression(prior) && is.numeric(prior$parameters$location))
      }
      is.prior.mixture(prior) && all(vapply(prior, literal_points, logical(1)))
    }
    if(!literal_points(x$total)) return(NULL)
  }

  metadata <- .prior_ordered_metadata(x)
  design_info <- .factor_term_design_from_metadata(x)
  component_names <- .bt_label(
    .bt_label_factor_level_parts(
      metadata$parameter_name, x,
      transformation = .transformed_factor_relation("mixed_posteriors.ordered_transformed")
    ),
    style = "selector"
  )
  weights <- design_info$design
  colnames(weights) <- .JAGS_prior_factor_names(metadata$parameter_name, x)

  # Each row of the design is one level cell, which touches one slice of the
  # term. A total of point masses only keeps the sampled display for a level
  # whose measure has no route (its refusal is the formula-measure condition);
  # with a continuous total the refusal is raised.
  if(is.null(total$density)){
    available <- vapply(seq_len(nrow(weights)), function(i){
      share <- tryCatch(
        .prior_ordered_linear_share(x, weights[i, ], seq_len(ncol(weights))),
        BayesTools_formula_measure_unavailable = function(condition) NULL
      )
      !is.null(share)
    }, logical(1))
    if(!all(available)) return(NULL)
  }

  samples <- NULL
  if(force_samples){
    samples <- rng(x, n_samples, transform_factor_samples = TRUE)
    if(!is.matrix(samples)){
      samples <- matrix(samples, ncol = 1L)
    }
  }

  densities <- vector("list", nrow(weights))
  names(densities) <- component_names
  unresolved <- list()
  retained <- logical()
  for(i in seq_len(nrow(weights))){
    # A level with a structural route (e.g. a spike-and-slab total times a
    # Beta allocation share) is evaluated on that route at the display
    # values; only a level without one uses its numerical grid.
    dist <- .density.prior.ordered_route_mixed(
      ordered_prior            = x,
      parameter                = metadata$parameter_name,
      weights                  = weights[i, ],
      x_seq                    = x_seq,
      n_points                 = n_points,
      transformation           = transformation,
      transformation_arguments = transformation_arguments
    )
    if(is.null(dist)){
      dist <- .prior_ordered_linear_distribution(
        ordered_prior = x,
        weights = weights[i, ],
        indices = seq_len(ncol(weights)),
        dx = target_dx,
        n_grid = n_points,
        tail_prob = .prior_linear_density_tail_prob()
      )
      component_grid <- x_seq
      if(!is.null(transformation)){
        dist <- .prior_linear_density_transform(
          dist,
          transformation,
          transformation_arguments,
          n_grid = n_points
        )
        component_grid <- sort(unique(.density.prior_transformation_x(
          x_seq, transformation, transformation_arguments
        )))
      }
      # Transform the full distribution before clipping it to a display grid.
      dist <- .density.prior.ordered_regrid_mixed(dist, component_grid)
    }
    component_samples <- if(is.null(samples)){
      NULL
    }else{
      values <- samples[, i]
      if(!is.null(transformation)){
        values <- .density.prior_transformation_x(
          values,
          transformation,
          transformation_arguments
        )
      }
      values
    }
    unresolved[[component_names[[i]]]] <- attr(dist, "ordered_unresolved", exact = TRUE)
    retained[[component_names[[i]]]] <- !is.null(dist$density) && length(dist$density$x) > 0L
    densities[[i]] <- .density.prior.ordered_mixed_component(
      dist = dist,
      prior = x,
      n_points = n_points,
      samples = component_samples,
      component = i,
      component_name = component_names[[i]],
      x_range = x_range,
      transformation = transformation,
      transformation_arguments = transformation_arguments
    )
  }
  .density.prior.ordered_warn_unresolved(unresolved, retained)

  attr(densities, "x_range") <- range(unlist(lapply(
    densities,
    attr,
    which = "x_range"
  )), na.rm = TRUE)
  attr(densities, "y_range") <- range(unlist(lapply(
    densities,
    attr,
    which = "y_range",
    exact = TRUE
  )), na.rm = TRUE)
  attr(densities, "parameter_name") <- names(densities)
  attr(densities, "method") <- "analytic_mixed_measure"
  attr(densities, "measure_schema_version") <- 1L
  class(densities) <- c("density.prior.ordered", "list")
  densities
}

# The mixed measure of one ordered level from its structural route: the
# level's linear density (atoms and continuous mass) with its continuous part
# evaluated exactly at the display values 'x_seq' (and transformed with its
# Jacobian). NULL when the level has no continuous part or no structural
# route.
.density.prior.ordered_route_mixed <- function(ordered_prior, parameter, weights,
                                              x_seq, n_points,
                                              transformation = NULL,
                                              transformation_arguments = NULL,
                                              keep_infinite = FALSE){

  weights <- weights[weights != 0]
  if(length(weights) == 0L){
    return(NULL)
  }
  dist <- .prior_linear_combination_density(
    prior_list = stats::setNames(list(ordered_prior), parameter),
    weights    = weights,
    n_grid     = n_points,
    tail_prob  = .prior_linear_density_tail_prob()
  )
  if(is.null(dist$density) || dist$density$mass <= 0){
    return(NULL)
  }
  route <- .prior_density_route_from_adaptive(
    attr(dist, "adaptive_evaluation", exact = TRUE)
  )
  if(is.null(route$type) || identical(route$type, "unknown") ||
     .prior_density_route_has_leaf(route, "unknown")){
    return(NULL)
  }

  # a constant map turns the whole measure of the level, atoms and continuous
  # part, into one atom (as the numerical grid route does)
  location <- .prior_linear_density_constant_location(transformation, transformation_arguments)
  if(!is.null(location)){
    return(.prior_linear_density_point(location))
  }

  x <- x_seq
  y <- .prior_density_route_density(route, x)
  unresolved <- is.na(y)
  if(!is.null(transformation)){
    x <- .density.prior_transformation_x(x_seq, transformation, transformation_arguments)
    y <- .density.prior_transformation_y(x, y, transformation, transformation_arguments)
    if(nrow(dist$points) > 0L){
      dist$points$x <- .density.prior_transformation_checked_x(
        dist$points$x, transformation, transformation_arguments
      )
    }
  }
  # a genuine infinite height (a singular support boundary) is kept on request
  keep <- is.finite(x) & (is.finite(y) | (keep_infinite & !is.na(y) & y == Inf))
  # a display value whose height the route does not resolve (NA) leaves the
  # curve and is reported by the caller, never dropped silently
  unresolved <- .density.prior.ordered_unresolved_values(route, x_seq[unresolved & is.finite(x)])
  x <- x[keep]
  y <- y[keep]
  display_order <- order(x)
  x <- x[display_order]
  y <- y[display_order] / dist$density$mass

  dist$density$x <- x
  dist$density$y <- y
  dist$n_grid <- length(x)
  finite <- is.finite(y)
  attr(dist, "ordered_grid_diagnostics") <- list(
    captured_continuous_shape_integral = .density.prior.ordered_curve_integral(x[finite], y[finite]),
    route = route$type
  )
  attr(dist, "ordered_unresolved") <- unresolved
  dist
}

# The display values 'values' (on the source scale) at which the structural
# height of a level is unresolved (NA). A value whose ordinate has no
# structural classification (the density limit at a support end) is kept apart
# from the numerical evaluations that were unresolved, as
# .prior_linear_density_to_plot_data() does; only the latter are warned about.
# Without a route no value can be classified.
.density.prior.ordered_unresolved_values <- function(route, values){

  values <- unique(values[is.finite(values)])
  structural <- if(length(values) == 0L || is.null(route)){
    logical(length(values))
  }else{
    vapply(values, function(value){
      identical(
        tryCatch(.prior_density_route_ordinate(route, value)$behavior,
                 error = function(e) NA_character_),
        "unknown"
      )
    }, logical(1))
  }
  list(unresolved = values[!structural], structural = values[structural])
}

# Warning of the display values that the structural route of an ordered level
# could not resolve ('unresolved': the lists of
# .density.prior.ordered_unresolved_values() of the levels, named by level;
# 'retained': whether each level keeps any continuous value). The values are
# not returned.
.density.prior.ordered_warn_unresolved <- function(unresolved, retained){

  unresolved <- Filter(function(level) length(level$unresolved) > 0L, unresolved)
  if(length(unresolved) == 0L){
    return(invisible(NULL))
  }
  values <- unique(unlist(lapply(unresolved, function(level) level$unresolved), use.names = FALSE))
  structural <- unique(unlist(lapply(unresolved, function(level) level$structural), use.names = FALSE))
  levels <- names(unresolved)
  partial <- any(retained[levels])
  warning(structure(
    class = c("BayesTools_prior_curve_unavailable", "BayesTools_plot_condition",
              "warning", "condition"),
    list(
      message = paste0(
        "The ordered prior density curve is ",
        if(partial) "partially unavailable" else "unavailable",
        ": the density of ", paste0("'", levels, "'", collapse = ", "),
        " is unresolved at ", length(values), " display value",
        if(length(values) == 1L) "" else "s", " on the source scale (",
        paste(format(utils::head(values, 3L), digits = 4), collapse = ", "),
        if(length(values) > 3L) ", ..." else "", ") and ",
        if(length(values) == 1L) "this value is" else "these values are",
        " not returned. Supply an 'x_seq' of values at which the density is resolved."
      ),
      call = NULL,
      unresolved_values = values,
      structural_values = if(length(structural) > 0L) structural,
      levels = levels
    )
  ))
}

.density.prior.ordered_regrid_mixed <- function(dist, x_seq){

  if(is.null(dist$density) || dist$density$mass <= 0){
    return(dist)
  }
  y <- stats::approx(
    dist$density$x,
    dist$density$y,
    xout = x_seq,
    yleft = 0,
    yright = 0
  )$y
  area <- .density.prior.ordered_curve_integral(x_seq, y)
  if(!is.finite(area) || area < 0){
    stop(
      "The continuous part of an ordered mixed-measure prior has invalid ",
      "numerical mass on the requested density grid.",
      call. = FALSE
    )
  }
  dist$density$x <- x_seq
  dist$density$y <- y
  dist$n_grid <- length(x_seq)
  attr(dist, "ordered_grid_diagnostics") <- list(
    captured_continuous_shape_integral = area
  )
  dist
}

.density.prior.ordered_curve_integral <- function(x, y){

  if(length(x) < 2L || length(y) != length(x)){
    return(0)
  }
  sum(diff(x) * (head(y, -1L) + tail(y, -1L)) / 2)
}

.density.prior.ordered_mixed_component <- function(
    dist, prior, n_points, samples, component, component_name,
    x_range, transformation, transformation_arguments){

  atoms <- data.frame(location = numeric(), mass = numeric())
  if(!is.null(dist$points) && nrow(dist$points) > 0L){
    atoms <- data.frame(
      location = dist$points$x,
      mass = dist$points$p
    )
  }
  continuous <- NULL
  x_values <- numeric()
  y_values <- numeric()
  if(!is.null(dist$density) && dist$density$mass > 0){
    y_values <- dist$density$y * dist$density$mass
    continuous <- data.frame(
      x = dist$density$x,
      density = y_values
    )
    attr(continuous, "mass") <- dist$density$mass
    x_values <- continuous$x
  }
  if(length(x_values) == 0L){
    x_values <- atoms$location
    y_values <- atoms$mass
  }

  atom_mass <- sum(atoms$mass)
  continuous_mass <- if(is.null(continuous)) 0 else attr(continuous, "mass")
  continuous_integral <- if(is.null(continuous)){
    0
  }else{
    .density.prior.ordered_curve_integral(
      continuous$x,
      continuous$density
    )
  }
  mass_bound <- 128 * .Machine$double.eps
  if(abs(atom_mass + continuous_mass - 1) > mass_bound){
    stop(
      "The ordered mixed-measure density did not preserve unit probability ",
      "mass.",
      call. = FALSE
    )
  }

  transformed_range <- x_range
  if(!is.null(transformation)){
    transformed_range <- .density.prior_transformation_x(
      transformed_range,
      transformation,
      transformation_arguments
    )
  }
  component_range <- range(c(
    transformed_range,
    atoms$location,
    if(is.null(continuous)) numeric() else continuous$x
  ), na.rm = TRUE)
  y_max <- max(c(0, atoms$mass, y_values), na.rm = TRUE)
  out <- list(
    call = call("density", print(prior, silent = TRUE)),
    bw = NULL,
    n = n_points,
    x = x_values,
    y = y_values,
    samples = samples,
    atoms = atoms,
    continuous = continuous,
    diagnostics = list(
      method = "analytic_components",
      atom_mass = atom_mass,
      continuous_mass = continuous_mass,
      continuous_integral = continuous_integral,
      grid = attr(dist, "ordered_grid_diagnostics", exact = TRUE),
      numerical = attr(dist, "numerical_diagnostics", exact = TRUE),
      ordered_measure = attr(dist, "ordered_measure", exact = TRUE)
    ),
    transformation = list(
      name = transformation,
      arguments = transformation_arguments
    )
  )
  component_class <- if(is.null(continuous)){
    "density.prior.point"
  }else{
    "density.prior.simple"
  }
  class(out) <- c(
    "density.prior.ordered_component",
    "density.prior.mixed_measure",
    "density",
    "density.prior",
    component_class
  )
  attr(out, "x_range") <- component_range
  attr(out, "y_range") <- c(0, y_max)
  attr(out, "component") <- component
  attr(out, "component_name") <- component_name
  attr(out, "measure_schema_version") <- 1L
  out
}

.density.prior.ordered_direct         <- function(x, x_seq, n_points, transformation, transformation_arguments, truncate_end){

  x <- .prior_ordered_default_bound(x)
  metadata <- .prior_ordered_metadata(x)

  if(length(metadata$ordered_terms) != 1L || metadata$theta_dim != 1L ||
     length(metadata$allocations) != 1L || !is.prior.simple(x$total) ||
     is.prior.discrete(x$total) || is.prior.point(x$total)){
    return(NULL)
  }

  record <- metadata$allocations[[1]]
  if(!record$spec$type %in% c("fixed", "dirichlet")){
    return(NULL)
  }

  component_names <- .bt_label(
    .bt_label_factor_level_parts(
      metadata$parameter_name, x,
      transformation = .transformed_factor_relation("mixed_posteriors.ordered_transformed")
    ),
    style = "selector"
  )

  densities <- vector("list", length(component_names))
  names(densities) <- component_names

  if(identical(record$spec$type, "fixed")){
    cumulative <- if(identical(x$contrast, "cumulative")){
      c(0, cumsum(record$spec$weights))
    }else{
      cumsum(record$spec$weights)
    }
    for(i in seq_along(cumulative)){
      densities[[i]] <- .density.prior.ordered_scaled_total(
        total = x$total,
        scale = cumulative[[i]],
        x_seq = x_seq,
        n_points = n_points
      )
    }
  }else{
    alpha <- record$spec$alpha
    D <- length(alpha)
    # the logit quadrature of the share product is the display route of every
    # fractional level; a total other than the certified centered Normal can
    # leave display values open (the quadrature does not resolve them, or
    # misses a total concentrated away from zero), which take the structural
    # route of the level
    route_levels <- !.density.prior.ordered_centered_normal_total(x$total)
    if(route_levels){
      design <- .factor_term_design_from_metadata(x)$design
      colnames(design) <- .JAGS_prior_factor_names(metadata$parameter_name, x)
    }
    for(i in seq_along(densities)){
      m <- if(identical(x$contrast, "cumulative")) i - 1L else i
      if(m == 0L){
        densities[[i]] <- .density.prior.point(prior("point", list(location = 0)), x_seq, range(x_seq), n_points, n_samples = 1L, force_samples = FALSE, transformation = NULL, transformation_arguments = NULL)
      }else if(m == D){
        densities[[i]] <- .density.prior.simple(x$total, x_seq, range(x_seq), n_points, n_samples = 1L, force_samples = FALSE, transformation = NULL, transformation_arguments = NULL, truncate_end = truncate_end)
      }else{
        level <- .density.prior.ordered_dirichlet_product(
          total = x$total,
          alpha1 = sum(alpha[seq_len(m)]),
          alpha2 = sum(alpha[(m + 1L):D]),
          x_seq = x_seq,
          n_points = n_points
        )
        if(route_levels){
          level <- .density.prior.ordered_route_level(
            level, x, metadata$parameter_name, design[i, ], x_seq, n_points
          )
        }
        densities[[i]] <- level
      }
    }
  }

  .density.prior.ordered_warn_unresolved(
    Filter(Negate(is.null), lapply(densities, attr, which = "unresolved", exact = TRUE)),
    vapply(densities, function(level) length(level$x) > 0L, logical(1))
  )

  for(i in seq_along(densities)){
    if(inherits(densities[[i]], "density.prior.point")){
      attr(densities[[i]], "x_range") <- range(c(attr(densities[[i]], "x_range"), densities[[i]]$x), na.rm = TRUE)
    }
    attr(densities[[i]], "component") <- i
    attr(densities[[i]], "component_name") <- names(densities)[i]
    class(densities[[i]]) <- unique(c("density.prior.ordered_component", class(densities[[i]])))
  }

  attr(densities, "x_range")        <- range(unlist(lapply(densities, attr, which = "x_range")), na.rm = TRUE)
  attr(densities, "y_range")        <- range(unlist(lapply(densities, attr, which = "y_range", exact = TRUE)), na.rm = TRUE)
  attr(densities, "parameter_name") <- names(densities)
  attr(densities, "method")         <- "direct"
  class(densities) <- c("density.prior.ordered", "list")

  densities
}

.density.prior.ordered_scaled_total   <- function(total, scale, x_seq, n_points){

  if(scale == 0){
    return(.density.prior.point(
      prior("point", list(location = 0)),
      x_seq,
      range(x_seq),
      n_points,
      n_samples = 1L,
      force_samples = FALSE,
      transformation = NULL,
      transformation_arguments = NULL
    ))
  }

  y <- pdf(total, x_seq / scale) / abs(scale)
  out <- list(
    call    = call("density", print(total, silent = TRUE)),
    bw      = NULL,
    n       = n_points,
    x       = x_seq,
    y       = y,
    samples = NULL
  )
  class(out) <- c("density", "density.prior", "density.prior.simple")
  attr(out, "x_range") <- range(x_seq)
  attr(out, "y_range") <- c(0, max(y, na.rm = TRUE))
  out
}

# The untruncated centered Normal total, the one family whose logit quadrature
# of the Dirichlet-share product is certified (its integrand is concentrated
# around the shares where the total is supported).
.density.prior.ordered_centered_normal_total <- function(total){

  is.prior.simple(total) &&
    identical(total$distribution, "normal") &&
    .prior_density_ordinate_parameters_numeric(total) &&
    identical(unname(c(total$truncation$lower, total$truncation$upper)), c(-Inf, Inf)) &&
    length(total$parameters$mean) == 1L && total$parameters$mean == 0 &&
    length(total$parameters$sd) == 1L &&
    is.finite(total$parameters$sd) && total$parameters$sd > 0
}

# The display values of a continuous level of an ordered prior (its total times
# a Dirichlet share) that its quadrature left open (NA heights), evaluated on
# the structural route of the level as .density.prior.ordered_route_mixed()
# does for levels with atoms. The route is built from the share's terms
# (.prior_density_route_ordered_terms()) without a numerical grid. A level
# without a structural route keeps its open values unresolved. The unresolved
# values leave the curve; a genuine infinite height at a singular boundary
# stays.
.density.prior.ordered_route_level <- function(level, ordered_prior, parameter, weights, x_seq, n_points){

  open <- which(is.na(level$y))
  route <- NULL
  if(length(open) > 0L){
    route <- .prior_density_route_linear(
      stats::setNames(list(ordered_prior), parameter),
      weights[weights != 0],
      NULL,
      n_points
    )
    if(!identical(route$type, "unknown") && !.prior_density_route_has_leaf(route, "unknown")){
      level$y[open] <- .prior_density_route_density(route, x_seq[open])
      attr(level, "route") <- route$type
    }else{
      route <- NULL
    }
  }
  missing_values <- is.na(level$y)
  if(any(missing_values)){
    attr(level, "unresolved") <- .density.prior.ordered_unresolved_values(route, level$x[missing_values])
  }
  level$x <- level$x[!missing_values]
  level$y <- level$y[!missing_values]
  attr(level, "y_range") <- c(0, max(c(0, level$y)))
  level
}

# The logit quadrature of the Dirichlet-share product at the display values. The
# certified centered Normal total stops at a value the quadrature does not
# resolve (no partial curve). Every other total returns NA at such a value,
# which the caller evaluates on the structural route: a value is resolved when
# the quadrature converges within its tolerances and exceeds the absolute
# tolerance, because the integral over logit(c) of a total concentrated away
# from zero can miss the band where the integrand is positive and report zero
# (or a value below the tolerance) with an accepted error estimate. A
# quadrature that fails to converge at a display value is not tried again for
# the rest of the level (each failure spends the whole subdivision budget, and
# a share and total pair that exhausts it at one value does so along the curve).
.density.prior.ordered_dirichlet_product <- function(total, alpha1, alpha2, x_seq, n_points){

  rel_tol <- 1e-7
  abs_tol <- 1e-10
  quadrature <- vector("list", length(x_seq))
  centered_normal <- .density.prior.ordered_centered_normal_total(total)
  abandoned <- FALSE
  y <- vapply(seq_along(x_seq), function(i){
    x_value <- x_seq[i]
    density_at_zero <- if(x_value == 0) pdf(total, 0) else NA_real_

    if(x_value == 0 && is.infinite(density_at_zero) && density_at_zero > 0){
      # f(0) = integral of f_total(0) f_c(c) / c dc diverges with f_total(0).
      quadrature[[i]] <<- list(
        value = Inf,
        abs.error = 0,
        message = "analytic singular boundary"
      )
      return(Inf)
    }
    if(x_value == 0 && is.finite(density_at_zero) && density_at_zero > 0){
      if(alpha1 <= 1){
        quadrature[[i]] <<- list(
          value = Inf,
          abs.error = 0,
          message = "analytic singular boundary"
        )
        return(Inf)
      }
      value <- density_at_zero * (alpha1 + alpha2 - 1) / (alpha1 - 1)
      quadrature[[i]] <<- list(
        value = value,
        abs.error = 0,
        message = "analytic boundary"
      )
      return(value)
    }

    if(abandoned){
      quadrature[[i]] <<- list(
        value = NA_real_,
        abs.error = NA_real_,
        message = "not attempted after a quadrature that did not converge"
      )
      return(NA_real_)
    }

    integration <- tryCatch(
      stats::integrate(
        function(logit_c){
          if(centered_normal){
            c_value <- stats::plogis(logit_c)
            out <- numeric(length(c_value))
            interior <- c_value > 0
            if(any(interior)){
              log_integrand <- lpdf(total, x_value / c_value[interior]) +
                (alpha1 - 1) * stats::plogis(logit_c[interior], log.p = TRUE) +
                alpha2 * stats::plogis(logit_c[interior], lower.tail = FALSE, log.p = TRUE) -
                lbeta(alpha1, alpha2)
              out[interior] <- exp(log_integrand)
            }
            return(out)
          }
          c_value <- stats::plogis(logit_c)
          out <- numeric(length(c_value))
          interior <- c_value > 0 & c_value < 1
          if(any(interior)){
            log_integrand <- lpdf(total, x_value / c_value[interior]) +
              stats::dbeta(
                c_value[interior],
                shape1 = alpha1,
                shape2 = alpha2,
                log = TRUE
              ) +
              log1p(-c_value[interior])
            out[interior] <- exp(log_integrand)
          }
          out
        },
        lower = -Inf,
        upper = Inf,
        subdivisions = 500L,
        rel.tol = rel_tol,
        abs.tol = abs_tol,
        stop.on.error = FALSE
      ),
      error = function(e) e
    )
    if(inherits(integration, "error") ||
       !identical(integration$message, "OK") ||
       !is.finite(integration$value) ||
       !is.finite(integration$abs.error) ||
       integration$abs.error > max(abs_tol, rel_tol * abs(integration$value))){
      detail <- if(inherits(integration, "error")){
        conditionMessage(integration)
      }else{
        paste0(
          integration$message,
          "; absolute error ",
          format(integration$abs.error, digits = 6)
        )
      }
      if(centered_normal){
        stop(
          "Ordered-prior product density quadrature failed at x = ",
          format(x_value, digits = 17), ": ", detail, ".",
          call. = FALSE
        )
      }
      abandoned <<- TRUE
      quadrature[[i]] <<- list(
        value = NA_real_,
        abs.error = NA_real_,
        message = detail
      )
      return(NA_real_)
    }
    if(!centered_normal && !(integration$value > abs_tol)){
      quadrature[[i]] <<- list(
        value = integration$value,
        abs.error = integration$abs.error,
        message = "value not above the absolute tolerance"
      )
      return(NA_real_)
    }
    quadrature[[i]] <<- list(
      value = integration$value,
      abs.error = integration$abs.error,
      message = integration$message
    )
    integration$value
  }, numeric(1))

  if(centered_normal && anyNA(y)){
    stop("Ordered-prior product density quadrature returned missing values.",
         call. = FALSE)
  }

  out <- list(
    call    = call("density", print(total, silent = TRUE)),
    bw      = NULL,
    n       = n_points,
    x       = x_seq,
    y       = y,
    samples = NULL
  )
  class(out) <- c("density", "density.prior", "density.prior.simple")
  attr(out, "x_range") <- range(x_seq)
  attr(out, "y_range") <- c(0, max(c(0, y), na.rm = TRUE))
  attr(out, "quadrature") <- quadrature
  attr(out, "quadrature_tolerance") <- c(
    relative = rel_tol,
    absolute = abs_tol
  )
  out
}

.density.prior.simplex                <- function(x, x_seq, x_range, n_points, n_samples, force_samples, transformation, transformation_arguments, truncate_end){

  if(!identical(x[["distribution"]], "dirichlet")){
    stop("Only Dirichlet simplex prior densities are supported.", call. = FALSE)
  }

  alpha  <- x$parameters[["alpha"]]

  out <- vector("list", length(alpha))
  names(out) <- paste0("V", seq_along(alpha))

  for(i in seq_along(alpha)){
    # the complementary concentration is the sum of the others (sum(alpha) -
    # alpha[i] cancels for concentrations of 1e12 and above)
    component_prior <- prior(
      "beta",
      list(alpha = alpha[i], beta = sum(alpha[-i]))
    )
    out[[i]] <- .density.prior.simple(
      component_prior,
      x_seq,
      x_range,
      n_points,
      n_samples,
      force_samples,
      transformation,
      transformation_arguments,
      truncate_end
    )
    attr(out[[i]], "component")      <- i
    attr(out[[i]], "component_name") <- names(out)[i]
    class(out[[i]]) <- c("density.prior.simplex_component", class(out[[i]]))
  }

  attr(out, "x_range")        <- range(unlist(lapply(out, attr, which = "x_range")), na.rm = TRUE)
  attr(out, "y_range")        <- range(unlist(lapply(out, attr, which = "y_range", exact = TRUE)), na.rm = TRUE)
  attr(out, "parameter_name") <- names(out)
  class(out) <- c("density.prior.simplex", "list")

  return(out)
}
.density.prior.point                  <- function(x, x_seq, x_range, n_points, n_samples, force_samples, transformation, transformation_arguments){

  # return the samples if requested
  if(force_samples){
    x_sam <- rng(x, n_samples)
  }else{
    x_sam <- NULL
  }

  x_seq <- x$parameters[["location"]]
  x_den <- 1


  # transform the output, if requested
  if(!is.null(transformation)){
    x_seq   <- .density.prior_transformation_checked_x(x_seq, transformation, transformation_arguments)
    x_range <- .density.prior_transformation_x(x_range, transformation, transformation_arguments)
    if(!is.null(x_sam)){
      x_sam <- .density.prior_transformation_checked_x(x_sam, transformation, transformation_arguments)
    }
  }


  # create the output object
  out <- list(
    call    = call("density", print(x, silent = TRUE)),
    bw      = NULL,
    n       = n_points,
    x       = x_seq,
    y       = x_den,
    samples = x_sam
  )


  class(out) <- c("density", "density.prior", "density.prior.point", if(is.prior.orthonormal(x)) "density.prior.orthonormal" else if(is.prior.meandif(x)) "density.prior.meandif")
  attr(out, "x_range") <- x_range
  attr(out, "y_range") <- c(0, max(x_den))

  return(out)
}
.density.prior.weightfunction         <- function(x, x_seq, x_range, n_points, n_samples, force_samples, individual){

  # create either distribution for the individual weights or the whole weightfunction
  if(individual){

    out <- list()
    out_types <- .density.prior_type(x)
    components <- .weightfunction_marginal_components(x)
    component_bounds <- lapply(components, .density.prior_weightfunction_component_bounds)
    density_boundary_reflection <- rep(FALSE, length(components))

    if(force_samples){
      x_sam <- rng(x, n_samples)
      density_ind <- which(out_types != "point")
      densities <- lapply(density_ind, function(i){
        .density_kde_boundary(
          x      = x_sam[,i],
          n      = n_points,
          from   = x_range[1],
          to     = x_range[2],
          bounds = component_bounds[[i]]
        )
      })
      if(length(densities) > 0L){
        x_seq <- densities[[1]]$x
        x_den <- matrix(0, nrow = length(x_seq), ncol = ncol(x_sam))
        for(j in seq_along(density_ind)){
          x_den[,density_ind[j]] <- densities[[j]]$y
          density_boundary_reflection[density_ind[j]] <- isTRUE(attr(densities[[j]], "boundary_reflection"))
        }
      }else{
        x_seq <- seq(x_range[1], x_range[2], length.out = n_points)
        x_den <- matrix(0, nrow = length(x_seq), ncol = ncol(x_sam))
      }
    }else{
      x_den <- mpdf(x, x_seq)
      x_sam <- NULL
    }

    for(i in 1:ncol(x_den)){

      temp_samples <- if(is.null(x_sam)) NULL else x_sam[,i]
      temp_x_seq <- x_seq
      temp_y_den <- x_den[,i]
      temp_bounds <- component_bounds[[i]]

      if(out_types[i] != "point"){
        at_lower_bound <- is.finite(temp_bounds[1]) &&
          (isTRUE(all.equal(temp_bounds[1], temp_x_seq[1])) | temp_bounds[1] >= temp_x_seq[1])
        at_upper_bound <- is.finite(temp_bounds[2]) &&
          (isTRUE(all.equal(temp_bounds[2], temp_x_seq[length(temp_x_seq)])) | temp_bounds[2] <= temp_x_seq[length(temp_x_seq)])

        if(at_lower_bound){
          temp_y_den <- c(0, temp_y_den)
          temp_x_seq <- c(temp_x_seq[1], temp_x_seq)
        }
        if(at_upper_bound){
          temp_y_den <- c(temp_y_den, 0)
          temp_x_seq <- c(temp_x_seq, temp_x_seq[length(temp_x_seq)])
        }
      }

      # create the output object
      if(out_types[i] == "point"){
        temp_out <- list(
          call    = call("density", print(x, silent = TRUE)),
          bw      = NULL,
          n       = n_points,
          x       = components[[i]]$location,
          y       = 1,
          samples = temp_samples
        )
      }else{
        temp_out <- list(
          call    = call("density", print(x, silent = TRUE)),
          bw      = NULL,
          n       = n_points,
          x       = temp_x_seq,
          y       = temp_y_den,
          samples = temp_samples
        )
      }


      class(temp_out) <- c("density", "density.prior", paste0("density.prior.",out_types[i]))
      attr(temp_out, "x_range") <- x_range
      attr(temp_out, "y_range") <- if(out_types[i] == "point") c(0, 1) else c(0, max(temp_y_den))
      attr(temp_out, "steps")   <- c(x$bins$lower[i], x$bins$upper[i])
      if(density_boundary_reflection[i]){
        attr(temp_out, "boundary_reflection") <- TRUE
      }

      out[[i]] <- temp_out
    }

  }else{

    # weightfunction specific stuff
    x_seq     <- .weightfunction_local_cuts(x)
    step_idx  <- .weightfunction_step_indices(length(x_seq))
    x_seq_rep <- step_idx$x
    x_val_rep <- step_idx$y
    if(force_samples){
      x_sam  <- rng(x, n_samples)
      x_lCI  <- apply(x_sam, 2, stats::quantile, probs = .025)
      x_uCI  <- apply(x_sam, 2, stats::quantile, probs = .975)
      x_mean <- apply(x_sam, 2, mean)
    }else{
      x_sam  <- NULL
      x_lCI  <- mquant(x, .025)
      x_uCI  <- mquant(x, .975)
      x_mean <- .mean.weightfunction(x, plot = TRUE)
    }

    out <- list(
      call    = call("density", print(x, silent = TRUE)),
      bw      = NULL,
      n       = n_points,
      x       = x_seq[x_seq_rep],
      y       = x_mean[x_val_rep],
      y_lCI   = x_lCI[x_val_rep],
      y_uCI   = x_uCI[x_val_rep],
      samples = x_sam
    )


    class(out) <- c("density", "density.prior", "density.prior.weightfunction")
    attr(out, "x_range") <- c(0, 1)
    attr(out, "y_range") <- .weightfunction_plot_y_range(x_mean, x_lCI, x_uCI)
  }

  return(out)
}
.density.prior.PETPEESE              <- function(x, x_seq, x_range, n_points, n_samples, force_samples, individual, transformation, transformation_arguments, truncate_end){

  # create either distribution for the parameter or the PET/PEESE function
  if(individual){

    if(is.prior.point(x)){
      out <- .density.prior.point(x, x_seq, x_range, n_points, n_samples, force_samples, transformation, transformation_arguments)
    }else if(is.prior.simple(x)){
      out <- .density.prior.simple(x, x_seq, x_range, n_points, n_samples, force_samples, transformation, transformation_arguments, truncate_end)
    }

  }else{

    # get the samples to estimate density / obtain the density directly
    if(force_samples){
      x_sam  <- rng(x, n_samples)
      x_med  <- stats::quantile(x_sam, .500)
      x_lCI  <- stats::quantile(x_sam, .025)
      x_uCI  <- stats::quantile(x_sam, .975)
    }else{
      x_med  <- quant(x, .500)
      x_lCI  <- quant(x, .025)
      x_uCI  <- quant(x, .975)
      x_sam  <- NULL
    }


    # transform the output, if requested
    if(!is.null(transformation)){
      x_med   <- .density.prior_transformation_x(x_med,   transformation, transformation_arguments)
      x_lCI   <- .density.prior_transformation_x(x_lCI,   transformation, transformation_arguments)
      x_uCI   <- .density.prior_transformation_x(x_uCI,   transformation, transformation_arguments)
      x_range <- .density.prior_transformation_x(x_range, transformation, transformation_arguments)
      if(!is.null(x_sam)){
        x_sam <- .density.prior_transformation_x(x_sam,   transformation, transformation_arguments)
      }
    }


    # compute the PET/PEESE
    if(is.prior.PET(x)){
      y_med   = x_med  * x_seq
      y_lCI   = x_lCI  * x_seq
      y_uCI   = x_uCI  * x_seq
    }else if(is.prior.PEESE(x)){
      y_med   = x_med  * x_seq^2
      y_lCI   = x_lCI  * x_seq^2
      y_uCI   = x_uCI  * x_seq^2
    }

    y_lower <- pmin(y_lCI, y_uCI)
    y_upper <- pmax(y_lCI, y_uCI)
    y_lCI   <- y_lower
    y_uCI   <- y_upper


    out <- list(
      call    = call("density", print(x, silent = TRUE)),
      bw      = NULL,
      n       = n_points,
      x       = x_seq,
      y       = y_med,
      y_lCI   = y_lCI,
      y_uCI   = y_uCI,
      samples = x_sam
    )


    class(out) <- c("density", "density.prior", if(is.prior.PET(x)) "density.prior.PET" else if(is.prior.PEESE(x)) "density.prior.PEESE")
    attr(out, "x_range") <- range(x_seq)
    attr(out, "y_range") <- range(out$y, out$y_lCI, out$y_uCI)
  }

  return(out)
}
.density.prior.orthonormal_or_meandif <- function(x, x_seq, x_range, n_points, n_samples, force_samples, transformation, transformation_arguments, truncate_end){

  boundary_reflection <- FALSE

  # get the samples to estimate density / obtain the density directly
  if(force_samples){

    if(is.prior.regularized_term(x)){
      x$parameters[["K"]] <- x$regularization$dimension
    }else if(is.na(x$parameters[["K"]]) && !is.null(attr(x, "levels"))){
      x$parameters[["K"]] <- .get_prior_factor_levels(x)
    }else if(is.na(x$parameters[["K"]])){
      x$parameters[["K"]] <- 1
      warning("number of factor levels / dimensionality of the prior distribution was not specified -- assuming two factor levels")
    }

    x_sam <- rng(x, n_samples)
    x_sam <- as.vector(x_sam)
    x_density <- .density_kde_boundary(
      x      = x_sam,
      n      = n_points,
      from   = x_range[1],
      to     = x_range[2],
      bounds = c(x$truncation[["lower"]], x$truncation[["upper"]])
    )
    x_seq               <- x_density$x
    x_den               <- x_density$y
    boundary_reflection <- isTRUE(attr(x_density, "boundary_reflection"))

  }else{
    x_den <- mpdf(x, x_seq)
    x_sam <- NULL
  }


  # set the endpoints to zero if they correspond to truncation
  if(truncate_end){
    if(isTRUE(all.equal(x$truncation[["lower"]], x_seq[1])) | x$truncation[["lower"]] >= x_seq[1]){
      x_den <- c(0, x_den)
      x_seq <- c(x_seq[1], x_seq)
    }
    if(isTRUE(all.equal(x$truncation[["upper"]], x_seq[length(x_seq)])) | x$truncation[["upper"]] <= x_seq[length(x_seq)]){
      x_den <- c(x_den, 0)
      x_seq <- c(x_seq, x_seq[length(x_seq)])
    }
  }


  # transform the output, if requested
  source_indices <- seq_along(x_seq)
  if(!is.null(transformation)){
    message("The transformation was applied to the differences from the mean. Note that non-linear transformations do not map from the orthonormal/meandif contrasts to the differences from the mean.")
    transformed <- .density.prior_transformation_grid(x_seq, x_den, transformation, transformation_arguments)
    x_seq   <- transformed$x[!transformed$drop]
    x_den   <- transformed$y[!transformed$drop]
    source_indices <- source_indices[!transformed$drop]
    x_range <- .density.prior_transformation_x(x_range, transformation, transformation_arguments)
    if(!is.null(x_sam)){
      x_sam <- .density.prior_transformation_x(x_sam,   transformation, transformation_arguments)
    }
  }


  # create the output object
  out <- list(
    call    = call("density", print(x, silent = TRUE)),
    bw      = NULL,
    n       = n_points,
    x       = x_seq,
    y       = x_den,
    samples = x_sam
  )


  class(out) <- c("density", "density.prior", if(is.prior.orthonormal(x)) "density.prior.orthonormal" else if(is.prior.meandif(x)) "density.prior.meandif")
  attr(out, "x_range") <- x_range
  attr(out, "source_indices") <- source_indices
  attr(out, "y_range") <- c(0, max(x_den))
  if(boundary_reflection){
    attr(out, "boundary_reflection") <- TRUE
  }

  return(out)
}
.density.prior.spike_and_slab         <- function(x, x_seq, x_range, n_points, n_samples, force_samples, transformation, transformation_arguments, truncate_end){

  inclusion_prob <- mean(.get_spike_and_slab_inclusion(x))

  # The inclusion layer is the spike at zero with the prior mass 1 - inclusion_prob.
  # Under a transformation, a layer without mass (inclusion probability 1) is not
  # built, so that the pure slab does not need a representable image of the spike
  # location (e.g., log(0)); without a transformation, it stays a zero-height point.
  zero_mass_inclusion <- !is.null(transformation) && inclusion_prob >= 1

  density_variable  <- .density.prior.simple(.get_spike_and_slab_variable(x), x_seq, x_range, n_points, n_samples, force_samples, transformation, transformation_arguments, truncate_end)
  density_inclusion <- if(zero_mass_inclusion) NULL else
    .density.prior.point(prior(distribution = "spike", parameters = list(location = 0)), x_seq, x_range, n_points, n_samples, force_samples, transformation, transformation_arguments)

  density_variable$y <- density_variable[["y"]] * inclusion_prob
  attr(density_variable, "y_range") <- attr(density_variable, "y_range", exact = TRUE) * inclusion_prob
  if(!is.null(density_inclusion)){
    density_inclusion$y <- density_inclusion[["y"]] * (1 - inclusion_prob)
    attr(density_inclusion, "y_range") <- attr(density_inclusion, "y_range", exact = TRUE) * (1 - inclusion_prob)
  }

  # create the output object
  out <- list(
    call      = call("density", print(x, silent = TRUE)),
    variable  = density_variable,
    inclusion = density_inclusion
  )


  # the specific class first, so that its print method precedes print.density
  # (a NULL inclusion layer has no attributes and drops out of the ranges)
  class(out) <- c("density.prior.spike_and_slab", "density")
  attr(out, "x_range") <- range(c(attr(density_variable, "x_range"), attr(density_inclusion, "x_range")))
  attr(out, "y_range_variable")  <- attr(density_variable,  "y_range", exact = TRUE)
  attr(out, "y_range_inclusion") <- attr(density_inclusion, "y_range", exact = TRUE)

  return(out)
}

# The density of a spike-and-slab prior is a list of the densities of the
# variable (slab) and of the inclusion probability; print.density() would
# print an empty density.
#' @exportS3Method print density.prior.spike_and_slab
print.density.prior.spike_and_slab <- function(x, ...){

  cat("Spike-and-slab prior density: ", as.character(x[["call"]][[2L]]), "\n", sep = "")
  cat("\nVariable (slab):\n")
  print(x[["variable"]], ...)
  cat("\nInclusion:\n")
  if(is.null(x[["inclusion"]])){
    cat("zero prior mass (the inclusion probability is 1), not computed\n")
  }else{
    print(x[["inclusion"]], ...)
  }

  invisible(x)
}


#' @title Prior range
#'
#' @description Computes range of a prior
#' distribution (if the prior distribution is
#' unbounded range from \code{quantiles} to
#' \code{1 -quantiles}) is returned.
#'
#' @param x a prior
#' @param quantiles quantile to be returned in
#' case of unbounded distribution.
#' @param ... additional arguments
#' @param na.rm unused
#'
#' @return \code{range.prior} returns a numeric vector of
#' length with a plotting range of a prior distribution.
#'
#' @seealso [prior()]
#' @rdname range.prior
#' @export
range.prior  <- function(x, quantiles = NULL, ..., na.rm = FALSE){

  .check_prior(x)
  # the support of an improper prior; it has no quantiles
  if(is.prior.improper(x)){
    if(!is.null(quantiles)) .bt_prior_improper_stop(x, "range() with 'quantiles'")
    return(c(x[["truncation"]][["lower"]], x[["truncation"]][["upper"]]))
  }
  if(is.prior.none(x) || is.prior.mixture(x)){
    .prior_stop_unsupported_method("range", x)
  }
  if(!is.null(quantiles)){
    check_real(quantiles, "quantiles", lower = 0, upper = 0.5, allow_bound = FALSE)
  }else{
    quantiles <- .range.prior_quantile_default(x)
  }


  x_range <- c(NA, NA)

  if(is.prior.weightfunction(x)){
    return(.weightfunction_range(x, quantiles))
  }
  if(is_prior_phacking(x) || is_prior_bias(x)){
    .selection_prior_stop_unsupported_generic("range", x)
  }
  if(is.prior.ordered(x)){
    return(.prior_ordered_range(x, quantiles = quantiles))
  }

  if(is.infinite(x[["truncation"]][["lower"]])){
    x_range[1] <- min(mquant(x, quantiles), na.rm = TRUE)
  }else{
    x_range[1] <- x[["truncation"]][["lower"]]
  }

  if(is.infinite(x[["truncation"]][["upper"]])){
    x_range[2] <- max(mquant(x, 1 - quantiles), na.rm = TRUE)
  }else{
    x_range[2] <- x[["truncation"]][["upper"]]
  }

  return(x_range)
}



# helper functions
.density_kde_gaussian_height <- function(x, value, bw,
                                         bounds = c(-Inf, Inf)){

  if(length(x) == 0L || length(value) != 1L || !is.finite(value) ||
     length(bw) != 1L || !is.finite(bw) || bw <= 0){
    return(NA_real_)
  }
  if(value < bounds[1L] || value > bounds[2L]){
    return(0)
  }

  height <- mean(stats::dnorm(value, mean = x, sd = bw))
  if(is.finite(bounds[1L])){
    height <- height +
      mean(stats::dnorm(value, mean = 2 * bounds[1L] - x, sd = bw))
  }
  if(is.finite(bounds[2L])){
    height <- height +
      mean(stats::dnorm(value, mean = 2 * bounds[2L] - x, sd = bw))
  }

  sample_range <- range(x)
  if(value < sample_range[1L] || value > sample_range[2L]){
    attr(height, "kde_extrapolation") <- list(
      value = value,
      sample_range = sample_range,
      bandwidth = bw,
      distance_bandwidths = if(value < sample_range[1L]){
        (sample_range[1L] - value) / bw
      }else{
        (value - sample_range[2L]) / bw
      },
      boundary_reflection = any(is.finite(bounds))
    )
  }

  height
}


# stats::density() records its data argument in the returned 'call' and
# 'data.name'. Handing it the sample vector by value puts the whole vector into
# that call, and deparsing it costs more than the kernel estimate itself on a
# posterior-sized sample. Binding the sample to a name first leaves the
# estimate, its grid and its bandwidth untouched and deparses one symbol.
.density_kde_evaluate       <- function(arguments){

  x         <- arguments[["x"]]
  arguments <- arguments[names(arguments) != "x"]

  eval(
    as.call(c(list(quote(stats::density), x = quote(x)), arguments)),
    environment()
  )
}

.density_kde_boundary       <- function(x, n, from = NULL, to = NULL, bounds = c(-Inf, Inf), na.rm = FALSE, ...){

  if(!is.numeric(bounds) || length(bounds) != 2L || anyNA(bounds)){
    stop("'bounds' must be a numeric vector of length 2.", call. = FALSE)
  }
  if(bounds[1] > bounds[2]){
    stop("The lower boundary must be lower than or equal to the upper boundary.", call. = FALSE)
  }

  # the automatic bandwidth needs two finite samples (an 'n_samples' of 1
  # failed with the raw stats::density() error)
  dots <- list(...)
  if(is.null(dots[["bw"]]) && sum(is.finite(x)) < 2L){
    stop("A kernel density estimate needs at least two finite samples (e.g., 'n_samples' of at least 2).",
         call. = FALSE)
  }

  # Estimate the bandwidth on the original sample. The reflected sample is only
  # used to correct leakage at the true support boundaries.
  density_args <- c(list(x = x, n = n, na.rm = na.rm), dots)
  if(!is.null(from)){
    density_args$from <- from
  }
  if(!is.null(to)){
    density_args$to <- to
  }

  density_base <- .density_kde_evaluate(density_args)
  attr(density_base, "boundary_reflection") <- FALSE

  if(!any(is.finite(bounds))){
    return(density_base)
  }

  # 'from' and 'to' define only the evaluation grid. 'bounds' defines the true
  # support and therefore where reflection is applied.
  x_ref <- x
  weights_ref <- dots[["weights"]]
  if(na.rm){
    keep <- !is.na(x_ref)
    if(!is.null(weights_ref)){
      keep <- keep & !is.na(weights_ref)
    }
    x_ref <- x_ref[keep]
    if(!is.null(weights_ref)){
      weights_ref <- weights_ref[keep]
    }
  }

  if(is.null(weights_ref)){
    weights_ref <- rep(1 / length(x_ref), length(x_ref))
  }

  x_reflected <- x_ref
  weights_reflected <- weights_ref
  if(is.finite(bounds[1])){
    x_reflected <- c(x_reflected, 2 * bounds[1] - x_ref)
    weights_reflected <- c(weights_reflected, weights_ref)
  }
  if(is.finite(bounds[2])){
    x_reflected <- c(x_reflected, 2 * bounds[2] - x_ref)
    weights_reflected <- c(weights_reflected, weights_ref)
  }

  density_reflected_args <- dots
  density_reflected_args[c("adjust", "bw", "subdensity", "warnWbw", "weights", "width")] <- NULL
  density_reflected_args <- c(
    list(
      x          = x_reflected,
      bw         = density_base$bw,
      n          = n,
      from       = if(is.null(from)) density_base$x[1] else from,
      to         = if(is.null(to)) density_base$x[length(density_base$x)] else to,
      weights    = weights_reflected,
      subdensity = TRUE,
      warnWbw    = FALSE,
      na.rm      = FALSE
    ),
    density_reflected_args
  )

  density_reflected <- .density_kde_evaluate(density_reflected_args)
  if(is.finite(bounds[1])){
    density_reflected$y[density_reflected$x < bounds[1]] <- 0
  }
  if(is.finite(bounds[2])){
    density_reflected$y[density_reflected$x > bounds[2]] <- 0
  }
  attr(density_reflected, "boundary_reflection") <- TRUE

  return(density_reflected)
}
.density.prior_weightfunction_component_bounds <- function(component){

  switch(
    component$type,
    "point" = c(component$location, component$location),
    "beta"  = c(0, 1),
    "prior" = {
      lower <- component$prior$truncation[["lower"]]
      upper <- component$prior$truncation[["upper"]]
      if(component$scale == "omega"){
        c(lower, upper)
      }else{
        c(exp(lower), exp(upper))
      }
    },
    "one_minus_product_beta" = c(0, 1)
  )
}
.density.prior_type           <- function(prior){
  if(is.prior.point(prior)){
    return("point")
  }else if(is.prior.simple(prior)){
    return("simple")
  }else if(is.prior.weightfunction(prior)){
    components <- .weightfunction_marginal_components(prior)
    return(vapply(components, function(component){
      if(component$type == "point") "point" else "simple"
    }, character(1)))
  }else if(is_prior_phacking(prior) || is_prior_bias(prior)){
    .selection_prior_stop_unsupported_generic("density", prior)
  }else if(is.prior.orthonormal(prior)){
    return("orthonormal")
  }else if(is.prior.meandif(prior)){
    return("meandif")
  }
}
.range.prior_quantile_default <- function(prior){

  switch(
    prior[["distribution"]],
    "regularized" = .01,
    "g_normal"  = .010,
    "hyper_g"   = .010,
    "normal"    = .005,
    "laplace"   = .005,
    "lognormal" = .005,
    "t"         = .010,
    "gamma"     = .010,
    "invgamma"  = .010,
    "moment"    = .010,
    "invmoment" = .010,
    "beta"      = .005,
    "exp"       = .005,
    "uniform"   = .005,
    "point"     = .005,
    "weightfunction" = .005,
    "mnormal"    = .005,
    "mt"         = .010,
    "dirichlet"  = .005,
    "R2"         = .010,
    "R2_budget"  = .005
  )

}

# transformation functions
.density.prior_transformation_x         <- function(x, transformation, transformation_arguments = NULL){

  arg <- list(x = x)
  for(i in seq_along(transformation_arguments)){
    arg[[names(transformation_arguments)[i]]] <- transformation_arguments[[i]]
  }

  do.call(.density.prior_transformation_functions(transformation)$fun, arg)
}
.density.prior_transformation_named_arguments <- function(transformation, transformation_arguments = NULL){

  if(!is.character(transformation) || !transformation %in% c("lin", "exp_lin")){
    return(list())
  }
  arguments <- list(x = numeric())
  for(i in seq_along(transformation_arguments)){
    arguments[[names(transformation_arguments)[i]]] <- transformation_arguments[[i]]
  }
  bind <- function(x, a = 0, b = 1) list(a = a, b = b)
  formals(bind) <- formals(.density.prior_transformation_functions(transformation)$fun)
  do.call(bind, arguments)
}

# Finite sources cannot certify nonrepresentable images as boundary atoms.
# Infinite support endpoints retain their mathematical limits; NA state holes
# are not declared locations. This predicate never changes forward arithmetic.
.density.prior_transformation_image_bad <- function(values, images, transformation, arguments = NULL){

  images <- rep_len(images, length(values))
  finite <- is.finite(values)
  bad <- finite & !is.finite(images)
  if(identical(transformation, "exp")){
    bad <- bad | (finite & images <= 0)
  }else if(identical(transformation, "exp_lin")){
    positive <- finite & values > 0
    if(!is.null(arguments$b) && length(arguments$b) == 1L && isTRUE(arguments$b == 0)){
      positive <- finite
    }
    bad <- bad | (positive & images <= 0)
  }else if(identical(transformation, "tanh")){
    bad <- bad | (finite & abs(images) >= 1)
  }
  bad[is.na(bad)] <- FALSE
  bad
}

.density.prior_transformation_image_stop <- function(transformation, values, images){

  name <- if(is.character(transformation)) transformation else "custom"
  stop(errorCondition(
    paste0("The '", name, "' transformation is numerically unavailable: finite source values ",
           "do not have representable images under this transformation. Use a transformation ",
           "whose images remain representable."),
    class = c("BayesTools_transformation_image_unavailable", "BayesTools_transformation"),
    call = NULL, transformation = name, source_values = values, images = images
  ))
}

.density.prior_transformation_checked_x <- function(x, transformation, transformation_arguments = NULL){

  arguments <- .density.prior_transformation_named_arguments(transformation, transformation_arguments)
  if(is.character(transformation) && transformation %in% c("lin", "exp_lin") &&
     length(arguments$a) == 1L && length(arguments$b) == 1L &&
     is.finite(arguments$a) && isTRUE(arguments$b == 0)){
    # A prior constant is defined even at zero sources; avoid 0 * log(0).
    images <- x
    images[!is.na(x)] <- if(identical(transformation, "lin")) arguments$a else exp(arguments$a)
  }else{
    images <- .density.prior_transformation_x(x, transformation, transformation_arguments)
  }
  bad <- .density.prior_transformation_image_bad(x, images, transformation, arguments)
  if(any(bad)){
    .density.prior_transformation_image_stop(transformation, x[bad], rep_len(images, length(x))[bad])
  }
  images
}

.density.prior_transformation_inv_x     <- function(x, transformation, transformation_arguments = NULL){

  arg <- list(x = x)
  for(i in seq_along(transformation_arguments)){
    arg[[names(transformation_arguments)[i]]] <- transformation_arguments[[i]]
  }

  do.call(.density.prior_transformation_functions(transformation)$inv, arg)
}
.density.prior_transformation_inv_grid <- function(x, transformation, transformation_arguments = NULL){

  support <- .density.prior_transformation_functions(transformation)[["output_support"]]
  if(is.null(support)){
    return(.density.prior_transformation_inv_x(x, transformation, transformation_arguments))
  }

  inside <- is.finite(x) & x >= support[1] & x <= support[2]
  out <- rep(NA_real_, length(x))
  if(any(inside)){
    out[inside] <- .density.prior_transformation_inv_x(
      x[inside], transformation, transformation_arguments
    )
  }
  out
}
.density.prior_transformation_grid      <- function(x, y, transformation, transformation_arguments = NULL){

  # Transforms an increasing continuous density grid. 'drop' flags knots
  # without a representable transformed ordinate: exp_lin sources at zero
  # whose image or limit is singular, and the outer knots of a transformation
  # with a declared output support where it saturates numerically (e.g., tanh
  # at +/-1, exp underflowing towards zero or overflowing to infinity).
  x_new <- .density.prior_transformation_x(x, transformation, transformation_arguments)
  y_new <- .density.prior_transformation_y(x_new, y, transformation, transformation_arguments)
  drop  <- rep(FALSE, length(x))

  if(is.character(transformation) && identical(transformation, "exp_lin")){
    a <- if(is.null(transformation_arguments[["a"]])) 0 else transformation_arguments[["a"]]
    b <- if(is.null(transformation_arguments[["b"]])) 1 else transformation_arguments[["b"]]
    at_zero <- !is.na(x) & x == 0
    if(any(at_zero) && is.numeric(a) && is.numeric(b) &&
       length(a) == 1L && length(b) == 1L && is.finite(a) && is.finite(b)){
      # y = exp(a) x^b has Jacobian b exp(a) x^(b - 1) at the source zero.
      if(b == 1){
        y_new[at_zero] <- y[at_zero] / exp(a)
      }else if(b > 0 && b < 1){
        # a finite source ordinate maps to 0; an infinite one has no
        # representable transformed ordinate (its Jacobian is infinite too)
        y_new[at_zero & is.finite(y)] <- 0
        drop[at_zero & !is.finite(y)] <- TRUE
      }else if(b > 1 || b < 0){
        drop[at_zero] <- TRUE
      }
    }
  }

  support <- .density.prior_transformation_functions(transformation)[["output_support"]]
  if(!is.null(support) && length(x_new) > 0L){
    # Saturation affects only the leading and trailing runs of the grid;
    # non-finite values between finite knots are not a saturation artifact.
    invalid <- !drop & (!is.finite(x_new) | !is.finite(y_new))
    edge    <- cumprod(invalid | drop) == 1 | rev(cumprod(rev(invalid | drop))) == 1
    drop    <- drop | (invalid & edge)
  }

  retained <- which(!drop)
  if(length(retained) == 0L || any(!is.finite(x_new[retained])) ||
     any(is.nan(y_new[retained])) ||
     any(!is.finite(y_new[retained]) & is.finite(y[retained])) || any(y_new[retained] < 0, na.rm = TRUE)){
    .bt_posterior_transformation_stop("domain", "the continuous density grid has no complete finite transformed curve")
  }
  changes <- diff(x_new[retained])
  source_changes <- diff(x[retained])
  nonzero_changes <- changes[changes != 0]
  tied <- changes == 0 & source_changes != 0
  tanh_display <- is.character(transformation) && identical(transformation, "tanh")
  if(tanh_display && any(tied) && length(unique(x_new[retained])) >= 2L &&
     (all(nonzero_changes > 0) || all(nonzero_changes < 0))){
    indices <- sort(unique(c(retained[which(tied)], retained[which(tied) + 1L])))
    warning(structure(list(
      message = "The transformed prior density display has tied rounded 'tanh' image knots. Original curve knots and source correspondence are retained; use a smaller source range to resolve the displayed grid.",
      call = NULL, indices = indices, unresolved_values = x[indices],
      operation = "density grid transformation", reason = "tied rounded tanh display images"),
      class = c("BayesTools_prior_curve_unavailable", "BayesTools_plot_condition",
        "BayesTools_numerical_condition", "warning", "condition")))
    tied[] <- FALSE
  }
  if(length(changes) > 0L &&
     (any(tied) || (tanh_display && length(unique(x_new[retained])) < 2L) ||
      !(all(nonzero_changes > 0) || all(nonzero_changes < 0)))){
    .bt_posterior_transformation_stop("nonmonotone", "the transformed density grid collapses or changes orientation")
  }

  list(x = x_new, y = y_new, drop = drop)
}
# The transformation of the display masses of a discrete prior. A probability
# mass is not a density, so there is no Jacobian: every support point moves to
# its checked image and keeps its mass. The points are listed in ascending
# order of their images (a decreasing map reverses the points with their
# masses, the zero-height end knots stay at the ends), and a constant map turns
# all masses into one atom.
.density.prior_transformation_masses     <- function(x, y, transformation, transformation_arguments = NULL){

  x_new <- .density.prior_transformation_checked_x(x, transformation, transformation_arguments)
  if(length(unique(x_new)) == 1L){
    return(list(x = x_new[1L], y = sum(y), source_indices = 1L))
  }

  index <- seq_along(x_new)
  index <- order(x_new, if(x_new[1L] > x_new[length(x_new)]) -index else index)

  list(x = x_new[index], y = y[index], source_indices = index)
}
.density.prior_transformation_y         <- function(x, y, transformation, transformation_arguments = NULL){

  x_inv <- .density.prior_transformation_inv_x(x, transformation, transformation_arguments)
  arg <- list(x = x_inv)
  for(i in seq_along(transformation_arguments)){
    arg[[names(transformation_arguments)[i]]] <- transformation_arguments[[i]]
  }

  y / abs(do.call(.density.prior_transformation_functions(transformation)$jac, arg))
}
.density.prior_transformation_functions <- function(transformation){

  if(is.character(transformation) & length(transformation) == 1){

    return(switch(
      transformation,
      "lin" = list(
        fun = function(x, a = 0, b = 1)a + b * x,
        inv = function(x, a = 0, b = 1)(x - a) / b,
        jac = function(x, a = 0, b = 1)b
      ),
      "exp_lin" = list(
        # Exponential-linear transformation: exp(a + b * log(x))
        # Used for log-intercept unscaling where: intercept_orig = exp(log(intercept_z) * b + a)
        # When a = 0 and b = 1, this is identity: exp(log(x)) = x
        fun = function(x, a = 0, b = 1) exp(a + b * log(x)),
        inv = function(x, a = 0, b = 1) exp((log(x) - a) / b),
        jac = function(x, a = 0, b = 1) b * exp(a + b * log(x)) / x,
        output_support = c(0, Inf)
      ),
      "tanh" = list(
        fun = tanh,
        inv = atanh,
        jac = function(x)1 - tanh(x)^2,
        output_support = c(-1, 1)
      ),
      "exp"  = list(
        fun = exp,
        inv = log,
        jac = exp,
        output_support = c(0, Inf)
      )
    ))

  }else if(is.list(transformation) &&
           all(c("fun", "inv", "jac") %in% names(transformation)) &&
           all(names(transformation) %in% c("fun", "inv", "jac", "output_support")) &&
           !anyDuplicated(names(transformation))){

    support <- transformation[["output_support"]]
    if(!is.null(support)){
      check_real(support, "transformation$output_support", check_length = 2, allow_NA = FALSE)
      if(support[1] >= support[2]){
        stop("'transformation$output_support' must have increasing bounds.", call. = FALSE)
      }
    }

    return(transformation)

  }else{

    stop("Transformation must be either a character vector of length 1 corresponding to one of known transformations ('lin' = linear, 'exp_lin' = exponential-linear for log-intercept, 'tanh' = hyperbolic tangent, 'exp' = exponential) or a list of three functions (fun = transformation function, inv = inverse transformation, jac = derivative of the transformation), optionally with 'output_support'.")

  }

}
