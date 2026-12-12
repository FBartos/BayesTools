# Prior region probabilities from deterministic prior-density provenance.
#
# A region is the continuous set of disjoint open intervals 'intervals' (a
# two-column matrix, possibly with infinite bounds) together with an exact
# 'indicator' of the region at given values, which decides point masses
# (including strict and inclusive boundaries). Its prior probability is
# evaluated on the structural route that also classifies prior-density
# ordinates (R/prior-density-route.R, R/prior-density-ordinate.R):
# * point masses contribute their exact mass when the indicator includes them;
# * scalar (affine, optionally log-source) priors use their exact distribution
#   function, normal sums their normal distribution function;
# * Gaussian convolutions and conditional-normal scale mixtures use the
#   conditional-normal quadrature of the ordinate
#   (.prior_conditional_normal_region()), and scale products and two-term
#   convolutions the analogous quadratures (.prior_scale_product_region(),
#   .prior_convolution_region());
# * mixture, spike-and-slab, model and conditional mixture components, and
#   distinct design rows are summed with their probabilities;
# * named monotone output transformations map the region to the source scale.
# A route without such a representation (general convolutions and products,
# unsupported families, transformations or contexts) is unavailable here, and
# the caller keeps its grid evaluation.

.prior_region_result <- function(probability, integration = NULL,
                                  log_mass = attr(probability, "log_mass", exact = TRUE)){

  list(
    available      = TRUE,
    probability    = as.numeric(probability),
    log_mass       = log_mass,
    absolute_error = if(is.null(integration)) 0 else integration$absolute_error,
    converged      = if(is.null(integration)) TRUE else isTRUE(integration$converged),
    messages       = if(is.null(integration) || isTRUE(integration$converged)){
      character()
    }else{
      integration$message
    },
    evaluations    = if(is.null(integration)) 0 else integration$evaluations,
    quadratures    = if(is.null(integration)) 0L else 1L
  )
}

.prior_region_unavailable <- function(){
  list(available = FALSE)
}

.prior_region_combine <- function(results, weights){

  positive <- weights > 0
  results <- results[positive]
  weights <- weights[positive] / sum(weights[positive])
  if(length(results) == 0L ||
     !all(vapply(results, function(result) isTRUE(result$available), logical(1)))){
    return(.prior_region_unavailable())
  }
  list(
    available      = TRUE,
    probability    = sum(weights * vapply(results, `[[`, numeric(1), "probability")),
    log_mass       = if(all(vapply(results, function(result) !is.null(result$log_mass), logical(1)))){
      .model_probability_log_sum(log(weights) + vapply(results, `[[`, numeric(1), "log_mass"))
    }else NULL,
    absolute_error = sum(weights * vapply(results, `[[`, numeric(1), "absolute_error")),
    converged      = all(vapply(results, `[[`, logical(1), "converged")),
    messages       = unique(unlist(lapply(results, `[[`, "messages"), use.names = FALSE)),
    evaluations    = sum(vapply(results, `[[`, numeric(1), "evaluations")),
    quadratures    = sum(vapply(results, `[[`, numeric(1), "quadratures"))
  )
}

# Interval algebra on the continuous part of a region (closedness of the
# bounds is irrelevant there; point masses use the exact indicator).
.prior_region_intervals <- function(lower = numeric(), upper = numeric()){

  intervals <- cbind(as.numeric(lower), as.numeric(upper))
  intervals <- intervals[intervals[, 1L] < intervals[, 2L], , drop = FALSE]
  if(nrow(intervals) <= 1L){
    return(intervals)
  }
  intervals <- intervals[order(intervals[, 1L]), , drop = FALSE]
  out <- intervals[1L, , drop = FALSE]
  for(i in seq.int(2L, nrow(intervals))){
    last <- nrow(out)
    if(intervals[i, 1L] <= out[last, 2L]){
      out[last, 2L] <- max(out[last, 2L], intervals[i, 2L])
    }else{
      out <- rbind(out, intervals[i, , drop = FALSE])
    }
  }
  out
}

.prior_region_intervals_complement <- function(intervals){

  bounds <- c(-Inf, as.vector(t(intervals)), Inf)
  odd <- seq(1L, length(bounds), by = 2L)
  .prior_region_intervals(bounds[odd], bounds[odd + 1L])
}

.prior_region_intervals_union <- function(a, b){

  combined <- rbind(a, b)
  .prior_region_intervals(combined[, 1L], combined[, 2L])
}

.prior_region_intervals_intersect <- function(a, b){

  .prior_region_intervals_complement(.prior_region_intervals_union(
    .prior_region_intervals_complement(a),
    .prior_region_intervals_complement(b)
  ))
}

.prior_region_whole <- function(region){

  nrow(region$intervals) == 1L &&
    identical(unname(region$intervals[1L, ]), c(-Inf, Inf))
}

# Exact probability of point masses at 'locations'. A location for which the
# indicator is undefined (NA) makes the region unavailable.
.prior_region_atoms <- function(locations, probability, region){

  keep <- is.finite(locations) & is.finite(probability) & probability > 0
  locations <- locations[keep]
  probability <- probability[keep]
  if(length(locations) == 0L){
    return(.prior_region_result(0))
  }
  inside <- region$indicator(locations)
  if(anyNA(inside)){
    return(.prior_region_unavailable())
  }
  .prior_region_result(sum(probability[inside]), log_mass = log(sum(probability[inside])))
}

# Probability of the source intervals under a simple continuous prior, from
# its exact (truncation-aware) distribution function; upper-tail
# probabilities are used above the median.
.prior_region_prior_mass <- function(prior, intervals){

  probability <- 0
  for(i in seq_len(nrow(intervals))){
    lower <- intervals[i, 1L]
    upper <- intervals[i, 2L]
    lower_cdf <- if(is.finite(lower)) cdf(prior, lower) else if(lower > 0) 1 else 0
    if(lower_cdf > .5){
      upper_ccdf <- if(is.finite(upper)) ccdf(prior, upper) else if(upper > 0) 0 else 1
      mass <- ccdf(prior, lower) - upper_ccdf
    }else{
      upper_cdf <- if(is.finite(upper)) cdf(prior, upper) else if(upper > 0) 1 else 0
      mass <- upper_cdf - lower_cdf
    }
    mass <- as.numeric(mass)
    # a difference of distribution functions at ordered bounds is negative only
    # by rounding; a larger negative value is not clamped
    if(isTRUE(mass < -sqrt(.Machine$double.eps))){
      .prior_numerical_signal("region probability", prior$distribution, "natural", i,
        "The distribution function decreases between the region bounds", error = TRUE)
    }
    probability <- probability + max(0, mass)
  }
  if(probability > 0){
    lower <- pmax(intervals[, 1L], prior$truncation$lower)
    upper <- pmin(intervals[, 2L], prior$truncation$upper)
    positive <- lower < upper
    log_mass <- .model_probability_log_sum(.prior_simple_log_interval_mass(prior,
      lower[positive], upper[positive]) - .prior_simple_log_C(prior))
    # the sum of the log masses of a near-whole union may round to a few ulps
    # above zero
    if(length(log_mass) != 1L || !is.finite(log_mass) ||
       log_mass > 4 * .Machine$double.eps){
      .prior_numerical_signal("region log probability", prior$distribution, "log", 1L,
        "The accepted positive scalar region mass has no valid backend log probability", error = TRUE)
    }
    attr(probability, "log_mass") <- min(log_mass, 0)
  }
  probability
}

# Mirrors .prior_density_ordinate_prior_affine(): offset + scale * S with S
# from 'prior' (S = log(T) for a log source transformation).
.prior_region_inverse_affine <- function(values, offset, scale){

  difference <- values - offset
  out <- difference / scale
  required <- is.finite(values) & values != offset
  bad <- required & (!.prior_density_full_precision(difference) |
                     !.prior_density_full_precision(out))
  if(any(bad)){
    .prior_numerical_signal("region inversion", "affine", "full precision",
      which(bad), "A finite region endpoint lost representable precision", error = TRUE)
  }
  out
}

.prior_region_inverse_exp <- function(values){

  out <- exp(values)
  bad <- is.finite(values) & !.prior_density_full_precision(out)
  if(any(bad)){
    .prior_numerical_signal("region inversion", "exponential", "full precision",
      which(bad), "The exponential of a finite region endpoint lost representable precision", error = TRUE)
  }
  out
}

.prior_region_check_inverse_intervals <- function(original, mapped){

  bad <- original[, 1L] < original[, 2L] &
    is.finite(mapped[, 1L]) & is.finite(mapped[, 2L]) &
    mapped[, 1L] == mapped[, 2L]
  if(any(bad)){
    .prior_numerical_signal("region inversion", "declared", "full precision",
      which(bad), "Distinct region endpoints collapsed under the inverse map", error = TRUE)
  }
  mapped
}

.prior_region_prior_affine <- function(prior, region, offset, scale,
                                       source_transform = NULL){

  if(!is.finite(offset) || !is.finite(scale)){
    return(.prior_region_unavailable())
  }
  if(scale == 0){
    return(.prior_region_atoms(offset, 1, region))
  }
  if(is.prior.spike_and_slab(prior) || is.prior.mixture(prior)){
    weights <- .prior_density_ordinate_mixture_weights(prior)
    if(is.null(weights)){
      return(.prior_region_unavailable())
    }
    components <- lapply(prior, function(component){
      .prior_region_prior_affine(component, region, offset, scale, source_transform)
    })
    return(.prior_region_combine(components, weights))
  }
  if(is.prior.none(prior)){
    return(.prior_region_atoms(offset, 1, region))
  }
  if(is.prior.simple(prior) && prior$distribution %in% c("point", "bernoulli")){
    if(identical(prior$distribution, "point")){
      locations <- prior$parameters$location
      probability <- 1
    }else{
      discrete <- tryCatch(.prior_simple_truncated_discrete(prior),
                           error = function(e) NULL)
      if(is.null(discrete)){
        return(.prior_region_unavailable())
      }
      locations <- discrete$support
      probability <- discrete$prob
    }
    if(identical(source_transform, "log")){
      if(any(locations <= 0)){
        return(.prior_region_unavailable())
      }
      locations <- log(locations)
    }else if(!is.null(source_transform)){
      return(.prior_region_unavailable())
    }
    scaled <- scale * locations
    images <- offset + scaled
    bad <- !is.finite(images) | (locations != 0 &
      (!.prior_density_full_precision(scaled) | (offset != 0 & images == offset)))
    if(any(bad)){
      .prior_numerical_signal("region atom image", "affine", "full precision",
        which(bad), "A declared atom image lost representable precision", error = TRUE)
    }
    return(.prior_region_atoms(images, probability, region))
  }
  # the realized total of open sets of an R-squared budget: its distribution
  # function (R/priors-R2-gates.R)
  if(.bt_R2_is_total_state(prior)){
    return(.bt_R2_total_state_region(prior$total_state, region, offset, scale, source_transform))
  }
  regularized <- is.prior.regularized_term(prior)
  budget <- .bt_R2_scalar_law(prior)
  if(!regularized && !budget && !.prior_region_primitive_supported(prior)){
    return(.prior_region_unavailable())
  }
  if(!is.null(source_transform) &&
     (!identical(source_transform, "log") || prior$truncation$lower < 0)){
    return(.prior_region_unavailable())
  }
  if(.prior_region_whole(region)){
    return(.prior_region_result(1, log_mass = 0))
  }

  source_hull <- unlist(prior$truncation[c("lower", "upper")], use.names = FALSE)
  if(identical(source_transform, "log")) source_hull <- log(source_hull)
  product_hull <- scale * source_hull
  image_hull <- offset + product_hull
  finite_source <- is.finite(source_hull)
  safe <- !anyNA(image_hull) && all(!finite_source | is.finite(image_hull)) &&
    !any(finite_source & source_hull != 0 &
      (product_hull == 0 | (offset != 0 & image_hull == offset))) &&
    !isTRUE(source_hull[1L] < source_hull[2L] && image_hull[1L] == image_hull[2L])
  if(safe){
    outside <- .prior_region_hull_probability(region, sort(image_hull))
    if(!is.null(outside)) return(.prior_region_result(outside, log_mass = log(outside)))
  }

  intervals <- .prior_region_inverse_affine(region$intervals, offset, scale)
  if(scale < 0){
    intervals <- intervals[, 2:1, drop = FALSE]
  }
  if(identical(source_transform, "log")){
    intervals <- .prior_region_inverse_exp(intervals)
  }
  intervals <- .prior_region_check_inverse_intervals(region$intervals, intervals)
  intervals <- .prior_region_intervals(intervals[, 1L], intervals[, 2L])
  if(budget){
    evaluation <- .bt_R2_scalar_evaluation(.bt_R2_marginal_spec(prior))
    spec <- evaluation$spec
    scale_sum <- 0
    mass <- vapply(seq_len(nrow(intervals)), function(i){
      limits <- intervals[i, ]
      lower <- limits[1L] < 0
      tails <- .bt_R2_spec_cdf(spec, limits, lower.tail = lower)
      scale_sum <<- scale_sum + sum(tails)
      if(lower) diff(tails) else -diff(tails)
    }, numeric(1))
    if(any(!is.finite(mass) | mass < 0)){
      .bt_R2_density_stop_unavailable("The prior probability of this R-squared coefficient interval cannot be resolved.")
    }
    return(.prior_region_result(sum(mass), evaluation$integration(scale_sum)))
  }
  if(regularized){
    log_masses <- vapply(seq_len(nrow(intervals)), function(i){
      .regularized_region_log_mass(prior, intervals[i, 1L], intervals[i, 2L])
    }, numeric(1))
    if(anyNA(log_masses)) .regularized_numerical_unavailable("region probability")
    log_mass <- .model_probability_log_sum(log_masses)
    return(.prior_region_result(exp(log_mass), log_mass = log_mass))
  }
  .prior_region_result(.prior_region_prior_mass(prior, intervals))
}

# Families and parameters whose ordinate .prior_density_ordinate_primitive()
# classifies, with a valid numeric truncation.
.prior_region_primitive_supported <- function(prior){

  supported <- c(
    "normal", "laplace", "lognormal", "t", "gamma", "invgamma", "beta", "exp",
    "uniform", "moment", "invmoment", "g_normal", "hyper_g"
  )
  truncation <- prior$truncation
  is.prior.simple(prior) && !is.prior.discrete(prior) && !is.prior.point(prior) &&
    is.character(prior$distribution) && length(prior$distribution) == 1L &&
    prior$distribution %in% supported &&
    .prior_density_ordinate_parameters_numeric(prior) &&
    is.list(truncation) && all(c("lower", "upper") %in% names(truncation)) &&
    all(vapply(truncation[c("lower", "upper")], function(bound){
      is.numeric(bound) && length(bound) == 1L && !is.na(bound)
    }, logical(1)))
}

# Mirrors .prior_density_ordinate_linear_normal(): NULL when a term is not a
# normal (or log-transformed lognormal) or point term.
.prior_region_linear_normal <- function(prior_list, weights, source_transforms,
                                        region){

  normal <- .prior_density_ordinate_linear_normal(
    prior_list, weights, source_transforms, 0
  )
  if(is.null(normal)){
    return(NULL)
  }
  if(!identical(normal$method, "linear_normal") || !isTRUE(normal$exact)){
    return(.prior_region_unavailable())
  }
  probability <- sum(vapply(seq_len(nrow(region$intervals)), function(i){
    .prior_normal_interval_probability(
      region$intervals[i, 1L], region$intervals[i, 2L],
      normal$provenance$mean, normal$provenance$sd
    )
  }, numeric(1)))
  .prior_region_result(probability)
}

# Probability of a region under a continuous measure with the closed support
# hull 'hull': exactly 0 when no interval overlaps the hull, exactly 1 when
# one interval covers it, NULL otherwise.
.prior_region_hull_probability <- function(region, hull){

  lower <- pmax(region$intervals[, 1L], hull[1L])
  upper <- pmin(region$intervals[, 2L], hull[2L])
  overlap <- lower < upper
  if(!any(overlap)){
    return(0)
  }
  if(any(region$intervals[, 1L] <= hull[1L] & region$intervals[, 2L] >= hull[2L])){
    return(1)
  }
  NULL
}

.prior_region_scale_product <- function(spec, region, n_grid){

  if(nrow(region$intervals) == 0L){
    return(.prior_region_result(0))
  }
  if(.prior_region_whole(region)){
    return(.prior_region_result(1))
  }
  term <- .prior_scale_product_term_range(spec)
  hull <- spec$offset + term
  if(all(is.finite(term)) && term[1L] < term[2L] && hull[1L] == hull[2L]){
    # the offset absorbs the whole support of the product term (e.g. 1 +
    # U(1e-20, 2e-20) U(1, 2)): the hull is a point, so a region and its
    # complement would both be certified to have probability 0
    .prior_numerical_signal("region hull", "scale product", "full precision", 1L,
      "The offset absorbs the support of the product term", error = TRUE)
  }
  # an endpoint whose image of a bound of the factor is within its band of an
  # end of the multiplier's support is refused before the hull certifies a
  # probability of 0 or 1 (.prior_scale_product_check_images())
  endpoints <- as.vector(region$intervals)
  .prior_scale_product_check_images(spec, (endpoints[is.finite(endpoints)] - spec$offset) / spec$scale)
  outside <- .prior_region_hull_probability(region, hull)
  if(!is.null(outside)){
    return(.prior_region_result(outside))
  }
  integral <- .prior_scale_product_region(spec, region$intervals, n_grid)
  .prior_region_result(integral$value, integral$integration)
}

.prior_region_ordered_product <- function(spec, region, n_grid){

  if(nrow(region$intervals) == 0L){
    return(.prior_region_result(0))
  }
  if(.prior_region_whole(region)){
    return(.prior_region_result(1))
  }
  outside <- .prior_region_hull_probability(region, spec$hull)
  if(!is.null(outside)){
    return(.prior_region_result(outside))
  }
  integral <- .prior_ordered_product_region(spec, region, n_grid)
  .prior_region_result(integral$value, integral$integration)
}

.prior_region_convolution <- function(spec, region, n_grid){

  if(nrow(region$intervals) == 0L){
    return(.prior_region_result(0))
  }
  if(.prior_region_whole(region)){
    return(.prior_region_result(1))
  }
  outside <- .prior_region_hull_probability(region, .prior_convolution_hull(spec))
  if(!is.null(outside)){
    return(.prior_region_result(outside))
  }
  integral <- .prior_convolution_region(spec, region$intervals, n_grid)
  .prior_region_result(integral$value, integral$integration)
}

.prior_region_conditional_normal <- function(spec, region, n_grid){

  if(nrow(region$intervals) == 0L){
    return(.prior_region_result(0))
  }
  if(.prior_region_whole(region)){
    return(.prior_region_result(1))
  }
  integral <- .prior_conditional_normal_region(spec, region$intervals, n_grid)
  .prior_region_result(integral$value, integral$integration)
}

# Maps an output-scale region through the inverse of a named monotone
# transformation to the source scale; 'evaluate' computes the source-scale
# probability. A constant transformation is a point mass. 'hull' returns the
# source support hull, required by 'exp_lin' (defined on a nonnegative
# source). Unsupported transformations are unavailable.
.prior_region_transformed <- function(transformation, arguments, region,
                                      evaluate, hull){

  if(is.null(transformation)){
    return(evaluate(region))
  }
  if(!is.character(transformation) || length(transformation) != 1L ||
     !transformation %in% c("lin", "exp", "exp_lin", "tanh")){
    return(.prior_region_unavailable())
  }
  arguments <- .prior_density_ordinate_transform_arguments(transformation, arguments)
  if(is.null(arguments)){
    return(.prior_region_unavailable())
  }
  if(transformation %in% c("lin", "exp_lin") && arguments$b == 0){
    location <- if(identical(transformation, "lin")) arguments$a else exp(arguments$a)
    if(!is.finite(location) || location == 0 && identical(transformation, "exp_lin")){
      return(.prior_region_unavailable())
    }
    return(.prior_region_atoms(location, 1, region))
  }
  if(identical(transformation, "exp_lin")){
    support <- hull()
    if(is.null(support) || anyNA(support) || support[1L] < 0){
      return(.prior_region_unavailable())
    }
  }

  lower <- region$intervals[, 1L]
  upper <- region$intervals[, 2L]
  source <- switch(
    transformation,
    "lin" = {
      mapped <- cbind(.prior_region_inverse_affine(lower, arguments$a, arguments$b),
                      .prior_region_inverse_affine(upper, arguments$a, arguments$b))
      if(arguments$b < 0) mapped[, 2:1, drop = FALSE] else mapped
    },
    "exp" = cbind(
      ifelse(lower <= 0, -Inf, log(pmax(lower, 0))),
      ifelse(upper <= 0, -Inf, log(pmax(upper, 0)))
    ),
    "tanh" = cbind(
      atanh(pmin(pmax(lower, -1), 1)),
      atanh(pmin(pmax(upper, -1), 1))
    ),
    "exp_lin" = {
      inverse <- function(y){
        out <- rep(if(arguments$b > 0) 0 else Inf, length(y))
        active <- y > 0
        out[active] <- .prior_region_inverse_exp(.prior_region_inverse_affine(
          log(y[active]), arguments$a, arguments$b
        ))
        out[y <= 0] <- if(arguments$b > 0) 0 else Inf
        out
      }
      mapped <- cbind(inverse(lower), inverse(upper))
      if(arguments$b < 0) mapped[, 2:1, drop = FALSE] else mapped
    }
  )
  if(anyNA(source)){
    return(.prior_region_unavailable())
  }
  # A positive-power map legitimately sends every nonpositive output bound
  # to source zero. Its exact atom indicator still checks the forward image.
  check <- if(identical(transformation, "exp_lin") && arguments$b > 0) upper > 0 else rep(TRUE, length(upper))
  .prior_region_check_inverse_intervals(region$intervals[check, , drop = FALSE], source[check, , drop = FALSE])
  source_region <- list(
    intervals = .prior_region_intervals(source[, 1L], source[, 2L]),
    indicator = local({
      indicator <- region$indicator
      function(values){
        mapped_values <- values
        if(identical(transformation, "exp_lin")){
          invalid <- if(arguments$b > 0) values < 0 else values <= 0
          mapped_values[invalid] <- NA_real_
        }
        output <- suppressWarnings(.density.prior_transformation_checked_x(
          mapped_values, transformation, arguments
        ))
        if(identical(transformation, "exp_lin")){
          invalid <- if(arguments$b > 0) values < 0 else values <= 0
          output[invalid] <- NA_real_
        }
        out <- rep(NA, length(values))
        defined <- is.finite(output)
        out[defined] <- indicator(output[defined])
        out
      }
    })
  )
  evaluate(source_region)
}

# Region probability through the structural route of a recorded prior density
# (R/prior-density-route.R); NULL without recorded provenance.
.prior_region_from_adaptive <- function(adaptive, region){

  route <- .prior_density_route_from_adaptive(adaptive)
  if(is.null(route)){
    return(NULL)
  }
  .prior_density_route_region(route, region)
}

# Prior probability of 'region' from the deterministic provenance of a
# prior_linear_density; NULL when the density has no such representation
# (the caller then uses its grid). A quadrature (conditional-normal, scale
# product or convolution) that fails its acceptance criterion stops.
.prior_linear_density_region_probability <- function(x, region){

  result <- .prior_region_from_adaptive(
    attr(x, "adaptive_evaluation", exact = TRUE),
    region
  )
  if(is.null(result) || !isTRUE(result$available)){
    return(NULL)
  }
  if(!isTRUE(result$converged) || !is.finite(result$probability)){
    messages <- result$messages
    if(length(messages) == 0L){
      messages <- "a non-finite probability"
    }
    stop(errorCondition(paste0(
      "Prior probability was rejected by diagnostics: ",
      "integration reported '", paste(messages, collapse = "; "),
      "' with absolute error ", format(result$absolute_error),
      ". Inspect the prior specification and the region bounds."),
      call = NULL, class = c("BayesTools_prior_region_probability_rejected",
                             "BayesTools_hypothesis_region"),
      diagnostics = result
    ))
  }
  probability <- result$probability
  if(probability > 0 && !is.null(result$log_mass)) attr(probability, "log_mass") <- result$log_mass
  attr(probability, "numerical_diagnostics") <- list(
    method         = if(result$quadratures > 0) "quadrature" else "exact",
    quadratures    = result$quadratures,
    absolute_error = result$absolute_error,
    convergence    = isTRUE(result$converged),
    evaluations    = result$evaluations
  )
  probability
}
