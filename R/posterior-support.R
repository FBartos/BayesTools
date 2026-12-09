# ============================================================================ #
# posterior-support.R
# ============================================================================ #
#
# Internal helpers for exact scalar support metadata on posterior samples.
#
# ============================================================================ #

# 'rounding': NULL, or the absolute rounding of each of the 'bounds' computed
# as an affine image (.posterior_support_transform()), within which a point
# hypothesis is read at that bound (.posterior_support_null_value()).
.posterior_support_new <- function(bounds, points = numeric(), exact = TRUE,
                                   source = NULL, type = NULL, rounding = NULL){

  bounds <- .posterior_support_parse_bounds(bounds)
  if(is.null(bounds)){
    stop("'bounds' must be an ordered numeric vector of length 2.", call. = FALSE)
  }
  points <- .posterior_support_parse_points(points)
  if(is.null(points)){
    stop("'points' must be a numeric vector.", call. = FALSE)
  }
  type <- .posterior_support_parse_type(type, bounds, points)
  if(is.null(type)){
    stop("'type' must be one of 'interval', 'points', or 'mixed'.",
         call. = FALSE)
  }

  out <- list(
    bounds = bounds,
    points = points,
    exact  = isTRUE(exact),
    source = source,
    type   = type
  )
  out$rounding <- rounding
  class(out) <- c("BayesTools_posterior_support", "list")

  out
}

# The value at which the posterior density is evaluated for the point
# hypothesis 'value' with the exact support 'bounds': the bound at which the
# prior ordinate reads it (.prior_density_at_end(), with the 'rounding' of a
# bound computed as an affine image), and otherwise the value itself.
.posterior_support_null_value <- function(bounds, value, rounding = NULL){

  if(is.null(bounds)){
    return(value)
  }
  at <- .prior_density_at_end(bounds, value, if(is.null(rounding)) 0 else rounding)
  if(any(at)) bounds[which(at)[1L]] else value
}

.posterior_support_parse_bounds <- function(bounds){

  if(!is.numeric(bounds) || length(bounds) != 2L || anyNA(bounds)){
    return(NULL)
  }

  bounds <- as.numeric(bounds)
  if(bounds[1] > bounds[2]){
    return(NULL)
  }

  bounds
}

.posterior_support_parse_points <- function(points){

  if(is.null(points)){
    return(numeric())
  }
  if(!is.numeric(points)){
    return(NULL)
  }

  points <- as.numeric(points)
  points <- points[is.finite(points)]
  unique(points)
}

.posterior_support_parse_type <- function(type, bounds, points){

  if(is.null(type)){
    if(length(points) > 0L &&
       all(is.finite(bounds)) &&
       all(range(points) == bounds)){
      return("points")
    }
    return("interval")
  }

  if(!is.character(type) || length(type) != 1L || is.na(type)){
    return(NULL)
  }
  type <- tryCatch(
    match.arg(type, c("interval", "points", "mixed")),
    error = function(e) NULL
  )
  if(is.null(type)){
    return(NULL)
  }

  if(identical(type, "points") && length(points) == 0L){
    return(NULL)
  }

  type
}

.posterior_support_has_interval <- function(support){

  support <- .posterior_support_from_attribute(support)
  if(is.null(support)){
    return(FALSE)
  }

  is.null(support$type) ||
    support$type %in% c("interval", "mixed")
}

#' @title Posterior support metadata
#'
#' @description Constructs exact support metadata of a scalar posterior
#' distribution, for the \code{support} metadata of posterior samples
#' ([posterior_metadata()]) and the \code{support} of
#' \code{\link{posterior_density_attribute}()}.
#'
#' @param bounds numeric vector \code{c(lower, upper)} with
#' \code{lower <= upper}; bounds may be infinite.
#' @param points optional finite numeric vector of point-support locations.
#' @param type support type: \code{"interval"}, \code{"points"}, or
#' \code{"mixed"}. If \code{NULL}, \code{"points"} is used when the finite
#' \code{bounds} are exactly (not up to a tolerance) the range of
#' \code{points} and \code{"interval"} otherwise.
#' @param exact whether \code{bounds} and \code{points} describe the true
#' support. Set \code{exact = FALSE} for plotting or integration limits;
#' non-exact support is not used to exclude a null hypothesis value or to
#' reflect a kernel density estimate.
#' @param source optional label of the source of the support metadata.
#'
#' @details Posterior support metadata must be created with this constructor
#' or by a BayesTools posterior producer; other objects stored as support
#' metadata are rejected with an error. An unclassed list of such objects,
#' named by column, can hold the support of several columns.
#'
#' @return A \code{BayesTools_posterior_support} object.
#'
#' @seealso [posterior_density_attribute()]
#'
#' @examples
#' posterior_support_attribute(c(0, Inf))
#' posterior_support_attribute(c(0, 1), points = c(0, 1), type = "points")
#'
#' @export
posterior_support_attribute <- function(bounds, points = NULL, type = NULL,
                                        exact = TRUE, source = NULL){

  check_real(bounds, "bounds", check_length = 2, allow_NA = FALSE)
  if(bounds[1] > bounds[2]){
    stop("'bounds' must be ordered: the lower bound cannot exceed the upper bound.",
         call. = FALSE)
  }
  check_real(points, "points", check_length = 0, allow_NULL = TRUE,
             allow_NA = FALSE)
  if(any(!is.finite(points))){
    stop("'points' must be finite.", call. = FALSE)
  }
  if(length(points) > 0L && (any(points < bounds[1L]) || any(points > bounds[2L]))){
    stop("'points' must lie within 'bounds'.", call. = FALSE)
  }
  check_char(type, "type", allow_values = c("interval", "points", "mixed"),
             allow_NULL = TRUE, allow_NA = FALSE)
  if(identical(type, "points") && length(points) == 0L){
    stop("'type = \"points\"' requires 'points'.", call. = FALSE)
  }
  check_bool(exact, "exact")
  check_char(source, "source", allow_NULL = TRUE, allow_NA = FALSE)

  .posterior_support_new(
    bounds = bounds,
    points = if(is.null(points)) numeric() else points,
    exact  = exact,
    source = source,
    type   = type
  )
}

.posterior_support_from_attribute <- function(support){

  if(is.null(support)){
    return(NULL)
  }

  if(inherits(support, "BayesTools_posterior_support")){
    bounds <- .posterior_support_parse_bounds(support$bounds)
    points <- .posterior_support_parse_points(support$points)
    type   <- if(is.null(bounds) || is.null(points)){
      NULL
    }else{
      .posterior_support_parse_type(support$type, bounds, points)
    }
    if(is.null(type)){
      stop(
        "Posterior support metadata is invalid: it needs ordered numeric ",
        "'bounds', numeric 'points', and a 'type' of 'interval', 'points', or 'mixed'.",
        call. = FALSE
      )
    }
    support$type <- type
    return(support)
  }

  # an unclassed list of supports keyed by column carries no single support
  if(.posterior_metadata_is_container(support)){
    return(NULL)
  }

  stop(
    "Posterior support metadata must be created with 'posterior_support_attribute()'.",
    call. = FALSE
  )
}

.posterior_support_source_is_raw_prior <- function(source){

  if(is.null(source)){
    return(FALSE)
  }
  source <- as.character(source)
  source <- source[!is.na(source) & nzchar(source)]
  if(length(source) == 0L){
    return(FALSE)
  }

  all(source %in% c("prior", "prior_list", "weightfunction"))
}

.posterior_support_is_raw_prior <- function(support){

  direct_support <- .posterior_support_from_attribute(support)
  if(!is.null(direct_support)){
    return(.posterior_support_source_is_raw_prior(direct_support$source))
  }
  if(!is.list(support)){
    return(FALSE)
  }

  support_list <- lapply(support, .posterior_support_from_attribute)
  support_list <- support_list[!vapply(support_list, is.null, logical(1))]
  if(length(support_list) == 0L){
    return(FALSE)
  }

  all(vapply(
    support_list,
    function(x) .posterior_support_source_is_raw_prior(x$source),
    logical(1)
  ))
}

.posterior_support_set <- function(x, support){

  if(is.null(support)){
    x <- .bt_meta_set(x, "support", NULL)
    return(x)
  }

  x <- .bt_meta_set(x, "support", support)
  x
}

.posterior_support_drop <- function(x, recursive = FALSE){

  x <- .bt_meta_set(x, "support", NULL)

  if(isTRUE(recursive) && is.list(x)){
    x_attributes <- attributes(x)
    for(i in seq_along(x)){
      x[[i]] <- .posterior_support_drop(x[[i]], recursive = TRUE)
    }
    attributes(x) <- x_attributes
    x <- .bt_meta_set(x, "support", NULL)
  }

  x
}

.posterior_support_get <- function(x, name = NULL){

  support <- .bt_meta_get(x, "support")
  if(is.null(support)){
    return(NULL)
  }

  if(!is.null(name) && .posterior_metadata_is_container(support)){
    return(.posterior_support_from_attribute(support[[name]]))
  }

  .posterior_support_from_attribute(support)
}

.posterior_support_bounds <- function(x, name = NULL, exact_only = TRUE,
                                      interval_only = FALSE){

  support <- .posterior_support_get(x, name = name)
  if(is.null(support)){
    return(NULL)
  }
  if(isTRUE(exact_only) && !isTRUE(support$exact)){
    return(NULL)
  }
  if(isTRUE(interval_only) && !.posterior_support_has_interval(support)){
    return(NULL)
  }

  support$bounds
}

.posterior_support_bounds_contains_value <- function(bounds, value, rounding = NULL){

  bounds <- .posterior_support_parse_bounds(bounds)
  if(is.null(bounds) || length(value) != 1L || !is.finite(value)){
    return(NA)
  }
  value <- .posterior_support_null_value(bounds, value, rounding)

  lower_contains <- !is.finite(bounds[1]) || value >= bounds[1]
  upper_contains <- !is.finite(bounds[2]) || value <= bounds[2]

  lower_contains && upper_contains
}

.posterior_support_contains_value <- function(support, value,
                                              exact_only = TRUE){

  support <- .posterior_support_from_attribute(support)
  if(is.null(support)){
    return(NA)
  }
  if(isTRUE(exact_only) && !isTRUE(support$exact)){
    return(NA)
  }

  if(!.posterior_support_has_interval(support)){
    points <- support$points
    if(length(points) == 0L || length(value) != 1L || !is.finite(value)){
      return(NA)
    }
    return(any(points == value))
  }

  .posterior_support_bounds_contains_value(
    support$bounds,
    value    = value,
    rounding = support$rounding
  )
}

.posterior_support_excludes_value <- function(support, value,
                                              exact_only = TRUE){

  identical(
    .posterior_support_contains_value(
      support,
      value      = value,
      exact_only = exact_only
    ),
    FALSE
  )
}

.posterior_support_bounds_connected <- function(bounds){

  if(is.null(bounds) || nrow(bounds) <= 1L){
    return(TRUE)
  }

  bounds <- bounds[order(bounds[, 1], bounds[, 2]), , drop = FALSE]
  current_upper <- bounds[1, 2]

  for(i in 2:nrow(bounds)){
    if(is.finite(current_upper) && is.finite(bounds[i, 1])){
      if(bounds[i, 1] > current_upper){
        return(FALSE)
      }
    }else if(is.infinite(current_upper) && current_upper < 0 &&
             !(is.infinite(bounds[i, 1]) && bounds[i, 1] < 0)){
      return(FALSE)
    }
    current_upper <- max(current_upper, bounds[i, 2])
  }

  TRUE
}

# A union or sum involving a component with unknown support (NULL) has unknown
# support; dropping the component would report the known part as exact.
.posterior_support_union <- function(supports, source = NULL){

  supports <- lapply(supports, .posterior_support_from_attribute)
  if(length(supports) == 0L || any(vapply(supports, is.null, logical(1)))){
    return(NULL)
  }

  bounds <- do.call(rbind, lapply(supports, function(support) support$bounds))
  points <- unique(unlist(lapply(supports, function(support) support$points),
                          use.names = FALSE))
  has_interval <- any(vapply(supports, .posterior_support_has_interval, logical(1)))
  has_points <- length(points) > 0L
  type <- if(has_interval && has_points){
    "mixed"
  }else if(has_interval){
    "interval"
  }else{
    "points"
  }
  exact <- all(vapply(supports, function(support) isTRUE(support$exact), logical(1)))
  if(has_interval){
    # a support without an interval covers only its points, not their hull: its
    # points enter individually, so a point outside the interval union (or a
    # gap between points and intervals) leaves the union inexact
    interval_bounds <- do.call(rbind, lapply(supports, function(support){
      if(.posterior_support_has_interval(support)) support$bounds else cbind(support$points, support$points)
    }))
    exact <- exact && .posterior_support_bounds_connected(interval_bounds)
  }

  .posterior_support_new(
    bounds = c(min(bounds[, 1], na.rm = TRUE), max(bounds[, 2], na.rm = TRUE)),
    points = points,
    exact  = exact,
    source = source,
    type   = type
  )
}

.posterior_support_sum <- function(supports, source = NULL){

  supports <- lapply(supports, .posterior_support_from_attribute)
  if(length(supports) == 0L || any(vapply(supports, is.null, logical(1)))){
    return(NULL)
  }

  bounds <- do.call(rbind, lapply(supports, function(support) support$bounds))
  points <- numeric()
  point_lists <- lapply(supports, function(support) support$points)
  if(all(vapply(point_lists, length, integer(1)) > 0L)){
    point_grid <- expand.grid(point_lists)
    points <- rowSums(point_grid)
  }
  has_interval <- any(vapply(supports, .posterior_support_has_interval, logical(1)))
  has_points <- length(points) > 0L
  type <- if(has_interval && has_points){
    "mixed"
  }else if(has_interval){
    "interval"
  }else{
    "points"
  }
  exact <- all(vapply(supports, function(support) isTRUE(support$exact), logical(1)))
  if(has_interval && any(vapply(
    supports,
    function(support) !.posterior_support_has_interval(support) &&
      length(support$points) > 1L,
    logical(1)
  ))){
    exact <- FALSE
  }

  .posterior_support_new(
    bounds = c(sum(bounds[, 1]), sum(bounds[, 2])),
    points = points,
    exact  = exact,
    source = source,
    type   = type
  )
}

.posterior_support_scale <- function(support, weight, source = NULL){

  support <- .posterior_support_from_attribute(support)
  if(is.null(support)){
    return(NULL)
  }

  if(weight == 0){
    return(.posterior_support_new(c(0, 0), points = 0, source = source,
                                  type = "points"))
  }

  bounds <- weight * support$bounds
  points <- weight * support$points

  .posterior_support_new(
    bounds = range(bounds),
    points = points,
    exact  = support$exact,
    source = source,
    type   = support$type
  )
}

.posterior_support_transform <- function(support, transformation,
                                         transformation_arguments = NULL){

  support <- .posterior_support_from_attribute(support)
  if(is.null(support) || is.null(transformation)){
    return(support)
  }

  if(!is.character(transformation) || length(transformation) != 1L){
    return(NULL)
  }
  if(!transformation %in% c("lin", "exp_lin", "tanh", "exp")){
    return(NULL)
  }
  if(!.posterior_support_transform_is_valid(transformation, transformation_arguments)){
    return(NULL)
  }

  # A finite exact bound whose image is an infinite mathematical limit takes the
  # infinite bound (the source zero of a decreasing 'exp_lin' maps to Inf, as for
  # the prior density); other finite bounds with non-representable images are
  # refused by the check.
  transformed_bounds <- rep(NA_real_, 2L)
  limit_bounds <- rep(FALSE, 2L)
  if(identical(transformation, "exp_lin")){
    arguments <- .density.prior_transformation_named_arguments(
      transformation, transformation_arguments
    )
    if(length(arguments$a) == 1L && length(arguments$b) == 1L &&
       is.finite(arguments$a) && is.finite(arguments$b) && arguments$b < 0){
      limit_bounds <- support$bounds == 0
      transformed_bounds[limit_bounds] <- Inf
    }
  }
  if(any(!limit_bounds)){
    transformed_bounds[!limit_bounds] <- suppressWarnings(.density.prior_transformation_checked_x(
      support$bounds[!limit_bounds],
      transformation,
      transformation_arguments
    ))
  }
  if(length(transformed_bounds) != 2L || anyNA(transformed_bounds)){
    return(NULL)
  }
  # the image a + b s of a bound carries the rounding of its terms, as for the
  # prior ordinate (.prior_density_affine_rounding())
  rounding <- if(identical(transformation, "lin")){
    arguments <- .density.prior_transformation_named_arguments(transformation, transformation_arguments)
    .prior_density_affine_rounding(arguments$a, arguments$b, support$bounds)[order(transformed_bounds)]
  }

  transformed_points <- numeric()
  if(length(support$points) > 0L){
    transformed_points <- suppressWarnings(.density.prior_transformation_checked_x(
      support$points,
      transformation,
      transformation_arguments
    ))
    transformed_points <- transformed_points[is.finite(transformed_points)]
  }

  .posterior_support_new(
    bounds   = range(transformed_bounds),
    points   = transformed_points,
    exact    = support$exact,
    source   = support$source,
    type     = support$type,
    rounding = rounding
  )
}

.posterior_support_transform_is_valid <- function(transformation,
                                                  transformation_arguments = NULL){

  if(transformation %in% c("lin", "exp_lin")){
    b <- .posterior_support_transform_argument(
      transformation_arguments,
      name    = "b",
      default = 1
    )
    if(!is.finite(b) || b == 0){
      return(FALSE)
    }
  }

  TRUE
}

.posterior_support_transform_argument <- function(transformation_arguments,
                                                  name,
                                                  default){

  if(is.null(transformation_arguments) ||
     is.null(transformation_arguments[[name]])){
    return(default)
  }

  value <- transformation_arguments[[name]]
  if(!is.numeric(value) || length(value) != 1L || anyNA(value)){
    return(NA_real_)
  }

  as.numeric(value)
}

.posterior_support_point <- function(value, source = NULL){

  .posterior_support_new(
    c(value, value),
    points = value,
    source = source,
    type   = "points"
  )
}

.posterior_support_positive_prior_indices <- function(priors){

  if(is.null(priors) || !is.list(priors)){
    return(NULL)
  }

  weights <- NULL
  if(is.prior.mixture(priors)){
    weights <- attr(priors, "prior_weights", exact = TRUE)
  }else if(!is.prior(priors)){
    if(all(vapply(priors, is.prior, logical(1)))){
      return(which(is.finite(vapply(priors, .prior_model_log_weight, numeric(1)))))
    }
    weights <- vapply(priors, function(prior){
      if(!is.prior(prior)){
        return(NA_real_)
      }
      weight <- .prior_model_weight(prior)
      if(!is.numeric(weight) || length(weight) != 1L){
        return(NA_real_)
      }
      as.numeric(weight)
    }, numeric(1))
  }

  if(is.null(weights) || length(weights) != length(priors)){
    return(seq_along(priors))
  }

  which(is.finite(weights) & weights > 0)
}

# The states a Bernoulli prior can take: a probability of exactly 0 or 1 makes
# the other state impossible, so it is not declared as support; an expression
# probability keeps both.
.posterior_support_bernoulli_states <- function(prior){

  probability <- prior$parameters[["probability"]]
  if(is.numeric(probability) && length(probability) == 1L){
    if(isTRUE(probability == 0)){
      return(0)
    }
    if(isTRUE(probability == 1)){
      return(1)
    }
  }

  c(0, 1)
}

.posterior_support_from_prior <- function(prior, source = "prior"){

  if(is.null(prior)){
    return(NULL)
  }
  if(is.prior.none(prior)){
    return(.posterior_support_new(c(0, 0), points = 0, source = source,
                                  type = "points"))
  }
  if(is.prior.spike_and_slab(prior)){
    # an inclusion prior that allows one state (a point or a Bernoulli at 0
    # or 1) gives the support of that state alone
    state <- .get_spike_and_slab_inclusion_state(prior)
    if(identical(state, 0)){
      spike <- which(attr(prior, "components", exact = TRUE) == "null")
      return(.posterior_support_from_prior(prior[[spike]], source))
    }
    if(identical(state, 1)){
      return(.posterior_support_from_prior(.get_spike_and_slab_variable(prior), source))
    }
    variable_support <- .posterior_support_from_prior(
      .get_spike_and_slab_variable(prior),
      source = source
    )
    return(.posterior_support_union(list(
      .posterior_support_new(c(0, 0), points = 0, source = source,
                             type = "points"),
      variable_support
    ), source = source))
  }
  if(is.prior.mixture(prior)){
    positive_indices <- .posterior_support_positive_prior_indices(prior)
    return(.posterior_support_union(
      lapply(prior[positive_indices], .posterior_support_from_prior, source = source),
      source = source
    ))
  }
  if(is.prior.point(prior) && !is.prior.vector(prior)){
    location <- prior$parameters[["location"]]
    if(!is.numeric(location) || length(location) != 1L || !is.finite(location)){
      # an expression location is a derived value with unknown support
      return(NULL)
    }
    return(.posterior_support_new(
      c(location, location),
      points = location,
      source = source,
      type   = "points"
    ))
  }
  if(is.prior.discrete(prior)){
    support <- switch(
      prior[["distribution"]],
      "bernoulli" = .posterior_support_bernoulli_states(prior),
      numeric()
    )
    support <- support[
      support >= prior$truncation[["lower"]] &
        support <= prior$truncation[["upper"]]
    ]
    if(length(support) == 0L){
      return(NULL)
    }
    return(.posterior_support_new(
      range(support),
      points = support,
      source = source,
      type   = "points"
    ))
  }
  if(is.prior.weightfunction(prior)){
    return(.posterior_support_union(
      lapply(
        .weightfunction_marginal_components(prior),
        function(component) .posterior_support_from_weightfunction_component(component, source)
      ),
      source = source
    ))
  }
  if(is_prior_phacking(prior) || is_prior_bias(prior)){
    return(NULL)
  }
  if(is.prior.simple(prior) || is.prior.improper(prior)){
    bounds <- c(prior$truncation[["lower"]], prior$truncation[["upper"]])
    return(.posterior_support_new(bounds, source = source, type = "interval"))
  }
  if(is.prior.simplex(prior)){
    return(.posterior_support_new(c(0, 1), source = source,
                                  type = "interval"))
  }
  if(is.prior.vector(prior)){
    if(is.prior.point(prior)){
      location <- prior$parameters[["location"]]
      if(!is.numeric(location) || length(location) != 1L){
        return(NULL)
      }
      return(.posterior_support_point(location, source = source))
    }
    return(.posterior_support_new(c(-Inf, Inf), source = source,
                                  type = "interval"))
  }

  NULL
}

.posterior_support_from_prior_list <- function(priors, source = "prior_list"){

  if(is.null(priors)){
    return(NULL)
  }
  if(is.prior(priors)){
    return(.posterior_support_from_prior(priors, source = source))
  }
  if(!is.list(priors)){
    return(NULL)
  }

  positive_indices <- .posterior_support_positive_prior_indices(priors)
  .posterior_support_union(
    lapply(priors[positive_indices], .posterior_support_from_prior, source = source),
    source = source
  )
}

.posterior_support_set_from_prior_list <- function(samples, priors,
                                                   source = "prior_list"){

  support <- .posterior_support_from_prior_list(priors, source = source)
  .posterior_support_set(samples, support)
}

.posterior_support_set_columns_from_prior_list <- function(samples, priors,
                                                           column_names = colnames(samples),
                                                           source = "prior_list"){

  support <- .posterior_support_from_prior_list(priors, source = source)
  if(is.null(support)){
    return(.posterior_support_set(samples, NULL))
  }
  if(is.null(column_names)){
    return(.posterior_support_set(samples, support))
  }

  samples <- .bt_meta_set(samples, "support", stats::setNames(
    rep(list(support), length(column_names)),
    column_names
  ))
  samples
}

.posterior_support_from_weightfunction_component <- function(component,
                                                             source = "weightfunction"){

  bounds <- .density.prior_weightfunction_component_bounds(component)
  points <- if(identical(component$type, "point")) component$location else numeric()

  .posterior_support_new(
    bounds = bounds,
    points = points,
    source = source,
    type   = if(identical(component$type, "point")) "points" else "interval"
  )
}

.posterior_support_weightfunction_columns <- function(priors, omega_context,
                                                      source = "weightfunction"){

  if(is.null(omega_context)){
    return(NULL)
  }
  if(is.prior(priors)){
    priors <- list(priors)
  }
  if(!is.list(priors)){
    return(NULL)
  }

  omega_names <- omega_context$names
  out <- vector("list", length(omega_names))
  names(out) <- omega_names

  for(bin_i in seq_along(omega_names)){
    bin_supports <- list()
    for(prior_i in .posterior_support_positive_prior_indices(priors)){
      prior <- priors[[prior_i]]
      if(.is_prior_weightfunction_null(prior)){
        bin_supports[[length(bin_supports) + 1L]] <-
          .posterior_support_new(c(1, 1), points = 1, source = source,
                                 type = "points")
      }else if(is.prior.weightfunction(prior)){
        components <- .weightfunction_marginal_components(prior)
        component_i <- omega_context$mapping[[prior_i]][bin_i]
        if(length(component_i) == 1L && !is.na(component_i)){
          bin_supports[[length(bin_supports) + 1L]] <-
            .posterior_support_from_weightfunction_component(
              components[[component_i]],
              source = source
            )
        }
      }
    }
    out[[bin_i]] <- .posterior_support_union(bin_supports, source = source)
  }

  out
}

.posterior_support_set_weightfunction_columns <- function(samples, priors,
                                                          omega_context,
                                                          source = "weightfunction"){

  support <- .posterior_support_weightfunction_columns(
    priors        = priors,
    omega_context = omega_context,
    source        = source
  )
  if(is.null(support)){
    return(samples)
  }

  .posterior_support_set(samples, support)
}

.posterior_support_group_full_weights <- function(group){

  prior <- group$prior
  K <- prior$parameters[["K"]]
  if(!is.numeric(K) || length(K) != 1L || is.na(K) || K < 1L){
    return(NULL)
  }
  K <- as.integer(K)

  indices <- group$indices
  weights <- group$weights
  if(length(indices) != length(weights) || anyNA(indices) ||
     any(indices < 1L | indices > K)){
    return(NULL)
  }

  full_weights <- numeric(K)
  full_weights[indices] <- as.numeric(weights)
  full_weights
}

.posterior_support_group_simplex <- function(group, source = "linear_prior"){

  full_weights <- .posterior_support_group_full_weights(group)
  if(is.null(full_weights) || any(!is.finite(full_weights))){
    return(NULL)
  }

  bounds <- range(full_weights)
  if(bounds[1] == bounds[2]){
    return(.posterior_support_point(bounds[1], source = source))
  }

  .posterior_support_new(bounds, source = source, type = "interval")
}

.posterior_support_group_vector_point <- function(group, source = "linear_prior"){

  location <- group$prior$parameters[["location"]]
  if(!is.numeric(location) || anyNA(location)){
    return(NULL)
  }

  weights <- as.numeric(group$weights)
  indices <- group$indices
  if(length(weights) != length(indices) || anyNA(indices)){
    return(NULL)
  }

  if(length(location) == 1L){
    value <- sum(weights) * location
  }else{
    if(any(indices < 1L | indices > length(location))){
      return(NULL)
    }
    value <- sum(weights * location[indices])
  }

  .posterior_support_point(value, source = source)
}

# Support of a linear combination 'group$weights' of the coefficients of an
# ordered prior. The coefficients of a slice are its total times the shares
# (convex weights) of the ordered factors, so the combination is
# sum_s total_s * u_s, where u_s is a convex combination of the weights of the
# slice. A slice whose weights are equal (u_s is that weight, e.g. the top level
# of a cumulative contrast, which equals the total) or whose allocations are
# fixed (u_s is their sum) is the scaled support of its total, exact when the
# total's is. Any other slice is bounded by the weights of its coefficients:
# the support is then a hull of the total's bounds, not exact. The totals of
# the slices are independent unless the total is a mixture (one component for
# all slices).
.posterior_support_group_ordered <- function(group, source = "linear_prior"){

  prior <- group$prior
  metadata <- attr(prior, "ordered_metadata", exact = TRUE)
  if(is.null(metadata) || length(group$columns) != metadata$coefficient_dim){
    return(NULL)
  }
  total <- .posterior_support_from_prior(prior$total, source = source)
  if(is.null(total)){
    return(NULL)
  }

  weights <- numeric(metadata$coefficient_dim)
  weights[group$indices] <- as.numeric(group$weights)

  slices <- lapply(seq_len(metadata$theta_dim), function(slice){
    coefficients <- which(metadata$slice_index == slice)
    slice_weights <- weights[coefficients]
    # the multiplier of the total when the allocations of the slice are fixed
    shares <- rep(1, length(coefficients))
    for(factor_term in metadata$ordered_terms){
      allocation <- .prior_ordered_allocation_for_coefficient(metadata, factor_term, slice)
      shares <- if(identical(allocation$spec$type, "fixed")){
        shares * allocation$spec$weights[metadata$coefficient_grid[[factor_term]][coefficients]]
      }else{
        NA_real_
      }
    }
    multiplier <- if(!anyNA(shares)){
      sum(slice_weights * shares)
    }else if(all(total$bounds == 0)){
      0
    }else if(all(slice_weights == slice_weights[1L])){
      slice_weights[1L]
    }else{
      NULL
    }
    if(!is.null(multiplier)){
      return(.posterior_support_scale(total, multiplier, source = source))
    }

    corners <- c(total$bounds[1L], total$bounds[2L]) %o% range(slice_weights)
    corners[is.nan(corners)] <- 0
    .posterior_support_new(range(corners), exact = FALSE, source = source,
                           type = "interval")
  })

  support <- .posterior_support_sum(slices, source = source)
  # the slices of a mixture total share its component: their sum is exact only
  # within a component (the total localized to it) or for a single active slice
  active <- vapply(seq_len(metadata$theta_dim), function(slice){
    any(weights[metadata$slice_index == slice] != 0)
  }, logical(1))
  if(!is.null(support) && sum(active) > 1L && .posterior_components_is_mixture(prior$total)){
    support$exact <- FALSE
  }

  support
}

# The support of the coordinates 'coordinates' (every coordinate when NULL)
# of an ordered prior with bound metadata: each coordinate is the total of its
# slice times its shares (.prior_ordered_coefficient_expression()), whose
# support .posterior_support_group_ordered() gives for a unit weight (the
# scaled support of the total for fixed shares, a hull with zero for Dirichlet
# shares), and several coordinates give their union. NULL when the metadata or
# the support of the total is not known (a point total at an expression).
.posterior_support_ordered_coordinates <- function(prior, coordinates = NULL, source = "prior"){

  metadata <- attr(prior, "ordered_metadata", exact = TRUE)
  if(!is.prior.ordered(prior) || is.null(metadata)){
    return(NULL)
  }
  dimension <- metadata$coefficient_dim
  if(is.null(coordinates)){
    coordinates <- seq_len(dimension)
  }
  if(length(coordinates) == 0L || any(coordinates < 1L | coordinates > dimension)){
    return(NULL)
  }

  .posterior_support_union(lapply(coordinates, function(coordinate){
    .posterior_support_group_ordered(
      list(prior = prior, columns = seq_len(dimension), indices = coordinate, weights = 1),
      source = source
    )
  }), source = source)
}

.posterior_support_group_linear <- function(group, source = "linear_prior"){

  prior <- group$prior
  weights <- group$weights

  if(is.prior.none(prior)){
    return(.posterior_support_new(c(0, 0), points = 0, source = source,
                                  type = "points"))
  }
  if(is.prior.spike_and_slab(prior)){
    # (as .posterior_support_from_prior())
    state <- .get_spike_and_slab_inclusion_state(prior)
    if(identical(state, 0)){
      spike <- which(attr(prior, "components", exact = TRUE) == "null")
      spike_group <- group
      spike_group$prior <- prior[[spike]]
      return(.posterior_support_group_linear(spike_group, source = source))
    }
    if(identical(state, 1)){
      variable_group <- group
      variable_group$prior <- .get_spike_and_slab_variable(prior)
      return(.posterior_support_group_linear(variable_group, source = source))
    }
    variable_group <- group
    variable_group$prior <- .get_spike_and_slab_variable(prior)
    return(.posterior_support_union(list(
      .posterior_support_new(c(0, 0), points = 0, source = source,
                             type = "points"),
      .posterior_support_group_linear(variable_group, source = source)
    ), source = source))
  }
  if(is.prior.mixture(prior)){
    positive_indices <- .posterior_support_positive_prior_indices(prior)
    return(.posterior_support_union(lapply(prior[positive_indices], function(component){
      component_group <- group
      component_group$prior <- component
      .posterior_support_group_linear(component_group, source = source)
    }), source = source))
  }
  if(is.prior.ordered(prior)){
    return(.posterior_support_group_ordered(group, source = source))
  }
  if(is.prior.vector(prior) && !is.prior.treatment(prior) && !is.prior.independent(prior)){
    if(is.prior.simplex(prior)){
      return(.posterior_support_group_simplex(group, source = source))
    }
    if(is.prior.point(prior)){
      return(.posterior_support_group_vector_point(group, source = source))
    }
    return(.posterior_support_new(c(-Inf, Inf), source = source,
                                  type = "interval"))
  }

  .posterior_support_sum(lapply(weights, function(weight){
    .posterior_support_scale(
      .posterior_support_from_prior(prior, source = source),
      weight,
      source = source
    )
  }), source = source)
}

# Support of log(X) from the support of X (the log source of a log-intercept
# formula): the bounds are mapped (a zero lower bound to -Inf) and the points
# as well; NULL when the support reaches below zero or has a point at zero.
.posterior_support_log <- function(support){

  support <- .posterior_support_from_attribute(support)
  if(is.null(support) || support$bounds[1L] < 0 || any(support$points <= 0)){
    return(NULL)
  }

  .posterior_support_new(
    bounds = c(if(support$bounds[1L] == 0) -Inf else log(support$bounds[1L]),
               log(support$bounds[2L])),
    points = log(support$points),
    exact  = support$exact,
    source = support$source,
    type   = support$type
  )
}

# Support of the combination 'weights' of the terms of 'prior_list'; a term
# whose 'source_transforms' entry is "log" enters through its log.
.posterior_support_from_prior_list_weights <- function(prior_list, weights,
                                                       source = "linear_prior",
                                                       source_transforms = NULL){

  if(is.null(names(weights))){
    return(NULL)
  }
  weights <- weights[is.finite(weights)]
  weights <- weights[weights != 0]
  if(length(weights) == 0L){
    return(.posterior_support_new(c(0, 0), points = 0, source = source,
                                  type = "points"))
  }

  groups <- .prior_linear_weight_groups(prior_list, weights)
  .posterior_support_sum(
    lapply(groups, function(group){
      transforms <- if(is.null(source_transforms)){
        NA_character_
      }else{
        unname(source_transforms[names(group$weights)])
      }
      if(all(is.na(transforms))){
        return(.posterior_support_group_linear(group, source = source))
      }
      if(length(group$weights) != 1L || !identical(transforms, "log")){
        return(NULL)
      }
      .posterior_support_scale(
        .posterior_support_log(.posterior_support_from_prior(group$prior, source = source)),
        group$weights[[1L]],
        source = source
      )
    }),
    source = source
  )
}

.posterior_support_from_prior_context_weights <- function(context, weights,
                                                          output_transformation = NULL,
                                                          output_transformation_arguments = NULL,
                                                          source_transforms = NULL){

  if(is.null(context)){
    return(NULL)
  }

  if(!is.null(dim(weights))){
    supports <- lapply(seq_len(nrow(weights)), function(row_i){
      .posterior_support_from_prior_context_weights(
        context                         = context,
        weights                         = weights[row_i, ],
        output_transformation           = output_transformation,
        output_transformation_arguments = output_transformation_arguments,
        source_transforms               = source_transforms
      )
    })
    return(.posterior_support_union(supports, source = "linear_prior_rows"))
  }

  if(length(context$transforms) || identical(context$linear_weight_space, "formula_contribution")){
    route <- .prior_density_route_context(context, weights, source_transforms,
      output_transformation, output_transformation_arguments)
    return(.bt_formula_route_support(route))
  }

  if(inherits(context, "prior_density_context")){
    support <- .posterior_support_from_prior_list_weights(
      context$prior_list,
      .prior_density_context_standardized_weights(context, weights, source_transforms),
      source_transforms = source_transforms
    )
  }else if(inherits(context, "prior_density_model_mixture_context")){
    .model_probability_context_validate(context)
    model_indices <- which(is.finite(context$model_log_weights))
    supports <- lapply(model_indices, function(model_i){
      .posterior_support_from_prior_list_weights(
        .prior_density_model_prior_list(context$prior_list, model_i),
        weights,
        source_transforms = source_transforms
      )
    })
    support <- .posterior_support_union(supports, source = "linear_prior_models")
  }else if(inherits(context, "prior_density_conditional_context")){
    .model_probability_context_validate(context)
    model_indices <- which(is.finite(context$model_log_weights))
    supports <- lapply(model_indices, function(model_i){
      prior_list <- context$prior_lists[[model_i]]
      if(!is.null(context$formula_scale) && length(context$formula_scale) > 0L){
        component_context <- .prior_density_context(
          prior_list     = prior_list,
          column_names   = context$column_names,
          formula_scale  = context$formula_scale,
          n_grid         = context$n_grid,
          tail_prob      = context$tail_prob,
          formula_design = context$formula_design
        )
        return(.posterior_support_from_prior_context_weights(
          component_context, weights, source_transforms = source_transforms
        ))
      }
      .posterior_support_from_prior_list_weights(prior_list, weights,
                                                 source_transforms = source_transforms)
    })
    support <- .posterior_support_union(supports, source = "linear_prior_conditioned")
  }else{
    return(NULL)
  }

  .posterior_support_transform(
    support,
    transformation          = output_transformation,
    transformation_arguments = output_transformation_arguments
  )
}

# Rows of a linear-weight vector or matrix as named numeric vectors.
.posterior_support_weight_rows <- function(weights){

  if(is.null(dim(weights))){
    return(list(weights))
  }

  lapply(seq_len(nrow(weights)), function(row_i){
    stats::setNames(as.numeric(weights[row_i, ]), colnames(weights))
  })
}

# Exact support of each model's component of a model-mixture marginal: the
# union over the rows of 'weights' of that model's linear-combination support.
# NULL unless 'context' is a model-mixture context; the entry of a model with
# zero prior weight or unknown support is NULL.
.posterior_support_model_components <- function(context, weights,
                                                output_transformation = NULL,
                                                output_transformation_arguments = NULL,
                                                source_transforms = NULL){

  if(!inherits(context, "prior_density_model_mixture_context")){
    return(NULL)
  }

  keys <- matrix(
    seq_along(context$model_weights),
    ncol = 1L,
    dimnames = list(NULL, ".model")
  )
  .posterior_components_supports(
    context                         = context,
    keys                            = keys,
    weights                         = weights,
    output_transformation           = output_transformation,
    output_transformation_arguments = output_transformation_arguments,
    source_transforms               = source_transforms
  )
}

# Components of a mixture marginal posterior. A component is identified by a
# key: the model of a model-mixture context (column '.model'), or, for a single
# fit, the selected component of each mixture or spike-and-slab prior entering
# the quantity (one column per parameter holding the index of the component
# in the prior's component list).

.posterior_components_is_mixture <- function(x){

  is.prior(x) && (is.prior.spike_and_slab(x) || is.prior.mixture(x)) &&
    !is_prior_bias(x)
}

# An ordered prior whose total is a mixture or spike-and-slab prior: the
# component of its draws is the one that the monitored indicator of its total
# selects ("ordered_total_component"), and the key of that component names the
# ordered prior.
.posterior_components_is_ordered_mixture <- function(x){

  is.prior(x) && is.prior.ordered(x) && .posterior_components_is_mixture(x$total)
}

.posterior_components_component_prior <- function(mixture, component){

  component_i <- as.numeric(component)
  if(length(component_i) != 1L || !is.finite(component_i) ||
     component_i != round(component_i) || component_i < 1 ||
     component_i > length(mixture)){
    stop("Mixture component indices must identify one mixture component.",
         call. = FALSE)
  }

  .prior_density_copy_parent_attributes(mixture[[component_i]], mixture)
}

# Prior list of the component identified by 'key' (a named vector).
.posterior_components_prior_list <- function(context, key){

  if(".model" %in% names(key)){
    prior_list <- .prior_density_model_prior_list(context$prior_list, key[[".model"]])
  }else{
    prior_list <- context$prior_list
  }
  for(parameter in setdiff(names(key), ".model")){
    prior <- prior_list[[parameter]]
    # (a model of an ensemble whose total is no mixture has no component of it)
    if(is.na(key[[parameter]])){
      next
    }
    if(.posterior_components_is_ordered_mixture(prior)){
      prior_list[[parameter]] <- .bt_ordered_localize_total(
        prior,
        .posterior_components_component_prior(prior$total, key[[parameter]])
      )
      next
    }
    if(!.posterior_components_is_mixture(prior)){
      stop("Component keys must refer to mixture priors.", call. = FALSE)
    }
    prior_list[[parameter]] <- .posterior_components_component_prior(
      prior,
      key[[parameter]]
    )
  }

  prior_list
}

# Weights on the context's source coefficients: formula-scale transformations
# map scaled-coefficient weights to the fitted coefficients. Model-mixture
# contexts use the coefficient weights directly.
.posterior_components_source_weights <- function(context, weights,
                                                 source_transforms = NULL){

  if(inherits(context, "prior_density_context")){
    return(.prior_density_context_standardized_weights(context, weights, source_transforms))
  }
  if(inherits(context, "prior_density_conditional_context") &&
     !is.null(context$formula_scale) && length(context$formula_scale) > 0L){
    scaled_context <- .prior_density_context(
      prior_list     = context$prior_list,
      column_names   = context$column_names,
      formula_scale  = context$formula_scale,
      n_grid         = context$n_grid,
      tail_prob      = context$tail_prob,
      formula_design = context$formula_design
    )
    return(.prior_density_context_standardized_weights(scaled_context, weights,
                                                       source_transforms))
  }

  weights[weights != 0]
}

# Exact support of the linear combination 'weights' (the union over its rows)
# within each component of 'keys' (one row per component); NULL entries for
# models with zero prior weight or unknown support. Keys with a model (an
# ensemble) read the prior list of that model.
.posterior_components_supports <- function(context, keys, weights,
                                           output_transformation = NULL,
                                           output_transformation_arguments = NULL,
                                           source_transforms = NULL){

  weight_rows <- .posterior_support_weight_rows(weights)
  model_mixture <- inherits(context, "prior_density_model_mixture_context")
  if(!model_mixture && !".model" %in% colnames(keys)){
    weight_rows <- lapply(weight_rows, .posterior_components_source_weights,
                          context = context, source_transforms = source_transforms)
  }

  lapply(seq_len(nrow(keys)), function(key_i){
    key <- keys[key_i, , drop = TRUE]
    names(key) <- colnames(keys)
    if(model_mixture){
      .model_probability_validate(context$model_weights, context$model_log_weights,
        context$model_probability_declaration, normalized = TRUE)
      model_log_weight <- context$model_log_weights[key[[".model"]]]
      if(!is.finite(model_log_weight)){
        return(NULL)
      }
    }
    prior_list <- .posterior_components_prior_list(context, key)
    supports <- lapply(weight_rows, function(row_weights){
      .posterior_support_from_prior_list_weights(prior_list, row_weights,
                                                 source_transforms = source_transforms)
    })
    support <- if(length(supports) == 1L){
      supports[[1L]]
    }else{
      .posterior_support_union(supports, source = "linear_prior_rows")
    }
    .posterior_support_transform(
      support,
      transformation           = output_transformation,
      transformation_arguments = output_transformation_arguments
    )
  })
}

# Ordered parameters with a mixture total, entering the linear combination
# 'weights' (any row) in one of the 'models' of an ensemble (its model-mixture
# or conditional context). The draws of such a parameter name the component of
# the total of their model.
.posterior_components_model_mixture_parameters <- function(context, weights, models){

  weight_rows <- .posterior_support_weight_rows(weights)
  parameters <- lapply(models, function(model_i){
    prior_list <- .prior_density_model_prior_list(context$prior_list, model_i)
    lapply(weight_rows, function(row_weights){
      groups <- tryCatch(
        .prior_linear_weight_groups(prior_list, row_weights[is.finite(row_weights)]),
        error = function(e) list()
      )
      names(groups)[vapply(groups, function(group){
        .posterior_components_is_ordered_mixture(group$prior)
      }, logical(1))]
    })
  })

  unique(unlist(parameters, use.names = FALSE))
}

# Mixture parameters of a single-fit context entering the linear combination
# 'weights' (any row).
.posterior_components_mixture_parameters <- function(context, weights,
                                                    source_transforms = NULL){

  parameters <- lapply(.posterior_support_weight_rows(weights), function(row_weights){
    groups <- .prior_linear_weight_groups(
      context$prior_list,
      .posterior_components_source_weights(context, row_weights, source_transforms)
    )
    names(groups)[vapply(groups, function(group){
      .posterior_components_is_mixture(group$prior) ||
        .posterior_components_is_ordered_mixture(group$prior)
    }, logical(1))]
  })

  unique(unlist(parameters, use.names = FALSE))
}

# Per-draw component index and per-component exact supports of a mixture
# marginal posterior. 'supports[[m]]' is the support of the draws with index m
# (NULL when unknown); row m of 'keys' identifies the component.
.posterior_components_new <- function(index, supports, keys = NULL){

  if(!is.numeric(index) || anyNA(index) || any(index < 1) ||
     any(index != round(index))){
    stop("'index' must contain positive integer component indices.", call. = FALSE)
  }
  if(!is.list(supports) || length(supports) < max(c(0, index))){
    stop("'supports' must list the support of every component.", call. = FALSE)
  }
  if(!is.null(keys) && (!is.matrix(keys) || nrow(keys) != length(supports) ||
                        is.null(colnames(keys)))){
    stop("'keys' must identify every component.", call. = FALSE)
  }

  out <- list(
    index    = as.integer(index),
    supports = lapply(supports, .posterior_support_from_attribute),
    keys     = keys
  )
  class(out) <- c("BayesTools_posterior_components", "list")

  out
}

.posterior_components_get <- function(x){

  components <- .bt_meta_get(x, "components")
  if(!inherits(components, "BayesTools_posterior_components")){
    return(NULL)
  }

  components
}

.posterior_components_set <- function(x, components){

  x <- .bt_meta_set(x, "components", components)
  x
}

# Columns whose exact support the prior-density context defines: columns
# owned by a prior of the context (not, e.g., the publication-bias columns of
# a bias mixture) other than the intercepts of log-intercept formula scalings
# (their unscaled values are not linear in the fitted coefficients).
.posterior_support_context_columns <- function(context){

  prior_lists <- if(inherits(context, "prior_density_conditional_context")){
    context$prior_lists
  }else if(inherits(context, "prior_density_model_mixture_context")){
    lapply(seq_along(context$model_weights), function(model_i){
      .prior_density_model_prior_list(context$prior_list, model_i)
    })
  }else{
    list(context$prior_list)
  }
  owned <- unique(unlist(lapply(prior_lists, function(prior_list){
    lapply(names(prior_list), function(parameter){
      if(is.null(prior_list[[parameter]])){
        return(NULL)
      }
      .prior_linear_prior_columns(parameter, prior_list[[parameter]])
    })
  }), use.names = FALSE))

  log_intercepts <- character()
  if(!is.null(context$formula_scale) && length(context$formula_scale) > 0L){
    transforms <- .prior_density_context(
      prior_list    = prior_lists[[1L]],
      column_names  = context$column_names,
      formula_scale = context$formula_scale
    )$transforms
    for(transform in transforms){
      if(isTRUE(transform$log_intercept)){
        log_intercepts <- c(log_intercepts, transform$intercept)
      }
    }
  }

  setdiff(intersect(context$column_names, owned), log_intercepts)
}

.posterior_support_set_from_prior_context <- function(samples, context,
                                                      parameter = attr(samples, "parameter", exact = TRUE)){

  if(is.null(context)){
    return(samples)
  }
  column_names <- context$column_names
  if(is.null(column_names)){
    return(samples)
  }
  supported_columns <- .posterior_support_context_columns(context)

  if(!is.null(dim(samples))){
    sample_columns <- colnames(samples)
    if(is.null(sample_columns)){
      return(samples)
    }
    matched_columns <- sample_columns[sample_columns %in% supported_columns]
    if(length(matched_columns) == 0L){
      return(samples)
    }

    support <- vector("list", length(matched_columns))
    names(support) <- matched_columns
    for(column in matched_columns){
      weights <- rep(0, length(column_names))
      names(weights) <- column_names
      weights[[column]] <- 1
      available <- tryCatch(.posterior_support_from_prior_context_weights(context, weights),
        BayesTools_formula_measure_unavailable = function(e) e)
      if(inherits(available, "BayesTools_formula_measure_unavailable")){
        samples <- .bt_formula_measure_mark(samples, column, "support", available$reason)
        support[column] <- list(NULL)
      }else support[column] <- list(available)
    }
    support <- support[!vapply(support, is.null, logical(1))]
    if(length(support) == 0L){
      return(samples)
    }
    existing_support <- .bt_meta_get(samples, "support")
    if(is.list(existing_support) &&
       !inherits(existing_support, "BayesTools_posterior_support") &&
       !is.null(names(existing_support))){
      existing_support <- existing_support[
        !names(existing_support) %in% names(support)
      ]
      existing_support <- existing_support[
        !vapply(existing_support, .posterior_support_is_raw_prior, logical(1))
      ]
      support <- c(existing_support, support)
    }
    samples <- .bt_meta_set(samples, "support", support)
    return(samples)
  }

  if(is.null(parameter) || !parameter %in% supported_columns){
    return(samples)
  }

  weights <- rep(0, length(column_names))
  names(weights) <- column_names
  weights[[parameter]] <- 1
  support <- tryCatch(.posterior_support_from_prior_context_weights(context, weights),
    BayesTools_formula_measure_unavailable = function(e) e)
  if(inherits(support, "BayesTools_formula_measure_unavailable")){
    samples <- .bt_meta_set(samples, "support", NULL)
    return(.bt_formula_measure_mark(samples, parameter, "support", support$reason))
  }
  if(is.null(support)){
    return(samples)
  }
  .posterior_support_set(
    samples,
    support
  )
}

.posterior_support_for_kde <- function(samples, support = NULL,
                                       tolerance = sqrt(.Machine$double.eps)){

  if(is.null(support)){
    support <- .posterior_support_get(samples)
  }else if(is.numeric(support)){
    # internal callers pass exact interval bounds directly
    support <- .posterior_support_new(support)
  }else{
    support <- .posterior_support_from_attribute(support)
  }
  if(is.null(support) || !isTRUE(support$exact)){
    return(list(bounds = NULL, warning = NULL))
  }
  if(!.posterior_support_has_interval(support)){
    return(list(
      bounds = NULL,
      warning = "Exact posterior support metadata does not describe a continuous interval. Falling back to the standard kernel density estimate."
    ))
  }

  bounds <- support$bounds
  sample_values <- as.numeric(samples)
  sample_values <- sample_values[is.finite(sample_values)]
  if(length(sample_values) > 0L){
    scale <- max(1, abs(bounds[is.finite(bounds)]), abs(sample_values))
    tol <- tolerance * scale
    outside <- rep(FALSE, length(sample_values))
    if(is.finite(bounds[1])){
      outside <- outside | sample_values < bounds[1] - tol
    }
    if(is.finite(bounds[2])){
      outside <- outside | sample_values > bounds[2] + tol
    }
    if(any(outside)){
      return(list(
        bounds = NULL,
        warning = "Exact posterior support metadata is incompatible with the posterior samples. Falling back to the standard kernel density estimate."
      ))
    }
  }

  list(bounds = bounds, warning = NULL, rounding = support$rounding)
}
