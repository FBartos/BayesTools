.prior_linear_is_factor_prior <- function(prior){
  is.prior.factor(prior) ||
    inherits(prior, "prior.factor_mixture") ||
    inherits(prior, "prior.factor_spike_and_slab")
}

.prior_linear_prior_dimension <- function(prior){

  if(.prior_linear_is_factor_prior(prior)){
    if(!is.null(attr(prior, "K")) && !is.na(attr(prior, "K"))){
      return(attr(prior, "K"))
    }
    if(is.prior.mixture(prior)){
      factor_components <- prior[vapply(prior, function(p) is.prior.factor(p) || inherits(p, "prior.factor_spike_and_slab"), logical(1))]
      if(length(factor_components) > 0){
        return(.get_prior_factor_levels(factor_components[[1]]))
      }
    }
    return(.get_prior_factor_levels(prior))
  }

  if(is.prior.vector(prior)){
    return(prior$parameters[["K"]])
  }

  1L
}

.prior_linear_prior_columns <- function(parameter, prior){

  K <- .prior_linear_prior_dimension(prior)
  if(length(K) != 1 || is.na(K) || K <= 1){
    return(parameter)
  }

  paste0(parameter, "[", seq_len(K), "]")
}

.prior_linear_representative_prior <- function(prior){

  if(is.prior(prior)){
    return(prior)
  }

  if(is.list(prior)){
    prior <- prior[vapply(prior, is.prior, logical(1))]
    if(length(prior) > 0){
      return(prior[[1]])
    }
  }

  NULL
}

# The parameters of a prior list with a column of a nonzero finite weight, as a
# list named by parameter: the representative prior, its columns, and the
# columns with a weight (with the nonzero finite weights).
.prior_linear_active_entries <- function(prior_list, weights){

  entries <- list()
  if(is.null(names(weights))){
    return(entries)
  }

  weights <- weights[is.finite(weights)]
  weights <- weights[weights != 0]
  if(length(weights) == 0){
    return(entries)
  }

  for(parameter in names(prior_list)){
    prior <- .prior_linear_representative_prior(prior_list[[parameter]])
    if(is.null(prior)){
      next
    }
    columns <- .prior_linear_prior_columns(parameter, prior)
    present <- intersect(columns, names(weights))
    if(length(present) > 0){
      entries[[parameter]] <- list(prior = prior, columns = columns,
                                   present = present, weights = weights)
    }
  }

  entries
}

.prior_linear_active_parameters <- function(prior_list, weights){

  active <- names(.prior_linear_active_entries(prior_list, weights))
  if(is.null(active)) character() else active
}

# The sources of a linear combination (a source with a nonzero weight, and the
# 'multiply_by' owner of one) whose prior has parameters given as expressions:
# they are evaluated only by JAGS, so the combination has no R-side prior law.
# An ordered prior whose share of the combination is structurally zero is the
# point 0 and does not read its total.
.prior_linear_expression_sources <- function(prior_list, weights){

  if(is.null(names(weights)) ||
     !any(vapply(prior_list, .bt_prior_has_expression, logical(1)))){
    return(character())
  }

  active <- character()
  entries <- .prior_linear_active_entries(prior_list, weights)
  for(parameter in names(entries)){
    entry <- entries[[parameter]]
    prior <- entry$prior
    columns <- entry$columns
    present <- entry$present
    if(is.prior.ordered(prior)){
      share <- tryCatch(
        .prior_ordered_linear_share(prior, entry$weights[present], match(present, columns)),
        error = function(e) NULL
      )
      if(!is.null(share) && identical(share$type, "point") && share$scale == 0){
        next
      }
    }
    active <- c(active, parameter)
    multiply_by <- attr(prior, "multiply_by", exact = TRUE)
    if(is.character(multiply_by) && length(multiply_by) == 1L){
      active <- c(active, multiply_by)
    }
  }

  active <- intersect(unique(active), names(prior_list))
  active[vapply(prior_list[active], .bt_prior_has_expression, logical(1))]
}

# The reason (without a final period) that the prior law of a combination is
# unavailable because of the expression-valued priors of its 'sources'.
.prior_linear_expression_reason <- function(sources){

  paste0(
    if(length(sources) == 1L) "The prior of " else "The priors of ",
    paste0("'", sources, "'", collapse = ", "),
    if(length(sources) == 1L) " has" else " have",
    " parameters given as expressions, which only JAGS evaluates"
  )
}

.prior_linear_weight_groups <- function(prior_list, weights){

  if(is.null(names(weights))){
    stop("'weights' must be a named numeric vector.", call. = FALSE)
  }

  groups <- list()
  matched <- rep(FALSE, length(weights))
  names(matched) <- names(weights)

  for(parameter in names(prior_list)){
    prior <- prior_list[[parameter]]
    if(is.null(prior)){
      next
    }
    if(!is.prior(prior)){
      stop("All entries of 'prior_list' must be prior objects.", call. = FALSE)
    }

    columns <- .prior_linear_prior_columns(parameter, prior)
    present <- intersect(columns, names(weights))
    present <- present[weights[present] != 0]
    if(length(present) == 0){
      next
    }
    groups[[parameter]] <- list(
      parameter = parameter,
      prior     = prior,
      columns   = columns,
      weights   = weights[present],
      indices   = match(present, columns)
    )
    matched[present] <- TRUE
  }

  unmatched <- names(weights)[weights != 0 & !matched]
  if(length(unmatched) > 0){
    stop(
      "No prior distribution was found for coefficient column(s): '",
      paste0(unmatched, collapse = "', '"), "'.",
      call. = FALSE
    )
  }

  groups
}

.prior_linear_scalar_range <- function(prior, weight, tail_prob, source_transform = NULL){

  source_transform <- .prior_linear_source_transform(source_transform)

  if(weight == 0 || is.prior.none(prior)){
    return(c(0, 0))
  }

  if(is.prior.point(prior)){
    location <- prior$parameters[["location"]]
    if(identical(source_transform, "log")){
      if(location <= 0){
        stop("A log-transformed prior source must have positive support.", call. = FALSE)
      }
      location <- log(location)
    }
    return(rep(weight * location, 2))
  }

  if(is.prior.discrete(prior)){
    support <- switch(
      prior[["distribution"]],
      "bernoulli" = c(0, 1),
      stop("Unsupported discrete prior distribution for linear-combination densities.", call. = FALSE)
    )
    if(identical(source_transform, "log")){
      if(any(support <= 0)){
        stop("A log-transformed prior source must have positive support.", call. = FALSE)
      }
      support <- log(support)
    }
    return(range(weight * support))
  }

  if(identical(source_transform, "log")){
    # the declared support decides first: a prior that reaches below zero has
    # no positive support (its quantiles would give NaNs under log())
    if(isTRUE(prior$truncation[["lower"]] < 0)){
      stop("A log-transformed prior source must have positive support.", call. = FALSE)
    }
    prior_range <- quant(prior, c(tail_prob, 1 - tail_prob))
    if(any(!is.finite(prior_range)) || any(prior_range <= 0)){
      prior_range <- range(prior, quantiles = tail_prob)
      prior_range[prior_range <= 0] <- min(prior_range[prior_range > 0], na.rm = TRUE)
    }
    if(any(!is.finite(prior_range)) || any(prior_range <= 0)){
      stop("A log-transformed prior source must have positive support.", call. = FALSE)
    }
    prior_range <- log(prior_range)
  }else{
    prior_range <- range(prior, quantiles = tail_prob)
  }

  range(weight * prior_range)
}

.prior_linear_vector_scalar_prior <- function(prior, weights){

  weights <- as.numeric(weights)
  if(anyNA(weights)){
    stop("The 'weights' must be defined.", call. = FALSE)
  }
  max_weight <- max(0, abs(weights))

  if(max_weight == 0){
    return(prior("point", list(location = 0)))
  }

  weight_sum <- sum(weights)
  project_location <- function(location){

    if(is.numeric(location) && length(location) == 1L &&
       is.finite(location) && all(is.finite(weights))){
      if(location == 0){
        return(0)
      }
      if(!is.finite(weight_sum)){
        return(sum(weights * location))
      }
    }
    weight_sum * location
  }

  if(is.prior.point(prior)){
    location <- prior$parameters[["location"]]
    return(prior("point", list(location = project_location(location))))
  }

  relative_norm <- sqrt(sum((weights / max_weight)^2))
  prior_scale <- switch(prior[["distribution"]],
    "mnormal" = prior$parameters[["sd"]],
    "mt" = prior$parameters[["scale"]]
  )
  base_scale <- max_weight * prior_scale
  scalar_scale <- base_scale * relative_norm
  if(length(prior_scale) == 1L && base_scale < .Machine$double.xmin){
    scalar_scale <- exp(log(max_weight) + log(relative_norm) + log(prior_scale))
  }

  switch(
    prior[["distribution"]],
    "mnormal" = prior(
      "normal",
      list(
        mean = project_location(prior$parameters[["mean"]]),
        sd   = scalar_scale
      )
    ),
    "mt" = prior(
      "t",
      list(
        location = project_location(prior$parameters[["location"]]),
        scale    = scalar_scale,
        df       = prior$parameters[["df"]]
      )
    ),
    "mpoint" = prior(
      "point",
      list(location = project_location(prior$parameters[["location"]]))
    ),
    stop("Unsupported vector prior distribution for linear-combination densities.", call. = FALSE)
  )
}

.prior_linear_group_range <- function(group, tail_prob, source_transforms = NULL){

  prior <- group$prior
  weights <- group$weights
  source_transforms <- if(is.null(source_transforms)){
    rep(NA_character_, length(weights))
  }else{
    source_transforms[names(weights)]
  }

  if(is.prior.none(prior)){
    return(c(0, 0))
  }

  if(is.prior.ordered(prior)){
    return(.prior_ordered_linear_range(
      ordered_prior = prior,
      weights = weights,
      indices = group$indices,
      tail_prob = tail_prob
    ))
  }

  if(is.prior.spike_and_slab(prior)){
    # a slab of probability zero is never evaluated
    if(min(max(mean(.get_spike_and_slab_inclusion(prior)), 0), 1) == 0){
      return(c(0, 0))
    }
    variable_prior <- .get_spike_and_slab_variable(prior)
    variable_group <- group
    variable_group$prior <- variable_prior
    variable_range <- .prior_linear_group_range(variable_group, tail_prob, source_transforms)
    return(range(c(0, variable_range)))
  }

  if(is.prior.mixture(prior)){
    probabilities <- .prior_density_ordinate_mixture_weights(prior)
    components <- if(is.null(probabilities)) prior else prior[probabilities > 0]
    ranges <- do.call(rbind, lapply(components, function(component){
      component_group <- group
      component_group$prior <- component
      .prior_linear_group_range(component_group, tail_prob, source_transforms)
    }))
    return(range(ranges))
  }

  if(is.prior.vector(prior) && !is.prior.treatment(prior) && !is.prior.independent(prior)){
    if(any(!is.na(source_transforms))){
      stop("Source transformations are only supported for scalar prior terms.", call. = FALSE)
    }
    scalar_prior <- .prior_linear_vector_scalar_prior(prior, weights)
    return(.prior_linear_scalar_range(scalar_prior, 1, tail_prob))
  }

  ranges <- do.call(rbind, Map(function(weight, source_transform){
    .prior_linear_scalar_range(prior, weight, tail_prob, source_transform)
  }, weights, source_transforms))

  c(sum(ranges[, 1]), sum(ranges[, 2]))
}

.prior_linear_scalar_distribution <- function(prior, weight, dx, tail_prob, source_transform = NULL, n_grid = NULL,
                                              parameter = NULL){

  source_transform <- .prior_linear_source_transform(source_transform)

  if(weight == 0 || is.prior.none(prior)){
    return(.prior_linear_density_point(0))
  }

  if(is.prior.point(prior)){
    location <- prior$parameters[["location"]]
    if(identical(source_transform, "log")){
      if(location <= 0){
        stop("A log-transformed prior source must have positive support.", call. = FALSE)
      }
      location <- log(location)
    }
    # a finite nonzero weight and location whose product leaves the double
    # range (1e-200 * 1e-200) is not an atom at zero
    return(.prior_linear_density_point(.prior_linear_fold_scale(weight, location)))
  }

  if(is.prior.discrete(prior)){
    support <- switch(
      prior[["distribution"]],
      "bernoulli" = c(0, 1),
      stop("Unsupported discrete prior distribution for linear-combination densities.", call. = FALSE)
    )
    probs <- mpdf(prior, support)
    if(identical(source_transform, "log")){
      if(any(support <= 0)){
        stop("A log-transformed prior source must have positive support.", call. = FALSE)
      }
      support <- log(support)
    }
    points <- data.frame(x = weight * support, p = probs / sum(probs))
    return(.prior_linear_density_coalesce(points = points, dx = dx, n_grid = n_grid))
  }

  x_range <- .prior_linear_scalar_range(prior, weight, tail_prob, source_transform)
  if(any(!is.finite(x_range))){
    # a representability limit of the declared prior: refused, never truncated
    .prior_numerical_signal("density", prior[["distribution"]], "finite", which(!is.finite(x_range)),
      paste0("The continuous prior density of ", print(prior, digits_estimates = 4, silent = TRUE),
             if(!is.null(parameter)) paste0(" for '", parameter, "'"),
             " is unavailable because its numerical range is not finite. Rescale the modeled ",
             "quantity and its prior parameters before evaluating this density"),
      error = TRUE)
  }
  if(x_range[1] == x_range[2]){
    stop(
      "Continuous prior density is unavailable because its numerical range ",
      "collapses to one representable value. Center or rescale the modeled ",
      "quantity and its prior parameters before evaluating this density.",
      call. = FALSE
    )
  }

  x <- seq(x_range[1], x_range[2], by = dx)
  if(length(x) < 3){
    x <- seq(x_range[1], x_range[2], length.out = 3)
  }

  # The natural-scale density of a moment, inverse-moment or inverse-gamma
  # prior can reach its range limit (0 or Inf) at a support bound of the
  # grid: a valid value there, not a failure of the construction.
  natural_density <- function(values){
    withCallingHandlers(
      mpdf(prior, values),
      BayesTools_numerical_range_limit = function(condition){
        if(inherits(condition, "warning")) invokeRestart("muffleWarning")
      })
  }
  source_density <- function(x){
    source_x <- x / weight
    if(identical(source_transform, "log")){
      original_x <- exp(source_x)
      natural_density(original_x) * original_x / abs(weight)
    }else{
      natural_density(source_x) / abs(weight)
    }
  }

  # 'seq(by = dx)' can stop one rounding error short of a range end that is a
  # multiple of dx. When that end is a support bound with an infinite density,
  # the knot belongs on the bound, where it carries its cell mass below;
  # left inside, it would carry a finite but arbitrarily large ordinate.
  last <- length(x)
  if(x[last] < x_range[2] &&
     x_range[2] - x[last] <= 64 * .Machine$double.eps * max(abs(x_range))){
    bound_density <- as.numeric(source_density(x_range[2]))
    if(isTRUE(is.infinite(bound_density) && bound_density > 0)){
      x[last] <- x_range[2]
    }
  }

  y <- source_density(x)

  # An integrable singularity at a support bound (e.g., gamma or beta shape
  # below one) has no finite ordinate; its knot carries the exact mass of the
  # grid cell instead.
  infinite <- is.infinite(y) & y > 0
  if(any(infinite)){
    y[infinite] <- .prior_linear_scalar_cell_density(
      prior            = prior,
      x                = x[infinite],
      dx               = x[2] - x[1],
      weight           = weight,
      source_transform = source_transform
    )
  }

  if(any(!is.finite(y))){
    stop(
      "A continuous prior component produced a non-finite density on its ",
      "numerical grid; the value cannot be replaced by zero faithfully.",
      call. = FALSE
    )
  }
  area <- sum(y) * (x[2] - x[1])
  if(!is.finite(area) || area <= 0){
    stop("A continuous prior component evaluated to zero mass on its grid.", call. = FALSE)
  }
  y <- y / area

  .prior_linear_density_coalesce(
    densities = list(list(x = x, y = y, mass = 1)),
    dx = dx,
    n_grid = n_grid
  )
}

.prior_linear_scalar_cell_density <- function(prior, x, dx, weight, source_transform = NULL){

  # Average density of weight * source over [x - dx / 2, x + dx / 2]. The
  # prior CDF restricts the cell to the prior support.
  source_bounds <- cbind(x - dx / 2, x + dx / 2) / weight
  if(identical(source_transform, "log")){
    source_bounds <- exp(source_bounds)
  }
  mass <- abs(
    mcdf(prior, source_bounds[, 2L]) - mcdf(prior, source_bounds[, 1L])
  )
  as.numeric(mass) / dx
}

.prior_linear_group_distribution <- function(group, dx, tail_prob, source_transforms = NULL, n_grid = NULL){

  prior <- group$prior
  weights <- group$weights
  source_transforms <- source_transforms[names(weights)]

  if(is.prior.none(prior)){
    return(.prior_linear_density_point(0))
  }

  if(is.prior.ordered(prior)){
    return(.prior_ordered_linear_distribution(
      ordered_prior = prior,
      weights = weights,
      indices = group$indices,
      dx = dx,
      n_grid = n_grid,
      tail_prob = tail_prob
    ))
  }

  if(is.prior.spike_and_slab(prior)){
    variable_prior  <- .get_spike_and_slab_variable(prior)
    inclusion_prior <- .get_spike_and_slab_inclusion(prior)
    inclusion <- mean(inclusion_prior)
    inclusion <- min(max(inclusion, 0), 1)
    if(inclusion == 0){
      # a slab of probability zero is never evaluated (it may be unevaluable)
      return(.prior_linear_density_point(0))
    }

    variable_group <- group
    variable_group$prior <- variable_prior

    return(.prior_linear_density_mix(
      dists = list(
        .prior_linear_group_distribution(variable_group, dx, tail_prob, source_transforms, n_grid),
        .prior_linear_density_point(0)
      ),
      weights = c(inclusion, 1 - inclusion),
      dx = dx,
      n_grid = n_grid
    ))
  }

  if(is.prior.mixture(prior)){
    prior_weights <- attr(prior, "prior_weights")
    prior_weights <- prior_weights / sum(prior_weights)
    # components of probability zero are not evaluated
    positive <- prior_weights > 0
    dists <- lapply(prior[positive], function(component){
      component_group <- group
      component_group$prior <- component
      .prior_linear_group_distribution(component_group, dx, tail_prob, source_transforms, n_grid)
    })
    return(.prior_linear_density_mix(dists, prior_weights[positive], dx = dx, n_grid = n_grid))
  }

  if(is.prior.vector(prior) && !is.prior.treatment(prior) && !is.prior.independent(prior)){
    if(any(!is.na(source_transforms))){
      stop("Source transformations are only supported for scalar prior terms.", call. = FALSE)
    }
    scalar_prior <- .prior_linear_vector_scalar_prior(prior, weights)
    return(.prior_linear_scalar_distribution(scalar_prior, 1, dx, tail_prob, n_grid = n_grid,
                                             parameter = group$parameter))
  }

  dist <- .prior_linear_density_point(0)
  for(i in seq_along(weights)){
    source_dist <- .prior_linear_scalar_distribution(
      prior             = prior,
      weight            = weights[i],
      dx                = dx,
      tail_prob         = tail_prob,
      source_transform  = source_transforms[i],
      n_grid            = n_grid,
      parameter         = group$parameter
    )
    dist <- .prior_linear_density_convolve(dist, source_dist, dx)
  }

  dist
}

# The numerical distribution of an ordered total at the spacing 'dx'; a
# missing 'dx' is the total's own resolution (the default grid of its range,
# as for any linear combination).
# With 'refine = FALSE' the resolution of a missing 'dx' is the grid of the
# total's range ('n_grid' knots) without the refinement to the robust scale of
# its narrowest continuous source: enough for the atoms and the presence of a
# continuous part (the atom gate of the mixed-measure ordered density), at a
# fraction of the cost.
.prior_ordered_total_linear_distribution <- function(total, dx, n_grid,
                                                      tail_prob, refine = TRUE){

  .prior_ordered_total_linear_measure_check(total)
  total_group <- list(
    prior = total,
    weights = c(.ordered_total = 1),
    indices = 1L
  )
  source_transforms <- c(.ordered_total = NA_character_)
  if(!is.finite(dx)){
    total_range <- .prior_linear_group_range(total_group, tail_prob, source_transforms)
    resolution <- .prior_linear_density_resolution(
      width  = diff(total_range),
      n_grid = n_grid,
      scale  = if(refine) .prior_linear_group_robust_scale(total_group, source_transforms) else Inf
    )
    n_grid <- resolution$n_grid
    dx     <- resolution$dx
    if(!is.finite(dx) || dx <= 0){
      dx <- 1
    }
  }
  .prior_linear_group_distribution(
    group = total_group,
    dx = dx,
    tail_prob = tail_prob,
    source_transforms = source_transforms,
    n_grid = n_grid
  )
}

# The size of the grid an ordered level keeps in its combination's grid, after
# the steps of its build before the product quadrature
# (.prior_ordered_linear_distribution() with the combination's spacing 'dx'
# and grid size), NULL when one of them fails or warns (the build then gives
# it at once) or when the level is not deferred: the share, and the total's
# grid, which refuses a range that is not finite or collapses, a spacing the
# range cannot hold, or knots that do not differ. A Beta share's product grid
# (.prior_linear_density_route_product()) has at most 1024 values over the
# product range and keeps that size unless .prior_linear_density_on_spacing()
# resamples it to the combination's grid; a share that is a fixed nonzero point
# scales the total's grid, which is cheap and not deferred; a zero share is the
# point 0.
.prior_ordered_level_grid_size <- function(group, dx, n_grid, tail_prob){

  tryCatch({
    share <- .prior_ordered_linear_share(group$prior, group$weights, group$indices)
    if(identical(share$type, "point") && share$scale == 0){
      return(1L)
    }
    if(!identical(share$type, "beta")){
      return(NULL)
    }
    total <- .prior_ordered_total_linear_distribution(group$prior$total, dx, n_grid, tail_prob)
    product_size  <- min(max(16L, n_grid), .prior_linear_density_product_grid())
    product_range <- range(outer(.prior_linear_density_range(total),
                                 .prior_ordered_linear_share_range(share, tail_prob)))
    product_dx    <- diff(product_range) / (product_size - 1L)
    # the build compares the median spacing of the built grid, which can round
    # to the other side of the tolerance when the spacings are close to it: such
    # a level builds at once
    gap <- abs(product_dx - dx) / (.prior_linear_density_grid_tol() * dx)
    if(gap > 0.5 && gap < 2){
      return(NULL)
    }
    if(gap <= 0.5) product_size else as.integer(n_grid)
  }, warning = function(w) NULL, error = function(e) NULL)
}

.prior_ordered_total_linear_measure_check <- function(total){

  if(.bt_ordered_total_has_expression(total)){
    condition <- .bt_ordered_expression_reason()
    .bt_formula_density_stop(conditionMessage(condition),
      reason = "unsupported_contribution_measure", diagnostics = condition)
  }
  invisible(NULL)
}

.prior_ordered_linear_range <- function(ordered_prior, weights, indices,
                                        tail_prob){

  ordered_prior <- .prior_ordered_default_bound(ordered_prior)
  share <- tryCatch(
    .prior_ordered_linear_share(ordered_prior, weights, indices),
    BayesTools_formula_measure_unavailable = function(condition) NULL
  )
  if(is.null(share)){
    # not one allocation share of one slice: the range of the ordered product
    return(.prior_ordered_product_range(ordered_prior, weights, indices, tail_prob))
  }
  if(identical(share$type,"point") && share$scale==0) return(c(0,0))
  .prior_ordered_total_linear_measure_check(ordered_prior$total)
  total_group <- list(
    prior = ordered_prior$total,
    weights = c(.ordered_total = 1),
    indices = 1L
  )
  total_range <- .prior_linear_group_range(
    total_group,
    tail_prob = tail_prob,
    source_transforms = c(.ordered_total = NA_character_)
  )
  share_range <- .prior_ordered_linear_share_range(
    share,
    tail_prob
  )
  products <- as.vector(outer(total_range, share_range, `*`))
  products <- products[is.finite(products)]
  if(length(products) == 0L){
    return(c(0, 0))
  }
  range(products)
}

# Numerical range of an allocation share (.prior_ordered_linear_share()): its
# scale for a fixed share, and the range of the scaled Beta term otherwise
# (from the prior alone, without a grid of the share).
.prior_ordered_linear_share_range <- function(share, tail_prob){

  if(identical(share$type, "point")){
    return(rep(share$scale, 2L))
  }
  .prior_linear_scalar_range(
    prior("beta", list(alpha = share$alpha[[1L]], beta = share$alpha[[2L]])),
    share$scale,
    tail_prob
  )
}

# The slices of a linear combination of the coefficients of an ordered term. A
# coefficient is theta_c = T_s * prod_k G_{k,s}[i_k(c)]: the total T_s of its
# slice s (the coordinates of the ordinary factors of the term, which are
# treatment or independent coded, so every coefficient touches one slice) times
# one cumulative allocation per ordered factor k. The combination is reduced
# per slice to a tensor of coefficients over the allocation records that stay
# random (R/JAGS-ordered-projection.R): a fixed allocation contracts with its
# weights, and a random one disappears when its coordinates have the same
# coefficient (a full simplex). Increment weights are never added across
# slices, whose totals and allocations are different random variables (fixed
# weights of +1 and -1 in two slices do not cancel). Each element holds the
# 'slice' and its reduced 'tensor' (named records, coefficient array); slices
# without a nonzero weight are omitted.
.prior_ordered_linear_slices <- function(ordered_prior, weights, indices){

  ordered_prior <- .prior_ordered_default_bound(ordered_prior)
  metadata <- .prior_ordered_metadata(ordered_prior)
  coefficient_weights <- numeric(metadata$coefficient_dim)
  coefficient_weights[indices] <- weights

  slices <- list()
  for(slice in seq_len(metadata$theta_dim)){
    in_slice <- which(metadata$slice_index == slice)
    if(all(coefficient_weights[in_slice] == 0)){
      next
    }
    records <- lapply(metadata$ordered_terms, function(factor_term){
      .prior_ordered_allocation_for_coefficient(metadata, factor_term, slice)
    })
    names(records) <- vapply(records, `[[`, character(1), "key")
    slices[[length(slices) + 1L]] <- list(
      slice  = slice,
      tensor = .bt_ordered_tensor_reduce(list(
        records      = records,
        coefficients = coefficient_weights[in_slice]
      ))
    )
  }
  slices
}

# The classed refusal of an ordered combination without a density route: a
# formula-measure condition (cause 'unsupported_contribution_measure'), so
# every entry point that reads prior densities (hypotheses, parameter and
# formula densities, plots, transformed densities) reports the measure as
# unavailable instead of aborting.
.prior_ordered_density_unavailable <- function(detail){

  .bt_formula_density_stop(
    paste0("The prior density of this ordered-prior combination is unavailable: ",
           detail),
    reason = "unsupported_contribution_measure"
  )
}

# The keys of the allocation records that stay random in the combination of
# each ordered group of 'groups' (records with the same 'id' are one random
# variable, named by one key).
.prior_ordered_random_records <- function(groups){

  ordered <- Filter(function(group) is.prior.ordered(group$prior), groups)
  lapply(ordered, function(group){
    slices <- .prior_ordered_linear_slices(group$prior, group$weights, group$indices)
    unique(unlist(lapply(slices, function(slice) names(slice$tensor$records)),
                  use.names = FALSE))
  })
}

# Keys of the random allocations that two ordered terms of a combination use
# (the same 'id' of a factor): their sum is not a sum of independent terms.
.prior_ordered_shared_records <- function(groups){

  n_ordered <- sum(vapply(groups, function(group) is.prior.ordered(group$prior), logical(1)))
  if(n_ordered < 2L){
    return(character())
  }
  keys <- unlist(.prior_ordered_random_records(groups), use.names = FALSE)
  unique(keys[duplicated(keys)])
}

.prior_ordered_check_independent_groups <- function(groups){

  shared <- .prior_ordered_shared_records(groups)
  if(length(shared) > 0L){
    .prior_ordered_density_unavailable(paste0(
      "its ordered terms share the random allocation ",
      paste0("'", shared, "'", collapse = ", "),
      " (the same 'id'), which makes their sum dependent."
    ))
  }
  invisible(TRUE)
}

# Allocation share multiplying the ordered total in a level combination: a
# fixed point or 'scale', or 'scale' times a Beta(alpha[1], alpha[2]) variable
# of the one random allocation that remains in the combination's single
# slice, with the slice and its allocation 'record'. Every other combination
# (several slices, several random allocations, coefficients that are not one
# value on a subset of the increments) has no such share and is refused with
# the formula-measure condition.
.prior_ordered_linear_share <- function(ordered_prior, weights, indices){

  slices <- .prior_ordered_linear_slices(ordered_prior, weights, indices)
  if(length(slices) == 0L){
    return(list(type = "point", scale = 0))
  }
  if(length(slices) > 1L){
    .prior_ordered_density_unavailable(paste0(
      "the combination spans ", length(slices), " slices of the ordered term, ",
      "whose totals and allocations are independent. Test the coefficients of ",
      "one slice, or request the marginals of the levels."
    ))
  }
  tensor <- slices[[1L]]$tensor
  if(length(tensor$records) == 0L){
    return(list(type = "point", scale = tensor$coefficients[[1L]]))
  }
  if(length(tensor$records) > 1L){
    .prior_ordered_density_unavailable(paste0(
      "the combination involves the allocations of ", length(tensor$records),
      " ordered factors, so its multiplier is not one allocation share."
    ))
  }

  record <- tensor$records[[1L]]
  allocation_weights <- tensor$coefficients
  nonzero <- allocation_weights != 0
  nonzero_values <- unique(allocation_weights[nonzero])
  if(length(nonzero_values) != 1L){
    .prior_ordered_density_unavailable(paste0(
      "the combination is not a level or a single allocation subset, so its ",
      "Dirichlet multiplier has no beta reduction. Request factor-level ",
      "marginals instead."
    ))
  }

  scale <- nonzero_values[[1L]]
  alpha_selected <- sum(record$spec$alpha[nonzero])
  alpha_remaining <- sum(record$spec$alpha[!nonzero])
  if(alpha_selected == 0){
    return(list(type = "point", scale = 0))
  }
  if(alpha_remaining == 0){
    return(list(type = "point", scale = scale))
  }

  list(type = "beta", scale = scale, alpha = c(alpha_selected, alpha_remaining),
       slice = slices[[1L]]$slice, record = record)
}

# Prior terms of an ordered level (or allocation subset): the ordered total
# with the share's scale as weight and, for a Beta(alpha_1, alpha_2) share,
# the share as its 'multiply_by' scale (named 'share_name', listed before the
# total 'total_name').
.prior_ordered_share_terms <- function(total, share, total_name, share_name){

  prior_list <- list()
  if(identical(share$type, "beta")){
    attr(total, "multiply_by") <- share_name
    prior_list[[share_name]] <- prior(
      "beta",
      list(alpha = share$alpha[[1L]], beta = share$alpha[[2L]])
    )
    attr(prior_list[[share_name]], "ordered_allocation") <- TRUE
  }
  prior_list[[total_name]] <- total
  list(prior_list = prior_list, total_name = total_name, weight = share$scale)
}

.prior_ordered_linear_multiplier <- function(ordered_prior, weights, indices,
                                             dx, n_grid, tail_prob){

  share <- .prior_ordered_linear_share(ordered_prior, weights, indices)
  if(identical(share$type, "point")){
    return(.prior_linear_density_point(share$scale))
  }

  beta_prior <- prior(
    "beta",
    list(alpha = share$alpha[[1L]], beta = share$alpha[[2L]])
  )
  beta_group <- list(
    prior = beta_prior,
    weights = c(.ordered_allocation = share$scale),
    indices = 1L
  )
  .prior_linear_group_distribution(
    group = beta_group,
    dx = dx,
    tail_prob = tail_prob,
    source_transforms = c(.ordered_allocation = NA_character_),
    n_grid = n_grid
  )
}

# Density of an ordered level (or allocation subset): the total times its
# allocation share, constructed from the level's structural route when it
# has one (.prior_linear_density_route_product()), and from the capped
# product grid of the total and the share only otherwise.
.prior_ordered_linear_distribution <- function(ordered_prior, weights, indices,
                                               dx = NA_real_, n_grid = NULL,
                                               tail_prob = .prior_linear_density_tail_prob()){

  if(is.null(n_grid)){
    n_grid <- .prior_linear_density_default_grid()
  }
  share <- tryCatch(
    .prior_ordered_linear_share(ordered_prior, weights, indices),
    BayesTools_formula_measure_unavailable = function(condition) NULL
  )
  if(is.null(share)){
    # not one allocation share of one slice: the grid of the route of the ordered product
    return(.prior_ordered_product_distribution(ordered_prior, weights, indices, n_grid, tail_prob))
  }
  if(identical(share$type,"point") && share$scale==0){
    out <- .prior_linear_density_point(0)
    attr(out,"ordered_measure") <- list(method="analytic_components",total=ordered_prior$total,
      allocation=.prior_ordered_measure_allocation(ordered_prior, weights, indices),
      coefficient_weights=stats::setNames(as.numeric(weights),names(weights)))
    return(out)
  }
  total <- .prior_ordered_total_linear_distribution(
    total = ordered_prior$total,
    dx = dx,
    n_grid = n_grid,
    tail_prob = tail_prob
  )

  # a Beta share: the product from its structural route, over the product of
  # the total's range and the share's range, with the total's zero atom
  out <- NULL
  if(identical(share$type, "beta")){
    terms <- .prior_ordered_share_terms(
      total      = ordered_prior$total,
      share      = share,
      total_name = ".ordered_total",
      share_name = ".ordered_share"
    )
    route <- .prior_density_route_linear(
      terms$prior_list, stats::setNames(terms$weight, terms$total_name), NULL, n_grid
    )
    out <- .prior_linear_density_route_product(
      route  = route,
      range  = range(outer(
        .prior_linear_density_range(total),
        .prior_ordered_linear_share_range(share, tail_prob)
      )),
      points = .prior_linear_density_product_atoms(
        total$points, .prior_linear_density_continuous_mass(total),
        .prior_linear_density_empty_points(), 1
      ),
      n_grid = n_grid
    )
  }
  if(is.null(out)){
    multiplier <- .prior_ordered_linear_multiplier(
      ordered_prior = ordered_prior,
      weights = weights,
      indices = indices,
      dx = dx,
      n_grid = n_grid,
      tail_prob = tail_prob
    )
    out <- .prior_linear_density_product(
      total,
      multiplier,
      n_grid = n_grid
    )
  }
  attr(out, "ordered_measure") <- list(
    method = "analytic_components",
    total = ordered_prior$total,
    allocation = .prior_ordered_measure_allocation(ordered_prior, weights, indices),
    coefficient_weights = stats::setNames(
      as.numeric(weights),
      names(weights)
    )
  )
  out
}

# The allocation specification recorded with the measure of a combination: the
# one of the first ordered factor in the first slice that has a nonzero weight.
.prior_ordered_measure_allocation <- function(ordered_prior, weights, indices){

  metadata <- .prior_ordered_metadata(.prior_ordered_default_bound(ordered_prior))
  coefficient_weights <- numeric(metadata$coefficient_dim)
  coefficient_weights[indices] <- weights
  slice <- metadata$slice_index[coefficient_weights != 0][1L]
  if(is.na(slice)){
    slice <- 1L
  }
  .prior_ordered_allocation_for_coefficient(
    metadata, metadata$ordered_terms[[1L]], slice
  )$spec
}

# The value of a constant map (a 'lin' or 'exp_lin' transformation with b = 0),
# NULL for every other transformation: a measure under such a map is one atom
# at this value.
.prior_linear_density_constant_location <- function(transformation, transformation_arguments = NULL){

  if(is.character(transformation) && length(transformation) == 1L &&
     transformation %in% c("lin", "exp_lin") &&
     (is.null(transformation_arguments) || is.list(transformation_arguments))){
    a <- if(is.null(transformation_arguments[["a"]])){
      0
    }else{
      transformation_arguments[["a"]]
    }
    b <- if(is.null(transformation_arguments[["b"]])){
      1
    }else{
      transformation_arguments[["b"]]
    }
    if(is.numeric(a) && length(a) == 1L && is.finite(a) &&
       is.numeric(b) && length(b) == 1L && is.finite(b) && b == 0){
      location <- if(identical(transformation, "lin")) a else exp(a)
      if(!is.finite(location) || location == 0 &&
         identical(transformation, "exp_lin")){
        stop(
          "The constant prior-density transformation is not representable.",
          call. = FALSE
        )
      }
      return(location)
    }
  }

  NULL
}

.prior_linear_density_transform <- function(dist, transformation, transformation_arguments = NULL, n_grid = NULL){

  if(is.null(transformation)){
    return(dist)
  }
  # the grid and its attributes (a deferred row-mixture grid is built)
  dist <- .prior_linear_density_materialize(dist)

  location <- .prior_linear_density_constant_location(transformation, transformation_arguments)
  if(!is.null(location)){
    return(.prior_linear_density_point(location))
  }

  densities <- list()
  if(!is.null(dist$density) && dist$density$mass > 0){
    transformed <- .density.prior_transformation_grid(
      dist$density$x,
      dist$density$y,
      transformation,
      transformation_arguments
    )
    x_new <- transformed$x[!transformed$drop]
    y_new <- transformed$y[!transformed$drop]
    if(any(!is.finite(x_new)) || any(!is.finite(y_new))){
      stop(
        "The requested prior-density transformation produced non-finite ",
        "grid values.",
        call. = FALSE
      )
    }

    if(length(x_new) >= 2){
      ord <- order(x_new)
      x_new <- x_new[ord]
      y_new <- y_new[ord]

      # Keep every distinct image knot. A tolerance on the spacing would drop
      # the dense knots near a saturating boundary (exp near zero, tanh near
      # +/-1), where the transformed density is largest.
      keep <- c(TRUE, diff(x_new) > 0)
      x_new <- x_new[keep]
      y_new <- y_new[keep]

      area <- if(length(x_new) > 1){
        sum(diff(x_new) * (head(y_new, -1) + tail(y_new, -1)) / 2)
      }else{
        0
      }
      if(is.finite(area) && area > 0){
        y_new <- y_new / area
      }
      densities[[1]] <- list(x = x_new, y = y_new, mass = dist$density$mass)
    }
  }

  points <- dist$points
  if(!is.null(points) && nrow(points) > 0){
    points$x <- .density.prior_transformation_checked_x(points$x, transformation, transformation_arguments)
    if(any(!is.finite(points$x))){
      stop(
        "The requested prior-density transformation produced a non-finite ",
        "point-mass location.",
        call. = FALSE
      )
    }
  }

  if(length(densities) == 0){
    out <- .prior_linear_density_coalesce(
      points = points,
      dx     = NA_real_,
      n_grid = if(is.null(n_grid)) dist$n_grid else n_grid
    )
    attr(out, "grid_resolution") <- attr(dist, "grid_resolution", exact = TRUE)
    return(out)
  }

  out <- list(
    density = densities[[1]],
    points  = .prior_linear_density_aggregate_points(points),
    n_grid  = if(is.null(n_grid)) dist$n_grid else n_grid
  )
  class(out) <- c("prior_linear_density", "prior_density")
  # Adaptive refinement halves the spacing of the source (linear-predictor)
  # grid, which the transformed knots no longer show.
  attr(out, "grid_resolution") <- attr(dist, "grid_resolution", exact = TRUE)
  .prior_linear_density_normalize(out, warn = TRUE)
}

.prior_linear_fold_scale <- function(weights, multiplier){

  folded <- weights * multiplier
  failed <- is.finite(weights) & weights != 0 & is.finite(multiplier) & multiplier != 0 &
    (folded == 0 | !is.finite(folded))
  if(any(failed)){
    condition <- .prior_numerical_condition("scale folding", "linear combination", "natural",
      which(failed), "Numerical scale folding of finite nonzero declarations lost representable range",
      error = TRUE)
    condition$weights <- weights
    condition$multiplier <- multiplier
    condition$folded_weights <- folded
    stop(condition)
  }
  folded
}

# The parameters with improper priors that a combination reads: those with a
# nonzero weight, and the 'multiply_by' multipliers of those.
.prior_linear_improper_sources <- function(prior_list, weights){

  # (a list without improper priors reads none; its other priors are not read)
  if(!any(vapply(prior_list, is.prior.improper, logical(1)))){
    return(character())
  }
  sources <- character()
  for(parameter in names(prior_list)){
    prior <- prior_list[[parameter]]
    if(!is.prior(prior)){
      next
    }
    columns <- .prior_linear_prior_columns(parameter, prior)
    present <- intersect(columns, names(weights))
    if(!any(weights[present] != 0)){
      next
    }
    if(is.prior.improper(prior)){
      sources <- c(sources, parameter)
    }
    multiply_by <- attr(prior, "multiply_by", exact = TRUE)
    if(is.character(multiply_by) && length(multiply_by) == 1L &&
       is.prior.improper(prior_list[[multiply_by]])){
      sources <- c(sources, multiply_by)
    }
  }
  unique(sources)
}

.prior_linear_split_multiply_groups <- function(prior_list, weights){

  additive_weights <- weights
  product_groups <- list()

  for(parameter in names(prior_list)){
    prior <- prior_list[[parameter]]
    if(is.null(prior)){
      next
    }
    if(!is.prior(prior)){
      stop("All entries of 'prior_list' must be prior objects.", call. = FALSE)
    }

    columns <- .prior_linear_prior_columns(parameter, prior)
    present <- intersect(columns, names(additive_weights))
    present <- present[additive_weights[present] != 0]
    if(length(present) == 0){
      next
    }

    multiply_by <- attr(prior, "multiply_by")
    if(is.null(multiply_by)){
      next
    }

    if(is.numeric(multiply_by)){
      if(length(multiply_by) != 1L){
        stop("Numeric 'multiply_by' values must be scalar for deterministic prior densities.", call. = FALSE)
      }
      if(!is.finite(multiply_by)){
        stop("Numeric 'multiply_by' values must be finite for deterministic prior densities.", call. = FALSE)
      }
      additive_weights[present] <- .prior_linear_fold_scale(additive_weights[present], multiply_by)
      next
    }

    if(!is.character(multiply_by) || length(multiply_by) != 1L){
      stop("'multiply_by' must be either a scalar numeric value or a scalar parameter name.", call. = FALSE)
    }

    if(is.null(product_groups[[multiply_by]])){
      product_groups[[multiply_by]] <- list(
        multiplier = multiply_by,
        prior_list = list(),
        weights    = numeric()
      )
    }

    product_groups[[multiply_by]]$prior_list[[parameter]] <- prior
    product_groups[[multiply_by]]$weights <- c(
      product_groups[[multiply_by]]$weights,
      additive_weights[present]
    )
    additive_weights[present] <- 0
  }

  list(
    additive_weights = additive_weights,
    product_groups   = product_groups
  )
}

.prior_linear_group_robust_scale <- function(group, source_transforms = NULL){

  # Smallest robust scale (IQR / 1.349 in output units) of the continuous
  # sources of one weighted prior group; Inf when the group has none. Ordered
  # groups are resolved by their own product grid and are not included.
  prior   <- group$prior
  weights <- group$weights
  transforms <- if(is.null(source_transforms)){
    rep(NA_character_, length(weights))
  }else{
    unname(source_transforms[names(weights)])
  }

  if(is.prior.none(prior) || is.prior.ordered(prior) ||
     is.prior.point(prior) || is.prior.discrete(prior)){
    return(Inf)
  }
  if(is.prior.spike_and_slab(prior) || is.prior.mixture(prior)){
    components <- if(is.prior.spike_and_slab(prior)){
      list(.get_spike_and_slab_variable(prior))
    }else{
      probabilities <- .prior_density_ordinate_mixture_weights(prior)
      if(is.null(probabilities)) prior else prior[probabilities > 0]
    }
    scales <- vapply(components, function(component){
      component_group <- group
      component_group$prior <- component
      .prior_linear_group_robust_scale(component_group, source_transforms)
    }, numeric(1))
    return(min(c(Inf, scales)))
  }
  if(is.prior.vector(prior) && !is.prior.treatment(prior) && !is.prior.independent(prior)){
    scalar_prior <- tryCatch(
      .prior_linear_vector_scalar_prior(prior, weights),
      error = function(e) NULL
    )
    if(is.null(scalar_prior)){
      return(Inf)
    }
    return(.prior_linear_group_robust_scale(
      list(prior = scalar_prior, weights = c(.vector = 1))
    ))
  }
  if(!is.prior.simple(prior)){
    return(Inf)
  }

  # (the scale of a gated R2 term is that of its continuous part, as for a
  # spike-and-slab prior: its quartiles can both lie in the atom at zero)
  if(is.prior.R2(prior) && .bt_R2_term_is_gated(prior)){
    prior$gated_slab <- TRUE
  }
  quartiles <- mquant(prior, c(.25, .75))
  scales <- vapply(seq_along(weights), function(i){
    source_quartiles <- if(identical(transforms[i], "log")) log(quartiles) else quartiles
    abs(weights[[i]]) * (source_quartiles[2] - source_quartiles[1]) / 1.349
  }, numeric(1))
  scales <- scales[is.finite(scales) & scales > 0]
  if(length(scales) == 0L) Inf else min(scales)
}

# Locations of the groups of a linear combination whose demanded grid spacing
# is below double resolution of the grid coordinates. A group demands the
# spacing of its scale (.prior_linear_group_robust_scale(), the absolute weight
# times the robust scale of the prior) divided by the points per scale of the
# grid (.prior_linear_density_points_per_scale()); the coordinates of the grid
# are the range 'target_range' of the combination, whose double resolution is
# .Machine$double.eps times its largest absolute coordinate. A smaller spacing
# cannot be represented on that range (the weight of a centered predictor at
# its mean is such a rounding residue), so a simple scalar component that
# demands it is a point at its mean (the weight times the prior mean) and does
# not set the grid spacing; NA for every group that does (a zero weight is
# dropped before, and a group with an untransformed simple source and a finite
# mean is the only one that qualifies).
.prior_linear_residue_locations <- function(groups, scales, source_transforms, target_range){

  locations <- rep(NA_real_, length(groups))
  finite <- is.finite(scales)
  if(!any(finite) || !all(is.finite(target_range))){
    return(locations)
  }
  resolution <- .Machine$double.eps * max(abs(target_range))
  demanded <- scales / .prior_linear_density_points_per_scale()
  for(i in which(finite & demanded < resolution)){
    group <- groups[[i]]
    if(!is.prior.simple(group$prior) || length(group$weights) != 1L ||
       !all(is.na(source_transforms[names(group$weights)]))){
      next
    }
    mean_value <- tryCatch(suppressWarnings(mean(group$prior)), error = function(e) NA_real_)
    location <- unname(group$weights[[1L]]) * mean_value
    if(length(location) == 1L && is.finite(location)){
      locations[[i]] <- location
    }
  }
  locations
}

# The setup of the additive part of a linear combination: its weight groups
# and the grid they fix. It costs little next to that grid, so a caller can
# decide on the grid before it is built. NULL for a combination without a
# weighted group (the point 0).
.prior_linear_additive_plan <- function(prior_list, weights, n_grid, tail_prob,
                                        source_transforms, grid_spacing){

  weights <- weights[is.finite(weights)]
  weights <- weights[weights != 0]

  if(length(weights) == 0){
    return(NULL)
  }

  groups <- .prior_linear_weight_groups(prior_list, weights)
  if(length(groups) == 0){
    return(NULL)
  }
  # the groups of a grid are convolved as independent terms; the terms of an
  # R-squared budget are dependent through the budget
  .prior_ordered_check_independent_groups(groups)
  .bt_R2_check_linear_groups(groups)

  if(is.null(source_transforms)){
    source_transforms <- rep(NA_character_, length(weights))
    names(source_transforms) <- names(weights)
  }else{
    source_transforms <- source_transforms[names(weights)]
    source_transforms[is.na(source_transforms)] <- NA_character_
  }

  group_ranges <- do.call(rbind, lapply(groups, .prior_linear_group_range,
                                        tail_prob = tail_prob,
                                        source_transforms = source_transforms))
  target_range <- c(sum(group_ranges[, 1]), sum(group_ranges[, 2]))
  target_width <- diff(target_range)
  # Resolve the narrowest continuous source even when a heavy-tailed source
  # sets the range, except for a component whose spacing the grid coordinates
  # cannot represent, which is a point.
  group_scales <- vapply(groups, .prior_linear_group_robust_scale,
                         numeric(1), source_transforms = source_transforms)
  residue_locations <- .prior_linear_residue_locations(groups, group_scales, source_transforms, target_range)
  robust_scale <- min(c(Inf, group_scales[is.na(residue_locations)]))
  resolution <- .prior_linear_density_resolution(
    width        = target_width,
    n_grid       = n_grid,
    scale        = robust_scale,
    grid_spacing = grid_spacing
  )
  dx <- resolution$dx
  if(!is.finite(dx) || dx <= 0){
    dx <- 1
  }

  list(
    weights           = weights,
    groups            = groups,
    source_transforms = source_transforms,
    residue_locations = residue_locations,
    target_range      = target_range,
    n_grid            = resolution$n_grid,
    dx                = dx
  )
}

# 'plan' is the .prior_linear_additive_plan() of the same arguments when the
# caller has it.
.prior_linear_additive_combination_density <- function(prior_list, weights,
                                                       n_grid = .prior_linear_density_default_grid(),
                                                       tail_prob = .prior_linear_density_tail_prob(),
                                                       source_transforms = NULL,
                                                       grid_spacing = NULL,
                                                       plan = NULL){

  if(is.null(plan)){
    plan <- .prior_linear_additive_plan(prior_list, weights, n_grid, tail_prob,
                                        source_transforms, grid_spacing)
  }
  if(is.null(plan)){
    return(.prior_linear_density_point(0))
  }
  weights           <- plan$weights
  groups            <- plan$groups
  source_transforms <- plan$source_transforms
  residue_locations <- plan$residue_locations
  n_grid            <- plan$n_grid
  dx                <- plan$dx

  dist <- .prior_linear_density_point(0)
  group_dists <- list()
  point_locations <- numeric()
  for(i in seq_along(groups)){
    group <- groups[[i]]
    group_dist <- if(is.na(residue_locations[[i]])){
      .prior_linear_group_distribution(
        group             = group,
        dx                = dx,
        tail_prob         = tail_prob,
        source_transforms = source_transforms,
        n_grid            = n_grid
      )
    }else{
      .prior_linear_density_point(residue_locations[[i]])
    }
    group_dists[[length(group_dists) + 1L]] <- group_dist
    if(is.null(group_dist$density) && nrow(group_dist$points) == 1L &&
       identical(group_dist$points$p, 1)){
      point_locations <- c(point_locations, group_dist$points$x)
      next
    }
    dist <- .prior_linear_density_convolve(
      dist,
      .prior_linear_density_on_spacing(group_dist, dx, n_grid),
      dx
    )
  }
  if(length(point_locations) > 0L){
    # The deterministic locations are added in one sum() (extended precision
    # where R has it), so that an atom such as 1e16 + 1 - 1e16 does not depend
    # on the order of the terms. Locations that differ by more than the
    # double-precision range of their sum (1e16 + 1 in two doubles) keep the
    # rounding of that sum: a documented limit, not repaired.
    dist <- .prior_linear_density_convolve(
      dist, .prior_linear_density_point(sum(point_locations)), dx
    )
  }

  attr(dist, "weights") <- weights
  attr(dist, "grid_resolution") <- c(spacing = dx, n_grid = n_grid)
  attr(dist, "product_grid_resolution") <- .prior_linear_density_merge_resolution(group_dists)
  return(dist)
}

.prior_linear_density_on_spacing <- function(dist, dx, n_grid = NULL){

  # The FFT convolution assumes both continuous parts share the spacing 'dx'.
  # Groups built by the product quadrature (ordered totals times allocation
  # shares) carry their own grid and are resampled, preserving their mass.
  group_dx <- .prior_linear_density_dx(dist)
  if(!is.finite(group_dx) || !is.finite(dx) ||
     abs(group_dx - dx) <= .prior_linear_density_grid_tol() * dx){
    return(dist)
  }
  .prior_linear_density_regrid(dist, dx, n_grid)
}

.prior_linear_combination_density <- function(prior_list, weights,
                                              n_grid = .prior_linear_density_default_grid(),
                                              tail_prob = .prior_linear_density_tail_prob(),
                                              source_transforms = NULL,
                                              output_transformation = NULL,
                                              output_transformation_arguments = NULL,
                                              grid_spacing = NULL,
                                              .record_evaluation = TRUE,
                                              .defer = TRUE){

  check_list(prior_list, "prior_list")
  if(is.null(weights) || length(weights) == 0){
    weights <- numeric()
  }else{
    check_real(weights, "weights", check_length = 0, allow_NA = FALSE)
    if(any(!is.finite(weights))){
      stop("The 'weights' argument must contain only finite values.", call. = FALSE)
    }
  }
  check_int(n_grid, "n_grid", lower = 16)
  check_real(tail_prob, "tail_prob", lower = 0, upper = 0.5, allow_bound = FALSE)
  # the dependence of R-squared budget parameters is checked on the whole
  # combination, before it splits into multiplier and additive groups
  .bt_R2_check_linear_combination(prior_list, weights)
  check_real(grid_spacing, "grid_spacing", lower = 0, allow_bound = FALSE, allow_NULL = TRUE)

  weights <- weights[weights != 0]

  if(length(weights) == 0){
    dist <- .prior_linear_density_point(0)
    return(.prior_linear_density_transform(dist, output_transformation, output_transformation_arguments, n_grid))
  }

  regularized <- .bt_regularized_linear_plan(prior_list, weights, source_transforms)
  if(!is.null(regularized)){
    constant <- .prior_linear_density_constant_location(output_transformation, output_transformation_arguments)
    if(!is.null(constant)) return(.prior_linear_density_point(constant))
    if(!is.null(regularized$reason)){
      .bt_formula_density_stop(regularized$reason, reason = "unsupported_contribution_measure",
        prior_family = "regularized", sources = regularized$sources)
    }
    prior_list <- regularized$prior_list
    if(!is.null(regularized$weights)){
      weights <- regularized$weights
      if(!is.null(source_transforms)) source_transforms <- stats::setNames(source_transforms[names(weights)], names(weights))
    }
  }

  # an improper prior has no normalized law, so neither has a combination with
  # it (also as the multiplier of a contributing prior)
  .bt_refuse_improper_density(prior_list, weights)

  expression_sources <- .prior_linear_expression_sources(prior_list, weights)
  if(length(expression_sources) > 0){
    reason <- .prior_linear_expression_reason(expression_sources)
    .bt_formula_density_stop(
      paste0(reason, ", so the prior density is unavailable."),
      sources = expression_sources,
      reason  = "expression_prior_law_unavailable",
      detail  = reason
    )
  }

  if(is.null(source_transforms)){
    source_transforms <- rep(NA_character_, length(weights))
    names(source_transforms) <- names(weights)
  }else{
    source_transforms <- source_transforms[names(weights)]
    source_transforms[is.na(source_transforms)] <- NA_character_
  }

  # The numerical grid of a combination whose structure fixes its measure
  # (atom-free) is built when a grid field is first read; evaluations of the
  # recorded route (ordinates, heights, region probabilities) never read it.
  # A builder that needs the grid at once passes '.defer = FALSE'.
  defer <- isTRUE(.record_evaluation) && isTRUE(.defer)
  # One untransformed shrinkage coefficient, possibly shifted by point
  # terms, is continuous for every nonzero weight. Its classification
  # needs neither display quantiles nor a numerical grid.
  unplanned <- FALSE
  gate_measure <- NULL
  if(defer && !is.null(names(weights)) && all(is.na(source_transforms)) &&
     .prior_density_identity_output(output_transformation, output_transformation_arguments)){
    # A literal point-zero intercept contributes nothing to a level effect.
    active <- names(weights)
    zero <- vapply(prior_list[active], function(p){
      .posterior_atoms_is_zero_point(p) && !is.prior.factor(p) && !is.prior.vector(p) &&
        is.null(attr(p, "multiply_by", exact = TRUE))
    }, logical(1))
    active <- active[!zero]
    if(length(active) == 1L) gate_measure <- .bt_regularized_gated_measure(prior_list[[active]])
  }
  if(defer &&
     (is.null(output_transformation) || .prior_density_affine_output_map(output_transformation, output_transformation_arguments)) &&
     any(vapply(prior_list, is.prior.regularized_term, logical(1)))){
    split <- .prior_linear_split_multiply_groups(prior_list, weights)
    if(!length(split$product_groups)){
      parts <- .prior_density_route_scalar_parts(prior_list, split$additive_weights, source_transforms)
      unplanned <- is.prior.regularized_term(parts$group$prior) &&
        is.finite(parts$offset) && all(is.na(source_transforms[names(parts$group$weights)]))
    }
  }
  unplanned <- unplanned || !is.null(gate_measure)
  plan <- if(!unplanned) .prior_linear_combination_plan(prior_list, weights, n_grid, tail_prob,
                                                        source_transforms, grid_spacing)
  if(unplanned || (defer &&
     .prior_linear_density_defers_grid(plan, prior_list, n_grid, tail_prob, output_transformation,
                                       output_transformation_arguments))){
    arguments <- list(
      prior_list = prior_list,
      weights = weights,
      n_grid = n_grid,
      tail_prob = tail_prob,
      source_transforms = source_transforms,
      output_transformation = output_transformation,
      output_transformation_arguments = output_transformation_arguments,
      grid_spacing = grid_spacing
    )
    deferred <- .prior_linear_density_deferred_combination(
      arguments,
      # For an unplanned grid this records the requested minimum; its
      # materialized density reports the resolved size and spacing.
      n_grid = if(unplanned || !is.null(output_transformation)) n_grid else plan$n_grid,
      measure = gate_measure
    )
    # For an additive structural curve the component quantiles already gave
    # the plotting bounds at planning time. Retain those two numbers instead
    # of evaluating the entire grid to rediscover its range at display time.
    if(!unplanned && any(vapply(plan$groups, function(g) is.prior.regularized_term(g$prior), logical(1)))){
      limits <- plan$target_range
      if(!is.null(output_transformation)){
        limits <- sort(.density.prior_transformation_x(limits, output_transformation, output_transformation_arguments))
      }
      attr(deferred, "regularized_plot_range") <- limits
    }
    return(deferred)
  }

  .prior_linear_combination_grid(
    prior_list                      = prior_list,
    weights                         = weights,
    n_grid                          = n_grid,
    tail_prob                       = tail_prob,
    source_transforms               = source_transforms,
    output_transformation           = output_transformation,
    output_transformation_arguments = output_transformation_arguments,
    grid_spacing                    = grid_spacing,
    .record_evaluation              = .record_evaluation,
    .plan                           = plan
  )
}

# Whether the grid of a combination is deferred (see .prior_linear_combination_density()):
# the combination has no product group ('plan' is NULL otherwise), its build is
# noticeable (a large grid, a regularized coefficient with an integrated
# density, or an ordered level with up to 1024 product quadratures), and its structure alone fixes the
# outcome of the build: only continuous scalar priors and ordered priors with a
# continuous total and Dirichlet allocations set the grid (a rounding residue
# is a point that shifts it and leaves it without atoms, but not alone), the
# structural route of a combination with an ordered level is known and has no
# atom (a level whose share is identically zero is the point 0) and no product
# of shares, the steps of the level's build before its product quadrature
# succeed at once and the built grid has the plan's size
# (.prior_ordered_level_grid_size()), no source
# transformation, and no output map but an affine one, none with an ordered
# level (a nonlinear map can warn or fail on the values of the grid, an affine
# map's values can collapse, and a constant map turns the measure into an
# atom). Every other combination is built at once, as is a small one without
# an ordered level or regularized coefficient, which keeps its numerical diagnostics. Grid
# attributes (e.g. 'product_grid_resolution') belong to the built grid
# (.prior_linear_density_materialize()). A numerical-representability refusal
# of the later grid steps (scaling, resampling, convolution at extreme scales)
# is raised when the deferred grid is built, as for every deferred grid.
.prior_linear_density_defers_grid <- function(plan, prior_list, n_grid, tail_prob, output_transformation,
                                              output_transformation_arguments){

  if(is.null(plan) || any(!is.na(plan$source_transforms))){
    return(FALSE)
  }
  on_grid <- is.na(plan$residue_locations)
  ordered <- vapply(plan$groups[on_grid], function(group){
    is.prior.ordered(group$prior)
  }, logical(1))
  regularized <- vapply(plan$groups[on_grid], function(group){
    is.prior.regularized_term(group$prior)
  }, logical(1))
  continuous <- vapply(plan$groups[on_grid], function(group){
    (is.prior.simple(group$prior) || is.prior.ordered(group$prior)) &&
      .prior_density_continuous_prior(group$prior)
  }, logical(1))
  if(!any(on_grid) || !all(continuous) ||
     (plan$n_grid < .prior_linear_density_large_grid() && !any(ordered) && !any(regularized))){
    return(FALSE)
  }
  if(any(ordered)){
    # an output map is applied to the built grid, whose transformed values
    # can collapse (see the affine conditions below), so it is built at once
    if(!is.null(output_transformation)){
      return(FALSE)
    }
    # every ordered term is one allocation share of one slice: a product of
    # shares, whose quadrature can resolve no value, is built at once
    route <- tryCatch(
      .prior_density_route_linear(prior_list, plan$weights, plan$source_transforms, n_grid),
      error = function(e) NULL
    )
    if(is.null(route) || .prior_density_route_has_leaf(route, c("atom", "unknown", "ordered_product"))){
      return(FALSE)
    }
    # the steps of the build before the product quadrature run now, so that
    # their refusals stay at construction; they also give the grid size each
    # level keeps, and the built grid's size (the largest, a continuous scalar
    # source keeping the plan's) must be the plan's, which the deferred
    # density reports
    sizes <- 1L
    for(group in plan$groups[on_grid][ordered]){
      size <- .prior_ordered_level_grid_size(group, plan$dx, plan$n_grid, tail_prob)
      if(is.null(size)){
        return(FALSE)
      }
      sizes <- c(sizes, size)
    }
    if(all(ordered) && max(sizes) != plan$n_grid){
      return(FALSE)
    }
  }
  is.null(output_transformation) ||
    .prior_density_affine_output_map(output_transformation, output_transformation_arguments)
}

# The additive plan of a combination (.prior_linear_additive_plan()), NULL with
# a product group, for validated arguments ('weights' without zeros).
.prior_linear_combination_plan <- function(prior_list, weights, n_grid, tail_prob,
                                           source_transforms, grid_spacing){

  split <- .prior_linear_split_multiply_groups(prior_list, weights)
  if(length(split$product_groups) > 0L){
    return(NULL)
  }
  .prior_linear_additive_plan(prior_list, split$additive_weights, n_grid, tail_prob,
                              source_transforms, grid_spacing)
}

# The prior of the multiplier of a product group of a combination ('split' from
# .prior_linear_split_multiply_groups()), after its structural refusals: a
# multiplier without a scalar prior of its own, a nested product, and a
# multiplier that also enters with its own weight.
.prior_linear_product_group_multiplier <- function(prior_list, split, product_group){

  multiplier <- product_group$multiplier
  if(!multiplier %in% names(prior_list)){
    stop("No prior distribution was found for 'multiply_by' parameter '", multiplier, "'.", call. = FALSE)
  }
  multiplier_prior <- prior_list[[multiplier]]
  if(is.null(multiplier_prior) || !is.prior(multiplier_prior)){
    stop("The 'multiply_by' parameter '", multiplier, "' does not have a supported prior distribution.", call. = FALSE)
  }
  if(!is.null(attr(multiplier_prior, "multiply_by"))){
    stop("Nested 'multiply_by' prior densities are not supported.", call. = FALSE)
  }
  if(.prior_linear_prior_dimension(multiplier_prior) != 1L){
    stop("The 'multiply_by' parameter '", multiplier, "' must have a scalar prior distribution.", call. = FALSE)
  }
  # The product and the multiplier's own term share one random variable,
  # so they cannot be convolved as independent components.
  multiplier_columns <- .prior_linear_prior_columns(multiplier, multiplier_prior)
  if(any(split$additive_weights[intersect(multiplier_columns, names(split$additive_weights))] != 0)){
    stop(
      "The prior density of this linear combination is unavailable because '",
      multiplier, "' enters it both as the 'multiply_by' scale of other ",
      "coefficients and with its own weight, which makes the terms dependent. ",
      "Evaluate the terms separately.",
      call. = FALSE
    )
  }
  multiplier_prior
}

# The combination with its numerical grid, for validated arguments ('weights'
# without zeros, 'source_transforms' named by the weights). '.plan' is the
# .prior_linear_additive_plan() of its additive part when the caller has it.
.prior_linear_combination_grid <- function(prior_list, weights, n_grid, tail_prob,
                                           source_transforms, output_transformation,
                                           output_transformation_arguments, grid_spacing,
                                           .record_evaluation = TRUE, .plan = NULL){

  .bt_R2_check_linear_combination(prior_list, weights)
  split <- .prior_linear_split_multiply_groups(prior_list, weights)
  components <- list(
    .prior_linear_additive_combination_density(
      prior_list         = prior_list,
      weights            = split$additive_weights,
      n_grid             = n_grid,
      tail_prob          = tail_prob,
      source_transforms  = source_transforms,
      grid_spacing       = grid_spacing,
      plan               = .plan
    )
  )
  if(length(split$product_groups) > 0){
    for(product_group in split$product_groups){
      multiplier       <- product_group$multiplier
      multiplier_prior <- .prior_linear_product_group_multiplier(prior_list, split, product_group)

      if(is.prior.none(multiplier_prior) || is.prior.point(multiplier_prior)){
        k <- if(is.prior.none(multiplier_prior)) 0 else multiplier_prior$parameters$location
        # the folded weights are not used here: the call refuses a scale that
        # leaves the double range before the numerical product fallback
        .prior_linear_fold_scale(product_group$weights, k)
      }

      linear_dist <- .prior_linear_additive_combination_density(
        prior_list         = product_group$prior_list,
        weights            = product_group$weights,
        n_grid             = n_grid,
        tail_prob          = tail_prob,
        source_transforms  = source_transforms,
        grid_spacing       = grid_spacing
      )

      multiplier_weights <- 1
      names(multiplier_weights) <- multiplier
      multiplier_dist <- .prior_linear_additive_combination_density(
        prior_list         = prior_list[multiplier],
        weights            = multiplier_weights,
        n_grid             = n_grid,
        tail_prob          = tail_prob,
        source_transforms  = source_transforms,
        grid_spacing       = grid_spacing
      )

      # the product from its structural route; the capped product grid only
      # where the product has none
      product <- .prior_linear_density_route_product(
        route  = .prior_density_route_linear(
          prior_list, product_group$weights,
          source_transforms[names(product_group$weights)], n_grid
        ),
        range  = .prior_linear_density_product_range(linear_dist, multiplier_dist),
        points = .prior_linear_density_product_atoms(
          linear_dist$points, .prior_linear_density_continuous_mass(linear_dist),
          multiplier_dist$points, .prior_linear_density_continuous_mass(multiplier_dist)
        ),
        n_grid = n_grid
      )
      if(is.null(product)){
        product <- .prior_linear_density_product(
          linear_dist,
          multiplier_dist,
          n_grid = n_grid
        )
        if(any(vapply(product_group$prior_list, function(p){
          isTRUE(attr(p, "regularized_lasso_direction", exact = TRUE))
        }, logical(1)))){
          attr(product, "product_grid_resolution") <- list(resolved = FALSE,
            cause = "unverified_shared_lasso_grid")
        }
      }
      components[[length(components) + 1L]] <- product
    }
  }

  dist <- .prior_linear_density_sum_independent(
    components,
    n_grid       = max(c(n_grid, vapply(components, function(component){
      as.integer(component$n_grid)
    }, integer(1)))),
    grid_spacing = grid_spacing
  )
  dist <- .prior_linear_density_transform(dist, output_transformation,
                                          output_transformation_arguments, n_grid)
  attr(dist, "weights") <- weights
  # whether the grids of product components resolve their densities
  # (.prior_linear_density_route_product()); plots of combinations without
  # a structural route omit a curve built from an unresolved one
  attr(dist, "product_grid_resolution") <- .prior_linear_density_merge_resolution(components)
  if(isTRUE(.record_evaluation)){
    attr(dist, "adaptive_evaluation") <- list(
      kind = "linear_combination",
      arguments = list(
        prior_list = prior_list,
        weights = weights,
        n_grid = n_grid,
        tail_prob = tail_prob,
        source_transforms = source_transforms,
        output_transformation = output_transformation,
        output_transformation_arguments = output_transformation_arguments,
        grid_spacing = grid_spacing
      )
    )
    attr(dist, "numerical_diagnostics") <- list(
      n_grid = n_grid,
      grid_resolution = attr(dist, "grid_resolution", exact = TRUE),
      tail_probability_per_source = tail_prob,
      intended_captured_probability_per_continuous_source =
        max(0, 1 - 2 * tail_prob),
      numerical_range = .prior_linear_density_range(dist),
      grid_normalization =
        attr(dist, "grid_normalization", exact = TRUE),
      fft_clipping =
        attr(dist, "fft_clipping", exact = TRUE),
      adaptive_evaluation = TRUE
    )
  }
  return(.prior_linear_density_normalize(dist, warn = TRUE))
}

# Acceptance of numerical prior heights and region probabilities is purely
# relative (at most 1e-4 of the value), so a small density (a far tail) is not
# accepted on an absolute floor; 'quadrature_floor' is only the absolute
# target of the first QUADPACK pass (see .prior_conditional_normal_quadrature).
.prior_linear_density_refinement_tolerance <- function(){

  list(relative = 1e-4, quadrature_floor = 1e-12)
}

# The one grid-refinement loop of prior-density heights and region
# probabilities. 'densities' are numerical grids with recorded provenance,
# 'evaluate' the functional of one grid (a height at a value or a region
# probability) and 'covers' whether a grid covers the evaluation. Each round
# refines every grid (halving its source spacing and omitting less tail
# probability) and applies the documented criterion to the combined value
# fixed + sum_k w_k g_k with the weighted absolute changes of the grids,
# sum_k w_k |g_k - g_k'| <= 1e-4 * max(|current|, |previous|) (purely
# relative), so changes cannot cancel between grids; at most four refinements
# follow the initial grids. Returns the converged values, their combination,
# the refined grids and the criterion; 'converged = FALSE' with the last
# grids; or NULL when a grid cannot be refined at all.
.prior_linear_density_refine_grids <- function(densities, weights, evaluate,
                                               covers = function(density) TRUE,
                                               fixed = 0){

  combine <- function(values) fixed + sum(weights * values)
  tolerance <- .prior_linear_density_refinement_tolerance()
  previous <- vapply(densities, evaluate, numeric(1))
  refined <- lapply(densities, .prior_linear_density_refinement)
  if(any(vapply(refined, is.null, logical(1)))){
    return(NULL)
  }
  for(i in seq_len(4L)){
    current <- vapply(refined, evaluate, numeric(1))
    total <- combine(current)
    change <- sum(weights * abs(current - previous))
    bound <- tolerance$relative * max(abs(total), abs(combine(previous)))
    if(all(vapply(refined, covers, logical(1))) && is.finite(total) &&
       change <= bound){
      return(list(
        converged       = TRUE,
        values          = current,
        total           = total,
        densities       = refined,
        refinements     = i,
        absolute_change = change,
        error_bound     = bound
      ))
    }
    previous <- current
    if(i < 4L){
      next_refined <- lapply(refined, .prior_linear_density_refinement)
      if(any(vapply(next_refined, is.null, logical(1)))){
        break
      }
      refined <- next_refined
    }
  }
  list(converged = FALSE, densities = refined)
}

# Whether a density grid covers 'value'.
.prior_linear_density_covers <- function(density, value){

  !is.null(density$density) &&
    value >= min(density$density$x) && value <= max(density$density$x)
}

# Stops after an unconverged refinement: an ordinate outside the final grids'
# range, or non-convergence of the 'quantity' ("density" or "probability").
.prior_linear_density_stop_refinement <- function(refinement, value = NULL,
                                                  quantity = "density"){

  if(!is.null(refinement) && !is.null(value)){
    outside <- vapply(refinement$densities, function(density){
      final_range <- .prior_linear_density_range(density)
      value < final_range[1L] || value > final_range[2L]
    }, logical(1))
    if(any(outside)){
      stop(
        "The requested ordinate remains outside the numerical approximation ",
        "range after adaptive extension.",
        call. = FALSE
      )
    }
  }
  message <- paste0("Adaptive prior-", quantity,
                    " evaluation did not converge within the ",
                    "documented grid-refinement error criterion.")
  if(identical(quantity, "probability")){
    stop(errorCondition(message, call = NULL,
      class = c("BayesTools_prior_region_probability_rejected",
                "BayesTools_hypothesis_region"), diagnostics = refinement))
  }
  stop(message, call. = FALSE)
}

# A simple continuous scalar prior with a numeric interval support: the
# multiplier of a scale mixture or a term of a two-term convolution.
.prior_density_simple_continuous <- function(prior){

  if(!is.prior(prior) || !is.prior.simple(prior) || is.prior.point(prior) ||
     is.prior.discrete(prior) || is.prior.mixture(prior) ||
     is.prior.spike_and_slab(prior) || is.prior.vector(prior) ||
     .is_prior_expression(prior) ||
     !is.null(attr(prior, "multiply_by", exact = TRUE)) ||
     !.prior_density_ordinate_parameters_numeric(prior)){
    return(FALSE)
  }
  bounds <- unlist(prior$truncation[c("lower", "upper")], use.names = FALSE)
  is.numeric(bounds) && length(bounds) == 2L && !anyNA(bounds) && bounds[1L] < bounds[2L]
}

# Conditional-normal specification of a product term X = a + b * s: an
# additive part a (normal terms and points; a_s = 0 when it is deterministic),
# a multiplied normal part b ~ N(b_m, b_s) with b_s > 0 and a simple continuous
# multiplier s. Given s, X is normal with mean a_m + b_m s and SD
# sqrt(a_s^2 + b_s^2 s^2); with a_s = 0 it is a pure scale mixture. NULL for
# other products.
.prior_conditional_normal_spec <- function(prior_list, split, source_transforms){

  if(length(split$product_groups) != 1L){
    return(NULL)
  }
  product <- split$product_groups[[1L]]
  multiplier <- prior_list[[product$multiplier]]
  if(!.prior_density_simple_continuous(multiplier) ||
     .prior_linear_prior_dimension(multiplier) != 1L){
    return(NULL)
  }
  bounds <- unlist(multiplier$truncation[c("lower", "upper")], use.names = FALSE)
  additive_groups <- .prior_linear_weight_groups(prior_list, split$additive_weights)
  product_groups <- .prior_linear_weight_groups(product$prior_list, product$weights)
  if(length(intersect(names(additive_groups), names(product_groups))) > 0L ||
     product$multiplier %in% c(names(additive_groups), names(product_groups))){
    return(NULL)
  }
  multiplied <- .prior_density_ordinate_linear_normal(
    product$prior_list, product$weights, source_transforms, 0
  )
  if(is.null(multiplied) || !identical(multiplied$method, "linear_normal") ||
     !isTRUE(multiplied$exact) ||
     !is.finite(multiplied$provenance$sd) || multiplied$provenance$sd <= 0){
    return(NULL)
  }
  additive <- .prior_density_ordinate_linear_normal(
    prior_list, split$additive_weights, source_transforms, 0
  )
  if(is.null(additive)){
    # a deterministic additive part (points only): a pure scale mixture
    additive_mean <- .prior_density_ordinate_deterministic_offset(
      prior_list, split$additive_weights, source_transforms
    )
    if(is.null(additive_mean) || !is.finite(additive_mean)){
      return(NULL)
    }
    additive_sd <- 0
  }else{
    if(!identical(additive$method, "linear_normal") || !isTRUE(additive$exact) ||
       !is.finite(additive$provenance$sd) || additive$provenance$sd <= 0){
      return(NULL)
    }
    additive_mean <- additive$provenance$mean
    additive_sd <- additive$provenance$sd
  }
  list(
    additive_mean = additive_mean,
    additive_sd = additive_sd,
    product_mean = multiplied$provenance$mean,
    product_sd = multiplied$provenance$sd,
    multiplier = multiplier,
    bounds = bounds,
    sources = list(additive = names(additive_groups),
                   multiplied = names(product_groups), multiplier = product$multiplier)
  )
}

# Integrand of the conditional-normal ordinate over the multiplier s at the
# values 'value' (vectorized over pairs): the conditional normal density of the
# value given s times the multiplier's density. Away from the offset, a pure
# scale mixture has no Gaussian mass at the value where the multiplier is zero
# (the integrand's limit).
.prior_conditional_normal_integrand <- function(spec){

  parts <- .prior_conditional_normal_integrand_parts(spec)
  function(multiplier, value){
    parts$value(parts$shared(multiplier), value)
  }
}

# The integrand in two parts: 'shared(multiplier)' holds the terms that do not
# depend on the value (the conditional moments and the multiplier's log
# density), and 'value(shared, value)' combines them with the value in the
# same arithmetic, so a batched quadrature evaluates the shared terms once per
# distinct node.
.prior_conditional_normal_integrand_parts <- function(spec){

  multiplier_lpdf <- .prior_simple_lpdf_evaluator(spec$multiplier, purpose = "natural_integral")
  evaluate <- function(shared, value){
    residual <- value - shared$mean
    z <- residual / shared$sd
    structural_zero <- spec$additive_sd == 0 & shared$sd == 0
    active <- !structural_zero
    if(any(active & (!is.finite(residual) | !is.finite(z)))){
      .prior_numerical_signal("conditional Normal kernel", "declared", "full precision",
        which(active & (!is.finite(residual) | !is.finite(z))),
        "Required residual or standardization lost representable range", error = TRUE)
    }
    log_kernel <- stats::dnorm(z, log = TRUE) - log(shared$sd)
    if(any(active & !is.finite(log_kernel))){
      .prior_numerical_signal("conditional Normal kernel", "declared", "logarithmic",
        which(active & !is.finite(log_kernel)), "The finite Normal kernel lost logarithmic range", error = TRUE)
    }
    out <- log_kernel + shared$log_density
    out[structural_zero] <- -Inf
    out
  }
  list(
    shared = function(multiplier){
      conditional <- .prior_conditional_normal_moments(spec, multiplier)
      list(mean = conditional$mean, sd = conditional$sd,
           log_density = .prior_quadrature_log_density(spec$multiplier, multiplier, multiplier_lpdf))
    },
    value = function(shared, value){
      exp(evaluate(shared, value))
    },
    log_value = evaluate
  )
}

# Values of 'x' where the conditional-normal density is not the regular
# integral: the offset of a pure scale mixture.
.prior_conditional_normal_special <- function(spec, x){

  spec$additive_sd == 0 & x == spec$additive_mean
}

# Whether the conditional-normal quadrature at the values 'x' keeps full
# precision. A pure scale mixture a_m + b s (b ~ N(b_m, b_s)) is the scale
# product with a normal factor: its distance x - a_m from the offset and the
# distances standardized by b_s and b_m (the scale peak near
# s = |x - a_m| / b_s, the location peak near (x - a_m) / b_m) must be
# representable at full precision (.prior_density_affine_full_precision()),
# as for the scale-product leaf. With an additive normal term (a_s > 0) the
# value enters only through Gaussian kernels of x - a_m - b_m s with SD at
# least a_s, whose relative change under an absolute rounding of at most the
# smallest subnormal is negligible, so every value keeps full precision.
.prior_conditional_normal_full_precision <- function(spec, x){

  if(spec$additive_sd > 0){
    return(rep(TRUE, length(x)))
  }
  .prior_density_affine_full_precision(
    x, spec$additive_mean, c(spec$product_sd, spec$product_mean)
  )
}

# Batched plan of the conditional-normal density at the values 'x'
# (.prior_density_route_quadrature_density()): the values classified by the
# ordinate itself ('special'), and for the others the ordinate's integrand and
# breakpoints; 'batch' is FALSE when the integrand has an integrable
# singularity, i.e. the multiplier's density is infinite at a finite bound
# (except at zero for a pure scale mixture, where the Gaussian factor
# vanishes faster than any power). The integrand and breakpoints of such a
# plan are included only with 'singular' (see
# .prior_density_route_quadrature_density()), and never when the multiplier
# has a strong singularity at any bound (.prior_density_strong_singularity()).
.prior_conditional_normal_density_plan <- function(spec, x, singular = FALSE){

  # values without full precision take the ordinate, which has no value there
  special <- .prior_conditional_normal_special(spec, x) |
    !.prior_conditional_normal_full_precision(spec, x)
  setup <- .prior_conditional_normal_breakpoint_setup(spec$multiplier, spec$bounds)
  bounds <- c(setup$lower, setup$upper)
  batch <- !any(setup$singular & !(spec$additive_sd == 0 & bounds == 0))
  if(!batch && (!isTRUE(singular) ||
                .prior_density_strong_singularity(spec$multiplier, bounds))){
    return(list(batch = FALSE, special = special))
  }
  regular <- x[!special]
  parts <- .prior_conditional_normal_integrand_parts(spec)
  list(
    batch       = batch,
    special     = special,
    integrand   = list(
      shared = parts$shared,
      value  = function(shared, index) parts$value(shared, regular[index]),
      log_value = function(shared, index) parts$log_value(shared, regular[index])
    ),
    breakpoints = .prior_conditional_normal_breakpoints_values(spec, regular, setup)
  )
}

.prior_conditional_normal_ordinate <- function(spec, value, n_grid){

  # A pure scale mixture (a_s = 0) at its offset a_m is classified from the
  # multiplier's declared behavior at zero.
  if(.prior_conditional_normal_special(spec, value)){
    return(.prior_conditional_normal_offset_ordinate(spec, value, n_grid))
  }
  if(!.prior_conditional_normal_full_precision(spec, value)){
    return(.prior_density_ordinate_imprecise(
      value, "The distance of the requested value from the scale mixture's offset",
      "conditional_normal_mixture",
      list(kind = "conditional_normal_mixture",
           additive = c(mean = spec$additive_mean, sd = spec$additive_sd),
           multiplied = c(mean = spec$product_mean, sd = spec$product_sd),
           multiplier = .prior_density_ordinate_prior_provenance(spec$multiplier),
           independent_sources = spec$sources,
           structural_regularity = "scale_mixture_away_from_offset")
    ))
  }
  # The integral runs over the other term's (the multiplier's) declared
  # support, split at breakpoints so that no piece is dominated by mass that
  # its initial quadrature rule cannot see (a narrow Gaussian peak, or a
  # concentrated other term far from zero). Each piece is an independent
  # integral with the full evaluation budget and its own diagnostics; the
  # ordinate is their sum, and the acceptance criterion applies to the total.
  integrand <- .prior_conditional_normal_integrand(spec)
  parts <- .prior_conditional_normal_integrand_parts(spec)
  integral <- tryCatch(.prior_conditional_normal_quadrature(
    function(multiplier) integrand(multiplier, value),
    .prior_conditional_normal_breakpoints(spec, value), n_grid,
    zero_message = "zero ordinate for a structurally positive density",
    log_integrand = function(multiplier) parts$log_value(parts$shared(multiplier), value)
  ), BayesTools_numerical_condition = function(condition) condition)
  if(inherits(integral, "BayesTools_numerical_condition")){
    return(.prior_density_ordinate_imprecise(value, integral$reason, "conditional_normal_mixture",
      list(kind = "conditional_normal_mixture", numerical_condition = integral)))
  }
  .prior_density_quadrature_ordinate(
    value, integral, "conditional_normal_mixture",
    list(
      kind = "conditional_normal_mixture",
      additive = c(mean = spec$additive_mean, sd = spec$additive_sd),
      multiplied = c(mean = spec$product_mean, sd = spec$product_sd),
      multiplier = .prior_density_ordinate_prior_provenance(spec$multiplier),
      independent_sources = spec$sources,
      structural_regularity = if(spec$additive_sd > 0){
        "positive_variance_gaussian_convolution"
      }else{
        "scale_mixture_away_from_offset"
      }
    )
  )
}

# The regular ordinate of a quadrature leaf (conditional-normal mixture, scale
# product, two-term convolution) from its integral, with the integration
# record in its provenance. An accepted integral value below
# .Machine$double.xmin is subnormal and rounded to a multiple of the smallest
# subnormal, so its log has no value there (the full-precision rule,
# .prior_density_full_precision(): the log image of a half-Cauchy product was
# off by 1.2e-2 at z = 370, where the product's density is 4e-322); plotted
# densities keep it as a display estimate.
.prior_density_quadrature_ordinate <- function(value, integral, method, provenance){

  provenance$integration <- integral$integration
  if(isTRUE(integral$value > 0) && !.prior_density_full_precision(integral$value)){
    provenance$integration$estimate <- integral$value
    return(.prior_density_ordinate_imprecise(
      value, "The density at the requested value", method, provenance
    ))
  }
  .prior_density_ordinate_result(
    value = value, behavior = "regular",
    log_density = log(integral$value), exact = TRUE,
    method = method, provenance = provenance
  )
}

# Ordinate of a pure scale mixture X = a_m + b * s (b ~ N(b_m, b_s)) at its
# offset a_m. Given s, the normal density at a_m is phi(b_m / b_s) / (b_s |s|),
# so f(a_m) = phi(b_m / b_s) / b_s * E[1 / |s|]. The expectation is finite
# exactly when the multiplier's density vanishes at zero (a density that
# vanishes like |s|^p, p > 0, at zero, or zero outside its support); a positive
# or infinite multiplier density at zero makes it infinite.
.prior_conditional_normal_offset_ordinate <- function(spec, value, n_grid){

  multiplier_zero <- .prior_density_ordinate_primitive(spec$multiplier, 0)
  multiplier_behavior <- .prior_density_ordinate_continuous_behavior(multiplier_zero)
  provenance <- list(
    kind = "conditional_normal_mixture",
    additive = c(mean = spec$additive_mean, sd = spec$additive_sd),
    multiplied = c(mean = spec$product_mean, sd = spec$product_sd),
    multiplier = .prior_density_ordinate_prior_provenance(spec$multiplier),
    independent_sources = spec$sources,
    structural_regularity = "scale_mixture_offset",
    multiplier_at_zero = multiplier_behavior
  )
  if(multiplier_behavior %in% c("regular", "infinite")){
    provenance$kind <- "product_singularity"
    return(.prior_density_ordinate_result(
      value       = value,
      behavior    = "infinite",
      log_density = Inf,
      exact       = TRUE,
      method      = "conditional_normal_mixture",
      reason      = paste0(
        "A normal term multiplied by a scale whose density at zero is positive ",
        "or infinite has an infinite density at the requested value."
      ),
      provenance  = provenance
    ))
  }
  if(!identical(multiplier_behavior, "zero")){
    return(.prior_density_ordinate_result(
      value       = value,
      behavior    = "unknown",
      log_density = NA_real_,
      exact       = FALSE,
      method      = "unsupported_provenance",
      provenance  = provenance
    ))
  }
  moment <- .prior_density_inverse_moment(spec$multiplier, n_grid)
  provenance$inverse_moment <- .prior_inverse_moment_provenance(moment)
  if(!is.null(moment$integration)){
    provenance$integration <- moment$integration
  }
  offset <- .prior_inverse_moment_offset(moment,
    c(stats::dnorm(spec$product_mean / spec$product_sd, log = TRUE), -log(spec$product_sd)))
  provenance$offset_log_arithmetic <- .prior_inverse_moment_provenance(offset)
  if(!isTRUE(offset$available)){
    return(.prior_density_ordinate_imprecise(value,
      paste0("The offset inverse-moment calculation (", offset$reason, ")"),
      "conditional_normal_mixture", provenance))
  }
  .prior_density_ordinate_result(
    value = value, behavior = "regular", log_density = offset$log_value,
    exact = TRUE, method = "conditional_normal_mixture", provenance = provenance
  )

}

# E[1 / |s|] of a simple continuous prior whose density vanishes at zero:
# closed forms for the untruncated gamma (shape > 1), inverse-gamma, lognormal
# and beta (alpha > 1) families, otherwise the quadrature of f(s) / |s| over
# the support, split at zero and the prior's quantiles, with the acceptance
# criterion of the conditional-normal quadrature (value NA when rejected).
# With 'power' p other than 1, E[|s|^(-p)] by that quadrature only (the
# variance of a nested SD at zero, R/prior-density-beta-product.R).
.prior_density_inverse_moment <- function(prior, n_grid, power = 1){

  family <- prior$distribution
  parameters <- prior$parameters
  lower <- prior$truncation$lower
  upper <- prior$truncation$upper
  operands <- NULL
  log_value <- if(power != 1){
    NULL
  }else if(identical(family, "gamma") && lower == 0 && upper == Inf && parameters$shape > 1){
    operands <- c(log(parameters$rate), log(parameters$shape - 1))
    operands[1L] - operands[2L]
  }else if(identical(family, "invgamma") && lower == 0 && upper == Inf){
    operands <- c(log(parameters$shape), log(parameters$scale))
    operands[1L] - operands[2L]
  }else if(identical(family, "lognormal") && lower == 0 && upper == Inf){
    half_square <- (parameters$sdlog * .5) * parameters$sdlog
    operands <- c(-parameters$meanlog, half_square)
    operands[1L] + operands[2L]
  }else if(identical(family, "beta") && lower == 0 && upper == 1 && parameters$alpha > 1){
    log_denominator <- log(parameters$alpha - 1)
    log_numerator <- .prior_normal_logaddexp(log_denominator, log(parameters$beta))
    operands <- c(log_numerator, log_denominator)
    log_numerator - log_denominator
  }else{
    NULL
  }
  if(!is.null(log_value)){
    estimate <- 8 * .Machine$double.eps * sum(abs(c(operands, log_value)))
    return(.prior_inverse_moment_result(log_value, error_estimate = estimate))
  }

  spec <- list(additive_mean = 0, additive_sd = 1, product_mean = 0,
               product_sd = 0, multiplier = prior, bounds = c(lower, upper))
  points <- .prior_conditional_normal_breakpoints(spec, 0, extra = 0)
  prior_lpdf <- tryCatch(.prior_simple_lpdf_evaluator(prior, purpose = "natural_integral"),
    BayesTools_numerical_unavailable = function(condition) condition)
  if(inherits(prior_lpdf, "BayesTools_numerical_unavailable")){
    return(.prior_inverse_moment_result(NA_real_, "quadrature", reason = prior_lpdf$message))
  }
  integral <- .prior_conditional_normal_quadrature(
    function(s){
      out <- numeric(length(s))
      active <- s != 0
      log_kernel <- -power * log(abs(s[active]))
      if(any(!is.finite(log_kernel))){
        .prior_numerical_signal("inverse-moment integration kernel", prior$distribution, "log",
          which(active)[!is.finite(log_kernel)], "The required kernel lost representable range", error = TRUE)
      }
      out[active] <- exp(prior_lpdf(s[active]) + log_kernel)
      out
    },
    points, n_grid,
    zero_message = "zero inverse moment of a structurally positive density"
  )
  .prior_inverse_moment_result(log(integral$value), "quadrature",
    reason = if(is.na(integral$value)) "The inverse-moment quadrature is unavailable." else NULL,
    integration = integral$integration, value = integral$value)
}

# Region probability P(X in region) of the same conditional-normal mixture:
# the 1-D integral over the multiplier (the other term of a Gaussian
# convolution) s of its density times the Gaussian probability of the region's
# disjoint intervals, int f(s) sum_j [Phi((u_j - mu(s)) / sd(s)) -
# Phi((l_j - mu(s)) / sd(s))] ds (infinite bounds allowed). It uses the
# ordinate's quadrature: the same breakpoints, with a Gaussian-peak window
# around the location s* of every finite interval endpoint under the
# ordinate's peak guard (so always for Gaussian convolutions; the Gaussian
# interval probability changes over about one local SD there), the full budget
# per piece, and the acceptance criterion on the total; a region with a
# positive Gaussian variance never has zero probability, so an exactly zero
# total is rejected as for the ordinate (also when the probability underflows,
# or when it comes only from the pieces evaluated as c = 0 below).
# Unlike the ordinate, whose Gaussian factor vanishes away from its peak, the
# integrand on a piece that the region covers entirely is the other term's
# density itself, which QUADPACK integrates poorly in heavy tails. For a
# Gaussian convolution X = G + w T, G ~ N(m, s), a piece [a, b] that lies
# entirely outside every window t*_e +- 10 s / |w| of the finite region
# endpoints e is therefore evaluated exactly as c * (F(b) - F(a)) with T's
# declared distribution function F: the mean m + w t of G is then at least
# 10 SDs from every region bound, so the Gaussian region probability is
# c = 1 (mean inside the region) or c = 0 (outside) to within
# P(|G - m| > 10 s) = 2 * Phi(-10) ~= 1.5e-23, and the piece's absolute error
# is at most 1.5e-23 * (F(b) - F(a)). The window bounds are breakpoints, so
# only pieces inside the windows use QUADPACK. Known limitation: conditional-
# normal scale mixtures (b_s > 0) integrate every piece; for heavy-tailed
# multipliers (e.g. half-Cauchy or inverse-gamma(1)), QUADPACK flags the
# infinite end piece of a region with an infinite bound ("roundoff error",
# "probably divergent") and the probability stops.
.prior_conditional_normal_region <- function(spec, intervals, n_grid){

  lower <- intervals[, 1L]
  upper <- intervals[, 2L]
  multiplier_lpdf <- .prior_simple_lpdf_evaluator(spec$multiplier, purpose = "natural_integral")
  integrand <- function(multiplier){
    conditional <- .prior_conditional_normal_moments(spec, multiplier)
    probability <- 0
    for(i in seq_along(lower)){
      probability <- probability + .prior_normal_interval_probability(
        lower[i], upper[i], conditional$mean, conditional$sd
      )
    }
    if(any(!is.finite(probability))){
      .prior_numerical_signal("conditional Normal region kernel", "declared", "finite",
        which(!is.finite(probability)), "The required probability kernel is unavailable", error = TRUE)
    }
    log_density <- multiplier_lpdf(multiplier)
    out <- numeric(length(multiplier))
    positive <- probability > 0
    out[positive] <- exp(log(probability[positive]) + log_density[positive])
    out
  }
  endpoints <- c(lower, upper)
  endpoints <- unique(endpoints[is.finite(endpoints)])
  exact_piece <- NULL
  if(isTRUE(spec$product_sd == 0) && isTRUE(spec$product_mean != 0) &&
     length(endpoints) > 0L){
    # the same arithmetic as the peak windows of the breakpoints
    centre <- (endpoints - spec$additive_mean) / spec$product_mean
    width <- .prior_conditional_normal_peak_width(spec, centre)
    window_lower <- centre + (-10) * width
    window_upper <- centre + 10 * width
    exact_piece <- function(a, b){
      if(!all(b <= window_lower | a >= window_upper)){
        return(NULL)
      }
      interior <- if(is.finite(a) && is.finite(b)){
        a / 2 + b / 2
      }else if(is.finite(b)){
        b - 1 - abs(b)
      }else if(is.finite(a)){
        a + 1 + abs(a)
      }else{
        0
      }
      mean <- spec$additive_mean + interior * spec$product_mean
      mass <- .prior_region_prior_mass(spec$multiplier, matrix(c(a, b), 1L))
      list(
        value       = if(any(mean > lower & mean < upper)) mass else 0,
        abs.error   = 2 * stats::pnorm(-10) * mass,
        message     = "OK",
        evaluations = 0L
      )
    }
  }
  .prior_conditional_normal_quadrature(
    integrand, .prior_conditional_normal_breakpoints(spec, endpoints), n_grid,
    zero_message = "zero probability for a structurally positive region",
    exact_piece = exact_piece
  )
}

# Scale products X = c + w * L * m(s) of a simple continuous term L (not a
# full-support normal, which is the conditional-normal route) and a simple
# continuous multiplier s mapped by m: the ordered-level route with a
# non-normal total (L = total, s = its Beta allocation share, m the identity),
# 'multiply_by' products of a non-normal coefficient prior (m the identity),
# and allocation-derived random-effect SDs (L = the scale prior, s = a Beta
# allocation share, m(s) = sqrt(k s), the 'sqrt' map with scale k). Away from
# the offset c the density is the 1-D integral
# f(x) = int f_s(s) f_L((x - c) / (w m(s))) / |w m(s)| ds over the
# multiplier's support, evaluated by the conditional-normal quadrature (split
# at the multiplier's bounds and quantiles, at its zero, and at the images
# s = m^-1((x - c) / (w q)) of L's quantiles and finite bounds q); the offset
# is classified from the declared behaviors of L and m(s) at zero. The SDs of
# nested allocations with two shares (after exact reductions) take the law of
# U = log(S_1 S_2) as the multiplier (.prior_beta_product_law(),
# R/prior-density-beta-product.R) with m(u) = sqrt(k exp(u)), the 'sqrt_exp'
# map with scale k: the integral runs over u on (-Inf, 0), where the density
# of the product, singular at P = 0 for small shapes, decays exponentially.
.prior_scale_product_spec <- function(offset, scale, factor, multiplier, sources,
                                      map = NULL){

  product <- .prior_beta_product_is(multiplier)
  if(!is.null(map) || product){
    beta_share <- identical(multiplier$distribution, "beta") &&
      isTRUE(multiplier$truncation$lower == 0) &&
      isTRUE(multiplier$truncation$upper == 1)
    valid_scale <- is.numeric(map$scale) && length(map$scale) == 1L &&
      is.finite(map$scale) && map$scale > 0
    if(!valid_scale || !((identical(map$type, "sqrt") && beta_share) ||
                         (identical(map$type, "sqrt_exp") && product))){
      stop("Scale-product multiplier maps are square roots of scaled Beta shares or of products of two.",
           call. = FALSE)
    }
  }
  list(
    offset     = offset,
    scale      = scale,
    factor     = factor,
    multiplier = multiplier,
    bounds     = if(product) c(-Inf, 0) else
      unlist(multiplier$truncation[c("lower", "upper")], use.names = FALSE),
    sources    = sources,
    map        = map
  )
}

# The mapped multiplier m(s) of a scale product (the identity without a map)
# and its inverse on the mapped values (NA where no share maps to them). The
# square-root map is sqrt(k s) and its inverse v^2 / k while these
# intermediates are normal doubles, and otherwise sqrt(k) sqrt(s) and
# (v / sqrt(k))^2, whose intermediates stay normal for every admitted k
# (sqrt(k) is normal for any positive double k): k s and v^2 round to
# subnormals for a small k (k = 2.2e-308, s near 1e-16), which put the image
# of a bound of a U[1, 2] scale at 2.22e-16 instead of 1.67e-16 and made the
# SD 3.8e-162 of sqrt(k S), S ~ Beta(1, 1), 32% high with an exact ordinate.
# The split form everywhere moved ordinary quadratures by up to 256 units in
# the last place, so it is used only where the direct form loses its
# intermediates. A mapped value that is itself subnormal is refused by the
# integrand (.prior_scale_product_integrand_parts()). The map of the law of
# log(S_1 S_2) is exp((log(k) + u) / 2) inside its support and sqrt(k), the
# physical end of the one-share map, at its end u = 0: exp(log(k) / 2) is a
# few units in the last place below it (k = 2^300: 1.3e-14 relative), which
# moved the hull's end below values of the support, where an ordinate and a
# tail region were certified zero.
.prior_scale_product_map <- function(spec, s){

  if(is.null(spec$map)){
    return(s)
  }
  if(identical(spec$map$type, "sqrt_exp")){
    out <- exp((log(spec$map$scale) + s) / 2)
    out[!is.na(s) & s == 0] <- sqrt(spec$map$scale)
    return(out)
  }
  product <- spec$map$scale * s
  out <- sqrt(product)
  split <- !is.na(s) & s > 0 & !.prior_density_full_precision(product)
  out[split] <- sqrt(spec$map$scale) * sqrt(s[split])
  out
}

.prior_scale_product_map_inverse <- function(spec, v){

  if(is.null(spec$map)){
    return(v)
  }
  if(identical(spec$map$type, "sqrt_exp")){
    out <- 2 * log(v) - log(spec$map$scale)
    out[!is.finite(v) | v <= 0] <- NA_real_
    return(out)
  }
  square <- v^2
  out <- square / spec$map$scale
  split <- !is.na(v) & v > 0 & (!.prior_density_full_precision(square) | !.prior_density_full_precision(out))
  out[split] <- (v[split] / sqrt(spec$map$scale))^2
  out[!is.finite(v) | v < 0] <- NA_real_
  out
}

# Quadrature settings of a scale product: the multiplier's breakpoints, no
# Gaussian peak window. 'setup' holds the value-independent parts, among them
# the factor's finite nonzero support bounds, whose images are protected, also
# for the law of log(S_1 S_2): its images are logarithms, where the merge
# width of 1e-9 is relative, but still wider than the distance between the
# images of the bounds of a narrow factor (a uniform scale on
# [1, 1 + 2^-25], whose log image -14.914122846632383 was merged into the
# quantile image 1.2e-9 away; the SD 0.001 times shares Beta(0.25, 0.3) and
# Beta(0.75, 0.3) with k = 3 was 2.0% low with an exact ordinate).
.prior_scale_product_breakpoint_setup <- function(spec){

  factor_bounds <- unlist(spec$factor$truncation[c("lower", "upper")], use.names = FALSE)
  quantiles <- tryCatch(
    suppressWarnings(as.numeric(quant(
      spec$factor, c(1e-6, 1e-3, .02, .25, .5, .75, .98, 1 - 1e-3, 1 - 1e-6)
    ))),
    error = function(e) numeric()
  )
  targets <- c(quantiles, factor_bounds)
  law <- .prior_beta_product_is(spec$multiplier)
  list(
    targets    = targets[is.finite(targets) & targets != 0],
    bounds     = factor_bounds[is.finite(factor_bounds) & factor_bounds != 0],
    spec       = list(additive_mean = 0, additive_sd = 1, product_mean = 0, product_sd = 0,
                      multiplier = spec$multiplier, bounds = spec$bounds),
    multiplier = if(law){
      .prior_beta_product_breakpoint_setup(spec$multiplier)
    }else{
      .prior_conditional_normal_breakpoint_setup(spec$multiplier, spec$bounds)
    }
  )
}

# The error of a scale-product ordinate from the location of the jumps of its
# integrand. The factor's density jumps (or is singular) at its finite nonzero
# bounds q, whose images s_q = m^-1(d / q) are protected breakpoints; but the
# integrand places each jump by its own rounded argument d / m(s), and the
# image is itself a few roundings from the exact one, so the jump is known
# only to within the band of .prior_scale_product_image_width() around s_q.
# The part of the integral in the band may be counted on the wrong side of the
# jump, so the bound of that part (.prior_scale_product_interval_bound()) is
# added to the ordinate's error. The bound is negligible unless the
# integrand's domain is not much wider than the band: next to the end of the
# support of a product with a factor bounded above (the SD
# 2 sqrt(2) (1 - 1e-13) of a normal(0, 1) scale on [0, 2] times sqrt(2 S),
# S ~ Beta(1, 2), was 5e-4 low with a quadrature error estimate of 1e-14), or
# for a factor whose support is a few units in the last place wide (uniform on
# [1, 1 + 2^-51]); such values are refused. The integrand at the ends of the
# band is no bound: both ends of the band of each image of that uniform scale
# times sqrt(3 S), S ~ Beta(1.5, 1), lie outside its active interval at the SD
# 0.1, where the integrand is 2e15. An image clearly beyond an end of the
# multiplier's support (.prior_scale_product_image_position()) is no jump
# inside it and has no band; an image within its band of an end leaves the
# side of the jump open, and the ordinate is refused with a numerical
# condition, unless the requested 'value' decides the side by its exact
# comparison with an exact corner (.prior_scale_product_image_position(); the
# vertex 1 - 2^-53 of a U(1, 2) scale times sqrt(S), S ~ U(0, 1), whose
# density is the value itself); the band of such an image is counted as for
# an image inside the support.
.prior_scale_product_location_error <- function(spec, distance, setup, value = NULL){

  if(length(setup$bounds) == 0L){
    return(0)
  }
  images <- .prior_scale_product_map_inverse(spec, distance / setup$bounds)
  bounds <- setup$bounds[is.finite(images)]
  images <- images[is.finite(images)]
  if(length(images) == 0L){
    return(0)
  }
  width <- .prior_scale_product_image_width(spec, distance, bounds, images)
  position <- .prior_scale_product_image_position(
    spec, images, width, if(is.null(value)) NULL else rep(value, length(images)), bounds
  )
  .prior_scale_product_image_refusal(position)
  inside <- which(position %in% c("inside", "resolved"))
  lower <- pmax(images - width, spec$bounds[1L])
  upper <- pmin(images + width, spec$bounds[2L])
  sum(vapply(inside, function(i){
    .prior_scale_product_interval_bound(spec, distance, lower[i], upper[i])
  }, numeric(1)))
}

# The position of the images of the factor's bounds against the ends of the
# multiplier's support, with the image's band 'width' as the margin
# (.prior_density_critical_position()): "margin" within the band of an end,
# where the side of the jump is open; otherwise "beyond" an end (the jump
# lies outside the support) or "inside" (NA for NA images). With the
# requested values 'value' and the factor bounds 'bounds' of the images, an
# image within the band of an end e whose corner c = c_0 + w q m(e) is exact
# (.prior_scale_product_corners()) is placed by the exact comparison of the
# value with the corner: the exact image s* of the bound q has
# m(s*) - m(e) = (value - c) / (w q), with the map increasing, so
# sign(s* - e) = sign(value - c) sign(w) sign(q); such an image is
# "resolved" (inside the support) or "beyond".
.prior_scale_product_image_position <- function(spec, images, width, value = NULL, bounds = NULL){

  margin <- rep(FALSE, length(images))
  beyond <- rep(FALSE, length(images))
  resolved <- rep(FALSE, length(images))
  corners <- NULL
  for(side in c(-1, 1)){
    end <- spec$bounds[if(side > 0) 2L else 1L]
    if(!is.finite(end)){
      next
    }
    position <- side * .prior_density_critical_position(images, end, width)
    open <- which(!is.na(position) & position == 0)
    if(length(open) > 0L && !is.null(value)){
      if(is.null(corners)){
        corners <- .prior_scale_product_corners(spec)
        corners <- corners[corners$exact, , drop = FALSE]
      }
      for(i in open){
        corner <- corners$value[corners$bound == bounds[i] & corners$end == end]
        if(length(corner) == 1L && value[i] != corner){
          position[i] <- side * sign(value[i] - corner) * sign(spec$scale) * sign(bounds[i])
          resolved[i] <- position[i] < 0
        }
      }
    }
    margin <- margin | (!is.na(position) & position == 0)
    beyond <- beyond | (!is.na(position) & position > 0)
  }
  out <- ifelse(margin, "margin", ifelse(beyond, "beyond", ifelse(resolved, "resolved", "inside")))
  out[is.na(images)] <- NA_character_
  out
}

# The check of the images of the factor's finite nonzero bounds at the
# distances 'distance' (vectorized; values less the offset over the scale)
# against the ends of the multiplier's support: an image within its band of
# an end refuses with a numerical condition
# (.prior_scale_product_image_refusal()). It runs before anything is
# certified from the support hull, whose end is the image of a bound computed
# in double arithmetic: next to it a value can lie on either side of the
# exact end, unless the requested values 'value' (aligned with 'distance')
# decide it against an exact corner (.prior_scale_product_image_position()).
.prior_scale_product_check_images <- function(spec, distance, value = NULL){

  bounds <- unlist(spec$factor$truncation[c("lower", "upper")], use.names = FALSE)
  keep <- which(is.finite(distance) & distance != 0)
  pairs <- expand.grid(index = keep, bound = bounds[is.finite(bounds) & bounds != 0])
  if(nrow(pairs) == 0L){
    return(invisible(NULL))
  }
  pairs$distance <- distance[pairs$index]
  images <- .prior_scale_product_map_inverse(spec, pairs$distance / pairs$bound)
  images[!is.finite(images)] <- NA_real_
  width <- .prior_scale_product_image_width(spec, pairs$distance, pairs$bound, images)
  .prior_scale_product_image_refusal(.prior_scale_product_image_position(
    spec, images, width, if(is.null(value)) NULL else value[pairs$index], pairs$bound
  ))
}

# The numerical condition of images of the factor's bounds within their band
# of an end of the multiplier's support (an ordinate, or a region with an
# endpoint there, is refused).
.prior_scale_product_image_refusal <- function(position){

  open <- which(!is.na(position) & position == "margin")
  if(length(open) > 0L){
    .prior_numerical_signal("bound image", "scale product", "full precision", open, paste0(
      "The image of a truncation bound of the scale prior is within its rounding of an end of the ",
      "multiplier's support, which leaves the side of the density's jump open"
    ), error = TRUE)
  }
  invisible(NULL)
}

# The half-width of the band around the images s_q = m^-1(d / q) of the
# factor's bounds q within which the integrand's jump lies. The square-root
# map computes the image from d / q, sqrt(k) (or k), a division and a square
# (at most 3.5 units of eps relative), and the integrand places the jump by
# m(s) and d / m(s) (at most 4 units of t, 8 of s), so 16 units of eps |s_q|
# cover both, and an image below .Machine$double.xmin has the resolution of
# the smallest subnormal; the identity map rounds less. The law of
# U = log(S_1 S_2) takes u_q = 2 log(d / q) - log(k) and places the jump by
# log(d) - (log(k) + u) / 2: the roundings of these logarithms are absolute,
# eps times their magnitudes, which gives 8 eps (1 + |log d| + |log q| +
# |log k| + |u_q|) (twice their sum).
.prior_scale_product_image_width <- function(spec, distance, bounds, images){

  eps <- .Machine$double.eps
  if(!is.null(spec$map) && identical(spec$map$type, "sqrt_exp")){
    return(8 * eps * (1 + abs(log(abs(distance))) + abs(log(abs(bounds))) +
                        abs(log(spec$map$scale)) + abs(images)))
  }
  16 * pmax(eps * abs(images), 2^-1074)
}

# An upper bound of the integral of the scale-product integrand
# f_s(s) f_L(t) / |w m(s)|, t = d / m(s), over the multiplier interval
# [lower, upper] of its support. With 1 / |m(s)| = |t| / |d| the integrand is
# f_s(s) |t| f_L(t) / |w d|, so the integral is at most
#   P(lower < s < upper) sup |t| f_L(t) / |w d|                         (a)
# with the supremum over the arguments t of the interval within the factor's
# support (.prior_scale_product_factor_log_tsup(); the interval's
# probability by .prior_log_interval_probability_bound(), and for the law of
# log(S_1 S_2) by .prior_beta_product_log_interval_bound()). Substituting t,
# ds = m(s)^2 dt / (|d| |m'(s)|), it is also at most
#   sup f_s(s) |m(s) / m'(s)| P(t in the arguments) / |w d|             (b)
# with m / m' = s for the identity and 2 s for the square-root map (not used
# for the law: its density has no closed-form supremum). (a) bounds an interval
# next to a singular end of the multiplier (a Beta(1, 0.5) share at 1), (b) one
# next to a singular bound of the factor. An interval that contains the
# multiplier's zero is split there; the arguments are widened by 4 units of
# eps for their rounding. Inf where neither is established.
.prior_scale_product_interval_bound <- function(spec, distance, lower, upper){

  if(!(lower < upper)){
    return(0)
  }
  law <- .prior_beta_product_is(spec$multiplier)
  if(!law && lower < 0 && upper > 0){
    return(.prior_scale_product_interval_bound(spec, distance, lower, 0) +
             .prior_scale_product_interval_bound(spec, distance, 0, upper))
  }
  mapped <- .prior_scale_product_map(spec, c(lower, upper))
  arguments <- sort(distance / mapped)
  arguments <- arguments + c(-1, 1) * 4 * .Machine$double.eps * abs(arguments)
  factor_lower <- max(arguments[1L], spec$factor$truncation$lower)
  factor_upper <- min(arguments[2L], spec$factor$truncation$upper)
  if(is.na(factor_lower) || is.na(factor_upper)){
    return(Inf)
  }
  if(factor_lower > factor_upper){
    return(0)
  }
  # a product of bounds in logarithms: a zero probability or supremum makes
  # the part zero whatever the other factor (also an infinite one)
  log_product <- function(...){
    terms <- c(...)
    if(any(!is.na(terms) & terms == -Inf)) -Inf else sum(terms)
  }
  log_scale <- log(abs(spec$scale)) + log(abs(distance))
  bound_a <- log_product(
    if(law){
      .prior_beta_product_log_interval_bound(spec$multiplier, lower, upper)
    }else{
      .prior_log_interval_probability_bound(spec$multiplier, lower, upper)
    },
    .prior_scale_product_factor_log_tsup(spec$factor, factor_lower, factor_upper)
  ) - log_scale
  bound_b <- if(!law){
    ratio <- if(is.null(spec$map)) max(abs(c(lower, upper))) else 2 * max(abs(c(lower, upper)))
    log_product(
      log(ratio) + .prior_density_interval_log_supremum(spec$multiplier, lower, upper),
      .prior_log_interval_probability_bound(spec$factor, factor_lower, factor_upper)
    ) - log_scale
  }else{
    NA_real_
  }
  out <- suppressWarnings(min(c(bound_a, bound_b), na.rm = TRUE))
  if(is.na(out) || out == Inf) Inf else exp(out)
}

# The logarithm of an upper bound of |t| f_L(t) on [lower, upper] (within the
# factor's support; one sign of t), NA where none is established: the largest
# |t| times the density's supremum (.prior_density_interval_log_supremum()) on
# a bounded interval. On an unbounded one, t f_L(side t) decreases beyond the
# start t0 of the factor's tail (.prior_scale_product_factor_tail_start()), so
# with c = max(|t_inner|, t0) it is at most c times the density's supremum on
# the part between the inner end and c.
.prior_scale_product_factor_log_tsup <- function(factor, lower, upper){

  if(is.finite(lower) && is.finite(upper)){
    return(log(max(abs(c(lower, upper)))) + .prior_density_interval_log_supremum(factor, lower, upper))
  }
  side <- if(is.finite(lower)) 1 else -1
  inner <- if(side > 0) lower else upper
  if(!is.finite(inner) || side * inner < 0){
    return(NA_real_)
  }
  start <- .prior_scale_product_factor_tail_start(factor, side)
  if(!is.finite(start)){
    return(NA_real_)
  }
  reach <- max(abs(inner), start)
  log(reach) + if(side > 0){
    .prior_density_interval_log_supremum(factor, inner, reach)
  }else{
    .prior_density_interval_log_supremum(factor, -reach, inner)
  }
}

# The images of the factor's finite support bounds are never thinned or
# merged away (as for a two-term convolution, also for the law of
# log(S_1 S_2)): the integrand jumps or is singular there. Next to the offset all images crowd towards the
# multiplier's zero, and the merge width is absolute there (1e-9 for a share
# on [0, 1]): with the image of a lower bound 50 merged into a quantile image
# 1.6e-11 below it, the piece crossing the jump missed 2.1% of the density of
# the SD 0.01 of an exp(1) scale on [50, Inf) times sqrt(2 S), S ~ Beta(1, 2),
# without a sign in the error estimate.
.prior_scale_product_breakpoints <- function(spec, distances,
                                             setup = .prior_scale_product_breakpoint_setup(spec)){

  images <- .prior_scale_product_map_inverse(
    spec, as.vector(outer(distances, setup$targets, `/`))
  )
  protected <- .prior_scale_product_protected_images(spec, distances, setup$bounds)
  .prior_conditional_normal_breakpoints(
    setup$spec,
    value = 0,
    extra = c(0, images[is.finite(images)]),
    setup = setup$multiplier,
    protected = protected[is.finite(protected)]
  )
}

# .prior_scale_product_breakpoints() of each of the single 'distances',
# computed together (.prior_conditional_normal_breakpoints_values()).
.prior_scale_product_breakpoints_values <- function(spec, distances, setup){

  image_matrix <- function(targets){
    images <- .prior_scale_product_map_inverse(spec, as.vector(outer(distances, targets, `/`)))
    images <- matrix(images, nrow = length(distances))
    images[!is.finite(images)] <- NA_real_
    images
  }
  .prior_conditional_normal_breakpoints_values(
    setup$spec,
    values    = rep(0, length(distances)),
    setup     = setup$multiplier,
    extra     = cbind(0, image_matrix(setup$targets)),
    protected = matrix(.prior_scale_product_protected_images(spec, distances, setup$bounds, all = TRUE),
                       nrow = length(distances))
  )
}

# The protected images of the factor's bounds at the 'distances' (as
# outer(distances, bounds)): NA where not finite or clearly beyond an end of
# the multiplier's support (.prior_scale_product_image_position(): it is no
# jump inside the support, and a protected point there would leave a piece of
# a few units in the last place next to that end); only the kept ones unless
# 'all'.
.prior_scale_product_protected_images <- function(spec, distances, bounds, all = FALSE){

  pairs <- expand.grid(distance = distances, bound = bounds)
  images <- .prior_scale_product_map_inverse(spec, pairs$distance / pairs$bound)
  images[!is.finite(images)] <- NA_real_
  if(length(images) > 0L){
    width <- .prior_scale_product_image_width(spec, pairs$distance, pairs$bound, images)
    position <- .prior_scale_product_image_position(spec, images, width)
    images[!is.na(position) & position == "beyond"] <- NA_real_
  }
  if(all) images else images[!is.na(images)]
}

# Integrand of the scale-product ordinate over the multiplier s at the
# standardized distances (x - c) / w (vectorized over pairs).
.prior_scale_product_integrand <- function(spec){

  parts <- .prior_scale_product_integrand_parts(spec)
  function(multiplier, distance){
    parts$value(parts$shared(multiplier), distance)
  }
}

# The integrand in a part shared by all distances (the mapped multiplier, its
# log density and the log Jacobian) and a part combining it with the distance
# (as .prior_conditional_normal_integrand_parts()). 'limits' are the factor's
# bounds whose images are the multiplier's ends at the one distance of an
# exact corner (.prior_scale_product_corner_ordinate(),
# .prior_scale_product_limit_arguments()).
.prior_scale_product_integrand_parts <- function(spec, limits = NULL){

  if(.prior_beta_product_is(spec$multiplier)){
    return(.prior_scale_product_law_integrand_parts(spec, limits))
  }
  factor_lpdf <- .prior_simple_lpdf_evaluator(spec$factor, purpose = "natural_integral")
  multiplier_lpdf <- .prior_simple_lpdf_evaluator(spec$multiplier, purpose = "natural_integral")
  evaluate <- function(shared, distance){
    distance <- rep_len(distance, length(shared$mapped))
    argument <- distance / shared$mapped
    active <- shared$mapped != 0
    lost <- active & distance != 0 & !.prior_density_full_precision(argument)
    if(any(lost)){
      argument[lost] <- sign(distance[lost]) * sign(shared$mapped[lost]) *
        exp(log(abs(distance[lost])) - log(abs(shared$mapped[lost])))
    }
    argument <- .prior_scale_product_limit_arguments(argument, limits)
    if(any(active & (!is.finite(argument) | (distance != 0 & !.prior_density_full_precision(argument))))){
      .prior_numerical_signal("scale-product kernel", "declared", "full precision",
        which(active & (!is.finite(argument) | (distance != 0 & !.prior_density_full_precision(argument)))),
        "The required primitive factor argument lost representable precision", error = TRUE)
    }
    out <- rep(-Inf, length(argument))
    out[active] <- .prior_quadrature_log_density(spec$factor, argument[active], factor_lpdf) +
      shared$log_density[active] - shared$log_jacobian[active]
    out
  }
  list(
    shared = function(multiplier){
      mapped <- .prior_scale_product_map(spec, multiplier)
      if(any(!is.finite(mapped))){
        .prior_numerical_signal("scale-product source map", "declared", "finite", which(!is.finite(mapped)),
          "The required mapped multiplier lost representable range", error = TRUE)
      }
      # sqrt(k) sqrt(s) is rounded to a multiple of the smallest subnormal
      # below .Machine$double.xmin (k near 1e-308 and s below 1e-300); the
      # identity map is the node itself
      lost <- !is.null(spec$map) && identical(spec$map$type, "sqrt")
      lost <- lost & mapped != 0 & !.prior_density_full_precision(mapped)
      if(any(lost)){
        .prior_numerical_signal("scale-product source map", "declared", "full precision", which(lost),
          "The required mapped multiplier lost representable precision", error = TRUE)
      }
      log_jacobian <- log(abs(spec$scale)) + log(abs(mapped))
      active <- mapped != 0
      if(any(active & !is.finite(log_jacobian))){
        .prior_numerical_signal("scale-product Jacobian", "declared", "logarithmic",
          which(active & !is.finite(log_jacobian)), "The required Jacobian lost representable range", error = TRUE)
      }
      list(mapped = mapped, log_density = .prior_quadrature_log_density(spec$multiplier, multiplier, multiplier_lpdf),
           log_jacobian = log_jacobian)
    },
    value = function(shared, distance){
      exp(evaluate(shared, distance))
    },
    log_value = evaluate
  )
}

# The integrand parts of a scale product over the law of U = log(S_1 S_2)
# (the 'sqrt_exp' map m(u) = sqrt(k exp(u))): the shared part holds the log
# density of U (.prior_beta_product_log_h()) and log m(u), so that the factor's
# argument d / m(u) and the Jacobian come from logarithms (m(u) underflows for
# u below about -1490). The infinite piece of u reaches arguments t = |d| / m(u)
# far beyond the range in which the primitive log densities are representable
# (a t density with 3 degrees of freedom is -Inf from about 1e81, a Cauchy
# density from about 1e161, its density underflowing first). Nodes beyond the
# factor's cap T (.prior_scale_product_law_factor_cap(), the largest power of
# ten up to which its log density is representable, on its decreasing tail)
# add nothing, and 'omitted(d)' bounds the omitted part (log scale): with
# t f_L(t) decreasing beyond T, it is
#   int_{u < u_T} h(u) f_L(t) / m(u) du / |w|
#     = int_{u < u_T} h(u) t f_L(t) du / (|d| |w|)
#     <= T f_L(T) P(U < u_T) / (|d| |w|),
# u_T = 2 log(|d| / T) - log(k), with P(U < u) bounded by
# .prior_beta_product_log_lower_tail_bound(). The quadratures add it to their
# error estimates, so a value whose omitted part could exceed the accepted
# error is refused (Inf when the supremum has no finite logarithm). A side
# bounded by the factor's support omits nothing; without a cap (no
# representable start of the scan) every node is evaluated, and an argument
# that is not a normal double or whose log density lost its range stops the
# quadrature, as for a Beta share.
.prior_scale_product_law_integrand_parts <- function(spec, limits = NULL){

  factor_lpdf <- .prior_simple_lpdf_evaluator(spec$factor, purpose = "natural_integral")
  log_scale <- log(abs(spec$scale))
  caps <- list(
    positive = .prior_scale_product_law_factor_cap(spec$factor, factor_lpdf, 1),
    negative = .prior_scale_product_law_factor_cap(spec$factor, factor_lpdf, -1)
  )
  cap_of <- function(distance, field){
    ifelse(distance > 0, caps$positive[[field]], caps$negative[[field]])
  }
  evaluate <- function(shared, distance){
    distance <- rep_len(distance, length(shared$log_mapped))
    out <- rep(-Inf, length(distance))
    active <- shared$log_density > -Inf & distance != 0
    log_argument <- log(abs(distance)) - shared$log_mapped
    beyond <- active & log_argument > cap_of(distance, "log_argument")
    argument <- .prior_scale_product_limit_arguments(sign(distance) * exp(log_argument), limits)
    inside <- active & !beyond
    if(any(inside & !.prior_density_full_precision(argument))){
      .prior_numerical_signal("scale-product kernel", "declared", "full precision",
        which(inside & !.prior_density_full_precision(argument)),
        "The required primitive factor argument lost representable precision", error = TRUE)
    }
    out[inside] <- .prior_quadrature_log_density(spec$factor, argument[inside], factor_lpdf) +
      shared$log_density[inside] - log_scale - shared$log_mapped[inside]
    out
  }
  omitted <- function(distance){
    out <- rep(-Inf, length(distance))
    capped <- distance != 0 & is.finite(cap_of(distance, "log_argument")) &
      cap_of(distance, "log_sup") > -Inf
    if(any(capped)){
      log_distance <- log(abs(distance[capped]))
      lower <- 2 * (log_distance - cap_of(distance[capped], "log_argument")) - log(spec$map$scale)
      out[capped] <- cap_of(distance[capped], "log_sup") - log_distance - log_scale +
        .prior_beta_product_log_lower_tail_bound(spec$multiplier, lower)
    }
    out
  }
  list(
    shared = function(multiplier){
      list(log_mapped = (log(spec$map$scale) + multiplier) / 2,
           log_density = .prior_beta_product_log_h(spec$multiplier, multiplier))
    },
    value = function(shared, distance){
      exp(evaluate(shared, distance))
    },
    log_value = evaluate,
    omitted = omitted
  )
}

# The factor arguments t = d / m(s) at the distance d of an exact corner, the
# image q m(e) of a truncation bound q of the factor at an end e of the
# multiplier's support where the curve L m(s) = d passes into the support
# (.prior_scale_product_corner_ordinate()): at the corner itself every s of
# the multiplier's support has t on the inner side of q, and t reaches q only
# at s = e, so an argument that its rounding (and the rounding of the corner
# d) puts outside q by at most the relative band 'limits$band' is q itself,
# where the factor's density is its one-sided limit from inside the support.
# 'limits' has the bound, its side (-1 lower, 1 upper) and the band; NULL
# leaves the arguments as they are.
.prior_scale_product_limit_arguments <- function(argument, limits){

  if(is.null(limits)){
    return(argument)
  }
  for(i in seq_len(nrow(limits))){
    bound <- limits$bound[i]
    band <- limits$band[i] * abs(bound)
    near <- if(limits$side[i] < 0){
      !is.na(argument) & argument < bound & argument >= bound - band
    }else{
      !is.na(argument) & argument > bound & argument <= bound + band
    }
    argument[near] <- bound
  }
  argument
}

# The cap of the factor argument of a scale product over the law of log(S_1
# S_2) on one side (+1: arguments t > 0, -1: arguments -t < 0): 'log_argument'
# log T and 'log_sup' log(T f_L(side T)), the supremum of t f_L(side t) over
# t >= T, from the closed-form log density
# (.prior_scale_product_factor_log_density(); the t family's primitive
# density is computed on the natural scale and rounded once it is
# subnormal). T is the largest power of ten from the first power of ten at or
# above both the start of the factor's decreasing tail
# (.prior_scale_product_factor_tail_start()) and the start of its support on
# that side (a lower truncation bound; minus an upper bound on side -1) up to
# which its log density is finite at every power of ten: t f_L(side t)
# decreases there (the truncation only rescales it), so the density is
# representable at every smaller argument of the tail as well. On a side that
# the factor's support bounds, the cap is the bound and nothing is omitted
# (the density is a structural zero beyond it; log_argument -Inf without
# support on that side). A cap whose supremum has no finite logarithm bounds
# nothing: its 'log_sup' is Inf, so the values it would omit a part of are
# refused. No cap (log_argument Inf, every node evaluated, and a value with a
# node whose argument or log density is not representable is refused) when
# the factor's family has no known tail start (every family that
# .prior_density_simple_continuous() admits has one or a bounded support), or
# when its log density is not finite at the first power of ten of the scan.
.prior_scale_product_law_factor_cap <- function(prior, lpdf, side){

  none <- list(log_argument = Inf, log_sup = -Inf)
  bound <- if(side > 0) prior$truncation$upper else -prior$truncation$lower
  if(!is.numeric(bound) || length(bound) != 1L || is.na(bound)){
    return(none)
  }
  if(is.finite(bound) || bound <= 0){
    return(list(log_argument = if(bound > 0) log(bound) else -Inf, log_sup = -Inf))
  }
  start <- .prior_scale_product_factor_tail_start(prior, side)
  support_start <- if(side > 0) prior$truncation$lower else -prior$truncation$upper
  if(!is.finite(start) || start < 0 || !is.numeric(support_start) || is.na(support_start)){
    return(none)
  }
  first <- max(start, support_start, .Machine$double.xmin)
  exponent <- ceiling(log10(first))
  if(10^exponent < first){
    exponent <- exponent + 1
  }
  if(!is.finite(exponent) || exponent > 308){
    return(none)
  }
  exponents <- seq(exponent, 308)
  arguments <- side * 10^exponents
  log_density <- tryCatch(lpdf(arguments), error = function(e) NULL)
  if(is.null(log_density)){
    log_density <- vapply(arguments, function(argument){
      tryCatch(lpdf(argument), error = function(e) NA_real_)
    }, numeric(1))
  }
  finite <- is.finite(log_density)
  last <- if(all(finite)) length(finite) else which(!finite)[1L] - 1L
  if(last < 1L){
    return(none)
  }
  log_argument <- exponents[last] * log(10)
  log_sup <- log_argument + .prior_scale_product_factor_log_density(prior, arguments[last])
  if(!is.finite(log_sup)){
    return(list(log_argument = log_argument, log_sup = Inf))
  }
  list(log_argument = log_argument, log_sup = log_sup)
}

# The log density of a primitive factor at one argument from its closed form
# on the log scale (the t family; the families whose primitive log density is
# computed on the log scale use it), with the truncation's log normalizer. The
# t kernel log(1 + z^2 / nu) is the softplus of l = 2 log|z| - log(nu), so
# that z^2 / nu does not overflow (df = 1e-230 at z = 1e93).
.prior_scale_product_factor_log_density <- function(prior, x){

  parameters <- prior$parameters
  log_density <- if(identical(prior$distribution, "t")){
    nu <- parameters$df
    l <- 2 * (log(abs(x - parameters$location)) - log(parameters$scale)) - log(nu)
    log_kernel <- if(l > 0) l + log1p(exp(-l)) else log1p(exp(l))
    lgamma((nu + 1) / 2) - lgamma(nu / 2) - (log(nu) + log(pi)) / 2 - log(parameters$scale) -
      (nu + 1) / 2 * log_kernel
  }else{
    .prior_simple_base_d(prior, x, log = TRUE)
  }
  log_density - if(.is_prior_default_range(prior)) 0 else .prior_simple_log_C(prior)
}

# The argument t0 > 0 from which t f(side t) decreases in t for the untruncated
# density f of a primitive family (the zero of the derivative of
# log(t f(side t)), or a point beyond it for the t family); NA for families
# without a known monotone tail on that side. With location mu, scale s:
# normal (mu + sqrt(mu^2 + 4 s^2)) / 2; t with df nu s + mu for mu >= 0 and
# s + |mu| / nu otherwise (where the derivative 1 / t - (nu + 1) (t - mu) /
# (nu s^2 + (t - mu)^2) is negative from there on); laplace max(mu, s); gamma
# shape / rate; lognormal exp(meanlog); inverse gamma scale / shape;
# exponential 1 / rate. For the moment and inverse-moment families
# (R/distributions-nonlocal.R) with order n, tau and (inverse moment) df nu,
# d = t - mu is the distance from mu = side * location and f(x) =
# r^a exp(-r) / (Gamma(a) d) (times n for the inverse moment), with r = d^2 /
# (2 tau), a = n + 1/2 (moment) and r = (tau / d^2)^n, a = nu / (2 n)
# (inverse moment). The derivative of log(t f(side t)) is
#   moment:          1 / t + 2 n / d - d / tau,
#   inverse moment:  1 / t - (nu + 1) / d + 2 n tau^n d^(-2 n - 1).
# With mu >= 0 (1 / t <= 1 / d) it is at most (2 n + 1) / d - d / tau, negative
# for d > sqrt((2 n + 1) tau), and (-nu + 2 n tau^n d^(-2 n)) / d, negative for
# d > (2 n tau^n / nu)^(1 / (2 n)): the starts mu plus these. With mu < 0 (d > t)
# the moment derivative is at most ((2 n + 1) - t^2 / tau) / t: the start
# sqrt((2 n + 1) tau); for the inverse moment, t >= 2 |mu| / nu bounds
# 1 / t - (nu + 1) / d by -nu / ((2 + nu) t), so the derivative is at most
# (-nu / (2 + nu) + 2 n tau^n t^(-2 n)) / t: the start max(2 |mu| / nu,
# (2 n tau^n (2 + nu) / nu)^(1 / (2 n))).
.prior_scale_product_factor_tail_start <- function(prior, side){

  parameters <- prior$parameters
  positive_only <- function(value) if(side > 0) value else NA_real_
  # (c tau^n / nu)^(1 / (2 n)) from logarithms (tau^n may overflow)
  invmoment_root <- function(log_c){
    n <- parameters$order
    exp((log_c + log(2 * n) + n * log(parameters$tau) - log(parameters$df)) / (2 * n))
  }
  out <- switch(
    prior$distribution,
    "normal"    = {
      mu <- side * parameters$mean
      (mu + sqrt(mu^2 + 4 * parameters$sd^2)) / 2
    },
    "t"         = {
      mu <- side * parameters$location
      parameters$scale + if(mu >= 0) mu else -mu / parameters$df
    },
    "laplace"   = max(side * parameters$location, parameters$scale),
    "gamma"     = positive_only(parameters$shape / parameters$rate),
    "lognormal" = positive_only(exp(parameters$meanlog)),
    "invgamma"  = positive_only(parameters$scale / parameters$shape),
    "exp"       = positive_only(1 / parameters$rate),
    "moment"    = {
      mu <- side * parameters$location
      max(mu, 0) + exp((log(2 * parameters$order + 1) + log(parameters$tau)) / 2)
    },
    "invmoment" = {
      mu <- side * parameters$location
      if(mu >= 0){
        mu + invmoment_root(0)
      }else{
        max(-2 * mu / parameters$df, invmoment_root(log(2 + parameters$df)))
      }
    },
    NA_real_
  )
  if(!is.numeric(out) || length(out) != 1L) NA_real_ else unname(out)
}

# Batched plan of the scale-product density at the values 'x' (as
# .prior_conditional_normal_density_plan()): values outside the support hull
# have a zero density ('zero'), and its bounds and the offset are classified
# by the ordinate, as are values whose distance from the offset is not
# representable at full precision (the ordinate has no value there). The
# integrand is singular ('batch' FALSE; its integrand and
# breakpoints only with 'singular', and never when the multiplier or the
# factor has a strong singularity at any bound,
# .prior_density_strong_singularity()) where the multiplier's density is
# infinite at a nonzero finite bound, and at the image of a nonzero finite
# bound where the factor's density is infinite. The law of log(S_1 S_2) with
# b_1 + b_2 < 1 is singular at u = 0, where its map is sqrt(k) > 0: its
# values are batched in the coordinate of .prior_beta_product_end_map(),
# which removes the singularity (a Dirichlet(0.3, 0.3) x Dirichlet(0.3, 0.3)
# display grid took 60 s by per-value ordinates).
.prior_scale_product_density_plan <- function(spec, x, singular = FALSE){

  hull <- .prior_scale_product_hull(spec)
  zero <- x < hull[1L] | x > hull[2L]
  special <- !zero & (x == hull[1L] | x == hull[2L] | x == spec$offset |
                        !.prior_density_affine_full_precision(x, spec$offset, spec$scale))
  setup <- .prior_scale_product_breakpoint_setup(spec)
  factor_bounds <- unlist(spec$factor$truncation[c("lower", "upper")], use.names = FALSE)
  law <- .prior_beta_product_is(spec$multiplier)
  # with a square-root map, a share density that is infinite at zero is not
  # cancelled by the factor's tail (a heavy-tailed factor leaves s^(a - 1/2))
  batch <- !any(setup$multiplier$singular & (spec$bounds != 0 | (!is.null(spec$map) & !law))) &&
    !any(.prior_density_singular_bounds(spec$factor) & factor_bounds != 0)
  strong_multiplier <- function(){
    if(.prior_beta_product_is(spec$multiplier)){
      .prior_beta_product_strong_singularity(spec$multiplier)
    }else{
      .prior_density_strong_singularity(spec$multiplier, spec$bounds)
    }
  }
  if(!batch && (!isTRUE(singular) || strong_multiplier() ||
                .prior_density_strong_singularity(spec$factor, factor_bounds))){
    return(list(batch = FALSE, zero = zero, special = special))
  }
  distance <- (x[!zero & !special] - spec$offset) / spec$scale
  parts <- .prior_scale_product_integrand_parts(spec)
  breakpoints <- if(batch && law){
    .prior_scale_product_law_common_breakpoints(spec, distance, setup)
  }
  if(is.null(breakpoints)){
    breakpoints <- .prior_scale_product_breakpoints_values(spec, distance, setup)
  }
  integrand <- list(
    shared = parts$shared,
    value  = function(shared, index) parts$value(shared, distance[index]),
    log_value = function(shared, index) parts$log_value(shared, distance[index])
  )
  if(law && sum(spec$multiplier$beta) < 1){
    map <- .prior_beta_product_end_map(sum(spec$multiplier$beta))
    breakpoints <- lapply(breakpoints, map$points)
    log_value <- function(shared, index){
      parts$log_value(shared, distance[index]) + shared$log_jacobian
    }
    integrand <- list(
      shared = function(v){
        shared <- parts$shared(map$from(v))
        shared$log_jacobian <- map$log_jacobian(v)
        shared
      },
      value  = function(shared, index) exp(log_value(shared, index)),
      log_value = log_value
    )
  }
  list(
    batch       = batch,
    zero        = zero,
    special     = special,
    integrand   = integrand,
    breakpoints = breakpoints,
    # log bounds of the parts the integrand omits (the far tail of the
    # Beta-product law), per batched value
    omitted     = if(is.function(parts$omitted)) function() parts$omitted(distance)
  )
}

# Common break points of a batched scale-product density over the law of
# U = log(S_1 S_2): the inner density of every node is a numerical integral
# itself (.prior_beta_product_log_h()), so all values share one partition of
# u, whose identical pieces the batched quadrature evaluates once
# (.prior_density_quadrature_evaluate()): the quantiles of U and a regular
# grid over the images u = 2 log(d / q) - log(k) of the factor's extreme
# quantiles q for the extreme distances d, with at most a quarter of the
# interquartile range of log(L) (in units of u) and at most 1 between points,
# so that every feature of the factor spans several pieces, plus each value's
# protected images of the factor's finite bounds, where its integrand jumps.
# NULL (the values' own break points) when the grid would need more than 512
# points.
.prior_scale_product_law_common_breakpoints <- function(spec, distances, setup){

  if(length(distances) == 0L || any(!is.finite(distances) | distances <= 0)){
    return(NULL)
  }
  quantiles <- tryCatch(
    suppressWarnings(as.numeric(quant(spec$factor, c(1e-6, .25, .75, 1 - 1e-6)))),
    error = function(e) rep(NA_real_, 4L)
  )
  quantiles <- ifelse(quantiles > 0, quantiles, NA_real_)
  if(anyNA(quantiles)){
    return(NULL)
  }
  log_scale <- log(spec$map$scale)
  images <- 2 * (log(range(distances)) - log(quantiles[c(4L, 1L)])) - log_scale
  spacing <- min(1, (log(quantiles[3L]) - log(quantiles[2L])) / 2)
  lower <- images[1L]
  upper <- min(images[2L], 0)
  if(!all(is.finite(c(lower, upper, spacing))) || spacing <= 0 ||
     (upper - lower) / spacing > 512){
    return(NULL)
  }
  grid <- if(lower < upper) seq(lower, upper, by = spacing) else numeric()
  points <- sort(unique(c(setup$multiplier$quantiles, grid)))
  points <- c(-Inf, points[is.finite(points) & points < 0], 0)
  # the images of the factor's bounds are each value's own protected points
  # (.prior_scale_product_breakpoints()), replacing common points closer than
  # the merge width; only the pieces around them differ between the values
  protected <- matrix(.prior_scale_product_protected_images(spec, distances, setup$bounds, all = TRUE),
                      nrow = length(distances))
  lapply(seq_along(distances), function(j){
    images <- protected[j, ]
    images <- images[!is.na(images) & images > -Inf & images < 0]
    for(image in images){
      width <- 1e-9 * max(1, abs(image))
      points <- sort(c(points[!(abs(points - image) < width & is.finite(points) & points != 0)], image))
    }
    points
  })
}

# Closed interval containing the support of the product term w * L * m(s).
.prior_scale_product_term_range <- function(spec){

  factor_bounds <- unlist(spec$factor$truncation[c("lower", "upper")], use.names = FALSE)
  products <- as.vector(outer(factor_bounds, .prior_scale_product_map(spec, spec$bounds), function(a, b){
    ifelse(a == 0 | b == 0, 0, a * b)
  }))
  sort(spec$scale * range(products))
}

# Closed interval containing the support of c + w * L * m(s).
.prior_scale_product_hull <- function(spec){

  spec$offset + .prior_scale_product_term_range(spec)
}

.prior_scale_product_provenance <- function(spec){

  out <- list(
    kind                = "scale_mixture",
    offset              = spec$offset,
    scale               = spec$scale,
    factor              = .prior_density_ordinate_prior_provenance(spec$factor),
    multiplier          = if(.prior_beta_product_is(spec$multiplier)){
      .prior_beta_product_provenance(spec$multiplier)
    }else{
      .prior_density_ordinate_prior_provenance(spec$multiplier)
    },
    independent_sources = spec$sources
  )
  if(!is.null(spec$map)){
    out$multiplier_map <- spec$map
  }
  out
}

# Structural provenance of a scale-product route (named transformations of
# the route read its support and its behavior at the offset).
.prior_scale_product_route_provenance <- function(spec){

  provenance <- .prior_scale_product_provenance(spec)
  provenance$support <- .prior_scale_product_hull(spec)
  provenance$offset_behavior <- .prior_scale_product_offset_behavior(spec)$behavior
  if(.prior_beta_product_is(spec$multiplier) && spec$offset == 0){
    # the power of the density at the offset, which classifies the powers of
    # the product there (the square of an SD, R/prior-density-ordinate.R)
    provenance$offset_power <- .prior_beta_product_scale_zero(
      spec$factor, spec$multiplier, spec$map$scale, spec$scale
    )
  }
  provenance
}

# Behavior of the mapped multiplier m(s) at zero (the one-sided limit at a
# bound): the share's own classification for the identity map, and for
# m(s) = sqrt(k s) of a Beta(a, b) share, whose density near zero is
# 2 v^(2a - 1) / (k^a B(a, b)), zero for a > 1/2, 2 / (sqrt(k) B(1/2, b)) for
# a = 1/2 and infinite for a < 1/2. For m(u) = sqrt(k exp(u)) of the law of
# U = log(S_1 S_2) the density near zero is 2 C k^(-a_min) v^(2 a_min - 1)
# log(k / v^2)^(m - 1) (.prior_beta_product_zero()): zero for a_min > 1/2,
# 2 C / sqrt(k) for a_min = 1/2 with m = 1, infinite otherwise.
.prior_scale_product_multiplier_zero <- function(spec){

  if(.prior_beta_product_is(spec$multiplier)){
    zero <- .prior_beta_product_zero(spec$multiplier)
    behavior <- if(zero$exponent > 1 / 2) "zero" else
      if(zero$exponent < 1 / 2 || zero$multiplicity > 1L) "infinite" else "regular"
    return(list(
      behavior    = behavior,
      log_density = switch(
        behavior,
        "zero"     = -Inf,
        "infinite" = Inf,
        "regular"  = log(2) + zero$log_coefficient - log(spec$map$scale) / 2
      )
    ))
  }
  if(is.null(spec$map)){
    return(.prior_density_ordinate_primitive(spec$multiplier, 0))
  }
  alpha <- spec$multiplier$parameters$alpha
  beta <- spec$multiplier$parameters$beta
  behavior <- if(alpha > 1 / 2) "zero" else if(alpha < 1 / 2) "infinite" else "regular"
  list(
    behavior    = behavior,
    log_density = switch(
      behavior,
      "zero"     = -Inf,
      "infinite" = Inf,
      "regular"  = log(2) - log(spec$map$scale) / 2 - lbeta(1 / 2, beta)
    )
  )
}

# E[1 / |m(s)|] of the mapped multiplier when its density vanishes at zero:
# E[(k s)^(-1/2)] = B(a - 1/2, b) / (sqrt(k) B(a, b)) for a Beta(a, b) share
# (a > 1/2) and the multiplier's own inverse moment for the identity map.
.prior_scale_product_inverse_moment <- function(spec, n_grid){

  if(.prior_beta_product_is(spec$multiplier)){
    # E[(k P)^(-1/2)] = prod_i B(a_i - 1/2, b_i) / B(a_i, b_i) / sqrt(k)
    law <- spec$multiplier
    if(any(law$alpha - .5 == law$alpha)){
      return(.prior_inverse_moment_result(NA_real_, reason = "The mapped-Beta shape shift is not representable at supported precision."))
    }
    log_betas <- c(lbeta(law$alpha - .5, law$beta), lbeta(law$alpha, law$beta))
    log_scale_half <- log(spec$map$scale) / 2
    if(!all(is.finite(c(log_betas, log_scale_half)))){
      return(.prior_inverse_moment_result(NA_real_, reason = "The mapped-Beta log normalizers are outside supported arithmetic range."))
    }
    log_value <- .prior_beta_product_log_inverse_moment(law, .5) - log_scale_half
    estimate <- 8 * .Machine$double.eps * sum(abs(log_betas)) +
      8 * .Machine$double.eps * (abs(log_scale_half) + abs(log_value))
    return(.prior_inverse_moment_result(log_value, error_estimate = estimate))
  }
  if(is.null(spec$map)){
    return(.prior_density_inverse_moment(spec$multiplier, n_grid))
  }
  alpha <- spec$multiplier$parameters$alpha
  beta <- spec$multiplier$parameters$beta
  shifted <- alpha - .5
  if(shifted == alpha){
    return(.prior_inverse_moment_result(NA_real_, reason = "The mapped-Beta shape shift is not representable at supported precision."))
  }
  log_beta_shifted <- lbeta(shifted, beta)
  log_beta_original <- lbeta(alpha, beta)
  log_scale_half <- log(spec$map$scale) / 2
  if(!all(is.finite(c(log_beta_shifted, log_beta_original, log_scale_half)))){
    return(.prior_inverse_moment_result(NA_real_, reason = "The mapped-Beta log normalizers are outside supported arithmetic range."))
  }
  log_value <- log_beta_shifted - log_beta_original - log_scale_half
  estimate <- 8 * .Machine$double.eps * (abs(log_beta_shifted) + abs(log_beta_original)) +
    8 * .Machine$double.eps * (abs(log_scale_half) + abs(log_value))
  .prior_inverse_moment_result(log_value, error_estimate = estimate)

}

# The scale-product quadrature at a value keeps full double precision only when
# the distance x - c from the offset and the standardized distance (x - c) / w
# are representable at full precision (.prior_density_affine_full_precision()):
# at a subnormal distance the factor's argument (x - c) / (w m(s)) of the
# integrand is rounded to a multiple of the smallest subnormal, which moves the
# factor's density where it varies near zero (for a gamma(2, 4) factor and a
# lognormal multiplier, by 1.4e-4 relative at 1e-320 and 7e-2 at 4.9e-324).
# Such a value has no ordinate value, whichever route reaches the leaf
# (products, ordered levels, allocations, transformations, log images). A
# value that is the double of a corner of the support which no double is
# (.prior_scale_product_corners(): the SD sqrt(3) of a U(1, 2) scale times
# sqrt(3 S)) is refused with a numerical condition, as are the doubles next
# to the corners, unless 'forced': a transformation whose image of the corner
# is exact (the variance 3 of that SD) takes the limit at the corner through
# its double (.prior_density_route_one_sided()).
.prior_scale_product_ordinate <- function(spec, value, n_grid, forced = FALSE){

  provenance <- .prior_scale_product_provenance(spec)
  hull <- .prior_scale_product_hull(spec)
  if(value < hull[1L] || value > hull[2L]){
    images <- tryCatch(.prior_scale_product_check_images(spec, (value - spec$offset) / spec$scale, value),
                       BayesTools_numerical_condition = function(condition) condition)
    if(inherits(images, "BayesTools_numerical_condition")){
      provenance$numerical_condition <- images
      return(.prior_density_ordinate_imprecise(
        value, paste0("The scale-product ordinate (", images$reason, ")"), "scale_mixture", provenance
      ))
    }
    return(.prior_density_ordinate_result(
      value       = value,
      behavior    = "zero",
      log_density = -Inf,
      exact       = TRUE,
      method      = "scale_mixture",
      reason      = "The requested value is outside the prior support.",
      provenance  = provenance
    ))
  }
  if(value == spec$offset){
    return(.prior_scale_product_offset_ordinate(spec, value, n_grid, provenance))
  }
  corners <- .prior_scale_product_corners(spec)
  corners <- corners[corners$value == value, , drop = FALSE]
  if(nrow(corners) > 0L){
    if(!forced && !all(corners$exact)){
      return(.prior_density_corner_refusal(value, "scale_mixture", provenance, "inexact"))
    }
    return(.prior_scale_product_corner_ordinate(spec, value, corners, n_grid, provenance))
  }
  if(value == hull[1L] || value == hull[2L]){
    return(.prior_density_ordinate_result(
      value       = value,
      behavior    = "unknown",
      log_density = NA_real_,
      exact       = FALSE,
      method      = "unsupported_provenance",
      reason      = "The limit at a finite bound of a product support is not structurally classified.",
      provenance  = provenance
    ))
  }

  provenance$structural_regularity <- "scale_mixture_inside_support"
  if(!.prior_density_affine_full_precision(value, spec$offset, spec$scale)){
    return(.prior_density_ordinate_imprecise(
      value, "The distance of the requested value from the product's offset",
      "scale_mixture", provenance
    ))
  }
  distance <- (value - spec$offset) / spec$scale
  .prior_scale_product_quadrature_ordinate(
    spec, value, distance, n_grid, .prior_scale_product_breakpoint_setup(spec),
    .prior_scale_product_integrand_parts(spec), provenance
  )
}

# The scale-product ordinate at 'value' from the quadrature over the
# multiplier at the standardized distance 'distance', with the break-point
# 'setup' and the integrand 'parts'; a numerical condition refuses it.
.prior_scale_product_quadrature_ordinate <- function(spec, value, distance, n_grid, setup, parts,
                                                     provenance){

  integral <- tryCatch({
    location_error <- .prior_scale_product_location_error(spec, distance, setup, value)
    .prior_conditional_normal_quadrature(
      function(multiplier) parts$value(parts$shared(multiplier), distance),
      .prior_scale_product_breakpoints(spec, distance, setup), n_grid,
      zero_message = "zero ordinate for a structurally positive density",
      kind = "scale_mixture",
      log_integrand = function(multiplier) parts$log_value(parts$shared(multiplier), distance),
      kernel_error = .prior_scale_product_kernel_error(spec),
      omitted_error = if(is.function(parts$omitted)) exp(parts$omitted(distance)) else 0,
      location_error = location_error,
      bounded_piece = .prior_scale_product_bounded_piece(function(lower, upper){
        .prior_scale_product_interval_bound(spec, distance, lower, upper)
      })
    )
  }, BayesTools_numerical_condition = function(condition) condition)
  if(inherits(integral, "BayesTools_numerical_condition")){
    provenance$numerical_condition <- integral
    return(.prior_density_ordinate_imprecise(
      value, paste0("The scale-product quadrature (", integral$reason, ")"), "scale_mixture", provenance
    ))
  }
  .prior_density_quadrature_ordinate(value, integral, "scale_mixture", provenance)
}

# The corners of the support of c + w L m(s): the values c + w (q m(e)),
# computed as .prior_scale_product_term_range() computes the ends of the
# hull, of the finite nonzero truncation bounds q of the factor L and the ends
# e of the multiplier's support with a finite nonzero m(e), at which the image
# s_q = m^-1(d / q) of q is the end e. With the map increasing, the product
# moves by sign(m(e)) and by sign(q) as L and s move from q and e into the
# support; where these directions differ ('crossing') the curve L m(s) = d
# passes into the support, the density is continuous at the corner and its
# integrand runs up to the end e (the image of the lower bound 1 of a U(1, 2)
# scale at the end 1 of a share, the SD 1 of T sqrt(S)); otherwise the support
# lies on one side of the corner near it (an end of the hull, the SD 2).
# 'form' is the corner's exact form (.prior_scale_product_corner_form()) and
# 'status' its certificate (.prior_exact_form_value()): "exact" where the
# double 'value' is the corner itself (then 'value' is the certified double),
# "inexact" where no double is (the SD sqrt(3) of a U(1, 2) scale times
# sqrt(3 S) is irrational), "uncertified" without an error-free proof (an
# image through exp()), and "overflow" beyond the range; 'exact' marks the
# first.
.prior_scale_product_corners <- function(spec){

  factor_bounds <- unlist(spec$factor$truncation[c("lower", "upper")], use.names = FALSE)
  mapped <- .prior_scale_product_map(spec, spec$bounds)
  corners <- expand.grid(bound_side = 1:2, end_side = 1:2)
  corners$bound <- factor_bounds[corners$bound_side]
  corners$end <- spec$bounds[corners$end_side]
  corners$mapped <- mapped[corners$end_side]
  corners <- corners[is.finite(corners$bound) & corners$bound != 0 &
                       is.finite(corners$mapped) & corners$mapped != 0, , drop = FALSE]
  corners$product <- corners$bound * corners$mapped
  corners$value <- spec$offset + spec$scale * corners$product
  inward <- function(side) ifelse(side == 1L, 1, -1)
  corners$crossing <- sign(corners$mapped) * inward(corners$bound_side) !=
    sign(corners$bound) * inward(corners$end_side)
  forms <- lapply(seq_len(nrow(corners)), function(i){
    .prior_scale_product_corner_form(spec, corners$bound[i], corners$end[i])
  })
  certified <- lapply(forms, .prior_exact_form_value)
  corners$status <- vapply(certified, `[[`, character(1), "status")
  corners$exact <- corners$status == "exact"
  corners$value[corners$exact] <- vapply(certified[corners$exact], `[[`, numeric(1), "value")
  corners$form <- forms
  corners
}

# The exact form (.prior_exact_form()) of the corner c + w q m(e) of a scale
# product: m(e) = e for the identity map, sqrt(k e) for the square-root map
# and sqrt(k) at the end u = 0 of the law of log(S_1 S_2) (exp((log(k) + u) /
# 2) elsewhere, which no error-free arithmetic reaches).
.prior_scale_product_corner_form <- function(spec, bound, end){

  root <- if(is.null(spec$map)){
    list(base = end, halves = 2L)
  }else if(identical(spec$map$type, "sqrt")){
    list(base = c(spec$map$scale, end), halves = c(1L, 1L))
  }else if(end == 0){
    list(base = spec$map$scale, halves = 1L)
  }
  if(is.null(root)){
    return(.prior_exact_form_uncertified())
  }
  .prior_exact_form(spec$offset, c(spec$scale, bound, root$base), c(2L, 2L, root$halves))
}

# The ends of the support hull of a scale product (.prior_scale_product_hull())
# as corner records (.prior_density_route_support_ends()): a corner where the
# end is one (with its certificate), and otherwise the double end (the offset,
# or an infinite end).
.prior_scale_product_support_ends <- function(spec){

  hull <- .prior_scale_product_hull(spec)
  corners <- .prior_scale_product_corners(spec)
  computed <- spec$offset + spec$scale * corners$product
  end <- function(value){
    match <- which(computed == value | corners$value == value)
    if(length(match) > 0L){
      i <- match[order(corners$status[match] != "exact")][1L]
      return(.prior_corner_records(corners$value[i], corners$status[i], form = corners$form[i]))
    }
    .prior_corner_records(value, "exact", form = list(.prior_exact_form(value)))
  }
  list(lower = end(hull[1L]), upper = end(hull[2L]))
}

# The one-sided limits from inside the support of the factor's density at its
# bound q and of the multiplier's density at its end e (the maps are smooth
# and increasing there, so the density of s classifies m(s)): the law of
# U = log(S_1 S_2) behaves as (-u)^(b_1 + b_2 - 1) at u = 0
# (.prior_beta_product_breakpoint_setup()).
.prior_scale_product_corner_behaviors <- function(spec, bound, end){

  factor <- .prior_density_ordinate_continuous_behavior(.prior_density_ordinate_primitive(spec$factor, bound))
  multiplier <- if(.prior_beta_product_is(spec$multiplier)){
    power <- sum(spec$multiplier$beta) - 1
    if(power > 0) "zero" else if(power < 0) "infinite" else "regular"
  }else{
    .prior_density_ordinate_continuous_behavior(.prior_density_ordinate_primitive(spec$multiplier, end))
  }
  c(factor = factor, multiplier = multiplier)
}

# The relative band of the rounding of the factor argument d / m(s) next to
# the bound q at the distance d of a corner (.prior_scale_product_limit_arguments()):
# d = q m(e) and m(s) are each two roundings, the division one, so 16 units of
# eps cover a direct map; the law of log(S_1 S_2) places the argument by
# exp(log(d) - (log(k) + u) / 2), whose logarithms round by eps times their
# magnitudes (.prior_scale_product_image_width()).
.prior_scale_product_corner_band <- function(spec, distance, bound){

  eps <- .Machine$double.eps
  if(!is.null(spec$map) && identical(spec$map$type, "sqrt_exp")){
    return(8 * eps * (1 + abs(log(abs(distance))) + abs(log(abs(bound))) + abs(log(spec$map$scale))))
  }
  rep(16 * eps, length(bound))
}

# The ordinate at a value that equals, in double arithmetic, a corner of the
# support (.prior_scale_product_corners()): the one-sided limit of the density
# from inside the support. Near a corner (q, e) the integrand over s behaves
# as (e - s)^(a - 1) (t - q)^(b - 1) with the powers a and b of the
# multiplier's and the factor's densities there, and t - q of the order of
# e - s, so the limit is established where one of them is finite (a or b at
# least 1). At an end of the hull the support shrinks to the corner and the
# limit is zero (the probability next to the corner falls as its width to the
# power a + b - 1 > 0, and so does the density). At a crossing corner the
# integrand runs up to e, and the limit is the quadrature at the corner's
# distance q m(e) with the image of q fixed at e: q leaves the protected
# images and the location error (the image within its band of e left the side
# of the jump open, .prior_scale_product_location_error()), and the factor
# arguments that round outside q are q (.prior_scale_product_limit_arguments());
# the factor's density must be finite at q, since its singularity there would
# sit at the end e, which the quadrature does not treat as singular. Other
# cases (both densities infinite or unclassified, a value at corners of both
# kinds or at an interior corner of the first kind, which positive scales and
# shares do not have) are not classified. This is the limit of one leaf; where
# the leaf is part of a mixture or transformation, the route classifies the
# complete law from its one-sided limits (.prior_density_route_corner_rule()).
# The corner is matched exactly (the values next to it are served from their
# side, .prior_scale_product_image_position()); a transformation that reaches
# it only through its rounded inverse uses the limit there only where both
# densities are finite at the corner ('smooth_corner': the density then moves
# by O(eps) relative within the rounding; with the multiplier's density
# infinite as (e - s)^(b - 1), b < 1, it moves by O(eps^b), half of its value
# for a Beta(1, 0.02) share) and refuses otherwise
# (.prior_density_ordinate_bound_image_transform()), which the provenance's
# 'bound_image_limit' (the value) marks.
.prior_scale_product_corner_ordinate <- function(spec, value, corners, n_grid, provenance){

  provenance$structural_regularity <- "scale_mixture_bound_image_limit"
  provenance$bound_image_limit <- value
  unknown <- function(reason){
    .prior_density_ordinate_result(
      value = value, behavior = "unknown", log_density = NA_real_, exact = FALSE,
      method = "unsupported_provenance", reason = reason, provenance = provenance
    )
  }
  behaviors <- vapply(seq_len(nrow(corners)), function(i){
    .prior_scale_product_corner_behaviors(spec, corners$bound[i], corners$end[i])
  }, character(2))
  finite <- matrix(behaviors %in% c("regular", "zero"), nrow = 2L)
  if(!all(finite[1L, ] | finite[2L, ])){
    return(unknown(paste0(
      "The limit at the image of a truncation bound of the scale prior, where the densities of the ",
      "scale prior and of the multiplier are both infinite or not classified, is not structurally classified."
    )))
  }
  if(!any(corners$crossing)){
    hull <- .prior_scale_product_hull(spec)
    if(value != hull[1L] && value != hull[2L]){
      return(unknown("The limit at an interior image of a truncation bound of the scale prior is not structurally classified."))
    }
    return(.prior_density_ordinate_result(
      value       = value,
      behavior    = "zero",
      log_density = -Inf,
      exact       = TRUE,
      method      = "scale_mixture",
      reason      = paste0(
        "The one-sided limit of the density from inside the support at the image of a truncation ",
        "bound of the scale prior, an end of the support, is zero."
      ),
      provenance  = provenance
    ))
  }
  if(!all(corners$crossing) || length(unique(corners$product)) > 1L){
    return(unknown("The limit at several images of truncation bounds of the scale prior is not structurally classified."))
  }
  if(!all(finite[1L, ])){
    return(unknown(paste0(
      "The limit at the image of a truncation bound of the scale prior at which its density is ",
      "infinite is not structurally classified."
    )))
  }
  if(!.prior_density_affine_full_precision(value, spec$offset, spec$scale)){
    return(.prior_density_ordinate_imprecise(
      value, "The distance of the requested value from the product's offset",
      "scale_mixture", provenance
    ))
  }
  distance <- corners$product[1L]
  provenance$smooth_corner <- all(finite)
  limits <- data.frame(
    bound = corners$bound,
    side  = ifelse(corners$bound_side == 1L, -1, 1),
    band  = .prior_scale_product_corner_band(spec, distance, corners$bound)
  )
  setup <- .prior_scale_product_breakpoint_setup(spec)
  setup$targets <- setup$targets[!setup$targets %in% corners$bound]
  setup$bounds <- setup$bounds[!setup$bounds %in% corners$bound]
  .prior_scale_product_quadrature_ordinate(
    spec, value, distance, n_grid, setup, .prior_scale_product_integrand_parts(spec, limits), provenance
  )
}

# The offset c of c + w * L * s: with f_L and f_s the declared densities at
# zero (one-sided limits at a support bound), the density at c is infinite
# when either is infinite or both are positive, f_L(0) E[1 / |s|] / |w| when
# only f_s vanishes there, f_s(0) E[1 / |L|] / |w| when only f_L vanishes
# there, and zero when both vanish. A term bounded at zero with a positive
# finite limit there, combined with a two-sided other term whose density
# vanishes at zero, makes the offset a density jump (the one-sided limits
# weight E[1 / |s|] over the two signs of the other term separately), which
# is not classified. With a two-sided other term whose density at zero is
# positive or infinite both one-sided limits are infinite (e.g. an ordered
# level of a t total with a Beta(1, b) share), so no jump occurs.
# Classification of the offset c of a scale product from the declared
# behaviors of L and m(s) at zero (see .prior_scale_product_offset_ordinate()):
# 'behavior' is "infinite", "zero", "regular", or "unknown" (with 'reason').
.prior_scale_product_offset_behavior <- function(spec){

  factor_zero <- .prior_density_ordinate_primitive(spec$factor, 0)
  multiplier_zero <- .prior_scale_product_multiplier_zero(spec)
  behaviors <- c(
    factor     = .prior_density_ordinate_continuous_behavior(factor_zero),
    multiplier = .prior_density_ordinate_continuous_behavior(multiplier_zero)
  )
  out <- list(behaviors = behaviors, factor_zero = factor_zero,
              multiplier_zero = multiplier_zero, reason = NULL)
  if(any(!behaviors %in% c("regular", "zero", "infinite"))){
    out$behavior <- "unknown"
    return(out)
  }
  bounds_of <- function(prior, mapped){
    bounds <- unlist(prior$truncation[c("lower", "upper")], use.names = FALSE)
    if(mapped) .prior_scale_product_map(spec, bounds) else bounds
  }
  one_sided <- function(bounds) any(bounds == 0)
  two_sided <- function(bounds) bounds[1L] < 0 && bounds[2L] > 0
  factor_bounds <- bounds_of(spec$factor, FALSE)
  multiplier_bounds <- if(.prior_beta_product_is(spec$multiplier)){
    .prior_scale_product_map(spec, spec$bounds)
  }else{
    bounds_of(spec$multiplier, TRUE)
  }
  if((one_sided(factor_bounds) && two_sided(multiplier_bounds) &&
      behaviors[["factor"]] == "regular" && behaviors[["multiplier"]] == "zero") ||
     (one_sided(multiplier_bounds) && two_sided(factor_bounds) &&
      behaviors[["multiplier"]] == "regular" && behaviors[["factor"]] == "zero")){
    out$behavior <- "unknown"
    out$reason <- "The density of the product jumps at the requested value."
    return(out)
  }
  out$behavior <- if(any(behaviors == "infinite") || all(behaviors == "regular")){
    "infinite"
  }else if(all(behaviors == "zero")){
    "zero"
  }else{
    "regular"
  }
  out
}

.prior_scale_product_offset_ordinate <- function(spec, value, n_grid, provenance){

  offset <- .prior_scale_product_offset_behavior(spec)
  behaviors <- offset$behaviors
  provenance$structural_regularity <- "scale_mixture_offset"
  provenance$behaviors_at_zero <- behaviors
  unknown <- function(reason){
    .prior_density_ordinate_result(
      value = value, behavior = "unknown", log_density = NA_real_,
      exact = FALSE, method = "unsupported_provenance", reason = reason,
      provenance = provenance
    )
  }
  if(identical(offset$behavior, "unknown")){
    return(unknown(offset$reason))
  }
  if(identical(offset$behavior, "infinite")){
    return(.prior_density_ordinate_result(
      value = value, behavior = "infinite", log_density = Inf, exact = TRUE,
      method = "scale_mixture",
      reason = paste0(
        "A product of independent continuous terms whose densities at zero ",
        "are both positive, or one of them infinite, has an infinite density ",
        "at the requested value."
      ),
      provenance = provenance
    ))
  }
  if(identical(offset$behavior, "zero")){
    return(.prior_density_ordinate_result(
      value = value, behavior = "zero", log_density = -Inf, exact = TRUE,
      method = "scale_mixture", provenance = provenance
    ))
  }
  if(behaviors[["factor"]] == "regular"){
    density_zero <- offset$factor_zero$log_density
    moment <- .prior_scale_product_inverse_moment(spec, n_grid)
  }else{
    density_zero <- offset$multiplier_zero$log_density
    moment <- .prior_density_inverse_moment(spec$factor, n_grid)
  }
  provenance$inverse_moment <- .prior_inverse_moment_provenance(moment)
  if(!is.null(moment$integration)){
    provenance$integration <- moment$integration
  }
  offset <- .prior_inverse_moment_offset(moment, c(density_zero, -log(abs(spec$scale))))
  provenance$offset_log_arithmetic <- .prior_inverse_moment_provenance(offset)
  if(!isTRUE(offset$available)){
    return(.prior_density_ordinate_imprecise(value,
      paste0("The offset inverse-moment calculation (", offset$reason, ")"),
      "scale_mixture", provenance))
  }
  .prior_density_ordinate_result(
    value = value, behavior = "regular", log_density = offset$log_value,
    exact = TRUE, method = "scale_mixture", provenance = provenance
  )

}

# P(lower < L < upper) for a simple continuous prior, vectorized over the
# bounds; upper-tail probabilities are used above the median.
.prior_scalar_interval_probability <- function(prior, lower, upper){

  # the factor of a scale product and the second term of a convolution are
  # simple continuous priors (.prior_density_simple_continuous())
  log_normalizer <- if(.is_prior_default_range(prior)) 0 else .prior_simple_log_C(prior)
  lower <- pmax(lower, prior$truncation$lower)
  upper <- pmin(upper, prior$truncation$upper)
  log_mass <- .prior_simple_log_interval_mass(prior, lower, upper)
  out <- exp(log_mass - log_normalizer)
  out[!is.na(lower) & !is.na(upper) & lower >= upper] <- 0
  .prior_numerical_result(out, rep(0, length(out)), TRUE,
    "interval probability", prior$distribution, "natural", lower < upper)
}

# Region probability of c + w * L * m(s): the 1-D integral over s of its
# density times P(c + w L m(s) in region), with the ordinate's breakpoints at
# the images of every finite region endpoint. An endpoint whose image of a
# bound of the factor is within its band of an end of the multiplier's
# support is refused with a numerical condition, as an ordinate there
# (.prior_scale_product_location_error()).
.prior_scale_product_region <- function(spec, intervals, n_grid){

  lower <- intervals[, 1L]
  upper <- intervals[, 2L]
  offset_inside <- as.numeric(any(spec$offset > lower & spec$offset < upper))
  multiplier_lpdf <- if(.prior_beta_product_is(spec$multiplier)){
    function(u) .prior_beta_product_log_h(spec$multiplier, u)
  }else{
    .prior_simple_lpdf_evaluator(spec$multiplier, purpose = "natural_integral")
  }
  integrand <- function(multiplier){
    mapped <- .prior_scale_product_map(spec, multiplier)
    probability <- numeric(length(multiplier))
    zero <- mapped == 0
    s <- mapped[!zero]
    for(i in seq_along(lower)){
      a <- (lower[i] - spec$offset) / (spec$scale * s)
      b <- (upper[i] - spec$offset) / (spec$scale * s)
      flip <- spec$scale * s < 0
      probability[!zero] <- probability[!zero] + .prior_scalar_interval_probability(
        spec$factor, ifelse(flip, b, a), ifelse(flip, a, b)
      )
    }
    probability[zero] <- offset_inside
    if(any(!is.finite(probability))){
      .prior_numerical_signal("scale-product region kernel", "declared", "finite",
        which(!is.finite(probability)), "The required probability kernel is unavailable", error = TRUE)
    }
    out <- numeric(length(multiplier))
    positive <- probability > 0
    out[positive] <- exp(log(probability[positive]) + multiplier_lpdf(multiplier[positive]))
    out
  }
  endpoints <- c(lower, upper)
  endpoints <- unique(endpoints[is.finite(endpoints)])
  distances <- (endpoints - spec$offset) / spec$scale
  setup <- .prior_scale_product_breakpoint_setup(spec)
  .prior_scale_product_check_images(spec, distances)
  # the region's integrand is the multiplier's density times a probability:
  # a narrow piece holds at most the multiplier's probability of it
  law <- .prior_beta_product_is(spec$multiplier)
  .prior_conditional_normal_quadrature(
    integrand,
    .prior_scale_product_breakpoints(spec, distances, setup),
    n_grid,
    zero_message = "zero probability for a structurally positive region",
    kind = "scale_mixture",
    kernel_error = .prior_scale_product_kernel_error(spec),
    bounded_piece = .prior_scale_product_bounded_piece(function(a, b){
      log_probability <- if(law){
        .prior_beta_product_log_interval_bound(spec$multiplier, a, b)
      }else{
        .prior_log_interval_probability_bound(spec$multiplier, a, b)
      }
      if(is.na(log_probability)) Inf else exp(log_probability)
    })
  )
}

# The 'bounded_piece' of .prior_conditional_normal_quadrature() for the pieces
# of a scale product: a piece narrower than 4096 units of the floating-point
# resolution of its larger end (eps times it, at least the smallest
# subnormal; two breakpoints of which one is a protected image of a bound,
# kept a few units in the last place from its neighbour, e.g. the image
# 0.99999999999999989 of the bound 1 of an exponential scale on [1, Inf)
# times sqrt(3 S) at the SD sqrt(3), next to the share's end 1, or images
# among the subnormals) is not integrated but bounded by
# 'bound(lower, upper)' (the ordinary breakpoints are at least 1e-9 apart,
# .prior_conditional_normal_breakpoints()). The cutoff is a conservative
# policy, not a resolution limit: the quadrature's coordinate check accepts
# some narrower pieces (the affine transport of [1, 1 + 2^-42] keeps distinct
# interior nodes), and a shared node-resolution criterion could replace it
# once refinement next to it is verified.
.prior_scale_product_bounded_piece <- function(bound){

  function(lower, upper){
    resolution <- max(.Machine$double.eps * max(abs(c(lower, upper))), 2^-1074)
    if(!is.finite(lower) || !is.finite(upper) || upper - lower >= 4096 * resolution){
      return(NULL)
    }
    list(value = 0, abs.error = bound(lower, upper), message = "OK", evaluations = 0L)
  }
}

# Relative error of the multiplier's density that the quadrature of a scale
# product adds to its error estimate: 0 for a primitive multiplier and the
# accepted error of the Beta-product kernel for the law of log(S_1 S_2).
.prior_scale_product_kernel_error <- function(spec){

  if(.prior_beta_product_is(spec$multiplier)) .prior_beta_product_kernel_error() else 0
}

# Two-term convolutions X = c + w_A A + w_B B of simple continuous scalar
# terms without a Gaussian part (a Gaussian term plus one other term is the
# conditional-normal Gaussian convolution): the density is the 1-D integral
# f(x) = int f_A(a) f_B((x - c - w_A a) / w_B) / |w_B| da over A's support,
# evaluated by the conditional-normal quadrature split at A's bounds and
# quantiles and at the images a = (x - c - w_B q) / w_A of B's quantiles and
# finite bounds q. Values where a finite bound of A meets a finite bound of B
# are classified from the densities' exponents at those bounds (1 for a
# positive finite density, > 1 for a vanishing one, and the shape parameter
# of a gamma or beta density that is infinite there): with e = p_A + p_B - 1,
# an end of the support has a zero density for e > 0 and an infinite one for
# e < 0, and an inner meeting point has an infinite density for e <= 0.
.prior_convolution_spec <- function(offset, terms, sources){

  list(
    offset  = offset,
    first   = terms[[1L]]$prior,
    weight  = terms[[1L]]$weight,
    second  = terms[[2L]]$prior,
    other   = terms[[2L]]$weight,
    bounds  = unlist(terms[[1L]]$prior$truncation[c("lower", "upper")], use.names = FALSE),
    sources = sources
  )
}

.prior_convolution_provenance <- function(spec){

  list(
    kind                = "convolution",
    offset              = spec$offset,
    weights             = c(spec$weight, spec$other),
    terms               = list(
      .prior_density_ordinate_prior_provenance(spec$first),
      .prior_density_ordinate_prior_provenance(spec$second)
    ),
    independent_sources = spec$sources
  )
}

# Closed interval containing the support of c + w_A A + w_B B.
.prior_convolution_hull <- function(spec){

  second_bounds <- unlist(spec$second$truncation[c("lower", "upper")], use.names = FALSE)
  spec$offset + range(spec$weight * spec$bounds) + range(spec$other * second_bounds)
}

# Exponent p of a simple continuous prior's density at a finite support bound
# (a density ~ distance^(p - 1) there): 1 when positive and finite, the shape
# of a gamma density at 0 and of a beta density at 0 or 1 when it vanishes or
# is infinite there, 2 for another vanishing density (any value above 1
# classifies alike; such a density, as a log-normal one at 0, vanishes faster
# than any power), NA otherwise.
.prior_density_bound_exponent <- function(prior, bound){

  behavior <- .prior_density_ordinate_continuous_behavior(
    .prior_density_ordinate_primitive(prior, bound)
  )
  if(identical(behavior, "regular")){
    return(1)
  }
  if(!behavior %in% c("zero", "infinite")){
    return(NA_real_)
  }
  parameters <- prior$parameters
  shape <- if(identical(prior$distribution, "gamma") && bound == 0){
    parameters$shape
  }else if(identical(prior$distribution, "beta") && bound == 0){
    parameters$alpha
  }else if(identical(prior$distribution, "beta") && bound == 1){
    parameters$beta
  }
  if(is.numeric(shape) && length(shape) == 1L && is.finite(shape)){
    return(shape)
  }
  if(identical(behavior, "zero")) 2 else NA_real_
}

# Quadrature settings of a two-term convolution over the first term: its
# breakpoints and the images of the second term's quantiles and bounds.
# 'setup' holds the value-independent parts.
.prior_convolution_breakpoint_setup <- function(spec){

  second_bounds <- unlist(spec$second$truncation[c("lower", "upper")], use.names = FALSE)
  quantiles <- tryCatch(
    suppressWarnings(as.numeric(quant(
      spec$second, c(1e-6, 1e-3, .02, .25, .5, .75, .98, 1 - 1e-3, 1 - 1e-6)
    ))),
    error = function(e) numeric()
  )
  targets <- c(quantiles, second_bounds)
  list(
    targets = targets[is.finite(targets)],
    bounds  = second_bounds[is.finite(second_bounds)],
    spec    = list(additive_mean = 0, additive_sd = 1, product_mean = 0, product_sd = 0,
                   multiplier = spec$first, bounds = spec$bounds),
    first   = .prior_conditional_normal_breakpoint_setup(spec$first, spec$bounds)
  )
}

.prior_convolution_breakpoints <- function(spec, distances,
                                           setup = .prior_convolution_breakpoint_setup(spec)){

  image <- function(d, q) (d - spec$other * q) / spec$weight
  images <- as.vector(outer(distances, setup$targets, image))
  # the images of the other term's support bounds are never thinned or merged
  # away: the density is singular or discontinuous there
  protected <- as.vector(outer(distances, setup$bounds, image))
  .prior_conditional_normal_breakpoints(
    setup$spec,
    value = 0,
    extra = images[is.finite(images)],
    setup = setup$first,
    protected = protected[is.finite(protected)]
  )
}

# Integrand of the convolution ordinate over the first term at the distances
# x - c (vectorized over pairs).
.prior_convolution_integrand <- function(spec){

  first_lpdf <- .prior_simple_lpdf_evaluator(spec$first, purpose = "natural_integral")
  second_lpdf <- .prior_simple_lpdf_evaluator(spec$second, purpose = "natural_integral")
  function(first, distance){
    argument <- (distance - spec$weight * first) / spec$other
    log_jacobian <- log(abs(spec$other))
    if(any(!is.finite(argument)) || !is.finite(log_jacobian)){
      .prior_numerical_signal("convolution integration map", "declared", "finite", seq_along(first),
        "The required primitive argument or Jacobian lost representable range", error = TRUE)
    }
    exp(first_lpdf(first) +
          second_lpdf(argument) - log_jacobian)
  }
}

# Whether the convolution quadrature at the values 'x' keeps full precision:
# the distance d = x - c from the offset enters the other term's argument
# (d - w_A a) / w_B and the breakpoints (d - w_B q) / w_A, so d, d / w_A and
# d / w_B must be representable at full precision
# (.prior_density_affine_full_precision()). Next to a meeting point of bounds
# at the offset, a subnormal d leaves the integrand a subnormal support.
.prior_convolution_full_precision <- function(spec, x){

  .prior_density_affine_full_precision(x, spec$offset, c(spec$weight, spec$other))
}

# Meeting points c + w_A a + w_B b of finite support bounds of both terms
# (their computed doubles).
.prior_convolution_meeting_points <- function(spec){

  vapply(.prior_convolution_meetings(spec), `[[`, numeric(1), "value")
}

# The meeting points of finite support bounds a of the first term and b of
# the second (.prior_convolution_meeting_points()) with their certificates:
# 'value' (the computed double), 'expansion' (the exact number
# c + w_A a + w_B b as an expansion, .prior_exact_affine_expansion(); NULL out
# of its range), 'exponent' (p_A + p_B - 1 from the exponents of the terms'
# densities there, .prior_density_bound_exponent(); NA when unclassified),
# 'magnitude' (|p_A - 1| + |p_B - 1| + 1, at least |exponent|, with 1 for an
# unclassified term), 'scale' (|c| + |w_A a| + |w_B b|, the magnitude of the
# arithmetic that places the point) and 'end' ("lower", "upper" or "" for a
# point that is an end of the support hull).
.prior_convolution_meetings <- function(spec){

  second_bounds <- unlist(spec$second$truncation[c("lower", "upper")], use.names = FALSE)
  first <- spec$weight * spec$bounds
  second <- spec$other * second_bounds
  pairs <- expand.grid(i = which(is.finite(spec$bounds)), j = which(is.finite(second_bounds)))
  lapply(seq_len(nrow(pairs)), function(k){
    a <- spec$bounds[pairs$i[k]]
    b <- second_bounds[pairs$j[k]]
    p_a <- .prior_density_bound_exponent(spec$first, a)
    p_b <- .prior_density_bound_exponent(spec$second, b)
    power <- function(p) if(is.na(p)) 1 else abs(p - 1)
    end <- if(first[pairs$i[k]] == min(first) && second[pairs$j[k]] == min(second)) "lower" else
      if(first[pairs$i[k]] == max(first) && second[pairs$j[k]] == max(second)) "upper" else ""
    list(
      value     = spec$offset + spec$weight * a + spec$other * b,
      expansion = .prior_exact_affine_expansion(spec$offset, c(spec$weight, spec$other), c(a, b)),
      exponent  = p_a + p_b - 1,
      magnitude = power(p_a) + power(p_b) + 1,
      scale     = abs(spec$offset) + abs(spec$weight * a) + abs(spec$other * b),
      end       = end
    )
  })
}

# The ends of the support hull of a convolution with their certificates (as
# .prior_density_route_ends()): an end where both terms' bounds are finite is
# their meeting point, exact where its expansion is one double, and otherwise
# the computed hull within the rounding of its three operations.
.prior_convolution_ends <- function(spec){

  hull <- .prior_convolution_hull(spec)
  value <- hull
  exact <- is.infinite(hull)
  error <- ifelse(exact, 0, NA_real_)
  for(meeting in .prior_convolution_meetings(spec)){
    i <- match(meeting$end, c("lower", "upper"))
    if(is.na(i)){
      next
    }
    if(!is.null(meeting$expansion) && length(meeting$expansion) <= 1L){
      value[i] <- if(length(meeting$expansion) == 0L) 0 else meeting$expansion
      exact[i] <- TRUE
      error[i] <- 0
    }else{
      error[i] <- 2 * .Machine$double.eps * (meeting$scale + abs(hull[i]))
    }
  }
  list(value = value, exact = exact, error = error)
}

# The relation of the double 'value' to the support and the meeting points of
# a convolution ('meetings', .prior_convolution_meetings()):
#   "outside"  beyond an end of the support, decided exactly (the expansion of
#              the end, or beyond its rounding band);
#   "point"    equal to the meeting points 'index' (their exact numbers);
#   "near"     within the distance D_min of an end of the support or of an
#              inner meeting point where the density is infinite or not
#              classified (exponent <= 0 or NA), with no exact value;
#   "ordinary" elsewhere.
# The one-sided limit applies at an end's exact value only: a neighbouring
# double is an ordinary value on the side its comparison with the expansion
# decides. Near such a point the quadrature has no relative accuracy: it
# integrates over the first term's support between images of the bounds
# (.prior_convolution_breakpoints()) placed by arithmetic that rounds by about
# delta = 2 eps (|x| + |c| + |w_A a| + |w_B b|) in the value's units, and a
# density that behaves as |x - m|^e at the distance D from the point varies over
# that rounding by about (|e| + 1) 2 delta / D relatively (with a two-sided
# singularity, the sum of the terms' powers bounds |e|,
# .prior_convolution_meetings()); D_min keeps that below the tolerance of exact
# ordinates (.prior_density_structural_clearance()). Between these points the
# density is smooth: each term's density is smooth inside its support, and the
# convolution integral over an interval whose ends move smoothly with x is.
# Inner meeting points with exponent > 0 are continuous kinks whose added
# variation (2 delta)^e is below the tolerance.
.prior_convolution_relation <- function(spec, value, meetings = .prior_convolution_meetings(spec)){

  eps <- .Machine$double.eps
  hull <- .prior_convolution_hull(spec)
  relation <- function(relation, index = integer(), distance = NA_real_){
    list(relation = relation, index = index, distance = distance)
  }
  positions <- lapply(meetings, function(meeting){
    if(!is.null(meeting$expansion) && is.finite(value)){
      .prior_exact_expansion_position(meeting$expansion, value)
    }
  })
  # ends of the support: decided by the expansion of the meeting point, and
  # otherwise against the computed hull beyond its rounding band
  for(i in 1:2){
    if(!is.finite(hull[i])){
      next
    }
    outward <- if(i == 1L) -1 else 1
    k <- which(vapply(meetings, `[[`, character(1), "end") == c("lower", "upper")[i])
    position <- if(length(k) == 1L) positions[[k]]
    if(!is.null(position)){
      if(position$sign == outward){
        return(relation("outside"))
      }
      next
    }
    band <- 16 * eps * (abs(hull[i]) + if(length(k) == 1L) meetings[[k]]$scale else 0)
    if(outward * (value - hull[i]) > band){
      return(relation("outside"))
    }
  }
  equal <- which(vapply(seq_along(meetings), function(k){
    position <- positions[[k]]
    if(is.null(position)) meetings[[k]]$value == value else position$sign == 0
  }, logical(1)))
  if(length(equal) > 0L){
    return(relation("point", equal))
  }
  for(k in seq_along(meetings)){
    meeting <- meetings[[k]]
    exponent <- meeting$exponent
    if(!nzchar(meeting$end) && !is.na(exponent) && exponent > 0){
      next
    }
    distance <- abs(value - meeting$value)
    delta <- 2 * eps * (abs(value) + meeting$scale)
    if(!.prior_density_structural_clearance(distance, delta, meeting$magnitude)){
      return(relation("near", k, distance))
    }
  }
  relation("ordinary")
}

# Whether a density that behaves as a power of magnitude at most 'magnitude'
# (|x - x0|^(-a) or ^a) at a structural point varies by less than the
# tolerance of exact ordinates (.prior_linear_density_refinement_tolerance())
# over an interval of half-width 'delta' at the distance 'distance' from that
# point: the relative variation is about (a + 1) 2 delta / D, and D must be at
# least D_min = (a + 1) 2 delta / tolerance.
.prior_density_structural_clearance <- function(distance, delta, magnitude){

  tolerance <- .prior_linear_density_refinement_tolerance()$relative
  is.finite(distance) && distance > 0 && (magnitude + 1) * 2 * delta < tolerance * distance
}

# The refusal of a convolution ordinate at a value within D_min of a structural
# point (.prior_convolution_relation()), with a numerical condition.
.prior_convolution_near_refusal <- function(value, distance, provenance){

  reason <- paste0(
    "The requested value lies ", format(signif(distance, 3L)), " from a point where the support bounds of the ",
    "terms meet, closer than the quadrature can resolve the density to the tolerance of exact ordinates ",
    "(a relative 1e-4)"
  )
  provenance$numerical_condition <- .prior_numerical_condition(
    "convolution meeting point", "convolution", "full precision", 1L, reason, error = TRUE
  )
  .prior_density_ordinate_result(
    value = value, behavior = "unknown", log_density = NA_real_, exact = FALSE,
    method = "convolution", reason = paste0(reason, "."), provenance = provenance
  )
}

# Batched plan of the convolution density at the values 'x' (as
# .prior_conditional_normal_density_plan()): values outside the support have
# a zero density ('zero'), and meeting points of support bounds and values
# near them are classified by the ordinate (.prior_convolution_relation()).
# The integrand is singular where either term's density is infinite at a
# finite bound.
.prior_convolution_density_plan <- function(spec, x){

  meetings <- .prior_convolution_meetings(spec)
  relations <- vapply(x, function(value){
    if(is.na(value)) "ordinary" else .prior_convolution_relation(spec, value, meetings)$relation
  }, character(1))
  zero <- relations == "outside"
  special <- relations %in% c("point", "near")
  # values without full precision take the ordinate, which has no value there
  special <- (special | !.prior_convolution_full_precision(spec, x)) & !zero
  setup <- .prior_convolution_breakpoint_setup(spec)
  batch <- !any(setup$first$singular) && !any(.prior_density_singular_bounds(spec$second))
  if(!batch){
    return(list(batch = FALSE, zero = zero, special = special))
  }
  distance <- x[!zero & !special] - spec$offset
  integrand <- .prior_convolution_integrand(spec)
  list(
    batch       = TRUE,
    zero        = zero,
    special     = special,
    integrand   = function(first, index) integrand(first, distance[index]),
    breakpoints = lapply(distance, .prior_convolution_breakpoints, spec = spec, setup = setup)
  )
}

.prior_convolution_ordinate <- function(spec, value, n_grid){

  provenance <- .prior_convolution_provenance(spec)
  result <- function(behavior, log_density, method = "convolution", reason = NULL,
                     exact = TRUE){
    .prior_density_ordinate_result(
      value = value, behavior = behavior, log_density = log_density,
      exact = exact, method = method, reason = reason, provenance = provenance
    )
  }
  meetings <- .prior_convolution_meetings(spec)
  position <- .prior_convolution_relation(spec, value, meetings)
  if(identical(position$relation, "outside")){
    return(result("zero", -Inf, reason = "The requested value is outside the prior support."))
  }

  # meeting points of finite bounds of both terms at the value
  at_end <- FALSE
  exponent <- Inf
  for(k in if(identical(position$relation, "point")) position$index else integer()){
    at_end <- at_end || nzchar(meetings[[k]]$end)
    exponent <- min(exponent, meetings[[k]]$exponent, na.rm = FALSE)
  }
  if(is.na(exponent)){
    return(result("unknown", NA_real_, method = "unsupported_provenance", exact = FALSE,
                  reason = "The density where two support bounds meet is not structurally classified."))
  }
  if(is.finite(exponent)){
    if(at_end && exponent > 0){
      return(result("zero", -Inf))
    }
    if(exponent < 0 || (!at_end && exponent == 0)){
      return(result("infinite", Inf, reason = paste0(
        "The densities of the two terms are singular where their support ",
        "bounds meet, which makes the density of the sum infinite at the ",
        "requested value."
      )))
    }
    if(at_end){
      return(result("unknown", NA_real_, method = "unsupported_provenance", exact = FALSE,
                    reason = "The positive limit at an end of the support is not structurally classified."))
    }
  }

  if(!.prior_convolution_full_precision(spec, value)){
    return(.prior_density_ordinate_imprecise(
      value, "The distance of the requested value from the convolution's offset",
      "convolution", provenance
    ))
  }
  if(identical(position$relation, "near")){
    return(.prior_convolution_near_refusal(value, position$distance, provenance))
  }
  distance <- value - spec$offset
  integrand <- .prior_convolution_integrand(spec)
  integral <- .prior_conditional_normal_quadrature(
    function(first) integrand(first, distance),
    .prior_convolution_breakpoints(spec, distance), n_grid,
    zero_message = "zero ordinate for a structurally positive density",
    kind = "convolution"
  )
  .prior_density_quadrature_ordinate(value, integral, "convolution", provenance)
}

# A piece of the region integral over the first term with an infinite end
# (beyond its last or before its first finite breakpoint) is checked against
# the exact mass of the term there. QUADPACK maps such a piece by
# x = anchor + (1 - t) / t, whose nodes start 0.004 from the anchor, so an
# integrand concentrated nearer to it (a first term of scale 1e-4 or less) is
# missed together with the mass beyond the breakpoint, with the error estimate
# of the nodes it saw (Exp(rate) + Exp(rate), P(X > 4 / rate): 1e-6 short for
# rates from 1e4, with an error estimate of 1e-15). The mass M of the first
# term in the piece is exact (its distribution function), and the conditional
# probability g(x) = P(c + w_A x + w_B B in region) is the sum over the region
# intervals of differences of the second term's distribution function F at the
# images of the interval ends, each monotone in x, so that over the piece it
# lies between its values at the two ends (the limits at an infinite end): g
# is between sum_i max(0, min F(hi_i) - max F(lo_i)) and sum_i min(1, max F(hi_i)
# - min F(lo_i)), and the mass of the piece, M g, in a bracket. A quadrature
# value inside the bracket, within its error estimate, is kept (NULL: the piece
# is integrated like every other). A value outside it is wrong whatever its
# error estimate, and the piece is the midpoint of the bracket with half its
# width as the absolute error (a zero width, exact up to rounding, where g is
# constant beyond the breakpoint: a region beyond the images of the second
# term's support). A quadrature that stops, or is refused, stays as it is.
.prior_convolution_region_end_piece <- function(spec, lower, upper, integrand, n_grid, n_pieces){

  tolerance <- .prior_linear_density_refinement_tolerance()
  # the images of the region endpoints for the first term at x, in the order
  # of the second term's interval (the image of the upper region endpoint is
  # its upper end for a positive weight); an infinite endpoint has a fixed image
  positive <- spec$other > 0
  end_high <- if(positive) upper else lower
  end_low  <- if(positive) lower else upper
  image <- function(endpoint, x){
    ifelse(is.finite(endpoint),
           (endpoint - spec$offset - spec$weight * x) / spec$other,
           sign(endpoint) * sign(spec$other) * Inf)
  }
  bracket <- function(a, b){
    # one distribution function call at the images of every interval end at
    # both ends of the piece (columns: high at a, high at b, low at a, low at b)
    cdf <- matrix(
      as.numeric(.prior_scalar_interval_probability(spec$second, -Inf,
        c(image(end_high, a), image(end_high, b), image(end_low, a), image(end_low, b)))),
      nrow = length(lower)
    )
    g_lower <- sum(pmax(0, pmin(cdf[, 1L], cdf[, 2L]) - pmax(cdf[, 3L], cdf[, 4L])))
    g_upper <- sum(pmin(1, pmax(cdf[, 1L], cdf[, 2L]) - pmin(cdf[, 3L], cdf[, 4L])))
    g_upper <- min(g_upper, 1)
    g_lower <- min(g_lower, g_upper)
    mass <- as.numeric(.prior_region_prior_mass(spec$first, matrix(c(a, b), 1L)))
    c(lower = mass * g_lower, upper = mass * g_upper)
  }
  function(a, b){
    if(is.finite(a) && is.finite(b)){
      return(NULL)
    }
    checked <- tryCatch({
      quadrature <- .prior_conditional_normal_piece(
        integrand, a, b, n_grid,
        relative = tolerance$relative, absolute = tolerance$quadrature_floor / n_pieces
      )
      list(quadrature = quadrature, bracket = bracket(a, b))
    }, error = function(e) NULL)
    if(is.null(checked)){
      return(NULL)
    }
    quadrature <- checked$quadrature
    limits <- checked$bracket
    if(!identical(quadrature$message, "OK") || !all(is.finite(c(quadrature$value, quadrature$abs.error, limits)))){
      return(NULL)
    }
    slack <- quadrature$abs.error + 8 * .Machine$double.eps * max(limits[["upper"]], quadrature$value)
    if(quadrature$value >= limits[["lower"]] - slack && quadrature$value <= limits[["upper"]] + slack){
      return(NULL)
    }
    value <- (limits[["lower"]] + limits[["upper"]]) / 2
    list(
      value       = value,
      abs.error   = (limits[["upper"]] - limits[["lower"]]) / 2 + 4 * .Machine$double.eps * value,
      message     = "OK",
      evaluations = quadrature$evaluations
    )
  }
}

# Region probability of c + w_A A + w_B B: the 1-D integral over A of its
# density times P(c + w_A a + w_B B in region), with the ordinate's
# breakpoints at the images of every finite region endpoint; the pieces with an
# infinite end are checked by .prior_convolution_region_end_piece().
.prior_convolution_region <- function(spec, intervals, n_grid){

  lower <- intervals[, 1L]
  upper <- intervals[, 2L]
  first_lpdf <- .prior_simple_lpdf_evaluator(spec$first, purpose = "natural_integral")
  integrand <- function(first){
    probability <- numeric(length(first))
    for(i in seq_along(lower)){
      a <- (lower[i] - spec$offset - spec$weight * first) / spec$other
      b <- (upper[i] - spec$offset - spec$weight * first) / spec$other
      if(spec$other < 0){
        probability <- probability + .prior_scalar_interval_probability(spec$second, b, a)
      }else{
        probability <- probability + .prior_scalar_interval_probability(spec$second, a, b)
      }
    }
    if(any(!is.finite(probability))){
      .prior_numerical_signal("convolution region kernel", "declared", "finite",
        which(!is.finite(probability)), "The required probability kernel is unavailable", error = TRUE)
    }
    out <- numeric(length(first))
    positive <- probability > 0
    out[positive] <- exp(log(probability[positive]) + first_lpdf(first[positive]))
    out
  }
  endpoints <- c(lower, upper)
  endpoints <- unique(endpoints[is.finite(endpoints)])
  points <- .prior_convolution_breakpoints(spec, endpoints - spec$offset)
  .prior_conditional_normal_quadrature(
    integrand,
    points,
    n_grid,
    zero_message = "zero probability for a structurally positive region",
    kind = "convolution",
    exact_piece = .prior_convolution_region_end_piece(spec, lower, upper, integrand, n_grid,
                                                      length(points) - 1L)
  )
}

# Width of the location peak of the conditional normal density in the units of
# the multiplier: sqrt(a_s^2 + (b_s centre)^2) / |b_m|. The root of the sum of
# squares is scaled by its larger term, so SDs above sqrt(.Machine$double.xmax)
# (1e154), whose squares overflow, keep their window.
.prior_conditional_normal_peak_width <- function(spec, centre){

  first <- abs(spec$additive_sd)
  second <- abs(spec$product_sd * centre)
  larger <- pmax(first, second)
  smaller <- pmin(first, second)
  ratio <- ifelse(larger == 0 | !is.finite(larger), 0, smaller / larger)
  larger * sqrt(1 + ratio^2) / abs(spec$product_mean)
}

# The log kernel of a primitive prior at the quadrature nodes; an interior
# value that lost logarithmic range stops the quadrature.
.prior_quadrature_log_density <- function(prior, values, evaluator){

  out <- evaluator(values)
  certified <- attr(out, "BayesTools_certified_log_tail", exact = TRUE)
  attr(out, "BayesTools_certified_log_tail") <- NULL
  certified_tail <- rep(FALSE, length(out))
  certified_tail[certified] <- TRUE
  structural_zero <- values < prior$truncation$lower | values > prior$truncation$upper
  if(prior$distribution %in% c("moment", "invmoment")){
    structural_zero <- structural_zero | values == prior$parameters$location
  }
  if(prior$distribution == "gamma" && prior$parameters$shape > 1){
    structural_zero <- structural_zero | values == 0
  }
  if(prior$distribution == "beta"){
    structural_zero <- structural_zero |
      (values == 0 & prior$parameters$alpha > 1) |
      (values == 1 & prior$parameters$beta > 1)
  }
  bad <- is.nan(out) | out == Inf | (out == -Inf & !structural_zero & !certified_tail)
  if(any(bad)){
    .prior_numerical_signal("quadrature log kernel", prior$distribution, "logarithmic", which(bad),
      "An interior primitive density lost logarithmic range", error = TRUE)
  }
  out
}

# Mean and SD of the conditional normal N(a_m + b_m s, sqrt(a_s^2 + b_s^2 s^2))
# at multiplier values s, with the SD computed without overflow.
.prior_conditional_normal_moments <- function(spec, multiplier){

  product_sd <- abs(multiplier) * spec$product_sd
  product_mean <- multiplier * spec$product_mean
  mean <- spec$additive_mean + product_mean
  absorbed <- product_mean != 0 & spec$additive_mean != 0 & mean == spec$additive_mean
  bad <- !is.finite(product_sd) | !is.finite(product_mean) | !is.finite(mean) |
    (multiplier != 0 & spec$product_sd != 0 & product_sd == 0) |
    (multiplier != 0 & spec$product_mean != 0 & product_mean == 0) |
    absorbed
  if(any(bad)){
    # a nonzero product mean at a quadrature node that the additive mean
    # absorbs (N(1e6, 1) + gamma(.5, 1) near the multiplier 0): a double
    # precision limit of the mean, named as such
    .prior_numerical_signal("conditional Normal moments", "declared", "full precision", which(bad),
      if(all(absorbed[bad])){
        paste0("The conditional mean at a quadrature node, which the additive mean absorbs ",
               "(a mean this large relative to the integrated term needs centering)")
      }else{
        "Required conditional moment arithmetic lost representable range"
      }, error = TRUE)
  }
  if(spec$additive_sd == 0){
    # a pure scale mixture: the conditional SD is that of the multiplied term
    return(list(mean = mean,
                sd   = product_sd))
  }
  scale <- pmax(spec$additive_sd, product_sd)
  list(
    mean = mean,
    sd   = scale * sqrt((spec$additive_sd / scale)^2 + (product_sd / scale)^2)
  )
}

# P(lower < Z < upper) for Z ~ N(mean, sd), vectorized over 'mean' and 'sd';
# upper-tail probabilities are used when the interval lies above the mean, so
# small probabilities in either tail keep their relative precision. A zero SD
# (the multiplier's zero of a pure scale mixture) is the point mass at 'mean'.
.prior_normal_interval_probability <- function(lower, upper, mean, sd){

  z_lower <- (lower - mean) / sd
  z_upper <- (upper - mean) / sd
  out <- stats::pnorm(z_upper) - stats::pnorm(z_lower)
  upper_tail <- !is.na(z_lower) & z_lower > 0
  out[upper_tail] <-
    stats::pnorm(z_lower[upper_tail], lower.tail = FALSE) -
    stats::pnorm(z_upper[upper_tail], lower.tail = FALSE)
  degenerate <- !is.na(sd) & sd == 0
  if(any(degenerate)){
    mean <- rep_len(mean, length(out))
    out[degenerate] <- as.numeric(mean[degenerate] > lower & mean[degenerate] < upper)
  }
  pmax(out, 0)
}

# Sum of the budgeted QUADPACK pieces between consecutive 'points'. Each piece
# is an independent integral with the full budget 'n_grid' and its own
# diagnostics; the value and absolute error are summed, and the acceptance
# criterion (all pieces converged, value positive, and the purely relative
# abs. error <= 1e-4 * value) applies to the total. The pieces first run with
# QUADPACK's relative target 1e-4 and an absolute floor of 1e-12 in total; a
# total that misses the relative criterion (a small density, e.g. a far tail,
# where the floor stopped QUADPACK early) is refined once against its own
# value, each piece with its full budget again. A rejected total has value NA
# (a total that only misses the relative criterion keeps a display
# 'estimate'). An optional 'exact_piece(lower, upper)' returns a piece
# evaluated without quadrature (value, abs.error, message, evaluations) or
# NULL for a QUADPACK piece; in the refinement an exact piece evaluated as 0
# whose error bound is too large for the total is integrated instead. A
# positive 'kernel_error' is the relative error of an integrand evaluated by an
# inner numerical integral (the Beta-product kernel), added to the error of the
# total as kernel_error * value before the acceptance criterion; a positive
# 'omitted_error' bounds a part of the integral that the integrand leaves out
# (the far tail of a scale product over the Beta-product law) and is added
# to the error of the total as it is (a total refused for it keeps no display
# estimate); a positive 'location_error' bounds the change of the integral by
# the rounding of the location of its integrand's jumps
# (.prior_scale_product_location_error()) and is added to the error of the
# total as it is. An optional 'bounded_piece(lower, upper)' returns, for a
# piece too narrow for quadrature (a protected breakpoint a few units in the
# last place from its neighbour), the piece with the value 0 and a bound of
# its integral as its error (never integrated, also in the refinement), or
# NULL for an ordinary piece.
.prior_conditional_normal_quadrature <- function(integrand, points, n_grid,
                                                 zero_message,
                                                 exact_piece = NULL,
                                                 kind = "conditional_normal_mixture",
                                                 log_integrand = NULL,
                                                 kernel_error = 0,
                                                 omitted_error = 0,
                                                 location_error = 0,
                                                 bounded_piece = NULL){

  tolerance <- .prior_linear_density_refinement_tolerance()
  n_pieces <- length(points) - 1L
  exact <- rep(FALSE, n_pieces)
  bounded <- rep(FALSE, n_pieces)
  pieces <- lapply(seq_len(n_pieces), function(i){
    if(!is.null(bounded_piece)){
      piece <- bounded_piece(points[i], points[i + 1L])
      if(!is.null(piece)){
        bounded[i] <<- TRUE
        return(piece)
      }
    }
    if(!is.null(exact_piece)){
      piece <- exact_piece(points[i], points[i + 1L])
      if(!is.null(piece)){
        exact[i] <<- TRUE
        return(piece)
      }
    }
    .prior_conditional_normal_piece(
      integrand, points[i], points[i + 1L], n_grid,
      relative = tolerance$relative, absolute = tolerance$quadrature_floor / n_pieces,
      log_integrand = log_integrand
    )
  })
  total <- function(pieces){
    piece_messages <- vapply(pieces, `[[`, character(1), "message")
    integral <- list(
      value     = sum(vapply(pieces, `[[`, numeric(1), "value")),
      abs.error = sum(vapply(pieces, `[[`, numeric(1), "abs.error")),
      message   = if(all(piece_messages == "OK")){
        "OK"
      }else{
        paste(unique(piece_messages[piece_messages != "OK"]), collapse = "; ")
      }
    )
    # a total that is zero because its mass lies in bounded pieces is
    # refused for its error estimate (Inf relative), not as a zero integral
    if(identical(integral$message, "OK") && isTRUE(integral$value == 0) &&
       !any(bounded & vapply(pieces, `[[`, numeric(1), "abs.error") > 0)){
      integral$message <- zero_message
    }
    if(kernel_error > 0){
      integral$abs.error <- integral$abs.error + kernel_error * abs(integral$value)
    }
    if(omitted_error > 0){
      integral$abs.error <- integral$abs.error + omitted_error
    }
    if(location_error > 0){
      integral$abs.error <- integral$abs.error + location_error
    }
    integral
  }
  # acceptance is purely relative: the reported error of the total at most
  # 1e-4 of its value (the integrands are nonnegative, so the pieces add up)
  accept <- function(integral){
    identical(integral$message, "OK") && is.finite(integral$value) &&
      integral$value > 0 && is.finite(integral$abs.error) &&
      integral$abs.error <= tolerance$relative * integral$value
  }
  integral <- total(pieces)
  evaluations <- sum(vapply(pieces, `[[`, integer(1), "evaluations"))
  refined <- FALSE
  if(!accept(integral) && identical(integral$message, "OK") &&
     is.finite(integral$value) && integral$value > 0 &&
     is.finite(integral$abs.error)){
    # the absolute floor of the first pass stopped QUADPACK before the
    # relative criterion (a small total): every quadrature piece is refined
    # against the total (per piece max(rel / 2 * |piece|, rel * total /
    # (2 n)) sums to at most rel * total), with its full budget again. An
    # exact piece evaluated as 0 whose error bound (a fixed fraction of its
    # mass) exceeds that share is integrated as well; exact pieces evaluated
    # as their mass have a bound relative to their own value and are kept.
    refined <- TRUE
    target <- tolerance$relative * integral$value / (2 * n_pieces)
    quadrature <- (!exact | vapply(pieces, function(piece){
      piece$value == 0 && piece$abs.error > target
    }, logical(1))) & !bounded
    pieces[quadrature] <- lapply(which(quadrature), function(i){
      .prior_conditional_normal_piece(
        integrand, points[i], points[i + 1L], n_grid,
        relative = tolerance$relative / 2, absolute = target,
        log_integrand = log_integrand
      )
    })
    exact <- exact & !quadrature
    integral <- total(pieces)
    evaluations <- evaluations +
      sum(vapply(pieces[quadrature], `[[`, integer(1), "evaluations"))
  }
  bound <- tolerance$relative * abs(integral$value)
  relative_error <- integral$abs.error / abs(integral$value)
  accepted <- accept(integral)
  # a total that only misses the relative criterion is kept as a display
  # estimate (plotted curves); it is never an ordinate or a probability. A
  # total refused for its omitted part (whose omitted part alone exceeds the
  # criterion, or without which it would be accepted) has none: the integral
  # leaves that part out, so the estimate is low by up to it
  omission_refused <- omitted_error > 0 &&
    (omitted_error > bound || integral$abs.error - omitted_error <= bound)
  estimate <- if(!accepted && identical(integral$message, "OK") &&
                 is.finite(integral$value) && integral$value > 0 && !omission_refused){
    integral$value
  }
  if(!isTRUE(accepted)){
    integral$value <- NA_real_
  }
  integration <- list(
    kind = kind, exact = FALSE,
    absolute_error = integral$abs.error, error_bound = bound,
    evaluations = evaluations,
    budget = n_grid, converged = isTRUE(accepted), message = integral$message,
    refined = refined,
    breakpoints = points,
    piece_evaluations = vapply(pieces, `[[`, integer(1), "evaluations"),
    piece_absolute_errors = vapply(pieces, `[[`, numeric(1), "abs.error")
  )
  # (a bounded piece has none: it was not integrated)
  if(!is.null(log_integrand)) integration$piece_coordinates <- lapply(seq_len(n_pieces), function(i){
    if(!bounded[i]) .prior_density_quadrature_coordinate(points[[i]], points[[i + 1L]], TRUE)
  })
  if(!accepted && identical(integral$message, "OK")){
    # the observed metric, not the criterion (public-API message rules); the
    # criterion stays in 'error_bound'
    integration$message <- paste0(
      "relative error estimate ", format(signif(relative_error, 3))
    )
    integration$estimate <- estimate
  }
  if(!is.null(exact_piece)){
    integration$exact_pieces <- exact
  }
  if(any(bounded)){
    integration$bounded_pieces <- bounded
  }
  if(kernel_error > 0){
    integration$kernel_error <- kernel_error
  }
  if(omitted_error > 0){
    integration$omitted_error <- omitted_error
  }
  if(location_error > 0){
    integration$location_error <- location_error
  }
  list(value = integral$value, integration = integration)
}

# Breakpoints of the conditional-normal integral over the multiplier (or the
# other term of a Gaussian convolution) s:
# * the support bounds of s and quantiles of its declared prior;
# * the location peak of the conditional normal N(value; a_m + b_m s,
#   sqrt(a_s^2 + b_s^2 s^2)) at s* = (value - a_m) / b_m and s* +- k w
#   (k = 1, 3, 10), w = sqrt(a_s^2 + b_s^2 s*^2) / |b_m|, when the multiplied
#   SD is at most half of the absolute value of its mean (b_s <= |b_m| / 2).
#   The standardized distance |value - a_m - b_m s| / sqrt(a_s^2 + b_s^2 s^2)
#   then still grows away from s* (to |b_m| / b_s >= 2 far from it), so the
#   integrand is concentrated around s*; with a tighter guard (1/10), pieces
#   missed such peaks just beyond it. For b_s much larger than |b_m| the
#   window is not a peak (its points lie far outside the mass and made the
#   pieces miss mass elsewhere), and no peak points are used.
#   A Gaussian convolution (b_s = 0, b_m = w) always has its Gaussian peak
#   u* = (value - m) / w with width s / |w|.
# Only points strictly inside the open support with a finite density are
# kept. Next to a finite bound where the density is infinite, QUADPACK
# integrates a piece ending very close to the bound as if the singularity
# were at that end, counting the mass between the bound and the end twice:
# there the extreme (1e-6) quantile is not used, and between the bound and the
# quartile on that side a point is kept only if its distance to the bound is
# at least 1e-3 of the next kept point's distance. Gaussian-peak points at
# least one local SD w from the bound are exempt: they resolve a real peak,
# which the piece from the bound would otherwise miss; peak points closer
# than w to the bound (rounding residues of s* - k w) are still dropped.
# Points closer than min(1e-9 * max(1, |endpoints|), w / 2), but at least
# 16 * eps * max(1, |endpoints|), are merged (the bounds are kept): points of
# different sources that nearly coincide (e.g. a peak point a rounding error
# from a bound) would leave a piece only a few ulps wide, which QUADPACK
# cannot resolve, while the peak points, at least w apart, are never merged.
# Known limitations: pure scale mixtures (b_m = 0) with heavy-tailed
# multipliers can stop as non-convergent (mostly with a small multiplied SD);
# a flagged piece stops the ordinate even when its value is far below the
# absolute tolerance (e.g. a far tail piece reported as "probably divergent");
# an exactly zero integral is rejected (a missed peak looks the same), which
# also stops a mixture with such a component; very narrow Gaussian peaks can
# stop as non-convergent where QUADPACK reaches the floating-point resolution
# (w = 1e-10 next to a singular bound at 1, or w of a few hundred ulps); and
# the scale peak s ~ |value - a_m| / b_s of a value far in the multiplier's
# heavy tail (beyond its extreme quantiles) is not a breakpoint, also with
# b_m != 0 when b_s is not small against |b_m|, so its mass can be missed
# without a convergence failure. Such ordinates are small at ordinary scales,
# but the missed fraction does not depend on the units of the value.
# Region probabilities pass several values (the finite region endpoints): each
# gets its own peak window, each peak point keeps its own local SD for the
# exemption next to a singular bound, and the merge width is capped by the
# smallest local SD, so no peak point of any window is merged.
# A pure scale mixture (a_s = 0) also splits at the multiplier's zero and at
# |value - a_m| / b_s * (1/10, 1, 10) on both sides of it: the integrand rises
# from zero at s = 0 to the scale peak near |s| = |value - a_m| / b_s (exactly
# there for b_m = 0) and then decays like f(s) / |s|. 'extra' points (e.g. the
# images of another term's quantiles) are added like quantiles. 'setup' holds
# the value-independent parts (support bounds, singular bounds and quantiles of
# the multiplier), so that batched densities compute them once.
.prior_conditional_normal_breakpoint_setup <- function(multiplier, bounds){

  lower <- bounds[1L]
  upper <- bounds[2L]
  singular <- .prior_density_singular_bounds(multiplier, c(lower, upper))
  probabilities <- c(if(!singular[1L]) 1e-6, 1e-3, .02, .25, .5, .75, .98, 1 - 1e-3,
                     if(!singular[2L]) 1 - 1e-6)
  quantile_fun <- if(is.prior.regularized_term(multiplier)) mquant else quant
  quantiles <- tryCatch(
    suppressWarnings(quantile_fun(multiplier, probabilities)),
    error = function(e) numeric()
  )
  quartiles <- if(any(singular)){
    tryCatch(
      suppressWarnings(as.numeric(quantile_fun(multiplier, c(.25, .75)))),
      error = function(e) c(NA_real_, NA_real_)
    )
  }
  list(lower = lower, upper = upper, singular = singular,
       quantiles = as.numeric(quantiles), quartiles = quartiles)
}

.prior_conditional_normal_breakpoints <- function(spec, value, extra = numeric(),
                                                  setup = NULL, protected = numeric()){

  if(is.null(setup)){
    setup <- .prior_conditional_normal_breakpoint_setup(spec$multiplier, spec$bounds)
  }
  lower <- setup$lower
  upper <- setup$upper
  singular <- setup$singular
  inner <- numeric()
  is_peak <- logical()
  widths <- numeric()
  if(isTRUE(spec$product_mean != 0) &&
     isTRUE(spec$product_sd <= abs(spec$product_mean) / 2)){
    for(peak_value in value){
      centre <- (peak_value - spec$additive_mean) / spec$product_mean
      width <- .prior_conditional_normal_peak_width(spec, centre)
      inner <- c(inner, centre, centre + as.vector(outer(c(-1, 1), c(1, 3, 10))) * width)
      is_peak <- c(is_peak, rep(TRUE, 7L))
      widths <- c(widths, rep(if(is.finite(width)) width else Inf, 7L))
    }
  }
  if(isTRUE(spec$additive_sd == 0) && isTRUE(spec$product_sd > 0)){
    scale_points <- unlist(lapply(value, function(peak_value){
      distance <- abs(peak_value - spec$additive_mean) / spec$product_sd
      if(!is.finite(distance) || distance <= 0){
        return(numeric())
      }
      as.vector(outer(c(-1, 1), distance * c(.1, 1, 10)))
    }))
    extra <- c(extra, 0, scale_points)
  }
  if(length(extra) > 0L){
    inner <- c(inner, extra)
    is_peak <- c(is_peak, rep(FALSE, length(extra)))
    widths <- c(widths, rep(Inf, length(extra)))
  }
  peak_width <- min(c(Inf, widths))
  quantiles <- setup$quantiles
  inner <- c(inner, quantiles)
  is_peak <- c(is_peak, rep(FALSE, length(quantiles)))
  widths <- c(widths, rep(Inf, length(quantiles)))
  inside <- is.finite(inner) & inner > lower & inner < upper
  inner <- inner[inside]
  is_peak <- is_peak[inside]
  widths <- widths[inside]
  if(length(inner) > 0L && !is.prior.regularized_term(spec$multiplier) &&
     !.prior_beta_product_is(spec$multiplier)){
    density <- suppressWarnings(exp(lpdf(spec$multiplier, inner)))
    inner <- inner[is.finite(density)]
    is_peak <- is_peak[is.finite(density)]
    widths <- widths[is.finite(density)]
  }
  # sorted and unique; a peak point equal to a quantile stays a peak point
  sorted <- order(inner)
  inner <- inner[sorted]
  is_peak <- is_peak[sorted]
  widths <- widths[sorted]
  first <- !duplicated(inner)
  inner <- inner[first]
  is_peak <- is_peak[first]
  widths <- widths[first]

  if(any(singular)){
    quartiles <- setup$quartiles
    for(side in which(singular)){
      bound <- c(lower, upper)[side]
      start <- abs(quartiles[side] - bound)
      if(!isTRUE(is.finite(start))){
        next
      }
      distance <- abs(inner - bound)
      keep <- rep(TRUE, length(inner))
      last <- start
      for(i in order(distance, decreasing = TRUE)){
        if(distance[i] >= start){
          next
        }
        exempt <- (is_peak[i] && distance[i] >= widths[i]) || inner[i] %in% protected
        if(exempt || distance[i] >= 1e-3 * last){
          last <- distance[i]
        }else{
          keep[i] <- FALSE
        }
      }
      inner <- inner[keep]
      is_peak <- is_peak[keep]
      widths <- widths[keep]
    }
  }

  minimum_width <- function(a, b){
    scale <- max(1, abs(c(a, b))[is.finite(c(a, b))])
    max(16 * .Machine$double.eps * scale, min(1e-9 * scale, peak_width / 2))
  }
  # a protected point (the image of a support bound) is kept, replacing the
  # unprotected point it is too close to; the support ends are always kept
  points <- lower
  is_protected <- FALSE
  for(point in inner){
    last <- points[length(points)]
    keep_point <- point %in% protected
    if(point - last >= minimum_width(last, point)){
      points <- c(points, point)
      is_protected <- c(is_protected, keep_point)
    }else if(keep_point){
      if(length(points) > 1L && !is_protected[length(points)]){
        points[length(points)] <- point
        is_protected[length(points)] <- TRUE
      }else{
        points <- c(points, point)
        is_protected <- c(is_protected, TRUE)
      }
    }
  }
  if(length(points) > 1L && !is_protected[length(points)] &&
     upper - points[length(points)] < minimum_width(points[length(points)], upper)){
    points <- points[-length(points)]
  }
  points <- c(points, upper)
  if(is.prior.regularized_term(spec$multiplier)) points <- .prior_regularized_split_zero(points, peak_width)
  points
}

# A shrinkage density may have an integrable pole at zero in the interior
# of its support. Retain zero in preference to an adjacent breakpoint
# inside the merge distance used above; open quadrature nodes then approach
# the pole from either side. Every finite nonzero candidate is in support.
.prior_regularized_split_zero <- function(points, peak_width){

  spacing <- max(16 * .Machine$double.eps, min(1e-9, peak_width / 2))
  sort(c(points[abs(points) > spacing], 0))
}

# The breakpoints of .prior_conditional_normal_breakpoints() for each of the
# single values 'values' with the same 'setup', computed for all values
# together (batched densities evaluate hundreds of values): element j of the
# returned list is identical to
# .prior_conditional_normal_breakpoints(spec, values[j], extra[j, ], setup)
# with the NA entries of row j of the matrix 'extra' left out (and, with a
# matrix 'protected', with 'protected = ' its row j without NA entries). The
# points of all values are filtered, sorted and deduplicated in one pass, and
# the two sequential rules (the thinning next to a singular bound and the
# merging of close points) run over the values' points in the same order, one
# position at a time for all values.
.prior_conditional_normal_breakpoints_values <- function(spec, values, setup, extra = NULL,
                                                         protected = NULL){

  n <- length(values)
  if(n == 0L){
    return(list())
  }
  lower <- setup$lower
  upper <- setup$upper
  columns <- list()
  peak <- logical()
  peak_width <- rep(Inf, n)
  if(isTRUE(spec$product_mean != 0) &&
     isTRUE(spec$product_sd <= abs(spec$product_mean) / 2)){
    centre <- (values - spec$additive_mean) / spec$product_mean
    width <- .prior_conditional_normal_peak_width(spec, centre)
    offsets <- as.vector(outer(c(-1, 1), c(1, 3, 10)))
    columns <- c(list(centre), lapply(offsets, function(offset) centre + offset * width))
    peak <- rep(TRUE, 7L)
    peak_width <- ifelse(is.finite(width), width, Inf)
  }
  if(!is.null(extra)){
    columns <- c(columns, lapply(seq_len(ncol(extra)), function(j) extra[, j]))
    peak <- c(peak, rep(FALSE, ncol(extra)))
  }
  if(isTRUE(spec$additive_sd == 0) && isTRUE(spec$product_sd > 0)){
    distance <- abs(values - spec$additive_mean) / spec$product_sd
    valid <- is.finite(distance) & distance > 0
    scale_points <- lapply(c(.1, 1, 10), function(multiple){
      point <- distance * multiple
      point[!valid] <- NA_real_
      list(-1 * point, 1 * point)
    })
    columns <- c(columns, list(rep(0, n)), unlist(scale_points, recursive = FALSE))
    peak <- c(peak, rep(FALSE, 7L))
  }
  quantiles <- setup$quantiles
  columns <- c(columns, lapply(quantiles, rep, times = n))
  peak <- c(peak, rep(FALSE, length(quantiles)))

  # the candidate points of each value in the order of the single-value
  # function (value by value), without the absent (NA) extra points
  k <- length(columns)
  point <- if(k > 0L) as.vector(t(do.call(cbind, columns))) else numeric()
  index <- rep(seq_len(n), each = k)
  is_peak <- rep(peak, times = n)
  widths <- ifelse(is_peak, peak_width[index], Inf)
  inside <- is.finite(point) & point > lower & point < upper
  point <- point[inside]
  index <- index[inside]
  is_peak <- is_peak[inside]
  widths <- widths[inside]
  if(length(point) > 0L && !is.prior.regularized_term(spec$multiplier) &&
     !.prior_beta_product_is(spec$multiplier)){
    density <- suppressWarnings(exp(lpdf(spec$multiplier, point)))
    finite <- is.finite(density)
    point <- point[finite]
    index <- index[finite]
    is_peak <- is_peak[finite]
    widths <- widths[finite]
  }
  # sorted and unique per value (both orders are stable, so a peak point
  # equal to a quantile stays a peak point)
  sorted <- order(index, point)
  point <- point[sorted]
  index <- index[sorted]
  is_peak <- is_peak[sorted]
  widths <- widths[sorted]
  m <- length(point)
  first <- if(m > 0L) c(TRUE, index[-1L] != index[-m] | point[-1L] != point[-m]) else logical()
  point <- point[first]
  index <- index[first]
  is_peak <- is_peak[first]
  widths <- widths[first]
  # the points equal to a protected point of their value
  guarded <- if(is.null(protected) || length(point) == 0L){
    rep(FALSE, length(point))
  }else{
    rowSums(protected[index, , drop = FALSE] == point, na.rm = TRUE) > 0
  }

  # the rank of each point in 'order' within its value, as a matrix of point
  # positions with one row per value
  positions <- function(order){
    counts <- tabulate(index, nbins = n)
    out <- matrix(NA_integer_, n, max(c(0L, counts)))
    if(length(order) > 0L){
      out[cbind(index[order], sequence(counts[unique(index[order])]))] <- order
    }
    out
  }

  if(any(setup$singular)){
    for(side in which(setup$singular)){
      bound <- c(lower, upper)[side]
      start <- abs(setup$quartiles[side] - bound)
      if(!isTRUE(is.finite(start)) || length(point) == 0L){
        next
      }
      distance <- abs(point - bound)
      keep <- rep(TRUE, length(point))
      last <- rep(start, n)
      visit <- positions(order(index, distance, decreasing = c(FALSE, TRUE), method = "radix"))
      for(rank in seq_len(ncol(visit))){
        i <- visit[, rank]
        i <- i[!is.na(i)]
        i <- i[distance[i] < start]
        exempt <- (is_peak[i] & distance[i] >= widths[i]) | guarded[i]
        take <- exempt | distance[i] >= 1e-3 * last[index[i]]
        last[index[i][take]] <- distance[i][take]
        keep[i[!take]] <- FALSE
      }
      point <- point[keep]
      index <- index[keep]
      is_peak <- is_peak[keep]
      widths <- widths[keep]
      guarded <- guarded[keep]
    }
  }

  minimum_width <- function(a, b, peak_width){
    scale <- pmax(1, ifelse(is.finite(a), abs(a), 1), ifelse(is.finite(b), abs(b), 1))
    pmax(16 * .Machine$double.eps * scale, pmin(1e-9 * scale, peak_width / 2))
  }
  keep <- rep(FALSE, length(point))
  last <- rep(lower, n)
  last_kept <- rep(NA_integer_, n)
  last_guarded <- rep(FALSE, n)
  visit <- positions(seq_along(point))
  for(rank in seq_len(ncol(visit))){
    i <- visit[, rank]
    i <- i[!is.na(i)]
    value_index <- index[i]
    take <- point[i] - last[value_index] >=
      minimum_width(last[value_index], point[i], peak_width[value_index])
    # a protected point closer than the width is kept too, replacing the
    # last kept point unless that is the lower end or protected itself
    forced <- !take & guarded[i]
    replaced <- forced & !is.na(last_kept[value_index]) & !last_guarded[value_index]
    keep[last_kept[value_index[replaced]]] <- FALSE
    take <- take | forced
    keep[i[take]] <- TRUE
    last[value_index[take]] <- point[i][take]
    last_kept[value_index[take]] <- i[take]
    last_guarded[value_index[take]] <- guarded[i][take]
  }
  closing <- !is.na(last_kept) & !last_guarded
  closing[closing] <- upper - point[last_kept[closing]] <
    minimum_width(point[last_kept[closing]], upper, peak_width[closing])
  keep[last_kept[closing]] <- FALSE

  point <- point[keep]
  index <- index[keep]
  points <- unname(split(
    c(rep(lower, n), point, rep(upper, n)),
    factor(c(seq_len(n), index, seq_len(n)), levels = seq_len(n))
  ))
  if(is.prior.regularized_term(spec$multiplier)) points <- Map(.prior_regularized_split_zero, points, peak_width)
  points
}

# One budgeted QUADPACK piece. Finite pieces use 21-point rules; infinite ends
# use 15-point rules, paired for two-sided infinite pieces. With k evaluations
# per interval, m intervals use k * (2 * m - 1) evaluations; 'max_intervals'
# is the largest m within the budget. QUADPACK reports "maximum number of
# subdivisions reached" whenever the interval count equals 'subdivisions', even
# for a converged result, so it gets one more interval and the evaluation cap
# enforces the budget.
.prior_conditional_normal_piece <- function(integrand, lower, upper, n_grid,
                                            relative, absolute, log_integrand = NULL){

  if(!is.null(log_integrand)){
    coordinate <- .prior_density_quadrature_coordinate(lower, upper, TRUE)
    lower <- coordinate$lower
    upper <- coordinate$upper
    integrand <- function(nodes){
      mapped <- .prior_density_quadrature_source(nodes, coordinate$kind,
        coordinate$anchor, coordinate$log_scale)
      if(abs(coordinate$kind) %in% c(2L, 3L) &&
         (anyDuplicated(mapped$source) || any(mapped$source <= coordinate$physical_lower |
                                               mapped$source >= coordinate$physical_upper))){
        .prior_numerical_signal("quadrature source map", "declared", "finite", seq_along(nodes),
          "Transported nodes lost physical interior order or correspondence", error = TRUE)
      }
      values <- exp(log_integrand(mapped$source) + mapped$log_jacobian)
      if(any(!is.finite(values))){
        .prior_numerical_signal("quadrature transport", "declared", "natural", which(!is.finite(values)),
          "The transported density integrand lost representable range", error = TRUE)
      }
      values
    }
  }
  initial_evaluations <- .prior_conditional_normal_initial_evaluations(c(lower, upper))
  max_intervals <- floor((n_grid + initial_evaluations) / (2 * initial_evaluations))
  evaluations <- 0L
  budgeted <- function(x){
    if(evaluations + length(x) > n_grid){
      stop("the integration evaluation budget was exhausted", call. = FALSE)
    }
    evaluations <<- evaluations + length(x)
    integrand(x)
  }
  integral <- if(!is.finite(max_intervals) || max_intervals < 1){
    list(value = NA_real_, abs.error = NA_real_,
         message = paste0("fewer than ", initial_evaluations,
                          " integration evaluations are available"))
  }else tryCatch(
    stats::integrate(budgeted, lower, upper,
                     subdivisions = max_intervals + 1L,
                     rel.tol = relative, abs.tol = absolute, stop.on.error = FALSE),
    error = function(e){
      if(identical(conditionMessage(e), "the integration evaluation budget was exhausted")){
        return(list(value = NA_real_, abs.error = NA_real_, message = conditionMessage(e)))
      }
      stop(e)
    }
  )
  list(
    value       = as.numeric(integral$value),
    abs.error   = as.numeric(integral$abs.error),
    message     = as.character(integral$message),
    evaluations = evaluations
  )
}

.prior_conditional_normal_initial_evaluations <- function(bounds){

  if(all(is.finite(bounds))) return(21L)
  if(all(is.infinite(bounds))) return(30L)
  15L
}

.prior_linear_density_grid_height <- function(x, value){

  height <- 0
  if(!is.null(x$density) &&
     value >= min(x$density$x) && value <= max(x$density$x)){
    height <- stats::approx(
      x$density$x,
      x$density$y * x$density$mass,
      xout = value,
      yleft = 0,
      yright = 0
    )$y
  }
  height
}

.prior_linear_density_recipe_width <- function(context, tail_prob){

  # Width of the source-grid range that a recorded prior density would span
  # with 'tail_prob' omitted per source, from the prior ranges alone; NULL when
  # it cannot be determined.
  combination_range <- function(prior_list, weights, source_transforms){
    weights <- weights[is.finite(weights) & weights != 0]
    if(length(weights) == 0L){
      return(c(0, 0))
    }
    groups <- .prior_linear_weight_groups(prior_list, weights)
    if(is.null(source_transforms)){
      source_transforms <- stats::setNames(rep(NA_character_, length(weights)), names(weights))
    }
    ranges <- lapply(groups, .prior_linear_group_range, tail_prob = tail_prob,
                     source_transforms = source_transforms)
    # A 'multiply_by' scale widens the range of the coefficients it scales.
    multipliers <- unique(unlist(lapply(groups, function(group){
      multiply_by <- attr(group$prior, "multiply_by", exact = TRUE)
      if(is.character(multiply_by) && length(multiply_by) == 1L) multiply_by else NULL
    })))
    for(multiplier in setdiff(multipliers, names(groups))){
      ranges[[length(ranges) + 1L]] <- .prior_linear_group_range(
        list(prior = prior_list[[multiplier]], weights = stats::setNames(1, multiplier), indices = 1L),
        tail_prob = tail_prob
      )
    }
    c(sum(vapply(ranges, `[`, numeric(1), 1L)), sum(vapply(ranges, `[`, numeric(1), 2L)))
  }
  context_range <- function(density_context, weights, source_transforms){
    .model_probability_context_measure_check(density_context, weights)
    if(inherits(density_context, "prior_density_context")){
      standardized <- .prior_density_context_standardized_weights(density_context, weights,
                                                                  source_transforms)
      return(combination_range(
        density_context$prior_list,
        standardized,
        if(is.null(source_transforms)) NULL else source_transforms[names(standardized)]
      ))
    }
    if(inherits(density_context, "prior_density_model_mixture_context")){
      models <- which(density_context$model_weights > 0)
      return(range(unlist(lapply(models, function(model_i){
        combination_range(
          .prior_density_model_prior_list(density_context$prior_list, model_i),
          weights, source_transforms
        )
      }))))
    }
    if(inherits(density_context, "prior_density_conditional_context")){
      models <- which(density_context$model_weights > 0)
      return(range(unlist(lapply(density_context$prior_lists[models], function(prior_list){
        if(!is.null(density_context$formula_scale) && length(density_context$formula_scale) > 0L){
          return(context_range(
            .prior_density_context(prior_list, density_context$column_names,
                                   density_context$formula_scale,
                                   formula_design = density_context$formula_design),
            weights, source_transforms
          ))
        }
        combination_range(prior_list, weights, source_transforms)
      }))))
    }
    NULL
  }

  arguments <- context$arguments
  out <- tryCatch({
    bounds <- if(identical(context$kind, "linear_combination")){
      combination_range(arguments$prior_list, arguments$weights, arguments$source_transforms)
    }else if(identical(context$kind, "density_context_rows") && !is.null(dim(arguments$weights))){
      range(unlist(lapply(seq_len(nrow(arguments$weights)), function(row_i){
        context_range(arguments$context, arguments$weights[row_i, ], arguments$source_transforms)
      })))
    }else{
      context_range(arguments$context, arguments$weights, arguments$source_transforms)
    }
    diff(bounds)
  }, error = function(e) NULL)
  if(length(out) != 1L || !is.finite(out) || out <= 0){
    return(NULL)
  }
  out
}

.prior_linear_density_refined_tail <- function(context, tail_prob){

  # The omitted tail mass always shrinks, so its truncation bias stays visible
  # to the convergence check; the largest reduction whose range at most
  # doubles is preferred, otherwise the smallest one.
  fallback <- max(tail_prob / 10, 1e-12)
  width <- .prior_linear_density_recipe_width(context, tail_prob)
  if(is.null(width)){
    return(fallback)
  }
  for(factor in c(1000, 100)){
    candidate <- max(tail_prob / factor, 1e-12)
    if(candidate >= fallback){
      break
    }
    candidate_width <- .prior_linear_density_recipe_width(context, candidate)
    if(!is.null(candidate_width) && candidate_width <= 2 * width){
      return(candidate)
    }
  }
  fallback
}

.prior_linear_density_refinement <- function(x){

  x <- .prior_linear_density_materialize(x)
  context <- attr(x, "adaptive_evaluation", exact = TRUE)
  if(is.null(context) ||
     !context$kind %in%
       c("linear_combination", "density_context", "density_context_rows")){
    return(NULL)
  }

  # Each refinement strictly halves the spacing of the source grid and omits
  # less tail probability by the largest factor (1000, 100, 10) whose range at
  # most doubles, and by 10 when none does. When the halved spacing needs more
  # knots than the grid limit, no refinement is available and callers report
  # non-convergence.
  spacing <- attr(x, "grid_resolution", exact = TRUE)[["spacing"]]
  if(is.null(spacing) || !is.finite(spacing) || spacing <= 0){
    spacing <- .prior_linear_density_dx(x)
  }
  if(!is.finite(spacing) || spacing <= 0){
    return(NULL)
  }
  arguments <- context$arguments
  tail_prob <- if(identical(context$kind, "linear_combination")){
    arguments$tail_prob
  }else{
    arguments$context$tail_prob
  }
  tail_prob <- .prior_linear_density_refined_tail(context, tail_prob)
  if(identical(context$kind, "linear_combination")){
    arguments$tail_prob    <- tail_prob
    arguments$grid_spacing <- spacing / 2
  }else{
    arguments$context$tail_prob    <- tail_prob
    arguments$context$grid_spacing <- spacing / 2
  }
  refined_arguments <- arguments
  refined_arguments$.record_evaluation <- FALSE
  refined <- tryCatch(
    if(identical(context$kind, "linear_combination")){
      do.call(.prior_linear_combination_density, refined_arguments)
    }else if(identical(context$kind, "density_context_rows")){
      do.call(.prior_density_from_context_rows, refined_arguments)
    }else{
      do.call(.prior_density_from_context, refined_arguments)
    },
    BayesTools_prior_grid_limit = function(e) NULL
  )
  if(is.null(refined)){
    return(NULL)
  }
  context$arguments <- arguments
  attr(refined, "adaptive_evaluation") <- context
  attr(refined, "refinement_settings") <- list(
    n_grid = as.integer(attr(refined, "grid_resolution", exact = TRUE)[["n_grid"]]),
    tail_prob = if(identical(context$kind, "linear_combination")){
      arguments$tail_prob
    }else{
      arguments$context$tail_prob
    }
  )

  refined
}

# A scalar regularized coefficient already defines the ordinates to draw.
# Use the deferred grid's own tail probability for its display limits; reading
# density$x just for its range would evaluate every fine-grid ordinate.
.prior_regularized_plot_range <- function(route, tail_prob){

  if(identical(route$type, "mixture") && length(route$components) == 1L && isTRUE(route$weights == 1)){
    return(.prior_regularized_plot_range(route$components[[1L]], tail_prob))
  }
  if(identical(route$type, "scalar")){
    prior <- route$prior
    measure <- .bt_regularized_gated_measure(prior)
    if(!is.null(measure) && is.null(route$source_transform)){
      slab <- which(vapply(prior, is.prior.regularized_term, logical(1)))
      prior <- prior[[slab]]
    }
    if(!is.prior.regularized_term(prior)) return(NULL)
    limits <- route$offset + .prior_linear_scalar_range(prior, route$scale, tail_prob, route$source_transform)
    if(!is.null(measure) && nrow(measure$points)) limits <- range(c(limits, route$offset))
  }else if(identical(route$type, "transform") &&
           .prior_density_affine_output_map(route$transformation, route$arguments)){
    source <- .prior_regularized_plot_range(route$source, tail_prob)
    if(is.null(source)) return(NULL)
    limits <- sort(.density.prior_transformation_x(source, route$transformation, route$arguments))
  }else{
    return(NULL)
  }
  if(any(!is.finite(limits)) || limits[1] == limits[2]){
    stop("The coefficient's automatic plotting range is not representable. Supply a finite 'xlim'.", call. = FALSE)
  }
  limits
}

.prior_linear_density_to_plot_data <- function(x, n_points = 1000, x_range = NULL,
                                               transformation = NULL,
                                               transformation_arguments = NULL,
                                               transformation_settings = FALSE,
                                               factor = FALSE,
                                               level = NULL,
                                               level_name = NULL,
                                               posterior_plot = FALSE){

  # 'posterior_plot': the prior curve is drawn beside a posterior, so that a
  # warning about its omission can name 'prior = FALSE' as the remedy
  if(!inherits(x, "prior_linear_density")){
    stop("'x' must be a prior linear density object.", call. = FALSE)
  }

  check_int(n_points, "n_points", lower = 2)
  check_real(x_range, "x_range", check_length = 2, allow_NULL = TRUE)
  .check_transformation_input(transformation, transformation_arguments, transformation_settings)

  dist                <- x
  transformed_x_range <- NULL
  if(!is.null(transformation) && transformation_settings && !is.null(x_range)){
    transformed_x_range <- x_range
    x_range <- NULL
  }

  out <- list()

  # A curve without a structural route that relies on a numerical grid with an
  # unresolved product component (a heavy-tailed factor; see
  # .prior_linear_density_route_product()) is omitted with a classed warning;
  # the atoms are still drawn.
  draw_curve <- !is.null(dist$density) && dist$density$mass > 0
  route <- NULL
  if(draw_curve){
    route <- .prior_density_route_from_adaptive(
      attr(dist, "adaptive_evaluation", exact = TRUE)
    )
    if(!identical(route$type, "unknown") && .prior_density_route_has_leaf(route, "unknown")){
      route <- .prior_density_route_with_grids(route)
    }
    unresolved <- if(identical(route$type, "unknown")){
      isFALSE(attr(dist, "product_grid_resolution", exact = TRUE)$resolved)
    }else{
      .prior_density_route_unresolved_products(route)
    }
    if(draw_curve && unresolved){
      .prior_linear_density_warn_curve_unavailable(shared_lasso =
        isTRUE(route$provenance$unverified_lasso_grid))
      draw_curve <- FALSE
    }
  }

  if(draw_curve){
    # The continuous density is evaluated on its structural route (closed
    # forms, and quadrature leaves by one batched quadrature over the plotted
    # values); only a combination without a structural route, or a density
    # without recorded provenance, interpolates its numerical grid. A route
    # with quadrature leaves is plotted on at most
    # .prior_linear_density_display_size() equally spaced values plus the
    # values it must include (support bounds and jumps, with a point just
    # outside each, offsets and other peaks, and atoms), and the vertex of a
    # parabola through each local maximum and its neighbours. Every curve
    # drops to zero at a finite support bound of the continuous density that
    # lies in the plotted range and has a positive density
    # (.prior_linear_density_edge_bounds()).
    structural <- !is.null(route) && !identical(route$type, "unknown")
    display <- structural && .prior_density_route_has_quadrature(route)
    size <- if(display) min(n_points, .prior_linear_density_display_size()) else n_points

    if(is.null(x_range) && is.null(transformed_x_range) && .prior_linear_density_is_deferred(dist)){
      adaptive <- attr(dist, "adaptive_evaluation", exact = TRUE)
      tail_prob <- adaptive$arguments$tail_prob
      if(is.null(tail_prob)) tail_prob <- adaptive$arguments$context$tail_prob
      if(structural) x_range <- attr(dist, "regularized_plot_range", exact = TRUE)
      if(is.null(x_range) && !is.null(tail_prob)) x_range <- .prior_regularized_plot_range(route, tail_prob)
    }

    grid <- function(size){
      if(!is.null(transformed_x_range)){
        den <- seq(transformed_x_range[1], transformed_x_range[2], length.out = size)
        return(list(raw = suppressWarnings(.density.prior_transformation_inv_grid(
          den, transformation, transformation_arguments
        )), den = den))
      }
      limits <- if(is.null(x_range)) range(dist$density$x) else x_range
      list(raw = seq(limits[1], limits[2], length.out = size), den = NULL)
    }

    unresolved_values <- structural_values <- numeric()
    evaluate <- function(raw){
      finite_raw <- is.finite(raw)
      y <- rep(NA_real_, length(raw))
      if(any(finite_raw) && structural){
        y[finite_raw] <- .prior_density_route_density(route, raw[finite_raw])
        missing_values <- unique(raw[finite_raw & is.na(y)])
        # a value whose ordinate is structurally unclassified (e.g. the limit
        # at a support end) is not an unresolved numerical evaluation
        refused <- vapply(missing_values, function(value){
          identical(tryCatch(.prior_density_route_ordinate(route, value)$behavior,
                             error = function(e) NA_character_), "unknown")
        }, logical(1))
        unresolved_values <<- unique(c(unresolved_values, missing_values[!refused]))
        structural_values <<- unique(c(structural_values, missing_values[refused]))
      }else if(any(finite_raw)){
        y[finite_raw] <- stats::approx(
          dist$density$x,
          dist$density$y,
          xout   = raw[finite_raw],
          yleft  = 0,
          yright = 0
        )$y * dist$density$mass
      }
      y
    }
    plotted <- function(raw, den, y){
      if(is.null(transformation)){
        return(list(x = raw, y = y))
      }
      if(is.null(den)){
        den <- .density.prior_transformation_x(raw, transformation, transformation_arguments)
      }
      finite_raw <- is.finite(raw)
      y_transformed <- rep(NA_real_, length(y))
      y_transformed[finite_raw] <- .density.prior_transformation_y(
        den[finite_raw],
        y[finite_raw],
        transformation,
        transformation_arguments
      )
      # the image of the source value 0 under exp_lin takes the analytic
      # limit of density.prior() (.density.prior_transformation_grid()), so a
      # support edge at 0 is mapped as there
      at_zero <- finite_raw & raw == 0
      if(is.character(transformation) && identical(transformation, "exp_lin") && any(at_zero)){
        limit <- .density.prior_transformation_grid(
          raw[at_zero], y[at_zero], transformation, transformation_arguments
        )
        y_transformed[at_zero] <- ifelse(limit$drop, NA_real_, limit$y)
      }
      list(x = den, y = y_transformed)
    }

    # raw values in plotting order, with their plotted coordinates when the
    # plotted range is on the transformed scale
    points <- grid(size)
    edges  <- .prior_linear_density_edge_bounds(route, dist, structural, points$raw, evaluate)
    extra  <- unique(c(
      if(display) .prior_linear_density_display_values(route, dist, points$raw),
      edges$interior
    ))
    if(length(extra) > 0L){
      points <- grid(max(ceiling(size / 2), size - length(extra)))
      points <- .prior_linear_density_add_display_values(
        points, extra, transformation, transformation_arguments, transformed_x_range
      )
    }
    # log-spaced values next to a bound with an infinite displayed density
    # (none for a density finite at its displayed bounds, whose plotted values
    # stay as they were)
    singular <- .prior_linear_density_singular_edge_values(
      route, dist, structural, points$raw, transformation, transformation_arguments
    )
    if(length(singular) > 0L){
      points <- .prior_linear_density_add_display_values(
        points, singular, transformation, transformation_arguments, transformed_x_range
      )
    }

    # a support bound with a positive density inside it repeats its value with
    # density 0 on its outer side (the vertical edge of density.prior()); a
    # mapped bound whose route density is 0 by rounding takes the ordinate's
    # limit inside the support
    y <- .prior_linear_density_edge_limits(points$raw, evaluate(points$raw), edges)
    repeats <- .prior_linear_density_edge_repeats(points$raw, edges)
    if(!is.null(repeats)){
      points$raw <- points$raw[repeats$index]
      if(!is.null(points$den)){
        points$den <- points$den[repeats$index]
      }
      y <- y[repeats$index]
      y[repeats$zero] <- 0
    }
    curve <- plotted(points$raw, points$den, y)
    if(display){
      curve <- .prior_linear_density_refine_peaks(
        curve, evaluate, plotted, transformation, transformation_arguments
      )
    }
    x_den <- curve$x
    y_den <- curve$y

    finite <- is.finite(x_den) & is.finite(y_den)
    x_den  <- x_den[finite]
    y_den  <- y_den[finite]
    if(length(unresolved_values) > 0L || length(structural_values) > 0L){
      .prior_linear_density_warn_curve_unavailable(
        unresolved_values = if(length(unresolved_values) > 0L) unresolved_values,
        partial           = length(x_den) > 0L,
        structural_values = if(length(structural_values) > 0L) structural_values,
        posterior_plot    = posterior_plot
      )
    }

    if(length(x_den) > 0L){
      out_den <- list(
        call    = call("density", "linear-combination prior"),
        bw      = NULL,
        n       = n_points,
        x       = x_den,
        y       = y_den,
        samples = NULL
      )
      class(out_den) <- c("density", "density.prior", "density.prior.simple",
                          if(factor) "density.prior.factor")
      attr(out_den, "x_range") <- if(is.null(transformed_x_range)) range(x_den) else transformed_x_range
      attr(out_den, "y_range") <- c(0, max(y_den, 0, na.rm = TRUE))
      if(!is.null(level)) attr(out_den, "level") <- level
      if(!is.null(level_name)) attr(out_den, "level_name") <- level_name
      out[["density"]] <- out_den
    }
  }

  points <- dist$points
  if(!is.null(points) && nrow(points) > 0){
    points <- points[points$p > 0, , drop = FALSE]
    if(!is.null(x_range) && is.null(transformed_x_range)){
      points <- points[points$x >= min(x_range) & points$x <= max(x_range), , drop = FALSE]
    }
    if(nrow(points) > 0 && !is.null(transformation)){
      points$x <- .density.prior_transformation_checked_x(points$x, transformation, transformation_arguments)
    }
    if(nrow(points) > 0 && !is.null(transformed_x_range)){
      points <- points[
        points$x >= min(transformed_x_range) &
        points$x <= max(transformed_x_range),
        ,
        drop = FALSE
      ]
    }

    for(i in seq_len(nrow(points))){
      out_point <- list(
        call    = call("density", paste0("point", i)),
        bw      = NULL,
        n       = n_points,
        x       = points$x[i],
        y       = points$p[i],
        samples = NULL
      )
      class(out_point) <- c("density", "density.prior", "density.prior.point",
                            if(factor) "density.prior.factor")
      attr(out_point, "x_range") <- if(is.null(transformed_x_range)) range(points$x) else transformed_x_range
      attr(out_point, "y_range") <- c(0, max(points$p))
      if(!is.null(level)) attr(out_point, "level") <- level
      if(!is.null(level_name)) attr(out_point, "level_name") <- level_name
      out[[paste0("points", i)]] <- out_point
    }
  }

  return(out)
}

# Warning of a partly or wholly unavailable prior curve; beside a posterior
# ('posterior_plot') it names 'prior = FALSE' as the remedy.
.prior_linear_density_warn_curve_unavailable <- function(unresolved_values = NULL, partial = FALSE,
                                                         structural_values = NULL,
                                                         posterior_plot = FALSE, shared_lasso = FALSE){

  warning(structure(
    class = c("BayesTools_prior_curve_unavailable", "BayesTools_plot_condition",
              "warning", "condition"),
    list(
      message = if(shared_lasso) paste0(
        "The continuous prior curve of this shared-lasso combination has no verified numerical ",
        "resolution. Use joint prior draws for the contrast."
      ) else if(!is.null(unresolved_values) || !is.null(structural_values)) paste0(
        "The prior density curve is ", if(partial) "partially unavailable" else "unavailable", ": ",
        if(!is.null(unresolved_values)) paste0(
          "numerical evaluations were unresolved at ", length(unresolved_values),
          if(length(unresolved_values) == 1L) " evaluation coordinate on the source scale. " else
            " evaluation coordinates on the source scale. "
        ),
        if(!is.null(structural_values)) paste0(
          "the density limit at ", length(structural_values),
          if(length(structural_values) == 1L) " coordinate (a support end) " else
            " coordinates (support ends) ",
          "on the source scale has no structural classification and is not drawn. "
        ),
        if(partial) "Available curve points and declared atoms are retained" else
          "No continuous curve points are available; declared atoms are retained",
        if(posterior_plot) "; use 'prior = FALSE' to draw the posterior alone." else "."
      ) else paste0(
        "The prior density curve is unavailable: this prior-density ",
        "combination has no exact route, and its numerical grid cannot ",
        "resolve the scale of a heavy-tailed product term (e.g. a Cauchy ",
        "ordered total or 'multiply_by' factor). The prior curve is omitted ",
        "from the plot; plot the terms separately."
      ),
      call = NULL,
      unresolved_values = unresolved_values,
      structural_values = structural_values
    )
  ))
}

# Number of equally spaced values of a plotted density with quadrature leaves.
.prior_linear_density_display_size <- function(){

  200L
}

# Values within the range of the raw plotting values 'raw' that a plotted
# density of 'route' must include: its display points, its support bounds and
# the atoms of 'dist'. The density at a bound is the one-sided limit inside
# the support, so the value 1e-6 of the plotted range outside the bound (below
# a lower bound, above an upper bound) draws the jump; the value as far
# inside it would repeat the value at the bound and is added only where the
# density at the bound is numerically unavailable. An infinite density stays
# off the plotted grid without an extra nearby point whose arbitrary height
# would dominate the display scale; the values between the nearest plotted
# value and the regular grid are those of
# .prior_linear_density_singular_edge_values().
.prior_linear_density_display_values <- function(route, dist, raw){

  raw <- raw[is.finite(raw)]
  if(length(raw) == 0L){
    return(numeric())
  }
  limits <- range(raw)
  special <- .prior_density_route_display_points(route)
  atoms <- if(!is.null(dist$points) && nrow(dist$points) > 0L){
    dist$points$x[dist$points$p > 0]
  }
  delta <- 1e-6 * diff(limits)
  bounds <- c(special$lower, special$upper)
  inside <- c(special$lower + delta, special$upper - delta)
  undrawn <- inside >= limits[1L] & inside <= limits[2L]
  if(any(undrawn)){
    undrawn[undrawn] <- is.na(.prior_density_route_density(route, bounds[undrawn]))
  }
  values <- c(special$points, atoms, bounds,
              special$lower - delta, special$upper + delta, inside[undrawn])
  unique(values[is.finite(values) & values >= limits[1L] & values <= limits[2L]])
}

# Raw values to plot next to each finite support bound of the complete law at
# which the displayed density (after the Jacobian of the plot's
# 'transformation') is infinite. The bounds are those of the structural route
# that no other piece of the law covers from outside
# (.prior_density_route_support_intervals(); a pole of a mixture component
# inside another component's support is not one), or those that a density
# without a route declares in its 'singular_bounds' attribute (list(lower,
# upper)), within one spacing of the range of the raw plotting values 'raw'.
# The displayed density at a bound is infinite where the batched route density
# is (no per-value ordinate is evaluated) and the Jacobian there is finite and
# nonzero; where the Jacobian is not (exp_lin at a source bound 0), it is the
# limit of the transformed route at the bound's image, so that the uniform
# square root of a Beta(0.5, 1) variable gets no values, and a density
# without a route gets none. From the displayed distance 'start' of the
# nearest plotted value inside the support, the values step away from the
# bound's image by the factor 1.5 up to two displayed spacings (a grid
# without a route resolves its rise with its own log-spaced values, between
# which these are interpolated), so that every drawn segment over the first
# two spacings spans a ratio of at most 1.5 of distances from the bound: the
# trapezoid over [d, 1.5 d] of a density proportional to d^(g - 1) is within
# 2.8% of its integral for every 0 < g <= 1 (1% for g = 1/2), where the
# straight segment from the value next to the bound to the first equally
# spaced value overstated the probability of that segment up to 23 times. No
# value comes closer to the bound than the plotted values already are (whose
# height would then dominate the vertical axis), so the mass between the
# bound and 'start' stays undrawn. Empty without such a bound, so that
# densities finite at their displayed bounds keep their plotted values.
.prior_linear_density_singular_edge_values <- function(route, dist, structural, raw,
                                                        transformation = NULL,
                                                        transformation_arguments = NULL){

  raw <- sort(unique(raw[is.finite(raw)]))
  if(length(raw) < 2L){
    return(numeric())
  }
  limits  <- range(raw)
  display <- function(values){
    if(is.null(transformation)) return(values)
    suppressWarnings(.density.prior_transformation_x(values, transformation, transformation_arguments))
  }
  shown   <- display(raw)
  spacing <- stats::median(diff(raw))
  bounds  <- if(structural){
    .prior_density_route_display_points(route)[c("lower", "upper")]
  }else{
    attr(dist, "singular_bounds", exact = TRUE)
  }
  near <- function(values){
    values <- unique(values)
    values[is.finite(values) & values >= limits[1L] - spacing & values <= limits[2L] + spacing]
  }
  bounds <- list(lower = near(bounds$lower), upper = near(bounds$upper))
  if(structural && length(c(bounds$lower, bounds$upper)) > 0L){
    # bounds of the complete law: no piece covers a lower bound from below or
    # an upper bound from above
    pieces <- .prior_density_route_support_intervals(route)
    bounds$lower <- bounds$lower[!vapply(bounds$lower, function(bound){
      any(pieces[, 1L] < bound & pieces[, 2L] >= bound)
    }, logical(1))]
    bounds$upper <- bounds$upper[!vapply(bounds$upper, function(bound){
      any(pieces[, 1L] <= bound & pieces[, 2L] > bound)
    }, logical(1))]
    bounds <- list(lower = .prior_linear_density_singular_bounds(route, bounds$lower, transformation,
                                                                 transformation_arguments),
                   upper = .prior_linear_density_singular_bounds(route, bounds$upper, transformation,
                                                                 transformation_arguments))
  }else if(!is.null(transformation)){
    # a declared bound with a regular Jacobian is singular on the displayed
    # scale as well; the displayed limit elsewhere is not known
    regular <- function(values) values[.prior_linear_density_regular_jacobian(values, transformation,
                                                                             transformation_arguments)]
    bounds <- list(lower = regular(bounds$lower), upper = regular(bounds$upper))
  }
  ratio <- 1.5
  values <- numeric()
  for(side in c(1, -1)){
    for(bound in if(side > 0) bounds$lower else bounds$upper){
      inside <- side * (raw - bound) > 0
      image <- display(bound)
      distance <- abs(shown[inside] - image)
      distance <- distance[is.finite(distance)]
      displayed_spacing <- stats::median(abs(diff(shown[is.finite(shown)])))
      if(length(distance) == 0L || !is.finite(image) || min(distance) >= 2 * displayed_spacing){
        next
      }
      start <- min(distance)
      steps <- start * ratio^seq_len(floor(log(2 * displayed_spacing / start) / log(ratio)))
      direction <- sign(shown[inside][which.min(abs(shown[inside] - image))] - image)
      steps <- image + direction * steps
      values <- c(values, if(is.null(transformation)) steps else suppressWarnings(
        .density.prior_transformation_inv_x(steps, transformation, transformation_arguments)
      ))
    }
  }
  values[is.finite(values) & values >= limits[1L] & values <= limits[2L]]
}

# The candidate support 'bounds' (raw values) of a structural route at which
# the displayed density is infinite: the batched route density at the bound
# (also infinite at the top of a point scale times a share singular at 1,
# whose ordinate is refused there) where the plot's transformation has a
# finite nonzero Jacobian there, and otherwise the density of the
# transformed route at the bound's image, the structural limit of its
# ordinate (.prior_density_route_transform_density()).
.prior_linear_density_singular_bounds <- function(route, bounds, transformation, transformation_arguments){

  if(length(bounds) == 0L){
    return(bounds)
  }
  density <- function(route, values){
    tryCatch(suppressWarnings(.prior_density_route_density(route, values)),
             error = function(e) rep(NA_real_, length(values)))
  }
  infinite <- density(route, bounds)
  infinite <- !is.na(infinite) & infinite == Inf
  if(is.null(transformation)){
    return(bounds[infinite])
  }
  regular <- .prior_linear_density_regular_jacobian(bounds, transformation, transformation_arguments)
  singular <- regular & infinite
  degenerate <- !regular
  if(any(degenerate) && is.character(transformation) && length(transformation) == 1L){
    transformed <- list(type = "transform", source = route, transformation = transformation,
                        arguments = transformation_arguments)
    images <- suppressWarnings(.density.prior_transformation_x(bounds[degenerate], transformation,
                                                               transformation_arguments))
    limit <- rep(NA_real_, length(images))
    limit[is.finite(images)] <- density(transformed, images[is.finite(images)])
    singular[degenerate] <- !is.na(limit) & limit == Inf
  }
  bounds[singular]
}

# Whether the Jacobian of the plot's transformation is finite and nonzero at
# the raw values.
.prior_linear_density_regular_jacobian <- function(values, transformation, transformation_arguments){

  jacobian <- tryCatch(suppressWarnings(do.call(
    .density.prior_transformation_functions(transformation)$jac,
    c(list(x = values), transformation_arguments)
  )), error = function(e) rep(NA_real_, length(values)))
  if(length(jacobian) == 1L) jacobian <- rep(jacobian, length(values))
  !is.na(jacobian) & is.finite(jacobian) & jacobian != 0
}

# Finite support bounds of the continuous density at which a plotted curve
# drops to zero (the edge of density.prior()): bounds of the structural route
# (or, for a curve interpolated from a numerical grid, the exact support hull of
# its provenance) within the range of the raw plotting values 'raw' (up to a
# relative 1e-9 of it, where the range of a numerical grid ends at the bound
# up to rounding), with a positive finite density as 'evaluate'
# returns it and exactly zero density 1e-6 of the range outside the bound. A
# bound at which the density is zero or unavailable, that lies outside the
# range, or inside another component's support (an interior jump to a positive
# density, drawn by the display values) is not an edge. 'interior' are the
# edge bounds strictly inside the range, which the plotted values must include;
# 'tolerance' matches a bound to the nearest plotted value. A mapped bound
# whose inverse image rounds just outside the source support has the route
# density 0; where the bound is the double nearest to the image of a regular
# end, the ordinate takes the one-sided limit inside the support there
# (.prior_density_ordinate_end_match()), and where its ordinate is refused
# because it lies within the rounding of that image on an open side, the
# plot draws the end's limit at it, so such a bound is an edge when that
# limit is positive, and 'snap' lists these bounds and their limits, the
# plotted values at them.
.prior_linear_density_edge_bounds <- function(route, dist, structural, raw, evaluate){

  none <- list(lower = numeric(), upper = numeric(), interior = numeric(), tolerance = 0,
               snap = list(bound = numeric(), y = numeric()))
  raw <- raw[is.finite(raw)]
  if(length(raw) < 2L){
    return(none)
  }
  limits <- range(raw)
  width <- diff(limits)
  if(!is.finite(width) || width <= 0){
    return(none)
  }

  candidates <- if(structural){
    bounds <- .prior_density_route_display_points(route)
    list(lower = bounds$lower, upper = bounds$upper)
  }else{
    hull <- .prior_linear_density_support_hull(attr(dist, "adaptive_evaluation", exact = TRUE))
    list(lower = hull[1L], upper = hull[2L])
  }
  tolerance <- 1e-9 * width
  density <- function(values){
    out <- tryCatch(suppressWarnings(evaluate(values)), error = function(e) NULL)
    if(length(out) == length(values)) out else rep(NA_real_, length(values))
  }
  # the one-sided limit inside the support at bounds where the route density
  # is 0: the continuous density of the route's ordinate, or, where the bound
  # lies within the rounding of a rounded end image on an open side (its
  # ordinate refused), the end's regular limit that the refusal keeps
  # (.prior_density_ordinate_side_refusal())
  limit <- function(bounds){
    vapply(bounds, function(bound){
      if(!structural){
        return(NA_real_)
      }
      tryCatch(suppressWarnings({
        ordinate <- .prior_density_route_ordinate(route, bound)
        height <- .prior_density_ordinate_height_value(ordinate)
        end_limit <- ordinate$provenance$end_limit
        if(is.na(height) && is.numeric(end_limit) && length(end_limit) == 1L) exp(end_limit) else height
      }), error = function(e) NA_real_)
    }, numeric(1))
  }
  edge <- function(bounds, side){
    bounds <- unique(bounds[is.finite(bounds) &
                              bounds >= limits[1L] - tolerance & bounds <= limits[2L] + tolerance])
    if(length(bounds) == 0L){
      return(list(bounds = numeric(), y = numeric(), snapped = logical()))
    }
    inside  <- density(bounds)
    outside <- density(bounds + side * 1e-6 * width)
    snapped <- !is.na(inside) & inside == 0
    if(any(snapped)){
      inside[snapped] <- limit(bounds[snapped])
    }
    keep <- is.finite(inside) & inside > 0 & !is.na(outside) & outside == 0
    list(bounds = bounds[keep], y = inside[keep], snapped = snapped[keep])
  }

  lower <- edge(candidates$lower, -1)
  upper <- edge(candidates$upper, 1)
  bounds  <- c(lower$bounds, upper$bounds)
  snapped <- c(lower$snapped, upper$snapped)
  list(lower = lower$bounds, upper = upper$bounds,
       interior = bounds[bounds > limits[1L] & bounds < limits[2L]],
       tolerance = tolerance,
       snap = list(bound = bounds[snapped], y = c(lower$y, upper$y)[snapped]))
}

# The plotted values 'y' at the raw values 'raw' with the one-sided limit
# inside the support (edges$snap, .prior_linear_density_edge_bounds()) at each
# bound whose own route density is 0.
.prior_linear_density_edge_limits <- function(raw, y, edges){

  snap <- edges$snap
  if(length(snap$bound) == 0L){
    return(y)
  }
  positions <- .prior_linear_density_edge_positions(raw, snap$bound, edges$tolerance)
  use <- which(!is.na(positions))
  use <- use[vapply(use, function(i) isTRUE(y[positions[i]] == 0), logical(1))]
  y[positions[use]] <- snap$y[use]
  y
}

# The position in 'raw' of the finite value nearest to each of 'values' within
# 'tolerance' (NA where there is none).
.prior_linear_density_edge_positions <- function(raw, values, tolerance){

  finite <- which(is.finite(raw))
  vapply(values, function(value){
    distance <- abs(raw[finite] - value)
    nearest  <- which.min(distance)
    if(length(nearest) == 1L && distance[nearest] <= tolerance) finite[nearest] else NA_integer_
  }, integer(1))
}

# The plotted raw values 'raw' with the plotted value of each edge bound of
# 'edges' (.prior_linear_density_edge_bounds()) repeated: the indices of the
# repeated vector, and the positions of the repeats drawn at density 0, each on
# the outer side of its bound (before the bound's own value where the raw
# values increase, after it where they decrease). NULL without an edge.
.prior_linear_density_edge_repeats <- function(raw, edges){

  finite <- which(is.finite(raw))
  if(length(finite) < 2L || length(c(edges$lower, edges$upper)) == 0L){
    return(NULL)
  }
  ascending <- raw[finite[length(finite)]] > raw[finite[1L]]
  locate <- function(values){
    positions <- .prior_linear_density_edge_positions(raw, values, edges$tolerance)
    unique(positions[!is.na(positions)])
  }
  lower  <- locate(edges$lower)
  upper  <- locate(edges$upper)
  before <- if(ascending) lower else upper
  after  <- setdiff(if(ascending) upper else lower, before)
  if(length(before) + length(after) == 0L){
    return(NULL)
  }
  copies <- rep(1L, length(raw))
  copies[c(before, after)] <- 2L
  first <- cumsum(c(1L, copies))[seq_along(raw)]
  list(index = rep(seq_along(raw), copies),
       zero  = c(first[before], first[after] + 1L))
}

# Plotting values 'points' (raw values and, for a range on the transformed
# scale, their plotted coordinates) with the raw values 'extra' added, in
# plotting order.
.prior_linear_density_add_display_values <- function(points, extra, transformation,
                                                     transformation_arguments,
                                                     transformed_x_range){

  if(is.null(points$den)){
    return(list(raw = sort(unique(c(points$raw, extra))), den = NULL))
  }
  den_extra <- suppressWarnings(.density.prior_transformation_x(
    extra, transformation, transformation_arguments
  ))
  keep <- is.finite(den_extra) &
    den_extra >= min(transformed_x_range) & den_extra <= max(transformed_x_range)
  den <- c(points$den, den_extra[keep])
  raw <- c(points$raw, extra[keep])
  ordered <- order(den)
  unique_den <- !duplicated(den[ordered])
  list(raw = raw[ordered][unique_den], den = den[ordered][unique_den])
}

# The plotted curve with the vertex of the parabola through each interior local
# maximum and its two neighbours added (in plotted coordinates), evaluated by
# 'evaluate' (raw values) and mapped by 'plotted'.
.prior_linear_density_refine_peaks <- function(curve, evaluate, plotted,
                                               transformation, transformation_arguments){

  x <- curve$x
  y <- curve$y
  n <- length(x)
  if(n < 3L){
    return(curve)
  }
  i <- seq(2L, n - 1L)
  # a value repeated at a support edge has no parabola
  peak <- i[is.finite(x[i - 1L]) & is.finite(x[i + 1L]) &
              is.finite(y[i - 1L]) & is.finite(y[i]) & is.finite(y[i + 1L]) &
              x[i] != x[i - 1L] & x[i] != x[i + 1L] &
              y[i] > y[i - 1L] & y[i] >= y[i + 1L]]
  if(length(peak) == 0L){
    return(curve)
  }
  x0 <- x[peak - 1L]
  x1 <- x[peak]
  x2 <- x[peak + 1L]
  y0 <- y[peak - 1L]
  y1 <- y[peak]
  y2 <- y[peak + 1L]
  numerator <- (x1 - x0)^2 * (y1 - y2) - (x1 - x2)^2 * (y1 - y0)
  denominator <- (x1 - x0) * (y1 - y2) - (x1 - x2) * (y1 - y0)
  vertex <- x1 - numerator / (2 * denominator)
  vertex <- unique(vertex[is.finite(vertex) & vertex > x0 & vertex < x2 & vertex != x1])
  if(length(vertex) == 0L){
    return(curve)
  }
  raw <- if(is.null(transformation)) vertex else suppressWarnings(
    .density.prior_transformation_inv_grid(vertex, transformation, transformation_arguments)
  )
  added <- plotted(raw, if(is.null(transformation)) NULL else vertex, evaluate(raw))
  x <- c(x, added$x)
  y <- c(y, added$y)
  ordered <- order(x)
  list(x = x[ordered], y = y[ordered])
}

.prior_linear_group_support_hull <- function(group, source_transforms = NULL){

  # Closed interval containing the support of one weighted prior group, or
  # NULL when that support is not known exactly from the prior definition.
  prior   <- group$prior
  weights <- group$weights
  transforms <- if(is.null(source_transforms)){
    rep(NA_character_, length(weights))
  }else{
    unname(source_transforms[names(weights)])
  }

  if(is.prior.none(prior)){
    return(c(0, 0))
  }
  if(is.prior.ordered(prior) || is.prior.weightfunction(prior) ||
     is_prior_phacking(prior) || is_prior_bias(prior)){
    return(NULL)
  }
  if(is.prior.spike_and_slab(prior) || is.prior.mixture(prior)){
    components <- if(is.prior.spike_and_slab(prior)){
      list(.get_spike_and_slab_variable(prior), prior("point", list(location = 0)))
    }else{
      probabilities <- .prior_density_ordinate_mixture_weights(prior)
      if(is.null(probabilities)) prior else prior[probabilities > 0]
    }
    hulls <- lapply(components, function(component){
      component_group <- group
      component_group$prior <- component
      .prior_linear_group_support_hull(component_group, source_transforms)
    })
    if(length(hulls) == 0L || any(vapply(hulls, is.null, logical(1)))){
      return(NULL)
    }
    return(range(unlist(hulls)))
  }
  if(is.prior.vector(prior) && !is.prior.treatment(prior) && !is.prior.independent(prior)){
    if(any(!is.na(transforms))){
      return(NULL)
    }
    if(identical(prior$distribution, "mpoint")){
      location <- prior$parameters[["location"]]
      if(!is.numeric(location) || length(location) != 1L || !is.finite(location)){
        return(NULL)
      }
      return(rep(sum(weights) * location, 2L))
    }
    if(prior$distribution %in% c("mnormal", "mt")){
      return(c(-Inf, Inf))
    }
    return(NULL)
  }
  if(!is.prior.simple(prior)){
    return(NULL)
  }

  bounds <- if(is.prior.point(prior)){
    rep(prior$parameters[["location"]], 2L)
  }else if(is.prior.discrete(prior)){
    range(.prior_simple_truncated_discrete(prior)$support)
  }else{
    c(prior$truncation[["lower"]], prior$truncation[["upper"]])
  }
  if(!is.numeric(bounds) || length(bounds) != 2L || anyNA(bounds)){
    return(NULL)
  }

  hull <- c(0, 0)
  for(i in seq_along(weights)){
    source_bounds <- bounds
    if(!is.na(transforms[i])){
      if(!identical(transforms[i], "log") || source_bounds[1L] < 0){
        return(NULL)
      }
      source_bounds <- c(
        if(source_bounds[1L] == 0) -Inf else log(source_bounds[1L]),
        log(source_bounds[2L])
      )
    }
    hull <- hull + range(weights[[i]] * source_bounds)
  }
  hull
}

.prior_linear_combination_support_hull <- function(prior_list, weights,
                                                   source_transforms = NULL){

  weights <- weights[is.finite(weights) & weights != 0]
  if(length(weights) == 0L){
    return(c(0, 0))
  }
  split <- tryCatch(
    .prior_linear_split_multiply_groups(prior_list, weights),
    error = function(e) NULL
  )
  if(is.null(split) || length(split$product_groups) > 0L){
    return(NULL)
  }
  additive <- split$additive_weights[split$additive_weights != 0]
  groups <- tryCatch(
    .prior_linear_weight_groups(prior_list, additive),
    error = function(e) NULL
  )
  if(is.null(groups)){
    return(NULL)
  }
  hull <- c(0, 0)
  for(group in groups){
    group_hull <- .prior_linear_group_support_hull(group, source_transforms)
    if(is.null(group_hull)){
      return(NULL)
    }
    hull <- hull + group_hull
  }
  hull
}

.prior_linear_context_support_hull <- function(context, weights,
                                               source_transforms = NULL){

  union_hull <- function(hulls){
    if(length(hulls) == 0L || any(vapply(hulls, is.null, logical(1)))){
      return(NULL)
    }
    range(unlist(hulls))
  }

  if(inherits(context, "prior_density_context")){
    standardized <- tryCatch(
      .prior_density_context_standardized_weights(context, weights, source_transforms),
      error = function(e) NULL
    )
    if(is.null(standardized)){
      return(NULL)
    }
    return(.prior_linear_combination_support_hull(
      context$prior_list,
      standardized,
      if(is.null(source_transforms)) NULL else source_transforms[names(standardized)]
    ))
  }
  if(inherits(context, "prior_density_model_mixture_context")){
    .model_probability_context_validate(context)
    models <- which(is.finite(context$model_log_weights))
    return(union_hull(lapply(models, function(model_i){
      .prior_linear_combination_support_hull(
        .prior_density_model_prior_list(context$prior_list, model_i),
        weights, source_transforms
      )
    })))
  }
  if(inherits(context, "prior_density_conditional_context")){
    .model_probability_context_validate(context)
    models <- which(is.finite(context$model_log_weights))
    return(union_hull(lapply(models, function(model_i){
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
        return(.prior_linear_context_support_hull(component_context, weights, source_transforms))
      }
      .prior_linear_combination_support_hull(prior_list, weights, source_transforms)
    })))
  }
  NULL
}

.prior_linear_density_support_hull <- function(adaptive){

  # Closed interval containing the support of a recorded prior density, from
  # the prior definitions and weights only; NULL when it is not known exactly.
  if(!is.list(adaptive) || !is.character(adaptive$kind) ||
     length(adaptive$kind) != 1L || !is.list(adaptive$arguments)){
    return(NULL)
  }
  arguments <- adaptive$arguments
  hull <- switch(
    adaptive$kind,
    "linear_combination" = .prior_linear_combination_support_hull(
      arguments$prior_list,
      arguments$weights,
      arguments$source_transforms
    ),
    "density_context" = .prior_linear_context_support_hull(
      arguments$context,
      arguments$weights,
      arguments$source_transforms
    ),
    "allocation_product" = .prior_allocation_product_hull(arguments),
    # the support of the transformed source, mapped below
    "output_transformation" = .prior_linear_density_support_hull(arguments$source),
    "density_context_rows" = {
      weights <- arguments$weights
      if(is.null(dim(weights))){
        .prior_linear_context_support_hull(
          arguments$context, weights, arguments$source_transforms
        )
      }else{
        hulls <- lapply(seq_len(nrow(weights)), function(row_i){
          .prior_linear_context_support_hull(
            arguments$context, weights[row_i, ], arguments$source_transforms
          )
        })
        if(length(hulls) == 0L || any(vapply(hulls, is.null, logical(1)))){
          NULL
        }else{
          range(unlist(hulls))
        }
      }
    },
    NULL
  )
  if(is.null(hull) || anyNA(hull)){
    return(NULL)
  }

  transformation <- arguments$output_transformation
  if(is.null(transformation)){
    return(hull)
  }
  if(!is.character(transformation) || length(transformation) != 1L ||
     !transformation %in% c("lin", "exp", "exp_lin", "tanh")){
    return(NULL)
  }
  transformation_arguments <- arguments$output_transformation_arguments
  if(transformation %in% c("lin", "exp_lin")){
    b <- transformation_arguments[["b"]]
    if(!is.null(b) && (!is.numeric(b) || length(b) != 1L || !is.finite(b) || b == 0)){
      return(NULL)
    }
  }
  if(identical(transformation, "exp_lin") && hull[1L] < 0){
    return(NULL)
  }
  mapped <- suppressWarnings(.density.prior_transformation_x(
    hull, transformation, transformation_arguments
  ))
  if(anyNA(mapped)){
    return(NULL)
  }
  range(mapped)
}

# Height from an exact or regular structural ordinate, or NULL. Quadrature
# ordinates must have converged; exact ordinates (including exact finite
# mixtures) are used directly, since grid refinement cannot converge across a
# density jump.
.prior_linear_density_exact_height <- function(ordinate){

  if(is.null(ordinate)){
    return(NULL)
  }
  continuous <- .prior_density_ordinate_continuous_behavior(ordinate)
  if(identical(continuous, "regular") &&
     .prior_density_ordinate_has_quadrature(ordinate$provenance)){
    integration <- .prior_density_ordinate_integration(ordinate$provenance)
    subject <- if(identical(integration$kind, "scale_mixture")){
      "Scale-mixture prior density"
    }else if(identical(integration$kind, "convolution")){
      "Convolution prior density"
    }else{
      "Conditional-normal prior density"
    }
    if(!isTRUE(integration$converged)){
      stop(subject, " was rejected by diagnostics: integration reported '",
           integration$message, "' with absolute error ", format(integration$absolute_error),
           ". Inspect the prior specification and increase 'n_samples' for marginal inference.",
           call. = FALSE)
    }
    if(is.na(ordinate$log_density)){
      stop(subject, " is unavailable: ", ordinate$reason, call. = FALSE)
    }
    height <- exp(ordinate$log_density)
    attr(height, "numerical_diagnostics") <- integration
    return(height)
  }
  if(isTRUE(ordinate$exact)){
    if(identical(continuous, "infinite")){
      return(Inf)
    }
    if(identical(continuous, "zero")){
      return(0)
    }
    if(identical(continuous, "regular") && !is.na(ordinate$log_density)){
      return(exp(ordinate$log_density))
    }
  }
  NULL
}

# Height of a finite mixture whose ordinate is not exact (a model or
# conditional mixture, or mixture and spike-and-slab terms of one linear
# combination). Components with an exact or regular ordinate contribute it
# directly; every other component gets its own adaptive grid, so no grid spans
# a density jump between components. The component grids are refined in
# lockstep and the documented criterion is applied to the mixture height with
# the weighted absolute changes of the components, sum_k w_k |dH_k| <=
# 1e-4 * H (purely relative), so changes cannot cancel between components
# and a component whose own density is about zero at the value does not block
# convergence. As for single grids, the criterion is a refinement-change
# criterion: grid-based heights of components with singular source densities
# remain approximate within it. Component grids start at the mixture grid's source
# spacing ('grid_spacing'), so they are never coarser than the grid they
# replace. NULL when the density is not such a mixture, is a row mixture, or
# carries an output transformation.
.prior_linear_density_component_height <- function(adaptive, value,
                                                   grid_spacing = NULL){

  if(!is.list(adaptive) || !is.list(adaptive$arguments) ||
     !is.null(adaptive$arguments$output_transformation)){
    return(NULL)
  }
  if(!is.numeric(grid_spacing) || length(grid_spacing) != 1L ||
     !is.finite(grid_spacing) || grid_spacing <= 0){
    grid_spacing <- NULL
  }
  arguments <- adaptive$arguments
  if(identical(adaptive$kind, "linear_combination")){
    if(!is.list(arguments$prior_list) || !is.numeric(arguments$weights) ||
       is.null(names(arguments$weights))){
      return(NULL)
    }
    terms <- .prior_linear_mixture_terms(
      prior_list        = arguments$prior_list,
      weights           = arguments$weights,
      source_transforms = arguments$source_transforms,
      value             = value,
      n_grid            = if(is.null(arguments$n_grid)) .prior_linear_density_default_grid() else arguments$n_grid,
      tail_prob         = if(is.null(arguments$tail_prob)) .prior_linear_density_tail_prob() else arguments$tail_prob,
      grid_spacing      = grid_spacing,
      top_level         = TRUE
    )
    return(.prior_linear_mixture_lockstep_height(terms, value))
  }
  if(!identical(adaptive$kind, "density_context")){
    return(NULL)
  }
  context <- arguments$context
  weights <- arguments$weights
  source_transforms <- arguments$source_transforms
  .model_probability_context_measure_check(context, weights)

  context_terms <- function(component_context, top_level){
    standardized <- tryCatch(
      .prior_density_context_standardized_weights(component_context, weights, source_transforms),
      error = function(e) NULL
    )
    if(is.null(standardized)){
      return(NULL)
    }
    .prior_linear_mixture_terms(
      prior_list        = component_context$prior_list,
      weights           = standardized,
      source_transforms = if(is.null(source_transforms)) NULL else source_transforms[names(standardized)],
      value             = value,
      n_grid            = component_context$n_grid,
      tail_prob         = component_context$tail_prob,
      grid_spacing      = grid_spacing,
      top_level         = top_level
    )
  }
  if(inherits(context, "prior_density_context")){
    return(.prior_linear_mixture_lockstep_height(context_terms(context, TRUE), value))
  }

  # with a single positive-weight component, that component is the density
  indices <- which(context$model_weights > 0)
  single <- length(indices) < 2L
  if(inherits(context, "prior_density_model_mixture_context")){
    components <- lapply(indices, function(model_i){
      .prior_linear_mixture_terms(
        .prior_density_model_prior_list(context$prior_list, model_i),
        weights, source_transforms, value,
        context$n_grid, context$tail_prob, grid_spacing, single
      )
    })
  }else if(inherits(context, "prior_density_conditional_context")){
    components <- lapply(context$prior_lists[indices], function(prior_list){
      if(!is.null(context$formula_scale) && length(context$formula_scale) > 0L){
        component_context <- .prior_density_context(
          prior_list, context$column_names, context$formula_scale,
          context$n_grid, context$tail_prob,
          formula_design = context$formula_design
        )
        component_context$grid_spacing <- context$grid_spacing
        return(context_terms(component_context, single))
      }
      .prior_linear_mixture_terms(
        prior_list, weights, source_transforms, value,
        context$n_grid, context$tail_prob, grid_spacing, single
      )
    })
  }else{
    return(NULL)
  }
  .prior_linear_mixture_lockstep_height(
    .prior_linear_weight_mixture_terms(components, context$model_weights[indices]),
    value
  )
}

# Mixture terms of one linear combination: a list of components, each with its
# mixture weight and either its exact/regular height ('exact', 'quadrature')
# or its own density for grid evaluation ('grid'). NULL for a top-level
# combination that is not a mixture (its own grid applies).
.prior_linear_mixture_terms <- function(prior_list, weights, source_transforms,
                                        value, n_grid, tail_prob, grid_spacing,
                                        top_level){

  weights <- weights[weights != 0]
  ordinate <- .prior_density_ordinate_linear_base(
    prior_list, weights, source_transforms, value, n_grid
  )
  exact <- .prior_linear_density_exact_height(ordinate)
  if(!is.null(exact)){
    quadrature <- .prior_density_ordinate_has_quadrature(ordinate$provenance)
    return(list(list(
      weight = 1,
      method = if(quadrature) "quadrature" else "exact",
      height = as.numeric(exact)
    )))
  }

  active <- .prior_linear_active_parameters(prior_list, weights)
  multipliers <- unlist(lapply(prior_list[active], function(prior){
    multiply_by <- attr(prior, "multiply_by", exact = TRUE)
    if(is.character(multiply_by) && length(multiply_by) == 1L) multiply_by else NULL
  }))
  plan <- .prior_density_route_mixture_expansion(prior_list, c(active, multipliers), n_grid)
  if(!is.null(plan)){
    components <- lapply(plan$prior_lists, function(component_priors){
      .prior_linear_mixture_terms(
        component_priors, weights, source_transforms, value,
        n_grid, tail_prob, grid_spacing, FALSE
      )
    })
    return(.prior_linear_weight_mixture_terms(components, plan$probabilities))
  }
  if(isTRUE(top_level)){
    return(NULL)
  }
  .prior_linear_density_check_grid(.prior_density_route_linear(
    prior_list, weights, source_transforms, n_grid
  ))

  # the mixture spacing may need more knots than this component's own grid
  # admits; the component then starts at its own spacing
  build <- function(spacing){
    .prior_linear_combination_density(
      prior_list        = prior_list,
      weights           = weights,
      n_grid            = n_grid,
      tail_prob         = tail_prob,
      source_transforms = source_transforms,
      grid_spacing      = spacing,
      .defer            = FALSE
    )
  }
  density <- tryCatch(build(grid_spacing), BayesTools_prior_grid_limit = function(e) NULL)
  if(is.null(density)){
    density <- build(NULL)
  }
  list(list(weight = 1, method = "grid", density = density))
}

.prior_linear_weight_mixture_terms <- function(components, weights){

  if(length(components) == 0L || any(vapply(components, is.null, logical(1)))){
    return(NULL)
  }
  weights <- weights / sum(weights)
  unlist(lapply(seq_along(components), function(i){
    lapply(components[[i]], function(term){
      term$weight <- term$weight * weights[[i]]
      term
    })
  }), recursive = FALSE)
}

.prior_linear_mixture_lockstep_height <- function(terms, value){

  if(is.null(terms) || length(terms) == 0L){
    return(NULL)
  }
  # grid components outside their support hull contribute exactly zero
  for(i in seq_along(terms)){
    if(!identical(terms[[i]]$method, "grid")){
      next
    }
    support <- .prior_linear_density_support_hull(
      attr(terms[[i]]$density, "adaptive_evaluation", exact = TRUE)
    )
    if(!is.null(support) && (value < support[1L] || value > support[2L])){
      terms[[i]] <- list(weight = terms[[i]]$weight, method = "exact", height = 0)
    }
  }

  weights <- vapply(terms, `[[`, numeric(1), "weight")
  grid <- vapply(terms, function(term) identical(term$method, "grid"), logical(1))
  fixed_heights <- vapply(terms[!grid], `[[`, numeric(1), "height")
  if(any(is.infinite(fixed_heights) & weights[!grid] > 0)){
    return(Inf)
  }
  fixed <- sum(weights[!grid] * fixed_heights)
  diagnostics <- function(grid_heights){
    heights <- numeric(length(terms))
    heights[!grid] <- fixed_heights
    heights[grid] <- grid_heights
    lapply(seq_along(terms), function(i){
      list(weight = unname(weights[i]), method = terms[[i]]$method,
           height = unname(heights[i]))
    })
  }
  if(!any(grid)){
    height <- fixed
    attr(height, "component_heights") <- diagnostics(numeric())
    return(height)
  }

  densities <- lapply(terms[grid], `[[`, "density")
  refinement <- .prior_linear_density_refine_grids(
    densities, weights[grid],
    evaluate = function(density) .prior_linear_density_grid_height(density, value),
    covers   = function(density) .prior_linear_density_covers(density, value),
    fixed    = fixed
  )
  if(!isTRUE(refinement$converged)){
    .prior_linear_density_stop_refinement(refinement, value)
  }
  height <- refinement$total
  attr(height, "adaptive_evaluation") <- list(
    components      = sum(grid),
    refinements     = refinement$refinements,
    absolute_change = refinement$absolute_change,
    error_bound     = refinement$error_bound,
    converged       = TRUE
  )
  attr(height, "component_heights") <- diagnostics(refinement$values)
  height
}
.prior_linear_density_height <- function(x, value){

  if(!inherits(x, "prior_linear_density")){
    stop("'x' must be a prior linear density object.", call. = FALSE)
  }

  ordinate <- NULL
  if(length(value) == 1L && is.finite(value)){
    ordinate <- .prior_density_ordinate_from_adaptive(
      attr(x, "adaptive_evaluation", exact = TRUE), value
    )
    exact <- .prior_linear_density_exact_height(ordinate)
    if(!is.null(exact)){
      return(exact)
    }
    # the component and grid heights read the grid and its resolution
    x <- .prior_linear_density_materialize(x)
    components <- .prior_linear_density_component_height(
      attr(x, "adaptive_evaluation", exact = TRUE), value,
      grid_spacing = attr(x, "grid_resolution", exact = TRUE)[["spacing"]]
    )
    if(!is.null(components)){
      return(components)
    }
    .prior_linear_density_check_grid(.prior_density_route_from_adaptive(
      attr(x, "adaptive_evaluation", exact = TRUE)
    ))
  }


  if(length(value) != 1L || !is.finite(value)){
    stop("Adaptive prior-density evaluation requires one finite ordinate.",
         call. = FALSE)
  }

  # A numerical grid without deterministic provenance (the prior measure it
  # approximates) has no error control and cannot be refined: it is used for
  # plots only. Without a continuous part the continuous height is zero.
  if(is.null(attr(x, "adaptive_evaluation", exact = TRUE))){
    if(is.null(x$density) || !isTRUE(x$density$mass > 0)){
      return(0)
    }
    .prior_linear_density_stop_no_provenance("height")
  }

  support <- .prior_linear_density_support_hull(
    attr(x, "adaptive_evaluation", exact = TRUE)
  )
  if(!is.null(support) && (value < support[1L] || value > support[2L])){
    return(0)
  }

  refinement <- .prior_linear_density_refine_grids(
    list(x), 1,
    evaluate = function(density) .prior_linear_density_grid_height(density, value),
    covers   = function(density) .prior_linear_density_covers(density, value)
  )
  if(!isTRUE(refinement$converged)){
    .prior_linear_density_stop_refinement(refinement, value)
  }
  height <- refinement$total
  refined <- refinement$densities[[1L]]
  attr(height, "adaptive_evaluation") <- c(
    attr(refined, "refinement_settings", exact = TRUE),
    list(
      refinements = refinement$refinements,
      absolute_change = refinement$absolute_change,
      error_bound = refinement$error_bound,
      numerical_range = .prior_linear_density_range(refined),
      converged = TRUE
    )
  )
  height
}

.prior_linear_density_stop_no_provenance <- function(quantity){

  stop(
    "The prior density has no deterministic provenance, so its ", quantity,
    " is unavailable: a numerical density grid without provenance is used ",
    "only for plotting. Construct the density with the BayesTools ",
    "prior-density builders.",
    call. = FALSE
  )
}

.prior_linear_density_point_mass <- function(x, value){

  if(!inherits(x, "prior_linear_density") || is.null(x$points) || nrow(x$points) == 0){
    return(0)
  }

  # Exact IEEE equality by design: point locations are not snapped or
  # coalesced to nearby grid / cut values.
  sum(x$points$p[x$points$x == value])
}
