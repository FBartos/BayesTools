# Prior densities of variance-allocation products.
#
# A random-effect SD allocated from a scale prior T is T times a multiplier M
# that is independent of T: the inclusion gates and the Dirichlet allocation
# weights w ~ Dirichlet(a) over all K components of the allocation
# (R/JAGS-deterministic-nodes-random.R). M is a finite mixture of
# * point multipliers: 0 (a gate of the chain off, or no active component of
#   a total), 1 (every component of a total active, or a gate-only chain);
# * mapped Beta shares sqrt(k S), S ~ Beta(a, b): an SD component,
#   sqrt(k w_i) with w_i ~ Beta(a_i, a_- - a_i) (k = K for a mean-variance
#   allocation, 1 otherwise), and a total with the partial active set A,
#   sqrt(sum_{j in A} w_j) ~ sqrt(Beta(a_A, a_-A));
# * mapped products of two independent shares sqrt(k S_1 S_2) of the two
#   levels of a nested allocation (after the exact reductions of
#   .prior_beta_product_reduce(); k the product of the levels' scales).
# The density of T M is the mixture of T's leaves (the components of a
# mixture or spike-and-slab scale prior) times these components: atoms for
# point products (a zero factor or multiplier), the scaled scale prior for a
# point multiplier, and the scale-product quadrature
# f(y) = int Beta(s; a, b) f_T(y / sqrt(k s)) / sqrt(k s) ds for a share
# (R/priors-linear-density-combinations.R, the 'sqrt' multiplier map), and
# f(y) = int h(u) f_T(y / sqrt(k e^u)) / sqrt(k e^u) du over the density h of
# u = log(S_1 S_2) for a product of two shares (the 'sqrt_exp' map,
# R/prior-density-beta-product.R). A
# variance is the square of the SD, applied to every continuous leaf by the
# 'exp_lin' transformation node and to the atoms directly. The measure is
# recorded as the 'allocation_product' kind of 'adaptive_evaluation', so
# ordinates, region probabilities and plotted densities evaluate one route
# (R/prior-density-route.R).

# A point multiplier at 'location' with probability 'weight'.
.prior_allocation_point <- function(location, weight){

  list(type = "point", location = location, weight = weight)
}

# The mapped share sqrt(scale * S), S ~ Beta(alpha, beta), with probability
# 'weight'.
.prior_allocation_share <- function(alpha, beta, scale, weight){

  list(type = "share", alpha = alpha, beta = beta, scale = scale, weight = weight)
}

# The mapped product of two independent shares sqrt(scale * S_1 * S_2),
# S_i ~ Beta(alpha[i], beta[i]) (a nested allocation; 'scale' is the product
# of the shares' scales), with probability 'weight'.
.prior_allocation_share_product <- function(alpha, beta, scale, weight){

  list(type = "share_product", alpha = alpha, beta = beta, scale = scale, weight = weight)
}

.prior_allocation_validate_multipliers <- function(multipliers){

  positive <- function(value, n){
    is.numeric(value) && length(value) == n && all(is.finite(value)) && all(value > 0)
  }
  valid <- is.list(multipliers) && length(multipliers) > 0L &&
    all(vapply(multipliers, function(m){
      is.list(m) && is.numeric(m$weight) && length(m$weight) == 1L &&
        is.finite(m$weight) && m$weight >= 0 &&
        ((identical(m$type, "point") && is.numeric(m$location) &&
            length(m$location) == 1L && is.finite(m$location) && m$location >= 0) ||
           (identical(m$type, "share") &&
              all(vapply(m[c("alpha", "beta", "scale")], function(value){
                is.numeric(value) && length(value) == 1L && is.finite(value) && value > 0
              }, logical(1)))) ||
           (identical(m$type, "share_product") && positive(m$alpha, 2L) &&
              positive(m$beta, 2L) && positive(m$scale, 1L)))
    }, logical(1)))
  if(!valid){
    stop("Allocation multipliers must be point or Beta-share components (one share or a product of two) with nonnegative weights.",
         call. = FALSE)
  }
  total <- sum(vapply(multipliers, `[[`, numeric(1), "weight"))
  if(abs(total - 1) > sqrt(.Machine$double.eps)){
    stop("Allocation multiplier probabilities must sum to one.", call. = FALSE)
  }
  lapply(multipliers, function(m){
    m$weight <- m$weight / total
    m
  })
}

# The leaves of a scalar scale prior: its positive-probability components
# (recursively for nested mixtures), each a point or a simple continuous
# prior; NULL when a leaf is neither.
.prior_allocation_source_leaves <- function(prior, weight = 1){

  if(is.prior.mixture(prior) || is.prior.spike_and_slab(prior)){
    probabilities <- .prior_density_ordinate_mixture_weights(prior)
    if(is.null(probabilities)){
      return(NULL)
    }
    leaves <- list()
    for(i in which(probabilities > 0)){
      component <- prior[[i]]
      attr(component, "prior_weights") <- NULL
      component_leaves <- .prior_allocation_source_leaves(component, weight * probabilities[[i]])
      if(is.null(component_leaves)){
        return(NULL)
      }
      leaves <- c(leaves, component_leaves)
    }
    return(leaves)
  }
  if(is.prior(prior) && is.prior.point(prior)){
    location <- prior$parameters[["location"]]
    if(!is.numeric(location) || length(location) != 1L || !is.finite(location)){
      return(NULL)
    }
    return(list(list(weight = weight, prior = prior, point = location)))
  }
  if(!.prior_density_simple_continuous(prior)){
    return(NULL)
  }
  list(list(weight = weight, prior = prior, point = NULL))
}

# The location of the atom of the product T_l * m of one leaf and one
# multiplier (before the output transformation), or NULL when the product has
# none: a point leaf times a point multiplier, a point leaf at zero times a
# share, or a continuous leaf times the point multiplier zero.
.prior_allocation_leaf_atom <- function(leaf, multiplier){

  if(!is.null(leaf$point)){
    if(identical(multiplier$type, "point") || leaf$point == 0){
      return(leaf$point * if(identical(multiplier$type, "point")) multiplier$location else 0)
    }
    return(NULL)
  }
  if(identical(multiplier$type, "point") && multiplier$location == 0){
    return(0)
  }

  NULL
}

# The map t sqrt(k S) = exp(a + b log(S)) of a point scale t times a share
# (or a product of two) with scale k, composed with the output transformation
# (the 'exp_lin' arguments, the square of a variance), and the upper end of
# its support computed in double arithmetic from the physical quantities:
# the SD end t sqrt(k), the variance end t (t k), and on another output scale
# e^a_o (t sqrt(k))^b_o. Squaring t first loses bits: t = 1.1 2^-537 squares
# to the smallest subnormal, and with k = 2^1000 the variance end became
# 5.29e-23 instead of 6.41e-23, so a uniform share's density was 21% off and
# values above it were certified zero. t k is normal wherever k and the end
# are (it lies between them), and t (t k) keeps an exact end exact (k for
# t = 1, where the square of sqrt(2) is one unit above 2). 'top_rounding'
# bounds the distance of the double 'top' from the exact end, the margin of
# the end (.prior_density_critical_position()): the SD end takes a correctly
# rounded square root and product, the variance end two correctly rounded
# products, both within eps (1 + eps / 4) |top| of the end; 4 eps |top| covers
# them. Another output map adds a library power, which multiplies the SD
# end's rounding by |b_o| and adds a unit, and exp(a_o) and a product:
# (|b_o| + 4) eps |top|. Where any of these intermediates or the end is
# subnormal, zero or not finite, the end is not represented to that rounding,
# and the leaf is refused with a numerical condition. 'top_form' is the exact
# form of the end, t sqrt(k) mapped by the output (.prior_exact_form()), which
# certifies it where error-free arithmetic reaches it
# (.prior_beta_product_power()).
.prior_allocation_point_map <- function(point, scale, output){

  t <- abs(point)
  map <- list(a = log(t) + log(scale) / 2, b = 1 / 2)
  root <- sqrt(scale)
  top <- t * root
  steps <- c(root, top)
  rounding <- 4 * .Machine$double.eps
  if(!is.null(output)){
    map <- list(a = output$a + output$b * map$a, b = output$b * map$b)
    if(output$a == 0 && output$b == 2){
      product <- t * scale
      top <- t * product
      steps <- c(product, top)
    }else{
      factor <- exp(output$a)
      power <- top^output$b
      top <- factor * power
      steps <- c(steps, factor, power, top)
      rounding <- (abs(output$b) + 4) * .Machine$double.eps
    }
  }
  if(!all(.prior_density_full_precision(steps))){
    .prior_numerical_signal("support end", "allocation product", "full precision", 1L, paste0(
      "The upper end of the support of a point scale times shares (t sqrt(k), or t (t k) for the variance, ",
      "in double arithmetic) or an intermediate of it is subnormal, zero or not finite"
    ), error = TRUE)
  }
  form <- .prior_exact_form(0, c(t, scale), c(2L, 1L))
  if(!is.null(output)){
    form <- .prior_exact_form_transform(form, "exp_lin", output)
  }
  list(a = map$a, b = map$b, top = top, top_rounding = rounding * top, top_form = form)
}

# The ends of the supports of the leaves of point scales times shares at which
# the density is infinite (a share singular at 1), on the output scale, sorted
# (empty without such a leaf): the 'top' of the leaf of one share or of a
# product of two (.prior_beta_product_power()), the double end computed from
# the physical quantities, of a leaf whose density is infinite at its end
# (.prior_beta_product_power_end_behavior()).
.prior_allocation_singular_ends <- function(arguments, n_grid){

  leaves <- .prior_allocation_source_leaves(arguments$source_prior)
  output <- arguments$output_transformation_arguments
  ends <- numeric()
  for(multiplier in arguments$multipliers){
    if(multiplier$weight <= 0 || !multiplier$type %in% c("share", "share_product")){
      next
    }
    for(leaf in leaves){
      if(is.null(leaf$point) || leaf$point <= 0 || leaf$weight <= 0){
        next
      }
      route <- .prior_allocation_leaf_route(leaf, multiplier, n_grid, output)
      if(identical(.prior_beta_product_power_end_behavior(route$spec), "infinite")){
        ends <- c(ends, route$spec$top)
      }
    }
  }
  sort(unique(ends))
}

# The locations of the atoms of the product T M (the 'allocation_product' atoms
# of .prior_allocation_product_density()), without building the density: sorted
# and unique, the square of each for a variance. NULL when the scale prior has a
# leaf without a structural density.
.prior_allocation_product_atoms <- function(source_prior, multipliers,
                                            square = FALSE){

  multipliers <- .prior_allocation_validate_multipliers(multipliers)
  leaves <- .prior_allocation_source_leaves(source_prior)
  if(is.null(leaves)){
    return(NULL)
  }
  locations <- numeric()
  for(multiplier in multipliers){
    for(leaf in leaves){
      if(multiplier$weight * leaf$weight <= 0){
        next
      }
      location <- .prior_allocation_leaf_atom(leaf, multiplier)
      if(!is.null(location)){
        locations <- c(locations, if(isTRUE(square)) location^2 else location)
      }
    }
  }

  sort(unique(locations))
}

# The (continuous or atomic) route of one leaf T_l * m of the product and its
# source-scale support hull. 'output' is NULL or the 'exp_lin' arguments of
# the output transformation (the square of a variance), composed into a
# point-factor share's own 'exp_lin' map and otherwise applied as a
# transformation node of the continuous leaf.
.prior_allocation_leaf_route <- function(leaf, multiplier, n_grid, output){

  atom <- function(location){
    if(!is.null(output)){
      location <- .density.prior_transformation_checked_x(location, "exp_lin", output)
    }
    .prior_density_route_atom(
      locations   = location,
      probability = 1,
      provenance  = list(kind = "scalar_affine", offset = location, scale = 0)
    )
  }
  transformed <- function(route, hull){
    if(is.null(output)){
      return(route)
    }
    .prior_density_route_transform(route, "exp_lin", output, function() hull)
  }

  location <- .prior_allocation_leaf_atom(leaf, multiplier)
  if(!is.null(location)){
    return(atom(location))
  }
  if(identical(multiplier$type, "share_product")){
    return(.prior_allocation_product_leaf_route(leaf, multiplier, n_grid, output, transformed))
  }
  if(!is.null(leaf$point)){
    # c sqrt(k S) = exp(log(c) + log(k) / 2 + log(S) / 2), composed with the
    # output (.prior_allocation_point_map()): the 'beta_product_power' leaf of
    # the share's law (.prior_beta_share_law()), whose density at y is that of
    # log(S) at log(y / top) / b, with the stable complement of S next to its
    # end, as for a product of two shares
    return(.prior_allocation_point_power_route(.prior_beta_share_law(multiplier$alpha, multiplier$beta),
                                               leaf$point, multiplier$scale, output, n_grid))
  }

  if(identical(multiplier$type, "point")){
    weights <- c(source = multiplier$location)
    route <- .prior_density_route_linear(list(source = leaf$prior), weights, NULL, n_grid)
    if(identical(route$type, "scalar")){
      # its bounds q m are images of the scale prior's truncation bounds, where
      # the complete law can jump (.prior_density_route_corners())
      route$bound_images <- TRUE
    }
    return(transformed(route, .prior_linear_combination_support_hull(list(source = leaf$prior), weights)))
  }

  spec <- .prior_scale_product_spec(
    offset     = 0,
    scale      = 1,
    factor     = leaf$prior,
    multiplier = prior("beta", list(alpha = multiplier$alpha, beta = multiplier$beta)),
    sources    = list(additive = character(), multiplied = "scale", multiplier = "share"),
    map        = list(type = "sqrt", scale = multiplier$scale)
  )
  transformed(
    list(type = "scale_product", spec = spec, n_grid = n_grid),
    .prior_scale_product_hull(spec)
  )
}

# The route of one leaf times the product of two shares sqrt(k S_1 S_2): a
# positive point t is exp(a + b log(P)) of P = S_1 S_2 with a = log(t) +
# log(k) / 2 and b = 1 / 2 (the logarithms are added as for one share),
# composed with the output, the 'beta_product_power' leaf, whose density is
# the kernel of log(P) at the mapped value (.prior_beta_product_power()); a
# continuous leaf is the scale product over the law of log(P)
# (.prior_beta_product_law(), the 'sqrt_exp' map with scale k), with the
# output as a transformation node. 'transformed' is the caller's node builder.
.prior_allocation_product_leaf_route <- function(leaf, multiplier, n_grid, output, transformed){

  law <- .prior_beta_product_law(multiplier$alpha, multiplier$beta)
  if(!is.null(leaf$point)){
    return(.prior_allocation_point_power_route(law, leaf$point, multiplier$scale, output, n_grid))
  }
  spec <- .prior_scale_product_spec(
    offset     = 0,
    scale      = 1,
    factor     = leaf$prior,
    multiplier = law,
    sources    = list(additive = character(), multiplied = "scale", multiplier = "shares"),
    map        = list(type = "sqrt_exp", scale = multiplier$scale)
  )
  transformed(
    list(type = "scale_product", spec = spec, n_grid = n_grid),
    .prior_scale_product_hull(spec)
  )
}

# The 'beta_product_power' route of a positive point scale t times one share
# or a product of two with scale k ('law'), on the output scale.
.prior_allocation_point_power_route <- function(law, point, scale, output, n_grid){

  map <- .prior_allocation_point_map(point, scale, output)
  list(type = "beta_product_power",
       spec = .prior_beta_product_power(law, map$a, map$b, map$top, map$top_rounding, map$top_form),
       n_grid = n_grid)
}

# Route of a recorded allocation product (the mixture over the scale prior's
# leaves and the multiplier components); an 'unknown' route when a leaf of
# the scale prior has no structural density.
.prior_density_route_allocation_product <- function(arguments){

  leaves <- .prior_allocation_source_leaves(arguments$source_prior)
  if(is.null(leaves)){
    return(.prior_density_route_unknown(
      reason     = "The scale prior of the allocation has no structural density route.",
      provenance = list(kind = "unsupported_provenance")
    ))
  }
  n_grid <- if(is.null(arguments$n_grid)) .prior_linear_density_default_grid() else arguments$n_grid
  output <- arguments$output_transformation_arguments
  components <- list()
  weights <- numeric()
  for(multiplier in arguments$multipliers){
    for(leaf in leaves){
      weight <- multiplier$weight * leaf$weight
      if(weight <= 0){
        next
      }
      components[[length(components) + 1L]] <- .prior_allocation_leaf_route(
        leaf, multiplier, n_grid, output
      )
      weights <- c(weights, weight)
    }
  }
  .prior_density_route_mixture(
    components       = components,
    weights          = weights,
    provenance_extra = list(context = "allocation_product")
  )
}

# Closed interval containing the support of T M on the SD scale.
.prior_allocation_product_hull <- function(arguments){

  leaves <- .prior_allocation_source_leaves(arguments$source_prior)
  if(is.null(leaves)){
    return(NULL)
  }
  hulls <- list()
  for(multiplier in arguments$multipliers){
    if(multiplier$weight <= 0){
      next
    }
    range_m <- if(identical(multiplier$type, "point")){
      rep(multiplier$location, 2L)
    }else{
      c(0, sqrt(multiplier$scale))
    }
    for(leaf in leaves){
      range_t <- if(is.null(leaf$point)){
        unlist(leaf$prior$truncation[c("lower", "upper")], use.names = FALSE)
      }else{
        rep(leaf$point, 2L)
      }
      products <- as.vector(outer(range_t, range_m, function(a, b){
        ifelse(a == 0 | b == 0, 0, a * b)
      }))
      hulls[[length(hulls) + 1L]] <- range(products)
    }
  }
  if(length(hulls) == 0L){
    return(NULL)
  }
  range(unlist(hulls))
}

# Numerical range of the continuous part of T M on the SD scale: the leaves'
# tail quantiles times the multipliers' ranges.
.prior_allocation_product_range <- function(arguments, tail_prob){

  leaves <- .prior_allocation_source_leaves(arguments$source_prior)
  lower <- Inf
  upper <- -Inf
  for(multiplier in arguments$multipliers){
    if(multiplier$weight <= 0){
      next
    }
    range_m <- if(identical(multiplier$type, "point")){
      rep(multiplier$location, 2L)
    }else{
      c(0, sqrt(multiplier$scale))
    }
    for(leaf in leaves){
      if(is.null(leaf$point)){
        range_t <- suppressWarnings(as.numeric(quant(leaf$prior, c(tail_prob / 2, 1 - tail_prob / 2))))
      }else if(multiplier$type %in% c("share", "share_product") && leaf$point > 0){
        range_t <- rep(leaf$point, 2L)
      }else{
        next
      }
      products <- as.vector(outer(range_t, range_m, `*`))
      lower <- min(lower, products)
      upper <- max(upper, products)
    }
  }
  c(lower, upper)
}

# The stored grid of the continuous part of an allocation product: the
# equally spaced values 'x' and their route densities 'y' (finite) on the
# spacing 'dx' of the display grid, with 'certified' (per value, from the
# route density's certificates, .prior_density_route_certified()). The values
# are those of the earlier display grid, which resampled the knots onto
# seq(min(x), max(x), by = dx) (the plotted range is the range of the stored
# values, so plots keep it), and each holds the route density there, the
# batched quadrature that plotted curves evaluate (the ordinate itself where
# its integrand is singular), without the rescaling by the grid's rectangle
# sum that made the heights of a density infinite at zero 0.12 to 0.86 of the
# exact ones. 'certified' marks the values that meet the acceptance criterion
# of the exact ordinate (a relative error estimate of at most 1e-4); the
# others are display estimates. A value at which the density is infinite, or
# whose ordinate is refused without a display estimate, is left out, as the
# plotted curve leaves it out; a refused ordinate with a display estimate
# stores that estimate, the plotted value, which is not certified.
.prior_allocation_stored_grid <- function(route, x, y, certified, dx){

  x_min <- min(x)
  x_max <- max(x)
  if(!is.finite(dx) || dx <= 0 || x_min == x_max){
    first <- which.min(x)
    return(list(x = x_min, y = y[first], certified = certified[first]))
  }
  grid <- seq(x_min, x_max, by = dx)
  if(length(grid) < 2L){
    grid <- seq(x_min, x_max, length.out = 2L)
  }
  known <- match(grid, x)
  values <- y[known]
  marks <- certified[known]
  missing_values <- is.na(known)
  if(any(missing_values)){
    evaluated <- .prior_density_route_density(route, grid[missing_values], certify = TRUE)
    values[missing_values] <- as.numeric(evaluated)
    marks[missing_values] <- attr(evaluated, "certified")
  }
  kept <- is.finite(values)
  list(x = grid[kept], y = values[kept], certified = marks[kept])
}

# The prior density of T M ('prior_linear_density' with the atoms of the point
# products and the route density of the continuous part on at most 256 values
# of its numerical range, .prior_allocation_stored_grid(): y * mass are the
# densities of the route at the stored x, without rescaling, and 'certified'
# marks those that meet the acceptance criterion of the exact ordinate, while
# ordinates, heights and probabilities read the route itself). 'multipliers'
# are point and share components (.prior_allocation_point(), .prior_allocation_share()) with
# probabilities summing to one. NULL when the scale prior has a leaf without
# a structural density.
.prior_allocation_product_density <- function(source_prior, multipliers,
                                              n_grid = .prior_linear_density_default_grid(),
                                              tail_prob = .prior_linear_density_tail_prob(),
                                              square = FALSE){

  multipliers <- .prior_allocation_validate_multipliers(multipliers)
  multipliers <- multipliers[vapply(multipliers, `[[`, numeric(1), "weight") > 0]
  arguments <- list(
    source_prior                    = source_prior,
    multipliers                     = multipliers,
    n_grid                          = n_grid,
    tail_prob                       = tail_prob,
    output_transformation           = if(isTRUE(square)) "exp_lin",
    output_transformation_arguments = if(isTRUE(square)) list(a = 0, b = 2)
  )
  route <- .prior_density_route_allocation_product(arguments)
  if(identical(route$type, "unknown")){
    return(NULL)
  }

  atoms <- Filter(function(i) identical(route$components[[i]]$type, "atom"),
                  seq_along(route$components))
  points <- data.frame(
    x = vapply(route$components[atoms], `[[`, numeric(1), "locations"),
    p = route$weights[atoms]
  )
  continuous_mass <- max(0, 1 - sum(points$p))
  size <- min(max(16L, n_grid), 256L)
  density <- NULL
  if(continuous_mass > 0){
    limits <- .prior_allocation_product_range(arguments, tail_prob)
    if(isTRUE(square)){
      limits <- limits^2
    }
    if(!all(is.finite(limits)) || limits[1L] >= limits[2L]){
      stop("The allocation product prior density has no finite numerical range.",
           call. = FALSE)
    }
    x <- seq(limits[1L], limits[2L], length.out = size)
    dx <- x[2L] - x[1L]
    # The range of a point scale t times shares ends at the rounded t sqrt(k)
    # (squared for a variance: (sqrt(3))^2 is one unit in the last place
    # below 3), not at the leaf's own end. At or short of an end where the
    # density is infinite, the last knot took the density next to it (about
    # 1e13), which then dominated the earlier rectangle-sum rescaling of the
    # grid (the stored heights fell to 1e-8 to 1e-12 of the density). The last
    # knot is the largest such end, whose infinite density leaves it out of
    # the grid; past the end the density is 0 and the range is kept. An
    # interior knot at or up to 16 units of eps below the singular end of
    # another leaf (a mixture of point scales: the grid of 0.6 and 1 times
    # sqrt(3 S), S ~ Beta(1, 0.3), hits 0.6 sqrt(3)) is that end, and leaves
    # the grid as well (above an end, that leaf adds 0).
    ends <- .prior_allocation_singular_ends(arguments, n_grid)
    if(length(ends) > 0L && x[size] <= max(ends)){
      x[size] <- max(ends)
    }
    for(end in ends){
      x[x <= end & end - x <= 16 * .Machine$double.eps * end] <- end
    }
    y <- .prior_density_route_density(route, x, certify = TRUE)
    certified <- attr(y, "certified")
    y <- as.numeric(y)
    y[x %in% ends] <- Inf
    if(!is.finite(y[1L])){
      # an infinite density at the lower bound (e.g. a variance at zero):
      # the grid starts just above it, so the plotted range keeps the bound
      x[1L] <- x[1L] + dx * 1e-3
      first <- .prior_density_route_density(route, x[1L], certify = TRUE)
      y[1L] <- as.numeric(first)
      certified[1L] <- attr(first, "certified")
    }
    # the knots whose values the plotted curve drops (an infinite density, or
    # a refused ordinate without a display estimate) leave the grid
    finite <- is.finite(y)
    product_kernel <- any(vapply(multipliers, function(multiplier){
      identical(multiplier$type, "share_product")
    }, logical(1)))
    if(product_kernel && sum(finite) < size / 2 || !any(finite)){
      # a curve of a few knots (e.g. per-value ordinates whose quadratures
      # exceed a small evaluation budget) is not a display of the density
      # (laws of two shares; one-share displays keep their earlier result),
      # and a grid without any value is none (the variance of T sqrt(S),
      # T, S ~ Beta(1, 0.2), at n_grid = 64): a classed error
      # (BayesTools_numerical_unavailable) instead of a failure of the grid
      .prior_numerical_signal(
        operation = "density", family = "allocation product", requested_scale = "display grid",
        indices = which(!finite), error = TRUE,
        reason = paste0(
          "It was resolved at only ", sum(finite), " of its ", size,
          " display values with the evaluation budget n_grid = ", n_grid, ". Increase 'n_grid'"
        )
      )
    }
    density <- .prior_allocation_stored_grid(route, x[finite], y[finite], certified[finite], dx)
    density$y <- density$y / continuous_mass
    density$mass <- continuous_mass
  }
  out <- list(
    density = density,
    points  = .prior_linear_density_aggregate_points(points),
    n_grid  = size
  )
  class(out) <- c("prior_linear_density", "prior_density")
  out <- .prior_linear_density_normalize(out)
  attr(out, "adaptive_evaluation") <- list(
    kind      = "allocation_product",
    arguments = arguments
  )
  attr(out, "numerical_diagnostics") <- list(
    n_grid              = n_grid,
    display_grid        = size,
    tail_probability    = tail_prob,
    adaptive_evaluation = TRUE
  )
  out
}
