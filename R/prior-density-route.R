# Structural routes of prior densities.
#
# A route is the value-independent structure of a deterministic prior density
# (a linear combination of prior terms, optionally standardized by a density
# context, mixed over models, conditional components or design rows, and
# mapped by a named monotone output transformation). The prior-density
# ordinate (R/prior-density-ordinate.R) and the prior region probabilities
# (R/prior-density-region.R) evaluate the same route, so a combination is
# classified in one place. Routes are built from the prior definitions only
# (no numerical evaluation) and are transient: they are never stored on a
# density or in a provenance record.
#
# Leaves:
# * "atom": point masses (locations, probabilities);
# * "scalar": one scalar prior term (possibly a finite mixture) times a weight,
#   plus a deterministic offset, optionally through a log source;
# * "normal": a sum of normal terms (normal, mnormal, log-lognormal) and
#   points;
# * "conditional_normal": a Gaussian convolution or a conditional-normal
#   scale mixture, including the pure scale mixture of a product without an
#   additive normal term (R/priors-linear-density-combinations.R);
# * "truncated_normal_convolution": a Gaussian convolution whose other term
#   is a truncated normal, in closed form (R/prior-density-truncated-normal.R);
# * "scale_product": the product of a non-normal scalar term and a scalar
#   multiplier (ordered levels with a non-normal total, 'multiply_by'
#   products of non-normal terms);
# * "convolution": the sum of two non-normal simple continuous scalar terms
#   (Cauchy terms first sum to one Cauchy term);
# * "log_scale_product": log(X) + G, one log-source term X and a Gaussian part
#   G, the log image of the scale product X exp(G)
#   (.prior_density_route_log_source_product());
# * "unknown": a combination without a structural route.
# Internal nodes:
# * "mixture": a finite mixture of routes (mixture and spike-and-slab terms,
#   model and conditional mixtures, design rows);
# * "transform": a named monotone output transformation of a route.
# Terms are rewritten before routing: ordered-prior levels as their total and
# share (.prior_density_route_ordered_terms()), and a linear combination of a
# multivariate t vector prior as its univariate t term
# (.prior_density_route_vector_t_terms(), recorded as 'multivariate_t').

# Mixture and spike-and-slab terms are expanded into their component
# combinations only while the number of resulting leaves is at most the number
# of initial quadrature rules the evaluation budget admits (the smallest rule
# has 15 evaluations), which bounds the combinatorial expansion before any
# numerical evaluation.
.prior_density_route_leaf_cap <- function(n_grid){

  floor(n_grid / 15)
}

# The prior list of model 'model_i' of a model-mixture prior list; a model
# without a term has the point prior at zero.
.prior_density_model_prior_list <- function(prior_list, model_i){

  model_prior_list <- lapply(prior_list, function(parameter_priors){
    if(is.prior(parameter_priors)) parameter_priors else parameter_priors[[model_i]]
  })
  names(model_prior_list) <- names(prior_list)
  for(parameter in names(model_prior_list)){
    if(is.null(model_prior_list[[parameter]])){
      model_prior_list[[parameter]] <- prior("point", list(location = 0))
    }
  }
  model_prior_list
}

# Bitwise-distinct rows of a weight matrix: the first row index and the count
# of each distinct row.
.prior_density_distinct_rows <- function(weights){

  row_keys <- apply(weights, 1L, function(row){
    paste(sprintf("%a", row), collapse = "\r")
  })
  unique_keys <- unique(row_keys)
  list(
    indices = match(unique_keys, row_keys),
    counts  = tabulate(match(row_keys, unique_keys), nbins = length(unique_keys)),
    n       = length(unique_keys)
  )
}

.prior_density_route_atom <- function(locations, probability, provenance){
  list(type = "atom", locations = locations, probability = probability,
       provenance = provenance)
}

# 'recipe' (prior list, weights, source transformations, grid size) builds
# the combination's numerical grid, the only grid use (plotted densities, and
# grid heights and probabilities of combinations of simple terms).
.prior_density_route_unknown <- function(reason, provenance, recipe = NULL){
  list(type = "unknown", reason = reason, provenance = provenance, recipe = recipe)
}

.prior_density_route_recipe <- function(prior_list, weights, source_transforms, n_grid){
  list(prior_list = prior_list, weights = weights,
       source_transforms = source_transforms, n_grid = n_grid)
}

# Declared scalar independent summands certify a numerical additive grid's
# atom freedom and exact support, while its point ordinate remains unknown.
.prior_density_route_additive_measure <- function(recipe){

  weights <- recipe$weights
  if(length(weights) == 0L || any(!is.finite(weights)) || any(weights == 0) ||
     (!is.null(recipe$source_transforms) && any(!is.na(recipe$source_transforms)))) return(NULL)
  columns <- unlist(lapply(names(recipe$prior_list), function(parameter){
    prior <- recipe$prior_list[[parameter]]
    if(is.null(prior)) return(character())
    if(!is.prior(prior)) stop("All entries of 'prior_list' must be prior objects.", call. = FALSE)
    .prior_linear_prior_columns(parameter, prior)
  }), use.names = FALSE)
  if(length(setdiff(names(weights), columns))) return(NULL)
  groups <- .prior_linear_weight_groups(recipe$prior_list, weights)
  continuous <- vapply(groups, function(group){
    length(group$weights) == 1L && length(group$columns) == 1L &&
      .prior_density_simple_continuous(group$prior)
  }, logical(1))
  points <- vapply(groups, function(group){
    prior <- group$prior
    location <- prior$parameters[["location"]]
    length(group$weights) == 1L && length(group$columns) == 1L &&
      is.prior.point(prior) && !is.prior.vector(prior) &&
      !.is_prior_expression(prior) && is.null(attr(prior, "multiply_by", exact = TRUE)) &&
      is.numeric(location) && length(location) == 1L && is.finite(location)
  }, logical(1))
  if(!any(continuous) || !all(continuous | points)) return(NULL)
  support <- .posterior_support_from_prior_list_weights(recipe$prior_list, weights,
    source = "formula_contribution")
  if(is.null(support) || !isTRUE(support$exact)) return(NULL)
  list(type = "atom_free", support = support)
}

.prior_density_route_mixture <- function(components, weights,
                                         provenance_extra = list()){
  list(type = "mixture", components = components, weights = weights,
       provenance_extra = provenance_extra)
}

# Number of positive-probability leaves of a (possibly nested) mixture or
# spike-and-slab prior; NULL when its weights are not exact numeric values.
.prior_density_route_prior_leaves <- function(prior){

  if(!is.prior.mixture(prior) && !is.prior.spike_and_slab(prior)){
    return(1)
  }
  probabilities <- .prior_density_ordinate_mixture_weights(prior)
  if(is.null(probabilities)){
    return(NULL)
  }
  count <- 0
  for(i in which(probabilities > 0)){
    leaves <- .prior_density_route_prior_leaves(prior[[i]])
    if(is.null(leaves)){
      return(NULL)
    }
    count <- count + leaves
  }
  count
}

# The mixture and spike-and-slab priors among 'parameters' and the number of
# leaves their expansion would have (the product of their leaf counts); NULL
# without an expandable mixture or when a mixture has no resolved leaves.
.prior_density_route_expansion_leaves <- function(prior_list, parameters){

  parameters <- unique(parameters[parameters %in% names(prior_list)])
  mixtures <- parameters[vapply(prior_list[parameters], function(prior){
    is.prior.mixture(prior) || is.prior.spike_and_slab(prior)
  }, logical(1))]
  if(length(mixtures) == 0L){
    return(NULL)
  }
  leaves <- lapply(prior_list[mixtures], .prior_density_route_prior_leaves)
  if(any(vapply(leaves, is.null, logical(1)))){
    return(NULL)
  }

  list(mixtures = mixtures, count = prod(unlist(leaves)))
}

# Whether the expansion of the mixtures among 'parameters' exceeds the leaf cap.
.prior_density_route_expansion_capped <- function(prior_list, parameters, n_grid){

  leaves <- .prior_density_route_expansion_leaves(prior_list, parameters)
  !is.null(leaves) && leaves$count > .prior_density_route_leaf_cap(n_grid)
}

# Expansion of the first mixture or spike-and-slab prior among 'parameters'
# into its positive-probability components (each a prior list with that
# component in place of the mixture); the other mixtures are expanded when the
# components are routed in turn. NULL when there is no expandable mixture or
# the expansion exceeds the leaf cap.
.prior_density_route_mixture_expansion <- function(prior_list, parameters, n_grid){

  leaves <- .prior_density_route_expansion_leaves(prior_list, parameters)
  if(is.null(leaves) || leaves$count > .prior_density_route_leaf_cap(n_grid)){
    return(NULL)
  }

  mixtures <- leaves$mixtures
  parameter <- mixtures[[1L]]
  parent <- prior_list[[parameter]]
  probabilities <- .prior_density_ordinate_mixture_weights(parent)
  indices <- which(probabilities > 0)
  list(
    parameter     = parameter,
    probabilities = probabilities[indices],
    prior_lists   = lapply(indices, function(i){
      component_priors <- prior_list
      component_priors[[parameter]] <- .prior_density_copy_parent_attributes(parent[[i]], parent)
      component_priors
    })
  )
}

.prior_density_route_expand <- function(expansion, weights, source_transforms, n_grid){

  .prior_density_route_mixture(
    components = lapply(expansion$prior_lists, function(component_priors){
      .prior_density_route_linear(component_priors, weights, source_transforms, n_grid)
    }),
    weights = expansion$probabilities
  )
}

# One scalar term plus point terms: the deterministic offset and the scalar
# group; NULL for other combinations and NA for an undefined point term.
.prior_density_route_scalar_parts <- function(prior_list, weights, source_transforms){

  groups <- tryCatch(
    .prior_linear_weight_groups(prior_list, weights),
    error = function(e) NULL
  )
  if(is.null(groups)){
    return(NULL)
  }

  locations <- numeric()
  random_group <- NULL
  for(group in groups){
    point_location <- .prior_density_ordinate_point_group_location(
      group,
      source_transforms
    )
    if(length(point_location) == 1L){
      if(is.na(point_location)){
        return(NULL)
      }
      locations <- c(locations, point_location)
      next
    }
    if(length(group$weights) != 1L || !is.null(random_group) ||
       is.prior.vector(group$prior) || is.prior.ordered(group$prior) ||
       .prior_density_route_vector_mixture(group$prior)){
      return(NULL)
    }
    random_group <- group
  }
  # the point locations are added in one sum() (extended precision where R has
  # it): the sum of 1e16, 1 and -1e16 does not depend on their order
  list(offset = sum(locations), group = random_group)
}

# Whether a mixture or spike-and-slab prior has a vector component (e.g. the
# mean-difference factor priors of a model-averaged factor term). A coordinate
# of such a term is not a scalar term: the mixture is expanded into its
# components, each routed as a vector prior (normal, the univariate t of a
# multivariate t, or an atom for a point component), and the ordinate is the
# weighted sum of theirs.
.prior_density_route_vector_mixture <- function(prior){

  if(!is.prior.mixture(prior) && !is.prior.spike_and_slab(prior)){
    return(FALSE)
  }
  any(vapply(prior, function(component){
    is.prior.vector(component) || .prior_density_route_vector_mixture(component)
  }, logical(1)))
}

.prior_density_route_scalar <- function(parts, weights, source_transforms,
                                        record_weights){

  if(is.null(parts$group)){
    return(.prior_density_route_atom(
      locations   = parts$offset,
      probability = 1,
      provenance  = list(
        kind    = "scalar_affine",
        offset  = parts$offset,
        scale   = 0,
        weights = .prior_density_ordinate_compact(weights)
      )
    ))
  }
  parameter <- names(parts$group$weights)[1L]
  list(
    type             = "scalar",
    prior            = parts$group$prior,
    offset           = parts$offset,
    scale            = unname(parts$group$weights[[1L]]),
    source_transform = .prior_linear_source_transform(source_transforms[parameter]),
    weights          = if(isTRUE(record_weights)) .prior_density_ordinate_compact(weights)
  )
}

.prior_density_route_normal <- function(prior_list, weights, source_transforms){

  normal <- .prior_density_ordinate_linear_normal(
    prior_list, weights, source_transforms, 0
  )
  if(is.null(normal)){
    return(NULL)
  }
  list(type = "normal", prior_list = prior_list, weights = weights,
       source_transforms = source_transforms)
}

# Scalar or normal route of a product-free combination (NULL otherwise).
.prior_density_route_additive_factor <- function(prior_list, weights,
                                                 source_transforms,
                                                 record_weights = FALSE){

  weights <- weights[weights != 0]
  parts <- .prior_density_route_scalar_parts(prior_list, weights, source_transforms)
  if(!is.null(parts)){
    return(.prior_density_route_scalar(parts, weights, source_transforms, record_weights))
  }
  .prior_density_route_normal(prior_list, weights, source_transforms)
}

# Product-free combinations that neither the scalar nor the normal route
# covers: mixture and spike-and-slab terms are expanded into their component
# combinations, each routed on its own, so a density jump of one component
# (e.g. a truncated prior at its bound, using the one-sided limit inside its
# support) never reaches a numerical grid; a Gaussian term plus one other
# continuous scalar term is a positive-variance Gaussian convolution,
# evaluated by quadrature over that term's declared support (in closed form
# when that term is a truncated normal). NULL otherwise.
.prior_density_route_additive_components <- function(prior_list, weights,
                                                     source_transforms, n_grid){

  weights <- weights[weights != 0]
  if(length(weights) == 0L){
    return(NULL)
  }
  groups <- tryCatch(
    .prior_linear_weight_groups(prior_list, weights),
    error = function(e) NULL
  )
  if(!is.null(groups)){
    expansion <- .prior_density_route_mixture_expansion(prior_list, names(groups), n_grid)
    if(!is.null(expansion)){
      return(.prior_density_route_expand(expansion, weights, source_transforms, n_grid))
    }
  }
  spec <- .prior_density_ordinate_gaussian_convolution_spec(
    prior_list, weights, source_transforms
  )
  if(is.null(spec)){
    return(NULL)
  }
  if(.prior_truncated_normal_convolution_eligible(spec)){
    return(list(type = "truncated_normal_convolution", spec = spec, n_grid = n_grid))
  }
  list(type = "conditional_normal", spec = spec, n_grid = n_grid)
}

# Ordered-prior levels (and allocation subsets) are the ordered total times an
# allocation share (.prior_ordered_linear_share()): a fixed share scales the
# total, and a Beta(alpha_1, alpha_2) share multiplies it. The ordered terms of
# a combination are rewritten as these terms: the total with the share's
# scale as weight and, for a Beta share, the share as its 'multiply_by' scale.
# NULL without ordered terms; a 'reason' when the ordered term has no such
# representation.
.prior_density_route_ordered_terms <- function(prior_list, weights, source_transforms){

  groups <- tryCatch(
    .prior_linear_weight_groups(prior_list, weights),
    error = function(e) NULL
  )
  if(is.null(groups)){
    return(NULL)
  }
  ordered <- names(groups)[vapply(groups, function(group){
    is.prior.ordered(group$prior)
  }, logical(1))]
  if(length(ordered) == 0L){
    return(NULL)
  }
  # ordered terms that share a random allocation are dependent, and their sum
  # has no route: only the slices of one term share records jointly
  shared <- tryCatch(
    .prior_ordered_check_independent_groups(groups),
    BayesTools_formula_measure_unavailable = function(e) e
  )
  if(inherits(shared, "BayesTools_formula_measure_unavailable")){
    return(list(reason = conditionMessage(shared)))
  }

  shares <- list()
  product <- FALSE
  for(parameter in ordered){
    group <- groups[[parameter]]
    if(!is.null(attr(group$prior, "multiply_by", exact = TRUE))){
      return(list(reason = "Scaled ordered-prior terms are not structurally classified."))
    }
    share <- tryCatch(
      .prior_ordered_linear_share(group$prior, group$weights, group$indices),
      BayesTools_formula_measure_unavailable = function(e) "product",
      error = function(e) e
    )
    if(inherits(share, "error")){
      return(list(reason = conditionMessage(share)))
    }
    if(identical(share, "product")){
      product <- TRUE
    }else{
      shares[[parameter]] <- share
    }
  }
  # a combination that is not one share of one slice per term is the
  # ordered-product leaf
  if(product){
    return(list(product = TRUE))
  }

  for(parameter in ordered){
    group <- groups[[parameter]]
    share <- shares[[parameter]]
    weights <- weights[setdiff(names(weights), names(group$weights))]
    if(identical(share$type, "point") && share$scale == 0){
      next
    }
    terms <- .prior_ordered_share_terms(
      total      = group$prior$total,
      share      = share,
      total_name = paste0(".ordered_total[", parameter, "]"),
      share_name = paste0(".ordered_share[", parameter, "]")
    )
    prior_list[names(terms$prior_list)] <- terms$prior_list
    weights[[terms$total_name]] <- terms$weight
    source_transforms[[terms$total_name]] <- NA_character_
  }
  list(prior_list = prior_list, weights = weights,
       source_transforms = source_transforms[names(weights)])
}

# Multivariate t terms (the 'mt' vector priors, 'mcauchy' with df = 1, e.g.
# mean-difference and orthonormal factor priors): X = mu 1 + z / sqrt(w) with
# z ~ N(0, S), S = s^2 I the scale matrix, and w ~ Gamma(nu / 2, nu / 2), as
# the JAGS emitter draws them (.JAGS_prior.vector()) and mvtnorm::rmvt() and
# dmvt() with sigma = S evaluate them. A linear combination a'X is therefore
# the univariate t with location mu sum(a), scale sqrt(a' S a) = s ||a|| and
# nu degrees of freedom (zero weights are dropped before, so a' S a > 0; a
# zero combination is the point mu sum(a) = 0). Each such group is rewritten
# as that scalar t term under the prior's own name (keeping its
# 'multiply_by' scale), and the combination is routed as any combination of
# scalar terms; 'provenance' records the rewritten groups. NULL without
# multivariate t groups, and when a group has no representable scalar t
# (non-numeric parameters, a truncation, which vector priors do not support,
# a source transformation, or a scale that underflows or overflows), whose
# combination keeps the general route.
.prior_density_route_vector_t_terms <- function(prior_list, weights, source_transforms){

  groups <- tryCatch(
    .prior_linear_weight_groups(prior_list, weights),
    error = function(e) NULL
  )
  if(is.null(groups)){
    return(NULL)
  }
  vector_t <- names(groups)[vapply(groups, function(group){
    prior <- group$prior
    is.prior.vector(prior) && identical(prior$distribution, "mt") &&
      !is.prior.mixture(prior) && !is.prior.spike_and_slab(prior)
  }, logical(1))]
  if(length(vector_t) == 0L){
    return(NULL)
  }

  provenance <- list()
  for(parameter in vector_t){
    group <- groups[[parameter]]
    parameters <- group$prior$parameters[c("location", "scale", "df")]
    numeric_parameters <- all(vapply(parameters, function(value){
      is.numeric(value) && length(value) == 1L && is.finite(value)
    }, logical(1)))
    full_support <- is.list(group$prior$truncation) &&
      identical(group$prior$truncation$lower, -Inf) &&
      identical(group$prior$truncation$upper, Inf)
    if(!numeric_parameters || !full_support ||
       any(!is.na(source_transforms[names(group$weights)]))){
      return(NULL)
    }
    # the projection scales by the largest weight first, so a scale and
    # weights whose product is representable never overflow in the norm
    scalar <- tryCatch(
      .prior_linear_vector_scalar_prior(group$prior, group$weights),
      error = function(e) NULL
    )
    if(is.null(scalar) || !identical(scalar$distribution, "t")){
      return(NULL)
    }
    location <- scalar$parameters$location
    scale <- scalar$parameters$scale
    if(!is.finite(location) || !is.finite(scale) || scale <= 0){
      return(NULL)
    }
    attr(scalar, "multiply_by") <- attr(group$prior, "multiply_by", exact = TRUE)
    prior_list[[parameter]] <- scalar
    weights <- weights[setdiff(names(weights), names(group$weights))]
    weights[[parameter]] <- 1
    source_transforms[[parameter]] <- NA_character_
    provenance[[length(provenance) + 1L]] <- list(
      parameter  = parameter,
      family     = "mt",
      weights    = .prior_density_ordinate_compact(group$weights),
      parameters = c(location = parameters$location, scale = parameters$scale,
                     df = parameters$df),
      t          = c(location = location, scale = scale, df = parameters$df)
    )
  }
  list(prior_list = prior_list, weights = weights,
       source_transforms = source_transforms[names(weights)],
       provenance = provenance)
}

# The split of 'multiply_by' groups consumes each active numeric owner scale
# into its additive weights. Remove that owner attribute from the priors before
# a recursion on those weights, so the scale is applied once; state products
# (character owners) are retained. 'weights' are the weights the split read.
.prior_density_route_strip_owner_scales <- function(prior_list, weights){

  for(parameter in names(prior_list)){
    prior <- prior_list[[parameter]]
    if(!is.null(prior) && is.numeric(attr(prior, "multiply_by", exact = TRUE)) &&
       any(.prior_linear_prior_columns(parameter, prior) %in% names(weights))){
      attr(prior, "multiply_by") <- NULL
      prior_list[[parameter]] <- prior
    }
  }
  prior_list
}

# Route of a combination with 'multiply_by' products. One product term
# X = a + b * s (additive part a, multiplied part b, multiplier s):
# * mixture and spike-and-slab terms (also of the multiplier) are expanded
#   into component combinations;
# * a point multiplier k, or a deterministic multiplied part c, is folded
#   into an additive term (k b, or c s; nothing when zero);
# * a normal multiplied part with a normal or deterministic additive part is
#   the conditional-normal route (a pure scale mixture when a is
#   deterministic);
# * a single non-normal scalar multiplied term with a deterministic additive
#   part is a scale product (.prior_scale_product_ordinate()).
# Other products (several products, a non-normal additive term, several
# multiplied non-normal terms, a multiplier that also has its own weight) have
# no structural route.
.prior_density_route_product <- function(prior_list, weights, split,
                                         source_transforms, n_grid){

  general <- function(reason = "General products are not structurally classified.",
                      cause = NULL){
    provenance <- list(
      kind        = "general_product",
      weights     = .prior_density_ordinate_compact(weights),
      multipliers = names(split$product_groups)
    )
    if(!is.null(cause)){
      provenance$cause <- cause
    }
    if(any(vapply(prior_list, function(p) isTRUE(attr(p, "regularized_lasso_direction", exact = TRUE)), logical(1)))){
      provenance$unverified_lasso_grid <- TRUE
    }
    .prior_density_route_unknown(
      reason     = reason,
      provenance = provenance,
      recipe     = .prior_density_route_recipe(prior_list, weights, source_transforms, n_grid)
    )
  }
  if(length(split$product_groups) != 1L){
    return(general())
  }
  product <- split$product_groups[[1L]]
  multiplier <- product$multiplier
  multiplier_prior <- prior_list[[multiplier]]
  additive_weights <- split$additive_weights[split$additive_weights != 0]
  if(!is.prior(multiplier_prior) || .prior_linear_prior_dimension(multiplier_prior) != 1L ||
     multiplier %in% names(additive_weights) ||
     !is.null(attr(multiplier_prior, "multiply_by", exact = TRUE))){
    return(general())
  }

  active <- unique(c(
    .prior_linear_active_parameters(prior_list, additive_weights),
    names(product$prior_list),
    multiplier
  ))
  mixtures <- active[vapply(prior_list[active], function(prior){
    is.prior.mixture(prior) || is.prior.spike_and_slab(prior)
  }, logical(1))]
  if(length(mixtures) > 0L){
    expansion <- .prior_density_route_mixture_expansion(prior_list, active, n_grid)
    if(is.null(expansion)){
      return(general("The mixture expansion of this product exceeds the leaf cap.",
                     cause = "leaf_cap"))
    }
    return(.prior_density_route_expand(expansion, weights, source_transforms, n_grid))
  }

  # a point multiplier scales the multiplied terms
  if(is.prior.none(multiplier_prior) || is.prior.point(multiplier_prior)){
    k <- if(is.prior.none(multiplier_prior)) 0 else multiplier_prior$parameters$location
    folded_priors <- prior_list
    for(parameter in names(product$prior_list)){
      attr(folded_priors[[parameter]], "multiply_by") <- NULL
    }
    folded_weights <- weights
    folded <- tryCatch(.prior_linear_fold_scale(product$weights, k),
      BayesTools_numerical_condition = function(e) e)
    if(inherits(folded, "BayesTools_numerical_condition")) return(.prior_density_route_unknown(
      reason = folded$reason, provenance = list(kind = "numerical_scale_unavailable",
        numerical_condition = unclass(folded))))
    folded_weights[names(product$weights)] <- folded
    return(.prior_density_route_linear(folded_priors, folded_weights, source_transforms, n_grid))
  }
  if(!.prior_density_simple_continuous(multiplier_prior)){
    return(general())
  }

  # a deterministic multiplied part c adds c * s
  constant <- .prior_density_ordinate_deterministic_offset(
    product$prior_list, product$weights, source_transforms
  )
  if(!is.null(constant)){
    if(!is.finite(constant)){
      return(general())
    }
    folded_weights <- additive_weights
    if(constant != 0){
      folded_weights[[multiplier]] <- constant
    }
    folded_transforms <- source_transforms[names(folded_weights)]
    names(folded_transforms) <- names(folded_weights)
    return(.prior_density_route_linear(
      .prior_density_route_strip_owner_scales(prior_list, weights),
      folded_weights, folded_transforms, n_grid
    ))
  }

  spec <- .prior_conditional_normal_spec(prior_list, split, source_transforms)
  if(!is.null(spec)){
    return(list(type = "conditional_normal", spec = spec, n_grid = n_grid))
  }

  # a single non-normal scalar multiplied term with a deterministic additive part
  offset <- .prior_density_ordinate_deterministic_offset(
    prior_list, additive_weights, source_transforms
  )
  multiplied <- tryCatch(
    .prior_linear_weight_groups(product$prior_list, product$weights),
    error = function(e) NULL
  )
  if(is.null(offset) || !is.finite(offset) || length(multiplied) != 1L ||
     length(multiplied[[1L]]$weights) != 1L ||
     !is.na(source_transforms[names(multiplied[[1L]]$weights)])){
    return(general())
  }
  factor <- multiplied[[1L]]$prior
  attr(factor, "multiply_by") <- NULL
  if(!.prior_density_simple_continuous(factor)){
    return(general())
  }
  list(
    type   = "scale_product",
    spec   = .prior_scale_product_spec(
      offset     = offset,
      scale      = unname(multiplied[[1L]]$weights[[1L]]),
      factor     = factor,
      multiplier = multiplier_prior,
      sources    = list(
        additive   = names(additive_weights),
        multiplied = names(multiplied),
        multiplier = multiplier
      )
    ),
    n_grid = n_grid
  )
}

# Cauchy terms (Cauchy or t with one degree of freedom, untruncated) of a
# product-free combination sum to one Cauchy term: sum_j w_j C(l_j, s_j) =
# C(sum_j w_j l_j, sum_j |w_j| s_j). NULL with fewer than two Cauchy terms.
.prior_density_route_cauchy_terms <- function(prior_list, weights, source_transforms){

  groups <- tryCatch(
    .prior_linear_weight_groups(prior_list, weights),
    error = function(e) NULL
  )
  if(is.null(groups)){
    return(NULL)
  }
  is_cauchy <- function(group){
    prior <- group$prior
    df <- prior$parameters$df
    .prior_density_simple_continuous(prior) && identical(prior$distribution, "t") &&
      is.numeric(df) && length(df) == 1L && isTRUE(df == 1) &&
      identical(prior$truncation$lower, -Inf) && identical(prior$truncation$upper, Inf) &&
      all(is.na(source_transforms[names(group$weights)]))
  }
  cauchy <- names(groups)[vapply(groups, is_cauchy, logical(1))]
  columns <- unlist(lapply(groups[cauchy], function(group) names(group$weights)), use.names = FALSE)
  if(length(columns) < 2L){
    return(NULL)
  }
  location <- 0
  scale <- 0
  for(parameter in cauchy){
    group <- groups[[parameter]]
    location <- location + sum(group$weights) * group$prior$parameters$location
    scale <- scale + sum(abs(group$weights)) * group$prior$parameters$scale
  }
  # a name that no source of the combination uses (a source named like the
  # merged term would be overwritten)
  merged <- ".cauchy_sum"
  while(merged %in% c(names(prior_list), names(weights))){
    merged <- paste0(merged, "_")
  }
  prior_list[[merged]] <- prior("cauchy", list(location = location, scale = scale))
  weights <- weights[setdiff(names(weights), columns)]
  weights[[merged]] <- 1
  source_transforms <- source_transforms[names(weights)]
  names(source_transforms) <- names(weights)
  list(prior_list = prior_list, weights = weights, source_transforms = source_transforms)
}

# A simple continuous term whose density decays like x^-2 or slower: a t with
# df <= 1 and an infinite truncation bound, an inverse gamma with shape <= 1
# and an infinite upper bound. The region quadrature over such a term hits the
# QUADPACK roundoff flag at an infinite end piece.
.prior_density_route_heavy_tail <- function(prior){

  truncation <- prior$truncation
  if(identical(prior$distribution, "t")){
    df <- prior$parameters$df
    return(is.numeric(df) && length(df) == 1L && isTRUE(df <= 1) &&
             any(is.infinite(unlist(truncation[c("lower", "upper")], use.names = FALSE))))
  }
  if(identical(prior$distribution, "invgamma")){
    shape <- prior$parameters$shape
    return(is.numeric(shape) && length(shape) == 1L && isTRUE(shape <= 1) &&
             identical(truncation$upper, Inf))
  }
  FALSE
}

# Two simple continuous scalar terms (not both normal) plus points: the
# two-term convolution quadrature over the first term, the one with an
# infinite density at a finite bound when only one has such a bound, else the
# one without a 1/x^2 tail when only the other has one. NULL for other
# combinations.
.prior_density_route_convolution <- function(prior_list, weights, source_transforms, n_grid){

  groups <- tryCatch(
    .prior_linear_weight_groups(prior_list, weights),
    error = function(e) NULL
  )
  if(is.null(groups)){
    return(NULL)
  }
  locations <- numeric()
  terms <- list()
  for(group in groups){
    point <- .prior_density_ordinate_point_group_location(group, source_transforms)
    if(length(point) == 1L){
      if(is.na(point)){
        return(NULL)
      }
      locations <- c(locations, point)
      next
    }
    if(!.prior_density_simple_continuous(group$prior) ||
       any(!is.na(source_transforms[names(group$weights)]))){
      return(NULL)
    }
    for(weight in group$weights){
      terms[[length(terms) + 1L]] <- list(prior = group$prior, weight = unname(weight))
    }
  }
  if(length(terms) != 2L){
    return(NULL)
  }
  singular <- vapply(terms, function(term){
    bounds <- unlist(term$prior$truncation[c("lower", "upper")], use.names = FALSE)
    any(vapply(bounds[is.finite(bounds)], function(bound){
      identical(.prior_density_ordinate_continuous_behavior(
        .prior_density_ordinate_primitive(term$prior, bound)
      ), "infinite")
    }, logical(1)))
  }, logical(1))
  if(identical(singular, c(FALSE, TRUE))){
    terms <- terms[2:1]
  }
  heavy <- vapply(terms, function(term) .prior_density_route_heavy_tail(term$prior), logical(1))
  if(identical(heavy, c(TRUE, FALSE))){
    terms <- terms[2:1]
  }
  list(
    type   = "convolution",
    # the point locations are added in one sum() (extended precision where R
    # has it), as on the other routes: the sum of 1e16, 1 and -1e16 does not
    # depend on their order
    spec   = .prior_convolution_spec(sum(locations), terms, sources = names(groups)),
    n_grid = n_grid
  )
}

# Route of the linear combination sum_j weights[j] * term_j of 'prior_list'
# (terms entering through a 'multiply_by' scale are products).
.prior_density_route_linear <- function(prior_list, weights, source_transforms,
                                        n_grid = .prior_linear_density_default_grid()){

  weights <- weights[weights != 0]
  if(length(weights) == 0L){
    return(.prior_density_route_atom(
      locations   = 0,
      probability = 1,
      provenance  = list(kind = "scalar_affine", offset = 0, scale = 0)
    ))
  }
  if(is.null(source_transforms)){
    source_transforms <- rep(NA_character_, length(weights))
    names(source_transforms) <- names(weights)
  }else{
    source_transforms <- source_transforms[names(weights)]
  }
  unsupported_transform <- !is.na(source_transforms) & source_transforms != "log"
  if(any(unsupported_transform)){
    return(.prior_density_route_unknown(
      reason     = "The source transformation is not supported structurally.",
      provenance = list(
        kind              = "unsupported_provenance",
        weights           = .prior_density_ordinate_compact(weights),
        source_transforms = .prior_density_ordinate_compact(source_transforms)
      )
    ))
  }

  regularized <- .bt_regularized_linear_plan(prior_list, weights, source_transforms)
  if(!is.null(regularized)){
    if(!is.null(regularized$reason)){
      # A factor's inclusion indicator still defines a known atom when the
      # joint continuous contrast of its active units has no density route.
      expansion <- .prior_density_route_mixture_expansion(prior_list, regularized$sources, n_grid)
      if(!is.null(expansion)) return(.prior_density_route_expand(expansion, weights, source_transforms, n_grid))
      route <- .prior_density_route_unknown(regularized$reason,
        list(kind = "regularized_combination_unavailable", sources = regularized$sources, atom_free = regularized$atom_free))
      if(regularized$atom_free){
        route$additive_measure <- list(type = "atom_free",
          support = .posterior_support_new(c(-Inf, Inf), source = "formula_contribution"))
      }
      return(route)
    }
    prior_list <- regularized$prior_list
    if(!is.null(regularized$weights)){
      weights <- regularized$weights
      source_transforms <- stats::setNames(source_transforms[names(weights)], names(weights))
    }
  }

  ordered <- .prior_density_route_ordered_terms(prior_list, weights, source_transforms)
  if(!is.null(ordered)){
    if(!is.null(ordered$reason)){
      return(.prior_density_route_unknown(
        reason     = ordered$reason,
        provenance = list(kind = "unsupported_provenance", ordered = TRUE),
        recipe     = .prior_density_route_recipe(prior_list, weights, source_transforms, n_grid)
      ))
    }
    if(isTRUE(ordered$product)){
      return(.prior_density_route_ordered_product(prior_list, weights, source_transforms, n_grid))
    }
    return(.prior_density_route_linear(
      ordered$prior_list, ordered$weights, ordered$source_transforms, n_grid
    ))
  }

  # priors with expression parameters have no R-side law (JAGS-only support)
  expression_sources <- .prior_linear_expression_sources(prior_list, weights)
  if(length(expression_sources) > 0L){
    return(.prior_density_route_unknown(
      reason     = .prior_linear_expression_reason(expression_sources),
      provenance = list(kind = "expression_prior_law_unavailable", sources = expression_sources)
    ))
  }

  vector_t <- .prior_density_route_vector_t_terms(prior_list, weights, source_transforms)
  if(!is.null(vector_t)){
    route <- .prior_density_route_linear(
      vector_t$prior_list, vector_t$weights, vector_t$source_transforms, n_grid
    )
    route$multivariate_t <- vector_t$provenance
    if(identical(route$type, "unknown")) route$additive_measure <- NULL
    return(route)
  }

  split <- tryCatch(
    .prior_linear_split_multiply_groups(prior_list, weights),
    BayesTools_numerical_condition = function(e) e,
    error = function(e) NULL
  )
  if(inherits(split, "BayesTools_numerical_condition")) return(.prior_density_route_unknown(
    reason = split$reason, provenance = list(kind = "numerical_scale_unavailable",
      numerical_condition = unclass(split))))
  if(is.null(split)){
    return(.prior_density_route_unknown(
      reason     = NULL,
      provenance = list(kind = "unsupported_provenance")
    ))
  }

  if(length(split$product_groups) > 0L){
    return(.prior_density_route_product(
      prior_list, weights, split, source_transforms, n_grid
    ))
  }

  prior_list <- .prior_density_route_strip_owner_scales(prior_list, weights)
  weights <- split$additive_weights
  weights <- weights[weights != 0]

  additive <- .prior_density_route_additive_factor(
    prior_list, weights, source_transforms, record_weights = TRUE
  )
  if(!is.null(additive)){
    return(additive)
  }
  components <- .prior_density_route_additive_components(
    prior_list, weights, source_transforms, n_grid
  )
  if(!is.null(components)){
    return(components)
  }
  cauchy <- .prior_density_route_cauchy_terms(prior_list, weights, source_transforms)
  if(!is.null(cauchy)){
    return(.prior_density_route_linear(
      cauchy$prior_list, cauchy$weights, cauchy$source_transforms, n_grid
    ))
  }
  convolution <- .prior_density_route_convolution(prior_list, weights, source_transforms, n_grid)
  if(!is.null(convolution)){
    return(convolution)
  }
  product <- .prior_density_route_log_source_product(
    .prior_density_route_recipe(prior_list, weights, source_transforms, n_grid)
  )
  if(!is.null(product)){
    return(list(type = "log_scale_product", product = product))
  }

  recipe <- .prior_density_route_recipe(prior_list, weights, source_transforms, n_grid)
  groups <- tryCatch(
    .prior_linear_weight_groups(prior_list, weights),
    error = function(e) NULL
  )
  capped <- !is.null(groups) &&
    .prior_density_route_expansion_capped(prior_list, names(groups), n_grid)
  route <- .prior_density_route_unknown(
    reason     = if(capped){
      "The mixture expansion of this combination exceeds the leaf cap."
    }else{
      "General numerical convolutions are not structurally classified."
    },
    provenance = list(
      kind              = "general_convolution",
      weights           = .prior_density_ordinate_compact(weights),
      source_families   = vapply(prior_list, function(prior){
        if(is.prior(prior) && !is.null(prior$distribution)) prior$distribution else "unknown"
      }, character(1)),
      source_transforms = .prior_density_ordinate_compact(source_transforms)
    ),
    recipe     = recipe
  )
  route$additive_measure <- .prior_density_route_additive_measure(recipe)
  route
}

# A named monotone output transformation of 'source'. 'hull' returns the exact
# support hull of the source (NULL when unknown); region probabilities of
# 'exp_lin' transformations need it. The exp of a log-source term plus a
# Gaussian part is a scale product (.prior_density_route_exp_scale_product()).
.prior_density_route_transform <- function(source, transformation, arguments, hull){

  if(is.null(transformation)){
    return(source)
  }
  exp_product <- .prior_density_route_exp_scale_product(source, transformation,
                                                         arguments, hull)
  if(!is.null(exp_product)){
    return(exp_product)
  }
  list(type = "transform", source = source, transformation = transformation,
       arguments = arguments, hull = hull)
}

# The exp of X + G, with X one term through a log source (weight 1; a positive
# simple continuous prior, e.g. the unscaled intercept of a log-intercept
# formula scaling) and G ~ N(m, s), s > 0, the Gaussian part (normal terms and
# points), is the scale product Y = X W of X and the independent lognormal
# multiplier W = exp(G) ~ lognormal(m, s): the 'scale_product' leaf, with its
# exact ordinates, region probabilities, plotted values and the
# classification of its offset at 0. The log-scale sum X + G is routed as the
# log image of that product ('log_scale_product'), whose exp is the product
# itself. Mixture and spike-and-slab priors of X are expanded before (the exp
# of each component is rewritten on its own; a component that cannot be keeps
# the transformation node). NULL for other transformations and sources:
# log-source terms with another weight (X^w W, which the leaf's multiplier map
# does not represent), several log-source terms, a non-Gaussian other term, a
# Gaussian part without variance (the scalar route), and products.
.prior_density_route_exp_scale_product <- function(source, transformation,
                                                   arguments, hull){

  if(!identical(transformation, "exp") || length(arguments) > 0L){
    return(NULL)
  }
  if(identical(source$type, "log_scale_product")){
    return(source$product)
  }
  if(!identical(source$type, "mixture") || !is.null(source$rows)){
    return(NULL)
  }
  products <- lapply(source$components, .prior_density_route_exp_scale_product,
                     transformation = transformation, arguments = arguments,
                     hull = hull)
  rewritten <- !vapply(products, is.null, logical(1))
  if(!any(rewritten)){
    return(NULL)
  }
  # the exp of a mixture is the mixture of the components' exps
  source$components <- Map(function(component, product){
    if(!is.null(product)){
      return(product)
    }
    list(type = "transform", source = component, transformation = transformation,
         arguments = arguments, hull = hull)
  }, source$components, products)
  source
}

# The scale-product leaf of the exp of the combination in 'recipe' (prior
# list, weights, source transformations and grid size; see
# .prior_density_route_exp_scale_product()), or NULL.
.prior_density_route_log_source_product <- function(recipe){

  weights <- recipe$weights[recipe$weights != 0]
  source_transforms <- recipe$source_transforms
  if(length(weights) < 2L || is.null(source_transforms)){
    return(NULL)
  }
  source_transforms <- source_transforms[names(weights)]
  log_source <- !is.na(source_transforms) & source_transforms == "log"
  if(sum(log_source) != 1L || any(!is.na(source_transforms) & !log_source) ||
     unname(weights[log_source]) != 1){
    return(NULL)
  }
  groups <- tryCatch(
    .prior_linear_weight_groups(recipe$prior_list, weights),
    error = function(e) NULL
  )
  if(is.null(groups) || any(vapply(groups, function(group){
    !is.null(attr(group$prior, "multiply_by", exact = TRUE))
  }, logical(1)))){
    return(NULL)
  }
  log_column <- names(weights)[log_source]
  log_group <- groups[vapply(groups, function(group){
    log_column %in% names(group$weights)
  }, logical(1))]
  if(length(log_group) != 1L || length(log_group[[1L]]$weights) != 1L){
    return(NULL)
  }
  factor <- log_group[[1L]]$prior
  if(!.prior_density_simple_continuous(factor) || factor$truncation$lower < 0){
    return(NULL)
  }
  gaussian_weights <- weights[!log_source]
  gaussian <- .prior_density_ordinate_linear_normal(
    recipe$prior_list, gaussian_weights, source_transforms[names(gaussian_weights)], 0
  )
  if(is.null(gaussian) || !identical(gaussian$method, "linear_normal") ||
     !isTRUE(gaussian$exact) || !is.finite(gaussian$provenance$mean) ||
     !is.finite(gaussian$provenance$sd) || gaussian$provenance$sd <= 0){
    return(NULL)
  }
  multiplier <- prior("lognormal", list(meanlog = gaussian$provenance$mean,
                                         sdlog   = gaussian$provenance$sd))
  n_grid <- if(is.null(recipe$n_grid)) .prior_linear_density_default_grid() else recipe$n_grid
  list(
    type   = "scale_product",
    spec   = .prior_scale_product_spec(
      offset     = 0,
      scale      = 1,
      factor     = factor,
      multiplier = multiplier,
      sources    = list(
        additive   = character(),
        multiplied = names(log_group),
        multiplier = setdiff(names(groups), names(log_group))
      )
    ),
    n_grid = n_grid
  )
}

# Route of the linear combination recorded in the arguments of a
# 'linear_combination' density.
.prior_density_route_linear_arguments <- function(arguments){

  prior_list <- arguments$prior_list
  weights <- arguments$weights
  source_transforms <- arguments$source_transforms
  if(!is.list(prior_list) || !is.numeric(weights) || is.null(names(weights)) ||
     anyNA(weights) || any(!is.finite(weights))){
    return(.prior_density_route_unknown(
      reason     = NULL,
      provenance = list(kind = "unsupported_provenance")
    ))
  }
  n_grid <- if(is.null(arguments$n_grid)) .prior_linear_density_default_grid() else arguments$n_grid
  .prior_density_route_transform(
    source         = .prior_density_route_linear(prior_list, weights, source_transforms, n_grid),
    transformation = arguments$output_transformation,
    arguments      = arguments$output_transformation_arguments,
    hull           = function(){
      .prior_linear_combination_support_hull(prior_list, weights, source_transforms)
    }
  )
}

# Route of the combination 'weights' in a density context: standardized
# coefficients, model mixtures, or conditional mixtures; each model or
# conditional component is an independent route.
.prior_density_route_context <- function(context, weights, source_transforms,
                                         transformation, transformation_arguments){

  .model_probability_context_validate(context)
  .model_probability_context_measure_check(context, weights)
  if(inherits(context, "prior_density_context")){
    standardized <- .prior_density_context_standardized_weights(context, weights, source_transforms)
    if(!is.null(source_transforms)){
      source_transforms <- source_transforms[names(standardized)]
    }
    canonical <- .bt_formula_context_canonical(context, standardized)
    offset <- attr(standardized, "formula_recipe_offset", exact = TRUE)
    attr(standardized, "formula_recipe_offset") <- NULL
    attr(standardized, "formula_contribution_transforms") <- NULL
    .bt_formula_require_multiplier_laws(canonical, standardized)
    route <- .prior_density_route_linear_arguments(list(
      prior_list                      = canonical$prior_list,
      n_grid                          = context$n_grid,
      weights                         = standardized,
      source_transforms               = source_transforms,
      output_transformation           = if(is.null(offset)) transformation else NULL,
      output_transformation_arguments = if(is.null(offset)) transformation_arguments else NULL
    ))
    if(!is.null(offset)){
      support <- .bt_formula_route_support(route)
      route <- .prior_density_route_transform(route, "lin", list(a = offset, b = 1),
        hull = function() if(is.null(support)) NULL else support$bounds)
      shifted_support <- .bt_formula_route_support(route)
      route <- .prior_density_route_transform(route, transformation, transformation_arguments,
        hull = function() if(is.null(shifted_support)) NULL else shifted_support$bounds)
    }
    route$context <- list(
      kind                 = "prior_density_context",
      requested_weights    = .prior_density_ordinate_compact(weights),
      standardized_weights = .prior_density_ordinate_compact(standardized)
    )
    return(route)
  }

  hull <- function(){
    .prior_linear_context_support_hull(context, weights, source_transforms)
  }
  if(inherits(context, "prior_density_model_mixture_context")){
    indices <- which(context$model_weights > 0)
    route <- .prior_density_route_mixture(
      components = lapply(indices, function(model_i){
        .prior_density_route_linear(
          .prior_density_model_prior_list(context$prior_list, model_i),
          weights, source_transforms, n_grid = context$n_grid
        )
      }),
      weights          = context$model_weights[indices],
      provenance_extra = list(context = "model_mixture")
    )
    return(.prior_density_route_transform(route, transformation, transformation_arguments, hull))
  }

  if(inherits(context, "prior_density_conditional_context")){
    indices <- which(context$model_weights > 0)
    route <- .prior_density_route_mixture(
      components = lapply(context$prior_lists[indices], function(prior_list){
        if(!is.null(context$formula_scale) && length(context$formula_scale) > 0L){
          component_context <- .prior_density_context(
            prior_list,
            context$column_names,
            context$formula_scale,
            context$n_grid,
            context$tail_prob,
            formula_design = context$formula_design
          )
          return(.prior_density_route_context(
            component_context, weights, source_transforms, NULL, NULL
          ))
        }
        .prior_density_route_linear(
          prior_list, weights, source_transforms, n_grid = context$n_grid
        )
      }),
      weights          = context$model_weights[indices],
      provenance_extra = list(context = "conditional_mixture")
    )
    return(.prior_density_route_transform(route, transformation, transformation_arguments, hull))
  }

  .prior_density_route_unknown(
    reason     = NULL,
    provenance = list(kind = "unknown_density_context")
  )
}

# Route of a recorded deterministic prior density ('adaptive_evaluation'
# attribute); NULL without such a record.
.prior_density_route_from_adaptive <- function(adaptive){

  if(!is.list(adaptive) || !is.character(adaptive$kind) ||
     length(adaptive$kind) != 1L || !is.list(adaptive$arguments)){
    return(NULL)
  }
  arguments <- adaptive$arguments
  if(identical(adaptive$kind, "density_mixture")){
    if(!is.list(arguments$dists) || !is.numeric(arguments$weights) ||
       length(arguments$dists) != length(arguments$weights) || any(!is.finite(arguments$weights)) ||
       any(arguments$weights < 0) || sum(arguments$weights) <= 0){
      stop("Stored leaf prior mixture metadata are malformed.", call. = FALSE)
    }
    components <- lapply(arguments$dists, function(dist){
      .prior_density_route_from_adaptive(attr(dist, "adaptive_evaluation", exact = TRUE))
    })
    if(any(vapply(components, is.null, logical(1)))){
      return(.prior_density_route_unknown("A leaf prior law has no supported recipe.", list(kind = "density_mixture")))
    }
    return(.prior_density_route_mixture(components, arguments$weights / sum(arguments$weights),
      provenance_extra = list(context = "model_specific_formula_laws")))
  }
  if(identical(adaptive$kind, "linear_combination")){
    return(.prior_density_route_linear_arguments(arguments))
  }
  if(identical(adaptive$kind, "allocation_product")){
    # a scale prior times a variance-allocation multiplier
    # (R/prior-density-allocation.R)
    return(.prior_density_route_allocation_product(arguments))
  }
  if(identical(adaptive$kind, "output_transformation")){
    # a monotone transformation of a recorded density whose builder cannot
    # take it (.prior_density_output_transform())
    source <- .prior_density_route_from_adaptive(arguments$source)
    if(is.null(source)){
      return(NULL)
    }
    return(.prior_density_route_transform(
      source         = source,
      transformation = arguments$output_transformation,
      arguments      = arguments$output_transformation_arguments,
      hull           = function(){
        .prior_linear_density_support_hull(arguments$source)
      }
    ))
  }
  if(identical(adaptive$kind, "density_context")){
    return(.prior_density_route_context(
      arguments$context,
      arguments$weights,
      arguments$source_transforms,
      arguments$output_transformation,
      arguments$output_transformation_arguments
    ))
  }
  if(identical(adaptive$kind, "density_context_rows")){
    weights <- arguments$weights
    if(!is.numeric(weights) || anyNA(weights) || any(!is.finite(weights))){
      return(.prior_density_route_unknown(
        reason     = "The row-varying density weights are malformed.",
        provenance = list(kind = "density_context_rows")
      ))
    }
    if(is.null(dim(weights))){
      weights <- matrix(weights, nrow = 1L, dimnames = list(NULL, names(weights)))
    }
    weights <- as.matrix(weights)
    if(nrow(weights) == 0L){
      return(.prior_density_route_atom(
        locations   = 0,
        probability = 1,
        provenance  = list(kind = "density_context_rows", rows = 0L)
      ))
    }
    rows <- .prior_density_distinct_rows(weights)
    # Each distinct row is an independent route with the full evaluation
    # budget and its own convergence diagnostics.
    route <- .prior_density_route_mixture(
      components = lapply(rows$indices, function(row_i){
        .prior_density_route_context(
          arguments$context,
          weights[row_i, ],
          arguments$source_transforms,
          arguments$output_transformation,
          arguments$output_transformation_arguments
        )
      }),
      weights = rows$counts
    )
    route$rows <- list(
      weight_dimensions = as.integer(dim(weights)),
      unique_rows       = rows$n,
      total_rows        = nrow(weights),
      weights_hash      = .prior_density_ordinate_numeric_hash(weights)
    )
    return(route)
  }
  NULL
}

# ---- ordinates --------------------------------------------------------------

.prior_density_route_ordinate <- function(route, value){

  result <- switch(
    route$type,
    "atom" = .prior_density_ordinate_atom_result(
      value       = value,
      locations   = route$locations,
      probability = route$probability,
      method      = if(identical(route$provenance$kind, "density_context_rows")) "finite_mixture" else "scalar_affine",
      provenance  = route$provenance
    ),
    "scalar" = {
      scalar <- if(isTRUE(route$bound_images)) .prior_density_route_corner_neighbourhood(route, value)
      if(is.null(scalar)) scalar <- .prior_density_ordinate_prior_affine(
        prior            = route$prior,
        value            = value,
        offset           = route$offset,
        scale            = route$scale,
        source_transform = route$source_transform
      )
      if(!is.null(route$weights)){
        scalar$provenance$weights <- route$weights
      }
      scalar
    },
    "normal" = .prior_density_ordinate_linear_normal(
      route$prior_list, route$weights, route$source_transforms, value
    ),
    "conditional_normal" = .prior_numerical_ordinate(
      .prior_conditional_normal_ordinate(route$spec, value, route$n_grid), value,
      "conditional_normal_mixture", .prior_density_route_provenance(route)),
    "truncated_normal_convolution" = .prior_numerical_ordinate(
      .prior_truncated_normal_convolution_ordinate(route$spec, value), value,
      "truncated_normal_convolution", .prior_density_route_provenance(route)),
    "scale_product" = .prior_numerical_ordinate(
      .prior_scale_product_ordinate(route$spec, value, route$n_grid), value,
      "scale_mixture", .prior_density_route_provenance(route)),
    "beta_product_power" = .prior_numerical_ordinate(
      .prior_beta_product_power_ordinate(route$spec, value), value,
      "scale_mixture", .prior_density_route_provenance(route)),
    "ordered_product" = .prior_numerical_ordinate(
      .prior_ordered_product_ordinate(route$spec, value, route$n_grid), value,
      "scale_mixture", .prior_density_route_provenance(route)),
    "log_scale_product" = .prior_numerical_ordinate(
      .prior_density_route_log_scale_product_ordinate(route, value), value,
      "scale_mixture", .prior_density_route_provenance(route)),
    "convolution" = .prior_numerical_ordinate(
      .prior_convolution_ordinate(route$spec, value, route$n_grid), value,
      "convolution", .prior_density_route_provenance(route)),
    "unknown" = .prior_density_ordinate_result(
      value       = value,
      behavior    = "unknown",
      log_density = NA_real_,
      exact       = FALSE,
      method      = "unsupported_provenance",
      reason      = route$reason,
      provenance  = route$provenance
    ),
    "mixture" = {
      corner <- .prior_density_route_corner_ordinate(route, value)
      if(is.null(corner)) .prior_density_route_mixture_ordinate(route, value) else corner
    },
    "transform" = {
      corner <- .prior_density_route_corner_ordinate(route, value)
      if(is.null(corner)){
        corner <- .prior_density_route_corner_neighbourhood(route, value)
      }
      if(is.null(corner)){
        .prior_density_ordinate_named_transform(
          classifier        = function(source_value){
            .prior_density_route_ordinate(route$source, source_value)
          },
          source_provenance = .prior_density_route_provenance(route$source),
          transformation    = route$transformation,
          arguments         = route$arguments,
          value             = value,
          bound             = function(lo, hi, at = NULL) .prior_density_route_interval_bound(route$source, lo, hi, at),
          source_ends       = .prior_density_route_ends(route$source)
        )
      }else{
        corner
      }
    }
  )
  if(!is.null(route$context)){
    result$provenance$context <- route$context
  }
  if(!is.null(route$multivariate_t)){
    result$provenance$multivariate_t <- route$multivariate_t
  }
  result
}

.prior_density_route_mixture_ordinate <- function(route, value){

  results <- lapply(route$components, .prior_density_route_ordinate, value = value)
  combined <- .prior_density_ordinate_combine(
    results, route$weights, value,
    provenance_extra = route$provenance_extra
  )
  if(is.null(route$rows)){
    return(combined)
  }

  continuous_behavior <- .prior_density_ordinate_continuous_behavior(combined)
  integration <- .prior_density_ordinate_integration(combined$provenance)
  combined$provenance <- c(
    list(kind = "finite_mixture", context = "density_context_rows"),
    route$rows[c("weight_dimensions", "unique_rows", "total_rows", "weights_hash")],
    list(row_classifications = Map(function(result, count){
      row <- list(
        count               = unname(count),
        behavior            = result$behavior,
        continuous_behavior =
          .prior_density_ordinate_continuous_behavior(result),
        point_mass          = result$point_mass,
        method              = result$method,
        source_kind         = result$provenance$kind
      )
      row_integration <- .prior_density_ordinate_integration(result$provenance)
      if(!is.null(row_integration)) row$integration <- row_integration
      row
    }, results, route$weights))
  )
  if(!is.null(integration)) combined$provenance$integration <- integration
  if(identical(combined$behavior, "point_mass")){
    combined$provenance$continuous_behavior <- continuous_behavior
  }
  combined
}

# ---- corners: images of truncation bounds ---------------------------------------

# The density of a product with a truncated scale prior has pieces that start
# or end at the images of the scale prior's bounds q: the corners q m(e) at
# the ends e of a multiplier's support (.prior_scale_product_corners()), in an
# allocation product the bounds q m of the scale prior times a positive point
# multiplier m (the scalar leaves marked 'bound_images',
# .prior_allocation_leaf_route()), and the end t sqrt(k) of a point scale t
# times shares (.prior_allocation_point_map()). At such an image the complete
# law (after mixing and transformation) can jump: the selected SD of an
# allocation with two gates under 'redistribute' has the piece T,
# T ~ U(1, 2), which starts at 1, and the piece T sqrt(S), continuous there,
# so its density has the left limit 0.25 and the right limit 0.5 at 1. Each
# image is certified in the units of the route's quantity after its
# transformations (.prior_density_route_corners(), by error-free arithmetic,
# .prior_exact_form_value()): "exact" (the double is the image), "inexact"
# (the image is certified not to be a double: an irrational q sqrt(k), or a
# product that needs rounding) or "uncertified" (no error-free proof: an
# exponential image, or one that is subnormal); an image that overflows is
# beyond every finite value and is no corner. The ordinate of a route at a
# value that is the double of an image is classified from the one-sided
# limits of the complete law there (.prior_density_route_corner_ordinate()):
# a side has support only where a support interval of the complete law
# reaches the value from that side (.prior_density_route_local_support());
# at an end of the support the limit from inside, and inside the support the
# common limit where the two one-sided limits agree to the tolerance of exact
# ordinates with their error estimates, and otherwise a refusal with a
# numerical condition that names both sides
# (.prior_density_route_corner_rule()). The double of an image that is not
# exact is refused, as are the doubles within the rounding band of such an
# image. The doubles next to an exact image are ordinary values on a known
# side (.prior_density_route_corner_neighbourhood()): an exact zero beyond the
# outer end of a support interval of the complete law, and inside the support
# the route's own evaluation where it keeps the side (a scale product compares
# the value with the exact corner, .prior_scale_product_location_error(); a
# transformation whose rounded inverse leaves the side of a corner of its
# source open refuses).

# ---- exact images: error-free arithmetic ------------------------------------


# An image of a truncation bound is certified in the units of the quantity
# from the declared doubles it is made of, by error-free arithmetic in R's
# double arithmetic, which rounds every operation on its own (no fused
# multiply-add): products by TwoProduct (Dekker's splitting; Ogita, Rump and
# Oishi, 2005), sums by TwoSum (Knuth), integer powers by repeated products,
# square roots and quotients (reciprocals) by an error-free check of the
# rounded result. The operands are normalized by powers of two first (m 2^e,
# 0.5 <= |m| < 1, the exponent kept apart), so that no splitting or
# intermediate product over- or underflows: the variance images 2^600 and
# 2^602 of a U(2^600, 2^601) scale times 2^-600 S are certified although the
# square of the scale's bound overflows. An exact number is a list with its
# 'status': "exact" (the real number is m 2^e, a double where that is in the
# normal range), "inexact" (certified not to be a double: a product of
# doubles whose odd part needs more than 53 bits, a sum of two doubles that
# TwoSum does not reproduce, an irrational square root, or a quotient that
# is no double; 'irrational' marks the last kinds that stay irrational under
# rational operations) or "uncertified" (no error-free proof is available:
# a library function such as exp() or tanh(), or an operation on two
# inexact numbers). A product or power of an inexact dyadic number (a
# product or sum of doubles) with a nonzero exact number keeps "inexact" (the
# odd part of a product of dyadic numbers is the product of their odd parts),
# and so does an irrational number times or over a nonzero exact number. A
# quotient of two doubles that is no double ('nondyadic', such as 1 / 3) is
# "inexact" itself, but any further operation on it is uncertified (1 / 3
# times 3 is a double), as is a quotient with an inexact dyadic operand.

# x 2^e computed in two steps, so that neither power of two over- or
# underflows on its own: exact wherever the result is a normal double (Inf
# above the range, a rounded subnormal or 0 below it).
.prior_exact_ldexp <- function(x, e){

  half <- trunc(e / 2)
  x * 2^half * 2^(e - half)
}

# The exact number of a double: its normalized mantissa 'm' (0.5 <= |m| < 1)
# and exponent 'e' (x = m 2^e exactly, also for a subnormal x); zero has
# m = 0. A nonfinite double is "uncertified".
.prior_exact_number <- function(x){

  if(!is.numeric(x) || length(x) != 1L || !is.finite(x)){
    return(list(status = "uncertified", m = NA_real_, e = NA_real_, irrational = FALSE))
  }
  if(x == 0){
    return(list(status = "exact", m = 0, e = 0, irrational = FALSE))
  }
  e <- floor(log2(abs(x))) + 1
  m <- .prior_exact_ldexp(x, -e)
  while(abs(m) >= 1){
    m <- m / 2
    e <- e + 1
  }
  while(abs(m) < 0.5){
    m <- m * 2
    e <- e - 1
  }
  list(status = "exact", m = m, e = e, irrational = FALSE)
}

# The exact product of two mantissas (0.25 <= |a b| < 1): the rounded product
# and its error by TwoProduct; no partial product leaves the normal range.
.prior_exact_two_product <- function(a, b){

  split <- function(v){
    scaled <- 134217729 * v
    high <- scaled - (scaled - v)
    c(high, v - high)
  }
  p <- a * b
  x <- split(a)
  y <- split(b)
  list(p = p, error = x[2L] * y[2L] - (((p - x[1L] * y[1L]) - x[2L] * y[1L]) - x[1L] * y[2L]))
}

# The status of an operation on two numbers that are not both exact: "inexact"
# where one is exact and nonzero and the other inexact (see above, 'zero' when
# the exact one is 0), "uncertified" otherwise.
.prior_exact_combined_status <- function(x, y){

  statuses <- c(x$status, y$status)
  if(any(statuses == "uncertified") || all(statuses == "inexact") ||
     isTRUE(x$nondyadic) || isTRUE(y$nondyadic)){
    return("uncertified")
  }
  "inexact"
}

.prior_exact_multiply <- function(x, y){

  if(identical(x$status, "exact") && x$m == 0 || identical(y$status, "exact") && y$m == 0){
    return(list(status = "exact", m = 0, e = 0, irrational = FALSE))
  }
  irrational <- isTRUE(x$irrational) || isTRUE(y$irrational)
  if(!identical(x$status, "exact") || !identical(y$status, "exact")){
    status <- .prior_exact_combined_status(x, y)
    m <- x$m * y$m
    e <- x$e + y$e
    if(is.finite(m) && m != 0 && abs(m) < 0.5){
      m <- 2 * m
      e <- e - 1
    }
    return(list(status = status, m = m, e = e, irrational = irrational && identical(status, "inexact")))
  }
  product <- .prior_exact_two_product(x$m, y$m)
  m <- product$p
  e <- x$e + y$e
  if(abs(m) < 0.5){
    m <- 2 * m
    e <- e - 1
  }
  list(status = if(product$error == 0) "exact" else "inexact", m = m, e = e, irrational = FALSE)
}

# x^n for an integer n (a double: no coercion to R's integer range, which
# ends below 2^31) by binary exponentiation, at most 2 log2(|n|) products (an
# inexact power stays inexact, see above); a negative n takes the reciprocal
# of x^|n|. An exponent beyond 2^53, where the exponent arithmetic itself is
# no longer exact, is not certified.
.prior_exact_power <- function(x, n){

  if(!is.finite(n) || n != round(n) || abs(n) > 2^53){
    return(list(status = "uncertified", m = NA_real_, e = NA_real_, irrational = FALSE))
  }
  if(n == 0){
    return(.prior_exact_number(1))
  }
  out <- NULL
  factor <- x
  remaining <- abs(n)
  repeat{
    if(remaining %% 2 == 1){
      out <- if(is.null(out)) factor else .prior_exact_multiply(out, factor)
    }
    remaining <- remaining %/% 2
    if(remaining == 0){
      break
    }
    factor <- .prior_exact_multiply(factor, factor)
  }
  if(identical(x$status, "exact") && !identical(out$status, "exact") && is.finite(out$m)){
    # a power of a double is dyadic: once a square or product is no double,
    # its odd part has more than 53 bits, and so has every later power
    out$status <- "inexact"
    out$irrational <- FALSE
  }
  if(n < 0) .prior_exact_divide(.prior_exact_number(1), out) else out
}

# x / y: for exact x and y, the rounded quotient of the mantissas is the
# exact one when its product with y's mantissa reproduces x's without error
# (TwoProduct); otherwise x / y is no double. Division by a power of two only
# shifts the exponent and keeps x's status.
.prior_exact_divide <- function(x, y){

  if(identical(y$status, "exact") && y$m == 0){
    return(list(status = "uncertified", m = NA_real_, e = NA_real_, irrational = FALSE))
  }
  if(identical(x$status, "exact") && x$m == 0){
    return(x)
  }
  if(identical(y$status, "exact") && abs(y$m) == 0.5){
    x$m <- x$m * sign(y$m)
    x$e <- x$e - y$e + 1
    return(x)
  }
  if(!identical(x$status, "exact") || !identical(y$status, "exact")){
    # an irrational numerator over an exact denominator stays irrational;
    # another inexact operand leaves the quotient uncertified
    irrational <- isTRUE(x$irrational) && identical(y$status, "exact")
    q <- x$m / y$m
    return(list(status = if(irrational) "inexact" else "uncertified", m = q, e = x$e - y$e,
                irrational = irrational))
  }
  q <- x$m / y$m
  check <- .prior_exact_two_product(y$m, q)
  e <- x$e - y$e
  exact <- check$p == x$m && check$error == 0
  while(abs(q) >= 1){
    q <- q / 2
    e <- e + 1
  }
  while(abs(q) < 0.5){
    q <- q * 2
    e <- e - 1
  }
  list(status = if(exact) "exact" else "inexact", m = q, e = e, irrational = FALSE, nondyadic = !exact)
}

# The square root of a nonnegative x: the rounded root of the mantissa (of 2m
# for an odd exponent) is exact when its square reproduces it without error;
# the root of a double that is not a double is irrational.
.prior_exact_sqrt <- function(x){

  if(!identical(x$status, "exact") || x$m < 0){
    return(list(status = "uncertified", m = NA_real_, e = NA_real_, irrational = FALSE))
  }
  if(x$m == 0){
    return(x)
  }
  odd <- x$e %% 2 != 0
  radicand <- if(odd) 2 * x$m else x$m
  e <- (x$e - odd) / 2
  root <- sqrt(radicand)
  check <- .prior_exact_two_product(root, root)
  exact <- check$p == radicand && check$error == 0
  if(root >= 1){
    root <- root / 2
    e <- e + 1
  }
  list(status = if(exact) "exact" else "inexact", m = root, e = e, irrational = !exact)
}

# x + y by TwoSum of their doubles: exact when its error is zero, and
# otherwise no double; a sum with an inexact operand is inexact when that
# operand is irrational and the other exact, and uncertified otherwise.
.prior_exact_add <- function(x, y){

  if(identical(x$status, "exact") && x$m == 0){
    return(y)
  }
  if(identical(y$status, "exact") && y$m == 0){
    return(x)
  }
  a <- .prior_exact_double(x)
  b <- .prior_exact_double(y)
  if(!identical(x$status, "exact") || !identical(y$status, "exact")){
    irrational <- (isTRUE(x$irrational) && identical(y$status, "exact")) ||
      (isTRUE(y$irrational) && identical(x$status, "exact"))
    out <- .prior_exact_number(a$value + b$value)
    out$status <- if(irrational) "inexact" else "uncertified"
    out$irrational <- irrational
    return(out)
  }
  if(!identical(a$status, "exact") || !identical(b$status, "exact")){
    out <- .prior_exact_number(a$value + b$value)
    out$status <- "uncertified"
    return(out)
  }
  total <- a$value + b$value
  if(!is.finite(total)){
    return(list(status = "uncertified", m = NA_real_, e = NA_real_, irrational = FALSE))
  }
  shift <- total - a$value
  error <- (a$value - (total - shift)) + (b$value - shift)
  out <- .prior_exact_number(total)
  if(error != 0){
    out$status <- "inexact"
  }
  out
}

# The double of an exact number and its status in double arithmetic: "exact"
# for a normal double (or 0), "overflow" beyond the range (value +-Inf: the
# image is beyond every finite value), "uncertified" below the normal range,
# and the number's own status otherwise (with its rounded double). The range
# is decided from the exact value m 2^e before rounding: 2^-1022 (1 - 2^-53)
# lies below the smallest normal double 2^-1022 and rounds up to it, so its
# double is not certified (its scaling |m| 2^(e + 1022) is exact near 1).
.prior_exact_double <- function(x){

  if(!is.finite(x$m) || !is.finite(x$e)){
    return(list(value = NA_real_, status = "uncertified"))
  }
  if(x$m == 0){
    return(list(value = 0, status = x$status))
  }
  if(x$e > 1024){
    return(list(value = sign(x$m) * Inf, status = "overflow"))
  }
  value <- .prior_exact_ldexp(x$m, x$e)
  if(!is.finite(value)){
    return(list(value = value, status = "overflow"))
  }
  if(.prior_exact_ldexp(abs(x$m), x$e + 1022) < 1){
    return(list(value = value, status = "uncertified"))
  }
  list(value = value, status = x$status)
}

# ---- exact images: expansions -------------------------------------------------

# A product of positive doubles and its excess over a power of a double are
# kept exactly as expansions (Shewchuk, 1997, Adaptive precision
# floating-point arithmetic and fast robust geometric predicates): sums of
# nonoverlapping doubles of increasing magnitude, whose sign is that of the
# largest term, with the power of two of the product kept apart (the doubles'
# normalized mantissas are multiplied, so that no term leaves the normal range
# for at most 16 factors). They decide on which side of an end that is no
# double (such as sqrt(42), the SD end of shares with k = 2, 3, 7) a double
# lies.

# a + b = s + error exactly (TwoSum, Knuth)
.prior_exact_two_sum <- function(a, b){

  s <- a + b
  bv <- s - a
  av <- s - bv
  list(s = s, error = (a - av) + (b - bv))
}

# The expansion of the product of the expansion 'terms' and the double 'b'
# (Shewchuk's Scale-Expansion, zero terms removed).
.prior_exact_expansion_scale <- function(terms, b){

  product <- .prior_exact_two_product(terms[1L], b)
  out <- product$error
  carry <- product$p
  for(term in terms[-1L]){
    product <- .prior_exact_two_product(term, b)
    low <- .prior_exact_two_sum(carry, product$error)
    high <- .prior_exact_two_sum(product$p, low$s)
    out <- c(out, low$error, high$error)
    carry <- high$s
  }
  out <- c(out, carry)
  out[out != 0]
}

# The expansion of the sum of the expansions 'e' and 'f' (Grow-Expansion by
# each term of 'f', zero terms removed).
.prior_exact_expansion_sum <- function(e, f){

  for(b in f){
    out <- numeric()
    carry <- b
    for(term in e){
      step <- .prior_exact_two_sum(carry, term)
      out <- c(out, step$error)
      carry <- step$s
    }
    e <- c(out, carry)
    e <- e[e != 0]
  }
  e
}

# The excess prod(values) - y^power (power 1 or 2) of the product of the
# positive doubles 'values' over the power of a double y > 0 (a function of
# y; the product's expansion is formed once): 'sign' (-1, 0 or 1, exact) and
# 'value' (its double, within 2 eps relative: the terms summed from the
# smallest). NULL when the expansion is unavailable (a value that is not a
# positive double, more than 16 values) or y lies outside 2^(+-512) of the
# product's power of two.
.prior_exact_power_excess <- function(values, power){

  product <- .prior_exact_product_expansion(values)
  if(is.null(product)){
    return(NULL)
  }
  terms <- product$terms
  scaling <- product$scaling
  force(power)
  function(y){
    if(!is.finite(y) || y <= 0){
      return(NULL)
    }
    number <- .prior_exact_number(y)
    shift <- power * number$e - scaling
    if(abs(shift) > 512){
      return(NULL)
    }
    own <- if(power == 2L){
      square <- .prior_exact_two_product(number$m, number$m)
      c(square$error, square$p)
    }else{
      number$m
    }
    difference <- .prior_exact_expansion_sum(terms, -.prior_exact_ldexp(own[own != 0], shift))
    if(length(difference) == 0L){
      return(list(sign = 0, value = 0))
    }
    list(sign = sign(difference[length(difference)]),
         value = .prior_exact_ldexp(sum(difference), scaling))
  }
}

# The product of the positive doubles 'values' as the expansion 'terms' of the
# product of their mantissas times 2^'scaling' (at most 16 values, so that no
# term leaves the normal range); NULL otherwise.
.prior_exact_product_expansion <- function(values){

  if(length(values) == 0L || length(values) > 16L || any(!is.finite(values) | values <= 0)){
    return(NULL)
  }
  terms <- 1
  scaling <- 0
  for(value in values){
    number <- .prior_exact_number(value)
    terms <- .prior_exact_expansion_scale(terms, number$m)
    scaling <- scaling + number$e
  }
  list(terms = terms, scaling = scaling)
}

# The difference prod(x) - prod(y) of two products of positive doubles
# (.prior_exact_product_expansion()): its exact 'sign' and its double 'value'
# (within 2 eps relative). The expansion with the smaller power of two is
# scaled up to the other's, so that none of its terms underflows. NULL when
# an expansion is unavailable.
.prior_exact_product_difference <- function(x, y){

  if(is.null(x) || is.null(y)){
    return(NULL)
  }
  shift <- y$scaling - x$scaling
  if(abs(shift) > 512){
    # the mantissa products lie in [2^-16, 1): the larger power decides
    value <- .prior_exact_ldexp(sum(x$terms), x$scaling) - .prior_exact_ldexp(sum(y$terms), y$scaling)
    return(list(sign = if(shift > 0) -1 else 1, value = value))
  }
  difference <- if(shift >= 0){
    .prior_exact_expansion_sum(x$terms, -.prior_exact_ldexp(y$terms, shift))
  }else{
    .prior_exact_expansion_sum(.prior_exact_ldexp(x$terms, -shift), -y$terms)
  }
  if(length(difference) == 0L){
    return(list(sign = 0, value = 0))
  }
  list(sign = sign(difference[length(difference)]),
       value = .prior_exact_ldexp(sum(difference), min(x$scaling, y$scaling)))
}

# The neighbouring double of a positive normal double x in the 'direction'
# (+1 above, -1 below): x +- one unit in its last place (half a unit below a
# power of two).
.prior_exact_adjacent <- function(x, direction){

  number <- .prior_exact_number(x)
  step <- if(direction < 0 && number$m == 0.5) 2^-54 else 2^-53
  .prior_exact_ldexp(number$m + sign(direction) * step, number$e)
}

# The exact number a + sum_i b_i e_i of the doubles a, b and e as an
# expansion (see above): TwoProduct of the mantissas of each b_i and e_i
# scaled back by their exponents, grown by a. NULL where a term would leave
# the normal range (no exact decision is made there).
.prior_exact_affine_expansion <- function(a, b, e){

  if(!all(is.finite(c(a, b, e))) || abs(a) > 2^1000 || (a != 0 && !.prior_density_full_precision(a))){
    return(NULL)
  }
  terms <- numeric()
  for(i in seq_along(b)){
    if(b[i] == 0 || e[i] == 0){
      next
    }
    x <- .prior_exact_number(b[i])
    y <- .prior_exact_number(e[i])
    scaling <- x$e + y$e
    if(abs(scaling) > 900){
      return(NULL)
    }
    product <- .prior_exact_two_product(x$m, y$m)
    parts <- .prior_exact_ldexp(c(product$error, product$p), scaling)
    terms <- .prior_exact_expansion_sum(terms, parts[parts != 0])
  }
  .prior_exact_expansion_sum(terms, a[a != 0])
}

# Whether the positive normal double x has an even last bit of its
# significand: of the two doubles next to a midpoint, the one that
# round-to-nearest (ties to even) takes and so the double nearest to the
# midpoint (.prior_exact_expansion_position()).
.prior_exact_even <- function(x){

  (.prior_exact_number(abs(x))$m * 2^53) %% 2 == 0
}

# The position of the double 'value' against the exact number with the
# expansion 'expansion': 'sign' of their difference value - number (-1, 0 or
# 1, exact) and whether 'value' is the double nearest to the number
# ('nearest', its rounding: of the two doubles next to a midpoint the even
# one, .prior_exact_even(); 2 is the double nearest to 2 + 2^-52, and
# 2 + 2^-51 lies outside an end there). A value that is not a normal double
# is no nearest double.
.prior_exact_expansion_position <- function(expansion, value){

  difference <- .prior_exact_expansion_sum(expansion, -value)
  if(length(difference) == 0L){
    return(list(sign = 0, nearest = TRUE))
  }
  above <- sign(difference[length(difference)])
  if(!.prior_density_full_precision(value)){
    return(list(sign = -above, nearest = FALSE))
  }
  neighbour <- if(value > 0) .prior_exact_adjacent(value, above) else -.prior_exact_adjacent(-value, -above)
  half <- abs(neighbour - value) / 2
  excess <- .prior_exact_expansion_sum(above * difference, -half)
  list(sign = -above, nearest = if(length(excess) == 0L) .prior_exact_even(value) else excess[length(excess)] < 0)
}

# The position of the double 'value' against the integer power b^n of a
# positive double b, or of the product b of several (b = c(s, x) for (s x)^n),
# with 1 <= |n| and at most 15 factors in all (length(b) |n|), as
# .prior_exact_expansion_position(): for
# n > 0 against the expansion of the product b^n; for n = -k from the sign of
# value b^k - 1 (the sign of value - b^-k) and the comparison of its size with
# h b^k, where h is half the gap from value to its neighbour toward the power
# (|value - b^-k| <= h exactly where |value b^k - 1| <= h b^k). NULL where a
# value is no positive normal double or an expansion leaves the normal range
# (no decision).
.prior_exact_power_position <- function(b, n, value){

  if(!.prior_density_full_precision(value) || value <= 0){
    return(NULL)
  }
  absolute <- function(values){
    product <- .prior_exact_product_expansion(values)
    if(is.null(product) || abs(product$scaling) > 900){
      return(NULL)
    }
    terms <- .prior_exact_ldexp(product$terms, product$scaling)
    if(all(.prior_density_full_precision(terms))) terms
  }
  if(n > 0){
    power <- absolute(rep(b, n))
    return(if(!is.null(power)) .prior_exact_expansion_position(power, value))
  }
  scaled <- absolute(c(value, rep(b, -n)))
  if(is.null(scaled)){
    return(NULL)
  }
  difference <- .prior_exact_expansion_sum(scaled, -1)
  if(length(difference) == 0L){
    return(list(sign = 0, nearest = TRUE))
  }
  side <- sign(difference[length(difference)])
  half <- abs(value - .prior_exact_adjacent(value, -side)) / 2
  gap <- absolute(c(half, rep(b, -n)))
  if(is.null(gap)){
    return(NULL)
  }
  excess <- .prior_exact_expansion_sum(side * difference, -gap)
  list(sign = side, nearest = if(length(excess) == 0L) .prior_exact_even(value) else excess[length(excess)] < 0)
}

# The position of the double 'value' against the integer power E^n of the
# exact positive number E = offset + scale L of the doubles offset, scale
# and L, with 1 <= |n| <= 4, as .prior_exact_power_position(): E^k from
# exact products of expansions (Scale-Expansion of each term, summed), for
# n > 0 the expansion of E^n, for n = -k the sign of value E^k - 1 and its
# size against h E^k. The double-double enclosure of E^n cannot decide a
# value next to a midpoint between doubles: (0.7 + 3 * 1.1)^2 =
# 16 + 2^-49 + 2^-104 lies 2^-104 above the midpoint between 16 and
# 16 + 2^-48, within the enclosure's radius. Each product is of terms within
# [2^-400, 2^400], where TwoProduct is exact; NULL where a value is no
# positive normal double, E is not positive, or a term leaves that range (no
# decision).
.prior_exact_affine_power_position <- function(offset, scale, L, n, value){

  if(!.prior_density_full_precision(value) || value <= 0 || !is.finite(n) || n != round(n) ||
     abs(n) < 1 || abs(n) > 4){
    return(NULL)
  }
  base <- .prior_exact_affine_expansion(offset, scale, L)
  if(is.null(base) || length(base) == 0L || base[length(base)] <= 0){
    return(NULL)
  }
  multiply <- function(x, y){
    if(is.null(x) || is.null(y) || any(abs(c(x, y)) < 2^-400 | abs(c(x, y)) > 2^400)){
      return(NULL)
    }
    out <- numeric()
    for(term in y){
      out <- .prior_exact_expansion_sum(out, .prior_exact_expansion_scale(x, term))
    }
    out
  }
  power <- base
  for(j in seq_len(abs(n) - 1L)){
    power <- multiply(power, base)
  }
  if(is.null(power)){
    return(NULL)
  }
  if(n > 0){
    return(.prior_exact_expansion_position(power, value))
  }
  scaled <- multiply(power, value)
  if(is.null(scaled)){
    return(NULL)
  }
  difference <- .prior_exact_expansion_sum(scaled, -1)
  if(length(difference) == 0L){
    return(list(sign = 0, nearest = TRUE))
  }
  side <- sign(difference[length(difference)])
  gap <- multiply(power, abs(value - .prior_exact_adjacent(value, -side)) / 2)
  if(is.null(gap)){
    return(NULL)
  }
  excess <- .prior_exact_expansion_sum(side * difference, -gap)
  list(sign = side, nearest = if(length(excess) == 0L) .prior_exact_even(value) else excess[length(excess)] < 0)
}

# The position of the double 'value' against the square root of the exact
# positive number offset + scale L of the doubles offset, scale and L (the
# double L itself by default), as .prior_exact_expansion_position(): the sign
# of value^2 - offset - scale L (the sign of value - sqrt(offset + scale L)),
# and 'nearest' where the root does not lie beyond the midpoint m = value - s h
# between value and its neighbour toward it (s that sign, h half the gap),
# from the sign of m^2 - offset - scale L = value^2 - 2 s h value + h^2 -
# offset - scale L, whose products are exact. NULL where a value is no
# positive normal double, the number is not positive, or a product leaves the
# normal range (no decision).
.prior_exact_root_position <- function(L, value, offset = 0, scale = 1){

  if(!.prior_density_full_precision(value) || value <= 0 || !all(is.finite(c(L, offset, scale)))){
    return(NULL)
  }
  end <- .prior_exact_affine_expansion(offset, scale, L)
  if(is.null(end) || length(end) == 0L || end[length(end)] <= 0){
    return(NULL)
  }
  # value^2 - offset - scale L plus the products of 'b' and 'e'
  square <- function(b = numeric(), e = numeric()){
    .prior_exact_affine_expansion(-offset, c(value, -scale, b), c(value, L, e))
  }
  difference <- square()
  if(is.null(difference)){
    return(NULL)
  }
  if(length(difference) == 0L){
    return(list(sign = 0, nearest = TRUE))
  }
  side <- sign(difference[length(difference)])
  h <- abs(value - .prior_exact_adjacent(value, -side)) / 2
  midpoint <- square(c(-2 * side * h, h), c(value, h))
  if(is.null(midpoint)){
    return(NULL)
  }
  beyond <- if(length(midpoint) == 0L) 0 else sign(midpoint[length(midpoint)])
  list(sign = side, nearest = side * beyond < 0 || (beyond == 0 && .prior_exact_even(value)))
}

# The largest positive double y whose 'excess' (.prior_exact_power_excess())
# is positive, searched from the double 'guess' (within a few units in the
# last place of it, at most 4096 steps); NULL when the excess is unavailable.
.prior_exact_largest_below <- function(guess, excess){

  if(is.null(excess) || !is.finite(guess) || guess <= 0){
    return(NULL)
  }
  y <- guess
  for(step in seq_len(4096L)){
    above <- excess(y)
    if(is.null(above)){
      return(NULL)
    }
    if(above$sign > 0){
      break
    }
    y <- .prior_exact_adjacent(y, -1)
  }
  if(above$sign <= 0){
    return(NULL)
  }
  for(step in seq_len(4096L)){
    up <- .prior_exact_adjacent(y, 1)
    next_excess <- excess(up)
    if(is.null(next_excess) || next_excess$sign <= 0){
      return(y)
    }
    y <- up
  }
  NULL
}

# ---- exact images: forms ------------------------------------------------------

# The form of an image: offset + prod(base^(halves / 2)) over declared
# doubles 'base' with integer-valued 'halves' (doubles, so that the power
# 2^31 of X has the halves 2^32; q sqrt(k): q with 2, k with 1; the variance
# q^2 k: q with 4, k with 2), and the 'offset' an exact number; a
# form without bases is its offset (a double: .prior_exact_form(x)).
# 'status' "uncertified" marks a form that no error-free arithmetic reaches
# (an exponential or tanh image, a power of an image with an offset that is
# not exact).
.prior_exact_form <- function(offset = 0, base = numeric(), halves = integer(), status = "certifiable"){

  list(offset = if(is.list(offset)) offset else .prior_exact_number(offset),
       base = as.numeric(base), halves = as.numeric(halves), status = status)
}

.prior_exact_form_uncertified <- function(){
  .prior_exact_form(status = "uncertified")
}

# The exact number of a form (see above): its product part from the integer
# powers of the bases, times the square root of the product of the bases
# with odd halves, over the same for negative halves, plus the offset.
.prior_exact_form_number <- function(form){

  if(!identical(form$status, "certifiable") || length(form$base) != length(form$halves) ||
     any(!is.finite(form$base)) ||
     any(!is.finite(form$halves) | abs(form$halves) > 2^53)){
    return(list(status = "uncertified", m = NA_real_, e = NA_real_, irrational = FALSE))
  }
  if(length(form$base) == 0L){
    return(form$offset)
  }
  one <- .prior_exact_number(1)
  parts <- list(numerator = one, denominator = one, root_numerator = one, root_denominator = one)
  for(i in seq_along(form$base)){
    h <- form$halves[i]
    if(h == 0L){
      next
    }
    base <- .prior_exact_number(form$base[i])
    if(abs(h) %% 2L == 1L && form$base[i] < 0){
      return(list(status = "uncertified", m = NA_real_, e = NA_real_, irrational = FALSE))
    }
    side <- if(h > 0L) "numerator" else "denominator"
    power <- abs(h) %/% 2L
    if(power > 0L){
      parts[[side]] <- .prior_exact_multiply(parts[[side]], .prior_exact_power(base, power))
    }
    if(abs(h) %% 2L == 1L){
      root <- paste0("root_", side)
      parts[[root]] <- .prior_exact_multiply(parts[[root]], base)
    }
  }
  numerator <- .prior_exact_multiply(parts$numerator, .prior_exact_sqrt(parts$root_numerator))
  denominator <- .prior_exact_multiply(parts$denominator, .prior_exact_sqrt(parts$root_denominator))
  .prior_exact_add(form$offset, .prior_exact_divide(numerator, denominator))
}

# The certified double of a form: 'value' (NA when unavailable) and 'status'
# ("exact", "inexact", "uncertified" or "overflow"; .prior_exact_double()).
.prior_exact_form_value <- function(form){

  .prior_exact_double(.prior_exact_form_number(form))
}

# The form of the image of a form under a named transformation in the units
# of its output: 'lin' maps a + b (offset + P) to (a + b offset) + b P;
# 'exp_lin' with a = 0 and b a multiple of 1/2 raises P to the power b
# (the halves times b, from the form's certified double when its halves do not
# divide or it has an offset); every other image is uncertified.
.prior_exact_form_transform <- function(form, transformation, arguments){

  if(!identical(form$status, "certifiable") || !is.character(transformation) ||
     length(transformation) != 1L || is.null(arguments)){
    return(.prior_exact_form_uncertified())
  }
  if(identical(transformation, "lin")){
    b <- .prior_exact_number(arguments$b)
    offset <- .prior_exact_add(.prior_exact_number(arguments$a), .prior_exact_multiply(b, form$offset))
    if(length(form$base) == 0L){
      return(.prior_exact_form(offset))
    }
    return(list(offset = offset, base = c(arguments$b, form$base), halves = c(2L, form$halves),
                status = "certifiable"))
  }
  if(!identical(transformation, "exp_lin") || arguments$a != 0 || !is.finite(arguments$b) ||
     2 * arguments$b != round(2 * arguments$b)){
    return(.prior_exact_form_uncertified())
  }
  doubled <- round(2 * arguments$b)
  offset_zero <- identical(form$offset$status, "exact") && form$offset$m == 0
  halves <- form$halves * doubled
  if(any(!is.finite(halves) | abs(halves) > 2^53) || abs(doubled) > 2^53){
    # an exponent too large to certify: the corner stays uncertified
    return(.prior_exact_form_uncertified())
  }
  if(offset_zero && all(halves %% 2 == 0)){
    return(.prior_exact_form(0, form$base, halves %/% 2L))
  }
  value <- .prior_exact_form_value(form)
  if(!identical(value$status, "exact") || value$value <= 0){
    return(.prior_exact_form_uncertified())
  }
  .prior_exact_form(0, value$value, doubled)
}

# ---- corner records ---------------------------------------------------------

# Corner records: the double 'value' of each image in the route's units, its
# certificate 'status' (.prior_exact_double()), its 'origin' in the units of
# a transformation's source (the value itself for a leaf) with that image's
# 'origin_status', and its exact 'form' (.prior_exact_form()).
.prior_corner_records <- function(value = numeric(), status = character(), origin = value,
                                  origin_status = status, form = list()){

  list(value = as.numeric(value), status = as.character(status), origin = as.numeric(origin),
       origin_status = as.character(origin_status), form = form)
}

.prior_corner_records_bind <- function(parts){

  out <- .prior_corner_records()
  for(part in parts){
    for(field in c("value", "status", "origin", "origin_status")){
      out[[field]] <- c(out[[field]], part[[field]])
    }
    out$form <- c(out$form, part$form)
  }
  out
}

.prior_corner_records_take <- function(records, keep){

  .prior_corner_records(records$value[keep], records$status[keep], records$origin[keep],
                        records$origin_status[keep], records$form[keep])
}

# The record of the image with exact 'form', whose double in ordinary
# arithmetic is 'fallback': the certified double where the image is exact,
# the fallback otherwise.
.prior_corner_record <- function(form, fallback){

  certified <- .prior_exact_form_value(form)
  value <- if(identical(certified$status, "exact")) certified$value else fallback
  .prior_corner_records(value, certified$status, form = list(form))
}

# The worst certificate among 'status': "uncertified" before "inexact" before
# "exact" (an overflowing image is no corner and does not enter).
.prior_corner_worst_status <- function(status){

  if(any(status == "uncertified")) "uncertified" else if(any(status == "inexact")) "inexact" else "exact"
}

# The candidate corners of a route in its output units (corner records; only
# finite nonzero images: an image that overflows is no corner, and one that
# is zero or underflows never enters a proximity comparison).
.prior_density_route_corners <- function(route){

  records <- switch(
    route$type,
    "scale_product" = {
      corners <- .prior_scale_product_corners(route$spec)
      .prior_corner_records(corners$value, corners$status, form = corners$form)
    },
    "scalar" = if(isTRUE(route$bound_images)) .prior_density_route_scalar_corners(route) else .prior_corner_records(),
    "beta_product_power" = if(is.null(route$spec$top_form)) .prior_corner_records() else
      .prior_corner_record(route$spec$top_form, route$spec$top),
    "mixture" = .prior_corner_records_bind(lapply(route$components[route$weights > 0],
                                                  .prior_density_route_corners)),
    "transform" = .prior_density_route_transform_corners(route),
    .prior_corner_records()
  )
  keep <- !is.na(records$value) & is.finite(records$value) & records$value != 0 & records$status != "overflow"
  .prior_corner_records_take(records, keep)
}

# The images offset + scale * q of the finite nonzero truncation bounds q of a
# scalar leaf's prior (a continuous scale prior times a positive point
# multiplier of an allocation).
.prior_density_route_scalar_corners <- function(route){

  bounds <- unlist(.prior_density_route_prior_bounds(route$prior), use.names = FALSE)
  bounds <- unique(bounds[is.finite(bounds) & bounds != 0])
  if(!is.null(route$source_transform) || length(bounds) == 0L){
    return(.prior_corner_records())
  }
  .prior_corner_records_bind(lapply(bounds, function(bound){
    .prior_corner_record(.prior_exact_form(route$offset, c(route$scale, bound), c(2L, 2L)),
                         route$offset + route$scale * bound)
  }))
}

# The corners of the source of a transformation in the transformation's
# units: the image of each source corner's exact form
# (.prior_exact_form_transform(); q^2 k for the variance of the SD q sqrt(k),
# not the square of its double), and the rounded image of its double where
# the image is not exact.
.prior_density_route_transform_corners <- function(route){

  source <- .prior_density_route_corners(route$source)
  arguments <- .prior_density_route_transform_arguments(route)
  n <- length(source$value)
  if(n == 0L){
    return(source)
  }
  records <- lapply(seq_len(n), function(i){
    form <- if(is.null(arguments)) .prior_exact_form_uncertified() else
      .prior_exact_form_transform(source$form[[i]], route$transformation, arguments)
    fallback <- if(is.null(arguments)) NA_real_ else
      suppressWarnings(.density.prior_transformation_x(source$value[i], route$transformation, arguments))
    record <- .prior_corner_record(form, fallback)
    record$origin <- source$value[i]
    record$origin_status <- source$status[i]
    record
  })
  .prior_corner_records_bind(records)
}

# The arguments of a named transformation route (NULL for another).
.prior_density_route_transform_arguments <- function(route){

  if(is.character(route$transformation) && length(route$transformation) == 1L){
    .prior_density_ordinate_transform_arguments(route$transformation, route$arguments)
  }
}

# Whether a transformation route is decreasing ('lin' or 'exp_lin' with a
# negative b).
.prior_density_route_transform_decreasing <- function(route){

  arguments <- .prior_density_route_transform_arguments(route)
  !is.null(arguments) && route$transformation %in% c("lin", "exp_lin") && arguments$b < 0
}

# ---- support pieces of the complete law ------------------------------------------

# The support ends of the continuous pieces of a route, one per leaf: 'lower'
# and 'upper' corner records (aligned; -Inf and Inf where unbounded) with
# the ends' certificates in the route's units: the images of a scalar leaf's
# truncation bounds and of a scale product's corners, the end t sqrt(k) of a
# point scale times shares, mapped through transformations by their exact
# forms; the support hull of other leaves (doubles, not images of bounds);
# atoms have none.
.prior_density_route_support_ends <- function(route){

  plain <- function(values){
    .prior_corner_records(values, rep("exact", length(values)),
                          form = lapply(values, function(value) .prior_exact_form(value)))
  }
  leaf <- function(lower, upper) list(lower = lower, upper = upper)
  switch(
    route$type,
    "atom" = leaf(.prior_corner_records(), .prior_corner_records()),
    "mixture" = {
      parts <- lapply(route$components[route$weights > 0], .prior_density_route_support_ends)
      leaf(.prior_corner_records_bind(lapply(parts, `[[`, "lower")),
           .prior_corner_records_bind(lapply(parts, `[[`, "upper")))
    },
    "transform" = .prior_density_route_transform_support_ends(route),
    "scale_product" = .prior_scale_product_support_ends(route$spec),
    "beta_product_power" = leaf(
      plain(0),
      if(is.null(route$spec$top_form)) plain(route$spec$top) else
        .prior_corner_record(route$spec$top_form, route$spec$top)
    ),
    "scalar" = {
      hull <- .prior_density_route_hull(route)
      bounds <- unlist(.prior_density_route_prior_bounds(route$prior), use.names = FALSE)
      bounds <- unique(bounds[is.finite(bounds) & bounds != 0])
      end <- function(value){
        if(!is.finite(value) || !is.null(route$source_transform)){
          return(plain(value))
        }
        for(bound in bounds){
          if(route$offset + route$scale * bound == value){
            return(.prior_corner_record(.prior_exact_form(route$offset, c(route$scale, bound), c(2L, 2L)), value))
          }
        }
        plain(value)
      }
      leaf(end(hull[1L]), end(hull[2L]))
    },
    {
      hull <- .prior_density_route_hull(route)
      leaf(plain(hull[1L]), plain(hull[2L]))
    }
  )
}

# The support ends of a transformation: the source's ends mapped by their
# exact forms (and by the rounded map where not exact; an end the map does not
# reach is infinite), swapped by a decreasing map.
.prior_density_route_transform_support_ends <- function(route){

  source <- .prior_density_route_support_ends(route$source)
  arguments <- .prior_density_route_transform_arguments(route)
  map <- function(records, fill){
    n <- length(records$value)
    if(n == 0L){
      return(records)
    }
    .prior_corner_records_bind(lapply(seq_len(n), function(i){
      value <- records$value[i]
      mapped <- if(is.null(arguments)) NA_real_ else
        suppressWarnings(.density.prior_transformation_x(value, route$transformation, arguments))
      if(is.na(mapped)){
        return(.prior_corner_records(fill, "exact", form = list(.prior_exact_form_uncertified())))
      }
      if(!is.finite(value) || !is.finite(mapped)){
        return(.prior_corner_records(mapped, "exact", form = list(.prior_exact_form_uncertified())))
      }
      .prior_corner_record(.prior_exact_form_transform(records$form[[i]], route$transformation, arguments), mapped)
    }))
  }
  lower <- map(source$lower, -Inf)
  upper <- map(source$upper, Inf)
  if(.prior_density_route_transform_decreasing(route)){
    return(list(lower = upper, upper = lower))
  }
  list(lower = lower, upper = upper)
}

# The support intervals of the continuous pieces of a route, one row (lower,
# upper) per leaf (.prior_density_route_support_ends()).
.prior_density_route_support_intervals <- function(route){

  ends <- .prior_density_route_support_ends(route)
  lower <- ends$lower$value
  upper <- ends$upper$value
  cbind(pmin(lower, upper), pmax(lower, upper))
}

# Whether the support of the complete law reaches 'value' from below and from
# above: a support interval of a piece with its lower end below the value
# and its upper end at or above it (and the reverse).
.prior_density_route_local_support <- function(route, value){

  intervals <- .prior_density_route_support_intervals(route)
  list(
    below = any(intervals[, 1L] < value & intervals[, 2L] >= value),
    above = any(intervals[, 1L] <= value & intervals[, 2L] > value)
  )
}

# ---- ordinates at and next to corners ----------------------------------------

# The refusal of an ordinate at or next to an image of a truncation bound with
# a numerical condition: 'inexact', the double of (or a double within the
# rounding of) an image certified not to be a double; 'uncertified', the same
# for an image that error-free arithmetic does not certify; 'rounded', a
# value whose inverse transformation reaches the source only after a rounding
# that leaves the side of a corner open; 'sides', one-sided limits that do not
# agree to the tolerance of exact ordinates (a jump; 'sides' describes them)
# or a side whose limit is not resolved, inside the support of the complete
# law.
.prior_density_corner_refusal <- function(value, method, provenance, cause, sides = NULL,
                                          display = NA_real_){

  reason <- switch(
    cause,
    "inexact" = paste0(
      "The requested value is the double nearest to, or within the rounding of, the image of a truncation ",
      "bound of the scale prior, which is certified not to be a double, so the side of the density's jump there is open"
    ),
    "uncertified" = paste0(
      "The requested value is the double of, or within the rounding of, the image of a truncation bound of the ",
      "scale prior, which could not be certified in double arithmetic (no error-free proof of its value), ",
      "so the side of the density's jump there is open"
    ),
    "rounded" = paste0(
      "The image of a truncation bound of the scale prior is next to the requested value, and its inverse ",
      "transformation reaches the source only after rounding, which leaves the side of the density's jump open"
    ),
    "sides" = paste0(
      if(any(sides == "not resolved")) "The prior density is not classified at the requested value" else
        "The prior density jumps at the requested value",
      ", an image of a truncation bound of the scale prior inside the support of the complete law: its ",
      "one-sided limits are ", sides[1L], " below and ", sides[2L], " above",
      if(any(sides == "not resolved")) ", so it has no established single value there" else
        paste0(", which do not agree within the tolerance of exact ordinates (a relative 1e-4 with their ",
               "error estimates), so it has no single value there")
    )
  )
  condition <- tryCatch(
    .prior_numerical_signal("bound image", "allocation product", "full precision", 1L, reason, error = TRUE),
    BayesTools_numerical_condition = function(condition) condition
  )
  provenance$numerical_condition <- condition
  if(is.finite(display)){
    provenance$display_value <- display
  }
  if(identical(cause, "sides")){
    return(.prior_density_ordinate_result(
      value = value, behavior = "unknown", log_density = NA_real_, exact = FALSE,
      method = method, reason = paste0(reason, "."), provenance = provenance
    ))
  }
  # the side of the image is open, so the value's behaviour is not
  # established ("unknown", as .prior_density_ordinate_imprecise() describes)
  .prior_density_ordinate_imprecise(value, paste0("The ordinate at an image of a truncation bound (", reason, ")"),
                                    method, provenance, behavior = "unknown")
}

# The ordinate of a mixture or transformation route at a value that is the
# double of one of its candidate corners (.prior_density_route_corners()),
# NULL at other values: refused where an image at or within the rounding band
# of the value is not exact, and otherwise classified from the one-sided
# limits of the complete law there and its local support.
.prior_density_route_corner_ordinate <- function(route, value){

  if(!is.numeric(value) || length(value) != 1L || !is.finite(value)){
    return(NULL)
  }
  corners <- .prior_density_route_corners(route)
  matched <- corners$value == value
  if(!any(matched)){
    return(NULL)
  }
  method <- if(identical(route$type, "transform")) "named_transform" else "finite_mixture"
  provenance <- list(kind = "bound_image", structural_regularity = "bound_image_limit")
  near <- matched | abs(value - corners$value) <= .prior_density_route_corner_band(route, corners$value)
  status <- .prior_corner_worst_status(corners$status[near])
  if(!identical(status, "exact")){
    return(.prior_density_corner_refusal(value, method, provenance, status))
  }
  .prior_density_route_corner_rule(.prior_density_route_one_sided(route, value),
                                   .prior_density_route_local_support(route, value), value, method)
}

# The ordinate of a scalar leaf with bound images or of a transformation at a
# value next to one of its candidate corners (within the rounding band,
# .prior_density_route_corner_band(); a scalar leaf also at its own corners),
# NULL elsewhere. A value at or within the band of an image that is not exact
# is refused (the side of that image is open). Next to exact images the side
# is known (the comparison with an exact image is exact): a value outside
# every support interval of the route's complete law
# (.prior_density_route_support_ends()) is outside the support, where the
# density is zero, when every support end within the band is exact (an end of
# one piece inside the support of the complete law certifies nothing: the
# mixture of U(1, 2) and U(1, 2 + 2^-49) doubled has the density
# 0.24999999999999956 at 4 + 2^-50); a scalar leaf's own support is its
# complete law. Inside the support, the scalar leaf's inverse map keeps the
# side (it counts a double next to an end as that end only inside the
# support), and a transformation keeps it where the source value of its
# rounded inverse lies on the side of each exact source corner that the
# value lies on of its image, or is that corner itself with an exact regular
# ordinate there (continuous, or the inward limit at an end, the value lying
# inside: the variance 1 - 2^-53 of T sqrt(S), T ~ U(1, 2), S ~ U(0, 1), whose
# square root rounds to 1); otherwise (the source value across the corner, or
# at a jump, pole or zero limit) the value is refused. Routes without images
# of truncation bounds are not affected.
.prior_density_route_corner_neighbourhood <- function(route, value){

  if(!is.numeric(value) || length(value) != 1L || !is.finite(value)){
    return(NULL)
  }
  corners <- .prior_density_route_corners(route)
  if(length(corners$value) == 0L){
    return(NULL)
  }
  scalar <- identical(route$type, "scalar")
  near <- abs(value - corners$value) <= .prior_density_route_corner_band(route, corners$value)
  ends <- .prior_density_route_support_ends(route)
  end_values <- c(ends$lower$value, ends$upper$value)
  end_status <- c(ends$lower$status, ends$upper$status)
  candidate <- !scalar & is.finite(end_values) & end_values != 0
  near_end <- candidate
  near_end[candidate] <- abs(value - end_values[candidate]) <=
    .prior_density_route_corner_band(route, end_values[candidate])
  if(!any(near) && !any(near_end)){
    return(NULL)
  }
  method <- if(identical(route$type, "transform")) "named_transform" else "scalar_affine"
  provenance <- list(kind = "bound_image", structural_regularity = "bound_image_neighbourhood")
  status <- .prior_corner_worst_status(corners$status[near])
  if(!identical(status, "exact")){
    return(.prior_density_corner_refusal(value, method, provenance, status))
  }
  lower <- pmin(ends$lower$value, ends$upper$value)
  upper <- pmax(ends$lower$value, ends$upper$value)
  if(!any(lower <= value & value <= upper)){
    status <- .prior_corner_worst_status(end_status[near_end])
    if(!identical(status, "exact")){
      return(.prior_density_corner_refusal(value, method, provenance, status))
    }
    return(.prior_density_ordinate_result(
      value = value, behavior = "zero", log_density = -Inf, exact = TRUE, method = method,
      reason = "The requested value is outside the prior support.", provenance = provenance
    ))
  }
  if(scalar || !any(near)){
    return(NULL)
  }
  source_value <- .prior_density_route_transform_source_value(route, value)
  if(is.null(source_value) || !is.finite(source_value)){
    return(.prior_density_corner_refusal(value, method, provenance, "rounded"))
  }
  direction <- if(.prior_density_route_transform_decreasing(route)) -1 else 1
  exact_origin <- near & corners$origin_status == "exact"
  crossed <- exact_origin & sign(source_value - corners$origin) != direction * sign(value - corners$value)
  if(any(crossed & source_value != corners$origin)){
    return(.prior_density_corner_refusal(value, method, provenance, "rounded"))
  }
  if(any(crossed)){
    # the source value is the exact source corner itself: its ordinate is the
    # density next to it on either side where it is an exact regular value
    # (a continuous corner, or the inward limit at an end of a value inside)
    at_corner <- .prior_density_route_ordinate(route$source, source_value)
    if(!isTRUE(at_corner$exact) || !identical(at_corner$behavior, "regular") || !is.finite(at_corner$log_density)){
      return(.prior_density_corner_refusal(value, method, provenance, "rounded"))
    }
  }
  NULL
}

# The source value of a transformation's ordinate at 'value': a support end
# of the source where the value is its exact image or the double nearest to
# its rounded image (.prior_density_ordinate_end_match()), and otherwise the
# inverse map as .prior_density_ordinate_named_transform() takes it (NULL
# where it has none).
.prior_density_route_transform_source_value <- function(route, value){

  arguments <- .prior_density_route_transform_arguments(route)
  if(is.null(arguments) || !route$transformation %in% c("lin", "exp", "exp_lin", "tanh")){
    return(NULL)
  }
  ends <- .prior_density_route_ends(route$source)
  match <- .prior_density_ordinate_end_match(
    .prior_density_ordinate_source_end_images(ends, route$transformation, arguments),
    route$transformation, arguments, value
  )
  if(!is.null(match) && match$relation %in% c("end", "nearest")){
    return(match$source)
  }
  suppressWarnings(switch(
    route$transformation,
    "lin"     = if(arguments$b != 0) (value - arguments$a) / arguments$b,
    "exp"     = log(value),
    "tanh"    = atanh(value),
    "exp_lin" = if(arguments$b != 0 && value > 0) exp((log(value) - arguments$a) / arguments$b)
  ))
}

# The half-width of the band around a corner within which the inverse map of a
# value can round to the other side of the corner: 16 units of eps of the
# corner and of the offset of an affine map, and for the logarithmic maps
# ('exp', 'exp_lin', 'tanh') also of the logarithm of the corner and the
# location a, which the inverse map adds in log units; 16 units of eps of the
# corner for a mixture (its leaves' own roundings).
.prior_density_route_corner_band <- function(route, corner){

  eps <- .Machine$double.eps
  if(identical(route$type, "scalar")){
    return(16 * eps * (abs(corner) + abs(route$offset)))
  }
  if(!identical(route$type, "transform")){
    return(16 * eps * abs(corner))
  }
  arguments <- .prior_density_route_transform_arguments(route)
  location <- if(is.null(arguments$a)) 0 else abs(arguments$a)
  if(identical(route$transformation, "lin")){
    return(16 * eps * (abs(corner) + location))
  }
  logarithm <- ifelse(corner == 0, 0, abs(log(abs(corner))))
  16 * eps * abs(corner) * (1 + logarithm + location)
}

# The ordinate at a corner from the one-sided limits of the complete law
# (.prior_density_route_one_sided(), with their relative error estimates)
# and its local support ('sides', .prior_density_route_local_support()): a
# side without support contributes nothing; with support on one side only (an
# end of a support interval, also next to a gap) the limit from that side;
# with support on both sides, the common value (L + R) / 2 of the limits L and
# R where its total error |L - R| / 2 + e_L + e_R (e_L, e_R their absolute
# error estimates) is at most the relative 1e-4 of exact ordinates
# (.prior_linear_density_refinement_tolerance()) of max(L, R) (a zero and
# an infinite limit agree only with their kind), and otherwise a refusal
# that names both sides; a jump smaller than the tolerance is not told from
# continuity. The agreement, the errors and the mean are computed relative
# to the larger log height (.prior_density_route_scaled_limits()), so that
# neither L + R overflows nor a height converted from its log underflows
# (the limits 1.198e308 of a law scaled by 2^-1022 have the finite mean
# 1.198e308, not Inf). A side whose limit is not exact refuses, with the description
# of both sides where both have support. The result carries the value as
# 'bound_image_limit', so that a transformation that reaches it through a
# rounded inverse refuses (.prior_density_ordinate_bound_image_transform());
# atoms at the value keep their point mass.
.prior_density_route_corner_rule <- function(limits, sides, value, method){

  left <- limits$left
  right <- limits$right
  behavior <- function(side) .prior_density_ordinate_continuous_behavior(side)
  one_sided <- list(
    below = sides$below, above = sides$above,
    left  = list(behavior = behavior(left), log_density = left$log_density, exact = left$exact,
                 relative_error = limits$left_error, reason = left$reason),
    right = list(behavior = behavior(right), log_density = right$log_density, exact = right$exact,
                 relative_error = limits$right_error, reason = right$reason)
  )
  mark <- function(provenance){
    if(!is.list(provenance)) provenance <- list()
    provenance$kind <- if(is.null(provenance$kind)) "bound_image" else provenance$kind
    provenance$structural_regularity <- "bound_image_limit"
    provenance$bound_image_limit <- value
    provenance$one_sided <- one_sided
    provenance
  }
  # the provenance of the limit taken from both sides: both sides' records,
  # and the error of the common value (L + R) / 2, which includes half the
  # difference of the limits
  common <- function(scaled){
    out <- mark(list(kind = "bound_image", components = list(
      list(weight = 0.5, provenance = left$provenance), list(weight = 0.5, provenance = right$provenance)
    )))
    records <- Filter(Negate(is.null), list(.prior_density_ordinate_integration(left$provenance),
                                            .prior_density_ordinate_integration(right$provenance)))
    if(length(records) > 0L || scaled$total > 0){
      out$integration <- list(
        kind = "bound_image_limit", exact = FALSE,
        absolute_error = if(scaled$total > 0) exp(log(scaled$total) + scaled$top) else 0,
        relative_error = scaled$total / scaled$mean,
        error_bound = exp(log(.prior_linear_density_refinement_tolerance()$relative) + scaled$top + log(scaled$mean)),
        evaluations = sum(vapply(records, function(record) as.numeric(record$evaluations), numeric(1))),
        budget = sum(vapply(records, function(record) as.numeric(record$budget), numeric(1))),
        converged = all(vapply(records, function(record) isTRUE(record$converged), logical(1))),
        message = "the mean of the one-sided limits"
      )
    }
    out
  }
  describe <- function(side){
    if(!isTRUE(side$exact)) return("not resolved")
    switch(behavior(side),
           "infinite" = "infinite (a pole)",
           "zero"     = "zero",
           "regular"  = paste0("the limit ", format(signif(exp(side$log_density), 6L))),
           "not resolved")
  }
  result <- function(behavior, log_density, reason = NULL, provenance = mark(list())){
    .prior_density_ordinate_result(value = value, behavior = behavior, log_density = log_density,
                                   exact = TRUE, method = method, reason = reason, provenance = provenance)
  }
  refuse_side <- function(side){
    # the inward limit is not resolved: its own reason, with its numerical
    # condition (or one that names it)
    condition <- .prior_density_ordinate_find_condition(side$provenance)
    if(is.null(condition)){
      condition <- tryCatch(
        .prior_numerical_signal("bound image", "allocation product", "full precision", 1L,
                                if(is.character(side$reason) && length(side$reason) == 1L) sub("\\.$", "", side$reason) else
                                  "The one-sided limit of the prior density from inside its support is not resolved",
                                error = TRUE),
        BayesTools_numerical_condition = function(condition) condition
      )
    }
    provenance <- mark(side$provenance)
    provenance$numerical_condition <- condition
    .prior_density_ordinate_result(value = value, behavior = behavior(side), log_density = side$log_density,
                                   exact = FALSE, method = method, reason = side$reason, provenance = provenance)
  }
  continuous <- if(!sides$below && !sides$above){
    result("zero", -Inf, "The requested value is outside the prior support.")
  }else if(!(sides$below && sides$above)){
    side <- if(sides$below) left else right
    if(!isTRUE(side$exact)){
      refuse_side(side)
    }else{
      result(behavior(side), side$log_density, side$reason, mark(side$provenance))
    }
  }else{
    kinds <- c(behavior(left), behavior(right))
    both_exact <- isTRUE(left$exact) && isTRUE(right$exact)
    agree <- NULL
    if(both_exact && all(kinds == "regular") && is.finite(left$log_density) && is.finite(right$log_density)){
      scaled <- .prior_density_route_scaled_limits(left$log_density, right$log_density,
                                                   limits$left_error, limits$right_error)
      if(scaled$total <= .prior_linear_density_refinement_tolerance()$relative){
        agree <- result("regular", scaled$top + log(scaled$mean), provenance = common(scaled))
      }
    }else if(both_exact && kinds[1L] == kinds[2L] && kinds[1L] %in% c("zero", "infinite")){
      agree <- result(kinds[1L], if(kinds[1L] == "zero") -Inf else Inf)
    }
    if(is.null(agree)){
      display <- if(both_exact && all(kinds %in% c("regular", "zero"))){
        scaled <- .prior_density_route_scaled_limits(left$log_density, right$log_density, 0, 0)
        if(is.finite(scaled$top)) exp(scaled$top + log(scaled$mean)) else 0
      }else{
        NA_real_
      }
      agree <- .prior_density_corner_refusal(value, method, mark(list()), "sides",
                                             sides = c(describe(left), describe(right)), display = display)
    }
    agree
  }
  if(limits$point_mass > 0){
    return(.prior_density_ordinate_result(
      value = value, behavior = "point_mass", log_density = continuous$log_density,
      point_mass = limits$point_mass, exact = TRUE, method = method,
      provenance = continuous$provenance, continuous_behavior = continuous$behavior
    ))
  }
  continuous
}

# The one-sided log heights 'log_left', 'log_right' and their relative error
# estimates relative to the larger height exp(top): the scaled heights
# l = exp(log_left - top) and r (the larger is 1), the scaled total error
# 'total' = |l - r| / 2 + e_left l + e_right r of their mean, and the scaled
# mean (l + r) / 2, whose height is exp(top + log(mean)); 'top' is -Inf when
# both heights are zero.
.prior_density_route_scaled_limits <- function(log_left, log_right, error_left, error_right){

  top <- max(log_left, log_right)
  if(!is.finite(top)){
    return(list(top = top, total = 0, mean = if(top < 0) 1 else NA_real_))
  }
  l <- exp(log_left - top)
  r <- exp(log_right - top)
  list(top = top, total = abs(l - r) / 2 + error_left * l + error_right * r, mean = (l + r) / 2)
}

# The first numerical condition recorded in a provenance (depth first), or
# NULL.
# A refused ordinate next to an exact image of a truncation bound (within its
# band, .prior_density_route_corner_band()) records the classed numerical
# condition of the corner rules (BayesTools_numerical_unavailable, as
# .prior_density_corner_refusal()) where its own cause carries none: the
# quadrature of U(1, 2) sqrt(U(0, 1)) at 2 - 2^-52, next to the image 2, is
# rejected by its diagnostics (the closed-form height is 2^-52).
.prior_density_route_neighbour_condition <- function(route, value, result){

  if(isTRUE(result$exact) || !is.numeric(value) || length(value) != 1L || !is.finite(value) ||
     !is.null(.prior_density_ordinate_find_condition(result$provenance))){
    return(result)
  }
  corners <- .prior_density_route_corners(route)
  exact <- which(corners$status == "exact")
  near <- exact[abs(value - corners$value[exact]) <= .prior_density_route_corner_band(route, corners$value[exact])]
  if(length(near) == 0L){
    return(result)
  }
  cause <- if(is.character(result$reason) && length(result$reason) == 1L && nzchar(result$reason)){
    sub("[.]$", "", result$reason)
  }else{
    "The prior density has no established value there"
  }
  reason <- paste0(
    "The requested value lies next to the exact image ", format(corners$value[near[1L]], digits = 17L),
    " of a truncation bound of the scale prior. ", cause
  )
  result$provenance$numerical_condition <- tryCatch(
    .prior_numerical_signal("bound image", "allocation product", "full precision", 1L, reason, error = TRUE),
    BayesTools_numerical_condition = function(condition) condition
  )
  result
}

.prior_density_ordinate_find_condition <- function(provenance){

  if(!is.list(provenance) || inherits(provenance, "condition")){
    return(NULL)
  }
  if(inherits(provenance$numerical_condition, "BayesTools_numerical_condition")){
    return(provenance$numerical_condition)
  }
  for(part in provenance){
    found <- .prior_density_ordinate_find_condition(part)
    if(!is.null(found)){
      return(found)
    }
  }
  NULL
}

# The relative error estimate of an ordinate's continuous density: the error
# of its quadrature (.prior_density_ordinate_integration(), scaled through
# transformations and weighted over mixtures) over the density, taken in logs
# (no height is converted from its log), plus the relative kernel error of a
# Beta-product law; 0 for a closed form.
.prior_density_ordinate_relative_error <- function(result){

  if(!is.finite(result$log_density)){
    return(0)
  }
  integration <- .prior_density_ordinate_integration(result$provenance)
  absolute <- if(is.list(integration) && is.numeric(integration$absolute_error) &&
                 length(integration$absolute_error) == 1L) integration$absolute_error else 0
  error <- if(is.na(absolute) || absolute == Inf) Inf else if(absolute <= 0) 0 else
    exp(log(absolute) - result$log_density)
  kernel <- result$provenance$kernel_error
  if(is.numeric(kernel) && length(kernel) == 1L && is.finite(kernel)){
    error <- error + kernel
  }
  error
}

# The one-sided limits of the continuous density of a route at 'value':
# 'left', 'right' (ordinate results) with their relative error estimates
# 'left_error', 'right_error' (.prior_density_ordinate_relative_error(); a
# mixture weighs them by the components' shares of its height, a
# transformation keeps its source's), and the 'point_mass' of atoms at the
# value. A
# leaf contributes its ordinate on each side where its own support reaches the
# value and 0 on a side beyond it (its ordinate at an end of its support is the
# limit from inside: a scalar density at its bound, the corner limit of a
# scale product, the end limit of a point scale times shares); a mixture
# mixes the sides of its components; a transformation at one of its exact
# corners takes the sides of its source at the corner's double ('forced', so
# that a scale product takes the limit at a corner whose own double is
# inexact, the SD 2 sqrt(3) of the variance 12) and applies its Jacobian,
# swapping the sides of a decreasing map. A transformed value that is the
# double of two corners of the source with different images leaves one of
# them unresolved and is refused.
.prior_density_route_one_sided <- function(route, value, forced = FALSE){

  zero_side <- function(provenance = list()){
    .prior_density_ordinate_result(value = value, behavior = "zero", log_density = -Inf, exact = TRUE,
                                   method = "finite_mixture", provenance = provenance)
  }
  if(identical(route$type, "atom")){
    mass <- sum(route$probability[route$locations == value])
    return(list(left = zero_side(), right = zero_side(), left_error = 0, right_error = 0,
                point_mass = if(is.finite(mass)) mass else 0))
  }
  if(identical(route$type, "mixture")){
    positive <- route$weights > 0
    weights <- route$weights[positive] / sum(route$weights[positive])
    parts <- lapply(route$components[positive], .prior_density_route_one_sided, value = value, forced = forced)
    side <- function(name){
      .prior_density_ordinate_combine(lapply(parts, `[[`, name), weights, value)
    }
    left <- side("left")
    right <- side("right")
    # the relative error of a mixture side: the components' relative errors
    # weighted by their shares w_i h_i / h of its height (in logs)
    side_error <- function(name, combined){
      if(!is.finite(combined$log_density)){
        return(0)
      }
      shares <- vapply(parts, function(part){
        log_density <- part[[name]]$log_density
        if(is.na(log_density) || log_density == -Inf) 0 else exp(log_density - combined$log_density)
      }, numeric(1))
      errors <- vapply(parts, `[[`, numeric(1), paste0(name, "_error"))
      used <- shares > 0
      sum(weights[used] * shares[used] * errors[used])
    }
    return(list(
      left        = left,
      right       = right,
      left_error  = side_error("left", left),
      right_error = side_error("right", right),
      point_mass  = sum(weights * vapply(parts, `[[`, numeric(1), "point_mass"))
    ))
  }
  if(identical(route$type, "transform")){
    corners <- .prior_density_route_corners(route)
    matched <- corners$value == value & corners$status == "exact"
    if(any(matched)){
      return(.prior_density_route_transform_one_sided(route, value, corners, matched))
    }
  }
  ordinate <- if(identical(route$type, "scale_product")){
    .prior_numerical_ordinate(.prior_scale_product_ordinate(route$spec, value, route$n_grid, forced = forced),
                              value, "scale_mixture", .prior_density_route_provenance(route))
  }else{
    .prior_density_route_ordinate(route, value)
  }
  ends <- .prior_density_route_support_intervals(route)
  zero <- zero_side(ordinate$provenance)
  error <- .prior_density_ordinate_relative_error(ordinate)
  below <- any(ends[, 1L] < value)
  above <- any(ends[, 2L] > value)
  list(
    left        = if(below) ordinate else zero,
    right       = if(above) ordinate else zero,
    left_error  = if(below) error else 0,
    right_error = if(above) error else 0,
    point_mass  = 0
  )
}

# The one-sided limits of a transformation at its exact corner 'value' (the
# records 'matched' of its candidate 'corners'): the sides of the source at the
# corner's double in the source's units, with the Jacobian of the map there
# (their relative errors are the source's).
.prior_density_route_transform_one_sided <- function(route, value, corners, matched){

  origin <- unique(corners$origin[matched])
  siblings <- !is.na(corners$origin) & corners$origin %in% origin
  arguments <- .prior_density_ordinate_transform_arguments(route$transformation, route$arguments)
  provenance <- list(kind = "named_transform", transformation = route$transformation, arguments = arguments)
  if(length(origin) != 1L || !all(corners$status[siblings] == "exact" & corners$value[siblings] == value)){
    refusal <- .prior_density_corner_refusal(value, "named_transform", provenance, "rounded")
    return(list(left = refusal, right = refusal, left_error = 0, right_error = 0, point_mass = 0))
  }
  source <- .prior_density_route_one_sided(route$source, origin, forced = TRUE)
  log_jacobian <- switch(
    route$transformation,
    "lin"     = log(abs(arguments$b)),
    "exp"     = log(value),
    "tanh"    = log1p(-value^2),
    "exp_lin" = log(abs(arguments$b)) + arguments$a + (arguments$b - 1) * log(origin)
  )
  decreasing <- .prior_density_route_transform_decreasing(route)
  map <- function(side){
    .prior_density_ordinate_wrap(side, value, log_jacobian, "named_transform", c(provenance, list(source = side$provenance)))
  }
  list(
    left        = map(if(decreasing) source$right else source$left),
    right       = map(if(decreasing) source$left else source$right),
    left_error  = if(decreasing) source$right_error else source$left_error,
    right_error = if(decreasing) source$left_error else source$right_error,
    point_mass  = source$point_mass
  )
}

# The support hull of a route's continuous density (sorted; -Inf and Inf
# where unbounded or unknown): of a scale product and a point-scale power
# leaf from their specifications, of a transformation as the image of its
# source's hull, and otherwise the outermost bounds of its display points.
.prior_density_route_hull <- function(route){

  if(identical(route$type, "scale_product")){
    return(.prior_scale_product_hull(route$spec))
  }
  if(identical(route$type, "beta_product_power")){
    return(.prior_beta_product_power_hull(route$spec))
  }
  if(identical(route$type, "transform")){
    arguments <- .prior_density_route_transform_arguments(route)
    source <- .prior_density_route_hull(route$source)
    if(is.null(arguments)){
      return(c(-Inf, Inf))
    }
    mapped <- suppressWarnings(.density.prior_transformation_x(source, route$transformation, arguments))
    mapped[is.na(mapped)] <- c(-Inf, Inf)[is.na(mapped)]
    return(sort(mapped))
  }
  points <- .prior_density_route_display_points(route)
  c(if(length(points$lower) > 0L) min(points$lower) else -Inf,
    if(length(points$upper) > 0L) max(points$upper) else Inf)
}

# The support hull of a route (.prior_density_route_hull()) with
# certificates of its ends: 'value' (lower, upper; the certified double
# where an end is exact), 'exact' (whether that double is the end itself,
# decided by error-free arithmetic, rather than a rounded image of it; an
# infinite end is exact) and 'error' (a bound on the distance of the end from
# its double: 0 where exact, NA where not known). Exact are the bounds of a
# scalar leaf's prior under an exact affine map (the logarithm of a bound only
# at 0 and 1), the ends of a scale product and of a point-scale power that
# its certified corners establish, the meeting of the bounds of a
# convolution's terms where its sum is exact, and the exact images of exact
# ends through transformations (.prior_density_ordinate_end_image()); the
# hull of a mixture is the end of the component that reaches farthest
# (.prior_density_route_mixture_ends()). The
# errors of rounded ends are those of the scalar leaf's images and of their
# transformations, the rounding of a convolution's meeting point and of a
# point-scale power's top ('top_rounding'). Other leaves (ordered and
# log-scale products) have rounded finite ends of unknown error. A scalar
# leaf also gives its ends' exact form: 'log' (offset + scale log(b)) or
# 'affine' (offset + scale b) of its bounds b, with their one-sided limits.
# Each end also carries (.prior_density_route_end_list()) 'form', a lazy
# double-double enclosure of a rounded end (.prior_dd_lazy(); of a scalar
# leaf's offset + scale b or offset + scale log(b) and of its images through
# transformations, .prior_dd_transform()), 'limit', the one-sided limit of
# the density at a rounded end (a function; the Jacobian of a transformation
# applied), 'key', which identifies an exact end shared by several components,
# and 'ambiguous', set where a mixture's end is not established.
.prior_density_route_ends <- function(route){

  ends <- .prior_density_route_end_list
  switch(
    route$type,
    "scalar" = {
      images <- .prior_density_ordinate_prior_end_images(route$prior, route$offset, route$scale,
                                                         route$source_transform)
      if(is.null(images)){
        hull <- .prior_density_route_hull(route)
        return(ends(hull, c(FALSE, FALSE)))
      }
      order <- if(route$scale < 0) 2:1 else 1:2
      out <- ends(images$image[order], images$image_exact[order], images$image_error[order])
      bounds <- .prior_density_ordinate_prior_support_bounds(route$prior)[order]
      key <- function(kind) sprintf("%s %a %a %a", kind, bounds, route$offset, route$scale)
      if(identical(route$source_transform, "log")){
        # the ends offset + scale log(b) of the bounds b, whose images under exp
        # are certified as powers of b (.prior_density_ordinate_end_images()),
        # with the one-sided limit of the density at each
        # (.prior_density_ordinate_log_end_limit()) and the double-double
        # enclosure of each (.prior_dd_log())
        out$log <- list(
          bound  = bounds,
          offset = route$offset,
          scale  = route$scale,
          limit  = lapply(bounds, function(bound){
            function() .prior_density_ordinate_log_end_limit(route$prior, bound, route$offset, route$scale)
          })
        )
        out$limit <- out$log$limit
        out$form <- lapply(bounds, function(bound){
          force(bound)
          if(is.finite(bound) && bound > 0) .prior_dd_lazy(function(){
            .prior_dd_transform(.prior_dd_log(.prior_dd_number(bound)), "lin", list(a = route$offset, b = route$scale))
          })
        })
        out$key <- key("log")
      }else if(.prior_density_route_continuous_prior(route$prior)){
        # the ends offset + scale b of the bounds b (of a mixture prior, the
        # hull of its continuous components), whose square roots and powers
        # under exp_lin with a = 0 are placed against a value by exact
        # products where an end is rounded (.prior_density_ordinate_end_images()),
        # with the one-sided limit of the density at each
        # (.prior_density_ordinate_affine_end_limit(), which a value at the
        # exact image of an end takes) and the double-double enclosure of each
        out$affine <- list(
          bound  = bounds,
          offset = route$offset,
          scale  = route$scale,
          limit  = lapply(bounds, function(bound){
            function() .prior_density_ordinate_affine_end_limit(route$prior, bound, route$offset, route$scale)
          })
        )
        out$limit <- out$affine$limit
        out$form <- lapply(bounds, function(bound){
          force(bound)
          if(is.finite(bound)) .prior_dd_lazy(function(){
            .prior_dd_transform(.prior_dd_number(bound), "lin", list(a = route$offset, b = route$scale))
          })
        })
        out$key <- key("affine")
      }
      out$limit[out$exact] <- list(NULL)
      out
    },
    "scale_product" = {
      support <- .prior_scale_product_support_ends(route$spec)
      ends(c(support$lower$value, support$upper$value),
           c(support$lower$status, support$upper$status) == "exact")
    },
    "beta_product_power" = ends(c(0, route$spec$top), c(TRUE, isTRUE(route$spec$top_exact)),
                                c(0, route$spec$top_rounding)),
    "convolution" = local({
      convolution <- .prior_convolution_ends(route$spec)
      ends(convolution$value, convolution$exact, convolution$error)
    }),
    "mixture" = .prior_density_route_mixture_ends(route),
    "transform" = {
      arguments <- .prior_density_route_transform_arguments(route)
      if(is.null(arguments) || !route$transformation %in% c("lin", "exp", "exp_lin", "tanh")){
        return(ends(c(-Inf, Inf), c(TRUE, TRUE)))
      }
      source <- .prior_density_route_ends(route$source)
      images <- .prior_density_ordinate_source_end_images(source, route$transformation, arguments)
      image <- images$image
      exact <- images$image_exact
      error <- images$image_error
      # an end the map does not reach is unbounded
      missing <- is.na(image)
      image[missing] <- c(-Inf, Inf)[missing]
      exact[missing] <- TRUE
      order <- if(.prior_density_route_transform_decreasing(route)) 2:1 else 1:2
      out <- ends(image[order], exact[order], error[order])
      # the enclosures of the rounded images, their limits (the transformed
      # one-sided limit of the source at its end) and identities
      out$form <- images$image_form[order]
      out$ambiguous <- images$image_ambiguous[order]
      out$key <- ifelse(is.na(source$key), NA_character_, paste(
        source$key, route$transformation, paste(sprintf("%a", unlist(arguments)), collapse = " ")
      ))[order]
      out$limit <- lapply(order, function(i){
        if(exact[i] || missing[i]) NULL else .prior_density_route_transform_end_limit(route, arguments, source, i, image[i])
      })
      out
    },
    {
      hull <- .prior_density_route_hull(route)
      ends(hull, rep(identical(route$type, "atom"), 2L))
    }
  )
}

# The ends of a route (.prior_density_route_ends()) with their certificates:
# 'value', 'exact' and 'error' as described there, and per end its
# double-double enclosure 'form' (a function, .prior_dd_lazy(), or NULL), its
# one-sided 'limit' (a function giving the route's ordinate limit at a rounded
# end, or NULL), its identity 'key' (equal keys denote the same exact number;
# NA where none is known) and whether it is 'ambiguous' (a mixture hull whose
# farthest component is not certified, .prior_density_route_mixture_ends()).
.prior_density_route_end_list <- function(value, exact, error = ifelse(exact, 0, NA_real_)){

  infinite <- is.infinite(value)
  exact <- unname(as.logical(exact)) | infinite
  value <- unname(as.numeric(value))
  list(value = value, exact = exact, error = ifelse(exact, 0, unname(as.numeric(error))),
       form = list(NULL, NULL), limit = list(NULL, NULL),
       key = ifelse(exact, sprintf("exact %a", value), NA_character_), ambiguous = c(FALSE, FALSE))
}

# Whether a scalar leaf's prior has a continuous density whose support ends
# are its truncation bounds (a simple continuous prior) or the hull of its
# continuous components (a mixture or spike-and-slab prior).
.prior_density_route_continuous_prior <- function(prior){

  if(is.prior.simple(prior)){
    return(!is.prior.discrete(prior) && !is.prior.point(prior))
  }
  (is.prior.mixture(prior) || is.prior.spike_and_slab(prior)) &&
    !is.null(.prior_density_ordinate_prior_support_bounds(prior))
}

# The one-sided limit of a transformation's density at the image 'image' of
# the end 'i' of its source ('source', .prior_density_route_ends()): the
# source's limit at a rounded end (or its ordinate at an exact one) times the
# Jacobian of the map at the end.
.prior_density_route_transform_end_limit <- function(route, arguments, source, i, image){

  force(i)
  force(image)
  function(){
    limit <- if(is.function(source$limit[[i]])){
      source$limit[[i]]()
    }else if(isTRUE(source$exact[i])){
      .prior_density_route_ordinate(route$source, source$value[i])
    }
    if(is.null(limit)){
      return(NULL)
    }
    s <- source$value[i]
    log_jacobian <- switch(
      route$transformation,
      "lin"     = log(abs(arguments$b)),
      "exp"     = log(image),
      "exp_lin" = log(abs(arguments$b)) + arguments$a + (arguments$b - 1) * log(s),
      "tanh"    = log1p(-image^2)
    )
    .prior_density_ordinate_wrap(limit, image, log_jacobian, "named_transform", list(
      kind = "named_transform", transformation = route$transformation, arguments = arguments,
      source = limit$provenance
    ))
  }
}

# The support ends of a finite mixture (.prior_density_route_end_list()):
# on each side the end of the positive-weight component that reaches
# farthest. The ends of the components are compared through their
# enclosures, first the coarse ones (the double within its error) and then
# the double-double ones (.prior_dd_ends()), because a component whose
# computed end is nearer can reach farther: of (1 + 2^-52) U(0.5, 1 - 2^-53) - 1
# and U(-0.5, 2^-54) the first ends at 2^-53 - 2^-105, computed 0, the
# second at 2^-54. The hull's end is certified where one component (or
# several with the same exact end) lies beyond every other's enclosure; it
# then carries that component's certificates, exact form and limit (weighted
# by the component's share, the others being zero there). Otherwise the end
# lies somewhere in the union of the candidates' enclosures, of which its
# 'value' and 'error' are a midpoint and half-width: it is 'ambiguous', and a
# value within that union is undecided.
.prior_density_route_mixture_ends <- function(route){

  ends <- .prior_density_route_end_list
  positive <- which(route$weights > 0)
  if(length(positive) == 0L){
    return(ends(c(-Inf, Inf), c(TRUE, TRUE)))
  }
  parts <- lapply(route$components[positive], .prior_density_route_ends)
  sides <- lapply(1:2, function(i) .prior_density_route_mixture_end(route, positive, parts, i))
  out <- ends(vapply(sides, `[[`, numeric(1), "value"), vapply(sides, `[[`, logical(1), "exact"),
              vapply(sides, `[[`, numeric(1), "error"))
  out$form <- lapply(sides, `[[`, "form")
  out$limit <- lapply(sides, `[[`, "limit")
  out$key <- vapply(sides, `[[`, character(1), "key")
  out$ambiguous <- vapply(sides, `[[`, logical(1), "ambiguous")
  # the exact forms of the selected components, per end
  for(kind in c("affine", "log")){
    if(any(vapply(sides, function(side) !is.null(side[[kind]]), logical(1)))){
      field <- function(name) vapply(sides, function(side){
        if(is.null(side[[kind]])) NA_real_ else as.numeric(side[[kind]][[name]])
      }, numeric(1))
      out[[kind]] <- list(bound = field("bound"), offset = field("offset"), scale = field("scale"),
                          limit = out$limit)
    }
  }
  out
}

# One end of a mixture's hull (.prior_density_route_mixture_ends()): 'i' 1
# for the lower end, 2 for the upper; 'parts' the ends of the components
# 'positive' (indices into route$components).
.prior_density_route_mixture_end <- function(route, positive, parts, i){

  direction <- if(i == 2L) 1 else -1
  value <- vapply(parts, function(part) part$value[i], numeric(1))
  # the side as component j gives it
  plain <- function(j){
    part <- parts[[j]]
    exact_form <- function(kind){
      form <- part[[kind]]
      if(!is.null(form)){
        list(bound = form$bound[i], offset = rep_len(form$offset, 2L)[i], scale = rep_len(form$scale, 2L)[i])
      }
    }
    list(value = part$value[i], exact = part$exact[i], error = part$error[i], form = part$form[[i]],
         limit = part$limit[[i]], key = part$key[i], ambiguous = isTRUE(part$ambiguous[i]),
         affine = exact_form("affine"), log = exact_form("log"))
  }
  if(any(direction * value == Inf)){
    return(list(value = direction * Inf, exact = TRUE, error = 0, form = NULL, limit = NULL,
                key = sprintf("exact %a", direction * Inf), ambiguous = FALSE))
  }
  # the coarse enclosures, oriented so that farther is larger: an end of
  # unknown error within 16 units of eps (the band of
  # .prior_density_ordinate_end_side())
  unknown <- vapply(parts, function(part) is.na(part$error[i]), logical(1))
  coarse <- lapply(seq_along(parts), function(j){
    error <- if(unknown[j]) 16 * .Machine$double.eps * abs(value[j]) else parts[[j]]$error[i]
    enclosure <- if(error == 0) c(value[j], value[j]) else
      c(.prior_double_beyond(value[j], error, -1), .prior_double_beyond(value[j], error, 1))
    sort(direction * enclosure)
  })
  far <- vapply(coarse, `[`, numeric(1), 2L)
  near <- vapply(coarse, `[`, numeric(1), 1L)
  best <- which.max(far)
  contenders <- which(far >= near[best])
  group <- best
  certified <- length(contenders) == 1L
  if(!certified && all(vapply(contenders, function(j) parts[[j]]$exact[i], logical(1))) &&
     all(value[contenders] == value[best])){
    # one exact end that several components reach
    group <- contenders
    certified <- TRUE
  }
  if(!certified){
    # the double-double enclosures of the contenders (an exact end as itself,
    # an end without a form as its coarse enclosure), oriented
    fine <- lapply(contenders, function(j){
      form <- parts[[j]]$form[[i]]
      enclosure <- if(parts[[j]]$exact[i]) .prior_dd_number(value[j]) else if(is.function(form)) form()
      if(is.null(enclosure)){
        return(list(near = near[j], far = far[j], point = FALSE))
      }
      oriented <- .prior_dd_ends(enclosure)
      if(direction < 0){
        oriented <- list(-oriented[[2L]], -oriented[[1L]])
      }
      list(near = oriented[[1L]], far = oriented[[2L]], point = enclosure$radius == 0, terms = direction * enclosure$terms)
    })
    compare <- function(a, b){
      difference <- .prior_exact_expansion_sum(a, -b)
      if(length(difference) == 0L) 0 else sign(difference[length(difference)])
    }
    top <- 1L
    for(k in seq_along(fine)[-1L]){
      if(compare(fine[[k]]$far, fine[[top]]$far) > 0) top <- k
    }
    best <- contenders[top]
    group <- best
    certified <- TRUE
    for(k in seq_along(fine)[-top]){
      if(compare(fine[[k]]$far, fine[[top]]$near) < 0){
        next
      }
      same_key <- !is.na(parts[[contenders[k]]]$key[i]) && identical(parts[[contenders[k]]]$key[i], parts[[best]]$key[i])
      same_point <- fine[[k]]$point && fine[[top]]$point && compare(fine[[k]]$terms, fine[[top]]$terms) == 0
      if(same_key || same_point){
        group <- c(group, contenders[k])
      }else{
        certified <- FALSE
      }
    }
  }
  if(certified){
    out <- plain(best)
    out$ambiguous <- any(vapply(group, function(j) isTRUE(parts[[j]]$ambiguous[i]), logical(1)))
    if(!out$exact){
      # the mixture's limit at the end: the components that reach it at their
      # limits, the others zero there
      out$limit <- local({
        group <- group
        end <- out$value
        function(){
          results <- vector("list", length(route$components))
          for(k in seq_along(route$components)){
            j <- match(k, positive)
            result <- if(!is.na(j) && j %in% group){
              limit <- parts[[j]]$limit[[i]]
              if(is.function(limit)) limit()
            }else{
              .prior_density_ordinate_result(
                value = end, behavior = "zero", log_density = -Inf, exact = TRUE, method = "finite_mixture",
                reason = "The end lies beyond the support of this component.", provenance = list(kind = "support_end")
              )
            }
            if(is.null(result)){
              return(NULL)
            }
            results[[k]] <- result
          }
          .prior_density_ordinate_combine(results, route$weights, end, provenance_extra = route$provenance_extra)
        }
      })
    }else{
      out$limit <- NULL
    }
    return(out)
  }
  # the union of the contenders' coarse enclosures
  union <- sort(direction * c(max(near[contenders]), max(far[contenders])))
  midpoint <- union[1L] / 2 + union[2L] / 2
  error <- .prior_dd_up(max(union[2L] - midpoint, midpoint - union[1L]) + 2 * .Machine$double.eps * abs(midpoint))
  list(value = midpoint, exact = FALSE, error = if(any(unknown[contenders])) NA_real_ else error,
       form = NULL, limit = NULL, key = NA_character_, ambiguous = TRUE)
}

# Whether the values 'x' are representable at full double precision: finite
# and not subnormal (|x| >= .Machine$double.xmin; zero is excluded as well).
# Below .Machine$double.xmin a result is rounded to a multiple of the smallest
# subnormal, so a density evaluated at (or through) it is shifted wherever it
# varies near zero, and a result that underflows to zero or overflows is not
# the argument at all. No ordinate is exact when its value is computed from
# such an intermediate: every route that evaluates a density at an argument
# derived from the requested value applies this rule to that argument (see
# .prior_density_affine_full_precision() and the audit in
# .agents/instructions/priors.md).
.prior_density_full_precision <- function(x){
  is.finite(x) & abs(x) >= .Machine$double.xmin
}

# The full-precision rule for an argument derived from the values 'x' by its
# distance from an exact structural point 'anchor' (the offset of an affine
# map, a product or a convolution; 0 for a primitive density) and that
# distance divided by each nonzero element of 'scales': TRUE where x equals
# the anchor (the route classifies that point structurally) or where the
# distance and all its standardizations are representable at full precision.
.prior_density_affine_full_precision <- function(x, anchor = 0, scales = 1){

  difference <- x - anchor
  out <- .prior_density_full_precision(difference)
  for(scale in scales[is.finite(scales) & scales != 0]){
    out <- out & .prior_density_full_precision(difference / scale)
  }
  (!is.na(difference) & difference == 0) | out
}

# Ordinate of the log image Z = log(Y) of a scale product Y at 'value':
# f_Z(z) = f_Y(e^z) e^z, with the product's classification at e^z > 0 (never
# its offset at 0) and its quadrature error scaled by e^z. A value whose
# exponential is not representable at full precision (zero, infinite, or
# subnormal: below .Machine$double.xmin, e^z is rounded, which moves f_Y(e^z)
# when f_Y varies near 0) has no ordinate value.
.prior_density_route_log_scale_product_ordinate <- function(route, value){

  y <- exp(value)
  provenance <- list(kind = "log_scale_product")
  if(!.prior_density_full_precision(y)){
    return(.prior_density_ordinate_imprecise(
      value, "The exponential of the requested value", "scale_mixture", provenance
    ))
  }
  source <- .prior_scale_product_ordinate(route$product$spec, y, route$product$n_grid)
  provenance$source <- source$provenance
  .prior_density_ordinate_wrap(
    source       = source,
    value        = value,
    log_jacobian = -value,
    method       = "scale_mixture",
    provenance   = provenance
  )
}

# Structural provenance of a route (the classification provenance without
# value-dependent entries), used by named transformations to classify support
# bounds, atoms and boundary limits of the source.
.prior_density_route_provenance <- function(route){

  provenance <- switch(
    route$type,
    "atom" = route$provenance,
    "scalar" = {
      provenance <- list(
        kind             = "scalar_affine",
        offset           = unname(route$offset),
        scale            = unname(route$scale),
        source_transform = route$source_transform,
        source           = if(is.prior(route$prior)){
          .prior_density_ordinate_prior_definition_provenance(route$prior)
        }else{
          list(kind = "unsupported_provenance")
        }
      )
      if(!is.null(route$weights)){
        provenance$weights <- route$weights
      }
      provenance
    },
    "normal" = .prior_density_ordinate_linear_normal(
      route$prior_list, route$weights, route$source_transforms, 0
    )$provenance,
    "conditional_normal" = list(kind = "conditional_normal_mixture"),
    "truncated_normal_convolution" = .prior_truncated_normal_convolution_provenance(route$spec),
    "scale_product" = .prior_scale_product_route_provenance(route$spec),
    "beta_product_power" = .prior_beta_product_power_provenance(route$spec),
    "ordered_product" = .prior_ordered_product_route_provenance(route$spec),
    "log_scale_product" = list(
      kind   = "log_scale_product",
      source = .prior_scale_product_route_provenance(route$product$spec)
    ),
    "convolution" = .prior_convolution_provenance(route$spec),
    "unknown" = route$provenance,
    "mixture" = {
      positive <- route$weights > 0
      weights <- route$weights[positive] / sum(route$weights[positive])
      c(
        list(
          kind       = "finite_mixture",
          weights    = unname(weights),
          components = Map(function(component, weight){
            list(weight = unname(weight),
                 provenance = .prior_density_route_provenance(component))
          }, route$components[positive], weights)
        ),
        route$provenance_extra
      )
    },
    "transform" = list(
      kind           = "named_transform",
      transformation = route$transformation,
      arguments      = .prior_density_ordinate_compact(
        .prior_density_ordinate_transform_arguments(route$transformation, route$arguments)
      ),
      source         = .prior_density_route_provenance(route$source)
    )
  )
  if(!is.null(route$multivariate_t)){
    provenance$multivariate_t <- route$multivariate_t
  }
  provenance
}

# ---- region probabilities ----------------------------------------------------

.prior_density_route_region <- function(route, region){

  switch(
    route$type,
    "atom" = .prior_region_atoms(route$locations, route$probability, region),
    "scalar" = .prior_region_prior_affine(
      prior            = route$prior,
      region           = region,
      offset           = route$offset,
      scale            = route$scale,
      source_transform = route$source_transform
    ),
    "normal" = .prior_region_linear_normal(
      route$prior_list, route$weights, route$source_transforms, region
    ),
    "conditional_normal" = .prior_region_conditional_normal(route$spec, region, route$n_grid),
    "truncated_normal_convolution" = .prior_region_conditional_normal(route$spec, region, route$n_grid),
    "scale_product" = .prior_region_scale_product(route$spec, region, route$n_grid),
    "beta_product_power" = .prior_beta_product_power_region(route$spec, region, route$n_grid),
    "ordered_product" = .prior_region_ordered_product(route$spec, region, route$n_grid),
    "log_scale_product" = .prior_region_scale_product(
      route$product$spec,
      list(intervals = .prior_region_check_inverse_intervals(region$intervals,
             .prior_region_inverse_exp(region$intervals)),
           indicator = function(values) region$indicator(log(values))),
      route$product$n_grid
    ),
    "convolution" = .prior_region_convolution(route$spec, region, route$n_grid),
    "unknown" = .prior_region_unavailable(),
    "mixture" = .prior_region_combine(
      lapply(route$components, .prior_density_route_region, region = region),
      route$weights
    ),
    "transform" = .prior_region_transformed(
      transformation = route$transformation,
      arguments      = route$arguments,
      region         = region,
      evaluate       = function(source_region){
        .prior_density_route_region(route$source, source_region)
      },
      hull           = route$hull
    )
  )
}

# ---- plotted densities -------------------------------------------------------

# Continuous density of a route at the values 'x' (point masses excluded):
# closed forms vectorized over 'x', quadrature leaves by one batched
# quadrature over all values (.prior_density_route_quadrature_density(), with
# 'batch_singular' also for leaves with a singular integrand), and routes
# without a structural representation by linear interpolation of their own
# numerical grid, the only grid use. Non-finite and unavailable values are
# NA; a value where the density is infinite is Inf. With 'certify', the
# values carry the attribute 'certified': whether each meets the acceptance
# criterion of the route's exact ordinate there
# (.prior_density_route_certified()). At the images of truncation bounds of a
# mixture or transformation, the value is the public ordinate's
# (.prior_density_route_corner_values()).
.prior_density_route_density <- function(route, x, batch_singular = FALSE, certify = FALSE){

  if(length(x) == 0L){
    return(if(certify) structure(numeric(), certified = logical()) else numeric())
  }
  if(certify){
    return(.prior_density_route_certified(route, x, batch_singular))
  }
  values <- switch(
    route$type,
    "atom" = rep(0, length(x)),
    "scalar" = .prior_density_scalar_density(
      route$prior, x, route$offset, route$scale, route$source_transform
    ),
    "normal" = {
      normal <- .prior_density_ordinate_linear_normal(
        route$prior_list, route$weights, route$source_transforms, 0
      )
      if(!identical(normal$method, "linear_normal")){
        rep(NA_real_, length(x))
      }else{
        stats::dnorm(x, normal$provenance$mean, normal$provenance$sd)
      }
    },
    "truncated_normal_convolution" = .prior_truncated_normal_convolution_density(route$spec, x),
    "ordered_product" = .prior_ordered_product_density(route$spec, x),
    "beta_product_power" = .prior_beta_product_power_density(route$spec, x),
    "log_scale_product" = {
      y <- exp(x)
      representable <- .prior_density_full_precision(y)
      out <- rep(NA_real_, length(x))
      if(any(representable)){
        out[representable] <- .prior_density_route_quadrature_density(
          route$product, y[representable]
        ) * y[representable]
      }
      out
    },
    "mixture" = {
      positive <- route$weights > 0
      weights <- route$weights[positive] / sum(route$weights[positive])
      out <- numeric(length(x))
      for(i in seq_along(weights)){
        out <- out + weights[[i]] *
          .prior_density_route_density(route$components[positive][[i]], x, batch_singular)
      }
      out
    },
    "transform" = .prior_density_route_transform_density(route, x, batch_singular),
    "unknown" = .prior_density_route_grid_density(route, x),
    .prior_density_route_quadrature_density(route, x, batch_singular)
  )
  if(route$type %in% c("mixture", "transform")){
    values <- as.numeric(.prior_density_route_corner_values(route, x, values))
  }
  values
}

# The route density at 'x' (the values of .prior_density_route_density()) with
# the attribute 'certified': whether each value meets the acceptance
# criterion of the route's exact ordinate at it, a relative error estimate of
# at most 1e-4 (.prior_linear_density_refinement_tolerance()) after the
# error terms and refusals the ordinate adds. A batched quadrature value adds
# them (.prior_density_route_batch_certified()); a value taken from the
# ordinate (special values, values the batch did not accept) is certified
# when that ordinate is exact; a closed-form leaf (a scalar prior, a point
# scale times shares) is certified where its ordinate is exact and has the
# value (.prior_density_route_value_certified()). A mixture is certified
# where all its components are, and a transformation where its source is at
# the inverse image; at the values next to their candidate corners (images
# of truncation bounds, where the ordinate takes the one-sided limits or
# refuses) and, for a transformation, next to the image of its source's
# support hull and at 0 (where its ordinate takes the limit at the end), the
# ordinate itself decides (.prior_density_route_corner_values()). Other leaves
# are not certified. 'relative' replaces the batched quadrature's relative
# error 1e-8 of a quadrature leaf; the acceptance criterion is unchanged.
.prior_density_route_certified <- function(route, x, batch_singular = FALSE, relative = NULL){

  values <- switch(
    route$type,
    "mixture" = {
      positive <- route$weights > 0
      weights <- route$weights[positive] / sum(route$weights[positive])
      out <- numeric(length(x))
      certified <- rep(TRUE, length(x))
      for(i in seq_along(weights)){
        part <- .prior_density_route_certified(route$components[positive][[i]], x, batch_singular)
        weighted <- weights[[i]] * as.numeric(part)
        out <- out + weighted
        # a positive component height whose weighted value underflows is lost
        certified <- certified & attr(part, "certified") & !(as.numeric(part) > 0 & weighted == 0)
      }
      structure(out, certified = certified)
    },
    "transform" = .prior_density_route_transform_density(route, x, batch_singular, certify = TRUE),
    "conditional_normal" = ,
    "scale_product" = ,
    "convolution" = .prior_density_route_quadrature_density(route, x, batch_singular, certify = TRUE,
                                                            relative = relative),
    {
      out <- .prior_density_route_density(route, x, batch_singular)
      certified <- if(identical(route$type, "atom")){
        rep(TRUE, length(x))
      }else if(route$type %in% c("scalar", "beta_product_power")){
        vapply(seq_along(x), function(i) .prior_density_route_value_certified(route, x[i], out[i]), logical(1))
      }else{
        rep(FALSE, length(x))
      }
      structure(out, certified = certified)
    }
  )
  if(route$type %in% c("mixture", "transform")){
    values <- .prior_density_route_corner_values(route, x, values, attr(values, "certified"))
  }
  # a subnormal height is rounded (R14): never certified
  subnormal <- is.finite(values) & values != 0 & abs(values) < .Machine$double.xmin
  attr(values, "certified")[subnormal] <- FALSE
  values
}

# Whether the value 'height' at 'value' is the route's exact ordinate there
# (.prior_density_ordinate_certifies()).
.prior_density_route_value_certified <- function(route, value, height){

  .prior_density_ordinate_certifies(.prior_density_route_ordinate(route, value), height)
}

# Whether 'height' is the continuous density of the exact 'ordinate': a
# zero only where the ordinate is a structural zero (outside the support, or
# where the law's density is exactly zero); a positive density only where
# 'height' is a normal double that agrees with it to the relative tolerance
# of exact ordinates (1e-4), compared in logs. A positive density whose
# double underflows to zero, or any subnormal height, is not certified (the
# log density -759.77 of a Beta(2000, 1) share stores the height 0, a
# relative error of 1).
.prior_density_ordinate_certifies <- function(ordinate, height){

  if(!isTRUE(ordinate$exact) || !is.numeric(height) || length(height) != 1L || !is.finite(height)){
    return(FALSE)
  }
  behavior <- .prior_density_ordinate_continuous_behavior(ordinate)
  if(identical(behavior, "zero")){
    return(height == 0)
  }
  if(!identical(behavior, "regular") || !is.finite(ordinate$log_density) || height < .Machine$double.xmin){
    return(FALSE)
  }
  abs(expm1(log(height) - ordinate$log_density)) <= .prior_linear_density_refinement_tolerance()$relative
}

# The values of a mixture or transformation at and next to its candidate
# corners (images of truncation bounds, .prior_density_route_corners()), with
# their certificates ('certified', NULL without): at a corner the public
# ordinate's value, its exact value (certified) where it has one and
# otherwise a display value (not certified,
# .prior_density_route_corner_display()), never the sum of the densities of
# leaves that end and start there (the weights 1/3 and 2/3 on T / 2 and T,
# T ~ U(1, 2), have the density 2/3 at 1, not 4/3); within the rounding band
# of a corner the computed value where the ordinate is exact (certified when
# they agree) and the display value where it is refused. A transformation's
# certificates next to the image of its source's support hull and at 0 come
# from its ordinate there as well (.prior_density_route_value_certified()).
.prior_density_route_corner_values <- function(route, x, values, certified = NULL){

  corners <- .prior_density_route_corners(route)
  points <- unique(corners$value)
  checked <- if(identical(route$type, "transform") && !is.null(certified)){
    extra <- c(.prior_density_route_hull(route), 0)
    unique(extra[is.finite(extra)])
  }else{
    numeric()
  }
  if(length(points) + length(checked) == 0L){
    return(if(is.null(certified)) values else structure(as.numeric(values), certified = certified))
  }
  values <- as.numeric(values)
  corner_band <- .prior_density_route_corner_band(route, points)
  checked_band <- .prior_density_route_corner_band(route, checked)
  for(i in which(is.finite(x))){
    near_corner <- abs(x[i] - points) <= corner_band
    if(any(near_corner)){
      ordinate <- .prior_density_route_ordinate(route, x[i])
      if(isTRUE(ordinate$exact)){
        height <- .prior_density_ordinate_height_value(ordinate)
        if(any(points == x[i])){
          values[i] <- height
        }
        if(!is.null(certified)){
          certified[i] <- .prior_density_ordinate_certifies(ordinate, values[i])
        }
      }else{
        values[i] <- .prior_density_route_corner_display(route, x[i], points[near_corner])
        if(!is.null(certified)){
          certified[i] <- FALSE
        }
      }
    }else if(!is.null(certified) && any(abs(x[i] - checked) <= checked_band)){
      certified[i] <- .prior_density_route_value_certified(route, x[i], values[i])
    }
  }
  if(is.null(certified)) values else structure(values, certified = certified)
}

# The display value of a mixture or transformation at a value at or next to
# its corners 'near' (when its ordinate is refused there): at a corner c the
# mean of the one-sided limits there on the sides where the complete law has
# support (.prior_density_route_local_support(); Inf next to a pole, NA where
# a limit has no display value), and next to it the limit on the value's side
# (0 where that side has no support).
.prior_density_route_corner_display <- function(route, value, near){

  corner <- if(value %in% near) value else near[which.min(abs(value - near))]
  heights <- tryCatch(.prior_density_route_display_sides(route, corner),
                      error = function(error) c(NA_real_, NA_real_))
  sides <- .prior_density_route_local_support(route, corner)
  supported <- c(sides$below, sides$above)
  if(value != corner){
    side <- if(value < corner) 1L else 2L
    return(if(supported[side]) heights[side] else 0)
  }
  if(!any(supported)){
    return(0)
  }
  mean(heights[supported])
}

# The one-sided limits (left, right) of the continuous density of a route at
# 'value' for display: a leaf's density there on each side where its support
# reaches the value (a scale product's limit at a corner whose own double is
# not exact as well, 'forced'), weighted over a mixture, and through a
# transformation the source's at the origin of a corner matched there (or at
# the inverse image) with the map's Jacobian, swapped by a decreasing map.
.prior_density_route_display_sides <- function(route, value){

  switch(
    route$type,
    "atom" = c(0, 0),
    "mixture" = {
      positive <- route$weights > 0
      weights <- route$weights[positive] / sum(route$weights[positive])
      out <- c(0, 0)
      for(i in seq_along(weights)){
        out <- out + weights[[i]] * .prior_density_route_display_sides(route$components[positive][[i]], value)
      }
      out
    },
    "transform" = {
      arguments <- .prior_density_route_transform_arguments(route)
      if(is.null(arguments) || !route$transformation %in% c("lin", "exp", "exp_lin", "tanh")){
        return(c(NA_real_, NA_real_))
      }
      corners <- .prior_density_route_corners(route)
      origin <- unique(corners$origin[corners$value == value])
      if(length(origin) == 0L){
        origin <- .prior_density_route_transform_source_value(route, value)
      }
      if(length(origin) != 1L || !is.finite(origin)){
        return(c(NA_real_, NA_real_))
      }
      jacobian <- switch(
        route$transformation,
        "lin"     = abs(arguments$b),
        "exp"     = value,
        "tanh"    = 1 - value^2,
        "exp_lin" = abs(arguments$b) * exp(arguments$a) * origin^(arguments$b - 1)
      )
      out <- .prior_density_route_display_sides(route$source, origin) / jacobian
      if(.prior_density_route_transform_decreasing(route)) rev(out) else out
    },
    {
      height <- if(identical(route$type, "scale_product")){
        .prior_density_ordinate_height_value(.prior_scale_product_ordinate(route$spec, value, route$n_grid, forced = TRUE))
      }else{
        .prior_density_route_density(route, value)
      }
      ends <- .prior_density_route_support_intervals(route)
      c(if(any(ends[, 1L] < value)) height else 0, if(any(ends[, 2L] > value)) height else 0)
    }
  )
}

# The certificates of batched quadrature values 'values' at 'x' accepted at
# the batch's relative tolerance 'batch_relative': a scale product's value is
# certified when that tolerance, the relative error of its kernel and the
# bound of its location error (which refuses an image of a bound of the
# factor within its band of an end of the multiplier's support) add up to at
# most the ordinates' 1e-4 of the value, as its ordinate adds them
# (.prior_scale_product_quadrature_ordinate()); at a corner its ordinate
# decides. Values of other quadrature leaves are not certified.
.prior_density_route_batch_certified <- function(route, x, values, batch_relative){

  if(!identical(route$type, "scale_product") || length(x) == 0L){
    return(rep(FALSE, length(x)))
  }
  spec <- route$spec
  setup <- .prior_scale_product_breakpoint_setup(spec)
  corners <- .prior_scale_product_corners(spec)$value
  relative <- .prior_linear_density_refinement_tolerance()$relative
  kernel <- .prior_scale_product_kernel_error(spec)
  vapply(seq_along(x), function(i){
    if(x[i] %in% corners){
      return(.prior_density_route_value_certified(route, x[i], values[i]))
    }
    distance <- (x[i] - spec$offset) / spec$scale
    location <- tryCatch(.prior_scale_product_location_error(spec, distance, setup, x[i]),
                         BayesTools_numerical_condition = function(condition) Inf)
    is.finite(values[i]) && values[i] >= .Machine$double.xmin && is.finite(location) &&
      (batch_relative + kernel) * values[i] + location <= relative * values[i]
  }, logical(1))
}

# Density of a quadrature leaf (conditional-normal mixture, scale product or
# two-term convolution) at the values 'x'. Values outside a bounded support hull
# are zero; the leaf's special values (offsets, support bounds and meeting
# points, which its ordinate classifies structurally), all values of a leaf
# whose integrand has an integrable singularity, and values whose batched
# integral does not meet the acceptance criterion take the ordinate's own
# value; all other values share one batched quadrature of the ordinate's
# integrand over the ordinate's breakpoints
# (.prior_density_quadrature_batch()), within a relative error of 1e-8 (or
# 'relative'). With
# 'batch_singular', the values of a conditional-normal or scale-product leaf
# with a singular integrand, which the batched bisection cannot resolve to
# 1e-8, are batched as well, with the acceptance criterion of their ordinates
# (a relative error of 1e-4, .prior_linear_density_refinement_tolerance()),
# unless a term of the leaf has a strong singularity (an exponent below 0.1,
# .prior_density_strong_singularity(), where that error estimate is not
# reliable); the display grids of route products use it
# (.prior_linear_density_route_product()).
.prior_density_route_quadrature_density <- function(route, x, batch_singular = FALSE, certify = FALSE,
                                                    relative = NULL){

  if(identical(route$type, "truncated_normal_convolution")){
    # the closed form needs no quadrature
    return(.prior_truncated_normal_convolution_density(route$spec, x))
  }
  plan <- switch(
    route$type,
    "conditional_normal" = .prior_conditional_normal_density_plan(route$spec, x, batch_singular),
    "scale_product"      = .prior_scale_product_density_plan(route$spec, x, batch_singular),
    "convolution"        = .prior_convolution_density_plan(route$spec, x)
  )
  zero <- if(is.null(plan$zero)) rep(FALSE, length(x)) else plan$zero
  out <- rep(NA_real_, length(x))
  out[zero] <- 0
  tolerance <- .prior_density_quadrature_tolerance()
  if(!is.null(relative)){
    tolerance$relative <- relative
  }
  if(!is.null(plan$integrand)){
    if(!isTRUE(plan$batch)){
      tolerance$relative <- .prior_linear_density_refinement_tolerance()$relative
    }
    # the omitted far tail of a scale product over the Beta-product law
    # enters the batched values' error estimates; a value it refuses takes
    # its ordinate, which adds it to its error as well (and, when refused
    # for it, keeps no display estimate)
    batched <- .prior_density_quadrature_batch(
      plan$integrand, plan$breakpoints, tolerance,
      omitted = if(is.function(plan$omitted)) exp(plan$omitted())
    )
    out[!zero & !plan$special] <- batched
  }
  accepted <- which(!zero & !is.na(out))
  ordinate <- which(!zero & (plan$special | is.na(out)))
  results <- lapply(x[ordinate], .prior_density_route_ordinate, route = route)
  out[ordinate] <- vapply(results, function(result){
    height <- .prior_density_ordinate_height_value(result)
    if(is.na(height) && is.null(result$provenance$inverse_moment)){
      # display only: a quadrature that converged but misses the relative
      # acceptance criterion of ordinates (a far-tail density) is drawn,
      # unless it was refused for a part its integrand omits (it then has no
      # estimate); the quadrature of an offset ordinate is its inverse moment
      # E[1 / |s|], not the density, so such an offset is not drawn
      estimate <- result$provenance$integration$estimate
      if(is.numeric(estimate) && length(estimate) == 1L && is.finite(estimate)){
        height <- estimate
      }
    }
    height
  }, numeric(1))
  if(certify){
    certified <- rep(FALSE, length(x))
    accepted <- setdiff(accepted, ordinate)
    certified[accepted] <- .prior_density_route_batch_certified(route, x[accepted], out[accepted], tolerance$relative)
    certified[ordinate] <- vapply(seq_along(ordinate), function(i){
      .prior_density_ordinate_certifies(results[[i]], out[ordinate[i]])
    }, logical(1))
    certified[zero] <- vapply(x[zero], .prior_density_route_value_certified, logical(1), route = route, height = 0)
    attr(out, "certified") <- certified
  }
  out
}

# Whether a route has a leaf of one of the 'types'.
.prior_density_route_has_leaf <- function(route, types){

  if(is.null(route)){
    return(FALSE)
  }
  switch(
    route$type,
    "mixture"   = any(vapply(route$components, .prior_density_route_has_leaf,
                             logical(1), types = types)),
    "transform" = .prior_density_route_has_leaf(route$source, types),
    route$type %in% types
  )
}

.prior_density_route_has_quadrature <- function(route){

  .prior_density_route_has_leaf(route, c("conditional_normal", "scale_product",
                                         "log_scale_product", "convolution",
                                         "ordered_product", "beta_product_power"))
}

# Values a plotted density of the route must include: 'points' (atoms,
# offsets of scale mixtures and products, where the density may peak or be
# infinite, normal means, and meeting points of convolution bounds) and the
# finite support bounds of scalar terms and of scale products and
# convolutions, where the density may jump: 'lower' bounds (the support of
# the term lies above them) and 'upper' bounds (below them). The density at
# such a bound is the one-sided limit inside the term's support.
.prior_density_route_display_points <- function(route){

  empty <- list(points = numeric(), lower = numeric(), upper = numeric())
  combine <- function(parts){
    list(points = unlist(lapply(parts, `[[`, "points"), use.names = FALSE),
         lower  = unlist(lapply(parts, `[[`, "lower"), use.names = FALSE),
         upper  = unlist(lapply(parts, `[[`, "upper"), use.names = FALSE))
  }
  finite <- function(values) values[is.finite(values)]
  hull <- function(points, hull){
    list(points = finite(points), lower = finite(hull[1L]), upper = finite(hull[2L]))
  }
  switch(
    route$type,
    "atom" = list(points = finite(route$locations), lower = numeric(), upper = numeric()),
    "scalar" = {
      bounds <- .prior_density_route_prior_bounds(route$prior)
      if(identical(route$source_transform, "log")){
        bounds <- lapply(bounds, function(values) log(values[values > 0]))
      }
      bounds <- lapply(bounds, function(values) finite(route$offset + route$scale * values))
      # a negative scale maps lower bounds of the term to upper bounds
      if(route$scale < 0){
        bounds <- list(lower = bounds$upper, upper = bounds$lower)
      }
      list(points = numeric(), lower = bounds$lower, upper = bounds$upper)
    },
    "normal" = {
      normal <- .prior_density_ordinate_linear_normal(
        route$prior_list, route$weights, route$source_transforms, 0
      )
      list(points = finite(normal$provenance$mean), lower = numeric(), upper = numeric())
    },
    "conditional_normal" = list(points = finite(route$spec$additive_mean),
                                lower = numeric(), upper = numeric()),
    "scale_product" = hull(route$spec$offset, .prior_scale_product_hull(route$spec)),
    "beta_product_power" = hull(0, .prior_beta_product_power_hull(route$spec)),
    "ordered_product" = hull(
      c(route$spec$offset, .prior_ordered_product_constant_shift(route$spec)), route$spec$hull
    ),
    "convolution" = hull(.prior_convolution_meeting_points(route$spec),
                         .prior_convolution_hull(route$spec)),
    "mixture" = combine(lapply(route$components[route$weights > 0],
                               .prior_density_route_display_points)),
    "transform" = {
      source <- .prior_density_route_display_points(route$source)
      arguments <- .prior_density_ordinate_transform_arguments(
        route$transformation, route$arguments
      )
      if(!is.character(route$transformation) || is.null(arguments)){
        empty
      }else{
        map <- function(values){
          finite(suppressWarnings(.density.prior_transformation_x(
            values, route$transformation, arguments
          )))
        }
        # 'lin' and 'exp_lin' with a negative 'b' are decreasing and map
        # lower bounds to upper bounds ('tanh' and 'exp' are increasing)
        decreasing <- route$transformation %in% c("lin", "exp_lin") && arguments$b < 0
        list(points = map(source$points),
             lower  = map(if(decreasing) source$upper else source$lower),
             upper  = map(if(decreasing) source$lower else source$upper))
      }
    },
    empty
  )
}

# Finite lower and upper truncation bounds of a simple prior or of the
# components of a mixture or spike-and-slab prior (point components are
# atoms, not bounds).
.prior_density_route_prior_bounds <- function(prior){

  if(is.prior.spike_and_slab(prior) || is.prior.mixture(prior)){
    bounds <- lapply(prior, .prior_density_route_prior_bounds)
    return(list(
      lower = unlist(lapply(bounds, `[[`, "lower"), use.names = FALSE),
      upper = unlist(lapply(bounds, `[[`, "upper"), use.names = FALSE)
    ))
  }
  empty <- list(lower = numeric(), upper = numeric())
  if(!is.prior.simple(prior) || is.prior.point(prior) || is.prior.discrete(prior)){
    return(empty)
  }
  bounds <- prior$truncation[c("lower", "upper")]
  if(!all(vapply(bounds, function(bound) is.numeric(bound) && length(bound) == 1L,
                 logical(1)))){
    return(empty)
  }
  lapply(bounds, function(bound) bound[is.finite(bound)])
}

# The route with the numerical grids of its leaves without a structural
# representation built once (plotted densities evaluate a route repeatedly).
.prior_density_route_with_grids <- function(route){

  if(is.null(route)){
    return(route)
  }
  switch(
    route$type,
    "unknown" = {
      if(!is.null(route$recipe) && is.null(route$grid)){
        route$grid <- .prior_density_route_recipe_grid(route$recipe)
      }
      route
    },
    "mixture" = {
      route$components <- lapply(route$components, .prior_density_route_with_grids)
      route
    },
    "transform" = {
      route$source <- .prior_density_route_with_grids(route$source)
      route
    },
    route
  )
}

# The continuous density of an ordinate result: its height when structural
# (Inf for an infinite density, 0 for a structural zero), NA otherwise.
.prior_density_ordinate_height_value <- function(ordinate){

  behavior <- .prior_density_ordinate_continuous_behavior(ordinate)
  if(identical(behavior, "infinite")){
    return(Inf)
  }
  if(identical(behavior, "zero")){
    return(0)
  }
  if(identical(behavior, "regular") && !is.na(ordinate$log_density)){
    return(exp(ordinate$log_density))
  }
  NA_real_
}

# Continuous density of offset + scale * S (S = log(T) for a log source) at
# 'x' for a scalar prior, a finite mixture of them, or a point prior (no
# continuous part).
.prior_density_scalar_density <- function(prior, x, offset, scale, source_transform = NULL){

  if(scale == 0 || is.prior.none(prior) || is.prior.point(prior) ||
     is.prior.discrete(prior)){
    return(rep(0, length(x)))
  }
  if(is.prior.mixture(prior) || is.prior.spike_and_slab(prior)){
    weights <- .prior_density_ordinate_mixture_weights(prior)
    if(is.null(weights)){
      return(rep(NA_real_, length(x)))
    }
    out <- numeric(length(x))
    for(i in which(weights > 0)){
      out <- out + weights[[i]] *
        .prior_density_scalar_density(prior[[i]], x, offset, scale, source_transform)
    }
    return(out)
  }
  if(!is.prior.simple(prior)){
    return(rep(NA_real_, length(x)))
  }
  source <- (x - offset) / scale
  if(identical(source_transform, "log")){
    original <- exp(source)
    out <- mpdf(prior, original) * original / abs(scale)
    out[original == 0] <- 0
    return(out)
  }
  mpdf(prior, source) / abs(scale)
}

# Density of a named monotone output transformation y = g(s) at 'x':
# f_s(g^-1(y)) / |g'(g^-1(y))|, zero outside the transformation's image.
.prior_density_route_transform_density <- function(route, x, batch_singular = FALSE, certify = FALSE){

  certified <- rep(FALSE, length(x))
  arguments <- .prior_density_ordinate_transform_arguments(
    route$transformation, route$arguments
  )
  if(!is.character(route$transformation) || is.null(arguments)){
    out <- rep(NA_real_, length(x))
    return(if(certify) structure(out, certified = certified) else out)
  }
  if(route$transformation %in% c("lin", "exp_lin") && arguments$b == 0){
    out <- rep(0, length(x))
    return(if(certify) structure(out, certified = !certified) else out)
  }
  source <- suppressWarnings(.density.prior_transformation_inv_grid(
    x, route$transformation, arguments
  ))
  out <- rep(0, length(x))
  inside <- is.finite(source)
  if(any(inside)){
    source_density <- .prior_density_route_density(route$source, source[inside], batch_singular, certify)
    if(certify){
      certified[inside] <- attr(source_density, "certified")
      source_density <- as.numeric(source_density)
    }
    out[inside] <- .density.prior_transformation_y(
      x[inside], source_density, route$transformation, arguments
    )
    if(certify){
      certified[inside] <- certified[inside] & !(source_density > 0 & out[inside] == 0) &
        .prior_density_route_inverse_exact(route, arguments, x[inside], source[inside], certified[inside])
    }
  }
  # the image of a zero source under exp_lin is a boundary whose density is
  # the ordinate's structural limit
  if(identical(route$transformation, "exp_lin") && any(x == 0)){
    out[x == 0] <- .prior_density_ordinate_height_value(
      .prior_density_route_ordinate(route, 0)
    )
  }
  if(certify){
    attr(out, "certified") <- certified
  }
  out
}

# Whether the inverses 'source' of the knots 'x' of a transformation are the
# exact ones (.prior_density_inverse_halfwidth() is 0: error-free arithmetic
# shows it), for the knots whose source heights are 'certified'. A knot
# reached through a rounded inverse is not certified: its stored value is a
# display estimate, while its public ordinate bounds the density over the
# interval of the exact inverse (.prior_density_ordinate_rounded_inverse());
# a grid does not repeat that bound at every knot.
.prior_density_route_inverse_exact <- function(route, arguments, x, source, certified){

  exact <- rep(FALSE, length(x))
  for(i in which(certified)){
    exact[i] <- identical(.prior_density_inverse_halfwidth(route$transformation, arguments, x[i], source[i]), 0)
  }
  exact
}

# Bounds (on the log scale, 'lower' and 'upper') of the density of a route at
# its values in [lo, hi] (.prior_density_inverse_variation()), from its
# components: atoms (none inside the interval), scalar leaves
# (.prior_density_scalar_interval_bound()), the normal leaf (its densities at
# the ends and at its mean inside the interval), mixtures (the weighted sum
# of the components' bounds), the power of one share
# (.prior_beta_product_power_interval_bound()) and named transformations of
# these (.prior_density_route_transform_interval_bound()). The numerical
# leaves have no closed-form critical points
# (.prior_density_route_numerical_interval_bound()), except that a
# convolution of two terms with bounded densities is Lipschitz continuous
# (.prior_convolution_interval_bound()); NULL for an unknown route. 'at'
# (NULL or a list of 'value' and 'log_density') is the route's exact regular
# ordinate at a value in [lo, hi] that the caller has already evaluated
# (the source ordinate that a rounded inverse serves), which the leaves use
# in place of an evaluation of their own.
.prior_density_route_interval_bound <- function(route, lo, hi, at = NULL){

  switch(
    route$type,
    "convolution" = .prior_convolution_interval_bound(route, lo, hi, at),
    "atom"      = .prior_density_atom_interval_bound(route$locations[route$probability > 0], lo, hi),
    "scalar"    = .prior_density_scalar_interval_bound(route$prior, route$offset, route$scale,
                                                       route$source_transform, lo, hi),
    "normal"    = .prior_density_route_normal_interval_bound(route, lo, hi),
    "mixture"   = .prior_density_bound_sum(
      lapply(route$components, .prior_density_route_interval_bound, lo = lo, hi = hi), route$weights
    ),
    "transform" = .prior_density_route_transform_interval_bound(route, lo, hi),
    "beta_product_power" = if(.prior_beta_share_is(route$spec$law)){
      .prior_beta_product_power_interval_bound(route$spec, lo, hi)
    }else{
      .prior_density_route_numerical_interval_bound(route, lo, hi, at)
    },
    "unknown"   = NULL,
    .prior_density_route_numerical_interval_bound(route, lo, hi, at)
  )
}

# The range of the density of a numerical leaf (scale and ordered products,
# convolutions, conditional normals, the power of a product of two shares)
# over [lo, hi], from its exact regular densities at the ends and at the
# midpoint, and NULL (no bound) where the interval lies within D_min of one of
# the leaf's structural points (.prior_density_route_structural_points(),
# .prior_density_structural_clearance(): the half-width delta of the interval
# and the magnitude a of the powers there). This is a bound under a
# structural assumption, not a proof: these leaves have no closed-form
# critical points, and the evaluation at three points sees the density's
# variation over the interval only where the density is smooth between the
# structural points and behaves as a power |x - x0|^(+-a) at them, so that
# over the interval at the distance D >= D_min it varies by at most about
# (a + 1) 2 delta / D, below the tolerance of exact ordinates. The leaves are
# built so: each is an integral, over the coordinates of its components, of
# the components' densities, which are smooth inside their supports and
# powers at their finite bounds (the Beta and gamma shapes, a positive finite
# density elsewhere; a vanishing density of another family is flatter than
# its power 1), with integration limits that move smoothly with x except
# where an image of a component's bound or atom in the leaf's coordinate (a
# product or a sum of component ends, as the construction gives) passes
# through x; there the density is a power of the distance with the exponent
# the sum of the components' powers plus one, which the magnitude bounds. A
# leaf with a Gaussian component is smooth everywhere except where its scale
# can vanish. Away from these points the evaluation is kept: it serves
# ordinates that the leaves served before, such as the density of an
# allocation variance at 0.1 (a scale product of the SD, whose square root is
# rounded). The inner point is the value 'at' where the caller already has
# the exact regular ordinate (.prior_density_route_interval_bound(); the
# midpoint otherwise), and the leaves with a batched certified quadrature
# (scale products, convolutions and conditional normals,
# .prior_density_route_certified()) evaluate the other points in one batch,
# which shares the quadrature's setup: the check then costs about one
# ordinate instead of three.
.prior_density_route_numerical_interval_bound <- function(route, lo, hi, at = NULL){

  structural <- .prior_density_route_structural_points(route)
  if(is.null(structural)){
    return(NULL)
  }
  delta <- (hi - lo) / 2
  for(i in seq_along(structural$value)){
    point <- structural$value[i]
    distance <- if(point < lo) lo - point else if(point > hi) point - hi else 0
    if(!.prior_density_structural_clearance(distance, delta, structural$magnitude[i])){
      return(NULL)
    }
  }
  known <- !is.null(at) && at$value >= lo && at$value <= hi && is.finite(at$log_density)
  points <- if(known) c(lo, hi) else c(lo, (lo + hi) / 2, hi)
  # the batched values carry the quadrature's relative error, which widens
  # the range on the log scale by at most -log(1 - relative)
  margin <- 0
  values <- if(route$type %in% c("scale_product", "convolution", "conditional_normal")){
    margin <- -log1p(-.prior_density_check_relative())
    heights <- .prior_density_route_certified(route, points, relative = .prior_density_check_relative())
    ifelse(attr(heights, "certified") & is.finite(heights) & heights > 0, log(pmax(heights, 0)), NA_real_)
  }else{
    vapply(points, function(x){
      ordinate <- .prior_density_route_ordinate(route, x)
      if(isTRUE(ordinate$exact) && identical(ordinate$behavior, "regular") && !is.na(ordinate$log_density) &&
         is.finite(ordinate$log_density)) ordinate$log_density else NA_real_
    }, numeric(1))
  }
  values <- c(values, if(known) at$log_density)
  if(anyNA(values)){
    return(NULL)
  }
  list(lower = min(values) - margin, upper = max(values) + margin)
}

# The relative error of the batched quadrature that the bounds of numerical
# leaves over the interval of a rounded inverse evaluate
# (.prior_density_route_numerical_interval_bound(),
# .prior_convolution_interval_bound()): a hundredth of the tolerance of exact
# ordinates, whose acceptance criterion the values still meet, rather than
# the 1e-8 of display grids, which costs the bound as much as the ordinate.
.prior_density_check_relative <- function(){

  .prior_linear_density_refinement_tolerance()$relative / 100
}

# The range of the density of a convolution leaf c + w_A A + w_B B over
# [lo, hi] (.prior_density_route_interval_bound()) from its Lipschitz
# constant: f(x) = int f_A'(a) f_B'(x - c - a) da for the densities of
# A' = w_A A and B' = w_B B, so
#   |f(x + d) - f(x)| <= sup f_A' int |f_B'(t + d) - f_B'(t)| dt <= |d| sup f_A' TV(f_B')
# and symmetrically, where TV is the total variation (its jumps at truncation
# bounds included). A density with k modes on the line has TV <= 2 k sup, and
# sup f_A' = sup f_A / |w_A|, TV(f_B') = TV(f_B) / |w_B|, so the constant is
#   L = 2 min(k_A, k_B) sup f_A sup f_B / (|w_A| |w_B|),
# with the suprema bounded rigorously (.prior_density_interval_log_supremum()).
# Qualify the terms whose densities are bounded and have at most k modes:
# the normal, lognormal, t, Laplace, inverse gamma, exponential and uniform
# densities, gamma with a shape of at least 1 and Beta with both shapes at
# least 1 (k = 1; a truncation keeps a density unimodal) and the moment and
# inverse-moment densities (k = 2). A gamma shape or a Beta shape below 1
# has an infinite density at its bound and other families are not listed:
# they keep the structural screen (.prior_density_route_numerical_interval_bound()).
# The bound holds at every value, so it certifies the continuous junctions
# of such convolutions (the meeting points of the terms' bounds inside the
# support, where the density has a kink, as U(0, 1) + U(0, 1) at 1, or
# vanishes to an order of at least 1), where the screen refuses; next to a
# junction where a term's density is infinite (a pole of the convolution, or
# a cusp |x - m|^e with e < 1) no constant exists and the screen keeps its
# refusal. From the exact regular ordinate f(s) at a value s of the interval
# ('at', or the midpoint evaluated here), f lies within f(s) (1 -+ r) with
# r = L max(s - lo, hi - s) / f(s); the bound is used where it is within the
# tolerance of exact ordinates, and the structural screen otherwise.
.prior_convolution_interval_bound <- function(route, lo, hi, at = NULL){

  fallback <- function() .prior_density_route_numerical_interval_bound(route, lo, hi, at)
  log_lipschitz <- .prior_convolution_log_lipschitz(route$spec)
  if(is.na(log_lipschitz)){
    return(fallback())
  }
  # a midpoint evaluated here carries the quadrature's relative error, which
  # 'margin' (on the log scale) adds to both the ratio and the range
  margin <- 0
  if(is.null(at) || !(at$value >= lo && at$value <= hi)){
    middle <- lo / 2 + hi / 2
    height <- .prior_density_route_certified(route, middle, relative = .prior_density_check_relative())
    if(!isTRUE(attr(height, "certified")) || !is.finite(height) || !(height > 0)){
      return(fallback())
    }
    margin <- -log1p(-.prior_density_check_relative())
    at <- list(value = middle, log_density = log(as.numeric(height)))
  }
  if(!is.finite(at$log_density)){
    return(fallback())
  }
  # the distance of the farthest end, rounded upward
  reach <- max(at$value - lo, hi - at$value) * (1 + 4 * .Machine$double.eps)
  ratio <- exp(log_lipschitz + log(reach) - (at$log_density - margin))
  if(!(ratio < 1)){
    return(fallback())
  }
  range <- list(lower = at$log_density - margin + log1p(-ratio),
                upper = at$log_density + margin + log1p(ratio))
  if(expm1(range$upper - range$lower) > .prior_linear_density_refinement_tolerance()$relative){
    return(fallback())
  }
  range
}

# The logarithm of the Lipschitz constant of the density of a convolution
# leaf (.prior_convolution_interval_bound()); NA where a term does not
# qualify.
.prior_convolution_log_lipschitz <- function(spec){

  modes <- function(prior){
    switch(prior$distribution,
           "normal" = , "lognormal" = , "t" = , "laplace" = , "invgamma" = , "exp" = , "uniform" = 1,
           "gamma" = if(prior$parameters$shape >= 1) 1 else NA_real_,
           "beta" = if(prior$parameters$alpha >= 1 && prior$parameters$beta >= 1) 1 else NA_real_,
           "moment" = , "invmoment" = 2,
           NA_real_)
  }
  k <- c(modes(spec$first), modes(spec$second))
  log_sup <- c(.prior_density_interval_log_supremum(spec$first, -Inf, Inf),
               .prior_density_interval_log_supremum(spec$second, -Inf, Inf))
  log_weights <- log(abs(c(spec$weight, spec$other)))
  if(anyNA(k) || anyNA(log_sup) || !all(is.finite(c(log_sup, log_weights)))){
    return(NA_real_)
  }
  log(2 * min(k)) + sum(log_sup) - sum(log_weights)
}

# The structural points of a numerical leaf (.prior_density_route_numerical_interval_bound()),
# where its density can be infinite, zero to a non-integer order or not
# smooth: 'value' (finite doubles) and the 'magnitude' a of the power of the
# density there (a bound: the sum of the components' power magnitudes plus
# one, .prior_density_bound_power_magnitude(), with the square-root map of a
# share doubling its power). Per leaf type:
# - scale product c + k T m(S): its offset, the ends of its hull and its
#   corners, the images of the factor's bounds times the mapped multiplier's
#   ends (.prior_scale_product_corners());
# - convolution c + w_A A + w_B B: the meeting points of the terms' bounds
#   (.prior_convolution_meetings(), its hull ends among them);
# - conditional normal a + b s: smooth, but for a pure scale mixture (no
#   additive SD) the additive mean, where the scale vanishes at a bound 0 of
#   the multiplier;
# - ordered product m + sum_j c_j(B) T_j: the shifts s(B) at the corners of
#   the shares and their sums with the scaled bounds of the total (the hull's
#   candidates, .prior_ordered_product_hull()); with normal totals, the means
#   at the corners where the conditional SD vanishes;
# - power of a product of two shares: 0 and its top;
# - log-scale products and truncated-normal convolutions have a Gaussian part
#   with a positive SD and are smooth.
# NULL for a leaf whose structure is not listed.
.prior_density_route_structural_points <- function(route){

  points <- function(value, magnitude){
    keep <- is.finite(value)
    list(value = value[keep], magnitude = rep_len(magnitude, length(value))[keep])
  }
  spec <- route$spec
  switch(
    route$type,
    "scale_product" = {
      corners <- .prior_scale_product_corners(spec)
      multiplier <- if(.prior_beta_product_is(spec$multiplier)){
        .prior_beta_product_power_magnitude(spec$multiplier)
      }else{
        .prior_density_bound_power_magnitude(spec$multiplier)
      }
      if(!is.null(spec$map)){
        multiplier <- 2 * multiplier + 1
      }
      points(c(spec$offset, .prior_scale_product_hull(spec), corners$value),
             .prior_density_bound_power_magnitude(spec$factor) + multiplier + 1)
    },
    "convolution" = {
      meetings <- .prior_convolution_meetings(spec)
      points(vapply(meetings, `[[`, numeric(1), "value"), vapply(meetings, `[[`, numeric(1), "magnitude"))
    },
    "conditional_normal" = {
      bounds <- spec$bounds
      if(spec$additive_sd == 0 && any(bounds == 0)){
        points(spec$additive_mean, .prior_density_bound_power_magnitude(spec$multiplier) + 2)
      }else{
        points(numeric(), numeric())
      }
    },
    "ordered_product" = {
      state <- .prior_ordered_product_state(spec, .prior_ordered_product_corners(spec$structure))
      shares <- sum(vapply(spec$structure$coordinates, function(coordinate){
        max(abs(coordinate$a - 1), abs(coordinate$b - 1))
      }, numeric(1)))
      if(identical(spec$mode, "normal")){
        # the conditional normal law degenerates where its SD vanishes
        return(points(unlist(state$mean)[unlist(state$sd) == 0], shares + 2))
      }
      total <- spec$terms[[spec$random_terms[[1L]]]]$total
      bounds <- unlist(total$truncation[c("lower", "upper")], use.names = FALSE)
      bounds <- bounds[is.finite(bounds)]
      value <- unlist(lapply(seq_along(state$shift), function(i){
        c(state$shift[[i]],
          if(length(bounds) > 0L) state$shift[[i]] + .prior_ordered_product_bound_products(state$scale[[i]], bounds))
      }))
      points(c(spec$offset, spec$hull, value),
             shares + .prior_density_bound_power_magnitude(total) + 1)
    },
    "beta_product_power" = points(c(0, spec$top), if(.prior_beta_product_is(spec$law)){
      .prior_beta_product_power_magnitude(spec$law)
    }else{
      max(abs(spec$law$alpha - 1), abs(spec$law$beta - 1))
    } / spec$b + 2),
    "log_scale_product" = ,
    "truncated_normal_convolution" = points(numeric(), numeric()),
    NULL
  )
}

# The largest magnitude |p - 1| of the power of a simple continuous prior's
# density at its finite bounds (.prior_density_bound_exponent(); 1 where it is
# not classified), 0 without one.
.prior_density_bound_power_magnitude <- function(prior){

  bounds <- unlist(prior$truncation[c("lower", "upper")], use.names = FALSE)
  bounds <- bounds[is.finite(bounds)]
  if(length(bounds) == 0L){
    return(0)
  }
  max(vapply(bounds, function(bound){
    exponent <- .prior_density_bound_exponent(prior, bound)
    if(is.na(exponent)) 1 else abs(exponent - 1)
  }, numeric(1)))
}

# The magnitude of the powers of the density of a product of two Beta shares
# at its ends: p^(a_min - 1) log(1 / p)^(m - 1) at 0 (one more for the
# logarithm) and (1 - p)^(b_1 + b_2 - 1) at 1.
.prior_beta_product_power_magnitude <- function(law){

  max(abs(min(law$alpha) - 1) + 1, abs(sum(law$beta) - 1))
}

# Bounds of the density of the normal leaf (a sum of normal terms, a normal
# density with the mean of its provenance) over [lo, hi]: its densities at
# the ends and at the mean inside the interval.
.prior_density_route_normal_interval_bound <- function(route, lo, hi){

  ends <- lapply(c(lo, hi), function(x) .prior_density_route_ordinate(route, x))
  mean <- ends[[1L]]$provenance$mean
  if(!is.numeric(mean) || length(mean) != 1L || !is.finite(mean)){
    return(NULL)
  }
  ordinates <- c(ends, if(mean > lo && mean < hi) list(.prior_density_route_ordinate(route, mean)))
  values <- vapply(ordinates, function(ordinate){
    if(isTRUE(ordinate$exact) && identical(ordinate$behavior, "regular") && !is.na(ordinate$log_density) &&
       ordinate$log_density < Inf) ordinate$log_density else NA_real_
  }, numeric(1))
  if(anyNA(values)){
    return(NULL)
  }
  list(lower = min(values), upper = max(c(values, if(any(values == -Inf)) log(.Machine$double.xmin))))
}

# Bounds of the density of a named transformation y = g(s) of a route over
# [lo, hi]: the source values lie in the inverse images of the ends, each
# widened by the half-width of its rounding (.prior_density_inverse_halfwidth()),
# and the density f_s(s) / |g'(s)| has the source's bound over them divided
# by the range of |g'| in y (log|b| for 'lin', log(y) for 'exp',
# log(1 - y^2) for 'tanh', log|b| + a / b + (1 - 1 / b) log(y) for 'exp_lin';
# monotone in y but for 'tanh' over 0), with a margin for its rounding.
.prior_density_route_transform_interval_bound <- function(route, lo, hi){

  transformation <- route$transformation
  arguments <- .prior_density_ordinate_transform_arguments(transformation, route$arguments)
  if(!is.character(transformation) || length(transformation) != 1L || is.null(arguments) ||
     !transformation %in% c("lin", "exp", "exp_lin", "tanh") ||
     (transformation %in% c("lin", "exp_lin") && arguments$b == 0) ||
     (transformation %in% c("exp", "exp_lin") && lo <= 0) ||
     (identical(transformation, "tanh") && (lo <= -1 || hi >= 1))){
    return(NULL)
  }
  inverse <- function(y){
    switch(
      transformation,
      "lin"     = (y - arguments$a) / arguments$b,
      "exp"     = log(y),
      "tanh"    = atanh(y),
      "exp_lin" = exp((log(y) - arguments$a) / arguments$b)
    )
  }
  ends <- c(lo, hi)
  source <- vapply(ends, inverse, numeric(1))
  delta <- vapply(1:2, function(i){
    .prior_density_inverse_halfwidth(transformation, arguments, ends[i], source[i])
  }, numeric(1))
  if(anyNA(delta) || any(!is.finite(source))){
    return(NULL)
  }
  source_ends <- c(mapply(.prior_double_beyond, source, delta, MoreArgs = list(direction = -1)),
                   mapply(.prior_double_beyond, source, delta, MoreArgs = list(direction = 1)))
  bound <- .prior_density_route_interval_bound(route$source, min(source_ends), max(source_ends))
  if(is.null(bound)){
    return(NULL)
  }
  log_derivative <- function(y){
    switch(
      transformation,
      "lin"     = log(abs(arguments$b)),
      "exp"     = log(y),
      "tanh"    = log1p(-y^2),
      "exp_lin" = log(abs(arguments$b)) + arguments$a / arguments$b + (1 - 1 / arguments$b) * log(y)
    )
  }
  derivative <- vapply(c(ends, if(identical(transformation, "tanh") && lo < 0 && hi > 0) 0), log_derivative,
                       numeric(1))
  margin <- 8 * .Machine$double.eps * (1 + max(abs(derivative)))
  list(lower = bound$lower - max(derivative) - margin, upper = bound$upper - min(derivative) + margin)
}

# A route without a structural representation: linear interpolation of its
# own numerical grid (display only; no refinement), built from its recipe
# unless .prior_density_route_with_grids() stored it.
.prior_density_route_grid_density <- function(route, x){

  if(is.null(route$recipe)){
    return(rep(NA_real_, length(x)))
  }
  grid <- if(is.null(route$grid)) .prior_density_route_recipe_grid(route$recipe) else route$grid
  if(identical(grid, "unavailable")){
    return(rep(NA_real_, length(x)))
  }
  if(is.null(grid$density)){
    return(rep(0, length(x)))
  }
  stats::approx(grid$density$x, grid$density$y, xout = x, yleft = 0, yright = 0)$y *
    grid$density$mass
}

# Whether a leaf without a structural representation relies on a numerical
# grid with an unresolved product component (the grid's
# 'product_grid_resolution' record; .prior_linear_density_route_product()).
# Grids that .prior_density_route_with_grids() did not store are built.
.prior_density_route_unresolved_products <- function(route){

  if(is.null(route)){
    return(FALSE)
  }
  switch(
    route$type,
    "unknown" = {
      if(isTRUE(route$provenance$unverified_lasso_grid)) return(TRUE)
      if(is.null(route$recipe)){
        return(FALSE)
      }
      grid <- if(is.null(route$grid)) .prior_density_route_recipe_grid(route$recipe) else route$grid
      is.list(grid) && isFALSE(attr(grid, "product_grid_resolution", exact = TRUE)$resolved)
    },
    "mixture"   = any(vapply(route$components, .prior_density_route_unresolved_products, logical(1))),
    "transform" = .prior_density_route_unresolved_products(route$source),
    FALSE
  )
}

# The numerical grid of a route recipe ("unavailable" when it cannot be built).
.prior_density_route_recipe_grid <- function(recipe){

  tryCatch(
    .prior_linear_combination_density(
      prior_list        = recipe$prior_list,
      weights           = recipe$weights,
      n_grid            = recipe$n_grid,
      source_transforms = recipe$source_transforms,
      .defer            = FALSE
    ),
    error = function(e) "unavailable"
  )
}

# ---- numerical grids ---------------------------------------------------------

# The first product without a structural route that a route contains (its
# unknown route), NULL without one.
.prior_density_route_general_product <- function(route){

  if(is.null(route)){
    return(NULL)
  }
  switch(
    route$type,
    "unknown"   = if(identical(route$provenance$kind, "general_product")) route,
    "mixture"   = {
      for(component in route$components){
        found <- .prior_density_route_general_product(component)
        if(!is.null(found)) return(found)
      }
      NULL
    },
    "transform" = .prior_density_route_general_product(route$source),
    NULL
  )
}

# Whether a route contains a product without a structural route.
.prior_density_route_has_general_product <- function(route){

  !is.null(.prior_density_route_general_product(route))
}

# Numerical grids stand in only for combinations of simple terms without a
# structural route: a product grid is capped in size and cannot be refined
# reliably, so a product without a structural route is unavailable for
# inference.
.prior_linear_density_check_grid <- function(route, quantity = NULL){

  product <- .prior_density_route_general_product(route)
  if(!is.null(product)){
    message <- if(identical(product$provenance$cause, "leaf_cap")){
      paste0(
        "The prior density of this linear combination is unavailable: the ",
        "mixture expansion of its 'multiply_by' product exceeds the leaf cap, ",
        "and numerical product grids are not used for inference. ",
        "Evaluate the terms separately."
      )
    }else{
      paste0(
        "The prior density of this linear combination is unavailable: its ",
        "'multiply_by' product has no structural density route (a non-normal ",
        "additive term, several products, or several non-normal multiplied ",
        "terms), and numerical product grids are not used for inference. ",
        "Evaluate the terms separately."
      )
    }
    if(identical(quantity, "probability")){
      stop(errorCondition(message, call = NULL,
        class = c("BayesTools_prior_region_route_unavailable",
                  "BayesTools_hypothesis_region")))
    }
    stop(message, call. = FALSE)
  }
  invisible(TRUE)
}
