.bt_random_effect_latent_names <- function(random_term, n_groups, n_columns){

  check_int(n_groups, "n_groups", lower = 0, allow_NA = FALSE)
  check_int(n_columns, "n_columns", lower = 0, allow_NA = FALSE)
  layout <- random_term$latent_layout
  if(inherits(layout, "BayesTools_random_effect_structured_local_layout")){
    node_names <- layout$node_names
    if(!is.character(node_names) ||
       length(node_names) != layout$n_local ||
       anyNA(node_names) ||
       any(!nzchar(node_names)) ||
       anyDuplicated(node_names)){
      stop(
        "Random-effect local latent metadata",
        .bt_random_effect_metadata_block_detail(random_term),
        " must contain one unique, non-missing, non-empty character ",
        "node name per local latent cell.",
        call. = FALSE
      )
    }
    local_group <- layout$local_group
    local_column <- layout$local_column
    valid_local_indices <- is.numeric(local_group) &&
      is.numeric(local_column) &&
      length(local_group) == layout$n_local &&
      length(local_column) == layout$n_local &&
      !anyNA(local_group) &&
      !anyNA(local_column) &&
      all(is.finite(local_group)) &&
      all(is.finite(local_column)) &&
      all(local_group == as.integer(local_group)) &&
      all(local_column == as.integer(local_column)) &&
      all(local_group >= 1L) &&
      all(local_column >= 1L) &&
      all(local_group <= layout$n_groups) &&
      all(local_column <= layout$global_n_columns)
    if(!isTRUE(valid_local_indices)){
      stop(
        "Random-effect local latent metadata",
        .bt_random_effect_metadata_block_detail(random_term),
        " must contain one positive group and column index per local latent ",
        "cell within the stored dimensions.",
        call. = FALSE
      )
    }
    keep <- local_group <= n_groups & local_column <= n_columns
    return(node_names[keep])
  }

  .bt_random_effect_grid_names(paste0(random_term$parameter_stem, "_xRE_Zx"), n_groups, n_columns)
}

# The names '<stem>[group,column]' of every group and column of a block, as a
# groups-by-columns matrix.
.bt_random_effect_grid_names <- function(stem, n_groups, n_columns){

  matrix(paste0(stem, "[", rep(seq_len(n_groups), n_columns), ",",
                rep(seq_len(n_columns), each = n_groups), "]", recycle0 = TRUE),
         nrow = n_groups, ncol = n_columns)
}

# The SD of each design column of a block per draw: 'effective' TRUE gives
# the SD of its latent effects (the SD parameter times the 'multiply_by'
# multiplier of its prior, '<stem>_xRE_STDx'), for every consumer whose
# result depends on the scale of the random effects; FALSE the declared SD
# parameter, which summaries report. 'parameters' (bridge sampling) holds
# the natural scalar state a named multiplier may be read from.
.bt_random_effect_sd_draws <- function(random_term, n_columns, posterior,
                                       prior_list, effective,
                                       parameters = NULL){

  check_bool(effective, "effective")
  posterior <- .bt_random_effect_marginal_covariance_validate_posterior(
    posterior,
    allow_zero_columns = TRUE
  )
  out <- NULL
  if(.bt_random_effect_is_R2_owned(random_term)){
    # SDs that an R-squared budget owns, from the budget coordinates of the
    # draws (the monitored SD columns only when those are absent)
    out <- .bt_R2_random_sd_draws(random_term, posterior, prior_list)
    if(!is.null(out)){
      out <- out[, seq_len(n_columns), drop = FALSE]
    }
  }else if(!is.null(random_term$sd_binding) &&
     isTRUE(random_term$sd_binding$true_allocation)){
    .bt_check_random_sd_binding(random_term$sd_binding)
    allocation <- random_term$sd_binding$allocations[[1L]]
    target <- .bt_random_effect_allocation_target_metadata(allocation)
    .bt_random_effect_allocation_scale_metadata(allocation)
    if(identical(target, "sd_component")){
      .bt_check_random_sd_component_binding(
        binding = random_term$sd_binding,
        n_columns = n_columns,
        context = "Random-effect allocation metadata"
      )
    }else{
      .bt_random_effect_allocation_factors_metadata(allocation)
    }
    out <- .bt_random_effect_allocated_sd_draws(
      random_term = random_term,
      n_columns = n_columns,
      posterior = posterior,
      prior_list = prior_list
    )
  }

  if(is.null(out)){
    sd_names <- random_term$sd_parameter_names
    if(is.null(sd_names) || length(sd_names) != n_columns || any(is.na(sd_names))){
      return(NULL)
    }

    out <- matrix(NA_real_, nrow = nrow(posterior), ncol = n_columns)
    for(column in seq_len(n_columns)){
      values <- .bt_random_effect_parameter_draws(
        parameter_name = sd_names[column],
        posterior = posterior,
        prior_list = prior_list
      )
      if(is.null(values)){
        return(NULL)
      }
      out[, column] <- values
    }
  }

  if(effective){
    out <- .bt_random_effect_apply_sd_multipliers(
      sd_draws = out,
      random_term = random_term,
      posterior = posterior,
      prior_list = prior_list,
      parameters = parameters
    )
  }

  out
}

# Whether a block applies a 'multiply_by' multiplier to the SD of any column
# (a design saved without the record applies none).
.bt_random_effect_has_sd_multipliers <- function(random_term){

  multipliers <- random_term$sd_multiply_by
  is.list(multipliers) && any(!vapply(multipliers, is.null, logical(1)))
}

# The model parameters that multiply the SDs of a block's columns (named
# 'multiply_by' multipliers), and of the blocks of a formula design.
.bt_random_effect_sd_multiplier_parameters <- function(random_term){

  multipliers <- random_term$sd_multiply_by
  if(!is.list(multipliers)){
    return(character())
  }
  unique(unlist(Filter(is.character, multipliers), use.names = FALSE))
}

.bt_formula_design_random_sd_multiplier_parameters <- function(design){

  unique(unlist(lapply(
    .bt_formula_design_random_effects(design),
    .bt_random_effect_sd_multiplier_parameters
  ), use.names = FALSE))
}

# The effective SDs of a block's columns from their SD parameters 'sd_draws'
# (draws by columns; the first ncol(sd_draws) columns of the block): each
# column times the multiplier of its SD prior, a number or the draws of a
# model parameter (.bt_random_effect_sd_multiplier_values()).
.bt_random_effect_apply_sd_multipliers <- function(sd_draws, random_term,
                                                   posterior = NULL,
                                                   prior_list = NULL,
                                                   parameters = NULL){

  if(is.null(sd_draws) || !.bt_random_effect_has_sd_multipliers(random_term)){
    return(sd_draws)
  }
  multipliers <- random_term$sd_multiply_by
  for(column in seq_len(ncol(sd_draws))){
    if(is.null(multipliers[[column]])){
      next
    }
    sd_draws[, column] <- sd_draws[, column] * .bt_random_effect_sd_multiplier_values(
      multiply_by = multipliers[[column]],
      random_term = random_term,
      n_draws = nrow(sd_draws),
      posterior = posterior,
      prior_list = prior_list,
      parameters = parameters
    )
  }

  sd_draws
}

# The values of the multiplier 'multiply_by' of a block's SD over 'n_draws'
# draws: a number, or a model parameter read from 'parameters' (the natural
# scalar state of a bridge-sampling evaluation), the 'posterior' draws, or a
# point prior of 'prior_list'.
.bt_random_effect_sd_multiplier_values <- function(multiply_by, random_term,
                                                   n_draws, posterior = NULL,
                                                   prior_list = NULL,
                                                   parameters = NULL){

  if(is.numeric(multiply_by)){
    return(rep(multiply_by, n_draws))
  }
  if(is.list(parameters) && multiply_by %in% names(parameters)){
    value <- parameters[[multiply_by]]
    if(!is.numeric(value) || length(value) != 1L || !is.null(dim(value)) || !is.finite(value)){
      .bt_formula_transform_stop("A named random-effect SD multiplier must be one finite natural scalar.",
        reason = "malformed_multiplier_state", state = multiply_by)
    }
    return(rep(value, n_draws))
  }
  if(!is.null(posterior) && multiply_by %in% colnames(posterior)){
    return(as.numeric(posterior[, multiply_by]))
  }
  prior <- if(is.list(prior_list)) prior_list[[multiply_by]]
  if(is.prior.point(prior)){
    location <- .bt_formula_numeric_point(prior)
    if(!is.null(location)){
      return(rep(location, n_draws))
    }
  }

  .bt_JAGS_marglik_missing_columns(paste0(
    "The multiplier '", multiply_by, "' of the random-effect SDs of block '",
    random_term$block_name, "' is unavailable in the supplied draws."
  ))
}

# 'posterior' with the draws of the named SD multipliers of 'random_terms'
# that it lacks but that the fitted design 'design' retains: a scalar of the
# model data or a point prior as the fit resolved it (its 'state_constants',
# JAGS_formula_scale_finalize()), and an expression point
# (JAGS_formula_point_finalize()), replayed from its parents by the stored
# point resolver, as the multiplier of a fixed term is
# (.bt_formula_point_values()). Other missing multipliers stay missing.
.bt_random_effect_materialize_sd_multipliers <- function(posterior, design, prior_list,
                                                         random_terms = .bt_formula_design_random_effects(design)){

  owner <- design$point_expression_owner
  multipliers <- unique(unlist(lapply(random_terms, .bt_random_effect_sd_multiplier_parameters), use.names = FALSE))
  constants <- .bt_formula_state_constants(design$formula_scale)
  for(name in setdiff(intersect(multipliers, names(constants)), colnames(posterior))){
    posterior <- cbind(posterior, matrix(constants[[name]], nrow(posterior), 1L, dimnames = list(NULL, name)))
  }
  multipliers <- setdiff(intersect(multipliers, names(owner$points)), colnames(posterior))
  for(name in multipliers){
    prior <- if(is.list(prior_list) && is.prior(prior_list[[name]])) prior_list[[name]] else owner$prior_list[[name]]
    if(!is.prior.point(prior) || !is.expression(prior$parameters[["location"]])){
      next
    }
    values <- .bt_formula_point_values(name, prior, design, posterior, n_draws = nrow(posterior))
    posterior <- cbind(posterior, matrix(values[, 1L], ncol = 1L, dimnames = list(NULL, name)))
  }

  posterior
}

.bt_random_effect_allocation_target_metadata <- function(
    allocation,
    context = "Random-effect allocation metadata"){

  target <- allocation$target
  if(is.character(target) && length(target) == 1L &&
     !is.na(target) && target %in% c("block", "sd_component")){
    return(target)
  }

  stop(
    context,
    " are missing canonical 'allocation$target'.",
    call. = FALSE
  )
}

.bt_random_effect_allocation_scale_metadata <- function(
    allocation,
    context = "Random-effect allocation metadata"){

  scale <- allocation$scale
  if(is.character(scale) && length(scale) == 1L && !is.na(scale) &&
     scale %in% c("total_variance", "mean_variance")){
    return(scale)
  }

  stop(
    context,
    " are missing canonical 'allocation$scale'.",
    call. = FALSE
  )
}

.bt_random_effect_allocation_factors_metadata <- function(
    allocation,
    context = "Random-effect allocation metadata"){

  factors <- allocation$factors
  if(is.list(factors)){
    return(factors)
  }

  stop(
    context,
    " are missing canonical 'allocation$factors'.",
    call. = FALSE
  )
}

.bt_random_effect_allocation_parent_factors_metadata <- function(
    allocation,
    context = "Random-effect allocation metadata"){

  parent_factors <- allocation$parent_factors
  if(is.list(parent_factors)){
    return(parent_factors)
  }

  stop(
    context,
    " are missing canonical 'allocation$parent_factors'.",
    call. = FALSE
  )
}

.bt_random_effect_parameter_draws <- function(parameter_name, posterior,
                                             prior_list){

  if(parameter_name %in% colnames(posterior)){
    return(posterior[, parameter_name])
  }

  prior_name <- sub("\\[[0-9]+\\]$", "", parameter_name)
  if(!prior_name %in% names(prior_list)){
    return(NULL)
  }
  prior <- prior_list[[prior_name]]
  if(!is.prior.point(prior)){
    return(NULL)
  }

  location <- .bt_formula_numeric_point(prior)
  if(is.null(location)) .bt_formula_point_stop(prior_name,
    "missing_point_owner", "this scalar source reader has no expression replay owner")

  rep(location, nrow(posterior))
}

# Allocation-derived SDs of a block's columns from the registered allocation SD
# nodes of the block (one block SD, or one SD per SD component); NULL when a
# dependency is unavailable or the block has a row-indexed source.
.bt_random_effect_allocated_sd_draws <- function(random_term, n_columns,
                                                 posterior, prior_list){

  binding <- random_term$sd_binding
  if(is.null(binding) || !isTRUE(binding$true_allocation) ||
     length(binding$allocations) == 0L){
    return(NULL)
  }
  nodes <- .bt_dnode_random_sd_from_random_term(random_term)
  if(length(nodes) == 0L){
    return(NULL)
  }
  allocation <- binding$allocations[[1L]]
  node_index <- if(identical(.bt_random_effect_allocation_target_metadata(allocation), "sd_component")){
    .bt_check_random_sd_component_allocation(
      allocation = allocation,
      n_columns = n_columns,
      context = "Random-effect allocation metadata"
    )$leaf_index_by_column
  }else{
    rep(1L, n_columns)
  }

  lookup <- .bt_deterministic_lookup(posterior, prior_list)
  node_values <- vector("list", length(nodes))
  for(i in unique(node_index)){
    values <- .bt_deterministic_node_evaluate(nodes[[i]], lookup)
    if(is.null(values)){
      return(NULL)
    }
    node_values[[i]] <- values
  }
  out <- matrix(NA_real_, nrow = nrow(posterior), ncol = n_columns)
  for(column in seq_len(n_columns)){
    out[, column] <- node_values[[node_index[column]]][, 1L]
  }

  out
}

.bt_random_effect_apply_allocation_factors <- function(base, factors,
                                                       posterior,
                                                       prior_list){

  factor_plan <- .bt_random_effect_allocation_factor_plan(factors)
  .bt_random_effect_apply_allocation_factor_plan(
    base = base,
    factor_plan = factor_plan,
    posterior = posterior,
    prior_list = prior_list
  )
}

.bt_random_effect_allocation_factor_plan <- function(factors){

  factor_plan <- attr(
    factors,
    "BayesTools_random_effect_allocation_factor_plan",
    exact = TRUE
  )
  if(!is.null(factor_plan)){
    return(factor_plan)
  }

  .bt_random_effect_compile_allocation_factor_plan(factors)
}

.bt_random_effect_allocation_factors_with_plan <- function(factors){

  attr(
    factors,
    "BayesTools_random_effect_allocation_factor_plan"
  ) <- .bt_random_effect_compile_allocation_factor_plan(factors)

  factors
}

.bt_random_effect_compile_allocation_factor_plan <- function(factors){

  if(!is.list(factors)){
    stop(
      "Random-effect allocation metadata are missing canonical 'allocation$factors'.",
      call. = FALSE
    )
  }

  factor_plan <- vector("list", length(factors))
  for(factor_i in seq_along(factors)){
    factor <- factors[[factor_i]]
    .bt_check_random_variance_allocation_factor(factor)
    factor_plan[[factor_i]] <- .bt_random_variance_allocation_factor(
      weight_name = factor$weight_name,
      index = factor$index,
      scale = factor$scale,
      n_targets = factor$n_targets,
      inclusion_name = factor$inclusion_name,
      peer_inclusion_names = factor$peer_inclusion_names,
      active_weight_name = factor$active_weight_name,
      allocation = factor$allocation
    )
  }

  factor_plan
}

.bt_random_effect_apply_allocation_factor_plan <- function(base, factor_plan,
                                                           posterior,
                                                           prior_list){

  lookup <- .bt_deterministic_lookup(posterior, prior_list)
  .bt_dnode_allocation_chain(
    base = base,
    factors = factor_plan,
    weights_of = function(factor){
      .bt_deterministic_lookup_simplex(lookup, factor)
    },
    gate_of = function(factor){
      .bt_random_effect_allocation_gate_draws(
        parameter_name = factor$inclusion_name,
        posterior = posterior
      )
    },
    peer_gates_of = function(factor){
      .bt_dnode_allocation_peer_gates(factor, nrow(posterior), function(name){
        .bt_random_effect_allocation_gate_draws(name, posterior)
      })
    }
  )
}

.bt_random_effect_allocation_gate_draws <- function(parameter_name, posterior){

  if(is.null(parameter_name)){
    return(rep(1, nrow(posterior)))
  }
  if(!parameter_name %in% colnames(posterior)){
    return(NULL)
  }

  .bt_random_effect_allocation_gate_values(
    as.numeric(posterior[, parameter_name]),
    parameter_name
  )
}

# Draws of an allocation inclusion gate, checked to be 0/1 indicators.
.bt_random_effect_allocation_gate_values <- function(values, parameter_name){

  invalid <- !is.finite(values) | !(values %in% c(0, 1))
  if(any(invalid)){
    .bt_random_effect_allocation_out_of_support(
      "Random-effect allocation inclusion samples for '",
      parameter_name,
      "' must be Bernoulli indicators."
    )
  }

  values
}

.bt_random_effect_allocation_factor_chain_label <- function(factors){

  if(!is.list(factors) || length(factors) == 0L){
    return("")
  }

  labels <- vapply(factors, function(factor){
    if(!is.list(factor)){
      return("<malformed>")
    }
    gate <- if(is.character(factor$inclusion_name) &&
               length(factor$inclusion_name) == 1L &&
               !is.na(factor$inclusion_name) &&
               nzchar(factor$inclusion_name)){
      factor$inclusion_name
    }else{
      NULL
    }
    has_weight <- is.character(factor$weight_name) &&
      length(factor$weight_name) == 1L &&
      !is.na(factor$weight_name) &&
      is.numeric(factor$index) &&
      length(factor$index) == 1L &&
      !is.na(factor$index)
    if(has_weight){
      label <- paste0(factor$weight_name, "[", factor$index, "]")
      if(identical(factor$gate_action, "redistribute")){
        label <- paste0(label, " / ", factor$active_weight_name)
      }
      if(!is.null(gate)){
        label <- paste0(label, " * ", gate)
      }
      return(label)
    }
    if(!is.null(gate)){
      return(gate)
    }
    "<malformed>"
  }, character(1))

  paste0(" (", paste(labels, collapse = " -> "), ")")
}

.bt_random_effect_dirichlet_draws <- function(parameter_name, posterior,
                                             prior_list,
                                             prefer_weights = TRUE){

  if(!parameter_name %in% names(prior_list)){
    return(NULL)
  }
  prior <- prior_list[[parameter_name]]
  if(!is.prior.simplex(prior) || !identical(prior$distribution, "dirichlet")){
    return(NULL)
  }

  K <- prior$parameters[["K"]]
  cache <- .bt_random_effect_dirichlet_draw_cache(posterior)
  weight_names <- paste0(parameter_name, "[", seq_len(K), "]")
  if(isTRUE(prefer_weights) && all(weight_names %in% colnames(posterior))){
    cache_key <- .bt_random_effect_dirichlet_cache_key(parameter_name, K, "weights")
    if(!is.null(cache) && exists(cache_key, envir = cache, inherits = FALSE)){
      return(get(cache_key, envir = cache, inherits = FALSE))
    }
    weights <- .bt_random_effect_validate_dirichlet_weights(
      weights = posterior[, weight_names, drop = FALSE],
      parameter_name = parameter_name
    )
    .bt_random_effect_dirichlet_cache_assign(cache, cache_key, weights)
    return(weights)
  }
  eta_names <- paste0(
    .JAGS_prior_dirichlet_eta_name(parameter_name),
    "[", seq_len(K), "]"
  )
  if(all(eta_names %in% colnames(posterior))){
    cache_key <- .bt_random_effect_dirichlet_cache_key(parameter_name, K, "eta")
    if(!is.null(cache) && exists(cache_key, envir = cache, inherits = FALSE)){
      return(get(cache_key, envir = cache, inherits = FALSE))
    }

    weights <- .bt_random_effect_dirichlet_eta_weights(
      posterior[, eta_names, drop = FALSE],
      eta_names
    )
    return(.bt_random_effect_dirichlet_cache_return(
      weights = weights,
      cache = cache,
      cache_key = cache_key
    ))
  }

  if(all(weight_names %in% colnames(posterior))){
    cache_key <- .bt_random_effect_dirichlet_cache_key(parameter_name, K, "weights")
    if(!is.null(cache) && exists(cache_key, envir = cache, inherits = FALSE)){
      return(get(cache_key, envir = cache, inherits = FALSE))
    }
    weights <- .bt_random_effect_validate_dirichlet_weights(
      weights = posterior[, weight_names, drop = FALSE],
      parameter_name = parameter_name
    )
    .bt_random_effect_dirichlet_cache_assign(cache, cache_key, weights)
    return(weights)
  }

  NULL
}

# Dirichlet weights from draws of their gamma auxiliaries 'eta' (a draws x K
# matrix with the column names 'eta_names'), normalized per draw.
.bt_random_effect_dirichlet_eta_weights <- function(eta, eta_names){

  eta_sum <- rowSums(eta)
  invalid <- !is.finite(eta) | eta <= 0
  invalid_row <- !is.finite(eta_sum) | eta_sum <= 0
  if(any(invalid) || any(invalid_row)){
    if(any(invalid)){
      invalid_column <- col(eta)[which(invalid)[1L]]
      detail <- paste0(" for '", eta_names[invalid_column], "'")
    }else{
      detail <- paste0(" at row ", which(invalid_row)[1L])
    }
    .bt_random_effect_allocation_out_of_support(
      "Random-effect Dirichlet allocation auxiliary samples must be finite and positive",
      detail,
      "."
    )
  }

  eta / eta_sum
}

.bt_random_effect_dirichlet_draw_cache <- function(posterior){

  cache <- attr(
    posterior,
    "BayesTools_random_effect_dirichlet_draw_cache",
    exact = TRUE
  )
  if(is.environment(cache)){
    return(cache)
  }

  NULL
}

.bt_random_effect_dirichlet_cache_key <- function(parameter_name, K, mode){

  paste0(parameter_name, "\r", K, "\r", mode)
}

.bt_random_effect_dirichlet_cache_assign <- function(cache, cache_key, weights){

  if(!is.null(cache)){
    assign(cache_key, weights, envir = cache)
  }

  invisible(weights)
}

.bt_random_effect_dirichlet_cache_return <- function(weights, cache, cache_key){

  .bt_random_effect_dirichlet_cache_assign(
    cache = cache,
    cache_key = cache_key,
    weights = weights
  )

  weights
}

.bt_random_effect_validate_dirichlet_weights <- function(weights,
                                                         parameter_name){

  if(!is.matrix(weights) || ncol(weights) < 2L){
    .bt_random_effect_allocation_out_of_support(
      "Random-effect Dirichlet allocation samples for '",
      parameter_name,
      "' must be a matrix with at least two coordinates."
    )
  }
  invalid <- !is.finite(weights) | weights < 0
  if(any(invalid)){
    invalid_column <- col(weights)[which(invalid)[1L]]
    invalid_name <- colnames(weights)[invalid_column]
    if(is.null(invalid_name) || is.na(invalid_name) || !nzchar(invalid_name)){
      invalid_name <- paste0(parameter_name, "[", invalid_column, "]")
    }
    .bt_random_effect_allocation_out_of_support(
      "Random-effect Dirichlet allocation samples must be finite and non-negative for '",
      invalid_name,
      "'."
    )
  }
  sums <- rowSums(weights)
  n_coordinates <- ncol(weights)
  gamma_n <- n_coordinates * .Machine$double.eps /
    (1 - n_coordinates * .Machine$double.eps)
  roundoff_bound <- 8 * gamma_n * pmax(1, rowSums(abs(weights)))
  invalid_sum <- !is.finite(sums) | abs(sums - 1) > roundoff_bound
  if(any(invalid_sum)){
    row <- which(invalid_sum)[1L]
    .bt_random_effect_allocation_out_of_support(
      "Random-effect Dirichlet allocation samples for '",
      parameter_name, "' must sum to one; row ", row,
      " differs by ", format(abs(sums[row] - 1), digits = 17),
      ", exceeding the roundoff bound ",
      format(roundoff_bound[row], digits = 17), "."
    )
  }
  weights
}


.bt_random_effect_allocation_out_of_support <- function(...){

  stop(structure(
    list(
      message = paste0(...),
      call = NULL
    ),
    class = c(
      "BayesTools_random_effect_allocation_out_of_support",
      "BayesTools_random_effects_error",
      "error",
      "condition"
    )
  ))
}
