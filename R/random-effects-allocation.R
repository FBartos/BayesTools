# Internal random-effect variance-allocation helpers.

.bt_random_variance_allocation_target <- function(allocation){

  target <- allocation$target
  check_char(target, "allocation$target",
             allow_values = c("block", "sd_component"),
             allow_NA = FALSE)

  target
}

.bt_random_variance_allocation_scale <- function(allocation){

  scale <- allocation$scale
  check_char(scale, "allocation$scale",
             allow_values = c("total_variance", "mean_variance"),
             allow_NA = FALSE)

  scale
}

# The action of an allocation's closing gates. A declaration, bound record or
# saved fit without the field predates the option and removes variance.
.bt_random_variance_allocation_gate_action <- function(allocation){

  gate_action <- allocation$gate_action
  if(is.null(gate_action)){
    return("remove")
  }
  check_char(gate_action, "allocation$gate_action",
             allow_values = c("remove", "redistribute"), allow_NA = FALSE)

  gate_action
}

# A bound allocation record (block record, allocation metadata) stores the
# action only when it redistributes: a removal record keeps exactly the fields
# of a fit that predates the option, so stored and rebuilt designs of removal
# fits compare identical across versions.
.bt_random_variance_allocation_record_gate_action <- function(record, gate_action){

  if(identical(gate_action, "redistribute")){
    record$gate_action <- gate_action
  }

  record
}

.bt_random_variance_allocation_terms <- function(allocation, block_names,
                                                 used_blocks, n_allocations){

  terms <- allocation$terms
  target <- .bt_random_variance_allocation_target(allocation)
  if(is.null(terms)){
    if(!identical(target, "block") || n_allocations != 1L ||
       !is.null(allocation$parent)){
      stop(
        "A variance allocation prior without explicit 'terms' is supported only for a single root block allocation.",
        call. = FALSE
      )
    }
    terms <- setdiff(block_names, used_blocks)
    if(length(terms) < 2L){
      stop(
        "A variance allocation prior without explicit 'terms' requires at least two unallocated random-effect blocks.",
        call. = FALSE
      )
    }
  }

  if(identical(target, "block") && length(terms) < 2L &&
     !.bt_random_variance_allocation_gate_only(allocation, terms)){
    stop(
      "Block variance allocation requires at least two resolved random-effect blocks, ",
      "unless one block is supplied with a sole 'inclusion' gate and no 'weights'.",
      call. = FALSE
    )
  }

  if(identical(target, "sd_component") && length(terms) != 1L){
    stop("'target = \"sd_component\"' requires exactly one random-effect block in 'terms'.", call. = FALSE)
  }

  terms
}

.bt_random_variance_allocation_gate_only <- function(allocation,
                                                     terms = allocation$terms){

  if(!identical(.bt_random_variance_allocation_target(allocation), "block") ||
     length(terms) != 1L || !is.null(allocation$weights) ||
     is.null(allocation$inclusion)){
    return(FALSE)
  }
  # Labels of unnamed terms carry the terms as names; compare the values only.
  component_labels <- .bt_random_variance_allocation_component_labels(terms)
  identical(sort(names(allocation$inclusion)), sort(unname(component_labels)))
}

.bt_random_variance_allocation_component_labels <- function(terms){

  labels <- names(terms)
  if(!is.null(labels) && any(nzchar(labels))){
    if(any(!nzchar(labels))){
      stop("Variance allocation 'terms' must be either all named or all unnamed.", call. = FALSE)
    }
    if(anyDuplicated(labels)){
      stop("Variance allocation term labels must be unique.", call. = FALSE)
    }
    .bt_validate_random_effect_reserved_name(
      labels,
      context = "variance allocation component labels"
    )
    bad <- !grepl("^[A-Za-z][A-Za-z0-9_]*$", labels)
    if(any(bad)){
      stop("Variance allocation term labels must start with a letter and contain only letters, numbers, and underscores.", call. = FALSE)
    }
    return(labels)
  }

  labels <- vapply(terms, .bt_random_variance_allocation_label, character(1))
  if(anyDuplicated(labels)){
    stop("Variance allocation component labels must be unique after sanitization.", call. = FALSE)
  }

  labels
}

.bt_random_variance_allocation_prior <- function(allocation, K){

  allocation_prior <- allocation$weights
  if(is.null(allocation_prior)){
    allocation_prior <- prior("dirichlet", list(alpha = rep(1, K)))
  }
  .bt_check_random_allocation_prior(allocation_prior)
  if(K < 2L){
    stop(
      "Variance allocation requires at least two resolved targets.",
      call. = FALSE
    )
  }
  if(K != allocation_prior$parameters[["K"]]){
    .bt_random_allocation_dimension_stop(
      supplied = allocation_prior$parameters[["K"]],
      resolved = K
    )
  }

  allocation_prior
}

# The refusal of Dirichlet allocation weights whose dimension 'supplied'
# differs from the 'resolved' number of targets: the released sentence, the
# counts (for the SD components of random-effect block 'block'), that a
# single SD component takes no allocation, and 'remedy'.
.bt_random_allocation_dimension_stop <- function(supplied, resolved, block = NULL,
                                                 remedy = NULL){

  stop(errorCondition(
    paste0(
      "The Dirichlet allocation dimension must match the number of targeted random-effect terms. ",
      if(length(block) == 1L){
        paste0("Random-effect block '", block, "' resolves ", resolved,
               " SD component(s), but the allocation weights have ", supplied, ".")
      }else{
        paste0("The allocation resolves ", resolved, " target(s), but its weights have ",
               supplied, ".")
      },
      if(resolved == 1L){
        paste0(" A single SD component takes no allocation (SD-component variance allocation ",
               "requires at least two resolved SD components).")
      },
      if(!is.null(remedy)) paste0(" ", remedy)
    ),
    # a plain error in BayesTools 0.5.0
    class = c("BayesTools_random_allocation_dimension_mismatch",
              "BayesTools_random_effects_error", "simpleError"),
    supplied = supplied,
    resolved = resolved,
    block = block,
    call = NULL
  ))
}

# The remedies of an allocation dimension refusal of a block in which declared
# coding of a term without its lower-order term gives 'resolved' SD components
# and R coding 'R_resolved' (0 when the R-coded block does not build): the
# declared number of weights when it can be allocated, and R coding with its
# number, as a change of mode alone only when the 'supplied' weights match it.
.bt_random_allocation_coding_remedy <- function(supplied, resolved, R_resolved){

  R_coding <- "R coding (attr(formula, \"coding\") <- \"R\")"
  remedies <- c(
    if(resolved >= 2L) paste0("supply ", resolved, " allocation weights"),
    if(R_resolved >= 2L && R_resolved == supplied){
      paste0("use ", R_coding, ", which gives ", R_resolved,
             " SD components, as many as the supplied weights")
    }else if(R_resolved >= 2L){
      paste0("supply ", R_resolved, " allocation weights with ", R_coding,
             ", which gives ", R_resolved, " SD components")
    }
  )

  paste0(
    "Declared coding of a term without its lower-order term gives ", resolved, " SD component(s)",
    if(length(remedies) > 0L) paste0(": ", paste(remedies, collapse = ", or ")),
    "."
  )
}

.bt_validate_random_variance_allocation_block_overrides <- function(terms,
                                                                    prior_random){

  for(term in terms){
    override <- prior_random$blocks[[term]]
    if(!is.null(override)){
      override_cov_sd <- if(!is.null(override$covariance)) override$covariance$sd else NULL
      if(!is.null(override$sd) || !is.null(override$sd_source) ||
         !is.null(override_cov_sd) || !is.null(override$terms)){
        stop(
          "Random-effect block '", term,
          "' cannot supply block-specific SD, SD source, or term SD overrides while it is controlled by a variance allocation prior.",
          call. = FALSE
        )
      }
    }
  }

  invisible(TRUE)
}

.bt_random_variance_allocation_resolve_label <- function(allocation){

  label <- allocation$name
  .bt_random_variance_allocation_label(label)
}

.bt_random_variance_allocation_names <- function(parameter, label){

  scale_suffix <- paste0("_xRE_ALLOCx_", label, "__allocation_sd")
  weight_suffix <- paste0("_xRE_ALLOCx_", label, "__weight")

  list(
    scale_suffix = scale_suffix,
    weight_suffix = weight_suffix,
    scale_name = paste0(parameter, "_", scale_suffix),
    weight_name = paste0(parameter, "_", weight_suffix),
    # the internal sum of the open weights of a redistributing allocation
    active_weight_name = paste0(parameter, "__xRE_ALLOCx_", label, "__active_weight")
  )
}

# The allocation that owns a factor's weights and gates, and so the law of
# their configuration: recorded on a redistributing factor; for other
# factors, the allocation record (from 'allocations', e.g. a formula design's
# 'random_allocations') that declares the factor's weights or, for a
# gate-only factor, its gate. NULL when none does.
.bt_random_variance_allocation_factor_owner <- function(factor, allocations){

  if(!is.null(factor$allocation)){
    return(factor$allocation)
  }
  for(allocation in allocations){
    declared <- if(is.null(factor$weight_name)){
      isTRUE(allocation$gate_only) && !is.null(factor$inclusion_name) &&
        factor$inclusion_name %in% unlist(lapply(allocation$inclusion, `[[`, "indicator_name"))
    }else{
      identical(allocation$weight_name, factor$weight_name)
    }
    if(declared){
      return(allocation$label)
    }
  }

  NULL
}

.bt_random_variance_allocation_component_name <- function(parameter, label,
                                                          component_label){

  paste0(parameter, "__xRE_ALLOCx_", label, "__component_", component_label, "_sd")
}

.bt_random_variance_allocation_inclusion_names <- function(parameter, label,
                                                           component_label){

  stem <- paste0("_xRE_ALLOCx_", label, "__include_", component_label)
  list(
    prob_suffix = paste0(stem, "_prob"),
    prob_name = paste0(parameter, "_", stem, "_prob"),
    indicator_name = paste0(parameter, "_", stem, "_indicator")
  )
}

.bt_random_variance_allocation_inclusion_indicator_names <- function(formula_design){

  if(inherits(formula_design, "BayesTools_formula_design")){
    formula_design <- list(formula_design)
  }
  if(!is.list(formula_design)){
    return(character())
  }

  indicators <- character()
  collect_allocation <- function(allocation){
    if(!is.list(allocation) || !is.list(allocation$inclusion) ||
       length(allocation$inclusion) == 0L){
      return(invisible(NULL))
    }
    for(inclusion in allocation$inclusion){
      indicator_name <- inclusion$indicator_name
      if(is.character(indicator_name) && length(indicator_name) == 1L &&
         !is.na(indicator_name) && nzchar(indicator_name)){
        indicators <<- c(indicators, indicator_name)
      }
    }
    invisible(NULL)
  }

  for(design in formula_design){
    if(!inherits(design, "BayesTools_formula_design")){
      next
    }
    if(is.list(design$random_allocations)){
      for(allocation in design$random_allocations){
        collect_allocation(allocation)
      }
    }
    for(random_term in .bt_formula_design_random_effects(design)){
      binding <- random_term$sd_binding
      if(is.null(binding) || !is.list(binding$allocations)){
        next
      }
      for(allocation in binding$allocations){
        collect_allocation(allocation)
      }
    }
  }

  unique(indicators)
}

# One factor of an allocation chain: the component 'index' of the Dirichlet
# weights 'weight_name' (none for a gate-only factor) and its own inclusion
# gate. A weighted factor of a redistributing allocation with at least one
# gate also records how its multiplier reads the other components:
# 'peer_inclusion_names', the gate of every component in weight-index order
# (NA for an ungated component, its own gate at 'index'), the allocation's
# active-weight node 'active_weight_name', and the 'allocation' that owns the
# weights and gates. A factor without 'gate_action' removes variance, as every
# factor of a fit that predates the option.
.bt_random_variance_allocation_factor <- function(weight_name, index, scale,
                                                  n_targets,
                                                  inclusion_name = NULL,
                                                  peer_inclusion_names = NULL,
                                                  active_weight_name = NULL,
                                                  allocation = NULL){

  factor <- list(
    weight_name = weight_name,
    index = index,
    scale = scale,
    n_targets = n_targets,
    inclusion_name = inclusion_name
  )
  if(!is.null(peer_inclusion_names)){
    factor$gate_action <- "redistribute"
    factor$peer_inclusion_names <- peer_inclusion_names
    factor$active_weight_name <- active_weight_name
    factor$allocation <- allocation
  }

  factor
}

# Whether a factor divides its incoming variance among the open components.
.bt_random_variance_allocation_factor_redistributes <- function(factor){

  identical(factor$gate_action, "redistribute")
}

# Whether a bound block allocation divides its incoming variance among its open
# components: a weighted allocation with gates whose action redistributes
# (without gates, and for a gate-only allocation, the actions coincide).
.bt_random_variance_allocation_redistributes <- function(allocation){

  identical(.bt_random_variance_allocation_gate_action(allocation), "redistribute") &&
    identical(allocation$target, "block") && !isTRUE(allocation$gate_only) &&
    length(allocation$inclusion) > 0L
}

# The law of the gate configuration of an allocation node, kept apart from the
# evaluation of the allocation from its weights, gates and action: the
# independent Bernoulli gates of standalone allocations, as the prior inclusion
# probability of each gate in 'gate_names' (1 for NA, an ungated component;
# NA when a probability is not available).
.bt_random_variance_allocation_gate_probabilities <- function(gate_names,
                                                              prior_list){

  vapply(gate_names, function(name){
    if(is.na(name)) 1 else .bt_parameter_prior_density_gate_probability(prior_list, name)
  }, numeric(1), USE.NAMES = FALSE)
}

# The gate names a factor's value reads: its own gate and, for a
# redistributing factor, the gates of the other components.
.bt_random_variance_allocation_factor_gate_names <- function(factor){

  names <- c(factor$inclusion_name, factor$peer_inclusion_names)
  unique(names[!is.na(names) & nzchar(names)])
}

.bt_random_variance_allocation_redistribution_fields <- c(
  "gate_action", "peer_inclusion_names", "active_weight_name", "allocation"
)

.bt_check_random_variance_allocation_redistribution <- function(factor){

  fields <- .bt_random_variance_allocation_redistribution_fields
  present <- fields %in% names(factor)
  if(!any(present)){
    return(invisible(TRUE))
  }
  malformed <- function(){
    stop("Redistributing random-effect allocation factor metadata are malformed.", call. = FALSE)
  }
  if(!all(present) || !identical(factor$gate_action, "redistribute") ||
     is.null(factor$weight_name) ||
     !identical(factor$scale, "total_variance")){
    malformed()
  }
  peers <- factor$peer_inclusion_names
  if(!is.character(peers) || length(peers) != factor$n_targets ||
     all(is.na(peers)) || any(!is.na(peers) & !nzchar(peers)) ||
     anyDuplicated(peers[!is.na(peers)])){
    malformed()
  }
  own <- peers[[factor$index]]
  if(!identical(if(is.na(own)) NULL else own, factor$inclusion_name)){
    stop(
      "Redistributing random-effect allocation factor metadata must list the factor's own ",
      "inclusion gate at its weight index.",
      call. = FALSE
    )
  }
  for(field in c("active_weight_name", "allocation")){
    value <- factor[[field]]
    if(!is.character(value) || length(value) != 1L || is.na(value) || !nzchar(value)){
      malformed()
    }
  }

  invisible(TRUE)
}

.bt_check_random_variance_allocation_factor <- function(factor){

  if(!is.list(factor)){
    stop("Random-effect allocation factor metadata are missing canonical fields.", call. = FALSE)
  }
  gate_only <- is.null(factor$weight_name)
  if(gate_only){
    if(!is.numeric(factor$index) || length(factor$index) != 1L ||
       !is.na(factor$index) || !identical(factor$n_targets, 1L) ||
       is.null(factor$inclusion_name)){
      stop("Gate-only random-effect factor metadata are malformed.", call. = FALSE)
    }
  }else{
    if(!is.character(factor$weight_name) || length(factor$weight_name) != 1L ||
       is.na(factor$weight_name) || !nzchar(factor$weight_name)){
      stop("Random-effect allocation factor metadata are missing canonical 'weight_name'.", call. = FALSE)
    }
    if(!is.numeric(factor$index) || length(factor$index) != 1L ||
       is.na(factor$index) || factor$index != as.integer(factor$index) ||
       factor$index < 1L){
      stop("Random-effect allocation factor metadata are missing canonical 'index'.", call. = FALSE)
    }
  }
  check_char(factor$scale, "factor$scale",
             allow_values = c("total_variance", "mean_variance"),
             allow_NA = FALSE)
  if(!is.numeric(factor$n_targets) || length(factor$n_targets) != 1L ||
     is.na(factor$n_targets) || factor$n_targets != as.integer(factor$n_targets) ||
     factor$n_targets < if(gate_only) 1L else 2L){
    stop("Random-effect allocation factor metadata are missing canonical 'n_targets'.", call. = FALSE)
  }
  if(!gate_only && factor$index > factor$n_targets){
    stop("Random-effect allocation factor metadata reference a coordinate outside 'n_targets'.", call. = FALSE)
  }
  if(!is.null(factor$inclusion_name)){
    check_char(factor$inclusion_name, "factor$inclusion_name",
               allow_NA = FALSE)
  }
  .bt_check_random_variance_allocation_redistribution(factor)

  invisible(TRUE)
}

.bt_check_random_variance_allocation_factor_chain <- function(factors,
                                                              label = "factors"){

  if(!is.list(factors)){
    stop("Random-effect SD binding metadata are missing '", label, "'.", call. = FALSE)
  }
  for(factor_i in seq_along(factors)){
    .bt_check_random_variance_allocation_factor(factors[[factor_i]])
  }

  invisible(TRUE)
}

.bt_random_variance_allocation_root_source <- function(allocation,
                                                       allocation_names,
                                                       label,
                                                       terms){

  if(!is.null(allocation$sd_source)){
    .bt_check_random_sd_source(allocation$sd_source)
    source <- allocation$sd_source
    source$scale_name <- source$name
    source$scale_suffix <- NULL
    return(source)
  }

  total_prior <- .bt_random_effect_force_nonnegative_prior(
    prior = allocation$sd,
    name = paste0("variance allocation '", label, "' aggregate SD")
  )
  .bt_random_effect_check_scalar_sd_prior(
    total_prior,
    paste0("variance allocation '", label, "' aggregate SD")
  )
  total_prior <- .bt_random_effect_set_allocation_sd_metadata(
    total_prior,
    allocation = label,
    terms = terms,
    scale = allocation$scale
  )

  list(
    kind = "prior",
    name = allocation_names$scale_name,
    shape = "scalar",
    owned = TRUE,
    scale_name = allocation_names$scale_name,
    scale_suffix = allocation_names$scale_suffix,
    prior = total_prior
  )
}
