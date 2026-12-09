
.bt_JAGS_bridge_formula_design_list <- function(formula_design){

  if(inherits(formula_design, "BayesTools_formula_design")){
    parameter <- formula_design$parameter
    if(is.null(parameter) || length(parameter) != 1L || !nzchar(parameter)){
      parameter <- ""
    }
    out <- list(formula_design)
    names(out) <- parameter
    return(out)
  }
  if(!is.list(formula_design)){
    return(list())
  }

  design_names <- names(formula_design)
  if(is.null(design_names)){
    design_names <- rep("", length(formula_design))
  }
  for(i in seq_along(formula_design)){
    if(!nzchar(design_names[i]) &&
       inherits(formula_design[[i]], "BayesTools_formula_design") &&
       !is.null(formula_design[[i]]$parameter) &&
       length(formula_design[[i]]$parameter) == 1L){
      design_names[i] <- formula_design[[i]]$parameter
    }
  }
  names(formula_design) <- design_names
  formula_design
}

.bt_JAGS_bridge_design_parameter_name <- function(design, fallback = ""){

  if(inherits(design, "BayesTools_formula_design") &&
     is.character(design$parameter) &&
     length(design$parameter) == 1L &&
     !is.na(design$parameter) &&
     nzchar(design$parameter)){
    return(design$parameter)
  }
  if(is.character(fallback) && length(fallback) == 1L &&
     !is.na(fallback) && nzchar(fallback)){
    return(fallback)
  }

  ""
}

.bt_JAGS_bridge_validate_formula_random_design <- function(parameter, fitted,
                                                          rebuilt){

  if(!identical(fitted$random_effects_interface, rebuilt$random_effects_interface)){
    .bt_JAGS_bridge_random_design_mismatch(
      parameter,
      "random-effect interface differs"
    )
  }

  fitted_all <- .bt_formula_design_random_effects(fitted)
  rebuilt_all <- .bt_formula_design_random_effects(rebuilt)
  fitted_blocks <- .bt_JAGS_bridge_random_block_names(fitted_all)
  rebuilt_blocks <- .bt_JAGS_bridge_random_block_names(rebuilt_all)
  if(!identical(fitted_blocks, rebuilt_blocks)){
    .bt_JAGS_bridge_random_design_mismatch(
      parameter,
      "random-effect block names or order differ"
    )
  }
  if(!identical(
    .bt_JAGS_bridge_random_compile_metadata(fitted),
    .bt_JAGS_bridge_random_compile_metadata(rebuilt)
  )){
    .bt_JAGS_bridge_random_design_mismatch(
      parameter,
      "random-effect compile metadata differ"
    )
  }

  for(block in fitted_blocks){
    fitted_term <- fitted_all[[match(block, fitted_blocks)]]
    rebuilt_term <- rebuilt_all[[match(block, rebuilt_blocks)]]
    .bt_JAGS_bridge_validate_random_term(
      parameter = parameter,
      block = block,
      fitted = fitted_term,
      rebuilt = rebuilt_term
    )
  }

  .bt_JAGS_bridge_validate_formula_random_compile(
    parameter = parameter,
    design = fitted,
    label = "fitted"
  )
  .bt_JAGS_bridge_validate_formula_random_compile(
    parameter = parameter,
    design = rebuilt,
    label = "rebuilt"
  )

  invisible(TRUE)
}

.bt_JAGS_bridge_validate_formula_random_compile <- function(parameter, design,
                                                            label){

  random_effects <- .bt_formula_design_random_effects(design)
  blocks <- .bt_JAGS_bridge_random_block_names(random_effects)
  modes <- .bt_random_effects_compile_modes_from_terms(random_effects)
  if(!identical(names(modes), blocks)){
    .bt_JAGS_bridge_random_design_mismatch(
      parameter,
      paste0(label, " random-effect compile metadata is missing block names")
    )
  }

  expected <- .bt_JAGS_bridge_random_compile_metadata_from_terms(random_effects)
  stored <- .bt_JAGS_bridge_random_compile_metadata_from_policy(
    design$random_effects_compile
  )
  if(!is.null(stored) &&
     !identical(expected, stored)){
    .bt_JAGS_bridge_random_design_mismatch(
      parameter,
      paste0(label, " random-effect compile metadata is inconsistent with random-effect terms")
    )
  }

  for(random_i in seq_along(random_effects)){
    .bt_JAGS_bridge_validate_random_term(
      parameter = parameter,
      block = blocks[[random_i]],
      fitted = random_effects[[random_i]],
      rebuilt = random_effects[[random_i]]
    )
  }

  invisible(TRUE)
}

.bt_JAGS_bridge_random_compile_metadata <- function(design){

  .bt_JAGS_bridge_random_compile_metadata_from_terms(
    .bt_formula_design_random_effects(design)
  )
}

.bt_JAGS_bridge_random_compile_metadata_from_terms <- function(random_effects){

  modes <- .bt_random_effects_compile_modes_from_terms(random_effects)
  blocks <- names(modes)

  list(
    sampled = blocks[modes == "sampled"],
    marginalized = blocks[modes == "marginalized"],
    mode = modes
  )
}

.bt_JAGS_bridge_random_compile_metadata_from_policy <- function(policy){

  if(is.null(policy)){
    return(NULL)
  }
  .bt_check_random_effects_compile(policy)
  if(is.null(policy$mode)){
    return(NULL)
  }

  list(
    sampled = if(is.null(policy$sampled)) character() else policy$sampled,
    marginalized = if(is.null(policy$marginalized)) character() else policy$marginalized,
    mode = policy$mode
  )
}

.bt_JAGS_bridge_random_block_names <- function(random_effects){

  if(length(random_effects) == 0L){
    return(character())
  }

  vapply(random_effects, function(random_term){
    block_name <- random_term$block_name
    if(is.null(block_name) || length(block_name) != 1L){
      return("")
    }
    as.character(block_name)
  }, character(1))
}

.bt_JAGS_bridge_validate_random_term <- function(parameter, block, fitted,
                                                rebuilt){

  if(!identical(.bt_JAGS_bridge_random_term_structure(fitted),
                .bt_JAGS_bridge_random_term_structure(rebuilt))){
    .bt_JAGS_bridge_random_design_mismatch(
      parameter,
      "random-effect covariance structure differs",
      block = block
    )
  }
  if(.bt_random_effect_rebuilt_block_differs(fitted, rebuilt, "grouping")){
    .bt_JAGS_bridge_random_design_mismatch(
      parameter,
      "random-effect grouping label differs",
      block = block
    )
  }
  if(.bt_random_effect_rebuilt_block_differs(fitted, rebuilt, "group_levels")){
    .bt_JAGS_bridge_random_design_mismatch(
      parameter,
      "random-effect group levels or their order differ",
      block = block
    )
  }
  if(!identical(fitted$n_groups, rebuilt$n_groups) ||
     !identical(fitted$n_columns, rebuilt$n_columns)){
    .bt_JAGS_bridge_random_design_mismatch(
      parameter,
      "random-effect group or column counts differ",
      block = block
    )
  }
  # (a CAR block's columns are matched by their time coordinates)
  comparable <- function(random_term, names) .bt_random_effect_comparable_column_names(random_term, names)
  if(!identical(comparable(fitted, fitted$column_names), comparable(rebuilt, rebuilt$column_names)) ||
     !identical(comparable(fitted, fitted$raw_column_names), comparable(rebuilt, rebuilt$raw_column_names))){
    .bt_JAGS_bridge_random_design_mismatch(
      parameter,
      "random-effect design column names differ",
      block = block
    )
  }
  if(!identical(fitted$contrast_owner, rebuilt$contrast_owner) ||
     !identical(
       .bt_random_effect_comparable_contrast_matrices(fitted),
       .bt_random_effect_comparable_contrast_matrices(rebuilt)
     )){
    .bt_JAGS_bridge_random_design_mismatch(
      parameter,
      "random-effect factor basis owner or concrete matrices differ",
      block = block
    )
  }
  if(!identical(dim(fitted$model_matrix), dim(rebuilt$model_matrix)) ||
     !identical(comparable(fitted, colnames(fitted$model_matrix)), comparable(rebuilt, colnames(rebuilt$model_matrix)))){
    .bt_JAGS_bridge_random_design_mismatch(
      parameter,
      "random-effect model matrix shape or columns differ",
      block = block
    )
  }
  if(!identical(
    unname(fitted$model_matrix),
    unname(rebuilt$model_matrix)
  )){
    .bt_JAGS_bridge_random_design_mismatch(
      parameter,
      "random-effect model matrix values differ",
      block = block
    )
  }
  if(!identical(as.integer(fitted$group_map),
                as.integer(rebuilt$group_map))){
    .bt_JAGS_bridge_random_design_mismatch(
      parameter,
      "random-effect group map differs",
      block = block
    )
  }
  if(!identical(fitted$sd_multiply_by, rebuilt$sd_multiply_by)){
    .bt_JAGS_bridge_random_design_mismatch(
      parameter,
      paste0(
        "the 'multiply_by' multipliers of its random-effect SDs differ (",
        .bt_random_sd_multiplier_change(fitted, rebuilt), ")"
      ),
      block = block
    )
  }
  if(.bt_random_effect_rebuilt_block_differs(fitted, rebuilt, "sd_source")){
    .bt_JAGS_bridge_random_design_mismatch(
      parameter,
      paste0(
        "random-effect SD sources or allocations, their declared inputs, or ",
        "parameter_source(values = ) callbacks differ (callbacks are compared by identity, ",
        "including their environment, so inputs built again by the same helper differ; omit ",
        "the formula inputs to use the stored design)"
      ),
      block = block,
      class = "BayesTools_refit_required"
    )
  }
  if(!identical(
    .bt_JAGS_bridge_structured_index_metadata(fitted),
    .bt_JAGS_bridge_structured_index_metadata(rebuilt)
  )){
    .bt_JAGS_bridge_random_design_mismatch(
      parameter,
      "structured random-effect index metadata differ",
      block = block
    )
  }
  if(!identical(
    .bt_JAGS_bridge_car_metadata(fitted),
    .bt_JAGS_bridge_car_metadata(rebuilt)
  )){
    .bt_JAGS_bridge_random_design_mismatch(
      parameter,
      "CAR random-effect index metadata differ",
      block = block
    )
  }
  if(.bt_random_effect_rebuilt_block_differs(fitted, rebuilt, "correlation")){
    .bt_JAGS_bridge_random_design_mismatch(
      parameter,
      "random-effect correlation metadata differ",
      block = block
    )
  }
  if(!identical(fitted$parameterization_requested,
                rebuilt$parameterization_requested) ||
     !identical(fitted$parameterization_resolved,
                rebuilt$parameterization_resolved) ||
     !identical(fitted$parameterization_reason,
                rebuilt$parameterization_reason) ||
     !identical(fitted$parameterization_policy,
                rebuilt$parameterization_policy) ||
     !identical(fitted$mean_translation, rebuilt$mean_translation)){
    .bt_JAGS_bridge_random_design_mismatch(
      parameter,
      "random-effect parameterization differs",
      block = block
    )
  }
  if(!identical(
    .bt_JAGS_bridge_group_covariance_metadata(fitted),
    .bt_JAGS_bridge_group_covariance_metadata(rebuilt)
  )){
    .bt_JAGS_bridge_random_design_mismatch(
      parameter,
      "random-effect group covariance metadata differ",
      block = block
    )
  }
  if(!identical(
    .bt_JAGS_bridge_latent_layout_metadata(fitted),
    .bt_JAGS_bridge_latent_layout_metadata(rebuilt)
  )){
    .bt_JAGS_bridge_random_design_mismatch(
      parameter,
      "random-effect latent layout differs",
      block = block
    )
  }

  invisible(TRUE)
}

# Whether a random-effect block rebuilt from supplied inputs differs from the
# fitted block in a 'property' that decides what its draws mean beyond its
# columns: its grouping variable ("grouping"), its group levels in their
# order ("group_levels"), the sources, multipliers and
# allocations of its SDs ("sd_source"), its correlation metadata, fixed
# values included ("correlation"), or its known covariance of the groups
# ("group_kernel"). Bridge sampling (.bt_JAGS_bridge_validate_random_term())
# and JAGS_formula_draws() (.bt_formula_rebuilt_design_check(), 'rebuild'
# TRUE) refuse such a rebuild. A rebuild evaluates existing draws, which hold
# the SDs and correlations: it compares what they mean, not their priors
# (.bt_random_effect_rebuilt_sd_metadata(),
# .bt_random_effect_rebuilt_correlation_metadata()).
.bt_random_effect_rebuilt_block_differs <- function(fitted, rebuilt, property, rebuild = FALSE){

  metadata <- switch(property,
    grouping     = function(random_term) random_term$group_label,
    group_levels = function(random_term) as.character(random_term$group_levels),
    sd_source    = if(rebuild) .bt_random_effect_rebuilt_sd_metadata else .bt_JAGS_bridge_scale_metadata,
    correlation  = if(rebuild) .bt_random_effect_rebuilt_correlation_metadata else .bt_JAGS_bridge_correlation_metadata,
    group_kernel = .bt_random_effect_group_covariance_metadata
  )

  !identical(metadata(fitted), metadata(rebuilt))
}

# The SD record a rebuild for existing draws compares: that of bridge
# sampling without the multipliers of the SDs (compared as resolved,
# .bt_formula_rebuilt_scalar_check()), except that a one-column block
# compares the sources of its SD (kind, and the name of an external source)
# and their allocation without the SD names, which an own SD takes from the
# structure (a one-column diag(), us(), or id() block is one block).
.bt_random_effect_rebuilt_sd_metadata <- function(random_term){

  record <- .bt_JAGS_bridge_scale_metadata(random_term)
  record$sd_multiply_by <- NULL
  if(!isTRUE(random_term$n_columns == 1L)){
    return(record)
  }
  binding <- record$sd_binding
  sources <- lapply(c(list(binding[["source"]]), binding$sources_by_column), function(source){
    source <- unclass(source)
    if(isTRUE(source$owned)) source$name <- NULL
    source
  })
  list(sources = Filter(Negate(is.null), sources),
       factors = c(binding[["factors"]], unlist(binding$factors_by_column, recursive = FALSE)),
       allocations = binding[c("true_allocation", "allocations")])
}

# The correlation record a rebuild for existing draws compares: the structure,
# the correlation parameters the draws hold, and a fixed correlation (as a
# number on its scale), without the prior of a sampled correlation, its scale
# (the draws hold the correlation on its own scale), or the nodes a centered
# compilation derives.
.bt_random_effect_rebuilt_correlation_metadata <- function(random_term){

  record      <- .bt_JAGS_bridge_correlation_metadata(random_term)
  correlation <- record[intersect(names(record), c(
    "type", "structure", "unit_columns", "rho_name", "parameter_name", "sample_fixed",
    "time_variable", "time_values", "distance_matrix"
  ))]
  if(is.numeric(correlation[["sample_fixed"]])){
    correlation[["sample_fixed"]] <- as.double(correlation[["sample_fixed"]])
    correlation[["rho_scale"]]    <- record[["rho_scale"]]
  }
  correlation
}

.bt_JAGS_bridge_latent_layout_metadata <- function(random_term){

  layout <- random_term$latent_layout
  if(is.null(layout)){
    return(NULL)
  }
  list(
    type = layout$type,
    structure = layout$structure,
    global_n_columns = layout$global_n_columns,
    n_groups = layout$n_groups,
    n_local = layout$n_local,
    group_columns = layout$group_columns,
    row_column = layout$row_column,
    row_local = layout$row_local,
    column_coordinates = layout$column_coordinates,
    node_names = layout$node_names
  )
}

.bt_JAGS_bridge_random_term_structure <- function(random_term){

  .bt_random_effect_structure(
    random_term,
    context = "Bridge sampling random-effect metadata"
  )
}

.bt_JAGS_bridge_scale_metadata <- function(random_term){

  list(
    sd_parameter_names = random_term$sd_parameter_names,
    # the multipliers the block applies to its SDs (none recorded by a design
    # saved without them, and by its rebuild)
    sd_multiply_by = random_term$sd_multiply_by,
    sd_binding = .bt_JAGS_bridge_sd_binding_metadata(
      random_term$sd_binding,
      n_columns = random_term$n_columns
    ),
    homogeneous_sd = .bt_random_effect_homogeneous_sd_metadata(
      random_term,
      context = "Bridge sampling random-effect metadata"
    )
  )
}

.bt_JAGS_bridge_sd_binding_metadata <- function(binding, n_columns = NULL){

  if(is.null(binding)){
    return(NULL)
  }

  .bt_check_random_sd_binding(binding)
  if(isTRUE(binding$true_allocation) &&
     length(binding$allocations) > 0L &&
     identical(binding$allocations[[1L]]$target, "sd_component")){
    .bt_check_random_sd_component_binding(
      binding = binding,
      n_columns = n_columns,
      context = "Bridge sampling random-effect metadata"
    )
  }
  out <- binding[intersect(
    names(binding),
    c(
      "application", "factors", "factors_by_column",
      "true_allocation", "allocations", "sd_component_names",
      "sd_component_terms", "sd_component_index_by_column"
    )
  )]
  out$source <- .bt_JAGS_bridge_parameter_source_metadata(binding$source)
  out$sources_by_column <- lapply(
    binding$sources_by_column,
    .bt_JAGS_bridge_parameter_source_metadata
  )
  if(!is.null(out$factors)){
    out$factors <- lapply(out$factors, .bt_JAGS_bridge_allocation_factor_metadata)
  }
  if(!is.null(out$factors_by_column)){
    out$factors_by_column <- lapply(out$factors_by_column, function(factors){
      lapply(factors, .bt_JAGS_bridge_allocation_factor_metadata)
    })
  }
  if(!is.null(out$allocations)){
    out$allocations <- lapply(out$allocations, .bt_JAGS_bridge_allocation_metadata)
  }

  out
}

.bt_JAGS_bridge_allocation_metadata <- function(allocation){

  if(is.null(allocation)){
    return(NULL)
  }

  allocation <- allocation[intersect(
    names(allocation),
    c(
      "label", "terms", "index", "target", "scale",
      "parent", "source", "factors", "parent_factors", "n_targets", "scale_name",
      "weight_name", "leaf_names", "leaf_terms",
      "leaf_index_by_column", "source_node", "weight_suffix",
      "scale_suffix", "sd_component_names", "sd_component_terms", "gate_only",
      "gate_action", "parameter",
      "sd_component_index_by_column", "inclusion"
    )
  )]
  if(!is.null(allocation$source)){
    allocation$source <- .bt_JAGS_bridge_parameter_source_metadata(allocation$source)
  }
  if(!is.null(allocation$factors)){
    allocation$factors <- lapply(allocation$factors, .bt_JAGS_bridge_allocation_factor_metadata)
  }
  if(!is.null(allocation$parent_factors)){
    allocation$parent_factors <- lapply(allocation$parent_factors, .bt_JAGS_bridge_allocation_factor_metadata)
  }
  if(!is.null(allocation$inclusion)){
    allocation$inclusion <- lapply(
      allocation$inclusion,
      .bt_JAGS_bridge_allocation_inclusion_metadata
    )
  }

  allocation
}

.bt_JAGS_bridge_allocation_factor_metadata <- function(factor){

  factor[intersect(
    names(factor),
    c("weight_name", "index", "scale", "n_targets", "inclusion_name",
      .bt_random_variance_allocation_redistribution_fields)
  )]
}

.bt_JAGS_bridge_allocation_inclusion_metadata <- function(inclusion){

  if(is.null(inclusion)){
    return(NULL)
  }

  inclusion[intersect(
    names(inclusion),
    c("component", "index", "prob_suffix", "prob_name", "indicator_name")
  )]
}

.bt_JAGS_bridge_parameter_source_metadata <- function(source){

  if(is.null(source)){
    return(NULL)
  }
  if(!is.list(source)){
    return(source)
  }

  source <- source[intersect(
    names(source),
    c(
      "name", "shape", "kind", "owned",
      "scale_name", "scale_suffix", "source", "values", "inputs"
    )
  )]
  if(!is.null(source$source)){
    source$source <- .bt_JAGS_bridge_parameter_source_metadata(source$source)
  }

  source
}

.bt_JAGS_bridge_structured_index_metadata <- function(random_term){

  index <- random_term$structured_index
  if(is.null(index)){
    return(NULL)
  }

  index[intersect(names(index), c("variables", "name", "label", "structure"))]
}

.bt_JAGS_bridge_car_metadata <- function(random_term){

  car <- random_term$car
  if(is.null(car)){
    return(NULL)
  }

  car[intersect(names(car), c("time_variable", "time_values", "distance_matrix"))]
}

.bt_JAGS_bridge_correlation_metadata <- function(random_term){

  structure <- .bt_JAGS_bridge_random_term_structure(random_term)
  correlation <- .bt_random_effect_correlation_metadata(
    random_term,
    structure = structure,
    context = "Bridge sampling random-effect metadata"
  )
  if(is.null(correlation)){
    return(NULL)
  }

  correlation[intersect(
    names(correlation),
    c(
      "type", "eta", "unit_columns", "primitive_names", "primitive_bounds",
      "structure", "rho_name", "sample_name", "prior_name", "parameter_name",
      "sample_fixed", "rho_scale", "bounds", "cholesky_name", "correlation_name",
      "time_variable", "time_values", "distance_matrix"
    )
  )]
}

.bt_JAGS_bridge_group_covariance_metadata <- function(random_term){

  .bt_random_effect_group_covariance_metadata(random_term)
}

# The refusal of a rebuilt random-effect design that does not match the
# fitted one, by the bridge and, for compile modes, by every rebuild
# (.bt_formula_rebuild_compile_modes_check(); 'context' names the route), with
# the condition classes 'class'.
.bt_JAGS_bridge_random_design_mismatch <- function(parameter, detail,
                                                   block = NULL,
                                                   context = "JAGS_bridgesampling()",
                                                   class = character()){

  stop(errorCondition(
    paste0(
      context, " rebuilt formula random-effect design does not match the fitted design for parameter '",
      parameter,
      "'",
      if(!is.null(block)) paste0(", block '", block, "'") else "",
      ": ",
      detail,
      ". Supply the same formula, data, scaling, and prior_random() metadata used to fit the model."
    ),
    class = c(class, "simpleError"),
    call = NULL
  ))
}

.JAGS_formula_scale_list_from_fit <- function(fit, formula_parameters){

  formula_scale <- attr(fit, "formula_scale")
  if(is.null(formula_scale) || length(formula_scale) == 0L){
    return(NULL)
  }

  scale_list <- vector("list", length(formula_parameters))
  names(scale_list) <- formula_parameters

  for(parameter in intersect(formula_parameters, names(formula_scale))){
    parameter_scale <- formula_scale[[parameter]]
    if(is.null(parameter_scale) || length(parameter_scale) == 0L){
      next
    }

    scaled_terms <- names(parameter_scale)
    if(is.null(scaled_terms) || length(scaled_terms) == 0L){
      next
    }

    parameter_prefix <- paste0(parameter, "_")
    predictor_terms  <- ifelse(
      startsWith(scaled_terms, parameter_prefix),
      substring(scaled_terms, nchar(parameter_prefix) + 1L),
      scaled_terms
    )

    scale_list[[parameter]] <- as.list(stats::setNames(rep(TRUE, length(predictor_terms)), predictor_terms))
  }

  scale_list <- scale_list[!vapply(scale_list, is.null, logical(1))]
  if(length(scale_list) == 0L){
    return(NULL)
  }

  return(scale_list)
}
