.bt_random_effect_summary_complete_scaled_samples <- function(random_term,
                                                              model_samples,
                                                              prior_list,
                                                              parameter = NULL,
                                                              formula_scale = NULL,
                                                              formula_design = NULL,
                                                              complete_correlation = TRUE,
                                                              shared_leaf = "stop",
                                                              apply_modifiers){

  check_bool(apply_modifiers, "apply_modifiers", allow_NA = FALSE)
  # (the SD leaves of a block with an external SD source, which has no SD draws)
  sd_names <- .bt_random_effect_unscale_leaf_names(random_term)
  if(length(sd_names) == 0L || is.null(parameter) ||
     is.null(formula_scale) || length(formula_scale) == 0L ||
     is.null(formula_scale[[parameter]]) || length(formula_scale[[parameter]]) == 0L){
    return(model_samples)
  }
  parameter_scale <- formula_scale[[parameter]]
  # a block with an external SD source of a fit saved before its
  # correlations were converted
  .bt_random_effect_external_sd_refit_check(random_term, parameter_scale, parameter)
  column_groups <- .random_sd_column_unscale_groups(
    random_sd_cols = sd_names,
    formula_scale = parameter_scale,
    prefix = parameter
  )
  if(is.null(column_groups) || length(column_groups) == 0L){
    return(model_samples)
  }
  if(.bt_random_effect_external_sd_block(random_term)){
    # only the correlations of the block are converted, with the relative SDs
    # of its columns (.random_sd_external_relative_sd())
    completed <- if(complete_correlation){
      .bt_random_effect_summary_complete_correlation_samples(
        random_term = random_term,
        model_samples = model_samples
      )
    }else{
      model_samples
    }
    unscaled <- .apply_random_sd_unscale(
      posterior = completed,
      random_sd_cols = sd_names,
      formula_scale = parameter_scale,
      prefix = parameter,
      formula_design = formula_design,
      shared_leaf = shared_leaf,
      prior_list = prior_list,
      apply_modifiers = apply_modifiers
    )
    attr(unscaled, "original_scale_correlation") <- TRUE
    return(unscaled)
  }

  sd_draws <- .bt_random_effect_sd_draws(
    random_term = random_term,
    n_columns = random_term$n_columns,
    posterior = model_samples,
    prior_list = prior_list,
    effective = FALSE
  )
  if(is.null(sd_draws)){
    .bt_random_effect_summary_missing_sd_stop(random_term)
  }

  fallback_columns <- .bt_random_effect_summary_sd_columns(random_term, sd_names)

  completed_sd <- sd_draws[, fallback_columns, drop = FALSE]
  colnames(completed_sd) <- sd_names
  completed <- model_samples
  existing <- sd_names %in% colnames(completed)
  if(any(existing)){
    completed[, sd_names[existing]] <- completed_sd[, existing, drop = FALSE]
  }
  if(any(!existing)){
    completed <- cbind(completed, completed_sd[, !existing, drop = FALSE])
  }
  if(complete_correlation){
    completed <- .bt_random_effect_summary_complete_correlation_samples(
      random_term = random_term,
      model_samples = completed
    )
  }
  correlation_required_groups <- if(.bt_random_effect_summary_requires_correlation(random_term)){
    random_term$block_name
  }else{
    NULL
  }

  unscaled <- .apply_random_sd_unscale(
    posterior = completed,
    random_sd_cols = sd_names,
    formula_scale = parameter_scale,
    prefix = parameter,
    correlation_required_groups = correlation_required_groups,
    formula_design = formula_design,
    shared_leaf = shared_leaf,
    apply_modifiers = apply_modifiers
  )
  # The unscaled correlation matrix columns hold the original-scale
  # correlations, which are defined also in singular draws where the
  # Cholesky coordinates are missing.
  attr(unscaled, "original_scale_correlation") <- TRUE

  unscaled
}

.bt_random_effect_summary_complete_correlation_samples <- function(random_term,
                                                                   model_samples){

  if(!.bt_random_effect_summary_requires_correlation(random_term)){
    return(model_samples)
  }

  n_columns <- random_term$n_columns
  L_names <- .bt_random_effect_cholesky_names(
    random_term = random_term,
    n_columns = n_columns
  )
  L_vector_names <- as.vector(L_names)
  # Unscaling writes the original-scale correlations into the correlation
  # matrix columns of LKJ blocks; complete them so that correlations of
  # singular draws (where the Cholesky factor is missing) are kept.
  correlation <- random_term$correlation
  R_names <- if(is.list(correlation) && identical(correlation$type, "lkj")){
    outer(
      seq_len(n_columns),
      seq_len(n_columns),
      Vectorize(function(row, column){
        paste0(random_term$parameter_stem, "_xRE_CORx_R[", row, ",", column, "]")
      })
    )
  }else{
    NULL
  }
  R_vector_names <- as.vector(R_names)
  complete_L <- !all(L_vector_names %in% colnames(model_samples))
  complete_R <- length(R_vector_names) > 0L &&
    !all(R_vector_names %in% colnames(model_samples))
  if(!complete_L && !complete_R){
    return(model_samples)
  }

  completed <- model_samples
  if(complete_L){
    cholesky <- .bt_random_effect_cholesky_draws(
      random_term = random_term,
      n_columns = n_columns,
      posterior = model_samples
    )
    if(is.null(cholesky)){
      # Called for its refusals: a scalar-correlation block with a missing or
      # unsupported rho draw names that coordinate; otherwise the generic
      # message follows.
      .bt_random_effect_summary_rho_samples(random_term, model_samples)
      .bt_random_effect_summary_missing_correlation_stop(random_term)
    }

    completed_L <- matrix(NA_real_, nrow = nrow(model_samples), ncol = length(L_vector_names))
    colnames(completed_L) <- L_vector_names
    for(row in seq_len(n_columns)){
      for(column in seq_len(n_columns)){
        completed_L[, L_names[row, column]] <- cholesky[, row, column]
      }
    }
    completed <- .bt_random_effect_summary_replace_columns(completed, completed_L)
  }
  if(complete_R){
    # R = L L', as the unscaling reads a Cholesky-only correlation.
    L <- array(
      completed[, L_vector_names, drop = FALSE],
      dim = c(nrow(model_samples), n_columns, n_columns)
    )
    completed_R <- matrix(
      .bt_lkj_cholesky_L_to_R(L),
      nrow = nrow(model_samples),
      ncol = length(R_vector_names)
    )
    colnames(completed_R) <- R_vector_names
    completed <- .bt_random_effect_summary_replace_columns(completed, completed_R)
  }

  completed
}

.bt_random_effect_summary_replace_columns <- function(samples, values){

  value_names <- colnames(values)
  existing <- value_names %in% colnames(samples)
  if(any(existing)){
    samples[, value_names[existing]] <- values[, existing, drop = FALSE]
  }
  if(any(!existing)){
    samples <- cbind(samples, values[, !existing, drop = FALSE])
  }

  samples
}

.bt_random_effect_summary_requires_correlation <- function(random_term){

  structure <- .bt_random_effect_summary_term_structure(random_term)
  is.numeric(random_term$n_columns) &&
    length(random_term$n_columns) == 1L &&
    !is.na(random_term$n_columns) &&
    random_term$n_columns > 1L &&
    structure %in% c("us", "cs", "hcs", "ar1", "car", "har")
}

.bt_random_effect_summary_allocation_target <- function(allocation){

  target <- allocation$target
  if(is.character(target) && length(target) == 1L && !is.na(target) &&
     target %in% c("block", "sd_component")){
    return(target)
  }

  stop(
    "Random-effect allocation metadata are missing canonical 'allocation$target'.",
    call. = FALSE
  )
}

.bt_random_effect_summary_sd_samples <- function(random_term, model_samples,
                                                 prior_list,
                                                 parameter = NULL,
                                                 formula_scale = NULL,
                                                 formula_design = NULL,
                                                 shared_leaf = "stop",
                                                 apply_modifiers){

  check_bool(apply_modifiers, "apply_modifiers", allow_NA = FALSE)
  if(!is.null(random_term$sd_binding) &&
     .bt_random_sd_binding_has_external_source(random_term$sd_binding) &&
     !isTRUE(random_term$sd_binding$true_allocation)){
    return(list(names = character(), components = character(),
                values = matrix(nrow = nrow(model_samples), ncol = 0L)))
  }

  sd_names <- unique(random_term$sd_parameter_names)
  sd_names <- sd_names[!is.na(sd_names)]
  if(length(sd_names) == 0L){
    return(list(names = character(), components = character(),
                values = matrix(nrow = nrow(model_samples), ncol = 0L)))
  }
  model_samples <- .bt_random_effect_summary_complete_scaled_samples(
    random_term = random_term,
    model_samples = model_samples,
    prior_list = prior_list,
    parameter = parameter,
    formula_scale = formula_scale,
    formula_design = formula_design,
    shared_leaf = shared_leaf,
    apply_modifiers = apply_modifiers
  )
  unavailable_leaves <- attr(model_samples, "unavailable_sd_leaves", exact = TRUE)

  components <- .bt_random_effect_summary_sd_components(random_term, sd_names)
  values <- matrix(NA_real_, nrow = nrow(model_samples), ncol = length(sd_names))
  colnames(values) <- sd_names

  fallback <- NULL
  fallback_used <- rep(FALSE, length(sd_names))
  for(i in seq_along(sd_names)){
    if(sd_names[i] %in% colnames(model_samples)){
      values[, i] <- model_samples[, sd_names[i]]
    }else{
      if(is.null(fallback)){
        fallback <- .bt_random_effect_sd_draws(
          random_term = random_term,
          n_columns = random_term$n_columns,
          posterior = model_samples,
          prior_list = prior_list,
          effective = FALSE
        )
      }
      if(is.null(fallback)){
        .bt_random_effect_summary_missing_sd_stop(random_term)
      }else{
        column <- match(sd_names[i], random_term$sd_parameter_names)
        if(is.na(column)){
          .bt_random_effect_summary_inconsistent_sd_stop(random_term)
        }
        values[, i] <- fallback[, column]
        fallback_used[i] <- TRUE
      }
    }
  }
  if(!is.null(fallback) && any(fallback_used)){
    fallback_columns <- .bt_random_effect_summary_sd_columns(random_term, sd_names)
    if(all(fallback_used)){
      values <- fallback[, fallback_columns, drop = FALSE]
      colnames(values) <- sd_names
      values <- .bt_random_effect_summary_unscale_sd_fallback(
        values = values,
        sd_names = sd_names,
        parameter = parameter,
        formula_scale = formula_scale,
        formula_design = formula_design,
        shared_leaf = shared_leaf,
        multiplier_state = if(apply_modifiers) model_samples,
        apply_modifiers = apply_modifiers
      )
    }else{
      fallback_values <- fallback[, fallback_columns[fallback_used], drop = FALSE]
      colnames(fallback_values) <- sd_names[fallback_used]
      values[, fallback_used] <- .bt_random_effect_summary_unscale_sd_fallback(
        values = fallback_values,
        sd_names = sd_names[fallback_used],
        parameter = parameter,
        formula_scale = formula_scale,
        formula_design = formula_design,
        shared_leaf = shared_leaf,
        multiplier_state = if(apply_modifiers) model_samples,
        apply_modifiers = apply_modifiers
      )
    }
  }

  # (a leaf set to NA as unavailable is not a missing value)
  missing <- colSums(!is.na(values)) == 0L & !sd_names %in% unavailable_leaves
  if(any(missing)){
    .bt_random_effect_summary_missing_sd_values_stop(
      random_term = random_term,
      sd_names = sd_names[missing]
    )
  }

  list(
    names = sd_names,
    components = components,
    values = values,
    # the SDs the multipliers leave without an original-scale value (NA)
    multiplier_leaves = attr(model_samples, "random_sd_multiplier_leaves", exact = TRUE)
  )
}

.bt_random_effect_summary_inclusion_samples <- function(random_term,
                                                        model_samples,
                                                        prior_list,
                                                        parameter){

  prior_names <- .bt_random_effect_summary_inclusion_prior_names(
    random_term,
    prior_list
  )
  if(length(prior_names) == 0L){
    return(list(
      names = character(),
      labels = character(),
      component_labels = character(),
      types = character(),
      components = character(),
      values = matrix(nrow = nrow(model_samples), ncol = 0L)
    ))
  }

  names <- labels <- component_labels <- types <- components <- character()
  values <- list()
  owner <- .bt_random_effect_public_name(random_term)

  for(prior_name in prior_names){
    prior <- prior_list[[prior_name]]
    indicator_name <- paste0(prior_name, "_indicator")
    if(!indicator_name %in% colnames(model_samples)){
      next
    }
    indicator <- as.numeric(model_samples[, indicator_name])
    prior_components <- attr(prior, "components")
    effect <- .bt_random_effect_summary_inclusion_argument(
      random_term,
      prior_name
    )
    if(is.prior.spike_and_slab(prior)){
      alternative_index <- which(prior_components == "alternative")
      if(length(alternative_index) != 1L){
        next
      }
      names <- c(names, .bt_random_effect_summary_name(
        parameter = parameter,
        type = "inclusion",
        parts = c(random_term$block_name, .bt_random_effect_summary_safe_label(prior_name))
      ))
      labels <- c(labels, .bt_random_effect_semantic_name(
        parameter = "",
        owner = owner,
        quantity = "inclusion",
        arguments = effect,
        formula_prefix = FALSE
      ))
      component_labels <- c(
        component_labels,
        paste0("inclusion(", effect, ")")
      )
      types <- c(types, "inclusion")
      components <- c(components, "alternative")
      values[[length(values) + 1L]] <- as.numeric(indicator %in% alternative_index)
    }else if(is.prior.mixture(prior)){
      unique_components <- unique(prior_components)
      for(component in unique_components){
        component_index <- which(prior_components == component)
        names <- c(names, .bt_random_effect_summary_name(
          parameter = parameter,
          type = "inclusion",
          parts = c(
            random_term$block_name,
            .bt_random_effect_summary_safe_label(prior_name),
            component
          )
        ))
        argument <- paste0(effect, "[", component, "]")
        labels <- c(labels, .bt_random_effect_semantic_name(
          parameter = "",
          owner = owner,
          quantity = "inclusion",
          arguments = argument,
          formula_prefix = FALSE
        ))
        component_labels <- c(
          component_labels,
          paste0("inclusion(", argument, ")")
        )
        types <- c(types, "inclusion")
        components <- c(components, component)
        values[[length(values) + 1L]] <- as.numeric(indicator %in% component_index)
      }
    }
  }

  if(length(values) == 0L){
    value_matrix <- matrix(nrow = nrow(model_samples), ncol = 0L)
  }else{
    value_matrix <- do.call(cbind, values)
    colnames(value_matrix) <- names
  }

  list(
    names = names,
    labels = labels,
    component_labels = component_labels,
    types = types,
    components = components,
    values = value_matrix
  )
}

# The term an SD prior with an inclusion event scales, as the label of the SD
# quantities names it: the term of the prior's own name with its interaction
# separator displayed as ':' (`sd(f3:h3)`, `sd(x)`), and the owner of the block
# for the SD shared by all the columns (`sd`). The backend names of the
# component terms and their cell lists never reach a label.
.bt_random_effect_summary_inclusion_effect_label <- function(random_term,
                                                            prior_name){

  stem <- paste0(random_term$parameter_stem, "_")
  if(is.character(random_term$parameter_stem) &&
     length(random_term$parameter_stem) == 1L &&
     startsWith(prior_name, stem) && nchar(prior_name) > nchar(stem)){
    term <- substring(prior_name, nchar(stem) + 1L)
    if(identical(term, "sd")){
      return(.bt_random_effect_public_name(random_term))
    }
    return(.bt_random_effect_summary_normalize_components(term))
  }

  sd_names <- unique(random_term$sd_parameter_names)
  sd_names <- sd_names[!is.na(sd_names)]
  sd_prior_names <- sub("[[][^][]+[]]$", "", sd_names)
  component_terms <- NULL
  if(!is.null(random_term$sd_binding) &&
     !is.null(random_term$sd_binding$sd_component_terms)){
    component_terms <- random_term$sd_binding$sd_component_terms
  }

  if(!is.null(component_terms) && length(component_terms) > 0L){
    matched <- component_terms[sd_prior_names == prior_name]
    matched <- unname(matched[!is.na(matched) & nzchar(matched)])
    if(length(matched) > 0L){
      base_terms <- unique(sub("[[][^][]+[]]$", "", matched))
      if(length(base_terms) == 1L && nzchar(base_terms)){
        return(base_terms)
      }
      return(paste(matched, collapse = ", "))
    }
  }

  .bt_random_effect_public_name(random_term)
}

# The argument of the inclusion quantity of a spike-and-slab or mixture prior
# of the block: the scalar correlation (`cor`) for the correlation prior of a
# structured block, whatever its sampling scale, otherwise the SD it scales
# (`sd` for the SD shared by all the columns, `sd(x)` for the SD of a term).
.bt_random_effect_summary_inclusion_argument <- function(random_term,
                                                         prior_name){

  if(identical(prior_name, .bt_random_effect_summary_rho_prior_name(random_term))){
    return("cor")
  }
  effect <- .bt_random_effect_summary_inclusion_effect_label(
    random_term,
    prior_name
  )
  if(identical(effect, .bt_random_effect_public_name(random_term))){
    return("sd")
  }
  paste0("sd(", effect, ")")
}

# The prior-list name of the scalar correlation of a structured block (the
# prior of its sampled coordinate, `rho`, `rho_z`, or `rho_logit`); NULL for
# blocks without a scalar correlation.
.bt_random_effect_summary_rho_prior_name <- function(random_term){

  correlation <- random_term$correlation
  if(!is.list(correlation) || !identical(correlation$type, "rho")){
    return(NULL)
  }
  prior_name <- correlation$prior_name
  if(!is.character(prior_name) || length(prior_name) != 1L ||
     is.na(prior_name) || !nzchar(prior_name)){
    return(NULL)
  }

  prior_name
}

# The spike-and-slab and mixture priors of a block with an inclusion quantity:
# its SD priors, then its scalar correlation prior.
.bt_random_effect_summary_inclusion_prior_names <- function(random_term,
                                                            prior_list){

  if(length(prior_list) == 0L){
    return(character())
  }
  sd_names <- unique(random_term$sd_parameter_names)
  sd_names <- sd_names[!is.na(sd_names)]

  prior_names <- unique(c(
    sub("[[][^][]+[]]$", "", sd_names),
    .bt_random_effect_summary_rho_prior_name(random_term)
  ))
  prior_names <- prior_names[prior_names %in% names(prior_list)]
  prior_names[vapply(prior_names, function(prior_name){
    prior <- prior_list[[prior_name]]
    is.prior.spike_and_slab(prior) || is.prior.mixture(prior)
  }, logical(1))]
}

.bt_random_effect_summary_sd_columns <- function(random_term, sd_names){

  columns <- match(sd_names, random_term$sd_parameter_names)
  if(anyNA(columns)){
    .bt_random_effect_summary_inconsistent_sd_stop(random_term)
  }

  columns
}

.bt_random_effect_summary_missing_sd_stop <- function(random_term){

  stop(
    "Random-effect summary samples are missing canonical SD coordinates for block '",
    random_term$block_name,
    "'. Expected monitored SD, point-prior, or allocation coordinates.",
    call. = FALSE
  )
}

.bt_random_effect_summary_missing_sd_values_stop <- function(random_term,
                                                             sd_names){

  stop(
    "Random-effect summary SD samples contain only missing values for block '",
    random_term$block_name,
    "' coordinate(s): ",
    paste0("'", sd_names, "'", collapse = ", "),
    ".",
    call. = FALSE
  )
}

.bt_random_effect_summary_inconsistent_sd_stop <- function(random_term){

  stop(
    "Random-effect summary metadata are inconsistent for block '",
    random_term$block_name,
    "': semantic SD names do not match canonical 'random_term$sd_parameter_names'.",
    call. = FALSE
  )
}
