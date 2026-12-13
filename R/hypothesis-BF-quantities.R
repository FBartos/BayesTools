.hypothesis_validate_input_integrity <- function(posterior, prior) {

  .hypothesis_validate_quantity_names(posterior, "posterior")
  .hypothesis_validate_finite_posterior_draws(posterior)
  uses_prior_input <- !inherits(posterior, "marginal_inference") &&
    !.hypothesis_inherits_marginal_posterior(posterior) &&
    (is.data.frame(posterior) || is.matrix(posterior) ||
       is.numeric(posterior))
  if(uses_prior_input){
    .hypothesis_validate_quantity_names(prior, "prior")
    .hypothesis_validate_finite_posterior_draws(prior, "Prior")
  }

  invisible(TRUE)
}


.hypothesis_validate_quantity_names <- function(x, name) {

  if(is.null(x)){
    return(invisible(TRUE))
  }

  if(inherits(x, "marginal_inference")){
    conditional <- x[["conditional"]]
    if(is.list(conditional)){
      .hypothesis_validate_quantity_name_vector(names(conditional), name)
      for(i in seq_along(conditional)){
        .hypothesis_validate_quantity_names(conditional[[i]], name)
      }
    }
    return(invisible(TRUE))
  }

  if(is.data.frame(x)){
    .hypothesis_validate_quantity_name_vector(names(x), name)
    return(invisible(TRUE))
  }

  if(is.matrix(x)){
    .hypothesis_validate_quantity_name_vector(colnames(x), name)
    return(invisible(TRUE))
  }

  if(.hypothesis_inherits_marginal_posterior(x) && is.list(x)){
    .hypothesis_validate_quantity_name_vector(names(x), name)
  }

  invisible(TRUE)
}


.hypothesis_validate_quantity_name_vector <- function(quantity_names, name) {

  if(is.null(quantity_names) || !anyDuplicated(quantity_names)){
    return(invisible(TRUE))
  }

  duplicate_names <- unique(quantity_names[duplicated(quantity_names)])
  stop(
    "The '", name, "' input must not contain duplicate quantity names ('",
    paste(duplicate_names, collapse = "', '"), "').",
    call. = FALSE
  )
}


.hypothesis_validate_finite_posterior_draws <- function(posterior, label = "Posterior") {

  if(inherits(posterior, "marginal_inference")){
    conditional <- posterior[["conditional"]]
    if(is.list(conditional)){
      for(i in seq_along(conditional)){
        .hypothesis_validate_finite_posterior_draws(conditional[[i]], label)
      }
    }
    return(invisible(TRUE))
  }

  if(is.data.frame(posterior)){
    has_nonfinite <- vapply(
      posterior,
      function(x) is.numeric(x) && any(!is.finite(x)),
      logical(1)
    )
    if(any(has_nonfinite)){
      stop(label, " draws must contain only finite values.", call. = FALSE)
    }
    return(invisible(TRUE))
  }

  if(is.matrix(posterior)){
    if(is.numeric(posterior) && any(!is.finite(posterior))){
      stop(label, " draws must contain only finite values.", call. = FALSE)
    }
    return(invisible(TRUE))
  }

  if(.hypothesis_inherits_marginal_posterior(posterior) &&
     is.list(posterior)){
    for(i in seq_along(posterior)){
      .hypothesis_validate_finite_posterior_draws(posterior[[i]], label)
    }
    return(invisible(TRUE))
  }

  if(is.numeric(posterior) && any(!is.finite(posterior))){
    stop(label, " draws must contain only finite values.", call. = FALSE)
  }

  invisible(TRUE)
}


.as_hypothesis_quantities <- function(posterior, prior, statements, parameter) {

  if(inherits(posterior, "marginal_inference")){
    return(.as_hypothesis_quantities_marginal_inference(
      posterior = posterior,
      statements    = statements,
      parameter = parameter
    ))
  }

  if(.hypothesis_inherits_marginal_posterior(posterior)){
    return(.as_hypothesis_quantities_marginal_posterior(
      posterior = posterior,
      statements    = statements,
      parameter = parameter
    ))
  }

  if(is.data.frame(posterior) || is.matrix(posterior)){
    if(is.null(prior)){
      stop("Prior draws are required for data-frame posterior inputs.",
           call. = FALSE)
    }
    return(list(.hypothesis_quantity_from_draws(
      posterior = as.data.frame(posterior, check.names = FALSE),
      prior     = as.data.frame(prior, check.names = FALSE),
      label     = "draws"
    )))
  }

  if(is.numeric(posterior)){
    if(is.null(prior)){
      stop("Prior draws are required for numeric posterior inputs.",
           call. = FALSE)
    }
    check_real(posterior, "posterior", check_length = 0, allow_NA = FALSE)
    if(is.null(parameter)){
      parameter <- .hypothesis_single_symbol(statements)
    }
    if(is.null(parameter)){
      stop("The 'parameter' argument is required for numeric draws unless ",
           "the hypothesis contains exactly one named quantity.", call. = FALSE)
    }

    prior_info <- .hypothesis_prior_input_to_draws(
      prior     = prior,
      parameter = parameter,
      n         = max(length(posterior), 10000L)
    )
    posterior_df <- data.frame(posterior, check.names = FALSE)
    prior_df     <- data.frame(prior_info[["draws"]], check.names = FALSE)
    names(posterior_df) <- parameter
    names(prior_df)     <- parameter

    return(list(.hypothesis_quantity_from_draws(
      posterior     = posterior_df,
      prior         = prior_df,
      label         = parameter,
      parameter     = parameter,
      prior_density = prior_info[["density"]],
      prior_object  = prior_info[["prior_object"]]
    )))
  }

  stop("Unsupported posterior input for hypothesis_BF().", call. = FALSE)
}


.hypothesis_inherits_marginal_posterior <- function(x) {

  inherits(x, "marginal_posterior") ||
    any(grepl("^marginal_posterior\\.", class(x)))
}


.as_hypothesis_quantities_marginal_inference <- function(posterior, statements,
                                                         parameter) {

  if(is.null(posterior[["conditional"]])){
    stop("'marginal_inference' object does not contain conditional draws.",
         call. = FALSE)
  }

  available <- names(posterior[["conditional"]])
  if(is.null(parameter)){
    level_refs <- .hypothesis_level_references(statements)
    symbols <- .hypothesis_all_symbols(statements)
    matches <- intersect(symbols, available)
    if(nrow(level_refs) > 0L &&
       length(unique(level_refs[["parameter"]])) == 1L &&
       unique(level_refs[["parameter"]]) %in% available){
      parameter <- unique(level_refs[["parameter"]])
    }else if(length(matches) == 1L){
      parameter <- matches
    }else if(length(matches) == 0L && length(available) == 1L){
      parameter <- available
    }else{
      stop("Specify 'parameter' for this marginal_inference object.",
           call. = FALSE)
    }
  }
  if(!parameter %in% available){
    .bt_parameter_catalog_stop(
      class = "BayesTools_parameter_not_found",
      message = paste0(
        "Parameter '", parameter, "' is not available in 'posterior'."
      ),
      alias = parameter,
      available = available
    )
  }

  return(.as_hypothesis_quantities_marginal_posterior(
    posterior = posterior[["conditional"]][[parameter]],
    statements    = statements,
    parameter = parameter
  ))
}


.as_hypothesis_quantities_marginal_posterior <- function(posterior, statements,
                                                         parameter) {

  level_refs <- .hypothesis_level_references(statements, parameter)
  symbol_parameter <- .hypothesis_single_symbol(statements)
  if(is.null(parameter) && nrow(level_refs) > 0L &&
     length(unique(level_refs[["parameter"]])) == 1L){
    parameter <- unique(level_refs[["parameter"]])
  }
  if(is.null(parameter)){
    parameter <- symbol_parameter
  }
  if(is.null(parameter)){
    parameter <- attr(posterior, "parameter", exact = TRUE)
  }
  if(is.null(parameter)){
    stop("The 'parameter' argument is required for this marginal posterior.",
         call. = FALSE)
  }

  if(is.list(posterior)){
    level_refs <- .hypothesis_level_references(statements, parameter)
    if(nrow(level_refs) > 0L){
      .hypothesis_check_levels_without_whole_reference(statements, parameter, level_refs)
      return(list(.hypothesis_quantity_from_marginal_posterior_levels(
        posterior  = posterior,
        parameter  = parameter,
        level_refs = level_refs,
        statements     = statements
      )))
    }

    out <- lapply(seq_along(posterior), function(i){
      level <- names(posterior)[i]
      if(is.null(level) || !nzchar(level)){
        level <- attr(posterior[[i]], "level", exact = TRUE)
      }
      if(is.null(level) || !nzchar(level)){
        level <- attr(posterior[[i]], "level_name", exact = TRUE)
      }
      label <- if(is.null(level) || !nzchar(level)){
        parameter
      }else{
        paste0(parameter, "[", level, "]")
      }
      .hypothesis_quantity_from_marginal_posterior(
        posterior = posterior[[i]],
        parameter = parameter,
        label     = label,
        parent    = posterior,
        index     = i
      )
    })
    return(out)
  }

  return(list(.hypothesis_quantity_from_marginal_posterior(
    posterior = posterior,
    parameter = parameter,
    label     = parameter
  )))
}


.hypothesis_symbol_occurrences <- function(statements) {

  ast <- structure(
    list(schema_version = .bt_hypothesis_ast_version, statements = statements),
    class = c("BayesTools_hypothesis_ast", "list")
  )

  return(hypothesis_symbols(ast, occurrences = TRUE))
}


.hypothesis_level_references <- function(statements, parameter = NULL) {

  occurrences <- .hypothesis_symbol_occurrences(statements)
  out <- occurrences[!is.na(occurrences$level),
                     c("symbol", "parameter", "level"), drop = FALSE]

  if(!is.null(parameter)){
    out <- out[out[["parameter"]] == parameter, , drop = FALSE]
  }

  return(unique(out))
}


# Explicit-level statements are evaluated over the levels the call names, a
# whole-parameter statement over every level of the parameter; one call
# cannot hold both.
.hypothesis_check_levels_without_whole_reference <- function(statements, parameter,
                                                              level_refs) {

  occurrences <- .hypothesis_symbol_occurrences(statements)
  if(any(is.na(occurrences$level) & occurrences$symbol == parameter)){
    stop("Hypotheses that reference levels of '", parameter, "' (e.g. '",
         level_refs[["symbol"]][[1L]], "') cannot also reference the whole ",
         "parameter '", parameter, "' in one call. Evaluate the explicit-level ",
         "and the whole-parameter hypotheses in separate calls of ",
         "'hypothesis_BF()'.", call. = FALSE)
  }

  return(invisible(TRUE))
}


.hypothesis_prior_input_to_draws <- function(prior, parameter, n) {

  prior_density <- NULL
  prior_object <- NULL
  if(inherits(prior, "prior")){
    # A standalone shared g coefficient has its declared marginal law.
    # The formula multiplier applies only to its predictor contribution.
    if(!is.null(attr(prior, "g_term", exact = TRUE))) attr(prior, "multiply_by") <- NULL
    prior_object <- prior
    prior_density <- .prior_linear_combination_density(
      prior_list = setNames(list(prior), parameter),
      weights    = setNames(1, parameter),
      n_grid     = .prior_linear_density_default_grid()
    )
    prior <- rng(prior, n)
    if(is.matrix(prior) || is.data.frame(prior)){
      if(ncol(prior) != 1L){
        stop("Prior object must generate scalar draws for numeric posterior inputs.",
             call. = FALSE)
      }
      prior <- prior[, 1L]
    }
    # Mixture and spike-and-slab rng() draws carry component/inclusion
    # indicator attributes; only the numeric draws are needed here.
    prior <- as.numeric(prior)
  }

  check_real(prior, "prior", check_length = 0, allow_NA = FALSE)

  return(list(
    draws        = prior,
    density      = prior_density,
    prior_object = prior_object
  ))
}


.hypothesis_quantity_from_draws <- function(posterior, prior, label,
                                            parameter = NULL,
                                            prior_density = NULL,
                                            prior_object = NULL) {

  out <- list(
    label              = label,
    parameter          = parameter,
    posterior_draws    = posterior,
    prior_draws        = prior,
    posterior_marginal = NULL,
    posterior_marginals = NULL,
    posterior_marginal_parent = NULL,
    posterior_marginal_index = NULL,
    posterior_marginal_indices = NULL,
    prior_densities    = NULL,
    prior_density      = prior_density,
    prior_object       = prior_object
  )
  class(out) <- "BayesTools_hypothesis_quantity"

  return(out)
}


.hypothesis_quantity_from_marginal_posterior_levels <- function(posterior,
                                                                parameter,
                                                                level_refs,
                                                                statements) {

  levels <- unique(level_refs[["level"]])
  level_names <- .hypothesis_match_level_names(
    levels    = levels,
    available = names(posterior),
    parameter = parameter
  )

  posterior_draws <- lapply(level_names, function(level) {
    as.numeric(posterior[[level]])
  })
  n_draws <- vapply(posterior_draws, length, integer(1))
  if(length(unique(n_draws)) != 1L){
    stop("Level comparisons require equal-length posterior draws.",
         call. = FALSE)
  }

  .hypothesis_validate_level_conditionals(posterior, parameter, level_names)

  # Columns keep the level spelling used in the hypothesis symbols.
  posterior_df <- as.data.frame(posterior_draws, check.names = FALSE)
  names(posterior_df) <- paste0(parameter, "[", levels, "]")

  # The joint prior is checked now and drawn only when a statement takes the
  # sampled route (.hypothesis_quantity_prior_draws()): the exact and grid
  # routes of the region masses do not draw from the prior.
  prior_draws_source <- NULL
  if(.hypothesis_level_hypotheses_need_prior_draws(statements, level_refs)){
    prior_draws_source <- .hypothesis_level_prior_draws_source(
      posterior = posterior,
      parameter = parameter,
      levels    = level_names,
      n         = max(nrow(posterior_df), 10000L),
      columns   = names(posterior_df),
      statements = statements,
      level_statements = .hypothesis_level_statements(statements, parameter, levels)
    )
  }

  posterior_marginals <- lapply(level_names, function(level) {
    .hypothesis_marginal_child(posterior[[level]])
  })
  names(posterior_marginals) <- names(posterior_df)
  posterior_marginal_indices <- match(level_names, names(posterior))
  names(posterior_marginal_indices) <- names(posterior_df)
  prior_densities <- lapply(level_names, function(level) {
    .bt_meta_get(posterior[[level]], "prior_density")
  })
  names(prior_densities) <- names(posterior_df)

  out <- list(
    label              = parameter,
    parameter          = parameter,
    posterior_draws    = posterior_df,
    prior_draws        = NULL,
    prior_draws_source = prior_draws_source,
    posterior_marginal = NULL,
    posterior_marginals = posterior_marginals,
    posterior_marginal_parent = posterior,
    posterior_marginal_index = NULL,
    posterior_marginal_indices = posterior_marginal_indices,
    prior_densities    = prior_densities,
    prior_density      = NULL,
    prior_object       = NULL
  )
  class(out) <- "BayesTools_hypothesis_quantity"

  return(out)
}


.hypothesis_match_level_names <- function(levels, available, parameter) {

  # Level references match posterior level names exactly. A reference
  # written in the parameter catalog's escaped component form (for example
  # "(0,1%5D" or "\"(0,1%5D\"" for the cut() level "(0,1]", "w%7B1%7D" for
  # "w{1}") is decoded by the catalog's level-token codec before matching.
  matched <- levels
  unmatched <- which(!levels %in% available)
  for(i in unmatched){
    decoded <- .bt_label_token_decode(levels[[i]])
    if(decoded %in% available){
      matched[[i]] <- decoded
    }
  }

  missing <- levels[!matched %in% available]
  if(length(missing) > 0L){
    .bt_parameter_catalog_stop(
      class = "BayesTools_parameter_not_found",
      message = paste0(
        "Hypothesis references unknown level '",
        paste(missing, collapse = "', '"), "' for parameter '", parameter, "'."
      ),
      alias = paste0(parameter, "[", missing, "]"),
      available = paste0(parameter, "[", available, "]")
    )
  }

  matched
}


.hypothesis_marginal_child <- function(posterior) {

  if(.hypothesis_inherits_marginal_posterior(posterior) &&
     !inherits(posterior, "marginal_posterior")){
    class(posterior) <- unique(c(class(posterior), "marginal_posterior"))
  }

  return(posterior)
}


.hypothesis_validate_level_conditionals <- function(posterior, parameter,
                                                    levels) {

  .bt_require_joint_levels(posterior, levels)
  averaged <- vapply(levels, function(level) {
    .hypothesis_level_averaged(posterior[[level]])
  }, logical(1))
  if(all(averaged)){
    return(invisible(TRUE))
  }

  keys <- vapply(levels, function(level) {
    .hypothesis_level_condition_key(posterior[[level]])
  }, character(1))
  if(length(unique(keys)) > 1L){
    stop(
      "Level comparison for parameter '", parameter,
      "' uses different conditional posterior subsets. Use averaged marginals ",
      "or compare levels with identical conditionals.",
      call. = FALSE
    )
  }

  return(invisible(TRUE))
}


# Whether a level holds the unconditional (model-averaged) posterior: the
# 'averaged' element its producer stored in the 'condition' metadata; for
# levels without it, no conditioning labels and no condition key.
.hypothesis_level_averaged <- function(level) {

  averaged <- .bt_meta_condition(level, "averaged")
  if(!is.null(averaged)){
    return(isTRUE(averaged))
  }
  conditional <- .bt_meta_condition(level, "effective_conditional")
  if(is.null(conditional)){
    conditional <- .bt_meta_condition(level, "conditional")
  }

  .condition_is_averaged(conditional) &&
    is.null(.bt_meta_condition(level, "condition_key"))
}


.hypothesis_level_condition_key <- function(level) {

  key <- .bt_meta_condition(level, "condition_key")
  if(!is.null(key)){
    return(as.character(key))
  }

  conditional <- .bt_meta_condition(level, "effective_conditional")
  conditional_rule <- .bt_meta_condition(level, "effective_conditional_rule")
  if(is.null(conditional)){
    conditional <- .bt_meta_condition(level, "conditional")
  }
  if(is.null(conditional_rule)){
    conditional_rule <- .bt_meta_condition(level, "conditional_rule")
  }

  .hypothesis_conditional_key(conditional, conditional_rule)
}


.hypothesis_conditional_key <- function(conditional, conditional_rule = "AND") {

  if(is.null(conditional)){
    return("<averaged>")
  }
  if(is.null(conditional_rule)){
    conditional_rule <- "AND"
  }

  .condition_event_key(conditional, conditional_rule)
}


.hypothesis_context_condition_key <- function(context) {

  key <- context[["condition_key"]]
  if(!is.null(key)){
    return(as.character(key))
  }

  conditional <- context[["conditional"]]
  conditional_rule <- context[["conditional_rule"]]
  if(is.null(conditional)){
    return("<averaged>")
  }
  if(is.null(conditional_rule)){
    conditional_rule <- "AND"
  }

  .condition_event_key(conditional, conditional_rule)
}


.hypothesis_child_prior_context <- function(posterior, levels) {

  child_contexts <- lapply(levels, function(level) {
    .bt_meta_get(posterior[[level]], "prior_context")
  })
  has_context <- !vapply(child_contexts, is.null, logical(1))
  if(!any(has_context)){
    return(NULL)
  }

  if(!all(has_context)){
    stop(
      "Level comparisons require prior contexts for all conditional levels.",
      call. = FALSE
    )
  }
  valid_context <- vapply(child_contexts, .hypothesis_is_prior_density_context, logical(1))
  if(!all(valid_context)){
    stop("Invalid joint prior information for level-comparison hypotheses.",
         call. = FALSE)
  }

  keys <- vapply(child_contexts, .hypothesis_context_condition_key, character(1))
  if(length(unique(keys)) > 1L){
    stop(
      "Level comparison prior contexts use different conditional posterior subsets.",
      call. = FALSE
    )
  }

  if(!all(vapply(child_contexts, identical, logical(1), child_contexts[[1L]]))){
    stop("Level comparison prior contexts use incompatible joint prior information.",
         call. = FALSE)
  }

  child_contexts[[1L]]
}


.hypothesis_level_hypotheses_need_prior_draws <- function(statements, level_refs) {

  valid_symbols <- unique(level_refs[["symbol"]])
  for(hypothesis in statements){
    left  <- hypothesis[["left"]]
    right <- hypothesis[["right"]]
    if(identical(left$type, "point")){
      point_side <- left
      other_side <- right
    }else{
      point_side <- right
      other_side <- left
    }
    if(!identical(point_side$type, "point") ||
       !(identical(other_side$type, "unconstrained") ||
         .hypothesis_sides_point_complement(point_side, other_side))){
      return(TRUE)
    }
    symbol <- .hypothesis_direct_symbol(
      .hypothesis_side_expression(point_side)
    )
    if(is.null(symbol) || !symbol %in% valid_symbols){
      return(TRUE)
    }
  }

  return(FALSE)
}


# The prior draws of a quantity: its stored draws, or the draws of its
# deferred source, drawn at the first request and kept for the quantity's
# other statements (copies of the quantity share the source). NULL without
# either.
.hypothesis_quantity_prior_draws <- function(quantity) {

  if(!is.null(quantity[["prior_draws"]])){
    return(quantity[["prior_draws"]])
  }
  source <- quantity[["prior_draws_source"]]
  if(is.null(source)){
    return(NULL)
  }
  if(is.null(source[["draws"]])){
    source[["draws"]] <- source[["draw"]]()
  }

  source[["draws"]]
}

.hypothesis_quantity_has_prior_draws <- function(quantity) {

  !is.null(quantity[["prior_draws"]]) || !is.null(quantity[["prior_draws_source"]])
}


# The positions of the statements that reference each level ('levels', as the
# statements write them; one entry per level).
.hypothesis_level_statements <- function(statements, parameter, levels) {

  occurrences <- .hypothesis_symbol_occurrences(statements)
  occurrences <- occurrences[!is.na(occurrences$level) & occurrences$parameter == parameter, ,
                             drop = FALSE]
  lapply(levels, function(level) sort(unique(occurrences$statement[occurrences$level == level])))
}


# The deferred joint prior draws of level cells: the joint prior context and
# the linear weights of the levels are resolved and validated now (the
# refusals of a missing or incompatible context stay where they were), the
# draws are made by the returned source when the sampled route requests them.
# 'statements' and 'level_statements' (.hypothesis_level_statements()) name
# the statements that a refusal of a level is attributed to.
.hypothesis_level_prior_draws_source <- function(
    posterior, parameter, levels, n,
    columns = paste0(parameter, "[", levels, "]"),
    statements, level_statements) {

  context <- .hypothesis_child_prior_context(posterior, levels)
  if(is.null(context)){
    context <- .bt_meta_get(posterior, "prior_context")
  }
  if(is.null(context)){
    # a level whose prior law reads an improper prior has no joint prior law
    # either: one refusal names the improper priors of every such level and
    # only the statements that reference those levels
    sources  <- vapply(statements, `[[`, character(1), "source")
    refusals <- lapply(seq_along(levels), function(i) .bt_hypothesis_improper_try(
      .bt_improper_measure_check(posterior[[levels[[i]]]]),
      sources[level_statements[[i]]], level_statements[[i]]
    ))
    .bt_hypothesis_improper_stop_all(
      Filter(function(refusal) inherits(refusal, "BayesTools_hypothesis_improper_prior"), refusals),
      sources
    )
    stop("Joint prior information is required for level-comparison hypotheses.",
         call. = FALSE)
  }
  if(!.hypothesis_is_prior_density_context(context)){
    stop("Invalid joint prior information for level-comparison hypotheses.",
         call. = FALSE)
  }

  level_weights <- lapply(levels, function(level) {
    weights <- .hypothesis_level_linear_weights(posterior[[level]])
    if(is.null(weights)){
      stop("Linear prior weights are missing for level '", level, "'.",
           call. = FALSE)
    }
    .hypothesis_prepare_level_weights(weights)
  })
  names(level_weights) <- levels
  .hypothesis_validate_level_weights_context(level_weights, context)
  offsets <- lapply(levels, function(level) .hypothesis_level_linear_offset(posterior[[level]]))
  weighted <- unique(unlist(lapply(level_weights, .hypothesis_level_weighted_columns),
                            use.names = FALSE))

  source <- new.env(parent = emptyenv())
  source[["draws"]] <- NULL
  source[["draw"]] <- function(){

    prior_matrix <- .hypothesis_prior_samples_from_context(context, n, columns = weighted)
    row_i <- .hypothesis_level_weight_rows(level_weights, nrow(prior_matrix))

    prior_values <- lapply(seq_along(levels), function(i){
      .hypothesis_apply_level_weights(prior_matrix, level_weights[[i]], row_i) + offsets[[i]]
    })

    out <- as.data.frame(prior_values, check.names = FALSE)
    names(out) <- columns
    out
  }

  source
}

# The columns with a nonzero weight in some row of level weights (the columns
# .hypothesis_apply_level_weights() reads).
.hypothesis_level_weighted_columns <- function(weights) {

  weights <- .hypothesis_prepare_level_weights(weights)
  colnames(weights)[colSums(abs(weights), na.rm = TRUE) > 0]
}


.hypothesis_validate_level_weights_context <- function(level_weights, context) {

  for(level in names(level_weights)){
    weights <- .hypothesis_prepare_level_weights(level_weights[[level]])
    for(row_i in seq_len(nrow(weights))){
      .hypothesis_validate_context_weight_vector(context, weights[row_i, ])
    }
  }

  invisible(TRUE)
}


.hypothesis_validate_context_weight_vector <- function(context, weights) {

  nonzero_columns <- .hypothesis_nonzero_weight_columns(weights)
  if(length(nonzero_columns) == 0L){
    return(invisible(TRUE))
  }
  .hypothesis_check_weight_columns_available(nonzero_columns, context)

  if(inherits(context, "prior_density_context")){
    standardized_weights <- .prior_density_context_standardized_weights(
      context = context,
      weights  = weights
    )
    .prior_linear_weight_groups(context[["prior_list"]], standardized_weights)
    return(invisible(TRUE))
  }

  if(inherits(context, "prior_density_model_mixture_context")){
    for(model_i in seq_along(context[["model_weights"]])){
      model_prior_list <- .prior_density_model_prior_list(context[["prior_list"]], model_i)
      .prior_linear_weight_groups(model_prior_list, weights)
    }
    return(invisible(TRUE))
  }

  if(inherits(context, "prior_density_conditional_context")){
    if(length(context[["prior_lists"]]) == 0L){
      stop("No prior models remain after applying the conditional event.",
           call. = FALSE)
    }
    for(prior_list in context[["prior_lists"]]){
      if(!is.null(context[["formula_scale"]]) &&
         length(context[["formula_scale"]]) > 0L){
        component_context <- .prior_density_context(
          prior_list     = prior_list,
          column_names   = context[["column_names"]],
          formula_scale  = context[["formula_scale"]],
          n_grid         = context[["n_grid"]],
          tail_prob      = context[["tail_prob"]],
          formula_design = context[["formula_design"]]
        )
        standardized_weights <- .prior_density_context_standardized_weights(
          context = component_context,
          weights  = weights
        )
        .prior_linear_weight_groups(prior_list, standardized_weights)
      }else{
        .prior_linear_weight_groups(prior_list, weights)
      }
    }
    return(invisible(TRUE))
  }

  stop("Unknown prior density context.", call. = FALSE)
}


.hypothesis_nonzero_weight_columns <- function(weights) {

  if(is.null(names(weights))){
    return(character())
  }

  names(weights)[is.finite(weights) & weights != 0]
}


.hypothesis_check_weight_columns_available <- function(nonzero_columns, context) {

  missing <- setdiff(nonzero_columns, context[["column_names"]])
  if(length(missing) > 0L){
    stop("Linear prior weights reference columns not available in the joint ",
         "prior context: ", paste(missing, collapse = ", "), ".",
         call. = FALSE)
  }

  invisible(TRUE)
}


.hypothesis_is_prior_density_context <- function(context) {

  inherits(context, "prior_density_context") ||
    inherits(context, "prior_density_model_mixture_context") ||
    inherits(context, "prior_density_conditional_context")
}


# Joint prior draws of the columns of a prior-density context. With 'columns'
# (the columns a hypothesis weights), coefficient-space draws are restricted
# to the priors those columns depend on (.hypothesis_prior_draw_selection());
# the other columns of the context are NA.
.hypothesis_prior_samples_from_context <- function(context, n, columns = NULL) {

  if(inherits(context, "prior_density_context")){
    selection <- .hypothesis_prior_draw_selection(context, context[["prior_list"]], columns)
    samples <- .generate_transformed_prior_samples(
      prior_list    = selection[["prior_list"]],
      column_names  = selection[["column_names"]],
      n_samples     = n,
      formula_scale = context[["formula_scale"]],
      formula_design = context[["formula_design"]],
      retain_state = identical(context$linear_weight_space, "formula_contribution"),
      omitted_columns = selection[["omitted_columns"]]
    )
    samples <- .bt_formula_sample_contributions(context, samples)
    return(.hypothesis_complete_prior_sample_matrix(
      samples      = samples,
      column_names = context[["column_names"]],
      n            = n
    ))
  }

  if(inherits(context, "prior_density_model_mixture_context")){
    return(.hypothesis_prior_samples_from_model_mixture_context(context, n, columns))
  }

  if(inherits(context, "prior_density_conditional_context")){
    return(.hypothesis_prior_samples_from_conditional_context(context, n, columns))
  }

  stop("Unknown prior density context.", call. = FALSE)
}


# The prior-list entries and the columns that the joint prior draws of the
# coefficient columns 'columns' read. A coefficient's 'multiply_by' scales
# only its contribution to the linear predictor, so in coefficient space the
# draws are those of the priors owning 'columns' and the columns that their
# formula coefficient transform combines (a multiplier is drawn only where
# that transform reads it), with every entry of an R-squared budget one of
# them belongs to (its total, allocation, gates and terms are drawn together).
# Regularized, ordered, factor and mixture priors draw their own
# hyperparameters, and an expression-valued point among the owners keeps its
# refusal. Formula contributions read their multipliers and keep the whole
# list, as do 'columns' NULL and a column that no entry owns. 'omitted' names
# the entries left out, and 'omitted_columns' are the columns that the whole
# list's draw generates for them (.bt_prior_list_sample_names(), named
# without drawing them), which the formula-scale warnings of the draw count
# as present: the draw warns as the whole list's draw would. Where a formula
# scale applies and the draws of a left-out entry decide its columns (an
# R-squared budget entry, a regularized, ordered, vector or mixture prior, or
# another prior whose rng() draws give its columns), the whole list is kept.
.hypothesis_prior_draw_selection <- function(context, prior_list, columns,
                                             formula_scale = context[["formula_scale"]],
                                             formula_design = context[["formula_design"]]) {

  # improper priors are never drawn (.bt_hypothesis_drop_improper())
  .bt_hypothesis_drop_improper(.hypothesis_prior_draw_selection_all(
    context, prior_list, columns, formula_scale, formula_design))
}

.hypothesis_prior_draw_selection_all <- function(context, prior_list, columns,
                                                 formula_scale = context[["formula_scale"]],
                                                 formula_design = context[["formula_design"]]) {

  whole <- list(prior_list = prior_list, column_names = context[["column_names"]],
                omitted = character(), omitted_columns = character(), whole = TRUE)
  if(is.null(columns) || identical(context[["linear_weight_space"]], "formula_contribution") ||
     length(prior_list) == 0L || is.null(names(prior_list))){
    return(whole)
  }

  needed <- .bt_formula_transform_needed_columns(columns, formula_scale, formula_design)
  if(is.null(needed)){
    return(whole)
  }
  entries <- names(prior_list)
  owners <- lapply(needed, function(column){
    entries[column == entries | startsWith(column, paste0(entries, "["))]
  })
  if(any(lengths(owners) == 0L)){
    return(whole)
  }
  owners <- unique(unlist(owners, use.names = FALSE))

  owners <- .hypothesis_joint_prior_owners(prior_list, owners)

  omitted <- entries[!entries %in% owners]
  omitted_columns <- character()
  if(length(omitted) > 0L && length(formula_scale) > 0L){
    omitted_columns <- .bt_prior_list_sample_names(prior_list[omitted])
    if(is.null(omitted_columns)){
      return(whole)
    }
  }

  list(prior_list = prior_list[entries %in% owners], column_names = columns,
       omitted = omitted, omitted_columns = omitted_columns, whole = FALSE)
}

# A budget, including the parameter whose square it allocates when the
# total is external, is one joint prior for both parsing and sampling.
.hypothesis_joint_prior_owners <- function(prior_list, owners){

  entries <- names(prior_list)
  groups <- lapply(prior_list[entries %in% owners], .bt_g_block)
  members <- unlist(lapply(groups, function(group) c(group$owner, group$terms)), use.names = FALSE)
  owners <- union(owners, intersect(entries, members))
  budgets <- vapply(entries, function(entry){
    .bt_R2_budget_total_name(prior_list[[entry]], entry)
  }, character(1), USE.NAMES = FALSE)
  shared <- setdiff(unique(budgets[entries %in% owners]), NA_character_)
  owners <- union(owners, entries[budgets %in% shared | entries %in% shared])
  sources <- unlist(lapply(prior_list[entries %in% owners], .bt_R2_prior_source_name), use.names = FALSE)
  union(owners, entries[entries %in% sources])
}


.hypothesis_prior_samples_from_model_mixture_context <- function(context, n, columns = NULL) {

  .model_probability_context_measure_check(context)
  model_i <- sample(seq_along(context[["model_weights"]]), size = n,
                    replace = TRUE, prob = context[["model_weights"]])
  out <- .hypothesis_empty_prior_sample_matrix(context[["column_names"]], n)

  for(i in unique(model_i)){
    rows <- which(model_i == i)
    model_prior_list <- .prior_density_model_prior_list(context[["prior_list"]], i)
    selection <- .hypothesis_prior_draw_selection(context, model_prior_list, columns,
                                                  formula_scale = NULL, formula_design = NULL)
    samples <- .generate_transformed_prior_samples(
      prior_list   = selection[["prior_list"]],
      column_names = selection[["column_names"]],
      n_samples    = length(rows),
      retain_state = identical(context$linear_weight_space, "formula_contribution")
    )
    leaf_context <- context
    leaf_context$prior_list <- model_prior_list
    samples <- .bt_formula_sample_contributions(leaf_context, samples)
    out[rows, ] <- .hypothesis_complete_prior_sample_matrix(
      samples      = samples,
      column_names = context[["column_names"]],
      n            = length(rows)
    )
  }

  return(out)
}


.hypothesis_prior_samples_from_conditional_context <- function(context, n, columns = NULL) {

  .model_probability_context_measure_check(context)
  out <- .hypothesis_empty_prior_sample_matrix(context[["column_names"]], n)
  if(length(context[["prior_lists"]]) == 0L){
    stop("No prior models remain after applying the conditional event.", call. = FALSE)
  }

  model_i <- sample(seq_along(context[["model_weights"]]), size = n,
                    replace = TRUE, prob = context[["model_weights"]])
  for(i in unique(model_i)){
    rows <- which(model_i == i)
    selection <- .hypothesis_prior_draw_selection(context, context[["prior_lists"]][[i]], columns)
    samples <- .generate_transformed_prior_samples(
      prior_list    = selection[["prior_list"]],
      column_names  = selection[["column_names"]],
      n_samples     = length(rows),
      formula_scale = context[["formula_scale"]],
      formula_design = context[["formula_design"]],
      retain_state = identical(context$linear_weight_space, "formula_contribution"),
      omitted_columns = selection[["omitted_columns"]]
    )
    leaf_context <- context
    leaf_context$prior_list <- context$prior_lists[[i]]
    samples <- .bt_formula_sample_contributions(leaf_context, samples)
    out[rows, ] <- .hypothesis_complete_prior_sample_matrix(
      samples      = samples,
      column_names = context[["column_names"]],
      n            = length(rows)
    )
  }

  return(out)
}


.hypothesis_empty_prior_sample_matrix <- function(column_names, n) {

  matrix(
    0,
    nrow = n,
    ncol = length(column_names),
    dimnames = list(NULL, column_names)
  )
}


.hypothesis_complete_prior_sample_matrix <- function(samples, column_names, n) {

  samples <- as.matrix(samples)
  if(nrow(samples) != n){
    stop("Joint prior samples do not match the requested number of draws.",
         call. = FALSE)
  }
  out <- .hypothesis_empty_prior_sample_matrix(column_names, n)
  # Missing context coordinates are unavailable, not structural zero effects.
  out[] <- NA_real_
  columns <- intersect(column_names, colnames(samples))
  if(length(columns) > 0L){
    out[, columns] <- samples[, columns, drop = FALSE]
  }

  return(out)
}


.hypothesis_prepare_level_weights <- function(weights) {

  if(is.null(dim(weights))){
    weight_names <- names(weights)
    weights <- matrix(weights, nrow = 1L)
    colnames(weights) <- weight_names
  }else{
    weights <- as.matrix(weights)
  }
  if(is.null(colnames(weights))){
    stop("Linear prior weights must be named.", call. = FALSE)
  }

  weights
}


.hypothesis_level_weight_rows <- function(level_weights, n) {

  row_counts <- vapply(level_weights, nrow, integer(1))
  row_counts <- row_counts[row_counts > 1L]
  if(length(row_counts) == 0L){
    return(NULL)
  }
  if(length(unique(row_counts)) != 1L){
    stop("Level comparisons with row-varying prior weights require matching ",
         "weight rows across referenced levels.", call. = FALSE)
  }

  sample.int(row_counts[[1L]], size = n, replace = TRUE)
}


.hypothesis_apply_level_weights <- function(samples, weights, row_i = NULL) {

  samples <- as.matrix(samples)
  weights <- .hypothesis_prepare_level_weights(weights)
  nonzero_columns <- colnames(weights)[colSums(abs(weights), na.rm = TRUE) > 0]
  missing <- setdiff(nonzero_columns, colnames(samples))
  available <- intersect(nonzero_columns, colnames(samples))
  missing <- union(missing, available[
    colSums(!is.finite(samples[, available, drop = FALSE])) > 0L
  ])
  if(length(missing) > 0L){
    stop("Linear prior weights reference columns not available in the joint ",
         "prior context: ", paste(missing, collapse = ", "), ".",
         call. = FALSE)
  }

  columns <- intersect(nonzero_columns, colnames(samples))
  if(length(columns) == 0L){
    return(rep(0, nrow(samples)))
  }
  if(nrow(weights) == 1L){
    return(as.numeric(samples[, columns, drop = FALSE] %*%
                        as.numeric(weights[1L, columns])))
  }

  if(is.null(row_i)){
    row_i <- sample.int(nrow(weights), size = nrow(samples), replace = TRUE)
  }
  if(any(row_i > nrow(weights))){
    stop("Shared level-weight rows exceed available weight rows.",
         call. = FALSE)
  }

  rowSums(samples[, columns, drop = FALSE] *
            weights[row_i, columns, drop = FALSE])
}


.hypothesis_quantity_from_marginal_posterior <- function(posterior, parameter,
                                                         label,
                                                         parent = NULL,
                                                         index = NULL) {

  if(identical(parameter, .bt_hypothesis_linear_target_name)){
    quantities <- .bt_meta_get(posterior, "quantities")
    if(!is.null(quantities) && nrow(quantities) == 1L){
      parts <- quantities$label_parts[[1L]]
      valid <- tryCatch({ .bt_validate_label_parts(parts); TRUE },
                         error = function(e) FALSE)
      if(valid) label <- .bt_label(parts, style = "table")
    }
  }
  if(.hypothesis_inherits_marginal_posterior(posterior) &&
     !inherits(posterior, "marginal_posterior")){
    class(posterior) <- unique(c(class(posterior), "marginal_posterior"))
  }

  posterior_df <- data.frame(as.numeric(posterior), check.names = FALSE)
  names(posterior_df) <- parameter

  out <- list(
    label              = label,
    parameter          = parameter,
    posterior_draws    = posterior_df,
    prior_draws        = NULL,
    posterior_marginal = posterior,
    posterior_marginals = NULL,
    posterior_marginal_parent = parent,
    posterior_marginal_index = index,
    posterior_marginal_indices = NULL,
    prior_densities    = NULL,
    prior_density      = .bt_meta_get(posterior, "prior_density"),
    prior_object       = NULL
  )
  class(out) <- "BayesTools_hypothesis_quantity"

  return(out)
}

.hypothesis_level_linear_weights <- function(posterior){

  .bt_formula_measure_check(posterior, "prior_density")
  .bt_linear_weight_space(posterior)
  if(!is.null(.bt_meta_get(posterior, "joint_prior_transformation"))){
    stop("Joint prior information is unavailable for nonlinear transformed level hypotheses. Use untransformed levels or a direct scalar hypothesis.",
         call. = FALSE)
  }
  .bt_meta_get(posterior, "linear_weights")
}

.hypothesis_level_linear_offset <- function(posterior){

  offset <- .bt_meta_get(posterior, "linear_offset")
  if(is.null(offset)) 0 else offset
}
