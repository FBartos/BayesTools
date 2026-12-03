# Internal random-effect SD specification helpers.

.bt_random_effect_term_indexes <- function(model_matrix, has_intercept){

  terms_indexes <- attr(model_matrix, "assign")
  if(isTRUE(has_intercept)){
    terms_indexes <- terms_indexes + 1
    terms_indexes[1] <- 0
  }

  terms_indexes
}

.bt_random_effect_sd_spec <- function(parameter, parameter_suffix,
                                      prior_list, random_term,
                                      grouping_factor,
                                      sd_binding, model_matrix,
                                      model_terms, model_terms_type,
                                      predictors_type, data,
                                      random_structure, has_intercept,
                                      homogeneous_sd,
                                      factor_term_design = NULL,
                                      apply_multipliers = TRUE){

  # a block whose SDs an R-squared budget owns (R/priors-R2-random.R)
  if(!is.null(sd_binding) && !is.null(sd_binding$R2)){
    return(.bt_R2_random_sd_spec(
      parameter = parameter,
      parameter_suffix = parameter_suffix,
      sd_binding = sd_binding,
      model_matrix = model_matrix,
      model_terms = model_terms,
      model_terms_type = model_terms_type,
      predictors_type = predictors_type,
      data = data,
      random_structure = random_structure,
      has_intercept = has_intercept,
      homogeneous_sd = homogeneous_sd,
      factor_term_design = factor_term_design
    ))
  }
  if(!is.null(sd_binding) && isTRUE(sd_binding$true_allocation)){
    return(.bt_random_effect_allocated_sd_spec(
      parameter = parameter,
      parameter_suffix = parameter_suffix,
      sd_binding = sd_binding,
      model_matrix = model_matrix,
      model_terms = model_terms,
      model_terms_type = model_terms_type,
      predictors_type = predictors_type,
      data = data,
      random_structure = random_structure,
      has_intercept = has_intercept,
      homogeneous_sd = homogeneous_sd,
      factor_term_design = factor_term_design,
      apply_multipliers = apply_multipliers
    ))
  }

  n_columns <- ncol(model_matrix)
  terms_indexes <- .bt_random_effect_term_indexes(model_matrix, has_intercept)
  sd_parameter_names <- rep(NA_character_, n_columns)
  # the 'multiply_by' multiplier of each column's SD (an external SD source
  # has no prior and none); NULL when a design saved without them is rebuilt
  sd_multiply_by <- if(isTRUE(apply_multipliers)) vector("list", n_columns)
  syntax <- character()
  new_prior_list <- list()
  random_scale_terms <- character()

  if(!is.null(sd_binding)){
    if(!identical(sd_binding$application, "block")){
      stop("Direct random-effect SD bindings must use block-level application.", call. = FALSE)
    }
    if(!.bt_random_sd_binding_has_external_source(sd_binding)){
      stop("Direct random-effect SD bindings require an external SD source.", call. = FALSE)
    }
    sd_leaves <- .bt_random_effect_resolved_sd_leaves(
      parameter = parameter,
      model_matrix = model_matrix,
      model_terms = model_terms,
      model_terms_type = model_terms_type,
      predictors_type = predictors_type,
      data = data,
      random_structure = random_structure,
      has_intercept = has_intercept,
      homogeneous_sd = homogeneous_sd,
      factor_term_design = factor_term_design
    )
    sd_binding$sd_component_names <- sd_leaves$leaf_names
    sd_binding$sd_component_terms <- sd_leaves$leaf_terms
    sd_binding$sd_component_index_by_column <- sd_leaves$leaf_index_by_column
    if(.bt_random_sd_binding_has_row_external_source(sd_binding)){
      return(list(
        terms_indexes = terms_indexes,
        sd_parameter_names = rep(NA_character_, n_columns),
        sd_multiply_by = sd_multiply_by,
        sd_leaves = sd_leaves,
        random_scale_terms = character(),
        add_parameters = character(),
        syntax = character(),
        prior_list = list(),
        sd_binding = sd_binding
      ))
    }

    sd_parameter_names <- rep(
      .bt_random_sd_binding_shared_source_expression(sd_binding),
      n_columns
    )
    syntax <- .bt_random_effect_sd_assignment_syntax(parameter, sd_parameter_names)
    return(list(
      terms_indexes = terms_indexes,
      sd_parameter_names = sd_parameter_names,
      sd_multiply_by = sd_multiply_by,
      sd_leaves = sd_leaves,
      random_scale_terms = character(),
      add_parameters = .bt_random_sd_binding_source_name(sd_binding$source),
      syntax = syntax,
      prior_list = list(),
      sd_binding = sd_binding
    ))
  }

  if(isTRUE(homogeneous_sd)){
    prior_name <- paste0(parameter_suffix, "_sd")
    .bt_random_effect_check_scalar_sd_prior(prior_list[["sd"]], "sd")
    new_prior_list[[prior_name]] <- .bt_random_effect_set_prior_metadata(
      prior_list[["sd"]],
      block = random_term$block_name,
      grouping = grouping_factor,
      type = "sd",
      structure = random_structure,
      name = .bt_random_effect_public_name(random_term)
    )
    random_scale_terms[[prior_name]] <- "sd"
    sd_parameter_names <- rep(paste0(parameter, "_sd"), n_columns)
    sd_multiply_by <- .bt_random_effect_sd_column_multiply_by(
      prior_list[["sd"]], n_columns, apply = apply_multipliers)
    syntax <- .bt_random_effect_sd_assignment_syntax(parameter, sd_parameter_names,
                                                     sd_multiply_by = sd_multiply_by)
  }else{
    if(isTRUE(has_intercept)){
      prior_name <- paste0(parameter_suffix, "_intercept")
      .bt_random_effect_check_scalar_sd_prior(prior_list[["intercept"]], "intercept")
      new_prior_list[[prior_name]] <- .bt_random_effect_set_prior_metadata(
        prior_list[["intercept"]],
        block = random_term$block_name,
        grouping = grouping_factor,
        type = "sd",
        structure = random_structure,
        name = .bt_random_effect_public_name(random_term)
      )
      random_scale_terms[[prior_name]] <- "intercept"
      sd_parameter_names[1L] <- paste0(parameter, "_intercept")
      if(isTRUE(apply_multipliers)){
        sd_multiply_by[1L] <- .bt_random_effect_sd_column_multiply_by(prior_list[["intercept"]], 1L)
      }
      syntax <- c(
        syntax,
        .bt_random_effect_sd_assignment_syntax(
          parameter,
          sd_parameter_names[1L],
          column_index = 1L,
          sd_multiply_by = sd_multiply_by[1L]
        )
      )
    }

    for(term_index in unique(terms_indexes[terms_indexes > 0])){
      term_spec <- .bt_random_effect_sd_term_spec(
        term_index = term_index,
        parameter = parameter,
        parameter_suffix = parameter_suffix,
        prior_list = prior_list,
        random_term = random_term,
        grouping_factor = grouping_factor,
        model_terms = model_terms,
        model_terms_type = model_terms_type,
        terms_indexes = terms_indexes,
        predictors_type = predictors_type,
        data = data,
        random_structure = random_structure,
        factor_term_design = factor_term_design,
        apply_multipliers = apply_multipliers
      )
      sd_parameter_names[term_spec$columns] <- term_spec$sd_parameter_names
      if(isTRUE(apply_multipliers)){
        sd_multiply_by[term_spec$columns] <- term_spec$sd_multiply_by
      }
      syntax <- c(syntax, term_spec$syntax)
      new_prior_list[[term_spec$prior_name]] <- term_spec$prior
      random_scale_terms[[term_spec$prior_name]] <- term_spec$scale_term
    }
  }

  sd_leaves <- .bt_random_effect_resolved_sd_leaves(
    parameter = parameter,
    model_matrix = model_matrix,
    model_terms = model_terms,
    model_terms_type = model_terms_type,
    predictors_type = predictors_type,
    data = data,
    random_structure = random_structure,
    has_intercept = has_intercept,
    homogeneous_sd = homogeneous_sd,
    prior_list = prior_list,
    prior_nodes = TRUE,
    factor_term_design = factor_term_design
  )
  if(!identical(unname(sd_leaves$leaf_names_by_column), unname(sd_parameter_names))){
    stop("Random-effect SD leaf metadata are inconsistent with generated SD parameters.", call. = FALSE)
  }

  if(isTRUE(homogeneous_sd)){
    sd_binding <- .bt_random_sd_binding(
      source = .bt_prior_owned_sd_source(sd_parameter_names[[1L]]),
      application = "block",
      factors = list(),
      true_allocation = FALSE,
      allocations = list(),
      sd_component_names = sd_leaves$leaf_names,
      sd_component_terms = sd_leaves$leaf_terms,
      sd_component_index_by_column = sd_leaves$leaf_index_by_column
    )
  }else{
    sd_binding <- .bt_random_sd_binding(
      sources_by_column = lapply(sd_parameter_names, .bt_prior_owned_sd_source),
      application = "column",
      factors_by_column = rep(list(list()), length(sd_parameter_names)),
      true_allocation = FALSE,
      allocations = list(),
      sd_component_names = sd_leaves$leaf_names,
      sd_component_terms = sd_leaves$leaf_terms,
      sd_component_index_by_column = sd_leaves$leaf_index_by_column
    )
  }

  list(
    terms_indexes = terms_indexes,
    sd_parameter_names = sd_parameter_names,
    sd_multiply_by = sd_multiply_by,
    sd_leaves = sd_leaves,
    random_scale_terms = random_scale_terms,
    add_parameters = character(),
    syntax = syntax,
    prior_list = new_prior_list,
    sd_binding = sd_binding
  )
}

.bt_random_effect_sd_term_spec <- function(term_index, parameter,
                                           parameter_suffix, prior_list,
                                           random_term, grouping_factor,
                                           model_terms, model_terms_type,
                                           terms_indexes, predictors_type,
                                           data, random_structure,
                                           factor_term_design = NULL,
                                           apply_multipliers = TRUE){

  model_term <- model_terms[term_index]
  columns <- which(terms_indexes == term_index)
  this_prior <- prior_list[[model_term]]

  attr(this_prior, "interaction") <- grepl("__xXx__", model_term)
  if(.is_prior_interaction(this_prior)){
    attr(this_prior, "interaction_terms") <- strsplit(model_term, "__xXx__")[[1]]
  }

  # refused by BayesTools 0.5.0, so also when a design saved without
  # multipliers is rebuilt (.bt_check_random_block_multiply_by()); otherwise
  # it multiplies every SD of the term
  if(!isTRUE(apply_multipliers) && !is.null(attr(this_prior, "multiply_by"))){
    .bt_random_multiply_by_stop()
  }
  sd_multiply_by <- .bt_random_effect_sd_column_multiply_by(
    this_prior, length(columns), apply = apply_multipliers)

  if(identical(model_terms_type[[term_index]], "continuous")){
    .bt_random_effect_check_scalar_sd_prior(this_prior, model_term)
    sd_parameter_names <- rep(paste0(parameter, "_", model_term), length(columns))
    syntax <- .bt_random_effect_sd_assignment_syntax(
      parameter,
      sd_parameter_names,
      column_index = columns,
      sd_multiply_by = sd_multiply_by
    )
  }else if(identical(model_terms_type[[term_index]], "factor")){
    factor_spec <- .bt_random_effect_factor_sd_term_spec(
      prior = this_prior,
      parameter = parameter,
      model_term = model_term,
      columns = columns,
      predictors_type = predictors_type,
      data = data,
      random_structure = random_structure,
      factor_term_design = factor_term_design
    )
    this_prior <- factor_spec$prior
    sd_parameter_names <- factor_spec$sd_parameter_names
    syntax <- .bt_random_effect_sd_assignment_syntax(
      parameter,
      sd_parameter_names,
      column_index = columns,
      sd_multiply_by = sd_multiply_by
    )
  }else{
    stop("Unrecognized model term.", call. = FALSE)
  }

  this_prior <- .bt_random_effect_set_prior_metadata(
    this_prior,
    block = random_term$block_name,
    grouping = grouping_factor,
    type = "sd",
    structure = random_structure,
    name = .bt_random_effect_public_name(random_term)
  )
  this_prior <- .bt_random_effect_forward_component_metadata(this_prior)

  prior_name <- paste0(parameter_suffix, "_", model_term)
  list(
    columns = columns,
    sd_parameter_names = sd_parameter_names,
    sd_multiply_by = sd_multiply_by,
    syntax = syntax,
    prior_name = prior_name,
    prior = this_prior,
    scale_term = model_term
  )
}

.bt_random_effect_check_scalar_sd_prior <- function(prior, term){

  if(.bt_random_prior_has_non_scalar_family(prior)){
    stop(
      "Random-effect SD prior for '", term,
      "' must be an ordinary scalar prior.",
      call. = FALSE
    )
  }

  invisible(TRUE)
}

# The SD of an exchangeable unit (see .bt_random_effect_factor_units()) is one
# scalar: a prior that gives the coordinates of its basis separate SDs (a
# factor or vector prior) would make the model depend on that arbitrary basis.
.bt_random_effect_check_unit_sd_prior <- function(prior, term){

  if(.bt_random_prior_has_non_scalar_family(prior) || is.prior.factor(prior)){
    stop(errorCondition(
      paste0(
        "Random-effect SD prior for '", gsub("__xXx__", ":", term, fixed = TRUE),
        "' must be an ordinary scalar prior: the columns of a meandif or ",
        "orthonormal factor term share one SD, because their coding basis is ",
        "arbitrary. Use a scalar prior (e.g., prior(\"point\", list(0)) for a point ",
        "mass), or contr.treatment or contr.independent coding for an SD per level."
      ),
      class = c("BayesTools_random_effects_exchangeable_units_unavailable",
                "BayesTools_random_effects_error"),
      reason = "unit_sd_prior",
      term = term,
      call = NULL
    ))
  }

  invisible(TRUE)
}

.bt_random_effect_check_structured_sd_priors <- function(prior_list,
                                                        model_terms,
                                                        random_structure,
                                                        homogeneous_sd){

  if(!random_structure %in% c("cs", "hcs", "ar1", "car", "har")){
    return(invisible(TRUE))
  }

  terms <- if(isTRUE(homogeneous_sd)) "sd" else model_terms
  for(term in terms){
    .bt_random_effect_check_scalar_sd_prior(prior_list[[term]], term)
  }

  invisible(TRUE)
}

.bt_random_effect_factor_sd_term_spec <- function(prior, parameter,
                                                  model_term, columns,
                                                  predictors_type, data,
                                                  random_structure,
                                                  factor_term_design = NULL){

  indicator_factors <- .bt_random_effect_factor_term_indicators(factor_term_design, model_term)
  # an ordered SD prior on a term whose ordered factor the block codes by
  # level indicators (R coding of a block without an intercept) is refused,
  # also when the level columns have the dimension of the ordered basis
  ordered_indicators <- indicator_factors[vapply(indicator_factors, function(factor_term){
    contrast <- attr(data[[factor_term]], "contrasts")
    is.character(contrast) && .prior_ordered_is_contrast_name(contrast)
  }, logical(1))]
  if(is.prior.ordered(prior) && length(ordered_indicators) > 0L){
    .bt_random_effect_ordered_level_coded_stop(
      model_term  = model_term,
      level_coded = ordered_indicators,
      block_name  = attr(factor_term_design, "block_name", exact = TRUE)
    )
  }
  contrast <- .bt_random_effect_factor_term_contrast(
    model_term, predictors_type, data,
    indicator_factors = indicator_factors
  )
  units <- if(!random_structure %in% c("cs", "hcs", "ar1", "car", "har") &&
              contrast %in% c("contr.orthonormal", "contr.meandif", "contr.mixed")){
    .bt_random_effect_factor_units(model_term, columns, factor_term_design)
  }
  if(!is.null(units)){
    .bt_random_effect_check_unit_sd_prior(prior, model_term)
    if(length(units) == 1L){
      sd_parameter_names <- rep(paste0(parameter, "_", model_term), length(columns))
    }else{
      # one SD per unit, with the term's prior on each
      unit_terms <- vapply(units, `[[`, character(1), "term")
      attr(prior, "levels") <- length(units)
      attr(prior, "level_names") <- unit_terms
      prior <- .bt_random_effect_set_factor_prior_class(prior, "prior.independent")
      prior <- .bt_factor_prior_set_design(
        prior = prior,
        level_names = unit_terms,
        factor_contrasts = stats::setNames("contr.independent", .bt_factor_placeholder_term),
        design = diag(length(units))
      )
      unit_by_column <- integer(length(columns))
      for(unit in seq_along(units)){
        unit_by_column[match(units[[unit]]$columns, columns)] <- unit
      }
      sd_parameter_names <- paste0(parameter, "_", model_term, "[", unit_by_column, "]")
    }
  }else if(random_structure %in% c("cs", "hcs", "ar1", "car", "har")){
    .bt_random_effect_check_scalar_sd_prior(prior, model_term)
    prior_type <- "prior.independent"
    attr(prior, "levels") <- length(columns)
    attr(prior, "level_names") <- .bt_random_effect_factor_prior_level_names(
      model_term = model_term,
      predictors_type = predictors_type,
      data = data
    )
    sd_parameter_names <- .bt_random_effect_sd_node_names(parameter, model_term, length(columns))
    prior <- .bt_random_effect_set_factor_prior_class(prior, prior_type)
    # the covariance structure owns the basis: one column per level cell
    prior <- .bt_random_effect_bind_identity_sd_design(
      prior = prior,
      model_term = model_term,
      columns = columns,
      predictors_type = predictors_type
    )

  }else if(contrast %in% c(
    "contr.treatment",
    "contr.independent",
    "contr.mixed"
  )){
    if(identical(contrast, "contr.treatment")){
      prior_type <- "prior.treatment"
      attr(prior, "levels") <- length(columns) + 1L
    }else{
      prior_type <- "prior.independent"
      attr(prior, "levels") <- length(columns)
    }

    attr(prior, "level_names") <- .bt_random_effect_factor_prior_level_names(
      model_term = model_term,
      predictors_type = predictors_type,
      data = data
    )

    sd_parameter_names <- .bt_random_effect_sd_node_names(parameter, model_term, length(columns))
    prior <- .bt_random_effect_set_factor_prior_class(prior, prior_type)
    prior <- .bt_random_effect_bind_factor_sd_design(
      prior = prior,
      model_term = model_term,
      columns = columns,
      factor_term_design = factor_term_design
    )

  }else if(contrast %in% c("contr.orthonormal", "contr.meandif")){
    prior <- .bt_random_effect_factor_sd_prior_by_column(
      prior = prior,
      model_term = model_term,
      columns = columns,
      predictors_type = predictors_type,
      data = data,
      factor_term_design = factor_term_design
    )
    sd_parameter_names <- .bt_random_effect_sd_node_names(parameter, model_term, length(columns))
  }else if(.prior_ordered_is_contrast_name(contrast)){
    if(is.prior.ordered(prior)){
      prior <- .bt_random_effect_bind_ordered_sd_prior(
        prior = prior,
        parameter = parameter,
        model_term = model_term,
        columns = columns,
        predictors_type = predictors_type,
        data = data
      )
      sd_parameter_names <- .bt_random_effect_sd_node_names(parameter, model_term, length(columns))
    }else{
      prior <- .bt_random_effect_factor_sd_prior_by_column(
        prior = prior,
        model_term = model_term,
        columns = columns,
        predictors_type = predictors_type,
        data = data,
        factor_term_design = factor_term_design
      )
      sd_parameter_names <- .bt_random_effect_sd_node_names(parameter, model_term, length(columns))
    }
  }else{
    stop("Unsupported factor contrasts for the random effects.", call. = FALSE)
  }

  list(prior = prior, sd_parameter_names = sd_parameter_names)
}

# Whether every resolved SD of the block columns 'columns' of one term is a
# point mass at zero: the term's SD prior 'prior' (or the block's homogeneous
# SD prior), or, for SDs bound to a source ('sd_binding': an allocation or an
# SD binding, which scale the source), the prior of the source shared by the
# block or of the source of each column. An external source, which has no
# prior here, is not known to be zero.
.bt_random_effect_term_sd_is_zero <- function(columns, prior = NULL, sd_binding = NULL){

  source_is_zero <- function(source){
    is.list(source) && identical(source$kind, "prior") && !is.null(source$prior) &&
      .bt_formula_prior_is_zero(source$prior)
  }
  if(is.null(sd_binding)){
    return(!is.null(prior) && .bt_formula_prior_is_zero(prior))
  }
  if(source_is_zero(sd_binding$source)){
    return(TRUE)
  }
  column_sources <- sd_binding$sources_by_column[columns[columns <= length(sd_binding$sources_by_column)]]

  length(columns) > 0L && length(column_sources) == length(columns) &&
    all(vapply(column_sources, source_is_zero, logical(1)))
}

# JAGS node names of the SD prior of a random factor term: a sole design column
# is the scalar node of the prior, several columns are its indexed elements
# (.JAGS_prior_factor_names()).
.bt_random_effect_sd_node_names <- function(parameter, model_term, n_columns){

  node <- paste0(parameter, "_", model_term)
  if(n_columns == 1L){
    node
  }else{
    paste0(node, "[", seq_len(n_columns), "]")
  }
}

.bt_random_effect_factor_sd_prior_by_column <- function(
    prior, model_term, columns, predictors_type, data,
    factor_term_design = NULL){

  if(is.prior.factor(prior)){
    attr(prior, "levels") <- length(columns) + 1L
    attr(prior, "level_names") <- .bt_random_effect_factor_prior_level_names(
      model_term = model_term,
      predictors_type = predictors_type,
      data = data
    )
    return(.bt_random_effect_bind_factor_sd_design(
      prior = prior,
      model_term = model_term,
      columns = columns,
      factor_term_design = factor_term_design
    ))
  }

  # one SD per contrast column, indexed by the column
  attr(prior, "levels") <- length(columns)
  attr(prior, "level_names") <- as.character(seq_along(columns))
  prior <- .bt_random_effect_set_factor_prior_class(prior, "prior.independent")
  .bt_factor_prior_set_design(
    prior = prior,
    level_names = as.character(seq_along(columns)),
    factor_contrasts = stats::setNames("contr.independent", .bt_factor_placeholder_term),
    design = diag(length(columns))
  )
}

# The coefficient design of a random-effect SD factor prior: which level cell
# of the term's factors each design column of the term codes, evaluated from
# the random-effect design itself ('factor_term_design').
.bt_random_effect_bind_factor_sd_design <- function(prior, model_term, columns,
                                                    factor_term_design){

  if(!is.function(factor_term_design)){
    stop("Random-effect SD factor priors require the random-effect term design.", call. = FALSE)
  }
  term_design <- factor_term_design(model_term)
  if(ncol(term_design$design) != length(columns)){
    stop(
      "The factor design of random-effect term '", model_term, "' has ",
      ncol(term_design$design), " column(s), but the random-effect design has ",
      length(columns), ".",
      call. = FALSE
    )
  }
  level_names <- attr(prior, "level_names", exact = TRUE)
  if(!is.list(level_names)){
    level_names <- term_design$level_names[[1L]]
  }
  .bt_factor_prior_set_design(
    prior = prior,
    level_names = level_names,
    factor_contrasts = term_design$factor_contrasts,
    design = term_design$design
  )
}

# SD factor prior of a covariance structure that owns its basis: one design
# column per level cell of the term's factors.
.bt_random_effect_bind_identity_sd_design <- function(prior, model_term, columns,
                                                      predictors_type){

  level_names <- attr(prior, "level_names", exact = TRUE)
  factor_terms <- if(is.list(level_names)){
    names(level_names)
  }else{
    components <- .bt_random_effect_term_components(model_term)
    components[
      components %in% names(predictors_type) &
        predictors_type[components] == "factor"
    ][1L]
  }
  n_cells <- if(is.list(level_names)) prod(lengths(level_names)) else length(level_names)
  if(n_cells != length(columns)){
    stop(
      "The levels of random-effect term '", model_term, "' do not match its ",
      length(columns), " design column(s).",
      call. = FALSE
    )
  }
  .bt_factor_prior_set_design(
    prior = prior,
    level_names = level_names,
    factor_contrasts = stats::setNames(rep("contr.independent", length(factor_terms)), factor_terms),
    design = diag(n_cells)
  )
}

# Evaluates the columns of random-effect term 'model_term' at every level cell
# of the term's factors, as .factor_term_design_from_formula() does for fixed
# terms: the other factors are held at their first level, the term's
# continuous components at one, and other continuous predictors at zero. The
# grid design is built with the codes of the block ('codes', NULL for a
# structured block, whose structure owns its index).
.bt_random_effect_factor_term_design <- function(model_term, model_terms, formula,
                                                 data, predictors,
                                                 predictors_type, has_intercept,
                                                 codes,
                                                 structure, block_name,
                                                 n_block_columns){

  term_components <- .bt_random_effect_term_components(model_term)
  factor_terms <- term_components[
    term_components %in% names(predictors_type) &
      predictors_type[term_components] == "factor"
  ]
  level_names <- lapply(factor_terms, function(factor_term) levels(data[[factor_term]]))
  names(level_names) <- factor_terms
  # the block design is evaluated at every level cell, under the same memory
  # guard as the block design of the data rows
  .bt_random_effect_check_memory(
    estimate = .bt_random_effect_factor_design_memory_estimate(
      n_cells = .bt_random_effect_memory_product(lengths(level_names)),
      n_columns = n_block_columns,
      n_predictors = length(predictors)
    ),
    block_name = block_name,
    alternative = paste0(
      "Reduce the number of levels of the factors in the random-effect term ",
      "or the number of random-effect columns, or simplify the random-effect ",
      "design. Raise the option (or set it to Inf) only after verifying the ",
      "operation's memory budget."
    )
  )
  cell_grid <- .factor_cell_grid(level_names)

  grid_data <- data[rep(1L, nrow(cell_grid)), predictors, drop = FALSE]
  rownames(grid_data) <- NULL
  for(predictor in predictors){
    if(predictors_type[[predictor]] == "factor"){
      values <- if(predictor %in% factor_terms){
        cell_grid[[predictor]]
      }else{
        rep(levels(data[[predictor]])[1L], nrow(cell_grid))
      }
      grid_data[[predictor]] <- factor(values, levels = levels(data[[predictor]]))
      attr(grid_data[[predictor]], "contrasts") <- attr(data[[predictor]], "contrasts")
    }else{
      grid_data[[predictor]] <- if(predictor %in% term_components) 1 else 0
    }
  }

  grid_matrix <- .bt_random_effect_design_matrix(
    formula,
    grid_data,
    codes = codes,
    structure = structure,
    block_name = block_name
  )$model_matrix
  terms_indexes <- .bt_random_effect_term_indexes(grid_matrix, has_intercept)
  term_index <- match(model_term, model_terms)

  factor_contrasts <- vapply(factor_terms, function(factor_term){
    contrast <- attr(data[[factor_term]], "contrasts")
    if(is.null(contrast)) "contr.treatment" else contrast
  }, character(1))
  # A factor that the block codes by level indicators in this term (code 2 of
  # its stored codes: R coding of a term whose margin is absent from the block,
  # `f:g` without `f` or `g`, `f:x` without `x`, or of the first factor of a
  # block without an intercept) has level-cell columns whatever its declared
  # contrast, so the declared contrast does not bar them from the cell labels.
  indicators <- .bt_random_effect_term_indicator_factors(
    codes, model_term, predictors_type, data,
    structural = .bt_random_block_structural_codes(formula)
  )
  factor_contrasts[names(factor_contrasts) %in% indicators] <- "contr.independent"

  list(
    design = unname(grid_matrix[, terms_indexes == term_index, drop = FALSE]),
    level_names = level_names,
    factor_contrasts = factor_contrasts
  )
}

# The factors of a random-effect term that the block codes by level indicators:
# the 2 of the stored codes of the block's terms ('codes',
# .bt_random_block_codes()), which only R coding gives (declared coding codes a
# factor by its block contrast; an independent block contrast is level-coded
# either way). A factor with an ordered contrast that BayesTools 0.5.0 also
# coded by level indicators (2 in 'structural', R's codes of the block formula
# with its intercept: a term whose margin is absent from the block) keeps the
# metadata of its ordered contrast, as in 0.5.0; one that only R's coding of a
# block without an intercept codes by level indicators is level-coded.
.bt_random_effect_term_indicator_factors <- function(codes, model_term,
                                                     predictors_type, data,
                                                     structural = NULL){

  components <- .bt_random_effect_term_components(model_term)
  factor_terms <- components[
    components %in% names(predictors_type) &
      predictors_type[components] == "factor"
  ]
  term_label <- gsub("__xXx__", ":", model_term, fixed = TRUE)
  if(length(factor_terms) == 0L){
    return(character())
  }

  factor_terms[vapply(factor_terms, function(factor_term){
    contrast <- attr(data[[factor_term]], "contrasts")
    ordered_as_050 <- is.character(contrast) && .prior_ordered_is_contrast_name(contrast) &&
      (is.null(structural) || .bt_formula_codes_indicator(structural, factor_term, term_label))
    .bt_formula_codes_indicator(codes, factor_term, term_label) && !ordered_as_050
  }, logical(1))]
}

# R's codes of a random-coefficient block formula with its intercept added
# back: the codes of BayesTools 0.5.0.
.bt_random_block_structural_codes <- function(formula){

  codes <- attr(stats::terms(formula_add_intercept(formula)), "factors")
  if(is.matrix(codes)){
    storage.mode(codes) <- "integer"
  }

  codes
}

# The indicator-coded factors of a term, from the term design closure of the
# block (character() without it).
.bt_random_effect_factor_term_indicators <- function(factor_term_design, model_term){

  indicators <- attr(factor_term_design, "indicator_factors", exact = TRUE)
  if(is.function(indicators)){
    indicators(model_term)
  }else{
    character()
  }
}

# The exchangeable units of a random factor term. The coding basis of a
# meandif or orthonormal factor is arbitrary (any orthonormal basis of the
# centred space gives the same level effects; the package uses a closed-form
# Helmert basis), so the columns it codes form one unit: one SD and
# uncorrelated coordinates, whose level-cell deviations then do not depend on
# the basis. A term whose factors are all so coded is one unit; a term that
# crosses them with factors of another coding (treatment, independent, ordered,
# or indicator-coded) has one unit per column of that partner coding. A unit
# holds its block `columns`, its SD component label `term` (the term, with the
# partner's level or coefficient in a multi-unit term: `f__xXx__h[b]`), the
# labels of the level `cells` of its coded factors, and `weights`, the design of
# its columns at those cells (the map from its coordinates to the cell
# deviations). NULL for a term without a meandif or orthonormal factor.
.bt_random_effect_factor_units <- function(model_term, columns, factor_term_design){

  if(!is.function(factor_term_design)){
    stop("Random-effect factor units require the random-effect term design.", call. = FALSE)
  }
  .bt_factor_exchangeable_units(model_term, columns, factor_term_design(model_term))
}

.bt_factor_exchangeable_units <- function(model_term, columns, term_design){

  factor_contrasts <- term_design$factor_contrasts
  exchangeable <- factor_contrasts %in% c("contr.orthonormal", "contr.meandif")
  if(!any(exchangeable)){
    return(NULL)
  }

  level_names <- term_design$level_names
  factor_terms <- names(level_names)
  codings <- lapply(factor_terms, function(factor_term){
    .factor_contrast_matrix(level_names[[factor_term]], factor_contrasts[[factor_term]])
  })
  names(codings) <- factor_terms
  # level cells and coefficients vary the first factor fastest, as the columns
  # of an interaction in a design matrix do
  coded_design <- function(factors, cells, coefficients){
    out <- matrix(1, nrow = nrow(cells), ncol = nrow(coefficients))
    for(factor_term in factors){
      out <- out * codings[[factor_term]][cells[[factor_term]], coefficients[[factor_term]], drop = FALSE]
    }
    out
  }
  level_grid <- expand.grid(lapply(level_names, seq_along), KEEP.OUT.ATTRS = FALSE)
  coefficient_grid <- expand.grid(
    lapply(codings, function(coding) seq_len(ncol(coding))),
    KEEP.OUT.ATTRS = FALSE
  )
  if(length(columns) != nrow(coefficient_grid) ||
     !isTRUE(all.equal(
       coded_design(factor_terms, level_grid, coefficient_grid),
       unname(term_design$design),
       tolerance = 1e-12, check.attributes = FALSE
     ))){
    stop(
      "Internal error: the design columns of term '", model_term,
      "' do not match the codings of its factors.",
      call. = FALSE
    )
  }

  exchangeable_terms <- factor_terms[exchangeable]
  partner_terms <- factor_terms[!exchangeable]
  partner_key <- if(length(partner_terms) == 0L){
    rep(1L, nrow(coefficient_grid))
  }else{
    key <- do.call(paste, c(unname(as.list(coefficient_grid[partner_terms])), sep = ","))
    match(key, unique(key))
  }
  # a partner coefficient is a level of its factor where its coding is one
  # (treatment, independent), and coefficient `j` otherwise
  partner_label <- function(factor_term, coefficient){
    contrast <- factor_contrasts[[factor_term]]
    levels <- level_names[[factor_term]]
    if(identical(contrast, "contr.treatment")){
      paste0("[", levels[coefficient + 1L], "]")
    }else if(identical(contrast, "contr.independent")){
      paste0("[", levels[coefficient], "]")
    }else{
      .bt_parameter_catalog_factor_coefficient_component(coefficient)
    }
  }
  components <- strsplit(model_term, "__xXx__", fixed = TRUE)[[1L]]
  cell_grid <- expand.grid(level_names[exchangeable_terms], KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  cell_index <- expand.grid(lapply(level_names[exchangeable_terms], seq_along), KEEP.OUT.ATTRS = FALSE)

  lapply(seq_len(max(partner_key)), function(unit){
    coefficients <- which(partner_key == unit)
    term_components <- components
    for(factor_term in partner_terms){
      term_components[components == factor_term] <- paste0(
        factor_term,
        partner_label(factor_term, coefficient_grid[[factor_term]][coefficients[[1L]]])
      )
    }
    cells <- vapply(seq_len(nrow(cell_grid)), function(cell){
      cell_components <- term_components
      for(factor_term in exchangeable_terms){
        cell_components[components == factor_term] <- paste0(
          factor_term, "[", cell_grid[[factor_term]][cell], "]"
        )
      }
      paste(cell_components, collapse = "__xXx__")
    }, character(1))
    list(
      columns = columns[coefficients],
      term    = paste(term_components, collapse = "__xXx__"),
      cells   = cells,
      weights = coded_design(
        exchangeable_terms,
        cell_index,
        coefficient_grid[coefficients, , drop = FALSE]
      )
    )
  })
}

# The design columns of the exchangeable unit that a us() block orders first
# in its LKJ vine: its unit of two or more columns (integer() without one, and
# for other structures; a unit of one column is an ordinary column). Several
# such units are refused: the LKJ prior with several identity unit blocks is
# not implemented, and making the units mutually uncorrelated would silently
# change the specified model. Units of several terms can be placed in separate
# blocks; the units of one term (a meandif or orthonormal factor crossed with a
# factor of another coding) cannot. 'R_coding_terms' are the terms (indexes of
# the block's model terms, as 'sd_leaves$terms_indexes') to which R coding,
# when it gives the block design of BayesTools 0.5.0, gives level cells
# instead of declared contrast columns. 'alternative_units(alternative, term)'
# gives the number of units of two or more columns of the block in R coding
# ("R"), or with treatment contrasts for the meandif and orthonormal factors
# of the model term 'term' ("treatment") or meandif contrasts for its other
# factors ("exchangeable"), NA when that block does not build: the refusal of
# the units of one term names an alternative as a remedy only when it leaves
# at most one such unit.
.bt_random_effect_lkj_unit_columns <- function(sd_leaves, structure, block_name,
                                               R_coding_terms = integer(),
                                               alternative_units = NULL){

  if(!identical(structure, "us")){
    return(integer())
  }
  units <- Filter(function(unit) length(unit$columns) >= 2L, sd_leaves$units)
  if(length(units) == 0L){
    return(integer())
  }
  if(length(units) > 1L){
    terms <- vapply(units, function(unit){
      gsub("__xXx__", ":", unit$term, fixed = TRUE)
    }, character(1))
    unit_terms <- unique(unlist(lapply(units, function(unit){
      sd_leaves$terms_indexes[unit$columns]
    })))
    message <- if(length(unit_terms) == 1L){
      # the remedies that leave the block at most one unit of several columns:
      # the other block contrasts of the term's factors (which also recode
      # the block's other terms with those factors), and R coding
      compiles <- function(alternative){
        is.function(alternative_units) &&
          isTRUE(alternative_units(alternative, unit_terms) <= 1L)
      }
      contrast_remedies <- c(
        if(compiles("treatment")){
          "contr.treatment or contr.independent for the meandif or orthonormal factors"
        },
        if(compiles("exchangeable")){
          "a meandif or orthonormal contrast for every factor of the term"
        }
      )
      paste0(
        "Correlations of random-effect block '", block_name, "' are unavailable: ",
        "structure 'us' correlates several exchangeable units of one term (",
        paste0("'", terms, "'", collapse = ", "), "), which crosses a meandif or ",
        "orthonormal factor with three or more levels with a factor of another ",
        "coding and has one unit per column of that coding, and correlated units ",
        "are not implemented. Use structure 'diag'",
        if(length(contrast_remedies) > 0L){
          paste0(
            ", or another block contrast (random_block(contrasts = )): ",
            paste(contrast_remedies, collapse = ", or ")
          )
        },
        if(all(unit_terms %in% R_coding_terms) && compiles("R")){
          paste0(
            ", or R coding (attr(formula, \"coding\") <- \"R\"), which codes the ",
            "block as BayesTools 0.5.0 did"
          )
        },
        "."
      )
    }else{
      paste0(
        "Correlations of random-effect block '", block_name, "' are unavailable: ",
        "structure 'us' correlates several meandif or orthonormal factor terms with ",
        "three or more levels (", paste0("'", terms, "'", collapse = ", "), "), ",
        "each of which is one exchangeable unit, and correlated units are not ",
        "implemented. Use structure 'diag', place the terms in separate blocks, or ",
        "code the factors with contr.treatment or contr.independent."
      )
    }
    stop(errorCondition(
      message,
      class = c("BayesTools_random_effects_exchangeable_units_unavailable",
                "BayesTools_random_effects_error"),
      reason = "several_correlated_units",
      block = block_name,
      terms = terms,
      call = NULL
    ))
  }

  units[[1L]]$columns
}

# Refuses an ordered SD prior on a term whose factors 'level_coded' (with an
# ordered contrast) the block codes by level indicators only by R's coding of
# a block without an intercept ('block_name'): the level columns replace the
# ordered basis whatever their number, so the ordered increments would be
# bound to level SDs, another model than the ordered prior specifies.
.bt_random_effect_ordered_level_coded_stop <- function(model_term, level_coded,
                                                       block_name = NULL){

  term_label <- gsub("__xXx__", ":", model_term, fixed = TRUE)
  plural <- length(level_coded) > 1L
  .bt_formula_transform_stop(
    paste0(
      "Ordered random-effect SD prior for '", term_label, "' requires the ordered basis of ",
      if(plural) "the contrasts of " else "the contrast of ",
      paste0("'", level_coded, "'", collapse = " and "),
      ", but R coding (attr(formula, \"coding\") <- \"R\") codes ",
      if(plural) "them" else "it",
      " by one indicator per level in ",
      if(length(block_name) == 1L) paste0("random-effect block '", block_name, "'") else
        "the random-effect block",
      ", which has no intercept. Use declared coding (the default without the attribute) ",
      "to keep the ordered basis, or a scalar SD prior."
    ),
    reason = "indicator_coded_factor_prior",
    terms = term_label,
    predictors = level_coded,
    block = block_name,
    .class = "BayesTools_ordered_unavailable"
  )
}

# Binds an ordered SD prior to a factor term.
.bt_random_effect_bind_ordered_sd_prior <- function(prior, parameter,
                                                    model_term, columns,
                                                    predictors_type, data){

  term_components <- .bt_random_effect_term_components(model_term)
  factor_terms <- term_components[
    term_components %in% names(predictors_type) &
      predictors_type[term_components] == "factor"
  ]
  if(length(factor_terms) == 0L){
    stop("Ordered random-effect SD priors require a factor term.", call. = FALSE)
  }

  level_names <- lapply(factor_terms, function(factor_term){
    levels(data[[factor_term]])
  })
  names(level_names) <- factor_terms

  attr(prior, "levels") <- if(length(factor_terms) == 1L){
    length(level_names[[1L]])
  }else{
    NULL
  }
  attr(prior, "level_names") <- if(length(factor_terms) == 1L && identical(model_term, factor_terms[[1L]])){
    level_names[[1L]]
  }else{
    level_names
  }
  attr(prior, "term_components") <- term_components
  attr(prior, "factor_terms") <- factor_terms
  attr(prior, "factor_contrasts") <- vapply(factor_terms, function(factor_term){
    factor_contrast <- attr(data[[factor_term]], "contrasts")
    if(is.null(factor_contrast)){
      "contr.treatment"
    }else if(is.character(factor_contrast)){
      factor_contrast[1L]
    }else{
      stop("Unsupported matrix-valued factor contrast metadata.", call. = FALSE)
    }
  }, character(1))

  design_info <- .factor_term_design_from_metadata(prior)
  attr(prior, "factor_design") <- design_info$design
  attr(prior, "factor_cell_names") <- design_info$cell_names
  prior <- .bt_bind_ordered_prior_metadata(prior, paste0(parameter, "_", model_term))

  coefficient_dim <- attr(prior, "coefficient_dim", exact = TRUE)
  if(!identical(coefficient_dim, length(columns))){
    stop(
      "Ordered random-effect SD prior for '", model_term, "' implies ",
      coefficient_dim, " coefficient(s), but the random-effect design has ",
      length(columns), " column(s).",
      call. = FALSE
    )
  }

  prior
}

.bt_random_effect_set_factor_prior_class <- function(prior, prior_type){

  if(is.prior.simple(prior)){
    class(prior) <- c(class(prior), "prior.factor", prior_type)
  }else if(is.prior.spike_and_slab(prior) || is.prior.mixture(prior)){
    for(p in seq_along(prior)){
      class(prior[[p]]) <- c(class(prior[[p]]), "prior.factor", prior_type)
    }
    if(is.prior.spike_and_slab(prior)){
      class(prior) <- c(
        class(prior)[!class(prior) %in% c("prior.simple_spike_and_slab")],
        "prior.factor_spike_and_slab",
        prior_type
      )
    }else{
      class(prior) <- c(
        class(prior)[!class(prior) %in% c("prior.simple_mixture")],
        "prior.factor_mixture",
        prior_type
      )
    }
  }

  prior
}

.bt_random_effect_forward_component_metadata <- function(prior){

  if(is.prior.spike_and_slab(prior) || is.prior.mixture(prior)){
    for(p in seq_along(prior)){
      attr(prior[[p]], "levels") <- attr(prior, "levels")
      attr(prior[[p]], "level_names") <- attr(prior, "level_names")
      attr(prior[[p]], "interaction") <- attr(prior, "interaction", exact = TRUE)
      attr(prior[[p]], "interaction_terms") <- attr(prior, "interaction_terms")
    }
  }

  prior
}

.bt_random_effect_allocated_sd_spec <- function(parameter, parameter_suffix,
                                                sd_binding, model_matrix,
                                                model_terms, model_terms_type,
                                                predictors_type, data,
                                                random_structure,
                                                has_intercept,
                                                homogeneous_sd,
                                                factor_term_design = NULL,
                                                apply_multipliers = TRUE){

  terms_indexes <- .bt_random_effect_term_indexes(model_matrix, has_intercept)
  allocation_info <- sd_binding$allocations[[1L]]
  if(identical(allocation_info$target, "sd_component")){
    return(.bt_random_effect_allocated_sd_leaves_spec(
      parameter = parameter,
      parameter_suffix = parameter_suffix,
      sd_binding = sd_binding,
      model_matrix = model_matrix,
      model_terms = model_terms,
      model_terms_type = model_terms_type,
      predictors_type = predictors_type,
      data = data,
      random_structure = random_structure,
      has_intercept = has_intercept,
      homogeneous_sd = homogeneous_sd,
      factor_term_design = factor_term_design,
      apply_multipliers = apply_multipliers
    ))
  }

  sd_leaves <- .bt_random_effect_resolved_sd_leaves(
    parameter = parameter,
    model_matrix = model_matrix,
    model_terms = model_terms,
    model_terms_type = model_terms_type,
    predictors_type = predictors_type,
    data = data,
    random_structure = random_structure,
    has_intercept = has_intercept,
    homogeneous_sd = homogeneous_sd,
    factor_term_design = factor_term_design
  )
  if(sd_leaves$n_leaves != 1L){
    stop(
      "Block-level variance allocation supports random-effect blocks with one SD component. ",
      "Use random intercepts, a single continuous or meandif/orthonormal factor slope, homogeneous SD structures, or target = \"sd_component\" for heterogeneous blocks.",
      call. = FALSE
    )
  }

  if(isTRUE(homogeneous_sd)){
    sd_term <- "sd"
  }else if(isTRUE(has_intercept)){
    sd_term <- "intercept"
  }else{
    allocated_term_indexes <- unique(terms_indexes[terms_indexes > 0])
    if(length(allocated_term_indexes) != 1L){
      stop(
        "Variance allocation for non-intercept random-effect blocks requires exactly one random-effect term.",
        call. = FALSE
      )
    }
    sd_term <- model_terms[allocated_term_indexes]
  }

  # the one SD component of the block (a homogeneous block's shared SD, its
  # only column, or its only exchangeable unit)
  sd_parameter <- sd_leaves$leaf_names[[1L]]
  sd_suffix <- paste0(parameter_suffix, "_", sd_term)
  n_columns <- ncol(model_matrix)
  sd_parameter_names <- rep(sd_parameter, n_columns)
  # the multiplier of the allocation's total SD multiplies every SD derived
  # from it
  sd_multiply_by <- if(isTRUE(apply_multipliers)){
    rep(list(.bt_random_sd_binding_source_multiply_by(sd_binding)), n_columns)
  }

  if(!identical(unname(sd_leaves$leaf_names_by_column), unname(sd_parameter_names))){
    stop("Random-effect SD leaf metadata are inconsistent with generated SD parameters.", call. = FALSE)
  }

  if(.bt_random_sd_binding_has_row_external_source(sd_binding)){
    sd_binding$sd_component_names <- sd_leaves$leaf_names
    sd_binding$sd_component_terms <- sd_leaves$leaf_terms
    sd_binding$sd_component_index_by_column <- sd_leaves$leaf_index_by_column
    return(list(
      terms_indexes = terms_indexes,
      sd_parameter_names = rep(NA_character_, n_columns),
      sd_multiply_by = if(isTRUE(apply_multipliers)) vector("list", n_columns),
      sd_leaves = sd_leaves,
      random_scale_terms = character(),
      add_parameters = character(),
      syntax = character(),
      prior_list = list(),
      sd_binding = sd_binding
    ))
  }

  # The allocated block SD is a registered allocation SD node.
  syntax <- .bt_deterministic_node_emit(.bt_dnode_random_sd(
    name = sd_parameter,
    source_name = .bt_random_sd_binding_source_name(sd_binding$source),
    factors = sd_binding$factors,
    emit_source = .bt_random_sd_binding_shared_source_expression(sd_binding),
    emit_factors = sd_binding$factors
  ))
  syntax <- c(
    syntax,
    .bt_random_effect_sd_assignment_syntax(parameter, sd_parameter_names,
                                           sd_multiply_by = sd_multiply_by)
  )

  random_scale_terms <- stats::setNames(sd_term, sd_suffix)
  sd_binding$sd_component_names <- sd_leaves$leaf_names
  sd_binding$sd_component_terms <- sd_leaves$leaf_terms
  sd_binding$sd_component_index_by_column <- sd_leaves$leaf_index_by_column

  list(
    terms_indexes = terms_indexes,
    sd_parameter_names = sd_parameter_names,
    sd_multiply_by = sd_multiply_by,
    sd_leaves = sd_leaves,
    random_scale_terms = random_scale_terms,
    add_parameters = sd_parameter,
    syntax = syntax,
    prior_list = list(),
    sd_binding = sd_binding
  )
}

.bt_random_effect_resolved_sd_leaves <- function(parameter, model_matrix,
                                                 model_terms,
                                                 model_terms_type,
                                                 predictors_type, data,
                                                 random_structure,
                                                 has_intercept,
                                                 homogeneous_sd,
                                                 prior_list = NULL,
                                                 prior_nodes = FALSE,
                                                 factor_term_design = NULL){

  n_columns <- ncol(model_matrix)
  terms_indexes <- .bt_random_effect_term_indexes(model_matrix, has_intercept)
  leaf_terms <- rep(NA_character_, n_columns)
  leaf_names <- rep(NA_character_, n_columns)
  units <- list()
  # The leaves of the SD priors of a block are the nodes of those priors, so a
  # sole design column is a scalar node; the leaves of an allocation or of an
  # external SD source are indexed by their column.
  sd_node_names <- function(model_term, n_columns){
    if(isTRUE(prior_nodes)){
      .bt_random_effect_sd_node_names(parameter, model_term, n_columns)
    }else{
      paste0(parameter, "_", model_term, "[", seq_len(n_columns), "]")
    }
  }

  if(isTRUE(homogeneous_sd)){
    leaf_terms[] <- "sd"
    leaf_names[] <- paste0(parameter, "_sd")
  }else{
    if(isTRUE(has_intercept)){
      leaf_terms[1L] <- "intercept"
      leaf_names[1L] <- paste0(parameter, "_intercept")
    }
    for(i in unique(terms_indexes[terms_indexes > 0])){
      columns <- which(terms_indexes == i)
      model_term <- model_terms[i]
      if(identical(model_terms_type[[i]], "continuous")){
        leaf_terms[columns] <- model_term
        leaf_names[columns] <- paste0(parameter, "_", model_term)
      }else if(identical(model_terms_type[[i]], "factor")){
        contrast <- .bt_random_effect_factor_term_contrast(
          model_term, predictors_type, data,
          indicator_factors = .bt_random_effect_factor_term_indicators(factor_term_design, model_term)
        )
        ordered_sd_prior <- !is.null(prior_list) &&
          model_term %in% names(prior_list) &&
          is.prior.ordered(prior_list[[model_term]])
        # a covariance structure that owns its basis has one column per level cell
        term_units <- if(!random_structure %in% c("cs", "hcs", "ar1", "car", "har") &&
                         contrast %in% c("contr.orthonormal", "contr.meandif", "contr.mixed")){
          .bt_random_effect_factor_units(model_term, columns, factor_term_design)
        }
        if(!is.null(term_units)){
          # one SD per exchangeable unit: the scalar node of the term's prior,
          # or an element of it per unit
          for(unit in seq_along(term_units)){
            unit_columns <- term_units[[unit]]$columns
            leaf_terms[unit_columns] <- term_units[[unit]]$term
            leaf_names[unit_columns] <- if(isTRUE(prior_nodes) && length(term_units) == 1L){
              paste0(parameter, "_", model_term)
            }else{
              paste0(parameter, "_", model_term, "[", unit, "]")
            }
          }
          units <- c(units, term_units)
        }else if(random_structure %in% c("cs", "hcs", "ar1", "car", "har") ||
           contrast %in% c(
             "contr.treatment",
             "contr.independent",
             "contr.mixed"
           )){
          leaf_term_labels <- .bt_random_effect_factor_sd_leaf_terms(
            model_term = model_term,
            columns = columns,
            predictors_type = predictors_type,
            data = data,
            factor_term_design = factor_term_design
          )
          leaf_terms[columns] <- leaf_term_labels
          leaf_names[columns] <- sd_node_names(model_term, length(columns))
        }else if(.prior_ordered_is_contrast_name(contrast) && isTRUE(ordered_sd_prior)){
          # A sole generated coefficient uses the unindexed node emitted by
          # one-dimensional ordered-prior JAGS syntax; multiple coefficients
          # keep [j] node indexes.
          if(length(columns) == 1L){
            leaf_terms[columns] <- model_term
            leaf_names[columns] <- paste0(parameter, "_", model_term)
          }else{
            leaf_terms[columns] <- .bt_random_effect_factor_coefficient_terms(
              model_term = model_term,
              columns = columns,
              predictors_type = predictors_type,
              data = data,
              contrast = contrast
            )
            for(j in seq_along(columns)){
              leaf_names[columns[j]] <- paste0(parameter, "_", model_term, "[", j, "]")
            }
          }
        }else if(contrast %in% c("contr.orthonormal", "contr.meandif") ||
                 .prior_ordered_is_contrast_name(contrast)){
          leaf_terms[columns] <- .bt_random_effect_factor_coefficient_terms(
            model_term = model_term,
            columns = columns,
            predictors_type = predictors_type,
            data = data,
            contrast = contrast
          )
          leaf_names[columns] <- sd_node_names(model_term, length(columns))
        }else{
          stop("Unsupported factor contrasts for the random effects.", call. = FALSE)
        }
      }else{
        stop("Unrecognized model term.", call. = FALSE)
      }
    }
  }

  if(any(is.na(leaf_names))){
    stop("Random-effect SD leaf metadata could not be resolved.", call. = FALSE)
  }
  unique_leaf_names <- unique(leaf_names)
  unique_leaf_terms <- vapply(unique_leaf_names, function(leaf_name){
    leaf_terms[match(leaf_name, leaf_names)]
  }, character(1))
  leaf_index_by_column <- match(leaf_names, unique_leaf_names)
  unit_index_by_column <- rep(NA_integer_, n_columns)
  for(unit in seq_along(units)){
    unit_index_by_column[units[[unit]]$columns] <- unit
  }

  out <- list(
    terms_indexes = terms_indexes,
    random_structure = random_structure,
    leaf_names_by_column = leaf_names,
    leaf_terms_by_column = leaf_terms,
    leaf_names = unique_leaf_names,
    leaf_terms = unique_leaf_terms,
    leaf_index_by_column = leaf_index_by_column,
    units = units,
    unit_index_by_column = unit_index_by_column,
    column_names = colnames(model_matrix),
    column_index = seq_len(n_columns),
    n_leaves = length(unique_leaf_names)
  )
  class(out) <- c("BayesTools_random_effect_sd_leaves", "list")

  out
}

.bt_random_effect_factor_prior_level_names <- function(model_term,
                                                       predictors_type,
                                                       data){

  is_interaction <- grepl("__xXx__", model_term, fixed = TRUE)
  components <- .bt_random_effect_term_components(model_term)
  factor_components <- components[
    components %in% names(predictors_type) &
      predictors_type[components] == "factor"
  ]

  if(length(factor_components) == 0L){
    return(NULL)
  }

  if(is_interaction){
    level_names <- lapply(factor_components, function(factor_component){
      levels(data[[factor_component]])
    })
    names(level_names) <- factor_components
    return(level_names)
  }

  levels(data[[factor_components[1L]]])
}

# Component labels of the level cells of a random factor term: each factor
# level is attached to its factor component inside an interaction term
# (`f[a]__xXx__g[u]`), not appended to the full interaction string. The factors
# are matched to the components by their exact names; 'prefix' is the
# random-term prefix (`<parameter>__xREx__<block>_`) that a prior-list entry
# name carries before the first component.
.format_factor_level_parameter_names <- function(parameter, level_names, n_parameters = NULL,
                                                 prefix = "") {

  if (!is.list(level_names)) {
    return(paste0(parameter, "[", level_names, "]"))
  }

  parameter_terms <- strsplit(parameter, "__xXx__", fixed = TRUE)[[1]]
  term_names <- parameter_terms
  if (nzchar(prefix) && startsWith(term_names[1L], prefix)) {
    term_names[1L] <- substring(term_names[1L], nchar(prefix) + 1L)
  }
  factor_terms <- names(level_names)
  factor_positions <- vapply(factor_terms, function(factor_term) {
    factor_position <- which(
      parameter_terms == factor_term | term_names == factor_term
    )

    if (length(factor_position) == 1) {
      return(factor_position)
    }

    return(NA_integer_)
  }, integer(1))

  if (all(!is.na(factor_positions))) {
    level_grid <- expand.grid(level_names, KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
    formatted_names <- vapply(seq_len(nrow(level_grid)), function(i) {
      formatted_terms <- parameter_terms

      for (factor_term in factor_terms) {
        formatted_terms[factor_positions[[factor_term]]] <- paste0(
          formatted_terms[factor_positions[[factor_term]]],
          "[", level_grid[[factor_term]][i], "]"
        )
      }

      paste0(formatted_terms, collapse = "__xXx__")
    }, character(1))

    if (is.null(n_parameters) || length(formatted_names) == n_parameters) {
      return(formatted_names)
    }
  }

  stop(
    "Factor level names cannot be formatted for parameter '", parameter,
    "' because the factor metadata do not match the parameter terms.",
    call. = FALSE
  )
}

# SD component labels of a contrast-coded random factor term (mean-difference,
# orthonormal, ordered): a column that is structurally one level cell (the
# first ordered column) is labelled by that cell's levels, and every other
# column is coefficient `j` of the contrast coding, `term{j}`. A square bracket
# in a component label always holds a level label.
.bt_random_effect_factor_coefficient_terms <- function(model_term, columns,
                                                       predictors_type, data,
                                                       contrast){

  n_parameters <- length(columns)
  out <- paste0(
    model_term,
    .bt_parameter_catalog_factor_coefficient_component(seq_len(n_parameters))
  )
  if(!.prior_ordered_is_contrast_name(contrast)){
    return(out)
  }
  level_names <- .bt_random_effect_factor_prior_level_names(
    model_term = model_term,
    predictors_type = predictors_type,
    data = data
  )
  if(is.null(level_names)){
    return(out)
  }
  if(!is.list(level_names)){
    components <- .bt_random_effect_term_components(model_term)
    factor_name <- components[
      components %in% names(predictors_type) &
        predictors_type[components] == "factor"
    ]
    if(length(factor_name) != 1L){
      return(out)
    }
    level_names <- stats::setNames(list(level_names), factor_name)
  }
  metadata <- structure(
    list(),
    level_names = level_names,
    factor_terms = names(level_names),
    factor_contrasts = stats::setNames(
      rep(contrast, length(level_names)),
      names(level_names)
    )
  )
  design <- tryCatch(
    .factor_term_design_from_metadata(metadata)$design,
    error = function(error) NULL
  )
  if(is.null(design) || ncol(design) != n_parameters){
    return(out)
  }
  direct <- .bt_factor_direct_cells_design(design, contrast)
  if(all(is.na(direct))){
    return(out)
  }
  cell_names <- tryCatch(
    .format_factor_level_parameter_names(model_term, level_names, nrow(design)),
    error = function(error) NULL
  )
  if(is.null(cell_names)){
    return(out)
  }
  out[!is.na(direct)] <- cell_names[direct[!is.na(direct)]]
  out
}

# SD component labels of a random factor term whose columns are level cells or
# treatment-coded levels. In an interaction, a column is labelled by its level
# cell (`f[a]__xXx__g[u]`) only when it is structurally that one cell, from the
# term's stored per-factor-coded design ('factor_term_design'); any other
# column is contrast coefficient `j`.
.bt_random_effect_factor_sd_leaf_terms <- function(model_term, columns,
                                                   predictors_type, data,
                                                   factor_term_design = NULL){

  n_parameters <- length(columns)
  # Without identifiable level cells, a column is a contrast coefficient.
  coefficient_terms <- paste0(
    model_term,
    .bt_parameter_catalog_factor_coefficient_component(seq_len(n_parameters))
  )
  level_names <- .bt_random_effect_factor_prior_level_names(
    model_term = model_term,
    predictors_type = predictors_type,
    data = data
  )

  if(is.null(level_names)){
    return(coefficient_terms)
  }

  if(is.list(level_names)){
    if(!is.function(factor_term_design)){
      stop("Random-effect SD leaves require the random-effect term design.", call. = FALSE)
    }
    term_design <- factor_term_design(model_term)
    if(ncol(term_design$design) != n_parameters){
      return(coefficient_terms)
    }
    direct <- .bt_factor_direct_cells_design(term_design$design, term_design$factor_contrasts)
    if(all(is.na(direct))){
      return(coefficient_terms)
    }
    cell_names <- .format_factor_level_parameter_names(
      parameter = model_term,
      level_names = level_names,
      n_parameters = nrow(term_design$design)
    )
    coefficient_terms[!is.na(direct)] <- cell_names[direct[!is.na(direct)]]
    return(coefficient_terms)
  }

  level_names <- as.character(level_names)
  if(length(level_names) == n_parameters){
    parameter_levels <- level_names
  }else if(length(level_names) - 1L == n_parameters){
    parameter_levels <- level_names[-1L]
  }else{
    return(coefficient_terms)
  }

  paste0(model_term, "[", parameter_levels, "]")
}

# The effective SD of each design column, '<stem>_xRE_STDx[j] = [m *] sd': the
# SD parameter times the 'multiply_by' multiplier of its prior
# ('sd_multiply_by', one entry per column: NULL, a number, or a parameter
# name; .bt_random_effect_sd_multiply_by_expression()).
.bt_random_effect_sd_assignment_syntax <- function(parameter, sd_parameter_names,
                                                  column_index = seq_along(sd_parameter_names),
                                                  sd_multiply_by = NULL){

  multipliers <- if(is.null(sd_multiply_by)){
    rep("", length(sd_parameter_names))
  }else{
    vapply(sd_multiply_by, function(multiply_by){
      if(is.null(multiply_by)) "" else paste0(.bt_random_effect_sd_multiply_by_expression(multiply_by), " * ")
    }, character(1))
  }
  paste0(
    parameter,
    "_xRE_STDx[",
    column_index,
    "] = ",
    multipliers,
    sd_parameter_names
  )
}

# The JAGS expression of a random-effect SD multiplier: a number written as
# a JAGS constant that reads back to the same double, with the '.' decimal
# mark whatever options(OutDec) (.JAGS_prior_number()), or the parameter name
# as a fixed term's multiplier is written
# (.bt_dnode_linear_predictor_term_syntax()).
.bt_random_effect_sd_multiply_by_expression <- function(multiply_by){

  if(is.numeric(multiply_by)){
    return(.JAGS_prior_number(multiply_by))
  }

  multiply_by
}

# The 'multiply_by' multiplier of the SD of each of 'n_columns' design
# columns that share the SD prior 'prior' (NULL entries without one), or NULL
# when the compilation applies no multipliers ('apply' FALSE: a design saved
# without them is rebuilt).
.bt_random_effect_sd_column_multiply_by <- function(prior, n_columns, apply = TRUE,
                                                    label = "random-effect SD"){

  if(!isTRUE(apply)){
    return(NULL)
  }
  rep(list(.bt_random_sd_prior_multiply_by(prior, label = label)), n_columns)
}

# The multiplier of the SDs a variance allocation binds to a block: that of
# its root's total SD prior (a 'random_sd_source()' has no prior and no
# multiplier).
.bt_random_sd_binding_source_multiply_by <- function(sd_binding){

  source <- sd_binding$source
  if(!is.list(source) || !identical(source$kind, "prior") || is.null(source$prior)){
    return(NULL)
  }

  .bt_random_sd_prior_multiply_by(source$prior, label = "variance allocation total SD")
}

.bt_random_effect_allocated_sd_leaves_spec <- function(parameter,
                                                       parameter_suffix,
                                                       sd_binding,
                                                       model_matrix,
                                                       model_terms,
                                                       model_terms_type,
                                                       predictors_type,
                                                       data,
                                                       random_structure,
                                                       has_intercept,
                                                       homogeneous_sd,
                                                       factor_term_design = NULL,
                                                       apply_multipliers = TRUE){

  allocation_info <- sd_binding$allocations[[1L]]
  leaves <- .bt_random_effect_resolved_sd_leaves(
    parameter = parameter,
    model_matrix = model_matrix,
    model_terms = model_terms,
    model_terms_type = model_terms_type,
    predictors_type = predictors_type,
    data = data,
    random_structure = random_structure,
    has_intercept = has_intercept,
    homogeneous_sd = homogeneous_sd,
    factor_term_design = factor_term_design
  )
  K <- length(leaves$leaf_names)
  if(K == 1L && !is.null(allocation_info$weights)){
    # supplied weights for a single SD component: the dimension refusal with
    # both counts (.bt_random_allocation_dimension_stop())
    .bt_check_random_allocation_prior(allocation_info$weights)
    .bt_random_allocation_dimension_stop(
      supplied = allocation_info$weights$parameters[["K"]],
      resolved = K
    )
  }
  if(K < 2L){
    stop(
      "SD-component variance allocation requires at least two resolved SD components.",
      call. = FALSE
    )
  }

  allocation_prior <- .bt_random_variance_allocation_prior(allocation_info, K)
  leaf_terms <- stats::setNames(leaves$leaf_terms, leaves$leaf_names)
  allocation_prior <- .bt_random_effect_set_allocation_metadata(
    allocation_prior,
    allocation = allocation_info$label,
    terms = leaf_terms,
    parent = allocation_info$parent
  )
  prior_list <- list(allocation_prior)
  names(prior_list) <- allocation_info$weight_suffix

  factor <- .bt_random_variance_allocation_factor(
    weight_name = allocation_info$weight_name,
    index = NA_integer_,
    scale = allocation_info$scale,
    n_targets = K
  )
  allocation_info$n_targets <- K
  allocation_info$leaf_names <- leaves$leaf_names
  allocation_info$leaf_terms <- leaves$leaf_terms
  allocation_info$leaf_index_by_column <- leaves$leaf_index_by_column
  sd_binding$allocations[[1L]] <- allocation_info
  sd_binding$sd_component_names <- leaves$leaf_names
  sd_binding$sd_component_terms <- leaves$leaf_terms
  sd_binding$sd_component_index_by_column <- leaves$leaf_index_by_column

  if(.bt_random_sd_binding_has_row_external_source(sd_binding)){
    sd_binding$factors <- allocation_info$parent_factors
    sd_binding$factors_by_column <- lapply(leaves$leaf_index_by_column, function(leaf_i){
      leaf_factor <- factor
      leaf_factor$index <- leaf_i
      c(allocation_info$parent_factors, list(leaf_factor))
    })
    return(list(
      terms_indexes = leaves$terms_indexes,
      sd_parameter_names = rep(NA_character_, ncol(model_matrix)),
      sd_multiply_by = if(isTRUE(apply_multipliers)) vector("list", ncol(model_matrix)),
      sd_leaves = leaves,
      random_scale_terms = character(),
      add_parameters = character(),
      syntax = character(),
      prior_list = prior_list,
      sd_binding = sd_binding
    ))
  }

  # the multiplier of the allocation's total SD multiplies every SD component
  sd_multiply_by <- if(isTRUE(apply_multipliers)){
    rep(list(.bt_random_sd_binding_source_multiply_by(sd_binding)), ncol(model_matrix))
  }

  # Every SD component is a registered allocation SD node.
  syntax <- character()
  for(leaf_i in seq_len(K)){
    leaf_factor <- factor
    leaf_factor$index <- leaf_i
    syntax <- c(syntax, .bt_deterministic_node_emit(.bt_dnode_random_sd(
      name = leaves$leaf_names[leaf_i],
      source_name = .bt_random_sd_binding_source_name(allocation_info$source),
      factors = c(allocation_info$parent_factors, list(leaf_factor)),
      emit_source = allocation_info$source_node,
      emit_factors = list(leaf_factor)
    )))
  }
  syntax <- c(
    syntax,
    .bt_random_effect_sd_assignment_syntax(parameter, leaves$leaf_names_by_column,
                                           sd_multiply_by = sd_multiply_by)
  )

  random_scale_terms <- stats::setNames(
    leaves$leaf_terms,
    sub(paste0("^", parameter), parameter_suffix, leaves$leaf_names)
  )

  list(
    terms_indexes = leaves$terms_indexes,
    sd_parameter_names = leaves$leaf_names_by_column,
    sd_multiply_by = sd_multiply_by,
    sd_leaves = leaves,
    random_scale_terms = random_scale_terms,
    add_parameters = leaves$leaf_names,
    syntax = syntax,
    prior_list = prior_list,
    sd_binding = sd_binding
  )
}
