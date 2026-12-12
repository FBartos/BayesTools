.bt_random_effects_interface <- function(random_effects, prior_random = NULL){

  if(length(random_effects) == 0L){
    return("none")
  }
  if(!is.null(prior_random)){
    return("prior_random")
  }

  stop("Formula random effects require 'prior_random'.", call. = FALSE)
}

.bt_random_effect_dense_complexity <- function(structure, n_groups,
                                               n_columns, n_rows,
                                               monitor_policy,
                                               centered = FALSE){

  is_unstructured <- identical(structure, "us") && n_columns > 1L
  is_structured   <- structure %in% c("cs", "hcs", "ar1", "car", "har") &&
    n_columns > 1L

  cholesky_products <- if(is_structured && isTRUE(centered)){
    n_columns * (n_columns - 1) * (n_columns + 1) / 6
  }else if(is_unstructured){
    n_columns^2
  }else{
    0
  }
  transform_products <- if(is_unstructured){
    n_groups * n_columns^2 + n_rows * n_columns
  }else if(is_structured && isTRUE(centered)){
    n_groups * n_columns^2 + n_rows
  }else if(is_structured){
    n_groups * n_columns + n_rows
  }else{
    n_groups * n_columns + n_rows * n_columns
  }
  monitored_values <- 0
  if(isTRUE(monitor_policy$latent)){
    monitored_values <- monitored_values + n_groups * n_columns
  }
  if(isTRUE(monitor_policy$coefficients)){
    monitored_values <- monitored_values + n_groups * n_columns
  }
  if(is_unstructured){
    monitored_values <- monitored_values + n_columns^2
    if(isTRUE(monitor_policy$correlation)){
      monitored_values <- monitored_values + n_columns^2
    }
    monitored_values <- monitored_values + n_columns * (n_columns - 1) / 2
  }else if(is_structured && isTRUE(centered)){
    monitored_values <- monitored_values + 2 * n_columns^2
  }else if(is_structured){
    monitored_values <- monitored_values + 1L
  }

  c(
    cholesky_products = cholesky_products,
    transform_products = transform_products,
    monitored_values = monitored_values
  )
}

# Estimate emitted syntax and monitored nodes for a group-local block.
.bt_random_effect_group_local_complexity <- function(
    layout, n_rows, monitor_policy, row_indexed_external_sd = FALSE,
    column_allocation = FALSE){

  if(!inherits(layout, "BayesTools_random_effect_structured_local_layout")){
    stop("'layout' must be a structured local layout.", call. = FALSE)
  }
  check_int(n_rows, "n_rows", lower = 1, allow_NA = FALSE)
  check_bool(
    row_indexed_external_sd,
    "row_indexed_external_sd",
    allow_NA = FALSE
  )
  check_bool(column_allocation, "column_allocation", allow_NA = FALSE)

  n_local           <- layout$n_local
  correlation_nodes <- if(layout$global_n_columns > 1L) 1L else 0L
  prefix_nodes      <- if(layout$structure %in% c("cs", "hcs")){
    sum(pmax(lengths(layout$group_columns) - 1L, 0L))
  }else{
    0L
  }
  syntax_nodes     <-
    n_local * (2L + !isTRUE(row_indexed_external_sd)) +
    prefix_nodes + n_rows +
    if(isTRUE(column_allocation)) layout$global_n_columns else 0L
  monitored_values <- correlation_nodes
  if(isTRUE(monitor_policy$latent)){
    monitored_values <- monitored_values + n_local
  }
  if(isTRUE(monitor_policy$coefficients)){
    monitored_values <- monitored_values + n_local
  }
  if(isTRUE(column_allocation)){
    monitored_values <- monitored_values + layout$global_n_columns
  }

  c(
    syntax_nodes = syntax_nodes,
    monitored_values = monitored_values
  )
}

# Stop before a group-local block exceeds configurable compiler limits.
.bt_random_effect_check_group_local_complexity <- function(
    random_term, layout, n_rows, monitor_policy,
    row_indexed_external_sd = FALSE, column_allocation = FALSE){

  multiplier <- getOption(
    "BayesTools.random_effects_complexity_multiplier",
    1
  )
  if(!is.numeric(multiplier) || length(multiplier) != 1L || is.na(multiplier) ||
     multiplier <= 0){
    stop(
      "Option 'BayesTools.random_effects_complexity_multiplier' must be a positive numeric scalar.",
      call. = FALSE
    )
  }
  if(is.infinite(multiplier)){
    return(invisible(NULL))
  }

  estimates <- .bt_random_effect_group_local_complexity(
    layout = layout,
    n_rows = n_rows,
    monitor_policy = monitor_policy,
    row_indexed_external_sd = row_indexed_external_sd,
    column_allocation = column_allocation
  )
  limits   <- multiplier * c(
    syntax_nodes = 2e5,
    monitored_values = 2e4
  )
  exceeded <- estimates > limits
  if(!any(exceeded)){
    return(invisible(estimates))
  }

  details <- paste0(
    names(estimates)[exceeded], "=",
    format(estimates[exceeded], scientific = FALSE, trim = TRUE),
    " (limit ",
    format(limits[exceeded], scientific = FALSE, trim = TRUE),
    ")"
  )
  stop(
    "Random-effect block '", random_term$block_name,
    "' (", toupper(layout$structure), "; ", layout$n_local,
    " active group-index cells) exceeds the current group-local JAGS compiler limits: ",
    paste(details, collapse = ", "), ". This representation emits syntax ",
    "and monitored nodes for each active cell and can exhaust memory before ",
    "sampling. Reduce the structured index dimension or active cells, or ",
    "disable latent monitoring when coefficient reconstruction and bridge ",
    "sampling are not needed.",
    call. = FALSE
  )
}

.bt_random_effect_check_dense_complexity <- function(random_term, structure,
                                                      n_groups, n_columns,
                                                      n_rows, monitor_policy,
                                                      centered = FALSE){

  status <- .bt_random_effect_dense_complexity_status(
    structure = structure,
    n_groups = n_groups,
    n_columns = n_columns,
    n_rows = n_rows,
    monitor_policy = monitor_policy,
    centered = centered
  )
  if(all(is.infinite(status$limits))){
    return(invisible(NULL))
  }
  if(!any(status$exceeded)){
    return(invisible(status$estimates))
  }

  estimates <- status$estimates
  limits    <- status$limits
  exceeded  <- status$exceeded
  details <- paste0(
    names(estimates)[exceeded], "=",
    format(estimates[exceeded], scientific = FALSE, trim = TRUE),
    " (limit ",
    format(limits[exceeded], scientific = FALSE, trim = TRUE),
    ")"
  )
  stop(
    "Random-effect block '", random_term$block_name,
    "' (", toupper(structure), "; ", n_groups, " groups x ",
    n_columns, " columns) exceeds the current dense JAGS compiler limits: ",
    paste(details, collapse = ", "), ". This representation can exhaust ",
    "memory before sampling. Reduce the structured index dimension or request ",
    "parameterization = \"noncentered\" (or \"auto\") so an eligible block ",
    "can use the group-local structured compiler.",
    call. = FALSE
  )
}

.bt_random_effect_dense_complexity_status <- function(structure, n_groups,
                                                       n_columns, n_rows,
                                                       monitor_policy,
                                                       centered = FALSE){

  multiplier <- getOption(
    "BayesTools.random_effects_complexity_multiplier",
    1
  )
  if(!is.numeric(multiplier) || length(multiplier) != 1L || is.na(multiplier) ||
     multiplier <= 0){
    stop(
      "Option 'BayesTools.random_effects_complexity_multiplier' must be a positive numeric scalar.",
      call. = FALSE
    )
  }
  if(is.infinite(multiplier)){
    return(list(
      estimates = .bt_random_effect_dense_complexity(
        structure = structure,
        n_groups = n_groups,
        n_columns = n_columns,
        n_rows = n_rows,
        monitor_policy = monitor_policy,
        centered = centered
      ),
      limits = stats::setNames(rep(Inf, 3L), c(
        "cholesky_products", "transform_products", "monitored_values"
      )),
      exceeded = stats::setNames(rep(FALSE, 3L), c(
        "cholesky_products", "transform_products", "monitored_values"
      ))
    ))
  }

  estimates <- .bt_random_effect_dense_complexity(
    structure = structure,
    n_groups = n_groups,
    n_columns = n_columns,
    n_rows = n_rows,
    monitor_policy = monitor_policy,
    centered = centered
  )
  limits <- multiplier * c(
    cholesky_products = 2e5,
    transform_products = 5e6,
    monitored_values = 2e4
  )
  exceeded <- estimates > limits

  list(estimates = estimates, limits = limits, exceeded = exceeded)
}

# Compiles one random-effect block. A random-coefficient block takes the
# coding mode of the formula it is written in ('coding'); 'fitted_codes' are
# the stored codes of the block and 'logical_contrasts' the contrasts its
# stored design recorded for its logical predictors (see .bt_model_matrix()),
# when BayesTools rebuilds a stored design ('rebuild', the rebuild state of
# .bt_formula_rebuild_state(), whose explicit coding attribute must give the
# fitted codes of a block saved by BayesTools 0.5.0).
# 'mean_centering_fallback' is the reason a block that the top-level default
# of prior_random() would mean-center cannot be (.bt_random_effect_mean_fallbacks()):
# the block is compiled noncentered. 'mean_centering_serves' names the block
# whose explicit request the structured default yields to (a structured block
# under the default is then mean-centered as any other; the output's
# 'structured_default' tells whether the structured default compiled the block
# noncentered). 'model_prior_list' holds the declared
# priors of the model under their node names (the 'prior_list' of JAGS_fit(),
# the compiled priors of the other formulas and of this block's formula),
# which tell whether a named SD multiplier or the external total of an owning
# budget can be zero; JAGS_formula() alone knows only those of its formula.
.JAGS_random_effect_formula <- function(formula, parameter, data,
                                        prior_random = NULL,
                                        sd_binding_context = NULL,
                                        group_data = data,
                                        compile_mode = c("sampled", "marginalized"),
                                        coding = "declared",
                                        fitted_codes = NULL,
                                        logical_contrasts = NULL,
                                        rebuild = NULL,
                                        mean_centering_fallback = NULL,
                                        mean_centering_serves = NULL,
                                        model_prior_list = NULL){

  if(is.null(prior_random)){
    stop("Formula random effects require 'prior_random'.", call. = FALSE)
  }
  # the formula compiler resolves an undeclared top-level parameterization
  # first (.bt_prior_random_resolve()); without a sampler policy it means
  # "noncentered"
  prior_random <- .bt_prior_random_resolve(prior_random, "noncentered")
  compile_mode <- match.arg(compile_mode)
  sampled_random_effect <- identical(compile_mode, "sampled")
  # the 'multiply_by' multipliers of the SD priors, unless a design saved
  # without them is rebuilt
  apply_multipliers <- .bt_formula_rebuild_applies_random_multipliers(rebuild)

  random_term <- .bt_as_random_effect_term(formula)
  .bt_validate_random_effect_term_supported(random_term)
  # the known group covariance of the resolved term, as compiled below
  .JAGS_check_init_range_group_covariance(
    random_term$group_covariance,
    paste0("random-effect block '", random_term$block_name, "' of '", parameter, "'"),
    parameter
  )

  # extract the grouping factor information
  grouping_factor <- random_term$group_label
  grouping_metadata <- .bt_random_group_metadata(random_term, group_data)
  grouping_factor_levels <- grouping_metadata$levels
  grouping_mapping <- grouping_metadata$map

  formula <- random_term$term_formula
  random_structure <- .bt_random_term_structure(random_term, prior_random)
  structured_formula <- .bt_random_effect_normalize_structured_formula(
    formula = formula,
    data = data,
    structure = random_structure
  )
  formula <- structured_formula$formula
  data <- structured_formula$data
  random_term$term_formula <- formula
  random_term$structured_index <- structured_formula$index

  # obtain predictors characteristics factors (copy from formula)
  formula_terms    <- stats::terms(formula)
  has_intercept    <- attr(formula_terms, "intercept") == 1
  predictors       <- as.character(attr(formula_terms, "variables"))[-1]
  if(any(!predictors %in% colnames(data)))
    stop(paste0("The ", paste0("'", predictors[!predictors %in% colnames(data)], "'", collapse = ", ")," predictor variable is missing in the data set."))
  # as for the fixed-effect terms (JAGS_formula()): a block's coefficient of a
  # predictor 'intercept' would be named and summarized as its intercept (also
  # an index variable of a structured block, which the normalized formula
  # replaces by one combined index when it has several, cs(t + intercept | id))
  if("intercept" %in% c(predictors, random_term$structured_index$variables)){
    stop(
      "The predictor name 'intercept' is reserved for the formula intercept.",
      call. = FALSE
    )
  }
  predictors_type  <- sapply(predictors, function(predictor){
    if(is.factor(data[[predictor]]) | is.character(data[[predictor]])){
      return("factor")
    }else{
      return("continuous")
    }
  })
  if(length(predictors) == 0L){
    predictors_type <- stats::setNames(character(), character())
  }
  # logical predictors keep the coding and refusals of BayesTools 0.5.0 in
  # both coding modes (R's codes of the block formula with its intercept);
  # a logical predictor that 'formula_scale' standardizes is numeric in 'data'
  .bt_validate_logical_factor_interactions(formula_terms, data, predictors_type)
  # the index of a structured block is owned by its structure, which codes it
  # by one indicator per level (or by the CAR coordinates) in both coding
  # modes; the terms of a random-coefficient block are coded by their codes
  structure_owned_basis <- random_structure %in% c(
    "cs", "hcs", "ar1", "car", "har"
  )
  model_terms      <- c(if(has_intercept) "intercept", attr(formula_terms, "term.labels"))
  model_terms_type <- sapply(model_terms, function(model_term){
    model_term <- strsplit(model_term, ":")[[1]]
    if(length(model_term) == 1 && model_term == "intercept"){
      return("continuous")
    }else if(any(predictors_type[model_term] == "factor")){
      return("factor")
    }else{
      return("continuous")
    }
  })

  homogeneous_sd <- .bt_random_effect_homogeneous_sd(random_term, random_structure)
  sd_binding <- .bt_random_sd_binding_for_block(
    sd_binding_context,
    random_term$block_name
  )

  block_prior <- .bt_random_prior_for_block(prior_random, random_term$block_name)
  if(random_structure %in% c("cs", "hcs", "ar1", "car", "har") &&
     length(block_prior$contrasts) > 0L){
    stop(
      "Random-effect block '", random_term$block_name,
      "' uses structure '", random_structure,
      "', whose level basis is defined by the covariance structure; ",
      "random_block(contrasts = ...) is not supported for this block.",
      call. = FALSE
    )
  }
  if(is.null(sd_binding) && !is.null(block_prior$sd_source)){
    sd_binding <- .bt_random_sd_binding(
      source = block_prior$sd_source,
      application = "block",
      factors = list(),
      true_allocation = FALSE,
      allocations = list()
    )
  }
  bound_sd <- !is.null(sd_binding)
  .bt_validate_random_block_for_structure(
    block_prior,
    structure = random_structure,
    block_name = random_term$block_name
  )
  row_indexed_external_sd <- .bt_random_sd_binding_has_row_external_source(sd_binding)
  if(bound_sd){
    if(!is.null(block_prior$terms)){
      stop(
        "Random-effect block '", random_term$block_name,
        "' cannot use term-specific SD overrides while it is controlled by an SD binding.",
        call. = FALSE
      )
    }
    prior_list <- list()
    original_prior_names <- character()
  }else{
    prior_list <- .bt_random_prior_terms_to_prior_list(
      block_prior,
      model_terms,
      homogeneous_sd,
      block_name = random_term$block_name
    )
    original_prior_names <- names(prior_list)
  }
  monitor_policy <- block_prior$monitor
  if(isTRUE(sampled_random_effect) &&
     isTRUE(row_indexed_external_sd) && isTRUE(monitor_policy$coefficients)){
    stop(
      "Group-level coefficient monitoring is not supported for random-effect block '",
      random_term$block_name,
      "' with a row-indexed external SD source.",
      call. = FALSE
    )
  }
  if(isTRUE(sampled_random_effect) && isTRUE(row_indexed_external_sd)){
    monitor_policy$latent <- TRUE
  }

  if(!bound_sd){
    if(homogeneous_sd){
      check_list(prior_list, "prior_list", check_names = "sd", allow_other = TRUE, all_objects = TRUE)
    }else{
      check_list(prior_list, "prior_list", check_names = model_terms, allow_other = TRUE, all_objects = TRUE)
    }
    .bt_random_effect_check_structured_sd_priors(
      prior_list = prior_list,
      model_terms = model_terms,
      random_structure = random_structure,
      homogeneous_sd = homogeneous_sd
    )
    prior_list <- .bt_random_effect_force_nonnegative_priors(prior_list)
  }
  data <- .bt_random_effect_apply_factor_prior_contrasts(
    data = data,
    predictors_type = predictors_type,
    model_terms = model_terms,
    model_terms_type = model_terms_type,
    prior_list = prior_list,
    contrast_overrides = block_prior$contrasts,
    # the index of these structures is coded by one indicator per level
    allow_single_level = random_structure %in% c("cs", "hcs", "ar1", "har")
  )
  # the codes of the block's terms in its coding mode (stored with the block)
  block_codes <- if(!isTRUE(structure_owned_basis)){
    .bt_random_block_codes(
      block_terms     = formula_terms,
      data            = data,
      predictors_type = predictors_type,
      coding          = coding,
      fitted          = fitted_codes
    )
  }
  # a block saved by BayesTools 0.5.0, recompiled from a formula with an
  # explicit coding attribute: that coding must give the stored codes of its
  # factors
  if(identical(coding, "legacy") && !is.null(rebuild$supplied) && !isTRUE(structure_owned_basis) &&
     is.matrix(block_codes) && length(block_codes) > 0L){
    factors <- intersect(rownames(block_codes), names(predictors_type)[predictors_type == "factor"])
    supplied_codes <- .bt_random_block_codes(formula_terms, data, predictors_type,
                                             coding = rebuild$supplied)
    if(!identical(supplied_codes[factors, , drop = FALSE], block_codes[factors, , drop = FALSE])){
      .bt_formula_coding_mismatch_stop(
        paste0(
          rebuild$context, ": the formula has attr(formula, \"coding\") = \"", rebuild$supplied,
          "\", which codes random-effect block '", random_term$block_name, "' differently ",
          "from the fitted formula for '", rebuild$parameter, "' (saved by BayesTools 0.5.0 ",
          "or earlier)."
        ),
        parameter = rebuild$parameter
      )
    }
  }
  design_preflight <- .bt_random_effect_design_preflight(
    formula = formula,
    data = data,
    codes = block_codes,
    structure = random_structure,
    block_name = random_term$block_name
  )
  if(!is.null(design_preflight$n_columns)){
    .bt_random_effect_check_memory(
      estimate = .bt_random_effect_design_memory_estimate(
        n_rows = design_preflight$n_rows,
        n_columns = design_preflight$n_columns,
        n_groups = length(grouping_factor_levels),
        monitor_policy = monitor_policy,
        structure = random_structure,
        compile_mode = compile_mode
      ),
      block_name = random_term$block_name,
      alternative = paste0(
        "Reduce the number of rows or random-effect columns, simplify the ",
        "random-effect design, or use a sparse/indexed representation. Raise ",
        "the option (or set it to Inf) only after verifying the operation's ",
        "memory budget."
      )
    )
  }

  # get the design matrix from the codes of the block's terms (built with the
  # block intercept added back and its column dropped for a block without one)
  random_design <- .bt_random_effect_design_matrix(
    formula,
    data,
    codes = block_codes,
    structure = random_structure,
    block_name = random_term$block_name,
    logical_contrasts = logical_contrasts
  )
  model_frame <- random_design$model_frame
  model_matrix <- random_design$model_matrix
  car_metadata <- random_design$car
  raw_column_names <- colnames(model_matrix)
  random_factor_predictors <- names(predictors_type)[predictors_type == "factor"]
  random_xlevels <- lapply(random_factor_predictors, function(predictor){
    if(predictor %in% names(model_frame) && is.factor(model_frame[[predictor]])){
      level_names <- levels(model_frame[[predictor]])
      if(identical(random_structure, "car")){
        numeric_levels <- as.numeric(level_names)
        level_names <- level_names[order(numeric_levels)]
        level_names <- level_names[as.numeric(level_names) %in% car_metadata$time_values]
      }
      level_names
    }else{
      NULL
    }
  })
  names(random_xlevels) <- random_factor_predictors
  random_xlevels <- random_xlevels[!vapply(random_xlevels, is.null, logical(1))]
  random_contrast_matrices <- if(isTRUE(structure_owned_basis)){
    lapply(random_xlevels, function(level_names){
      if(identical(random_structure, "car")){
        out <- outer(as.numeric(level_names), car_metadata$time_values, "==") * 1
        dimnames(out) <- list(level_names, raw_column_names)
        return(out)
      }
      out <- diag(length(level_names))
      dimnames(out) <- list(level_names, level_names)
      out
    })
  }else{
    .bt_concrete_factor_contrasts(
      model_frame,
      names(random_xlevels),
      context = paste0(
        "Random-effect design for block '",
        random_term$block_name,
        "'"
      )
    )
  }

  # check whether intercept is unique parameter
  if(sum(grepl("intercept", names(prior_list))) > 1)
    stop("only the intercept parameter can contain 'intercept' in its name.")
  # check whether any reserved term is in usage
  .bt_validate_random_effect_reserved_name(
    names(prior_list),
    context = "naming variables or prior distributions"
  )

  # replace interaction signs (due to JAGS incompatibility)
  colnames(model_matrix)  <- gsub(":", "__xXx__", colnames(model_matrix))
  column_names            <- colnames(model_matrix)
  names(prior_list)       <- gsub(":", "__xXx__", names(prior_list))
  names(model_terms_type) <- gsub(":", "__xXx__", names(model_terms_type))
  model_terms             <- gsub(":", "__xXx__", model_terms)

  # prepare syntax & data based on the formula
  parameter_suffix <- paste0("_xREx__", random_term$block_name) # priors should not be named with parameter name (done on exit from formula)
  parameter        <- paste0(parameter, "_", parameter_suffix) # variables should be named already here
  random_syntax    <- NULL
  JAGS_data        <- list()
  new_prior_list   <- list()
  random_scale_terms <- character()
  add_parameters <- character()
  jags_modules <- character()
  required_packages <- character()
  correlation_metadata <- NULL

  ### in essence, the following prepares constructors that:
  # 1) samples standardized random effects xRE_Zx[ids, predictors] from a multivariate normal distribution
  # 2) create a vector of by-parameter standard deviation of the random effects xRE_STDx[predictors]
  # 3) multiplies the standardized random effects by parameter-specific standard deviations to create xRE_COEFx[ids, predictors] matrix
  # 4) computes the per observation formula output based on indexing the by-id COEF and selecting the observation variables
  # 5) appends the per-observation output to the higher order formula (done in the formula call itself)

  n_id  <- length(grouping_factor_levels)
  n_par <- ncol(model_matrix)
  if(n_par < 1L){
    stop("Random-effect term '", random_term$block_name, "' does not generate any design columns.", call. = FALSE)
  }

  # The level cells coded by a factor term's design columns, which SD factor
  # priors of the term carry as their factor design and the SD component
  # labels are read from, for the codes of the block's terms and the factor
  # contrasts of 'term_data'. A term's design is built once per block.
  structural_codes <- .bt_random_block_structural_codes(formula)
  new_factor_term_design <- function(codes, term_data, n_block_columns){

    term_designs <- list()
    factor_term_design <- function(model_term){

      if(is.null(term_designs[[model_term]])){
        term_designs[[model_term]] <<- .bt_random_effect_factor_term_design(
          model_term = model_term,
          model_terms = model_terms,
          formula = formula,
          data = term_data,
          predictors = predictors,
          predictors_type = predictors_type,
          has_intercept = has_intercept,
          codes = codes,
          structure = random_structure,
          block_name = random_term$block_name,
          n_block_columns = n_block_columns
        )
      }

      term_designs[[model_term]]
    }
    # the factors of a term that the block design codes by level indicators
    # (ordered factors that BayesTools 0.5.0 coded by level indicators keep
    # the metadata of their contrast, see
    # .bt_random_effect_term_indicator_factors())
    attr(factor_term_design, "indicator_factors") <- function(model_term){
      .bt_random_effect_term_indicator_factors(
        codes, model_term, predictors_type, term_data,
        structural = structural_codes
      )
    }
    attr(factor_term_design, "block_name") <- random_term$block_name

    factor_term_design
  }
  factor_term_design <- new_factor_term_design(block_codes, data, n_par)

  # The resolved SD components of this block with other codes of its terms
  # ('alternative_codes', in R coding) or other block contrasts of some
  # factors ('contrasts', c(h = "contr.treatment")): the refusals below name
  # an alternative as a remedy only when it gives the block a valid number of
  # SD components or of correlated units. NULL when the alternative block does
  # not build.
  alternative_sd_leaves <- function(alternative_codes = NULL, contrasts = NULL){

    tryCatch({
      alternative_data <- data
      for(factor_name in names(contrasts)){
        stats::contrasts(alternative_data[[factor_name]]) <- contrasts[[factor_name]]
      }
      if(is.null(alternative_codes)){
        alternative_codes <- .bt_random_block_codes(formula_terms, alternative_data, predictors_type,
                                                    coding = coding, fitted = fitted_codes)
      }
      alternative_matrix <- .bt_random_effect_design_matrix(
        formula,
        alternative_data,
        codes = alternative_codes,
        structure = random_structure,
        block_name = random_term$block_name,
        logical_contrasts = logical_contrasts
      )$model_matrix
      colnames(alternative_matrix) <- gsub(":", "__xXx__", colnames(alternative_matrix))
      .bt_random_effect_resolved_sd_leaves(
        parameter = parameter,
        model_matrix = alternative_matrix,
        model_terms = model_terms,
        model_terms_type = model_terms_type,
        predictors_type = predictors_type,
        data = alternative_data,
        random_structure = random_structure,
        has_intercept = has_intercept,
        homogeneous_sd = homogeneous_sd,
        factor_term_design = new_factor_term_design(alternative_codes, alternative_data,
                                                    ncol(alternative_matrix))
      )
    }, error = function(condition) NULL)
  }

  # the terms to which R coding gives level cells of a factor that the block's
  # declared codes code by its contrast (a term without its lower-order term,
  # or the first factor of a block without an intercept), and whether R coding
  # gives the block design of BayesTools 0.5.0 (R's codes of the block formula
  # with its intercept): the remedies of refusals that declared coding of
  # omitted terms causes
  R_level_terms <- character()
  R_coding_as_050 <- FALSE
  R_codes <- NULL
  if(identical(coding, "declared") && !isTRUE(structure_owned_basis) &&
     is.matrix(block_codes) && length(block_codes) > 0L){
    factors <- intersect(rownames(block_codes), names(predictors_type)[predictors_type == "factor"])
    R_codes <- .bt_random_block_codes(formula_terms, data, predictors_type, coding = "R")
    differ <- R_codes[factors, , drop = FALSE] == 2L & block_codes[factors, , drop = FALSE] != 2L
    R_level_terms <- colnames(block_codes)[colSums(differ) > 0L]
    R_coding_as_050 <- identical(
      R_codes[factors, , drop = FALSE],
      .bt_random_block_structural_codes(formula)[factors, , drop = FALSE]
    )
  }
  R_codes_differ <- length(R_level_terms) > 0L
  # For a budget-owned block use the diagonal of the very same fitted
  # group kernel that generates the group effects (after scaling and ordering).
  group_kernel <- NULL
  if(!is.null(sd_binding$R2) && !is.null(random_term$group_covariance)){
    group_kernel <- .bt_prepare_group_covariance_kernel(random_term$group_covariance,
      grouping_factor_levels, random_term$block_name)
    sd_binding$R2$group_variance <- unname(diag(group_kernel$kernel)[grouping_mapping])
  }
  # Resolve the canonical SD leaves and bindings before choosing a sampled
  # parameterization. Centered eligibility depends on their zero/external
  # support, not only on the user-facing block prior.
  sd_spec <- tryCatch(.bt_random_effect_sd_spec(
    parameter = parameter,
    parameter_suffix = parameter_suffix,
    prior_list = prior_list,
    random_term = random_term,
    grouping_factor = grouping_factor,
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
  ), BayesTools_random_allocation_dimension_mismatch = function(condition){
    # the SD components of the block: name the block and, where declared
    # coding of an omitted term changed their number, the remedies with the
    # number of SD components R coding resolves
    .bt_random_allocation_dimension_stop(
      supplied = condition$supplied,
      resolved = condition$resolved,
      block = random_term$block_name,
      remedy = if(R_codes_differ) .bt_random_allocation_coding_remedy(
        supplied   = condition$supplied,
        resolved   = condition$resolved,
        R_resolved = length(alternative_sd_leaves(alternative_codes = R_codes)$leaf_names)
      )
    )
  })
  sd_parameter_names <- sd_spec$sd_parameter_names
  sd_leaves <- sd_spec$sd_leaves

  # the cases of the declared-coding notice (JAGS_formula() signals one message
  # per formula): a treatment-coded term without its lower-order term in the
  # block, unless the term's resolved SDs are all point masses at zero (its
  # SD prior, or the SD sources an allocation or SD binding scales it by)
  # (the cases name the terms as written, 'g:h'; the model terms and the
  # prior list name them 'g__xXx__h' by now)
  notice_cases <- if(identical(coding, "declared") && !isTRUE(structure_owned_basis)){
    written_labels <- gsub("__xXx__", ":", model_terms, fixed = TRUE)
    .bt_formula_reference_zero_cases(
      model_terms       = written_labels,
      model_terms_type  = stats::setNames(unname(model_terms_type[model_terms]), written_labels),
      written_terms     = formula_terms,
      has_intercept     = has_intercept,
      is_zero           = function(written_label){
        model_term <- model_terms[match(written_label, written_labels)]
        .bt_random_effect_term_sd_is_zero(
          columns        = which(sd_spec$terms_indexes == match(model_term, model_terms)),
          prior          = if(isTRUE(homogeneous_sd)) prior_list[["sd"]] else prior_list[[model_term]],
          sd_binding     = if(bound_sd) sd_spec$sd_binding
        )
      },
      codes             = block_codes,
      data              = data,
      factor_predictors = names(predictors_type)[predictors_type == "factor"],
      block             = random_term$block_name
    )
  }
  random_scale_terms <- c(random_scale_terms, sd_spec$random_scale_terms)
  add_parameters <- c(add_parameters, sd_spec$add_parameters)
  random_syntax <- c(random_syntax, sd_spec$syntax)
  new_prior_list <- c(new_prior_list, sd_spec$prior_list)
  sd_binding <- sd_spec$sd_binding
  row_indexed_external_sd <- .bt_random_sd_binding_has_row_external_source(sd_binding)

  # The exchangeable unit of a us() block (.bt_random_effect_factor_units()) is
  # ordered first in its LKJ vine with an identity within-unit block; a unit of
  # one column is an ordinary column. A block that is one unit has no
  # correlation parameter.
  lkj_unit_columns <- .bt_random_effect_lkj_unit_columns(
    sd_leaves = sd_leaves,
    structure = random_structure,
    block_name = random_term$block_name,
    R_coding_terms = if(R_coding_as_050){
      which(gsub("__xXx__", ":", model_terms, fixed = TRUE) %in% R_level_terms)
    }else{
      integer()
    },
    alternative_units = function(alternative, term){
      leaves <- if(identical(alternative, "R")){
        alternative_sd_leaves(alternative_codes = R_codes)
      }else{
        # the factors of the term, and which of them are meandif or orthonormal
        term_factors <- intersect(.bt_random_effect_term_components(model_terms[term]),
                                  names(predictors_type)[predictors_type == "factor"])
        exchangeable <- vapply(term_factors, function(factor_name){
          attr(data[[factor_name]], "contrasts")[1L] %in% c("contr.meandif", "contr.orthonormal")
        }, logical(1))
        alternative_sd_leaves(contrasts = if(identical(alternative, "treatment")){
          stats::setNames(rep("contr.treatment", sum(exchangeable)), term_factors[exchangeable])
        }else{
          stats::setNames(rep("contr.meandif", sum(!exchangeable)), term_factors[!exchangeable])
        })
      }
      if(is.null(leaves)) NA_integer_ else
        sum(vapply(leaves$units, function(unit) length(unit$columns) >= 2L, logical(1)))
    }
  )
  correlated_columns <- if(length(lkj_unit_columns) == n_par) 1L else n_par
  # A top-level correlation prior applies only when this block has a
  # correlation parameter, which depends on the resolved design dimension.
  block_prior <- .bt_random_block_resolve_correlation(
    block_prior,
    structure = random_structure,
    n_columns = correlated_columns,
    block_name = random_term$block_name
  )
  # the multipliers of the priors the block compiles (accepted on its bound SD
  # priors, refused on parts of them and on its resolved correlation) are
  # checked unless a design saved without them is rebuilt
  # (.bt_check_random_block_multiply_by())
  if(apply_multipliers){
    .bt_check_random_block_multiply_by(sd_spec$prior_list, block_prior$covariance$cor)
  }
  if(random_structure == "us" && n_par > 1L && correlated_columns == 1L){
    if(!is.null(block_prior$covariance$cor)){
      stop(
        "Random-effect structure 'us' of a block that is one meandif or orthonormal ",
        "factor term has no correlation parameter (its columns share one SD and are ",
        "uncorrelated); remove the 'cor' prior.",
        call. = FALSE
      )
    }
    # the block is the diagonal block of its columns, and is stored as one
    # (its SD priors included); the formula keeps its declared structure
    formula_structure <- random_structure
    random_structure <- "diag"
    for(prior_name in names(sd_spec$prior_list)){
      attr(sd_spec$prior_list[[prior_name]], "random_structure") <- random_structure
      attr(new_prior_list[[prior_name]], "random_structure") <- random_structure
    }
  }else{
    formula_structure <- random_structure
  }

  # a rebuild against a fitted design replays the sampled parameterization
  # that the top-level mean-centering default gave the fitted block
  # (.bt_formula_rebuild_state()) when the supplied prior_random() leaves the
  # block to that default: the block is compiled as if the fitted resolution
  # were its own request, without the planner and the multiplier
  # classification below, and records the fitted request and reason (the
  # routes compare the rest of the rebuilt design with the fitted one). The
  # record's 'origin' says whether the block's request is that default
  # ("default", also when replayed) or explicit ("explicit"), from which a
  # rebuild decides the replay (.bt_random_effect_default_resolution()).
  mean_centering_default <- .bt_random_mean_centering_default(prior_random, random_term$block_name)
  parameterization_origin <- if(mean_centering_default) "default" else "explicit"
  replayed <- if(mean_centering_default && sampled_random_effect){
    rebuild$random_default_parameterizations[[random_term$block_name]]
  }
  if(!is.null(replayed)){
    block_prior$parameterization <- replayed$resolved
    mean_centering_default <- FALSE
  }
  # a block whose SDs an R-squared budget owns is sampled noncentered or
  # mean-centered ("auto" resolves to noncentered); under the top-level
  # mean-centering default, a budget that fixes one of its SDs at zero makes
  # it noncentered. The priors of the model's parameters ('model_prior_list')
  # tell whether the external total of the budget or a named SD multiplier
  # can be zero (refused for an explicit request below and in
  # .bt_R2_random_block_parameterization()); a multiplier for which this is
  # not established makes the default noncentered, and an explicit request
  # is refused unless no declared prior owns the multiplier.
  if(!is.null(sd_binding$R2)){
    block_prior <- .bt_R2_random_block_parameterization(block_prior, sd_binding, compile_mode,
                                                        mean_centering_default, model_prior_list)
    if(mean_centering_default && is.null(mean_centering_fallback)){
      mean_centering_fallback <- .bt_R2_random_mean_centering_reason(sd_binding, model_prior_list)
    }
  }
  sd_multipliers <- if(sampled_random_effect && apply_multipliers && is.null(replayed)){
    .bt_random_effect_sd_multiplier_support(sd_spec$sd_multiply_by, model_prior_list)
  }
  if(mean_centering_default && is.null(mean_centering_fallback)){
    if(length(sd_multipliers$zero) > 0L){
      mean_centering_fallback <- .bt_random_effect_zero_sd_multipliers_reason(sd_multipliers$zero,
                                                                              expression = sd_multipliers$expression)
    }else if(length(sd_multipliers$unknown) > 0L){
      mean_centering_fallback <- .bt_random_effect_zero_sd_multipliers_reason(sd_multipliers$unknown,
                                                                              unknown = TRUE)
    }
  }
  parameterization <- .bt_random_effect_resolve_parameterization(
    block_prior = block_prior,
    prior_list = sd_spec$prior_list,
    sd_binding = sd_binding,
    row_indexed_external_sd = row_indexed_external_sd,
    model_matrix = model_matrix,
    group_map = grouping_mapping,
    n_groups = n_id,
    compile_mode = compile_mode,
    block_name = random_term$block_name,
    structure = random_structure,
    group_covariance = random_term$group_covariance,
    mean_centering_default = mean_centering_default,
    mean_centering_fallback = mean_centering_fallback,
    mean_centering_serves = mean_centering_serves
  )
  if(!is.null(replayed)){
    parameterization$requested <- "mean_centered"
    parameterization$reason <- replayed$reason
  }
  parameterization$origin <- parameterization_origin
  # an explicit request is refused when a declared prior of a multiplier puts
  # mass at zero or does not establish whether it does; only a multiplier that
  # no declared prior owns (a node of the caller's model) proceeds unknown
  undecided_multipliers <- setdiff(sd_multipliers$unknown, sd_multipliers$undeclared)
  if(identical(parameterization$resolved, "mean_centered") &&
     (length(sd_multipliers$zero) > 0L || length(undecided_multipliers) > 0L)){
    .bt_random_effect_zero_sd_multipliers_stop(random_term$block_name, sd_multipliers$zero, sd_multipliers$expression,
                                               unknown = undecided_multipliers)
  }
  dense_status <- .bt_random_effect_dense_complexity_status(
    structure = random_structure,
    n_groups = n_id,
    n_columns = n_par,
    n_rows = nrow(model_matrix),
    monitor_policy = monitor_policy,
    centered = identical(parameterization$resolved, "centered")
  )
  structured_layout <- NULL
  if(isTRUE(sampled_random_effect) &&
     random_structure %in% c("cs", "hcs", "ar1", "car", "har")){
    structured_layout <- .bt_random_effect_structured_local_layout(
      model_matrix = model_matrix,
      group_map = grouping_mapping,
      structure = random_structure,
      parameter_stem = parameter,
      n_groups = n_id,
      exact_indicator = isTRUE(random_design$exact_indicator),
      column_coordinates = if(identical(random_structure, "car")){
        car_metadata$time_values
      }else{
        seq_len(n_par)
      }
    )
  }
  dense_latent_cells <- n_id * n_par
  sparse_advantage <- !is.null(structured_layout) &&
    dense_latent_cells - structured_layout$n_local >= 100L &&
    4 * structured_layout$n_local <= dense_latent_cells
  group_local <- !is.null(structured_layout) &&
    isTRUE(structured_layout$all_groups_observed) &&
    identical(parameterization$resolved, "noncentered") &&
    !isTRUE(monitor_policy$coefficients) &&
    (any(dense_status$exceeded) || isTRUE(sparse_advantage)) &&
    structured_layout$n_local < dense_latent_cells
  # a rebuild for existing draws keeps the latent layout they were sampled
  # with (.bt_formula_rebuild_state()), whatever the parameterization,
  # monitoring, and complexity limits of the supplied inputs would choose; a
  # mean-centered resolution of the top-level default (of a structured block,
  # only when it yields to another block's request) is provisional until the
  # formula's plans are final (.bt_random_effect_rebuild_layout_check())
  stored_layout <- if(isTRUE(sampled_random_effect)){
    rebuild$random_latent_layouts[[random_term$block_name]]
  }
  if(!is.null(stored_layout)){
    group_local <- .bt_random_effect_rebuild_group_local(
      stored = stored_layout,
      layout = structured_layout,
      parameterization = parameterization$resolved,
      n_groups = n_id,
      n_columns = n_par,
      block_name = random_term$block_name,
      rebuild = rebuild,
      provisional = mean_centering_default && is.null(mean_centering_fallback) &&
        identical(parameterization$resolved, "mean_centered")
    )
  }
  latent_layout <- if(isTRUE(group_local)) structured_layout else NULL
  # the complexity limits budget a sampler, which a rebuild for existing draws
  # does not create
  budgeted <- isTRUE(sampled_random_effect) && is.null(stored_layout)
  if(budgeted && isTRUE(group_local)){
    .bt_random_effect_check_group_local_complexity(
      random_term = random_term,
      layout = latent_layout,
      n_rows = nrow(model_matrix),
      monitor_policy = monitor_policy,
      row_indexed_external_sd = row_indexed_external_sd,
      column_allocation = isTRUE(row_indexed_external_sd) &&
        identical(sd_binding$application, "column")
    )
  }else if(budgeted){
    .bt_random_effect_check_dense_complexity(
      random_term = random_term,
      structure = random_structure,
      n_groups = n_id,
      n_columns = n_par,
      n_rows = nrow(model_matrix),
      monitor_policy = monitor_policy,
      centered = identical(parameterization$resolved, "centered")
    )
  }
  group_covariance <- .bt_random_effect_prepare_known_group_covariance(
    random_term = random_term,
    prepared = group_kernel,
    group_levels = grouping_factor_levels,
    n_columns = n_par,
    model_matrix = model_matrix,
    random_structure = random_structure,
    row_indexed_external_sd = row_indexed_external_sd,
    parameterization = parameterization$resolved
  )
  # A mean-centered block's group effects are emitted once the translations
  # of all blocks of the formula are resolved (.bt_random_effect_mean_translations()).
  mean_centered <- isTRUE(sampled_random_effect) &&
    identical(parameterization$resolved, "mean_centered")
  mean_centering <- NULL
  if(mean_centered){
    .bt_random_effect_mean_centering_check(random_term$block_name, random_structure, group_covariance)
    mean_centering <- list(sd_name = paste0(parameter, "_xRE_STDx"), cholesky_name = NULL,
                           default = mean_centering_default)
  }
  # step 1:
  if(isTRUE(sampled_random_effect) &&
     identical(parameterization$resolved, "noncentered") &&
     !isTRUE(group_local) && !is.null(group_covariance)){
    group_mean_name <- paste0(parameter, "_xRE_GROUP_MUx")
    group_precision_name <- paste0(parameter, "_xRE_GROUP_PRECx")
    group_latent_name <- paste0(parameter, "_xRE_GROUP_Zx")
    random_syntax <- c(random_syntax, paste0(
      " for(j in 1:", n_par, "){\n",
      "   ", group_latent_name, "[1:", n_id, ",j] ~ dmnorm(",
      group_mean_name, "[1:", n_id, "], ",
      group_precision_name, "[1:", n_id, ",1:", n_id, "])\n",
      "   for(i in 1:", n_id, "){\n",
      "     ", paste0(parameter, "_xRE_Zx"), "[i,j] = ",
      group_latent_name, "[i,j]\n",
      "   }\n",
      " }\n"
    ))
    JAGS_data[[group_mean_name]] <- rep(0, n_id)
    JAGS_data[[group_precision_name]] <- group_covariance$precision
  }else if(isTRUE(sampled_random_effect) &&
           identical(parameterization$resolved, "noncentered") &&
           !isTRUE(group_local)){
    random_syntax <- c(random_syntax, paste0(
      " for(i in 1:",n_id,"){\n",
      "   for(j in 1:", n_par, "){\n",
      "     ", paste0(parameter, "_xRE_Zx"), "[i,j] ~ dnorm(0, 1)\n",
      "   }\n",
      " }\n"
    ))
  }

  # step 2 was resolved before step 1 so parameterization sees canonical scales.
  # (A known group covariance with a row-indexed external SD source was refused
  # when the covariance was prepared above.)

  # step 3
  if(random_structure == "us" && n_par == 1L){
    if(!is.null(block_prior$covariance$cor)){
      stop(
        "Single-column random-effect structure 'us' has no correlation parameter; remove the 'cor' prior.",
        call. = FALSE
      )
    }
  }
  if(random_structure %in% c("diag", "id") ||
     (random_structure == "us" && n_par == 1L)){
    if(isTRUE(sampled_random_effect) &&
       identical(parameterization$resolved, "centered") &&
       !is.null(group_covariance)){
      group_precision_name <- paste0(parameter, "_xRE_GROUP_PRECx")
      centered_precision_name <- paste0(parameter, "_xRE_GROUP_CENTER_PRECx")
      JAGS_data[[group_precision_name]] <- group_covariance$precision
      random_syntax <- c(random_syntax, paste0(
        " for(i in 1:", n_id, "){\n",
        "   for(j in 1:", n_id, "){\n",
        "     ", centered_precision_name, "[i,j] <- ",
        group_precision_name, "[i,j] / pow(", parameter,
        "_xRE_STDx[1], 2)\n",
        "   }\n",
        " }\n",
        " ", parameter, "_xRE_COEFx[1:", n_id,
        ",1] ~ dmnorm(rep(0, ", n_id, "), ", centered_precision_name,
        "[1:", n_id, ",1:", n_id, "])\n",
        " for(i in 1:", n_id, "){\n",
        "   ", parameter, "_xRE_Zx[i,1] <- ", parameter,
        "_xRE_COEFx[i,1] / ", parameter, "_xRE_STDx[1]\n",
        " }\n"
      ))
    }else if(mean_centered){
      # independent group effects around their locations (emitted later)
    }else if(isTRUE(sampled_random_effect) &&
             identical(parameterization$resolved, "centered")){
      random_syntax <- c(random_syntax, .bt_JAGS_centered_independent_random(
        parameter = parameter,
        K = n_par,
        n_groups = n_id,
        sd_name = paste0(parameter, "_xRE_STDx")
      ))
    }else if(isTRUE(sampled_random_effect) && isTRUE(row_indexed_external_sd)){
      # Separate group nodes keep local updates from reevaluating other groups.
      random_syntax <- c(random_syntax, paste0(
        " for(i in 1:",n_par,"){\n",
        "   for(g in 1:",n_id,"){\n",
        "     ",paste0(parameter, "_xRE_UNIT_COEFx"),"[g,i] = ",paste0(parameter, "_xRE_Zx"),"[g,i]\n",
        "   }\n",
        " }\n"
      ))
    }else if(isTRUE(sampled_random_effect)){
      random_syntax <- c(random_syntax, paste0(
        " for(i in 1:",n_par,"){\n",
        "   for(g in 1:",n_id,"){\n",
        "     ",paste0(parameter, "_xRE_COEFx"),"[g,i] = ",paste0(parameter, "_xRE_Zx"),"[g,i] * ",paste0(parameter, "_xRE_STDx"),"[i]\n",
        "   }\n",
        " }\n"
      ))
    }
  }else if(random_structure == "us"){
    lkj_prior <- .bt_random_block_lkj_prior(block_prior)
    lkj_arguments <- list(
      name = paste0(parameter, "_xRE_CORx"),
      K = n_par,
      eta = lkj_prior$eta,
      include_correlation = isTRUE(monitor_policy$correlation) && isTRUE(lkj_prior$include_correlation),
      include_primitives = isTRUE(monitor_policy$lkj_primitives) || isTRUE(lkj_prior$include_primitives)
    )
    do.call(.bt_check_lkj_cholesky_module_inputs, lkj_arguments)
    lkj_module <- do.call(
      .bt_JAGS_lkj_corr_cholesky_module,
      c(lkj_arguments, list(unit_columns = lkj_unit_columns))
    )
    random_syntax <- c(random_syntax, lkj_module$syntax)
    add_parameters <- c(add_parameters, lkj_module$monitor, lkj_module$primitive_names)
    jags_modules <- c(jags_modules, lkj_module$jags_module)
    required_packages <- c(required_packages, lkj_module$required_packages)
    correlation_metadata <- list(
      type = "lkj",
      eta = lkj_prior$eta,
      unit_columns = lkj_unit_columns,
      primitive_names = lkj_module$primitive_names,
      cpc_names = lkj_module$cpc_names,
      primitive_bounds = lkj_module$primitive_bounds,
      cholesky_name = lkj_module$cholesky_name,
      correlation_name = lkj_module$correlation_name
    )
    if(mean_centered){
      # sequential conditionals through the LKJ factor (emitted later)
      mean_centering$cholesky_name <- lkj_module$cholesky_name
    }else if(isTRUE(sampled_random_effect) &&
       identical(parameterization$resolved, "centered")){
      correlation_expression <- function(row, column){
        terms <- paste0(
          lkj_module$cholesky_name, "[", row, ",", seq_len(n_par), "] * ",
          lkj_module$cholesky_name, "[", column, ",", seq_len(n_par), "]"
        )
        paste(terms, collapse = " + ")
      }
      random_syntax <- c(random_syntax, .bt_JAGS_centered_correlated_random(
        parameter = parameter,
        K = n_par,
        n_groups = n_id,
        sd_name = paste0(parameter, "_xRE_STDx"),
        correlation_expression = correlation_expression,
        cholesky_name = lkj_module$cholesky_name
      ))
    }else if(isTRUE(sampled_random_effect) && isTRUE(row_indexed_external_sd)){
      random_syntax <- c(random_syntax, paste0(
        " for(g in 1:",n_id,"){\n",
        "   for(i in 1:",n_par,"){\n",
        "     ",paste0(parameter, "_xRE_UNIT_COEFx"),"[g,i] = inprod(", lkj_module$cholesky_name, "[i,1:", n_par, "], ", paste0(parameter, "_xRE_Zx"), "[g,1:", n_par, "])\n",
        "   }\n",
        " }\n"
      ))
    }else if(isTRUE(sampled_random_effect)){
      random_syntax <- c(random_syntax, paste0(
        " for(g in 1:",n_id,"){\n",
        "   for(i in 1:",n_par,"){\n",
        "     ",paste0(parameter, "_xRE_COEFx"),"[g,i] = ",paste0(parameter, "_xRE_STDx"),"[i] * inprod(", lkj_module$cholesky_name, "[i,1:", n_par, "], ", paste0(parameter, "_xRE_Zx"), "[g,1:", n_par, "])\n",
        "   }\n",
        " }\n"
      ))
    }
  }else if(random_structure %in% c("cs", "hcs", "ar1", "car", "har")){
    centered_structure <- identical(parameterization$resolved, "centered")
    centered_dense_structure <- isTRUE(centered_structure) &&
      !identical(random_structure, "car")
    corr_module <- if(isTRUE(centered_dense_structure)){
      .bt_JAGS_structured_corr_cholesky(
        node_prefix = parameter,
        prior_prefix = parameter_suffix,
        K = n_par,
        structure = random_structure,
        block_prior = block_prior,
        include_correlation = TRUE
      )
    }else{
      .bt_JAGS_structured_corr_direct(
        node_prefix = parameter,
        prior_prefix = parameter_suffix,
        K = n_par,
        structure = random_structure,
        block_prior = block_prior,
        include_correlation = FALSE,
        distance_matrix = NULL
      )
    }
    centered_sd_prior <- if(
      isTRUE(centered_structure) &&
      length(sd_spec$prior_list) == 1L
    ){
      sd_spec$prior_list[[1L]]
    }else{
      NULL
    }
    if(identical(random_structure, "car") && n_par == 1L &&
       isTRUE(centered_structure)){
      .bt_random_effect_validate_car_centered_initial_precision(
        sd_prior = centered_sd_prior,
        block_name = random_term$block_name
      )
    }
    if(identical(random_structure, "car") && n_par > 1L){
      car_coordinate_sets <- if(isTRUE(group_local)){
        latent_layout$group_coordinates
      }else{
        list(car_metadata$time_values)
      }
      .bt_random_effect_validate_car_jags_innovation_support(
        coordinate_sets = car_coordinate_sets,
        rho_prior = corr_module$prior_list[[1L]],
        rho_scale = corr_module$bridge$rho_scale,
        bounds = corr_module$bridge$bounds,
        block_name = random_term$block_name,
        centered = isTRUE(centered_structure),
        sd_prior = centered_sd_prior
      )
    }
    random_syntax <- c(random_syntax, corr_module$syntax)
    for(corr_prior_name in names(corr_module$prior_list)){
      corr_module$prior_list[[corr_prior_name]] <- .bt_random_effect_set_prior_metadata(
        corr_module$prior_list[[corr_prior_name]],
        block = random_term$block_name,
        grouping = grouping_factor,
        type = "correlation",
        structure = random_structure,
        name = .bt_random_effect_public_name(random_term)
      )
    }
    new_prior_list <- c(new_prior_list, corr_module$prior_list)
    correlation_monitors <- corr_module$monitor
    if(isTRUE(centered_structure)){
      correlation_monitors <- if(
        !is.null(corr_module$rho_name) &&
        corr_module$rho_name %in% corr_module$monitor
      ){
        corr_module$rho_name
      }else{
        character()
      }
    }
    add_parameters <- c(add_parameters, correlation_monitors)
    correlation_metadata <- corr_module$bridge
    if(identical(random_structure, "car") && n_par > 1L){
      correlation_metadata$time_variable <- car_metadata$time_variable
      correlation_metadata$time_values <- car_metadata$time_values
    }
    if(mean_centered){
      # sequential conditionals in the arithmetic of the direct transform
      # (emitted later)
      mean_centering$structured <- list(structure = random_structure, rho_name = corr_module$rho_name)
    }else if(isTRUE(sampled_random_effect) && isTRUE(group_local)){
      random_syntax <- c(random_syntax, .bt_JAGS_structured_local_transform(
        parameter = parameter,
        layout = latent_layout,
        rho_name = corr_module$rho_name,
        sd_name = paste0(parameter, "_xRE_STDx"),
        row_indexed_external_sd = row_indexed_external_sd
      ))
    }else if(isTRUE(sampled_random_effect) && isTRUE(centered_structure) &&
             identical(random_structure, "car")){
      random_syntax <- c(random_syntax, .bt_JAGS_centered_car_random(
        parameter = parameter,
        K = n_par,
        n_groups = n_id,
        sd_name = paste0(parameter, "_xRE_STDx"),
        rho_name = corr_module$rho_name,
        car_time_values = car_metadata$time_values
      ))
    }else if(isTRUE(sampled_random_effect) && isTRUE(centered_structure)){
      correlation_expression <- function(row, column){
        paste0(corr_module$correlation_name, "[", row, ",", column, "]")
      }
      random_syntax <- c(random_syntax, .bt_JAGS_centered_correlated_random(
        parameter = parameter,
        K = n_par,
        n_groups = n_id,
        sd_name = paste0(parameter, "_xRE_STDx"),
        correlation_expression = correlation_expression,
        cholesky_name = corr_module$cholesky_name
      ))
    }else if(isTRUE(sampled_random_effect) && isTRUE(row_indexed_external_sd)){
      random_syntax <- c(random_syntax, paste0(
        .bt_JAGS_structured_dense_transform(
          parameter = parameter,
          structure = random_structure,
          K = n_par,
          n_groups = n_id,
          rho_name = corr_module$rho_name,
          sd_name = paste0(parameter, "_xRE_STDx"),
          row_indexed_external_sd = TRUE,
          car_time_values = if(identical(random_structure, "car")){
            car_metadata$time_values
          }else{
            NULL
          }
        )
      ))
    }else if(isTRUE(sampled_random_effect)){
      random_syntax <- c(random_syntax, .bt_JAGS_structured_dense_transform(
        parameter = parameter,
        structure = random_structure,
        K = n_par,
        n_groups = n_id,
        rho_name = corr_module$rho_name,
        sd_name = paste0(parameter, "_xRE_STDx"),
        row_indexed_external_sd = FALSE,
        car_time_values = if(identical(random_structure, "car")){
          car_metadata$time_values
        }else{
          NULL
        }
      ))
    }
  }

  # step 4 (the fitted predictor reads a mean-centered block's group locations)
  if(mean_centered){
    mean_centering$predictor_term <- .bt_random_effect_mean_predictor_term(
      stem = parameter, model_matrix = model_matrix,
      indicator_layout = !is.null(structured_layout)
    )
  }else if(isTRUE(sampled_random_effect) && !is.null(structured_layout) &&
     !isTRUE(row_indexed_external_sd)){
    random_syntax <- c(random_syntax, paste0(
      " for(i in 1:", nrow(model_matrix), "){\n",
      "   ", parameter, "[i] = ", parameter, "_xRE_COEFx[",
      parameter, "_xRE_MAPx[i],", parameter, "_xRE_COLx[i]]\n",
      " }\n"
    ))
  }else if(isTRUE(sampled_random_effect) && isTRUE(row_indexed_external_sd)){
    if(isTRUE(sd_binding$true_allocation)){
      allocation_target <- .bt_random_effect_allocation_target_metadata(
        sd_binding$allocations[[1L]],
        context = paste0(
          "Random-effect SD binding metadata for block '",
          random_term$block_name,
          "'"
        )
      )
      if(length(sd_binding$factors_by_column) > 0L &&
         !identical(allocation_target, "sd_component")){
        stop(
          "Random-effect SD binding metadata for block '",
          random_term$block_name,
          "' with row-indexed column factor chains require 'allocation$target' to be 'sd_component'.",
          call. = FALSE
        )
      }
    }
    if(isTRUE(sd_binding$true_allocation) &&
       length(sd_binding$allocations) > 0L &&
       identical(sd_binding$allocations[[1L]]$target, "sd_component")){
      .bt_check_random_sd_component_binding(
        binding = sd_binding,
        n_columns = n_par,
        context = paste0(
          "Random-effect SD binding metadata for block '",
          random_term$block_name,
          "'"
        )
      )
    }
    source_expression <- .bt_random_sd_binding_shared_source_expression(
      sd_binding,
      row_index = "i"
    )
    unit_expression <- if(!is.null(structured_layout)){
      paste0(
        parameter, "_xRE_UNIT_COEFx[", parameter, "_xRE_MAPx[i],",
        parameter, "_xRE_COLx[i]]"
      )
    }else{
      NULL
    }
    if(identical(sd_binding$application, "column")){
      if(length(sd_binding$factors_by_column) == 0L){
        stop(
          "Random-effect SD binding metadata for block '",
          random_term$block_name,
          "' are missing canonical 'binding$factors_by_column'.",
          call. = FALSE
        )
      }
      if(length(sd_binding$factors_by_column) != n_par){
        stop(
          "Random-effect SD binding metadata for block '",
          random_term$block_name,
          "' do not match the number of random-effect columns.",
          call. = FALSE
        )
      }
      if(!is.null(structured_layout)){
        column_scale_name <- paste0(parameter, "_xRE_ROW_COL_SCALEx")
        for(column in seq_len(n_par)){
          factor_expression <- .bt_dnode_allocation_factors_expression(
            sd_binding$factors_by_column[[column]]
          )
          random_syntax <- c(random_syntax, paste0(
            column_scale_name, "[", column, "] <- ", factor_expression, "\n"
          ))
        }
        row_contribution <- paste0(
          source_expression, " * ", column_scale_name, "[",
          parameter, "_xRE_COLx[i]] * ", unit_expression
        )
      }else{
        column_terms <- vapply(seq_len(n_par), function(column){
          factor_expression <- .bt_dnode_allocation_factors_expression(
            sd_binding$factors_by_column[[column]]
          )
          paste(
            c(
              if(!identical(factor_expression, "1")) factor_expression,
              paste0(parameter, "_xRE_UNIT_COEFx[", parameter,
                     "_xRE_MAPx[i],", column, "]"),
              paste0(parameter, "_xRE_DATAx[i,", column, "]")
            ),
            collapse = " * "
          )
        }, character(1))
        row_contribution <- paste0(
          source_expression, " * (", paste(column_terms, collapse = " + "), ")"
        )
      }
    }else{
      factor_expression <- .bt_dnode_allocation_factors_expression(sd_binding$factors)
      unit_contribution <- if(!is.null(structured_layout)){
        unit_expression
      }else{
        paste0(
          "inprod(",
          parameter, "_xRE_UNIT_COEFx[", parameter,
          "_xRE_MAPx[i], 1:", n_par, "], ",
          parameter, "_xRE_DATAx[i,1:", n_par, "]",
          ")"
        )
      }
      row_contribution <- paste0(
        source_expression, " * ", factor_expression, " * ", unit_contribution
      )
    }
    random_syntax <- c(random_syntax, paste0(
      " for(i in 1:",nrow(model_matrix),"){\n",
      "   ",parameter,"[i] = ", row_contribution, "\n",
      " }\n"
    ))
  }else if(isTRUE(sampled_random_effect)){
    random_syntax <- c(random_syntax, paste0(
      " for(i in 1:",nrow(model_matrix),"){\n",
      "   ",parameter,"[i] = inprod(", paste0(parameter, "_xRE_COEFx[", paste0(parameter, "_xRE_MAPx[i]"),", 1:",n_par,"]"), ", ", paste0(parameter, "_xRE_DATAx[i,1:", n_par,"]"),")\n",
      " }\n"
    ))
  }

  # create the JAGS data list
  if(isTRUE(sampled_random_effect) && !is.null(structured_layout)){
    JAGS_data[[paste0(parameter, "_xRE_MAPx")]] <- grouping_mapping
    JAGS_data[[paste0(parameter, "_xRE_COLx")]] <- structured_layout$row_column
  }else if(mean_centered && !grepl("_xRE_DATAx", mean_centering$predictor_term, fixed = TRUE)){
    JAGS_data[[paste0(parameter, "_xRE_MAPx")]]  <- grouping_mapping
  }else if(isTRUE(sampled_random_effect)){
    JAGS_data[[paste0(parameter, "_xRE_DATAx")]] <- model_matrix
    JAGS_data[[paste0(parameter, "_xRE_MAPx")]]  <- grouping_mapping
  }

  if(isTRUE(sampled_random_effect) && isTRUE(monitor_policy$latent)){
    add_parameters <- c(add_parameters, paste0(parameter, "_xRE_Zx"))
  }
  if(isTRUE(sampled_random_effect) &&
     isTRUE(monitor_policy$coefficients) && !isTRUE(row_indexed_external_sd)){
    add_parameters <- c(add_parameters, paste0(parameter, "_xRE_COEFx"))
  }

  random_term$model_matrix    <- model_matrix
  # the codes of the block's terms (1 = by the block contrast, 2 = by level
  # indicators); a structured block owns its index and has none
  if(!isTRUE(structure_owned_basis)){
    random_term["factor_codes"] <- list(block_codes)
  }
  random_term$raw_column_names <- raw_column_names
  random_term$column_names     <- column_names
  random_term$contrasts        <- attr(model_matrix, "contrasts")
  random_term$contrast_matrices <- random_contrast_matrices
  random_term$contrast_owner   <- if(isTRUE(structure_owned_basis)){
    "structure"
  }else{
    "random_block"
  }
  random_term$xlevels          <- random_xlevels
  random_term$assign           <- attr(model_matrix, "assign")
  random_term$model_terms      <- model_terms
  random_term$model_terms_type <- model_terms_type
  random_term$group_levels     <- grouping_factor_levels
  random_term$group_observed_levels <- grouping_metadata$observed_levels
  random_term$group_map        <- grouping_mapping
  random_term$group_components <- grouping_metadata$components
  random_term$group_component_levels <- grouping_metadata$component_levels
  random_term$group_component_identity_keys <- grouping_metadata$component_identity_keys
  random_term$group_component_display_values <- grouping_metadata$component_display_values
  random_term$group_tuples     <- grouping_metadata$tuples
  random_term$group_labels     <- grouping_metadata$labels
  random_term$group_tuple_keys <- grouping_metadata$tuple_keys
  random_term$group_tuple_index <- grouping_metadata$tuple_index
  random_term$n_groups         <- n_id
  random_term$n_columns        <- n_par
  random_term$prior_terms      <- original_prior_names
  random_term$parameter_stem   <- parameter
  random_term$sd_parameter_names <- sd_parameter_names
  # the 'multiply_by' multiplier of each column's SD (NULL entries without
  # one): its effective SD '<stem>_xRE_STDx[j]' is the multiplier times the SD
  # parameter. The record marks a design that applies them; a design rebuilt
  # without them (saved by BayesTools 0.5.0) has none
  # (.bt_formula_design_random_sd_multipliers()).
  if(apply_multipliers){
    random_term["sd_multiply_by"] <- list(sd_spec$sd_multiply_by)
  }
  # the SD leaves of a block with multipliers carry them into the formula
  # scale, whose original-scale SDs need them (.random_sd_multiplier_rows_certified())
  if(.bt_random_effect_has_sd_multipliers(random_term)){
    sd_leaves$sd_multiply_by <- sd_spec$sd_multiply_by
  }
  random_term$sd_leaves          <- sd_leaves
  random_jags_data_names <- names(JAGS_data)
  if(is.null(random_jags_data_names)){
    random_jags_data_names <- character()
  }
  random_term["jags_data_names"] <- list(random_jags_data_names)
  random_term$structure        <- random_structure
  random_term$formula_structure <- formula_structure
  random_term$homogeneous_sd   <- homogeneous_sd
  random_term$interface        <- "prior_random"
  random_term$sd_binding       <- sd_binding
  random_term$correlation      <- correlation_metadata
  random_term$group_covariance <- group_covariance
  random_term$car              <- car_metadata
  random_term$new_levels       <- block_prior$new_levels
  random_term$monitor          <- monitor_policy
  random_term$compile_mode     <- compile_mode
  random_term$parameterization_requested <- parameterization$requested
  random_term$parameterization_resolved  <- parameterization$resolved
  random_term$parameterization_reason    <- parameterization$reason
  random_term$parameterization_policy    <- parameterization$policy
  random_term$parameterization_origin    <- parameterization$origin
  random_term$mean_translation           <- NULL
  random_term$latent_layout <- latent_layout
  attr(random_term, "random_block") <- random_term$block_name
  attr(random_term, "compile_mode") <- compile_mode

  # The block's term of the linear predictor is emitted by the registered
  # 'linear_predictor' node from the compiled term.
  return(list(
    random_syntax  = random_syntax,
    data           = JAGS_data,
    prior_list     = new_prior_list,
    random_scale_terms = random_scale_terms,
    add_parameters = unique(add_parameters),
    jags_modules   = unique(jags_modules),
    required_packages = unique(required_packages),
    random_effect  = random_term,
    mean_centering = mean_centering,
    structured_default = isTRUE(parameterization$structured_default),
    formula        = formula,
    notice_cases   = notice_cases
  ))
}
