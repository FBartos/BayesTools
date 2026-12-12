# Formula linear-predictor deterministic node family.


# Formula linear predictors ("linear_predictor") ------------------------------
#
# JAGS_formula() defines each formula parameter 'p' as
#   for(i in 1:N_p){ p[i] = <term> + <term> + ... }
# with, in this order,
#   the intercept    p_intercept, or log(p_intercept) for log(intercept)
#                    formulas,
#   continuous terms [m *] p_<term> * p_data_<term>[i],
#   factor terms     [m *] inprod(p_<term>, p_data_<term>[i,]),
#   expression() terms,
#   sampled random-effect blocks  p__xREx__<block>[i] (or the group locations
#                    'p__xREx__<block>_xRE_MEANx[...]' read through the block
#                    design for a mean-centered block, which absorbs fixed terms
#                    and a linked parent block; see JAGS-formula-random-mean.R),
# where m is the term prior's 'multiply_by' (a number, a node reference, or an
# expression in parentheses; the intercept prior cannot carry one, see
# .bt_validate_formula_term_priors()).
# JAGS_formula() writes this syntax from the node of the fitted design
# (.bt_dnode_linear_predictor()), and the data columns under the node's data
# names. The fixed terms are evaluated from one term specification per
# intercept or model term. For many draws the fixed predictor is one design
# product, with the multipliers applied to the coefficients before summing.

# JAGS data name of a model term's design columns.
.bt_dnode_linear_predictor_data_name <- function(parameter, model_term){

  paste0(parameter, "_data_", model_term)
}

.bt_dnode_linear_predictor_term <- function(parameter, model_term, type,
                                            columns, prior,
                                            log = FALSE){

  if(!is.null(attr(prior, "basis_dim", exact = TRUE))) type <- "basis"
  list(
    parameter = parameter,
    model_term = model_term,
    type = type,
    name = paste0(parameter, "_", model_term),
    data_name = .bt_dnode_linear_predictor_data_name(parameter, model_term),
    columns = columns,
    prior = prior,
    multiply_by = if(!identical(type, "intercept")) attr(prior, "multiply_by", exact = TRUE),
    log = isTRUE(log)
  )
}

# Coordinate names of a fixed term's coefficients.
.bt_dnode_linear_predictor_coefficient_names <- function(term){

  if(identical(term$type, "basis")){
    return(paste0(term$name, "[", seq_along(term$columns), "]"))
  }
  if(identical(term$type, "factor") && .get_prior_factor_levels(term$prior) > 1L){
    return(paste0(term$name, "[", seq_len(.get_prior_factor_levels(term$prior)), "]"))
  }

  term$name
}

# The multiplier of a fixed term as a JAGS factor: a node reference as it is, a
# number as a JAGS constant (.JAGS_prior_number(): with a decimal point
# whatever options(OutDec), and digits that read back as the declared double),
# and an expression in parentheses, so that it multiplies the term as a whole
# ('(sigma + 1) * mu_x * mu_data_x[i]'; .bt_formula_multiplier_is_expression()).
.bt_dnode_linear_predictor_multiplier_syntax <- function(term){

  if(is.null(term$multiply_by)){
    return(NULL)
  }
  if(.bt_formula_multiplier_is_expression(term$multiply_by)){
    return(paste0("(", term$multiply_by, ") * "))
  }

  paste0(.JAGS_prior_number(term$multiply_by), " * ")
}

# JAGS syntax of one fixed term.
.bt_dnode_linear_predictor_term_syntax <- function(term){

  if(identical(term$type, "intercept")){
    return(if(isTRUE(term$log)) paste0("log(", term$name, ")") else term$name)
  }
  multiplier <- .bt_dnode_linear_predictor_multiplier_syntax(term)
  if(identical(term$type, "continuous")){
    return(paste0(multiplier, term$name, " * ", term$data_name, "[i]"))
  }

  paste0(multiplier, "inprod(", term$name, ", ", term$data_name, "[i,])")
}

# The effective coefficient of each design column of a fixed term: the value
# its column is multiplied by in the linear predictor.
.bt_dnode_linear_predictor_term_column_expressions <- function(term){

  if(identical(term$type, "intercept")){
    return(.bt_dnode_linear_predictor_term_syntax(term))
  }
  multiplier <- .bt_dnode_linear_predictor_multiplier_syntax(term)
  paste0(multiplier, .bt_dnode_linear_predictor_coefficient_names(term))
}

# JAGS syntax of the linear predictor of formula parameter 'parameter' from its
# ordered term syntax.
.bt_dnode_linear_predictor_syntax <- function(parameter, terms_syntax){

  paste0(
    "for(i in 1:N_", parameter, "){\n",
    "  ", parameter, "[i] = ", paste0(terms_syntax, collapse = " + "), "\n",
    "}\n"
  )
}

# The fixed terms of a formula parameter in model order from a fitted design
# and the formula prior list.
.bt_dnode_linear_predictor_design_terms <- function(design, prior_list,
                                                    log_intercept = design$log_intercept,
                                                    require_priors = TRUE){

  parameter <- design$parameter
  terms <- list()
  intercept_name <- paste0(parameter, "_intercept")
  if(0L %in% design$assign && (require_priors || intercept_name %in% names(prior_list))){
    prior <- prior_list[[intercept_name]]
    if(is.null(prior)){
      stop(
        "Stored formula design for parameter '", parameter,
        "' is missing the prior of its intercept.",
        call. = FALSE
      )
    }
    terms[[1L]] <- .bt_dnode_linear_predictor_term(
      parameter = parameter,
      model_term = "intercept",
      type = "intercept",
      columns = which(design$assign == 0L),
      prior = prior,
      log = isTRUE(log_intercept)
    )
  }
  for(i in seq_along(design$model_terms)){
    model_term <- design$model_terms[[i]]
    if(identical(model_term, "intercept")){
      next
    }
    prior <- prior_list[[paste0(parameter, "_", model_term)]]
    if(is.null(prior) && !require_priors){
      next
    }
    if(is.null(prior)){
      stop(
        "Stored formula design for parameter '", parameter,
        "' is missing the prior of model term '", model_term, "'.",
        call. = FALSE
      )
    }
    terms[[length(terms) + 1L]] <- .bt_dnode_linear_predictor_term(
      parameter = parameter,
      model_term = model_term,
      type = if(identical(design$model_terms_type[[i]], "factor")) "factor" else "continuous",
      columns = .bt_JAGS_formula_design_term_columns(design, model_term),
      prior = prior
    )
  }

  terms
}

# Whether a formula design defines its linear predictor node: a fitted design
# that carries the priors of its intercept and all its model terms.
.bt_dnode_linear_predictor_is_defined <- function(design){

  if(!.bt_JAGS_formula_design_can_reconstruct(design) || !is.list(design$prior_list)){
    return(FALSE)
  }
  model_terms <- setdiff(design$model_terms, "intercept")
  term_names <- character()
  if(length(model_terms) > 0L){
    term_names <- paste0(design$parameter, "_", model_terms)
  }
  if(0L %in% design$assign){
    term_names <- c(term_names, paste0(design$parameter, "_intercept"))
  }

  all(term_names %in% names(design$prior_list))
}

# The linear predictor node of a fitted formula design. Its coordinates are the
# rows of the fitted data; its dependencies are the fixed coefficients, the
# coefficient multipliers, the parameters of expression terms, and for every
# sampled random-effect block the standardized latent effects and the SD and
# correlation monitors the block contribution is reconstructed from.
.bt_dnode_linear_predictor <- function(design){

  parameter <- design$parameter
  n_rows <- nrow(design$model_matrix)
  terms <- .bt_dnode_linear_predictor_design_terms(design, design$prior_list)
  random_terms <- .bt_formula_design_sampled_random_effects(design)
  # Mean-centered blocks absorb fixed terms into their group locations, and a
  # linked parent block's term into its child's (see JAGS-formula-random-mean.R).
  absorbed <- unlist(lapply(random_terms, function(random_term){
    random_term$mean_translation$absorbed_terms
  }), use.names = FALSE)

  terms_syntax <- vapply(terms, .bt_dnode_linear_predictor_term_syntax, character(1))
  terms_syntax <- terms_syntax[!vapply(terms, `[[`, character(1), "model_term") %in% absorbed]
  expressions <- design$transformed_terms
  random_syntax <- lapply(random_terms, function(random_term){
    translation <- random_term$mean_translation
    if(is.null(translation)){
      return(paste0(random_term$parameter_stem, "[i]"))
    }
    # a linked parent's locations enter through its child; the rounding
    # residual of its map stays
    c(if(is.null(translation$child)) translation$predictor_term, translation$residual_term)
  })
  terms_syntax <- c(
    terms_syntax,
    vapply(expressions, .clean_from_expression, character(1), USE.NAMES = FALSE),
    unlist(random_syntax, use.names = FALSE)
  )

  coefficient_dependencies <- unlist(lapply(terms, function(term){
    if(!is.null(.bt_formula_numeric_point(term$prior))){
      return(character())
    }
    .bt_dnode_linear_predictor_coefficient_names(term)
  }), use.names = FALSE)
  random_dependencies <- unlist(lapply(
    random_terms,
    .bt_dnode_linear_predictor_random_dependencies,
    n_rows = n_rows
  ), use.names = FALSE)

  .bt_deterministic_node(
    family = "linear_predictor",
    node = parameter,
    coordinates = paste0(parameter, "[", seq_len(n_rows), "]"),
    dependencies = c(
      coefficient_dependencies,
      .bt_formula_predictor_multiplier_dependencies(design),
      unlist(lapply(design$expression_specs, `[[`, "parameter_dependencies"), use.names = FALSE),
      random_dependencies
    ),
    parameter = parameter,
    spec = list(
      terms_syntax = terms_syntax,
      sampled_blocks = vapply(random_terms, function(random_term) random_term$block_name, character(1)),
      has_random = .bt_formula_design_has_any_random_effects(design)
    )
  )
}

# The coordinates a sampled block's contribution is reconstructed from by the
# evaluator (JAGS_evaluate_formula()), also for a mean-centered block, whose
# JAGS syntax reads the group locations: the evaluator adds the latent
# deviations to the fixed intercept.
.bt_dnode_linear_predictor_random_dependencies <- function(random_term, n_rows){

  latent <- as.vector(.bt_random_effect_latent_names(
    random_term = random_term,
    n_groups = random_term$n_groups,
    n_columns = random_term$n_columns
  ))
  sd_names <- unique(random_term$sd_parameter_names)
  correlation <- random_term$correlation
  correlation_names <- if(!is.list(correlation) || random_term$n_columns < 2L){
    character()
  }else if(identical(correlation$type, "rho")){
    correlation$rho_name
  }else if(identical(correlation$type, "lkj")){
    as.vector(.bt_random_effect_cholesky_names(random_term, random_term$n_columns))
  }else{
    character()
  }

  c(
    latent,
    sd_names[!is.na(sd_names)],
    .bt_random_effect_sd_multiplier_parameters(random_term),
    correlation_names,
    .bt_dnode_linear_predictor_row_source_dependencies(random_term, n_rows)
  )
}

# A block with a row-indexed external SD source ('random_sd_source(...,
# shape = "row")') has no SD node: the evaluator scales each fitted row by
# the source row and by the allocation factors of the block's SD binding
# (their Dirichlet weights and inclusion gates). The source row is read from
# the posterior coordinates 'source[1..N]', or computed by the source's
# 'values' function from the inputs it declares (parameter_source(inputs = )).
.bt_dnode_linear_predictor_row_source_dependencies <- function(random_term, n_rows){

  binding <- random_term$sd_binding
  if(!.bt_random_sd_binding_has_row_external_source(binding)){
    return(character())
  }
  source <- .bt_random_effect_row_indexed_source(random_term)
  source_names <- if(.bt_parameter_source_has_values(source$source)){
    as.character(.bt_parameter_source_inputs(source))
  }else{
    .bt_parameter_source_row_names(source$source, n_rows)
  }
  factors <- if(length(binding$factors_by_column) > 0L){
    unlist(binding$factors_by_column, recursive = FALSE)
  }else{
    .bt_random_effect_allocation_factors_metadata(binding)
  }

  c(source_names, .bt_dnode_allocation_factor_dependencies(factors))
}

.bt_dnode_linear_predictor_emit <- function(node){

  .bt_dnode_linear_predictor_syntax(node$node, node$spec$terms_syntax)
}

# The linear predictor on the fitted rows: the formula evaluator of
# JAGS_evaluate_formula() on the draws, with the random-effect contributions of
# the sampled blocks (marginalized blocks are not part of the node). It needs
# the fit, which only JAGS_evaluate_deterministic() supplies.
.bt_dnode_linear_predictor_evaluate <- function(node, lookup){

  if(is.null(lookup$fit)){
    return(NULL)
  }
  design <- JAGS_formula_design(lookup$fit)[[node$node]]
  constants <- .bt_formula_state_constants(design$formula_scale)
  for(name in node$dependencies){
    prior <- lookup$prior_list[[sub("\\[[0-9]+\\]$", "", name)]]
    if(name %in% names(constants) ||
       (is.prior.point(prior) && is.expression(prior$parameters[["location"]]))) next
    if(is.null(.bt_deterministic_lookup_value(lookup, name))){
      return(NULL)
    }
  }
  spec <- node$spec
  sampled <- length(spec$sampled_blocks) > 0L
  values <- .bt_JAGS_evaluate_formula(
    fit = lookup$fit,
    parameter = node$node,
    formula_target = if(sampled) "conditional" else if(isTRUE(spec$has_random)) "fixed",
    blocks = if(sampled) spec$sampled_blocks,
    posterior = lookup$draws
  )
  if(is.null(values)) return(NULL)

  t(unname(values))
}

# The fixed part of a linear predictor: a rows x draws matrix. 'values_of(term)'
# returns the term's coefficient draws (draws x coefficients) and
# 'multiplier_of(term)' the multiplier draws of a model term (a vector, or NULL
# without one); the intercept has no multiplier. 'data_of(term)' returns the
# term's design columns (rows x coefficients), by default its columns of
# 'model_matrix'.
.bt_dnode_linear_predictor_fixed <- function(terms, model_matrix, n_draws,
                                             values_of, multiplier_of,
                                             data_of = NULL){

  # For prediction, collect the effective coefficients in fitted column
  # order. Only the product itself needs a rows x draws matrix. Keep the
  # term-wise calculation for a single draw (the bridge arithmetic) and
  # for marginal posteriors that rebuild a different design per term.
  if(is.null(data_of) && n_draws > 1L){
    coefficients <- matrix(0, nrow = ncol(model_matrix), ncol = n_draws)
    for(term in terms){
      values <- values_of(term)
      if(ncol(values) != length(term$columns)){
        .bt_stop_refit_required("The coefficient draws of '", term$name,
          "' do not match its fitted design. Refit the model.")
      }
      if(identical(term$type, "intercept")){
        if(isTRUE(term$log)) values <- log(values)
        # An intercept-only prediction has no row names.
        if(length(terms) == 1L) model_matrix <- unname(model_matrix)
      }else{
        multiplier <- multiplier_of(term)
        if(!is.null(multiplier)) values <- values * multiplier
      }
      coefficients[term$columns, ] <- t(values)
    }
    return(model_matrix %*% coefficients)
  }

  if(is.null(data_of)){
    data_of <- function(term) model_matrix[, term$columns, drop = FALSE]
  }
  n_rows <- nrow(model_matrix)
  output <- matrix(0, nrow = n_rows, ncol = n_draws)
  for(term in terms){
    values <- values_of(term)
    if(identical(term$type, "intercept")){
      value <- values[, 1L]
      if(isTRUE(term$log)){
        value <- log(value)
      }
      # One value per draw in every row (also for zero rows, where byrow
      # filling would warn about non-empty data for a zero-extent matrix).
      contribution <- matrix(rep(value, each = n_rows), nrow = n_rows, ncol = n_draws)
    }else if(identical(term$type, "continuous")){
      # (multiplier * coefficient) * data, one exact product per cell.
      multiplier <- multiplier_of(term)
      coefficient <- values[, 1L]
      if(!is.null(multiplier)){
        coefficient <- multiplier * coefficient
      }
      contribution <- data_of(term) %*% matrix(coefficient, nrow = 1L)
    }else{
      multiplier <- multiplier_of(term)
      contribution <- data_of(term) %*% t(values)
      if(!is.null(multiplier)){
        contribution <- contribution * rep(multiplier, each = n_rows)
      }
    }
    output <- output + contribution
  }

  output
}

# The fixed part and expression terms of a fitted linear predictor for one
# draw of bridge sampling or the marginal-likelihood parameters, compiled once
# per design.
.bt_dnode_linear_predictor_fixed_plan <- function(design, formula_prior_list,
                                                  log_intercept = FALSE,
                                                  context = "Bridge reconstruction"){

  force(design)
  parameter <- design$parameter
  context <- paste0(context, " for parameter '", parameter, "'")

  # Every prior of the formula prior list must be a term of the design; the
  # fixed part consists of the terms that have a prior.
  intercept_name <- paste0(parameter, "_intercept")
  if(intercept_name %in% names(formula_prior_list)){
    .bt_validate_formula_reconstruction_prior(
      formula_prior_list[[intercept_name]],
      intercept_name
    )
  }
  # Budget entries and the common g scale are not formula terms.
  formula_prior_list <- formula_prior_list[!vapply(formula_prior_list, function(prior){
    .bt_R2_is_budget_prior(prior) || .bt_R2_is_split_prior(prior) ||
      !is.null(attr(prior, "g_owner", exact = TRUE))
  }, logical(1))]
  for(name in setdiff(names(formula_prior_list), intercept_name)){
    .bt_JAGS_formula_design_term_columns(
      design,
      sub(paste0("^", JAGS_regex_escape(parameter), "_"), "", name)
    )
    .bt_validate_formula_reconstruction_prior(formula_prior_list[[name]], name)
  }
  terms <- .bt_dnode_linear_predictor_design_terms(
    design = design,
    prior_list = formula_prior_list,
    log_intercept = isTRUE(log_intercept) || isTRUE(design$log_intercept),
    require_priors = FALSE
  )
  value_evaluators <- lapply(terms, function(term){
    names <- .bt_dnode_linear_predictor_coefficient_names(term)
    if(is.prior.point(term$prior)){
      return(function(samples, parameters = NULL){
        as.vector(.bt_formula_point_values(term$name, term$prior, design,
          samples, parameters, n_values = length(term$columns)))
      })
    }
    evaluator <- .bt_JAGS_bridge_compile_parameter_values(term$prior, names)
    if(is.prior.ordered(term$prior)) return(function(samples, parameters = NULL) evaluator(samples))
    coefficient_name <- term$name
    distribution <- term$prior$distribution
    function(samples, parameters = NULL){
      values <- if(coefficient_name %in% names(parameters)){
        parameters[[coefficient_name]]
      }else if(all(names %in% names(parameters))){
        unlist(parameters[names], use.names = FALSE)
      }else NULL
      if(is.null(values)) return(evaluator(samples))
      if(!is.numeric(values) || !is.null(dim(values)) || length(values) != length(names) || any(!is.finite(values))){
        .bt_formula_transform_stop("Natural formula coefficient state has malformed values.",
          reason = "malformed_coefficient_state", state = coefficient_name)
      }
      if(identical(distribution, "invgamma")){
        return(.bt_JAGS_marglik_invgamma_values(stats::setNames(as.list(values), names),
          names, "'samples' does not contain all monitored formula prior parameters.", signal = TRUE))
      }
      unname(values)
    }
  })
  multiplier_evaluators <- lapply(terms, function(term){
    if(is.null(term$multiply_by)){
      return(NULL)
    }
    .bt_JAGS_bridge_compile_prior_multiply_by(term$prior, term$parameter, term$name)
  })
  has_multiplier <- vapply(terms, function(term) !is.null(term$multiply_by), logical(1))

  expressions <- .bt_formula_expression_fitted_specs(design$expression_specs)
  if(is.null(expressions)){
    expressions <- design$transformed_terms
  }
  expression_data <- NULL
  if(length(expressions) > 0L){
    expression_data <- .bt_formula_expression_merge_data(
      design$source_data,
      design$expression_data,
      context = context
    )
  }
  model_matrix <- design$model_matrix
  n_rows <- nrow(model_matrix)
  # One draw is evaluated per call (bridge sampling evaluates the posterior
  # draw by draw), so the terms' design columns are taken once, and the
  # arithmetic of .bt_dnode_linear_predictor_fixed() for a single draw is
  # applied to the coefficient vectors directly (a vector right operand of
  # '%*%' is the same one-column matrix).
  term_types <- vapply(terms, function(term){
    if(identical(term$type, "intercept") || identical(term$type, "continuous")) term$type else "columns"
  }, character(1))
  term_logs <- vapply(terms, function(term) isTRUE(term$log), logical(1))
  term_data <- lapply(terms, function(term){
    if(identical(term$type, "intercept")) NULL else model_matrix[, term$columns, drop = FALSE]
  })

  list(
    value = function(samples, prior_list_parameters){
      output <- numeric(n_rows)
      for(i in seq_along(terms)){
        values <- value_evaluators[[i]](samples, prior_list_parameters)
        multiplier <- if(has_multiplier[[i]] && term_types[[i]] != "intercept"){
          multiplier_evaluators[[i]](prior_list_parameters)
        }
        contribution <- switch(
          term_types[[i]],
          "intercept" = if(term_logs[[i]]) log(values[1L]) else values[1L],
          "continuous" = {
            coefficient <- values[1L]
            if(!is.null(multiplier)){
              coefficient <- multiplier * coefficient
            }
            term_data[[i]] %*% coefficient
          },
          "columns" = {
            contribution <- term_data[[i]] %*% values
            if(!is.null(multiplier)){
              contribution <- contribution * rep(multiplier, each = n_rows)
            }
            contribution
          }
        )
        output <- output + contribution
      }
      output <- as.vector(output)
      if(length(expressions) > 0L){
        output <- output + .bt_formula_expression_row_values(
          expressions = expressions,
          data = expression_data,
          n_rows = nrow(model_matrix),
          context = context,
          samples = samples,
          parameters = prior_list_parameters
        )
      }
      output
    },
    terms = terms
  )
}
