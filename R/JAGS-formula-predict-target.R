#' Formula prediction with explicit random-effect target
#'
#' @description
#' Returns formula-scale predictions from fitted BayesTools formula metadata.
#' Unlike [JAGS_evaluate_formula()], this helper can return structured
#' prediction output for marginal random-effect targets, including marginal
#' random-effect covariance or simulated random-effect draws.
#' Unavailable new rows for a posterior-indexed row source raise
#' `BayesTools_prediction_new_rows_unavailable` (parent
#' `BayesTools_prediction_unavailable`), with `reason = "posterior_indexed_row_source"`,
#' `block`, displayed `source` label, affected prediction `rows`, and caller
#' `context`. This applies to conditional and both marginal targets where the
#' source of the new rows is needed, under `new_levels = "sample"`; with
#' `new_levels = "zero"` the new rows contribute zero and need no source.
#' Mapping, source-value, and monitoring errors retain their existing
#' conditions.
#'
#' @param fit model fitted with [JAGS_fit()], or posterior draws carrying the
#' formula design of \code{parameter} ([JAGS_formula_draws()]).
#' @param parameter formula parameter name.
#' @param formula optional formula. If `NULL`, the fitted formula for
#' `parameter` is used. For `formula_target = "marginal"`, random-effect
#' terms in `formula` must match fitted blocks and select the blocks whose
#' marginal covariance or draws are included; without such terms, all fitted
#' blocks are included. The random-effect terms of `formula` are named by the
#' rule of [JAGS_formula()] applied to `formula` alone, so a term written
#' without `name` takes the name of its grouping factor unless `formula` has
#' several such terms on it. To predict from one of several automatically named
#' blocks, such as `g_1` of `(1 | g) + (0 + x | g)`, name the term in
#' `formula` (`us(0 + x | g, name = "g_1")`), or omit `formula` and select the
#' block with `blocks = "g_1"`.
#' @param data optional prediction data. If `NULL`, fitted source data are used.
#' @param fitted_rows optional integer vector mapping supplied prediction rows
#' to fitted observation indices. It is required for selected
#' posterior-indexed row sources. Reordering and duplicate indices are
#' supported; callback-computed row sources do not use it. The entries of rows
#' of new random-effect levels predicted with `new_levels = "zero"` are
#' ignored, because those rows contribute zero; they must still be valid fitted
#' observation indices.
#' @param prior_list optional named prior list. If `NULL`, fitted priors are
#' used.
#' @param formula_target prediction target: `"conditional"`, `"fixed"`, or
#' `"marginal"`. The default includes fitted random-effect contributions.
#' @param blocks optional random-effect block names. For
#' `formula_target = "conditional"` or `"marginal"` with random-effect terms in
#' `formula`, the default is the blocks of those terms, and supplied `blocks`
#' must be among those blocks.
#' @param new_levels new-level policy for conditional or marginal random-effect
#' prediction. Use a `random_new_levels()` object or one of `"error"`, `"zero"`,
#' or `"sample"`. Grouping levels declared in the fitted grouping factor but
#' without rows in the fitting data are predicted as new levels, except in
#' blocks with a known group covariance; see [prior_random()].
#' @param marginal_method marginal representation used only with
#' `formula_target = "marginal"`: `"covariance"` returns fixed means plus
#' marginal random-effect covariance; `"sample"` returns materialized
#' random-effect draws. For known group covariance, `"sample"` jointly draws
#' the requested fitted levels from the corresponding covariance submatrix;
#' noncentered multi-column ID, DIAG, and US blocks jointly retain both the
#' group kernel and the draw-specific coefficient covariance. New levels remain
#' unsupported.
#' @param seed optional random seed used when random-effect draws are simulated.
#' @param components whether to include component matrices where available.
#'
#' @return A list of class `BayesTools_formula_prediction` with fields `value`,
#' `mean`, `random`, `vcov`, `components`, and `metadata`.
#'
#' @seealso [JAGS_evaluate_formula()] [random_effects_marginal_vcov()]
#' @export
JAGS_predict_formula <- function(fit, parameter, formula = NULL, data = NULL,
                                 prior_list = NULL,
                                 formula_target = c("conditional", "fixed", "marginal"),
                                 blocks = NULL, new_levels = NULL,
                                 marginal_method = c("covariance", "sample"),
                                 seed = NULL, components = FALSE,
                                 fitted_rows = NULL){

  check_char(parameter, "parameter", allow_NA = FALSE)
  .bt_check_jags_node_name(parameter, "parameter")
  if(!is.null(fitted_rows) && is.null(data)){
    stop("'fitted_rows' can be supplied only with 'data'.", call. = FALSE)
  }
  if(!is.null(fitted_rows) && is.data.frame(data)){
    check_int(
      fitted_rows,
      "fitted_rows",
      lower = 1L,
      check_length = nrow(data),
      allow_NA = FALSE
    )
  }
  marginal_method_supplied <- !missing(marginal_method)
  formula_target <- match.arg(formula_target)
  marginal_method <- match.arg(marginal_method)
  if(!is.null(blocks)){
    check_char(blocks, "blocks", check_length = 0, allow_NA = FALSE)
    if(anyDuplicated(blocks)){
      stop("'blocks' must be unique.", call. = FALSE)
    }
  }
  if(!is.null(blocks) && identical(formula_target, "fixed")){
    stop(
      "'blocks' can be used only with formula_target = \"conditional\" or \"marginal\".",
      call. = FALSE
    )
  }
  if(!is.null(new_levels) && identical(formula_target, "fixed")){
    stop(
      "'new_levels' can be used only with formula_target = \"conditional\" or \"marginal\".",
      call. = FALSE
    )
  }
  if(isTRUE(marginal_method_supplied) &&
     !identical(formula_target, "marginal")){
    stop(
      "'marginal_method' can be used only with formula_target = \"marginal\".",
      call. = FALSE
    )
  }
  if(!is.null(new_levels)){
    new_levels <- .bt_random_new_levels_resolve(new_levels)
  }
  check_bool(components, "components", allow_NA = FALSE)
  if(!is.null(seed)){
    check_int(
      seed,
      "seed",
      lower = 0,
      upper = .Machine$integer.max,
      check_length = 1,
      allow_NA = FALSE
    )
  }

  if(identical(formula_target, "conditional")){
    seed_state <- .bt_formula_prediction_seed(seed)
    on.exit(.bt_formula_prediction_restore_seed(seed_state), add = TRUE)
    evaluated <- .bt_JAGS_evaluate_formula(
      fit = fit,
      formula = formula,
      parameter = parameter,
      data = data,
      prior_list = prior_list,
      formula_target = "conditional",
      blocks = blocks,
      new_levels = new_levels,
      fitted_rows = fitted_rows,
      return_components = TRUE
    )
    value <- evaluated$value
    fixed <- evaluated$fixed
    random <- evaluated$random
    return(.bt_formula_prediction_object(
      value = value,
      mean = fixed,
      random = random,
      vcov = NULL,
      components = if(isTRUE(components)) list(fixed = fixed, random = random) else NULL,
      metadata = .bt_formula_prediction_metadata(
        parameter = parameter,
        formula_target = formula_target,
        marginal_method = NA_character_,
        blocks = blocks,
        new_levels = new_levels
      )
    ))
  }

  fixed <- JAGS_evaluate_formula(
    fit = fit,
    formula = formula,
    parameter = parameter,
    data = data,
    prior_list = prior_list,
    formula_target = "fixed"
  )
  if(identical(formula_target, "fixed")){
    return(.bt_formula_prediction_object(
      value = fixed,
      mean = fixed,
      random = NULL,
      vcov = NULL,
      components = NULL,
      metadata = .bt_formula_prediction_metadata(
        parameter = parameter,
        formula_target = formula_target,
        marginal_method = NA_character_,
        blocks = blocks,
        new_levels = new_levels
      )
    ))
  }

  posterior <- .bt_random_effect_marginal_covariance_posterior(
    fit = fit,
    posterior_samples = NULL
  )
  design <- .bt_random_effect_marginal_covariance_design(
    fit = fit,
    parameter = parameter
  )
  blocks <- .bt_formula_prediction_marginal_blocks(
    formula = formula,
    blocks = blocks,
    design = design,
    parameter = parameter
  )
  resolved_inputs <- .bt_JAGS_evaluate_formula_resolve_inputs(
    fit = fit,
    formula = formula,
    parameter = parameter,
    data = data,
    prior_list = prior_list,
    fitted_design = design
  )
  prior_list <- resolved_inputs$prior_list

  if(identical(marginal_method, "covariance")){
    vcov <- random_effects_marginal_vcov(
      fit = fit,
      parameter = design$parameter,
      data = data,
      posterior_samples = posterior,
      prior_list = prior_list,
      blocks = blocks,
      new_levels = new_levels,
      fitted_rows = fitted_rows
    )
    return(.bt_formula_prediction_object(
      value = fixed,
      mean = fixed,
      random = NULL,
      vcov = vcov,
      components = if(isTRUE(components)) list(fixed = fixed) else NULL,
      metadata = .bt_formula_prediction_metadata(
        parameter = parameter,
        formula_target = formula_target,
        marginal_method = marginal_method,
        blocks = blocks,
        new_levels = new_levels
      )
    ))
  }

  seed_state <- .bt_formula_prediction_seed(seed)
  on.exit(.bt_formula_prediction_restore_seed(seed_state), add = TRUE)
  random <- .bt_random_effects_marginal_sample(
    design = design,
    posterior = posterior,
    prior_list = prior_list,
    data = data,
    blocks = blocks,
    new_levels = new_levels,
    fitted_rows = fitted_rows
  )
  value <- fixed + random
  .bt_formula_prediction_object(
    value = value,
    mean = fixed,
    random = random,
    vcov = NULL,
    components = if(isTRUE(components)) list(fixed = fixed, random = random) else NULL,
    metadata = .bt_formula_prediction_metadata(
      parameter = parameter,
      formula_target = formula_target,
      marginal_method = marginal_method,
      blocks = blocks,
      new_levels = new_levels
    )
  )
}

# Random-effect terms in a marginal-target formula select the blocks whose
# covariance is added to the fixed part, as the conditional target does. They
# must match fitted blocks. Explicit 'blocks' select among them (callers such
# as RoBMA pass the fitted formula with one block at a time); a block outside
# the formula's terms is an error.
.bt_formula_prediction_marginal_blocks <- function(formula, blocks, design,
                                                   parameter){

  if(is.null(formula) || !.has_random_effects(formula)){
    return(blocks)
  }
  # Match the requested slopes against the same lowered terms as the fit.
  random_terms <- .bt_parse_random_effects(.bt_inline_formula(formula)$formula)$terms
  if(length(random_terms) == 0L){
    return(blocks)
  }
  .bt_validate_random_effect_prediction_terms(
    requested = random_terms,
    fitted = .bt_formula_design_random_effects(design),
    parameter = parameter
  )
  requested_blocks <- vapply(random_terms, `[[`, character(1), "block_name")
  if(is.null(blocks)){
    return(requested_blocks)
  }
  .bt_formula_prediction_check_blocks(blocks, requested_blocks)

  blocks
}

# Supplied 'blocks' select among the random-effect terms of 'formula', for the
# conditional and the marginal target alike.
.bt_formula_prediction_check_blocks <- function(blocks, requested_blocks){

  if(!all(blocks %in% requested_blocks)){
    stop(
      "'blocks' (", paste(blocks, collapse = ", "),
      ") do not match the random-effect terms in 'formula' (",
      paste(requested_blocks, collapse = ", "),
      "). Omit 'blocks' to use the terms in 'formula', or supply blocks ",
      "among them.",
      call. = FALSE
    )
  }

  invisible(TRUE)
}

.bt_formula_prediction_object <- function(value, mean, random, vcov,
                                          components, metadata){

  out <- list(
    value = value,
    mean = mean,
    random = random,
    vcov = vcov,
    components = components,
    metadata = metadata
  )
  class(out) <- c("BayesTools_formula_prediction", "list")

  out
}

.bt_formula_prediction_metadata <- function(parameter, formula_target,
                                            marginal_method, blocks,
                                            new_levels){

  list(
    parameter = parameter,
    formula_target = formula_target,
    marginal_method = marginal_method,
    blocks = blocks,
    new_levels = new_levels
  )
}

.bt_formula_prediction_seed <- function(seed){

  if(is.null(seed)){
    return(NULL)
  }
  state <- list(
    exists = exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE),
    value = if(exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)){
      get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    }else{
      NULL
    }
  )
  set.seed(seed)
  state
}

.bt_formula_prediction_restore_seed <- function(state){

  if(is.null(state)){
    return(invisible(NULL))
  }
  if(isTRUE(state$exists)){
    assign(".Random.seed", state$value, envir = .GlobalEnv)
  }else if(exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)){
    rm(".Random.seed", envir = .GlobalEnv)
  }

  invisible(NULL)
}

.bt_random_effects_marginal_sample <- function(design, posterior, prior_list,
                                               data = NULL, blocks = NULL,
                                               new_levels = NULL,
                                               fitted_rows = NULL){

  selected <- .bt_random_effect_marginal_covariance_terms(
    design = design,
    blocks = blocks
  )
  output <- NULL
  for(random_term in selected$terms){
    block_new_levels <- .bt_random_effect_new_levels_policy(
      random_term = random_term,
      override = new_levels
    )
    block_data <- .bt_random_effect_marginal_covariance_block_data(
      design = design,
      random_term = random_term,
      data = data
    )
    new_row <- block_data$group_map > random_term$n_groups
    .bt_random_effect_check_memory(
      estimate = .bt_random_effect_output_memory_estimate(
        operation = "marginal random-effect sampling",
        n_rows = nrow(block_data$model_matrix),
        n_draws = nrow(posterior)
      ),
      block_name = random_term$block_name,
      alternative = paste0(
        "Reduce the number of prediction rows or posterior draws, or select ",
        "fewer random-effect blocks. Raise the option (or set it to Inf) only ",
        "after verifying the operation's memory budget."
      )
    )
    prediction_rows <- if(.bt_random_effect_has_row_indexed_external_sd(random_term)){
      # new rows need the row source only where the new-level policy samples them;
      # under "zero" they contribute 0 and their 'fitted_rows' entries are ignored
      .bt_random_effect_prediction_fitted_rows(
        random_term = random_term,
        n_rows = nrow(block_data$model_matrix),
        data_supplied = block_data$data_supplied,
        fitted_rows = fitted_rows,
        new_row = new_row & identical(block_new_levels$method, "sample"),
        context = "Marginal random-effect prediction"
      )
    }else{
      NULL
    }
    if(any(new_row) && !isTRUE(block_new_levels$allow)){
      new_groups <- block_data$group_levels[unique(block_data$group_map[new_row])]
      stop(
        "New random-effect level(s) for block '", random_term$block_name,
        "' require an explicit new-level policy: ",
        paste(new_groups, collapse = ", "),
        ". Use new_levels = \"zero\" or new_levels = \"sample\".",
        call. = FALSE
      )
    }
    n_block_rows <- nrow(block_data$model_matrix)
    if(any(new_row) && identical(block_new_levels$method, "zero")){
      # the rows of new levels contribute 0: the block is drawn for the other rows
      # only, so that no row source is evaluated for the new rows
      rows <- which(!new_row)
      contribution <- matrix(0, nrow = n_block_rows, ncol = nrow(posterior))
      if(length(rows) > 0L){
        contribution[rows, ] <- .bt_random_effect_group_contribution_sample(
          random_term = random_term,
          model_matrix = block_data$model_matrix[rows, , drop = FALSE],
          group_map = block_data$group_map[rows],
          rows = seq_along(rows),
          posterior = posterior,
          prior_list = prior_list,
          source_data = .bt_random_effect_source_data_rows(block_data$source_data, rows),
          prediction_rows = if(is.null(prediction_rows)) NULL else prediction_rows[rows]
        )
      }
    }else{
      contribution <- .bt_random_effect_group_contribution_sample(
        random_term = random_term,
        model_matrix = block_data$model_matrix,
        group_map = block_data$group_map,
        rows = seq_len(n_block_rows),
        posterior = posterior,
        prior_list = prior_list,
        source_data = block_data$source_data,
        prediction_rows = prediction_rows
      )
    }
    if(is.null(output)){
      output <- contribution
    }else{
      if(!identical(dim(output), dim(contribution))){
        stop(
          "Random-effect marginal sample block '", random_term$block_name,
          "' produced incompatible dimensions.",
          call. = FALSE
        )
      }
      output <- output + contribution
    }
  }

  output
}
