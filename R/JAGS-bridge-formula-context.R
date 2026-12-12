.bt_JAGS_bridge_formula_input_supplied <- function(formula_list,
                                                   formula_data_list,
                                                   formula_prior_list,
                                                   formula_scale_list,
                                                   formula_random_prior_list,
                                                   formula_random_effects_compile_list = NULL){

  !is.null(formula_list) ||
    !is.null(formula_data_list) ||
    !is.null(formula_prior_list) ||
    !is.null(formula_scale_list) ||
    !is.null(formula_random_prior_list) ||
    !is.null(formula_random_effects_compile_list)
}

.bt_JAGS_bridge_formula_context <- function(fit,
                                            formula_list,
                                            formula_data_list,
                                            formula_prior_list,
                                            formula_scale_list,
                                            formula_random_prior_list,
                                            formula_random_effects_compile_list = NULL){

  formula_input_supplied <- .bt_JAGS_bridge_formula_input_supplied(
    formula_list = formula_list,
    formula_data_list = formula_data_list,
    formula_prior_list = formula_prior_list,
    formula_scale_list = formula_scale_list,
    formula_random_prior_list = formula_random_prior_list,
    formula_random_effects_compile_list = formula_random_effects_compile_list
  )
  fitted_formula_design <- .bt_JAGS_bridge_formula_design_list(
    attr(fit, "formula_design")
  )
  has_fitted_formula_design <- length(fitted_formula_design) > 0L
  .bt_R2_validate_fitted_owners(fit)
  .bt_g_check_fitted(fit)
  for(design in fitted_formula_design){
    .bt_regularized_check_fitted_priors(design, attr(fit, "prior_list", exact = TRUE))
  }

  if(!has_fitted_formula_design){
    # Empty lists name no formula parameter: they are no formula input for a fit
    # without formulas (a refit cannot satisfy them).
    nonempty <- function(x) if(length(x) > 0L) x else NULL
    if(.bt_JAGS_bridge_formula_input_supplied(
      formula_list = nonempty(formula_list),
      formula_data_list = nonempty(formula_data_list),
      formula_prior_list = nonempty(formula_prior_list),
      formula_scale_list = nonempty(formula_scale_list),
      formula_random_prior_list = nonempty(formula_random_prior_list),
      formula_random_effects_compile_list = nonempty(formula_random_effects_compile_list)
    )){
      .bt_stop_refit_required(
        "JAGS_bridgesampling() cannot reconstruct formula parameters because ",
        "the fitted formula-design metadata are missing. Refit the model with ",
        "this version of BayesTools; supplied formula inputs cannot replace ",
        "fitted replay metadata."
      )
    }
    return(.bt_JAGS_bridge_empty_formula_context())
  }

  fitted_context <- .bt_JAGS_bridge_formula_context_from_design(
    fitted_formula_design
  )
  if(!formula_input_supplied){
    return(fitted_context)
  }

  rebuildability <- tryCatch(.bt_JAGS_bridge_formula_inputs_rebuildability(
    formula_list = formula_list,
    formula_data_list = formula_data_list,
    formula_prior_list = formula_prior_list,
    formula_scale_list = formula_scale_list,
    formula_random_prior_list = formula_random_prior_list,
    formula_random_effects_compile_list = formula_random_effects_compile_list
  ), error = function(e){
    list(
      rebuildable = FALSE,
      detail = conditionMessage(e)
    )
  })
  if(!isTRUE(rebuildability$rebuildable)){
    .bt_stop_formula_input_mismatch(rebuildability$detail)
  }
  # a malformed sampler policy record, or one that the fitted designs do not
  # carry out, asks for a refit, not for other inputs
  .bt_sampler_policy_fit_record(fit, fitted_formula_design)

  rebuilt_context <- tryCatch(.bt_JAGS_bridge_rebuild_formula_context(
    fit = fit,
    formula_list = formula_list,
    formula_data_list = formula_data_list,
    formula_prior_list = formula_prior_list,
    formula_scale_list = formula_scale_list,
    formula_random_prior_list = formula_random_prior_list,
    formula_random_effects_compile_list = formula_random_effects_compile_list
  ), error = function(e){
    e
  })
  # an explicit coding attribute that disagrees with the fitted coding keeps
  # its class and reason
  if(inherits(rebuilt_context, "BayesTools_formula_transform_unavailable") &&
     identical(rebuilt_context$reason, "coding_mismatch")){
    stop(rebuilt_context)
  }
  # (a rebuild that the fit cannot serve keeps the class of its refusal)
  if(inherits(rebuilt_context, "error")){
    .bt_stop_formula_input_mismatch(
      paste0("formula inputs could not be rebuilt: ", conditionMessage(rebuilt_context)),
      class = intersect(class(rebuilt_context), "BayesTools_refit_required")
    )
  }
  mismatches <- .bt_JAGS_bridge_formula_design_mismatches(
    fitted_formula_design = fitted_formula_design,
    rebuilt_formula_design = rebuilt_context$formula_design_list,
    formula_list = formula_list
  )
  if(length(mismatches) > 0L){
    .bt_stop_formula_input_mismatch(
      mismatches,
      class = intersect(names(mismatches)[1L], "BayesTools_refit_required")
    )
  }

  fitted_context
}

.bt_JAGS_bridge_formula_inputs_rebuildability <- function(formula_list,
                                                          formula_data_list,
                                                          formula_prior_list,
                                                          formula_scale_list,
                                                          formula_random_prior_list,
                                                          formula_random_effects_compile_list = NULL){

  if(is.null(formula_list) || is.null(formula_data_list) || is.null(formula_prior_list)){
    return(list(
      rebuildable = FALSE,
      detail = "formula-related inputs are incomplete"
    ))
  }

  check_list(formula_list, "formula_list", allow_NULL = FALSE)
  check_list(formula_data_list, "formula_data_list", allow_NULL = FALSE)
  check_list(formula_prior_list, "formula_prior_list", allow_NULL = FALSE)
  check_list(formula_scale_list, "formula_scale_list", allow_NULL = TRUE)
  check_list(formula_random_prior_list, "formula_random_prior_list", allow_NULL = TRUE)
  check_list(formula_random_effects_compile_list, "formula_random_effects_compile_list", allow_NULL = TRUE)
  .bt_validate_jags_formula_lists(
    formula_list = formula_list,
    formula_data_list = formula_data_list,
    formula_prior_list = formula_prior_list,
    formula_random_prior_list = formula_random_prior_list,
    formula_random_effects_compile_list = formula_random_effects_compile_list,
    formula_scale_list = formula_scale_list
  )
  if(!is.null(formula_random_prior_list)){
    for(parameter in names(formula_random_prior_list)){
      .bt_check_prior_random(formula_random_prior_list[[parameter]])
    }
  }
  if(!is.null(formula_random_effects_compile_list)){
    for(parameter in names(formula_random_effects_compile_list)){
      .bt_check_random_effects_compile(formula_random_effects_compile_list[[parameter]])
    }
  }

  for(parameter in names(formula_list)){
    if(.has_random_effects(formula_list[[parameter]]) &&
       (is.null(formula_random_prior_list) || is.null(formula_random_prior_list[[parameter]]))){
      detail <- paste0(
        "formula random effects for parameter '",
        parameter,
        "' cannot be rebuilt without a matching 'formula_random_prior_list' entry"
      )
      return(list(rebuildable = FALSE, detail = detail))
    }
  }

  list(rebuildable = TRUE, detail = NULL)
}

.bt_JAGS_bridge_rebuild_formula_context <- function(fit,
                                                    formula_list,
                                                    formula_data_list,
                                                    formula_prior_list,
                                                    formula_scale_list,
                                                    formula_random_prior_list,
                                                    formula_random_effects_compile_list = NULL){

  if(is.null(formula_scale_list)){
    formula_scale_list <- .JAGS_formula_scale_list_from_fit(
      fit,
      names(formula_list)
    )
  }

  # the fitted designs by parameter (a single design saved as the attribute
  # itself is named by its parameter)
  fitted_designs <- .bt_JAGS_bridge_formula_design_list(attr(fit, "formula_design", exact = TRUE))

  formula_output <- list()
  for(parameter in names(formula_list)){
    # the formula is recompiled as a rebuild of the fitted design (its coding
    # mode, the contrasts of its logical predictors, and the parameterizations
    # the top-level mean-centering default gave its blocks), without the
    # notice the user saw when it was first compiled
    fitted_design <- fitted_designs[[parameter]]
    formula <- formula_list[[parameter]]
    rebuild <- if(inherits(fitted_design, "BayesTools_formula_design") &&
                  inherits(formula, c("formula", "BayesTools_random_effects"))){
      .bt_formula_rebuild_state(formula, fitted_design, "JAGS_bridgesampling()")
    }
    # an undeclared top-level random-effect parameterization is read from the
    # fitted design (never from the rules of a sampler policy)
    undeclared_parameterization <- if(!is.null(rebuild)){
      .bt_formula_design_undeclared_parameterization(fitted_design)
    }else{
      "noncentered"
    }
    formula_output[[parameter]] <- .bt_without_formula_notice(.bt_JAGS_formula_compile(
      formula       = formula,
      parameter     = parameter,
      data          = formula_data_list[[parameter]],
      prior_list    = formula_prior_list[[parameter]],
      formula_scale = if(!is.null(formula_scale_list)) formula_scale_list[[parameter]] else NULL,
      prior_random  = if(!is.null(formula_random_prior_list)) formula_random_prior_list[[parameter]] else NULL,
      random_effects_compile = if(!is.null(formula_random_effects_compile_list)) formula_random_effects_compile_list[[parameter]] else NULL,
      rebuild       = rebuild,
      undeclared_parameterization = undeclared_parameterization
    ))
    priors <- attr(fit, "prior_list", exact = TRUE)
    # the external totals of R-squared budgets keep the priors of the fit
    # (R/priors-R2-source.R)
    formula_output[parameter] <- .bt_R2_source_bind(formula_output[parameter], priors)
    rebuilt_priors <- formula_output[[parameter]]$prior_list
    priors <- c(rebuilt_priors, priors[setdiff(names(priors), names(rebuilt_priors))])
    fitted_spec <- .bt_formula_unscale_spec(fitted_design$formula_scale)
    completed_scale <- .bt_formula_scale_finalize(formula_output[[parameter]]$formula_scale,
      formula_output[[parameter]]$formula_design, priors,
      model_data = as.list(fitted_spec$state_constants), owner_scope = "fit")
    formula_output[[parameter]]$formula_scale <- completed_scale
    formula_output[[parameter]]$formula_design$formula_scale <- completed_scale
  }

  # Only the rebuilt designs are compared with the fitted ones; the rebuilt
  # formula, data, and prior lists are not used, and merging the supplied raw
  # data with the generated data could only misreport a conflict.
  list(
    formula_design_list = lapply(formula_output, function(output) output[["formula_design"]])
  )
}

.bt_JAGS_bridge_empty_formula_context <- function(){

  list(
    formula_design_list = NULL,
    formula_list        = NULL,
    formula_data_list   = NULL,
    formula_prior_list  = list()
  )
}

.bt_JAGS_bridge_formula_context_from_design <- function(formula_design_list){

  for(design in formula_design_list){
    .bt_validate_formula_design_replay_schema(
      design,
      context = "JAGS_bridgesampling()"
    )
    .bt_formula_scale_finalized_check(design$formula_scale, design$parameter, require_owner = TRUE)
  }

  list(
    formula_design_list = formula_design_list,
    formula_list        = .bt_JAGS_bridge_formula_list_from_design(formula_design_list),
    formula_data_list   = NULL,
    formula_prior_list  = .bt_JAGS_bridge_formula_prior_list_from_design(formula_design_list)
  )
}

.bt_JAGS_bridge_prior_list_from_fit <- function(fit, formula_design_list){

  fit_prior_list <- attr(fit, "prior_list")
  .bt_JAGS_bridge_non_formula_prior_list(
    prior_list = fit_prior_list,
    formula_design_list = formula_design_list,
    check_duplicates = FALSE
  )
}

# Formula priors come from the fitted formula design. A supplied 'prior_list'
# entry of a formula prior is dropped when it specifies the same prior as the
# fitted one (see .bt_JAGS_bridge_prior_semantics()) and rejected otherwise.
.bt_JAGS_bridge_non_formula_prior_list <- function(prior_list,
                                                   formula_design_list,
                                                   check_duplicates = FALSE){

  if(is.null(prior_list)){
    return(list())
  }
  if(!is.list(prior_list)){
    return(prior_list)
  }

  formula_prior_names <- .bt_JAGS_bridge_formula_prior_names(formula_design_list)
  if(length(formula_prior_names) == 0L){
    return(prior_list)
  }

  overlap <- intersect(names(prior_list), formula_prior_names)
  if(length(overlap) > 0L){
    if(isTRUE(check_duplicates)){
      fitted_priors <- do.call(c, unname(
        .bt_JAGS_bridge_formula_prior_list_from_design(formula_design_list)
      ))
      different <- .bt_JAGS_bridge_different_priors(prior_list, fitted_priors)
      if(length(different) > 0L){
        .bt_stop_refit_required(
          "JAGS_bridgesampling() received formula priors in 'prior_list' that ",
          "differ from the fitted formula priors: ",
          .bt_JAGS_bridge_name_list(different),
          ". Formula priors are taken from the fitted formula design; remove ",
          "them from 'prior_list' or refit the model with the intended priors."
        )
      }
    }
    prior_list <- prior_list[setdiff(names(prior_list), overlap)]
  }

  prior_list
}

# A supplied non-formula prior must have the semantics of the stored prior of
# the same name (see .bt_JAGS_bridge_prior_semantics()) when the fit stores its
# prior list: otherwise the bridge targets a different model than the fitted
# one. Supplied names the fit does not store, and stored names omitted from
# 'prior_list' (callers may integrate those parameters in their callback),
# stay allowed.
.bt_JAGS_bridge_check_supplied_priors <- function(prior_list, fit, formula_design_list){

  if(!is.list(prior_list)){
    return(invisible(TRUE))
  }
  stored <- .bt_JAGS_bridge_prior_list_from_fit(fit, formula_design_list)
  if(!is.list(stored)){
    return(invisible(TRUE))
  }
  different <- .bt_JAGS_bridge_different_priors(prior_list, stored)
  if(length(different) > 0L){
    .bt_stop_refit_required(
      "JAGS_bridgesampling() received priors in 'prior_list' that differ from ",
      "the fitted priors: ",
      .bt_JAGS_bridge_name_list(different),
      ". Remove them from 'prior_list' to use the fitted priors, or refit the ",
      "model with the intended priors."
    )
  }

  invisible(TRUE)
}

# The names shared by the supplied and the fitted priors whose semantics differ
# (see .bt_JAGS_bridge_prior_semantics()): the one comparator of the formula
# prior refusal and of the supplied non-formula prior check.
.bt_JAGS_bridge_different_priors <- function(supplied, fitted){

  overlap <- intersect(names(supplied), names(fitted))
  overlap[!vapply(overlap, function(name){
    identical(
      .bt_JAGS_bridge_prior_semantics(supplied[[name]]),
      .bt_JAGS_bridge_prior_semantics(fitted[[name]])
    )
  }, logical(1))]
}

# At most eight names of a refusal message, with an ellipsis for more.
.bt_JAGS_bridge_name_list <- function(names){

  paste0(
    paste(utils::head(names, 8L), collapse = ", "),
    if(length(names) > 8L) ", ..." else ""
  )
}

# The part of a prior that defines its distribution: the class (prior type and
# contrast), the fields (distribution, parameters, truncation, and the fields of
# ordered priors), and the attributes 'multiply_by', 'components',
# 'prior_weights' (mixing weights), and 'inclusion_prior', with nested priors
# reduced the same way. Bookkeeping attributes that JAGS_formula() adds (formula
# parameter, levels and level names, factor design, interaction terms, ...) and
# the model prior weight are ignored.
.bt_JAGS_bridge_prior_semantics <- function(prior){

  if(!is.prior(prior)){
    return(prior)
  }

  fields <- unclass(prior)
  attributes(fields) <- list(names = names(fields))
  fields <- lapply(fields, .bt_JAGS_bridge_prior_semantics)
  fields[["prior_weights"]] <- NULL

  semantic_attributes <- c("multiply_by", "components", "prior_weights", "inclusion_prior")
  list(
    class      = class(prior),
    fields     = fields,
    attributes = lapply(
      stats::setNames(nm = semantic_attributes),
      function(name) .bt_JAGS_bridge_prior_semantics(attr(prior, name, exact = TRUE))
    )
  )
}

.bt_JAGS_bridge_formula_prior_names <- function(formula_design_list){

  formula_prior_list <- .bt_JAGS_bridge_formula_prior_list_from_design(
    formula_design_list
  )
  unique(unlist(lapply(formula_prior_list, names), use.names = FALSE))
}

.bt_JAGS_bridge_formula_list_from_design <- function(formula_design_list){

  if(length(formula_design_list) == 0L){
    return(NULL)
  }

  formula_list <- lapply(formula_design_list, function(design){
    if(inherits(design, "BayesTools_formula_design")){
      return(design$formula)
    }
    NULL
  })
  formula_list[!vapply(formula_list, is.null, logical(1))]
}

.bt_JAGS_bridge_formula_prior_list_from_design <- function(formula_design_list){

  if(length(formula_design_list) == 0L){
    return(list())
  }

  prior_list <- lapply(formula_design_list, function(design){
    if(inherits(design, "BayesTools_formula_design") &&
       is.list(design$prior_list)){
      return(design$prior_list)
    }
    list()
  })
  prior_list[!vapply(prior_list, function(x) length(x) == 0L, logical(1))]
}

# The error of supplied formula inputs that do not give the fitted formula
# design ('mismatches', the first one reported), of JAGS_bridgesampling() and
# of JAGS_formula_draws() on draws that carry a design ('context'): the caller
# supplies the inputs the model was fitted with; the fit itself needs no
# refitting (not BayesTools_refit_required, unless 'class' carries it from the
# refusal of a rebuild).
.bt_stop_formula_input_mismatch <- function(mismatches, context = "JAGS_bridgesampling()",
                                            class = character()){

  if(length(mismatches) == 0L){
    mismatches <- "unknown formula-design mismatch"
  }

  stop(errorCondition(
    paste0(
      context, " supplied formula-related inputs do not fully match ",
      "the fitted formula design. First mismatch: ",
      mismatches[[1L]],
      if(length(mismatches) > 1L) paste0(" Additional mismatches: ", length(mismatches) - 1L, ".") else ""
    ),
    class = c(class, "simpleError"),
    call = NULL
  ))
}

.bt_JAGS_bridge_formula_design_mismatches <- function(fitted_formula_design,
                                                      rebuilt_formula_design,
                                                      formula_list = NULL){

  fitted_formula_design <- .bt_JAGS_bridge_formula_design_list(fitted_formula_design)
  rebuilt_formula_design <- .bt_JAGS_bridge_formula_design_list(rebuilt_formula_design)
  mismatches <- character()

  if(!setequal(names(fitted_formula_design), names(rebuilt_formula_design))){
    mismatches <- c(
      mismatches,
      paste0(
        "formula parameter names differ; fitted: ",
        paste(names(fitted_formula_design), collapse = ", "),
        "; supplied: ",
        paste(names(rebuilt_formula_design), collapse = ", ")
      )
    )
  }

  for(parameter in intersect(names(fitted_formula_design), names(rebuilt_formula_design))){
    fitted <- fitted_formula_design[[parameter]]
    rebuilt <- rebuilt_formula_design[[parameter]]
    mismatches <- c(
      mismatches,
      .bt_JAGS_bridge_formula_design_parameter_mismatches(
        parameter = parameter,
        fitted = fitted,
        rebuilt = rebuilt,
        formula = formula_list[[parameter]]
      )
    )
  }

  mismatches
}

.bt_JAGS_bridge_formula_design_parameter_mismatches <- function(parameter,
                                                               fitted,
                                                               rebuilt,
                                                               formula = NULL){

  mismatches <- character()
  if(!inherits(fitted, "BayesTools_formula_design") ||
     !inherits(rebuilt, "BayesTools_formula_design")){
    return(paste0("formula design metadata for parameter '", parameter, "' are incomplete"))
  }

  if(!.bt_JAGS_bridge_formulas_equal(fitted$formula, rebuilt$formula)){
    mismatches <- c(mismatches, paste0("formula differs for parameter '", parameter, "'"))
  }
  if(!identical(isTRUE(fitted$log_intercept), isTRUE(rebuilt$log_intercept))){
    mismatches <- c(mismatches, paste0("log-intercept metadata differ for parameter '", parameter, "'"))
  }
  # the effective codes of the factors and logicals decide the design; the
  # modes are compared when both designs record one (a design saved by
  # BayesTools 0.5.0 or earlier has none)
  fitted_coding <- .bt_formula_design_coding(fitted)
  rebuilt_coding <- .bt_formula_design_coding(rebuilt)
  if((!"legacy" %in% c(fitted_coding, rebuilt_coding) && !identical(fitted_coding, rebuilt_coding)) ||
     !identical(.bt_formula_design_coded_codes(fitted), .bt_formula_design_coded_codes(rebuilt))){
    mismatches <- c(mismatches, paste0("coding of the fixed-effect terms differs for parameter '", parameter, "'"))
  }
  if(!identical(dim(fitted$model_matrix), dim(rebuilt$model_matrix)) ||
     !identical(colnames(fitted$model_matrix), colnames(rebuilt$model_matrix))){
    mismatches <- c(mismatches, paste0("fixed-effect model matrix shape or columns differ for parameter '", parameter, "'"))
  }else if(!identical(
    unname(fitted$model_matrix),
    unname(rebuilt$model_matrix)
  )){
    mismatches <- c(mismatches, paste0("fixed-effect model matrix values differ for parameter '", parameter, "'"))
  }
  if(!identical(fitted$assign, rebuilt$assign)){
    mismatches <- c(mismatches, paste0("fixed-effect model term assignments differ for parameter '", parameter, "'"))
  }
  if(!identical(fitted$contrasts, rebuilt$contrasts) ||
     !identical(
       fitted$contrast_matrices,
       rebuilt$contrast_matrices
     ) ||
     !identical(fitted$xlevels, rebuilt$xlevels)){
    mismatches <- c(mismatches, paste0("factor contrasts or levels differ for parameter '", parameter, "'"))
  }
  if(!identical(fitted$source_data, rebuilt$source_data)){
    mismatches <- c(mismatches, paste0(
      "original formula source data differ for parameter '", parameter, "'"
    ))
  }
  # (the terms of a fit saved before the constants were written exactly
  # match in the text that fit wrote; the fit is evaluated with its terms)
  if(!.bt_formula_expression_terms_match(fitted, rebuilt$transformed_terms, formula)){
    mismatches <- c(mismatches, paste0(
      "literal expression() terms differ for parameter '", parameter, "'"
    ))
  }
  if(!identical(names(fitted$prior_list), names(rebuilt$prior_list))){
    mismatches <- c(mismatches, paste0("formula prior names differ for parameter '", parameter, "'"))
  }else{
    for(prior_name in names(fitted$prior_list)){
      if(!.bt_JAGS_bridge_formula_prior_metadata_equal(
        fitted$prior_list[[prior_name]],
        rebuilt$prior_list[[prior_name]]
      )){
        mismatches <- c(mismatches, paste0("formula prior metadata differ for parameter '", parameter, "', prior '", prior_name, "'"))
        break
      }
    }
  }

  # (a mismatch named "BayesTools_refit_required" keeps that class of its
  # refusal, .bt_stop_formula_input_mismatch())
  random_mismatch <- tryCatch({
    .bt_JAGS_bridge_validate_formula_random_design(
      parameter = parameter,
      fitted = fitted,
      rebuilt = rebuilt
    )
    NULL
  }, error = function(e) e)
  if(!is.null(random_mismatch)){
    detail <- conditionMessage(random_mismatch)
    if(inherits(random_mismatch, "BayesTools_refit_required")){
      names(detail) <- "BayesTools_refit_required"
    }
    mismatches <- c(mismatches, detail)
  }
  if(!.bt_JAGS_bridge_formula_scale_equal(fitted$formula_scale, rebuilt$formula_scale)){
    mismatches <- c(mismatches, paste0("formula scaling metadata differ for parameter '", parameter, "'"))
  }

  mismatches
}

# Formula-scale metadata are equal when the effective codes of their unscaling
# specifications (stored, or derived from the formula of one saved by
# BayesTools 0.5.0 or earlier, which stores none) and the remaining metadata
# are.
.bt_JAGS_bridge_formula_scale_equal <- function(x, y){

  x_spec <- .bt_formula_unscale_spec(x)
  y_spec <- .bt_formula_unscale_spec(y)
  if(is.list(x_spec) && is.list(y_spec)){
    if(!identical(.bt_formula_design_coded_codes(x_spec), .bt_formula_design_coded_codes(y_spec))){
      return(FALSE)
    }
    x_spec$factor_codes <- NULL
    y_spec$factor_codes <- NULL
    attr(x, "unscale_design") <- x_spec
    attr(y, "unscale_design") <- y_spec
  }

  identical(x, y)
}

.bt_JAGS_bridge_formula_prior_metadata_equal <- function(x, y){

  # the 'init_range' attributes (of the prior, its components and inclusion
  # prior) only set initial values
  x <- .bt_without_init_range(x)
  y <- .bt_without_init_range(y)
  semantic_attributes <- c(
    "class", "names", "multiply_by", "levels", "level_names", "g_owner", "g_term",
    "interaction", "interaction_terms", "term_components", "factor_terms",
    "factor_contrasts", "factor_design", "factor_cell_names",
    "ordered_metadata", "random_factor", "random_grouping_factor",
    "random_allocation", "random_allocation_terms",
    "random_allocation_parent", "random_allocation_inclusion", "K",
    "components", "prior_weights", "model_prior_weights",
    "inclusion_prior", "component"
  )
  prior_core <- function(prior){
    prior_attributes <- attributes(prior)
    attributes(prior) <- prior_attributes[
      intersect(names(prior_attributes), semantic_attributes)
    ]
    prior
  }
  # a random-effect prior applies no multiplier: a fit of BayesTools 0.5.0
  # stored the 'multiply_by' attributes it ignored (on the prior or a prior
  # nested in it), which a rebuild accepts as ignored
  # (.bt_check_random_block_multiply_by()), so they are not compared
  without_multiplier <- function(prior){
    attr(prior, "multiply_by") <- NULL
    inclusion <- attr(prior, "inclusion_prior", exact = TRUE)
    if(is.list(inclusion)){
      attr(prior, "inclusion_prior") <- without_multiplier(inclusion)
    }
    if(is.list(prior)){
      for(i in seq_along(prior)){
        if(is.list(prior[[i]])){
          prior[[i]] <- without_multiplier(prior[[i]])
        }
      }
    }
    prior
  }
  if(.bt_is_random_effect_prior(x) || .bt_is_random_effect_prior(y)){
    x <- without_multiplier(x)
    y <- without_multiplier(y)
  }

  identical(prior_core(x), prior_core(y))
}

.bt_JAGS_bridge_formulas_equal <- function(x, y){

  isTRUE(all.equal(x, y, check.environment = FALSE))
}
