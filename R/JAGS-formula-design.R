.formula_scale_point_terms <- function(prior_list, parameter, model_terms){

  fixed_names <- paste0(parameter, "_", model_terms)
  fixed_names <- fixed_names[fixed_names %in% names(prior_list)]
  if(length(fixed_names) == 0L){
    return(stats::setNames(numeric(), character()))
  }

  point_terms <- numeric()
  for(fixed_name in fixed_names){
    this_prior <- prior_list[[fixed_name]]
    if(!is.prior.point(this_prior)){
      next
    }
    location <- this_prior$parameters[["location"]]
    if(!is.numeric(location) || length(location) != 1L ||
       is.na(location) || !is.finite(location)){
      next
    }
    # A factor point prior fixes every coefficient of the term; store them
    # under their fitted (indexed) coordinate names.
    point_names <- if(is.prior.factor(this_prior)){
      .JAGS_prior_factor_names(fixed_name, this_prior)
    }else{
      fixed_name
    }
    point_terms[point_names] <- location
  }

  point_terms
}

.bt_formula_design_schema_version <- function(){

  7L
}

.bt_formula_design_stored_data_scale <- function(){

  c(
    source_data = "original",
    expression_data = "original",
    model_frame = "model",
    model_matrix = "model"
  )
}

.bt_formula_design_contrast_schema_valid <- function(design){

  valid_owner <- function(xlevels, contrast_matrices){
    if(is.null(xlevels)){
      xlevels <- list()
    }
    if(length(xlevels) == 0L &&
       is.list(contrast_matrices) &&
       length(contrast_matrices) == 0L){
      return(TRUE)
    }
    if(is.null(contrast_matrices) || !is.list(contrast_matrices) ||
       !identical(names(contrast_matrices), names(xlevels))){
      return(FALSE)
    }
    all(vapply(names(xlevels), function(factor_name){
      contrast_matrix <- contrast_matrices[[factor_name]]
      is.matrix(contrast_matrix) &&
        is.numeric(contrast_matrix) &&
        nrow(contrast_matrix) == length(xlevels[[factor_name]]) &&
        all(is.finite(contrast_matrix))
    }, logical(1)))
  }

  if(!valid_owner(design$xlevels, design$contrast_matrices)){
    return(FALSE)
  }
  random_effects <- design$random_effects
  if(is.null(random_effects)){
    random_effects <- list()
  }
  all(vapply(random_effects, function(random_term){
    random_term$contrast_owner %in% c("random_block", "structure") &&
      valid_owner(random_term$xlevels, random_term$contrast_matrices)
  }, logical(1)))
}

.bt_validate_formula_design_replay_schema <- function(
    design,
    context = "Formula replay"){

  valid_schema <- inherits(design, "BayesTools_formula_design") &&
    identical(
      design$schema_version,
      .bt_formula_design_schema_version()
    ) &&
    identical(
      design$stored_data_scale,
      .bt_formula_design_stored_data_scale()
    ) &&
    is.data.frame(design$source_data) &&
    is.list(design$expression_data) &&
    .bt_formula_expression_specs_valid(design$expression_specs) &&
    .bt_formula_design_contrast_schema_valid(design)
  if(!isTRUE(valid_schema)){
    .bt_stop_refit_required(
      context,
      " cannot replay this fitted formula because its versioned original-scale ",
      "source data metadata are missing or unsupported. Refit the model with ",
      "this version of BayesTools."
    )
  }
  for(random_term in .bt_formula_design_random_effects(design)){
    .bt_random_group_validate_ownership(random_term)
  }

  invisible(TRUE)
}

.JAGS_formula_design_object <- function(parameter, formula, log_intercept,
                                        model_frame, source_data, model_matrix,
                                        raw_column_names, column_names,
                                        predictors, predictors_type,
                                        model_terms, model_terms_type,
                                        prior_list, formula_scale,
                                        expressions, expression_specs,
                                        expression_data, random_effects,
                                        random_effects_compile = NULL,
                                        jags_data_names,
                                        name_map,
                                        random_allocations = list(),
                                        random_effects_interface = NULL,
                                        coding = "declared",
                                        factor_codes = NULL,
                                        no_intercept = FALSE){

  formula_terms <- stats::terms(formula)
  attr(formula_terms, ".Environment") <- emptyenv()
  formula_output <- formula
  environment(formula_output) <- emptyenv()
  model_frame_output <- model_frame
  attr(model_frame_output, "terms") <- formula_terms

  qr_info <- qr(model_matrix)
  aliased <- rep(FALSE, ncol(model_matrix))
  if(qr_info$rank < ncol(model_matrix)){
    aliased[qr_info$pivot[(qr_info$rank + 1L):ncol(model_matrix)]] <- TRUE
  }
  names(aliased) <- colnames(model_matrix)

  factor_predictors <- names(predictors_type)[predictors_type == "factor"]
  xlevels <- lapply(factor_predictors, function(predictor){
    if(predictor %in% names(model_frame) && is.factor(model_frame[[predictor]])){
      levels(model_frame[[predictor]])
    }else{
      NULL
    }
  })
  names(xlevels) <- factor_predictors
  xlevels <- xlevels[!vapply(xlevels, is.null, logical(1))]
  contrast_matrices <- .bt_concrete_factor_contrasts(
    model_frame,
    names(xlevels),
    context = paste0("Fixed-effect design for parameter '", parameter, "'")
  )

  if(is.null(random_effects_compile)){
    random_effects_compile <- .bt_random_effects_compile_resolved(
      sampled = vapply(random_effects, function(term) term$block_name, character(1)),
      marginalized = character(),
      mode = .bt_random_effects_compile_modes_from_terms(random_effects)
    )
  }

  out <- list(
    schema_version     = .bt_formula_design_schema_version(),
    stored_data_scale = .bt_formula_design_stored_data_scale(),
    parameter          = parameter,
    formula            = formula_output,
    log_intercept      = isTRUE(log_intercept),
    model_frame        = model_frame_output,
    source_data        = source_data,
    model_matrix       = model_matrix,
    column_names       = column_names,
    raw_column_names   = raw_column_names,
    assign             = attr(model_matrix, "assign"),
    terms              = formula_terms,
    contrasts          = attr(model_matrix, "contrasts"),
    contrast_matrices  = contrast_matrices,
    xlevels            = xlevels,
    predictors         = predictors,
    predictor_types    = predictors_type,
    model_terms        = model_terms,
    model_terms_type   = model_terms_type,
    prior_list         = prior_list,
    formula_scale      = formula_scale,
    rank               = qr_info$rank,
    qr_pivot           = qr_info$pivot,
    aliased            = aliased,
    transformed_terms  = expressions,
    expression_specs   = expression_specs,
    expression_data    = expression_data,
    random_effects     = random_effects,
    random_effects_compile = random_effects_compile,
    jags_data_names    = jags_data_names,
    name_map           = name_map,
    random_allocations = random_allocations,
    random_effects_interface = random_effects_interface
  )
  # the coding mode and the code of each variable in each fixed-effect term
  # (1 = by the factor's contrast, 2 = by level indicators); a design rebuilt
  # for one saved by BayesTools 0.5.0 or earlier has neither
  out$coding       <- coding
  out$factor_codes <- factor_codes
  # TRUE for a formula without an intercept (written without one, with the
  # structural zero intercept prior), whose intercept column is the structural
  # zero; absent otherwise and in designs saved before it was recorded
  # "exact" for expression() terms written by .bt_jags_expression_text(),
  # whose numeric constants are the doubles they hold; a design saved before
  # this record stored the deparse() text of its terms (15 significant
  # digits), the text its fit used (.bt_formula_design_exact_expressions())
  if(length(expressions) > 0L){
    out$expression_rendering <- "exact"
  }
  if(isTRUE(no_intercept)){
    out$no_intercept <- TRUE
  }
  class(out) <- c("BayesTools_formula_design", "list")

  return(out)
}

.bt_random_effects_predictor_types <- function(random_effects, data){

  if(length(random_effects) == 0L){
    return(stats::setNames(character(), character()))
  }

  scale_terms <- random_effects[
    !vapply(random_effects, function(random_term){
      .bt_random_effect_structure(random_term) %in% c("cs", "hcs", "ar1", "car", "har")
    }, logical(1))
  ]
  if(length(scale_terms) == 0L){
    return(stats::setNames(character(), character()))
  }

  predictors <- unique(unlist(lapply(scale_terms, function(random_term){
    formula_terms <- stats::terms(random_term$term_formula)
    as.character(attr(formula_terms, "variables"))[-1L]
  }), use.names = FALSE))
  if(length(predictors) == 0L){
    return(stats::setNames(character(), character()))
  }

  missing_predictors <- predictors[!predictors %in% colnames(data)]
  if(length(missing_predictors) > 0L){
    stop(
      paste0(
        "The ",
        paste0("'", missing_predictors, "'", collapse = ", "),
        " predictor variable is missing in the data set."
      ),
      call. = FALSE
    )
  }

  vapply(predictors, function(predictor){
    if(is.factor(data[[predictor]]) || is.character(data[[predictor]])){
      "factor"
    }else{
      "continuous"
    }
  }, character(1))
}

# model.matrix() treats a logical as a two-level factor. In a main effect or in
# a hierarchical interaction it is coded by contrasts (one column, 'flagTRUE')
# and JAGS_formula() binds it as a numeric predictor. When an interaction with
# a factor omits the term without the logical, model.matrix() codes it by
# indicators (one column per FALSE/TRUE cell), which the declared design of
# the interaction does not describe: the coefficient vector and the design
# would disagree only when the model is fitted. A logical predictor that
# 'formula_scale' standardizes is numeric in the design and is not refused.
# Fixed formulas are checked with R's codes of the formula with the intercept
# added ('codes'), as BayesTools 0.5.0 checked them, in both codings.
.bt_validate_logical_factor_interactions <- function(formula_terms, data, predictors_type,
                                                     formula_scale = NULL,
                                                     codes = attr(formula_terms, "factors")){

  coding <- codes
  if(!is.matrix(coding) || length(coding) == 0L){
    return(invisible(TRUE))
  }

  # a logical predictor that 'formula_scale' standardizes is numeric in the design
  logical_predictors <- rownames(coding)[vapply(rownames(coding), function(predictor){
    is.logical(data[[predictor]]) && !.bt_should_scale_predictor(formula_scale, predictor)
  }, logical(1))]
  if(length(logical_predictors) == 0L){
    return(invisible(TRUE))
  }

  factor_rows <- rownames(coding) %in% names(predictors_type)[predictors_type == "factor"]
  with_factor <- colSums(coding[factor_rows, , drop = FALSE] != 0L) > 0L
  indicator_coded <- coding[logical_predictors, , drop = FALSE] == 2L
  indicator_coded[, !with_factor] <- FALSE
  if(!any(indicator_coded)){
    return(invisible(TRUE))
  }

  position <- which(indicator_coded, arr.ind = TRUE)
  predictors <- unique(rownames(indicator_coded)[position[, "row"]])
  terms <- unique(colnames(indicator_coded)[position[, "col"]])
  plural <- length(predictors) > 1L
  .bt_formula_transform_stop(
    paste0(
      "The logical predictor", if(plural) "s " else " ",
      paste0("'", predictors, "'", collapse = ", "),
      if(plural) " are" else " is",
      " unavailable in the interaction term", if(length(terms) > 1L) "s " else " ",
      paste0("'", terms, "'", collapse = ", "),
      ", where model.matrix() would code ", if(plural) "them" else "it",
      " as a two-level factor. Convert ", if(plural) "them" else "it",
      " to ", if(plural) "factors" else "a factor", ", or to numeric 0/1, in the data, ",
      "or standardize ", if(plural) "them" else "it", " with 'formula_scale'."
    ),
    reason = "logical_factor_interaction", predictors = predictors, terms = terms
  )
}

# A logical predictor that the fixed-effect codes 'codes' mark for level
# indicators (2) in any other term (e.g., `flag` in `flag:x` without `x`, or
# in `flag` of `~ 0 + flag` under R coding) would have one column per level,
# which its scalar prior does not describe; it is refused, as BayesTools 0.5.0
# refused it (there with the plain error of a matrix-valued continuous term).
# Run after .bt_validate_logical_factor_interactions(), which covers the terms
# with a factor. 'has_intercept' is FALSE for R's codes of a written formula
# without an intercept.
.bt_validate_logical_indicator_coding <- function(codes, data, formula_scale = NULL,
                                                  has_intercept = TRUE){

  if(!is.matrix(codes) || length(codes) == 0L){
    return(invisible(TRUE))
  }
  logical_predictors <- rownames(codes)[vapply(rownames(codes), function(predictor){
    is.logical(data[[predictor]]) && !.bt_should_scale_predictor(formula_scale, predictor)
  }, logical(1))]
  indicator_coded <- codes[logical_predictors, , drop = FALSE] == 2L
  if(!any(indicator_coded)){
    return(invisible(TRUE))
  }

  position <- which(indicator_coded, arr.ind = TRUE)
  predictors <- rownames(indicator_coded)[position[, "row"]]
  terms <- colnames(indicator_coded)[position[, "col"]]
  missing <- vapply(seq_along(terms), function(i){
    paste0(setdiff(strsplit(terms[[i]], ":", fixed = TRUE)[[1L]], predictors[[i]]), collapse = ":")
  }, character(1))
  cases <- paste0(
    "'", predictors, "' in '", terms, "' (the formula has no ",
    ifelse(nzchar(missing), paste0("term '", missing, "'"), "intercept"), ")"
  )
  missing <- unique(missing)
  unique_predictors <- unique(predictors)
  plural <- length(unique_predictors) > 1L
  .bt_formula_transform_stop(
    paste0(
      "The logical predictor", if(plural) "s " else " ",
      paste0("'", unique_predictors, "'", collapse = ", "),
      if(plural) " are" else " is",
      " unavailable where model.matrix() would code ", if(plural) "them" else "it",
      " by one indicator per level (FALSE and TRUE): ", paste0(cases, collapse = "; "),
      ". Add ", paste0(ifelse(nzchar(missing), paste0("'", missing, "'"), "the intercept"),
        collapse = " and "), " to the formula",
      if(!has_intercept) paste0(
        " (or use declared coding, the default without attr(formula, \"coding\") <- \"R\")"
      ),
      ", convert ", if(plural) "them" else "it", " to ", if(plural) "factors" else "a factor",
      " with a factor prior for the term, or convert ", if(plural) "them" else "it",
      " to numeric 0/1 in the data."
    ),
    reason = "logical_indicator_coding", predictors = unique_predictors, terms = unique(terms),
    # BayesTools 0.5.0 refused these formulas with a plain error
    .class = "simpleError"
  )
}

.bt_merge_predictor_types <- function(...){

  predictor_types <- list(...)
  predictor_types <- predictor_types[vapply(predictor_types, length, integer(1)) > 0L]
  if(length(predictor_types) == 0L){
    return(stats::setNames(character(), character()))
  }

  out <- predictor_types[[1L]]
  if(length(predictor_types) == 1L){
    return(out)
  }

  for(i in seq(2L, length(predictor_types))){
    current <- predictor_types[[i]]
    conflicts <- intersect(names(out), names(current))
    conflicts <- conflicts[out[conflicts] != current[conflicts]]
    if(length(conflicts) > 0L){
      stop(
        "Predictor type conflicts between fixed and random-effect formulas for: ",
        paste(conflicts, collapse = ", "),
        ".",
        call. = FALSE
      )
    }
    out[setdiff(names(current), names(out))] <- current[setdiff(names(current), names(out))]
  }

  out
}

.bt_should_scale_predictor <- function(formula_scale, predictor){

  if(is.logical(formula_scale) && length(formula_scale) == 1L){
    return(isTRUE(formula_scale))
  }
  if(is.list(formula_scale) && !is.null(formula_scale[[predictor]])){
    return(isTRUE(formula_scale[[predictor]]))
  }

  FALSE
}

.bt_validate_formula_scale <- function(formula_scale, predictor_types){

  if(is.null(formula_scale)){
    return(invisible(NULL))
  }

  if(is.logical(formula_scale)){
    check_bool(formula_scale, "formula_scale", allow_NA = FALSE)
    return(invisible(NULL))
  }

  if(!is.list(formula_scale)){
    stop("'formula_scale' must be NULL, a single TRUE or FALSE, or a named list.", call. = FALSE)
  }
  if(length(formula_scale) == 0L){
    # an empty list scales nothing, as it did before named lists were checked
    return(invisible(NULL))
  }

  if(is.null(names(formula_scale)) || anyNA(names(formula_scale)) || any(names(formula_scale) == "")){
    stop("'formula_scale' must be a named list.", call. = FALSE)
  }

  if(any(duplicated(names(formula_scale)))){
    stop("'formula_scale' names must be unique.", call. = FALSE)
  }

  unknown_predictors <- setdiff(names(formula_scale), names(predictor_types))
  if(length(unknown_predictors) > 0L){
    stop(
      "The '",
      paste0(unknown_predictors, collapse = "', '"),
      "' entries in 'formula_scale' are not predictor variables in the formula.",
      call. = FALSE
    )
  }

  for(predictor in names(formula_scale)){
    check_bool(
      formula_scale[[predictor]],
      paste0("formula_scale[['", predictor, "']]"),
      allow_NA = FALSE
    )
  }

  scaled_predictors <- names(formula_scale)[vapply(formula_scale, isTRUE, logical(1))]
  noncontinuous_predictors <- scaled_predictors[predictor_types[scaled_predictors] != "continuous"]
  if(length(noncontinuous_predictors) > 0L){
    stop(
      "Only continuous predictors can be standardized; '",
      paste0(noncontinuous_predictors, collapse = "', '"),
      "' in 'formula_scale' is not continuous.",
      call. = FALSE
    )
  }

  invisible(NULL)
}

#' @title Extract Fitted JAGS Formula Design Metadata
#'
#' @description Returns the fitted formula design metadata stored by
#' [JAGS_fit()]. The design contains the processed formula, fitted model frame,
#' exact model matrix used for JAGS data construction, replayable expression
#' syntax and dependencies, JAGS-safe coefficient names, contrast and factor-
#' level metadata, rank diagnostics, prior metadata, and formula-scale
#' information. Its \code{coding} element is the coding mode of the formula
#' (\code{"declared"} or \code{"R"}; see [JAGS_formula()]) and
#' \code{factor_codes} the code of each variable in each fixed-effect term (1
#' for the factor's contrast, 2 for level indicators); each random-coefficient
#' block in \code{random_effects} stores the codes of its terms as its own
#' \code{factor_codes}. Designs saved by BayesTools 0.5.0 or earlier lack them.
#'
#' @param fit a fitted object returned by [JAGS_fit()].
#' @param parameter optional formula parameter name. If \code{NULL}, all stored
#' formula designs are returned.
#'
#' @return A named list of formula designs, or one formula design when
#' \code{parameter} is supplied. Returns \code{NULL} when no formula design
#' metadata is stored on \code{fit}.
#'
#' @seealso [JAGS_fit()] [JAGS_formula()]
#' @export
JAGS_formula_design <- function(fit, parameter = NULL){

  check_char(parameter, "parameter", allow_NULL = TRUE)

  formula_design <- attr(fit, "formula_design")
  if(is.null(formula_design)){
    return(NULL)
  }

  if(is.null(parameter)){
    return(formula_design)
  }

  if(!parameter %in% names(formula_design)){
    stop("Formula design for parameter '", parameter, "' was not found.", call. = FALSE)
  }

  return(formula_design[[parameter]])
}

#' @title Design matrix of a fitted formula for given data
#'
#' @description Builds the design matrix of the fixed-effect terms, or of one
#' random-effect block, of a formula parameter fitted by [JAGS_fit()] for given
#' data, with the coding the fit used: the fitted levels and contrasts of the
#' factors, the codes of the terms (see [JAGS_formula()]), and the
#' standardization of the predictors. It is the design that prediction
#' ([JAGS_evaluate_formula()], [JAGS_predict_formula()]) multiplies by the
#' coefficients.
#'
#' @param fit a fitted object returned by [JAGS_fit()] with a formula for
#' \code{parameter}, or posterior draws carrying its formula design
#' ([JAGS_formula_draws()]).
#' @param parameter name of the formula parameter.
#' @param data data.frame containing the predictors of the terms. If
#' \code{NULL}, the fitted data are used.
#' @param block optional name of a random-effect block of the formula (see
#' [JAGS_formula()] for the names of the blocks). If \code{NULL}, the design of
#' the fixed-effect terms is returned.
#' @param scale scale of the continuous predictors that the fit standardized
#' (\code{formula_scale_list} of [JAGS_fit()]): \code{"fitted"} for the
#' standardized predictors, whose design the fitted coefficients multiply, or
#' \code{"original"} for the predictors as they are in \code{data}, whose design
#' original-scale coefficients multiply.
#'
#' @details The levels, contrasts, and codes come from the fit, never from
#' \code{data}. A factor in \code{data} may lack some fitted levels; a level
#' that the fit did not have, a missing predictor, and missing predictor values
#' stop with the errors of prediction. The columns are in the order of the
#' coefficients of the fit and have the names that \code{stats::model.matrix()}
#' gives them (such as \code{"f1:x"}). The fixed-effect design keeps the
#' intercept column also for a formula without an intercept, as the fitted
#' design does (its coefficient is a point at zero), and has no columns for
#' \code{expression()} terms. The design of a block depends only on the
#' predictors of its own terms: \code{data} need not contain its grouping
#' factor or the other predictors of the formula. A structured block
#' (\code{cs()}, \code{hcs()}, \code{ar1()}, \code{har()}, \code{car()}) has the
#' index design of its structure, which does not depend on \code{scale}.
#'
#' With \code{data = NULL} and \code{scale = "fitted"}, the result is the model
#' matrix the fit used.
#'
#' @return A numeric matrix with one row per row of \code{data}, named as the
#' rows of \code{data}, and one named column per coefficient.
#'
#' @examples
#' \donttest{
#' # a linear mixed model with a standardized slope
#' set.seed(1)
#' data <- data.frame(
#'   x = rnorm(60, 10, 2),
#'   f = factor(rep(c("a", "b", "c"), 20)),
#'   g = factor(rep(1:6, each = 10))
#' )
#' data$y <- 1 + 0.3 * data$x + rnorm(6)[data$g] + rnorm(60)
#' fit <- JAGS_fit(
#'   model_syntax = "model{ for(i in 1:N){ y[i] ~ dnorm(mu[i], 1 / pow(sigma, 2)) } }",
#'   data = list(y = data$y, N = nrow(data)),
#'   prior_list = list(sigma = prior("invgamma", list(1, 1))),
#'   formula_list = list(mu = ~ x + f + (1 + x | g)),
#'   formula_data_list = list(mu = data),
#'   formula_prior_list = list(mu = list(
#'     intercept = prior("normal", list(0, 10)),
#'     x         = prior("normal", list(0, 1)),
#'     f         = prior_factor("mnormal", list(0, 1), contrast = "meandif")
#'   )),
#'   formula_random_prior_list = list(mu = prior_random(
#'     sd = prior("normal", list(0, 1), list(0, Inf))
#'   )),
#'   formula_scale_list = list(mu = list(x = TRUE)),
#'   chains = 2, adapt = 500, burnin = 500, sample = 1000
#' )
#'
#' # the fixed-effect design of new data (the fitted levels of f)
#' new_data <- data.frame(x = c(8, 12), f = c("a", "c"))
#' JAGS_formula_design_matrix(fit, parameter = "mu", data = new_data)
#'
#' # the design of the random-effect block on the scale of x
#' JAGS_formula_design_matrix(fit, parameter = "mu", data = new_data,
#'                            block = "g", scale = "original")
#' }
#'
#' @seealso [JAGS_formula_design()] [JAGS_predict_formula()]
#' @export
JAGS_formula_design_matrix <- function(fit, parameter, data = NULL, block = NULL,
                                       scale = c("fitted", "original")){

  check_char(parameter, "parameter", allow_NA = FALSE)
  .bt_check_jags_node_name(parameter, "parameter")
  check_char(block, "block", allow_NULL = TRUE, allow_NA = FALSE)
  scale <- match.arg(scale)
  fitted_design <- .bt_JAGS_evaluate_formula_design(
    fit, parameter, context = "JAGS_formula_design_matrix()")
  if(is.null(data)){
    data <- fitted_design$source_data
  }
  if(!is.data.frame(data)){
    stop("'data' must be a data.frame", call. = FALSE)
  }
  standardize <- identical(scale, "fitted")

  if(is.null(block)){
    # the fixed-effect terms of the fitted formula, with the intercept column
    # that the fitted design keeps
    formula <- fitted_design$formula
    environment(formula) <- baseenv()
    formula <- .remove_random_effects(.remove_response(.remove_expressions(formula)))
    if(attr(stats::terms(formula), "intercept") == 0){
      formula <- formula_add_intercept(formula)
    }
    selected_terms <- .bt_formula_selected_terms(formula, fitted_design)
    model_matrix <- .bt_formula_fixed_design_matrix(
      fitted_design  = fitted_design,
      selected_terms = selected_terms,
      data           = data,
      standardize    = standardize
    )
    column_names <- selected_terms$raw_column_names
  }else{
    random_term <- .bt_formula_design_random_block(fitted_design, block)
    # the index of a structured block is its own, without a scale
    if(!.bt_random_effect_structure(random_term) %in% c("cs", "hcs", "ar1", "car", "har")){
      # only the predictors of the block's own terms are scaled and
      # validated: a predictor of the formula that the block does not use
      # need not be in 'data', nor have its fitted type. The columns are taken
      # from a plain data frame: a one-argument subset of a data.table selects
      # rows and would drop every row of a block without predictors
      block_predictors <- intersect(all.vars(random_term$term_formula), colnames(data))
      block_data <- as.data.frame(data)[, block_predictors, drop = FALSE]
      data <- .bt_apply_formula_scale_to_data(
        fitted_design   = fitted_design,
        data            = block_data,
        predictors_type = fitted_design$predictor_types[
          names(fitted_design$predictor_types) %in% block_predictors],
        standardize     = standardize
      )
    }
    model_matrix <- .bt_random_effect_prediction_design(random_term, data)
    column_names <- random_term$raw_column_names
  }

  matrix(
    as.numeric(model_matrix),
    nrow     = nrow(model_matrix),
    ncol     = ncol(model_matrix),
    dimnames = list(rownames(model_matrix), column_names)
  )
}

# The random-effect block 'block' of a fitted formula design.
.bt_formula_design_random_block <- function(fitted_design, block){

  random_terms <- .bt_formula_design_random_effects(fitted_design)
  block_names <- vapply(random_terms, `[[`, character(1), "block_name")
  if(!block %in% block_names){
    stop(
      "The formula of parameter '", fitted_design$parameter, "' has no ",
      "random-effect block '", block, "'",
      if(length(block_names) > 0L) paste0(
        "; its blocks are ", paste0("'", block_names, "'", collapse = ", ")
      ),
      ".",
      call. = FALSE
    )
  }

  random_terms[[match(block, block_names)]]
}

#' @title Group-level effects of a random-effect block
#'
#' @description Returns the posterior draws of the group-level effects
#' (the random effects) of one random-effect block of a formula parameter
#' fitted by [JAGS_fit()], for every fitted group: the coefficients that
#' prediction ([JAGS_evaluate_formula()], [JAGS_predict_formula()]) multiplies
#' by the design of the block ([JAGS_formula_design_matrix()]).
#'
#' @param fit a fitted object returned by [JAGS_fit()] with a formula for
#' \code{parameter}, or posterior draws carrying its formula design
#' ([JAGS_formula_draws()]).
#' @param parameter name of the formula parameter.
#' @param block name of a random-effect block of the formula (see
#' [JAGS_formula()] for the names of the blocks).
#' @param scale scale of the continuous predictors that the fit standardized
#' (\code{formula_scale_list} of [JAGS_fit()]): \code{"original"} for the
#' effects that multiply the design of the predictors as they are in the data,
#' as \code{lme4::ranef()} reports them, or \code{"fitted"} for the effects that
#' multiply the design of the standardized predictors. The two are equal for a
#' block without a standardized predictor.
#'
#' @details The effects are in the units of the linear predictor: they include
#' the SD multipliers (\code{multiply_by}) and the variance allocation of the
#' block, as prediction does. They are the monitored coefficients of the block,
#' or else its latent effects times their SDs (and the Cholesky factor of their
#' correlation); see [random_monitor()]. On the original scale, the effects of
#' a group are the fitted-scale ones transformed by the map of the block's
#' coefficients to the original predictor scale, so that the original-scale
#' design times them equals the fitted-scale design times the fitted-scale
#' effects (the effect of the intercept column is the deviation of the group at
#' zero of the original predictors).
#'
#' The fitted groups are the levels of the grouping factor with fitting rows,
#' and all declared levels of a block with a known group covariance. Declared
#' levels without fitting rows, which prediction treats as new levels, are left
#' out.
#'
#' The effects are unavailable, with a condition of class
#' \code{BayesTools_group_effects_unavailable} (parent
#' \code{BayesTools_prediction_unavailable}) and the fields \code{reason},
#' \code{block} and \code{structure}, for a block with a structured covariance
#' (\code{cs()}, \code{hcs()}, \code{ar1()}, \code{har()}, \code{car()};
#' reason \code{"structured_block"}) and for a block whose SDs differ by row
#' (a row-indexed SD source; reason \code{"row_indexed_sd_source"}); use the
#' contributions of [JAGS_predict_formula()] with \code{blocks} and
#' \code{components = TRUE} for them. Draws in which the effects are undefined
#' (\code{NA}, such as supplied draws with a missing coefficient or latent
#' effect of the block) stop with the same class and reason
#' \code{"undefined_draws"}. A fit whose draws hold neither the
#' coefficients nor the latent effects of the block, or that marginalized the
#' block, stops with class \code{BayesTools_refit_monitoring}. A block whose
#' design has no original-scale representation in its own columns, or whose
#' map to the original predictor scale is not uniquely determined, has no
#' original-scale effects: it stops with class
#' \code{BayesTools_formula_transform_unavailable} and reason
#' \code{"original_scale_not_representable"} or
#' \code{"original_scale_not_identified"}. The same class with reason
#' \code{"nonfinite_transform"} refuses original-scale effects that the map
#' takes outside the range of double precision (a nonzero effect that would
#' underflow to zero or an effect that would overflow); the fitted-scale
#' effects (\code{scale = "fitted"}) remain available.
#'
#' @return An array of groups by coefficients by posterior draws, with the
#' labels of the fitted groups and the names of the block's columns (as
#' [JAGS_formula_design_matrix()] names them) as its first two dimnames.
#'
#' @examples
#' \donttest{
#' # a linear mixed model with a standardized slope
#' set.seed(1)
#' data <- data.frame(
#'   x = rnorm(60, 10, 2),
#'   g = factor(rep(1:6, each = 10))
#' )
#' data$y <- 1 + 0.3 * data$x + rnorm(6)[data$g] + rnorm(60)
#' fit <- JAGS_fit(
#'   model_syntax = "model{ for(i in 1:N){ y[i] ~ dnorm(mu[i], 1 / pow(sigma, 2)) } }",
#'   data = list(y = data$y, N = nrow(data)),
#'   prior_list = list(sigma = prior("invgamma", list(1, 1))),
#'   formula_list = list(mu = ~ x + (1 + x | g)),
#'   formula_data_list = list(mu = data),
#'   formula_prior_list = list(mu = list(
#'     intercept = prior("normal", list(0, 10)),
#'     x         = prior("normal", list(0, 1))
#'   )),
#'   formula_random_prior_list = list(mu = prior_random(
#'     sd = prior("normal", list(0, 1), list(0, Inf))
#'   )),
#'   formula_scale_list = list(mu = list(x = TRUE)),
#'   chains = 2, adapt = 500, burnin = 500, sample = 1000
#' )
#'
#' # groups x coefficients x draws, on the scale of x
#' effects <- JAGS_formula_group_effects(fit, parameter = "mu", block = "g")
#' dim(effects)
#' apply(effects, c(1, 2), mean)
#' }
#'
#' @seealso [JAGS_formula_design_matrix()] [JAGS_predict_formula()]
#' @export
JAGS_formula_group_effects <- function(fit, parameter, block,
                                       scale = c("original", "fitted")){

  check_char(parameter, "parameter", allow_NA = FALSE)
  .bt_check_jags_node_name(parameter, "parameter")
  check_char(block, "block", allow_NA = FALSE)
  scale <- match.arg(scale)
  fitted_design <- .bt_JAGS_evaluate_formula_design(
    fit, parameter, context = "JAGS_formula_group_effects()")
  random_term <- .bt_formula_design_random_block(fitted_design, block)
  .bt_formula_group_effects_check_block(random_term)
  prior_list <- .bt_JAGS_evaluate_formula_resolve_inputs(
    fit = fit,
    formula = NULL,
    parameter = parameter,
    data = NULL,
    prior_list = NULL,
    fitted_design = fitted_design
  )$prior_list

  # the coefficients prediction forms for the block (draws x groups per column)
  posterior <- as.matrix(.fit_to_posterior(fit))
  .bt_JAGS_evaluate_formula_validate_posterior_names(posterior)
  posterior <- .bt_random_effect_materialize_sd_multipliers(
    posterior, fitted_design, prior_list, list(random_term))
  coefficients <- .bt_random_effect_group_coefficient_draws(
    random_term = random_term,
    posterior = posterior,
    prior_list = prior_list
  )
  if(is.null(coefficients)){
    .bt_stop_refit_required(
      "The group-level effects of random-effect block '", block,
      "' cannot be reconstructed from the posterior samples. Refit with ",
      "random_monitor(latent = TRUE) or random_monitor(coefficients = TRUE) ",
      "for that random-effect block.",
      class = "BayesTools_refit_monitoring"
    )
  }
  groups <- setdiff(
    seq_along(random_term$group_levels),
    .bt_random_effect_prediction_unobserved_groups(random_term)
  )
  coefficients <- lapply(coefficients, function(column) column[, groups, drop = FALSE])

  # undefined draws (hand-supplied draws with a missing coefficient, latent
  # effect) are refused, never returned or replaced by zero
  undefined <- Reduce(`|`, lapply(coefficients, function(column) rowSums(is.na(column)) > 0L))
  if(any(undefined)){
    .bt_stop_group_effects_unavailable(
      paste0(
        "Group-level effects of random-effect block '", block, "' are ",
        "unavailable: they are undefined (NA) in ", sum(undefined), " of ",
        length(undefined), " posterior draws, whose values of the block's ",
        "coefficients or latent effects are missing."
      ),
      reason = "undefined_draws",
      random_term = random_term
    )
  }

  if(identical(scale, "original")){
    coefficients <- .bt_formula_group_effects_unscale(
      coefficients, random_term, fitted_design, parameter)
  }

  effects <- array(
    NA_real_,
    dim = c(length(groups), length(coefficients), nrow(posterior)),
    dimnames = list(
      as.character(random_term$group_labels[groups]),
      random_term$raw_column_names,
      NULL
    )
  )
  for(column in seq_along(coefficients)){
    effects[, column, ] <- t(coefficients[[column]])
  }

  effects
}

# Stops with the condition of the group effects of a block that are
# unavailable (class BayesTools_group_effects_unavailable).
.bt_stop_group_effects_unavailable <- function(message, reason, random_term){

  stop(errorCondition(
    message = message,
    call = NULL,
    class = c("BayesTools_group_effects_unavailable", "BayesTools_prediction_unavailable"),
    reason = reason,
    block = random_term$block_name,
    structure = .bt_random_effect_structure(
      random_term,
      context = "Random-effect prediction metadata"
    )
  ))
}

# Refuses blocks whose effects are not one coefficient vector per group:
# structured covariances (decision D5: refused until a consumer needs them),
# row-indexed SD sources (the SDs differ by row), and marginalized blocks.
.bt_formula_group_effects_check_block <- function(random_term){

  block <- random_term$block_name
  structure <- .bt_random_effect_structure(
    random_term,
    context = "Random-effect prediction metadata"
  )
  alternative <- paste0(
    " Use JAGS_predict_formula() with 'blocks = \"", block,
    "\"' and 'components = TRUE' for the contributions of the block."
  )
  unavailable <- function(message, reason){
    .bt_stop_group_effects_unavailable(paste0(message, alternative), reason, random_term)
  }
  if(structure %in% c("cs", "hcs", "ar1", "car", "har")){
    unavailable(paste0(
      "Group-level effects of random-effect block '", block, "' are ",
      "unavailable: blocks with a structured covariance ('", structure,
      "') are not supported."
    ), reason = "structured_block")
  }
  if(.bt_random_effect_has_row_indexed_external_sd(random_term)){
    unavailable(paste0(
      "Group-level effects of random-effect block '", block, "' are ",
      "unavailable: its SDs come from the row-indexed source '",
      .bt_random_effect_external_sd_source_label(random_term),
      "' and differ by row."
    ), reason = "row_indexed_sd_source")
  }
  if(identical(.bt_random_effect_term_compile_mode(random_term), "marginalized")){
    .bt_stop_refit_required(
      "Group-level effects of random-effect block '", block, "' are ",
      "unavailable: the block was compiled as marginalized, so the fit has no ",
      "group-level effects. Refit with the block sampled.",
      class = "BayesTools_refit_monitoring"
    )
  }

  invisible(random_term)
}

# The original-scale coefficients b_o = A b_s of each group, with A the map of
# the block's coefficients to the original predictor scale
# (.bt_formula_unscale_design_transform(), X_s = X_o A), which the original
# scale summaries of the block's SDs use too. A block without a standardized
# predictor keeps its coefficients. The refusals of the map keep their class
# and fields.
.bt_formula_group_effects_unscale <- function(coefficients, random_term,
                                              fitted_design, parameter){

  formula_scale <- fitted_design$formula_scale
  scaled <- if(is.list(formula_scale) && length(formula_scale) > 0L){
    .formula_scale_strip_prefix(names(formula_scale), parameter)
  }else{
    character()
  }
  if(!any(all.vars(random_term$term_formula) %in% scaled)){
    return(coefficients)
  }

  spec <- .bt_random_effect_unscale_design_spec(random_term, fitted_design$source_data)
  if(is.null(spec)){
    .bt_stop_refit_required(
      "Random-effect design metadata for block '", random_term$block_name,
      "' lack the design of its original-scale map. Refit the model with ",
      "this version of BayesTools."
    )
  }
  A <- tryCatch(
    .bt_formula_unscale_design_transform(spec, formula_scale, parameter)$matrix,
    BayesTools_formula_transform_unavailable = function(condition){
      if(identical(condition$reason, "original_scale_not_representable")){
        condition$message <- paste0(
          "Group-level effects of random-effect block '", random_term$block_name,
          "' of formula parameter '", parameter, "' are unavailable on the ",
          "original predictor scale: its columns cannot represent the ",
          "original-scale effects. Use 'scale = \"fitted\"'."
        )
      }else if(identical(condition$reason, "original_scale_not_identified")){
        condition$message <- paste0(
          "Group-level effects of random-effect block '", random_term$block_name,
          "' of formula parameter '", parameter, "' are unavailable on the ",
          "original predictor scale: the map of its effects to the original ",
          "predictor scale is not uniquely determined. Use 'scale = \"fitted\"'."
        )
      }
      stop(condition)
    }
  )
  if(!identical(dim(A), rep(length(coefficients), 2L))){
    .bt_stop_refit_required(
      "Random-effect design metadata for block '", random_term$block_name,
      "' disagree with its columns. Refit the model with this version of BayesTools."
    )
  }

  # The map is applied with checked arithmetic: a nonzero product that
  # underflows to zero, or a product or sum that overflows, is a limit of
  # double precision, refused (reason "nonfinite_transform" of the checked
  # product) instead of being returned as a zero or an infinity. Exact zero
  # coefficients (a closed gate) give exact zero products. No extended
  # precision is attempted: the fitted-scale effects remain available.
  not_representable <- paste0(
    "Group-level effects of random-effect block '", random_term$block_name,
    "' of formula parameter '", parameter, "' are unavailable on the ",
    "original predictor scale: the map to the original scale takes an effect ",
    "outside the range of double precision. Use 'scale = \"fitted\"'."
  )
  column_names <- random_term$raw_column_names
  lapply(seq_len(nrow(A)), function(j){
    original <- matrix(0, nrow = nrow(coefficients[[j]]), ncol = ncol(coefficients[[j]]))
    for(k in which(A[j, ] != 0)){
      original <- original + tryCatch(
        .bt_formula_checked_product(
          A[j, k], coefficients[[k]], parameter = parameter,
          target = column_names[j], source = column_names[k], transform = TRUE
        ),
        BayesTools_formula_transform_unavailable = function(condition){
          condition$message <- not_representable
          stop(condition)
        }
      )
    }
    if(any(!is.finite(original))){
      .bt_formula_transform_stop(
        not_representable,
        parameter = parameter, target = column_names[j],
        source = column_names[A[j, ] != 0], reason = "nonfinite_transform"
      )
    }
    original
  })
}

#' @title Formula designs for draws without a fit
#'
#' @description Builds the formula design of a formula parameter exactly as
#' [JAGS_fit()] builds it from its \code{formula_list},
#' \code{formula_data_list}, \code{formula_prior_list}, and the related
#' arguments (through [JAGS_formula()]), with its model \code{data} as
#' \code{model_data}, and attaches it to posterior or
#' prior draws that do not come from such a fit, for example the prior draws
#' of a model that was not fitted. [JAGS_evaluate_formula()] and
#' [JAGS_predict_formula()] evaluate the returned draws through this design as
#' they evaluate a fit: on \code{data} when their \code{data} is \code{NULL},
#' and on new prediction data with the levels, contrasts, and
#' standardization of \code{data}.
#'
#' @param draws posterior or prior draws of the model coordinates: a numeric
#' matrix or data frame with one column per coordinate, named as the fitted
#' coordinates (e.g. \code{mu_intercept}, \code{mu_x}, \code{mu_g[1]}), or an
#' \code{mcmc} or \code{mcmc.list} object (chains are merged). Draws returned
#' by \code{JAGS_formula_draws()} keep their designs, so that the designs of
#' several formula parameters can be attached one after another. Draws that
#' already carry a design of \code{parameter} rebuild it with its fitted
#' coding (see [JAGS_formula()]) and the parameterizations that the top-level
#' mean-centering default gave its random-effect blocks (see
#' [prior_random()]). A rebuild evaluates the existing draws, so the inputs
#' must give the model the draws were fitted with. It checks these against
#' the carried design and stops with an error of class
#' \code{BayesTools_refit_required} when one differs (the exceptions below
#' name their own errors):
#' \itemize{
#' \item the fixed and random-effect design columns and the coding of their
#' variables (codes, factor levels and contrasts, including the contrasts
#' recorded for logical predictors), up to the order of the terms outside a
#' [prior_R2()] budget, and of each random-effect block its grouping
#' variable, group levels in their order, SD sources (an external source by
#' its name, shape, and declared \code{inputs}), correlation settings (fixed
#' correlations with their scale), known covariances of the groups (see
#' [random_group_covariance()]), and covariance structure of a \code{cs()},
#' \code{hcs()}, \code{ar1()}, \code{har()}, or \code{car()} block;
#' \item the multipliers as resolved: the \code{multiply_by} of each fixed
#' coefficient prior and of each random-effect SD (a budget's \code{sigma}
#' for the terms and blocks it owns), where \code{2}, \code{2L}, \code{"2.0"},
#' and a named \code{2} are one multiplier, as are the expressions
#' \code{"2*k"} and \code{"2 * k"}, an omitted one is \code{1}, and a
#' named multiplier reads its scalar from \code{model_data} or a point prior
#' (one that the inputs omit keeps the fitted value; a scalar in place of a
#' sampled parameter, also a \code{model_data} entry named as a column of
#' the draws, differs);
#' \item the fixed values: of a fixed coefficient prior outside the budgets
#' (a number or an expression of numbers and \code{model_data} scalars; a
#' point given by an expression of other parameters is evaluated as supplied) and of a random-effect SD fixed
#' by a point prior, also a value against a sampled prior; and the
#' \code{"log(intercept)"} attribute of \code{formula} (also inside
#' [random_effects_formula()]; an omitted attribute takes the fitted one);
#' \item the standardized predictors with their centres and SDs;
#' \item of each [prior_R2()] budget what binds the draws and what it took
#' from the data: its owned terms (an interaction in any order of its
#' variables) and blocks, the order of its allocation units, of the random
#' children of a term, and of its gated terms, a spike on its total, its
#' kind of total (its own, or the external parameter by name), a fixed share
#' fixed to a point, and the constants the fit took from the data rows and
#' their weights (the metric of each term, the second moments of its blocks,
#' and the log-determinants of a diluted budget);
#' \item the \code{expression()} terms, the random-effect compile modes, the
#' \code{"coding"} attribute of \code{formula}, and the latent layouts and
#' rows of the blocks described below.
#' }
#' Numbers agree within \code{1e-8}: a multiplier, scalar, fixed value, or
#' second moment relatively, a centre and an SD of a predictor in units of
#' its SD, the metric of a budget term by its scales (relatively) and its
#' correlations (absolutely), and a log-determinant by its difference, so
#' that reordered rows and proportionally rescaled weights are accepted.
#' The rest of a budget is not compared: the returned draws carry the fitted
#' budgets, under which they were sampled, whatever priors, hyperparameters,
#' gate action, convention, concentrations, or \code{R2_random(weights = )}
#' the supplied ones have, and the fitted standardization and scalars. A
#' formula without a budget or standardized predictors accepts other rows and
#' another response; a budget or a standardization needs the fitted rows (in
#' any order). Everything else is the
#' caller's: it is rebuilt from the supplied inputs unchecked, such as
#' another prior of a sampled coefficient, SD, or correlation (which the
#' draws hold) or another parameterization. A one-column \code{diag()},
#' \code{us()}, or \code{id()} block may
#' be rebuilt as another of them; \code{id()} names its SD by the structure,
#' so a block rebuilt as \code{id()} or from \code{id()} is evaluated through
#' the monitored coefficients of the block. A block
#' whose SDs are read from the draws per fitted row (a row-shaped
#' [parameter_source()] without \code{values}) also needs \code{data} with the
#' fitted rows in their order (evaluate other rows from the draws with their
#' design and \code{fitted_rows}, see [JAGS_evaluate_formula()]); rows that
#' agree in every column both data sets hold cannot be told apart without
#' their row names, so \code{fitted_rows} is the route for other orders.
#' A rebuilt source with the name, shape,
#' and declared \code{inputs} of a fitted \code{parameter_source(values = )}
#' source of the same block or variance allocation keeps the fitted
#' \code{values} function; the supplied one is not used. Draws without a
#' design have no fitted function: the supplied one is used, and it must be
#' the function the draws were fitted with. The returned draws carry the
#' supplied priors outside the budgets, so bridge sampling them is valid only
#' with the fitted priors
#' (bridge-sample the fit, or give [JAGS_bridgesampling()] the formula inputs
#' with the fit, which compares the priors).
#' A sampled \code{cs()}, \code{hcs()}, \code{ar1()}, \code{har()}, or
#' \code{car()} block keeps the latent layout its draws were sampled with:
#' dense (a standardized latent effect for every group and index level) or
#' group-local (for the observed group and index cells only), whatever layout
#' the supplied parameterization, monitoring, and complexity limits would give
#' a new fit. A block sampled group-local that the inputs finally compile
#' mean-centered or centered (by its own
#' \code{random_block(parameterization = "mean_centered")} request, or by the
#' top-level mean-centering default when the block yields to another block's
#' request; the default otherwise compiles these blocks noncentered, see
#' [prior_random()]), or whose data observe
#' other cells (also a subset of the fitted rows: evaluate or predict other
#' rows from the draws with their design instead), stops with an error of class
#' \code{BayesTools_refit_required}. Draws without a design are compiled from
#' the inputs and can be checked only by the names of their latent cells: the
#' standardized latent effects of such a block that the draws hold must be
#' exactly those of the compiled layout, whether or not the draws hold its
#' monitored random effects, and draws with other ones stop with an error of
#' class \code{BayesTools_refit_required}; they must be the complete export of
#' the fit under the inputs it was compiled with.
#' The \code{expression()} terms of \code{formula} must be those that bridge
#' sampling would match (see [JAGS_bridgesampling()]: the same terms, in order,
#' with the same numeric constants whatever their notation), which are kept as
#' the fit wrote them; other terms stop with the error of
#' [JAGS_bridgesampling()] for supplied formula inputs that do not match the
#' fitted design ("supplied formula-related inputs do not fully match the
#' fitted formula design"): supply the formula the draws were fitted with.
#' A \code{random_effects_compile} that samples a block the carried design
#' marginalized, or the reverse, stops with the error that
#' [JAGS_bridgesampling()] gives for differing random-effect compile
#' metadata, before the formula is compiled.
#' An explicit \code{"coding"} attribute of \code{formula} that does not give
#' the carried coding stops with an error of class
#' \code{BayesTools_formula_transform_unavailable} with reason
#' \code{"coding_mismatch"}.
#' @param data data.frame the formula is fitted to: it determines the factor
#' levels and the standardization of the design.
#' @param model_data optional named list of the JAGS model data of the fit, as
#' the \code{data} argument of [JAGS_fit()]. \code{expression()} terms of
#' \code{formula} may read these data besides \code{data}; the design keeps
#' the data they read, as the fitted design does. The data are also retained
#' for expression-point coefficient dependencies and scalar multiplier/SD
#' sources. Owned point-expression arrays retain their original dimensions
#' independently of prediction-row counts.
#' @inheritParams JAGS_formula
#'
#' @return An \code{mcmc} object of the draws carrying the formula design of
#' \code{parameter} (see [JAGS_formula_design()]) and, when predictors are
#' standardized, its \code{formula_scale}, which [JAGS_evaluate_formula()] and
#' [JAGS_predict_formula()] accept as \code{fit}.
#'
#' @seealso [JAGS_formula()] [JAGS_evaluate_formula()] [JAGS_formula_design()]
#' @export
JAGS_formula_draws <- function(draws, formula, parameter, data, prior_list,
                               formula_scale = NULL, prior_random = NULL,
                               random_effects_compile = NULL,
                               model_data = NULL){

  formula_design <- attr(draws, "formula_design", exact = TRUE)
  formula_scale_info <- attr(draws, "formula_scale", exact = TRUE)
  supplied_priors <- attr(draws, "prior_list", exact = TRUE)
  if(is.list(formula_design)) for(parameter_name in names(formula_design)){
    .bt_validate_formula_design_replay_schema(formula_design[[parameter_name]],
      context = "JAGS_formula_draws() existing declaration carrier")
  }
  if(inherits(draws, "BayesTools_fit")){
    stop(
      "'draws' must be draws without a fit: a fit from JAGS_fit() carries ",
      "the formula designs of its formulas.",
      call. = FALSE
    )
  }
  if(is.data.frame(draws) || inherits(draws, c("mcmc", "mcmc.list"))){
    draws <- as.matrix(draws)
  }
  if(!is.matrix(draws) || !is.numeric(draws)){
    stop(
      "'draws' must be a numeric matrix or data frame, or an 'mcmc' or ",
      "'mcmc.list' object.",
      call. = FALSE
    )
  }
  draw_names <- colnames(draws)
  if(is.null(draw_names) || anyNA(draw_names) || any(!nzchar(draw_names)) ||
     anyDuplicated(draw_names)){
    stop(
      "'draws' must have unique, non-empty column names: the fitted ",
      "coordinates, such as 'mu_intercept'.",
      call. = FALSE
    )
  }

  # the design of JAGS_fit(): JAGS_formula() and the finalized expressions.
  # Draws that carry a design of 'parameter' (stored draws, possibly from
  # BayesTools 0.5.0 or earlier) rebuild that design (its coding, the
  # contrasts of its logical predictors, the parameterizations the
  # top-level mean-centering default gave its blocks, and the latent layouts
  # of its structured blocks), without the notice of a first
  # compilation, with the fitted SD callbacks
  # (.bt_formula_rebuild_fitted_source_values()), and keep their coefficients
  # only if the rebuilt design has the carried columns, their coding, block
  # properties (with the group levels), and expression() terms
  # (.bt_formula_rebuilt_design_check()), the carried standardization, the
  # binding and data constants of the carried R-squared budgets, and the
  # carried multipliers, scalars and fixed values as resolved; it then carries
  # the fitted budgets (.bt_formula_rebuild_fitted_budgets()). The
  # expression() terms are then those the
  # draws were fitted with (a fit saved before wrote the rounded text of the
  # supplied terms). An undeclared top-level random-effect parameterization
  # is read from the carried design
  # (.bt_formula_design_undeclared_parameterization()); a first compilation
  # takes "noncentered".
  carried_design <- if(is.list(formula_design)) formula_design[[parameter]]
  compile <- identity
  rebuild <- NULL
  undeclared_parameterization <- "noncentered"
  if(inherits(carried_design, "BayesTools_formula_design") &&
     inherits(formula, c("formula", "BayesTools_random_effects"))){
    # the log(intercept) flag of the fit, as prediction reads it
    # (.bt_JAGS_evaluate_formula_log_intercept()), on the formula the compiler
    # reads (also inside random_effects_formula()): an omitted attribute takes
    # the fitted flag, another flag is refused
    fitted_log <- carried_design$log_intercept
    compiled_formula <- .bt_formula_random_formula(formula)
    if(inherits(compiled_formula, "formula") && is.logical(fitted_log) && length(fitted_log) == 1L && !is.na(fitted_log)){
      supplied_log <- attr(compiled_formula, "log(intercept)", exact = TRUE)
      if(!is.null(supplied_log) && !identical(isTRUE(supplied_log), fitted_log)) .bt_stop_refit_required(
        "JAGS_formula_draws(): the 'log(intercept)' attribute of 'formula' (", isTRUE(supplied_log), ") is not the ",
        "fitted one (", fitted_log, ") for parameter '", parameter, "', so the draws would be reinterpreted. Supply ",
        "the formula the draws were fitted with.")
      if(is.null(supplied_log) && fitted_log){
        attr(compiled_formula, "log(intercept)") <- TRUE
        if(inherits(formula, "BayesTools_random_effects")) formula$formula <- compiled_formula else formula <- compiled_formula
      }
    }
    rebuild <- .bt_formula_rebuild_state(formula, carried_design, "JAGS_formula_draws()")
    compile <- .bt_without_formula_notice
    undeclared_parameterization <- .bt_formula_design_undeclared_parameterization(carried_design)
  }
  # the priors the draws carry besides those of this formula's terms, and the
  # model data, decide the laws of the multipliers of a diluted budget (as in
  # JAGS_fit(); a rebuild replays the fitted laws)
  own_names <- paste0(parameter, "_", names(prior_list))
  output <- compile(.bt_JAGS_formula_compile(
    formula = formula,
    parameter = parameter,
    data = data,
    prior_list = prior_list,
    formula_scale = formula_scale,
    prior_random = prior_random,
    random_effects_compile = random_effects_compile,
    rebuild = rebuild,
    model_prior_list = if(is.list(supplied_priors)) supplied_priors[setdiff(names(supplied_priors), own_names)],
    undeclared_parameterization = undeclared_parameterization,
    multiplier_data = model_data
  ))
  fitted_constants <- NULL
  if(!is.null(rebuild)){
    output$formula_design <- .bt_formula_rebuild_fitted_source_values(carried_design, output$formula_design)
    .bt_formula_rebuilt_design_check(carried_design, output$formula_design, "JAGS_formula_draws()", formula)
    # and the standardization of its predictors (before the budgets, whose
    # constants it changes): the standardized predictors of the fit, each
    # with its centre within 1e-8 of its SD (a centred predictor has a centre
    # of rounding noise, which other orders of the rows change) and its SD
    # within a relative 1e-8, as numbers (also of a date)
    fitted_scale <- carried_design$formula_scale
    rebuilt_scale <- output$formula_scale
    same_scale <- setequal(names(fitted_scale), names(rebuilt_scale)) &&
      all(vapply(names(fitted_scale), function(predictor){
        fitted <- vapply(fitted_scale[[predictor]][c("mean", "sd")], as.numeric, numeric(1))
        rebuilt <- vapply(rebuilt_scale[[predictor]][c("mean", "sd")], as.numeric, numeric(1))
        all(abs(fitted - rebuilt) <= 1e-8 * max(fitted[["sd"]], rebuilt[["sd"]]))
      }, logical(1)))
    if(!same_scale){
      .bt_stop_refit_required(
        "JAGS_formula_draws(): the supplied 'formula_scale' and data standardize the predictors of '", parameter,
        "' otherwise than the fit (other predictors, centres, or scales), so the coefficients of the draws would ",
        "be reinterpreted. Supply the 'formula_scale' and data the draws were fitted with."
      )
    }
    # its R-squared budgets as they bind the draws, and the multipliers,
    # scalars and fixed values as resolved; the result then carries the
    # fitted budget records, the fitted standardization, and the fitted
    # scalars (for a fitted 'sigma = "k"' rebuilt as the number 2)
    .bt_formula_rebuilt_R2_budget_check(carried_design, output$formula_design, "JAGS_formula_draws()")
    fitted_constants <- .bt_formula_unscale_spec(carried_design$formula_scale)$state_constants
    .bt_formula_rebuilt_scalar_check(
      carried_design, output$formula_design, constants = fitted_constants, model_data = model_data,
      prior_list = c(output$formula_design$prior_list,
                     supplied_priors[setdiff(names(supplied_priors), names(output$formula_design$prior_list))]),
      model_priors = supplied_priors, draw_names = draw_names, context = "JAGS_formula_draws()"
    )
    output$formula_design <- .bt_formula_rebuild_fitted_budgets(carried_design, output$formula_design)
    for(predictor in names(fitted_scale)){
      output$formula_scale[[predictor]][c("mean", "sd")] <- lapply(fitted_scale[[predictor]][c("mean", "sd")], as.numeric)
    }
    spec <- attr(output$formula_scale, "unscale_design", exact = TRUE)
    if(is.list(spec)){
      spec$multipliers <- .bt_formula_compiled_multipliers(output$formula_design)
      attr(output$formula_scale, "unscale_design") <- spec
    }
    output$formula_design$formula_scale <- output$formula_scale
    if(length(carried_design$transformed_terms) > 0L){
      output$formula_design$transformed_terms    <- carried_design$transformed_terms
      output$formula_design$expression_rendering <- carried_design$expression_rendering
    }
    # the expression points keep the generation of the carried owner and, for
    # a fit saved by BayesTools 0.5.0, the text it wrote for them
    # (.bt_formula_point_finalize())
    output$formula_design$point_expression_owner <- carried_design$point_expression_owner
  }
  # the latents of each structured block in the draws are those of its latent
  # layout (of draws without a design: compiled from the supplied inputs,
  # which cannot be checked against a record)
  .bt_random_effect_check_draws_latent_cells(output$formula_design, draw_names, parameter,
                                             "JAGS_formula_draws()")
  formula_design <- if(is.list(formula_design)) formula_design else list()
  formula_design[[parameter]] <- .bt_formula_expression_finalize_design(
    design = output$formula_design,
    formula_data = data,
    model_data = model_data,
    parameter_names = draw_names,
    forbidden_parameters = unique(c(names(formula_design), parameter)),
    context = paste0("JAGS_formula_draws() expression for parameter '", parameter, "'")
  )
  formula_scale_info <- if(is.list(formula_scale_info)) formula_scale_info else list()
  owning_priors <- c(formula_design[[parameter]]$prior_list,
    supplied_priors[setdiff(names(supplied_priors), names(formula_design[[parameter]]$prior_list))])
  formula_design[[parameter]] <- .bt_formula_point_finalize(
    formula_design[[parameter]], owning_priors, data, model_data, draw_names
  )
  # (a rebuild takes the fitted scalars, which the checks found within 1e-8
  # of the supplied ones, and no supplied scalar of 'model_data' that
  # shadows a column of the draws)
  scalar_priors <- owning_priors
  if(!is.null(rebuild)){
    model_data <- c(as.list(fitted_constants),
                    model_data[setdiff(names(model_data), c(names(fitted_constants), draw_names))])
    scalar_priors <- owning_priors[setdiff(names(owning_priors), names(fitted_constants))]
  }
  completed_scale <- .bt_formula_scale_finalize(
    output$formula_scale, design = formula_design[[parameter]],
    prior_list = scalar_priors, model_data = model_data, owner_scope = "fit"
  )
  formula_design[[parameter]]$formula_scale <- completed_scale
  formula_scale_info[[parameter]] <- completed_scale
  # a rebuilt design keeps the record of the nodes that the fitted formula
  # references (JAGS_fit(), .bt_formula_record_referenced_nodes())
  if(!is.null(rebuild) && !is.null(carried_design[["referenced_nodes"]])){
    formula_design[[parameter]][["referenced_nodes"]] <- carried_design[["referenced_nodes"]]
    .bt_formula_design_referenced_nodes(formula_design[[parameter]])
  }

  out <- coda::mcmc(draws)
  attr(out, "prior_list") <- owning_priors
  attr(out, "formula_design") <- formula_design
  if(length(formula_scale_info) > 0L){
    attr(out, "formula_scale") <- formula_scale_info
  }

  out
}
