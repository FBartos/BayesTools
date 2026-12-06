# Scalar expression-point coefficients retain declarations, never caller state.
.bt_formula_numeric_point <- function(prior){

  if(!is.prior.point(prior)) return(NULL)
  location <- prior$parameters[["location"]]
  if(is.numeric(location) && is.null(dim(location)) && length(location) == 1L && is.finite(location)){
    as.numeric(location)
  }else NULL
}

.bt_formula_point_stop <- function(name, reason, detail){

  condition <- structure(list(message = paste0("Expression point '", name,
    "' is unavailable: ", detail, "."), call = NULL, parameter = name,
    reason = reason), class = c("BayesTools_formula_point_unavailable",
      "BayesTools_formula_transform_unavailable", "error", "condition"))
  stop(condition)
}

.bt_formula_point_dimension <- function(prior){

  dimension <- if(.bt_prior_is_factor_family(prior)) .get_prior_factor_levels(prior) else if(is.prior.vector(prior)) prior$parameters[["K"]] else 1L
  if(!is.numeric(dimension) || length(dimension) != 1L || !is.finite(dimension) ||
     dimension < 1L || dimension != floor(dimension)){
    .bt_formula_point_stop("dimension", "malformed_point_state", "the declared coordinate dimension is unavailable")
  }
  as.integer(dimension)
}

.bt_formula_point_finalize <- function(design, prior_list, formula_data,
                                       model_data = NULL,
                                       parameter_names = character()){

  # an owner the design already carries (the design of fitted draws rebuilt by
  # JAGS_formula_draws()) keeps its generation: the owner of a fit saved by
  # BayesTools 0.5.0 (version 1) replays the text that fit wrote
  # (.bt_formula_point_label())
  carried <- design$point_expression_owner
  version <- if(is.list(carried) && identical(carried$version, 1L)) 1L else 2L
  carried_points <- if(identical(version, 1L) && is.list(carried$points)) carried$points else list()
  fixed <- intersect(names(design$prior_list), paste0(design$parameter, "_", design$model_terms))
  targets <- fixed[vapply(design$prior_list[fixed], function(prior){
    is.prior.point(prior) && is.expression(prior$parameters[["location"]])
  }, logical(1))]
  # A state multiplier (`multiply_by`) that names an expression-point
  # parameter is retained like an expression-point coefficient, so the
  # evaluators can replay it when the fit did not monitor it.
  multipliers <- if(is.list(prior_list) && !is.null(names(prior_list))){
    candidates <- .bt_formula_predictor_multiplier_dependencies(design)
    candidates[vapply(candidates, function(name){
      prior <- prior_list[[name]]
      is.prior(prior) && is.prior.point(prior) && is.expression(prior$parameters[["location"]])
    }, logical(1))]
  }else character()
  targets <- unique(c(targets, multipliers))
  if(!length(targets)){
    design$point_expression_owner <- NULL
    return(design)
  }
  if(!is.list(prior_list) || is.null(names(prior_list)) || anyDuplicated(names(prior_list)) ||
     any(!vapply(prior_list, is.prior, logical(1)))){
    .bt_formula_point_stop(design$parameter, "malformed_point_owner", "prior declarations are malformed")
  }
  formula_data <- .bt_formula_expression_data_list(formula_data, "Expression point data")
  model_data <- .bt_formula_expression_data_list(model_data, "Expression point data")
  for(source in list(formula_data, model_data)){
    if(length(source) && (is.null(names(source)) || anyNA(names(source)) ||
       any(!nzchar(names(source))) || anyDuplicated(names(source)))){
      .bt_formula_point_stop(design$parameter, "malformed_point_data", "owned data must have unique nonempty names")
    }
  }
  data <- formula_data
  data[setdiff(names(model_data), names(data))] <- model_data[setdiff(names(model_data), names(data))]
  parameters <- unique(c(names(prior_list), .bt_parameter_coordinates_base(parameter_names)))
  points <- list()
  retained <- character()
  needed_data <- character()
  pending <- targets
  while(length(pending)){
    name <- pending[[1L]]
    pending <- pending[-1L]
    if(name %in% retained) next
    retained <- c(retained, name)
    prior <- prior_list[[name]]
    if(is.null(prior)) next
    if(!is.prior.point(prior) || !is.expression(prior$parameters[["location"]])) next
    location <- prior$parameters[["location"]]
    if(length(location) != 1L){
      .bt_formula_point_stop(name, "malformed_point_declaration", "the location must contain one expression")
    }
    original <- location[[1L]]
    dependencies <- setdiff(.bt_formula_expression_symbols(original), "i")
    overlap <- intersect(dependencies, intersect(names(data), parameters))
    if(length(overlap)) .bt_formula_point_stop(name, "contradictory_point_owner",
      "a parent is declared as both data and a parameter")
    # the text of the location in the model of the owner's generation
    # ('label'), as R's parse of it in version 1 and with its constants as
    # JAGS reads them in version 2 ('parsed'). A location whose written text
    # lost a nested 'expression(' (.bt_prior_expression_text_changed()) is
    # another expression in the JAGS model than the call declared here, with
    # other parents: it has no replay, as in BayesTools 0.5.0, where the
    # declared call was no replayable expression.
    spec <- if(.bt_prior_expression_text_changed(original)){
      simpleError("the text written into the JAGS model drops the nested 'expression(' of the location")
    }else tryCatch(.bt_formula_expression_specs(
      list(.bt_formula_point_label(original, version, carried_points[[name]])),
      names(data), parameters, allow_unresolved = TRUE,
      jags_constants = identical(version, 2L))[[1L]], error = identity)
    reason <- detail <- NULL
    if(inherits(spec, "error")){
      reason <- "unsupported_point_expression"
      detail <- conditionMessage(spec)
      spec <- NULL
    }else if("i" %in% .bt_formula_expression_symbols(spec$parsed)){
      reason <- "unsupported_point_row_index"
      detail <- "loop index 'i' has no scalar coefficient replay"
    }else if(length(spec$unresolved_dependencies)){
      reason <- "unresolved_point_parent"
      detail <- paste0("undeclared parent ", paste(spec$unresolved_dependencies, collapse = ", "))
    }
    points[[name]] <- list(location = original, spec = spec, reason = reason, detail = detail,
      parameter_dependencies = intersect(dependencies, parameters))
    needed_data <- union(needed_data, intersect(dependencies, names(data)))
    pending <- union(pending, intersect(dependencies, parameters))
  }
  data <- data[needed_data]
  for(name in intersect(needed_data, intersect(names(formula_data), names(model_data)))){
    if(!identical(formula_data[[name]], model_data[[name]])){
      .bt_formula_point_stop(name, "contradictory_point_data", "formula and model data disagree")
    }
  }
  for(name in names(data)){
    value <- data[[name]]
    if((!is.numeric(value) && !is.logical(value)) || anyNA(value) || any(!is.finite(value))){
      .bt_formula_point_stop(name, "malformed_point_data", "owned data must be finite numeric or logical values")
    }
  }
  design$point_expression_owner <- list(version = version, targets = targets,
    points = points, prior_list = prior_list[intersect(retained, names(prior_list))],
    data = data, extra_parents = setdiff(retained, names(prior_list)))
  design
}

# The text the spec of an expression point 'location' is built from in an
# owner of 'version': the text its fit wrote into the JAGS model. Version 2:
# the exact text (.bt_prior_expression_text()). Version 1, the owner of a fit
# saved by BayesTools 0.5.0, which wrote the deparse() text of the location
# (15 significant digits, in the notation options(scipen) chose): the label of
# 'carried_point', the point a carried version-1 owner holds for the same
# location, which is the fitted text; otherwise the deparse() text as 0.5.0
# wrote it (the one place where R builds that text).
.bt_formula_point_label <- function(location, version, carried_point = NULL){

  if(identical(version, 2L)){
    return(.bt_prior_expression_text(location))
  }
  if(is.list(carried_point) && identical(carried_point$location, location) &&
     is.list(carried_point$spec)){
    label <- carried_point$spec$label
    if(is.character(label) && length(label) == 1L && !is.na(label)){
      return(label)
    }
  }
  .bt_formula_expression_label(location)
}

#' @title Finalize formula designs built outside JAGS_fit()
#'
#' @description Completes the \code{formula_design} and \code{formula_scale}
#' returned by [JAGS_formula()] in the way [JAGS_fit()] does before it stores
#' them in a fit. The functions let a caller rebuild the formula design of a
#' fitted model outside \code{JAGS_fit()}, for example to replace the design
#' stored with a fit.
#'
#' @details [JAGS_formula()] returns a fresh design and scale. \code{JAGS_fit()}
#' completes them for each formula parameter in this order: first
#' \code{JAGS_formula_point_finalize()} and the finalization of the
#' \code{expression()} terms of the design, then the JAGS data generated by
#' all the formulas are merged into the model data, and, in a second loop over
#' the formula parameters, \code{JAGS_formula_scale_finalize()} completes the
#' scale with that merged model data. The completed scale is stored both as
#' the \code{formula_scale} of the parameter and as the \code{formula_scale}
#' element of its finalized design.
#'
#' The finalization of the \code{expression()} terms and the merge of the
#' formula-generated data are not exported. A design rebuilt with these two
#' functions alone does not carry the finalization of its \code{expression()}
#' terms, and the scale is completed with the \code{model_data} that is
#' supplied, without the data generated by the formulas.
#'
#' \code{JAGS_formula_point_finalize()} retains, for each fixed coefficient with
#' an \code{expression()} point prior and for each \code{expression()} point
#' prior named by a \code{multiply_by} attribute of the design, the expression,
#' the text the model writes for it into JAGS, the parent priors it reads, and
#' the data it reads, in the \code{point_expression_owner} element of the
#' design. When a fit did not monitor such a coefficient, R evaluates that text
#' with the numeric constants JAGS reads from it. An expression that nests
#' \code{expression()} is an exception: the text written into JAGS drops the
#' nested call, so R does not evaluate the expression and only a monitored
#' coefficient is available. A \code{design} that already
#' carries the owner of a fit saved by BayesTools 0.5.0, whose model has the
#' \code{deparse()} text of the expressions (15 significant digits), gets an
#' owner of that generation, which keeps the carried text of an expression it
#' holds. A design without such a coefficient or multiplier is returned
#' without an owner.
#' Malformed or contradictory declarations stop with an error of class
#' \code{BayesTools_formula_point_unavailable} (also
#' \code{BayesTools_formula_transform_unavailable}) whose field \code{reason}
#' names the cause.
#'
#' \code{JAGS_formula_scale_finalize()} resolves the scalar states that the
#' multipliers and standard deviations of the design need from the point
#' coefficients of the scale, the point priors in \code{prior_list}, the
#' scalars in \code{model_data}, and the constants the scale already holds, and
#' marks the scale as complete for \code{owner_scope}. Contradictory sources of
#' one state stop with an error of class
#' \code{BayesTools_formula_transform_unavailable} (field \code{reason}
#' \code{"contradictory_state_constants"}), and a scale without its
#' declarations stops with an error of class \code{BayesTools_refit_required}.
#'
#' @param design the \code{formula_design} element returned by
#' [JAGS_formula()]. For \code{JAGS_formula_scale_finalize()}, \code{NULL} or
#' the finalized design of the parameter, which supplies the parameter name and
#' the random-effect standard deviations whose scalar states are resolved.
#' @param prior_list a named list of the priors of the model: the
#' \code{prior_list} returned by [JAGS_formula()] combined with the other
#' priors of the model, as [JAGS_fit()] combines them. Expression-point
#' coefficients can read the priors in this list.
#' @param formula_data \code{NULL}, a data frame, or a named list: the data the
#' formula was evaluated on (the element of \code{formula_data_list} of
#' [JAGS_fit()] for the parameter).
#' @param model_data \code{NULL} or a named list: the JAGS data of the model
#' ([JAGS_fit()] argument \code{data}), which expressions and scalar states can
#' read.
#' @param parameter_names a character vector of the names of the model
#' coordinates (for example [JAGS_parameter_names()] of a fit) that expressions
#' can read.
#'
#' @return \code{JAGS_formula_point_finalize()} returns \code{design}, with the
#' \code{point_expression_owner} element when it has expression-point
#' coefficients.
#'
#' @seealso [JAGS_formula()] [JAGS_fit()] [JAGS_formula_design()]
#'
#' @examples
#' data <- data.frame(x = c(-1, 0, 1, 2, 4))
#' prior_list <- list(
#'   intercept = prior("normal", list(0, 1)),
#'   x         = prior("normal", list(0, 1))
#' )
#' formula <- JAGS_formula(~ x, "mu", data, prior_list, formula_scale = TRUE)
#'
#' design <- JAGS_formula_point_finalize(
#'   formula$formula_design, formula$prior_list, data
#' )
#' scale <- JAGS_formula_scale_finalize(
#'   formula$formula_scale, design, formula$prior_list
#' )
#' attr(scale, "unscale_design")$complete
#'
#' @export
JAGS_formula_point_finalize <- function(design, prior_list, formula_data,
                                        model_data = NULL,
                                        parameter_names = character()){

  .bt_formula_finalize_design_check(design)
  check_list(prior_list, "prior_list")
  if(!is.null(formula_data) && !is.list(formula_data)){
    stop("The 'formula_data' argument must be NULL, a data frame, or a named list.",
         call. = FALSE)
  }
  check_list(model_data, "model_data", allow_NULL = TRUE)
  check_char(parameter_names, "parameter_names", check_length = 0,
             allow_NULL = TRUE, allow_NA = FALSE)
  if(is.null(parameter_names)) parameter_names <- character()

  .bt_formula_point_finalize(design, prior_list, formula_data, model_data,
                             parameter_names)
}

.bt_formula_finalize_design_check <- function(design, allow_NULL = FALSE){

  if(allow_NULL && is.null(design)) return(invisible(TRUE))
  if(!inherits(design, "BayesTools_formula_design")){
    stop("The 'design' argument must be a formula design returned by 'JAGS_formula()'",
         if(allow_NULL) " or NULL", ".", call. = FALSE)
  }

  invisible(TRUE)
}

.bt_formula_point_owner <- function(design, name){

  owner <- design$point_expression_owner
  if(is.null(owner)){
    .bt_stop_refit_required("Expression-point formula declarations are missing. Refit the model with this version of BayesTools.")
  }
  if(!is.list(owner) || !(identical(owner$version, 1L) || identical(owner$version, 2L)) ||
     !identical(names(owner), c("version", "targets", "points", "prior_list", "data", "extra_parents")) ||
     !is.character(owner$targets) || !is.list(owner$points) ||
     !is.list(owner$prior_list) || !is.list(owner$data) ||
     !is.character(owner$extra_parents) ||
     !name %in% names(owner$points)){
    .bt_formula_point_stop(name, "malformed_point_owner", "the retained expression owner is malformed")
  }
  for(point_name in names(owner$points)){
    prior <- owner$prior_list[[point_name]]
    point <- owner$points[[point_name]]
    if(!is.prior.point(prior) || !is.expression(prior$parameters[["location"]]) ||
       length(prior$parameters[["location"]]) != 1L ||
       !identical(prior$parameters[["location"]][[1L]], point$location)){
      .bt_formula_point_stop(point_name, "contradictory_point_owner", "the retained location disagrees with its declaration")
    }
  }
  .bt_validate_once("formula_point_owner", owner, function(){
    # the owned data and the declared parameters stay disjoint, as the
    # finalizer declares them
    declared <- c(names(owner$prior_list), owner$extra_parents)
    both <- intersect(names(owner$data), declared)
    if(length(both)){
      .bt_formula_point_stop(both[[1L]], "contradictory_point_owner", "a parent is declared as both data and a parameter")
    }
    for(point_name in names(owner$points)){
      point <- owner$points[[point_name]]
      if(!is.list(point) || !is.character(point$parameter_dependencies)){
        .bt_formula_point_stop(point_name, "malformed_point_owner", "the replay declaration is malformed")
      }
      if(!is.null(point$spec)){
        # the stored spec is the location's in the owner's generation
        # (.bt_formula_point_checked_call()); the symbols and dependencies
        # are those of the call R replays, which names the symbols of the
        # location (a location whose written text names others has no spec)
        validated <- tryCatch(.bt_formula_point_checked_call(point, owner$version),
                              error = identity)
        if(is.null(validated) || inherits(validated, "error") ||
           .bt_prior_expression_text_changed(point$location) ||
           !identical(.bt_formula_expression_symbols(validated),
             .bt_formula_expression_symbols(point$location))){
          .bt_formula_point_stop(point_name, "malformed_point_owner", "the replay AST disagrees with its location declaration")
        }
        dependencies <- setdiff(.bt_formula_expression_symbols(validated), "i")
        if(!identical(dependencies, point$spec$dependencies) ||
           !setequal(point$parameter_dependencies, point$spec$parameter_dependencies) ||
           any(!point$spec$data_dependencies %in% names(owner$data))){
          .bt_formula_point_stop(point_name, "malformed_point_owner", "the replay dependency declaration is malformed")
        }
        if(any(point$spec$parameter_dependencies %in% names(owner$data)) ||
           any(point$spec$data_dependencies %in% declared)){
          .bt_formula_point_stop(point_name, "contradictory_point_owner", "a parent is declared as both data and a parameter")
        }
      }else if(!identical(point$reason, "unsupported_point_expression")){
        .bt_formula_point_stop(point_name, "malformed_point_owner", "an unavailable replay declaration lacks its syntax reason")
      }
    }
    for(data_name in names(owner$data)){
      value <- owner$data[[data_name]]
      if((!is.numeric(value) && !is.logical(value)) || anyNA(value) || any(!is.finite(value))){
        .bt_formula_point_stop(data_name, "malformed_point_data", "owned replay data must remain finite")
      }
    }
  })
  owner
}

# The call of an expression point 'location' that a version-2 owner stores in
# the 'parsed' of its spec: the text written into the JAGS model for the
# location (.bt_prior_expression_text()), with its numeric constants as JAGS
# reads them (.bt_parse_formula_expression()).
.bt_formula_point_parse <- function(location){

  .bt_parse_formula_expression(.bt_prior_expression_text(location), jags_constants = TRUE)
}

# The call R replays for a 'point' of an owner of 'version' (its label with the
# constants JAGS reads from it), or NULL when the stored spec of the point is
# not the one that generation builds for its location. Version 2: the stored
# call is that of the location (.bt_formula_point_parse()) and of the label.
# Version 1: the label is a deparse() text of the location
# (.bt_formula_point_label_written()), and the stored call, R's parse of the
# label on the machine that wrote it, has the structure of the replay call:
# with its numeric constants replaced by the doubles JAGS reads from the
# label it is that call. R's doubles are not compared: R's parser does not
# round long digit strings alike on all platforms.
.bt_formula_point_checked_call <- function(point, version){

  spec <- point$spec
  label <- spec$label
  if(!is.character(label) || length(label) != 1L || is.na(label)){
    return(NULL)
  }
  replay <- .bt_parse_formula_expression(label, jags_constants = TRUE)
  if(identical(version, 2L)){
    written <- .bt_formula_point_parse(point$location)
    return(if(identical(written, spec$parsed) && identical(replay, spec$parsed)) replay)
  }
  stored <- spec$parsed
  if(!.bt_formula_point_label_written(label, point$location) ||
     !(is.language(stored) || is.numeric(stored))){
    return(NULL)
  }
  tokens <- .bt_formula_expression_tokens(label)
  stored <- .bt_formula_expression_jags_constants(stored, tokens$value[tokens$token == "NUM_CONST"])
  if(identical(stored, replay)) replay
}

# Whether 'label' is a deparse() text of the expression point 'location', as
# BayesTools 0.5.0 wrote the label of a version-1 owner: it has the tokens of
# the deparse() text of the location, the text of each token that is not a
# numeric constant, and numeric constants that are 15-significant-digit texts
# of the constants of the location. The session that wrote the label chose
# the notation of each constant (options(scipen)), and R's number formatter
# can write the last of the 15 digits differently in the two notations and on
# platforms with another long double. So each constant, as JAGS reads it from
# the label, is compared with the constant of the location (the double JAGS
# reads from its exact text, .bt_prior_expression_text(), which has the same
# constants in the same order and which no option of the reading session
# changes), within two units of the fifteenth significant digit of that
# constant (a 15-digit text is within one), which is at most 2e-14 of the
# constant; which of the texts within that precision the fit wrote is not
# checked, the replay reads the stored one. A constant JAGS reads as no number
# (2L) keeps its text.
.bt_formula_point_label_written <- function(label, location){

  stored <- .bt_formula_expression_tokens(label)
  written <- .bt_formula_expression_tokens(.bt_formula_expression_label(location))
  exact <- .bt_formula_expression_tokens(.bt_prior_expression_text(location))
  if(is.null(stored) || is.null(written) || is.null(exact) || !identical(stored$token, written$token)){
    return(FALSE)
  }
  constant <- stored$token == "NUM_CONST"
  declared <- rep.int(NA_real_, length(constant))
  if(sum(constant) != sum(exact$token == "NUM_CONST")){
    return(FALSE)
  }
  declared[constant] <- exact$value[exact$token == "NUM_CONST"]
  read <- !is.na(stored$value) & !is.na(declared)
  magnitude <- abs(declared[read])
  # the decade of each constant, the largest power of ten whose double is at
  # most the constant (log10() rounds a constant just below a power of ten up
  # to it; the double nearest a power of ten counts in that decade also when
  # it lies below the decimal power), and one unit of its fifteenth
  # significant digit (0 for 0 and where the unit underflows: the smallest
  # subnormal constants are compared exactly)
  decade <- floor(log10(magnitude))
  decade <- decade - (10^decade > magnitude)
  unit <- 10^(decade - 14)

  identical(stored$text[!read], written$text[!read]) &&
    isTRUE(all(abs(stored$value[read] - declared[read]) <= 2 * unit))
}

# The spec R replays a point from: R evaluates the text the fit wrote into the
# JAGS model for the location, with the numeric constants JAGS read from it. A
# version-2 owner stores that call. The fit of a version-1 owner (BayesTools
# 0.5.0) wrote the deparse() text of the location (15 significant digits), its
# stored label, whose call with the constants JAGS read from it is derived
# here; the stored object is not rewritten. Fits of the unreleased builds
# between #159 and version 2 wrote the exact text but hold a version-1 owner:
# they replay as version 1 (unreleased builds are not a compatibility target).
.bt_formula_point_replay_spec <- function(owner, spec){

  if(identical(owner$version, 1L)){
    spec$parsed <- .bt_parse_formula_expression(spec$label, jags_constants = TRUE)
  }
  spec
}

.bt_formula_point_values <- function(name, prior, design = NULL, samples = NULL,
                                     parameters = NULL, n_draws = 1L,
                                     n_values = 1L, recompute = FALSE){

  literal <- .bt_formula_numeric_point(prior)
  if(!is.null(literal)) return(matrix(literal, n_draws, n_values))
  if(!is.expression(prior$parameters[["location"]])){
    .bt_formula_point_stop(name, "malformed_point_declaration", "the location is neither a finite scalar nor a single expression")
  }
  owner <- .bt_formula_point_owner(design, name)
  if(length(prior$parameters[["location"]]) != 1L ||
     !identical(prior$parameters[["location"]][[1L]], owner$points[[name]]$location)){
    .bt_formula_point_stop(name, "contradictory_point_owner", "the coefficient declaration disagrees with its retained owner")
  }
  # JAGS computes with the owned data as doubles: integer and logical data
  # are converted (keeping their dimensions), the stored owner is not
  data <- lapply(owner$data, function(value){
    storage.mode(value) <- "double"
    value
  })
  context <- paste0("Expression point '", name, "'")
  monitor <- function(parameter){
    sample_names <- .bt_formula_expression_sample_names(samples)
    if(!parameter %in% sample_names &&
       !any(startsWith(sample_names, paste0(parameter, "["))) &&
       is.null(parameters[[parameter]])) return(NULL)
    draws <- tryCatch(.bt_formula_expression_parameter_draws(samples, parameters, parameter, n_draws, context), error = identity)
    if(inherits(draws, "error")) .bt_formula_point_stop(parameter, "malformed_point_state", conditionMessage(draws))
    indexed <- inherits(draws, "BayesTools_formula_expression_indexed_draws")
    if(indexed){
      declaration <- owner$prior_list[[parameter]]
      if(.bt_prior_is_factor_family(declaration) || is.prior.vector(declaration)){
        draws$size <- .bt_formula_point_dimension(declaration)
        if(any(draws$indices > draws$size)) .bt_formula_point_stop(parameter,
          "malformed_point_state", "supplied indices exceed the declared coordinate dimension")
      }
      if(any(!is.finite(draws$values))) .bt_formula_point_stop(parameter,
        "nonfinite_point_state", "supplied coordinates must be finite")
    }
    values <- lapply(seq_len(n_draws), function(draw){
      .bt_formula_expression_parameter_value(draws, draw)
    })
    declaration <- owner$prior_list[[parameter]]
    if(!indexed && (.bt_prior_is_factor_family(declaration) || is.prior.vector(declaration)) &&
       any(lengths(values) != .bt_formula_point_dimension(declaration))){
      .bt_formula_point_stop(parameter, "malformed_point_state", "supplied values disagree with the declared coordinate dimension")
    }
    if(!indexed && any(vapply(values, function(value) !is.numeric(value) || any(!is.finite(value)), logical(1)))){
      .bt_formula_point_stop(parameter, "nonfinite_point_state", "supplied values must be finite numeric values")
    }
    values
  }
  resolve <- function(parameter, path = character(), prefer_replay = FALSE){
    if(parameter %in% path){
      .bt_formula_point_stop(parameter, "cyclic_point_parent", "declared parents contain a cycle")
    }
    declaration <- owner$prior_list[[parameter]]
    fixed <- .bt_formula_numeric_point(declaration)
    if(!is.null(fixed)) return(rep(list(rep(fixed, .bt_formula_point_dimension(declaration))), n_draws))
    point <- owner$points[[parameter]]
    if(!prefer_replay || is.null(point)){
      supplied <- monitor(parameter)
      if(!is.null(supplied)) return(supplied)
    }
    if(is.null(point)){
      .bt_formula_point_stop(parameter, "missing_point_parent", "its declared source has no supplied coordinate")
    }
    replay <- function(){
      if(!is.null(point$reason)) .bt_formula_point_stop(parameter, point$reason, point$detail)
      spec <- .bt_formula_point_replay_spec(owner, point$spec)
      parents <- lapply(spec$parameter_dependencies, function(parent){
        resolve(parent, c(path, parameter), prefer_replay)
      })
      names(parents) <- spec$parameter_dependencies
      lapply(seq_len(n_draws), function(draw){
        values <- lapply(parents, `[[`, draw)
        value <- tryCatch(.bt_formula_expression_eval(spec, data, 1L,
          values, context, mode = "point"), error = identity)
        if(inherits(value, "error")){
          if(inherits(value, "BayesTools_formula_point_unavailable")) stop(value)
          .bt_formula_point_stop(parameter, "point_expression_evaluation", conditionMessage(value))
        }
        rep(value, .bt_formula_point_dimension(declaration))
      })
    }
    result <- tryCatch(replay(), BayesTools_formula_point_unavailable = identity)
    if(inherits(result, "BayesTools_formula_point_unavailable")){
      if(prefer_replay && length(path) > 0L && identical(result$reason, "missing_point_parent")){
        supplied <- monitor(parameter)
        if(!is.null(supplied)) return(supplied)
      }
      stop(result)
    }
    result
  }
  values <- resolve(name, prefer_replay = recompute)
  if(any(lengths(values) != n_values) && any(lengths(values) != 1L)){
    .bt_formula_point_stop(name, "nonscalar_point_expression", "the coefficient result must be scalar")
  }
  output <- do.call(rbind, lapply(values, function(value){
    if(length(value) == 1L) rep(value, n_values) else value
  }))
  matrix(output, n_draws, n_values)
}

.bt_formula_point_index <- function(x, ...){

  indices <- list(...)
  if(!is.null(dim(x)) && length(dim(x)) != length(indices)){
    .bt_formula_point_stop("index", "point_data_shape", "one index is required for every owned array dimension")
  }
  if(length(indices) != 1L){
    return(tryCatch(.bt_formula_expression_index(x, ...), error = function(e){
      .bt_formula_point_stop("index", "invalid_point_index", conditionMessage(e))
    }))
  }
  index <- indices[[1L]]
  if(!is.numeric(index) || !is.null(dim(index)) || !length(index) ||
     any(!is.finite(index)) || any(index <= 0 | index != floor(index) | index > length(x))){
    .bt_formula_point_stop("index", "invalid_point_index", "indices must be finite positive integers within their declared dimensions")
  }
  value <- x[index]
  if(anyNA(value)) .bt_formula_point_stop("index", "missing_point_coordinate", "an indexed parameter coordinate is unavailable")
  value
}

.bt_dnode_point_expression <- function(name, prior, design){

  owner <- .bt_formula_point_owner(design, name)
  point <- owner$points[[name]]
  n_values <- if(is.prior.factor(prior)) .get_prior_factor_levels(prior) else 1L
  coordinates <- if(n_values > 1L) paste0(name, "[", seq_len(n_values), "]") else name
  .bt_deterministic_node("point_expression", name, coordinates,
    dependencies = point$parameter_dependencies,
    parameter = design$parameter,
    spec = list(prior = prior, design = list(point_expression_owner = owner), n_values = n_values,
      syntax = if(is.prior.factor(prior)) .JAGS_prior.factor(prior, name) else .JAGS_prior.simple(prior, name)))
}

.bt_dnode_point_expression_evaluate <- function(node, lookup){

  .bt_formula_point_values(node$node, node$spec$prior,
    design = node$spec$design, samples = lookup$draws, n_draws = lookup$n,
    n_values = node$spec$n_values, recompute = TRUE)
}
