# Exact fixed-formula predictor dependencies and update bases.

#' Fitted-formula coordinate dependencies
#'
#' @description
#' `JAGS_formula_coordinate_dependencies()` reports every fitted formula
#' predictor that structurally depends on the supplied posterior coordinates.
#' It uses the persisted formula designs and parameter map, including direct
#' coefficients, formula expressions, the parameters that multiply coefficients
#' or random-effect SDs (`"multiplier"`), the parents of
#' expression-point coefficients and multipliers (`"point_expression"`), the
#' coordinates a random block samples itself (`"random_effect"`: SDs, latent
#' deviations, group coefficients, correlations, and SD allocations and
#' inclusions), and
#' external random-effect SD sources (`"random_sd_source"`). A row-source
#' callback is reported as opaque for every queried coordinate: its declared
#' `inputs` are not used to narrow the dependencies, so a callback source is
#' conservatively treated as depending on every coordinate.
#'
#' @param fit fitted object created by [JAGS_fit()].
#' @param coordinates unique fitted coordinate names.
#'
#' @return A data frame with `coordinate_name`, `formula_parameter`, and
#'   `dependency_type` columns. An empty data frame means that none of the
#'   fitted formula predictors depends on the supplied coordinates.
#'
#' @seealso [JAGS_formula_design()] [parameter_map()]
#' @export
JAGS_formula_coordinate_dependencies <- function(fit, coordinates){

  if(!inherits(fit, "BayesTools_fit")){
    stop("'fit' must be a 'BayesTools_fit' object.", call. = FALSE)
  }
  JAGS_validate_fit_contract(
    fit,
    requires = c("formula_design", "parameter_map")
  )
  if(!is.character(coordinates) || length(coordinates) < 1L ||
     anyNA(coordinates) || any(!nzchar(coordinates)) ||
     anyDuplicated(coordinates)){
    stop("'coordinates' must contain unique non-empty fitted coordinate names.",
         call. = FALSE)
  }

  coordinate_map <- parameter_coordinates(fit)
  unknown <- setdiff(coordinates, coordinate_map$coordinate_name)
  if(length(unknown) > 0L){
    stop(
      "Formula dependency lookup references unknown fitted coordinate",
      if(length(unknown) > 1L) "s " else " ",
      paste0("'", unknown, "'", collapse = ", "),
      ".",
      call. = FALSE
    )
  }
  designs <- JAGS_formula_design(fit)
  rows <- list()
  row_i <- 0L
  for(parameter in names(designs)){
    design <- designs[[parameter]]
    .bt_validate_formula_design_replay_schema(
      design,
      context = paste0("Formula dependencies for parameter '", parameter, "'")
    )
    dependencies <- .bt_formula_predictor_design_dependencies(design)
    opaque <- .bt_formula_predictor_has_opaque_random_dependency(design)
    for(coordinate_name in coordinates){
      coordinate_row <- coordinate_map[
        coordinate_map$coordinate_name == coordinate_name,
        ,
        drop = FALSE
      ]
      types <- character()
      if(identical(coordinate_row$role, "fixed_coefficient") &&
         identical(coordinate_row$formula_parameter, parameter)){
        types <- c(types, "coefficient")
      }
      if(coordinate_row$role %in% .bt_formula_predictor_random_roles &&
         identical(coordinate_row$formula_parameter, parameter)){
        types <- c(types, "random_effect")
      }
      coordinate_base <- .bt_parameter_coordinates_base(coordinate_name)
      for(type in names(dependencies)){
        dependency_bases <- .bt_parameter_coordinates_base(dependencies[[type]])
        if(coordinate_base %in% dependency_bases){
          types <- c(types, type)
        }
      }
      if(opaque){
        types <- c(types, "opaque_random_sd_callback")
      }
      for(type in unique(types)){
        row_i <- row_i + 1L
        rows[[row_i]] <- data.frame(
          coordinate_name = coordinate_name,
          formula_parameter = parameter,
          dependency_type = type,
          stringsAsFactors = FALSE
        )
      }
    }
  }

  if(length(rows) == 0L){
    return(data.frame(
      coordinate_name = character(),
      formula_parameter = character(),
      dependency_type = character(),
      stringsAsFactors = FALSE
    ))
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

#' Exact fitted-formula predictor update basis
#'
#' @description
#' `JAGS_formula_predictor_basis()` uses the fitted parameter map and persisted
#' formula design to construct the exact observation-level change in a fixed
#' linear predictor for a supplied direction through fitted coefficient
#' coordinates. The result is conditional on all coordinates outside that
#' direction, including fitted random effects.
#'
#' The accessor reports `"affine"` only when the stored metadata proves that
#' the selected update is additive on the fitted predictor scale. Coordinates
#' reused by formula expressions, coefficient multipliers, expression-point
#' coefficients, or random-effect scale sources are reported as non-affine or
#' unsupported so callers can retain a generic evaluator.
#'
#' A logged intercept is additive in its own logarithm rather than in the
#' fitted coordinate: the predictor adds `log(new) - log(current)` times the
#' intercept's model column. Such a direction is reported as `"affine"` with
#' `coordinate = "log"` when the intercept is the only moving coordinate, and
#' the caller must form the update from the logarithms. Every other affine
#' result carries `coordinate = "identity"`. A direction that moves a logged
#' intercept together with ordinary coefficients mixes the two coordinates and
#' remains non-affine.
#'
#' @param fit fitted object created by [JAGS_fit()].
#' @param directions a fully named numeric vector, or a numeric matrix with
#'   unique coefficient-coordinate column names. Matrix rows define separate
#'   posterior-row update directions.
#' @param posterior_samples optional posterior sample matrix aligned with the
#'   rows of `directions`. It is required when a selected formula term has a
#'   parameter-valued `multiply_by` attribute that is not a scalar constant
#'   declared by the fitted design; when omitted, draws are obtained from `fit`.
#'   A declared constant is used in preference to a column of the draws.
#'
#' @return A `BayesTools_formula_predictor_basis` list with `status`, `reason`,
#' formula `parameter`, selected `coordinates`, the `coordinate` the update is
#' additive in (`"identity"` or `"log"`), and an `S` by `N` numeric `basis`.
#' `basis` is present only when `status` is `"affine"`.
#'
#' @seealso [JAGS_formula_design()] [parameter_map()]
#' @export
JAGS_formula_predictor_basis <- function(fit, directions,
                                         posterior_samples = NULL){

  if(!inherits(fit, "BayesTools_fit")){
    stop("'fit' must be a 'BayesTools_fit' object.", call. = FALSE)
  }
  JAGS_validate_fit_contract(
    fit,
    requires = c("formula_design", "parameter_map")
  )
  directions <- .bt_formula_predictor_directions(directions)
  coordinate_names <- colnames(directions)
  coordinates <- parameter_coordinates(fit)
  coordinate_rows <- match(coordinate_names, coordinates$coordinate_name)
  if(anyNA(coordinate_rows)){
    missing <- coordinate_names[is.na(coordinate_rows)]
    stop(
      "Formula predictor directions reference unknown fitted coordinate",
      if(length(missing) > 1L) "s " else " ",
      paste0("'", missing, "'", collapse = ", "),
      ".",
      call. = FALSE
    )
  }
  selected <- coordinates[coordinate_rows, , drop = FALSE]
  if(any(selected$role != "fixed_coefficient") || any(selected$internal)){
    return(.bt_formula_predictor_basis_result(
      status = "unsupported",
      reason = paste(
        "Selected directions include coordinates that are not public",
        "fixed-formula coefficients."
      ),
      coordinates = coordinate_names
    ))
  }
  parameters <- unique(selected$formula_parameter)
  if(length(parameters) != 1L || is.na(parameters) || !nzchar(parameters)){
    return(.bt_formula_predictor_basis_result(
      status = "unsupported",
      reason = "Selected coefficient coordinates do not have one formula owner.",
      coordinates = coordinate_names
    ))
  }
  parameter <- parameters[[1L]]
  design <- JAGS_formula_design(fit, parameter = parameter)
  .bt_validate_formula_design_replay_schema(
    design,
    context = paste0("Predictor basis for parameter '", parameter, "'")
  )
  coordinate_map <- .bt_formula_predictor_coordinate_map(
    design = design,
    coordinates = selected
  )
  moving <- vapply(seq_len(ncol(directions)), function(i){
    any(directions[, i] != 0)
  }, logical(1))
  moving_coordinates <- coordinate_names[moving]

  # A logged intercept is affine in its own log coordinate: the predictor adds
  # log(alpha') - log(alpha) times the intercept's model column and nothing
  # else. That holds only while the intercept is the sole moving coordinate;
  # a direction that also moves ordinary coefficients mixes the two
  # coordinates and has no single additive update.
  intercept <- paste0(parameter, "_intercept")
  log_intercept <- isTRUE(design$log_intercept) &&
    intercept %in% moving_coordinates
  if(log_intercept && length(moving_coordinates) > 1L){
    return(.bt_formula_predictor_basis_result(
      status = "non_affine",
      reason = paste(
        "The selected fitted intercept enters the predictor through log() and",
        "moves together with other coefficients."
      ),
      parameter = parameter,
      coordinates = coordinate_names
    ))
  }
  if(length(moving_coordinates) > 0L){
    dependencies <- JAGS_formula_coordinate_dependencies(
      fit,
      coordinates = moving_coordinates
    )
    indirect <- dependencies$dependency_type != "coefficient"
    if(any(indirect)){
      dependency_types <- unique(dependencies$dependency_type[indirect])
      reason <- .bt_formula_predictor_dependency_reason(dependency_types)
      return(.bt_formula_predictor_basis_result(
        status = "unsupported",
        reason = reason,
        parameter = parameter,
        coordinates = coordinate_names
      ))
    }
  }

  multiplier_names <- unique(coordinate_map$multiplier[
    !is.na(coordinate_map$multiplier) & nzchar(coordinate_map$multiplier)
  ])
  # A multiplier the fitted design declares as a scalar state constant is that
  # constant, as in JAGS_evaluate_formula(); only the others come from draws.
  constants <- .bt_formula_state_constants(design$formula_scale)
  multiplier_names <- setdiff(multiplier_names, names(constants))
  if(length(multiplier_names) > 0L && is.null(posterior_samples)){
    posterior_samples <- as.matrix(.fit_to_posterior(fit))
  }else if(!is.null(posterior_samples)){
    .bt_apply_modifiers_supplied_check(posterior_samples, "posterior_samples")
    posterior_samples <- as.matrix(posterior_samples)
  }
  if(!is.null(posterior_samples)){
    if(nrow(directions) == 1L && nrow(posterior_samples) > 1L){
      directions <- directions[rep(1L, nrow(posterior_samples)), , drop = FALSE]
    }else if(nrow(directions) != nrow(posterior_samples)){
      stop(
        "'directions' and 'posterior_samples' must have the same number of rows.",
        call. = FALSE
      )
    }
  }
  if(length(multiplier_names) > 0L){
    posterior_names <- colnames(posterior_samples)
    missing <- setdiff(multiplier_names, posterior_names)
    if(length(missing) > 0L){
      return(.bt_formula_predictor_basis_result(
        status = "unsupported",
        reason = paste0(
          "Posterior samples are missing formula multiplier coordinate",
          if(length(missing) > 1L) "s " else " ",
          paste0("'", missing, "'", collapse = ", "),
          "."
        ),
        parameter = parameter,
        coordinates = coordinate_names
      ))
    }
  }

  basis <- matrix(
    0,
    nrow = nrow(directions),
    ncol = nrow(design$model_matrix),
    dimnames = list(rownames(directions), rownames(design$model_matrix))
  )
  for(i in seq_len(nrow(coordinate_map))){
    design_column <- design$model_matrix[, coordinate_map$model_column[i]]
    multiplier <- coordinate_map$multiplier_value[i]
    if(!is.na(coordinate_map$multiplier[i])){
      multiplier <- if(coordinate_map$multiplier[i] %in% names(constants)){
        constants[[coordinate_map$multiplier[i]]]
      }else{
        posterior_samples[, coordinate_map$multiplier[i]]
      }
    }
    if(any(!is.finite(multiplier))){
      return(.bt_formula_predictor_basis_result(
        status = "unsupported",
        reason = "Formula multiplier values are not finite.",
        parameter = parameter,
        coordinates = coordinate_names
      ))
    }
    basis <- basis + outer(
      directions[, i] * multiplier,
      as.numeric(design_column)
    )
  }

  .bt_formula_predictor_basis_result(
    status = "affine",
    reason = "",
    parameter = parameter,
    coordinates = coordinate_names,
    coordinate = if(log_intercept) "log" else "identity",
    basis = basis
  )
}

.bt_formula_predictor_directions <- function(directions){

  if(is.numeric(directions) && is.null(dim(directions))){
    direction_names <- names(directions)
    directions <- matrix(
      as.numeric(directions),
      nrow = 1L,
      dimnames = list(NULL, direction_names)
    )
  }
  if(!is.matrix(directions) || !is.numeric(directions) ||
     nrow(directions) < 1L || ncol(directions) < 1L ||
     any(!is.finite(directions))){
    stop(
      "'directions' must be a finite named numeric vector or numeric matrix.",
      call. = FALSE
    )
  }
  coordinate_names <- colnames(directions)
  if(is.null(coordinate_names) || anyNA(coordinate_names) ||
     any(!nzchar(coordinate_names)) || anyDuplicated(coordinate_names)){
    stop("'directions' must have unique non-empty coordinate names.",
         call. = FALSE)
  }
  directions
}

.bt_formula_predictor_coordinate_map <- function(design, coordinates){

  name_map <- design$name_map
  .bt_validate_formula_name_map(name_map)
  fixed_map <- name_map[
    name_map$kind == "fixed" &
      name_map$formula_parameter == design$parameter,
    ,
    drop = FALSE
  ]
  semantic_terms <- gsub(
    "__xXx__",
    ":",
    design$model_terms,
    fixed = TRUE
  )
  rows <- vector("list", nrow(coordinates))
  for(i in seq_len(nrow(coordinates))){
    coordinate_name <- coordinates$coordinate_name[i]
    base_name <- .bt_parameter_coordinates_base(coordinate_name)
    map_row <- fixed_map[fixed_map$jags_name == base_name, , drop = FALSE]
    if(nrow(map_row) != 1L){
      .bt_stop_refit_required(
        "Formula predictor metadata do not uniquely map coordinate '",
        coordinate_name, "'. Refit the model with this version of BayesTools."
      )
    }
    term_i <- match(map_row$term, semantic_terms)
    if(is.na(term_i)){
      .bt_stop_refit_required(
        "Formula predictor metadata do not map term '", map_row$term,
        "' to the fitted design. Refit the model with this version of BayesTools."
      )
    }
    term_columns <- which(design$assign == (term_i - 1L))
    coefficient_i <- .bt_formula_predictor_coordinate_index(
      coordinate = coordinates$index[i],
      n_columns = length(term_columns),
      coordinate_name = coordinate_name
    )
    model_column <- term_columns[coefficient_i]
    prior <- design$prior_list[[map_row$jags_name]]
    if(is.null(prior) || !is.prior(prior)){
      .bt_stop_refit_required(
        "Formula predictor metadata are missing the prior for coordinate '",
        coordinate_name, "'. Refit the model with this version of BayesTools."
      )
    }
    # The fitted predictor never scales the intercept (JAGS_formula() rejects
    # an intercept 'multiply_by').
    multiply_by <- if(!identical(map_row$term, "intercept")){
      .bt_formula_multiplier_value(attr(prior, "multiply_by", exact = TRUE))
    }
    multiplier <- NA_character_
    multiplier_value <- 1
    if(is.numeric(multiply_by)){
      if(length(multiply_by) != 1L || !is.finite(multiply_by)){
        stop("Numeric formula 'multiply_by' metadata must be one finite value.",
             call. = FALSE)
      }
      multiplier_value <- as.numeric(multiply_by)
    }else if(!is.null(multiply_by)){
      if(!is.character(multiply_by) || length(multiply_by) != 1L ||
         is.na(multiply_by) || !nzchar(multiply_by)){
        stop("Formula 'multiply_by' metadata are malformed.", call. = FALSE)
      }
      if(.bt_formula_multiplier_is_expression(multiply_by)){
        .bt_formula_multiplier_expression_stop(design$parameter, map_row$jags_name,
          multiply_by, "The formula predictor basis")
      }
      multiplier <- JAGS_parameter_names(multiply_by)
      if(length(multiplier) != 1L){
        stop("Formula 'multiply_by' metadata must resolve to one coordinate.",
             call. = FALSE)
      }
    }
    rows[[i]] <- data.frame(
      coordinate = coordinate_name,
      model_column = model_column,
      multiplier = multiplier,
      multiplier_value = multiplier_value,
      stringsAsFactors = FALSE
    )
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

.bt_formula_predictor_coordinate_index <- function(coordinate, n_columns,
                                                    coordinate_name){

  if(n_columns < 1L){
    .bt_stop_refit_required(
      "Formula predictor metadata have no design column for coordinate '",
      coordinate_name, "'. Refit the model with this version of BayesTools."
    )
  }
  if(!nzchar(coordinate)){
    if(n_columns == 1L){
      return(1L)
    }
  }else{
    parsed <- suppressWarnings(as.integer(coordinate))
    if(length(parsed) == 1L && !is.na(parsed) &&
       parsed >= 1L && parsed <= n_columns){
      return(parsed)
    }
  }
  .bt_stop_refit_required(
    "Formula predictor coordinate '", coordinate_name,
    "' does not identify one fitted design column. Refit the model with this ",
    "version of BayesTools."
  )
}

.bt_formula_predictor_multiplier_dependencies <- function(design){

  # The intercept is never scaled (JAGS_formula() rejects its 'multiply_by').
  prior_list <- design$prior_list
  prior_list[[paste0(design$parameter, "_intercept")]] <- NULL
  dependencies <- lapply(prior_list, function(prior){
    multiply_by <- .bt_formula_multiplier_value(attr(prior, "multiply_by", exact = TRUE))
    # the nodes an expression reads, which the R evaluators refuse
    # (.bt_formula_multiplier_expression_stop()), never the text as a name
    if(.bt_formula_multiplier_is_expression(multiply_by)){
      return(tryCatch(all.vars(str2lang(multiply_by)), error = function(condition) character()))
    }
    if(is.character(multiply_by) && length(multiply_by) == 1L &&
       !is.na(multiply_by) && nzchar(multiply_by)){
      return(JAGS_parameter_names(multiply_by))
    }
    character()
  })
  unique(unlist(dependencies, use.names = FALSE))
}

.bt_formula_predictor_design_dependencies <- function(design){

  list(
    expression = unique(unlist(lapply(
      design$expression_specs,
      `[[`,
      "parameter_dependencies"
    ), use.names = FALSE)),
    multiplier = unique(c(
      .bt_formula_predictor_multiplier_dependencies(design),
      .bt_formula_design_random_sd_multiplier_parameters(design)
    )),
    random_sd_source = .bt_formula_predictor_random_dependencies(design),
    point_expression = .bt_formula_predictor_point_dependencies(design)
  )
}

# The parent parameters of every expression point the design retains, that is
# the coefficients and multipliers declared as `point(expression(...))` and
# the parents of their parents, as the owner closed them.
.bt_formula_predictor_point_dependencies <- function(design){

  owner <- design$point_expression_owner
  if(is.null(owner)) return(character())
  unique(unlist(lapply(owner$points, `[[`, "parameter_dependencies"),
                use.names = FALSE))
}

.bt_formula_predictor_has_opaque_random_dependency <- function(design){

  for(random_term in design$random_effects){
    binding <- random_term$sd_binding
    if(is.null(binding)){
      next
    }
    .bt_check_random_sd_binding(binding)
    sources <- c(list(binding$source), binding$sources_by_column)
    for(source in sources){
      if(.bt_random_sd_binding_source_is_external(source) &&
         .bt_parameter_source_has_values(source)){
        return(TRUE)
      }
    }
  }
  FALSE
}

.bt_formula_predictor_dependency_reason <- function(types){

  if("opaque_random_sd_callback" %in% types){
    return(paste(
      "A persisted random-effect SD callback has opaque posterior-coordinate",
      "dependencies."
    ))
  }
  if("expression" %in% types){
    return(paste(
      "Selected coefficient coordinates are reused by a persisted formula",
      "expression."
    ))
  }
  if("point_expression" %in% types){
    return(paste(
      "Selected coefficient coordinates are parents of a persisted",
      "expression-point coefficient or multiplier."
    ))
  }
  if("multiplier" %in% types){
    return(paste(
      "Selected coefficient coordinates are reused as formula-term",
      "multipliers."
    ))
  }
  if("random_sd_source" %in% types){
    return(paste(
      "Selected coefficient coordinates are reused as random-effect scale",
      "sources."
    ))
  }
  "Selected coefficient coordinates have unsupported formula dependencies."
}

# The fitted coordinates a random block samples itself: its SDs, latent
# deviations, group coefficients, means, correlations, the variance
# allocations of its SDs, and the inclusion gates of its SDs and of its scalar
# correlation. They enter the
# conditional predictor of the block's formula parameter.
.bt_formula_predictor_random_roles <- c(
  "random_sd",
  "random_sd_variable",
  "random_latent",
  "random_correlation",
  "random_correlation_coordinate",
  "random_group_coefficient",
  "random_mean_coordinate",
  "random_inclusion_indicator",
  "random_inclusion_probability",
  "allocation"
)

.bt_formula_predictor_random_dependencies <- function(design){

  dependencies <- list()
  dependency_i <- 0L
  for(random_term in design$random_effects){
    binding <- random_term$sd_binding
    if(is.null(binding)){
      next
    }
    .bt_check_random_sd_binding(binding)
    sources <- c(list(binding$source), binding$sources_by_column)
    for(source in sources){
      if(!.bt_random_sd_binding_source_is_external(source)){
        next
      }
      dependency_i <- dependency_i + 1L
      dependencies[[dependency_i]] <-
        .bt_random_sd_binding_source_name(source)
    }
  }
  unique(unlist(dependencies, use.names = FALSE))
}

.bt_formula_predictor_basis_result <- function(
    status, reason, parameter = "", coordinates = character(),
    coordinate = "identity", basis = NULL){

  out <- list(
    status = status,
    reason = reason,
    parameter = parameter,
    coordinates = coordinates,
    coordinate = coordinate,
    basis = basis
  )
  class(out) <- c("BayesTools_formula_predictor_basis", "list")
  out
}
