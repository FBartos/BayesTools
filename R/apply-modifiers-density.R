# Resolve an opt-in request from a declared selection by its registered id.
# An applied selection already determines its units.
.bt_applied_selection <- function(fit, selection, transform_scaled, apply_modifiers){

  original <- identical(.bt_parameter_selection_scale(fit, selection), "original")
  if(transform_scaled && !original && .bt_parameter_fit_has_scaled_predictors(fit)){
    .bt_parameter_selection_stop(
      "The parameter selection belongs to the catalog of the fitted scale ('parameter_catalog(fit, transform_scaled = FALSE)'), not to that of the original scale: use 'transform_scaled = FALSE'."
    )
  }
  applied <- apply_modifiers || identical(.bt_parameter_selection_modifiers(selection), "applied")
  catalog <- parameter_catalog(fit, transform_scaled = transform_scaled, apply_modifiers = applied)
  rows <- match(selection$quantity_id, catalog$quantities$quantity_id)
  if(anyNA(rows)) .bt_parameter_selection_stop("The quantity is unavailable on the requested scale.")
  selection <- .bt_parameter_selection_new(catalog, catalog$quantities[rows, , drop = FALSE])
  if(applied && !any(vapply(selection$quantities$extraction_key, function(key){
    !is.null(key$modifier) && !isTRUE(key$modifier$declared_law)
  }, logical(1)))) selection <- .bt_apply_modifiers_declared_rows(fit, selection)
  # Unitless quantities use the declared evaluator in either view. Preserve
  # the requested view so an ensemble never tries to multiply them again.
  list(selection = selection, applied = applied && .bt_fit_has_modifiers(fit))
}

.bt_applied_law_unavailable <- function(name, detail){
  .bt_formula_density_stop(paste0("The prior law of the applied quantity '", name, "' is unavailable: ", detail, "."),
    reason = "unsupported_contribution_measure", target = name, detail = detail)
}

# Linear weights in this context refer to the fitted contributions. The
# original-scale basis is applied once, in the requested weights.
.bt_applied_prior_context <- function(fit, n_grid, tail_prob = .prior_linear_density_tail_prob(),
                                      condition_event = NULL){

  priors <- attr(fit, "prior_list", exact = TRUE)
  constants <- .bt_apply_modifiers_constants(fit, NULL)
  for(owner in names(priors)){
    m <- .bt_formula_multiplier_value(attr(priors[[owner]], "multiply_by", exact = TRUE))
    if(is.character(m) && m %in% names(constants)){
      attr(priors[[owner]], "multiply_by") <- unname(constants[[m]])
    }
  }
  columns <- unique(c(.bt_prior_list_sample_names(priors), parameter_coordinates(fit)$coordinate_name))
  context <- .prior_density_build_context(priors, columns, n_grid = n_grid, tail_prob = tail_prob,
                                          condition_event = condition_event)
  context$linear_weight_space <- "formula_contribution"
  context
}

.bt_applied_prior_weights <- function(key){
  if(identical(key$modifier$route, "basis")) return(key$modifier$weights)
  if(identical(key$type, "factor_level")) return(stats::setNames(key$weights, key$dependencies))
  if(identical(key$type, "coordinate")) return(stats::setNames(1, key$dependencies))
  if(isTRUE(key$modifier$sd) && !identical(key$source_type, "composite") &&
     isTRUE(nzchar(key$source_parameter)) && !isTRUE(key$allocation_derived)){
    scale <- if(isTRUE(is.finite(key$source_scale))) key$source_scale else 1
    return(stats::setNames(scale, key$source_parameter))
  }
  NULL
}

# A common stochastic product keeps its nested zero on the declared
# coefficient. A shift that brings in a different multiplier does not.
.bt_applied_multiplier_kind <- function(modifier){

  stochastic <- vapply(modifier$declarations, function(d){
    identical(d$type, "state") && !identical(modifier$laws[[d$name]]$law, "constant")
  }, logical(1))
  if(!any(stochastic)) return("constant")
  if(length(stochastic) == 1L && .bt_apply_modifiers_certified_nonzero(modifier)) "product" else "joint"
}

.bt_applied_prior_density <- function(fit, quantity, n_grid, tail_prob, conditional = FALSE, context = NULL){

  .bt_apply_modifiers_gated_check(quantity)
  .bt_apply_modifiers_undefined_check(quantity)
  key <- quantity$extraction_key[[1L]]
  modifier <- key$modifier
  name <- quantity$canonical_name
  parameter <- quantity$formula_parameter
  unavailable <- function(reason) .bt_applied_law_unavailable(name, reason)
  provenance <- c(list(quantity_id = quantity$quantity_id, source = "fitted_parameter_map",
    apply_modifiers = TRUE, multiplier_kind = .bt_applied_multiplier_kind(modifier),
    variance = isTRUE(modifier$sd) && isTRUE(modifier$power == 2L)),
    if(conditional) list(conditional = "inclusion"))
  if(identical(provenance$multiplier_kind, "product")){
    provenance$multiplier <- modifier$declarations[[1L]]$name
    provenance$nested_null <- 0
  }
  weights <- .bt_applied_prior_weights(key)
  if(!length(weights)) unavailable("the quantity requires a joint covariance or allocation law")
  owner <- .bt_R2_term_owner(attr(fit, "prior_list", exact = TRUE), names(weights))
  if(!is.null(owner)){
    if(is.null(context)) context <- .bt_applied_prior_context(fit, n_grid, tail_prob)
    result <- .bt_applied_R2_density(context$prior_list, owner, name, weights, conditional,
      context$condition_event, n_grid, tail_prob)
    attr(result, "parameter_prior_density") <- provenance
    return(result)
  }
  if(isTRUE(conditional)){
    plan <- .bt_parameter_gate_plan(fit, quantity)
    if(!identical(plan$kind, "point")) unavailable("the gate requires a joint allocation law")
    .bt_parameter_point_event_check(name, plan)
    fit <- .bt_parameter_point_conditioned_fit(fit, plan, name)
    if(is.null(fit)) unavailable("the conditional prior is unavailable")
  }
  if(any(vapply(modifier$declarations, function(d){
    identical(d$type, "state") && .bt_formula_multiplier_is_expression(d$name)
  }, logical(1)))) unavailable("a multiplier is an expression")
  if(isTRUE(modifier$sd) && !all(vapply(modifier$declarations, .bt_apply_modifiers_positive,
                                        logical(1), fit = fit, laws = modifier$laws))){
    unavailable("the multiplier of an SD is not certified positive")
  }
  if(is.null(context)) context <- .bt_applied_prior_context(fit, n_grid, tail_prob)
  if(!all(names(weights) %in% context$column_names)) unavailable("the prior sources are missing")
  for(owner in names(context$prior_list)){
    prior <- context$prior_list[[owner]]
    if(!length(intersect(.prior_linear_prior_columns(owner, prior), names(weights)))) next
    if(is.prior.R2(prior)) unavailable("the coefficient is owned by an R-squared budget")
    if(isTRUE(modifier$sd) && is.null(attr(prior, "multiply_by", exact = TRUE))){
      unavailable("the SD has no recorded scalar multiplier law")
    }
  }
  .bt_formula_require_multiplier_laws(context, weights, parameter)
  intercept <- paste0(parameter, "_intercept")
  logged <- intercept %in% names(weights) && isTRUE(attr(fit, "formula_design")[[parameter]]$log_intercept)
  square <- isTRUE(modifier$power == 2L)
  result <- .prior_density_from_context(context, weights,
    source_transforms = if(logged) stats::setNames("log", intercept),
    output_transformation = if(logged) "exp" else if(square) "exp_lin",
    output_transformation_arguments = if(square) list(a = 0, b = 2))
  attr(result, "parameter_prior_density") <- provenance
  result
}

# The rows of the level map are applied to fitted contributions. Keep
# the shared multiplier of a level explicit, including in an extracted
# list of marginals that no longer has the fit's catalog.
.bt_applied_factor_context <- function(samples, parameter, context){

  own <- .bt_meta_get(samples[[parameter]], "prior_context")
  if(!is.null(own)) context <- own
  if(!identical(context$linear_weight_space, "formula_contribution")){
    .bt_applied_law_unavailable(parameter, "the applied prior context is missing")
  }
  context
}

.bt_applied_factor_density <- function(context, parameter, level, weights){

  active <- weights[weights != 0]
  priors <- context$prior_list
  sources <- lapply(names(active), function(column){
    .bt_parameter_coordinate_owner(priors, column)
  })
  if(any(!lengths(sources))) .bt_applied_law_unavailable(level, "the factor sources are unavailable")
  owners <- unique(unlist(sources, use.names = FALSE))
  multipliers <- unique(lapply(priors[owners], function(prior){
    .bt_formula_multiplier_value(attr(prior, "multiply_by", exact = TRUE))
  }))
  origin <- list(source = "fitted_parameter_map", apply_modifiers = TRUE, multiplier_kind = "constant")
  if(any(vapply(multipliers, is.character, logical(1)))){
    if(length(multipliers) == 1L){
      origin$multiplier_kind <- "product"
      origin$multiplier <- multipliers[[1L]]
      origin$nested_null <- 0
    }else{
      origin$multiplier_kind <- "joint"
    }
  }
  density <- if(is.prior.R2(priors[[parameter]]) && length(active)){
    if(!identical(.bt_R2_term_owner(priors, names(active)), parameter)) .bt_R2_linear_density_unavailable(parameter)
    .bt_applied_R2_density(priors, parameter, level, active, FALSE, context$condition_event,
      context$n_grid, context$tail_prob)
  }else .prior_density_from_context(context, weights)
  attr(density, "parameter_prior_density") <- origin
  density
}

# Point masses of a scalar coefficient under an independent multiplier.
# A continuous nonzero multiplier preserves zero and spreads each nonzero
# point over its support. A fixed multiplier rescales every location.
.bt_applied_atom_states <- function(fit, quantity, states, draws, gate_states = FALSE){

  modifier <- quantity$extraction_key[[1L]]$modifier
  if(is.null(modifier) || isTRUE(modifier$declared_law)) return(states)
  if(.bt_applied_shifted(modifier)){
    if(is.null(states) && .bt_apply_modifiers_certified_nonzero(modifier)){
      contributors <- quantity
      contributors$extraction_key[[1L]]$dependencies <- names(modifier$weights)
      if(.bt_parameter_point_free(fit, contributors)) return(NULL)
    }
    if(is.null(draws)) draws <- as.matrix(.fit_to_posterior(fit))
    states <- .bt_applied_shifted_states(fit, quantity, draws, states$event)
    if(gate_states){
      law <- tryCatch(.bt_applied_prior_density(fit, quantity, .prior_linear_density_default_grid(),
        .prior_linear_density_tail_prob()), BayesTools_formula_measure_unavailable = function(e) NULL)
      if(!is.null(law)){
        states$prior_atoms <- data.frame(x = law$points$x, mass = law$points$p)
      }
      states$unavailable <- NULL
    }
    return(states)
  }
  if(is.null(states)) return(NULL)
  scale <- .bt_apply_modifiers_constant(modifier)
  if(!is.null(scale)){
    states$atom <- states$atom * scale
    if(!is.null(states$prior_atoms)) states$prior_atoms$x <- states$prior_atoms$x * scale
    return(states)
  }
  if(any(!is.na(states$atom) & states$atom != 0) ||
     (!is.null(states$prior_atoms) && any(states$prior_atoms$x != 0))){
    prior <- if(length(modifier$nodes) == 1L) attr(fit, "prior_list")[[modifier$nodes]]
    # A numeric point times a single ungated R-squared coefficient has
    # no atom away from zero. The multiplier reads that fitted coefficient
    # directly, even when its own predictor contribution has a scale.
    inputs <- quantity$extraction_key[[1L]]$dependencies
    point <- if(length(inputs) == 1L) .bt_formula_numeric_point(attr(fit, "prior_list")[[inputs]])
    continuous_R2 <- !is.null(point) && is.prior.R2(prior) && isTRUE(prior$d == 1L) &&
      identical(modifier$declarations[[1L]]$name, modifier$nodes) &&
      identical(.bt_R2_term_variance_source(prior)$kind, "R2_total") &&
      !.bt_R2_fixed_zero(prior) && is.null(.bt_R2_term_open_column(prior))
    if(!continuous_R2 && !.prior_density_simple_continuous(prior)){
      .bt_apply_modifiers_unsupported("parameter_gate_states()", "the multiplier has no simple continuous law")
    }
    states$atom[!is.na(states$atom) & states$atom != 0] <- NA_real_
    if(!is.null(states$continuous)) states$continuous <- states$defined & is.na(states$atom)
    if(!is.null(states$prior_atoms)) states$prior_atoms <- states$prior_atoms[states$prior_atoms$x == 0, , drop = FALSE]
  }
  states
}

.bt_applied_shifted <- function(modifier){
  identical(modifier$route, "basis") && is.null(attr(modifier$weights, "scale", exact = TRUE))
}

# Centering can add another gated term to a reported coefficient. Resolve
# each joint state once, preserving the multiplier of each fitted source
# when its mixture component is selected. Compare no coefficient draws to
# zero: the contribution law determines whether the state is a point.
.bt_applied_shifted_states <- function(fit, quantity, draws, event){

  weights <- quantity$extraction_key[[1L]]$modifier$weights
  parameter <- quantity$formula_parameter
  intercept <- paste0(parameter, "_intercept")
  logged <- intercept %in% names(weights) && isTRUE(attr(fit, "formula_design")[[parameter]]$log_intercept)
  context <- .bt_applied_prior_context(fit, .prior_linear_density_default_grid())
  priors <- context$prior_list
  owners <- unique(unlist(lapply(names(weights), function(column){
    .bt_parameter_coordinate_owner(priors, column)
  }), use.names = FALSE))
  n <- nrow(draws)
  atom <- rep(NA_real_, n)
  continuous <- rep(NA, n)
  result <- function() list(atom = atom, continuous = continuous, defined = rep(TRUE, n),
    event = event, known = !anyNA(continuous), unavailable = is.na(continuous), prior_atoms = NULL)
  if(any(vapply(priors[owners], is.prior.R2, logical(1)))) return(result())
  gates <- owners[vapply(priors[owners], .posterior_components_is_mixture, logical(1))]
  indicators <- paste0(gates, "_indicator")
  if(length(gates) && !all(indicators %in% colnames(draws))) return(result())
  components <- lapply(gates, function(owner){
    .bt_component_from_indicator(priors[[owner]], draws[, paste0(owner, "_indicator")])
  })
  group <- if(length(gates)) do.call(paste, components) else rep(1L, n)
  for(rows in split(seq_len(n), group)){
    selected <- priors
    for(i in seq_along(gates)){
      owner <- gates[[i]]
      member <- .posterior_atoms_component_prior(priors[[owner]], components[[i]][rows[[1L]]], FALSE)
      attr(member, "multiply_by") <- attr(priors[[owner]], "multiply_by", exact = TRUE)
      selected[[owner]] <- member
    }
    component <- if(length(gates)) .prior_density_build_context(selected, context$column_names) else context
    certificate <- tryCatch(.bt_formula_route_atom_certificate(.prior_density_route_context(
      component, weights, if(logged) stats::setNames("log", intercept), if(logged) "exp", NULL)),
      BayesTools_formula_measure_unavailable = function(e) NULL,
      BayesTools_formula_multiplier_expression = function(e) NULL)
    if(identical(certificate$type, "atom_free")) continuous[rows] <- TRUE
    if(identical(certificate$type, "point")){
      atom[rows] <- certificate$location
      continuous[rows] <- FALSE
    }
  }
  result()
}
