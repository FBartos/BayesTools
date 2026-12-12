# Marginal-likelihood and bridge-sampling support of R-squared budget terms.
#
# The bridge coordinates of a budget term are its direction coordinates;
# the budget total and allocation are ordinary Beta and Dirichlet priors of
# the formula and contribute their own densities. The coefficients are the
# registered 'R2_coefficient' node evaluated on the draw.

# A fitted formula and the fit-level priors retain a copy of each budget
# member. Continuation uses the compiled JAGS graph, while reconstruction
# reads the fit-level copy. Both must describe the same scale, allocation
# units, coefficient basis and gates.
.bt_R2_validate_fitted_owners <- function(fit){

  designs <- .bt_JAGS_bridge_formula_design_list(attr(fit, "formula_design", exact = TRUE))
  if(!length(designs)) return(invisible(TRUE))

  is_owner <- function(prior){
    is.prior.R2(prior) || is.prior.R2_budget(prior) || !is.null(attr(prior, "R2_budget", exact = TRUE))
  }
  priors <- attr(fit, "prior_list", exact = TRUE)
  fitted <- priors[vapply(priors, is_owner, logical(1))]
  for(design in designs){
    if(!is.list(design)) next
    compiled <- design$prior_list
    members <- names(compiled)[vapply(compiled, is_owner, logical(1))]
    in_formula <- vapply(fitted, function(prior){
      identical(attr(prior, "parameter", exact = TRUE), design$parameter)
    }, logical(1))
    for(name in union(members, names(fitted)[in_formula])){
      declared <- compiled[[name]]
      current <- priors[[name]]
      if(identical(declared, current)) next
      # A term's prior model weight may be changed for model averaging.
      # It does not change the conditional law compiled into the JAGS model.
      if(!is.null(declared) && !is.null(current)){
        declared$prior_weights <- NULL
        current$prior_weights <- NULL
        if(identical(declared, current)) next
      }
      .bt_stop_refit_required("The fitted R-squared budget declarations disagree for '", name,
                              "'. Refit the model with the intended budget and formula design.")
    }
  }
  invisible(TRUE)
}

.bt_R2_direction_values <- function(samples, prior, parameter_name, signal = TRUE){

  names_z <- .bt_R2_direction_coordinates(prior, parameter_name)
  if(!all(names_z %in% names(samples))){
    if(signal){
      .bt_JAGS_marglik_missing_columns("'samples' does not contain all monitored R-squared budget direction coordinates.")
    }
    return(NULL)
  }
  unname(unlist(samples[names_z], use.names = FALSE))
}

.JAGS_marglik_priors.R2 <- function(samples, prior, parameter_name){

  .bt_R2_require_bound(prior, parameter_name)
  z <- .bt_R2_direction_values(samples, prior, parameter_name)
  .bt_R2_direction_lpdf(prior$law, z)
}

.bt_JAGS_marglik_compile_R2_prior_rows <- function(prior, parameter_name){

  .bt_R2_require_bound(prior, parameter_name)
  names_z <- .bt_R2_direction_coordinates(prior, parameter_name)
  law <- prior$law
  function(samples){
    if(!all(names_z %in% colnames(samples)))
      .bt_JAGS_marglik_missing_columns("'samples' does not contain all monitored R-squared budget direction coordinates.")
    z <- as.matrix(samples[, names_z, drop = FALSE])
    if(identical(law, "laplace")){
      rowSums(log(sqrt(2) / 2) - sqrt(2) * abs(z))
    }else{
      rowSums(stats::dnorm(z, log = TRUE))
    }
  }
}

# Coefficient values of a term on one draw (a named vector or list of
# coordinates), from the budget total, the allocation (or its gamma
# coordinates), and the direction coordinates.
.bt_JAGS_marglik_compile_R2_parameter_values <- function(prior, parameter_name){

  node <- .bt_dnode_R2_coefficient(parameter_name, prior)
  budget_priors <- .bt_R2_budget_prior_list(prior)
  # the budget coordinates that are constants (a fixed share or an external
  # total with a point prior) are read from the budget priors
  constants <- .bt_R2_constant_coordinates(budget_priors)
  function(samples){
    sample_names <- names(samples)
    if(all(node$dependencies %in% c(sample_names, constants))){
      lookup <- .bt_deterministic_row_lookup(samples, budget_priors)
      return(as.vector(.bt_deterministic_node_evaluate(node, lookup)))
    }
    # without the budget primitives, the monitored coefficients are the state
    if(all(node$coordinates %in% sample_names)){
      return(unname(as.numeric(unlist(samples[node$coordinates], use.names = FALSE))))
    }
    .bt_JAGS_marglik_missing_columns("'samples' does not contain all monitored R-squared budget parameters.")
  }
}

# Whether a draw determines the coefficients of a term: either all
# primitives of its node or all of its monitored coefficients.
.bt_R2_values_available <- function(prior, parameter_name, sample_names){

  node <- .bt_dnode_R2_coefficient(parameter_name, prior)
  constants <- .bt_R2_constant_coordinates(.bt_R2_budget_prior_list(prior))
  all(node$dependencies %in% c(sample_names, constants)) || all(node$coordinates %in% sample_names)
}

# The names of the point priors of a list of budget priors, whose coordinates
# are constants without a column.
.bt_R2_constant_coordinates <- function(budget_priors){

  names(budget_priors)[vapply(budget_priors, is.prior.point, logical(1))]
}

.JAGS_marglik_parameters.R2 <- function(samples, prior, parameter_name){

  parameter <- list()
  parameter[[parameter_name]] <- .bt_JAGS_marglik_compile_R2_parameter_values(prior, parameter_name)(samples)
  parameter
}

.bt_JAGS_bridge_compile_R2_evaluator <- function(prior, parameter_name){

  force(prior)
  force(parameter_name)
  .bt_R2_require_bound(prior, parameter_name)
  parameter_values <- .bt_JAGS_marglik_compile_R2_parameter_values(prior, parameter_name)
  list(
    log_prior = function(samples){
      .JAGS_marglik_priors.R2(samples, prior, parameter_name)
    },
    parameters = function(samples){
      parameter <- list()
      parameter[[parameter_name]] <- parameter_values(samples)
      parameter
    }
  )
}

.bt_JAGS_bridge_owned_R2_names <- function(prior, parameter_name){

  c(parameter_name,
    .bt_R2_coefficient_names(prior, parameter_name),
    .bt_R2_direction_name(parameter_name),
    .bt_R2_direction_coordinates(prior, parameter_name))
}

# ---------------------------------------------------------------------------
# Bridge sampling of the core of a budget under gate_action = "remove" without
# gates and spike (a formula that lacks or excludes some terms of the budget;
# a single model). Its coordinates are the full-model total r ~ Beta(a, b) and
# the Gamma coordinates of all allocation units (those of the absent terms
# included); its parameters are the realized total r S / (1 - r + r S), with S
# the summed share of the units of the formula, and the full-model total r.
# The core of a gated or spiked budget averages over models and stays
# unavailable.
.bt_R2_core_bridgeable <- function(core){

  (.bt_R2_removes(core) || !is.null(core$split)) && core$gates$K == 0L &&
    is.null(core$gates$spike) && is.null(core$gates$dilution)
}

.bt_R2_core_bridge_coordinates <- function(core, what = "Bridge sampling"){

  if(!.bt_R2_core_bridgeable(core)){
    .bt_R2_gated_unavailable(what)
  }
  nodes <- .bt_R2_core_nodes(core)
  c(nodes$variable, nodes$eta)
}

.JAGS_bridgesampling_posterior_info.R2_budget <- function(core){

  parameter <- .bt_R2_core_bridge_coordinates(core)
  attr(parameter, "lb") <- stats::setNames(c(0, rep(0, core$n_units)), parameter)
  attr(parameter, "ub") <- stats::setNames(c(1, rep(Inf, core$n_units)), parameter)
  parameter
}

# The log prior density of the core coordinates on the draws 'samples' (a
# matrix with one row per draw).
.bt_R2_core_log_prior_rows <- function(core){

  coordinates <- .bt_R2_core_bridge_coordinates(core)
  a <- core$a
  b <- core$b
  alpha <- core$unit_alpha
  function(samples){
    if(!all(coordinates %in% colnames(samples)))
      .bt_JAGS_marglik_missing_columns("'samples' does not contain all monitored R-squared budget coordinates.")
    r <- samples[, coordinates[[1L]]]
    eta <- samples[, coordinates[-1L], drop = FALSE]
    stats::dbeta(r, a, b, log = TRUE) +
      rowSums(stats::dgamma(eta, shape = matrix(alpha, nrow(eta), length(alpha), byrow = TRUE), rate = 1, log = TRUE))
  }
}

# The realized total and the full-model total of the core on the draws
# 'samples' (a matrix), by the rule of the compiled nodes
# (.bt_R2_core_remove_syntax()): zero for the empty configuration, the total r
# for a single retained unit, and otherwise .bt_R2_remove_realized_total()
# (also at r = 1). A state outside the model (r outside [0, 1], Gamma
# coordinates that are negative, not finite or all zero) is refused with the
# classed state error.
.bt_R2_core_bridge_values <- function(core){

  coordinates <- .bt_R2_core_bridge_coordinates(core)
  nodes <- .bt_R2_core_nodes(core)
  present <- !.bt_R2_core_unit_absent(core)
  function(samples){
    if(!all(coordinates %in% colnames(samples)))
      .bt_JAGS_marglik_missing_columns("'samples' does not contain all monitored R-squared budget coordinates.")
    r <- samples[, coordinates[[1L]]]
    eta <- samples[, coordinates[-1L], drop = FALSE]
    if(any(!is.finite(r)) || any(r < 0 | r > 1)){
      .bt_R2_stop_state("R-squared budget totals must lie in [0, 1].")
    }
    all_eta <- rowSums(eta)
    if(any(!is.finite(eta)) || any(eta < 0) || any(!is.finite(all_eta)) || any(all_eta <= 0)){
      .bt_R2_stop_state("R-squared budget allocation gamma coordinates must be finite and nonnegative with positive row sums.")
    }
    if(!is.null(core$split)){
      split <- .bt_R2_split_values(core$split, samples)
      total <- .bt_R2_split_total(core$split, r, split$S)
      out <- stats::setNames(list(total), nodes$total)
      if(!is.null(nodes$full)) out[[nodes$full]] <- r
      return(out)
    }
    total <- if(!any(present)){
      0 * r
    }else if(core$n_units == 1L){
      r
    }else{
      .bt_R2_remove_realized_total(r, rowSums(eta[, present, drop = FALSE]), all_eta)
    }
    stats::setNames(list(total, r), c(nodes$total, nodes$full))
  }
}

# One draw as a one-row matrix (the scalar marginal-likelihood routes pass a
# named list or vector).
.bt_R2_core_row <- function(samples, coordinates){

  if(!all(coordinates %in% names(samples)))
    .bt_JAGS_marglik_missing_columns("'samples' does not contain all monitored R-squared budget coordinates.")
  matrix(as.numeric(unlist(samples[coordinates], use.names = FALSE)), nrow = 1L, dimnames = list(NULL, coordinates))
}

.JAGS_marglik_priors.R2_budget <- function(samples, core){

  coordinates <- .bt_R2_core_bridge_coordinates(core, "The marginal likelihood")
  .bt_R2_core_log_prior_rows(core)(.bt_R2_core_row(samples, coordinates))
}

.JAGS_marglik_parameters.R2_budget <- function(samples, core){

  coordinates <- unique(c(.bt_R2_core_bridge_coordinates(core, "The marginal likelihood"),
                           .bt_R2_split_dependencies(core$split)))
  .bt_R2_core_bridge_values(core)(.bt_R2_core_row(samples, coordinates))
}

.bt_JAGS_bridge_compile_R2_budget_evaluator <- function(core){

  force(core)
  coordinates <- .bt_R2_core_bridge_coordinates(core)
  parameters <- unique(c(coordinates, .bt_R2_split_dependencies(core$split)))
  log_prior <- .bt_R2_core_log_prior_rows(core)
  values <- .bt_R2_core_bridge_values(core)
  list(
    log_prior = function(samples) log_prior(.bt_R2_core_row(samples, coordinates)),
    parameters = function(samples) values(.bt_R2_core_row(samples, parameters))
  )
}

.bt_JAGS_bridge_owned_R2_budget_names <- function(core){

  nodes <- .bt_R2_core_nodes(core)
  c(nodes$total, nodes$full, nodes$variable, nodes$eta, sub("\\[.*$", "", nodes$eta[[1L]]),
    nodes$allocation, if(core$n_units > 1L) core$allocation_name)
}
