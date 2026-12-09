#' @title Helper functions for extracting and formatting posterior distributions
#'
#' @description Internal helper functions to extract posterior samples from JAGS
#' fits and reformat them for further processing (summary tables, diagnostics, plots).
#' These functions consolidate common logic that was duplicated across
#' \code{runjags_estimates_table}, \code{.diagnostics_plot_data}, and plotting functions.
#'
#' @name posterior_extraction_helpers
#' @keywords internal
NULL


#' @rdname posterior_extraction_helpers
#' @param fit a JAGS model fit object
#' @param as_list whether to return samples as mcmc.list (TRUE) or merged matrix (FALSE)
#' @return matrix or mcmc.list of posterior samples
.extract_posterior_samples <- function(fit, as_list = FALSE) {

  # A fit of BayesTools 0.4.0 also carries the class 'runjags'; with runjags
  # attached the coda generics would dispatch to its methods (and warn about
  # combining chains), so the BayesTools methods are called directly.
  own_methods <- inherits(fit, "BayesTools_fit")
  if (!own_methods) {
    # (the chains of a BayesTools fit are checked by its coda method)
    .bt_apply_modifiers_supplied_check(fit, "fit")
  }
  if (as_list) {
    model_samples <- if (own_methods) as.mcmc.list.BayesTools_fit(fit) else coda::as.mcmc.list(fit)
  } else {
    model_samples <- if (own_methods) as.mcmc.BayesTools_fit(fit) else coda::as.mcmc(fit)
    if(inherits(fit, "BayesTools_draws_view")){
      # Internal matrix readers must not redispatch coda's zero-column
      # as.matrix method; timing remains on the public coda coercions.
      model_samples <- unclass(model_samples)
      attr(model_samples, "mcpar") <- NULL
    }
  }

  return(model_samples)
}


#' @rdname posterior_extraction_helpers
#' @param model_samples matrix of posterior samples
#' @param prior_list list of prior objects
#' @param remove_parameters character vector of parameter names to remove
#' @return list with cleaned model_samples, updated prior_list, and the
#' columns of the publication-weight bins that the selection priors declare as
#' structural constants (structural: the reference bin, every bin of fixed
#' weights), with the bins named by their p-value intervals
.remove_auxiliary_parameters <- function(model_samples, prior_list, remove_parameters = NULL) {

  structural <- character()
  for (i in rev(seq_along(prior_list))) {

    par_name <- names(prior_list)[i]

    if (.bt_has_regularized_term(prior_list[[i]])) {
      auxiliary <- .bt_regularized_auxiliary_names(prior_list[[i]])
      model_samples <- model_samples[, !colnames(model_samples) %in% auxiliary, drop = FALSE]
    }

    if (is.prior.simplex(prior_list[[i]])) {
      aux_pattern <- paste0("^", .JAGS_prior_dirichlet_eta_name(par_name), "(\\[|$)")
      model_samples <- model_samples[, !grepl(aux_pattern, colnames(model_samples)), drop = FALSE]
    }

    # private coordinates of a gated R-squared budget, and its structural
    # constants (the realized total of the empty configuration under
    # "remove")
    if (is.prior.R2_budget(prior_list[[i]])) {
      nodes <- .bt_R2_core_nodes(prior_list[[i]])
      model_samples <- model_samples[, !.bt_parameter_coordinates_base(colnames(model_samples)) %in%
        c(sub("\\[.*$", "", nodes$eta[[1L]]), nodes$H, nodes$variable), drop = FALSE]
      structural <- c(structural, .structural_weight_columns(par_name, prior_list[[i]]))
    }

    # direction coordinates of R-squared budget terms
    if (is.prior.R2(prior_list[[i]])) {
      model_samples <- model_samples[, !.bt_parameter_coordinates_base(colnames(model_samples)) %in%
        .bt_R2_direction_name(par_name), drop = FALSE]
    }

    # weightfunction parameters
    if (is.prior.weightfunction(prior_list[[i]])) {
      private_parameters <- .JAGS_monitor_private.weightfunction(prior_list[[i]])
      if(prior_list[[i]]$weights$type == "cumulative"){
        private_parameters <- unique(c(private_parameters, "eta", "omega_ratio"))
      }
      if(length(private_parameters) > 0){
        private_pattern <- paste0("^(", paste(private_parameters, collapse = "|"), ")(\\[|$)")
        model_samples <- model_samples[, !grepl(private_pattern, colnames(model_samples)), drop = FALSE]
      }

      # rename the omegas
      omega_cuts      <- weightfunctions_mapping(prior_list[i], cuts_only = TRUE)
      omega_names_old <- paste0("omega[", 1:(length(omega_cuts) - 1), "]")
      omega_names     <- sapply(1:(length(omega_cuts) - 1), function(j) paste0("omega[", omega_cuts[j], ",", omega_cuts[j + 1], "]"))
      omega_raw_names <- grep("^omega\\[[0-9]+\\]$", colnames(model_samples), value = TRUE)

      # each backend coordinate omega[k] takes the label of bin k, whatever the column order
      omega_columns <- which(colnames(model_samples) %in% omega_names_old)
      colnames(model_samples)[omega_columns] <- omega_names[match(colnames(model_samples)[omega_columns], omega_names_old)]
      structural <- c(structural, .structural_weight_columns(
        par_name, prior_list[[i]], omega_names_old, omega_names
      ))

      # Two-sided weightfunctions are expanded internally to mirrored one-sided
      # coefficients for JAGS. Only the public local bins belong in summaries.
      omega_extra_names <- setdiff(omega_raw_names, omega_names_old)
      if(length(omega_extra_names) > 0L){
        model_samples <- model_samples[, !colnames(model_samples) %in% omega_extra_names, drop = FALSE]
      }

      # remove omegas if requested
      if ("omega" %in% remove_parameters) {
        model_samples <- model_samples[, !colnames(model_samples) %in% omega_names, drop = FALSE]
        prior_list[i] <- NULL
      }

    } else if (is_prior_phacking(prior_list[[i]])) {
      drop_phacking <- .phacking_unreported_parameters(prior_list[[i]])
      model_samples <- model_samples[, !colnames(model_samples) %in% drop_phacking, drop = FALSE]
      structural <- c(structural, .structural_weight_columns(par_name, prior_list[[i]]))

      if ("omega" %in% remove_parameters) {
        omega_names <- colnames(model_samples)[grepl("^omega\\[", colnames(model_samples))]
        model_samples <- model_samples[, !colnames(model_samples) %in% omega_names, drop = FALSE]
      }

      if (par_name %in% remove_parameters) {
        model_samples <- .remove_parameter_columns(model_samples, prior_list[[i]], par_name)
        prior_list[i] <- NULL
      }

    } else if (is_prior_bias(prior_list[[i]])) {
      drop_phacking <- .selection_phacking_unreported_parameters(.selection_prior_phacking_priors(prior_list[[i]]))
      model_samples <- model_samples[, !colnames(model_samples) %in% drop_phacking, drop = FALSE]

      if (.selection_prior_has_selection(prior_list[[i]])) {
        omega_cuts      <- weightfunctions_mapping(.selection_prior_selection_priors(prior_list[[i]]), cuts_only = TRUE, one_sided = TRUE)
        omega_names_old <- paste0("omega[", 1:(length(omega_cuts) - 1), "]")
        omega_names     <- sapply(1:(length(omega_cuts) - 1), function(j) paste0("omega[", omega_cuts[j], ",", omega_cuts[j + 1], "]"))
        omega_columns <- which(colnames(model_samples) %in% omega_names_old)
        colnames(model_samples)[omega_columns] <- omega_names[match(colnames(model_samples)[omega_columns], omega_names_old)]
        structural <- c(structural, .structural_weight_columns(
          par_name, prior_list[[i]], omega_names_old, omega_names
        ))
      } else {
        omega_names <- colnames(model_samples)[grepl("^omega\\[", colnames(model_samples))]
        structural <- c(structural, .structural_weight_columns(par_name, prior_list[[i]]))
      }

      if ("omega" %in% remove_parameters) {
        model_samples <- model_samples[, !colnames(model_samples) %in% omega_names, drop = FALSE]
      }

      if (par_name %in% remove_parameters) {
        model_samples <- .remove_parameter_columns(model_samples, prior_list[[i]], par_name)
        prior_list[i] <- NULL
      }

    } else if (par_name %in% remove_parameters) {
      # remove parameters to be excluded (note: spike_0 removal is handled by caller)
      model_samples <- .remove_parameter_columns(model_samples, prior_list[[i]], par_name)
      prior_list[i] <- NULL
    }
  }

  if (is.character(remove_parameters) && length(remove_parameters) > 0L) {
    column_names <- colnames(model_samples)
    if (is.null(column_names) || length(column_names) == 0L) {
      return(list(model_samples = model_samples, prior_list = prior_list,
                  structural = character()))
    }
    for (par_name in unique(remove_parameters)) {
      cols_to_remove <- column_names == par_name |
        startsWith(column_names, paste0(par_name, "["))
      if (any(cols_to_remove)) {
        model_samples <- model_samples[, !cols_to_remove, drop = FALSE]
        column_names <- colnames(model_samples)
        if (is.null(column_names) || length(column_names) == 0L) {
          break
        }
      }
    }
  }

  return(list(
    model_samples = model_samples,
    prior_list    = prior_list,
    structural    = intersect(structural, colnames(model_samples))
  ))
}

# The columns of the publication-weight bins that a selection prior declares
# as structural constants (its convergence-role declaration), under the
# p-value interval names the summaries give the bins ('new_names' of
# 'old_names').
.structural_weight_columns <- function(parameter, prior, old_names = character(),
                                       new_names = character()){

  declared <- .bt_convergence_role_prior(parameter, prior)
  declared <- declared$name[declared$exact & declared$role == "structural"]
  renamed  <- match(declared, old_names)
  declared[!is.na(renamed)] <- new_names[renamed[!is.na(renamed)]]
  declared
}


.materialize_missing_point_prior_samples <- function(model_samples, prior_list) {

  if(is.null(prior_list) || length(prior_list) == 0L || nrow(model_samples) == 0L){
    return(model_samples)
  }

  for(parameter in names(prior_list)){
    prior <- prior_list[[parameter]]
    if(!is.prior.point(prior)){
      next
    }
    if(is.expression(prior$parameters[["location"]])){
      coordinates <- .prior_linear_prior_columns(parameter, prior)
      if(all(coordinates %in% colnames(model_samples))) next
      .bt_formula_point_stop(parameter, "missing_point_owner", "this generic summary reader has no expression replay owner")
    }
    point_samples <- .point_prior_sample_matrix(
      prior = prior,
      parameter = parameter,
      n_samples = nrow(model_samples)
    )
    missing <- !colnames(point_samples) %in% colnames(model_samples)
    if(any(missing)){
      model_samples <- cbind(
        model_samples,
        point_samples[, missing, drop = FALSE]
      )
    }
  }

  model_samples
}

.point_prior_sample_matrix <- function(prior, parameter, n_samples){

  if(is.null(.bt_formula_numeric_point(prior))){
    .bt_formula_point_stop(parameter, "missing_point_owner", "this generic point reader requires a finite numeric scalar location")
  }

  if(is.prior.factor(prior)){
    return(.generate_factor_prior_sample_matrix(
      prior = prior,
      parameter = parameter,
      n_samples = n_samples
    ))
  }

  if(is.prior.vector(prior)){
    parameter_names <- .JAGS_prior_factor_names(parameter, prior)
    values <- rep(prior[["parameters"]][["location"]],
                  length.out = length(parameter_names))
    samples <- matrix(
      rep(values, each = n_samples),
      nrow = n_samples,
      ncol = length(parameter_names)
    )
    colnames(samples) <- parameter_names
    return(samples)
  }

  samples <- matrix(
    prior[["parameters"]][["location"]],
    nrow = n_samples,
    ncol = 1L
  )
  colnames(samples) <- parameter
  samples
}


#' @rdname posterior_extraction_helpers
#' @description Helper to remove all columns associated with a parameter
#' @param model_samples matrix of posterior samples
#' @param prior prior object for the parameter
#' @param par_name name of the parameter
#' @return updated model_samples matrix
.remove_parameter_columns <- function(model_samples, prior, par_name) {

  # collect all column patterns to remove
  cols_to_remove <- character(0)

  if (is.prior.spike_and_slab(prior)) {
    # spike and slab: remove main parameter, indicator, inclusion, variable
    cols_to_remove <- c(
      par_name,
      paste0(par_name, "_indicator"),
      paste0(par_name, "_inclusion"),
      paste0(par_name, "_variable")
    )
    # also handle factor spike and slab with indexed columns
    cols_to_remove <- c(cols_to_remove,
      colnames(model_samples)[grepl(paste0("^", par_name, "\\["), colnames(model_samples))],
      colnames(model_samples)[grepl(paste0("^", par_name, "_variable\\["), colnames(model_samples))]
    )

  } else if (is.prior.mixture(prior)) {
    # mixture: remove main parameter, indicator, and component-specific columns
    cols_to_remove <- c(
      par_name,
      paste0(par_name, "_indicator")
    )
    # handle factor mixture with indexed columns
    cols_to_remove <- c(cols_to_remove,
      colnames(model_samples)[grepl(paste0("^", par_name, "\\["), colnames(model_samples))]
    )

    # check for bias mixture (PET, PEESE, omega, p-hacking)
    if (inherits(prior, "prior.bias_mixture")) {
      cols_to_remove <- c(cols_to_remove, .selection_bias_parameter_names(prior))
      cols_to_remove <- c(cols_to_remove,
        colnames(model_samples)[grepl("^omega\\[", colnames(model_samples))]
      )
    }

  } else if (is_prior_phacking(prior)) {
    cols_to_remove <- c(par_name, "omega", "alpha", "pi_null", "phack_kind")
    cols_to_remove <- c(cols_to_remove,
      colnames(model_samples)[grepl("^omega\\[", colnames(model_samples))]
    )

  } else if (is_prior_bias(prior)) {
    cols_to_remove <- c(par_name, .selection_bias_parameter_names(prior), "alpha", "pi_null")
    cols_to_remove <- c(cols_to_remove,
      colnames(model_samples)[grepl("^omega\\[", colnames(model_samples))]
    )

  } else if (is.prior.vector(prior) && !is.prior.factor(prior)) {
    cols_to_remove <- c(
      par_name,
      colnames(model_samples)[startsWith(colnames(model_samples), paste0(par_name, "["))]
    )
    if (is.prior.simplex(prior)) {
      eta_name <- .JAGS_prior_dirichlet_eta_name(par_name)
      cols_to_remove <- c(
        cols_to_remove,
        eta_name,
        colnames(model_samples)[startsWith(colnames(model_samples), paste0(eta_name, "["))]
      )
    }

  } else if (is.prior.ordered(prior)) {
    cols_to_remove <- c(
      .JAGS_prior_factor_names(par_name, prior),
      .prior_ordered_total_monitor_names(prior, par_name)
    )
    for(record in .prior_ordered_dirichlet_records(prior)){
      eta_name <- .JAGS_prior_dirichlet_eta_name(record$node)
      cols_to_remove <- c(
        cols_to_remove,
        eta_name,
        colnames(model_samples)[startsWith(colnames(model_samples), paste0(eta_name, "["))]
      )
    }

  } else if (is.prior.factor(prior)) {
    # factor prior: remove all indexed columns
    cols_to_remove <- .JAGS_prior_factor_names(par_name, prior)

  } else if (is.prior.PET(prior)) {
    # PET prior: remove the PET column (samples are stored as "PET", not par_name)
    cols_to_remove <- c(par_name, "PET")

  } else if (is.prior.PEESE(prior)) {
    # PEESE prior: remove the PEESE column (samples are stored as "PEESE", not par_name)
    cols_to_remove <- c(par_name, "PEESE")

  } else {
    # simple prior: just remove the main column
    cols_to_remove <- par_name
  }

  # remove duplicates and filter to existing columns
  cols_to_remove <- unique(cols_to_remove)
  cols_to_remove <- cols_to_remove[cols_to_remove %in% colnames(model_samples)]

  model_samples <- model_samples[, !colnames(model_samples) %in% cols_to_remove, drop = FALSE]

  return(model_samples)
}


#' @rdname posterior_extraction_helpers
#' @param remove_parameters character vector of parameter names to remove, or TRUE to remove all non-formula parameters.
#' If "bias" is specified and the bias prior contains PET, PEESE, or weightfunction priors,
#' the corresponding parameters (PET, PEESE, omega) are also added to the removal list.
#' @param remove_formulas character vector of formula names whose parameters should be removed
#' @param keep_parameters character vector of parameter names to keep (all others removed unless in keep_formulas).
#' If "bias" is specified and the bias prior contains PET, PEESE, or weightfunction priors,
#' the corresponding parameters (PET, PEESE, omega) are also added to the keep list.
#' @param keep_formulas character vector of formula names whose parameters should be kept (all others removed unless in keep_parameters)
#' @param remove_random_effects character vector of random-effect names/blocks to remove.
#' @param keep_random_effects character vector of random-effect names/blocks to keep while leaving non-random parameters unaffected.
#' @param remove_random_structures character vector of random-effect covariance structures to remove.
#' @param keep_random_structures character vector of random-effect covariance structures to keep while leaving non-random parameters unaffected.
#' @param remove_spike_0 whether to remove spike at 0 priors
#' @return character vector of the names of the parameters to remove from
#'   \code{prior_list} and the samples
.filter_parameters <- function(prior_list, remove_parameters = NULL, remove_formulas = NULL,
                               keep_parameters = NULL, keep_formulas = NULL,
                               remove_random_effects = NULL, keep_random_effects = NULL,
                               remove_random_structures = NULL, keep_random_structures = NULL,
                               remove_spike_0 = TRUE) {

  # get formula parameter for each prior
  prior_formulas <- sapply(prior_list, function(p) {
    form <- attr(p, "parameter", exact = TRUE)
    if (is.null(form)) "__none" else form

  })

  # helper function to get bias-related parameters from a bias prior
  .get_bias_params <- function(prior_list, bias_name = "bias") {
    bias_params <- character(0)
    if (bias_name %in% names(prior_list)) {
      bias_params <- .selection_bias_parameter_names(prior_list[[bias_name]])
    }
    return(bias_params)
  }

  # initialize parameters to remove
  params_to_remove <- character(0)
  random_keep_matches <- character(0)

  # handle remove_spike_0
  if (remove_spike_0) {
    spike_0_params <- names(prior_list)[sapply(seq_along(prior_list), function(i) {
      # expression locations are derived values, never a structural zero
      is.prior.point(prior_list[[i]]) &&
        is.numeric(prior_list[[i]][["parameters"]][["location"]]) &&
        isTRUE(all(prior_list[[i]][["parameters"]][["location"]] == 0))
    })]
    params_to_remove <- c(params_to_remove, spike_0_params)
  }

  # handle remove_parameters
  if (is.logical(remove_parameters) && isTRUE(remove_parameters)) {
    # remove all non-formula parameters
    non_formula_params <- names(prior_list)[prior_formulas == "__none"]
    params_to_remove <- c(params_to_remove, non_formula_params)
  } else if (is.character(remove_parameters)) {
    remove_parameters_expanded <- .expand_parameter_filter_aliases(prior_list, remove_parameters)
    params_to_remove <- c(params_to_remove, remove_parameters_expanded)
    # if "bias" is in remove_parameters, also add corresponding bias-related parameters
    if ("bias" %in% remove_parameters) {
      params_to_remove <- c(params_to_remove, .get_bias_params(prior_list, "bias"))
    }
  }

  # handle remove_formulas
  if (!is.null(remove_formulas)) {
    formula_params <- names(prior_list)[prior_formulas %in% remove_formulas]
    params_to_remove <- c(params_to_remove, formula_params)
  }

  # handle random-effect-specific filters. These filters restrict only
  # random-effect rows; non-random parameters are governed by the ordinary
  # parameter/formula filters below.
  if(!is.null(remove_random_effects)){
    params_to_remove <- c(
      params_to_remove,
      names(prior_list)[.bt_random_effect_filter_matches(
        prior_list,
        random_effects = remove_random_effects
      )]
    )
  }
  if(!is.null(remove_random_structures)){
    params_to_remove <- c(
      params_to_remove,
      names(prior_list)[.bt_random_effect_filter_matches(
        prior_list,
        random_structures = remove_random_structures
      )]
    )
  }
  if(!is.null(keep_random_effects) || !is.null(keep_random_structures)){
    random_flags <- .bt_random_effect_prior_flags(prior_list)
    random_params <- random_flags$name[random_flags$any]
    random_keep_matches <- names(prior_list)[.bt_random_effect_filter_matches(
      prior_list,
      random_effects = keep_random_effects,
      random_structures = keep_random_structures
    )]
    params_to_remove <- c(params_to_remove, setdiff(random_params, random_keep_matches))
  }

  # handle keep_parameters and keep_formulas (these define what to keep, everything else is removed)
  if (!is.null(keep_parameters) || !is.null(keep_formulas)) {
    # start with all parameters as candidates for removal
    all_params <- names(prior_list)

    # determine which parameters to keep
    params_to_keep <- character(0)

    if (!is.null(keep_parameters)) {
      keep_parameters_expanded <- .expand_parameter_filter_aliases(prior_list, keep_parameters)
      params_to_keep <- c(params_to_keep, keep_parameters_expanded)
      # if "bias" is in keep_parameters, also add corresponding bias-related parameters
      if ("bias" %in% keep_parameters) {
        params_to_keep <- c(params_to_keep, .get_bias_params(prior_list, "bias"))
      }
    }

    if (!is.null(keep_formulas)) {
      formula_params_to_keep <- names(prior_list)[prior_formulas %in% keep_formulas]
      params_to_keep <- c(params_to_keep, formula_params_to_keep)
    }
    if(length(random_keep_matches) > 0L){
      params_to_keep <- c(params_to_keep, random_keep_matches)
    }

    # add parameters not in keep list to removal list
    params_not_kept <- all_params[!all_params %in% params_to_keep]
    params_to_remove <- c(params_to_remove, params_not_kept)

    # if "bias" is in params_not_kept, also add corresponding bias-related parameters
    if ("bias" %in% params_not_kept) {
      params_to_remove <- c(params_to_remove, .get_bias_params(prior_list, "bias"))
    }
  }

  # remove duplicates

  params_to_remove <- unique(params_to_remove)

  return(params_to_remove)
}

.expand_parameter_filter_aliases <- function(prior_list, parameters) {

  if(is.null(parameters) || length(parameters) == 0L){
    return(parameters)
  }

  expanded <- parameters
  for(parameter in parameters){
    matches <- .parameter_filter_alias_matches(prior_list, parameter)
    if(length(matches) > 0L){
      expanded <- c(expanded, matches)
    }
  }

  unique(expanded)
}

.parameter_filter_alias_matches <- function(prior_list, alias) {

  .bt_random_effect_alias_matches(prior_list, alias)
}


#' @rdname posterior_extraction_helpers
#' @param par parameter name
#' @param conditional whether to compute conditional summary
#' @param remove_inclusion whether to remove inclusion indicators
#' @param warnings character vector for collecting warnings
#' @return list with updated model_samples, prior_list, and warnings
.process_spike_and_slab <- function(model_samples, prior_list, par, conditional = FALSE, remove_inclusion = FALSE, warnings = NULL) {

  # prepare parameter names
  if (is.prior.factor(.get_spike_and_slab_variable(prior_list[[par]]))) {
    if (.get_prior_factor_levels(.get_spike_and_slab_variable(prior_list[[par]])) == 1) {
      par_names <- par
    } else {
      par_names <- paste0(par, "[", 1:.get_prior_factor_levels(.get_spike_and_slab_variable(prior_list[[par]])), "]")
    }
  } else {
    par_names <- par
  }

  # change the samples between conditional/averaged based on the preferences
  if (conditional) {
    # compute the number of conditional samples
    n_conditional_samples <- sum(model_samples[, colnames(model_samples) == paste0(par, "_indicator")] == 1)

    # replace null samples with NAs (important for later transformations)
    model_samples[model_samples[, colnames(model_samples) == paste0(par, "_indicator")] != 1, par_names] <- NA

    # add warnings about conditional summary
    warnings <- c(warnings, .runjags_conditional_warning(par_names, n_conditional_samples))
  }

  # remove the inclusion
  model_samples <- model_samples[, colnames(model_samples) != paste0(par, "_inclusion"), drop = FALSE]

  # remove the latent variable
  model_samples <- model_samples[, !colnames(model_samples) %in% gsub(par, paste0(par, "_variable"), par_names), drop = FALSE]

  # remove/rename the inclusions probabilities
  if (remove_inclusion) {
    model_samples <- model_samples[, colnames(model_samples) != paste0(par, "_indicator"), drop = FALSE]
  } else {
    colnames(model_samples)[colnames(model_samples) == paste0(par, "_indicator")] <- paste0(par, " (inclusion)")
  }

  # modify the parameter list (forward the parameter attribute)
  variable_component <- .get_spike_and_slab_variable(prior_list[[par]])
  attr(variable_component, "parameter") <- attr(prior_list[[par]], "parameter", exact = TRUE)
  prior_list[[par]] <- variable_component

  return(list(model_samples = model_samples, prior_list = prior_list, warnings = warnings))
}


#' @rdname posterior_extraction_helpers
#' @param transformations list of transformations to apply
#' @param transform_factors whether the orthonormal, mean-difference and ordered
#'   factor coefficients will be transformed to the level scale later: then
#'   their raw coefficient columns are not transformed here (the transformation
#'   applies to their level columns)
#' @return updated model_samples matrix
.apply_parameter_transformations <- function(model_samples, transformations, prior_list, transform_factors = FALSE) {

  if (is.null(transformations)) {
    return(model_samples)
  }

  columns <- .parameter_transformation_columns(transformations, prior_list, transform_factors)
  for (par in names(transformations)) {
    for (column in intersect(columns[[par]], colnames(model_samples))) {
      model_samples[, column] <- do.call(transformations[[par]][["fun"]], c(list(model_samples[, column]), transformations[[par]][["arg"]]))
    }
  }

  return(model_samples)
}

# The columns .apply_parameter_transformations() transforms, per transformed
# parameter: the column of a scalar prior, the coordinate columns of vector
# priors and of factor mixtures and factor spike-and-slab priors, and the
# coefficient columns of treatment and independent priors or of
# orthonormal/meandif/ordered priors that won't be transformed to levels (with
# the total effects of ordered priors, which untransformed estimates tables
# show in place of the coefficients). NULL for orthonormal, meandif and
# ordered priors (also their mixtures and spike-and-slab priors) when they
# are transformed to levels: .transform_factor_contrasts() transforms their
# levels, once, and the coordinates are not transformed as well. Columns
# absent from the samples are skipped.
.parameter_transformation_columns <- function(transformations, prior_list, transform_factors = FALSE) {

  columns <- lapply(names(transformations), function(par) {
    if (transform_factors &&
        (is.prior.orthonormal(prior_list[[par]]) || is.prior.meandif(prior_list[[par]]) ||
         is.prior.ordered(prior_list[[par]]))) {
      NULL
    } else if (!is.prior.factor(prior_list[[par]]) &&
        (is.prior.vector(prior_list[[par]]) || .bt_prior_is_factor_family(prior_list[[par]]))) {
      .prior_linear_prior_columns(par, prior_list[[par]])
    } else if (!is.prior.factor(prior_list[[par]])) {
      par
    } else if (!transform_factors && is.prior.ordered(prior_list[[par]])) {
      c(
        .JAGS_prior_factor_names(par, prior_list[[par]]),
        .prior_ordered_total_monitor_names(prior_list[[par]], par)
      )
    } else if ((!transform_factors && (is.prior.orthonormal(prior_list[[par]]) || is.prior.meandif(prior_list[[par]]))) ||
               is.prior.treatment(prior_list[[par]]) || is.prior.independent(prior_list[[par]])) {
      .JAGS_prior_factor_names(par, prior_list[[par]])
    } else {
      NULL
    }
  })
  names(columns) <- names(transformations)

  columns
}


#' @rdname posterior_extraction_helpers
#' @param transform_factors whether to transform the orthonormal,
#'   mean-difference and ordered factor coefficients to the level scale
#' @param components mixture components summarized as parameters of their
#'   own: a list keyed by those parameters with the mixture's \code{parameter}
#'   and the \code{component}
#' @param with_label_parts whether the label parts of the transformed columns
#'   are attached as the \code{"label_parts"} attribute
#' @param raw_model_samples optional aligned fitted primitive draws used to
#'   retain ordered source semantics through a factor transformation
#' @return updated model_samples matrix
.transform_factor_contrasts <- function(model_samples, prior_list, transform_factors = FALSE, transformations = NULL,
                                        components = list(), with_label_parts = FALSE,
                                        raw_model_samples = NULL) {

  factor_parameters <- names(prior_list)[vapply(
    prior_list,
    function(x) is.prior.orthonormal(x) | is.prior.meandif(x) | is.prior.ordered(x),
    logical(1)
  )]

  if (!transform_factors || length(factor_parameters) == 0) {
    return(model_samples)
  }
  label_parts <- list()

  transformed_centered <- factor_parameters[
    vapply(factor_parameters, function(parameter){
      is.prior.orthonormal(prior_list[[parameter]]) || is.prior.meandif(prior_list[[parameter]])
    }, logical(1))
  ]
  if (any(transformed_centered %in% names(transformations))) {
    message("The transformation was applied to the differences from the mean. Note that non-linear transformations do not map from the orthonormal/meandif contrasts to the differences from the mean.")
  }

  for (par in factor_parameters) {

    prior_list[[par]] <- .add_factor_metadata_from_named_objects(prior_list[[par]])
    par_names <- .JAGS_prior_factor_names(par, prior_list[[par]])

    temp_position <- min(which(colnames(model_samples) %in% par_names))
    # the coefficients in the declared order of the contrast design, whatever the column order of the draws
    temp_samples  <- model_samples[, par_names[par_names %in% colnames(model_samples)], drop = FALSE]
    if(is.prior.ordered(prior_list[[par]]) && !is.null(raw_model_samples)){
      spec <- .bt_ordered_spec(par,prior_list[[par]])
      source <- .bt_ordered_source_new(par,list(spec),
        list(.bt_ordered_source_rows(spec,raw_model_samples,seq_len(nrow(raw_model_samples)))),
        rep(1L,nrow(raw_model_samples)),seq_len(nrow(raw_model_samples)))
      temp_samples <- .bt_meta_set(temp_samples,"ordered_source",source)
    }
    model_samples <- model_samples[, !colnames(model_samples) %in% par_names, drop = FALSE]

    transformed_class <- if(is.prior.ordered(prior_list[[par]])) {
      "mixed_posteriors.ordered_transformed"
    }else if(is.prior.orthonormal(prior_list[[par]])) {
      "mixed_posteriors.orthonormal_transformed"
    }else{
      "mixed_posteriors.meandif_transformed"
    }

    transformed_samples <- .transform_factor_contrast_samples(
      coefficient_samples = temp_samples,
      metadata            = prior_list[[par]],
      parameter           = if(is.null(components[[par]])) par else components[[par]]$parameter,
      transformed_class   = transformed_class
    )
    if(is.prior.ordered(prior_list[[par]])){
      # the reference level of a cumulative contrast is fixed at zero
      transformed_samples <- .transformed_factor_drop_structural_levels(
        transformed_samples,
        metadata = prior_list[[par]]
      )
    }
    transformed_parts <- .bt_draws_label_parts(transformed_samples, par)
    if(!is.null(components[[par]])){
      # levels of a mixture component summarized on its own
      transformed_parts <- .bt_label_parts_update(
        transformed_parts,
        component = components[[par]]$component
      )
      colnames(transformed_samples) <- .bt_label(transformed_parts, style = "selector")
    }
    label_parts[colnames(transformed_samples)] <- transformed_parts

    # apply transformation if specified (the label parts of the levels record
    # it: the transformed values are no catalog quantities)
    if (!is.null(transformations[[par]])) {
      for (i in seq_len(ncol(transformed_samples))) {
        transformed_samples[, i] <- do.call(transformations[[par]][["fun"]], c(list(transformed_samples[, i]), transformations[[par]][["arg"]]))
      }
      label_parts[colnames(transformed_samples)] <- .bt_label_parts_add_output_transformation(
        label_parts[colnames(transformed_samples)],
        "custom"
      )
    }

    # place the transformed samples back
    model_samples <- cbind(
      if (temp_position > 1) model_samples[, 1:(temp_position - 1), drop = FALSE],
      unclass(transformed_samples)[, , drop = FALSE],
      if (temp_position <= ncol(model_samples)) model_samples[, temp_position:ncol(model_samples), drop = FALSE]
    )
  }

  if (with_label_parts) {
    attr(model_samples, "label_parts") <- label_parts
  }
  return(model_samples)
}


