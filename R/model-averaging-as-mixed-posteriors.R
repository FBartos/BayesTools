#' @title Export BayesTools JAGS model posterior distribution as model-average posterior distributions via \code{mix_posteriors}
#'
#' @description Creates a model-averages posterior distributions on a single
#' model that allows mimicking the [mix_posteriors] functionality. This function
#' is useful when the model-averaged ensemble is based on [prior_spike_and_slab]
#' or [prior_mixture] priors - the model-averaging is done within the model.
#'
#' @param model model fit via the [JAGS_fit] function with this version of
#' BayesTools. Fits without its parameter map and fit contract (such as fits
#' created by BayesTools 0.3.0) must be refitted: they stop with an error of
#' class `BayesTools_refit_required` (see [JAGS_validate_fit_contract()]).
#' @param conditional a character vector of parameters to be conditioned on
#' @param conditional_rule a character string specifying the rule for conditioning.
#' Either "AND" or "OR". Defaults to "AND".
#' @param force_plots temporal argument allowing to generate conditional posterior samples
#' suitable for prior and posterior plots. Only available when conditioning on a
#' single parameter.
#' @param transform_scaled whether to transform samples from standardized (scaled) to
#' original (unscaled) scale. When \code{TRUE}, posterior samples are
#' transformed, and the result can be directly passed to [plot_posterior] which will
#' automatically detect the transformation and use transformed deterministic prior densities.
#' Requires a model fitted with \code{formula_scale_list}. Defaults to \code{FALSE}.
#' With \code{FALSE}, the draws need no original-scale conversion of the
#' formulas: a fit whose conversion is unavailable (an error of class
#' \code{BayesTools_formula_transform_unavailable}) keeps its fitted-scale
#' draws; a later original-scale table of them (see [ensemble_estimates_table()])
#' refuses if it needs the unavailable conversion.
#' The transformed prior densities are computed for the requested
#' \code{parameters} only and are kept for the fitted object, so repeated calls
#' with the same fit, priors, conditioning, and \code{n_prior_samples} reuse them.
#' The prior density of a random-effect SD is that of the SD on the original
#' scale: the fitted law rescaled when the original-scale SD is a rescaling of
#' one fitted SD, and otherwise (an SD that combines several fitted SDs, such as
#' the intercept SD of a block with a non-centered scaled slope) unavailable,
#' which [hypothesis_BF()], [marginal_posterior()] with \code{prior_samples = TRUE}
#' and [plot_posterior()] with \code{prior = TRUE} report with an error of class
#' \code{BayesTools_formula_measure_unavailable} (see [posterior_measure_check()]).
#' @param apply_modifiers whether the samples are of the coefficients with
#' the formula modifiers of their priors (\code{multiply_by}) applied (see
#' [parameter_catalog()]). On the original predictor scale the design
#' transformation acts on the contributions. A model without modifiers
#' gives the declared samples. Every element of the result
#' records the value in its draw metadata (see [posterior_metadata()]).
#' Defaults to \code{TRUE}.
#' @param n_prior_samples controls the numerical grid used for transformed
#' prior densities when \code{transform_scaled = TRUE}. Defaults to 10000.
#' @inheritParams ensemble_inference
#'
#' @return \code{as_mixed_posteriors} returns a named list of mixed posterior
#' distributions (vectors or matrices). For an ordered term with a Bernoulli
#' total or total component, its fitted states determine the atom masses of
#' each selected increment or level. Recreate older mixed posteriors from
#' the fitted model if the source information is missing.
#'
#' @seealso [mix_posteriors]
#'
#' @name as_mixed_posteriors
#' @export
as_mixed_posteriors <- function(model, parameters, conditional = NULL, conditional_rule = "AND", force_plots = FALSE,
                                 transform_scaled = FALSE, n_prior_samples = 10000,
                                 apply_modifiers = TRUE){

  .bt_coefficient_projection(model, parameters, conditional, conditional_rule, force_plots,
                             transform_scaled, n_prior_samples, apply_modifiers, selected_only = FALSE)
}

.bt_coefficient_projection <- function(model, parameters, conditional, conditional_rule, force_plots,
                                       transform_scaled, n_prior_samples, apply_modifiers, selected_only) {
  # check input
  if(!inherits(model, "BayesTools_fit"))
    stop("'model' must be a 'BayesTools_fit'")
  .bt_require_fit_contract(model, "model")
  check_char(parameters, "parameters", check_length = FALSE)
  check_char(conditional, "conditional", check_length = FALSE, allow_values = c(parameters, "PET", "PEESE", "PETPEESE", "omega", "phacking", "alpha", "pi_null"), allow_NULL = TRUE)
  check_char(conditional_rule, "conditional_rule", allow_values = c("AND", "OR"))
  check_bool(transform_scaled, "transform_scaled")
  apply_modifiers <- .bt_apply_modifiers_resolve(apply_modifiers, "as_mixed_posteriors()", model)
  check_int(n_prior_samples, "n_prior_samples", lower = 1)

  # extract the list of priors
  priors <- attr(model, "prior_list", exact = TRUE)
  if (selected_only) {
    drop <- vapply(priors, function(prior) {
      is.prior.vector(prior) && any(startsWith(names(attributes(prior)), "random_"))
    }, logical(1))
    priors <- priors[!drop | names(priors) %in% c(parameters, conditional)]
  }
  ordered_specs <- JAGS_ordered_parameter_spec(model,intersect(parameters,names(priors)[vapply(priors,is.prior.ordered,logical(1))]))
  prior_density_priors <- priors
  # the logical predictors of the fitted designs keep their recorded contrasts
  formula_scale <- .bt_formula_scale_list_with_logical_contrasts(
    attr(model, "formula_scale"), attr(model, "formula_design", exact = TRUE))
  # Only scaled predictors define an original-scale transformation; entries
  # without one (which still carry their unscale design) map every
  # coefficient to itself.
  scaled <- !apply_modifiers && transform_scaled && .bt_formula_scale_has_scaled(formula_scale)
  condition_event <- .condition_event(
    prior_list        = priors,
    conditional       = conditional,
    conditional_rule  = conditional_rule
  )

  projection <- .bt_fitted_projection(model, condition_event, priors)
  if (is.null(projection)) {
    warning("No samples left after conditioning.", call. = FALSE, immediate. = TRUE)
    return(list())
  }
  source_rows <- projection$binding$source
  condition_probability <- projection$probability
  model_samples <- as.matrix(projection$samples)
  density_source <- if (is.null(condition_probability)) model_samples else .extract_posterior_samples(model)
  posterior_density_sources <- .posterior_density_sources(model, density_source)
  posterior_ordinate_sources <- .posterior_ordinate_sources(model, density_source)

  # apply scale transformation to posterior samples if requested
  original_model_samples <- model_samples
  formula_state <- tryCatch(.bt_formula_state_new(model, original_model_samples, parameters, source_rows,
    condition_event = condition_event, original = transform_scaled && !apply_modifiers),
    BayesTools_formula_multiplier_expression = function(e){
      if(!apply_modifiers) stop(e)
      NULL
    })
  if(scaled){
    model_samples <- .bt_transform_scale_posterior(model_samples, formula_scale,
      formula_design = attr(model, "formula_design", exact = TRUE),
      prior_list = attr(model, "prior_list", exact = TRUE),
      targets = unique(unlist(lapply(parameters, function(owner){
        .prior_linear_prior_columns(owner, priors[[owner]])
      }), use.names = FALSE)))
    posterior_density_sources <- list()
    posterior_ordinate_sources <- list()
  }

  out    <- list()
  fitted_bernoulli_atoms <- list()
  catalog <- parameter_catalog(model, apply_modifiers = FALSE)

  for(p in seq_along(parameters)){

    # prepare parameter specific values
    temp_parameter <- parameters[p]
    temp_prior     <- priors[[temp_parameter]]
    # Decode discrete branches in the fitted coordinates on which they were
    # declared. Keep their joint atom law for the original-scale mapping.
    map_atoms <- scaled && .posterior_atoms_has_bernoulli(temp_prior)
    parameter_samples <- if(map_atoms) original_model_samples else model_samples

    if(is.prior.spike_and_slab(temp_prior)){
      # spike and slab priors
      out[[temp_parameter]] <- .as_mixed_posteriors.spike_and_slab(parameter_samples, temp_prior, temp_parameter)

    }else if(is.prior.mixture(temp_prior)){
      # mixture priors
      out[[temp_parameter]] <- .as_mixed_posteriors.mixture(
        parameter_samples, temp_prior, temp_parameter,
        condition_event[["conditional"]],
        conditional_rule = condition_event[["conditional_rule"]]
      )

    }else if(is_prior_phacking(temp_prior)){
      # p-hacking priors
      out[[temp_parameter]] <- .as_mixed_posteriors.phacking(model_samples, temp_prior, temp_parameter)

    }else if(is_prior_bias(temp_prior)){
      # composed publication-bias priors
      out[[temp_parameter]] <- .as_mixed_posteriors.bias(model_samples, temp_prior, temp_parameter, condition_event[["conditional"]])

    }else if(is.prior.weightfunction(temp_prior)){
      # weight functions
      out[[temp_parameter]] <- .as_mixed_posteriors.weightfunction(model_samples, temp_prior, temp_parameter)

    }else if(is.prior.factor(temp_prior)){
      # factor priors
      out[[temp_parameter]] <- .as_mixed_posteriors.factor(parameter_samples, temp_prior, temp_parameter)

    }else if(is.prior.vector(temp_prior)){
      # vector priors
      out[[temp_parameter]] <- .as_mixed_posteriors.vector(model_samples, temp_prior, temp_parameter)

    }else if(is.prior.simple(temp_prior)){
      # simple priors
      out[[temp_parameter]] <- .as_mixed_posteriors.simple(parameter_samples, temp_prior, temp_parameter)

    }else if(is.prior.improper(temp_prior)){
      # improper priors: the draws, without a prior law
      out[[temp_parameter]] <- .as_mixed_posteriors.improper(parameter_samples, temp_prior, temp_parameter)

    }else if(is.prior.R2_budget(temp_prior)){
      # the realized total of a gated or spiked R-squared budget (an atom at
      # zero): the mixed posterior of its catalog quantity
      out[[temp_parameter]] <- .bt_R2_as_mixed_total(model_samples, temp_prior, temp_parameter,
        law = .bt_R2_conditioned_law(priors, condition_event, temp_parameter))

    }else{
      stop("The posterior samples cannot be mixed: unsupported prior distributions.")
    }
    if(map_atoms){
      x <- out[[temp_parameter]]
      fitted_bernoulli_atoms[temp_parameter] <- list(.posterior_atoms_get(x))
      columns <- .posterior_atoms_coefficient_columns(x, temp_parameter)
      x[] <- model_samples[, columns, drop = FALSE]
      out[[temp_parameter]] <- .bt_meta_refresh(x)
    }
    # the coefficients of a gated R-squared budget term have an atom at zero
    if(is.prior.R2(temp_prior) && .bt_R2_term_has_core(temp_prior)){
      out[[temp_parameter]] <- .bt_R2_set_gated_atoms(out[[temp_parameter]], original_model_samples,
                                                       temp_parameter, temp_prior,
                                                       law = .bt_R2_conditioned_law(priors, condition_event, temp_parameter))
    }

    # add formula relevant information
    if(is.prior.ordered(temp_prior)){
      spec <- ordered_specs[[temp_parameter]]
      retained <- .bt_ordered_source_new(temp_parameter, list(spec),
        list(.bt_ordered_source_rows(spec, original_model_samples, seq_len(nrow(original_model_samples)))),
        rep(1L, length(source_rows)), source_rows)
      formula_parameter <- .bt_label_formula_parameter(temp_prior)
      original_sd <- scaled && isTRUE(attr(temp_prior, "random_sd", exact = TRUE))
      if(original_sd){
        map <- .as_mixed_posteriors_random_sd_map(model, formula_parameter, spec$coefficient_names)
        retained$projection_design <- diag(map$factors, nrow = length(map$factors))
        dimnames(retained$projection_design) <- list(colnames(out[[temp_parameter]]), spec$coefficient_names)
        retained$original_sd_refusals <- map$refused
        # A composite can have a certified continuous posterior even though
        # its prior density is unavailable. Retain its actual original draws.
        if(length(map$refused)){
          fitted <- parameter_catalog(model, transform_scaled = FALSE, apply_modifiers = FALSE)$quantities
          fitted <- fitted[fitted$role == "random_sd", , drop = FALSE]
          coordinates <- vapply(fitted$extraction_key, `[[`, character(1), "source_parameter")
          point_free <- vapply(names(map$refused), function(column){
            ids <- fitted$quantity_id[coordinates == column]
            original <- catalog$quantities[catalog$quantities$quantity_id %in% ids, , drop = FALSE]
            nrow(original) == 1L && .bt_parameter_point_free(model, original)
          }, logical(1))
          columns <- names(map$refused)[point_free]
          if(length(columns)) retained$continuous_original_sd <- model_samples[, columns, drop = FALSE]
        }
      }
      out[[temp_parameter]] <- .bt_meta_set(out[[temp_parameter]], "ordered_source", retained)
      out[[temp_parameter]] <- .bt_meta_set(out[[temp_parameter]], "draw_index", source_rows)
      if(original_sd || !scaled || is.null(formula_scale[[formula_parameter]])){
        out[[temp_parameter]] <- .bt_ordered_source_semantics(out[[temp_parameter]],
          diag(ncol(out[[temp_parameter]])),colnames(out[[temp_parameter]]))
      }
    }
    if(!is.null(attr(temp_prior, which = "parameter", exact = TRUE))){
      class(out[[temp_parameter]]) <- c(class(out[[temp_parameter]]), "mixed_posteriors.formula")
      out[[temp_parameter]] <- .bt_meta_set(out[[temp_parameter]], "formula_parameter", attr(temp_prior, which = "parameter", exact = TRUE))
      out[[temp_parameter]] <- .bt_meta_set(out[[temp_parameter]], "log_intercept", .mixed_posteriors_formula_log_intercept(
        list(model),
        attr(temp_prior, which = "parameter", exact = TRUE)
      ))
    }
    if(scaled){
      out[[temp_parameter]] <- .posterior_support_drop(
        out[[temp_parameter]],
        recursive = TRUE
      )
    }

    # the fitted coordinate and label parts of every column, describing the
    # draws on the scale they hold (columns that are a fitted coordinate name
    # the catalog quantity of that coordinate)
    verbatim <- .bt_meta_get(out[[temp_parameter]], "quantities")
    if(!is.null(verbatim)){
      out[[temp_parameter]] <- .bt_meta_set(
        out[[temp_parameter]],
        "quantities",
        .bt_mixed_coordinate_quantity_ids(verbatim, catalog)
      )
    }
    if(is.null(.bt_meta_get(out[[temp_parameter]], "quantities"))){
      out[[temp_parameter]] <- .bt_mixed_set_quantities(
        out[[temp_parameter]],
        parameter      = temp_parameter,
        prior          = temp_prior,
        columns        = if(is.null(dim(out[[temp_parameter]]))){
          temp_parameter
        }else{
          colnames(out[[temp_parameter]])
        },
        catalog        = catalog,
        original_scale = scaled
      )
    }

    # add conditioning information
    out[[temp_parameter]] <- .condition_event_set_attributes(
      out[[temp_parameter]],
      condition_event,
      probability = condition_probability
    )

    out[[temp_parameter]] <- .posterior_density_attach(
      samples            = out[[temp_parameter]],
      sources            = posterior_density_sources,
      parameter          = temp_parameter,
      conditional        = condition_event[["conditional"]],
      conditional_rule   = conditional_rule,
      condition_key      = condition_event[["condition_key"]],
      allow_unlabeled    = length(parameters) == 1L
    )
    out[[temp_parameter]] <- .posterior_ordinate_attach(
      samples            = out[[temp_parameter]],
      sources            = posterior_ordinate_sources,
      parameter          = temp_parameter,
      conditional        = condition_event[["conditional"]],
      conditional_rule   = conditional_rule,
      condition_key      = condition_event[["condition_key"]],
      allow_unlabeled    = length(parameters) == 1L
    )

  }

  attr(out, "prior_list")       <- priors
  out <- .condition_event_set_attributes(out, condition_event,
                                         probability = condition_probability)
  if(length(posterior_density_sources) > 0L){
    out <- .bt_meta_set(out, "posterior_density", posterior_density_sources[[1]])
    if(length(posterior_density_sources) > 1L){
      out <- .bt_meta_set(out, "posterior_densities", posterior_density_sources[-1])
    }
  }
  if(length(posterior_ordinate_sources) > 0L){
    out <- .bt_meta_set(out, "posterior_ordinate", posterior_ordinate_sources[[1]])
    if(length(posterior_ordinate_sources) > 1L){
      out <- .bt_meta_set(out, "posterior_ordinates", posterior_ordinate_sources[-1])
    }
  }

  # propagate formula_scale attribute for transform_scaled support
  if(!is.null(formula_scale)){
    out <- .bt_meta_set(out, "formula_scale", formula_scale)
  }

  # generate and store transformed prior densities if requested
  if(scaled){
    # The prior law of a random-effect SD on the original scale needs the fitted
    # design of its block: the context stores the part of it that the SDs need.
    random_designs <- .bt_formula_designs_random_unscale_view(
      attr(model, "formula_design", exact = TRUE)
    )
    # The stored densities describe the unscaled monitored coefficients, which
    # are raw JAGS nodes: a formula prior's 'multiply_by' scales only the linear
    # predictor. The stored context keeps it for linear-predictor targets.
    prior_densities <- .generate_transformed_prior_densities(
      prior_list       = .marginal_posterior_strip_multiply_by(prior_density_priors),
      column_names     = colnames(model_samples),
      n_grid           = n_prior_samples,
      formula_scale    = formula_scale,
      conditional      = condition_event[["conditional"]],
      conditional_rule = conditional_rule,
      condition_event  = condition_event,
      parameters       = parameters,
      memo             = .bt_prior_density_memo(model),
      formula_design   = random_designs,
      apply_modifiers = FALSE
    )
    # the coefficients of R-squared budget terms: their own law, rescaled (with
    # the atom of a gate), in place of the linear-combination grid
    prior_densities <- .bt_R2_scaled_prior_densities(prior_densities, priors, formula_scale, condition_event)
    out <- .bt_meta_set(out, "prior_densities", prior_densities)
    out <- .as_mixed_posteriors_mark_random_sd_densities(out, prior_densities, formula_scale)
    out <- .bt_meta_set(out, "prior_context", .prior_density_build_context(
      prior_list       = prior_density_priors,
      column_names     = colnames(model_samples),
      formula_scale    = formula_scale,
      n_grid           = n_prior_samples,
      conditional      = condition_event[["conditional"]],
      conditional_rule = conditional_rule,
      condition_event  = condition_event,
      formula_design   = random_designs
    ))
    out <- .bt_meta_set(out, "transform_scaled", TRUE)
  }else{
    out <- .bt_meta_set(out, "prior_context", .prior_density_build_context(
      prior_list       = prior_density_priors,
      column_names     = colnames(model_samples),
      n_grid           = n_prior_samples,
      conditional      = condition_event[["conditional"]],
      conditional_rule = conditional_rule,
      condition_event  = condition_event
    ))
  }
  if(length(condition_event[["conditional"]]) > 0L || scaled){
    prior_density_context <- .bt_meta_get(out, "prior_context")
    for(parameter in names(out)){
      out[[parameter]] <- .posterior_support_set_from_prior_context(
        out[[parameter]],
        prior_density_context
      )
    }
  }

  out <- .bt_formula_state_attach(out, formula_state)
  class(out) <- c(class(out), "as_mixed_posteriors", "mixed_posteriors")
  if(scaled){
    out <- .posterior_atoms_unscale_mixed(
      out, model, original_model_samples, priors, formula_scale,
      conditional, conditional_rule, n_grid = n_prior_samples
    )
    for(owner in names(fitted_bernoulli_atoms)){
      out[[owner]] <- .as_mixed_posteriors_unscale_bernoulli_atoms(
        out[[owner]], fitted_bernoulli_atoms[[owner]], owner, model, priors[[owner]])
    }
  }
  # (the declared coefficients)
  out <- .bt_apply_modifiers_mark_declared(out)
  if(apply_modifiers){
    out <- .bt_applied_mixed_finish(out, model, original_model_samples, transform_scaled,
                                     n_prior_samples, condition_event)
  }
  attr(out, "bt_binding") <- projection$binding
  out
}

# The prior density of a random-effect SD whose law on the original predictor
# scale is unavailable (see .prior_density_context_random_sd_scale()) is
# marked unavailable on the element of the SD itself: the consumers of the
# stored densities (plots) and of the stored context (marginal posteriors,
# hypotheses) refuse it with the declared typed condition, as they do for a
# fixed coefficient. The draws and the other measures of the element remain.
.as_mixed_posteriors_mark_random_sd_densities <- function(out, prior_densities, formula_scale){

  unavailable <- .bt_meta_get(prior_densities, "measure_unavailable")
  if(is.null(unavailable)){
    return(out)
  }
  sd_columns <- unique(unlist(lapply(formula_scale, function(parameter_scale){
    lapply(attr(parameter_scale, "random_effect_sd_leaves", exact = TRUE), function(block){
      as.character(block$leaf_names)
    })
  }), use.names = FALSE))
  unavailable <- unavailable[
    unavailable$measure == "prior_density" & unavailable$column %in% sd_columns, , drop = FALSE
  ]

  for(i in seq_len(nrow(unavailable))){
    for(owner in names(out)){
      coordinates <- .posterior_atoms_coefficient_columns(out[[owner]], owner)
      position <- match(unavailable$column[[i]], coordinates)
      if(is.na(position)){
        next
      }
      labels <- if(is.matrix(out[[owner]])) colnames(out[[owner]]) else owner
      out[[owner]] <- .bt_formula_measure_mark(
        out[[owner]], labels[[position]], "prior_density", unavailable$reason[[i]],
        cause = if("cause" %in% names(unavailable)) unavailable$cause[[i]],
        diagnostics = if("diagnostics" %in% names(unavailable)) unavailable$diagnostics[[i]]
      )
    }
  }

  out
}

# Certified multipliers of the fitted SD coordinates and their refusals.
# Coordinates outside a block with scaled predictors keep their fitted units.
.as_mixed_posteriors_random_sd_map <- function(fit, prefix, columns){

  scale <- attr(fit, "formula_scale", exact = TRUE)[[prefix]]
  design <- attr(fit, "formula_design", exact = TRUE)[[prefix]]
  laws <- .random_sd_original_scale_laws(scale, prefix, .bt_formula_design_random_unscale_view(design))
  factors <- rep(1, length(columns))
  affected <- columns %in% names(laws$scale)
  factors[affected] <- laws$scale[columns[affected]]
  list(factors = factors, refused = laws$refused[intersect(columns, names(laws$refused))])
}

# Map a monitored Bernoulli component's joint atoms from its fitted units.
# A composite random SD has no such map. Other coordinates of that owner
# can still have a certified scalar marginal.
.as_mixed_posteriors_unscale_bernoulli_atoms <- function(samples, atoms, parameter, fit, prior){

  columns <- .posterior_atoms_coefficient_columns(samples, parameter)
  labels <- if(is.matrix(samples)) colnames(samples) else parameter
  if(is.null(atoms)) return(samples)
  scale <- attr(fit, "formula_scale", exact = TRUE)
  prefix <- .bt_label_formula_parameter(prior)
  if(!nzchar(prefix) || !length(scale[[prefix]])) return(.posterior_atoms_set(samples, atoms))
  random_sd <- isTRUE(attr(prior, "random_sd", exact = TRUE))
  factors <- rep(1, length(columns))
  if(random_sd){
    map <- .as_mixed_posteriors_random_sd_map(fit, prefix, columns)
    factors <- map$factors
    refused <- columns %in% names(map$refused)
  }else{
    transform <- JAGS_formula_coefficient_transform(fit, prefix, target_scale = "original")
    if(!all(columns %in% transform$target_names)) return(samples)
    coefficients <- transform$matrix[columns, , drop = FALSE]
    factors <- diag(coefficients[, columns, drop = FALSE])
    refused <- !is.finite(factors) | rowSums(coefficients != 0, na.rm = TRUE) != 1L |
      factors == 0 | transform$source_transforms[columns] != "identity" |
      transform$output_transforms[columns] != "identity"
    if(any(refused)){
      joint <- .as_mixed_posteriors_discrete_affine_atoms(samples, coefficients, transform, labels)
      if(!is.null(joint)){
        joint$component_probabilities <- atoms$component_probabilities
        atoms <- joint
        factors[] <- 1
        refused[] <- FALSE
      }
    }
  }
  # The formula producer may have marked the Bernoulli branch unavailable
  # while evaluating its probability analytically. Its observed atom states
  # certify every coordinate that is its own pure rescaling.
  unavailable <- .bt_meta_get(samples, "measure_unavailable")
  if(!is.null(unavailable)){
    unavailable <- unavailable[!(unavailable$measure == "atoms" &
      unavailable$column %in% labels[!refused]), , drop = FALSE]
    samples <- .bt_meta_set(samples, "measure_unavailable", if(nrow(unavailable)) unavailable)
  }
  if(!any(refused)){
    atoms$locations <- sweep(atoms$locations, 2L, factors, "*")
    return(.posterior_atoms_set(samples, atoms))
  }

  # A fixed-coefficient formula can already certify a compound marginal
  # (e.g. a Bernoulli term plus a continuous term). Keep that declaration.
  existing <- if(!random_sd) .posterior_atoms_get(samples, allow_partial = TRUE)
  if(!random_sd && !is.matrix(samples)) return(samples)
  marginals <- stats::setNames(vector("list", length(columns)), labels)
  first_refusal <- NULL
  marked <- unavailable$column[unavailable$measure == "atoms"]
  for(i in seq_along(columns)){
    if(refused[[i]]){
      reason <- paste0("The original-scale atoms of '", columns[[i]],
        "' have no certified map from its fitted Bernoulli states. Use 'transform_scaled = FALSE'.")
      cause <- if(random_sd) map$refused[[columns[[i]]]] else "unsupported_contribution_measure"
      if(is.null(first_refusal)){
        first_refusal <- if(labels[[i]] %in% marked){
          tryCatch(.bt_formula_measure_check(samples, "atoms", labels[[i]]),
                   BayesTools_formula_atoms_unavailable = identity)
        }else{
          errorCondition(reason, class = c("BayesTools_formula_atoms_unavailable",
            "BayesTools_formula_measure_unavailable"), target = labels[[i]], reason = cause, call = NULL)
        }
      }
      if(!is.null(existing$marginals[[i]])){
        marginals[[i]] <- existing$marginals[[i]]
      }else if(!labels[[i]] %in% marked){
        samples <- .bt_formula_measure_mark(samples, labels[[i]], "atoms", reason, cause = cause)
      }
    }else{
      marginal <- .posterior_atoms_for_column(atoms, i)
      marginal$locations <- marginal$locations * factors[[i]]
      marginals[[i]] <- marginal
    }
  }
  if(all(vapply(marginals, is.null, logical(1)))) return(.bt_meta_set(samples, "atoms", NULL))
  if(any(vapply(marginals, function(m) !is.null(m) && !length(m$mass), logical(1)))){
    return(.posterior_atoms_set(samples, .posterior_atoms_new(column_names = labels,
      source = atoms$source, component_probabilities = atoms$component_probabilities,
      marginals = marginals)))
  }
  .posterior_atoms_set(samples, .posterior_atoms_new(column_names = labels, source = atoms$source,
    component_probabilities = atoms$component_probabilities, joint_declared = FALSE,
    joint_unavailable = first_refusal, marginals = marginals))
}

# On a single conditioned fit, the formula state retains all coefficient
# coordinates row-for-row. If every active source of a static affine map
# takes only its declared finite point states, so does the displayed tuple.
# Counting aligned tuples preserves the dependence between fitted terms.
.as_mixed_posteriors_discrete_affine_atoms <- function(samples, coefficients, transform, labels){

  if(any(!is.finite(coefficients))) return(NULL)
  active <- colnames(coefficients)[colSums(coefficients != 0) > 0L]
  if(!length(active) || any(transform$source_transforms[active] != "identity") ||
     any(transform$output_transforms[rownames(coefficients)] != "identity")) return(NULL)
  state <- .bt_meta_get(samples, "formula_state")
  if(length(state$models) != 1L || nrow(state$values) != NROW(samples) ||
     !all(active %in% colnames(state$values))) return(NULL)
  groups <- .prior_linear_weight_groups(state$models[[1L]]$prior_list,
    stats::setNames(rep(1, length(active)), active))
  for(group in groups){
    p <- group$prior
    members <- if(is.prior.mixture(p)) as.list(p) else list(p)
    discrete <- vapply(members, function(member){
      (.posterior_atoms_is_bernoulli(member) || is.prior.point(member)) && !is.prior.vector(member) &&
        !.is_prior_expression(member) && is.numeric(member$truncation$lower) &&
        is.numeric(member$truncation$upper) && is.null(attr(member, "multiply_by", exact = TRUE))
    }, logical(1))
    if(!all(discrete) || !is.null(attr(p, "multiply_by", exact = TRUE)) ||
       (is.prior.mixture(p) && is.null(state$models[[1L]]$gate_plan))) return(NULL)
    support <- .posterior_support_from_prior(p)
    if(!isTRUE(support$exact) || !identical(support$type, "points") ||
       !all(state$values[, names(group$weights), drop = FALSE] %in% support$points)) return(NULL)
  }
  values <- matrix(as.numeric(samples), nrow = NROW(samples), ncol = NCOL(samples))
  if(any(!is.finite(values))) return(NULL)
  .posterior_atoms_observed_tuples(values, labels, source = "fitted_discrete_states")
}

# The posterior draws of a parameter with an improper prior. Its support is the
# prior's, it has no atoms, and its prior density is declared unavailable
# (cause 'improper_prior'): plots draw the posterior without a prior curve.
.as_mixed_posteriors.improper       <- function(model_samples, prior, parameter){

  samples <- unname(model_samples[, parameter])
  attr(samples, "parameter")  <- parameter
  attr(samples, "prior_list") <- prior
  attr(samples, "interaction")       <- FALSE
  attr(samples, "interaction_terms") <- NULL
  samples <- .posterior_support_set_from_prior_list(samples, prior)
  samples <- .posterior_atoms_set(
    samples,
    .posterior_atoms_from_priors(prior, 1, n_columns = 1L, column_names = parameter,
                                 source = "single_model_structure")
  )
  class(samples) <- c("mixed_posteriors", "mixed_posteriors.simple")
  .bt_improper_mark_prior_density(samples, parameter, prior)
}

.as_mixed_posteriors.simple         <- function(model_samples, prior, parameter, component_member = FALSE){

  # check input
  check_char(parameter, "parameter", check_length = FALSE)

  # gather information about the prior distribution
  prior_info <- list(
    "interaction"       = .is_prior_interaction(prior),
    "interaction_terms" = attr(prior, "interaction_terms")
  )

  # prepare output objects
  samples <- model_samples[, parameter]

  # format the output
  samples <- unname(samples)
  attr(samples, "parameter")  <- parameter
  attr(samples, "prior_list") <- prior
  attr(samples, "interaction")       <- if(length(prior_info) == 0) FALSE else prior_info[["interaction"]]
  attr(samples, "interaction_terms") <- prior_info[["interaction_terms"]]
  samples <- .posterior_support_set_from_prior_list(samples, prior)
  samples <- .posterior_atoms_set(
    samples,
    if(!component_member && .posterior_atoms_is_bernoulli(prior)){
      # a Bernoulli parameter takes only its declared states: atoms with the
      # draw frequencies as masses
      .posterior_atoms_bernoulli_from_draws(
        prior, samples, column_names = parameter,
        source = "posterior_draws"
      )
    }else{
      .posterior_atoms_from_priors(
        prior,
        1,
        n_columns = 1L,
        column_names = parameter,
        source = "single_model_structure"
      )
    }
  )
  class(samples) <- c("mixed_posteriors", "mixed_posteriors.simple")

  return(samples)
}
.as_mixed_posteriors.vector         <- function(model_samples, prior, parameter,
                                                column_names = NULL){

  # check input
  check_char(parameter, "parameter", check_length = FALSE)

  # gather information about the prior distribution
  K <- prior$parameters[["K"]]
  if(length(K) != 1)
    stop("all vector prior must be of the same length")

  # prepare output objects
  if(K == 1){
    samples <- model_samples[, parameter, drop = FALSE]
  }else{
    samples <- model_samples[, paste0(parameter,"[",1:K,"]"), drop = FALSE]
  }

  rownames(samples) <- NULL
  colnames(samples) <- if(is.null(column_names)){
    paste0(parameter,"[",1:K,"]")
  }else{
    column_names
  }
  attr(samples, "parameter")  <- parameter
  attr(samples, "prior_list") <- prior
  samples <- .posterior_support_set_columns_from_prior_list(samples, prior)
  samples <- .posterior_atoms_set(
    samples,
    .posterior_atoms_from_priors(
      prior,
      1,
      n_columns = K,
      column_names = colnames(samples),
      source = "single_model_structure"
    )
  )
  class(samples) <- c("mixed_posteriors", "mixed_posteriors.vector")

  return(samples)
}
.as_mixed_posteriors.factor         <- function(model_samples, prior, parameter, component_member = FALSE){

  # check input
  check_char(parameter, "parameter", check_length = FALSE)
  prior <- .complete_factor_metadata(prior, parameter)

  # gather information about the prior distribution
  prior_info <- list(
    "levels"            = .get_prior_factor_levels(prior),
    "level_names"       = .get_prior_factor_level_names(prior),
    "interaction"       = .is_prior_interaction(prior),
    "interaction_terms" = attr(prior, "interaction_terms"),
    "term_components"   = attr(prior, "term_components"),
    "factor_terms"      = attr(prior, "factor_terms"),
    "factor_contrasts"  = attr(prior, "factor_contrasts"),
    "factor_design"     = attr(prior, "factor_design"),
    "factor_cell_names" = attr(prior, "factor_cell_names"),
    "treatment"         = is.prior.treatment(prior),
    "independent"       = is.prior.independent(prior),
    "orthonormal"       = is.prior.orthonormal(prior),
    "meandif"           = is.prior.meandif(prior),
    "ordered"           = is.prior.ordered(prior)
  )


  if(prior_info[["ordered"]]){

    coefficient_names <- .JAGS_prior_factor_names(parameter, prior)
    samples <- model_samples[, coefficient_names, drop = FALSE]
    ordered_total_component <- NULL
    if(is.prior.mixture(prior$total)){
      indicator_name <- paste0(
        .prior_ordered_total_name(parameter),
        "_indicator"
      )
      if(!indicator_name %in% colnames(model_samples)){
        .bt_stop_refit_required(
          "The fitted samples for ordered factor '", parameter,
          "' do not contain the required total-prior indicator '",
          indicator_name, "'. Refit the model with this package version."
        )
      }
      ordered_total_component <- .bt_component_from_indicator(
        prior$total,
        model_samples[, indicator_name]
      )
    }

    rownames(samples) <- NULL
    # The first ordered coordinate is a level cell; later ones are increments,
    # contrast coefficients `{j}`, never bracketed positions.
    colnames(samples) <- .bt_label_prior_column_names(parameter, prior)
    attr(samples, "parameter")  <- parameter
    attr(samples, "prior_list") <- prior
    if(!is.null(ordered_total_component)){
      samples <- .bt_meta_set(samples, "ordered_total_component", ordered_total_component)
    }
    class(samples) <- c("mixed_posteriors", "mixed_posteriors.factor", "mixed_posteriors.vector")

  }else if(prior_info[["treatment"]] || prior_info[["independent"]]){

    columns <- .JAGS_prior_factor_names(parameter, prior)
    samples <- model_samples[, columns, drop = FALSE]
    attr(samples, "mcpar") <- NULL

    rownames(samples) <- NULL
    # Level cells from the term's design (a full-rank interaction such as
    # `~ g + g:x` includes the first level); cumulative increments of an
    # interaction with an ordered factor are contrast coefficients `{j}`.
    colnames(samples) <- .bt_label_prior_column_names(parameter, prior)
    attr(samples, "parameter")  <- parameter
    attr(samples, "prior_list") <- prior
    class(samples) <- c("mixed_posteriors", "mixed_posteriors.factor", "mixed_posteriors.vector")

  }else if(prior_info[["orthonormal"]] | prior_info[["meandif"]]){

    prior$parameters[["K"]] <- prior_info[["levels"]]
    samples <- .as_mixed_posteriors.vector(
      model_samples,
      prior,
      parameter,
      column_names = .bt_label_prior_column_names(parameter, prior)
    )
    class(samples) <- c(class(samples), "mixed_posteriors.factor")

  }

  attr(samples, "levels")            <- prior_info[["levels"]]
  attr(samples, "level_names")       <- prior_info[["level_names"]]
  attr(samples, "interaction")       <- if(length(prior_info) == 0) FALSE else prior_info[["interaction"]]
  attr(samples, "interaction_terms") <- prior_info[["interaction_terms"]]
  attr(samples, "term_components")   <- prior_info[["term_components"]]
  attr(samples, "factor_terms")      <- prior_info[["factor_terms"]]
  attr(samples, "factor_contrasts")  <- prior_info[["factor_contrasts"]]
  attr(samples, "factor_design")     <- prior_info[["factor_design"]]
  attr(samples, "factor_cell_names") <- prior_info[["factor_cell_names"]]
  attr(samples, "treatment")         <- prior_info[["treatment"]]
  attr(samples, "independent")       <- prior_info[["independent"]]
  attr(samples, "orthonormal")       <- prior_info[["orthonormal"]]
  attr(samples, "meandif")           <- prior_info[["meandif"]]
  attr(samples, "ordered")           <- prior_info[["ordered"]]
  attr(samples, "ordered_metadata")  <- attr(prior, "ordered_metadata")

  if(isTRUE(prior_info[["treatment"]]) || isTRUE(prior_info[["independent"]])){
    factor_support <- .posterior_support_from_prior_list(prior)
    if(!is.null(factor_support) && !is.null(colnames(samples))){
      samples <- .bt_meta_set(samples, "support", stats::setNames(
        rep(list(factor_support), ncol(samples)),
        colnames(samples)
      ))
    }
  }

  ordered_atoms <- .posterior_atoms_from_ordered_total(
    prior,
    n_columns = ncol(samples),
    column_names = colnames(samples),
    component = if(prior_info[["ordered"]]){
      .bt_meta_get(samples, "ordered_total_component")
    }else{
      NULL
    },
    source = "ordered_total_posterior_indicator"
  )
  samples <- .posterior_atoms_set(
    samples,
    if(!component_member && .posterior_atoms_is_bernoulli(prior)){
      .posterior_atoms_bernoulli_from_draws(prior, samples, colnames(samples))
    }else if(is.null(ordered_atoms)){
      .posterior_atoms_from_priors(
        prior,
        1,
        n_columns = ncol(samples),
        column_names = colnames(samples),
        source = "single_model_structure"
      )
    }else{
      ordered_atoms
    }
  )

  return(samples)
}
.as_mixed_posteriors.weightfunction <- function(model_samples, prior, parameter){

  # check input
  check_char(parameter, "parameter", check_length = FALSE)


  # obtain mapping for the weight coefficients
  omega_info    <- .weightfunction_mapping_info(list(prior))
  omega_names   <- omega_info$names
  omega_par     <- omega_info$pars

  # prepare output objects
  samples <- model_samples[, omega_par, drop = FALSE]

  rownames(samples) <- NULL
  colnames(samples) <- omega_names
  samples <- .bt_meta_set(samples, "quantities", .bt_verbatim_quantities(
    omega_names,
    omega_par
  ))
  attr(samples, "parameter")  <- parameter
  attr(samples, "prior_list") <- prior
  samples <- .weightfunction_set_omega_context(samples, omega_info)
  samples <- .posterior_support_set_weightfunction_columns(samples, prior, omega_info)
  samples <- .posterior_atoms_set(
    samples,
    .posterior_atoms_from_priors(
      prior,
      1,
      n_columns = ncol(samples),
      column_names = colnames(samples),
      source = "single_model_structure",
      null_location = 1,
      point_locations = .model_probability_weightfunction_points(list(prior),
        omega_info$mapping, ncol(samples))
    )
  )
  samples <- .posterior_weightfunction_declarations(samples, prior, 1, "single_model_structure")
  class(samples) <- c("mixed_posteriors", "mixed_posteriors.weightfunction")

  return(samples)
}
.as_mixed_posteriors.phacking      <- function(model_samples, prior, parameter){

  # check input
  check_char(parameter, "parameter", check_length = FALSE)

  par_names <- intersect(.phacking_report_parameter(prior), colnames(model_samples))
  samples   <- model_samples[, par_names, drop = FALSE]

  rownames(samples) <- NULL
  samples <- .bt_meta_set(samples, "quantities", .bt_verbatim_quantities(
    par_names,
    par_names
  ))
  attr(samples, "parameter")  <- parameter
  attr(samples, "prior_list") <- prior
  class(samples) <- c("mixed_posteriors", "mixed_posteriors.phacking")

  return(samples)
}
.as_mixed_posteriors.bias          <- function(model_samples, prior, parameter, conditional){

  # check input
  check_char(parameter, "parameter", check_length = FALSE)

  branch_info   <- .selection_prior_branch_info(prior)
  has_selection <- vapply(branch_info, function(x) !is.null(x$selection), logical(1))
  has_phacking  <- vapply(branch_info, function(x) !is.null(x$phacking),  logical(1))

  out_names <- NULL
  par_names <- NULL

  if(any(has_selection)){
    selection_priors <- lapply(branch_info[has_selection], function(x) x$selection)
    omega_info       <- .weightfunction_mapping_info(selection_priors, one_sided = TRUE)
    omega_names      <- omega_info$names
    omega_par        <- omega_info$pars
  }
  if(any(has_phacking)){
    phacking_priors <- lapply(branch_info[has_phacking], function(x) x$phacking)
    phacking_par    <- .selection_phacking_report_parameters(phacking_priors)
    phacking_names  <- phacking_par
  }

  if(length(conditional) > 0 && any(c("omega", "phacking", "alpha", "pi_null") %in% conditional)){
    if("omega" %in% conditional && any(has_selection)){
      out_names <- c(out_names, omega_names)
      par_names <- c(par_names, omega_par)
    }
    if("phacking" %in% conditional && any(has_phacking)){
      out_names <- c(out_names, phacking_names)
      par_names <- c(par_names, phacking_par)
    }
    if("alpha" %in% conditional && any(has_phacking)){
      out_names <- c(out_names, "alpha")
      par_names <- c(par_names, "alpha")
    }
    if("pi_null" %in% conditional && any(has_phacking)){
      out_names <- c(out_names, "pi_null")
      par_names <- c(par_names, "pi_null")
    }
  }else{
    if(any(has_selection)){
      out_names <- c(out_names, omega_names)
      par_names <- c(par_names, omega_par)
    }
    if(any(has_phacking)){
      out_names <- c(out_names, phacking_names)
      par_names <- c(par_names, phacking_par)
    }
  }

  if(is.null(par_names)){
    par_names <- character()
    out_names <- character()
  }
  keep_unique <- !duplicated(par_names)
  par_names <- par_names[keep_unique]
  out_names <- out_names[keep_unique]
  keep_par <- par_names %in% colnames(model_samples)
  par_names <- par_names[keep_par]
  out_names <- out_names[keep_par]
  samples   <- model_samples[, par_names, drop = FALSE]

  rownames(samples) <- NULL
  colnames(samples) <- out_names
  samples <- .bt_meta_set(samples, "quantities", .bt_verbatim_quantities(
    out_names,
    par_names
  ))
  attr(samples, "parameter")  <- parameter
  attr(samples, "prior_list") <- prior
  if(any(has_selection)){
    samples <- .weightfunction_set_omega_context(samples, omega_info)
    samples <- .posterior_weightfunction_declarations(samples, prior, 1, "single_model_structure")
  }
  class(samples) <- c("mixed_posteriors", "mixed_posteriors.bias")

  return(samples)
}
.as_mixed_posteriors.spike_and_slab <- function(model_samples, prior, parameter){

  # check input
  check_char(parameter, "parameter", check_length = FALSE)

  prior_variable <- .get_spike_and_slab_variable(prior)
  # the variable part is named after the formula parameter of the prior
  if(is.null(attr(prior_variable, "parameter", exact = TRUE))){
    attr(prior_variable, "parameter") <- attr(prior, "parameter", exact = TRUE)
  }

  # prepare output objects
  if(is.prior.factor(prior_variable)){

    samples <- .as_mixed_posteriors.factor(model_samples, prior_variable, parameter, component_member = TRUE)

  }else if(is.prior.vector(prior_variable)){

    samples <- .as_mixed_posteriors.vector(model_samples, prior_variable, parameter)

  }else if(is.prior.simple(prior_variable)){

    samples <- .as_mixed_posteriors.simple(model_samples, prior_variable, parameter, component_member = TRUE)

  }
  samples <- .bt_draws_set_component(
    samples,
    .bt_component_from_indicator(prior, model_samples[, paste0(parameter, "_indicator")]),
    "spike_and_slab"
  )

  class(samples) <- c("mixed_posteriors.spike_and_slab", class(samples))
  attr(samples, "prior_list") <- prior
  if(!is.null(dim(samples))){
    samples <- .posterior_support_set_columns_from_prior_list(samples, prior)
  }else{
    samples <- .posterior_support_set_from_prior_list(samples, prior)
  }
  samples <- .posterior_atoms_set(
    samples,
    .posterior_atoms_from_components(
      prior        = prior,
      component    = .bt_meta_get(samples, "component"),
      n_columns    = if(is.null(dim(samples))) 1L else ncol(samples),
      column_names = if(is.null(dim(samples))) parameter else colnames(samples),
      draws        = samples
    )
  )

  return(samples)
}
.as_mixed_posteriors.mixture        <- function(model_samples, prior, parameter, conditional,
                                                conditional_rule = "AND"){

  # check input
  check_char(parameter, "parameter", check_length = FALSE)


  # prepare output objects
  if(inherits(prior, "prior.bias_mixture")){

    is_PET            <- sapply(prior, is.prior.PET)
    is_PEESE          <- sapply(prior, is.prior.PEESE)
    branch_info       <- .selection_prior_branch_info(prior)
    has_selection     <- vapply(branch_info, function(x) !is.null(x$selection), logical(1))
    has_phacking      <- vapply(branch_info, function(x) !is.null(x$phacking), logical(1))

    # prepare weightfunction parameter names
    if(any(has_selection)){
      selection_priors <- lapply(branch_info[has_selection], function(x) x$selection)
      omega_info    <- .weightfunction_mapping_info(selection_priors, one_sided = TRUE)
      omega_names   <- omega_info$names
      omega_par     <- omega_info$pars
    }
    if(any(has_phacking)){
      phacking_priors <- lapply(branch_info[has_phacking], function(x) x$phacking)
      phacking_par    <- .selection_phacking_report_parameters(phacking_priors)
      phacking_names  <- phacking_par
    }

    # deal with conditional parameters
    if(length(conditional) > 0 && any(c("PET", "PEESE", "PETPEESE", "omega", "phacking", "alpha", "pi_null") %in% conditional)){

      out_names <- NULL
      par_names <- NULL

      if("omega" %in% conditional && any(has_selection)){
        out_names <- c(out_names, omega_names)
        par_names <- c(par_names, omega_par)
      }
      if("phacking" %in% conditional && any(has_phacking)){
        out_names <- c(out_names, phacking_names)
        par_names <- c(par_names, phacking_par)
      }
      if("alpha" %in% conditional && any(has_phacking)){
        out_names <- c(out_names, "alpha")
        par_names <- c(par_names, "alpha")
      }
      if("pi_null" %in% conditional && any(has_phacking)){
        out_names <- c(out_names, "pi_null")
        par_names <- c(par_names, "pi_null")
      }
      if("PETPEESE" %in% conditional){
        # subset in case only PET/PEESE is supplied
        out_names <- c(out_names, colnames(model_samples)[colnames(model_samples) %in% c("PET", "PEESE")])
        par_names <- c(par_names, colnames(model_samples)[colnames(model_samples) %in% c("PET", "PEESE")])
      }
      if("PET" %in% conditional && any(is_PET)){
        out_names <- c(out_names, "PET")
        par_names <- c(par_names, "PET")
      }
      if("PEESE" %in% conditional && any(is_PEESE)){
        out_names <- c(out_names, "PEESE")
        par_names <- c(par_names, "PEESE")
      }

      if(identical(conditional_rule, "OR") && length(conditional) > 1L){
        # an OR event also contains draws of branches outside the labels:
        # keep the columns of every branch present in the conditioned draws
        present <- unique(as.integer(model_samples[, paste0(parameter, "_indicator")]))
        present <- seq_along(prior) %in% present
        if(any(present & has_selection)){
          out_names <- c(out_names, omega_names)
          par_names <- c(par_names, omega_par)
        }
        if(any(present & has_phacking)){
          out_names <- c(out_names, phacking_names)
          par_names <- c(par_names, phacking_par)
        }
        if(any(present & is_PET)){
          out_names <- c(out_names, "PET")
          par_names <- c(par_names, "PET")
        }
        if(any(present & is_PEESE)){
          out_names <- c(out_names, "PEESE")
          par_names <- c(par_names, "PEESE")
        }
      }

    }else{

      out_names <- NULL
      par_names <- NULL

      if(any(has_selection)){
        out_names <- c(out_names, omega_names)
        par_names <- c(par_names, omega_par)
      }
      if(any(has_phacking)){
        out_names <- c(out_names, phacking_names)
        par_names <- c(par_names, phacking_par)
      }
      if(any(is_PET)){
        out_names <- c(out_names, "PET")
        par_names <- c(par_names, "PET")
      }
      if(any(is_PEESE)){
        out_names <- c(out_names, "PEESE")
        par_names <- c(par_names, "PEESE")
      }
    }

    # select samples
    if(is.null(par_names)){
      par_names <- character()
      out_names <- character()
    }
    keep_unique <- !duplicated(par_names)
    par_names <- par_names[keep_unique]
    out_names <- out_names[keep_unique]
    keep_par <- par_names %in% colnames(model_samples)
    par_names <- par_names[keep_par]
    out_names <- out_names[keep_par]
    samples   <- model_samples[, par_names,drop=FALSE]
    indicator <- model_samples[,paste0(parameter, "_indicator")]

    rownames(samples) <- NULL
    colnames(samples) <- out_names
    samples <- .bt_meta_set(samples, "quantities", .bt_verbatim_quantities(
      out_names,
      par_names
    ))
    samples <- .bt_draws_set_component(
      samples,
      .bt_component_from_indicator(prior, indicator),
      "mixture"
    )
    attr(samples, "parameter")  <- parameter
    attr(samples, "prior_list") <- prior
    if(any(has_selection)){
      samples <- .weightfunction_set_omega_context(samples, omega_info)
    }
    class(samples) <- c("mixed_posteriors", "mixed_posteriors.bias")

  }else{

    if(inherits(prior, "prior.simple_mixture")){
      samples <- .as_mixed_posteriors.simple(model_samples, prior, parameter)
    }else if(inherits(prior, "prior.factor_mixture")){
      samples <- .as_mixed_posteriors.factor(model_samples, prior, parameter)
    }
    samples <- .bt_draws_set_component(
      samples,
      .bt_component_from_indicator(prior, model_samples[, paste0(parameter, "_indicator")]),
      "mixture"
    )

  }

  class(samples) <- c("mixed_posteriors.mixture", class(samples))
  attr(samples, "prior_list") <- prior
  samples <- .posterior_atoms_set(
    samples,
    .posterior_atoms_from_components(
      prior        = prior,
      component    = .bt_meta_get(samples, "component"),
      n_columns    = if(is.null(dim(samples))) 1L else ncol(samples),
      column_names = if(is.null(dim(samples))) parameter else colnames(samples),
      point_locations = if(inherits(prior, "prior.bias_mixture")){
        .as_mixed_posteriors_bias_points(prior, colnames(samples), if(any(has_selection)) omega_info)
      },
      draws        = samples
    )
  )

  if(inherits(prior, "prior.bias_mixture")){
    if(any(has_selection)){
      atoms <- .posterior_atoms_get(samples, allow_partial = TRUE)
      samples <- .posterior_weightfunction_declarations(samples, prior,
        atoms$component_probabilities, atoms$source)
    }
    atoms <- .posterior_atoms_get(samples, allow_partial = TRUE)
    samples <- .posterior_bias_declarations(samples, prior,
      atoms$component_probabilities, atoms$source)
  }

  return(samples)
}

# The joint point of each branch of a bias mixture over the columns of its
# draws (NULL where a branch samples a column): the none branch is the null
# weight function (every omega at 1) without PET and PEESE (both 0), and a
# fixed weight function is its fixed omegas with PET = PEESE = 0. Branches
# sampling any column (PET, PEESE, a continuous weight function, p-hacking)
# have no joint point. Draws with columns other than omega, PET and PEESE (the
# p-hacking parameters) declare no joint points: the value of those columns
# in a point branch is not declared by the prior.
.as_mixed_posteriors_bias_points <- function(prior, columns, omega_info = NULL){

  omega_names <- if(is.null(omega_info)) character() else omega_info$names
  known <- c(omega_names, "PET", "PEESE")
  if(length(columns) == 0L || !all(columns %in% known)) return(NULL)

  branch_info   <- .selection_prior_branch_info(prior)
  has_selection <- vapply(branch_info, function(x) !is.null(x$selection), logical(1))
  has_phacking  <- vapply(branch_info, function(x) !is.null(x$phacking), logical(1))
  selection_position <- cumsum(has_selection)
  lapply(seq_along(prior), function(k){
    branch <- prior[[k]]
    omega <- if(is.prior.none(branch)){
      rep(1, length(omega_names))
    }else if(has_selection[[k]] && !has_phacking[[k]] && !is.prior.PET(branch) && !is.prior.PEESE(branch)){
      .model_probability_weightfunction_points(list(branch_info[[k]]$selection),
        omega_info$mapping[selection_position[[k]]], length(omega_names))[[1L]]
    }
    if(is.null(omega)) return(NULL)
    values <- stats::setNames(c(omega, 0, 0), known)
    unname(values[columns])
  })
}
