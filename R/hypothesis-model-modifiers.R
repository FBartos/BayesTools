# Which common scalar relates the applied target to the declared one?
# Inspect the contributors of every selected original-scale row. In
# particular a lower-order coefficient can receive another term's shift.
.hypothesis_applied_scale <- function(fit, selected, original){

  entry <- selected[["entry"]]
  q <- parameter_catalog(fit, transform_scaled = original, apply_modifiers = TRUE)$quantities
  ids <- c(entry[["quantity_id"]], unlist(entry[["member_quantity_ids"]], use.names = FALSE))
  rows <- q[q$quantity_id %in% ids, , drop = FALSE]
  refuse <- function() .bt_apply_modifiers_unsupported("hypothesis_BF()",
    paste0("the applied target '", selected[["parameter"]], "' needs its joint multiplier law"))
  if(!nrow(rows)) refuse()
  factors <- list()
  for(i in seq_len(nrow(rows))){
    row <- rows[i, , drop = FALSE]
    key <- row$extraction_key[[1L]]
    m <- key$modifier
    if(is.null(m) || isTRUE(m$declared_law)){
      if(!identical(row$status, "structural") || !isTRUE(row$fixed_value == 0)){
        factors[[length(factors) + 1L]] <- list(scale = 1)
      }
      next
    }
    .bt_apply_modifiers_gated_check(row)
    .bt_apply_modifiers_undefined_check(row)
    if(any(vapply(m$declarations, function(d){
      identical(d$type, "state") && .bt_formula_multiplier_is_expression(d$name)
    }, logical(1)))) refuse()
    if(length(m$declarations) > 1L && identical(.bt_applied_multiplier_kind(m), "joint")){
      return(list(joint = TRUE))
    }
    if(identical(m$route, "basis") && identical(row$role, "fixed_coefficient")){
      # The intercept is already expressed in response units. The same
      # holds for an unmodified target receiving a centering shift.
      declaration <- .bt_apply_modifiers_fixed_declarations(attr(fit, "formula_design")[[row$formula_parameter]])
      target <- declaration[[key$dependencies[[1L]]]]
      if(is.null(target)){
        factors[[length(factors) + 1L]] <- list(scale = 1)
        next
      }
      if(identical(target$type, "constant")){
        factors[[length(factors) + 1L]] <- list(scale = target$value)
        next
      }
    }
    if(length(m$declarations) != 1L) return(list(joint = TRUE))
    d <- m$declarations[[1L]]
    k <- .bt_formula_multiplier_constant(d, .bt_apply_modifiers_constants(fit, row$formula_parameter))
    if(!is.null(k)){
      scale <- if(isTRUE(m$sign)) sign(k) else if(isTRUE(m$sd)) abs(k)^m$power else k
      if(!is.finite(scale) || scale == 0) refuse()
      factors[[length(factors) + 1L]] <- list(scale = scale)
    }else{
      prior <- attr(fit, "prior_list", exact = TRUE)[[d$name]]
      jeffreys_scale <- is.prior.improper(prior) && identical(prior$type, "scale")
      if((!jeffreys_scale && !.bt_apply_modifiers_nonzero(d, m$laws)) || isTRUE(m$sign)) refuse()
      positive <- jeffreys_scale || isTRUE(m$sd) || .bt_apply_modifiers_positive(d, fit, m$laws)
      factors[[length(factors) + 1L]] <- list(name = d$name, positive = positive, power = m$power)
    }
  }
  if(!length(factors)) return(list(scale = 1))
  factors <- unique(factors)
  if(length(factors) != 1L) return(list(joint = TRUE))
  factors[[1L]]
}

.hypothesis_applied_statement <- function(plan, fit){

  multiplier <- .hypothesis_applied_scale(fit, plan$selected, plan$transform_scaled)
  k <- multiplier$scale
  if(isTRUE(k == 1)) return(plan)
  refuse <- function() .bt_apply_modifiers_unsupported("hypothesis_BF()",
    paste0("the statement depends on the multiplier of '", plan$parameter, "'"))
  homogeneous <- function(expr){
    if(!is.call(expr)) return(FALSE)
    op <- .hypothesis_call_name(expr)
    if(op %in% c("(", "!")) return(homogeneous(expr[[2L]]))
    if(op %in% c("&", "|", "&&", "||")) return(homogeneous(expr[[2L]]) && homogeneous(expr[[3L]]))
    comparison <- .hypothesis_affine_comparison(expr, .hypothesis_expression_symbols(expr))
    !is.null(comparison) && isTRUE(comparison$form$constant == 0)
  }
  # For a constant multiplier rewrite the whole comparison, including the
  # order reversal for a negative scale. Preserve the submitted labels.
  rescale <- function(expr){
    if(is.name(expr)) return(call("*", k, expr))
    if(!is.call(expr)) return(expr)
    as.call(c(list(expr[[1L]]), lapply(as.list(expr)[-1L], rescale)))
  }
  dependent <- isTRUE(multiplier$joint)
  nested <- FALSE
  convert <- function(side){
    if(identical(side$type, "unconstrained")) return(side)
    expr <- .bt_hypothesis_node_language(side$expression)
    if(identical(side$type, "region")){
      if(is.null(k)){
        if(!isTRUE(multiplier$positive) || !homogeneous(expr)) dependent <<- TRUE
      }else{
        side$expression <- .bt_hypothesis_ast_node(rescale(expr))
      }
    }else{
      form <- .hypothesis_affine_read(expr, .hypothesis_expression_symbols(expr))
      if(is.null(form)) refuse()
      shift <- form$constant / form$divisor
      if(is.null(k)){
        if(side$value != shift) dependent <<- TRUE else nested <<- TRUE
      }else{
        side$value <- shift + (side$value - shift) / k
        if(!is.finite(side$value)) refuse()
      }
    }
    .bt_hypothesis_refresh_side(side)
  }
  statement <- plan$hypothesis$statements[[1L]]
  statement$left <- convert(statement$left)
  statement$right <- if(statement$explicit) convert(statement$right) else .bt_hypothesis_complement_side(statement$left)
  if(dependent){
    if(nested && !isTRUE(multiplier$joint)){
      # For x = 0 vs x > c, the point still tests the nested model.
      # Only the region needs the posterior and prior of the product.
      if(!plan$region) refuse()
      plan$nested_modifier <- TRUE
      plan$applied_region <- TRUE
      return(plan)
    }
    plan$applied_law <- TRUE
    return(plan)
  }
  statement$source <- .bt_hypothesis_render_statement(statement)
  plan$hypothesis$statements[[1L]] <- statement
  plan$refs <- hypothesis_parse_point_reference(plan$hypothesis, allow_compound = TRUE)
  plan$modifier_scale <- k
  plan$nested_modifier <- is.null(k) && nrow(plan$refs) > 0L
  plan
}

# Collapse a comparison of levels to a single fitted projection before
# evaluating its multiplier. The levels of a factor share the same gate,
# scale and coding coordinates. Drawing their marginal priors separately
# would change the distribution of a contrast.
.hypothesis_applied_projection <- function(plan, fit, metadata){

  parameter <- plan$parameter
  levels <- .hypothesis_model_plan_term_levels(metadata, plan$selected$entry)
  ast <- .hypothesis_model_catalog_levels(plan$hypothesis, parameter, levels$level)
  forms <- .hypothesis_model_R2_statement_forms(ast$statements[[1L]], parameter)
  unavailable <- function() .bt_apply_modifiers_unsupported("hypothesis_BF()",
    paste0("the applied statement on '", parameter, "' requires a joint law of its levels"))
  if(!length(forms) || any(!lengths(lapply(forms, `[[`, "coefficients")))) unavailable()
  if(!.hypothesis_model_R2_one_combination(forms)){
    if(plan$point) unavailable()
    forms <- lapply(forms, .hypothesis_model_R2_canonical_form)
    if(any(vapply(forms, is.null, logical(1))) || !.hypothesis_model_R2_one_combination(forms)) unavailable()
  }
  coefficients <- forms[[1L]]$coefficients
  index <- match(names(coefficients), levels$level)
  if(anyNA(index)){
    .hypothesis_model_stop(.hypothesis_model_unknown_level_refusal(names(coefficients)[is.na(index)][[1L]], plan$label))
  }
  catalog <- parameter_catalog(fit, transform_scaled = plan$transform_scaled, apply_modifiers = FALSE)
  q <- catalog$quantities
  rows <- q[match(levels$quantity_id[index], q$quantity_id), , drop = FALSE]
  weights <- lapply(rows$extraction_key, function(key){
    stats::setNames(as.numeric(key$weights), key$dependencies)
  })
  weights <- .hypothesis_linear_target_combine_weights(stats::setNames(weights, names(coefficients)), coefficients)
  weights <- weights[weights != 0]
  if(!length(weights)) .hypothesis_model_stop(.hypothesis_model_plan_fixed_refusal(plan$label))
  row <- rows[1L, , drop = FALSE]
  row$extraction_key <- I(list(list(type = "factor_level", dependencies = names(weights), weights = unname(weights))))
  row$quantity_id <- paste0("BayesToolsHypothesis::applied_", rlang::hash(weights))
  row$canonical_name <- parameter
  row$status <- "derived"
  row$fixed_value <- NA_real_
  row$support <- I(list(NULL))
  row <- .bt_parameter_applied_quantities(fit, row, if(plan$transform_scaled) "original" else "fitted")
  list(row = row, hypothesis = .hypothesis_model_R2_rewrite(ast, forms, function(form) paste0("`", parameter, "`")))
}

.hypothesis_model_plan_applied <- function(plan, provider, metadata, cache){

  fit <- provider$fit
  entry <- plan$selected$entry
  plan$kind <- plan$route <- "scalar"
  plan$group <- paste("applied", plan$parameter, sep = "\r")
  catalog <- parameter_catalog(fit, transform_scaled = plan$transform_scaled, apply_modifiers = TRUE)
  if(entry$role %in% c("formula_coefficient_group", "R2_factor_levels")){
    projection <- .hypothesis_applied_projection(plan, fit, metadata)
    row <- projection$row
    plan$hypothesis <- projection$hypothesis
    plan$refs <- hypothesis_parse_point_reference(plan$hypothesis, allow_compound = TRUE)
  }else{
    row <- catalog$quantities[match(entry$quantity_id, catalog$quantities$quantity_id), , drop = FALSE]
    key <- row$extraction_key[[1L]]
    if(plan$point && !isTRUE(plan$applied_region) &&
       isTRUE(key$evaluator %in% c("sd_variance", "allocation_var"))){
      return(.hypothesis_model_plan_applied_variance(plan, provider, catalog))
    }
    plan$refusal <- .hypothesis_model_plan_direct_refusal(plan)
    if(!is.null(plan$refusal)) return(plan)
  }
  if(.hypothesis_model_plan_quantity_fixed(row$status, row$fixed_value)){
    plan$refusal <- .hypothesis_model_plan_fixed_refusal(plan$label)
    return(plan)
  }
  selection <- .bt_parameter_selection_new(catalog, row)
  source <- if(plan$transform_scaled) fit else .bt_parameter_fitted_fit(fit)
  plan$group <- paste(plan$group, row$quantity_id, sep = "\r")
  extract <- function(conditional){
    key <- paste(plan$group, plan$transform_scaled, conditional, plan$n_samples, sep = "\r")
    .hypothesis_model_plan_cached(cache, key, function(){
      tryCatch({
        posterior <- .bt_parameter_mixed_posterior(source, selection, conditional, n_grid = plan$n_samples)
        .hypothesis_model_measure_check(posterior, "prior_density")
        posterior
      }, BayesTools_formula_measure_unavailable = identity,
         BayesTools_R2_density_unavailable = identity,
         BayesTools_no_inclusion_event = identity,
         BayesTools_no_defined_posterior_draws = identity)
    })
  }
  posterior <- extract(plan$conditional)
  if(inherits(posterior, "BayesTools_no_inclusion_event") && !identical(posterior$event_probability, 0)){
    plan$conditional <- FALSE
    posterior <- extract(FALSE)
  }
  if(inherits(posterior, "condition")){
    plan$refusal <- .hypothesis_model_refusal_from_condition(posterior)
    return(plan)
  }
  plan$draws <- list(posterior = posterior)
  plan$prior_density <- posterior_metadata(posterior, "prior_density")
  plan$support <- .hypothesis_model_plan_support_bounds(posterior)
  if(isTRUE(plan$applied_region)) return(plan)
  plan$targets <- .hypothesis_model_plan_point_targets(plan, provider, plan$prior_density,
    atoms = posterior_metadata(posterior, "atoms"), support = plan$support,
    description = paste0("applied coefficient '", plan$parameter, "'"))
  refusal <- .hypothesis_applied_kde_refusal()
  plan$method_refusals <- list(ordinate = refusal, normal = refusal)
  plan
}

# The variance/SD pair uses the same positive change of coordinates as
# for declared variances. Both the tested variance and its SD evaluation
# must come from the applied catalog, separate from cached declared draws.
.hypothesis_model_plan_applied_variance <- function(plan, provider, catalog){

  random <- provider$random
  random$mixed_posterior <- function(parameter, transform_scaled, conditional, selected){
    selection <- parameter_catalog_resolve(catalog, parameter)
    sample <- parameter_mixed_posterior(provider$fit, selection, conditional = conditional,
      transform_scaled = transform_scaled, apply_modifiers = TRUE)
    stats::setNames(list(sample), parameter)
  }
  random$support <- function(selected) c(0, Inf)
  plan <- .hypothesis_model_plan_random(plan, provider, .hypothesis_model_plan_cache(), random = random)
  plan$group <- paste("applied", plan$group, sep = "\r")
  refusal <- .hypothesis_applied_kde_refusal()
  plan$method_refusals <- list(ordinate = refusal, normal = refusal)
  plan
}

# Extracted marginals retain the applied law, but do not carry the
# declared posterior for a nested test or the paired SD of a variance.
# Plain draws and unchanged quantities have no such provenance.
.hypothesis_applied_extracted_check <- function(posterior, ast, density_method){

  if(!.hypothesis_inherits_marginal_posterior(posterior)) return(invisible(NULL))
  metadata <- function(x){
    origin <- attr(.bt_meta_get(x, "prior_density"), "parameter_prior_density", exact = TRUE)
    if(is.null(origin$multiplier_kind) && isTRUE(.bt_meta_get(x, "apply_modifiers")) &&
       length(attr(x, "modifier_label", exact = TRUE))) return(list(multiplier_kind = "unknown"))
    origin
  }
  laws <- if(is.list(posterior)) lapply(posterior, metadata) else list(metadata(posterior))
  stochastic <- vapply(laws, function(law) isTRUE(law$multiplier_kind %in% c("product", "joint", "unknown")), logical(1))
  if(!any(stochastic)) return(invisible(NULL))
  need_fit <- function(detail) hypothesis_stop(paste0("An extracted applied posterior lacks the ", detail,
    ". Use hypothesis_BF() on the fit with apply_modifiers = TRUE."), "target",
    class = "BayesTools_applied_point_requires_fit")
  for(statement in ast$statements){
    for(side in statement[c("left", "right")]){
      if(!side$type %in% c("point", "not_point")) next
      expr <- .bt_hypothesis_node_language(side$expression)
      symbols <- .hypothesis_expression_symbols(expr)
      form <- .hypothesis_affine_read(expr, symbols)
      selected <- laws
      if(is.list(posterior)){
        refs <- .hypothesis_level_references(list(statement))
        refs <- refs[refs$symbol %in% symbols, , drop = FALSE]
        if(nrow(refs)){
          levels <- .hypothesis_match_level_names(refs$level, names(posterior), refs$parameter[[1L]])
          if(!any(stochastic[levels])) next
          selected <- stats::setNames(laws[levels], refs$symbol)
        }
      }
      if(any(vapply(selected, function(law) identical(law$multiplier_kind, "unknown"), logical(1)))){
        need_fit("multiplier provenance for this point")
      }
      if(any(vapply(selected, function(law) isTRUE(law$variance), logical(1)))){
        need_fit("paired standard deviation for this variance point")
      }
      product <- vapply(selected, function(law) identical(law$multiplier_kind, "product"), logical(1))
      if(any(product)){
        if(is.null(form) || !all(product) || length(unique(lapply(selected, `[[`, "multiplier"))) != 1L){
          need_fit("joint multiplier information for this point")
        }
        # A monotone output transformation moves the image of zero. For
        # a linear combination use that image in the written point form.
        nulls <- vapply(selected, function(law){
          if(isTRUE(is.finite(law$nested_null))) law$nested_null else NA_real_
        }, numeric(1))
        if(length(nulls) > 1L && length(symbols) == 1L){
          # A whole-factor point tests each level separately.
          nested <- (form$constant + form$coefficients * nulls) / form$divisor
        }else{
          if(length(nulls) > 1L) nulls <- nulls[names(form$coefficients)]
          nested <- (form$constant + sum(form$coefficients * nulls)) / form$divisor
        }
        if(any(!is.finite(nested) | side$value == nested)) need_fit("declared coefficient for this nested point")
      }
      if(!.hypothesis_explicit_kde(density_method)) .hypothesis_model_stop(.hypothesis_applied_kde_refusal())
    }
  }
  invisible(NULL)
}

.hypothesis_explicit_kde <- function(method){
  is.character(method) && length(method) == 1L && isTRUE(toupper(method) == "KDE")
}

.hypothesis_applied_kde_refusal <- function(){
  .hypothesis_model_refusal(paste0(
    "A point on a coefficient with a stochastic formula multiplier has no conditional ordinate. ",
    "Explicitly set density_method = 'KDE' to estimate the posterior density from draws, ",
    "which can be less accurate, especially in the tails."),
    condition = c("BayesTools_hypothesis_explicit_KDE", "BayesTools_hypothesis_method",
                  "BayesTools_hypothesis_unavailable"))
}
