#' Plot-ready samples of one selected catalog quantity
#'
#' Prepare a scalar quantity selected by [parameter_catalog_resolve()] for
#' [plot_posterior()]. The list key is the canonical name. The selected
#' posterior carries its prior law, support, structural atoms and defined-draw
#' counts when available. R2 shares are conditional on the term being open
#' (their share of the realized total under either `gate_action`).
#'
#' @param fit Fit produced by [JAGS_fit()].
#' @param selection A selection of one BayesTools quantity.
#' @param conditional Whether to condition on its declared inclusion event.
#' @param transform_scaled Whether to request the original predictor scale.
#'   A pure rescaling of an R2 term transforms the draws, their weights on
#'   the fitted coordinates, and their prior together. For residual-SD
#'   units, select the declared coefficient and set `apply_modifiers = FALSE`.
#'   When an original-scale R2 coefficient mixes dependent fitted terms with
#'   no supported prior law, the method raises `BayesTools_R2_density_unavailable`.
#'   An ordinary scalar fixed coefficient is transformed using the formula
#'   posterior interface. An affected fixed factor cell without a scalar
#'   display route raises `BayesTools_parameter_plot_scale_unavailable`.
#'   Use `FALSE` for the fitted scale. Budget shares, totals and rates are unitless.
#' @param apply_modifiers Whether to request the quantity with the formula
#'   modifiers of its prior (`multiply_by`) applied. Either `TRUE` or a
#'   selection of an applied quantity requests a plot in those units.
#'   The samples include the prior curve when its law is available.
#' @return A named `as_mixed_posteriors` list with one scalar posterior.
#' @seealso [parameter_mixed_posterior()], [parameter_relationships()]
#' @export
parameter_plot_samples <- function(fit, selection, conditional = FALSE, transform_scaled = TRUE,
                                   apply_modifiers = TRUE){

  if(!inherits(fit, "BayesTools_fit")){
    stop("'fit' must be a 'BayesTools_fit' object.", call. = FALSE)
  }
  apply_modifiers <- .bt_apply_modifiers_resolve(apply_modifiers, "parameter_plot_samples()", fit)
  view <- .bt_applied_selection(fit, selection, transform_scaled, apply_modifiers)
  selection <- view$selection
  values <- parameter_mixed_posterior(fit, selection, conditional = conditional,
                                      transform_scaled = transform_scaled,
                                      apply_modifiers = FALSE)
  q <- selection$quantities
  key <- q$extraction_key[[1L]]
  name <- q$canonical_name
  if(identical(selection$modifiers, "applied")){
    out <- stats::setNames(list(values), name)
    attr(out, "prior_list") <- stats::setNames(list(prior_none()), name)
    class(out) <- c("as_mixed_posteriors", "mixed_posteriors", "list")
    return(.bt_apply_modifiers_mark_source(.bt_meta_set(out, "apply_modifiers", TRUE), fit))
  }
  factor <- 1
  if(transform_scaled && identical(q$owner_type, "r2_budget")){
    if(identical(q$quantity, "coefficient")){
      factor <- .bt_R2_original_scale_factor(fit, q$formula_parameter, key$dependencies)
      if(is.null(factor)){
        .bt_R2_unavailable(paste0("The original-scale coefficient '", name,
          "' combines several fitted coefficients of an R-squared budget; its prior law is unavailable."),
          class = "BayesTools_R2_density_unavailable")
      }
    }
  }else if(transform_scaled && identical(q$role, "fixed_coefficient") &&
           length(attr(fit, "formula_scale", exact = TRUE)[[q$formula_parameter]]) &&
           length(key$dependencies)){
    prior_list <- attr(fit, "prior_list", exact = TRUE)
    owner <- if(identical(key$type, "coordinate") && length(key$dependencies) == 1L) key$dependencies
    if(length(owner) && owner %in% names(prior_list) && !is.prior.factor(prior_list[[owner]]) &&
       !is.prior.vector(prior_list[[owner]])){
      return(.bt_apply_modifiers_mark_source(as_mixed_posteriors(fit, parameters = owner,
        conditional = if(conditional) owner, transform_scaled = TRUE, apply_modifiers = FALSE), fit))
    }
    if(!identical(.bt_R2_original_scale_factor(fit, q$formula_parameter, key$dependencies), 1)){
      stop(errorCondition(paste0("The original-scale plot of '", name,
        "' is unavailable for this fixed coefficient selection. Use 'transform_scaled = FALSE'."),
        class = "BayesTools_parameter_plot_scale_unavailable", call = NULL))
    }
  }
  out <- stats::setNames(list(values), name)
  if(factor != 1){
    out[[1L]] <- .bt_R2_original_scale_mixed_posterior(values, factor)
    prior_densities <- stats::setNames(list(.bt_meta_get(out[[1L]], "prior_density")), name)
    out <- .bt_meta_assign(out, list(transform_scaled = TRUE, prior_densities = prior_densities))
  }
  attr(out, "prior_list") <- stats::setNames(list(prior_none()), name)
  class(out) <- c("as_mixed_posteriors", "mixed_posteriors", "list")
  if(view$applied){
    out[[1L]] <- .bt_meta_set(out[[1L]], "apply_modifiers", TRUE)
    return(.bt_apply_modifiers_mark_source(.bt_meta_set(out, "apply_modifiers", TRUE), fit))
  }
  .bt_apply_modifiers_mark_source(.bt_apply_modifiers_mark_declared(out), fit)
}
