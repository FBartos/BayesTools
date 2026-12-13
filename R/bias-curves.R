#' Prepare publication bias curves from one fitted population
#'
#' @description Evaluate unconditional posterior bands and optional prior
#' overlays without constructing a coefficient posterior or opening a device.
#' @param fit A current fitted model.
#' @param kind Either `"pet_peese"` or `"weightfunction"`.
#' @param prior Include the corresponding model prior.
#' @param location Location coordinate for the regression.
#' @param effect_direction Sign of the regression adjustment.
#' @param xlim Standard error range for the regression grid.
#' @param transformation,transformation_arguments,transformation_settings
#'   Regression display transformation as in [plot_posterior()]. The
#'   standard error axis stays in the original units.
#' @param studies Optional data frame of `yi` and `sei` for the regression.
#' @param data_p Optional observed p-values for a weightfunction.
#' @param rescale_x Use equal bin widths when drawing a weightfunction.
#' @return A list containing `curves` for [draw_bias_plot()] and the optional
#'   `studies` with displayed effect sizes. No draws or functions are retained.
#' @md
#' @export
bt_bias_plot_data <- function(fit, kind, prior = FALSE, location = "mu",
                              effect_direction = "positive", xlim = c(0, 1),
                              transformation = NULL, transformation_arguments = NULL,
                              transformation_settings = FALSE, studies = NULL,
                              data_p = NULL, rescale_x = FALSE){

  check_char(kind, "kind", allow_values = c("weightfunction", "pet_peese"), allow_NA = FALSE)
  check_bool(prior, "prior", allow_NA = FALSE)
  check_bool(rescale_x, "rescale_x", allow_NA = FALSE)
  .bt_require_fit_contract(fit)
  priors <- attr(fit, "prior_list", exact = TRUE)
  bias <- priors[["bias"]]
  overlay <- NULL
  if(kind == "weightfunction"){
    if(!is.null(studies) || !is.null(transformation) || !is.null(transformation_arguments) ||
       !identical(transformation_settings, FALSE)){
      .bt_request_error("Weightfunction plots use p-values and untransformed weights.")
    }
    data_p <- .weightfunction_plot_data_pvalues(data_p, !is.null(data_p))
    owner <- if(is.null(bias)) priors[["omega"]] else bias
    if(is.null(owner) || !.selection_prior_has_selection(owner)){
      .bt_request_error("The model has no declared selection weights.")
    }
    # Standalone two-sided weights use local bins. Composed models use the
    # union of the one-sided cuts, including unoccupied selection branches.
    mapping <- .weightfunction_mapping_info(.selection_prior_selection_priors(owner),
                                             one_sided = !is.prior.weightfunction(owner))
    ids <- if(length(mapping$pars) == 1L) "omega" else mapping$pars
    weights <- .bt_bias_coordinates(fit, ids, priors)
    posterior <- .weightfunction_posterior_curve(weights, mapping$cuts, 1000L)
    if(prior){
      branches <- .bias_prior_list_for_condition(owner, NULL)
      attr(branches, "omega_context") <- mapping
      overlay <- .weightfunction_overlay(branches, c(0, 1), 1000L, 10000L)
    }
  }else{
    if(!is.null(data_p) || rescale_x) .bt_request_error("PET-PEESE plots use the standard error axis.")
    check_char(location, "location", allow_values = c("mu", "mu_intercept"), allow_NA = FALSE)
    check_char(effect_direction, "effect_direction", allow_values = c("positive", "negative"), allow_NA = FALSE)
    check_real(xlim, "xlim", check_length = 2L, allow_NA = FALSE)
    if(any(!is.finite(xlim)) || xlim[1L] == xlim[2L]) .bt_request_error("Supply two distinct finite grid limits.")
    # Grid order is independent of the direction of the displayed axis.
    xlim <- range(xlim)
    .check_transformation_input(transformation, transformation_arguments, transformation_settings)
    if(!is.null(studies)){
      if(!is.data.frame(studies) || !identical(names(studies), c("yi", "sei")) ||
         !all(vapply(studies, function(x) is.numeric(x) && is.null(dim(x)) && all(is.finite(x)), logical(1))) ||
         any(studies$sei < 0)) .bt_request_error("Supply finite effects and nonnegative standard errors.")
      if(!is.null(transformation)){
        studies$yi <- .petpeese_transform_values(studies$yi, transformation, transformation_arguments)
      }
    }
    if(!is.prior(priors[[location]])) .bt_request_error("Missing fitted location prior.")
    branches <- if(is.null(bias)) priors[intersect(c("PET", "PEESE"), names(priors))] else
      .weightfunction_expand_bias_mixture_priors(bias)
    slopes <- c(if(any(vapply(branches, is.prior.PET, logical(1)))) "PET",
                if(any(vapply(branches, is.prior.PEESE, logical(1)))) "PEESE")
    if(!length(slopes) || (is.null(bias) && length(branches) != 1L)){
      .bt_request_error("Supply a declared PET or PEESE model or a bias mixture.")
    }
    values <- .bt_bias_coordinates(fit, c(location, slopes), priors, location)
    # Only an absent mechanism has a structural zero column. Every declared
    # slope is required, including an unoccupied branch in these draws.
    joint <- cbind(mu = values[, location], PET = 0, PEESE = 0)
    joint[, slopes] <- values[, slopes, drop = FALSE]
    posterior <- .petpeese_posterior_curve(joint, NULL, xlim, 1000L, transformation,
      transformation_arguments, effect_direction, keep_samples = FALSE)
    if(prior){
      pairs <- if(is.null(bias)){
        list(prior_list = branches, prior_list_mu = list(priors[[location]]))
      }else .petpeese_prior_pairs(priors, location)
      overlay <- .plot_data_prior_list.PETPEESE(pairs$prior_list, x_seq = posterior$x,
        x_range = xlim, x_range_quant = NULL, n_points = 1000L, n_samples = 10000L,
        transformation = transformation, transformation_arguments = transformation_arguments,
        transformation_settings = transformation_settings, prior_list_mu = pairs$prior_list_mu,
        effect_direction = effect_direction)
    }
  }
  curves <- .bias_plot_data(kind, posterior, overlay, rescale_x, NULL, data_p, NULL, list(), list())
  validate_bias_plot_data(curves)
  list(curves = curves, studies = studies)
}

.bt_bias_coordinates <- function(fit, ids, priors, location = NULL){
  owners <- c(location, "bias")
  mixtures <- owners[vapply(owners, function(id){
    prior <- priors[[id]]
    # The single selection branch writes omega directly. Other mixtures,
    # including a standalone PET bias mixture, still monitor an indicator.
    if(id == "bias" && is.prior.mixture(prior) && length(prior) == 1L &&
       .selection_prior_has_selection(prior)) return(FALSE)
    is.prior.mixture(prior) || is.prior.spike_and_slab(prior)
  }, logical(1))]
  indicators <- if(length(mixtures)) paste0(mixtures, "_indicator")
  coordinates <- c(ids, indicators)
  population <- bt_draws(fit, quantities = coordinates)
  block <- as.matrix(bt_samples(population, coordinates))
  for(i in seq_along(mixtures)){
    prior <- priors[[mixtures[i]]]
    component <- .bt_component_from_indicator(prior, block[, indicators[i]])
    if(mixtures[i] == "bias"){
      # The monitored nodes already include their structural values. A
      # contradictory row indicates an invalid binding, never a new gate.
      if(is.null(location)){
        active <- vapply(prior, .selection_prior_has_selection, logical(1))[component]
        if(any(block[!active, ids, drop = FALSE] != 1)){
          .bt_request_error("Inactive selection weights must equal one.")
        }
      }else{
        for(slope in setdiff(ids, location)){
          matches <- if(slope == "PET") is.prior.PET else is.prior.PEESE
          active <- vapply(prior, matches, logical(1))[component]
          if(any(block[!active, slope] != 0)){
            .bt_request_error(paste0("Inactive ", slope, " coordinates must equal zero."))
          }
        }
      }
    }
  }
  block[, ids, drop = FALSE]
}
