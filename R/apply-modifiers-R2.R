# A single projection of an R-squared term retains the common budget,
# including its gate distribution. Scale the continuous law conditional
# on that distribution. A closed term remains a point at zero.
.bt_applied_R2_density <- function(priors, owner, name, weights, conditional, event, n_grid, tail_prob){

  term <- priors[[owner]]
  unavailable <- function(reason) .bt_applied_law_unavailable(name, reason)
  if(!is.null(term$fixed_share_name) || identical(.bt_R2_term_variance_source(term)$kind, "parameter")){
    unavailable("the term requires the joint law of its external variance or random shares")
  }
  multiplier <- .bt_formula_multiplier_value(attr(term, "multiply_by", exact = TRUE))
  scale <- NULL
  if(is.character(multiplier)){
    scale <- priors[[multiplier]]
    if(is.prior.improper(scale)){
      .bt_formula_density_stop(.bt_improper_sources_text(multiplier),
        reason = "improper_prior", target = name, sources = multiplier,
        detail = .bt_improper_sources_text(multiplier))
    }
    if(is.null(scale) || !.prior_density_simple_continuous(scale) ||
       is.prior.R2(scale) || is.prior.regularized_term(scale) ||
       multiplier %in% c(term$total_name, term$allocation_name)){
      unavailable("the multiplier requires a separate simple continuous prior")
    }
  }
  if(is.numeric(multiplier)) weights <- multiplier * weights
  key <- list(type = "factor_level", dependencies = names(weights), weights = weights)
  if(conditional && !.bt_R2_term_has_core(term)){
    stop(errorCondition(paste0("The quantity '", name, "' has no inclusion gate."),
      class = "BayesTools_no_inclusion_event", call = NULL))
  }
  law <- if(!is.null(event)) .bt_R2_conditioned_law(priors, event, owner)
  if(is.null(law)){
    law <- if(.bt_R2_term_has_core(term)) .bt_R2_gated_coefficient_law(priors, key, conditional) else
      .bt_R2_functional_law(term, owner, key)
  }
  project <- function(part){
    if(!is.prior.R2(part)) return(part)
    if(is.null(part$functional_L)) part <- .bt_R2_functional_law(part, owner, key)
    part$applied_scale <- scale
    part
  }
  if(is.prior.mixture(law)){
    for(i in seq_along(law)) law[[i]] <- project(law[[i]])
  }else{
    law <- project(law)
  }
  result <- .bt_parameter_prior_density_scalar(.bt_R2_grid_law(law), n_grid, tail_prob)
  attr(result, "applied_R2") <- TRUE
  result
}

# For symmetric D independent of S, S D has the law of |S| D. Integrate
# under the quantile of S, splitting at zero and the two locations where
# |x/S| crosses the base scale. Only the density has the 1/|S| Jacobian.
# The displayed grid is never read for either a density or a region.
.bt_R2_applied_log <- function(spec, y, what){

  scale <- spec$applied_scale
  spec$applied_scale <- NULL
  structure <- .bt_R2_density_structure(spec)
  closed <- identical(structure$base$type, "exact") && !length(structure$shrinkers)
  diagnostics <- spec$diagnostics
  evaluate <- function(z){
    if(!is.null(diagnostics)) diagnostics$evaluations <- diagnostics$evaluations + length(z)
    if(closed) return(.bt_R2_density_exact_base(structure$base, z, what))
    display <- spec$display_spline
    in_range <- !is.null(display) & z >= 1e-8 & z <= 1e8
    value <- numeric(length(z))
    if(any(in_range)) value[in_range] <- display(log(z[in_range]))
    value[!in_range] <- vapply(z[!in_range], function(x) .bt_R2_density_log(spec, x, what), numeric(1))
    value
  }
  if(identical(scale$distribution, "invgamma") && scale$parameters$shape <= 1 &&
     scale$truncation$lower == 0 && scale$truncation$upper == Inf){
    # For a diffuse inverse-gamma prior the upper quantiles of S can
    # overflow. Instead use G = b/S ~ Gamma(a,1) and U = G^a, whose
    # density exp(-G)/Gamma(1+a) stays finite at the origin.
    a <- scale$parameters$shape
    b <- scale$parameters$scale
    if(what == "pdf"){
      # For a density the Jacobian G/b itself removes the singularity.
      integrand <- function(u){
        weight <- stats::dgamma(u, shape = 1 + a, log = TRUE) + log(a) - log(b)
        exp(weight + evaluate(y * u / b))
      }
      breaks <- sort(unique(c(0, b / y, 1, Inf)))
    }else{
      integrand <- function(u){
        g <- u^(1 / a)
        weight <- exp(-g - lgamma(1 + a))
        z <- y * g / b
        value <- numeric(length(u))
        value[z == 0] <- 1 / 2
        active <- which(weight > 0 & z > 0)
        if(length(active)) value[active] <- exp(evaluate(z[active]))
        weight * value
      }
      breaks <- sort(unique(c(0, (b / y)^a, 1, 10^a, Inf)))
    }
  }else{
    integrand <- function(u){
      s <- abs(quant(scale, u))
      if(any(!is.finite(s) | s == 0)) .bt_R2_density_stop_unavailable(
        "The R-squared multiplier quantiles are outside the usable range. Check the multiplier prior.")
      value <- evaluate(.bt_R2_density_standardize(y, s))
      if(what == "pdf") value <- value - log(s)
      exp(value)
    }
    breaks <- sort(unique(c(0, cdf(scale, c(-y, 0, y)), 1)))
  }
  parts <- vapply(seq_len(length(breaks) - 1L), function(i){
    result <- stats::integrate(integrand, breaks[i], breaks[i + 1L], abs.tol = 0,
      rel.tol = .bt_R2_density_tolerance, subdivisions = 200L, stop.on.error = FALSE)
    if(!identical(result$message, "OK") || !is.finite(result$value)){
      .bt_R2_density_stop_unavailable(paste0("The R-squared multiplier integration failed: ",
        result$message, ". Check the multiplier prior and coefficient scale."))
    }
    if(!is.null(diagnostics) && result$value > 0){
      diagnostics$relative <- max(diagnostics$relative, result$abs.error / result$value)
      diagnostics$pieces <- diagnostics$pieces + 1L
    }
    result$value
  }, numeric(1))
  total <- sum(parts)
  if(!is.finite(total) || total <= 0) .bt_R2_density_stop_unavailable(
    "The applied R-squared coefficient law cannot be resolved at this value. Check the coefficient scale.")
  log(total)
}

# At zero either independent factor can supply the leading density. A
# regular multiplier contributes half its one-sided density per side of
# its support times the inverse moment of the absolute coefficient.
.bt_R2_applied_zero <- function(spec, inverse){

  scale <- spec$applied_scale
  spec$applied_scale <- NULL
  d <- .bt_R2_density_zero(spec)
  s <- .prior_density_ordinate_primitive(scale, 0)
  if(is.infinite(d) || s$behavior == "infinite") return(Inf)
  if(s$behavior == "regular"){
    if(d > 0) return(Inf)
    sides <- (scale$truncation$lower < 0) + (scale$truncation$upper > 0)
    return(sides * exp(s$log_density) * prod(inverse) / 2)
  }
  if(s$behavior != "zero") .bt_R2_density_stop_unavailable(
    "The density of the R-squared multiplier at zero is unavailable.")
  if(d == 0) return(0)
  inverse_scale <- .prior_density_inverse_moment(scale, .prior_linear_density_default_grid())
  if(!inverse_scale$available) .bt_R2_density_stop_unavailable(inverse_scale$reason)
  d * inverse_scale$value
}

# The posterior and its reflection provide finite plotting limits even
# when a diffuse scale prior has unrepresentably large tail quantiles.
# Only the display uses these limits. The density keeps its full mass.
.bt_applied_R2_plot_range <- function(samples){

  upper <- max(abs(as.numeric(samples)), na.rm = TRUE)
  if(is.finite(upper) && upper > 0) c(-upper, upper)
}

# For display, interpolate the standardized declared density inside the
# scale integral. This reuses the validated log-density spline, avoiding
# a nested quadrature for every multiplier node of every plot coordinate.
# The inferred law has no spline. Its ordinates and region probabilities
# always use the declared density or CDF directly.
.bt_R2_applied_log_grid <- function(spec, parts, x, cache){

  if(length(x) >= 32L || !is.null(cache$source_splines)){
    if(is.null(cache$source_splines)){
      cache$source_splines <- lapply(parts, function(part){
        structure <- .bt_R2_density_structure(part)
        if(identical(structure$base$type, "exact") && !length(structure$shrinkers)) return(NULL)
        part$applied_scale <- NULL
        part$scale <- 1
        # All levels with the same standardized projection use one curve.
        .bt_content_memo("R2_display_source", part, function(){
          .bt_R2_log_pdf_spline(function(u) .bt_R2_functional_log_pdf(part, exp(u)), log(1e-8), log(1e8))
        })
      })
    }
    for(i in seq_along(parts)) parts[[i]]$display_spline <- cache$source_splines[[i]]
    if(inherits(spec, "BayesTools_R2_functional_mixture")) spec$specs <- parts else spec <- parts[[1L]]
  }
  .bt_R2_spec_log_pdf(spec, x)
}
