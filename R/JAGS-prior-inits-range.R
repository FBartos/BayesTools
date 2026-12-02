# Initial values from a declared range ----------------------------------------
#
# 'attr(prior, "init_range") <- c(lower, upper)' declares the region the
# initial value of a continuous scalar prior is drawn from, on the scale of the
# prior's own node (a 'multiply_by' does not enter). The initial value is a
# draw from the prior restricted to the range: one uniform u, then the prior's
# quantile at F(lower) + u * (F(upper) - F(lower)), with the range intersected
# with the prior's truncation and computed in log space from the better tail,
# as for truncated priors. Equal bounds fix the start at that value and draw no
# random number. The prior, the model and every density are unchanged: the
# attribute is read only where initial values are drawn (.JAGS_init.simple()
# and the inclusion prior of .JAGS_init.spike_and_slab()), and the declarations
# are checked there (.JAGS_check_inits_input()), since the attribute is set
# after construction. Without the attribute none of this runs.

.JAGS_check_init_ranges <- function(prior_list){

  for(i in seq_along(prior_list)){
    .JAGS_check_init_range_entry(prior_list[[i]], names(prior_list)[i])
  }

  invisible(TRUE)
}

# An entry of the prior list, or a component of a spike-and-slab or (not
# publication-bias) mixture prior, which pass the attribute of each component
# to that component's initial value. A prior nested in any other prior
# (ordered, R-squared, regularized, publication-bias) refuses it.
.JAGS_check_init_range_entry <- function(prior, parameter, component = NULL){

  if(!is.null(attr(prior, "init_range", exact = TRUE))){
    .JAGS_init_range_bounds(prior, parameter, component)
  }

  if(is.prior.spike_and_slab(prior) && !inherits(prior, "prior.bias_mixture")){
    roles <- attr(prior, "components", exact = TRUE)
    for(i in seq_along(prior)){
      .JAGS_check_init_range_entry(prior[[i]], parameter,
                                   if(identical(roles[i], "alternative")) "slab" else "spike")
    }
    inclusion <- .get_spike_and_slab_inclusion(prior)
    if(is.prior(inclusion)){
      .JAGS_check_init_range_entry(inclusion, parameter, "inclusion prior")
    }
  }else if(is.prior.mixture(prior) && !inherits(prior, "prior.bias_mixture")){
    for(i in seq_along(prior)){
      .JAGS_check_init_range_entry(prior[[i]], parameter, paste0("component ", i))
    }
  }else{
    .JAGS_check_init_range_nested(prior, parameter, .JAGS_init_range_kind(prior))
  }

  invisible(TRUE)
}

.JAGS_check_init_range_nested <- function(x, parameter, kind){

  children <- if(is.list(x)) unclass(x) else list()
  inclusion <- attr(x, "inclusion_prior", exact = TRUE)
  if(is.prior(inclusion)){
    children <- c(children, list(inclusion))
  }
  for(child in children){
    if(is.prior(child) && !is.null(attr(child, "init_range", exact = TRUE))){
      .JAGS_init_range_stop(
        parameter = parameter, component = "nested prior", reason = "scope",
        init_range = attr(child, "init_range", exact = TRUE),
        message = paste0(
          "The prior attribute 'init_range' is unavailable for a prior nested in the prior of '",
          parameter, "', ", if(is.null(kind)) "another prior" else kind,
          ": it applies only to continuous scalar priors and to the components of ",
          "spike-and-slab and mixture priors. Remove the attribute."
        )
      )
    }
    if(is.list(child)){
      .JAGS_check_init_range_nested(child, parameter, kind)
    }
  }

  invisible(TRUE)
}

# The attribute would be lost, and so is refused, where an input is converted
# before initial values are drawn: on the objects of a formula's priors that
# are not priors (R-squared budgets, random-effect blocks, allocations and
# covariances, LKJ priors) and on a regularized group prior, which
# JAGS_formula() checks before compiling, and on a prior that a constructor
# turns into other parameters (the 'total' of prior_R2()). The other priors of
# the formula inputs keep the attribute and are checked when initial values
# are drawn.
.JAGS_check_init_range_inputs <- function(prior_list, prior_random, parameter){

  walk <- function(x, label, node){
    # a regularized group prior becomes the priors of its terms
    if(is.prior.regularized(x) && !is.null(attr(x, "init_range", exact = TRUE))){
      .JAGS_init_range_refuse_object(x, label, node)
    }
    if(is.prior(x) || !is.list(x)){
      return(invisible(NULL))
    }
    if(!is.null(attr(x, "init_range", exact = TRUE))){
      .JAGS_init_range_refuse_object(x, label, node)
    }
    for(child in x){
      walk(child, label, node)
    }
    invisible(NULL)
  }
  for(i in seq_along(prior_list)){
    walk(prior_list[[i]], paste0("the formula prior '", names(prior_list)[i], "' of '", parameter, "'"),
         paste0(parameter, "_", names(prior_list)[i]))
  }
  walk(prior_random, paste0("the random-effect priors of '", parameter, "'"), parameter)

  invisible(TRUE)
}

.JAGS_check_init_range_consumed <- function(prior, label, parameter){

  found <- function(x){
    if(!is.list(x)){
      return(FALSE)
    }
    if(is.prior(x) && !is.null(attr(x, "init_range", exact = TRUE))){
      return(TRUE)
    }
    inclusion <- attr(x, "inclusion_prior", exact = TRUE)
    any(vapply(x, found, logical(1))) || (is.prior(inclusion) && found(inclusion))
  }
  if(found(prior)){
    .JAGS_init_range_stop(
      parameter = parameter, component = NULL, reason = "scope", init_range = NULL,
      message = paste0(
        "The prior attribute 'init_range' is unavailable for ", label, ", an R-squared prior: ",
        "it applies only to continuous scalar priors and to the components of spike-and-slab ",
        "and mixture priors. Remove the attribute."
      )
    )
  }

  invisible(TRUE)
}

.JAGS_init_range_refuse_object <- function(x, label, parameter){

  kind <- if(inherits(x, "BayesTools_R2_budget")) "an R-squared prior" else
    if(is.prior.regularized(x)) "a regularized prior" else
    if(inherits(x, "prior_lkj")) "a correlation prior" else
    if(inherits(x, "random_covariance")) "a random-effect covariance" else
    if(inherits(x, "random_variance_allocation")) "a variance allocation" else
    if(inherits(x, "random_block") || inherits(x, "prior_random")) "a random-effect prior specification" else
    paste0("an object of class '", class(x)[1L], "'")
  .JAGS_init_range_stop(
    parameter = parameter, component = NULL, reason = "scope",
    init_range = attr(x, "init_range", exact = TRUE),
    message = paste0(
      "The prior attribute 'init_range' is unavailable for ", kind, " in ", label,
      ": it applies only to continuous scalar priors and to the components of spike-and-slab ",
      "and mixture priors. Remove the attribute."
    )
  )
}

# The kind of a prior that is not in scope, NULL for a continuous scalar prior.
.JAGS_init_range_kind <- function(prior){

  if(inherits(prior, "prior.bias_mixture") || is.prior.weightfunction(prior) ||
     is_prior_phacking(prior) || is_prior_bias(prior) ||
     is.prior.PET(prior) || is.prior.PEESE(prior)){
    return("a publication-bias prior")
  }
  if(is.prior.spike_and_slab(prior) || is.prior.mixture(prior)){
    return("a spike-and-slab or mixture prior")
  }
  # a bound budget: its coefficients, and its total (a scalar prior marked
  # with the 'R2_budget' attribute)
  if(is.prior.R2(prior) || is.prior.R2_budget(prior) ||
     !is.null(attr(prior, "R2_budget", exact = TRUE))){
    return("an R-squared prior")
  }
  if(is.prior.regularized(prior) || is.prior.regularized_term(prior)){
    return("a regularized prior")
  }
  if(is.prior.ordered(prior)){
    return("an ordered prior")
  }
  if(is.prior.factor(prior)){
    return("a factor prior")
  }
  if(is.prior.vector(prior)){
    return(if(!is.null(attr(prior, "random_allocation", exact = TRUE))) "allocation weights" else "a vector prior")
  }
  if(isTRUE(attr(prior, "random_correlation", exact = TRUE))){
    return("a correlation prior")
  }
  if(.is_prior_expression(prior)){
    return("an expression prior")
  }
  if(is.prior.point(prior)){
    return("a point prior")
  }
  if(is.prior.discrete(prior)){
    return("a discrete prior")
  }
  if(!is.prior.simple(prior)){
    return("not a continuous scalar prior")
  }

  NULL
}

.JAGS_init_range_label <- function(parameter, component = NULL){

  if(is.null(component)){
    paste0("the prior of '", parameter, "'")
  }else if(identical(component, "inclusion prior")){
    paste0("the inclusion prior of '", parameter, "'")
  }else{
    paste0("the ", component, " of the prior of '", parameter, "'")
  }
}

# c(lower, upper) as text, with enough digits to tell distinct bounds apart
.JAGS_init_range_text <- function(init_range){

  bounds <- as.numeric(init_range)
  text   <- vapply(bounds, format, character(1), digits = 15)
  if(length(bounds) == 2L && !anyNA(bounds) && bounds[1L] != bounds[2L] && text[1L] == text[2L]){
    text <- vapply(bounds, format, character(1), digits = 17)
  }
  paste0("c(", paste(text, collapse = ", "), ")")
}

.JAGS_init_range_stop <- function(parameter, component, reason, init_range, message,
                                  parent = NULL){

  stop(structure(
    list(
      message    = message,
      call       = NULL,
      parameter  = parameter,
      component  = component,
      reason     = reason,
      init_range = init_range,
      parent     = parent
    ),
    class = c("BayesTools_init_range_invalid", "BayesTools_prior_input", "error", "condition")
  ))
}

# Validates the attribute of a prior and returns the bounds the initial value
# is drawn between (the range intersected with the prior's truncation, equal
# for a fixed start) and the prior truncated to them.
.JAGS_init_range_bounds <- function(prior, parameter, component = NULL){

  init_range <- attr(prior, "init_range", exact = TRUE)
  label      <- .JAGS_init_range_label(parameter, component)
  refuse     <- function(reason, ...){
    .JAGS_init_range_stop(parameter = parameter, component = component, reason = reason,
                          init_range = init_range, message = paste0(...))
  }

  if(!is.numeric(init_range) || length(init_range) != 2L || anyNA(init_range) ||
     init_range[[1L]] > init_range[[2L]]){
    refuse("malformed", "The prior attribute 'init_range' of ", label, " must be a numeric vector ",
           "c(lower, upper) of two non-missing values with lower <= upper.")
  }
  kind <- .JAGS_init_range_kind(prior)
  if(!is.null(kind)){
    refuse("scope", "The prior attribute 'init_range' is unavailable for ", label, ", ", kind,
           ": it applies only to continuous scalar priors and to the components of spike-and-slab ",
           "and mixture priors. ",
           if(is.prior.mixture(prior) && !inherits(prior, "prior.bias_mixture"))
             "Set it on the components instead." else "Remove the attribute.")
  }

  range_text <- .JAGS_init_range_text(init_range)
  support    <- c(prior$truncation[["lower"]], prior$truncation[["upper"]])
  lower      <- as.numeric(init_range[[1L]])
  upper      <- as.numeric(init_range[[2L]])

  if(lower == upper){
    log_density <- if(is.finite(lower) && lower >= support[1L] && lower <= support[2L]){
      tryCatch(.prior_numerical_without_warnings(lpdf(prior, lower)),
               BayesTools_numerical_condition = function(condition) NaN)
    }else NaN
    if(!is.finite(log_density)){
      refuse("support", "The prior attribute 'init_range' ", range_text, " of ", label,
             " fixes the start at a value outside the prior's support ", .JAGS_init_range_text(support),
             " or where its log density is not finite. Use a value inside the support.")
    }
    return(list(lower = lower, upper = upper, prior = NULL))
  }

  lower <- max(lower, support[1L])
  upper <- min(upper, support[2L])
  if(lower > upper){
    refuse("support", "The prior attribute 'init_range' ", range_text, " of ", label,
           " does not meet the prior's support ", .JAGS_init_range_text(support),
           ". Use a range that overlaps the support; equal bounds fix the start.")
  }
  # zero (a range that meets the support in one point), or not representable
  # (its log probability cannot be resolved in double precision, e.g. two
  # bounds with the same prior probability)
  log_mass <- if(lower == upper) -Inf else
    .prior_numerical_without_warnings(.prior_simple_log_interval_mass(prior, lower, upper))
  restricted <- prior
  restricted$truncation <- list(lower = lower, upper = upper)
  normalizer <- if(is.finite(log_mass)){
    tryCatch(.prior_simple_log_C(restricted),
             BayesTools_numerical_condition = function(condition) condition)
  }
  if(!is.finite(log_mass) || inherits(normalizer, "condition")){
    .JAGS_init_range_stop(
      parameter = parameter, component = component, reason = "probability",
      init_range = init_range, parent = if(inherits(normalizer, "condition")) normalizer,
      message = paste0(
        "The prior attribute 'init_range' ", range_text, " of ", label,
        " has a prior probability that is zero or cannot be represented in double precision. ",
        "Use a range with a larger prior probability; equal bounds fix the start."
      )
    )
  }

  list(lower = lower, upper = upper, prior = restricted)
}

# The initial value of a prior with the attribute, for the JAGS node
# 'parameter_name'.
.JAGS_init_range_draw <- function(prior, parameter_name){

  bounds <- .JAGS_init_range_bounds(prior, parameter_name)
  if(bounds$lower == bounds$upper){
    return(bounds$lower)
  }

  u <- stats::runif(1)
  nonlocal <- bounds$prior$distribution %in% c("moment", "invmoment")
  value <- if(nonlocal){
    .prior_numerical_without_warnings(.prior_nonlocal_truncated_quantile(bounds$prior, u))
  }else{
    .prior_simple_truncated_quantile_raw(bounds$prior, u)
  }
  # The start is always inside the declared range: a quantile that rounds onto
  # or outside a bound is set to the nearer bound. The bounded inversion of the
  # nonlocal families returns NaN for such a quantile (its root lies in the
  # range, so only rounding takes the value out); it is set to the bound on the
  # side of u.
  if(nonlocal && is.nan(value)){
    value <- if(u < 0.5) bounds$lower else bounds$upper
  }
  value <- min(max(value, bounds$lower), bounds$upper)

  if(!is.finite(value) || (prior$distribution == "invgamma" && value <= 0)){
    .JAGS_init_range_stop(
      parameter = parameter_name, component = NULL, reason = "probability",
      init_range = attr(prior, "init_range", exact = TRUE),
      message = paste0(
        "The initial value of '", parameter_name, "' drawn from its prior attribute 'init_range' ",
        .JAGS_init_range_text(attr(prior, "init_range", exact = TRUE)),
        " is not a finite value of the prior's support. Use a range whose quantiles double ",
        "precision can represent, such as one with finite bounds; equal bounds fix the start."
      )
    )
  }

  value
}
