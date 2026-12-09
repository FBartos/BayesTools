# Initial values from a declared range ----------------------------------------
#
# 'attr(prior, "init_range") <- c(lower, upper)' declares the region the
# initial value of a continuous scalar prior is drawn from, on the scale of the
# prior's own node (a 'multiply_by' does not enter). The initial value is a
# draw from the prior restricted to the range: one uniform u, then the prior's
# quantile at F(lower) + u * (F(upper) - F(lower)), with the range intersected
# with the prior's truncation and computed in log space from the better tail,
# as for truncated priors. Equal bounds fix the start at that value and draw no
# random number. On a factor prior the range applies to every coordinate of
# the term's node (.JAGS_init_range_factor()). The prior, the model and every
# density are unchanged: the attribute is read only where initial values are
# drawn (.JAGS_init.simple(), .JAGS_init.factor(), the inclusion prior of
# .JAGS_init.spike_and_slab() and the total of an R-squared budget in
# .bt_R2_core_inits()), and the declarations
# are checked there (.JAGS_check_inits_input()), since the attribute is set
# after construction. Without the attribute none of this runs. Comparisons of
# priors that must not see it remove it first (.bt_without_init_range()).

.JAGS_check_init_ranges <- function(prior_list){

  for(i in seq_along(prior_list)){
    .JAGS_check_init_range_entry(prior_list[[i]], names(prior_list)[i])
  }

  invisible(TRUE)
}

# A prior, a prior list, or a list of model prior lists without the attribute,
# wherever a prior is stored (components, inclusion priors).
.bt_without_init_range <- function(x){

  if(!is.list(x)){
    return(x)
  }
  attr(x, "init_range") <- NULL
  inclusion <- attr(x, "inclusion_prior", exact = TRUE)
  if(is.list(inclusion)){
    attr(x, "inclusion_prior") <- .bt_without_init_range(inclusion)
  }
  for(i in seq_along(x)){
    if(is.list(x[[i]])){
      x[[i]] <- .bt_without_init_range(x[[i]])
    }
  }

  x
}

# Whether an object or anything stored in it (elements, an inclusion prior)
# carries the attribute.
.JAGS_init_range_found <- function(x){

  !is.null(.JAGS_init_range_carrier(x))
}

# The object that carries the attribute: x itself, or the first element or
# inclusion prior stored in it that does (NULL if none). A refusal takes the
# declared range from it.
.JAGS_init_range_carrier <- function(x){

  if(!is.null(attr(x, "init_range", exact = TRUE))){
    return(x)
  }
  inclusion <- attr(x, "inclusion_prior", exact = TRUE)
  if(!is.null(inclusion)){
    carrier <- .JAGS_init_range_carrier(inclusion)
    if(!is.null(carrier)) return(carrier)
  }
  if(is.list(x)){
    for(child in x){
      carrier <- .JAGS_init_range_carrier(child)
      if(!is.null(carrier)) return(carrier)
    }
  }

  NULL
}

# A known group covariance is data of a formula term, not a prior: the
# attribute on it, on its matrix (which the conversion drops) or on an entry
# of a named list of them is refused, both on the argument of
# random_effects_formula() and on the resolved term that JAGS_formula()
# compiles (a term's 'group_covariance' can be set after resolution).
.JAGS_check_init_range_group_covariance <- function(group_covariance, label, parameter){

  if(.JAGS_init_range_found(group_covariance)){
    .JAGS_init_range_refuse_object(group_covariance, label, parameter, kind = "a known group covariance")
  }

  invisible(TRUE)
}

# An entry of the prior list, or a component of a spike-and-slab or (not
# publication-bias) mixture prior, which pass the attribute of each component
# to that component's initial value. A prior nested in any other prior
# (ordered, R-squared, regularized, publication-bias, a correlation's mixture)
# refuses it.
.JAGS_check_init_range_entry <- function(prior, parameter, component = NULL){

  # an improper prior requires the attribute and has its own branch
  if(is.prior.improper(prior)){
    .JAGS_init_range_improper_bounds(prior, parameter)
    return(invisible(TRUE))
  }
  if(!is.null(attr(prior, "init_range", exact = TRUE))){
    .JAGS_init_range_bounds(prior, parameter, component)
  }

  if(isTRUE(attr(prior, "random_correlation", exact = TRUE))){
    # the components of a correlation prior (a mixture) are correlations too
    .JAGS_check_init_range_nested(prior, parameter, "a correlation prior")
  }else if(is.prior.spike_and_slab(prior) && !inherits(prior, "prior.bias_mixture")){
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
          ": ", .JAGS_init_range_scope, " Remove the attribute."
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
# turns into other parameters (a 'fixed_share' of R2_random(), a parameter
# source given as the 'total' of prior_R2()). The other priors of the formula
# inputs keep the attribute and are checked when initial values are drawn;
# prior_R2() records the range of its Beta total (.bt_R2_total_init_range()).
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

  if(.JAGS_init_range_found(prior)){
    .JAGS_init_range_stop(
      parameter = parameter, component = NULL, reason = "scope",
      init_range = attr(.JAGS_init_range_carrier(prior), "init_range", exact = TRUE),
      message = paste0(
        "The prior attribute 'init_range' is unavailable for ", label, ", an R-squared prior: ",
        .JAGS_init_range_scope, " Remove the attribute."
      )
    )
  }

  invisible(TRUE)
}

# Declarations that a formula's compilation consumes or discards before
# initial values are drawn: a regularized prior that supplies the priors of a
# group of terms or of a factor term (.bt_regularized_assign_terms()), and a
# default prior that fills no term (JAGS_formula()).
.JAGS_check_init_range_regularized <- function(prior, name, parameter, factor_term){

  if(.JAGS_init_range_found(prior)){
    .JAGS_init_range_refuse_object(
      prior, paste0("the formula prior '", name, "' of '", parameter, "'"), paste0(parameter, "_", name),
      kind = if(factor_term) "a regularized prior on a factor term" else
        "a regularized prior that supplies the priors of a group of terms"
    )
  }

  invisible(TRUE)
}

.JAGS_check_init_range_unused_default <- function(prior, name, used, parameter){

  if(!used && !is.null(prior) && .JAGS_init_range_found(prior)){
    .JAGS_init_range_refuse_object(
      prior, paste0("the formula prior '", name, "' of '", parameter, "'"), parameter,
      kind = "a default prior that no term of the formula uses"
    )
  }

  invisible(TRUE)
}

.JAGS_init_range_refuse_object <- function(x, label, parameter, kind = NULL){

  if(is.null(kind)) kind <- if(inherits(x, "BayesTools_R2_budget")) "an R-squared prior" else
    if(is.prior.regularized(x)) "a regularized prior" else
    if(inherits(x, "prior_lkj")) "a correlation prior" else
    if(inherits(x, "random_covariance")) "a random-effect covariance" else
    if(inherits(x, "random_variance_allocation")) "a variance allocation" else
    if(inherits(x, "random_block") || inherits(x, "prior_random")) "a random-effect prior specification" else
    paste0("an object of class '", class(x)[1L], "'")
  .JAGS_init_range_stop(
    parameter = parameter, component = NULL, reason = "scope",
    init_range = attr(.JAGS_init_range_carrier(x), "init_range", exact = TRUE),
    message = paste0(
      "The prior attribute 'init_range' is unavailable for ", kind, " in ", label,
      ": ", .JAGS_init_range_scope, " Remove the attribute."
    )
  )
}

# The priors in scope, as the refusals name them.
.JAGS_init_range_scope <- paste0(
  "it applies only to continuous scalar and factor priors, to the components of ",
  "spike-and-slab and mixture priors, and to the Beta 'total' of prior_R2() (the slab of a ",
  "spike-and-slab total)."
)

# R-squared budgets ------------------------------------------------------------
#
# The Beta 'total' of prior_R2() (the slab of a spike-and-slab total) may carry
# the attribute: it restricts the start of the budget's total R-squared r in
# the model. prior_R2() checks it against the declared total and records
# it in the budget ('total_init_range', only when given, so that a budget
# without it is the object it was before); binding sets it on the prior-list
# entry whose node is r, after the bound terms copied that entry
# (.bt_R2_bind_formula()): the Beta entry of a budget without a core, whose
# node is the total itself, or the core of a gated, spiked or incomplete
# budget, whose node is '<total>_variable' (.bt_R2_core_inits()). Under the
# linked convention a core has no node for r (the allocation and a Gamma node
# determine it) and refuses the attribute. The checks there run on the law of
# r in the model (.bt_R2_core_variable_prior()), whose shapes the convention
# can derive from the declared ones. Under "redistribute", a budget none of
# whose terms the formula has is not part of the model, and its range is not
# used (.bt_R2_bind_formula()).
.bt_R2_total_init_range <- function(total){

  if(!.JAGS_init_range_found(total)){
    return(NULL)
  }
  if(!is.prior.spike_and_slab(total)){
    .bt_R2_refuse_total_start_one(attr(total, "init_range", exact = TRUE), "total")
    .JAGS_init_range_bounds(total, "total")
    return(attr(total, "init_range", exact = TRUE))
  }

  # a spike-and-slab total: the slab only; the budget starts with the slab
  # selected, and its inclusion probability as without the attribute
  slab_only <- function(where, component, carrier){
    .JAGS_init_range_stop(
      parameter = "total", component = component, reason = "scope",
      init_range = attr(.JAGS_init_range_carrier(carrier), "init_range", exact = TRUE),
      message = paste0(
        "The prior attribute 'init_range' is unavailable for ", where, " of the spike-and-slab 'total' of ",
        "prior_R2(): ", .JAGS_init_range_scope, " Set it on the slab, the Beta prior of the total R-squared."
      )
    )
  }
  if(!is.null(attr(total, "init_range", exact = TRUE))){
    slab_only("the spike-and-slab prior itself", NULL, total)
  }
  if(.JAGS_init_range_found(.get_spike_and_slab_inclusion(total))){
    slab_only("the inclusion prior", "inclusion prior", .get_spike_and_slab_inclusion(total))
  }
  roles <- attr(total, "components", exact = TRUE)
  for(i in seq_along(total)){
    if(!identical(roles[i], "alternative") && .JAGS_init_range_found(total[[i]])){
      slab_only("the spike", "spike", total[[i]])
    }
  }
  slab <- .get_spike_and_slab_variable(total)
  .bt_R2_refuse_total_start_one(attr(slab, "init_range", exact = TRUE), "total", "slab")
  .JAGS_init_range_bounds(slab, "total", "slab")

  attr(slab, "init_range", exact = TRUE)
}

# A start of r fixed at one (equal bounds at 1): the model divides by 1 - r
# (the odds r / (1 - r)), which a finite Beta density at one does not catch.
# A fixed start at zero starts.
.bt_R2_refuse_total_start_one <- function(init_range, parameter, component = NULL){

  if(is.numeric(init_range) && is.null(dim(init_range)) && length(init_range) == 2L &&
     !anyNA(init_range) && all(init_range == 1)){
    .JAGS_init_range_stop(
      parameter = parameter, component = component, reason = "support", init_range = init_range,
      message = paste0(
        "The prior attribute 'init_range' ", .JAGS_init_range_text(init_range), " of ",
        .JAGS_init_range_label(parameter, component), " fixes the start of the total R-squared at one, ",
        "where the model divides by 1 - r. The total R-squared must start below one: fix it at a value ",
        "below one or give a range."
      )
    )
  }

  invisible(TRUE)
}

# The kind of a prior of a bound budget for the attribute: NULL for its total
# where r is a node of its own (the Beta entry, or a core outside the linked
# convention), else why it is not in scope.
.bt_R2_init_range_kind <- function(prior){

  attribute <- attr(prior, "R2_budget", exact = TRUE)
  if(is.prior.R2(prior) || !identical(attribute$role, "total")){
    return("an R-squared prior")
  }
  if(is.prior.R2_budget(prior)){
    if(identical(prior$convention, "linked")){
      return(paste0("the total of an R-squared budget under the 'linked' convention with gates or a ",
                    "spike-and-slab total, which the allocation determines (it has no node of its own)"))
    }
    return(NULL)
  }
  if(is.prior.simple(prior) && identical(prior[["distribution"]], "beta")) NULL else "an R-squared prior"
}

# The law of the node '<total>_variable' of a core that its initial value is
# drawn from (as without the attribute): the Beta law of r with every gate
# open (the core's shapes), also for a diluted budget that starts with a gate
# closed; with the core's attribute.
.bt_R2_core_variable_prior <- function(core){

  variable <- prior("beta", list(alpha = core$shapes$a, beta = core$shapes$b))
  attr(variable, "init_range") <- attr(core, "init_range", exact = TRUE)

  variable
}

# The kind of a prior that is not in scope, NULL for a continuous scalar prior
# or a continuous factor prior.
.JAGS_init_range_kind <- function(prior){

  if(inherits(prior, "prior.bias_mixture") || is.prior.weightfunction(prior) ||
     is_prior_phacking(prior) || is_prior_bias(prior) ||
     is.prior.PET(prior) || is.prior.PEESE(prior)){
    return("a publication-bias prior")
  }
  if(isTRUE(attr(prior, "random_correlation", exact = TRUE))){
    return("a correlation prior")
  }
  if(is.prior.spike_and_slab(prior) || is.prior.mixture(prior)){
    return("a spike-and-slab or mixture prior")
  }
  # a bound budget: its coefficients and other entries, and its total (a
  # scalar prior or a core marked with the 'R2_budget' attribute), which is in
  # scope where r is a node of its own
  if(is.prior.R2(prior) || is.prior.R2_budget(prior) ||
     !is.null(attr(prior, "R2_budget", exact = TRUE))){
    return(.bt_R2_init_range_kind(prior))
  }
  if(is.prior.regularized(prior) || is.prior.regularized_term(prior)){
    return("a regularized prior")
  }
  if(is.prior.ordered(prior)){
    return("an ordered prior")
  }
  if(is.prior.factor(prior)){
    # a continuous law per coordinate: the prior of each level (treatment and
    # independent contrasts), or a centred multivariate normal or t
    # (orthonormal and mean-difference contrasts)
    if(is.prior.treatment(prior) || is.prior.independent(prior)){
      return(.JAGS_init_range_kind(.JAGS_init_range_coordinate_prior(prior)))
    }
    if(.is_prior_expression(prior)){
      return("an expression prior")
    }
    if(identical(prior$distribution, "mpoint")){
      return("a point prior")
    }
    if((is.prior.orthonormal(prior) || is.prior.meandif(prior)) &&
       prior$distribution %in% c("mnormal", "mt")){
      return(NULL)
    }
    return("a factor prior")
  }
  if(is.prior.vector(prior)){
    return(if(!is.null(attr(prior, "random_allocation", exact = TRUE))) "allocation weights" else "a vector prior")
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

  if(!is.numeric(init_range) || !is.null(dim(init_range)) || length(init_range) != 2L ||
     anyNA(init_range) || init_range[[1L]] > init_range[[2L]]){
    refuse("malformed", "The prior attribute 'init_range' of ", label, " must be a numeric vector ",
           "c(lower, upper) of two non-missing values with lower <= upper.")
  }
  kind <- .JAGS_init_range_kind(prior)
  if(!is.null(kind)){
    refuse("scope", "The prior attribute 'init_range' is unavailable for ", label, ", ", kind,
           ": ", .JAGS_init_range_scope, " ",
           if(identical(kind, "a spike-and-slab or mixture prior"))
             "Set it on the components instead." else "Remove the attribute.")
  }
  # a factor prior: the range of every coordinate, checked on the law of one
  if(is.prior.factor(prior)){
    prior <- .JAGS_init_range_coordinate_prior(prior)
  }
  # the total of a bound budget (its Beta entry, or its core: the law of its
  # node of r), which starts below one
  if(!is.null(attr(prior, "R2_budget", exact = TRUE))){
    .bt_R2_refuse_total_start_one(init_range, parameter, component)
  }
  if(is.prior.R2_budget(prior)){
    prior <- .bt_R2_core_variable_prior(prior)
  }

  range_text <- .JAGS_init_range_text(init_range)
  support    <- c(prior$truncation[["lower"]], prior$truncation[["upper"]])
  lower      <- as.numeric(init_range[[1L]])
  upper      <- as.numeric(init_range[[2L]])

  if(lower == upper){
    if(!(lower >= support[1L] && lower <= support[2L] && .JAGS_init_range_usable(prior, lower))){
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
  # Before any random number is drawn, the restricted quantiles at the
  # probabilities .JAGS_init_range_checked_p must be usable starts (finite,
  # inside the range, with a finite log density of the prior). A range whose
  # quantiles overflow, underflow onto a pole of the density, or fail to
  # invert is refused whatever the seed; the checked quantiles also bracket
  # the draws whose inversion returns NaN (.JAGS_init_range_draw()). The
  # location of a moment or inverse-moment prior, where its density is zero,
  # is an interior point of a range that contains it (the quantile at 0.5 of
  # a symmetric range): it must be finite and inside the range, but its log
  # density need not be finite. A start drawn at it is refused at the draw.
  for(p in .JAGS_init_range_checked_p){
    value <- .JAGS_init_range_quantile(restricted, p)
    if(!(is.finite(value) && value >= lower && value <= upper &&
         (.JAGS_init_range_usable(prior, value) || .JAGS_init_range_nonlocal_location(prior, value)))){
      refuse("probability", "The prior attribute 'init_range' ", range_text, " of ", label,
             " has a quantile that is not a usable start in double precision (at the probability ",
             p, " of the range: ", format(value, digits = 15), ", not a finite value where the ",
             "prior's log density is finite). Use a range whose quantiles are finite values of the ",
             "prior, or a less extreme prior; equal bounds fix the start.")
    }
  }

  list(lower = lower, upper = upper, prior = restricted)
}

# The probabilities of the range whose quantiles must be usable starts.
.JAGS_init_range_checked_p <- c(0.005, 0.5, 0.995)

# Whether a value is a usable start of the prior: finite, with a finite log
# density (not at a pole or a zero of the density).
.JAGS_init_range_usable <- function(prior, value){

  if(!is.finite(value)){
    return(FALSE)
  }
  log_density <- tryCatch(.prior_numerical_without_warnings(lpdf(prior, value)),
                          BayesTools_numerical_condition = function(condition) NaN)
  is.finite(log_density)
}

# Whether a value is the location of a moment or inverse-moment prior.
.JAGS_init_range_nonlocal_location <- function(prior, value){

  prior$distribution %in% c("moment", "invmoment") &&
    isTRUE(value == prior$parameters[["location"]])
}

# The quantile of the restricted prior at the probability u of the range. A
# finite quantile that rounds onto or outside a bound is set to the nearer
# bound, so that a start is always inside the declared range. NaN is a failed
# inversion: the bounded inversion of the nonlocal families also returns it for
# a quantile that rounds onto a bound. A numerical refusal is NA.
.JAGS_init_range_quantile <- function(restricted, u){

  value <- tryCatch(
    if(restricted$distribution %in% c("moment", "invmoment")){
      .prior_numerical_without_warnings(.prior_nonlocal_truncated_quantile(restricted, u))
    }else{
      .prior_simple_truncated_quantile_raw(restricted, u)
    },
    BayesTools_numerical_condition = function(condition) NA_real_
  )
  if(is.finite(value)){
    value <- min(max(value, restricted$truncation$lower), restricted$truncation$upper)
  }

  value
}

# The law of one coordinate of the node of a factor prior, with the prior's
# attribute: the prior of each level without the factor classes (treatment and
# independent contrasts), or the univariate marginal of the centred
# multivariate normal or t (orthonormal and mean-difference contrasts).
.JAGS_init_range_coordinate_prior <- function(prior){

  if(is.prior.orthonormal(prior) || is.prior.meandif(prior)){
    parameters <- prior$parameters
    coordinate <- switch(
      prior$distribution,
      "mnormal" = prior("normal", list(mean = parameters[["mean"]], sd = parameters[["sd"]])),
      "mt"      = prior("t", list(location = parameters[["location"]], scale = parameters[["scale"]],
                                  df = parameters[["df"]]))
    )
  }else{
    coordinate <- prior
    class(coordinate) <- setdiff(class(coordinate), c("prior.factor", "prior.treatment", "prior.independent"))
  }
  attr(coordinate, "init_range") <- attr(prior, "init_range", exact = TRUE)

  coordinate
}

# The initial values of a factor prior with the attribute, for its JAGS node
# 'parameter_name': every coordinate of the node inside the range, on the
# scale of the node, each chain at its own draw. Independent coordinates (the
# levels of treatment and independent contrasts, and the spherical
# multivariate normal of orthonormal and mean-difference contrasts) follow the
# scalar rule per coordinate: one uniform each, none for equal bounds. The
# coordinates of a multivariate t (or Cauchy) are drawn in order, each from its
# conditional law given the earlier ones, restricted to the range: a t with
# 'df + j - 1' degrees of freedom and scale
# 'scale * sqrt((df + sum of earlier squares / scale^2) / (df + j - 1))'. The
# first coordinate is drawn from the marginal law itself, without this
# arithmetic (for a tiny 'df', 'df + 1 - 1' rounds to zero), and equal bounds
# fix every coordinate without a conditional law. The start is a point of the
# box with positive prior density, not a draw of the joint prior restricted to
# the box. JAGS samples the t as 'z / sqrt(s)' (.JAGS_prior.vector(), centred
# at zero): 's' starts at 1, its prior mean, and 'z' at the coordinates, which
# JAGS then recovers exactly.
.JAGS_init_range_factor <- function(prior, parameter_name){

  K      <- .get_prior_factor_levels(prior)
  # the checks of the law of one coordinate, before any random number
  bounds <- .JAGS_init_range_bounds(prior, parameter_name)
  coordinate_name <- function(j) paste0(parameter_name, "[", j, "]")
  coordinate <- .JAGS_init_range_coordinate_prior(prior)
  init   <- list()

  if(!identical(prior$distribution, "mt")){
    init[[parameter_name]] <- vapply(seq_len(K), function(j){
      .JAGS_init_range_draw(coordinate, coordinate_name(j), bounds)
    }, numeric(1))
    return(init)
  }

  location <- prior$parameters[["location"]]
  scale    <- prior$parameters[["scale"]]
  df       <- prior$parameters[["df"]]
  values   <- numeric(K)
  if(bounds$lower == bounds$upper){
    values[] <- bounds$lower
  }else{
    values[1L] <- .JAGS_init_range_draw(coordinate, coordinate_name(1L), bounds)
    squares    <- ((values[1L] - location) / scale)^2
    for(j in seq_len(K)[-1L]){
      conditional_df <- df + (j - 1L)
      conditional <- prior("t", list(
        location = location,
        scale    = scale * sqrt((df + squares) / conditional_df),
        df       = conditional_df
      ))
      attr(conditional, "init_range") <- attr(prior, "init_range", exact = TRUE)
      values[j] <- .JAGS_init_range_draw(conditional, coordinate_name(j), .JAGS_init_range_bounds(
        conditional, parameter_name, paste0("conditional law of coordinate ", j)))
      squares <- squares + ((values[j] - location) / scale)^2
    }
  }
  init[[paste0("prior_par_s_", parameter_name)]] <- 1
  init[[paste0("prior_par_z_", parameter_name)]] <- values - location

  init
}

# The initial value of a prior with the attribute, for the JAGS node
# 'parameter_name' (or a coordinate of a factor prior's node, with the bounds
# of its law).
.JAGS_init_range_draw <- function(prior, parameter_name, bounds = .JAGS_init_range_bounds(prior, parameter_name)){

  if(bounds$lower == bounds$upper){
    return(bounds$lower)
  }

  # One uniform u, mapped through the quantile function of the restricted
  # prior: the start follows the restricted prior to the resolution of that
  # quantile function, which inverts the prior's own probabilities. In a range
  # narrower than that resolution (a few ulps of the bounds, or a far tail)
  # the draws take few distinct values, and chains can start at the same
  # value; they are still inside the range. A NaN from the inversion is set to
  # the lower bound below the first checked probability and to the upper bound
  # above the last (the checked quantiles, inside the range, bracket it); any
  # other failure, and a start without a finite log density (one that rounds
  # onto a pole or overflows in the extreme tails, which the checked
  # quantiles do not cover, or the location of a moment or inverse-moment
  # prior), is refused: another seed or a narrower range avoids it.
  u <- stats::runif(1)
  value <- .JAGS_init_range_quantile(bounds$prior, u)
  checked <- .JAGS_init_range_checked_p
  if(is.nan(value) && u < checked[[1L]]){
    value <- bounds$lower
  }else if(is.nan(value) && u > checked[[length(checked)]]){
    value <- bounds$upper
  }

  if(!.JAGS_init_range_usable(prior, value)){
    .JAGS_init_range_stop(
      parameter = parameter_name, component = NULL, reason = "probability",
      init_range = attr(prior, "init_range", exact = TRUE),
      message = paste0(
        "The initial value of '", parameter_name, "' drawn from its prior attribute 'init_range' ",
        .JAGS_init_range_text(attr(prior, "init_range", exact = TRUE)),
        " is not a finite value of the prior where its log density is finite (the check before ",
        "drawing covers the bulk of the range, not its extreme tails). Use another seed or a ",
        "narrower range; equal bounds fix the start."
      )
    )
  }

  value
}

# Improper priors ------------------------------------------------------------
#
# An improper prior cannot be sampled, so its initial value needs the
# attribute. The start is a draw from the kernel restricted to the range,
# without any mass, normalizer or quantile of the prior: uniform for the
# location prior (kernel 1) and log-uniform for the scale prior (kernel
# 1 / sigma). One uniform is drawn, as for a proper prior with the attribute;
# equal bounds fix the start and draw none.
.JAGS_init_range_improper_bounds <- function(prior, parameter){

  init_range <- attr(prior, "init_range", exact = TRUE)
  type       <- .bt_improper_type(prior)
  label      <- .JAGS_init_range_label(parameter)
  remedy     <- if(identical(type, "location")){
    "for example the mean of the outcome plus or minus a few standard errors"
  }else{
    "for example from half to twice the standard deviation of the outcome"
  }
  refuse     <- function(reason, ...){
    .JAGS_init_range_stop(parameter = parameter, component = NULL, reason = reason,
                          init_range = init_range, message = paste0(...))
  }

  if(is.null(init_range)){
    refuse("required", "The improper prior ", .bt_improper_format(prior), " of '", parameter,
           "' cannot be sampled, so its initial values need the prior attribute 'init_range'. ",
           "Set attr(prior, \"init_range\") <- c(lower, upper) to finite bounds that cover ",
           "plausible values, ", remedy, ".")
  }
  if(!is.numeric(init_range) || !is.null(dim(init_range)) || length(init_range) != 2L ||
     anyNA(init_range) || init_range[[1L]] > init_range[[2L]]){
    refuse("malformed", "The prior attribute 'init_range' of ", label, " must be a numeric vector ",
           "c(lower, upper) of two non-missing values with lower <= upper.")
  }
  lower <- as.numeric(init_range[[1L]])
  upper <- as.numeric(init_range[[2L]])
  if(!is.finite(lower) || !is.finite(upper)){
    refuse("support", "The prior attribute 'init_range' ", .JAGS_init_range_text(init_range), " of ",
           label, " must have finite bounds, because the improper prior ", .bt_improper_format(prior),
           " has no finite mass on an unbounded range. Use finite bounds, ", remedy, ".")
  }
  if(identical(type, "scale") && lower <= 0){
    refuse("support", "The prior attribute 'init_range' ", .JAGS_init_range_text(init_range), " of ",
           label, " must have a positive lower bound, because the improper prior ",
           .bt_improper_format(prior), " has no finite mass near zero. Use a positive lower bound, ",
           remedy, ".")
  }

  list(lower = lower, upper = upper, type = type)
}

.JAGS_init_range_improper_draw <- function(prior, parameter_name){

  bounds <- .JAGS_init_range_improper_bounds(prior, parameter_name)
  if(bounds$lower == bounds$upper){
    return(bounds$lower)
  }
  if(identical(bounds$type, "location")){
    value <- stats::runif(1, bounds$lower, bounds$upper)
  }else{
    value <- exp(stats::runif(1, log(bounds$lower), log(bounds$upper)))
  }
  # the draw can round onto a bound, or (log scale) just outside it
  min(max(value, bounds$lower), bounds$upper)
}
