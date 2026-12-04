#' @title Improper Jeffreys priors
#'
#' @description \code{prior_jeffreys} creates the improper Jeffreys prior of a
#' location parameter, \eqn{p(\mu) = 1} on the real line, or of a scale
#' parameter, \eqn{p(\sigma) = 1 / \sigma} on \eqn{(0, \infty)}. Both are
#' unnormalized kernels: nothing is truncated, approximated by a proper
#' stand-in, or reparameterized.
#'
#' @param type \code{"location"} or \code{"scale"}; there is no default.
#' @inheritParams prior
#'
#' @details
#' **Where the priors can be used.** A plain scalar parameter of a
#' \code{prior_list} (both types) and the intercept of a formula
#' (\code{type = "location"} only). They may also be the multiplier of other
#' priors: \code{attr(prior, "multiply_by") <- "sigma"} with an improper
#' \code{sigma} is the JZS regression prior. Every other place is refused
#' before JAGS runs with a condition of class
#' \code{BayesTools_prior_improper_unsupported} (fields \code{parameter} and
#' \code{reason}): a component or the inclusion prior of
#' [prior_spike_and_slab()] or [prior_mixture()] (a closed gate draws from the
#' prior), the distribution or a parameter of another prior (also a factor,
#' R-squared, regularized, ordered, PET/PEESE or weight-function prior, and the
#' weights or inclusion of a variance allocation), a prior with a
#' \code{multiply_by} attribute of its own, a random-effect SD or correlation,
#' a parameter as or below the SD source of a random effect (an SD that a
#' random-effect block, variance allocation or SD component takes through
#' [random_sd_source()] from the parameter or from a deterministic node computed
#' from it; [JAGS_fit()] refuses it once the formula priors and prior relations
#' are combined: use a proper prior, or express the SD in units of the residual
#' SD with a proper SD prior whose \code{multiply_by} attribute names it), a
#' formula term other than the intercept, and a
#' formula without rows. A parameter without observed data below it in the
#' compiled JAGS model (directly, through deterministic nodes, or through
#' unobserved stochastic nodes; sampler markers do not count) has an improper
#' posterior: [JAGS_fit()] stops with the same class when JAGS compiles or
#' samples the model.
#'
#' **Initial values.** JAGS cannot draw a starting value from an improper
#' prior, so the prior attribute \code{init_range} is required:
#' \code{attr(prior, "init_range") <- c(lower, upper)} with finite bounds
#' inside the support (\code{lower > 0} for the scale type). The initial value
#' is drawn from the kernel restricted to the range: uniformly for the
#' location type and log-uniformly for the scale type (equal bounds fix the
#' start). A missing or invalid range is refused with
#' \code{BayesTools_init_range_invalid}. A good range covers the plausible
#' values of the parameter, for example the mean of the outcome plus or minus
#' a few standard errors, and a range around its standard deviation.
#'
#' **What works.** \code{print()}, \code{format()}, \code{range()} (the
#' support), \code{pdf()}, which returns the unnormalized kernel (\code{1} and
#' \code{1 / x}, \code{0} outside the support), \code{lpdf()}, which returns
#' its logarithm (\code{0} and \code{-log(x)}, \code{-Inf} outside the
#' support), fitting with [JAGS_fit()], and marginal likelihoods with
#' [JAGS_bridgesampling()], where the log prior enters through the kernel.
#' Operations that need a normalized prior (random draws, distribution and
#' quantile functions, moments, prior plots and densities, prior density
#' ordinates, prior draws of a fit) stop with a condition of class
#' \code{BayesTools_prior_improper} (fields \code{prior} and
#' \code{operation}). A posterior plot with \code{prior = TRUE} warns that the
#' prior curve is unavailable and shows the posterior. Hypotheses whose
#' quantity depends on a parameter with an improper prior stop with
#' \code{BayesTools_hypothesis_improper_prior} (see [hypothesis_BF()]). All
#' four classes inherit from \code{BayesTools_improper_prior}.
#'
#' **Posterior propriety is the caller's responsibility.** BayesTools does not
#' know the likelihood of a user-written model and does not check it. The
#' intercept-only Gaussian model with the location and scale priors has a
#' proper posterior when there are at least two observations that are not all
#' equal. With coefficients, propriety depends on the coefficient prior and
#' the design. Where the model fits the outcome exactly (an outcome in the
#' span of the design), a heavy-tailed coefficient prior in units of
#' \code{sigma} (\code{multiply_by = "sigma"}) can give an improper posterior:
#' with the three observations \code{x = y = c(-1, 0, 1)}, a flat intercept, a
#' Jeffreys \code{sigma} and a standard Cauchy slope in units of \code{sigma}
#' (the JZS prior of one slope), the posterior integral diverges
#' logarithmically as \code{sigma} approaches zero. With two observations, or
#' with a \eqn{t_3} slope, the same exact fit has a proper posterior. Check
#' the conditions for the model and data at hand; a non-Gaussian likelihood
#' needs its own argument.
#'
#' **Marginal likelihoods.** The marginal likelihood of a model with these
#' priors is the integral of the likelihood times the kernels: it is defined
#' only up to the constant the improper priors share. It can be compared only
#' between models that carry the same improper priors on the same parameters.
#' The marginal-likelihood object records them in its \code{improper_priors}
#' field, and BayesTools functions that combine marginal likelihoods of
#' several models refuse sets with different improper priors (class
#' \code{BayesTools_improper_prior_mismatch}).
#'
#' @examples
#' mu    <- prior_jeffreys("location")
#' sigma <- prior_jeffreys("scale")
#' attr(mu, "init_range")    <- c(-1, 1)
#' attr(sigma, "init_range") <- c(0.5, 2)
#' mu
#' lpdf(sigma, c(0.5, 1, 2))
#'
#' @return An object of class \code{prior} and \code{prior.improper}.
#'
#' @seealso [prior()], [is.prior.improper()], [JAGS_fit()],
#'   [JAGS_bridgesampling()]
#' @export
prior_jeffreys <- function(type, prior_weights = 1){

  if(missing(type) || !is.character(type) || length(type) != 1L || is.na(type) ||
     !type %in% c("location", "scale")){
    stop("The 'type' argument is required and must be \"location\" or \"scale\".", call. = FALSE)
  }
  .check_prior_weight(prior_weights)

  structure(
    list(
      distribution  = "jeffreys",
      type          = type,
      parameters    = list(),
      truncation    = .bt_improper_support(type),
      prior_weights = prior_weights
    ),
    class = c("prior", "prior.improper")
  )
}

# The label of the improper priors in printed output, kept in one place.
.bt_improper_label <- "Jeffreys"

.bt_improper_support <- function(type){

  switch(
    type,
    "location" = list(lower = -Inf, upper = Inf),
    "scale"    = list(lower = 0,    upper = Inf)
  )
}

.bt_improper_type <- function(prior){

  type <- prior[["type"]]
  if(!is.character(type) || length(type) != 1L || !type %in% c("location", "scale")){
    stop("The improper prior is malformed: its 'type' must be \"location\" or \"scale\".", call. = FALSE)
  }
  type
}

# The JAGS distribution of the BayesTools module. The density ignores its
# argument; BayesTools writes the position of the prior in the prior list
# there, which the module's refusals of the node report, so that they name the
# parameter whatever names JAGS gives the node (.bt_improper_backend_stop()).
.bt_improper_jags_distribution <- function(prior, position = 0L){

  paste0("dbt_jeffreys_", .bt_improper_type(prior), "(", position, ")")
}

.bt_improper_format <- function(prior){

  paste0(.bt_improper_label, "(", .bt_improper_type(prior), ")")
}

# The unnormalized log kernel: 0 on the real line, -log(x) on (0, Inf), -Inf
# outside the support.
.bt_improper_lpdf <- function(prior, x){

  type <- .bt_improper_type(prior)
  out  <- rep(-Inf, length(x))
  if(identical(type, "location")){
    out[is.finite(x)] <- 0
  }else{
    inside <- is.finite(x) & x > 0
    out[inside] <- -log(x[inside])
  }
  out[is.na(x)] <- NA_real_
  out
}

# Operations that need a normalized prior.
.bt_prior_improper_stop <- function(prior, operation){

  stop(errorCondition(
    message   = paste0("The prior ", .bt_improper_format(prior), " is improper, so ",
                       operation, " is undefined."),
    class     = c("BayesTools_prior_improper", "BayesTools_improper_prior"),
    call      = NULL,
    prior     = prior,
    operation = operation
  ))
}

# Places where an improper prior is not admitted ('message' replaces the
# default message built from the reason).
.bt_prior_improper_unsupported_stop <- function(parameter, reason, message = NULL){

  stop(errorCondition(
    message   = if(!is.null(message)) message else
      paste0("The improper prior of '", parameter, "' is unsupported: ", reason, "."),
    class     = c("BayesTools_prior_improper_unsupported", "BayesTools_improper_prior",
                  "BayesTools_prior_input"),
    call      = NULL,
    parameter = parameter,
    reason    = reason
  ))
}

# Whether an improper prior is stored anywhere in x: x itself, a list element,
# or an attribute that holds a prior (an inclusion prior, a multiplier source).
.bt_contains_improper <- function(x, depth = 0L){

  if(depth > 50L || is.null(x) || is.function(x) || is.environment(x)){
    return(FALSE)
  }
  if(is.prior.improper(x)){
    return(TRUE)
  }
  attributes_x <- attributes(x)
  for(name in setdiff(names(attributes_x), c("names", "class", "dim", "dimnames", "row.names"))){
    value <- attributes_x[[name]]
    if(is.list(value) && .bt_contains_improper(value, depth + 1L)){
      return(TRUE)
    }
  }
  if(is.list(x)){
    for(element in x){
      if(.bt_contains_improper(element, depth + 1L)){
        return(TRUE)
      }
    }
  }
  FALSE
}

# Refuses an improper prior nested in a container (a constructor argument or a
# prior-list entry that is not itself the improper prior).
.bt_refuse_nested_improper <- function(x, parameter, container, reason = NULL){

  if(.bt_contains_improper(x)){
    .bt_prior_improper_unsupported_stop(
      parameter,
      if(!is.null(reason)) reason else
        paste0("an improper prior cannot be part of ", container,
               "; it is admitted only as a plain scalar parameter of 'prior_list' ",
               "and as the intercept of a formula")
    )
  }
  invisible(TRUE)
}

# Random-effect SDs and correlations are a settled restriction: they take
# only proper priors. The refusal claims nothing about the posterior.
.bt_refuse_random_improper <- function(x, parameter){

  .bt_refuse_nested_improper(
    x, parameter, "a random-effect prior",
    reason = "a random-effect SD or correlation needs a proper prior"
  )
}

# The same restriction for the SD that a random-effect block, variance
# allocation or SD component takes from the model through random_sd_source():
# checked once the formula priors are combined with the model's prior list
# and the model text holds the user's, the formula and the prior relations
# (JAGS_fit(), before the sampler markers). A source is refused when it has
# an improper prior in the combined prior list, or when it is a deterministic
# node whose deterministic ancestors (followed by base name through '<-'
# relations only) include one ('taurow[i] <- tau', the output of another
# formula). A stochastic relation ends the walk: a proper prior with an
# improper hyperparameter is not decided here.
.bt_check_improper_random_sd_sources <- function(formula_design, prior_list, model_text){

  improper <- names(prior_list)[vapply(prior_list, is.prior.improper, logical(1))]
  if(length(improper) == 0L || length(formula_design) == 0L){
    return(invisible(TRUE))
  }
  sources <- unique(unlist(lapply(formula_design, function(design){
    .bt_random_external_sd_source_names(list(design[["random_effects"]], design[["random_allocations"]]))
  }), use.names = FALSE))
  if(length(sources) == 0L){
    return(invisible(TRUE))
  }
  graph <- .bt_jags_syntax_graph(model_text)
  for(source in unique(.bt_jags_parameter_base(sources))){
    if(source %in% improper){
      .bt_refuse_random_sd_source(source, source)
    }
    visited  <- character()
    frontier <- intersect(source, names(graph$deterministic))
    while(length(frontier) > 0L){
      visited <- c(visited, frontier)
      parents <- unique(unlist(graph$deterministic[frontier], use.names = FALSE))
      hit <- intersect(parents, improper)
      if(length(hit) > 0L){
        .bt_refuse_random_sd_source(hit[[1L]], source)
      }
      frontier <- setdiff(intersect(parents, names(graph$deterministic)), visited)
    }
  }
  invisible(TRUE)
}

.bt_refuse_random_sd_source <- function(parameter, source){

  reason <- paste0(
    "not supported ", if(identical(parameter, source)) "as" else "below", " the SD source '", source,
    "' of a random effect; use a proper prior, or express the SD in units of the residual SD ",
    "with a proper SD prior whose 'multiply_by' attribute names it"
  )
  .bt_prior_improper_unsupported_stop(
    parameter, reason, message = paste0("The improper prior of '", parameter, "' is ", reason, ".")
  )
}

# The names of the external SD sources stored anywhere in the random-effect
# records of a formula design (block bindings, per-column sources, allocation
# roots).
.bt_random_external_sd_source_names <- function(x, depth = 0L){

  if(depth > 50L || !is.list(x)){
    return(character())
  }
  if(identical(x[["kind"]], "external") && is.character(x[["name"]]) && length(x[["name"]]) == 1L){
    return(x[["name"]])
  }
  unique(unlist(lapply(unclass(x), .bt_random_external_sd_source_names, depth = depth + 1L), use.names = FALSE))
}

.bt_improper_gate_reason <- paste0(
  "an improper prior cannot be a component or the inclusion prior of a spike-and-slab or ",
  "mixture prior, because a closed gate draws the parameter from its prior")

# The checks of an improper prior at its own place: no 'multiply_by' of its
# own (it may be the multiplier of other priors).
.bt_check_improper_entry <- function(prior, parameter){

  if(!is.null(attr(prior, "multiply_by", exact = TRUE))){
    .bt_prior_improper_unsupported_stop(
      parameter,
      paste0("a 'multiply_by' attribute on an improper prior would make it the prior ",
             "of a product; remove the attribute (an improper prior may be the ",
             "multiplier of other priors)")
    )
  }
  invisible(TRUE)
}

# The improper priors of a prior list: each entry is either an improper prior
# at its own place, or a prior that holds none.
.bt_check_improper_prior_list <- function(prior_list){

  for(i in seq_along(prior_list)){
    parameter <- names(prior_list)[i]
    if(is.prior.improper(prior_list[[i]])){
      .bt_check_improper_entry(prior_list[[i]], parameter)
    }else{
      .bt_refuse_nested_improper(prior_list[[i]], parameter,
                                 .bt_improper_container_name(prior_list[[i]]))
    }
  }
  invisible(TRUE)
}

# A formula admits an improper prior only on its intercept, of the location
# type, and only when the intercept has data below it (a formula with rows).
.bt_check_improper_formula_prior_list <- function(prior_list, parameter, data, formula){

  for(i in seq_along(prior_list)){
    name  <- names(prior_list)[i]
    prior <- prior_list[[i]]
    node  <- paste0(parameter, "_", name)
    if(identical(name, "intercept") && is.prior.improper(prior)){
      if(!identical(.bt_improper_type(prior), "location")){
        .bt_prior_improper_unsupported_stop(
          node, "a formula intercept admits only the improper location prior prior_jeffreys(\"location\")")
      }
      if(isTRUE(attr(formula, "log(intercept)"))){
        .bt_prior_improper_unsupported_stop(
          node, "the intercept of a 'log(intercept)' formula is positive; use a proper prior")
      }
      .bt_check_improper_entry(prior, node)
      .JAGS_init_range_improper_bounds(prior, node)
      if(is.data.frame(data) && nrow(data) == 0L){
        .bt_prior_improper_unsupported_stop(
          node, "an improper intercept needs a formula with rows")
      }
    }else if(!.JAGS_formula_is_lazy_default_prior(prior)){
      .bt_refuse_formula_term_improper(prior, name, node)
    }
  }
  invisible(TRUE)
}

.bt_refuse_formula_term_improper <- function(prior, name, node = name){

  .bt_refuse_nested_improper(
    prior, node, "a formula term",
    reason = if(identical(name, "intercept")) "the intercept admits the improper prior only on its own" else
      paste0("an improper prior is admitted on the formula intercept only, not on the term '", name, "'")
  )
}

.bt_improper_container_name <- function(prior){

  if(is.prior.spike_and_slab(prior)) "a spike-and-slab prior" else
    if(is.prior.mixture(prior)) "a mixture prior" else
    if(is.prior.R2(prior) || is.prior.R2_budget(prior)) "an R-squared prior" else
    if(is.prior.regularized(prior) || is.prior.regularized_term(prior)) "a regularized prior" else
    if(is.prior.ordered(prior)) "an ordered prior" else
    if(is.prior.factor(prior)) "a factor prior" else
    if(is.prior.weightfunction(prior) || is_prior_phacking(prior) || is_prior_bias(prior) ||
       is.prior.PET(prior) || is.prior.PEESE(prior)) "a publication-bias prior" else
    "another prior"
}

# Fitting and prior laws -------------------------------------------------------

# Marks the prior density of a column of posterior draws as unavailable
# because its prior is improper.
.bt_improper_mark_prior_density <- function(samples, column, prior){

  .bt_formula_measure_mark(
    samples, column, "prior_density",
    reason  = paste0("the prior ", .bt_improper_format(prior), " is improper"),
    cause   = "improper_prior",
    sources = column
  )
}

# The improper priors that the rows of a weight matrix read.
.bt_formula_improper_sources <- function(prior_list, weights){

  if(!any(vapply(prior_list, is.prior.improper, logical(1)))){
    return(character())
  }
  unique(unlist(lapply(seq_len(nrow(weights)), function(row){
    .prior_linear_improper_sources(prior_list, weights[row, ])
  }), use.names = FALSE))
}

# The refusal of the prior law of a combination that reads an improper prior
# (.prior_linear_improper_sources()): an improper prior has no normalized law,
# so neither has a combination with it.
.bt_refuse_improper_density <- function(prior_list, weights){

  sources <- .prior_linear_improper_sources(prior_list, weights)
  if(length(sources) == 0L){
    return(invisible(TRUE))
  }
  detail <- .bt_improper_sources_text(sources)
  .bt_formula_density_stop(
    paste0(toupper(substr(detail, 1L, 1L)), substring(detail, 2L), ", so the prior density is unavailable."),
    sources = sources,
    reason  = "improper_prior",
    detail  = detail,
    improper_priors = .bt_improper_signature(prior_list[sources]),
    prior   = prior_list[[sources[[1L]]]]
  )
}

# The rows of a weight matrix that have no atoms because of an improper
# location prior: a nonzero weight on a parameter with the flat prior that no
# other weighted prior reads (as its multiplier or in an expression). Such a
# row is the sum of a parameter with a continuous (flat) law and of terms
# independent of it, so its posterior has no atoms and the real line as its
# support, whatever the other terms are.
.bt_formula_improper_continuous_rows <- function(prior_list, weights){

  rows <- rep(FALSE, nrow(weights))
  flat <- names(prior_list)[vapply(prior_list, function(prior){
    is.prior.improper(prior) && identical(.bt_improper_type(prior), "location")
  }, logical(1))]
  flat <- intersect(flat, colnames(weights))
  if(length(flat) == 0L){
    return(rows)
  }
  others <- setdiff(names(prior_list), flat)
  readers <- vapply(prior_list[others], function(prior){
    multiplier <- attr(prior, "multiply_by", exact = TRUE)
    (is.character(multiplier) && any(multiplier %in% flat)) ||
      isTRUE(tryCatch(.bt_prior_has_expression(prior), error = function(e) TRUE))
  }, logical(1))
  if(any(readers)){
    return(rows)
  }
  rowSums(weights[, flat, drop = FALSE] != 0) > 0
}

# "the prior of 'a' is improper" / "the priors of 'a' and 'b' are improper"
.bt_improper_sources_text <- function(sources){

  if(length(sources) == 1L){
    paste0("the prior of '", sources, "' is improper")
  }else{
    paste0("the priors of ", paste0("'", sources, "'", collapse = " and "), " are improper")
  }
}

# An improper prior without observed data below it has an improper posterior.
# Whether data depend on a node is a property of the compiled JAGS graph, so
# JAGS decides it: the check of the BayesTools module refuses a node that
# JAGS would sample although only sampler markers are below it
# (src/samplers/BTImproperCheck.cc), and JAGS samples a node without any
# observed descendant from its prior, which the Jeffreys distributions refuse
# (.bt_rjags_improper_sample_catch()). Both refusals stop the fit as an
# unsupported improper prior that names the parameter: the argument of the
# node, which both report, is the position of its prior in the prior list
# (.bt_improper_jags_distribution()). JAGS may name the node by another
# variable that aliases it ('a[1] <- mu').
.bt_improper_uninformed_message <- "BayesTools: no observed data depend on this node, which has an improper prior"

.bt_improper_backend_stop <- function(condition, prior_list){

  message <- if(inherits(condition, "error")) conditionMessage(condition) else ""
  if(!inherits(condition, "BayesTools_jags_improper_sample") &&
     !grepl(.bt_improper_uninformed_message, message, fixed = TRUE)){
    return(invisible(FALSE))
  }
  argument <- regmatches(message, regexec("\\(argument ([^)]+)\\)", message))[[1L]]
  position <- suppressWarnings(as.numeric(argument[2L]))
  if(length(position) != 1L || !is.finite(position) || position != round(position) ||
     position < 1 || position > length(prior_list) || !is.prior.improper(prior_list[[position]])){
    return(invisible(FALSE))
  }
  .bt_prior_improper_unsupported_stop(names(prior_list)[position],
                                      "no data depend on the parameter, so its posterior is improper")
}

# The improper priors of a model's prior list as the marginal-likelihood
# signature: a character vector of types named by parameter, sorted by name;
# NULL without improper priors.
.bt_improper_signature <- function(prior_list){

  if(length(prior_list) == 0L){
    return(NULL)
  }
  improper <- vapply(prior_list, is.prior.improper, logical(1))
  if(!any(improper)){
    return(NULL)
  }
  types <- vapply(prior_list[improper], .bt_improper_type, character(1))
  names(types) <- names(prior_list)[improper]
  types[order(names(types), method = "radix")]
}

# The signature of a bridge result: the union of the improper priors of its
# prior lists and of the fit's own prior list. A fit drawn under an improper
# prior carries it whatever the callback evaluates (a supplied prior that
# differs from the fitted one was refused before).
.bt_JAGS_bridge_improper_signature <- function(prior_list, fit){

  fitted    <- attr(fit, "prior_list", exact = TRUE)
  signature <- c(.bt_improper_signature(prior_list),
                 if(is.list(fitted)) .bt_improper_signature(fitted))
  if(length(signature) == 0L){
    return(NULL)
  }
  signature <- signature[!duplicated(names(signature))]
  signature[order(names(signature), method = "radix")]
}

# Marginal likelihoods ---------------------------------------------------------

.bt_check_improper_signature <- function(x, name = "improper_priors"){

  if(is.null(x)){
    return(invisible(NULL))
  }
  if(!is.character(x) || length(x) == 0L || is.null(names(x)) || anyNA(x) ||
     any(!nzchar(names(x))) || anyDuplicated(names(x)) ||
     !all(x %in% c("location", "scale"))){
    stop("'", name, "' must be a character vector of \"location\" and \"scale\" ",
         "named by distinct model parameters.", call. = FALSE)
  }
  x[order(names(x), method = "radix")]
}

# Marginal likelihoods of several models are comparable only when they carry
# identical improper priors (same parameters, same types); a model without
# improper priors against one with some is a mismatch.
.bt_check_improper_marglik_set <- function(margliks, used = rep(TRUE, length(margliks))){

  signatures <- lapply(margliks, function(marglik) .bt_marglik_improper(marglik))
  checked    <- which(used)
  if(length(checked) < 2L){
    return(invisible(TRUE))
  }
  reference <- signatures[[checked[[1L]]]]
  same <- vapply(signatures[checked], identical, logical(1), y = reference)
  if(all(same)){
    return(invisible(TRUE))
  }
  describe <- vapply(checked, function(i){
    signature <- signatures[[i]]
    paste0("model ", i, ": ", if(is.null(signature)) "none" else
      paste0(names(signature), " ", .bt_improper_label, "(", signature, ")", collapse = ", "))
  }, character(1))
  stop(errorCondition(
    message = paste0(
      "The marginal likelihoods cannot be compared because the models carry different improper ",
      "priors (", paste(describe, collapse = "; "), "). A marginal likelihood under improper ",
      "priors is defined only up to the constant they share. Compare only models with the same ",
      "improper priors on the same parameters."
    ),
    class      = c("BayesTools_improper_prior_mismatch", "BayesTools_improper_prior"),
    call       = NULL,
    models     = checked,
    signatures = signatures[checked]
  ))
}

# Hypotheses -------------------------------------------------------------------
#
# A statement whose quantity depends on a parameter with an improper prior is
# undefined (its prior probabilities and ordinates are). The dependence is the
# set the prior law of the quantity reads (.prior_linear_improper_sources(),
# the measure declarations of posterior draws): the refusals of those laws
# for an improper prior stop as this condition, with the statement.
# 'index' holds the positions of the statements among those of the request
# that raised it, which the entry points map to the statements as submitted
# (.hypothesis_improper_restate()).
.bt_hypothesis_improper_stop <- function(statement, parameters, index = NULL){

  parameters <- unique(parameters[!is.na(parameters) & nzchar(parameters)])
  stop(errorCondition(
    message    = paste0(
      "The hypothesis '", paste(statement, collapse = "', '"), "' is undefined because ",
      if(length(parameters) > 1L) paste0("the priors of ", paste0("'", parameters, "'", collapse = " and "), " are improper.") else
      if(length(parameters) == 1L) paste0("the prior of '", parameters, "' is improper.") else
        "the prior of a parameter it depends on is improper."
    ),
    class      = c("BayesTools_hypothesis_improper_prior", "BayesTools_improper_prior"),
    call       = NULL,
    statement  = statement,
    parameters = parameters,
    statement_index = if(!is.null(index)) as.integer(index)
  ))
}

# One refusal for the refusals of several statements of a request
# ('refusals', conditions of .bt_hypothesis_improper_stop() with indices):
# every refused statement of 'submitted', in the order of the request.
.bt_hypothesis_improper_stop_all <- function(refusals, submitted){

  if(length(refusals) == 0L){
    return(invisible(TRUE))
  }
  index <- sort(unique(unlist(lapply(refusals, `[[`, "statement_index"), use.names = FALSE)))
  .bt_hypothesis_improper_stop(submitted[index],
                               unlist(lapply(refusals, `[[`, "parameters"), use.names = FALSE), index)
}

# The parameters with improper priors that a refused prior law names.
.bt_hypothesis_improper_parameters <- function(condition){

  if(!is.null(condition[["improper_priors"]])) return(names(condition[["improper_priors"]]))
  # a declared measure refusal carries the parameters it declares
  if(!is.null(condition[["sources"]])) return(as.character(condition[["sources"]]))
  if(!is.null(condition[["target"]])) return(as.character(condition[["target"]]))
  character()
}

# The refusal of the prior law of posterior draws that reads an improper prior
# (a declared 'measure_unavailable' entry with cause 'improper_prior'); other
# declarations pass.
.bt_improper_measure_check <- function(x){

  tryCatch(
    .bt_formula_measure_check(x, "prior_density"),
    BayesTools_formula_measure_unavailable = function(condition){
      if(identical(condition[["reason"]], "improper_prior")) stop(condition)
      invisible(TRUE)
    }
  )
}

.bt_hypothesis_improper_catch <- function(expr, statement, index = NULL){

  tryCatch(
    expr,
    BayesTools_formula_measure_unavailable = function(condition){
      if(!identical(condition[["reason"]], "improper_prior")) stop(condition)
      .bt_hypothesis_improper_stop(statement, .bt_hypothesis_improper_parameters(condition), index)
    },
    BayesTools_prior_improper = function(condition){
      .bt_hypothesis_improper_stop(statement, character(), index)
    }
  )
}

# The value of 'expr', or the refusal of its statements by an improper prior
# (returned, so that the caller collects the refusals of every statement). A
# refusal raised while evaluating them is a refusal of these statements.
.bt_hypothesis_improper_try <- function(expr, statement, index){

  tryCatch(.bt_hypothesis_improper_catch(expr, statement, index),
           BayesTools_hypothesis_improper_prior = function(condition){
             condition[["statement"]] <- statement
             condition[["statement_index"]] <- as.integer(index)
             condition
           })
}

# The prior draws of a hypothesis never come from an improper prior: the
# entries are left out of a selection (the statement does not depend on them,
# or its prior law refused it before), and their columns are NA.
.bt_hypothesis_drop_improper <- function(selection){

  prior_list <- selection[["prior_list"]]
  improper <- vapply(prior_list, is.prior.improper, logical(1))
  if(!any(improper)){
    return(selection)
  }
  dropped <- names(prior_list)[improper]
  # the priors the target's columns depend on (not a whole-list fallback):
  # the hypothesis depends on an improper prior
  if(isFALSE(selection[["whole"]])){
    detail <- .bt_improper_sources_text(dropped)
    .bt_formula_density_stop(
      paste0(toupper(substr(detail, 1L, 1L)), substring(detail, 2L), ", so the prior draws are unavailable."),
      sources = dropped, reason = "improper_prior",
      detail = detail,
      improper_priors = .bt_improper_signature(prior_list[improper]),
      prior = prior_list[improper][[1L]], operation = "prior draws"
    )
  }
  selection[["prior_list"]] <- prior_list[!improper]
  selection[["omitted"]] <- c(selection[["omitted"]], dropped)
  selection[["omitted_columns"]] <- unique(c(selection[["omitted_columns"]], dropped))
  selection[["column_names"]] <- setdiff(selection[["column_names"]], dropped)
  selection
}
