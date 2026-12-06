# Internal random-effect parameterization policy helpers.

.bt_random_effect_auto_parameterization_policy <- function(){

  list(
    max_columns = 8L,
    min_effective_n = 5,
    min_rcond = 1e-4
  )
}

.bt_random_effect_parameterization_requested <- function(block_prior){

  parameterization <- block_prior$parameterization
  if(is.null(parameterization)){
    parameterization <- "noncentered"
  }
  check_char(
    parameterization,
    "parameterization",
    allow_values = c("noncentered", "centered", "mean_centered", "auto"),
    allow_NA = FALSE
  )

  parameterization
}

.bt_random_effect_prior_has_zero_atom <- function(prior){

  if(is.null(prior) || is.prior.none(prior)){
    return(FALSE)
  }
  if(is.prior.point(prior)){
    location <- prior$parameters[["location"]]
    # An expression location is evaluated from other parameters: its value is
    # unknown here, so a zero atom cannot be excluded.
    if(is.expression(location)){
      return(TRUE)
    }
    return(length(location) == 1L && !is.na(location) && location == 0)
  }
  if(is.prior.spike_and_slab(prior) || is.prior.mixture(prior)){
    return(any(vapply(prior, .bt_random_effect_prior_has_zero_atom, logical(1))))
  }
  if(is.prior.ordered(prior)){
    if(.bt_random_effect_prior_has_zero_atom(prior$total)){
      return(TRUE)
    }
    allocation <- prior$allocation
    return(
      is.list(allocation) && identical(allocation$type, "fixed") &&
        any(allocation$weights == 0)
    )
  }

  FALSE
}

.bt_random_effect_centered_eligibility <- function(block_prior, prior_list,
                                                   sd_binding,
                                                   row_indexed_external_sd){

  if(isTRUE(row_indexed_external_sd)){
    return(list(ok = FALSE, reason = "row-indexed external SD source"))
  }
  if(!is.null(block_prior$sd_source) ||
     .bt_random_sd_binding_has_external_source(sd_binding)){
    return(list(ok = FALSE, reason = "external SD source without a positive-support contract"))
  }
  binding_sources <- if(is.null(sd_binding)){
    list()
  }else{
    c(list(sd_binding$source), sd_binding$sources_by_column)
  }
  binding_sources <- binding_sources[!vapply(binding_sources, is.null, logical(1))]
  binding_priors <- lapply(binding_sources, function(source) source$prior)
  binding_priors <- binding_priors[!vapply(binding_priors, is.null, logical(1))]
  scale_priors <- c(prior_list, binding_priors)
  if(any(vapply(scale_priors, .bt_random_effect_prior_has_zero_atom, logical(1)))){
    return(list(ok = FALSE, reason = "SD prior with an atom at zero"))
  }
  if(!is.null(sd_binding)){
    factors <- c(
      sd_binding$factors,
      unlist(sd_binding$factors_by_column, recursive = FALSE)
    )
    factor_inclusion <- any(vapply(factors, function(factor){
      is.list(factor) && !is.null(factor$inclusion_name)
    }, logical(1)))
    allocations <- sd_binding$allocations
    allocation_inclusion <- any(vapply(allocations, function(allocation){
      is.list(allocation) && length(allocation$inclusion) > 0L
    }, logical(1)))
    if(factor_inclusion || allocation_inclusion){
      return(list(ok = FALSE, reason = "variance-allocation inclusion gate"))
    }
  }

  list(ok = TRUE, reason = "strictly nondegenerate random-effect scales")
}

# Structure-specific contracts of the centered compilers: a centered CAR block
# needs one SD prior whose support endpoints give a finite positive JAGS
# precision, and a known group covariance with several random-effect columns
# is compiled only noncentered.
.bt_random_effect_centered_structure_eligibility <- function(structure,
                                                             prior_list,
                                                             n_columns,
                                                             group_covariance = NULL){

  if(!is.null(group_covariance) && n_columns > 1L){
    return(list(
      ok = FALSE,
      reason = paste0(
        "known group covariance with multiple random-effect columns ",
        "requires the exact noncentered parameterization"
      )
    ))
  }
  if(identical(structure, "car")){
    car_reason <- .bt_random_effect_centered_car_sd_reason(prior_list)
    if(!is.null(car_reason)){
      return(list(ok = FALSE, reason = car_reason))
    }
  }

  list(ok = TRUE, reason = "structure supports centered parameterization")
}

# Mirrors the centered CAR compiler checks of the SD support; returns NULL
# when both support endpoints give a finite positive initial JAGS precision.
.bt_random_effect_centered_car_sd_reason <- function(prior_list){

  if(length(prior_list) != 1L){
    return(paste0(
      "centered CAR requires one prior-owned block SD prior, which a ",
      "variance allocation does not provide"
    ))
  }
  support <- .posterior_support_from_prior(prior_list[[1L]])
  if(is.null(support) || !is.numeric(support$bounds) ||
     length(support$bounds) != 2L || anyNA(support$bounds)){
    return("centered CAR SD prior does not expose support bounds")
  }
  bounds <- c(lower = support$bounds[[1L]], upper = support$bounds[[2L]])
  if(bounds[["lower"]] < 0 || bounds[["upper"]] <= 0 ||
     bounds[["lower"]] > bounds[["upper"]]){
    return("centered CAR SD prior does not have valid non-negative SD support")
  }
  initial_precision <- bounds^-2
  invalid <- !is.finite(initial_precision) | initial_precision <= 0
  if(any(invalid)){
    endpoint <- which(invalid)[1L]
    return(paste0(
      "centered CAR SD prior has an unrepresentable initial JAGS precision ",
      "at the ", names(bounds)[endpoint], " centered SD support ",
      format(bounds[[endpoint]], digits = 17, scientific = TRUE),
      "; its support must be bounded away from zero and infinity"
    ))
  }

  NULL
}

.bt_random_effect_auto_centered_design <- function(model_matrix, group_map,
                                                   n_groups = max(group_map),
                                                   max_columns = .bt_random_effect_auto_parameterization_policy()$max_columns,
                                                   min_effective_n = .bt_random_effect_auto_parameterization_policy()$min_effective_n,
                                                   min_rcond = .bt_random_effect_auto_parameterization_policy()$min_rcond){

  K <- ncol(model_matrix)
  if(K > max_columns){
    return(list(ok = FALSE, reason = paste0("more than ", max_columns, " columns")))
  }

  observed_groups <- sort(unique(as.integer(group_map)))
  if(!identical(observed_groups, seq_len(as.integer(n_groups)))){
    return(list(ok = FALSE, reason = "one or more grouping levels are unobserved"))
  }

  # The rows of every group, found once (a scan of all rows per group is
  # quadratic in the number of groups).
  rows_by_group <- split(
    seq_len(nrow(model_matrix)),
    factor(group_map, levels = observed_groups)
  )
  for(group in observed_groups){
    X <- model_matrix[rows_by_group[[group]], , drop = FALSE]
    column_scale <- apply(abs(X), 2L, max)
    X_scaled <- sweep(X, 2L, ifelse(column_scale > 0, column_scale, 1), "/")
    squared <- colSums(X_scaled^2)
    fourth  <- colSums(X_scaled^4)
    effective_n <- ifelse(fourth > 0, squared^2 / fourth, 0)
    if(any(!is.finite(effective_n)) || any(effective_n < min_effective_n)){
      return(list(ok = FALSE, reason = "insufficient within-group information"))
    }
    if(K > 1L){
      X_normalized <- sweep(X_scaled, 2L, sqrt(squared), "/")
      condition <- rcond(crossprod(X_normalized))
      if(!is.finite(condition) || condition < min_rcond){
        return(list(ok = FALSE, reason = "rank-deficient or ill-conditioned within-group design"))
      }
    }
  }

  list(
    ok = TRUE,
    reason = "within-group replication and conditioning favor centered parameterization"
  )
}

# 'mean_centering_default': the block's "mean_centered" request is the
# top-level default of prior_random() (.bt_random_mean_centering_default()),
# which compiles a block that cannot be mean-centered noncentered and records
# why; an explicit random_block() request is refused there instead.
# 'mean_centering_fallback': the reason such a block cannot be mean-centered
# when the reason is found outside this function (a budget-owned SD fixed at
# zero, or nothing for the block to absorb; .bt_random_effect_mean_fallbacks()).
.bt_random_effect_resolve_parameterization <- function(block_prior, prior_list,
                                                       sd_binding,
                                                       row_indexed_external_sd,
                                                       model_matrix, group_map,
                                                       n_groups = max(group_map),
                                                       compile_mode,
                                                       block_name = NULL,
                                                       structure = NULL,
                                                       group_covariance = NULL,
                                                       mean_centering_default = FALSE,
                                                       mean_centering_fallback = NULL){

  requested <- .bt_random_effect_parameterization_requested(block_prior)
  policy <- .bt_random_effect_auto_parameterization_policy()
  if(!identical(compile_mode, "sampled")){
    if(identical(requested, "mean_centered") && !isTRUE(mean_centering_default)){
      stop("Mean-centered parameterization is unavailable for marginalized random-effect blocks.",
           call. = FALSE)
    }
    return(list(
      requested = requested,
      resolved = "marginalized",
      reason = "random effect is analytically marginalized",
      policy = policy
    ))
  }

  eligibility <- .bt_random_effect_centered_eligibility(
    block_prior = block_prior,
    prior_list = prior_list,
    sd_binding = sd_binding,
    row_indexed_external_sd = row_indexed_external_sd
  )
  if(identical(requested, "mean_centered") && isTRUE(mean_centering_default)){
    unavailable <- if(!is.null(mean_centering_fallback)){
      mean_centering_fallback
    }else if(!isTRUE(eligibility$ok)){
      eligibility$reason
    }else{
      .bt_random_effect_mean_centering_structure_reason(structure, group_covariance)
    }
    if(!is.null(unavailable)){
      return(list(requested = requested, resolved = "noncentered",
        reason = paste0("mean centering unavailable: ", unavailable), policy = policy))
    }
    return(list(requested = requested, resolved = "mean_centered",
      reason = .bt_random_effect_mean_default_reason, policy = policy))
  }
  if(identical(requested, "mean_centered")){
    if(!isTRUE(eligibility$ok)){
      stop("Mean-centered parameterization is unavailable for random-effect block '",
        block_name, "': ", eligibility$reason, ".", call. = FALSE)
    }
    return(list(requested = requested, resolved = "mean_centered",
      reason = "explicit hierarchical centering around absorbed fixed terms", policy = policy))
  }
  if(isTRUE(eligibility$ok) && !is.null(structure) &&
     requested %in% c("centered", "auto")){
    eligibility <- .bt_random_effect_centered_structure_eligibility(
      structure = structure,
      prior_list = prior_list,
      n_columns = ncol(model_matrix),
      group_covariance = group_covariance
    )
  }
  if(identical(requested, "centered") && !isTRUE(eligibility$ok)){
    block_label <- if(is.null(block_name)) "unknown" else block_name
    stop(
      "Centered parameterization is not available for random-effect block '",
      block_label, "': ", eligibility$reason, ".",
      call. = FALSE
    )
  }
  if(identical(requested, "noncentered")){
    return(list(
      requested = requested,
      resolved = "noncentered",
      reason = "explicit noncentered parameterization",
      policy = policy
    ))
  }
  if(identical(requested, "centered")){
    return(list(
      requested = requested,
      resolved = "centered",
      reason = "explicit centered parameterization",
      policy = policy
    ))
  }
  if(!isTRUE(eligibility$ok)){
    return(list(
      requested = requested,
      resolved = "noncentered",
      reason = eligibility$reason,
      policy = policy
    ))
  }

  design <- .bt_random_effect_auto_centered_design(
    model_matrix = model_matrix,
    group_map = group_map,
    n_groups = n_groups,
    max_columns = policy$max_columns,
    min_effective_n = policy$min_effective_n,
    min_rcond = policy$min_rcond
  )
  list(
    requested = requested,
    resolved = if(isTRUE(design$ok)) "centered" else "noncentered",
    reason = design$reason,
    policy = policy
  )
}

# The named 'multiply_by' multipliers of a block's SDs ('sd_multiply_by', one
# entry per column), split by what the prior of each among the priors of the
# model's parameters ('model_prior_list', which JAGS_fit() gives the formula
# compiler; .bt_random_effect_multiplier_prior()) says about zero
# (.bt_random_effect_multiplier_zero_mass()): list(zero = <the multipliers
# whose prior puts positive probability on zero, so that the effective SDs of
# the block can be exactly zero>, unknown = <those for which this is not
# established, also those without a prior: JAGS_formula() alone has none>,
# expression = <those of 'zero' whose only such atoms are points at an
# expression, which can be zero>).
.bt_random_effect_sd_multiplier_support <- function(sd_multiply_by, model_prior_list){

  multipliers <- unique(unlist(Filter(is.character, sd_multiply_by), use.names = FALSE))
  priors <- lapply(multipliers, .bt_random_effect_multiplier_prior, model_prior_list = model_prior_list)
  zero_mass <- vapply(priors, .bt_random_effect_multiplier_zero_mass, logical(1))
  expression <- vapply(priors, function(prior){
    identical(.bt_random_effect_multiplier_zero_atom(prior), "expression")
  }, logical(1))

  list(zero = multipliers[zero_mass %in% TRUE], unknown = multipliers[is.na(zero_mass)],
       expression = multipliers[zero_mass %in% TRUE & expression])
}

# The prior of the SD multiplier 'multiplier' among 'model_prior_list': the
# prior under its exact node name ("tau", "tau[2]"), or, for an element of a
# vector or factor parameter ("tau[2]" of a vector prior "tau"), the prior of
# that parameter, which stands for the marginal of the element
# (.bt_random_effect_multiplier_zero_atom()); NULL otherwise.
.bt_random_effect_multiplier_prior <- function(multiplier, model_prior_list){

  prior <- model_prior_list[[multiplier]]
  if(!is.null(prior) || !grepl("[", multiplier, fixed = TRUE)){
    return(prior)
  }
  prior <- model_prior_list[[.bt_jags_parameter_base(multiplier)]]
  if(is.prior.vector(prior) || .bt_prior_is_factor_family(prior)) prior
}

# The priors that the formulas of 'formula_prior_list' other than 'parameter'
# declare, named by the nodes their compilation gives them
# ("<formula>_<term>", the names of the 'prior_list' of their
# .bt_JAGS_formula_compile() outputs), so that the random-effect blocks of
# 'parameter' read the priors of SD multipliers that other formulas own (such
# as the intercept 'eta_intercept' of a formula for 'eta').
.bt_formula_declared_priors <- function(formula_prior_list, parameter){

  priors <- list()
  for(other in setdiff(names(formula_prior_list), parameter)){
    declared <- formula_prior_list[[other]]
    if(!is.list(declared) || is.prior(declared) || is.null(names(declared))){
      next
    }
    names(declared) <- paste0(other, "_", gsub(":", "__xXx__", names(declared)))
    priors <- c(priors, declared)
  }

  priors
}

# Whether the prior of an SD multiplier puts positive probability on zero,
# decided only from closed lists of priors whose JAGS law is known; anything
# not on a list is not established (NA):
# - FALSE (certainly no mass at zero): a continuous prior with numeric
#   parameters (.bt_random_effect_continuous_prior()); a point at a nonzero
#   number; an untruncated Bernoulli with probability 1; a spike and slab
#   whose slab is on this list and whose inclusion is certainly one (a point
#   at 1, or an untruncated Bernoulli with probability 1).
# - TRUE (certainly positive mass at zero): a point at 0; an untruncated
#   Bernoulli with a probability below 1; a spike and slab whose spike is a
#   point at 0 and whose inclusion is a point below 1, an untruncated
#   Bernoulli with a probability below 1, or a continuous prior.
# - TRUE also when the prior is otherwise not listed but can reach a
#   component that may be exactly zero (.bt_random_effect_multiplier_zero_atom():
#   a point at zero or at an expression, or a Bernoulli prior with zero in
#   its support, among the components of mixtures and spike-and-slab
#   priors and of the vector or factor prior of an element).
# - NA: everything else, such as no prior, prior_none(), continuous mixtures,
#   other expression parameters, continuous vector, factor, and ordered
#   priors, and a prior with its own multiplier.
# A location expression is not evaluated here: JAGS evaluates the emitted
# text, whose value can differ from R's (a constant that cancels to exactly
# zero in JAGS can be nonzero in R), so a point at an expression counts as one
# that can be zero.
.bt_random_effect_multiplier_zero_mass <- function(prior){

  listed <- .bt_random_effect_multiplier_zero_mass_listed(prior)
  if(is.na(listed) && !identical(.bt_random_effect_multiplier_zero_atom(prior), "none")){
    return(TRUE)
  }

  listed
}

# The closed lists of .bt_random_effect_multiplier_zero_mass().
.bt_random_effect_multiplier_zero_mass_listed <- function(prior){

  if(is.null(prior) || !is.null(attr(prior, "multiply_by", exact = TRUE))){
    return(NA)
  }
  if(.bt_random_effect_continuous_prior(prior)){
    return(FALSE)
  }
  point <- .bt_random_effect_point_location(prior)
  if(!is.null(point)){
    return(point == 0)
  }
  probability <- .bt_random_effect_bernoulli_probability(prior)
  if(!is.null(probability)){
    return(probability < 1)
  }
  if(is.prior.spike_and_slab(prior) && inherits(prior, "prior.simple_spike_and_slab")){
    components <- attr(prior, "components")
    spike <- prior[[which(components == "null")]]
    slab <- prior[[which(components == "alternative")]]
    inclusion <- .get_spike_and_slab_inclusion(prior)
    # the probability of the slab when it is a constant, or NA for a
    # continuous inclusion probability (below one with probability one)
    included <- if(.bt_random_effect_continuous_prior(inclusion)){
      NA_real_
    }else if(!is.null(attr(inclusion, "multiply_by", exact = TRUE))){
      NULL
    }else if(identical(class(inclusion), c("prior", "prior.simple", "prior.point")) &&
             is.numeric(inclusion$parameters[["location"]])){
      inclusion$parameters[["location"]]
    }else{
      .bt_random_effect_bernoulli_probability(inclusion)
    }
    if(is.null(included)){
      return(NA)
    }
    if(isTRUE(included == 1)){
      return(if(isFALSE(.bt_random_effect_multiplier_zero_mass(slab))) FALSE else NA)
    }
    spike_location <- if(identical(class(spike), c("prior", "prior.simple", "prior.point"))) spike$parameters[["location"]]
    if(is.numeric(spike_location) && isTRUE(spike_location == 0)){
      return(TRUE)
    }
  }

  NA
}

# Whether a component that 'prior' reaches with positive prior probability can
# be exactly zero, from the declared prior alone (no draws): "zero" when one
# is a point at zero or a Bernoulli prior with zero in its (truncated) support
# (.posterior_support_from_prior()), "expression" when the only such
# components are points whose location is an expression (not evaluated), and
# "none" otherwise. Mixtures are unwrapped into their components of positive
# weight (.posterior_support_positive_prior_indices()) and spike-and-slab
# priors into the spike and the slab that their inclusion can select
# (.get_spike_and_slab_inclusion_state()); a vector or factor prior stands for
# the marginal of its elements, whose point components share one location.
.bt_random_effect_multiplier_zero_atom <- function(prior){

  if(!is.prior(prior)){
    return("none")
  }
  combine <- function(kinds){
    if("zero" %in% kinds) "zero" else if("expression" %in% kinds) "expression" else "none"
  }
  if(is.prior.spike_and_slab(prior)){
    state <- .get_spike_and_slab_inclusion_state(prior)
    components <- attr(prior, "components", exact = TRUE)
    reachable <- c(if(!identical(state, 1)) which(components == "null"),
                   if(!identical(state, 0)) which(components == "alternative"))
    return(combine(vapply(unclass(prior)[reachable], .bt_random_effect_multiplier_zero_atom, character(1))))
  }
  if(is.prior.mixture(prior)){
    indices <- .posterior_support_positive_prior_indices(prior)
    return(combine(vapply(unclass(prior)[indices], .bt_random_effect_multiplier_zero_atom, character(1))))
  }
  if(is.prior.point(prior)){
    location <- prior$parameters[["location"]]
    if(!is.numeric(location)){
      return("expression")
    }
    return(if(isTRUE(any(location == 0))) "zero" else "none")
  }
  if(is.prior.discrete(prior)){
    support <- .posterior_support_from_prior(prior)
    return(if(!is.null(support) && 0 %in% support$points) "zero" else "none")
  }

  "none"
}

# The continuous families of prior(), whose untruncated or truncated laws have
# no point mass. In the backend these laws can still underflow to zero (in
# JAGS, 228 of 256 draws of a Gamma(0.0001, 1) are exactly 0), which no list
# can establish: the error of a fit that cannot start then names the
# mean-centered block (.bt_fit_error(), .bt_mean_centered_start_block()).
.bt_random_effect_continuous_families <- c(
  "normal", "laplace", "lognormal", "t", "gamma", "invgamma", "beta", "exp", "uniform", "moment", "invmoment"
)

# Whether 'prior' is a scalar prior() of a continuous family with numeric
# parameters and truncation (no other prior class, such as PET or factor).
.bt_random_effect_continuous_prior <- function(prior){

  identical(class(prior), c("prior", "prior.simple")) &&
    isTRUE(prior$distribution %in% .bt_random_effect_continuous_families) &&
    is.null(attr(prior, "multiply_by", exact = TRUE)) &&
    all(vapply(prior$parameters, is.numeric, logical(1))) &&
    all(vapply(prior$truncation, is.numeric, logical(1)))
}

# The numeric location of a scalar point prior(); NULL for any other prior or
# location, such as an expression (not evaluated: its value in JAGS can
# differ from its value in R).
.bt_random_effect_point_location <- function(prior){

  if(!identical(class(prior), c("prior", "prior.simple", "prior.point"))){
    return(NULL)
  }
  location <- prior$parameters[["location"]]
  if(is.numeric(location) && length(location) == 1L && !is.na(location)) location
}

# The numeric probability of an untruncated Bernoulli prior() (its truncation
# keeps both states), or NULL.
.bt_random_effect_bernoulli_probability <- function(prior){

  if(!identical(class(prior), c("prior", "prior.simple", "prior.discrete")) ||
     !identical(prior$distribution, "bernoulli") ||
     !is.null(attr(prior, "multiply_by", exact = TRUE))){
    return(NULL)
  }
  probability <- prior$parameters[["probability"]]
  truncation <- prior$truncation
  if(!is.numeric(probability) || length(probability) != 1L || is.na(probability) ||
     !is.numeric(truncation[["lower"]]) || !is.numeric(truncation[["upper"]]) ||
     !isTRUE(truncation[["lower"]] <= 0) || !isTRUE(truncation[["upper"]] >= 1)){
    return(NULL)
  }

  probability
}

# Why the top-level mean-centering default compiles a block noncentered whose
# SD multipliers 'multipliers' have a prior that puts positive probability on
# zero ('unknown' FALSE; those of 'expression' through a point at an
# expression), or for which this is not established ('unknown' TRUE).
.bt_random_effect_zero_sd_multipliers_reason <- function(multipliers, unknown = FALSE,
                                                        expression = character()){

  quote_names <- function(x) paste0("'", x, "'", collapse = ", ")
  if(unknown){
    return(paste0("the support of its SD multiplier ", quote_names(multipliers),
                  " ('multiply_by') could not be established, so its SDs may be exactly zero"))
  }
  at_zero <- setdiff(multipliers, expression)
  expression <- intersect(multipliers, expression)
  parts <- c(
    if(length(at_zero) > 0L) paste0("the prior of its SD multiplier ", quote_names(at_zero),
                                    " ('multiply_by') has an atom at zero"),
    if(length(expression) > 0L) paste0("the prior of its SD multiplier ", quote_names(expression),
                                       " ('multiply_by') has an atom at an expression, which can be zero")
  )
  paste0(paste(parts, collapse = " and "), ", so its SDs can be exactly zero")
}

# An explicit mean-centering request on a block whose SD multipliers
# 'multipliers' have a zero atom (.bt_random_effect_sd_multiplier_support()).
.bt_random_effect_zero_sd_multipliers_stop <- function(block_name, multipliers, expression = character()){

  stop(errorCondition(
    paste0(
      "Mean-centered parameterization is unavailable for random-effect block '", block_name, "': ",
      .bt_random_effect_zero_sd_multipliers_reason(multipliers, expression = expression), ". Set 'parameterization' to ",
      "'noncentered' for this block, or use a multiplier whose prior has no point mass at zero."
    ),
    class = c("BayesTools_random_effects_mean_centered_unavailable", "BayesTools_random_effects_error"),
    block = block_name,
    source = multipliers,
    call = NULL
  ))
}

# Whether a block's "mean_centered" request is the top-level default of
# prior_random(), which the block does not override with its own
# random_block(parameterization = ).
.bt_random_mean_centering_default <- function(prior_random, block_name){

  identical(prior_random$parameterization, "mean_centered") &&
    is.null(prior_random$blocks[[block_name]]$parameterization)
}

# The reason that a block the top-level mean-centering default mean-centers
# records (an explicit request records "explicit hierarchical centering ...").
.bt_random_effect_mean_default_reason <- "default hierarchical centering around absorbed fixed terms"

# The sampled parameterization that the top-level mean-centering default gave
# the fitted block 'random_term', as list(resolved = "mean_centered" or
# "noncentered", reason = ), or NULL for a block whose parameterization did not
# come from the default. The record's 'parameterization_origin' decides
# ("default"); a record without it is explicit (every design saved before
# the default existed). The reason is replayed as recorded, not read.
.bt_random_effect_default_resolution <- function(random_term){

  if(!identical(random_term$parameterization_origin, "default")){
    return(NULL)
  }
  resolved <- random_term$parameterization_resolved
  reason <- random_term$parameterization_reason
  if(length(resolved) != 1L || !isTRUE(resolved %in% c("mean_centered", "noncentered")) ||
     !is.character(reason) || length(reason) != 1L){
    return(NULL)
  }

  list(resolved = resolved, reason = reason)
}

# The top-level parameterization that a prior_random() declaring none
# (NULL) takes in a rebuild against the fitted design 'design' (the formula
# rebuild of JAGS_bridgesampling(), JAGS_formula_draws() on draws that carry
# a design): "mean_centered" when a block of the design, sampled or
# marginalized, took its parameterization from the top-level default
# (parameterization_origin = "default"; a marginalized block records the
# request too, and the bridge compares it), whose fitted resolutions and
# reasons the sampled blocks then replay (.bt_formula_rebuild_state()), and
# "noncentered" otherwise. The fitted design is the only source: no rule of
# a sampler policy is executed.
.bt_formula_design_undeclared_parameterization <- function(design){

  blocks <- .bt_formula_design_random_effects(design)
  default <- vapply(blocks, function(random_term){
    identical(random_term$parameterization_origin, "default")
  }, logical(1))

  if(any(default)) "mean_centered" else "noncentered"
}

# Structures and covariances whose group effects a mean-centered block cannot
# sample around a location: CAR blocks (their centered form is a Markov
# chain of conditionals) and known between-group covariance. The reason, or
# NULL; .bt_random_effect_mean_centering_check() refuses an explicit request.
.bt_random_effect_mean_centering_structure_reason <- function(structure, group_covariance){

  if(identical(structure, "car")){
    return("continuous-time AR(1) structure")
  }
  if(!is.null(group_covariance)){
    return("known between-group covariance")
  }

  NULL
}

.bt_random_effect_mean_centering_check <- function(block_name, structure, group_covariance){

  if(identical(structure, "car")){
    stop("Mean-centered parameterization is unavailable for random-effect block '", block_name,
         "': continuous-time AR(1) structures are not supported.", call. = FALSE)
  }
  if(!is.null(group_covariance)){
    stop("Mean-centered parameterization is unavailable with known between-group covariance.",
         call. = FALSE)
  }

  invisible(TRUE)
}

# The mean-centered block whose SDs stopped a fit from starting, for the error
# of JAGS_fit() (.bt_fit_error()): the name of the first block, among the
# sampled blocks that the formula designs 'formula_design' (by parameter)
# record as mean-centered, whose effective SD node '<stem>_xRE_STDx' is the
# node that the JAGS message 'jags_message' names ("Error in node <node>") or
# a name in that node's expression (the precision 'pow(<SD>[j], -2)' of its
# group effects, which JAGS prints as '(<SD>[j]^(-2))'), or whose group
# effects '<stem>_xRE_MEANx' are that node (an SD too close to zero gives
# them an infinite precision, which JAGS reports at the effects); NULL
# otherwise. A continuous SD or multiplier prior can draw values that the
# backend represents as zero or whose precision it cannot represent
# (.bt_random_effect_continuous_families), which no check of the priors
# establishes.
.bt_mean_centered_start_block <- function(jags_message, formula_design){

  node <- regmatches(jags_message, regexec("Error in node ([^\n]+)", jags_message))[[1L]]
  if(length(node) != 2L){
    return(NULL)
  }
  node_names <- regmatches(node[[2L]], gregexpr("[A-Za-z.][A-Za-z0-9._]*", node[[2L]]))[[1L]]
  for(design in formula_design){
    for(random_term in .bt_formula_design_sampled_random_effects(design)){
      if(identical(random_term$parameterization_resolved, "mean_centered") &&
         any(paste0(random_term$parameter_stem, c("_xRE_STDx", "_xRE_MEANx")) %in% node_names)){
        return(random_term$block_name)
      }
    }
  }

  NULL
}
