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
# why; an explicit random_block() request is refused there instead. The
# default also compiles a structured block that can be mean-centered
# noncentered (.bt_random_effect_mean_default_structure_reason(); the result
# then has 'structured_default' TRUE), which an explicit request mean-centers.
# 'mean_centering_fallback': the reason such a block cannot be mean-centered
# when the reason is found outside this function (a budget-owned SD fixed at
# zero, or nothing for the block to absorb; .bt_random_effect_mean_fallbacks()).
# 'mean_centering_serves': the name of the block whose explicit request the
# structured default yields to; the default then mean-centers a structured
# block as any other block.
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
                                                       mean_centering_fallback = NULL,
                                                       mean_centering_serves = NULL){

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
    noncentered_structure <- .bt_random_effect_mean_default_structure_reason(structure)
    if(!is.null(noncentered_structure) && is.null(mean_centering_serves)){
      return(list(requested = requested, resolved = "noncentered",
        reason = noncentered_structure, policy = policy, structured_default = TRUE))
    }
    return(list(requested = requested, resolved = "mean_centered", reason = if(is.null(noncentered_structure)){
      .bt_random_effect_mean_default_reason
    }else{
      .bt_random_effect_mean_default_structure_yields_reason(structure, mean_centering_serves)
    }, policy = policy))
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
# entry per column), split by what the declared prior that owns each among
# the priors of the model ('model_prior_list': those of JAGS_fit()'s
# 'prior_list', the compiled priors of the other formulas and of the block's
# own formula; .bt_prior_node_owner()) says about zero
# (.bt_random_effect_node_zero_mass()): list(zero = <the multipliers whose
# prior puts positive probability on zero, so that the effective SDs of the
# block can be exactly zero>, unknown = <those for which this is not
# established>, undeclared = <those of 'unknown' that no declared prior owns:
# a node of the caller's model text, or any node outside the formula in
# JAGS_formula() alone>, expression = <those of 'zero' whose only such atoms
# are points at an expression, which can be zero>).
.bt_random_effect_sd_multiplier_support <- function(sd_multiply_by, model_prior_list){

  multipliers <- unique(unlist(Filter(is.character, sd_multiply_by), use.names = FALSE))
  owners <- lapply(multipliers, .bt_prior_node_owner, prior_list = model_prior_list)
  zero_mass <- vapply(owners, .bt_random_effect_node_zero_mass, logical(1))
  undeclared <- vapply(owners, is.null, logical(1))
  expression <- vapply(owners, function(owner){
    identical(owner$kind, "prior") && identical(.bt_random_effect_multiplier_zero_atom(owner$prior), "expression")
  }, logical(1))

  list(zero = multipliers[zero_mass %in% TRUE], unknown = multipliers[is.na(zero_mass)],
       undeclared = multipliers[undeclared], expression = multipliers[zero_mass %in% TRUE & expression])
}

# Whether the node of an SD multiplier, owned by the declared prior 'owner'
# (.bt_prior_node_owner()), puts positive probability on zero: from the law of
# the node (.bt_random_effect_multiplier_zero_mass(), for the coordinate of an
# ordered prior .bt_random_effect_ordered_zero_mass()), the 0/1 indicator of a
# spike-and-slab prior (zero unless its inclusion is certainly one), the 1..K
# indicator of a mixture (never zero), a node positive with probability one
# (never zero), a generated node with the law its emitter gives it (kind
# "law", such as a gate of an R-squared budget); NA for a node without an
# owner or a generated node whose law is not established.
.bt_random_effect_node_zero_mass <- function(owner){

  if(is.null(owner)){
    return(NA)
  }
  switch(
    owner$kind,
    prior = .bt_random_effect_multiplier_zero_mass(owner$prior, owner$coordinate),
    spike_indicator = !identical(.get_spike_and_slab_inclusion_state(owner$prior), 1),
    mixture_indicator = FALSE,
    positive = FALSE,
    law = owner$law$zero,
    NA
  )
}

# The priors that the formulas of 'formula_prior_list' other than 'parameter'
# declare, named by the nodes their compilation gives them
# ("<formula>_<term>", the names of the 'prior_list' of their
# .bt_JAGS_formula_compile() outputs) and with prior_none() as the point at
# zero that compilation makes of it (.JAGS_formula_canonicalize_none_prior()),
# so that the random-effect blocks of 'parameter' read the priors of SD
# multipliers that other formulas own (such as the intercept 'eta_intercept'
# of a formula for 'eta') before those formulas are compiled. An ordered
# prior has no bound metadata here, so the zero mass of its coordinates is
# not established. With the formulas 'formula_list' and their data
# 'formula_data_list', the term defaults "__default_factor" and
# "__default_continuous" name the fixed terms they fill
# (.bt_formula_fixed_term_types()), as compilation resolves them.
.bt_formula_declared_priors <- function(formula_prior_list, parameter, formula_list = NULL, formula_data_list = NULL){

  priors <- list()
  for(other in setdiff(names(formula_prior_list), parameter)){
    declared <- formula_prior_list[[other]]
    if(!is.list(declared) || is.prior(declared) || is.null(names(declared))){
      next
    }
    declared <- .bt_formula_fill_default_priors(declared, formula_list[[other]], formula_data_list[[other]])
    declared <- lapply(declared, function(prior){
      if(is.prior(prior)) .JAGS_formula_canonicalize_none_prior(prior) else prior
    })
    names(declared) <- paste0(other, "_", gsub(":", "__xXx__", names(declared)))
    priors <- c(priors, declared)
  }

  priors
}

# The declared fixed-term priors 'declared' of a formula with the term
# defaults "__default_factor" and "__default_continuous" replaced by the
# terms of the formula 'formula' on the data 'data' that they fill (the terms
# without a prior of their own, by type, .bt_formula_fixed_term_types()), as
# compilation fills them (.JAGS_formula_resolve_default_prior()); the
# defaults stay when the terms are not established.
.bt_formula_fill_default_priors <- function(declared, formula, data){

  defaults <- c(factor = "__default_factor", continuous = "__default_continuous")
  if(!any(defaults %in% names(declared)) || is.null(formula) || !is.data.frame(data)){
    return(declared)
  }
  types <- .bt_formula_fixed_term_types(formula, data)
  if(is.null(types)){
    return(declared)
  }
  for(type in names(defaults)){
    default <- declared[[defaults[[type]]]]
    terms <- setdiff(names(types)[types == type], names(declared))
    if(is.null(default) || length(terms) == 0L){
      next
    }
    resolved <- tryCatch(.JAGS_formula_resolve_default_prior(default, defaults[[type]]), error = function(e) NULL)
    if(is.null(resolved)){
      next
    }
    declared[terms] <- rep(list(resolved), length(terms))
    declared[[defaults[[type]]]] <- NULL
  }

  declared
}

# The types ("factor" or "continuous") of the fixed terms of the formula
# 'formula' on the data 'data', named by the prior-list names of the terms,
# as compilation derives them (a term with a factor or character variable is
# a factor term); NULL when they are not established before compilation.
.bt_formula_fixed_term_types <- function(formula, data){

  tryCatch({
    formula <- .remove_random_effects(.remove_expressions(.remove_response(.bt_formula_random_formula(formula))))
    labels <- attr(stats::terms(formula), "term.labels")
    types <- vapply(labels, function(label){
      variables <- strsplit(label, ":", fixed = TRUE)[[1L]]
      factor <- vapply(variables, function(variable) is.factor(data[[variable]]) || is.character(data[[variable]]),
                       logical(1))
      if(any(factor)) "factor" else "continuous"
    }, character(1))
    stats::setNames(types, gsub(":", "__xXx__", labels, fixed = TRUE))
  }, error = function(e) NULL)
}

# The order in which JAGS_fit() compiles the formulas 'parameters': a formula
# whose prior_random() ('formula_random_prior_list') names a coefficient of
# another formula as a 'multiply_by' multiplier ("<other>_<term>",
# .bt_prior_random_multiplier_names()) follows that formula, so that its
# blocks read the compiled prior; otherwise, and in a cycle, the given order.
.bt_formula_compile_order <- function(parameters, formula_random_prior_list){

  references <- lapply(parameters, function(parameter){
    nodes <- .bt_jags_parameter_base(trimws(.bt_prior_random_multiplier_names(formula_random_prior_list[[parameter]])))
    others <- setdiff(parameters, parameter)
    others[vapply(others, function(other) any(startsWith(nodes, paste0(other, "_"))), logical(1))]
  })
  names(references) <- parameters
  order <- character()
  while(length(order) < length(parameters)){
    remaining <- setdiff(parameters, order)
    ready <- remaining[vapply(remaining, function(parameter) all(references[[parameter]] %in% order), logical(1))]
    order <- c(order, if(length(ready) > 0L) ready[[1L]] else remaining[[1L]])
  }

  order
}

# The other formulas of 'parameters' whose nodes the fixed-term priors of
# each formula name in a 'multiply_by' multiplier, or, in a formula with a
# diluted R-squared budget, in the location of a point prior that it uses
# (.bt_formula_dilution_point_texts()), which can decide the dilution role of
# the term (.bt_R2_dilution_multiplier_law()): a node "<other>_<term>", in a
# formula with a diluted budget also a Gamma piece of a Dirichlet allocation
# of the other formula ("prior_par_eta_<other>_..."), or a node that the
# declared priors of the other formula generate (.bt_prior_node_owner(), such
# as the Gamma scale 'prior_par_s_<other>_<term>' of a multivariate t prior,
# also of a term prior that a default fills, read from the formulas
# 'formula_list' and their data 'formula_data_list').
.bt_formula_fixed_references <- function(parameters, formula_prior_list, formula_list = NULL,
                                         formula_data_list = NULL){

  references <- lapply(parameters, function(parameter){
    points <- .bt_formula_dilution_point_texts(formula_prior_list[[parameter]], formula_list[[parameter]],
                                               formula_data_list[[parameter]])
    multipliers <- c(.bt_prior_random_multiplier_names(formula_prior_list[[parameter]]), points)
    nodes <- unique(as.character(unlist(lapply(multipliers, function(multiplier){
      parsed <- tryCatch(str2lang(multiplier), error = function(condition) NULL)
      if(is.null(parsed)) character() else all.vars(parsed)
    }), use.names = FALSE)))
    others <- setdiff(parameters, parameter)
    others[vapply(others, function(other){
      if(any(startsWith(nodes, paste0(other, "_"))) ||
         (!is.null(points) && any(startsWith(nodes, .JAGS_prior_dirichlet_eta_name(paste0(other, "_")))))){
        return(TRUE)
      }
      declared <- .bt_formula_declared_priors(formula_prior_list[other], parameter, formula_list, formula_data_list)
      length(declared) > 0L &&
        any(vapply(nodes, function(node) !is.null(.bt_prior_node_owner(node, declared)), logical(1)))
    }, logical(1))]
  })

  stats::setNames(references, parameters)
}

# The waves in which JAGS_fit() binds the fixed-term priors of the formulas
# (.bt_JAGS_formula_compile() with 'fixed_only'), given the references
# 'references' of .bt_formula_fixed_references(): a formula is bound after
# the formulas it references, so that it reads their bound priors; the
# formulas on a cycle of references are bound in one wave and read each
# other's declarations. The waves follow from the references alone, so the
# bound priors do not depend on the order of the formulas.
.bt_formula_fixed_waves <- function(references){

  parameters <- names(references)
  waves <- list()
  bound <- character()
  while(length(bound) < length(parameters)){
    remaining <- setdiff(parameters, bound)
    ready <- remaining[vapply(remaining, function(parameter) all(references[[parameter]] %in% bound), logical(1))]
    if(length(ready) == 0L){
      reached <- function(parameter){
        seen <- character()
        frontier <- intersect(references[[parameter]], remaining)
        while(length(frontier) > 0L){
          seen <- union(seen, frontier)
          frontier <- setdiff(intersect(unlist(references[frontier], use.names = FALSE), remaining), seen)
        }
        seen
      }
      ready <- remaining[vapply(remaining, function(parameter) parameter %in% reached(parameter), logical(1))]
    }
    waves <- c(waves, list(ready))
    bound <- c(bound, ready)
  }

  waves
}

# The character 'multiply_by' attributes anywhere in 'x' (a prior_random()
# object: block, allocation and top-level SD priors and their components).
.bt_prior_random_multiplier_names <- function(x, depth = 0L){

  if(depth > 50L){
    return(character())
  }
  multiply_by <- attr(x, "multiply_by", exact = TRUE)
  nested <- if(is.list(x)) unlist(lapply(unclass(x), .bt_prior_random_multiplier_names, depth = depth + 1L),
                                   use.names = FALSE)
  unique(c(if(is.character(multiply_by)) multiply_by, nested))
}

# The expression locations of the point priors that the formula 'formula'
# on the data 'data' uses among its declared fixed-term priors 'declared'
# (.bt_prior_point_location_texts(): the term priors, the term defaults that
# fill terms, and the budgets), when the formula has a diluted R-squared
# budget, whose design they can decide; NULL without one. A budget without
# 'terms' takes every term without a prior of its own, so that the defaults
# fill none; a budget with 'terms' takes those.
.bt_formula_dilution_point_texts <- function(declared, formula, data){

  if(!is.list(declared) || is.prior(declared) || is.null(names(declared))){
    return(NULL)
  }
  budgets <- Filter(is.R2_budget, declared)
  selection <- Filter(function(x) inherits(x, "formula_inclusion"), declared)
  if(!any(vapply(c(budgets, selection), function(budget) .bt_R2_budget_dilution(budget) > 0, logical(1)))){
    return(NULL)
  }
  defaults <- c("__default_factor", "__default_continuous")
  if(any(vapply(budgets, function(budget) is.null(budget$terms), logical(1)))){
    used <- declared[!names(declared) %in% defaults]
  }else{
    # (the defaults fill the terms of the budgets as well, which are the
    # budgets'; a default that remains fills no term when the terms are
    # established)
    used <- .bt_formula_fill_default_priors(declared, formula, data)
    taken <- gsub(":", "__xXx__", unlist(lapply(budgets, `[[`, "terms"), use.names = FALSE), fixed = TRUE)
    used <- used[!names(used) %in% intersect(setdiff(names(used), names(declared)), taken)]
    if(!is.null(.bt_formula_fixed_term_types(formula, data))){
      used <- used[!names(used) %in% defaults]
    }
  }

  as.character(.bt_prior_point_location_texts(used))
}

# The expression locations of the point priors anywhere in 'x' (a prior or a
# list of priors: also the components of mixtures, the spike and slab of
# spike-and-slab priors and the totals of ordered priors), as the prior
# syntax writes them.
.bt_prior_point_location_texts <- function(x, depth = 0L){

  if(depth > 50L || !is.list(x)){
    return(character())
  }
  if(is.prior(x) && is.prior.point(x) && !is.prior.mixture(x)){
    location <- if(.is_prior_expression(x)){
      tryCatch(.prior_expression_to_character(x)$parameters[["location"]], error = function(e) NULL)
    }
    return(if(is.character(location)) location else character())
  }
  unique(unlist(lapply(unclass(x), .bt_prior_point_location_texts, depth = depth + 1L), use.names = FALSE))
}

# Whether the prior of an SD multiplier puts positive probability on zero,
# decided only from closed lists of priors whose JAGS law is known; anything
# not on a list is not established (NA):
# - FALSE (certainly no mass at zero): a continuous prior, with number or
#   expression parameters (.bt_random_effect_continuous_prior()), also an element of a
#   continuous vector or factor prior (.bt_random_effect_continuous_element_prior())
#   and a Jeffreys prior; a point (also of a vector or factor) at nonzero
#   numbers; a discrete prior with numeric parameters whose states exclude
#   zero, such as an untruncated Bernoulli with probability 1; a mixture or
#   spike-and-slab prior whose every component that it reaches is on this
#   list.
# - TRUE (certainly positive mass at zero): a point at 0 and prior_none() (a
#   component, or a formula term before its compilation makes it a point at
#   zero); a discrete prior with zero among its states, such as an
#   untruncated Bernoulli with a probability below 1; a spike and slab whose
#   spike is a point at 0 and whose inclusion is a point below 1, an
#   untruncated Bernoulli with a probability below 1, or a continuous prior;
#   a mixture or spike-and-slab prior that reaches a component on this list.
# - TRUE also when the prior is otherwise not listed but can reach a
#   component that may be exactly zero (.bt_random_effect_multiplier_zero_atom():
#   a point at zero or at an expression, or a Bernoulli prior with zero in
#   its support, among the components of mixtures and spike-and-slab
#   priors and of the vector or factor prior of an element).
# - an ordered prior decides the coordinate 'coordinate' from its total and
#   its shares (.bt_random_effect_ordered_zero_mass()), and a regularized
#   coefficient by the global scale of its group.
# - NA: everything else, such as a discrete prior with expression
#   parameters, a weight function, and a prior with its own multiplier.
# A location expression is not evaluated here: JAGS evaluates the emitted
# text, whose value can differ from R's (a constant that cancels to exactly
# zero in JAGS can be nonzero in R), so a point at an expression counts as one
# that can be zero.
.bt_random_effect_multiplier_zero_mass <- function(prior, coordinate = NULL){

  if(is.prior.ordered(prior)){
    return(.bt_random_effect_ordered_zero_mass(prior, coordinate))
  }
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
  if(is.prior.none(prior)){
    return(TRUE)
  }
  if(.bt_random_effect_continuous_prior(prior) || .bt_random_effect_continuous_element_prior(prior) ||
     (is.prior.improper(prior) && identical(prior$distribution, "jeffreys"))){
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
  # a point of a vector or factor prior at numeric locations, and a discrete
  # prior with numeric parameters, by whether zero is among their values
  # (.posterior_support_from_prior(): the states a truncation keeps)
  if(is.prior.point(prior) && !is.prior.mixture(prior)){
    location <- prior$parameters[["location"]]
    if(is.numeric(location) && length(location) > 0L && !anyNA(location)){
      return(any(location == 0))
    }
  }
  if(is.prior.discrete(prior) && all(vapply(prior$parameters, is.numeric, logical(1))) &&
     all(vapply(prior$truncation, is.numeric, logical(1)))){
    support <- .posterior_support_from_prior(prior)
    if(!is.null(support) && length(support$points) > 0L){
      return(0 %in% support$points)
    }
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
  # any other mixture or spike-and-slab prior (of a factor or vector term)
  # through the components it reaches (.bt_random_effect_reached_components())
  if(is.prior.mixture(prior)){
    reached <- .bt_random_effect_reached_components(prior)
    if(is.null(reached)){
      return(NA)
    }
    components <- vapply(reached, .bt_random_effect_multiplier_zero_mass, logical(1))
    if(any(components %in% TRUE)){
      return(TRUE)
    }
    if(length(components) > 0L && all(components %in% FALSE)){
      return(FALSE)
    }
  }
  # a regularized coefficient is a continuous kernel times positive local,
  # slab and variance scales, its positive multiplier, and the global scale of
  # its group (.bt_regularized_primitives()): it can be zero exactly when that
  # scale can
  if(is.prior.regularized_term(prior)){
    scale <- prior$regularization$scale
    if(is.numeric(scale)){
      return(any(scale == 0))
    }
    return(.bt_random_effect_multiplier_zero_mass(scale))
  }

  NA
}

# The components that the mixture or spike-and-slab prior 'prior' reaches
# with positive prior probability (mixture components of positive weight; the
# spike and the slab that its inclusion can select); NULL when the inclusion
# of a spike-and-slab prior carries its own multiplier.
.bt_random_effect_reached_components <- function(prior){

  if(is.prior.spike_and_slab(prior)){
    if(!is.null(attr(.get_spike_and_slab_inclusion(prior), "multiply_by", exact = TRUE))){
      return(NULL)
    }
    state <- .get_spike_and_slab_inclusion_state(prior)
    components <- attr(prior, "components", exact = TRUE)
    reachable <- c(if(!identical(state, 1)) which(components == "null"),
                   if(!identical(state, 0)) which(components == "alternative"))
    return(unclass(prior)[reachable])
  }

  unclass(prior)[.posterior_support_positive_prior_indices(prior)]
}

# Whether 'prior' is a vector or factor prior of a continuous law with
# numeric truncation, whose every element is continuous: a factor prior of a
# continuous family (treatment or independent contrasts), a multivariate
# normal, t or Cauchy prior, or a Dirichlet prior (its elements are positive
# with probability one). As for scalar priors
# (.bt_random_effect_continuous_prior()), parameters may be expressions.
.bt_random_effect_continuous_element_prior <- function(prior){

  (is.prior.vector(prior) || is.prior.factor(prior)) &&
    !is.prior.mixture(prior) && !is.prior.point(prior) && !is.prior.ordered(prior) &&
    isTRUE(prior$distribution %in% c(.bt_random_effect_continuous_families, "mnormal", "mt", "mcauchy", "dirichlet")) &&
    is.null(attr(prior, "multiply_by", exact = TRUE)) &&
    all(vapply(prior$truncation, is.numeric, logical(1)))
}

# Whether the coordinate 'coordinate' of an ordered prior (every coordinate
# when NULL) puts positive probability on zero. A coordinate is the total of
# its slice times one share per ordered factor
# (.prior_ordered_coefficient_expression()): TRUE when the total has mass at
# zero (.bt_random_effect_multiplier_zero_mass(), as a spike-and-slab total)
# or a fixed share is zero; FALSE when the total certainly has none and every
# share is a positive fixed weight or an element of a Dirichlet allocation
# with numeric concentrations (positive with probability one); NA otherwise,
# also without bound metadata (the prior of a formula term before it is
# compiled). Several coordinates are TRUE when one is, FALSE when all are.
.bt_random_effect_ordered_zero_mass <- function(prior, coordinate = NULL){

  metadata <- attr(prior, "ordered_metadata", exact = TRUE)
  if(is.null(metadata) || !is.null(attr(prior, "multiply_by", exact = TRUE))){
    return(NA)
  }
  coordinates <- if(is.null(coordinate)) seq_len(metadata$coefficient_dim) else coordinate
  if(length(coordinates) == 0L || any(coordinates > metadata$coefficient_dim)){
    return(NA)
  }
  total <- .bt_random_effect_multiplier_zero_mass(prior$total)
  values <- vapply(coordinates, function(k){
    slice <- metadata$slice_index[[k]]
    shares <- vapply(metadata$ordered_terms, function(factor_term){
      allocation <- .prior_ordered_allocation_for_coefficient(metadata, factor_term, slice)
      if(identical(allocation$spec$type, "fixed")){
        weight <- allocation$spec$weights[[metadata$coefficient_grid[[factor_term]][[k]]]]
        return(isTRUE(weight == 0))
      }
      if(identical(allocation$spec$type, "dirichlet") && is.numeric(allocation$spec$alpha) &&
         all(allocation$spec$alpha > 0)){
        return(FALSE)
      }
      NA
    }, logical(1))
    if(isTRUE(total) || any(shares %in% TRUE)){
      TRUE
    }else if(isFALSE(total) && all(shares %in% FALSE)){
      FALSE
    }else{
      NA
    }
  }, logical(1))
  if(any(values %in% TRUE)){
    return(TRUE)
  }
  if(all(values %in% FALSE)){
    return(FALSE)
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
# truncation, also a PET or PEESE prior (no other prior class, such as a
# factor prior). Its parameters may be numbers or expressions: a law of a
# continuous family has no point mass at any value of its parameters, so
# whether it is atom-free is decided by the family and the truncation alone.
.bt_random_effect_continuous_prior <- function(prior){

  is.prior(prior) && identical(class(prior)[1:2], c("prior", "prior.simple")) &&
    all(class(prior)[-(1:2)] %in% c("prior.PET", "prior.PEESE")) &&
    isTRUE(prior$distribution %in% .bt_random_effect_continuous_families) &&
    is.null(attr(prior, "multiply_by", exact = TRUE)) &&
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
# 'multipliers' have a zero atom, or whose declared priors do not establish
# whether they have one ('unknown'; .bt_random_effect_sd_multiplier_support()):
# refused before JAGS, with the reason recorded in the condition ('reason').
.bt_random_effect_zero_sd_multipliers_stop <- function(block_name, multipliers, expression = character(),
                                                      unknown = character()){

  reason <- paste(c(
    if(length(multipliers) > 0L) .bt_random_effect_zero_sd_multipliers_reason(multipliers, expression = expression),
    if(length(unknown) > 0L) .bt_random_effect_zero_sd_multipliers_reason(unknown, unknown = TRUE)
  ), collapse = "; and ")
  stop(errorCondition(
    paste0(
      "Mean-centered parameterization is unavailable for random-effect block '", block_name, "': ",
      reason, ". Set 'parameterization' to 'noncentered' for this block, or use a multiplier whose ",
      "prior has no point mass at zero."
    ),
    class = c("BayesTools_random_effects_mean_centered_unavailable", "BayesTools_random_effects_error"),
    block = block_name,
    source = c(multipliers, unknown),
    reason = reason,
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

# Structures that the top-level mean-centering default compiles noncentered
# although they can be mean-centered: the structured blocks, whose
# mean-centered conditionals mix far worse than their noncentered latents
# (glmmBMA's sleepstudy runs of 2026-12; the maintainer's decision). Their
# reason, which names the structure, or NULL; an explicit
# random_block(parameterization = "mean_centered") still mean-centers them.
.bt_random_effect_mean_default_noncentered_structures <- c(
  cs  = "compound-symmetry structure",
  hcs = "heterogeneous compound-symmetry structure",
  ar1 = "AR(1) structure",
  har = "heterogeneous AR(1) structure"
)

.bt_random_effect_mean_default_structure_reason <- function(structure){

  labels <- .bt_random_effect_mean_default_noncentered_structures
  if(length(structure) != 1L || !isTRUE(structure %in% names(labels))){
    return(NULL)
  }
  paste0("default noncentered parameterization: ", labels[[structure]])
}

# The reason of a structured block that the default mean-centers after all,
# for the explicit request of the block 'serves' (.bt_random_effect_mean_fallbacks()).
.bt_random_effect_mean_default_structure_yields_reason <- function(structure, serves){

  paste0(.bt_random_effect_mean_default_reason, "; the default noncentered parameterization of its ",
         .bt_random_effect_mean_default_noncentered_structures[[structure]], " yields to the block '", serves,
         "', which requests mean centering")
}

# The reason of a structured block that the default mean-centers in the same
# plan without being a mean-centered parent that the request of the block
# 'serves' needs (JAGS_formula()).
.bt_random_effect_mean_default_structure_follows_reason <- function(serves){

  paste0(.bt_random_effect_mean_default_reason, "; it follows the default because the block '", serves,
         "' requests mean centering")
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
