# R-squared budgets whose total is an SD parameter of the model.
#
# A budget declared with total = parameter_source("tau") allocates B = tau^2,
# the square of a scalar SD parameter of the model that has its own prior, in
# place of B = sigma^2 W. Its terms, random units, allocation, fixed shares
# and children weights are those of a budget with a Beta total:
#   fixed part of term t      B phi_t lambda_t
#   random child c of term t  B phi_t (1 - lambda_t) omega_tc.
# No R-squared and no residual SD enter: the budget has no total and no
# marginal R-squared quantity, its coefficients carry no 'multiply_by' and its
# SDs no 'sd_multiply_by' (both are in the units of tau), and their nodes read
# the source node directly (the variance source of kind "parameter",
# R/priors-R2-random.R). Without a total entry in the formula prior list, the
# budget record of a budget with several units or a random-effect split is
# carried by its first generated entry (the allocation, a fixed share or a
# children weight; the anchor, .bt_R2_source_anchor()).
#
# JAGS_formula() records the source by name and refuses one that names a term
# or node of the formula. JAGS_fit() checks it against the model's prior list
# and records its prior in every record of the source (.bt_R2_source_bind()),
# so that a point prior is a constant of the R-side evaluators and prior draws
# of the coefficients can draw the source.

.bt_R2_source_stop <- function(message){
  .bt_R2_stop(message, class = c("BayesTools_R2_source_invalid", "BayesTools_R2_invalid"))
}

.bt_R2_source_unavailable <- function(message){
  .bt_R2_unavailable(message, class = "BayesTools_R2_source_unavailable")
}

.bt_R2_is_source_total <- function(total){
  inherits(total, "parameter_source")
}

# prior_R2(): an external total is a scalar parameter source that declares
# nothing the budget would drop, with the default (unused) residual scale.
.bt_R2_check_source_total <- function(total, model){

  checked <- tryCatch(.bt_check_parameter_source(total), error = identity)
  if(inherits(checked, "error")){
    .bt_R2_source_stop(paste0("The 'total' parameter source of prior_R2() is invalid: ", conditionMessage(checked)))
  }
  name <- total$name
  if(!identical(total$shape, "scalar")){
    .bt_R2_source_stop(paste0("The total of an R-squared budget must be a scalar parameter of the model; ",
      "the row-shaped source '", name, "' is not. Use parameter_source(\"", name, "\")."))
  }
  # declarations on the source object that the budget would drop ('init_range'
  # is refused by its own check before)
  declared <- setdiff(names(attributes(total)), c("names", "class"))
  if(length(declared) > 0L){
    .bt_R2_source_stop(paste0("The 'total' parameter source of prior_R2() carries the attribute",
      if(length(declared) > 1L) "s ", " ", paste0("'", declared, "'", collapse = ", "),
      ", which the budget would drop; declare ", if(length(declared) > 1L) "them" else "it",
      " on the prior of '", name, "' in the model's 'prior_list'."))
  }
  if(!identical(model$sigma, "sigma")){
    .bt_R2_source_stop(paste0("The residual scale 'sigma' of R2_model() is unused when the total of an R-squared budget ",
      "is the parameter '", name, "': the coefficients and random-effect SDs of the budget are in the units of '",
      name, "'. Remove 'sigma' from R2_model()."))
  }

  list(a = NA_real_, b = NA_real_, inclusion = NULL)
}

# prior_R2(): the choices that an external total cannot combine with yet.
.bt_R2_check_source_budget <- function(source, model, inclusion, dilution){

  if(is.null(source)){
    return(invisible(NULL))
  }
  unavailable <- character()
  if(!is.null(inclusion)) unavailable <- c(unavailable, "'inclusion' gates")
  if(isTRUE(dilution > 0)) unavailable <- c(unavailable, "'dilution'")
  if(!identical(model$law, "exact")) unavailable <- c(unavailable, paste0("the '", model$law, "' kernel law"))
  if(!identical(model$convention, "common")){
    unavailable <- c(unavailable, paste0("the '", model$convention, "' convention, which derives its shapes from a Beta total"))
  }
  if(length(unavailable) > 0L){
    .bt_R2_source_unavailable(paste0(
      "An R-squared budget whose total is the parameter '", source$name, "' is available only with the exact law, ",
      "the common convention, and without gates or dilution; it cannot use ",
      paste(unavailable, collapse = ", "), "."))
  }

  invisible(NULL)
}

# The variance source of a budget: the square of its external total, else the
# signal-to-noise ratio of its total 'total_name'.
.bt_R2_budget_variance_source <- function(budget, total_name){

  if(is.null(budget$source)) .bt_R2_variance_source(total_name) else .bt_R2_variance_source_parameter(budget$source$name)
}

.bt_R2_source_name <- function(budget){
  budget$source$name
}

# The key of a budget with an external total in the budget records and the
# prior-draw registries, in place of the name of a total node, which it does
# not have: the pair of its formula parameter and its name. Concatenating them
# with '_' is ambiguous ('mu' with the budget 'a_B' and 'mu_a' with the budget
# 'B'); a formula parameter is a node name, which cannot contain '/'.
.bt_R2_source_budget_key <- function(parameter, name){
  paste0(parameter, "/", name)
}

# The prefix of the nodes of a budget with an external total (its allocation
# '<prefix>_allocation', the canonical names of its shares): the formula
# parameter and the budget name, as for a budget with a total node.
.bt_R2_source_node_prefix <- function(parameter, name){
  paste0(parameter, "_", name)
}


# ---------------------------------------------------------------------------
# Binding

# The prior-list entry that carries the budget record of a budget with an
# external total: its allocation, else its first fixed share or children
# weight (NULL when the budget has none: one unit and no split entry).
.bt_R2_source_anchor <- function(budget, n_units, unit_records){

  if(n_units > 1L){
    return(paste0(budget$name, "_allocation"))
  }
  for(record in unit_records){
    if(!is.null(record$fixed_share_name)){
      return(.bt_R2_fixed_share_entry(budget$name, record$label))
    }
    if(!is.null(record$children_name)){
      return(.bt_R2_children_entry(budget$name, record$label))
    }
    if(length(record$level_weights)) return(record$level_weights[[1L]]$entry)
  }
  NULL
}

# The budget attribute of the budget 'total_name' in a bound prior list: that
# of its total entry, or of the anchor of a budget with an external total
# (NULL when the budget has neither).
.bt_R2_budget_attribute <- function(prior_list, total_name){

  attribute <- attr(prior_list[[total_name]], "R2_budget", exact = TRUE)
  if(!is.null(attribute)){
    return(attribute)
  }
  for(prior in prior_list){
    attribute <- attr(prior, "R2_budget", exact = TRUE)
    if(isTRUE(attribute$anchor) && identical(attribute$total_name, total_name)){
      return(attribute)
    }
  }
  NULL
}

# JAGS_formula(): the source of a budget cannot be a term or node of the
# formula that owns it (its coefficients, the budget's nodes, the SDs of its
# blocks, the formula output, or its data).
.bt_R2_source_check_formula <- function(budgets, output, parameter){

  for(budget in budgets){
    name <- .bt_R2_source_name(budget)
    if(is.null(name)){
      next
    }
    nodes <- unique(c(parameter, .bt_parameter_coordinates_base(c(
      names(output$prior_list), JAGS_to_monitor(output$prior_list), output$add_parameters)), names(output$data)))
    if(name %in% nodes){
      .bt_R2_source_stop(paste0("The total of the R-squared budget '", budget$name, "' is the parameter '", name,
        "', which is a term or node of the formula '", parameter, "' that owns the budget; the total must be ",
        "an SD parameter of the model with its own prior."))
    }
  }

  invisible(TRUE)
}

# The external sources named by a formula output: the variance sources of its
# bound terms, of its anchors and of its owned blocks, by name.
.bt_R2_source_names_of_output <- function(output){

  names <- character()
  for(prior in output$prior_list){
    names <- c(names, .bt_R2_prior_source_name(prior))
  }
  for(random_term in output$formula_design$random_effects){
    source <- if(.bt_random_effect_is_R2_owned(random_term)) random_term$sd_binding$R2$source
    if(identical(source$kind, "parameter")){
      names <- c(names, source$name)
    }
  }
  unique(names)
}

.bt_R2_prior_source_name <- function(prior){

  if(is.prior.R2(prior) && identical(prior$variance_source$kind, "parameter")){
    return(prior$variance_source$name)
  }
  source <- attr(prior, "R2_budget", exact = TRUE)$source
  if(identical(source$kind, "parameter")) source$name else character()
}

# The source of the budget 'total_name' as a model prior: the checks of
# JAGS_fit(). It must be a parameter that only its prior in the model's prior
# list defines (not data, not a node of the model syntax): a scalar prior whose
# support excludes negative values, or a point at a nonnegative number (a
# constant). Any other point mass (a spike, a discrete prior, a mixture or
# spike and slab with a point or discrete component), read from the support of
# the prior, is unavailable for now.
.bt_R2_source_check_prior <- function(name, prior_list, data = NULL, model_syntax = NULL, formulas = character()){

  context <- paste0("The total of an R-squared budget is the parameter '", name, "'")
  if(name %in% formulas){
    .bt_R2_source_stop(paste0(context, ", the output of the formula '", name,
      "', a deterministic node; the total must be an SD parameter of the model with its own prior."))
  }
  # the prior in 'prior_list' defines the source only when nothing else does:
  # JAGS refuses data or a node of the model syntax with that name
  graph <- if(is.character(model_syntax)) .bt_jags_syntax_graph(model_syntax)
  reason <- if(name %in% c(names(data), graph$data)){
    "is data of the model"
  }else if(name %in% names(graph$deterministic)){
    "is a deterministic node of the model syntax"
  }else if(name %in% graph$stochastic){
    "is a stochastic node of the model syntax"
  }else if(!name %in% names(prior_list)){
    "has no prior in the model's 'prior_list'"
  }
  if(!is.null(reason)){
    .bt_R2_source_stop(paste0(context, ", which ", reason, "; the total must be an SD parameter of the model with ",
      "its own prior in 'prior_list' (or a point prior), and nothing else may define it."))
  }
  prior <- prior_list[[name]]
  components <- if(is.prior.mixture(prior)) unclass(prior) else list(prior)
  for(component in components){
    scalar <- is.prior.simple(component) && !is.prior.vector(component) && !is.prior.factor(component) &&
      !is.prior.PET(component) && !is.prior.PEESE(component) && !is.prior.R2(component)
    if(!scalar){
      .bt_R2_source_stop(paste0(context, ", whose prior is not a scalar prior; the total must be a scalar SD ",
        "parameter of the model."))
    }
    if(is.prior.point(component) && is.null(.bt_formula_numeric_point(component))){
      .bt_R2_source_stop(paste0(context, ", whose point prior is an expression (a deterministic node); the total must ",
        "be a parameter with its own prior or a point at a number."))
    }
  }
  # the support of the prior: the union of those of its components (with a
  # point at zero for the spike of a spike and slab)
  support <- .posterior_support_from_prior(prior)
  if(is.null(support) || support$bounds[[1L]] < 0){
    .bt_R2_source_stop(paste0(context, ", whose prior admits negative values; the total is an SD, so its prior ",
      "must exclude them (for example, a prior truncated at zero)."))
  }
  if(length(support$points) > 0L && !.bt_R2_source_is_constant(prior)){
    .bt_R2_source_unavailable(paste0(context, ", whose prior has a point mass (at ",
      paste(format(support$points), collapse = ", "), "): a total with a point mass (a spike, a discrete prior, ",
      "or a mixture with such a component) is not yet available; a point prior makes the total a constant."))
  }

  prior
}

# A source that is a constant: a plain point prior (not a component of a
# mixture).
.bt_R2_source_is_constant <- function(prior){
  is.prior.point(prior) && !is.prior.mixture(prior)
}

# JAGS_fit() (and the rebuilt formulas of JAGS_bridgesampling()): checks the
# external sources of the formula outputs against the model's prior list
# 'prior_list' and records each source's prior in its records (the bound terms
# and anchor of the prior list, the same entries of the design's prior list,
# and the owned blocks of the design).
.bt_R2_source_bind <- function(formula_output, prior_list, data = NULL, model_syntax = NULL){

  for(parameter in names(formula_output)){
    output <- formula_output[[parameter]]
    sources <- .bt_R2_source_names_of_output(output)
    if(length(sources) == 0L){
      next
    }
    priors <- lapply(stats::setNames(sources, sources), .bt_R2_source_check_prior, prior_list = prior_list,
                     data = data, model_syntax = model_syntax, formulas = names(formula_output))
    # the records keep the prior of the source without its 'init_range': the
    # attribute belongs to the prior of the model, which draws the initial
    # value, and a copy nested in a budget prior would be refused
    priors <- lapply(priors, .bt_without_init_range)
    output$prior_list <- .bt_R2_source_stamp_prior_list(output$prior_list, priors)
    if(!is.null(output$formula_design)){
      output$formula_design$prior_list <- .bt_R2_source_stamp_prior_list(output$formula_design$prior_list, priors)
      for(i in seq_along(output$formula_design$random_effects)){
        random_term <- output$formula_design$random_effects[[i]]
        source <- if(.bt_random_effect_is_R2_owned(random_term)) random_term$sd_binding$R2$source
        if(identical(source$kind, "parameter")){
          .bt_R2_source_check_mean_centered(random_term, priors[[source$name]])
          output$formula_design$random_effects[[i]]$sd_binding$R2$source$prior <- priors[[source$name]]
        }
      }
    }
    formula_output[[parameter]] <- output
  }

  formula_output
}

# A sampled mean-centered block divides by its SDs
# (R/JAGS-formula-random-mean.R), which a source that is a point at zero makes
# exactly zero: refused, as a fixed share of one is. JAGS_fit() gives the
# formula compiler the priors of the model's parameters, so the compiler
# already refused such a block or, under the top-level mean-centering
# default, compiled it noncentered (.bt_R2_random_block_parameterization());
# this check remains for a block compiled without them (a rebuild).
.bt_R2_source_check_mean_centered <- function(random_term, prior){

  if(!identical(random_term$parameterization_resolved, "mean_centered") ||
     !identical(random_term$compile_mode, "sampled")){
    return(invisible(TRUE))
  }
  reason <- .bt_R2_source_zero_reason(random_term$sd_binding$R2, prior)
  if(is.null(reason)){
    return(invisible(TRUE))
  }
  .bt_R2_unavailable(paste0(
    "The mean-centered parameterization is unavailable for the random-effect block '", random_term$block_name,
    "': ", reason, ". Use the noncentered parameterization."),
    class = "BayesTools_R2_random_unavailable")
}

# Why the SDs of a block owned by the budget record 'record' are exactly zero
# (its external total has the point prior 'prior' at zero), or NULL.
.bt_R2_source_zero_reason <- function(record, prior){

  if(is.null(prior) || !.bt_R2_source_is_constant(prior) || !isTRUE(.bt_formula_numeric_point(prior) == 0)){
    return(NULL)
  }
  paste0("the total of the R-squared budget '", record$budget, "' that owns its SDs is the parameter '",
         record$source$name, "', whose prior is a point at zero, so the SDs of the block are exactly zero")
}

.bt_R2_source_stamp_prior_list <- function(prior_list, priors){

  for(i in seq_along(prior_list)){
    prior <- prior_list[[i]]
    name <- .bt_R2_prior_source_name(prior)
    if(length(name) == 0L){
      next
    }
    if(is.prior.R2(prior)){
      prior_list[[i]]$variance_source$prior <- priors[[name]]
    }else{
      attribute <- attr(prior, "R2_budget", exact = TRUE)
      attribute$source$prior <- priors[[name]]
      attr(prior_list[[i]], "R2_budget") <- attribute
    }
  }

  prior_list
}


# ---------------------------------------------------------------------------
# Prior laws and prior draws

# The prior laws of the coefficients of a budget with an external total are a
# product with the prior of the source: unavailable.
.bt_R2_source_term_law_unavailable <- function(prior){

  source <- prior$variance_source
  if(!identical(source$kind, "parameter")){
    return(invisible(TRUE))
  }
  .bt_R2_unavailable(paste0(
    "The prior distribution of the coefficients of the R-squared budget term '",
    gsub("__xXx__", ":", prior$term, fixed = TRUE), "' is unavailable: the total of the budget is the parameter '",
    source$name, "', so their distribution is a product with its prior. Use rng() for prior draws."),
    class = "BayesTools_R2_density_unavailable")
}

# Prior draws of an external source (a one-column matrix named by it), from
# the model's prior list when it holds the source, else from the prior that
# JAGS_fit() recorded; drawn once per registry, so that every budget term and
# the source's own column share them. The standalone draws of a coefficient
# (without a registry) use the source's own random numbers, also for a
# continuous mixture; joint draws (with a registry) of a mixture source remain
# unavailable.
.bt_R2_source_draws <- function(source, n, prior_list = list(), registry = NULL){

  key <- paste0("\rsource:", source$name)
  if(!is.null(registry) && exists(key, envir = registry, inherits = FALSE)){
    return(get(key, envir = registry, inherits = FALSE))
  }
  prior <- if(source$name %in% names(prior_list)) prior_list[[source$name]] else source$prior
  if(is.null(prior)){
    .bt_R2_source_unavailable(paste0("Prior draws of an R-squared budget whose total is the parameter '", source$name,
      "' need the prior of '", source$name, "', which JAGS_fit() records; include it in the prior list."))
  }
  if(!is.null(registry) && is.prior.mixture(prior)){
    .bt_R2_source_unavailable(paste0("Joint prior draws of an R-squared budget whose total is the parameter '",
      source$name, "' with a mixture prior are unavailable; rng() of a coefficient of the budget is available."))
  }
  draws <- matrix(as.numeric(rng(prior, n)), ncol = 1L, dimnames = list(NULL, source$name))
  if(!is.null(registry)){
    assign(key, draws, envir = registry)
  }
  draws
}

# The external sources of the budgets of a prior list whose priors the list
# holds (sampled through .bt_R2_source_draws() by the prior-sample generator).
.bt_R2_source_names <- function(prior_list){

  names <- unique(unlist(lapply(prior_list, .bt_R2_prior_source_name), use.names = FALSE))
  names[names %in% names(prior_list)]
}
