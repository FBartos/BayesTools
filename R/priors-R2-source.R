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
# JAGS_fit(). It must be a parameter with a prior in the model's prior list:
# a scalar prior whose support excludes negative values, or a point at a
# nonnegative number. A spike in a mixture prior (the budget null) is
# unavailable for now.
.bt_R2_source_check_prior <- function(name, prior_list, data = NULL, model_syntax = NULL, formulas = character()){

  context <- paste0("The total of an R-squared budget is the parameter '", name, "'")
  if(name %in% formulas){
    .bt_R2_source_stop(paste0(context, ", the output of the formula '", name,
      "', a deterministic node; the total must be an SD parameter of the model with its own prior."))
  }
  if(!name %in% names(prior_list)){
    reason <- if(name %in% names(data)){
      "is data of the model"
    }else if(is.character(model_syntax) &&
             grepl(paste0("(^|[^A-Za-z0-9_.])", gsub(".", "\\.", name, fixed = TRUE), "\\s*(\\[[^]]*\\])?\\s*(<-|=)"),
                   model_syntax)){
      "is a deterministic node of the model syntax"
    }else{
      "has no prior in the model's 'prior_list'"
    }
    .bt_R2_source_stop(paste0(context, ", which ", reason, "; the total must be an SD parameter of the model with ",
      "its own prior in 'prior_list' (or a point prior)."))
  }
  prior <- prior_list[[name]]
  components <- if(is.prior.mixture(prior)) unclass(prior) else list(prior)
  if(is.prior.mixture(prior) && any(vapply(components, is.prior.point, logical(1)))){
    .bt_R2_source_unavailable(paste0(context, ", whose prior has a point mass (a spike on the total); a spike ",
      "on the total of an R-squared budget is not yet available."))
  }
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
    support <- .posterior_support_from_prior(component)
    if(is.null(support) || support$bounds[[1L]] < 0){
      .bt_R2_source_stop(paste0(context, ", whose prior admits negative values; the total is an SD, so its prior ",
        "must exclude them (for example, a prior truncated at zero)."))
    }
  }

  prior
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
    output$prior_list <- .bt_R2_source_stamp_prior_list(output$prior_list, priors)
    if(!is.null(output$formula_design)){
      output$formula_design$prior_list <- .bt_R2_source_stamp_prior_list(output$formula_design$prior_list, priors)
      for(i in seq_along(output$formula_design$random_effects)){
        random_term <- output$formula_design$random_effects[[i]]
        source <- if(.bt_random_effect_is_R2_owned(random_term)) random_term$sd_binding$R2$source
        if(identical(source$kind, "parameter")){
          output$formula_design$random_effects[[i]]$sd_binding$R2$source$prior <- priors[[source$name]]
        }
      }
    }
    formula_output[[parameter]] <- output
  }

  formula_output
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
# the source's own column share them.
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
  if(is.prior.mixture(prior)){
    .bt_R2_source_unavailable(paste0("Joint prior draws of an R-squared budget whose total is the parameter '",
      source$name, "' with a mixture prior are unavailable."))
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
