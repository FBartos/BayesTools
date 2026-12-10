# The sampler policy of JAGS_fit() ('sampler_policy').
#
# NULL (the default) keeps the fit exactly as without the argument. "default"
# applies BayesTools' current rule set, and "jags" is the way back to JAGS'
# stock samplers: no sampler declaration of the caller, no sampler of the
# BayesTools module and no policy parameterization. A rule fills only what the
# caller left undeclared. The fit records the policy (attr(fit,
# "sampler_policy")): its name, the rules that applied, one row per choice a
# rule made, and, for "jags", the sampler arguments it ignored. Nothing that
# rebuilds or extends a fit executes a rule (the rule set may change between
# versions): JAGS_extend() keeps the compiled model and the record, and the
# formula rebuilds of JAGS_bridgesampling() and JAGS_formula_draws() read the
# parameterizations from the fitted design
# (.bt_formula_design_undeclared_parameterization()). The record is checked
# (.bt_sampler_policy_fit_record()), not executed.

.bt_sampler_policy_values <- c("default", "jags")

# The sampler arguments of JAGS_fit() that "jags" ignores (an argument at its
# default is not recorded as ignored).
.bt_sampler_policy_ignorable <- c("sampler_gates", "sampler_blocks", "sampler_joint",
                                  "sampler_probabilities", "sampler_nested_weights")

.bt_sampler_policy_stop <- function(...){

  stop(structure(
    class = c("BayesTools_sampler_policy_error", "BayesTools_sampler_declaration_error", "error", "condition"),
    list(message = paste0(...), call = NULL)
  ))
}

# The checked policy: NULL, or its value as a plain character scalar (names
# and other attributes dropped, so that every later reader compares a plain
# value).
.bt_check_sampler_policy <- function(sampler_policy){

  if(is.null(sampler_policy)){
    return(NULL)
  }
  if(!is.character(sampler_policy) || length(sampler_policy) != 1L || is.na(sampler_policy) ||
     !sampler_policy %in% .bt_sampler_policy_values){
    .bt_sampler_policy_stop(
      "The 'sampler_policy' argument must be NULL, \"default\", or \"jags\"."
    )
  }

  as.vector(sampler_policy)
}

# The rule names of a policy, in the order in which they apply. "default" is
# the current rule set: the orbit sampler of the full-model R-squared
# ("r2_orbit"). The whole-model mean-centering rule ("mean_centered") joins
# it after a MetaCentrum run over glmmBMA's battery and RoBMA's scenarios
# (the maintainer's decision P5 of 2026-12-04).
.bt_sampler_policy_rules <- function(policy){

  switch(policy,
    default = "r2_orbit",
    jags    = character()
  )
}

# The definition of a rule of the current rule set: what it fills of the
# declarations a caller left undeclared.
.bt_sampler_policy_rule <- function(rule){

  switch(rule,
    r2_orbit      = .bt_sampler_policy_rule_r2_orbit(),
    mean_centered = .bt_sampler_policy_rule_mean_centered(),
    stop("Internal error: unknown sampler policy rule '", rule, "'.", call. = FALSE)
  )
}

# Rule 'r2_orbit' (the orbit sampler of the full-model R-squared): every
# budget core under gate_action = "remove" with at least two units is
# declared to the sampler BayesTools::R2Orbit (R/JAGS-sampler-r2-orbit.R),
# which after the core's ordinary samplers redraws the coordinates that the
# likelihood does not read (the size and split of the closed and absent
# units' share) from their conditional; the posterior is unchanged. A
# caller's sampler_blocks, sampler_gates and sampler_joint keep their
# samplers: the orbit sampler embeds the samplers of the core's nodes and of
# any declared block that contains one. The fit records one choice per
# declared core (.bt_sampler_policy_choices()).
.bt_sampler_policy_rule_r2_orbit <- function(){

  list(r2_orbit = TRUE)
}

# Rule 'mean_centered' (whole-model mean-centering): a formula whose
# prior_random() declares no top-level 'parameterization' is compiled as under
# prior_random(parameterization = "mean_centered"): its blocks without their
# own random_block(parameterization = ) are mean-centered where they can be,
# except structured blocks (.bt_random_effect_mean_default_structure_reason()),
# and noncentered otherwise, with the reason recorded in the formula design.
.bt_sampler_policy_rule_mean_centered <- function(){

  list(parameterization = "mean_centered")
}

# The policy of a call of JAGS_fit(): NULL without one, otherwise its name,
# the rules that apply, and the sampler arguments that "jags" ignores (those
# set to a value other than their default).
.bt_sampler_policy_plan <- function(sampler_policy, sampler_gates, sampler_blocks, sampler_joint,
                                    sampler_probabilities, sampler_nested_weights){

  if(is.null(sampler_policy)){
    return(NULL)
  }
  ignored <- character()
  if(identical(sampler_policy, "jags")){
    set <- c(
      sampler_gates          = isTRUE(sampler_gates),
      sampler_blocks         = !is.null(sampler_blocks),
      sampler_joint          = !is.null(sampler_joint),
      sampler_probabilities  = length(sampler_probabilities) > 0L,
      sampler_nested_weights = isTRUE(sampler_nested_weights)
    )
    ignored <- names(set)[set]
  }

  list(name = sampler_policy, rules = .bt_sampler_policy_rules(sampler_policy), ignored = ignored)
}

# "jags" promises no sampler of the BayesTools JAGS module, whose gate and
# block samplers claim the nodes that its marker distributions (dbt_gate,
# dbt_block) observe and whose finite sampler claims the nodes that its tag
# functions (bt_finite_tag, bt_finite_witness_tag) read. A model syntax that
# uses a marker distribution (after '~') or calls a tag function (comments
# excluded) is refused before any backend work; the scientific distributions
# of the module (dbt_invgamma, dbt_lkj_*, ...) stay available.
.bt_sampler_policy_check_markers <- function(model_syntax){

  tokens <- .bt_jags_syntax_tokens(model_syntax)
  n <- length(tokens)
  called <- c(tokens[-1L], "") == "("
  distributions <- tokens[c("", tokens[-n]) == "~" & called]
  markers <- intersect(distributions, .bt_sampler_marker_distributions)
  if(length(markers) > 0L){
    .bt_sampler_policy_stop(
      "The model syntax uses the BayesTools sampler marker distribution '", markers[[1L]],
      "', but sampler_policy = \"jags\" uses only the stock samplers of JAGS. Remove the marker ",
      "from the model syntax, or fit without sampler_policy = \"jags\"."
    )
  }
  tags <- intersect(tokens[called], .bt_sampler_finite_functions)
  if(length(tags) > 0L){
    .bt_sampler_policy_stop(
      "The model syntax calls the BayesTools sampler tag function '", tags[[1L]],
      "', but sampler_policy = \"jags\" uses only the stock samplers of JAGS. Remove the tag ",
      "from the model syntax, or fit without sampler_policy = \"jags\"."
    )
  }

  invisible(TRUE)
}

# What the rules 'rules' fill, by declaration (the first rule that fills a
# declaration gives it), and which rule filled it.
.bt_sampler_policy_fills <- function(rules){

  fills <- list()
  sources <- list()
  for(rule in rules){
    fill <- .bt_sampler_policy_rule(rule)
    for(name in setdiff(names(fill), names(fills))){
      fills[[name]] <- fill[[name]]
      sources[[name]] <- rule
    }
  }

  list(values = fills, rules = sources)
}

# The top-level random-effect parameterization that a formula whose
# prior_random() declares none is compiled with under the rules 'rules':
# "noncentered" (the meaning of an undeclared parameterization without a
# policy) unless a rule fills it.
.bt_sampler_policy_parameterization <- function(rules){

  value <- .bt_sampler_policy_fills(rules)$values$parameterization
  if(is.null(value)) "noncentered" else value
}

# A prior_random() object whose undeclared top-level parameterization is
# 'parameterization' (the compilers read only resolved objects).
.bt_prior_random_resolve <- function(prior_random, parameterization){

  if(!is.null(prior_random) && is.null(prior_random$parameterization)){
    prior_random["parameterization"] <- list(parameterization)
  }

  prior_random
}

.bt_sampler_policy_choices_table <- function(){

  data.frame(rule = character(), parameter = character(), target = character(), value = character(),
             replaced = character(), reason = character(), stringsAsFactors = FALSE)
}

# The choices the rules of 'policy' made in the compiled formulas: one row per
# sampled random-effect block that took the top-level parameterization a rule
# filled (its formula's prior_random() declared none; 'formula_random_prior_list'
# as supplied). 'value' is the block's resolved parameterization, 'replaced'
# what the block would have had without the policy, 'reason' the reason the
# formula design records. Then one row per budget core declared to the orbit
# sampler ('r2_orbit', the declarations of attr(fit, "sampler_declarations"),
# NULL without any): the formula 'parameter' that owns it (NA for a budget
# bound outside the fit's formulas), the core's prior name as 'target',
# 'value' "orbit", nothing 'replaced' (the core keeps its other samplers) and
# the eligibility as 'reason'. Whether the factory owned the core is recorded
# with the declaration.
.bt_sampler_policy_choices <- function(policy, formula_random_prior_list, formula_design, r2_orbit = NULL){

  choices <- .bt_sampler_policy_choices_table()
  fills <- .bt_sampler_policy_fills(policy$rules)
  orbit_rule <- fills$rules[["r2_orbit"]]
  if(!is.null(orbit_rule)){
    for(i in seq_len(NROW(r2_orbit))){
      choices[nrow(choices) + 1L, ] <- list(
        orbit_rule, r2_orbit$parameter[[i]], r2_orbit$prior[[i]], "orbit", NA_character_,
        paste0("gate_action = \"remove\" with ", r2_orbit$units[[i]], " units")
      )
    }
  }
  rule <- fills$rules[["parameterization"]]
  if(is.null(rule)){
    return(choices)
  }
  for(parameter in names(formula_random_prior_list)){
    prior_random <- formula_random_prior_list[[parameter]]
    if(is.null(prior_random) || !is.null(prior_random$parameterization) ||
       !inherits(formula_design[[parameter]], "BayesTools_formula_design")){
      next
    }
    for(random_term in .bt_formula_design_sampled_random_effects(formula_design[[parameter]])){
      if(!identical(random_term$parameterization_origin, "default")){
        next
      }
      choices[nrow(choices) + 1L, ] <- list(
        rule, parameter, random_term$block_name, random_term$parameterization_resolved,
        "noncentered", random_term$parameterization_reason
      )
    }
  }

  choices
}

# The record of a fit under 'policy': the rules that applied (the rule
# "r2_orbit" only when it declared a core) and the choices they made.
.bt_sampler_policy_record <- function(policy, choices){

  applied <- policy$rules
  if(!"r2_orbit" %in% choices$rule){
    applied <- setdiff(applied, "r2_orbit")
  }
  list(
    name    = policy$name,
    rules   = applied,
    choices = choices,
    ignored = policy$ignored
  )
}

# The sampler policy record of a fit (NULL for a fit without a policy),
# checked: its fields; the 'choices' columns are character vectors, without
# NA in 'rule', 'target' and 'value' nor in the 'parameter' of a choice of a
# rule other than "r2_orbit", and each choice names a rule of the record;
# 'ignored' names sampler arguments. With the fitted formula designs
# 'formula_designs' (by parameter), each choice of the rule "r2_orbit" must
# name the pair of formula and budget core of one of the fit's orbit
# declarations (a formula NA or with a fitted design), and each other choice
# a sampled block of the design of its parameter whose parameterization came
# from the top-level default and resolved to the recorded value. A record
# that fails asks for a refit. It is never executed: its rules may be
# unknown to this version.
.bt_sampler_policy_fit_record <- function(fit, formula_designs = NULL){

  record <- attr(fit, "sampler_policy", exact = TRUE)
  if(is.null(record)){
    return(NULL)
  }
  # the outer shape first: a record that is no list has no fields to read
  valid <- is.list(record) && identical(names(record), c("name", "rules", "choices", "ignored"))
  if(valid){
    choices <- record$choices
    # a column is a plain character vector with one entry per row (a
    # character matrix would carry values that no check below reads)
    column <- function(x) is.character(x) && is.null(dim(x)) && length(x) == nrow(choices)
    valid <- is.character(record$name) && length(record$name) == 1L &&
      isTRUE(record$name %in% .bt_sampler_policy_values) &&
      is.character(record$rules) && !anyNA(record$rules) &&
      is.data.frame(choices) && identical(names(choices), names(.bt_sampler_policy_choices_table())) &&
      all(vapply(choices, column, logical(1))) &&
      !any(vapply(choices[c("rule", "target", "value")], anyNA, logical(1))) &&
      !anyNA(choices$parameter[choices$rule != "r2_orbit"]) &&
      all(choices$rule %in% record$rules) &&
      is.character(record$ignored) && all(record$ignored %in% .bt_sampler_policy_ignorable)
  }
  if(valid && !is.null(formula_designs)){
    orbit <- choices$rule == "r2_orbit"
    valid <- all(.bt_sampler_policy_choices_fitted(choices[!orbit, , drop = FALSE], formula_designs)) &&
      all(.bt_sampler_policy_orbit_fitted(choices[orbit, , drop = FALSE], formula_designs,
                                          attr(fit, "sampler_declarations", exact = TRUE)$r2_orbit))
  }
  if(!valid){
    .bt_stop_refit_required(
      "The fit's sampler policy record is malformed or does not match the fitted formula designs. ",
      "Refit the model with this version of BayesTools."
    )
  }

  record
}

# Whether each choice of a record names a sampled block of the fitted design
# of its parameter ('formula_designs', by parameter) whose parameterization
# came from the top-level default and resolved to the recorded value.
.bt_sampler_policy_choices_fitted <- function(choices, formula_designs){

  vapply(seq_len(nrow(choices)), function(i){
    design <- formula_designs[[choices$parameter[[i]]]]
    if(!inherits(design, "BayesTools_formula_design")){
      return(FALSE)
    }
    any(vapply(.bt_formula_design_sampled_random_effects(design), function(random_term){
      identical(random_term$block_name, choices$target[[i]]) &&
        identical(random_term$parameterization_origin, "default") &&
        identical(random_term$parameterization_resolved, choices$value[[i]])
    }, logical(1)))
  }, logical(1))
}

# Whether each orbit choice of a record ('choices', rule "r2_orbit") names the
# formula and budget core of one of the fit's orbit declarations ('declared'),
# with the value "orbit"; a formula that is not NA must have a fitted design
# ('formula_designs', by parameter).
.bt_sampler_policy_orbit_fitted <- function(choices, formula_designs, declared){

  vapply(seq_len(nrow(choices)), function(i){
    parameter <- choices$parameter[[i]]
    row <- which(declared$prior == choices$target[[i]])
    identical(choices$value[[i]], "orbit") && length(row) == 1L &&
      identical(declared$parameter[row], parameter) &&
      (is.na(parameter) || inherits(formula_designs[[parameter]], "BayesTools_formula_design"))
  }, logical(1))
}
