# The sampler policy of JAGS_fit() ('sampler_policy').
#
# NULL (the default) keeps the fit exactly as without the argument. "default"
# applies BayesTools' current rule set, and "jags" is the way back to JAGS'
# stock samplers: no sampler declaration of the caller and no policy
# parameterization. A rule fills only what the caller left undeclared. The fit
# records the policy (attr(fit, "sampler_policy")): its name, the rules that
# applied, one row per choice a rule made, and, for "jags", the sampler
# arguments it ignored. Everything that rebuilds a fit (JAGS_extend() and the
# formula rebuild of JAGS_bridgesampling()) reads the record, never the
# current rule set, which may change between versions.

.bt_sampler_policy_values <- c("default", "jags")

# The sampler arguments of JAGS_fit() that "jags" ignores, with their
# defaults (an argument at its default is not recorded as ignored).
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
# the current rule set: the whole-model mean-centering rule
# ("mean_centered") joins it after a MetaCentrum run over glmmBMA's battery
# and RoBMA's scenarios (the maintainer's decision P5 of 2026-12-04).
.bt_sampler_policy_rules <- function(policy){

  switch(policy,
    default = character(),
    jags    = character()
  )
}

# The definition of a rule: what it fills of the declarations a caller left
# undeclared. A record whose rule this version does not know cannot be
# reproduced.
.bt_sampler_policy_rule <- function(rule){

  switch(rule,
    mean_centered = .bt_sampler_policy_rule_mean_centered(),
    .bt_stop_refit_required(
      "The fit's sampler policy record names the rule '", rule, "', which this version of BayesTools ",
      "does not provide. Refit the model with this version of BayesTools."
    )
  )
}

# Rule 'mean_centered' (whole-model mean-centering): a formula whose
# prior_random() declares no top-level 'parameterization' is compiled as under
# prior_random(parameterization = "mean_centered"): its blocks without their
# own random_block(parameterization = ) are mean-centered where they can be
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
# dbt_block) observe. A model syntax that uses a marker distribution (after
# '~', comments excluded) is refused before any backend work; the scientific
# distributions of the module (dbt_invgamma, dbt_lkj_*, ...) stay available.
.bt_sampler_policy_check_markers <- function(model_syntax){

  tokens <- .bt_jags_syntax_tokens(model_syntax)
  n <- length(tokens)
  distributions <- tokens[c("", tokens[-n]) == "~" & c(tokens[-1L], "") == "("]
  markers <- intersect(distributions, .bt_sampler_marker_distributions)
  if(length(markers) > 0L){
    .bt_sampler_policy_stop(
      "The model syntax uses the BayesTools sampler marker distribution '", markers[[1L]],
      "', but sampler_policy = \"jags\" uses only the stock samplers of JAGS. Remove the marker ",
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
# formula design records.
.bt_sampler_policy_choices <- function(policy, formula_random_prior_list, formula_design){

  choices <- .bt_sampler_policy_choices_table()
  rule <- .bt_sampler_policy_fills(policy$rules)$rules[["parameterization"]]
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

.bt_sampler_policy_record <- function(policy, choices){

  list(
    name    = policy$name,
    rules   = policy$rules,
    choices = choices,
    ignored = policy$ignored
  )
}

# The sampler policy record of a fit (NULL for a fit without a policy), checked
# before a rebuild reproduces its choices.
.bt_sampler_policy_fit_record <- function(fit){

  record <- attr(fit, "sampler_policy", exact = TRUE)
  if(is.null(record)){
    return(NULL)
  }
  valid <- is.list(record) && identical(names(record), c("name", "rules", "choices", "ignored")) &&
    is.character(record$name) && length(record$name) == 1L && record$name %in% .bt_sampler_policy_values &&
    is.character(record$rules) && !anyNA(record$rules) &&
    is.data.frame(record$choices) &&
    identical(names(record$choices), names(.bt_sampler_policy_choices_table())) &&
    is.character(record$ignored) && !anyNA(record$ignored)
  if(!valid){
    .bt_stop_refit_required(
      "The fit's sampler policy record is malformed. Refit the model with this version of BayesTools."
    )
  }
  # every recorded rule must be one this version provides
  .bt_sampler_policy_fills(record$rules)

  record
}

# The top-level parameterization that an undeclared prior_random() of a
# rebuilt formula takes: the one the rules of the fit's record filled, or
# "noncentered" for a fit without a policy.
.bt_sampler_policy_fit_parameterization <- function(fit){

  record <- .bt_sampler_policy_fit_record(fit)
  .bt_sampler_policy_parameterization(if(is.null(record)) character() else record$rules)
}
