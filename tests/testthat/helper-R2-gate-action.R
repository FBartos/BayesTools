# Budgets whose model texts test-priors-R2-gate-action.R compares with the
# texts of BayesTools 48862e58 (tests/results/R2-gate-action/<case>.txt). Each
# case takes 'gate_action' (NULL: the argument is not passed, as before it
# existed) and returns the formula and its prior list.
.R2_action_data <- function(){
  set.seed(7)
  data.frame(f = factor(rep(c("a", "b", "c"), each = 10)), x = stats::rnorm(30), z = stats::rnorm(30),
             w = stats::rnorm(30))
}
.R2_action_budget <- function(gate_action, ...){
  arguments <- list(...)
  if(!is.null(gate_action)){
    arguments$gate_action <- gate_action
  }
  do.call(prior_R2, arguments)
}
.R2_action_spike <- function(p, slab = prior("beta", list(1.5, 2))){
  prior_spike_and_slab(slab, prior_inclusion = prior("spike", list(p)))
}
.R2_action_case <- function(budget, formula = ~ x + z + f, extra = list()){
  list(formula = formula, prior_list = c(list(intercept = prior("normal", list(0, 1)), R2 = budget), extra))
}
.R2_action_cases <- list(
  gated_shared_spike = function(gate_action) .R2_action_case(.R2_action_budget(gate_action,
    terms = c("x", "z", "f"), total = .R2_action_spike(0.6), allocation = R2_dirichlet(c(1, 0.5, 2)),
    inclusion = prior("beta", list(1, 1)), model = R2_model(sigma = 1))),
  gated_fixed_terms_absent = function(gate_action) .R2_action_case(.R2_action_budget(gate_action,
    terms = c("x", "z", "f", "w"), allocation = R2_dirichlet(c(x = 1, z = 0.5, f = 2, w = 1.5)),
    inclusion = list(x = prior("spike", list(0.3)), f = prior("beta", list(2, 2))))),
  gated_linked = function(gate_action) .R2_action_case(.R2_action_budget(gate_action,
    terms = c("x", "z", "f"), total = prior("beta", list(3.5, 2)), allocation = R2_dirichlet(c(1, 0.5, 2)),
    inclusion = prior("beta", list(1, 1)), model = R2_model(convention = "linked"))),
  gated_conditioning = function(gate_action) .R2_action_case(.R2_action_budget(gate_action,
    terms = c("x", "z", "f"), total = prior("beta", list(4, 2)), allocation = R2_dirichlet(c(1, 0.5, 2)),
    inclusion = prior("spike", list(0.5)), model = R2_model(convention = "conditioning"))),
  gated_fixed_total = function(gate_action) .R2_action_case(.R2_action_budget(gate_action,
    terms = c("x", "z", "f"), allocation = R2_dirichlet(c(1, 0.5, 2)), inclusion = prior("beta", list(1, 1)),
    model = R2_model(concentration = "fixed_total"))),
  gated_normal_spike = function(gate_action) .R2_action_case(.R2_action_budget(gate_action,
    total = .R2_action_spike(0.7), inclusion = prior("spike", list(0.5)), model = R2_model(law = "normal"))),
  ungated_laplace_absent = function(gate_action) .R2_action_case(.R2_action_budget(gate_action,
    terms = c("x", "z", "f", "w"), model = R2_model(law = "laplace"))),
  excluded_point = function(gate_action) .R2_action_case(.R2_action_budget(gate_action,
    terms = c("x", "z", "f"), model = R2_model(contrast = "meandif")), extra = list(z = prior("spike", list(0)))),
  spike_only = function(gate_action) .R2_action_case(.R2_action_budget(gate_action,
    total = .R2_action_spike(0.5))),
  diluted = function(gate_action) .R2_action_case(.R2_action_budget(gate_action,
    inclusion = prior("spike", list(0.5)), dilution = 1)),
  ungated_full = function(gate_action) .R2_action_case(.R2_action_budget(gate_action,
    allocation = R2_dirichlet(c(x = 1, z = 0.5, f = 2)))),
  ungated_full_normal = function(gate_action) .R2_action_case(.R2_action_budget(gate_action,
    model = R2_model(law = "normal", convention = "linked"), total = prior("beta", list(4, 1))))
)
# The model text of a case: the formula syntax and the priors that
# JAGS_formula() binds, as JAGS_add_priors() emits them.
.R2_action_model_text <- function(case){
  formula <- JAGS_formula(case$formula, "mu", .R2_action_data(), case$prior_list)
  JAGS_add_priors(paste0("model{\n", formula$formula_syntax, "}\n"), formula$prior_list)
}
