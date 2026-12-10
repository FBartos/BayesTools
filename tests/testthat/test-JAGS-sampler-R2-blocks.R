skip_if_not_test_profile("unit")

# The total of an R-squared budget in factor slice blocks: a budget with gates,
# a spike-and-slab total or terms its formula lacks contributes its stochastic
# total node, an ungated budget its plain Beta total; a total (or a Beta
# prior) with more than 1e-4 of its prior mass where a double rounds it to
# an endpoint is refused, and a bound term stays refused.

.R2_block_data <- function(){
  set.seed(11)
  data.frame(x = stats::rnorm(40), z = stats::rnorm(40), w = stats::rnorm(40),
             f = factor(rep(c("a", "b", "c", "d"), 10)))
}
.R2_block_priors <- function(budget, formula = ~ x + z + f, extra = list()){
  JAGS_formula(formula, "mu", .R2_block_data(),
               c(list(intercept = prior("normal", list(0, 1)), R2 = budget), extra))$prior_list
}
.R2_block_gated <- function(a, b, ...){
  prior_R2(total = prior("beta", list(a, b)), inclusion = prior("spike", list(0.5)), ...)
}
.R2_block_refused <- function(priors, message){
  expect_error(.bt_sampler_block_declarations(list(c("mu_intercept", "mu_R2")), priors),
               paste0("Prior 'mu_R2' cannot join a block of 'sampler_blocks': ", message), fixed = TRUE,
               class = "BayesTools_sampler_declaration_error")
}

test_that("a budget total resolves to its stochastic node by convention and gate action", {

  # gated, common convention, both gate actions: the Beta total
  for(action in c("remove", "redistribute")){
    priors <- .R2_block_priors(prior_R2(inclusion = prior("spike", list(0.5)), gate_action = action))
    sources <- JAGS_sampler_sources(priors, c("mu_intercept", "mu_R2"))
    expect_identical(sources$node, c("mu_intercept", "mu_R2_variable"), label = action)
    expect_identical(sources$status, rep("eligible", 2L), label = action)
    blocks <- .bt_sampler_block_declarations(list(c("mu_intercept", "mu_R2")), priors)
    expect_identical(blocks$declared$node, c("mu_intercept", "mu_R2_variable"), label = action)
    expect_identical(nrow(blocks$declined), 0L, label = action)
  }

  # linked convention: the Gamma coordinate H is the stochastic total
  linked <- .R2_block_priors(.R2_block_gated(3, 2, gate_action = "redistribute",
                                             model = R2_model(convention = "linked")))
  expect_identical(JAGS_sampler_sources(linked, "mu_R2")$node, "prior_par_H_mu_R2")

  # spike-and-slab total without gates: its slab
  spiked <- .R2_block_priors(prior_R2(total = prior_spike_and_slab(prior("beta", list(2, 2)),
                                                                   prior_inclusion = prior("spike", list(0.5)))))
  expect_identical(JAGS_sampler_sources(spiked, "mu_R2")$node, "mu_R2_variable")

  # a gated budget of one term
  single <- .R2_block_priors(prior_R2(inclusion = prior("spike", list(0.5))), formula = ~ x)
  expect_identical(JAGS_sampler_sources(single, "mu_R2")$node, "mu_R2_variable")

  # a budget whose formula lacks one of its terms, without gates or a spike
  absent <- .R2_block_priors(prior_R2(terms = c("x", "z", "w")), formula = ~ x + z)
  sources <- JAGS_sampler_sources(absent, "mu_R2")
  expect_identical(sources$node, "mu_R2_variable")
  expect_identical(sources$status, "eligible")

  # ungated: the plain Beta total, as before
  ungated <- .R2_block_priors(prior_R2())
  sources <- JAGS_sampler_sources(ungated, "mu_R2")
  expect_identical(sources$node, "mu_R2")
  expect_identical(sources$status, "eligible")

  # a bound term stays refused
  sources <- JAGS_sampler_sources(.R2_block_priors(prior_R2(inclusion = prior("spike", list(0.5)))), "mu_x")
  expect_identical(sources$node, NA_character_)
  expect_identical(sources$status, "declined")
  expect_identical(sources$reason, "its bound R-squared coefficient is deterministic")

  # the empty configuration ("remove": the formula lacks every term) is refused
  empty <- .R2_block_priors(prior_R2(terms = c("f", "z"), total = prior("beta", list(2, 3))), formula = ~ x,
                            extra = list(x = prior("normal", list(0, 1))))
  sources <- JAGS_sampler_sources(empty, "mu_R2")
  expect_identical(sources$status, "declined")
  expect_identical(sources$node, NA_character_)
  .R2_block_refused(empty, "the formula lacks or excludes every term of the R-squared budget 'R2'")
})

test_that("a total or a Beta prior with material mass where a double rounds it to an endpoint is refused", {

  # on both sides of the tolerance (1e-4 of the prior mass): the Beta mass
  # rounding to zero and to one, and the Gamma mass rounding to zero
  expect_null(.bt_sampler_endpoint_reason("total", 0.0124, 1))
  expect_match(.bt_sampler_endpoint_reason("total", 0.01, 1), "Beta(0.01, 1) total has 0.058% of its prior mass where a double rounds it to zero", fixed = TRUE)
  expect_null(.bt_sampler_endpoint_reason("total", 1, 0.25))
  expect_match(.bt_sampler_endpoint_reason("total", 1, 0.2), "Beta(1, 0.2) total has 0.056% of its prior mass where a double rounds it to one", fixed = TRUE)
  expect_null(.bt_sampler_endpoint_reason("total", 0.0124))
  expect_match(.bt_sampler_endpoint_reason("total", 0.01), "Gamma(0.01, 1) total has 0.059% of its prior mass where a double rounds it to zero, which the factor slice sampler's log scale", fixed = TRUE)

  # gated totals
  .R2_block_refused(.R2_block_priors(.R2_block_gated(0.1, 0.1)),
                    "its Beta(0.1, 0.1) total has 1.2% of its prior mass where a double rounds it to one, which the factor slice sampler's log-odds scale cannot hold.")
  .R2_block_refused(.R2_block_priors(.R2_block_gated(2, 0.04)),
                    "its Beta(2, 0.04) total has 23% of its prior mass where a double rounds it to one")
  sources <- JAGS_sampler_sources(.R2_block_priors(.R2_block_gated(0.1, 0.1)), "mu_R2")
  expect_identical(sources$node, NA_character_)
  expect_identical(sources$status, "declined")
  for(shapes in list(c(0.04, 2), c(1, 0.25))){
    sources <- JAGS_sampler_sources(.R2_block_priors(.R2_block_gated(shapes[1], shapes[2])), "mu_R2")
    expect_identical(sources$node, "mu_R2_variable", label = toString(shapes))
    expect_identical(sources$status, "eligible", label = toString(shapes))
  }

  # the conditioning convention: the shapes of the smallest open configuration,
  # (a - (A - A_min), b + (A - A_min)) = (a - 2, 4)
  conditioning <- function(a){
    .R2_block_priors(.R2_block_gated(a, 2, gate_action = "redistribute", model = R2_model(convention = "conditioning")))
  }
  sources <- JAGS_sampler_sources(conditioning(3), "mu_R2")
  expect_identical(sources$node, "mu_R2_variable")
  expect_identical(sources$status, "eligible")
  sources <- JAGS_sampler_sources(conditioning(2.01), "mu_R2")
  expect_identical(sources$node, NA_character_)
  expect_identical(sources$status, "declined")
  .R2_block_refused(conditioning(2.01), "its Beta(0.01, 4) total has 0.06% of its prior mass where a double rounds it to zero")

  # the linked convention: the Gamma shape b of H
  linked <- function(b){
    .R2_block_priors(.R2_block_gated(3, b, gate_action = "redistribute", model = R2_model(convention = "linked")))
  }
  expect_identical(JAGS_sampler_sources(linked(0.04), "mu_R2")$node, "prior_par_H_mu_R2")
  .R2_block_refused(linked(0.01), "its Gamma(0.01, 1) total coordinate has 0.059% of its prior mass where a double rounds it to zero")

  # an ungated total and a plain Beta prior follow the same rule; other
  # Beta priors are unchanged
  .R2_block_refused(.R2_block_priors(prior_R2(total = prior("beta", list(0.1, 0.1)))),
                    "its Beta(0.1, 0.1) total has 1.2% of its prior mass where a double rounds it to one")
  sources <- JAGS_sampler_sources(.R2_block_priors(prior_R2(total = prior("beta", list(1, 1)))), "mu_R2")
  expect_identical(sources$node, "mu_R2")
  expect_identical(sources$status, "eligible")
  plain <- list(mu = prior("normal", list(0, 1)), rho = prior("beta", list(0.1, 0.1)),
                truncated = prior("beta", list(0.1, 0.1), list(0.1, 0.9)))
  expect_error(.bt_sampler_block_declarations(list(c("mu", "rho")), plain),
               "Prior 'rho' cannot join a block of 'sampler_blocks': its Beta(0.1, 0.1) prior has 1.2% of its prior mass where a double rounds it to one",
               fixed = TRUE, class = "BayesTools_sampler_declaration_error")
  expect_identical(JAGS_sampler_sources(plain, "truncated")$status, "eligible")
})

# A one-chain fit of a Gaussian model with the block of the intercept, sigma
# and the budget's total, and the nodes of its one factor slice sampler (JAGS
# may report '<total>_variable' by its direct copy '<total>_full').
.R2_block_fit <- function(budget, formula = ~ x + z){
  data <- .R2_block_data()
  data$y <- 0.5 * data$x + stats::rnorm(nrow(data))
  JAGS_fit("model{\n  for(i in 1:N){\n    y[i] ~ dnorm(mu[i], 1 / pow(sigma, 2))\n  }\n}",
           data = list(y = data$y, N = nrow(data)),
           prior_list = list(sigma = prior("normal", list(0, 5), list(0, Inf))),
           formula_list = list(mu = formula), formula_data_list = list(mu = data[, c("x", "z", "f")]),
           formula_prior_list = list(mu = list(intercept = prior("normal", list(0, 5)), R2 = budget)),
           chains = 1, adapt = 100, burnin = 50, sample = 100, seed = 1,
           sampler_blocks = list(c("mu_intercept", "sigma", "mu_R2")))
}
.R2_block_slice_nodes <- function(fit){
  samplers <- fit$samplers
  slice <- unique(samplers$Index.No[samplers$Sampler == "BayesTools::FactorSlice"])
  expect_length(slice, 1L)
  sub("_R2_full$", "_R2_variable", samplers$Node[samplers$Index.No %in% slice])
}

test_that("a block with the total of a budget is claimed by one factor slice sampler", {

  skip_if_not_installed("rjags")
  expected <- c("mu_intercept", "sigma", "mu_R2_variable")
  cases <- list(
    remove       = list(budget = prior_R2(inclusion = prior("spike", list(0.5)), gate_action = "remove")),
    redistribute = list(budget = prior_R2(inclusion = prior("spike", list(0.5)), gate_action = "redistribute")),
    linked       = list(budget = .R2_block_gated(3, 2, gate_action = "redistribute", model = R2_model(convention = "linked")),
                        formula = ~ x + z + f, nodes = c("mu_intercept", "sigma", "prior_par_H_mu_R2")),
    conditioning = list(budget = .R2_block_gated(4, 2, gate_action = "redistribute",
                                                 model = R2_model(convention = "conditioning")),
                        formula = ~ x + z + f),
    one_unit     = list(budget = prior_R2(inclusion = prior("spike", list(0.5))), formula = ~ x)
  )
  for(name in names(cases)){
    case <- cases[[name]]
    nodes <- if(is.null(case$nodes)) expected else case$nodes
    fit <- .R2_block_fit(case$budget, if(is.null(case$formula)) ~ x + z else case$formula)
    expect_setequal(attr(fit, "sampler_declarations")$blocks$node, nodes)
    expect_setequal(.R2_block_slice_nodes(fit), nodes)
    gates <- fit$samplers$Sampler[startsWith(fit$samplers$Node, "mu_R2_gate")]
    expect_gt(length(gates), 0L, label = name)
    expect_false(any(gates == "BayesTools::FactorSlice"), label = name)
  }
})
