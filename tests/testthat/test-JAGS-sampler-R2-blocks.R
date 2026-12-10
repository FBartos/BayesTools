skip_if_not_test_profile("unit")

# The total of an R-squared budget in factor slice blocks: a budget with gates
# or a spike-and-slab total contributes its stochastic total node, an ungated
# budget its plain Beta total; a total whose law the kernel cannot hold is
# declined with its node, and a bound term stays refused.

.R2_block_data <- function(){
  set.seed(11)
  data.frame(x = stats::rnorm(40), z = stats::rnorm(40), f = factor(rep(c("a", "b", "c", "d"), 10)))
}
.R2_block_priors <- function(budget, formula = ~ x + z + f, extra = list()){
  JAGS_formula(formula, "mu", .R2_block_data(),
               c(list(intercept = prior("normal", list(0, 1)), R2 = budget), extra))$prior_list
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
  linked <- .R2_block_priors(prior_R2(total = prior("beta", list(3, 2)), inclusion = prior("spike", list(0.5)),
                                      gate_action = "redistribute", model = R2_model(convention = "linked")))
  expect_identical(JAGS_sampler_sources(linked, "mu_R2")$node, "prior_par_H_mu_R2")

  # spike-and-slab total without gates: its slab
  spiked <- .R2_block_priors(prior_R2(total = prior_spike_and_slab(prior("beta", list(2, 2)),
                                                                   prior_inclusion = prior("spike", list(0.5)))))
  expect_identical(JAGS_sampler_sources(spiked, "mu_R2")$node, "mu_R2_variable")

  # a gated budget of one term
  single <- .R2_block_priors(prior_R2(inclusion = prior("spike", list(0.5))), formula = ~ x)
  expect_identical(JAGS_sampler_sources(single, "mu_R2")$node, "mu_R2_variable")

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
  expect_error(.bt_sampler_block_declarations(list(c("mu_intercept", "mu_R2")), empty),
               "the formula lacks or excludes every term of the R-squared budget 'R2'", fixed = TRUE,
               class = "BayesTools_sampler_declaration_error")
})

test_that("a total whose law reaches below the smallest double is declined with its node", {

  expect_true(.bt_sampler_gamma_held(0.05))
  expect_false(.bt_sampler_gamma_held(0.04))
  expect_true(.bt_sampler_beta_held(0.05, 1))
  expect_false(.bt_sampler_beta_held(0.04, 1))

  sigma <- list(sigma = prior("normal", list(0, 1), list(0, Inf)))
  tiny <- c(.R2_block_priors(prior_R2(total = prior("beta", list(0.04, 2)), inclusion = prior("spike", list(0.5)))),
            sigma)
  sources <- JAGS_sampler_sources(tiny, "mu_R2")
  expect_identical(sources$node, "mu_R2_variable")
  expect_identical(sources$status, "declined")
  expect_match(sources$reason, "Beta law (smallest first shape 0.04)", fixed = TRUE)
  blocks <- .bt_sampler_block_declarations(list(c("mu_intercept", "sigma", "mu_R2")), tiny)
  expect_identical(blocks$declared$node, c("mu_intercept", "sigma"))
  expect_identical(blocks$declined$kind, "block")
  expect_identical(blocks$declined$prior, "mu_R2")
  expect_identical(blocks$declined$block, 1L)
  expect_identical(blocks$declined$nodes, "mu_R2_variable")
  # with one other leaf the block itself is declined as well
  blocks <- .bt_sampler_block_declarations(list(c("mu_intercept", "mu_R2")), tiny)
  expect_identical(nrow(blocks$declared), 0L)
  expect_identical(blocks$declined$nodes, c("mu_R2_variable", "mu_intercept"))

  # the conditioning convention: the first shape of the smallest open
  # configuration, a - (A - A_min) = 2.04 - (3 - 1)
  conditioning <- function(a){
    .R2_block_priors(prior_R2(total = prior("beta", list(a, 2)), inclusion = prior("spike", list(0.5)),
                              gate_action = "redistribute", model = R2_model(convention = "conditioning")))
  }
  expect_identical(JAGS_sampler_sources(conditioning(2.04), "mu_R2")$status, "declined")
  expect_identical(JAGS_sampler_sources(conditioning(3), "mu_R2")$status, "eligible")

  # the linked convention: the Gamma shape b of H
  linked <- .R2_block_priors(prior_R2(total = prior("beta", list(3, 0.04)), inclusion = prior("spike", list(0.5)),
                                      gate_action = "redistribute", model = R2_model(convention = "linked")))
  sources <- JAGS_sampler_sources(linked, "mu_R2")
  expect_identical(sources$node, "prior_par_H_mu_R2")
  expect_identical(sources$status, "declined")
})

test_that("a block with the total of a gated budget is claimed by one factor slice sampler", {

  skip_if_not_installed("rjags")
  data <- .R2_block_data()
  data$y <- 0.5 * data$x + stats::rnorm(nrow(data))
  model_syntax <- "model{\n  for(i in 1:N){\n    y[i] ~ dnorm(mu[i], 1 / pow(sigma, 2))\n  }\n}"
  expected <- c("mu_intercept", "sigma", "mu_R2_variable")
  for(action in c("remove", "redistribute")){
    fit <- JAGS_fit(model_syntax, data = list(y = data$y, N = nrow(data)),
                    prior_list = list(sigma = prior("normal", list(0, 5), list(0, Inf))),
                    formula_list = list(mu = ~ x + z), formula_data_list = list(mu = data[, c("x", "z")]),
                    formula_prior_list = list(mu = list(
                      intercept = prior("normal", list(0, 5)),
                      R2 = prior_R2(inclusion = prior("spike", list(0.5)), gate_action = action))),
                    chains = 1, adapt = 100, burnin = 50, sample = 100, seed = 1,
                    sampler_blocks = list(c("mu_intercept", "sigma", "mu_R2")))
    expect_setequal(attr(fit, "sampler_declarations")$blocks$node, expected)
    samplers <- fit$samplers
    slice <- unique(samplers$Index.No[samplers$Sampler == "BayesTools::FactorSlice"])
    expect_length(slice, 1L)
    # under "remove" without a spike, 'mu_R2_full <- mu_R2_variable' is a
    # direct copy, and JAGS may report the node by the copy's name
    reported <- samplers$Node[samplers$Index.No == slice]
    expect_setequal(ifelse(reported == "mu_R2_full", "mu_R2_variable", reported), expected)
    gates <- samplers$Sampler[samplers$Node %in% c("mu_R2_gate[1]", "mu_R2_gate[2]")]
    expect_length(gates, 2L)
    expect_false(any(gates == "BayesTools::FactorSlice"))
  }
})
