skip_if_not_test_profile("unit")

# R-squared budgets in factor slice blocks: a budget contributes its stochastic
# total node, a bound term the Gamma allocation coordinates of its units and its
# direction coordinates; coordinates the kernel cannot hold are declined.

.R2_block_data <- function(){
  set.seed(11)
  data.frame(x = stats::rnorm(40), z = stats::rnorm(40), f = factor(rep(c("a", "b", "c", "d"), 10)))
}
.R2_block_priors <- function(budget, formula = ~ x + z + f){
  JAGS_formula(formula, "mu", .R2_block_data(),
               list(intercept = prior("normal", list(0, 1)), R2 = budget))$prior_list
}

test_that("budget totals and term coordinates follow the convention, law and gate action", {

  terms <- c("mu_x", "mu_z", "mu_f")
  # gated, common convention, both gate actions: the Beta total and one Gamma
  # coordinate per term (exact law)
  for(action in c("remove", "redistribute")){
    priors <- .R2_block_priors(prior_R2(inclusion = prior("spike", list(0.5)), gate_action = action))
    sources <- JAGS_sampler_sources(priors, c("mu_R2", terms))
    expect_identical(sources$node, c(
      "mu_R2_variable",
      "prior_par_eta_mu_R2_allocation[1]", "prior_par_z_mu_x",
      "prior_par_eta_mu_R2_allocation[2]", "prior_par_z_mu_z",
      "prior_par_eta_mu_R2_allocation[3]", paste0("prior_par_z_mu_f[", 1:3, "]")
    ))
    expect_true(all(sources$status == "eligible"))
  }

  # linked convention: the Gamma coordinate H is the stochastic total
  linked <- .R2_block_priors(prior_R2(total = prior("beta", list(3, 2)), inclusion = prior("spike", list(0.5)),
                                      gate_action = "redistribute", model = R2_model(convention = "linked")))
  expect_identical(JAGS_sampler_sources(linked, "mu_R2")$node, "prior_par_H_mu_R2")

  # normal kernel: one allocation unit per coded coefficient
  kernel <- .R2_block_priors(prior_R2(inclusion = prior("spike", list(0.5)), model = R2_model(law = "normal")))
  expect_identical(JAGS_sampler_sources(kernel, "mu_f")$node, c(
    paste0("prior_par_eta_mu_R2_allocation[", 3:5, "]"), paste0("prior_par_z_mu_f[", 1:3, "]")
  ))

  # spike-and-slab total without gates: its slab
  spiked <- .R2_block_priors(prior_R2(total = prior_spike_and_slab(prior("beta", list(2, 2)),
                                                                   prior_inclusion = prior("spike", list(0.5)))))
  expect_identical(JAGS_sampler_sources(spiked, "mu_R2")$node, "mu_R2_variable")

  # ungated: the ordinary Beta total and the Dirichlet's Gamma coordinates
  ungated <- .R2_block_priors(prior_R2())
  expect_identical(JAGS_sampler_sources(ungated, c("mu_R2", "mu_z"))$node,
                   c("mu_R2", "prior_par_eta_mu_R2_allocation[2]", "prior_par_z_mu_z"))

  # a gated budget of one term keeps its single Gamma coordinate in the core
  single <- .R2_block_priors(prior_R2(inclusion = prior("spike", list(0.5))), formula = ~ x)
  expect_identical(JAGS_sampler_sources(single, "mu_x")$node,
                   c("prior_par_eta_mu_R2_allocation", "prior_par_z_mu_x"))
})

test_that("coordinates whose law reaches below the smallest double are declined, not approximated", {

  expect_true(BayesTools:::.bt_sampler_gamma_held(0.05))
  expect_false(BayesTools:::.bt_sampler_gamma_held(0.04))
  expect_true(BayesTools:::.bt_sampler_beta_held(0.05, 1))
  expect_false(BayesTools:::.bt_sampler_beta_held(0.04, 1))

  priors <- .R2_block_priors(prior_R2(inclusion = prior("spike", list(0.5)),
                                      allocation = R2_dirichlet(c(x = 0.01, z = 1, f = 1))))
  sources <- JAGS_sampler_sources(priors, "mu_x")
  expect_identical(sources$node, c("prior_par_z_mu_x", "prior_par_eta_mu_R2_allocation[1]"))
  expect_identical(sources$status, c("eligible", "declined"))
  expect_match(sources$reason[[2L]], "smallest shape 0.01", fixed = TRUE)

  blocks <- BayesTools:::.bt_sampler_block_declarations(list(c("mu_intercept", "mu_R2", "mu_x")), priors)
  expect_identical(blocks$declared$node, c("mu_intercept", "mu_R2_variable", "prior_par_z_mu_x"))
  expect_identical(blocks$declined$kind, "block")
  expect_identical(blocks$declined$prior, "mu_x")
  expect_identical(blocks$declined$block, 1L)
  expect_identical(blocks$declined$nodes, "prior_par_eta_mu_R2_allocation[1]")

  # a Beta total with a tiny first shape
  tiny <- .R2_block_priors(prior_R2(total = prior("beta", list(0.02, 2))))
  expect_identical(JAGS_sampler_sources(tiny, "mu_R2")$status, "declined")
  expect_identical(JAGS_sampler_sources(tiny, "mu_R2")$node, "mu_R2")
})

test_that("a block over a gated budget is claimed by the factor slice sampler", {

  skip_if_not_installed("rjags")
  data <- .R2_block_data()
  data$y <- 0.5 * data$x + stats::rnorm(nrow(data))
  formula_list <- list(mu = ~ x + z)
  formula_data_list <- list(mu = data[, c("x", "z")])
  formula_prior_list <- list(mu = list(intercept = prior("normal", list(0, 5)),
                                       R2 = prior_R2(inclusion = prior("spike", list(0.5)))))
  prior_list <- list(sigma = prior("normal", list(0, 5), list(0, Inf)))
  model_syntax <- "model{\n  for(i in 1:N){\n    y[i] ~ dnorm(mu[i], 1 / pow(sigma, 2))\n  }\n}"
  fit <- JAGS_fit(model_syntax, data = list(y = data$y, N = nrow(data)), prior_list = prior_list,
                  formula_list = formula_list, formula_data_list = formula_data_list,
                  formula_prior_list = formula_prior_list, chains = 1, adapt = 100, burnin = 50, sample = 100,
                  seed = 1, sampler_blocks = list(c("mu_intercept", "sigma", "mu_R2", "mu_x", "mu_z")))
  blocks <- attr(fit, "sampler_declarations")$blocks
  expected <- c("mu_intercept", "sigma", "mu_R2_variable", "prior_par_eta_mu_R2_allocation[1]", "prior_par_z_mu_x",
                "prior_par_eta_mu_R2_allocation[2]", "prior_par_z_mu_z")
  expect_setequal(blocks$node, expected)
  samplers <- fit$samplers
  slice <- samplers$Index.No[samplers$Sampler == "BayesTools::FactorSlice"]
  expect_length(unique(slice), 1L)
  # without a spike, 'mu_R2_full <- mu_R2_variable' is a direct copy, and JAGS
  # may report the node by the copy's name
  reported <- samplers$Node[samplers$Index.No == slice[[1L]]]
  expect_setequal(ifelse(reported == "mu_R2_full", "mu_R2_variable", reported), expected)
  gates <- samplers$Sampler[samplers$Node %in% c("mu_R2_gate[1]", "mu_R2_gate[2]")]
  expect_length(gates, 2L)
  expect_false(any(gates == "BayesTools::FactorSlice"))
})
