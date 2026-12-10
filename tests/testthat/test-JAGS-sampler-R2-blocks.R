skip_if_not_test_profile("unit")

# The total of an R-squared budget in factor slice blocks: a budget with gates,
# a spike-and-slab total or terms its formula lacks contributes its stochastic
# total node, an ungated budget its plain Beta total; a total with more than
# 1e-4 of its prior mass where a double rounds it to an endpoint is refused,
# a bound term stays refused, and every other prior joins a block as before.

.R2_block_data <- function(){
  set.seed(11)
  data.frame(x = stats::rnorm(40), z = stats::rnorm(40), w = stats::rnorm(40),
             f = factor(rep(c("a", "b", "c", "d"), 10)))
}
.R2_block_priors <- function(budget, formula = ~ x + z + f, extra = list(), data = .R2_block_data()){
  JAGS_formula(formula, "mu", data,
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

test_that("a budget total with material mass where a double rounds it to an endpoint is refused", {

  # on both sides of the tolerance (1e-4 of the prior mass at each endpoint):
  # the Beta mass rounding to zero and to one
  expect_null(.bt_sampler_endpoint_reason(0.0124, 1))
  expect_match(.bt_sampler_endpoint_reason(0.01, 1), "Beta(0.01, 1) total has 0.0585% of its prior mass where a double rounds it to zero", fixed = TRUE)
  expect_null(.bt_sampler_endpoint_reason(1, 0.25))
  expect_match(.bt_sampler_endpoint_reason(1, 0.2), "Beta(1, 0.2) total has 0.0561% of its prior mass where a double rounds it to one", fixed = TRUE)
  expect_match(.bt_sampler_endpoint_reason(0.0124, 4), "total has more than 0.0100% of its prior mass", fixed = TRUE)

  # gated totals
  .R2_block_refused(.R2_block_priors(.R2_block_gated(0.1, 0.1)),
                    "its Beta(0.1, 0.1) total has 1.20% of its prior mass where a double rounds it to one, which the factor slice sampler cannot hold.")
  .R2_block_refused(.R2_block_priors(.R2_block_gated(2, 0.04)),
                    "its Beta(2, 0.04) total has 23.3% of its prior mass where a double rounds it to one")
  sources <- JAGS_sampler_sources(.R2_block_priors(.R2_block_gated(0.1, 0.1)), "mu_R2")
  expect_identical(sources$node, NA_character_)
  expect_identical(sources$status, "declined")
  for(shapes in list(c(0.04, 2), c(1, 0.25))){
    sources <- JAGS_sampler_sources(.R2_block_priors(.R2_block_gated(shapes[1], shapes[2])), "mu_R2")
    expect_identical(sources$node, "mu_R2_variable", label = toString(shapes))
    expect_identical(sources$status, "eligible", label = toString(shapes))
  }

  # a spike-and-slab total with an endpoint-heavy slab
  spiked <- .R2_block_priors(prior_R2(total = prior_spike_and_slab(prior("beta", list(0.1, 0.1)),
                                                                   prior_inclusion = prior("spike", list(0.5)))))
  sources <- JAGS_sampler_sources(spiked, "mu_R2")
  expect_identical(sources$node, NA_character_)
  expect_identical(sources$status, "declined")
  .R2_block_refused(spiked, "its Beta(0.1, 0.1) total has 1.20% of its prior mass where a double rounds it to one")

  # the conditioning convention: the laws the model can reach, from the
  # smallest open configuration (a - (A - A_min), b + (A - A_min)) to every
  # term open, and (a, b) where no term is always open
  conditioning <- function(a, b, formula = ~ x + z + f, terms = NULL, inclusion = prior("spike", list(0.5))){
    .R2_block_priors(prior_R2(terms = terms, total = prior("beta", list(a, b)), inclusion = inclusion,
                              gate_action = "redistribute", model = R2_model(convention = "conditioning")),
                     formula = formula)
  }
  sources <- JAGS_sampler_sources(conditioning(3, 2), "mu_R2")
  expect_identical(sources$node, "mu_R2_variable")
  expect_identical(sources$status, "eligible")
  sources <- JAGS_sampler_sources(conditioning(2.01, 2), "mu_R2")
  expect_identical(sources$node, NA_character_)
  expect_identical(sources$status, "declined")
  .R2_block_refused(conditioning(2.01, 2), "its Beta(0.01, 4) total has 0.0595% of its prior mass where a double rounds it to zero")
  # the upper end: every term open (here also no term open)
  .R2_block_refused(conditioning(4, 0.2), "its Beta(4, 0.2) total has 0.0790% of its prior mass where a double rounds it to one")
  expect_identical(JAGS_sampler_sources(conditioning(4, 0.3), "mu_R2")$status, "eligible")
  .R2_block_refused(conditioning(1.5, 0.2, ~ x + z), "its Beta(1.5, 0.2) total has 0.0626% of its prior mass where a double rounds it to one")
  # 'x' always open and 'z' gated: (4, 0.2) only with every term open
  only_z <- list(z = prior("spike", list(0.5)))
  .R2_block_refused(conditioning(4, 0.2, ~ x + z, terms = c("x", "z"), inclusion = only_z),
                    "its Beta(4, 0.2) total has 0.0790% of its prior mass where a double rounds it to one")
  # 'w' absent: with 'x' always open the laws are Beta(1, 2.1) and Beta(2, 1.1)
  # and the reference Beta(3, 0.1) is never reached; with every term gated it is
  sources <- JAGS_sampler_sources(conditioning(3, 0.1, ~ x + z, terms = c("x", "z", "w"), inclusion = only_z), "mu_R2")
  expect_identical(sources$node, "mu_R2_variable")
  expect_identical(sources$status, "eligible")
  .R2_block_refused(conditioning(3, 0.1, ~ x + z, terms = c("x", "z", "w")),
                    "its Beta(3, 0.1) total has 2.74% of its prior mass where a double rounds it to one")
  # a spike-and-slab total reaches the reference pair through its spike: the
  # slab law is Beta(2, 1.1), the spike state samples Beta(3, 0.1)
  spike_total <- prior_spike_and_slab(prior("beta", list(3, 0.1)), prior_inclusion = prior("spike", list(0.5)))
  .R2_block_refused(.R2_block_priors(prior_R2(terms = c("x", "z", "w"), total = spike_total, gate_action = "redistribute",
                                              model = R2_model(convention = "conditioning")), formula = ~ x + z),
                    "its Beta(3, 0.1) total has 2.74% of its prior mass where a double rounds it to one")

  # the linked convention: the law Beta(A_open, b) of the total, whose mass
  # at one is largest with every term open
  linked <- function(b){
    .R2_block_priors(.R2_block_gated(3, b, gate_action = "redistribute", model = R2_model(convention = "linked")))
  }
  expect_identical(JAGS_sampler_sources(linked(0.3), "mu_R2")$node, "prior_par_H_mu_R2")
  .R2_block_refused(linked(0.2), "its Beta(3, 0.2) total has 0.0740% of its prior mass where a double rounds it to one")

  # dilution: the aliased gated terms 'x' and 'xd' are never open together, so
  # the largest reachable configuration holds one of them, and the law with
  # every term open is never reached (conditioning: Beta(1, 2.2) and
  # Beta(2, 1.2), not Beta(3, 0.2); linked: Beta(1, 0.25), not Beta(2, 0.25))
  aliased <- function(a, b, convention, terms, ...){
    data <- .R2_block_data()
    data$xd <- data$x
    .R2_block_priors(prior_R2(terms = terms, total = prior("beta", list(a, b)),
                              inclusion = list(x = prior("spike", list(0.5)), xd = prior("spike", list(0.5))),
                              gate_action = "redistribute", dilution = 1, model = R2_model(convention = convention), ...),
                     formula = stats::reformulate(terms), data = data)
  }
  for(case in list(list(3, 0.2, "conditioning", c("x", "xd", "w")), list(2, 0.25, "linked", c("x", "xd")))){
    sources <- JAGS_sampler_sources(do.call(aliased, case), "mu_R2")
    expect_identical(sources$status, "eligible", label = case[[3]])
  }
  # the largest reachable configuration has the largest open concentration,
  # not the most open terms: with concentrations 1 and 2 the linked total
  # reaches Beta(1, 0.25) and Beta(2, 0.25)
  .R2_block_refused(aliased(3, 0.25, "linked", c("x", "xd"), allocation = R2_dirichlet(c(x = 1, xd = 2))),
                    "its Beta(2, 0.25) total has 0.0108% of its prior mass where a double rounds it to one")

  # an ungated total follows the same rule
  .R2_block_refused(.R2_block_priors(prior_R2(total = prior("beta", list(0.1, 0.1)))),
                    "its Beta(0.1, 0.1) total has 1.20% of its prior mass where a double rounds it to one")
  sources <- JAGS_sampler_sources(.R2_block_priors(prior_R2(total = prior("beta", list(1, 1)))), "mu_R2")
  expect_identical(sources$node, "mu_R2")
  expect_identical(sources$status, "eligible")
  # each endpoint on its own: Beta(0.0124, 0.18) has 9.19e-5 of its mass at
  # zero and 7.67e-5 at one (1.69e-4 together)
  sources <- JAGS_sampler_sources(.R2_block_priors(prior_R2(total = prior("beta", list(0.0124, 0.18)))), "mu_R2")
  expect_identical(sources$status, "eligible")

  # every other prior joins a block as before: plain, truncated and
  # hierarchical Beta priors
  plain <- list(mu = prior("normal", list(0, 1)), k = prior("uniform", list(1, 3)),
                rho = prior("beta", list(0.1, 0.1)), truncated = prior("beta", list(0.1, 0.1), list(0.5, 1)),
                hierarchical = prior("beta", list(expression(k), 2)))
  sources <- JAGS_sampler_sources(plain)
  expect_identical(sources$node, names(plain))
  expect_identical(sources$status, rep("eligible", 5L))
  blocks <- .bt_sampler_block_declarations(list(names(plain)), plain)
  expect_identical(blocks$declared$node, names(plain))
  expect_identical(nrow(blocks$declined), 0L)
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
    one_unit     = list(budget = prior_R2(inclusion = prior("spike", list(0.5))), formula = ~ x),
    spiked       = list(budget = prior_R2(total = prior_spike_and_slab(prior("beta", list(2, 2)),
                                                                       prior_inclusion = prior("spike", list(0.5)))))
  )
  for(name in names(cases)){
    case <- cases[[name]]
    nodes <- if(is.null(case$nodes)) expected else case$nodes
    fit <- .R2_block_fit(case$budget, if(is.null(case$formula)) ~ x + z else case$formula)
    expect_setequal(attr(fit, "sampler_declarations")$blocks$node, nodes)
    expect_setequal(.R2_block_slice_nodes(fit), nodes)
    # the gates and the spike indicator keep their samplers
    gates <- fit$samplers$Sampler[grepl("^mu_R2_(gate|indicator)", fit$samplers$Node)]
    expect_gt(length(gates), 0L, label = name)
    expect_false(any(gates == "BayesTools::FactorSlice"), label = name)
  }
})

test_that("a hierarchical Beta prior joins a block as before", {

  skip_if_not_installed("rjags")
  set.seed(2)
  fit <- JAGS_fit("model{\n  for(i in 1:N){\n    y[i] ~ dbern(rho)\n  }\n}",
                  data = list(y = stats::rbinom(30, 1, 0.3), N = 30L),
                  prior_list = list(k = prior("uniform", list(1, 3)), rho = prior("beta", list(expression(k), 2))),
                  chains = 1, adapt = 100, burnin = 50, sample = 100, seed = 1,
                  sampler_blocks = list(c("k", "rho")))
  expect_setequal(attr(fit, "sampler_declarations")$blocks$node, c("k", "rho"))
  expect_setequal(.R2_block_slice_nodes(fit), c("k", "rho"))
})
