skip_if_not_test_profile("unit")

# attr(total, "init_range") <- c(lower, upper) on the Beta total of
# prior_R2() (the slab of a spike-and-slab total): the start of the budget's
# total R-squared r in the model, on the node that is r.

with_init_range <- function(prior, range){
  attr(prior, "init_range") <- range
  prior
}

expect_init_range_refusal <- function(expr, reason, parameter = NULL, component = NULL){
  condition <- expect_error(expr, class = "BayesTools_init_range_invalid")
  expect_s3_class(condition, c("BayesTools_init_range_invalid", "BayesTools_prior_input", "error", "condition"),
                  exact = TRUE)
  expect_identical(condition$reason, reason)
  if(!is.null(parameter)){
    expect_identical(condition$parameter, parameter)
  }
  if(!is.null(component)){
    expect_identical(condition$component, component)
  }
  invisible(condition)
}

R2_init_data <- function(){
  withr::with_seed(20261202, data.frame(
    x  = stats::rnorm(40),
    z  = stats::rnorm(40),
    w  = stats::rnorm(40),
    id = factor(rep(seq_len(8), length.out = 40))
  ))
}

# the bound prior list of 'mu' as JAGS_fit() initializes it
R2_init_priors <- function(formula, budget, prior_random = NULL, data = R2_init_data()){
  out <- suppressMessages(JAGS_formula(formula, "mu", data, list(intercept = prior("normal", list(0, 1)), R2 = budget),
                                       prior_random = prior_random))
  BayesTools:::.complete_factor_metadata_prior_list(out$prior_list)
}

R2_init_beta <- function(a, b, range) with_init_range(prior("beta", list(a, b)), range)

test_that("the total's range starts r inside it for every form of a budget", {

  range <- c(0.05, 0.5)
  model <- function(...) R2_model(sigma = 1, ...)
  spike_total <- function(inclusion) prior_spike_and_slab(R2_init_beta(1, 1, range), prior_inclusion = inclusion)
  # form = list(formula, budget, node of r, random effects)
  forms <- list(
    exact          = list(~ x + z, prior_R2(total = R2_init_beta(1, 1, range), model = model()), "mu_R2"),
    redistribute   = list(~ x + z, prior_R2(total = R2_init_beta(1, 1, range), gate_action = "redistribute",
                                            model = model()), "mu_R2"),
    normal         = list(~ x + z, prior_R2(total = R2_init_beta(1, 1, range), model = model(law = "normal")), "mu_R2"),
    laplace        = list(~ x + z, prior_R2(total = R2_init_beta(1, 1, range), model = model(law = "laplace")), "mu_R2"),
    linked         = list(~ x + z, prior_R2(total = R2_init_beta(2, 1, range), gate_action = "redistribute",
                                            model = model(convention = "linked")), "mu_R2"),
    conditioning   = list(~ x + z, prior_R2(terms = c("x", "z", "w"), total = R2_init_beta(4, 1, range),
                                            gate_action = "redistribute", model = model(convention = "conditioning")), "mu_R2"),
    absent_remove  = list(~ x + z, prior_R2(terms = c("x", "z", "w"), total = R2_init_beta(1, 1, range), model = model()),
                          "mu_R2_variable"),
    gated_remove   = list(~ x + z + w, prior_R2(total = R2_init_beta(1, 1, range), inclusion = prior("spike", list(0.5)),
                                                model = model()), "mu_R2_variable"),
    gated_redistribute = list(~ x + z + w, prior_R2(total = R2_init_beta(1, 1, range), inclusion = prior("spike", list(0.5)),
                                                    gate_action = "redistribute", model = model()), "mu_R2_variable"),
    gated_conditioning = list(~ x + z + w, prior_R2(total = R2_init_beta(4, 1, range), inclusion = prior("spike", list(0.5)),
                                                    gate_action = "redistribute", model = model(convention = "conditioning")),
                              "mu_R2_variable"),
    gated_rate_normal = list(~ x + z + w, prior_R2(total = R2_init_beta(1, 1, range), inclusion = prior("beta", list(1, 1)),
                                                   model = model(law = "normal")), "mu_R2_variable"),
    gated_diluted  = list(~ x + z + w, prior_R2(total = R2_init_beta(1, 1, range), inclusion = prior("spike", list(0.5)),
                                                dilution = 1, model = model()), "mu_R2_variable"),
    spike_remove   = list(~ x + z, prior_R2(total = spike_total(prior("spike", list(0.5))), model = model()), "mu_R2_variable"),
    spike_redistribute = list(~ x + z, prior_R2(total = spike_total(prior("beta", list(1, 1))), gate_action = "redistribute",
                                                model = model()), "mu_R2_variable"),
    random         = list(~ x + z + (1 | id), prior_R2(total = R2_init_beta(1, 1, range), random = R2_random(), model = model()),
                          "mu_R2", TRUE),
    # (a split refuses absent terms under "remove": its total is never a core)
    random_redistribute = list(~ x + (1 | id), prior_R2(terms = c("x", "z"), total = R2_init_beta(1, 1, range),
                                                        gate_action = "redistribute", random = R2_random(), model = model()),
                               "mu_R2", TRUE)
  )
  for(name in names(forms)){
    form  <- forms[[name]]
    priors <- R2_init_priors(form[[1L]], form[[2L]], if(length(form) > 3L && isTRUE(form[[4L]])) prior_random())
    # only the entry of r carries the range; the terms (and their copies of
    # the budget and of a core) do not
    expect_identical(attr(priors$mu_R2, "init_range"), range, info = name)
    expect_false(any(vapply(priors[names(priors) != "mu_R2"], BayesTools:::.JAGS_init_range_found, logical(1))), info = name)
    for(seed in 1:20){
      inits <- JAGS_get_inits(priors, chains = 4, seed = seed)
      r <- vapply(inits, function(chain) chain[[form[[3L]]]], numeric(1))
      expect_true(all(r >= range[1L] & r <= range[2L]), info = paste(name, seed))
      if(identical(form[[3L]], "mu_R2_variable") && !is.null(inits[[1L]][["mu_R2_indicator"]])){
        # the budget starts with its slab selected, as without the range
        expect_identical(vapply(inits, `[[`, numeric(1), "mu_R2_indicator"), rep(1, 4L), info = name)
      }
    }
  }
})

test_that("the start of r is drawn from the model's law of r, restricted to the range", {

  # conditioning on terms that the formula lacks derives Beta(3, 2) for the
  # retained x, z from the declared Beta(4, 1): the starts are, seed for
  # seed, those of a common budget over x, z with Beta(3, 2), ungated and
  # gated (the core's node of r)
  range <- c(0.2, 0.3)
  budget <- function(terms, total, ...){
    prior_R2(terms = terms, total = total, gate_action = "redistribute", ...)
  }
  for(inclusion in list(NULL, prior("spike", list(0.5)))){
    conditioning <- R2_init_priors(~ x + z, budget(c("x", "z", "w"), R2_init_beta(4, 1, range), inclusion = inclusion,
                                                   model = R2_model(sigma = 1, convention = "conditioning")))
    derived  <- R2_init_priors(~ x + z, budget(c("x", "z"), R2_init_beta(3, 2, range), inclusion = inclusion,
                                               model = R2_model(sigma = 1)))
    declared <- R2_init_priors(~ x + z, budget(c("x", "z"), R2_init_beta(4, 1, range), inclusion = inclusion,
                                               model = R2_model(sigma = 1)))
    for(seed in 1:3){
      expect_identical(JAGS_get_inits(conditioning, chains = 4, seed = seed),
                       JAGS_get_inits(derived, chains = 4, seed = seed), info = paste(is.null(inclusion), seed))
    }
    expect_false(identical(JAGS_get_inits(conditioning, chains = 4, seed = 1), JAGS_get_inits(declared, chains = 4, seed = 1)))
  }
})

test_that("a range set on a bound total or core starts r inside it, and JAGS holds that start", {

  skip_if_not_installed("rjags")
  data  <- R2_init_data()
  data$y <- withr::with_seed(5, data$x + stats::rnorm(40))
  range <- c(0.2, 0.3)
  budgets <- list(
    ungated = list(~ x + z, prior_R2(total = prior("beta", list(2, 3)), model = R2_model(sigma = 1)), "mu_R2"),
    gated   = list(~ x + z + w, prior_R2(total = prior("beta", list(2, 3)), inclusion = prior("spike", list(0.5)),
                                         model = R2_model(sigma = 1)), "mu_R2_variable")
  )
  for(name in names(budgets)){
    case <- budgets[[name]]
    out  <- suppressMessages(JAGS_formula(case[[1L]], "mu", data, list(intercept = prior("normal", list(0, 1)), R2 = case[[2L]])))
    priors <- BayesTools:::.complete_factor_metadata_prior_list(out$prior_list)
    attr(priors$mu_R2, "init_range") <- range
    inits <- JAGS_get_inits(priors, chains = 2, seed = 7)
    r <- vapply(inits, `[[`, numeric(1), case[[3L]])
    expect_true(all(r >= range[1L] & r <= range[2L]), info = name)

    # the state of the compiled model, before any iteration
    syntax <- JAGS_add_priors(paste0("model{\n", out$formula_syntax, "\nfor(i in 1:N){\n  y[i] ~ dnorm(mu[i], 1)\n}\n}"),
                              priors)
    connection <- textConnection(syntax)
    model <- BayesTools:::.bt_rjags_model(connection, c(out$data, list(y = data$y, N = nrow(data))), inits, TRUE)
    close(connection)
    expect_identical(vapply(model$state(internal = FALSE), `[[`, numeric(1), case[[3L]]), r, info = name)
  }
})

test_that("a start of the total fixed at one is refused", {

  model <- R2_model(sigma = 1)
  # the Beta(1, 1) density is finite at one, but the model divides by 1 - r
  condition <- expect_init_range_refusal(prior_R2(total = R2_init_beta(1, 1, c(1, 1)), model = model), "support", "total")
  expect_match(conditionMessage(condition), "must start below one", fixed = TRUE)
  expect_init_range_refusal(prior_R2(total = prior_spike_and_slab(R2_init_beta(1, 1, c(1, 1))), model = model),
                            "support", "total", "slab")
  for(budget in list(prior_R2(model = model), prior_R2(inclusion = prior("spike", list(0.5)), model = model))){
    priors <- R2_init_priors(~ x + z + w, budget)
    attr(priors$mu_R2, "init_range") <- c(1, 1)
    expect_init_range_refusal(JAGS_get_inits(priors, 1, 1), "support", "mu_R2")
  }
  # a start fixed at zero starts
  priors <- R2_init_priors(~ x + z, prior_R2(total = R2_init_beta(1, 1, c(0, 0)), model = model))
  expect_identical(vapply(JAGS_get_inits(priors, chains = 2, seed = 1), `[[`, numeric(1), "mu_R2"), c(0, 0))
})

test_that("under redistribute, a ranged budget none of whose terms the formula has is not in the model", {

  # (a model space that also fits ~ 1 with the same prior specification)
  budget <- prior_R2(terms = c("x", "z"), total = R2_init_beta(1, 1, c(0.2, 0.5)), gate_action = "redistribute",
                     model = R2_model(sigma = 1))
  priors <- R2_init_priors(~ 1, budget)
  expect_identical(names(priors), "mu_intercept")
  inits <- JAGS_get_inits(priors, chains = 2, seed = 1)
  expect_identical(lapply(inits, function(chain) setdiff(names(chain), c(".RNG.seed", ".RNG.name"))),
                   rep(list("mu_intercept"), 2L))
})

test_that("a range of the total changes only the start of r", {

  data  <- R2_init_data()
  range <- c(0.2, 0.3)
  syntax <- "model{\n}"
  cases <- list(
    ungated = list(~ x + z, function(r) prior_R2(total = R2_init_beta(2, 3, r), model = R2_model(sigma = 1))),
    gated   = list(~ x + z + w, function(r) prior_R2(total = R2_init_beta(2, 3, r), inclusion = prior("spike", list(0.5)),
                                                     model = R2_model(sigma = 1))),
    spiked  = list(~ x + z, function(r) prior_R2(total = prior_spike_and_slab(R2_init_beta(2, 3, r),
                                                                               prior_inclusion = prior("beta", list(1, 1))),
                                                 model = R2_model(sigma = 1))),
    random  = list(~ x + z + (1 | id), function(r) prior_R2(total = R2_init_beta(2, 3, r), random = R2_random(),
                                                            model = R2_model(sigma = 1)), TRUE)
  )
  for(name in names(cases)){
    case <- cases[[name]]
    compile <- function(r){
      suppressMessages(JAGS_formula(case[[1L]], "mu", data, list(intercept = prior("normal", list(0, 1)), R2 = case[[2L]](r)),
                                    prior_random = if(length(case) > 2L && isTRUE(case[[3L]])) prior_random()))
    }
    plain  <- compile(NULL)
    ranged <- compile(range)
    # the budget records the range only when given
    expect_null(case[[2L]](NULL)$total_init_range)
    expect_identical(case[[2L]](range)$total_init_range, range)
    # model text, data, monitors and every stored prior but the entry of r
    expect_identical(ranged$formula_syntax, plain$formula_syntax, info = name)
    expect_identical(ranged$data, plain$data, info = name)
    expect_identical(JAGS_add_priors(syntax, ranged$prior_list), JAGS_add_priors(syntax, plain$prior_list), info = name)
    expect_identical(JAGS_to_monitor(ranged$prior_list), JAGS_to_monitor(plain$prior_list), info = name)
    expect_identical(ranged$prior_list[names(ranged$prior_list) != "mu_R2"],
                     plain$prior_list[names(plain$prior_list) != "mu_R2"], info = name)
    expect_identical(BayesTools:::.bt_without_init_range(ranged$prior_list), plain$prior_list, info = name)
    expect_identical(BayesTools:::.bt_without_init_range(ranged$formula_design), plain$formula_design, info = name)
    # prior laws of the total and of a coefficient
    grid <- c(0.05, 0.2, 0.25, 0.5, 0.9)
    law <- function(prior, x) tryCatch(mpdf(prior, x), BayesTools_R2_density_unavailable = function(e) "unavailable")
    expect_identical(law(ranged$prior_list$mu_R2, grid), law(plain$prior_list$mu_R2, grid), info = name)
    expect_identical(mpdf(ranged$prior_list$mu_x, c(-1, 0.3, 2)), mpdf(plain$prior_list$mu_x, c(-1, 0.3, 2)), info = name)
    expect_identical(capture.output(print(ranged$prior_list$mu_R2)), capture.output(print(plain$prior_list$mu_R2)), info = name)

    # the initial values: those of the first chain but r are the same in a
    # core, which draws r last (later chains follow one uniform for r in
    # place of the draws of rbeta())
    inits_plain  <- JAGS_get_inits(BayesTools:::.complete_factor_metadata_prior_list(plain$prior_list), chains = 2, seed = 5)
    inits_ranged <- JAGS_get_inits(BayesTools:::.complete_factor_metadata_prior_list(ranged$prior_list), chains = 2, seed = 5)
    node <- if(inherits(plain$prior_list$mu_R2, "prior.R2_budget")) "mu_R2_variable" else "mu_R2"
    for(chain in 1:2){
      r <- inits_ranged[[chain]][[node]]
      expect_true(r >= range[1L] && r <= range[2L], info = name)
      expect_identical(names(inits_ranged[[chain]]), names(inits_plain[[chain]]), info = name)
    }
    if(identical(node, "mu_R2_variable")){
      others <- setdiff(names(inits_plain[[1L]]), node)
      expect_identical(inits_ranged[[1L]][others], inits_plain[[1L]][others], info = name)
    }
  }
})

test_that("without the range a budget draws the initial values of BayesTools 0.5.0.9038", {

  # Reference values dumped from the build before the total's range
  # (development 85e6e164): bit identical on one platform; elsewhere libm may
  # differ in the last bits.
  same_values <- function(object, expected){
    if(identical(.Platform$OS.type, "windows")){
      expect_identical(object, expected)
    }else{
      expect_equal(object, expected, tolerance = 1e-12)
    }
  }
  values_of <- function(inits) lapply(inits, function(chain) chain[setdiff(names(chain), c(".RNG.seed", ".RNG.name"))])
  data <- withr::with_seed(20261202, data.frame(
    x  = stats::rnorm(40), z = stats::rnorm(40),
    id = factor(rep(seq_len(8), length.out = 40)),
    s  = factor(rep(seq_len(5), each = 8)),
    t  = rep(seq_len(5), length.out = 40),
    o  = ordered(rep(c("lo", "mid", "hi"), length.out = 40), levels = c("lo", "mid", "hi"))
  ))
  inits_of <- function(formula, budget, prior_random = NULL){
    values_of(JAGS_get_inits(R2_init_priors(formula, budget, prior_random, data = data), chains = 2, seed = 3))
  }

  same_values(inits_of(~ x + z, prior_R2(model = R2_model(sigma = 1))), list(
    list(mu_intercept = -0x1.ec8289649c658p-1, prior_par_z_mu_x = -0x1.2b8bdcf401d0cp-2,
         prior_par_z_mu_z = 0x1.08ffc73562a9ep-2, mu_R2 = 0x1.c0300b92p-1,
         prior_par_eta_mu_R2_allocation = c(0x1.4bc98d3ff5b3p-1, 0x1.0b05ae080beap-1)),
    list(mu_intercept = 0x1.5ddefbbc5f13fp-4, prior_par_z_mu_x = 0x1.1dda2ab9fdde1p+0,
         prior_par_z_mu_z = -0x1.38070a2265008p+0, mu_R2 = 0x1.a3e3588p-4,
         prior_par_eta_mu_R2_allocation = c(0x1.cae4fdc4b9747p-4, 0x1.218a5c4ace68fp-9))
  ))
  same_values(inits_of(~ x + z, prior_R2(inclusion = prior("spike", list(0.5)), model = R2_model(sigma = 1))), list(
    list(mu_intercept = -0x1.ec8289649c658p-1, prior_par_z_mu_x = -0x1.2b8bdcf401d0cp-2,
         prior_par_z_mu_z = 0x1.08ffc73562a9ep-2, mu_R2_gate = c(0x1p+0, 0x1p+0),
         prior_par_eta_mu_R2_allocation = c(0x1.195755db8bc0ap-6, 0x1.87669115cf93ep-1),
         mu_R2_variable = 0x1.fadb02d400001p-2),
    list(mu_intercept = 0x1.26e90a8c2ed84p-3, prior_par_z_mu_x = 0x1.e7f18af72b5dbp-1,
         prior_par_z_mu_z = 0x1.11f08ec95d1eap-1, mu_R2_gate = c(0x1p+0, 0x1p+0),
         prior_par_eta_mu_R2_allocation = c(0x1.61352a9b4257ep-3, 0x1.7047a8205c9aep+1),
         mu_R2_variable = 0x1.7008f42ffffffp-4)
  ))
  same_values(inits_of(~ x + z, prior_R2(total = prior_spike_and_slab(prior("beta", list(1, 1)),
                                                                      prior_inclusion = prior("beta", list(1, 1))),
                                         model = R2_model(sigma = 1))), list(
    list(mu_intercept = -0x1.ec8289649c658p-1, prior_par_z_mu_x = -0x1.2b8bdcf401d0cp-2,
         prior_par_z_mu_z = 0x1.08ffc73562a9ep-2, mu_R2_indicator = 0x1p+0, mu_R2_inclusion = 0x1.c0300b92p-1,
         prior_par_eta_mu_R2_allocation = c(0x1.4bc98d3ff5b3p-1, 0x1.0b05ae080beap-1),
         mu_R2_variable = 0x1.dd25d617fffffp-2),
    list(mu_intercept = 0x1.1dda2ab9fdde1p+0, prior_par_z_mu_x = -0x1.38070a2265008p+0,
         prior_par_z_mu_z = 0x1.447246cd5971p+0, mu_R2_indicator = 0x1p+0, mu_R2_inclusion = 0x1.8b291f7ep-1,
         prior_par_eta_mu_R2_allocation = c(0x1.7047a8205c9aep+1, 0x1.e6124fa1cdf4ap+0),
         mu_R2_variable = 0x1.f4510ed8p-3)
  ))
  same_values(inits_of(~ x + z + (1 | id), prior_R2(random = R2_random(), model = R2_model(sigma = 1)), prior_random()), list(
    list(mu_intercept = -0x1.ec8289649c658p-1, prior_par_z_mu_x = -0x1.2b8bdcf401d0cp-2,
         prior_par_z_mu_z = 0x1.08ffc73562a9ep-2, mu_R2 = 0x1.c0300b92p-1,
         prior_par_eta_mu_R2_allocation = c(0x1.4bc98d3ff5b3p-1, 0x1.0b05ae080beap-1, 0x1.1fdbc2598697dp-1)),
    list(mu_intercept = 0x1.1dda2ab9fdde1p+0, prior_par_z_mu_x = -0x1.38070a2265008p+0,
         prior_par_z_mu_z = 0x1.447246cd5971p+0, mu_R2 = 0x1.8b291f7ep-1,
         prior_par_eta_mu_R2_allocation = c(0x1.7047a8205c9aep+1, 0x1.e6124fa1cdf4ap+0, 0x1.1c0fc74766326p+0))
  ))
})

test_that("the total's range is checked with the rules of init_range and refused elsewhere in a budget", {

  data  <- R2_init_data()
  model <- R2_model(sigma = 1)
  # the range of the declared total: inside (0, 1), with positive prior
  # probability, well formed
  expect_init_range_refusal(prior_R2(total = R2_init_beta(1, 1, c(1.5, 2)), model = model), "support", "total")
  expect_init_range_refusal(prior_R2(total = R2_init_beta(1, 1, c(-1, -0.5)), model = model), "support", "total")
  expect_init_range_refusal(prior_R2(total = R2_init_beta(1, 1, c(1, 2)), model = model), "probability", "total")
  expect_init_range_refusal(prior_R2(total = R2_init_beta(1, 1, c(0.5, 0.2)), model = model), "malformed", "total")
  expect_init_range_refusal(
    prior_R2(total = prior_spike_and_slab(R2_init_beta(1, 1, c(1.5, 2))), model = model), "support", "total", "slab")
  # equal bounds fix the start
  priors <- R2_init_priors(~ x + z, prior_R2(total = R2_init_beta(2, 2, c(0.3, 0.3)), model = model))
  expect_identical(vapply(JAGS_get_inits(priors, chains = 3, seed = 1), `[[`, numeric(1), "mu_R2"), rep(0.3, 3L))

  # a spike-and-slab total: the slab only
  slab <- prior("beta", list(1, 1))
  expect_init_range_refusal(
    prior_R2(total = with_init_range(prior_spike_and_slab(slab), c(0.1, 0.5)), model = model), "scope", "total")
  expect_init_range_refusal(
    prior_R2(total = prior_spike_and_slab(slab, prior_inclusion = R2_init_beta(1, 1, c(0.1, 0.5))), model = model),
    "scope", "total", "inclusion prior")
  spiked <- prior_spike_and_slab(slab)
  spiked[[which(attr(spiked, "components") != "alternative")]] <- with_init_range(
    spiked[[which(attr(spiked, "components") != "alternative")]], c(0, 0))
  expect_init_range_refusal(prior_R2(total = spiked, model = model), "scope", "total", "spike")

  # the linked convention with gates derives r from the allocation
  linked <- prior_R2(total = R2_init_beta(3, 1, c(0.1, 0.5)), inclusion = prior("spike", list(0.5)),
                     gate_action = "redistribute", model = R2_model(sigma = 1, convention = "linked"))
  priors <- R2_init_priors(~ x + z + w, linked)
  expect_init_range_refusal(JAGS_get_inits(priors, 1, 1), "scope", "mu_R2")
  # ... as with a spike-and-slab total
  linked <- prior_R2(total = prior_spike_and_slab(R2_init_beta(2, 1, c(0.1, 0.5))), gate_action = "redistribute",
                     model = R2_model(sigma = 1, convention = "linked"))
  priors <- R2_init_priors(~ x + z, linked)
  expect_init_range_refusal(JAGS_get_inits(priors, 1, 1), "scope", "mu_R2")

  # the allocation, a fixed share, the bound allocation and a term, and an
  # external total keep their refusals
  expect_init_range_refusal(
    R2_init_priors(~ x + z, prior_R2(allocation = with_init_range(R2_dirichlet(), c(0.1, 0.5)), model = model)),
    "scope", "mu_R2")
  expect_init_range_refusal(R2_random(fixed_share = R2_init_beta(1, 1, c(0.1, 0.5))), "scope", "fixed_share")
  priors <- R2_init_priors(~ x + z, prior_R2(model = model))
  allocation_ranged <- priors
  attr(allocation_ranged$mu_R2_allocation, "init_range") <- c(0.1, 0.5)
  expect_init_range_refusal(JAGS_get_inits(allocation_ranged, 1, 1), "scope", "mu_R2_allocation")
  term_ranged <- priors
  attr(term_ranged$mu_x, "init_range") <- c(-1, 1)
  expect_init_range_refusal(JAGS_get_inits(term_ranged, 1, 1), "scope", "mu_x")
  expect_init_range_refusal(
    prior_R2(total = with_init_range(parameter_source("tau"), c(0.1, 0.5))), "scope", "total")
})
