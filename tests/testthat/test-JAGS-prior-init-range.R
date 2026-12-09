skip_if_not_test_profile("unit")

# attr(prior, "init_range") <- c(lower, upper): the initial values of a
# continuous scalar prior drawn from the prior restricted to the range.

with_init_range <- function(prior, range){
  attr(prior, "init_range") <- range
  prior
}

# the initial values of one prior over the chains of one seed
init_values <- function(prior, chains = 4L, seed = 1){
  inits <- JAGS_get_inits(list(theta = prior), chains = chains, seed = seed)
  vapply(inits, function(chain) chain[["theta"]], numeric(1))
}

expect_init_range_refusal <- function(expr, reason, parameter = NULL){
  condition <- expect_error(expr, class = "BayesTools_init_range_invalid")
  expect_s3_class(condition, c("BayesTools_init_range_invalid", "BayesTools_prior_input", "error", "condition"),
                  exact = TRUE)
  expect_identical(condition$reason, reason)
  if(!is.null(parameter)){
    expect_identical(condition$parameter, parameter)
  }
  invisible(condition)
}

# a formula prior list (JAGS_formula()) as JAGS_fit() initializes it
init_formula_priors <- function(formula, data, priors, prior_random = NULL, extra = list()){
  out <- suppressMessages(JAGS_formula(formula, "mu", data, priors, prior_random = prior_random))
  BayesTools:::.complete_factor_metadata_prior_list(c(out$prior_list, extra))
}

init_range_formula_data <- function(){
  withr::local_seed(20261202)
  data.frame(
    x  = stats::rnorm(40),
    z  = stats::rnorm(40),
    id = factor(rep(seq_len(8), length.out = 40)),
    s  = factor(rep(seq_len(5), each = 8)),
    t  = rep(seq_len(5), length.out = 40),
    o  = ordered(rep(c("lo", "mid", "hi"), length.out = 40), levels = c("lo", "mid", "hi"))
  )
}

test_that("init_range is honored for every continuous scalar family, with and without truncation", {

  families <- list(
    normal          = prior("normal", list(0, 1)),
    normal_trunc    = prior("normal", list(0, 1), list(0, Inf)),
    t               = prior("t", list(0, 1, 3)),
    t_trunc         = prior("t", list(0, 1, 3), list(-1, 5)),
    cauchy          = prior("cauchy", list(0, 0.7)),
    cauchy_trunc    = prior("cauchy", list(0, 0.7), list(0, Inf)),
    gamma           = prior("gamma", list(2, 1)),
    gamma_trunc     = prior("gamma", list(0.5, 2), list(0.5, 3)),
    invgamma        = prior("invgamma", list(1, 1)),
    invgamma_trunc  = prior("invgamma", list(0.01, 0.02), list(0, 10)),
    beta            = prior("beta", list(2, 3)),
    beta_trunc      = prior("beta", list(0.5, 0.5), list(0.1, 0.9)),
    exp             = prior("exp", list(1.5)),
    exp_trunc       = prior("exp", list(1.5), list(0.2, Inf)),
    uniform         = prior("uniform", list(-1, 2)),
    uniform_trunc   = prior("uniform", list(-1, 2), list(0, 1)),
    lognormal       = prior("lognormal", list(0, 0.5)),
    lognormal_trunc = prior("lognormal", list(0, 1), list(1, 2)),
    laplace         = prior("laplace", list(0, 1)),
    laplace_trunc   = prior("laplace", list(0, 1), list(0, Inf)),
    moment          = prior("moment", list(mode = 0.5)),
    moment_trunc    = prior("moment", list(mode = 0.5), list(0, Inf)),
    invmoment       = prior("invmoment", list(mode = 0.5, df = 3)),
    invmoment_trunc = prior("invmoment", list(mode = 0.5, df = 3), list(-Inf, 0))
  )

  problems <- expectation_problems({
    for(name in names(families)){
      family <- families[[name]]
      support <- c(family$truncation$lower, family$truncation$upper)
      q <- quant(family, c(0.2, 0.3, 0.6, 0.65, 0.7))
      ranges <- list(
        finite      = q[c(2L, 4L)],
        upper_open  = c(q[[5L]], Inf),
        lower_open  = c(-Inf, q[[1L]]),
        equal       = rep(q[[4L]], 2L)
      )
      for(range_name in names(ranges)){
        range  <- ranges[[range_name]]
        values <- init_values(with_init_range(family, range))
        label  <- paste(name, range_name)
        expect_true(all(is.finite(values)), info = label)
        expect_true(all(values >= max(range[1L], support[1L]) & values <= min(range[2L], support[2L])),
                    info = label)
        if(range[1L] == range[2L]){
          expect_identical(values, rep(range[1L], 4L), info = label)
        }else{
          expect_identical(length(unique(values)), 4L, info = label)
        }
      }
    }
  })
  expect_identical(problems, character())
})

test_that("init_range draws follow the prior restricted to the range", {

  # The probability integral transform of a draw from the restricted prior,
  # (F(x) - F(lower)) / (F(upper) - F(lower)), is uniform. 1000 draws (250
  # seeds of 4 chains) of each prior are compared with the uniform by the
  # Kolmogorov-Smirnov statistic at the critical value of level 0.001,
  # 1.95 / sqrt(1000) = 0.0617.
  s <- 2.5
  priors <- list(
    sigma    = with_init_range(prior("invgamma", list(shape = 0.01, scale = 0.01 * s)), c(0.9, 1.1) * s),
    tnormal  = with_init_range(prior("normal", list(0, 1), list(0, Inf)), c(0.5, Inf)),
    gamma    = with_init_range(prior("gamma", list(0.5, 2)), c(-Inf, 0.3)),
    moment   = with_init_range(prior("moment", list(location = 0, tau = 1, order = 2)), c(-0.2, 0.4)),
    tbeta    = with_init_range(prior("beta", list(0.5, 0.5), list(0.1, 0.9)), c(0.05, 0.3)),
    tail     = with_init_range(prior("normal", list(0, 1)), c(6, 7)),
    invmom   = with_init_range(prior("invmoment", list(location = 0, tau = 1, order = 2, df = 3)), c(0.5, 2)),
    tinvmom  = with_init_range(prior("invmoment", list(mode = 0.5, df = 3), list(-Inf, 0)), c(-Inf, -0.3))
  )
  draws <- do.call(rbind, lapply(1:250, function(seed){
    inits <- JAGS_get_inits(priors, chains = 4, seed = seed)
    t(vapply(inits, function(chain) unlist(chain[names(priors)]), numeric(length(priors))))
  }))

  statistics <- vapply(names(priors), function(name){
    p     <- priors[[name]]
    attr(p, "init_range") <- NULL
    range <- attr(priors[[name]], "init_range")
    lower <- max(range[1L], p$truncation$lower)
    upper <- min(range[2L], p$truncation$upper)
    if(name == "tail"){
      # upper tail: the survival function keeps the precision
      u <- (ccdf(p, lower) - ccdf(p, draws[, name])) / (ccdf(p, lower) - ccdf(p, upper))
    }else{
      u <- (cdf(p, draws[, name]) - cdf(p, lower)) / (cdf(p, upper) - cdf(p, lower))
    }
    unname(stats::ks.test(u, "punif")$statistic)
  }, numeric(1))
  expect_true(all(statistics < 1.95 / sqrt(1000)), info = paste(names(statistics), signif(statistics, 3), collapse = ", "))
})

test_that("init_range gives the near-improper residual SD finite starts at the scale of the outcome", {

  s <- 2.5
  sigma <- with_init_range(prior("invgamma", list(shape = 0.01, scale = 0.01 * s)), c(0.9, 1.1) * s)
  starts <- unlist(lapply(1:50, function(seed) init_values(sigma, chains = 2L, seed = seed)))
  expect_true(all(is.finite(starts) & starts >= 0.9 * s & starts <= 1.1 * s))

  # without the attribute the same prior starts beyond a million outcome SDs
  attr(sigma, "init_range") <- NULL
  expect_gt(max(init_values(sigma, chains = 2L, seed = 1)), 1e6 * s)
})

test_that("init_range refusals are classed with their reason", {

  normal <- prior("normal", list(0, 1))
  gamma  <- prior("gamma", list(2, 1))

  # malformed declarations
  for(range in list("0", c(0, 1, 2), c(NA, 1), c(2, 1), numeric(0), list(0, 1),
                    matrix(c(0, 1), ncol = 1), array(c(0, 1), dim = 2))){
    expect_init_range_refusal(init_values(with_init_range(normal, range)), "malformed", "theta")
  }
  condition <- expect_init_range_refusal(init_values(with_init_range(normal, c(2, 1))), "malformed")
  expect_identical(conditionMessage(condition), paste0(
    "The prior attribute 'init_range' of the prior of 'theta' must be a numeric vector ",
    "c(lower, upper) of two non-missing values with lower <= upper."
  ))

  # a range or fixed start outside the support
  condition <- expect_init_range_refusal(init_values(with_init_range(gamma, c(-3, -1))), "support", "theta")
  expect_identical(conditionMessage(condition), paste0(
    "The prior attribute 'init_range' c(-3, -1) of the prior of 'theta' does not meet the prior's ",
    "support c(0, Inf). Use a range that overlaps the support; equal bounds fix the start."
  ))
  expect_init_range_refusal(init_values(with_init_range(prior("beta", list(1, 1)), c(2, 3))), "support")
  expect_init_range_refusal(init_values(with_init_range(prior("normal", list(0, 1), list(0, Inf)), c(-2, -1))), "support")
  expect_init_range_refusal(init_values(with_init_range(gamma, c(-1, -1))), "support")
  # a fixed start where the density vanishes (Gamma(2, 1) at 0, a moment prior
  # at its location, an inverse gamma at 0)
  expect_init_range_refusal(init_values(with_init_range(gamma, c(0, 0))), "support")
  expect_init_range_refusal(init_values(with_init_range(prior("moment", list(location = 0, tau = 1, order = 2)), c(0, 0))), "support")
  expect_init_range_refusal(init_values(with_init_range(prior("invgamma", list(1, 1)), c(0, 0))), "support")

  # zero or unrepresentable prior probability
  condition <- expect_init_range_refusal(init_values(with_init_range(gamma, c(-1, 0))), "probability")
  expect_identical(conditionMessage(condition), paste0(
    "The prior attribute 'init_range' c(-1, 0) of the prior of 'theta' has a prior probability that ",
    "is zero or cannot be represented in double precision. Use a range with a larger prior ",
    "probability; equal bounds fix the start."
  ))
  # two bounds with the same prior probability in double precision; the
  # message tells them apart
  condition <- expect_init_range_refusal(init_values(with_init_range(normal, c(1, 1 + 4e-16))), "probability")
  expect_match(conditionMessage(condition), "c(1, 1.0000000000000004)", fixed = TRUE)
  expect_init_range_refusal(init_values(with_init_range(normal, c(1e200, 2e200))), "probability")

  # priors that are not in scope
  phacking <- prior_phacking()
  phacking$alpha <- with_init_range(phacking$alpha, c(1, 2))
  bias <- prior_mixture(list(
    prior_none(prior_weights = 1),
    with_init_range(prior_PET("normal", list(0, 1), prior_weights = 1), c(0, 1))
  ), is_null = c(TRUE, FALSE))
  out_of_scope <- list(
    point          = list(theta = with_init_range(prior("point", list(0)), c(0, 0))),
    discrete       = list(theta = with_init_range(prior("bernoulli", list(0.5)), c(0, 1))),
    vector         = list(theta = with_init_range(prior("mnormal", list(mean = 0, sd = 1, K = 2)), c(0, 1))),
    simplex        = list(theta = with_init_range(prior("dirichlet", list(alpha = c(1, 1))), c(0, 1))),
    point_factor   = list(theta = with_init_range(prior_factor_levels(prior_factor("point", list(0), contrast = "treatment"), 3), c(0, 1))),
    mpoint_factor  = list(theta = with_init_range(prior_factor_levels(prior_factor("point", list(0), contrast = "orthonormal"), 3), c(0, 1))),
    factor_spike   = list(theta = with_init_range(prior_spike_and_slab(prior_factor_levels(prior_factor("mnormal", list(0, 1), contrast = "orthonormal"), 3)), c(0, 1))),
    weightfunction = list(omega = with_init_range(prior_weightfunction("one-sided", 0.05, wf_cumulative(c(1, 1))), c(0, 1))),
    PET            = list(PET = with_init_range(prior_PET("normal", list(0, 1)), c(0, 1))),
    PEESE          = list(PEESE = with_init_range(prior_PEESE("normal", list(0, 1)), c(0, 1))),
    phacking       = list(omega = with_init_range(prior_phacking(), c(0, 1))),
    phacking_alpha = list(omega = phacking),
    bias_component = list(bias = bias),
    expression     = list(theta = with_init_range(prior("normal", list(mean = expression(m), sd = 1)), c(0, 1))),
    none           = list(theta = with_init_range(prior_none(), c(0, 1))),
    mixture        = list(theta = with_init_range(prior_mixture(list(normal, prior("cauchy", list(0, 1)))), c(0, 1))),
    spike_and_slab = list(theta = with_init_range(prior_spike_and_slab(normal), c(0, 1)))
  )
  problems <- expectation_problems({
    for(name in names(out_of_scope)){
      condition <- tryCatch(JAGS_get_inits(out_of_scope[[name]], chains = 1, seed = 1), error = identity)
      expect_s3_class(condition, "BayesTools_init_range_invalid")
      expect_identical(condition$reason, "scope", info = name)
      expect_identical(condition$parameter, names(out_of_scope[[name]]), info = name)
    }
  })
  expect_identical(problems, character())
  condition <- expect_init_range_refusal(JAGS_get_inits(out_of_scope$mixture, 1, 1), "scope")
  expect_identical(conditionMessage(condition), paste0(
    "The prior attribute 'init_range' is unavailable for the prior of 'theta', a spike-and-slab or ",
    "mixture prior: it applies only to continuous scalar and factor priors, to the components of ",
    "spike-and-slab and mixture priors, and to the Beta 'total' of prior_R2() (the slab of a ",
    "spike-and-slab total). Set it on the components instead."
  ))
  condition <- expect_init_range_refusal(JAGS_get_inits(out_of_scope$point, 1, 1), "scope")
  expect_identical(conditionMessage(condition), paste0(
    "The prior attribute 'init_range' is unavailable for the prior of 'theta', a point prior: ",
    "it applies only to continuous scalar and factor priors, to the components of spike-and-slab and ",
    "mixture priors, and to the Beta 'total' of prior_R2() (the slab of a spike-and-slab total). ",
    "Remove the attribute."
  ))
  # the spike of a spike-and-slab prior is a point
  expect_init_range_refusal(
    JAGS_get_inits(list(theta = prior_spike_and_slab(normal, prior_inclusion = with_init_range(prior("spike", list(0.5)), c(0.5, 0.5)))), 1, 1),
    "scope"
  )

  # formula priors that are not in scope
  data <- init_range_formula_data()
  fixed <- list(intercept = prior("normal", list(0, 5)), x = prior("normal", list(0, 1)))
  expect_init_range_refusal(
    JAGS_get_inits(init_formula_priors(~ x + o, data, c(fixed, list(o = with_init_range(prior_ordered(normal), c(0, 1))))), 1, 1),
    "scope", "mu_o"
  )
  expect_init_range_refusal(
    JAGS_get_inits(init_formula_priors(~ x + o, data, c(fixed, list(o = prior_ordered(with_init_range(normal, c(0, 1)))))), 1, 1),
    "scope", "mu_o"
  )
  expect_init_range_refusal(
    JAGS_get_inits(init_formula_priors(~ x + z, data, list(
      intercept = prior("normal", list(0, 1)),
      group = prior_regularized("horseshoe", scale = with_init_range(prior("normal", list(0, 1), list(0, Inf)), c(1, 2)))
    )), 1, 1),
    "scope"
  )
  expect_init_range_refusal(
    init_formula_priors(~ x + z, data, list(
      intercept = prior("normal", list(0, 1)),
      group = with_init_range(prior_regularized("horseshoe", scale = prior("normal", list(0, 1), list(0, Inf))), c(1, 2))
    )),
    "scope", "mu_group"
  )
  # R-squared budgets: the bound allocation, its inclusion priors, the budget
  # object, and an external total (its Beta total may carry the attribute,
  # test-priors-R2-init-range.R)
  R2_priors <- init_formula_priors(~ x + z, data, list(intercept = prior("normal", list(0, 1)),
                                                       group = prior_R2(model = R2_model(sigma = 1))))
  attr(R2_priors$mu_group_allocation, "init_range") <- c(0.2, 0.3)
  expect_init_range_refusal(JAGS_get_inits(R2_priors, 1, 1), "scope", "mu_group_allocation")
  expect_init_range_refusal(
    JAGS_get_inits(init_formula_priors(~ x + z, data, list(
      intercept = prior("normal", list(0, 1)),
      group = prior_R2(inclusion = list(z = with_init_range(prior("beta", list(1, 1)), c(0.2, 0.3))), model = R2_model(sigma = 1))
    )), 1, 1),
    "scope"
  )
  expect_init_range_refusal(
    init_formula_priors(~ x + z, data, list(intercept = prior("normal", list(0, 1)),
                                            group = with_init_range(prior_R2(model = R2_model(sigma = 1)), c(0.2, 0.3)))),
    "scope", "mu_group"
  )
  expect_init_range_refusal(
    prior_R2(total = with_init_range(parameter_source("tau"), c(0.2, 0.3))),
    "scope", "total"
  )
  # allocation weights, correlations, and random-effect objects that are not priors
  expect_init_range_refusal(
    JAGS_get_inits(init_formula_priors(~ x + (1 || id) + (1 || s), data, fixed, prior_random(random_variance_allocation(
      name = "tot", terms = c(id = "id", s = "s"), sd = prior("normal", list(0, 1), list(0, Inf)),
      weights = with_init_range(prior("dirichlet", list(alpha = c(2, 3))), c(0, 1))
    ))), 1, 1),
    "scope", "mu__xRE_ALLOCx_tot__weight"
  )
  expect_init_range_refusal(
    JAGS_get_inits(init_formula_priors(~ x + cs(t | id), data, fixed, prior_random(id = random_block(
      sd = prior("gamma", list(2, 2)),
      covariance = random_covariance(cor = with_init_range(prior("uniform", list(-0.2, 1)), c(0, 0.5)))
    ))), 1, 1),
    "scope", "mu__xREx__id_rho_z"
  )
  expect_init_range_refusal(
    init_formula_priors(~ x + (1 + x | id), data, fixed, prior_random(id = random_block(
      sd = prior("gamma", list(2, 2)), covariance = random_covariance(cor = with_init_range(prior_lkj(2), c(0, 1)))
    ))),
    "scope", "mu"
  )
  expect_init_range_refusal(
    init_formula_priors(~ x + (1 || id), data, fixed,
                        prior_random(id = with_init_range(random_block(sd = prior("gamma", list(2, 2))), c(0, 1)))),
    "scope", "mu"
  )
})

test_that("init_range reaches components, formula coefficients and random-effect SDs", {

  inside <- function(values, range) all(values >= range[1L] & values <= range[2L])

  # components of spike-and-slab and mixture priors
  slab      <- with_init_range(prior("normal", list(0, 1)), c(5, 6))
  inclusion <- with_init_range(prior("beta", list(1, 1)), c(0.9, 0.95))
  inits <- JAGS_get_inits(list(
    b   = prior_spike_and_slab(slab, prior_inclusion = inclusion),
    mix = prior_mixture(list(slab, prior("cauchy", list(0, 1))))
  ), chains = 3, seed = 1)
  expect_true(inside(vapply(inits, `[[`, numeric(1), "b_variable"), c(5, 6)))
  expect_true(inside(vapply(inits, `[[`, numeric(1), "b_inclusion"), c(0.9, 0.95)))
  expect_true(inside(vapply(inits, `[[`, numeric(1), "mix_component_1"), c(5, 6)))
  expect_false(inside(vapply(inits, `[[`, numeric(1), "mix_component_2"), c(5, 6)))

  # formula coefficients, a spiked coefficient, and random-effect SDs, which are
  # initialized through the scalar route
  data <- init_range_formula_data()
  priors <- init_formula_priors(~ x + z + (1 + x || id), data, list(
    intercept = with_init_range(prior("normal", list(0, 5)), c(10, 10)),
    x         = with_init_range(prior("normal", list(0, 1)), c(2, 3)),
    z         = prior_spike_and_slab(slab, prior_inclusion = inclusion)
  ), prior_random = prior_random(id = random_block(
    sd    = with_init_range(prior("normal", list(0, 1), list(0, Inf)), c(0.4, 0.5)),
    terms = list(x = with_init_range(prior("gamma", list(2, 2)), c(3, 3)))
  )))
  inits <- JAGS_get_inits(priors, chains = 3, seed = 1)
  value <- function(name) vapply(inits, `[[`, numeric(1), name)
  expect_identical(value("mu_intercept"), c(10, 10, 10))
  expect_true(inside(value("mu_x"), c(2, 3)))
  expect_true(inside(value("mu_z_variable"), c(5, 6)))
  expect_true(inside(value("mu_z_inclusion"), c(0.9, 0.95)))
  expect_true(inside(value("mu__xREx__id_intercept"), c(0.4, 0.5)))
  expect_identical(value("mu__xREx__id_x"), c(3, 3, 3))

  # the SDs of a correlated block, a gated SD, and an allocation SD; the range
  # of an SD with 'multiply_by' is on the scale of its own node
  fixed <- list(intercept = prior("normal", list(0, 5)), x = prior("normal", list(0, 1)))
  correlated <- init_formula_priors(~ x + (1 + x | id), data, fixed,
    prior_random = prior_random(id = random_block(sd = with_init_range(prior("gamma", list(2, 2)), c(0.4, 0.5)))))
  gated <- init_formula_priors(~ x + (1 || id), data, fixed,
    prior_random = prior_random(id = random_block(sd = prior_spike_and_slab(
      with_init_range(prior("normal", list(0, 1), list(0, Inf)), c(0.4, 0.5)),
      prior_inclusion = with_init_range(prior("beta", list(1, 1)), c(0.6, 0.6))
    ))))
  allocated <- init_formula_priors(~ x + (1 || id) + (1 || s), data, fixed,
    prior_random = prior_random(random_variance_allocation(
      name = "tot", terms = c(id = "id", s = "s"),
      sd = with_init_range(prior("normal", list(0, 1), list(0, Inf)), c(0.7, 0.8)),
      weights = prior("dirichlet", list(alpha = c(2, 3)))
    )))
  multiplied <- init_formula_priors(~ x + (1 || id), data, fixed,
    prior_random = prior_random(id = random_block(
      sd = structure(with_init_range(prior("normal", list(0, 1), list(0, Inf)), c(0.4, 0.5)), multiply_by = 3)
    )))
  value <- function(priors, name) vapply(JAGS_get_inits(priors, chains = 3, seed = 2), `[[`, numeric(1), name)
  expect_true(inside(c(value(correlated, "mu__xREx__id_intercept"), value(correlated, "mu__xREx__id_x")), c(0.4, 0.5)))
  expect_true(inside(value(gated, "mu__xREx__id_intercept_variable"), c(0.4, 0.5)))
  expect_identical(value(gated, "mu__xREx__id_intercept_inclusion"), c(0.6, 0.6, 0.6))
  expect_true(inside(value(allocated, "mu__xRE_ALLOCx_tot__allocation_sd"), c(0.7, 0.8)))
  expect_true(inside(value(multiplied, "mu__xREx__id_intercept"), c(0.4, 0.5)))
})

test_that("without the attribute the initial values are those of BayesTools 0.5.0.9015", {

  # Reference values dumped from the build before init_range (0.5.0.9015,
  # .work/tmp/init-range/inits-before.rds): the random numbers are bit
  # identical on one platform; elsewhere libm may differ in the last bits.
  same_values <- function(object, expected){
    if(identical(.Platform$OS.type, "windows")){
      expect_identical(object, expected)
    }else{
      expect_equal(object, expected, tolerance = 1e-12)
    }
  }
  values_of <- function(inits) lapply(inits, function(chain) chain[setdiff(names(chain), c(".RNG.seed", ".RNG.name"))])

  simple <- list(
    p_normal    = prior("normal", list(0, 1)),
    p_t         = prior("t", list(0, 1, 3)),
    p_cauchy    = prior("cauchy", list(0, 0.7)),
    p_gamma     = prior("gamma", list(2, 1)),
    p_invgamma  = prior("invgamma", list(0.01, 0.01)),
    p_beta      = prior("beta", list(2, 3)),
    p_exp       = prior("exp", list(1.5)),
    p_uniform   = prior("uniform", list(-1, 2)),
    p_lognormal = prior("lognormal", list(0, 0.5)),
    p_laplace   = prior("laplace", list(0, 1)),
    p_moment    = prior("moment", list(mode = 0.5)),
    p_invmoment = prior("invmoment", list(mode = 0.5, df = 3)),
    p_bernoulli = prior("bernoulli", list(0.3)),
    p_point     = prior("point", list(1))
  )
  inits <- JAGS_get_inits(simple, chains = 2, seed = 1)
  expect_identical(vapply(inits, `[[`, integer(1), ".RNG.seed"), c(1140350788L, 312928385L))
  same_values(values_of(inits), list(
    list(p_normal = -0x1.40be8dcb2f8f7p-1, p_t = 0x1.8b9a47e436153p-2, p_cauchy = 0x1.671faea4a31bfp+1,
         p_gamma = 0x1.281721622dfcdp-1, p_invgamma = 0x1.e24aa2ab50f9ep+31, p_beta = 0x1.981ec7770873dp-2,
         p_exp = 0x1.67a812a02ba78p-3, p_uniform = -0x1.744c552cp-2, p_lognormal = 0x1.371860d26235cp+0,
         p_laplace = -0x1.40c8f93c832a7p-1, p_moment = -0x1.e6604d8e14f08p-2, p_invmoment = 0x1.7eee6a8735639p-1,
         p_bernoulli = 0L),
    list(p_normal = -0x1.70189ba6c5fa7p-5, p_t = -0x1.b96f1d803079p-7, p_cauchy = 0x1.e5ca321b0cdd2p-2,
         p_gamma = 0x1.6b171b702d413p+1, p_invgamma = 0x1.65507361ee456p+29, p_beta = 0x1.bc49b079f50fap-2,
         p_exp = 0x1.8b11555555555p-2, p_uniform = -0x1.dc29cc46p-1, p_lognormal = 0x1.f196607156708p-1,
         p_laplace = 0x1.f292541ac3fbcp-2, p_moment = 0x1.0f76799026d3p-1, p_invmoment = -0x1.6583d32e3a3e9p-1,
         p_bernoulli = 0L)
  ))

  # truncated priors with five chains (the L'Ecuyer generator)
  truncated <- list(
    t_normal    = prior("normal", list(0, 1), list(0, Inf)),
    t_normal2   = prior("normal", list(0, 1), list(2, 3)),
    t_gamma     = prior("gamma", list(0.5, 2), list(0.5, 3)),
    t_t         = prior("t", list(0, 1, 2), list(-1, 5)),
    t_invgamma  = prior("invgamma", list(0.01, 0.02), list(0, 10)),
    t_beta      = prior("beta", list(0.5, 0.5), list(0.1, 0.9)),
    t_moment    = prior("moment", list(mode = 0.5), list(0, Inf)),
    t_lognormal = prior("lognormal", list(0, 1), list(1, 2))
  )
  inits <- JAGS_get_inits(truncated, chains = 5, seed = -7)
  expect_identical(vapply(inits, `[[`, character(1), ".RNG.name"), rep("lecuyer::RngStream", 5L))
  same_values(values_of(inits)[c(1L, 5L)], list(
    list(t_normal = 0x1.af745b44e589dp-2, t_normal2 = 0x1.244d9d47c13eap+1, t_gamma = 0x1.39dfa76889ee9p-1,
         t_t = -0x1.9da96fa134ba5p-2, t_invgamma = 0x1.161ee0609e96dp-1, t_beta = 0x1.11e420df36c0ep-1,
         t_moment = 0x1.dbef752ce3509p-2, t_lognormal = 0x1.1a58e859d72bfp+0),
    list(t_normal = 0x1.b6e8a150a146dp-5, t_normal2 = 0x1.1c583db2a70afp+1, t_gamma = 0x1.0af7c074afc7p+0,
         t_t = 0x1.f9355a4d3210ep-4, t_invgamma = 0x1.420f1600fbc74p-2, t_beta = 0x1.2355238a28bb4p-1,
         t_moment = 0x1.c17e5b962c788p-2, t_lognormal = 0x1.0a29196f093e9p+0)
  ))

  # spike-and-slab and mixture priors
  inits <- JAGS_get_inits(list(
    ss1 = prior_spike_and_slab(prior("normal", list(0, 1)), prior_inclusion = prior("beta", list(1, 1))),
    ss2 = prior_spike_and_slab(prior("normal", list(0, 1), list(0, Inf)), prior_inclusion = prior("spike", list(0.5)))
  ), chains = 2, seed = 2)
  same_values(values_of(inits), list(
    list(ss1_variable = -0x1.cb38622a1f367p-1, ss1_inclusion = 0x1.b4e9f0f800001p-2, ss2_variable = 0x1.e8e7cabff6416p+0),
    list(ss1_variable = 0x1.95aa68c1a35f5p+0, ss1_inclusion = 0x1.5518c99p-3, ss2_variable = 0x1.82c234a611e42p-1)
  ))
  inits <- JAGS_get_inits(list(
    mix1 = prior_mixture(list(
      prior("normal", list(0, 1), prior_weights = 1),
      prior("cauchy", list(0, 1), prior_weights = 2),
      prior("spike", list(0), prior_weights = 1)
    )),
    sigma = prior("invgamma", list(1, 0.15))
  ), chains = 2, seed = 12345)
  same_values(values_of(inits), list(
    list(mix1_component_1 = 0x1.2bca6ee702826p-1, mix1_component_2 = 0x1.db436949ccd6ap-1, mix1_indicator = 2L,
         sigma = 0x1.af99e95680e73p-3),
    list(mix1_component_1 = 0x1.3636e16fc842dp-1, mix1_component_2 = -0x1.79d258f5a41acp+0, mix1_indicator = 2L,
         sigma = 0x1.eed507d12eec3p-3)
  ))

  # a formula with random effects
  priors <- init_formula_priors(~ x + (1 + x || id), init_range_formula_data(), list(
    intercept = prior("normal", list(0, 5)),
    x         = prior("normal", list(0, 1))
  ), prior_random = prior_random(id = random_block(sd = prior("normal", list(0, 1), list(0, Inf)))),
  extra = list(sigma = prior("invgamma", list(0.01, 0.01))))
  inits <- JAGS_get_inits(priors, chains = 2, seed = 42)
  same_values(values_of(inits), list(
    list(mu_intercept = 0x1.b6b4ea7e565dp+2, mu_x = -0x1.21201e6483b03p-1, mu__xREx__id_intercept = 0x1.d65f5a4103f59p-1,
         mu__xREx__id_x = 0x1.68e2007c17ab4p-1, sigma = 0x1.37b4a0fb435c3p+38),
    list(mu_intercept = -0x1.6178c943245c5p+2, mu_x = 0x1.13faed81ccc48p-1, mu__xREx__id_intercept = 0x1.140d40e43d9b4p+0,
         mu__xREx__id_x = 0x1.d7cf699a3de87p+0, sigma = 0x1.0e2d234942522p+191)
  ))
})

test_that("the attribute changes nothing but the initial values", {

  # every 'init_range' attribute removed, wherever a prior is stored
  strip <- function(x){
    if(is.list(x)){
      attr(x, "init_range") <- NULL
      for(i in seq_along(x)){
        if(is.list(x[[i]])) x[[i]] <- strip(x[[i]])
      }
      inclusion <- attr(x, "inclusion_prior", exact = TRUE)
      if(is.list(inclusion)) attr(x, "inclusion_prior") <- strip(inclusion)
    }
    x
  }

  plain <- list(
    sigma = prior("invgamma", list(0.01, 0.025)),
    tau   = prior("normal", list(0, 1), list(0, Inf)),
    mix   = prior_mixture(list(prior("normal", list(0, 1)), prior("cauchy", list(0, 1)))),
    b     = prior_spike_and_slab(prior("normal", list(0, 1)), prior_inclusion = prior("beta", list(1, 1)))
  )
  ranged <- list(
    sigma = with_init_range(plain$sigma, c(2, 3)),
    tau   = with_init_range(plain$tau, c(1, 1)),
    mix   = prior_mixture(list(with_init_range(prior("normal", list(0, 1)), c(0, 1)), prior("cauchy", list(0, 1)))),
    b     = prior_spike_and_slab(with_init_range(prior("normal", list(0, 1)), c(0, 1)),
                                 prior_inclusion = with_init_range(prior("beta", list(1, 1)), c(0.4, 0.6)))
  )
  expect_identical(strip(ranged), plain)

  # JAGS syntax, monitored nodes, and printing
  syntax <- "model{\n}"
  expect_identical(JAGS_add_priors(syntax, ranged), JAGS_add_priors(syntax, plain))
  expect_identical(JAGS_to_monitor(ranged), JAGS_to_monitor(plain))
  for(name in names(plain)){
    expect_identical(capture.output(print(ranged[[name]])), capture.output(print(plain[[name]])))
  }

  # densities, distribution functions, moments and random numbers
  x <- c(0.5, 1, 2.5, 10)
  for(name in c("sigma", "tau")){
    p <- plain[[name]]
    r <- ranged[[name]]
    expect_identical(lpdf(r, x), lpdf(p, x))
    expect_identical(pdf(r, x), pdf(p, x))
    expect_identical(cdf(r, x), cdf(p, x))
    expect_identical(ccdf(r, x), ccdf(p, x))
    expect_identical(quant(r, c(0.1, 0.5, 0.9)), quant(p, c(0.1, 0.5, 0.9)))
    expect_identical(range(r), range(p))
    expect_identical(withr::with_seed(1, rng(r, 20)), withr::with_seed(1, rng(p, 20)))
  }
  expect_identical(mean(ranged$tau), mean(plain$tau))
  expect_identical(sd(ranged$tau), sd(plain$tau))
  expect_identical(withr::with_seed(1, rng(ranged$mix, 20)), withr::with_seed(1, rng(plain$mix, 20)))
  expect_identical(withr::with_seed(1, rng(ranged$b, 20)), withr::with_seed(1, rng(plain$b, 20)))

  # a formula compiles to the same syntax, data and design
  data <- init_range_formula_data()
  compile <- function(range){
    set_range <- function(p, r) if(is.null(range)) p else with_init_range(p, r)
    suppressMessages(JAGS_formula(~ x + z + (1 + x || id), "mu", data, list(
      intercept = set_range(prior("normal", list(0, 5)), c(0, 1)),
      x         = set_range(prior("normal", list(0, 1)), c(0, 1)),
      z         = prior_spike_and_slab(set_range(prior("normal", list(0, 1)), c(0, 1)))
    ), prior_random = prior_random(id = random_block(
      sd = set_range(prior("normal", list(0, 1), list(0, Inf)), c(0.4, 0.5))
    ))))
  }
  formula_plain  <- compile(NULL)
  formula_ranged <- compile(TRUE)
  expect_identical(formula_ranged$formula_syntax, formula_plain$formula_syntax)
  expect_identical(formula_ranged$data, formula_plain$data)
  expect_identical(JAGS_add_priors(syntax, formula_ranged$prior_list), JAGS_add_priors(syntax, formula_plain$prior_list))
  expect_identical(strip(formula_ranged$prior_list), formula_plain$prior_list)
  expect_identical(strip(formula_ranged$formula_design), formula_plain$formula_design)
})

test_that("init_range refuses ranges whose quantiles are not usable starts, whatever the seed", {

  # Gamma(0.001, 1) on [0, Inf]: the quantile at 0.005 underflows to the pole
  # of the density at 0; the inverse-moment prior with df = 0.0001 on
  # [-Inf, -1]: most of the restricted law lies beyond the largest double;
  # Lognormal(0, 1000) on [1, Inf]: the quantiles overflow; Beta(0.5, 0.5) on
  # [1 - 1e-12, 1]: the quantile at 0.995 rounds onto the pole at 1.
  unusable <- list(
    gamma     = with_init_range(prior("gamma", list(0.001, 1)), c(0, Inf)),
    invmoment = with_init_range(prior("invmoment", list(location = 0, tau = 1, order = 2, df = 0.0001)), c(-Inf, -1)),
    lognormal = with_init_range(prior("lognormal", list(0, 1000)), c(1, Inf)),
    beta_pole = with_init_range(prior("beta", list(0.5, 0.5)), c(1 - 1e-12, 1))
  )
  problems <- expectation_problems({
    for(name in names(unusable)){
      # refused by the check of the inputs, before any random number is drawn
      checked <- withr::with_seed(1, {
        before    <- .Random.seed
        condition <- tryCatch(BayesTools:::.JAGS_check_inits_input(list(theta = unusable[[name]]), 1L, 1L),
                              error = identity)
        list(condition = condition, unchanged = identical(.Random.seed, before))
      })
      expect_s3_class(checked$condition, "BayesTools_init_range_invalid")
      expect_identical(checked$condition$reason, "probability", info = name)
      expect_true(checked$unchanged, info = name)
      for(seed in 1:20){
        condition <- tryCatch(init_values(unusable[[name]], chains = 2L, seed = seed), error = identity)
        expect_s3_class(condition, "BayesTools_init_range_invalid")
        expect_identical(condition$reason, "probability", info = paste(name, seed))
      }
    }
  })
  expect_identical(problems, character())

  condition <- expect_init_range_refusal(init_values(unusable$gamma), "probability", "theta")
  expect_identical(conditionMessage(condition), paste0(
    "The prior attribute 'init_range' c(0, Inf) of the prior of 'theta' has a quantile that is not a ",
    "usable start in double precision (at the probability 0.005 of the range: 0, not a finite value ",
    "where the prior's log density is finite). Use a range whose quantiles are finite values of the ",
    "prior, or a less extreme prior; equal bounds fix the start."
  ))

  # a range narrower than the resolution of the quantile function is not
  # refused: its starts are inside the range, possibly the same in all chains
  narrow <- init_values(with_init_range(prior("normal", list(0, 1)), c(1e10, 1e10 + 1)))
  expect_true(all(narrow >= 1e10 & narrow <= 1e10 + 1))
})

test_that("ranges containing the location of a moment or inverse-moment prior are accepted", {

  # The quantile at 0.5 of a symmetric range is the location, where these
  # priors have density zero: an interior point of the range for the check
  # before drawing, with starts on both sides of it.
  nonlocal <- list(
    moment    = prior("moment", list(location = 0, tau = 1, order = 2)),
    invmoment = prior("invmoment", list(location = 0, tau = 1, order = 2, df = 3)),
    shifted   = prior("invmoment", list(location = 1, tau = 0.5, order = 1, df = 2))
  )
  problems <- expectation_problems({
    for(name in names(nonlocal)){
      location <- nonlocal[[name]]$parameters$location
      for(range in list(location + c(-2, 2), c(-Inf, Inf))){
        theta <- with_init_range(nonlocal[[name]], range)
        restricted <- nonlocal[[name]]
        restricted$truncation <- list(lower = range[1L], upper = range[2L])
        info <- paste(name, paste(range, collapse = ", "))
        expect_identical(BayesTools:::.JAGS_init_range_quantile(restricted, 0.5), location, info = info)
        expect_true(BayesTools:::.JAGS_check_inits_input(list(theta = theta), 2L, 1L), info = info)
        starts <- unlist(lapply(1:10, function(seed) init_values(theta, seed = seed)))
        expect_true(all(is.finite(starts) & starts >= range[1L] & starts <= range[2L]), info = info)
        expect_true(all(is.finite(lpdf(nonlocal[[name]], starts))), info = info)
        expect_true(any(starts < location) && any(starts > location), info = info)
      }
    }
  })
  expect_identical(problems, character())

  # The quantile function returns the location only at the median of a
  # symmetric range; a checked quantile at 0.005 or 0.995 that equals it
  # (here supplied by a substitute quantile function, for asymmetric ranges)
  # is accepted in the same way, and a start drawn at it is refused.
  original <- BayesTools:::.JAGS_init_range_quantile
  checked_at <- NULL
  draw_at_location <- FALSE
  local_mocked_bindings(
    .JAGS_init_range_quantile = function(restricted, u){
      if(isTRUE(u == checked_at) || (draw_at_location && !u %in% c(0.005, 0.5, 0.995))){
        restricted$parameters$location
      }else{
        original(restricted, u)
      }
    },
    .package = "BayesTools"
  )
  for(family in c("moment", "invmoment")){
    for(case in list(list(p = 0.005, range = c(-0.6, 3)), list(p = 0.995, range = c(-3, 0.6)))){
      theta <- with_init_range(nonlocal[[family]], case$range)
      checked_at <- case$p
      info <- paste(family, case$p)
      expect_true(BayesTools:::.JAGS_check_inits_input(list(theta = theta), 2L, 1L), info = info)
      starts <- init_values(theta)
      expect_true(all(is.finite(starts) & starts >= case$range[1L] & starts <= case$range[2L]), info = info)
      draw_at_location <- TRUE
      expect_init_range_refusal(init_values(theta), "probability", "theta")
      draw_at_location <- FALSE
    }
  }
})

test_that("a start in the extreme tails of an accepted range is refused when it is drawn", {

  # These ranges pass the check before drawing (seed 1 gives a start), but
  # the first uniform of the seed lies in an extreme tail whose quantile
  # rounds onto the pole of the density (Beta at 1, Gamma at 0) or overflows
  # (lognormal): the start is refused, and another seed avoids it.
  tails <- list(
    list(theta = with_init_range(prior("beta", list(1, 0.2)), c(0, 1)), seed = 2631),
    list(theta = with_init_range(prior("gamma", list(shape = 0.01, rate = 1)), c(0, 1)), seed = 531),
    list(theta = with_init_range(prior("lognormal", list(meanlog = 0, sdlog = 250)), c(1, Inf)), seed = 153)
  )
  for(case in tails){
    expect_true(BayesTools:::.JAGS_check_inits_input(list(theta = case$theta), 1L, case$seed))
    start <- init_values(case$theta, chains = 1L, seed = 1)
    expect_true(is.finite(start) && is.finite(lpdf(case$theta, start)))
    condition <- expect_init_range_refusal(init_values(case$theta, chains = 1L, seed = case$seed), "probability", "theta")
    expect_identical(condition$init_range, attr(case$theta, "init_range"))
  }
  expect_identical(conditionMessage(condition), paste0(
    "The initial value of 'theta' drawn from its prior attribute 'init_range' c(1, Inf) is not a ",
    "finite value of the prior where its log density is finite (the check before drawing covers the ",
    "bulk of the range, not its extreme tails). Use another seed or a narrower range; equal bounds ",
    "fix the start."
  ))
})

test_that("a failed inversion is set to a bound only beyond the checked quantiles", {

  # The inversion fails (NaN) everywhere but at the checked probabilities,
  # whose quantiles bracket the draws below 0.005 and above 0.995.
  local_mocked_bindings(
    .JAGS_init_range_quantile = function(restricted, u){
      if(u == 0.005) 0.4 else if(u == 0.5) 0.5 else if(u == 0.995) 0.6 else NaN
    },
    .package = "BayesTools"
  )
  theta <- with_init_range(prior("normal", list(0, 1)), c(0.3, 0.7))
  first_u <- vapply(1:3000, function(seed) withr::with_seed(seed, stats::runif(1)), numeric(1))
  draw <- function(seed) withr::with_seed(seed, BayesTools:::.JAGS_init_range_draw(theta, "theta"))

  expect_identical(draw(which(first_u < 0.005)[1L]), 0.3)
  expect_identical(draw(which(first_u > 0.995)[1L]), 0.7)
  expect_init_range_refusal(draw(which(first_u > 0.01 & first_u < 0.99)[1L]), "probability", "theta")
})

test_that("an attributed prior draws one uniform, or none with equal bounds", {

  ranged <- list(
    a = with_init_range(prior("normal", list(0, 1)), c(0, 1)),
    b = with_init_range(prior("gamma", list(2, 1)), c(1, Inf)),
    c = with_init_range(prior("invmoment", list(location = 0, tau = 1, order = 2, df = 3)), c(0.5, 2)),
    d = with_init_range(prior("normal", list(0, 1)), c(0.5, 0.5)),
    e = with_init_range(prior("beta", list(2, 2), list(0.1, 0.9)), c(-Inf, 0.5))
  )
  state_after <- function(code) withr::with_seed(7, {
    code
    .Random.seed
  })

  # one uniform for each of a, b, c and e, none for d or for the input check
  expect_identical(state_after(BayesTools:::.JAGS_get_inits.fun(ranged)), state_after(stats::runif(4)))
  expect_identical(state_after(BayesTools:::.JAGS_get_inits.fun(ranged["d"])), state_after(NULL))
  expect_identical(state_after(BayesTools:::.JAGS_check_inits_input(ranged, 2L, 1L)), state_after(NULL))

  # the uniform is mapped through the quantile function between the prior
  # probabilities of the bounds
  u <- withr::with_seed(7, stats::runif(1))
  start <- withr::with_seed(7, BayesTools:::.JAGS_get_inits.fun(ranged["a"]))$a
  expect_lt(abs(start - stats::qnorm(0.5 + u * (stats::pnorm(1) - 0.5))), 1e-14)
})

test_that("restarts draw from the same ranges", {

  withr::local_preserve_seed()
  ranged <- list(
    sigma = with_init_range(prior("invgamma", list(0.01, 0.025)), c(2, 3)),
    b     = with_init_range(prior("normal", list(0, 1)), c(0.4, 0.4))
  )
  # the initial values of the second attempt of a fit with seed 1
  restart_seed <- BayesTools:::.JAGS_restart_seeds(1, 2)[[2L]]
  inits <- BayesTools:::.JAGS_fit_inits(ranged, chains = 3, seed = restart_seed, spread_starts = FALSE)
  sigma <- vapply(inits, `[[`, numeric(1), "sigma")
  expect_true(all(sigma >= 2 & sigma <= 3))
  expect_identical(vapply(inits, `[[`, numeric(1), "b"), rep(0.4, 3L))
})

test_that("init_range is refused where a formula consumes or discards the declaration", {

  data  <- init_range_formula_data()
  base  <- list(intercept = prior("normal", list(0, 5)))
  ridge <- prior_regularized("ridge", scale = 1)
  inside <- function(priors, name, range){
    values <- vapply(JAGS_get_inits(priors, chains = 3, seed = 1), `[[`, numeric(1), name)
    all(values >= range[1L] & values <= range[2L])
  }

  # a fixed-scale ridge prior on a factor term, or supplying a group of terms,
  # is replaced by the priors of the terms
  expect_init_range_refusal(
    init_formula_priors(~ x + s, data, c(base, list(x = prior("normal", list(0, 1)), s = with_init_range(ridge, c(0.4, 0.5))))),
    "scope", "mu_s"
  )
  expect_init_range_refusal(
    init_formula_priors(~ x + z, data, c(base, list(shrink = with_init_range(ridge, c(0.4, 0.5))))),
    "scope", "mu_shrink"
  )
  # assigned to a continuous coefficient it is a scalar prior of that node
  expect_true(inside(init_formula_priors(~ x + z, data, c(base, list(x = with_init_range(ridge, c(0.4, 0.5)), z = ridge))),
                     "mu_x", c(0.4, 0.5)))

  # a default prior that fills no term is discarded; one that does passes the
  # attribute to the terms it fills
  factor_default <- prior_factor("normal", list(0, 1), contrast = "treatment")
  expect_init_range_refusal(
    init_formula_priors(~ x, data, c(base, list(x = prior("normal", list(0, 1)),
                                                "__default_factor" = with_init_range(factor_default, c(0, 1))))),
    "scope", "mu"
  )
  expect_init_range_refusal(
    init_formula_priors(~ x + s, data, c(base, list(x = prior("normal", list(0, 1)), "__default_factor" = factor_default,
      "__default_continuous" = prior_mixture(list(with_init_range(prior("normal", list(0, 1)), c(0, 1)), prior("cauchy", list(0, 1))))))),
    "scope", "mu"
  )
  defaulted <- init_formula_priors(~ x + z, data, c(base, list("__default_continuous" = with_init_range(prior("normal", list(0, 1)), c(0.4, 0.5)))))
  expect_true(inside(defaulted, "mu_x", c(0.4, 0.5)) && inside(defaulted, "mu_z", c(0.4, 0.5)))

  # a known group covariance enters through the formula term, as an object or a matrix
  ids <- levels(data$id)
  kernel <- matrix(0.2, length(ids), length(ids), dimnames = list(ids, ids))
  diag(kernel) <- 1
  known <- random_group_covariance(kernel, scale = "none")
  for(covariance in list(with_init_range(known, c(0, 1)), with_init_range(kernel, c(0, 1)),
                         list(id = with_init_range(known, c(0, 1))))){
    condition <- expect_init_range_refusal(
      random_effects_formula(~ 1 | id, group_covariance = covariance), "scope")
    expect_null(condition$parameter)
    expect_identical(condition$init_range, c(0, 1))
  }
  # ... and on the resolved term that JAGS_formula() compiles, on the object
  # or its matrix
  resolved <- random_effects_formula(~ 1 | id, group_covariance = known)
  sd_block <- prior_random(id = random_block(sd = prior("gamma", list(2, 2))))
  on_object <- on_matrix <- resolved
  on_object$terms[[1L]]$group_covariance <- with_init_range(known, c(0.4, 0.5))
  on_matrix$terms[[1L]]$group_covariance$covariance <- with_init_range(known$covariance, c(0.4, 0.5))
  for(attributed in list(on_object, on_matrix)){
    condition <- expect_init_range_refusal(init_formula_priors(attributed, data, base, sd_block), "scope", "mu")
    expect_identical(condition$init_range, c(0.4, 0.5))
  }
  expect_true(is.list(init_formula_priors(resolved, data, base, sd_block)))

  # the components of a correlation mixture are correlations, in every
  # structured covariance
  cor_mixture <- prior_mixture(list(
    with_init_range(prior("uniform", list(0.1, 0.8)), c(0.4, 0.5)),
    prior("uniform", list(0.1, 0.8))
  ), is_null = c(FALSE, FALSE))
  problems <- expectation_problems({
    for(structure in c("cs", "hcs", "ar1", "har", "car")){
      formula <- stats::as.formula(paste0("~ 1 + ", structure, "(", if(structure == "car") "t" else "s", " | id)"))
      priors <- init_formula_priors(formula, data, base, prior_random(id = random_block(
        sd = prior("gamma", list(2, 2)), covariance = random_covariance(cor = cor_mixture, cor_scale = "cor")
      )))
      condition <- tryCatch(JAGS_get_inits(priors, 1, 1), error = identity)
      expect_s3_class(condition, "BayesTools_init_range_invalid")
      expect_identical(condition$reason, "scope", info = structure)
      expect_identical(condition$parameter, "mu__xREx__id_rho", info = structure)
    }
  })
  expect_identical(problems, character())
})

test_that("comparisons of priors do not see the attribute", {

  plain <- list(
    sigma = prior("invgamma", list(0.01, 0.025)),
    mix   = prior_mixture(list(prior("normal", list(0, 1)), prior("cauchy", list(0, 1)))),
    b     = prior_spike_and_slab(prior("normal", list(0, 1)), prior_inclusion = prior("beta", list(1, 1)))
  )
  ranged <- list(
    sigma = with_init_range(plain$sigma, c(2, 3)),
    mix   = prior_mixture(list(with_init_range(prior("normal", list(0, 1)), c(0, 1)), prior("cauchy", list(0, 1)))),
    b     = prior_spike_and_slab(with_init_range(prior("normal", list(0, 1)), c(0, 1)),
                                 prior_inclusion = with_init_range(prior("beta", list(1, 1)), c(0.4, 0.6)))
  )
  without_range <- BayesTools:::.bt_without_init_range
  expect_identical(without_range(ranged$sigma), plain$sigma)
  expect_identical(without_range(ranged), plain)
  expect_identical(without_range(list(ranged, ranged)), list(plain, plain))

  # the prior list supplied to JAGS_check_convergence()
  matches <- BayesTools:::.bt_convergence_prior_list_matches
  expect_true(matches(plain, ranged))
  expect_true(matches(ranged, plain))
  expect_false(matches(c(plain[-1L], list(sigma = prior("invgamma", list(0.01, 0.05)))), ranged))

  # the formula prior metadata that bridge sampling compares with the fit's,
  # including nested components and inclusion priors
  data <- init_range_formula_data()
  design <- function(x_component, z_slab, z_inclusion){
    suppressMessages(JAGS_formula(~ x + z, "mu", data, list(
      intercept = prior("normal", list(0, 5)),
      x = prior_mixture(list(x_component, prior("cauchy", list(0, 1)))),
      z = prior_spike_and_slab(z_slab, prior_inclusion = z_inclusion)
    )))$formula_design
  }
  normal <- prior("normal", list(0, 1))
  beta   <- prior("beta", list(1, 1))
  mismatches <- BayesTools:::.bt_JAGS_bridge_formula_design_mismatches
  fitted <- design(normal, normal, beta)
  expect_identical(mismatches(fitted, design(with_init_range(normal, c(0, 1)), with_init_range(normal, c(0, 1)),
                                             with_init_range(beta, c(0.4, 0.6)))), character())
  expect_match(mismatches(fitted, design(prior("normal", list(0, 2)), normal, beta)), "formula prior metadata differ")
  expect_match(mismatches(fitted, design(normal, normal, prior("beta", list(1, 2)))), "formula prior metadata differ")

  # the effect priors of the conditional PET-PEESE plot merge into pairs
  point <- prior("point", list(0))
  bias  <- prior_mixture(list(prior_none(), prior_PET("normal", list(0, 1))), is_null = c(TRUE, FALSE))
  pair_weights <- function(mu){
    prior_list <- list(mu = mu, bias = bias)
    samples <- list(bias = 1)
    attr(samples, "prior_list") <- prior_list
    event <- BayesTools:::.condition_event(prior_list, "mu", "AND")
    samples <- BayesTools:::.bt_meta_set(samples, "condition", list(condition_event = event))
    pairs <- BayesTools:::.petpeese_samples_prior_pairs(samples, "mu")
    vapply(pairs$prior_list, BayesTools:::.prior_model_weight, numeric(1))
  }
  same <- pair_weights(prior_mixture(list(point, normal, normal), is_null = c(TRUE, FALSE, FALSE)))
  expect_identical(pair_weights(prior_mixture(list(point, normal, with_init_range(normal, c(-1, 1))),
                                              is_null = c(TRUE, FALSE, FALSE))), same)
  expect_identical(length(same), 2L)
  expect_identical(length(pair_weights(prior_mixture(list(point, normal, prior("normal", list(0, 2))),
                                                     is_null = c(TRUE, FALSE, FALSE)))), 4L)
})

# Factor priors: every coordinate of the node JAGS samples for the term starts
# inside the range. A multivariate t is sampled as 'z / sqrt(s)' (centred at
# zero), so its coordinates are the starts of 'prior_par_z_<name>' over the
# square root of those of 'prior_par_s_<name>'.
factor_levels <- function(prior, levels) prior_factor_levels(prior, levels)
factor_coordinates <- function(chain, name){
  if(is.null(chain[[name]])){
    chain[[paste0("prior_par_z_", name)]] / sqrt(chain[[paste0("prior_par_s_", name)]])
  }else{
    chain[[name]]
  }
}

test_that("init_range is honored for every coordinate of a factor prior, for each contrast and family", {

  factors <- list(
    treatment   = factor_levels(prior_factor("normal", list(0, 10), contrast = "treatment"), 4),
    independent = factor_levels(prior_factor("t", list(0, 1, 3), contrast = "independent"), 3),
    positive    = factor_levels(prior_factor("gamma", list(2, 1), contrast = "independent"), 3),
    orthonormal = factor_levels(prior_factor("mnormal", list(mean = 0, sd = 1), contrast = "orthonormal"), 4),
    meandif     = factor_levels(prior_factor("mnormal", list(mean = 0, sd = 2), contrast = "meandif"), 3),
    mcauchy     = factor_levels(prior_factor("mcauchy", list(location = 0, scale = 0.5), contrast = "meandif"), 4),
    mt          = factor_levels(prior_factor("mt", list(location = 0, scale = 1, df = 4), contrast = "orthonormal"), 3)
  )
  ranges <- list(finite = c(0.25, 0.75), lower_open = c(-Inf, -1), upper_open = c(2, Inf), equal = c(0.3, 0.3))

  problems <- expectation_problems({
    for(name in names(factors)){
      K <- BayesTools:::.get_prior_factor_levels(factors[[name]])
      for(range_name in names(ranges)){
        range <- ranges[[range_name]]
        if(name == "positive" && range_name == "lower_open") range <- c(-Inf, 1)
        label <- paste(name, range_name)
        inits <- JAGS_get_inits(list(f = with_init_range(factors[[name]], range)), chains = 4, seed = 1)
        values <- lapply(inits, factor_coordinates, name = "f")
        expect_identical(lengths(values), rep(K, 4L), info = label)
        expect_true(all(vapply(values, function(x) all(is.finite(x) & x >= range[1L] & x <= range[2L]), logical(1))),
                    info = label)
        if(range[1L] == range[2L]){
          expect_identical(values, rep(list(rep(range[1L], K)), 4L), info = label)
        }else{
          # every chain and coordinate at its own draw
          expect_identical(length(unique(unlist(values))), 4L * K, info = label)
        }
        if(name %in% c("mcauchy", "mt")){
          expect_identical(vapply(inits, `[[`, numeric(1), "prior_par_s_f"), rep(1, 4L), info = label)
        }
      }
    }
  })
  expect_identical(problems, character())
})

test_that("independent factor coordinates follow the scalar rule, one uniform per coordinate", {

  state_after <- function(code) withr::with_seed(7, {
    code
    .Random.seed
  })
  normal    <- prior("normal", list(0, 10))
  treatment <- with_init_range(factor_levels(prior_factor("normal", list(0, 10), contrast = "treatment"), 4), c(0.25, 0.75))
  ortho     <- with_init_range(factor_levels(prior_factor("mnormal", list(mean = 0, sd = 10), contrast = "orthonormal"), 4),
                               c(0.25, 0.75))
  mt        <- with_init_range(factor_levels(prior_factor("mt", list(location = 0, scale = 1, df = 4), contrast = "meandif"), 4),
                               c(0.25, 0.75))
  fixed     <- with_init_range(treatment, c(0.5, 0.5))

  # the coordinates of a treatment factor and of a spherical normal are the
  # draws of the scalar rule on the prior of one coordinate, in order
  scalar <- withr::with_seed(7, vapply(1:3, function(j){
    BayesTools:::.JAGS_init.simple(with_init_range(normal, c(0.25, 0.75)), "x")$x
  }, numeric(1)))
  expect_identical(withr::with_seed(7, BayesTools:::.JAGS_get_inits.fun(list(f = treatment)))$f, scalar)
  expect_identical(withr::with_seed(7, BayesTools:::.JAGS_get_inits.fun(list(f = ortho)))$f, scalar)

  # one uniform per coordinate (also for the multivariate t), none for equal
  # bounds or for the input check
  for(ranged in list(treatment, ortho, mt)){
    expect_identical(state_after(BayesTools:::.JAGS_get_inits.fun(list(f = ranged))), state_after(stats::runif(3)))
  }
  expect_identical(state_after(BayesTools:::.JAGS_get_inits.fun(list(f = fixed))), state_after(NULL))
  expect_identical(state_after(BayesTools:::.JAGS_check_inits_input(list(f = mt, g = treatment), 2L, 1L)), state_after(NULL))
})

test_that("the conditional rule of a multivariate t factor prior agrees with its prior draws", {

  # Without a restriction, coordinates drawn in order from their conditional
  # laws are draws of the joint prior. 1000 starts (250 seeds of 4 chains) are
  # compared with 20000 draws of the prior by the two-sample
  # Kolmogorov-Smirnov statistic of each coordinate, of the norm, and of the
  # product of the first two coordinates, at the critical value of level
  # 0.001, 1.95 * sqrt((n + m) / (n m)).
  df    <- 3
  scale <- 0.7
  mt    <- factor_levels(prior_factor("mt", list(location = 0, scale = scale, df = df), contrast = "meandif"), 4)
  starts <- do.call(rbind, lapply(1:250, function(seed){
    inits <- JAGS_get_inits(list(f = with_init_range(mt, c(-Inf, Inf))), chains = 4, seed = seed)
    do.call(rbind, lapply(inits, factor_coordinates, name = "f"))
  }))
  draws <- withr::with_seed(20261204, rng(prior("mt", list(location = 0, scale = scale, df = df, K = 3)), 20000))
  critical  <- 1.95 * sqrt((nrow(starts) + nrow(draws)) / (nrow(starts) * nrow(draws)))
  statistic <- function(a, b) unname(suppressWarnings(stats::ks.test(a, b))$statistic)
  statistics <- c(
    coordinate_1 = statistic(starts[, 1L], draws[, 1L]),
    coordinate_2 = statistic(starts[, 2L], draws[, 2L]),
    coordinate_3 = statistic(starts[, 3L], draws[, 3L]),
    norm         = statistic(sqrt(rowSums(starts^2)), sqrt(rowSums(draws^2))),
    product      = statistic(starts[, 1L] * starts[, 2L], draws[, 1L] * draws[, 2L])
  )
  expect_true(all(statistics < critical), info = paste(names(statistics), signif(statistics, 3), collapse = ", "))

  # restricted to a range, every coordinate is inside it, and the first
  # coordinate follows its marginal t restricted to the range
  range <- c(0.2, 1.5)
  values <- unlist(lapply(1:250, function(seed){
    inits <- JAGS_get_inits(list(f = with_init_range(mt, range)), chains = 4, seed = seed)
    lapply(inits, factor_coordinates, name = "f")
  }), recursive = FALSE)
  expect_true(all(vapply(values, function(x) all(x >= range[1L] & x <= range[2L]), logical(1))))
  first <- vapply(values, `[[`, numeric(1), 1L)
  marginal <- function(x) stats::pt(x / scale, df)
  u <- (marginal(first) - marginal(range[1L])) / (marginal(range[2L]) - marginal(range[1L]))
  expect_lt(unname(stats::ks.test(u, "punif")$statistic), 1.95 / sqrt(1000))
})

test_that("later multivariate t coordinates follow their restricted conditional laws", {

  # An independent calculation from the same uniforms: coordinate j is the t
  # with df + j - 1 degrees of freedom and scale
  # sqrt((df * scale^2 + sum of the earlier squares) / (df + j - 1)),
  # restricted to the range by its probabilities at the two bounds.
  df    <- 2.5
  scale <- 0.7
  range <- c(0.2, 1.5)
  mt    <- with_init_range(factor_levels(prior_factor("mt", list(location = 0, scale = scale, df = df),
                                                      contrast = "meandif"), 4), range)
  restricted_quantiles <- function(u){
    x <- numeric(length(u))
    for(j in seq_along(u)){
      nu    <- df + j - 1
      sigma <- sqrt((df * scale^2 + sum(x[seq_len(j - 1L)]^2)) / nu)
      p     <- stats::pt(range / sigma, nu)
      x[j]  <- sigma * stats::qt(p[1L] + u[j] * diff(p), nu)
    }
    x
  }
  compared <- lapply(1:30, function(seed){
    drawn <- withr::with_seed(seed, list(
      x = BayesTools:::.JAGS_get_inits.fun(list(f = mt))$prior_par_z_f, state = .Random.seed))
    expected <- withr::with_seed(seed, list(x = restricted_quantiles(stats::runif(3)), state = .Random.seed))
    list(error = max(abs(drawn$x - expected$x)), same_state = identical(drawn$state, expected$state))
  })
  expect_lt(max(vapply(compared, `[[`, numeric(1), "error")), 1e-12)
  expect_true(all(vapply(compared, `[[`, logical(1), "same_state")))
})

test_that("a multivariate t factor prior with tiny degrees of freedom starts at equal bounds", {

  # 'df + 1 - 1' rounds to zero for df = 2^-55: the first coordinate is drawn
  # from the marginal law itself, and equal bounds need no conditional law
  mt <- with_init_range(factor_levels(prior_factor("mt", list(location = 0, scale = 1, df = 2^-55),
                                                   contrast = "orthonormal"), 3), c(0.25, 0.25))
  inits <- JAGS_get_inits(list(f = mt), chains = 2, seed = 12)
  expect_identical(lapply(inits, `[[`, "prior_par_z_f"), rep(list(c(0.25, 0.25)), 2L))
  expect_identical(vapply(inits, `[[`, numeric(1), "prior_par_s_f"), c(1, 1))
  # no random number is drawn
  expect_identical(withr::with_seed(7, {
    BayesTools:::.JAGS_get_inits.fun(list(f = mt))
    .Random.seed
  }), withr::with_seed(7, .Random.seed))
})

test_that("multivariate t starts in a range are those of the build before the marginal first coordinate", {

  # Reference values dumped from ae118341, which drew the first coordinate
  # from the conditional law with 'df + j - 1' degrees of freedom: bit
  # identical on one platform; elsewhere libm may differ in the last bits.
  mt <- with_init_range(factor_levels(prior_factor("mt", list(location = 0, scale = 0.7, df = 2.5),
                                                   contrast = "meandif"), 4), c(0.2, 1.5))
  values <- lapply(JAGS_get_inits(list(f = mt), chains = 2, seed = 5), `[[`, "prior_par_z_f")
  expected <- list(
    c(0x1.5d6a213299c83p-2, 0x1.841834ac337f4p-1, 0x1.313e14d886521p+0),
    c(0x1.9fac1cd2cafbcp-2, 0x1.1085635755228p-2, 0x1.79c9a4ebdb84fp-1)
  )
  if(identical(.Platform$OS.type, "windows")){
    expect_identical(values, expected)
  }else{
    expect_equal(values, expected, tolerance = 1e-12)
  }
})

test_that("factor priors refuse ranges that their coordinates cannot start in", {

  treatment <- factor_levels(prior_factor("normal", list(0, 1), contrast = "treatment"), 3)
  positive  <- factor_levels(prior_factor("gamma", list(2, 1), contrast = "independent"), 3)
  mt        <- factor_levels(prior_factor("mt", list(location = 0, scale = 1, df = 4), contrast = "orthonormal"), 3)

  expect_init_range_refusal(JAGS_get_inits(list(f = with_init_range(treatment, c(1, 0))), 1, 1), "malformed", "f")
  condition <- expect_init_range_refusal(JAGS_get_inits(list(f = with_init_range(positive, c(-2, -1))), 1, 1), "support", "f")
  expect_identical(conditionMessage(condition), paste0(
    "The prior attribute 'init_range' c(-2, -1) of the prior of 'f' does not meet the prior's ",
    "support c(0, Inf). Use a range that overlaps the support; equal bounds fix the start."
  ))
  expect_init_range_refusal(JAGS_get_inits(list(f = with_init_range(treatment, c(1e200, 2e200))), 1, 1), "probability", "f")
  expect_init_range_refusal(JAGS_get_inits(list(f = with_init_range(mt, c(1e300, 2e300))), 1, 1), "probability", "f")

  # point factor priors keep refusing it (ordered, regularized and R-squared
  # factor priors: the refusals of formula priors above)
  condition <- expect_init_range_refusal(JAGS_get_inits(list(
    f = with_init_range(factor_levels(prior_factor("point", list(0), contrast = "orthonormal"), 3), c(0, 0))
  ), 1, 1), "scope", "f")
  expect_identical(conditionMessage(condition), paste0(
    "The prior attribute 'init_range' is unavailable for the prior of 'f', a point prior: it applies only ",
    "to continuous scalar and factor priors, to the components of spike-and-slab and mixture priors, and ",
    "to the Beta 'total' of prior_R2() (the slab of a spike-and-slab total). Remove the attribute."
  ))
})

test_that("init_range reaches factor terms, their components and the factor-indexed SDs of a formula", {

  inside <- function(priors, name, range){
    values <- lapply(JAGS_get_inits(priors, chains = 3, seed = 1), factor_coordinates, name = name)
    all(vapply(values, function(x) length(x) > 0L && all(x >= range[1L] & x <= range[2L]), logical(1)))
  }
  data <- init_range_formula_data()
  base <- list(intercept = prior("normal", list(0, 5)), x = prior("normal", list(0, 1)))
  slab <- with_init_range(prior_factor("mnormal", list(0, 1), contrast = "orthonormal"), c(1, 2))
  treatment <- prior_factor("normal", list(0, 1), contrast = "treatment")

  expect_true(inside(init_formula_priors(~ x + s, data, c(base, list(
    s = with_init_range(prior_factor("normal", list(0, 10), contrast = "treatment"), c(0.5, 1))))), "mu_s", c(0.5, 1)))
  expect_true(inside(init_formula_priors(~ x + s, data, c(base, list(
    s = with_init_range(prior_factor("mcauchy", list(0, 1), contrast = "meandif"), c(-0.3, 0.2))))), "mu_s", c(-0.3, 0.2)))
  # a default factor prior passes the attribute to the terms it fills
  defaulted <- init_formula_priors(~ x + s + id, data, c(base, list(
    "__default_factor" = with_init_range(prior_factor("mnormal", list(0, 1), contrast = "meandif"), c(0.1, 0.2)))))
  expect_true(inside(defaulted, "mu_s", c(0.1, 0.2)) && inside(defaulted, "mu_id", c(0.1, 0.2)))
  # an interaction of factors
  expect_true(inside(init_formula_priors(~ x + s * id, data, c(base, list(
    s = treatment, id = treatment, "s:id" = with_init_range(treatment, c(3, 4))))), "mu_s__xXx__id", c(3, 4)))
  # the slab of a spike-and-slab and the component of a mixture
  spiked <- init_formula_priors(~ x + s, data, c(base, list(s = prior_spike_and_slab(
    slab, prior_inclusion = with_init_range(prior("beta", list(1, 1)), c(0.4, 0.5))))))
  expect_true(inside(spiked, "mu_s_variable", c(1, 2)) && inside(spiked, "mu_s_inclusion", c(0.4, 0.5)))
  mixed <- init_formula_priors(~ x + s, data, c(base, list(s = prior_mixture(list(
    with_init_range(treatment, c(-2, -1)), treatment)))))
  expect_true(inside(mixed, "mu_s_component_1", c(-2, -1)))
  expect_false(inside(mixed, "mu_s_component_2", c(-2, -1)))
  # the SDs of hcs() and har() blocks, one per level, are an independent
  # factor prior built from the block's SD prior
  for(structure in c("hcs", "har")){
    priors <- init_formula_priors(stats::as.formula(paste0("~ 1 + ", structure, "(s | id)")), data, base[1L],
      prior_random(id = random_block(sd = with_init_range(prior("gamma", list(2, 2)), c(0.4, 0.5)))))
    expect_true(inside(priors, "mu__xREx__id_s", c(0.4, 0.5)), info = structure)
  }
})

test_that("without the attribute factor priors draw the initial values of BayesTools 0.5.0.9025", {

  # Reference values dumped from the build before factor ranges (0.5.0.9025,
  # db950c7a, .work/tmp/fit-start/factor-inits-before.rds): bit identical on
  # one platform; elsewhere libm may differ in the last bits.
  same_values <- function(object, expected){
    if(identical(.Platform$OS.type, "windows")){
      expect_identical(object, expected)
    }else{
      expect_equal(object, expected, tolerance = 1e-12)
    }
  }
  priors <- list(
    f_treat = factor_levels(prior_factor("normal", list(0, 1), contrast = "treatment"), 3),
    f_indep = factor_levels(prior_factor("t", list(0, 1, 3), contrast = "independent"), 3),
    f_ortho = factor_levels(prior_factor("mnormal", list(mean = 0, sd = 1), contrast = "orthonormal"), 3),
    f_mcau  = factor_levels(prior_factor("mcauchy", list(location = 0, scale = 0.5), contrast = "meandif"), 3),
    f_mt    = factor_levels(prior_factor("mt", list(location = 0, scale = 1, df = 4), contrast = "orthonormal"), 3),
    f_ss    = prior_spike_and_slab(factor_levels(prior_factor("mnormal", list(mean = 0, sd = 1), contrast = "meandif"), 3),
                                   prior_inclusion = prior("beta", list(1, 1))),
    f_mix   = prior_mixture(list(factor_levels(prior_factor("normal", list(0, 1), contrast = "treatment"), 3),
                                 factor_levels(prior_factor("normal", list(0, 2), contrast = "treatment"), 3)))
  )
  inits <- JAGS_get_inits(priors, chains = 2, seed = 3)
  expect_identical(vapply(inits, `[[`, integer(1), ".RNG.seed"), c(721735354L, 1653298151L))
  values <- lapply(inits, function(chain) chain[setdiff(names(chain), c(".RNG.seed", ".RNG.name"))])
  same_values(values, list(
    list(f_treat = c(-0x1.ec8289649c658p-1, -0x1.2b8bdcf401d0cp-2),
         f_indep = c(0x1.7eca828eb222bp-1, 0x1.a0d1d937afc51p-2, 0x1.e93fc0ca05ebp-4),
         f_ortho = c(0x1.11f08ec95d1eap-1, -0x1.2ad25d3aec2cap-1),
         prior_par_s_f_mcau = 0x1.5969734c9b048p-11,
         prior_par_z_f_mcau = c(-0x1.51f97d80ffb2fp-1, 0x1.9eedeb811b85ep-2),
         prior_par_s_f_mt = 0x1.cbee6ee648ee8p+0,
         prior_par_z_f_mt = c(0x1.62963c27d731cp-1, -0x1.4aeea700ea5cap-2),
         f_ss_variable = c(-0x1.e0801ee690017p-4, -0x1.b0d1e36bc7e2dp-2),
         f_ss_inclusion = 0x1.989a7ea6p-1,
         f_mix_component_1 = c(-0x1.a11bc74eef321p-1, 0x1.9650a732483f2p-1),
         f_mix_component_2 = c(0x1.6d1cd020bfbcep-2, -0x1.3d7352603de09p+0),
         f_mix_indicator = 2L),
    list(f_treat = c(-0x1.f0150008bc05ep-2, -0x1.7b6de0338495dp-1),
         f_indep = c(0x1.e33f4d349c223p-1, -0x1.a2e1937506f6p-3, -0x1.4c5049182e394p+2),
         f_ortho = c(0x1.7916cf2a55334p-1, -0x1.6894aa92f0634p-2),
         prior_par_s_f_mcau = 0x1.79472bf7806c2p+1,
         prior_par_z_f_mcau = c(-0x1.f564aeab4673cp-2, 0x1.9667df3edc482p-2),
         prior_par_s_f_mt = 0x1.4f17f4435fef4p+0,
         prior_par_z_f_mt = c(-0x1.3dea0c0855f9bp-2, 0x1.b2ea1e0358a92p+0),
         f_ss_variable = c(-0x1.96d4fc8fa72d4p-1, 0x1.64ccdb4ebe9dfp-2),
         f_ss_inclusion = 0x1.f9fcaf62p-1,
         f_mix_component_1 = c(-0x1.4c32480551a7ap-3, 0x1.21805e3a81dacp+0),
         f_mix_component_2 = c(-0x1.d27aa4f773c4ap-1, -0x1.cc5f86fdcefcep+0),
         f_mix_indicator = 1L)
  ))
})

test_that("comparisons of priors do not see the attribute of factor priors", {

  treatment <- factor_levels(prior_factor("normal", list(0, 1), contrast = "treatment"), 3)
  plain  <- list(
    f = factor_levels(prior_factor("mnormal", list(mean = 0, sd = 1), contrast = "orthonormal"), 3),
    g = prior_spike_and_slab(treatment)
  )
  ranged <- list(
    f = with_init_range(plain$f, c(0, 1)),
    g = prior_spike_and_slab(with_init_range(treatment, c(0, 1)))
  )
  expect_identical(BayesTools:::.bt_without_init_range(ranged), plain)
  expect_true(BayesTools:::.bt_convergence_prior_list_matches(plain, ranged))
  expect_true(BayesTools:::.bt_convergence_prior_list_matches(ranged, plain))

  # the syntax and monitored nodes are those of the prior without it
  syntax <- "model{\n}"
  expect_identical(JAGS_add_priors(syntax, ranged), JAGS_add_priors(syntax, plain))
  expect_identical(JAGS_to_monitor(ranged), JAGS_to_monitor(plain))

  # the formula prior metadata that bridge sampling compares with the fit's
  data <- init_range_formula_data()
  design <- function(s){
    suppressMessages(JAGS_formula(~ x + s, "mu", data, list(
      intercept = prior("normal", list(0, 5)), x = prior("normal", list(0, 1)), s = s
    )))
  }
  term   <- prior_factor("normal", list(0, 1), contrast = "treatment")
  fitted <- design(term)
  attributed <- design(with_init_range(term, c(0, 1)))
  expect_identical(attributed$formula_syntax, fitted$formula_syntax)
  mismatches <- BayesTools:::.bt_JAGS_bridge_formula_design_mismatches
  expect_identical(mismatches(fitted$formula_design, attributed$formula_design), character())
  expect_match(mismatches(fitted$formula_design, design(prior_factor("normal", list(0, 2), contrast = "treatment"))$formula_design),
               "formula prior metadata differ")
})
