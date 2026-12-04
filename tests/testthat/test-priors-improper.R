skip_if_not_test_profile("unit")

# The R interface of the improper Jeffreys priors (prior_jeffreys()): the prior
# family, the places it is admitted and refused, JAGS syntax and initial
# values, the marginal-likelihood signature and its comparisons. Live fits are
# in test-certification-jeffreys-interface.R.

.improper_with_range <- function(type, init_range){

  prior <- prior_jeffreys(type)
  attr(prior, "init_range") <- init_range
  prior
}

test_that("prior_jeffreys() builds the location and scale priors with their supports", {

  mu    <- prior_jeffreys("location")
  sigma <- prior_jeffreys("scale", prior_weights = 2)
  expect_true(is.prior(mu))
  expect_true(is.prior.improper(mu))
  expect_false(is.prior.simple(mu))
  expect_false(is.prior.improper(prior("normal", list(0, 1))))
  expect_identical(mu$truncation, list(lower = -Inf, upper = Inf))
  expect_identical(sigma$truncation, list(lower = 0, upper = Inf))
  expect_identical(sigma$prior_weights, 2)
  expect_identical(range(mu), c(-Inf, Inf))
  expect_identical(range(sigma), c(0, Inf))

  message <- "The 'type' argument is required and must be \"location\" or \"scale\"."
  expect_error(prior_jeffreys(), message, fixed = TRUE)
  expect_error(prior_jeffreys("flat"), message, fixed = TRUE)
  expect_error(prior_jeffreys(c("location", "scale")), message, fixed = TRUE)
})

test_that("the priors print as Jeffreys(location) and Jeffreys(scale)", {

  expect_identical(print(prior_jeffreys("location"), silent = TRUE), "Jeffreys(location)")
  expect_identical(print(prior_jeffreys("scale"), silent = TRUE, short_name = TRUE), "Jeffreys(scale)")
  expect_identical(print(prior_jeffreys("scale"), plot = TRUE), quote(italic("Jeffreys(scale)")))
  expect_output(print(prior_jeffreys("scale")), "Jeffreys(scale)", fixed = TRUE)
  expect_identical(format(prior_jeffreys("location")), "Jeffreys(location)")
  expect_identical(format(prior_jeffreys("scale")), "Jeffreys(scale)")
})

test_that("lpdf() and pdf() return the unnormalized kernels", {

  x <- c(-Inf, -2, 0, 0.5, 3, Inf, NA)
  expect_identical(lpdf(prior_jeffreys("location"), x), c(-Inf, 0, 0, 0, 0, -Inf, NA))
  expect_identical(lpdf(prior_jeffreys("scale"), x), c(-Inf, -Inf, -Inf, -log(0.5), -log(3), -Inf, NA))
  expect_identical(pdf(prior_jeffreys("location"), c(-2, 5)), c(1, 1))
  expect_equal(pdf(prior_jeffreys("scale"), c(0.5, 4)), c(2, 0.25), tolerance = 1e-15)
  expect_identical(pdf(prior_jeffreys("scale"), c(-1, 0)), c(0, 0))
})

test_that("operations that need a normalized prior are refused", {

  sigma <- prior_jeffreys("scale")
  operations <- list(
    "rng()"    = function() rng(sigma, 2),
    "cdf()"    = function() cdf(sigma, 1),
    "ccdf()"   = function() ccdf(sigma, 1),
    "quant()"  = function() quant(sigma, 0.5),
    "mean()"   = function() mean(sigma),
    "var()"    = function() var(sigma),
    "sd()"     = function() sd(sigma),
    "plot()"   = function() plot(sigma),
    "lines()"  = function() lines(sigma),
    "density()" = function() density(sigma),
    "mcdf()"   = function() mcdf(sigma, 1),
    "mccdf()"  = function() mccdf(sigma, 1),
    "mlpdf()"  = function() mlpdf(sigma, 1),
    "mpdf()"   = function() mpdf(sigma, 1),
    "mquant()" = function() mquant(sigma, 0.5),
    "range() with 'quantiles'" = function() range(sigma, quantiles = 0.1)
  )
  problems <- expectation_problems({
    for(operation in names(operations)){
      condition <- tryCatch(operations[[operation]](), error = function(e) e)
      expect_true(
        inherits(condition, "BayesTools_prior_improper") && inherits(condition, "BayesTools_improper_prior") &&
          identical(condition$operation, operation) && identical(condition$prior, sigma) &&
          identical(conditionMessage(condition),
                    paste0("The prior Jeffreys(scale) is improper, so ", operation, " is undefined.")),
        info = operation
      )
    }
  })
  expect_identical(problems, character())
})

test_that("an improper prior is refused inside other priors and random effects", {

  mu    <- prior_jeffreys("location")
  sigma <- prior_jeffreys("scale")
  unsupported <- "BayesTools_prior_improper_unsupported"
  expect_error(prior_spike_and_slab(mu), class = unsupported)
  expect_error(prior_spike_and_slab(prior("normal", list(0, 1)), prior_inclusion = sigma), class = unsupported)
  expect_error(prior_mixture(list(mu, prior("normal", list(0, 1))), is_null = c(FALSE, TRUE)), class = unsupported)
  expect_error(prior_ordered(total = sigma), class = unsupported)
  expect_error(prior_R2(total = sigma), class = unsupported)
  expect_error(R2_random(fixed_share = sigma), class = unsupported)
  expect_error(prior_regularized("ridge", scale = sigma), class = unsupported)
  expect_error(prior_phacking(alpha = sigma), class = unsupported)
  expect_error(prior_random(sd = sigma), class = unsupported)
  expect_error(prior_random(sd = mu), class = unsupported)
  expect_error(random_block(sd = sigma), class = unsupported)
  expect_error(random_covariance(cor = mu), class = unsupported)

  condition <- tryCatch(prior_random(sd = sigma), error = function(e) e)
  expect_identical(condition$parameter, "sd")
  expect_identical(
    conditionMessage(condition),
    "The improper prior of 'sd' is unsupported: a random-effect SD or correlation needs a proper prior."
  )
  condition <- tryCatch(prior_spike_and_slab(mu), error = function(e) e)
  expect_identical(condition$reason, paste0(
    "an improper prior cannot be a component or the inclusion prior of a spike-and-slab or ",
    "mixture prior, because a closed gate draws the parameter from its prior"))
})

test_that("JAGS syntax uses the module distributions and a prior list is checked before JAGS", {

  prior_list <- list(mu = prior_jeffreys("location"), sigma = prior_jeffreys("scale"))
  syntax <- JAGS_add_priors("model{}", prior_list)
  # the argument is the position of the prior in the prior list
  expect_true(grepl("mu ~ dbt_jeffreys_location(1)", syntax, fixed = TRUE))
  expect_true(grepl("sigma ~ dbt_jeffreys_scale(2)", syntax, fixed = TRUE))
  expect_identical(JAGS_to_monitor(prior_list), c("mu", "sigma"))
  expect_true(.JAGS_prior_list_uses_BayesTools_module(prior_list["mu"]))
  expect_true(.JAGS_prior_list_uses_BayesTools_module(prior_list["sigma"]))

  # its own 'multiply_by' (it may be the multiplier of other priors)
  attr(prior_list$sigma, "multiply_by") <- "mu"
  condition <- tryCatch(JAGS_add_priors("model{}", prior_list), error = function(e) e)
  expect_s3_class(condition, "BayesTools_prior_improper_unsupported")
  expect_identical(condition$parameter, "sigma")

  # a hand-made container holding one
  nested <- list(beta = structure(list(prior_jeffreys("location"), prior("normal", list(0, 1))),
                                  class = c("prior", "prior.mixture")))
  expect_error(JAGS_add_priors("model{}", nested), class = "BayesTools_prior_improper_unsupported")
})

test_that("initial values are drawn from the kernel restricted to 'init_range'", {

  prior_list <- list(
    a     = structure(prior("normal", list(0, 1)), init_range = c(-1, 1)),
    mu    = .improper_with_range("location", c(2, 5)),
    sigma = .improper_with_range("scale", c(0.1, 10)),
    b     = structure(prior("normal", list(0, 1)), init_range = c(-1, 1))
  )
  inits <- JAGS_get_inits(prior_list, chains = 3, seed = 11)

  # one uniform per draw, in the order of the prior list (the proper priors'
  # starts are their restricted quantiles at the same uniforms)
  set.seed(11)
  u <- matrix(stats::runif(12), nrow = 4)
  expect_equal(vapply(inits, `[[`, numeric(1), "mu"), 2 + 3 * u[2, ], tolerance = 1e-14)
  expect_equal(vapply(inits, `[[`, numeric(1), "sigma"), exp(log(0.1) + log(100) * u[3, ]), tolerance = 1e-14)

  # the chains' seeds and the starts of the other parameters are those of the
  # same list with proper priors in their places
  proper <- prior_list
  proper$mu    <- structure(prior("normal", list(3, 1)), init_range = c(2, 5))
  proper$sigma <- structure(prior("normal", list(0, 1), list(0, Inf)), init_range = c(0.1, 10))
  reference <- JAGS_get_inits(proper, chains = 3, seed = 11)
  for(field in c("a", "b", ".RNG.seed", ".RNG.name")){
    expect_identical(lapply(inits, `[[`, field), lapply(reference, `[[`, field))
  }

  # equal bounds fix the start and draw no uniform
  fixed <- prior_list
  attr(fixed$mu, "init_range") <- c(3, 3)
  fixed_inits <- JAGS_get_inits(fixed, chains = 1, seed = 11)
  expect_identical(fixed_inits[[1]]$mu, 3)
  set.seed(11)
  u <- stats::runif(3)
  expect_equal(fixed_inits[[1]]$sigma, exp(log(0.1) + log(100) * u[2]), tolerance = 1e-14)
})

test_that("'init_range' is required and validated for improper priors", {

  check <- function(prior){
    tryCatch(JAGS_get_inits(list(sigma = prior), chains = 1, seed = 1), error = function(e) e)
  }
  missing <- check(prior_jeffreys("scale"))
  expect_s3_class(missing, "BayesTools_init_range_invalid")
  expect_identical(missing$reason, "required")
  expect_identical(missing$parameter, "sigma")
  expect_identical(conditionMessage(missing), paste0(
    "The improper prior Jeffreys(scale) of 'sigma' cannot be sampled, so its initial values need ",
    "the prior attribute 'init_range'. Set attr(prior, \"init_range\") <- c(lower, upper) to finite ",
    "bounds that cover plausible values, for example from half to twice the standard deviation of ",
    "the outcome."))
  expect_identical(check(.improper_with_range("scale", c(0, 1)))$reason, "support")
  expect_identical(check(.improper_with_range("scale", c(-1, 1)))$reason, "support")
  expect_identical(check(.improper_with_range("location", c(-Inf, 1)))$reason, "support")
  expect_identical(check(.improper_with_range("location", c(2, 1)))$reason, "malformed")
  expect_identical(check(.improper_with_range("location", NA_real_))$reason, "malformed")
})

test_that("a formula admits the improper prior on its intercept only", {

  data <- data.frame(x = c(-1, 0.5, 2, 3), f = factor(c("a", "b", "a", "b")))
  intercept <- .improper_with_range("location", c(-1, 1))
  output <- JAGS_formula(~ x, "mu", data, list(intercept = intercept, x = prior("normal", list(0, 1))))
  expect_true(is.prior.improper(output$prior_list$mu_intercept))
  expect_true(grepl("mu_intercept", output$formula_syntax, fixed = TRUE))

  unsupported <- "BayesTools_prior_improper_unsupported"
  scale <- tryCatch(JAGS_formula(~ x, "mu", data, list(intercept = .improper_with_range("scale", c(1, 2)),
                                                       x = prior("normal", list(0, 1)))),
                    error = function(e) e)
  expect_s3_class(scale, unsupported)
  expect_identical(scale$parameter, "mu_intercept")
  term <- tryCatch(JAGS_formula(~ x, "mu", data, list(intercept = prior("normal", list(0, 1)),
                                                      x = .improper_with_range("location", c(-1, 1)))),
                   error = function(e) e)
  expect_s3_class(term, unsupported)
  expect_identical(term$parameter, "mu_x")
  expect_error(JAGS_formula(~ x, "mu", data, list(intercept = intercept, "__default_continuous" = prior_jeffreys("location"))),
               class = unsupported)
  expect_error(JAGS_formula(~ x, "mu", data[0, ], list(intercept = intercept, x = prior("normal", list(0, 1)))),
               class = unsupported)
  log_formula <- ~ x
  attr(log_formula, "log(intercept)") <- TRUE
  expect_error(JAGS_formula(log_formula, "mu", data, list(intercept = intercept, x = prior("normal", list(0, 1)))),
               class = unsupported)
  expect_error(JAGS_formula(~ x, "mu", data, list(intercept = prior_jeffreys("location"), x = prior("normal", list(0, 1)))),
               class = "BayesTools_init_range_invalid")
  expect_error(JAGS_formula(~ x + (1 | f), "mu", data, list(intercept = intercept, x = prior("normal", list(0, 1))),
                            prior_random = prior_random(sd = prior_jeffreys("scale"))),
               class = unsupported)
})

test_that("marginal-likelihood objects record their improper priors", {

  plain <- bridgesampling_object(-3)
  expect_false("improper_priors" %in% names(plain))
  expect_identical(names(plain), c("schema_version", "logml", "scale", "success", "iteration_limit_exceeded",
                                   "repetitions", "aggregation", "diagnostics"))

  declared <- bridgesampling_object(-3, improper_priors = c(sigma = "scale", mu = "location"))
  expect_identical(declared$improper_priors, c(mu = "location", sigma = "scale"))
  expect_identical(unclass(declared)[names(plain)], unclass(plain))
  expect_output(print(declared), paste0(
    "defined up to a constant shared by models with the same improper priors: ",
    "mu Jeffreys(location), sigma Jeffreys(scale)"), fixed = TRUE)

  expect_error(bridgesampling_object(-3, improper_priors = c(mu = "flat")), "'improper_priors' must be")
  expect_error(bridgesampling_object(-3, improper_priors = c("location")), "'improper_priors' must be")
  corrupted <- declared
  corrupted$improper_priors <- rev(corrupted$improper_priors)
  expect_error(.bt_validate_marglik_result(corrupted), "sorted by name")
})

test_that("model sets whose marginal likelihoods carry different improper priors are refused", {

  both  <- bridgesampling_object(-20, improper_priors = c(mu = "location", sigma = "scale"))
  same  <- bridgesampling_object(-21, improper_priors = c(sigma = "scale", mu = "location"))
  none  <- bridgesampling_object(-21)
  other <- bridgesampling_object(-21, improper_priors = c(mu = "location", tau = "scale"))
  models <- function(...) lapply(list(...), function(marglik) list(marglik = marglik, prior_weights = 1))
  is_null <- list(beta = c(FALSE, TRUE))

  accepted <- ensemble_inference(models(both, same), "beta", is_null)
  expect_equal(accepted$beta$BF, exp(1), tolerance = 1e-14)
  expect_length(models_inference(models(both, same)), 2L)

  problems <- expectation_problems({
    for(second in list(none, other)){
      for(call in list(
        function() ensemble_inference(models(both, second), "beta", is_null),
        function() models_inference(models(both, second))
      )){
        condition <- tryCatch(call(), error = function(e) e)
        expect_true(
          inherits(condition, "BayesTools_improper_prior_mismatch") &&
            identical(condition$models, 1:2) &&
            identical(condition$signatures[[1]], both$improper_priors) &&
            identical(condition$signatures[[2]], second$improper_priors),
          info = conditionMessage(condition)
        )
      }
    }
  })
  expect_identical(problems, character())

  # a failed computation has no value and is left to 'on_failure'
  dropped <- suppressWarnings(ensemble_inference(models(both, same, bridgesampling_object(NA)), "beta",
                                                 list(beta = c(FALSE, TRUE, TRUE)), on_failure = "drop"))
  expect_equal(dropped$beta$BF, exp(1), tolerance = 1e-14)
})

test_that("prior laws that read an improper prior are unavailable and hypothesis draws leave them out", {

  slope <- prior("normal", list(0, 1))
  attr(slope, "multiply_by") <- "sigma"
  prior_list <- list(mu_intercept = prior_jeffreys("location"), mu_x = slope, sigma = prior_jeffreys("scale"))
  expect_identical(.prior_linear_improper_sources(prior_list, c(mu_x = 1)), "sigma")
  expect_identical(.prior_linear_improper_sources(prior_list, c(mu_intercept = 1, mu_x = -0.5)),
                   c("mu_intercept", "sigma"))
  expect_identical(.prior_linear_improper_sources(.marginal_posterior_strip_multiply_by(prior_list), c(mu_x = 1)),
                   character())

  condition <- tryCatch(.prior_linear_combination_density(prior_list, c(mu_intercept = 1)), error = function(e) e)
  expect_s3_class(condition, "BayesTools_formula_measure_unavailable")
  expect_identical(condition$reason, "improper_prior")
  expect_identical(condition$improper_priors, c(mu_intercept = "location"))
  expect_identical(conditionMessage(condition),
                   "The prior of 'mu_intercept' is improper, so the prior density is unavailable.")

  # a whole-list fallback of the hypothesis draws drops the improper priors
  context <- list(column_names = names(prior_list))
  whole <- .hypothesis_prior_draw_selection(context, prior_list, columns = NULL)
  expect_identical(names(whole$prior_list), "mu_x")
  expect_identical(whole$column_names, "mu_x")
  expect_identical(whole$omitted, c("mu_intercept", "sigma"))

  # the refusal of a statement
  condition <- tryCatch(.bt_hypothesis_improper_catch(.bt_formula_density_stop(
    "x", reason = "improper_prior", improper_priors = c(sigma = "scale")), "sigma > 1"),
    error = function(e) e)
  expect_s3_class(condition, "BayesTools_hypothesis_improper_prior")
  expect_identical(condition$statement, "sigma > 1")
  expect_identical(condition$parameters, "sigma")
  expect_identical(conditionMessage(condition),
                   "The hypothesis 'sigma > 1' is undefined because the prior of 'sigma' is improper.")
})

test_that("JAGS decides whether data depend on an improper node, sampler markers aside", {

  flat     <- .improper_with_range("location", c(-0.15, 0.15))
  informed <- prior("normal", list(0, 1))
  y <- c(-0.24, 0.15, 0.5, 0.12, -0.5, 0.77, -0.2, 0.3)
  fit <- function(syntax, prior_list = list(mu = flat), data = list(y = y, N = length(y)), ...){
    tryCatch(JAGS_fit(syntax, data = data, prior_list = prior_list, chains = 1, adapt = 100, burnin = 50,
                      sample = 100, seed = 12, silent = TRUE, ...),
             error = function(e) e)
  }
  reason <- "no data depend on the parameter, so its posterior is improper"
  refused <- function(condition, label){
    expect_s3_class(condition, "BayesTools_prior_improper_unsupported")
    expect_identical(condition$parameter, "mu", info = label)
    expect_identical(condition$reason, reason, info = label)
    expect_identical(conditionMessage(condition),
                     paste0("The improper prior of 'mu' is unsupported: ", reason, "."), info = label)
  }

  # data below 'mu' through a latent node, a generated prior relation, indexed
  # deterministic steps, a truncation bound, a link function, beside a
  # disjoint loop, and beside a sampler marker
  valid <- list(
    "unobserved hierarchy" = fit("model{ z ~ dnorm(mu, 1); for(i in 1:N){ y[i] ~ dnorm(z, 1) } }",
                                 add_parameters = "z"),
    "generated prior relation" = fit("model{ w <- mu; for(i in 1:N){ y[i] ~ dnorm(z, 1) } }",
                                     prior_list = list(mu = flat, z = prior("normal", list(expression(w), 1)))),
    "indexed deterministic steps" = fit("model{ a <- mu; for(i in 1:N){ m[i] <- 2 * a; y[i] ~ dnorm(m[i], 1) } }"),
    "truncation bounds" = fit("model{ a <- mu; y ~ dnorm(0, 1) T(a, a + 1) }", data = list(y = 0.2)),
    "link function" = fit("model{ a <- mu; for(i in 1:N){ log(m[i]) <- a; y[i] ~ dnorm(m[i], 1) } }",
                          data = list(y = exp(y), N = length(y))),
    "disjoint loop" = fit("model{ a <- mu; for(i in 1:N){ d[i] <- i; y[i] ~ dnorm(a, 1) } }"),
    "marked node with data" = fit("model{ for(i in 1:N){ y[i] ~ dnorm(mu + q, 1) } }",
                                  prior_list = list(mu = flat, q = informed), sampler_blocks = list(c("mu", "q")))
  )
  for(label in names(valid)){
    expect_s3_class(valid[[label]], "BayesTools_fit")
    expect_true(all(is.finite(as.matrix(coda::as.mcmc.list(valid[[label]]))[, "mu"])), info = label)
  }

  # no data below 'mu': nothing reads it, only a deterministic node that
  # nothing reads, an unobserved node, an array element that the data do not
  # read, or a sampler marker. Without a marker JAGS refuses to draw it from
  # its prior; with one, the module refuses it.
  for(blocks in list(NULL, list(c("mu", "z")))){
    refused(fit("model{ w <- mu; for(i in 1:N){ y[i] ~ dnorm(z, 1) } }", prior_list = list(mu = flat, z = informed),
                sampler_blocks = blocks), paste("dead deterministic, blocks:", length(blocks)))
  }
  refused(fit("model{ for(i in 1:N){ y[i] ~ dnorm(q, 1) } }", prior_list = list(mu = flat, q = informed)), "unused")
  refused(fit("model{ z ~ dnorm(mu, 1); for(i in 1:N){ y[i] ~ dnorm(q, 1) } }", prior_list = list(mu = flat, q = informed),
              sampler_blocks = list(c("mu", "q")), add_parameters = "z"), "unobserved terminal node")
  # JAGS names the node by its alias 'a[1]'; the refusal names the parameter
  refused(fit("model{ a[1] <- mu; a[2] <- 0; for(i in 1:N){ y[i] ~ dnorm(q + a[2], 1) } }",
              prior_list = list(mu = flat, q = informed), sampler_blocks = list(c("mu", "q"))), "index distinction")
  refused(fit("model{ for(i in 1:N){ y[i] ~ dnorm(q, 1) } }", prior_list = list(mu = flat, q = informed),
              sampler_blocks = list(c("mu", "q"))), "only a marker")
})

test_that("an improper prior as or below the SD source of a random effect is refused before JAGS", {

  tau    <- .improper_with_range("scale", c(0.7, 1.4))
  flat   <- .improper_with_range("location", c(0.1, 0.2))
  normal <- prior("normal", list(0, 1))
  y <- c(-0.24, 0.15, 0.5, 0.12, -0.5, 0.77, -0.2, 0.3)
  frame <- data.frame(g = factor(rep(letters[1:4], each = 2L)), h = factor(rep(1:2, 4L)), x = seq_along(y))
  source <- function(name, shape = "scalar") random_sd_source(name, shape = shape, positive = TRUE)
  fit <- function(formula, random, extra = "", residual = "1", prior_list = list(tau = tau),
                  formula_list = list(mu = formula), formula_prior_list = list(mu = list(intercept = normal))){
    tryCatch(JAGS_fit(paste0("model{ ", extra, " for(i in 1:N){ y[i] ~ dnorm(mu[i], ", residual, ") } }"),
                      data = list(y = y, N = length(y)), prior_list = prior_list,
                      formula_list = formula_list,
                      formula_data_list = lapply(formula_list, function(formula) frame),
                      formula_prior_list = formula_prior_list,
                      formula_random_prior_list = list(mu = random),
                      chains = 1, adapt = 100, burnin = 50, sample = 100, seed = 12, silent = TRUE),
             error = function(e) e)
  }
  remedy <- paste0("use a proper prior, or express the SD in units of the residual SD with a proper ",
                   "SD prior whose 'multiply_by' attribute names it")
  refused <- function(condition, parameter, source, relation, label){
    reason <- paste0("not supported ", relation, " the SD source '", source, "' of a random effect; ", remedy)
    expect_s3_class(condition, "BayesTools_prior_improper_unsupported")
    expect_identical(condition$parameter, parameter, info = label)
    expect_identical(condition$reason, reason, info = label)
    expect_identical(conditionMessage(condition), paste0("The improper prior of '", parameter, "' is ", reason, "."),
                     info = label)
  }

  # the source itself has the improper prior: a block, an allocation root, an
  # SD component, and a scale shared with the residual SD
  refused(fit(~ 1 + (1 | g), prior_random(g = random_block(sd_source = source("tau")))),
          "tau", "tau", "as", "block")
  refused(fit(~ 1 + (1 | g) + (1 | h), prior_random(allocation = random_variance_allocation(
    "pool", c("g", "h"), sd_source = source("tau")))), "tau", "tau", "as", "allocation root")
  refused(fit(~ 1 + (1 + x | g), prior_random(allocation = random_variance_allocation(
    "pool", "g", target = "sd_component", sd_source = source("tau")))), "tau", "tau", "as", "SD component")
  refused(fit(~ 1 + (1 | g), prior_random(g = random_block(sd_source = source("tau"))), residual = "pow(tau, -2)",
              formula_prior_list = list(mu = list(intercept = flat))), "tau", "tau", "as", "shared residual scale")
  # deterministic nodes computed from it: a per-row alias and the output of
  # a formula with an improper intercept
  refused(fit(~ 1 + (1 | g), prior_random(g = random_block(sd_source = source("taurow", "row"))),
              extra = "for(i in 1:N){ taurow[i] <- tau }"), "tau", "taurow", "below", "per-row alias")
  refused(fit(~ 1 + (1 | g), prior_random(g = random_block(sd_source = source("aux", "row"))), prior_list = list(),
              formula_list = list(mu = ~ 1 + (1 | g), aux = ~ 1),
              formula_prior_list = list(mu = list(intercept = normal), aux = list(intercept = flat))),
          "aux_intercept", "aux", "below", "formula output")

  # an independent proper SD source beside an improper residual SD fits, and
  # so does the remedy: the SD of the block in units of the residual SD
  sigma <- .improper_with_range("scale", c(0.7, 1.4))
  positive <- prior("lognormal", list(0, 0.5))
  independent <- fit(~ 1 + (1 | g), prior_random(g = random_block(sd_source = source("tau"))),
                     residual = "pow(sigma, -2)", prior_list = list(tau = positive, sigma = sigma))
  expect_s3_class(independent, "BayesTools_fit")
  sd_prior <- prior("normal", list(0, 1), truncation = list(0, Inf))
  attr(sd_prior, "multiply_by") <- "sigma"
  scaled <- fit(~ 1 + (1 | g), prior_random(g = random_block(sd = sd_prior)), residual = "pow(sigma, -2)",
                prior_list = list(sigma = sigma))
  expect_s3_class(scaled, "BayesTools_fit")
  expect_identical(attr(scaled, "formula_design")$mu$random_effects[[1L]]$sd_multiply_by, list("sigma"))
})

test_that("a bridge records the improper priors of its prior lists and of the fit", {

  mu    <- prior_jeffreys("location")
  sigma <- prior_jeffreys("scale")
  fit   <- structure(list(), prior_list = list(mu = mu, sigma = sigma))
  expect_identical(.bt_JAGS_bridge_improper_signature(list(mu = mu), fit), c(mu = "location", sigma = "scale"))
  expect_identical(.bt_JAGS_bridge_improper_signature(list(sigma = sigma, mu = mu), structure(list())),
                   c(mu = "location", sigma = "scale"))
  normal <- prior("normal", list(0, 1))
  expect_null(.bt_JAGS_bridge_improper_signature(list(mu = normal), structure(list(), prior_list = list(mu = normal))))
})

test_that("the prior family of a parameter is resolved among the models with positive prior probability", {

  mu     <- prior_jeffreys("location")
  normal <- prior("normal", list(0, 1))
  # a model without prior probability takes the prior of the counted ones, or
  # its improper prior is left out
  expect_identical(.mix_posteriors_resolve_improper(list(mu, NULL), "mu", c(TRUE, FALSE)), list(mu, mu))
  expect_identical(.mix_posteriors_resolve_improper(list(normal, mu), "mu", c(TRUE, FALSE)), list(normal, NULL))
  expect_identical(.mix_posteriors_resolve_improper(list(normal, NULL), "mu", c(TRUE, FALSE)), list(normal, NULL))
  # a counted model with another prior: no mixed prior
  condition <- tryCatch(.mix_posteriors_resolve_improper(list(mu, NULL), "mu", c(TRUE, TRUE)), error = function(e) e)
  expect_s3_class(condition, "BayesTools_improper_prior_mismatch")
  expect_s3_class(condition, "BayesTools_improper_prior")
  expect_identical(condition$models, 1:2)
  expect_identical(condition$signatures, list(c(mu = "location"), NULL))
  expect_identical(conditionMessage(condition), paste0(
    "The posterior samples of 'mu' cannot be mixed: its prior is improper in model 1 and not in model 2, ",
    "which keep prior probability, so the mixed prior is undefined."))

  # fits: a flat intercept against a proper one in a model with prior weight
  # zero, failed or not, under every failure policy and through every entry
  # point; 'zero' keeps a failed model with positive weight in the prior
  # model space
  frame <- data.frame(x = seq(-1, 1, length.out = 12))
  data  <- list(y = 0.4 + 0.3 * frame$x + sin(seq_len(12)) / 2, N = 12L)
  sigma <- .improper_with_range("scale", c(0.3, 1.5))
  fit <- function(intercept){
    JAGS_fit("model{ for(i in 1:N){ y[i] ~ dnorm(mu[i], 1 / pow(sigma, 2)) } }", data = data,
             prior_list = list(sigma = sigma), formula_list = list(mu = ~ x), formula_data_list = list(mu = frame),
             formula_prior_list = list(mu = list(intercept = intercept, x = normal)),
             chains = 1, adapt = 100, burnin = 100, sample = 200, seed = 7, silent = TRUE)
  }
  flat_fit   <- fit(.improper_with_range("location", c(0, 1)))
  proper_fit <- fit(prior("normal", list(0, 5)))
  flat_model <- list(fit = flat_fit, prior_weights = 1,
                     marglik = bridgesampling_object(-20, improper_priors = c(mu_intercept = "location", sigma = "scale")))
  model <- function(logml, weight){
    list(fit = proper_fit, prior_weights = weight,
         marglik = bridgesampling_object(logml, improper_priors = c(sigma = "scale")))
  }
  null <- list(mu_intercept = c(FALSE, FALSE), mu_x = c(FALSE, FALSE))
  flat_draws <- as.matrix(coda::as.mcmc.list(flat_fit))[, "mu_intercept"]
  for(second in list(model(NA_real_, 0), model(-19, 0))){
    models <- list(flat_model, second)
    for(policy in c("error", "drop", "zero")){
      inference <- models_inference(models, on_failure = policy)
      expect_identical(unname(vapply(inference, function(x) x$inference$prior_prob, numeric(1))), c(1, 0))
      expect_no_error(ensemble_inference(models, "mu_intercept", null["mu_intercept"], on_failure = policy))
      mixed <- mix_posteriors(models, c("mu_intercept", "mu_x"), null, seed = 1, n_samples = 100, on_failure = policy)
      expect_true(all(as.numeric(mixed$mu_intercept) %in% flat_draws), info = policy)
    }
    marginal <- marginal_inference(models, "mu_x", c("mu_intercept", "mu_x"), null, ~ x, n_samples = 100, seed = 1,
                                   silent = TRUE)
    expect_s3_class(marginal, "marginal_inference")
  }
  failed <- list(flat_model, model(NA_real_, 1))
  zero <- tryCatch(suppressWarnings(mix_posteriors(failed, "mu_intercept", null["mu_intercept"], seed = 1,
                                                   n_samples = 100, on_failure = "zero")),
                   error = function(e) e)
  expect_s3_class(zero, "BayesTools_improper_prior_mismatch")
  expect_identical(zero$models, 1:2)
  # a positive-weight model with other improper priors is still compared
  expect_error(models_inference(list(flat_model, model(-19, 1))), class = "BayesTools_improper_prior_mismatch")
})

test_that("prior-measure entry points refuse an improper prior", {

  sigma <- prior_jeffreys("scale")
  condition <- tryCatch(prior_density_ordinate(sigma, 0.5), error = function(e) e)
  expect_s3_class(condition, "BayesTools_prior_improper")
  expect_identical(condition$operation, "prior_density_ordinate()")

  # the status reports the improper prior as the reason and suggests nothing
  status <- prior_ordinate_status(sigma, c(0.5, 2))
  expect_identical(status$eligible, c(FALSE, FALSE))
  expect_identical(status$condition, rep("BayesTools_prior_improper", 2L))
  expect_identical(status$reason, rep(conditionMessage(condition), 2L))
  expect_identical(status$continuous_behavior, rep("undefined", 2L))

  # the identity display of plot_transformed_prior() is refused as the others
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  for(transformation in list(NULL, "exp")){
    condition <- tryCatch(plot_transformed_prior(list(q = sigma), "q", parameter = "q", plot_type = "ggplot",
                                                 transformation = transformation),
                          error = function(e) e)
    expect_s3_class(condition, "BayesTools_prior_improper")
    expect_s3_class(condition, "BayesTools_formula_measure_unavailable")
    expect_identical(condition$reason, "improper_prior")
  }
})

test_that("the refusals of hypotheses name the improper priors and the statement as submitted", {

  # a declared measure refusal carries its parameters as declared, whatever
  # quotes or words their names hold; the reason text is for display
  for(sources in list("sigma", c("mu_intercept", "sigma"), "mu_f[O'Brien]", "mu_f['a' and 'b']",
                      c("mu_f[O'Brien]", "lp_intercept"), "mu_a and b")){
    draws <- structure(c(0.1, 0.4), parameter = "b")
    draws <- .bt_formula_measure_mark(draws, "b", "prior_density", .bt_improper_sources_text(sources),
                                      cause = "improper_prior", sources = sources)
    expect_identical(posterior_metadata(draws, "measure_unavailable")$sources, list(sources))
    measure <- tryCatch(posterior_measure_check(draws, "prior_density"), error = function(e) e)
    expect_identical(measure$sources, sources)
    condition <- tryCatch(.bt_hypothesis_improper_catch(.bt_improper_measure_check(draws), "b > 0"),
                          error = function(e) e)
    expect_s3_class(condition, "BayesTools_hypothesis_improper_prior")
    expect_identical(condition$parameters, sources)
  }
  # an entry without declared parameters names its column; other entries
  # keep their own (or none) beside it
  draws <- .bt_formula_measure_mark(structure(c(0.1, 0.4), parameter = "b"), "b", "prior_density",
                                    "the prior Jeffreys(scale) is improper", cause = "improper_prior")
  condition <- tryCatch(.bt_hypothesis_improper_catch(.bt_improper_measure_check(draws), "b > 0"),
                        error = function(e) e)
  expect_identical(condition$parameters, "b")
  matrix_draws <- matrix(1:4 / 10, 2L, dimnames = list(NULL, c("a", "b")))
  matrix_draws <- .bt_formula_measure_mark(matrix_draws, "a", "support", "a reason", cause = "nonlinear_map")
  matrix_draws <- .bt_formula_measure_mark(matrix_draws, "b", "prior_density", "the prior of 'z' is improper",
                                           cause = "improper_prior", sources = "z")
  expect_identical(posterior_metadata(matrix_draws, "measure_unavailable")$sources, list(NULL, "z"))
  expect_error(.bt_formula_measure_mark(matrix_draws, "a", "atoms", "a reason", cause = "nonlinear_map",
                                        sources = NA_character_))

  # the expanded statements of a three-way statement map to it by position
  three <- "sigma < 0.8 vs sigma = 0.8 vs sigma > 0.8"
  single <- "sigma < 0.8 vs unconstrained"
  multiway <- .hypothesis_multiway_expand(c(three, single))
  condition <- tryCatch(.hypothesis_multiway_catch(.bt_hypothesis_improper_stop(
    multiway$statements[2:3], "sigma", 2:3), multiway), error = function(e) e)
  expect_identical(condition$statement, three)
  expect_identical(condition$statement_index, 1L)
  expect_identical(condition$parameters, "sigma")
  # the single statement spelled like the first expanded one stays its own
  condition <- tryCatch(.hypothesis_multiway_catch(.bt_hypothesis_improper_stop(
    multiway$statements[4L], "sigma", 4L), multiway), error = function(e) e)
  expect_identical(condition$statement, single)

  # every refused statement as submitted (spacing kept), in the order of the
  # request: draws, a fit, and two-sided and three-way statements in either
  # order, also when an expanded statement repeats a submitted one
  spaced <- "  sigma > 0.8   vs sigma < 0.6  "
  refused <- function(expr){
    condition <- tryCatch(expr, error = function(e) e)
    expect_s3_class(condition, "BayesTools_hypothesis_improper_prior")
    condition
  }
  sigma_draws <- seq(0.2, 1.8, length.out = 120)
  for(request in list(c(single, three), c(three, single), spaced, c(spaced, three))){
    condition <- refused(hypothesis_BF(sigma_draws, prior_jeffreys("scale"), request, parameter = "sigma", seed = 1))
    expect_identical(condition$statement, request)
    expect_identical(condition$parameters, "sigma")
  }
  data <- list(y = c(-0.24, 0.15, 0.5, 0.12, -0.5, 0.77, -0.2, 0.3), N = 8L)
  fit <- JAGS_fit("model{ for(i in 1:N){ y[i] ~ dnorm(mu + q, 1 / pow(sigma, 2)) } }", data = data,
                  prior_list = list(mu = .improper_with_range("location", c(-0.2, 0.2)),
                                    sigma = .improper_with_range("scale", c(0.3, 0.8)),
                                    q = prior("normal", list(0, 1))),
                  chains = 1, adapt = 100, burnin = 100, sample = 200, seed = 3, silent = TRUE)
  for(request in list(c(single, three), c(three, single), spaced, c(spaced, three))){
    condition <- refused(hypothesis_BF(fit, request, seed = 1))
    expect_identical(condition$statement, request)
    expect_identical(condition$parameters, "sigma")
  }
  condition <- refused(hypothesis_BF(fit, c("mu > 0", "q > 0", spaced), seed = 1))
  expect_identical(condition$statement, c("mu > 0", spaced))
  expect_identical(condition$parameters, c("mu", "sigma"))
})

test_that("a refusal of grouped posterior draws names only the statements on the refused levels", {

  # level A declares an improper prior law, level B a proper one; the joint
  # prior of the levels is prepared for every statement of the request
  level_draws <- function(){
    structure(rnorm(500), class = c("marginal_posterior.simple", "marginal_posterior", "numeric"),
              parameter = "f")
  }
  improper_level <- function(owners){
    draws <- level_draws()
    posterior_metadata(draws, "measure_unavailable") <- data.frame(
      column = "f", measure = "prior_density", reason = "prior unavailable", cause = "improper_prior",
      sources = I(list(owners)))
    draws
  }
  set.seed(57)
  owners  <- c("mu_f[O'Brien]", "mu_f['a' and 'b']")
  level_B <- level_draws()
  posterior_metadata(level_B, "atoms") <- posterior_atom_attribute()
  posterior_metadata(level_B, "prior_density") <- transformed_prior_density(
    list(f = prior("normal", list(0, 1))), "f", parameter = "f")
  grouped <- function(A, B){
    structure(list(A = A, B = B), class = c("marginal_posterior.factor", "marginal_posterior", "list"),
              parameter = "f")
  }
  posterior <- grouped(improper_level(owners), level_B)
  refused <- function(request, posterior){
    condition <- tryCatch(hypothesis_BF(posterior, hypothesis = request, parameter = "f", seed = 25),
                          error = function(e) e)
    expect_s3_class(condition, "BayesTools_hypothesis_improper_prior")
    condition
  }

  expect_s3_class(hypothesis_BF(posterior, hypothesis = "f[B] = 0", parameter = "f", seed = 25),
                  "BayesTools_table")
  # a two-way and a three-way statement on A beside a valid statement on B,
  # in either order; a statement on both levels is refused with A's
  three <- "f[A] < 0 vs f[A] = 0 vs f[A] > 0"
  for(request in list(c("f[B] = 0", "  f[A] > 0  "), c("f[B] = 0", three),
                      c(three, "f[B] = 0"), c("f[B] = 0", "f[B] < f[A]", "  f[A] > 0  "))){
    condition <- refused(request, posterior)
    on_A <- grepl("f[A]", request, fixed = TRUE)
    expect_identical(condition$statement, request[on_A])
    expect_identical(condition$statement_index, which(on_A))
    expect_identical(condition$parameters, owners)
  }
  # with both levels improper, every statement and the owners of both levels
  # in the order the request references the levels
  condition <- refused(c("f[B] = 0", "  f[A] > 0  "), grouped(improper_level(owners), improper_level("sigma")))
  expect_identical(condition$statement, c("f[B] = 0", "  f[A] > 0  "))
  expect_identical(condition$statement_index, 1:2)
  expect_identical(condition$parameters, c("sigma", owners))
})

test_that("improper priors are refused where a prior takes no prior of this kind", {

  mu    <- prior_jeffreys("location")
  sigma <- prior_jeffreys("scale")
  sd    <- prior("lognormal", list(0, 1))
  calls <- list(
    "factor distribution"  = list(function() prior_factor(mu, list(0, 1)), "distribution"),
    "factor parameters"    = list(function() prior_factor("mnormal", list(mu, 1)), "parameters"),
    "vector parameters"    = list(function() prior("mnormal", list(mu, 1, 3)), "parameters"),
    "scalar parameters"    = list(function() prior("normal", list(mu, 1)), "parameters"),
    "PET distribution"     = list(function() prior_PET(mu, list(0, 1)), "distribution"),
    "PEESE parameters"     = list(function() prior_PEESE("normal", list(mu, 1)), "parameters"),
    "allocation weights"   = list(function() random_variance_allocation("pool", c("a", "b"), sd = sd, weights = sigma),
                                  "weights"),
    "allocation inclusion" = list(function() random_variance_allocation("pool", c("a", "b"), sd = sd,
                                    inclusion = list(a = mu, b = prior("beta", list(1, 1)))), "inclusion")
  )
  problems <- expectation_problems({
    for(label in names(calls)){
      condition <- tryCatch(calls[[label]][[1L]](), error = function(e) e)
      expect_true(inherits(condition, "BayesTools_prior_improper_unsupported") &&
                    identical(condition$parameter, calls[[label]][[2L]]), info = label)
    }
  })
  expect_identical(problems, character())
})

test_that("the improper-prior checks keep the validation order of the constructors", {

  # the conditions of BayesTools 0.5.0.9025 (db950c7a): an argument is checked
  # for improper priors where it is first validated, so an earlier invalid or
  # missing argument is reported as before
  character_vector <- "The 'distribution' argument must be a character vector."
  bad_contrast     <- "The 'bad' values are not recognized by the 'contrast' argument."
  calls <- list(
    "prior(1)"                = list(function() prior(1), character_vector),
    "prior(NULL)"             = list(function() prior(NULL), "The 'distribution' argument cannot be NULL."),
    "prior_PET(1)"            = list(function() prior_PET(1), character_vector),
    "prior_PEESE(1)"          = list(function() prior_PEESE(1), character_vector),
    "factor, no parameters"   = list(function() prior_factor("normal", contrast = "bad"), bad_contrast),
    "factor, no distribution" = list(function() prior_factor(parameters = list(0, 1), contrast = "bad"), bad_contrast)
  )
  for(label in names(calls)){
    condition <- tryCatch(calls[[label]][[1L]](), error = function(e) e)
    expect_identical(class(condition), c("simpleError", "error", "condition"), info = label)
    expect_identical(conditionMessage(condition), calls[[label]][[2L]], info = label)
  }
})
