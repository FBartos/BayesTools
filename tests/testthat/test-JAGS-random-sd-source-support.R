skip_if_not_test_profile("unit")

# An external random-effect SD source (random_sd_source(), of a block or the
# 'sd_source' of a variance allocation) whose declared prior admits negative
# values is refused by JAGS_fit() before sampling, from the support of the
# declared prior; a nonnegative source compiles as before, and a source
# without a declared prior keeps random_sd_source(positive = ).

.sd_source_data <- function(){
  data <- data.frame(g = factor(rep(sprintf("g%d", 1:6), each = 4)), d = factor(rep(c("a", "b", "c"), 8)))
  data$y <- c(0.3, -0.2, 0.5, 0.1, -0.4, 0.2)[as.integer(data$g)] + rep(c(-0.1, 0.05, 0.1, -0.05), 6)
  data
}

.sd_source_fit <- function(model_priors, prior_random, formula = ~ 1 + (1 | g), extra = list(), syntax = ""){
  data <- .sd_source_data()
  do.call(JAGS_fit, c(list(
    model_syntax = paste0("model{\n  for(i in 1:N_mu){\n    y[i] ~ dnorm(mu[i], 1)\n  }\n", syntax, "}"),
    data = list(y = data$y), prior_list = model_priors,
    formula_list = list(mu = formula), formula_data_list = list(mu = data),
    formula_prior_list = list(mu = list(intercept = prior("normal", list(0, 1)))),
    formula_random_prior_list = list(mu = prior_random),
    chains = 1, adapt = 100, burnin = 100, sample = 100, seed = 1, silent = TRUE), extra))
}

.sd_source_block <- function(source = "tau") prior_random(g = random_block(sd_source = random_sd_source(source)))

.sd_source_allocation <- function(source = "tau"){
  prior_random(random_variance_allocation(
    name = "tot", terms = c(g = "g", d = "d"), sd_source = random_sd_source(source),
    weights = prior("dirichlet", list(alpha = c(2, 2)))))
}

.sd_source_two_blocks <- ~ 1 + random(1 | g, name = "g", covariance = "diag") + random(1 | d, name = "d", covariance = "diag")

test_that("external SD sources whose declared prior admits negative values are refused before sampling", {

  skip_if_not_installed("rjags")
  normal <- prior("normal", list(0, 1))
  message_for <- function(source, prior_text, unknown = FALSE){
    paste0("The random-effect SD source '", source, "' has the prior ", prior_text, ", ",
           if(unknown) "whose support cannot be established as nonnegative" else "which admits negative values",
           ", so the random effects would be fitted with negative SDs. Give '", source,
           "' a prior whose every component has support in [0, Inf), such as the same prior truncated at ",
           "zero ('truncation = list(0, Inf)').")
  }
  cases <- list(
    block = list(priors = list(tau = normal), random = .sd_source_block(), text = "Normal(0, 1)"),
    allocation = list(priors = list(tau = normal), random = .sd_source_allocation(), formula = .sd_source_two_blocks,
                      text = "Normal(0, 1)"),
    mixture = list(priors = list(tau = prior_mixture(list(prior("gamma", list(2, 2)), prior("normal", list(0, 1))))),
                   random = .sd_source_block()),
    spike_and_slab = list(priors = list(tau = prior_spike_and_slab(normal, prior_inclusion = prior("beta", list(1, 1)))),
                          random = .sd_source_block()),
    expression_point = list(priors = list(tau = prior("point", list(location = expression(a - 1))), a = normal),
                            random = .sd_source_block(), unknown = TRUE),
    other_formula = list(priors = list(), random = .sd_source_block("eta_intercept"), source = "eta_intercept",
                         extra = list(formula_list = list(mu = ~ 1 + (1 | g), eta = ~ 1),
                                      formula_data_list = list(mu = .sd_source_data(), eta = .sd_source_data()),
                                      formula_prior_list = list(mu = list(intercept = normal),
                                                                eta = list(intercept = normal))),
                         syntax = "  for(i in 1:N_eta){ z[i] ~ dnorm(eta[i], 1) }\n", text = "Normal(0, 1)")
  )
  for(case in names(cases)){
    spec <- cases[[case]]
    source <- if(is.null(spec$source)) "tau" else spec$source
    formula <- if(is.null(spec$formula)) ~ 1 + (1 | g) else spec$formula
    extra <- spec$extra
    if(!is.null(extra)){
      extra$data <- list(y = .sd_source_data()$y, z = .sd_source_data()$y)
    }
    condition <- tryCatch(
      if(is.null(extra)) .sd_source_fit(spec$priors, spec$random, formula, syntax = if(is.null(spec$syntax)) "" else spec$syntax)
      else do.call(JAGS_fit, c(list(
        model_syntax = paste0("model{\n  for(i in 1:N_mu){\n    y[i] ~ dnorm(mu[i], 1)\n  }\n", spec$syntax, "}"),
        prior_list = spec$priors, formula_random_prior_list = list(mu = spec$random),
        chains = 1, adapt = 100, burnin = 100, sample = 100, seed = 1, silent = TRUE), extra)),
      error = identity)
    expect_s3_class(condition, "BayesTools_random_sd_source_support")
    expect_s3_class(condition, "BayesTools_random_effects_error")
    expect_identical(condition$source, source, info = case)
    text <- if(is.null(spec$text)) condition$prior else spec$text
    expect_identical(condition$prior, text, info = case)
    expect_identical(conditionMessage(condition), message_for(source, text, isTRUE(spec$unknown)), info = case)
  }
  # the multi-line text of a mixture is written on one line
  mixture <- tryCatch(.sd_source_fit(cases$mixture$priors, .sd_source_block()), error = identity)
  expect_false(grepl("\n", mixture$prior, fixed = TRUE))
  expect_match(mixture$prior, "Normal(0, 1)", fixed = TRUE)
})

test_that("nonnegative external SD sources compile as before", {

  skip_if_not_installed("rjags")
  # the model text of BayesTools 0.5.0.9035 (48862e58)
  expected <- paste0(
    "model{\nfor(i in 1:N_mu){\n  mu[i] = mu_intercept + mu__xREx__g[i]\n}\nmu__xREx__g_xRE_STDx[1] = tau\n",
    " for(i in 1:6){\n   for(j in 1:1){\n     mu__xREx__g_xRE_Zx[i,j] ~ dnorm(0, 1)\n   }\n }\n\n",
    " for(i in 1:1){\n   for(g in 1:6){\n     mu__xREx__g_xRE_COEFx[g,i] = mu__xREx__g_xRE_Zx[g,i] * mu__xREx__g_xRE_STDx[i]\n",
    "   }\n }\n\n for(i in 1:24){\n   mu__xREx__g[i] = inprod(mu__xREx__g_xRE_COEFx[mu__xREx__g_xRE_MAPx[i], 1:1], ",
    "mu__xREx__g_xRE_DATAx[i,1:1])\n }\n\n\n  for(i in 1:N_mu){\n    y[i] ~ dnorm(mu[i], 1)\n  }\n}")
  nonnegative <- list(
    truncated = prior("normal", list(0, 1), list(0, Inf)),
    gamma = prior("gamma", list(2, 2)),
    mixture_with_zero = prior_mixture(list(prior("gamma", list(2, 2)), prior("point", list(location = 0)))),
    spike_and_slab = prior_spike_and_slab(prior("gamma", list(2, 2)), prior_inclusion = prior("beta", list(1, 1)))
  )
  for(case in names(nonnegative)){
    fit <- .sd_source_fit(list(tau = nonnegative[[case]]), .sd_source_block())
    expect_s3_class(fit, "BayesTools_fit")
    expect_identical(attr(fit, "model_syntax"), expected, info = case)
    expect_true(all(as.matrix(coda::as.mcmc.list(fit))[, "tau"] >= 0), info = case)
  }
  # the allocation of a truncated source fits
  fit <- .sd_source_fit(list(tau = nonnegative$truncated), .sd_source_allocation(), .sd_source_two_blocks)
  expect_s3_class(fit, "BayesTools_fit")
})

test_that("an external SD source without a declared prior keeps its positivity declaration", {

  skip_if_not_installed("rjags")
  # a node of the model text: not decided from a prior (its draws are checked
  # where its SDs are summarized)
  fit <- .sd_source_fit(list(log_tau = prior("normal", list(0, 1))), .sd_source_block(),
                        syntax = "  tau <- exp(log_tau)\n", extra = list(add_parameters = "tau"))
  expect_s3_class(fit, "BayesTools_fit")
  # the unit check reads only the declared priors
  design <- list(mu = list(random_effects = list(list(sd_binding = list(source = random_sd_source("tau"))))))
  expect_invisible(BayesTools:::.bt_check_random_sd_source_support(design, list(log_tau = prior("normal", list(0, 1)))))
  expect_error(BayesTools:::.bt_check_random_sd_source_support(design, list(tau = prior("normal", list(0, 1)))),
               class = "BayesTools_random_sd_source_support")
})
