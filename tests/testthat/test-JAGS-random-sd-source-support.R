skip_if_not_test_profile("unit")

# An external random-effect SD source (random_sd_source(), of a block or the
# 'sd_source' of a variance allocation) whose node a declared prior owns (its
# parameter, an element, or a node it generates) is refused by JAGS_fit()
# before sampling when the support of the component the node has admits
# negative values or cannot be established; a nonnegative source is accepted,
# and a node without a declared prior keeps random_sd_source(positive = ). The
# fits of accepted sources are in test-certification-fit-assertions.R.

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
  message_for <- function(source, prior_text, unknown = FALSE, owner = source){
    paste0("The random-effect SD source '", source, "'",
           if(owner != source) paste0(", a node of the prior of '", owner, "',"), " has the prior ", prior_text, ", ",
           if(unknown){
             paste0("whose support cannot be established as nonnegative. Give '", owner,
                    "' a prior whose every component has a numeric support in [0, Inf).")
           }else{
             paste0("which admits negative values, so the random effects would be fitted with negative SDs. Give '",
                    owner, "' a prior whose every component has support in [0, Inf), such as the same prior ",
                    "truncated at zero ('truncation = list(0, Inf)').")
           })
  }
  ordered_levels <- function(total) prior_factor_levels(prior_ordered(total, rep(1 / 24, 24)), paste0("l", 1:25))
  eta_data <- .sd_source_data()
  eta_data$f <- ordered(eta_data$d)
  two_formulas <- function(eta_prior, term = "intercept", formula = ~ 1){
    list(formula_list = list(mu = ~ 1 + (1 | g), eta = formula),
         formula_data_list = list(mu = .sd_source_data(), eta = eta_data),
         formula_prior_list = list(mu = list(intercept = normal),
                                   eta = stats::setNames(list(normal, eta_prior)[seq_len(1L + (term != "intercept"))],
                                                         unique(c("intercept", term)))))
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
                         extra = two_formulas(normal),
                         syntax = "  for(i in 1:N_eta){ z[i] ~ dnorm(eta[i], 1) }\n", text = "Normal(0, 1)"),
    # a node that a declared prior generates has the law of its component:
    # the slab of a spike and slab, a mixture component, the total of an
    # ordered prior of another formula
    slab = list(priors = list(tau = prior_spike_and_slab(normal, prior_inclusion = prior("beta", list(1, 1)))),
                random = .sd_source_block("tau_variable"), source = "tau_variable", owner = "tau",
                text = "Normal(0, 1)"),
    component = list(priors = list(tau = prior_mixture(list(prior("gamma", list(2, 2)), normal))),
                     random = .sd_source_block("tau_component_2"), source = "tau_component_2", owner = "tau",
                     text = "Normal(0, 1)"),
    ordered_total = list(priors = list(), random = .sd_source_block("eta_f_ordered_total"),
                         source = "eta_f_ordered_total", owner = "eta_f",
                         extra = two_formulas(prior_ordered(normal, c(0.5, 0.5)), "f", ~ f),
                         syntax = "  for(i in 1:N_eta){ z[i] ~ dnorm(eta[i], 1) }\n", text = "Normal(0, 1)"),
    # a row source with an ordered prior: its coordinates are its total times
    # positive shares
    ordered_row = list(priors = list(tau = ordered_levels(normal)),
                       random = prior_random(g = random_block(sd_source = random_sd_source("tau", shape = "row")))),
    ordered_row_expression = list(priors = list(tau = ordered_levels(prior("point", list(location = expression(a)))),
                                                a = prior("gamma", list(2, 2))),
                                  random = prior_random(g = random_block(sd_source = random_sd_source("tau", shape = "row"))),
                                  unknown = TRUE)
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
    owner <- if(is.null(spec$owner)) source else spec$owner
    expect_identical(condition$owner, owner, info = case)
    expect_identical(conditionMessage(condition), message_for(source, text, isTRUE(spec$unknown), owner), info = case)
  }
  # the multi-line text of a mixture is written on one line
  mixture <- tryCatch(.sd_source_fit(cases$mixture$priors, .sd_source_block()), error = identity)
  expect_false(grepl("\n", mixture$prior, fixed = TRUE))
  expect_match(mixture$prior, "Normal(0, 1)", fixed = TRUE)
})

test_that("nonnegative external SD sources and nodes without a declared prior are accepted", {

  gamma <- prior("gamma", list(2, 2))
  check <- function(name, priors, shape = "scalar"){
    design <- list(mu = list(random_effects = list(list(sd_binding = list(source = random_sd_source(name, shape = shape))))))
    BayesTools:::.bt_check_random_sd_source_support(design, priors)
  }
  # declared priors whose every component the node reaches is nonnegative
  # (the model text of their fits is that of 0.5.0.9035: see
  # test-certification-fit-assertions.R)
  nonnegative <- list(
    truncated = prior("normal", list(0, 1), list(0, Inf)),
    gamma = gamma,
    mixture_with_zero = prior_mixture(list(gamma, prior("point", list(location = 0)))),
    spike_and_slab = prior_spike_and_slab(gamma, prior_inclusion = prior("beta", list(1, 1)))
  )
  for(case in names(nonnegative)){
    expect_invisible(check("tau", list(tau = nonnegative[[case]])), label = case)
  }
  # the nonnegative counterparts of the generated nodes: a Gamma slab, a
  # Gamma component, the Gamma total of an ordered prior of a formula, and
  # the indicators and inclusion prior of a spike and slab
  slab <- list(tau = prior_spike_and_slab(gamma, prior_inclusion = prior("beta", list(1, 1))))
  for(node in c("tau_variable", "tau_indicator", "tau_inclusion")){
    expect_invisible(check(node, slab), label = node)
  }
  mixture <- list(tau = prior_mixture(list(prior("normal", list(0, 1), list(0, Inf)), gamma)))
  for(node in c("tau_component_1", "tau_component_2", "tau_indicator")){
    expect_invisible(check(node, mixture), label = node)
  }
  data <- .sd_source_data()
  data$f <- ordered(data$d)
  eta <- BayesTools:::.bt_JAGS_formula_compile(~ f, "eta", data, list(intercept = prior("normal", list(0, 1)),
                                                                      f = prior_ordered(gamma, c(0.5, 0.5))))
  expect_invisible(check("eta_f_ordered_total", eta$prior_list))
  # a row source with an ordered prior whose total is Gamma: every
  # coordinate is the total times positive shares, fixed or Dirichlet
  for(allocation in list(rep(1 / 24, 24), prior("dirichlet", list(alpha = rep(1, 24))))){
    ordered <- prior_factor_levels(prior_ordered(gamma, allocation), paste0("l", 1:25))
    expect_invisible(check("tau", list(tau = ordered), "row"))
  }
  # the scales that a regularized prior generates have their declared laws:
  # the global scale of the group (owned by one term), the half-Cauchy local
  # scales; its coefficients admit negative values
  positive <- prior("normal", list(0, 1), list(0, Inf))
  for(family in c("ridge", "horseshoe")){
    mu <- BayesTools:::.bt_JAGS_formula_compile(~ z + w, "mu", data.frame(z = 1:6, w = c(2, 1, 4, 3, 6, 5)),
                                                list(intercept = prior("normal", list(0, 1)),
                                                     x_g = prior_regularized(family, positive, terms = c("z", "w"))))
    expect_invisible(check("mu_x_g_global", mu$prior_list), label = family)
    if(family == "horseshoe"){
      expect_invisible(check("mu_z_local_1", mu$prior_list))
    }
    expect_error(check("mu_z", mu$prior_list), class = "BayesTools_random_sd_source_support", label = family)
  }
  # the Gamma variables of a Dirichlet prior and the Dirichlet allocations of
  # an ordered prior are positive
  expect_invisible(check("prior_par_eta_p", list(p = prior("dirichlet", list(alpha = c(1, 2, 3))))))
  ordered <- BayesTools:::.complete_factor_metadata_prior_list(list(
    tau = prior_factor_levels(prior_ordered(gamma, prior("dirichlet", list(alpha = rep(1, 3)))), letters[1:4])))
  allocation <- attr(ordered$tau, "ordered_metadata")$allocations[[1L]]$node
  expect_invisible(check(allocation, ordered))
  expect_invisible(check(paste0("prior_par_eta_", allocation), ordered))
  # a node without a declared prior is not decided here (a node of the model
  # text; a prior_none() entry writes no node of its name)
  expect_invisible(check("tau", list(log_tau = prior("normal", list(0, 1)))))
  expect_invisible(check("tau", list(tau = prior_none())))
  expect_error(check("tau", list(tau = prior("normal", list(0, 1)))), class = "BayesTools_random_sd_source_support")
})
