skip_if_not_test_profile("unit")

.g_data <- local({
  d <- data.frame(scale(attitude))
  d$x <- d$complaints
  d$z <- d$learning
  d$f <- factor(rep(1:3, 10))
  d
})

.g_priors <- function(group){
  list(intercept = prior("normal", list(0, 5)), JZS = group)
}

.g_compile <- function(group, data = .g_data, scale = FALSE, formula = ~ x + z){
  JAGS_formula(formula, "mu", data, .g_priors(group), formula_scale = scale)
}

.g_fit <- function(group, scale = FALSE){
  JAGS_fit(
    model_syntax = "model{ for(i in 1:N){ y[i] ~ dnorm(mu[i], 1/pow(sigma,2)) } }",
    data = list(y = .g_data$rating, N = nrow(.g_data)),
    prior_list = list(sigma = prior("invgamma", list(2, 1))),
    formula_list = list(mu = ~ x + z), formula_data_list = list(mu = .g_data),
    formula_prior_list = list(mu = .g_priors(group)), formula_scale_list = list(mu = scale),
    chains = 1, adapt = 300, burnin = 500, sample = 1000, seed = 43, parallel = FALSE)
}

test_that("a shared g group binds one centred Gram matrix in formula order", {

  decl <- prior_g()
  expect_output(print(decl), "Shared g")
  fit <- .g_compile(decl)
  X <- as.matrix(.g_data[c("x", "z")])
  G <- unname(crossprod(scale(X, scale = FALSE)) / nrow(X))
  owner <- attr(fit$prior_list$mu_JZS, "g_owner")
  expect_equal(owner$gram, G)
  expect_equal(crossprod(owner$chol), G)
  expect_identical(attr(fit$prior_list$mu_x, "multiply_by"), "sigma")
  expect_identical(attr(fit$prior_list$mu_z, "g_term"), owner)
  expect_equal(fit$data[[owner$gram_name]], G)
  syntax <- .JAGS_add_priors.fun(fit$prior_list)
  expect_match(syntax, "dmnorm", fixed = TRUE)
  expect_match(syntax, "dgamma", fixed = TRUE)
  sources <- JAGS_sampler_sources(fit$prior_list, c("mu_x", "mu_JZS"))
  expect_true(all(sources$status == "declined"))
  expect_equal(length(gregexpr("dmnorm", syntax, fixed = TRUE)[[1L]]), 1L)

  single <- .g_compile(prior_g(sigma = 2), formula = ~ x)
  expect_match(.JAGS_add_priors.fun(single$prior_list), "dnorm(0, (1 * prior_par_G_mu_JZS", fixed = TRUE)
  expect_identical(attr(single$prior_list$mu_x, "multiply_by"), 2)
  mixed <- JAGS_formula(~ x * z + f, "mu", .g_data, list(
    intercept = prior("normal", list(0, 2)), f = prior_factor("mcauchy", list(0, .5), contrast = "orthonormal"),
    slopes = prior_g(terms = c("x", "z")), product = prior_g(terms = "z:x", sigma = 1)))
  expect_identical(attr(mixed$prior_list$mu_product, "g_owner")$terms, "mu_x__xXx__z")
  expect_equal(attr(mixed$prior_list$mu_slopes, "g_owner")$gram, G)
})

test_that("invalid shared g declarations and singular designs stop before JAGS", {

  bad <- "BayesTools_g_invalid"
  for(g in list(prior("point", list(0)), prior("normal", list(0, 1)), prior_none(), prior("bernoulli", list(.8)))){
    expect_error(prior_g(g = g), class = bad)
  }
  expect_error(prior_hyper_g(2), class = bad)
  expect_error(prior_g(terms = c("x:z", "z:x")), class = bad)
  expect_error(prior_g(sigma = 0), class = bad)
  expect_error(prior_g(inclusion = prior("point", list(1))), class = bad)
  expect_error(prior_g(weights = "w"), class = "BayesTools_g_unavailable")
  expect_error(JAGS_add_priors("model{ y ~ dnorm(0, 1) }",
    c(.g_compile(prior_g())$prior_list, list(sigma = prior("normal", list(0, 1))))), class = bad)
  expect_error(.g_compile(prior_g(), formula = ~ x + f), class = bad)
  expect_error(.g_compile(prior_g(), transform(.g_data, x = 0.1)), class = bad)
  expect_error(.g_compile(prior_g(), transform(.g_data, x = 0.1), scale = TRUE), class = bad)
  expect_error(.g_compile(prior_g(), transform(.g_data, x = 2 * z)), class = bad)
  expect_error(JAGS_formula(~ x + z, "mu", .g_data, c(.g_priors(prior_g()),
    list(select = formula_inclusion("x", prior("point", list(.5)))))),
    class = "BayesTools_formula_inclusion_invalid")
  expect_error(JAGS_formula(~ x + z, "mu", .g_data,
    c(.g_priors(prior_g(inclusion = prior("beta", list(1, 2)))), list(select = formula_inclusion(dilution = 1)))),
    class = "BayesTools_g_unavailable")
  expect_error(.g_compile(prior_g(), .g_data[1:2, ]), class = bad)
  expect_error(.g_compile(prior_g(terms = "other")), class = bad)
  expect_error(JAGS_formula(~ x + (1 | f), "mu", .g_data, .g_priors(prior_g()), prior_random = prior_random()),
               class = "BayesTools_g_unavailable")
  expect_error(JAGS_formula(~ x + z, "mu", .g_data, c(.g_priors(prior_g(terms = "x")),
    list(other = prior_R2(terms = "z", model = R2_model(weights = "rating"))))),
    class = "BayesTools_g_unavailable")
})

test_that("shared g bridge rows use the joint law and count the mixing prior once", {

  G <- crossprod(as.matrix(.g_data[c("x", "z")])) / nrow(.g_data)
  un <- matrix(c(.4, -.1, 0, .7, .2, -.3), ncol = 2)
  for(g in list(prior("point", list(.35)), prior("invgamma", list(.5, .0625)),
                prior("gamma", list(2, 2)), prior_hyper_g(3))){
    priors <- .g_compile(prior_g(g = g))$prior_list
    fixed <- is.prior.point(g)
    v <- if(fixed) rep(.35, 3) else c(.15, .4, 1.9)
    samples <- cbind(mu_intercept = .1, mu_x = un[, 1], mu_z = un[, 2])
    if(!fixed) samples <- cbind(samples, mu_JZS = v)
    target <- vapply(1:3, function(i){
      mvtnorm::dmvnorm(un[i, ], sigma = v[i] * solve(G), log = TRUE)
    }, numeric(1)) + stats::dnorm(.1, 0, 5, log = TRUE)
    if(!fixed){
      target <- target + if(inherits(g, "BayesTools_hyper_g")){
        log(15) - 1.5 * log1p(30 * v)
      }else lpdf(g, v)
    }
    expect_equal(unname(JAGS_marglik_priors_rows(samples, priors)), target, tolerance = 1e-12)
    expect_equal(unname(apply(samples, 1, JAGS_marglik_priors, prior_list = priors)), target, tolerance = 1e-12)
    expect_setequal(as.character(.JAGS_bridgesampling_posterior_info(priors)), colnames(samples))
    expect_error(JAGS_marglik_priors_rows(samples[, -2], priors), class = "BayesTools_missing_monitored_columns")
    expect_error(JAGS_marglik_priors_rows(samples, priors["mu_x"]), class = "BayesTools_refit_required")
  }
})

test_that("coefficient projections retain covariance, scaling and the declared g law", {

  X <- as.matrix(.g_data[c("x", "z")])
  V <- solve(crossprod(X) / nrow(X))
  a <- c(mu_x = 1, mu_z = -2)
  projection <- sqrt(drop(crossprod(a, V %*% a)))
  xs <- c(-1, 0, 0.1, 2)
  for(g in list(prior("point", list(.35)), prior("invgamma", list(.5, .0625)))){
    compiled <- .g_compile(prior_g(g = g, sigma = 1))
    priors <- .marginal_posterior_strip_multiply_by(compiled$prior_list)
    law <- if(is.prior.point(g)) prior("normal", list(0, projection * sqrt(.35))) else
      prior("cauchy", list(0, projection * sqrt(2)/4))
    dist <- .prior_linear_combination_density(priors, a)
    for(x in xs){
      ord <- prior_density_ordinate(dist, x)
      expect_true(ord$exact)
      expect_equal(ord$log_density, lpdf(law, x), tolerance = 1e-10)
    }
    d <- transform(.g_data, x = 3 + x * 100)
    raw <- .g_compile(prior_g(g = g), d)
    standardized <- .g_compile(prior_g(g = g), d, TRUE)
    expect_equal(pdf(raw$prior_list$mu_x, xs/100), 100 * pdf(priors$mu_x, xs), tolerance = 1e-10)
    expect_equal(pdf(standardized$prior_list$mu_x, xs), pdf(priors$mu_x, xs), tolerance = 1e-10)
  }
  hyper <- .g_compile(prior_g(g = prior_hyper_g(4)))
  expect_equal(cdf(hyper$prior_list$mu_JZS, 1/30), .5)
  expect_equal(quant(hyper$prior_list$mu_JZS, .5), 1/30)
  expect_equal(pdf(hyper$prior_list$mu_JZS, 1/30), 7.5)
  expect_equal(cdf(hyper$prior_list$mu_x, 0), .5)
  expect_equal(pdf(hyper$prior_list$mu_x, 0), sqrt(30 / (2 * pi * V[1,1])) * beta(.5, 1.5), tolerance = 1e-8)
  generic <- .g_compile(prior_g(g = prior("gamma", list(2, 2))))$prior_list$mu_x
  expect_equal(pdf(generic, 0), sqrt(2 / (2 * pi * V[1,1])) * gamma(1.5), tolerance = 1e-7)
  expect_equal(cdf(generic, quant(generic, .8)), .8, tolerance = 1e-7)
  expect_equal(var(generic), V[1,1])
  singular <- .g_compile(prior_g(g = prior("gamma", list(.5, 1))))$prior_list$mu_x
  expect_identical(pdf(singular, 0), Inf)
})

test_that("bound scale mixtures have automatic plotting ranges", {

  for(g in list(prior_hyper_g(3), prior("gamma", list(2, 1)))){
    p <- .g_compile(prior_g(g = g))$prior_list
    for(obj in p[c("mu_x", "mu_JZS")]){
      limits <- range(obj)
      expect_true(all(is.finite(limits)) && diff(limits) > 0)
      curve <- stats::density(obj, n_points = 32)
      expect_true(all(is.finite(curve$y)) && any(curve$y > 0))
      expect_true(inherits(plot(obj, plot_type = "ggplot", n_points = 32), "ggplot"))
    }
  }
})

test_that("renaming coefficients keeps both scalar margins and their joint law", {

  priors <- .g_compile(prior_g())$prior_list
  set.seed(12)
  posterior <- stats::rnorm(300)
  original <- hypothesis_BF(posterior, prior = priors$mu_x, hypothesis = "mu_x = 0", seed = 12)
  renamed <- hypothesis_BF(posterior, prior = priors$mu_x, hypothesis = "b = 0", seed = 12)
  expect_equal(renamed$BF, original$BF)
  expect_true(is.finite(renamed$BF[[1L]]))
  aliases <- .marginal_posterior_strip_multiply_by(list(b = priors$mu_x, c = priors$mu_z))
  law <- .prior_linear_combination_density(aliases, c(b = 1, c = -1))
  inverse <- solve(attr(priors$mu_JZS, "g_owner")$gram)
  scale <- sqrt(2)/4 * sqrt(sum(diag(inverse)) - 2 * inverse[1, 2])
  expect_equal(prior_density_ordinate(law, 0)$log_density, stats::dcauchy(0, scale = scale, log = TRUE))
  expect_error(.prior_linear_combination_density(list(b = priors$mu_x, c = priors$mu_x), c(b = 1, c = -1)),
               class = "BayesTools_g_unavailable")
  original <- priors[c("mu_x", "mu_z", "mu_JZS")]
  renamed <- stats::setNames(original, c("b", "c", "scale"))
  x <- .generate_prior_sample_matrix(original, 100L, seed = 12)
  y <- .generate_prior_sample_matrix(renamed, 100L, seed = 12)
  expect_identical(colnames(y), names(renamed))
  expect_identical(unname(x), unname(y))
})

test_that("the automatic hyper-g curve resolves the density near zero", {

  p <- .g_compile(prior_g(g = prior_hyper_g(3)))$prior_list$mu_JZS
  curve <- stats::density(p, truncate_end = FALSE)
  plotted <- .plot_data_prior.single(p, NULL, NULL, NULL, 1000, 10000, FALSE, NULL, NULL, FALSE, FALSE)
  for(d in list(curve, plotted)){
    height <- (head(d$y, -1) + tail(d$y, -1)) / 2
    mass <- sum(diff(d$x) * height)
    expect_lt(abs(mass - diff(cdf(p, range(d$x)))), 1e-4)
  }
  expect_length(curve$x, 1000L)
  expect_equal(range(curve$x), range(p))
  explicit <- seq(0, 3, length.out = 73)
  expect_identical(stats::density(p, x_range = c(0, 3), n_points = 73, truncate_end = FALSE)$x, explicit)
  expect_identical(stats::density(p, x_seq = explicit^2, truncate_end = FALSE)$x, explicit^2)
})

test_that("gated priors draw the precision submatrix and share the Beta inclusion rate", {

  p <- .g_compile(prior_g(g = prior("point", list(1)), inclusion = prior("beta", list(1, 1))))$prior_list
  G <- attr(p$mu_JZS, "g_owner")$gram
  s <- .generate_prior_sample_matrix(p, 30000L, seed = 51)
  x <- s[, "mu_x_indicator"] == 1
  z <- s[, "mu_z_indicator"] == 1
  expect_identical(s[, "mu_x_inclusion"], s[, "mu_z_inclusion"])
  expect_true(all(s[!x, "mu_x"] == 0))
  expect_lt(abs(mean(x & z) - 1/3), .015)
  # Variance errors are less than five standard errors for these counts.
  expect_lt(abs(stats::var(s[x & !z, "mu_x"]) * G[1,1] - 1), .11)
  expect_lt(max(abs(stats::cov(s[x & z, c("mu_x", "mu_z")]) / solve(G) - 1)), .1)
  for(rule in c("AND", "OR")){
    event <- .condition_event(p, c("mu_x", "mu_z"), rule)
    choices <- .condition_event_model_options(p, event)
    expect_equal(choices$event_probability, if(rule == "AND") 1/3 else 2/3)
  }
  event <- .condition_event_model_options(p, .condition_event(p, "mu_x"))
  cond <- .generate_prior_sample_matrix(event$prior_lists[[1L]], 5000L, seed = 84)
  expect_lt(abs(mean(cond[, "mu_z_indicator"]) - 2/3), .04)
  expect_error(.prior_linear_combination_density(p, c(mu_x = 1)), class = "BayesTools_g_unavailable")
  expect_error(lpdf(p$mu_x, 0), class = "BayesTools_g_unavailable")
  expect_error(mpdf(p$mu_x, 0), class = "BayesTools_g_unavailable")
  expect_error(cdf(p$mu_x, 0), class = "BayesTools_g_unavailable")
  expect_error(JAGS_marglik_priors_rows(s, p), class = "BayesTools_g_unavailable")
})

test_that("shared g fits expose coefficients, g and gates with their own units", {

  skip_if_not_installed("rjags")
  for(inclusion in list(NULL, prior("point", list(.5)), prior("beta", list(2, 3)),
                        list(x = prior("beta", list(2, 3))))){
    fit <- .g_fit(prior_g(inclusion = inclusion), scale = TRUE)
    expect_s3_class(fit, "BayesTools_fit")
    catalog <- parameter_catalog(fit, transform_scaled = FALSE, apply_modifiers = FALSE)
    applied <- parameter_catalog(fit, transform_scaled = FALSE, apply_modifiers = TRUE)
    post <- as.matrix(coda::as.mcmc.list(fit))
    draw <- function(cat, name) as.numeric(as.matrix(parameter_draws(fit, parameter_catalog_resolve(cat, name))))
    expect_equal(draw(catalog, "(mu) JZS{g}"), unname(post[, "mu_JZS"]))
    expect_equal(draw(applied, "mu_x"), unname(post[, "mu_x"] * post[, "sigma"]))
    if(!is.null(inclusion)){
      expect_equal(draw(catalog, "(mu) x (inclusion)"), unname(post[, "mu_x_indicator"]))
      expect_true(all(post[, "mu_x"] == post[, "mu_x_indicator"] * post[, "mu_x_variable"]))
      expect_equal(nrow(JAGS_inference_table(fit)), if(is.prior(inclusion)) 2L else 1L)
      expect_error(JAGS_bridgesampling(fit, function(parameters, data) 0), class = "BayesTools_g_unavailable")
      expect_error(parameter_prior_density(fit, parameter_catalog_resolve(catalog, "mu_x")),
                   class = "BayesTools_g_unavailable")
    }else{
      selected <- parameter_catalog_resolve(catalog, "mu_x")
      dist <- parameter_prior_density(fit, selected)
      expect_equal(prior_density_ordinate(dist, 0)$log_density, lpdf(attr(fit, "prior_list")$mu_x, 0))
      expect_true(is.finite(hypothesis_BF(fit, "mu_z = 0", seed = 41, apply_modifiers = FALSE)$BF[[1L]]))
      plan <- .hypothesis_model_plan(hypothesis_provider(fit), "mu_z = 0", conditional = FALSE)
      expect_match(plan$method_refusals$ordinate$reason, "shared g prior")
      parsed <- hypothesis_parse("mu_z = 0", catalog = fit, transform_scaled = FALSE)
      expect_setequal(attr(parsed, "prior_parameters")[[1L]], c("mu_JZS", "mu_x", "mu_z"))
      edited <- fit
      attr(edited, "prior_list")$mu_JZS$parameters$shape <- 2
      expect_error(JAGS_extend(edited), class = "BayesTools_refit_required")
    }
  }
})

test_that("a rebuild cannot silently change the shared g assignment or Gram matrix", {

  priors <- .g_priors(prior_g())
  compiled <- .g_compile(prior_g())
  raw <- cbind(.generate_prior_sample_matrix(compiled$prior_list, 50L, seed = 12), sigma = 1)
  first <- JAGS_formula_draws(raw, ~ x + z, "mu", .g_data, priors)
  expect_no_error(JAGS_formula_draws(first, ~ x + z, "mu", .g_data[30:1, ], priors))
  expect_error(JAGS_formula_draws(first, ~ x + z, "mu", transform(.g_data, x = x + z), priors),
               class = "BayesTools_refit_required")
  expect_error(JAGS_formula_draws(first, ~ x + z, "mu", .g_data, .g_priors(prior_g(g = prior("point", list(1))))),
               class = "BayesTools_refit_required")
})
