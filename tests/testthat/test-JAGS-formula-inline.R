skip_if_not_test_profile("unit")
source(testthat::test_path("common-functions.R"))

.inline_data <- function(){

  x <- seq(1, 5, length.out = 30)
  data.frame(x = x, z = cos(x), f = factor(rep(1:3, 10)), g = factor(rep(1:6, 5)),
             w = rep(1:5, 6), y = log(x) + sin(9 * x))
}

.inline_normal <- function() prior("normal", list(0, 1))

.inline_vector <- function(K) prior("mnormal", list(mean = 0, sd = 1, K = K))

test_that("a gated polynomial keeps both fitted columns in mixed posteriors", {
  priors <- list(intercept = .inline_normal(), "poly(x, 2)" = .inline_vector(2),
                 choose = formula_inclusion("poly(x, 2)", prior("beta", list(1, 2))))
  compiled <- JAGS_formula(~ poly(x, 2), "mu", .inline_data(), priors)
  basis <- grep("BTxFORMx", names(compiled$prior_list), value = TRUE)
  draws <- .generate_prior_sample_matrix(compiled$prior_list, 200, seed = 43)
  fit <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(draws)), compiled$prior_list,
                                     formula_design = list(mu = compiled$formula_design))
  on <- draws[, paste0(basis, "_indicator")] == 1
  expect_true(any(on) && any(!on))
  for(condition in list(NULL, basis)){
    mixed <- as_mixed_posteriors(fit, basis, conditional = condition)[[basis]]
    expected <- draws[if(is.null(condition)) rep(TRUE, nrow(draws)) else on, paste0(basis, "[", 1:2, "]")]
    expect_identical(dim(mixed), dim(expected))
    expect_identical(colnames(mixed), colnames(expected))
    expect_identical(as.numeric(mixed), as.numeric(expected))
  }
})

test_that("inline numeric predictors use the declared transformed design and replay only selected terms", {

  d <- .inline_data()
  f <- ~ log(x) * z + I(x^2)
  priors <- list(intercept = .inline_normal(), "__default_continuous" = .inline_normal())
  compiled <- JAGS_formula(f, "mu", d, priors)
  X <- stats::model.matrix(f, d)
  expect_equal(compiled$formula_design$model_matrix, X, ignore_attr = TRUE)
  expect_identical(compiled$formula_design$source_data, d)
  expect_identical(compiled$formula_design$name_map$term[1:5], c("intercept", "log(x)", "z", "I(x^2)", "log(x):z"))
  expect_identical(names(compiled$prior_list), JAGS_parameter_names(c("intercept", "log(x)", "z", "I(x^2)", "log(x):z"), "mu"))

  samples <- .generate_prior_sample_matrix(compiled$prior_list, 20, seed = 12)
  carrier <- JAGS_formula_draws(samples, f, "mu", d, priors)
  expect_identical(colnames(JAGS_formula_design_matrix(carrier, "mu")), colnames(X))
  expect_equal(JAGS_evaluate_formula(carrier, parameter = "mu"), X %*% t(samples), ignore_attr = TRUE)
  new <- data.frame(x = c(1.2, 1.8))
  selected <- JAGS_evaluate_formula(carrier, ~ I(x^2), "mu", new)
  expected <- outer(rep(1, nrow(new)), samples[, "mu_intercept"]) +
    outer(new$x^2, samples[, JAGS_parameter_names("I(x^2)", "mu")])
  expect_equal(selected, expected, ignore_attr = TRUE)
  # A literal JAGS expression is still separate from a formula predictor.
  expression <- JAGS_formula(~ log(x) + expression(log(x[i])), "mu", d,
    list(intercept = .inline_normal(), "log(x)" = .inline_normal()))
  expect_match(expression$formula_syntax, "log(x[i])", fixed = TRUE)
})

test_that("a transformed predictor keeps the fitted coding of a factor interaction", {

  d <- .inline_data()
  f <- ~ log(x) * f
  priors <- list(intercept = .inline_normal(), "log(x)" = .inline_normal(),
                 "__default_factor" = prior_factor("normal", list(0, 1), contrast = "treatment"))
  compiled <- JAGS_formula(f, "mu", d, priors)
  X <- stats::model.matrix(f, d)
  expect_equal(compiled$formula_design$model_matrix, X, ignore_attr = TRUE)
  samples <- .generate_prior_sample_matrix(compiled$prior_list, 20, seed = 7)
  carrier <- JAGS_formula_draws(samples, f, "mu", d, priors)
  expect_equal(JAGS_evaluate_formula(carrier, parameter = "mu"), X %*% t(samples), ignore_attr = TRUE)
})

test_that("one polynomial vector preserves the fitted basis on new rows, reverse order and replay", {

  d <- .inline_data()
  priors <- list(intercept = .inline_normal(), "poly(x,3)" = .inline_vector(3), z = .inline_normal())
  f <- ~ poly(x, 3) + z
  compiled <- JAGS_formula(f, "mu", d, priors)
  expect_length(compiled$prior_list, 3L)
  expect_identical(compiled$formula_design$assign, c(0L, 1L, 1L, 1L, 2L))
  expect_false(is.prior.factor(compiled$prior_list[[2]]))
  expect_equal(compiled$formula_design$model_matrix, stats::model.matrix(f, d), ignore_attr = TRUE)
  samples <- .generate_prior_sample_matrix(compiled$prior_list, 30, seed = 43)
  carrier <- JAGS_formula_draws(samples, f, "mu", d, priors)
  saved <- unserialize(serialize(carrier, NULL))
  basis <- stats::poly(d$x, 3)
  for(x in list(6, c(2.2, 4.7, 2.2), rev(d$x))){
    B <- stats::predict(basis, x)
    expected <- cbind(1, B) %*% t(samples[, 1:4])
    selected <- JAGS_evaluate_formula(saved, ~ poly(x, 3), "mu", data.frame(x = x))
    expect_equal(selected, expected, tolerance = 1e-12, ignore_attr = TRUE)
    X <- JAGS_formula_design_matrix(saved, "mu", data.frame(x = x, z = 0))
    expect_equal(X, cbind(1, B, 0), tolerance = 1e-12, ignore_attr = TRUE)
    expect_identical(colnames(X), colnames(stats::model.matrix(f, d)))
  }
  replay <- JAGS_formula_draws(saved, f, "mu", d[30:1, ], priors)
  expect_identical(attr(replay, "formula_design")$mu$inline_predictors,
                   attr(saved, "formula_design")$mu$inline_predictors)
  bridge <- JAGS_marglik_parameters_formula(samples[1, ], list(mu = f), list(mu = compiled$data),
    list(mu = compiled$prior_list), list(), formula_design_list = list(mu = compiled$formula_design))
  expect_equal(bridge$mu, as.numeric(stats::model.matrix(f, d) %*% samples[1, ]), tolerance = 1e-12,
               ignore_attr = TRUE)
  expect_error(JAGS_formula_draws(saved, ~ poly(x, 2) + z, "mu", d, priors),
               class = "BayesTools_refit_required")
  attr(saved, "formula_design")$mu$inline_predictors[[1L]]$coefs <- NULL
  expect_error(JAGS_formula_design_matrix(saved, "mu", d), class = "BayesTools_refit_required")
  attr(saved, "formula_design")$mu$inline_predictors[[1L]]$coefs <- attr(stats::poly(d$z, 3), "coefs")
  expect_error(JAGS_formula_design_matrix(saved, "mu", d), class = "BayesTools_refit_required")
})

test_that("a polynomial has one R-squared share, gate and dilution block", {

  d <- .inline_data()
  f <- ~ poly(x, 2) + z
  budget <- prior_R2(terms = c("poly(x,2)", "z"),
    allocation = R2_dirichlet(c("poly(x, 2)" = 2, z = 1)),
    inclusion = list("poly(x,2)" = prior("spike", list(0.5)), z = prior("spike", list(0.4))),
    dilution = 1, model = R2_model(sigma = 1))
  priors <- list(intercept = .inline_normal(), R2 = budget)
  compiled <- JAGS_formula(f, "mu", d, priors)
  key <- JAGS_parameter_names("poly(x, 2)", "mu")
  term <- compiled$prior_list[[key]]
  expect_equal(term$d, 2)
  expect_length(term$units, 1L)
  expect_equal(term$n_units, 2)
  expect_equal(term$metric, diag(1 / nrow(d), 2), ignore_attr = TRUE, tolerance = 1e-12)
  expect_equal(length(compiled$prior_list$mu_R2$gates$gated), 2L)
  draws <- .generate_prior_sample_matrix(compiled$prior_list, 200, seed = 91)
  columns <- paste0(key, "[", 1:2, "]")
  open <- draws[, "mu_R2_open[1]"] == 1
  expect_true(any(open) && any(!open))
  expect_true(all(draws[!open, columns] == 0))
  signal <- rowSums((draws[open, columns] %*% term$metric) * draws[open, columns])
  total <- draws[open, "mu_R2_full"]
  expect_equal(signal, total / (1 - total) * draws[open, "mu_R2_allocation[1]"], tolerance = 1e-10)
})

test_that("polynomial scaling uses frequency moments of each basis column", {

  d <- .inline_data()
  f <- ~ poly(x, 2, raw = TRUE) + log(x)
  priors <- list(intercept = .inline_normal(), R2 = prior_R2(model = R2_model(weights = "w", sigma = 1)))
  compiled <- JAGS_formula(f, "mu", d, priors, formula_scale = TRUE)
  X <- stats::model.matrix(f, d)[, -1]
  expanded <- X[rep(seq_len(nrow(d)), d$w), ]
  standardized <- scale(X, center = colMeans(expanded), scale = apply(expanded, 2L, stats::sd))
  expect_equal(compiled$formula_design$model_matrix[, -1], standardized, tolerance = 1e-12, ignore_attr = TRUE)
  draws <- .generate_prior_sample_matrix(compiled$prior_list, 20, seed = 13)
  carrier <- JAGS_formula_draws(draws, f, "mu", d, priors, formula_scale = TRUE)
  expect_equal(JAGS_formula_design_matrix(carrier, "mu", scale = "original")[, -1], X, ignore_attr = TRUE)
  expect_equal(JAGS_formula_design_matrix(carrier, "mu")[, -1], standardized, tolerance = 1e-12, ignore_attr = TRUE)
})

test_that("a polynomial excluded from an R-squared budget keeps its candidate dimension", {

  d <- .inline_data()
  p <- list(intercept = .inline_normal(),
            R2 = prior_R2(terms = c("poly(x, 2)", "z"), model = R2_model(law = "normal", sigma = 1)))
  absent <- JAGS_formula(~ z, "mu", d, p)
  p[["poly(x, 2)"]] <- prior_none()
  excluded <- JAGS_formula(~ poly(x, 2) + z, "mu", d, p)
  expect_equal(sum(absent$prior_list$mu_R2$unit_alpha), 3)
  expect_equal(excluded$prior_list$mu_R2$unit_alpha, absent$prior_list$mu_R2$unit_alpha)
  draws <- .generate_prior_sample_matrix(excluded$prior_list, 20, seed = 41)
  carrier <- JAGS_formula_draws(draws, ~ poly(x, 2) + z, "mu", d, p)
  expect_equal(JAGS_evaluate_formula(carrier, parameter = "mu"),
               JAGS_evaluate_formula(carrier, ~ z, "mu"))
})

test_that("a standardized polynomial interaction reconstructs the original basis", {

  d <- .inline_data()
  f <- ~ poly(x, 2) * z
  priors <- list(intercept = .inline_normal(), "poly(x, 2)" = .inline_vector(2),
                 z = .inline_normal(), "poly(x, 2):z" = .inline_vector(2))
  compiled <- JAGS_formula(f, "mu", d, priors, formula_scale = TRUE)
  samples <- .generate_prior_sample_matrix(compiled$prior_list, 20, seed = 3)
  carrier <- JAGS_formula_draws(samples, f, "mu", d, priors, formula_scale = TRUE)
  fit <- test_fit_from_chains(coda::mcmc.list(coda::mcmc(samples)))
  for(name in c("prior_list", "formula_design", "formula_scale")) attr(fit, name) <- attr(carrier, name)
  fit <- .bt_attach_fit_contract(.bt_attach_draw_geometry(.bt_attach_parameter_map(fit)))
  ref <- scale(stats::poly(d$x, 2))
  z <- as.numeric(scale(d$z))
  expected <- cbind(1, ref, z, ref * z) %*% t(samples)
  expect_equal(JAGS_evaluate_formula(fit, parameter = "mu"), expected, tolerance = 1e-12, ignore_attr = TRUE)
  original <- JAGS_formula_design_matrix(fit, "mu", scale = "original")
  expect_equal(original, stats::model.matrix(f, d), tolerance = 1e-12, ignore_attr = TRUE)
  columns <- c("mu_intercept", paste0(JAGS_parameter_names("poly(x, 2)", "mu"), "[", 1:2, "]"),
               "mu_z", paste0(JAGS_parameter_names("poly(x, 2):z", "mu"), "[", 1:2, "]"))
  unscaled <- transform_scale_samples(fit)
  expect_equal(original %*% t(unscaled[, columns]), expected, tolerance = 1e-12, ignore_attr = TRUE)
  expect_no_error(.bt_JAGS_bridge_formula_context(fit, list(mu = f), list(mu = d), list(mu = priors), NULL, NULL))
  catalog <- parameter_catalog(fit, transform_scaled = FALSE)
  sel <- parameter_catalog_resolve(catalog, "poly(x, 2)[2]")
  expect_identical(sel$quantities$fitted_scale, "fitted_standardized")
  expect_equal(as.numeric(as.matrix(parameter_draws(fit, sel))),
               as.numeric(as.matrix(coda::as.mcmc.list(fit))[, columns[3]]), tolerance = 1e-12)
})

test_that("scalar random slopes use the same transformations as fixed terms", {

  d <- .inline_data()
  f <- ~ log(x) + diag(1 + log(x) + I(x^2) | g)
  priors <- list(intercept = .inline_normal(), "log(x)" = .inline_normal())
  random <- prior_random(sd = prior("point", list(1)))
  compiled <- JAGS_formula(f, "mu", d, priors, prior_random = random)
  block <- compiled$formula_design$random_effects[[1L]]
  expect_equal(block$model_matrix, cbind(1, log(d$x), d$x^2), ignore_attr = TRUE)
  samples <- matrix(0, 1, 1, dimnames = list(NULL, "mu_intercept"))
  new <- d[c(5, 11, 12), ]
  covariance <- random_effects_marginal_vcov(compiled$formula_design, data = new,
    posterior_samples = samples, prior_list = compiled$prior_list)
  expected <- tcrossprod(cbind(1, log(new$x), new$x^2)) * outer(new$g, new$g, "==")
  expect_equal(as.numeric(covariance$samples[1L, , ]), as.numeric(expected))
  z <- as.vector(.bt_random_effect_latent_names(block, block$n_groups, block$n_columns))
  draws <- cbind(mu_intercept = c(1, 2), matrix(1, 2, length(z), dimnames = list(NULL, z)))
  carrier <- JAGS_formula_draws(draws, f, "mu", d, priors, prior_random = random)
  prediction <- JAGS_predict_formula(carrier, "mu", formula = ~ diag(1 + log(x) + I(x^2) | g),
                                     data = new, formula_target = "marginal")
  expect_equal(as.numeric(prediction$vcov$samples[1L, , ]), as.numeric(expected))
  effects <- JAGS_formula_group_effects(carrier, "mu", "g")
  expect_identical(dimnames(effects)[[2L]], colnames(JAGS_formula_design_matrix(carrier, "mu", block = "g")))
})

test_that("a named regularization group matches inline predictors", {

  d <- .inline_data()
  compiled <- JAGS_formula(~ log(x) + z, "mu", d,
    list(intercept = .inline_normal(), z = .inline_normal(), group = prior_regularized("ridge", 2, terms = "log(x)")))
  expect_equal(compiled$prior_list[[JAGS_parameter_names("log(x)", "mu")]]$parameters$sd, 2)
})

test_that("only a one-column polynomial accepts a scalar coefficient prior", {

  d <- .inline_data()
  priors <- list(intercept = .inline_normal(), "__default_continuous" = .inline_normal())
  one <- JAGS_formula(~ poly(x, 1), "mu", d, priors)
  expect_equal(one$formula_design$model_matrix, stats::model.matrix(~ poly(x, 1), d), ignore_attr = TRUE)
  expect_true(is.prior.simple(one$prior_list[[JAGS_parameter_names("poly(x, 1)", "mu")]]))
  expect_error(JAGS_formula(~ poly(x, 2), "mu", d, priors), class = "BayesTools_formula_transform_unavailable")
  for(degree in 1:2){
    formula <- stats::as.formula(paste0("~ diag(1 + poly(x, ", degree, ") | g)"))
    expect_error(JAGS_formula(formula, "mu", d, priors,
      prior_random = prior_random(sd = prior("point", list(1)))), class = "BayesTools_formula_transform_unavailable")
  }
})

test_that("inline grammar and dimensions are checked without evaluating arbitrary code", {

  d <- .inline_data()
  priors <- list(intercept = .inline_normal(), "__default_continuous" = .inline_normal())
  for(f in list(~ log(x, 10), ~ I(x^3), ~ poly(x, n), ~ poly(x, 2, raw = flag),
                ~ poly(x, 2.5), ~ I(log(x)^2), ~ log(f), ~ log(z), ~ log(abs(x)))){
    expect_error(JAGS_formula(f, "mu", d, priors), class = "BayesTools_formula_transform_unavailable")
  }
  expect_error(JAGS_formula(~ poly(x, 2), "mu", d,
    list(intercept = .inline_normal(), "poly(x, 2)" = .inline_vector(3))),
    class = "BayesTools_formula_transform_unavailable")
  expect_error(JAGS_formula(~ poly(x, 2):f, "mu", d, priors), class = "BayesTools_formula_transform_unavailable")
  expect_error(JAGS_formula(~ cs(log(x) | g), "mu", d, priors,
    prior_random = prior_random(sd = prior("point", list(1)))), class = "BayesTools_formula_transform_unavailable")
  collision <- d
  collision[[JAGS_parameter_names("log(x)")]] <- 1
  expect_error(JAGS_formula(~ log(x), "mu", collision, priors), class = "BayesTools_formula_transform_unavailable")
  log <- function(...) stop("Masked log evaluated!")
  expect_no_error(JAGS_formula(~ log(x), "mu", d, priors))
})
