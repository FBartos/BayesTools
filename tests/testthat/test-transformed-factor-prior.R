skip_if_not_test_profile("unit")

test_that("one-coordinate level priors use the fitted tensor contrast and its mixture", {
  dat <- expand.grid(x = 1:3, f = factor(c("A", "B")), g = factor(c("P", "Q")))
  orth <- prior_factor("mnormal", list(0, 1), contrast = "orthonormal")
  slab <- prior_factor("mnormal", list(0, .4), contrast = "orthonormal", prior_weights = 3)
  spike <- prior_factor("mpoint", list(0), contrast = "orthonormal", prior_weights = 1)
  mixed <- prior_mixture(list(spike, slab), is_null = c(TRUE, FALSE))
  built <- JAGS_formula(~ x*f*g, "mu", dat, list(
    intercept = prior("normal", list(0, 1)), x = prior("normal", list(0, 1)),
    f = orth, g = orth, `f:g` = orth, `x:f` = orth, `x:g` = orth, `x:f:g` = mixed
  ), formula_scale = TRUE)
  priors <- built$prior_list
  scale <- list(mu = built$formula_scale)
  target <- JAGS_parameter_names("x:f:g", "mu")
  get_law <- function(project) transformed_prior_density(
    priors, names(priors), scale, target, factor_levels = project)
  raw <- get_law(FALSE)
  levels <- get_law(TRUE)
  expect_named(levels, c("f=A, g=P", "f=B, g=P", "f=A, g=Q", "f=B, g=Q"))
  raw_sd <- .4 / stats::sd(dat$x)
  expect_equal(exp(prior_density_ordinate(raw, .1)$log_density), .75 * dnorm(.1, sd = raw_sd))
  for(law in levels){
    # The tensor product of two orthonormal binary factors loads each level
    # by +/- 1/2. The point component has mass 1/4 for every projected cell.
    expect_equal(prior_density_ordinate(law, 0)$point_mass, .25)
    expect_equal(exp(prior_density_ordinate(law, .1)$log_density),
                 .75 * dnorm(.1, sd = raw_sd / 2), tolerance = 1e-9)
  }
})

test_that("the common fitted curve for equal absolute loadings requires centered priors", {
  for(contrast in c("orthonormal", "meandif")){
    centered <- prior_factor("mnormal", list(0, 1), contrast = contrast)
    expect_error(prior_factor("mnormal", list(1, 1), contrast = contrast), "centered exactly at zero")
    expect_error(prior_factor("mnormal", list(0, 1), list(0, Inf), contrast = contrast),
                 "truncation|truncated")
    expect_error(prior_mixture(list(centered, prior("point", list(1))), is_null = c(FALSE, TRUE)),
                 "centered exactly at zero")
  }
})

test_that("ordered factor level weights retain their coordinates with a null model in either position", {
  dat <- expand.grid(f = ordered(c("lo", "mid", "hi"), c("lo", "mid", "hi")), id = factor(1:4))
  built <- JAGS_formula(~ 1 + (0 + f || id), "mu", dat, list(intercept = prior("normal", list(0, 1))),
    prior_random = prior_random(id = random_block(sd = prior_ordered(prior("normal", list(0, 1), list(0, Inf))))))
  owner <- names(Filter(is.prior.ordered, built$prior_list))
  prior_f <- built$prior_list[[owner]]
  coords <- .prior_linear_prior_columns(owner, prior_f)
  design <- attr(prior_f, "factor_design")
  draws <- .generate_prior_sample_matrix(built$prior_list, 12, seed = 1)
  fit <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(draws)), built$prior_list,
    list(mu = built$formula_design))
  absent <- structure(list(), class = "null_model", prior_list = stats::setNames(list(prior("point", list(0))), owner))
  models <- lapply(list(absent, fit), function(x) list(fit = x, prior_weights = 1, marglik = bridgesampling_object(0)))
  for(order in list(1:2, 2:1)){
    mixed <- mix_posteriors(models[order], owner, list(order == 1L), n_samples = 20, seed = 2)
    projected <- transform_factor_samples(mixed)
    weights <- .prior_factor_level_weight_matrix(projected[[owner]], owner, samples = projected)
    expect_identical(colnames(weights), coords)
    expect_equal(unname(weights), unname(design))
    expect_equal(unname(as.matrix(projected[[owner]])), unname(as.matrix(mixed[[owner]]) %*% t(design)),
                 ignore_attr = TRUE)
  }
})

test_that("a mixed contrast design projects the actual columns of a treatment coefficient prior", {
  dat <- expand.grid(f = factor(c("A", "B")), h = factor(c("P", "Q", "R")), rep = 1:2)
  orth <- prior_factor("mnormal", list(0, .35), contrast = "orthonormal")
  tr <- prior_factor("normal", list(0, .35), contrast = "treatment")
  built <- JAGS_formula(~ f * h, "mu", dat,
    list(intercept = prior("point", list(0)), f = orth, h = tr, `f:h` = tr))
  priors <- built$prior_list
  target <- JAGS_parameter_names("f:h", "mu")
  columns <- unlist(Map(.prior_linear_prior_columns, names(priors), priors), use.names = FALSE)
  z <- seq(-.5, .5, length.out = 24)
  raw <- matrix(0, length(z), length(columns), dimnames = list(NULL, columns))
  coords <- .prior_linear_prior_columns(target, priors[[target]])
  raw[, coords] <- cbind(z, 2-z)
  fit <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(raw)), priors,
    list(mu = built$formula_design))
  mixed <- as_mixed_posteriors(fit, target, transform_scaled = FALSE)
  expect_equal(unname(as.matrix(mixed[[target]])), unname(raw[, coords]), ignore_attr = TRUE)
  displayed <- transform_factor_samples(mixed)
  expect_equal(unname(as.matrix(displayed[[target]])),
               unname(raw[, coords] %*% t(attr(priors[[target]], "factor_design"))), ignore_attr = TRUE)
  expect_identical(transform_factor_samples(displayed), displayed)

  laws <- transformed_prior_density(priors, columns, parameter = target, factor_levels = TRUE,
                                    omit_identity = TRUE)
  expect_length(laws, 6L)
  expect_equal(prior_density_ordinate(laws[[1L]], 0)$point_mass, 1)
  expect_equal(prior_density_ordinate(laws[[6L]], .1)$log_density,
               dnorm(.1, sd = .35 / sqrt(2), log = TRUE))
  text <- capture.output(result <- print(laws))
  expect_identical(result, laws)
  expect_length(text, 6L)
  expect_match(text[2L], "P(X = 0) = 1", fixed = TRUE)
  expect_match(text[3L], "continuous mass 1", fixed = TRUE)
})
