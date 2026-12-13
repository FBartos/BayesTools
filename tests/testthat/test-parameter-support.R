skip_if_not_test_profile("unit")

test_that("support follows the inclusion law even for components absent from the sample", {
  support <- function(extra, values = c(0, 1.3, 1.2, 0), indicator = c(1, 2, 2, 1)) {
    mixture <- prior_mixture(
      list(prior("point", list(0)), prior("uniform", list(1, 2)), extra),
      is_null = c(TRUE, FALSE, FALSE)
    )
    draws <- cbind(theta = values, theta_indicator = indicator)
    fit <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(draws)), list(theta = mixture))
    selection <- parameter_catalog_resolve(parameter_catalog(fit), "theta")
    full <- parameter_support(fit, selection)
    expect_false(full$exact)
    expect_true(0 %in% full$points)
    conditioned <- parameter_support(fit, selection, conditional = TRUE)
    expect_identical(parameter_support(fit, selection), full)
    conditioned
  }

  adjoining <- support(prior("uniform", list(2, 3)))
  expect_true(adjoining$exact)
  expect_equal(adjoining$bounds, c(1, 3))
  expect_length(adjoining$points, 0L)
  separated <- support(prior("uniform", list(4, 5)))
  expect_false(separated$exact)
  expect_equal(separated$bounds, c(1, 5))
  atom <- support(prior("point", list(1.5)))
  expect_identical(atom$type, "mixed")
  expect_equal(atom$points, 1.5)
  empty <- support(prior("uniform", list(2, 3)), rep(0, 4), rep(1, 4))
  expect_identical(empty, adjoining)
})

test_that("an unrelated slope modifier leaves the intercept's conditional support unchanged", {
  slope <- prior("normal", list(0, 1))
  attr(slope, "multiply_by") <- 2
  intercept <- prior_mixture(list(prior("point", list(0)), prior("uniform", list(.1, 2))),
                             is_null = c(TRUE, FALSE))
  formula <- JAGS_formula(~ x, "mu", data.frame(x = 1:4), list(intercept = intercept, x = slope))
  draws <- cbind(mu_intercept = c(0, .5, 1, 0), mu_intercept_indicator = c(1, 2, 2, 1),
                 mu_x = c(1, 2, 1, 3))
  fit <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(draws)),
                                     formula$prior_list, list(mu = formula$formula_design))
  for (applied in c(FALSE, TRUE)) {
    catalog <- parameter_catalog(fit, apply_modifiers = applied)
    selection <- parameter_catalog_resolve(catalog, "mu_intercept")
    included <- parameter_support(fit, selection, conditional = TRUE)
    expect_true(included$exact)
    expect_equal(included$bounds, c(.1, 2))
    expect_length(included$points, 0L)
    slope <- parameter_catalog_resolve(catalog, "mu_x")
    expect_error(parameter_support(fit, slope, conditional = TRUE), class = "BayesTools_no_inclusion_event")
  }
})

test_that("numerical prior curves use consistent transformation arguments for heights and atoms", {
  mix <- prior_mixture(list(prior("point", list(1)), prior("normal", list(0, 1))),
                       is_null = c(TRUE, FALSE))
  law <- transformed_prior_density(list(theta = mix), "theta", parameter = "theta")
  args <- list(a = 1, b = -2)
  native <- posterior_curve(density = law, prior_range = c(-1, 4), transformation = "lin",
                            transformation_arguments = args, transformation_settings = FALSE)
  displayed <- posterior_curve(density = law, prior_range = c(-7, 3), transformation = "lin",
                               transformation_arguments = args)
  for (curve in list(native, displayed)) {
    expect_false(is.unsorted(curve$x))
    expect_equal(range(curve$x), c(-7, 3))
    expect_equal(curve$atoms, data.frame(x = -1, mass = .5))
    expect_equal(curve$y, .5 * stats::dnorm(curve$x, 1, 2))
  }
})
