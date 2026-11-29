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
