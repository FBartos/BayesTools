skip_if_not_test_profile("unit")

test_that("linear contrasts retain the shared shrinkage scale of their coefficients", {

  x <- data.frame(a = c(-1, 0, 1), b = c(0, 1, 1))
  scale <- prior("uniform", list(1, 3))
  bind <- function(shrink){
    JAGS_formula(~ 0 + a + b, "mu", x, prior_list = list(shrink = shrink))$prior_list
  }
  weights <- c(mu_a = 1, mu_b = -1)
  ridge <- bind(prior_regularized("ridge", scale))
  # The original-scale slope of a standardized fit is an affine image of a
  # single regularized coordinate. Its marginal is continuous even when a
  # shared scale makes the coordinates jointly dependent.
  for(family in c("ridge", "lasso", "horseshoe")){
    priors <- bind(prior_regularized(family, scale))
    slope <- .prior_density_route_linear(priors, c(mu_a = 1.25), NULL)
    expect_identical(.bt_formula_route_atom_certificate(slope)$type, "atom_free")
    expect_equal(.bt_formula_route_support(slope)$bounds, c(-Inf, Inf))
    priors$mu_a <- prior_spike_and_slab(priors$mu_a)
    gated <- .prior_density_route_linear(priors, c(mu_a = 1.25), NULL)
    expect_equal(.prior_density_ordinate_provenance_atoms(.prior_density_route_provenance(gated)), 0)
  }
  route <- .prior_density_route_linear(ridge, weights, NULL)
  # Conditional on tau, beta_a - beta_b is N(0, 2*tau^2), so its
  # unconditional height at 0 is E[1/tau] / sqrt(4*pi).
  expect_identical(route$type, "conditional_normal")
  expect_equal(exp(.prior_density_route_ordinate(route, 0)$log_density),
               log(3) / (2 * sqrt(4 * pi)), tolerance = 1e-9)
  lasso <- bind(prior_regularized("lasso", scale))
  route <- .prior_density_route_linear(lasso, weights, NULL)
  expect_identical(route$type, "scalar")
  expect_equal(exp(.prior_density_route_ordinate(route, 0)$log_density), log(3) / 8)

  # A shared stochastic slab also induces dependence when global shrinkage
  # is fixed. Separate local scales and symmetric signs do not remove it.
  for(horseshoe in list(prior_regularized("horseshoe", scale),
                        prior_regularized("horseshoe", 1, slab_scale = 2))){
    priors <- bind(horseshoe)
    expect_error(.prior_linear_combination_density(priors, weights),
      "share shrinkage scales", class = "BayesTools_formula_measure_unavailable")
    route <- .prior_density_route_linear(priors, weights, NULL)
    expect_identical(route$type, "unknown")
    expect_null(route$recipe)
    expect_identical(.bt_formula_route_atom_certificate(route)$type, "atom_free")
    expect_equal(.bt_formula_route_support(route)$bounds, c(-Inf, Inf))
    expect_null(.bt_regularized_linear_plan(priors, c(mu_a = 1, mu_b = 0)))
    expect_identical(.prior_density_route_linear(priors, 0 * weights, NULL)$locations, 0)
  }
  # With fixed global scale and independent locals there is no shared
  # random scale. The independence check must allow that combination.
  expect_null(.bt_regularized_linear_plan(bind(prior_regularized("horseshoe", 1)), weights))
  separate <- JAGS_formula(~ 0 + a + b, "mu", x, prior_list = list(
    first = prior_regularized("horseshoe", scale, terms = "a"),
    second = prior_regularized("horseshoe", scale, terms = "b")
  ))$prior_list
  expect_null(.bt_regularized_linear_plan(separate, weights))
  factor_priors <- JAGS_formula(~ g, "mu", data.frame(g = factor(letters[1:3])), prior_list = list(
    intercept = prior("point", list(0)), shrink = prior_regularized("horseshoe", scale)
  ))$prior_list
  contrast <- c("mu_g[1]" = -1, "mu_g[2]" = 1)
  expect_error(.prior_linear_combination_density(factor_priors, contrast),
    class = "BayesTools_formula_measure_unavailable")
  constant <- .prior_linear_combination_density(factor_priors, contrast,
    output_transformation = "lin", output_transformation_arguments = list(a = 3, b = 0))
  expect_identical(constant$points$x, 3)
})

test_that("bounded conditional-normal prior ordinates retain their numerical error", {

  priors <- list(a = prior("normal", list(0, 1)), b = prior("normal", list(0, 1)),
                 s = prior("cauchy", list(0, 1), list(0, 5)))
  attr(priors$b, "multiply_by") <- "s"
  density <- .prior_linear_combination_density(priors, c(a = 1, b = -1), n_grid = 1024)
  expected <- 5 / (sqrt(26) * sqrt(2 * pi) * atan(5))
  ordinate <- prior_density_ordinate(density, 0)
  expect_identical(ordinate$behavior, "regular")
  expect_identical(ordinate$method, "conditional_normal_mixture")
  expect_true(ordinate$exact)
  expect_false(ordinate$provenance$integration$exact)
  expect_equal(exp(ordinate$log_density), expected, tolerance = 1e-9)
  integration <- ordinate$provenance$integration
  expect_lte(integration$absolute_error, integration$error_bound)
  expect_lte(integration$evaluations, 1024)
  expect_equal(as.numeric(.prior_linear_density_height(density, 0)), expected, tolerance = 1e-9)

  # atan(s) is uniform: an independent change-of-variable integral avoids
  # the multiplier-density routine and its original integration coordinates.
  for(value in c(-2, .75, 4)){
    reference <- stats::integrate(function(angle){
      stats::dnorm(value, sd = 1 / cos(angle)) / atan(5)
    }, 0, atan(5), rel.tol = 1e-12)$value
    result <- prior_density_ordinate(density, value)
    expect_lt(abs(exp(result$log_density) - reference),
              .prior_linear_density_refinement_tolerance()$relative * reference)
  }

  shifted_priors <- list(a = prior("normal", list(.7, .5)),
                         b = prior("normal", list(.3, 1.2)),
                         s = prior("uniform", list(-2, 3)))
  attr(shifted_priors$b, "multiply_by") <- "s"
  shifted <- .prior_linear_combination_density(shifted_priors, c(a = 1, b = 1), n_grid = 512)
  shifted_reference <- stats::integrate(function(probability){
    s <- -2 + 5 * probability
    stats::dnorm(1.1, mean = .7 + .3 * s, sd = sqrt(.5^2 + 1.2^2 * s^2))
  }, 0, 1, rel.tol = 1e-12)$value
  expect_equal(as.numeric(.prior_linear_density_height(shifted, 1.1)),
               shifted_reference, tolerance = 1e-7)

  # without the additive normal term the product is a pure scale mixture; the
  # half-Cauchy multiplier's positive density at zero makes it infinite there
  pure_product <- .prior_linear_combination_density(priors, c(b = 1), n_grid = 128)
  expect_identical(prior_density_ordinate(pure_product, 0)$behavior, "infinite")
  expect_identical(prior_density_ordinate(pure_product, 0)$method, "conditional_normal_mixture")
  split <- .prior_linear_split_multiply_groups(priors, c(a = 1, b = 1))
  split$additive_weights <- c(b = 1)
  expect_null(.prior_conditional_normal_spec(priors, split, c(a = NA_character_, b = NA_character_)))
})

test_that("unbounded conditional-normal ordinates retain exact support and counted budgets", {

  multipliers <- list(prior("normal", list(0, 1)),
                       prior("cauchy", list(0, 1), list(0, Inf)),
                       prior("cauchy", list(0, 1), list(-Inf, 0)))
  # s = sinh(t) reduces the normal-multiplier center to the K0 integral:
  # https://dlmf.nist.gov/10.32.E9
  expected <- c(besselK(.25, 0, expon.scaled = TRUE) / (2 * pi),
                 rep(sqrt(2) / pi^(3/2), 2))
  original_integrate <- stats::integrate
  counted <- 0L
  testthat::local_mocked_bindings(
    integrate = function(f, ...){
      original_integrate(function(x){
        counted <<- counted + length(x)
        f(x)
      }, ...)
    },
    .package = "stats"
  )
  for(i in seq_along(multipliers)){
    priors <- list(a = prior("normal", list(0, 1)), b = prior("normal", list(0, 1)),
                   s = multipliers[[i]])
    attr(priors$b, "multiply_by") <- "s"
    density <- .prior_linear_combination_density(priors, c(a = 1, b = 1), n_grid = 512)
    counted <- 0L
    ordinate <- prior_density_ordinate(density, 0)
    expect_identical(ordinate$behavior, "regular")
    expect_true(ordinate$exact)
    expect_equal(exp(ordinate$log_density), expected[[i]], tolerance = 1e-7)
    # each piece of the split integral has the full budget
    integration <- ordinate$provenance$integration
    expect_identical(integration$evaluations, counted)
    expect_identical(sum(integration$piece_evaluations), counted)
    expect_true(all(integration$piece_evaluations <= 512))
    expect_equal(as.numeric(.prior_linear_density_height(density, 0)), expected[[i]], tolerance = 1e-7)
  }
})

test_that("legacy product flags cannot establish an infinite density", {

  # A non-normal additive term with a product has no structural route; its
  # capped product grid is not used for heights either. Products are not
  # flagged from their grids, and stale flags are ignored: b * s with b, s ~
  # N(0, 1) has the density K0(|x|) / pi, infinite only at 0.
  priors <- list(a = prior("uniform", list(-1, 1)), b = prior("normal", list(0, 1)),
                 s = prior("normal", list(0, 1)))
  attr(priors$b, "multiply_by") <- "s"
  unsupported <- .prior_linear_combination_density(priors, c(a = 1, b = 1), n_grid = 128)
  expect_null(attr(unsupported, "singular_density_points"))
  expect_identical(prior_density_ordinate(unsupported, 0)$behavior, "unknown")
  expect_error(.prior_linear_density_height(unsupported, 0),
               paste0("The prior density of this linear combination is unavailable: its ",
                      "'multiply_by' product has no structural density route"),
               fixed = TRUE)
  pure <- .prior_linear_combination_density(priors, c(b = 1), n_grid = 128)
  expect_identical(prior_density_ordinate(pure, 0)$behavior, "infinite")
  expect_identical(.prior_linear_density_height(pure, 0), Inf)
  attr(pure, "singular_density_points") <- c(0, 1)
  expect_identical(.prior_linear_density_height(pure, 0), Inf)
  expect_equal(as.numeric(.prior_linear_density_height(pure, 1)), besselK(1, 0) / pi,
               tolerance = 1e-8)
})

test_that("exp_lin images of a zero source have their structural boundary limit", {

  # Y = exp(a) X^b with X's density ~ C x^(b - 1) at 0 has the density
  # C / (b exp(a)) at 0: X ~ Beta(1/2, 1) (C = 1 / B(1/2, 1) = 1/2) with
  # sqrt(4 X), and X ~ gamma(1/2, 2) (C = sqrt(2) / Gamma(1/2)) with
  # 3 sqrt(X); references in closed form, also for the plotted curve.
  cases <- list(
    list(prior = prior("beta", list(.5, 1)), a = log(4) / 2, limit = .5 / (.5 * 2),
         density = function(y) stats::dbeta(y^2 / 4, .5, 1) * y / 2),
    list(prior = prior("gamma", list(.5, 2)), a = log(3),
         limit = sqrt(2) / gamma(.5) / (.5 * 3),
         density = function(y) stats::dgamma((y / 3)^2, .5, 2) * 2 * y / 9)
  )
  for(case in cases){
    density <- .prior_linear_combination_density(
      list(x = case$prior), c(x = 1),
      output_transformation = "exp_lin",
      output_transformation_arguments = list(a = case$a, b = .5)
    )
    ordinate <- prior_density_ordinate(density, 0)
    expect_identical(ordinate$behavior, "regular")
    expect_true(ordinate$exact)
    expect_equal(exp(ordinate$log_density), case$limit, tolerance = 1e-14)
    expect_equal(as.numeric(.prior_linear_density_height(density, 0)), case$limit,
                 tolerance = 1e-14)
    curve <- .prior_linear_density_to_plot_data(density, n_points = 11, x_range = c(0, 1))$density
    # the curve leaves the support bound 0 by the edge (0, 0) -> (0, limit)
    expect_identical(curve$x[1:2], c(0, 0))
    expect_equal(curve$y, c(0, case$limit, case$density(curve$x[-(1:2)])), tolerance = 1e-12)
  }
})

test_that("products without an additive normal term are pure scale mixtures", {

  # b * s with b ~ N(0, 1): f(x) = int phi(x / s) / s f_s(s) ds, and at the
  # offset 0 f(0) = phi(0) E[1 / s], finite exactly when f_s vanishes at zero
  # (closed-form inverse moments: gamma rate / (shape - 1), lognormal
  # exp(-mu + sigma^2 / 2), inverse gamma shape / scale). References:
  # integrate() at rel.tol 1e-12 with stats:: densities, split around the
  # scale peak |x|. The capped product grid gave -20.3% at 0 (gamma), +8.2% at
  # .1 (half-normal) and stopped for the lognormal and inverse-gamma scales.
  split_reference <- function(f, points){
    sum(vapply(seq_len(length(points) - 1L), function(i){
      stats::integrate(f, points[i], points[i + 1L], rel.tol = 1e-12,
                       subdivisions = 5000L)$value
    }, numeric(1)))
  }
  slope <- prior("normal", list(0, 1))
  attr(slope, "multiply_by") <- "s"
  cases <- list(
    list(s = prior("gamma", list(2, 2)), f = function(s) stats::dgamma(s, 2, 2),
         upper = Inf, at_zero = stats::dnorm(0) * 2),
    list(s = prior("lognormal", list(0, 1)), f = function(s) stats::dlnorm(s),
         upper = Inf, at_zero = stats::dnorm(0) * exp(.5)),
    list(s = prior("invgamma", list(1, .15)), f = function(s) stats::dgamma(1 / s, 1, .15) / s^2,
         upper = Inf, at_zero = stats::dnorm(0) / .15),
    list(s = prior("normal", list(0, 1), list(0, Inf)), f = function(s) 2 * stats::dnorm(s),
         upper = Inf, at_zero = Inf),
    list(s = prior("uniform", list(0, 1)), f = function(s) stats::dunif(s),
         upper = 1, at_zero = Inf)
  )
  for(case in cases){
    density <- .prior_linear_combination_density(list(b = slope, s = case$s), c(b = 1))
    zero <- prior_density_ordinate(density, 0)
    expect_true(zero$exact)
    expect_identical(zero$method, "conditional_normal_mixture")
    expect_identical(zero$behavior, if(is.finite(case$at_zero)) "regular" else "infinite")
    expect_equal(as.numeric(.prior_linear_density_height(density, 0)), case$at_zero, tolerance = 1e-12)
    for(value in c(-.1, .05, 1, 3)){
      points <- sort(unique(c(0, abs(value) * c(.1, 1, 10), 20)))
      points <- c(points[points < case$upper], case$upper)
      reference <- split_reference(function(s) stats::dnorm(value / s) / s * case$f(s), points)
      ordinate <- prior_density_ordinate(density, value)
      expect_identical(ordinate$behavior, "regular")
      expect_true(ordinate$provenance$integration$converged)
      expect_equal(as.numeric(.prior_linear_density_height(density, value)), reference,
                   tolerance = 1e-8)
    }
  }

  # regions: P(b s > c) = int P(b > c / s) f_s(s) ds; the grid gave +1.3%
  # and -15.5% for the central interval
  density <- .prior_linear_combination_density(list(b = slope, s = prior("gamma", list(2, 2))), c(b = 1))
  upper_tail <- function(c0){
    split_reference(function(s) stats::pnorm(c0 / s, lower.tail = FALSE) * stats::dgamma(s, 2, 2),
                    c(0, .1, 1, 3, Inf))
  }
  probability <- function(hypothesis){
    .hypothesis_prior_density_prob(density, hypothesis_parse(hypothesis)$statements[[1L]]$left, "theta")
  }
  for(c0 in c(.05, .5, 3)){
    expect_equal(probability(paste("theta >", c0)), upper_tail(c0), tolerance = 1e-8)
  }
  expect_equal(probability("theta > -0.05 & theta < 0.05"), 1 - 2 * upper_tail(.05), tolerance = 1e-8)

  # a deterministic additive part and a nonzero multiplied mean: at the offset
  # .2, f = phi(b_m / b_s) / b_s E[1 / s]
  shifted_slope <- prior("normal", list(.4, .3))
  attr(shifted_slope, "multiply_by") <- "s"
  shifted <- .prior_linear_combination_density(
    list(p = prior("point", list(.2)), b = shifted_slope, s = prior("gamma", list(3, 2))),
    c(p = 1, b = 1)
  )
  expect_equal(as.numeric(.prior_linear_density_height(shifted, .2)),
               stats::dnorm(.4 / .3) / .3 * 2 / (3 - 1), tolerance = 1e-12)
  for(value in c(.5, 1)){
    expect_equal(
      as.numeric(.prior_linear_density_height(shifted, value)),
      split_reference(function(s) stats::dnorm(value, .2 + .4 * s, .3 * s) * stats::dgamma(s, 3, 2),
                      c(0, .1, .5, 1, 3, Inf)),
      tolerance = 1e-8
    )
  }

  # a point multiplier or a deterministic multiplied part is an affine term
  fixed_scale <- .prior_linear_combination_density(list(b = slope, s = prior("point", list(2))), c(b = 1))
  expect_identical(prior_density_ordinate(fixed_scale, .5)$method, "scalar_affine")
  expect_equal(as.numeric(.prior_linear_density_height(fixed_scale, .5)), stats::dnorm(.5, 0, 2),
               tolerance = 1e-14)
  fixed_slope <- prior("point", list(.5))
  attr(fixed_slope, "multiply_by") <- "s"
  scaled_multiplier <- .prior_linear_combination_density(
    list(b = fixed_slope, s = prior("gamma", list(2, 2))), c(b = 1)
  )
  expect_identical(prior_density_ordinate(scaled_multiplier, .3)$method, "scalar_affine")
  expect_equal(as.numeric(.prior_linear_density_height(scaled_multiplier, .3)),
               2 * stats::dgamma(.6, 2, 2), tolerance = 1e-14)

  # a non-normal additive term with a product has no structural route and no
  # grid height or grid probability
  general <- .prior_linear_combination_density(
    list(a = prior("t", list(0, 1, 5)), b = slope, s = prior("lognormal", list(0, 1))),
    c(a = 1, b = 1)
  )
  expect_identical(prior_density_ordinate(general, 1)$behavior, "unknown")
  message <- paste0("The prior density of this linear combination is unavailable: its ",
                    "'multiply_by' product has no structural density route")
  expect_error(.prior_linear_density_height(general, 1), message, fixed = TRUE)
  expect_error(
    .hypothesis_prior_density_prob(general, hypothesis_parse("theta > 0")$statements[[1L]]$left, "theta"),
    message, fixed = TRUE
  )
})

test_that("products of a non-normal term and a scale are scale-mixture ordinates", {

  # b * s with b ~ t(0, 1, 5) and s ~ gamma(3, 2): f(x) = int f_t(x / s) /
  # s f_s(s) ds and f(0) = f_t(0) E[1 / s]. References: integrate() at
  # rel.tol 1e-12 with stats:: densities.
  slope <- prior("t", list(0, 1, 5))
  attr(slope, "multiply_by") <- "s"
  density <- .prior_linear_combination_density(list(b = slope, s = prior("gamma", list(3, 2))), c(b = 1))
  zero <- prior_density_ordinate(density, 0)
  expect_identical(zero$method, "scale_mixture")
  expect_equal(exp(zero$log_density), stats::dt(0, 5) * 2 / (3 - 1), tolerance = 1e-12)
  for(value in c(-.7, .2, 4)){
    reference <- sum(vapply(list(c(0, .1), c(.1, 1), c(1, 5), c(5, Inf)), function(piece){
      stats::integrate(function(s) stats::dt(value / s, 5) / s * stats::dgamma(s, 3, 2),
                       piece[1L], piece[2L], rel.tol = 1e-12)$value
    }, numeric(1)))
    expect_equal(as.numeric(.prior_linear_density_height(density, value)), reference, tolerance = 1e-8)
  }
  side <- hypothesis_parse("theta > 0.5")$statements[[1L]]$left
  expect_equal(
    .hypothesis_prior_density_prob(density, side, "theta"),
    stats::integrate(function(s) stats::pt(.5 / s, 5, lower.tail = FALSE) * stats::dgamma(s, 3, 2),
                     0, Inf, rel.tol = 1e-12)$value,
    tolerance = 1e-8
  )

  # a positive factor and a positive scale: zero density below the offset, and
  # at the offset f_s(0) E[1 / b] when only the scale is positive at zero
  positive <- prior("lognormal", list(0, .5))
  attr(positive, "multiply_by") <- "s"
  density <- .prior_linear_combination_density(list(b = positive, s = prior("exp", list(1))), c(b = 1))
  expect_identical(prior_density_ordinate(density, -.1)$behavior, "zero")
  expect_equal(as.numeric(.prior_linear_density_height(density, 0)), exp(.5^2 / 2), tolerance = 1e-12)
})

test_that("conditional-normal ordinates preserve model and inclusion mixture weights", {

  priors <- list(a = prior("normal", list(0, 1)), b = prior("normal", list(0, 1)),
                 s = prior("cauchy", list(0, 1), list(0, 5)))
  attr(priors$b, "multiply_by") <- "s"
  alternative_height <- 5 / (sqrt(26) * sqrt(2 * pi) * atan(5))
  second <- priors
  second$b <- prior("point", list(0))
  attr(second$b, "multiply_by") <- "s"
  models <- lapply(names(priors), function(parameter){
    list(.set_prior_model_weight(priors[[parameter]], 3),
         .set_prior_model_weight(second[[parameter]], 1))
  })
  names(models) <- names(priors)
  context <- .prior_density_model_mixture_context(models, names(priors), n_grid = 512)
  density <- .prior_density_from_context(context, c(a = 1, b = -1))
  expected <- .75 * alternative_height + .25 * stats::dnorm(0)
  expect_equal(as.numeric(.prior_linear_density_height(density, 0)), expected, tolerance = 1e-9)
  expect_true(prior_density_ordinate(density, 0)$exact)

  priors$b <- prior_spike_and_slab(prior("normal", list(0, 1)), prior("point", list(.3)))
  attr(priors$b, "multiply_by") <- "s"
  context <- .prior_density_build_context(priors, names(priors), conditional = "b", n_grid = 512)
  density <- .prior_density_from_context(context, c(a = 1, b = -1))
  expect_equal(as.numeric(.prior_linear_density_height(density, 0)), alternative_height, tolerance = 1e-9)
  context <- .prior_density_build_context(priors, names(priors), n_grid = 512)
  density <- .prior_density_from_context(context, c(a = 1, b = -1))
  expect_equal(as.numeric(.prior_linear_density_height(density, 0)),
               .3 * alternative_height + .7 * stats::dnorm(0), tolerance = 1e-9)

  rows <- rbind(c(a = 1, b = -1), c(a = 1, b = 0))
  row_density <- .prior_density_from_context_rows(context, rows)
  expected <- .5 * (.3 * alternative_height + .7 * stats::dnorm(0)) + .5 * stats::dnorm(0)
  expect_equal(as.numeric(.prior_linear_density_height(row_density, 0)), expected, tolerance = 1e-9)
  expect_false(prior_density_ordinate(row_density, 0)$provenance$integration$exact)
})

test_that("conditional-normal classification survives exhausted numerical budgets", {

  priors <- list(a = prior("normal", list(0, 1)), b = prior("normal", list(0, 1)),
                 s = prior("beta", list(.1, .1)))
  attr(priors$b, "multiply_by") <- "s"
  spec <- .prior_conditional_normal_spec(
    priors, .prior_linear_split_multiply_groups(priors, c(a = 1, b = 1)),
    c(a = NA_character_, b = NA_character_)
  )
  result <- .prior_conditional_normal_ordinate(spec, 0, n_grid = 21)
  expect_identical(result$behavior, "regular")
  # a rejected quadrature is not exact (exact = TRUE never comes with a
  # missing regular log density)
  expect_false(result$exact)
  expect_true(is.na(result$log_density))
  expect_false(result$provenance$integration$converged)
  expect_match(result$reason, "The prior-density quadrature was rejected by its diagnostics: integration reported",
               fixed = TRUE)
})

test_that("failed conditional-normal quadrature cannot fall back to grid heights", {

  priors <- list(a = prior("normal", list(0, 1)), b = prior("normal", list(0, 1)),
                 s = prior("cauchy", list(0, 1), list(0, 5)))
  attr(priors$b, "multiply_by") <- "s"
  density <- .prior_linear_combination_density(priors, c(a = 1, b = 1), n_grid = 128)
  integration_reply <- list(value = .2, abs.error = .1, subdivisions = 1L,
                            message = "maximum number of subdivisions reached")
  testthat::local_mocked_bindings(
    integrate = function(...) integration_reply,
    .package = "stats"
  )
  testthat::local_mocked_bindings(
    .prior_linear_density_grid_height = function(...) stop("Grid fallback is forbidden."),
    .package = "BayesTools"
  )
  result <- prior_density_ordinate(density, 0)
  expect_identical(result$behavior, "regular")
  expect_false(result$exact)
  expect_true(is.na(result$log_density))
  expect_false(result$provenance$integration$converged)
  expect_match(result$reason, "maximum number of subdivisions reached", fixed = TRUE)
  expect_error(.prior_linear_density_height(density, 0),
               "Conditional-normal prior density was rejected by diagnostics: integration reported",
               fixed = TRUE)
  integration_reply <- list(value = 0, abs.error = 0, subdivisions = 1L, message = "OK")
  zero <- prior_density_ordinate(density, 0)
  expect_identical(zero$behavior, "regular")
  expect_false(zero$exact)
  expect_true(is.na(zero$log_density))
  expect_match(zero$reason, "zero ordinate for a structurally positive density", fixed = TRUE)
  expect_error(.prior_linear_density_height(density, 0),
               "zero ordinate for a structurally positive density", fixed = TRUE)
})

test_that("conditional-normal mixtures preflight expansion before numerical evaluation", {

  slab <- prior_spike_and_slab(prior("normal", list(0, 1)), prior("point", list(.5)))
  attr(slab, "multiply_by") <- "s"
  names_b <- paste0("b", seq_len(25))
  priors <- c(list(a = prior("normal", list(0, 1)),
                   s = prior("cauchy", list(0, 1), list(0, 5))),
               stats::setNames(rep(list(slab), 25), names_b))
  weights <- c(a = 1, stats::setNames(rep(1, 25), names_b))
  calls <- 0L
  testthat::local_mocked_bindings(
    .prior_conditional_normal_ordinate = function(...) {
      calls <<- calls + 1L
      stop("Numerical expansion must not start.")
    }
  )
  result <- .prior_density_ordinate_linear_base(priors, weights, NULL, 0, n_grid = 512)
  expect_identical(result$behavior, "unknown")
  expect_identical(calls, 0L)
  priors$s <- prior("point", list(1))
  expect_identical(.prior_density_ordinate_linear_base(priors, weights, NULL, 0, n_grid = 512)$behavior, "unknown")
  expect_identical(calls, 0L)

  # Nested stored metadata are counted recursively even though constructors
  # currently reject nesting. Three positive leaves exceed the leaf cap of
  # 42 / 15 = 2 initial quadrature rules.
  nested <- prior_mixture(list(prior("point", list(0)), prior("normal", list(0, 1))))
  nested[[2L]] <- prior_mixture(list(prior("normal", list(0, 1)), prior("normal", list(0, 2))))
  attr(nested, "multiply_by") <- "s"
  priors <- list(a = prior("normal", list(0, 1)), b = nested,
                 s = prior("cauchy", list(0, 1), list(0, 5)))
  expect_identical(.prior_density_ordinate_linear_base(priors, c(a = 1, b = 1), NULL, 0, n_grid = 42)$behavior, "unknown")
  expect_identical(calls, 0L)
})

test_that("feasible conditional-normal leaves each receive the full evaluation budget", {

  budget <- .prior_linear_density_default_grid()
  slab <- prior_spike_and_slab(prior("normal", list(0, 1)), prior("point", list(.5)))
  attr(slab, "multiply_by") <- "s"
  priors <- list(a = prior("normal", list(0, 1)),
                 s = prior("cauchy", list(0, 1), list(0, 5)),
                 b1 = slab, b2 = slab, b3 = slab)
  original <- .prior_conditional_normal_ordinate
  budgets <- evaluations <- numeric()
  testthat::local_mocked_bindings(
    .prior_conditional_normal_ordinate = function(spec, value, n_grid){
      result <- original(spec, value, n_grid)
      budgets <<- c(budgets, n_grid)
      evaluations <<- c(evaluations, result$provenance$integration$evaluations)
      result
    }
  )
  result <- .prior_density_ordinate_linear_base(priors, c(a = 1, b1 = 1, b2 = 1, b3 = 1), NULL, 0, n_grid = budget)
  expected <- sum(vapply(0:3, function(k){
    stats::dbinom(k, 3, .5) * stats::integrate(function(angle){
      stats::dnorm(0, sd = sqrt(1 + k * tan(angle)^2)) / atan(5)
    }, 0, atan(5), rel.tol = 1e-12)$value
  }, numeric(1)))
  expect_equal(exp(result$log_density), expected, tolerance = 1e-7)
  expect_length(budgets, 7L)
  expect_true(all(budgets == budget))
  expect_true(all(evaluations <= budget))
  integration <- .prior_density_ordinate_integration(result$provenance)
  expect_identical(integration$budget, 7 * budget)
  expect_identical(integration$evaluations, sum(evaluations))
  expect_true(integration$converged)
})

test_that("conditional-normal quadrature accepts a result converged at the budget", {

  # One QUADPACK piece of the split integral: b * s with s ~ half-normal over
  # the whole support (0, Inf). At 0 the integral is exp(z) K0(z) / (2 pi)
  # with z = 1 / 4 (s = sinh(t) gives the K0 integral,
  # https://dlmf.nist.gov/10.32.E9). The one-sided 15-point rule converges
  # after three intervals, i.e. 15 * (2 * 3 - 1) = 75 evaluations.
  multiplier <- prior("normal", list(0, 1), list(0, Inf))
  integrand <- function(s){
    exp(stats::dnorm(0, 0, sqrt(1 + s^2), log = TRUE) + lpdf(multiplier, s))
  }
  expected <- besselK(.25, 0, expon.scaled = TRUE) / (2 * pi)
  tolerance <- .prior_linear_density_refinement_tolerance()

  exact_budget <- .prior_conditional_normal_piece(
    integrand, 0, Inf, n_grid = 75,
    relative = tolerance$relative, absolute = tolerance$quadrature_floor
  )
  expect_identical(exact_budget$message, "OK")
  expect_identical(exact_budget$evaluations, 75L)
  expect_equal(exact_budget$value, expected, tolerance = 1e-8)

  # one evaluation short of the third interval: the budget, not QUADPACK's
  # interval limit, stops the quadrature
  short_budget <- .prior_conditional_normal_piece(
    integrand, 0, Inf, n_grid = 74,
    relative = tolerance$relative, absolute = tolerance$quadrature_floor
  )
  expect_identical(short_budget$message, "the integration evaluation budget was exhausted")
  expect_lte(short_budget$evaluations, 74L)

  # the ordinate splits the same integral into pieces, each with the budget
  priors <- list(a = prior("normal", list(0, 1)), b = prior("normal", list(0, 1)),
                 s = multiplier)
  attr(priors$b, "multiply_by") <- "s"
  spec <- .prior_conditional_normal_spec(
    priors, .prior_linear_split_multiply_groups(priors, c(a = 1, b = 1)),
    c(a = NA_character_, b = NA_character_)
  )
  ordinate <- .prior_conditional_normal_ordinate(spec, 0, n_grid = 75)
  integration <- ordinate$provenance$integration
  expect_true(integration$converged)
  expect_true(all(integration$piece_evaluations <= 75L))
  expect_identical(length(integration$piece_evaluations), length(integration$breakpoints) - 1L)
  expect_equal(exp(ordinate$log_density), expected, tolerance = 1e-8)
})

test_that("conditional-normal quadratures split scale-disparate integrals at breakpoints", {

  # Split-integral references: integrate() at rel.tol 1e-12 over hand-chosen
  # pieces around the Gaussian peak and the other term's mass (beta(.5, .5):
  # u = sin(t)^2 removes the bound singularities; normal x half-normal
  # multiplier at 0: exp(z) K0(z) / (2 pi sigma) with z = 1 / (4 sigma^2),
  # https://dlmf.nist.gov/10.32.E9). One QUADPACK call over the whole support
  # missed the mass of all but the beta cases.
  split_reference <- function(f, points){
    sum(vapply(seq_len(length(points) - 1L), function(i){
      stats::integrate(f, points[i], points[i + 1L], rel.tol = 1e-12,
                       subdivisions = 5000L)$value
    }, numeric(1)))
  }
  density_of <- function(priors){
    .prior_linear_combination_density(priors, c(a = 1, b = 1), n_grid = 4096)
  }
  height <- function(density, value){
    ordinate <- prior_density_ordinate(density, value)
    expect_identical(ordinate$method, "conditional_normal_mixture")
    expect_true(ordinate$provenance$integration$converged)
    as.numeric(.prior_linear_density_height(density, value))
  }
  cases <- list(
    list(priors = list(a = prior("normal", list(0, .001)), b = prior("gamma", list(3, 2))), value = 1,
         reference = split_reference(function(u) stats::dnorm(1 - u, 0, .001) * stats::dgamma(u, 3, 2),
                                     c(0, .98, 1, 1.02, Inf))),
    list(priors = list(a = prior("normal", list(0, .1)), b = prior("cauchy", list(0, 1))), value = 5,
         reference = split_reference(function(u) stats::dnorm(5 - u, 0, .1) * stats::dcauchy(u),
                                     c(-Inf, 0, 3, 5, 7, Inf))),
    list(priors = list(a = prior("normal", list(0, 1)), b = prior("lognormal", list(3, .01))), value = 20,
         reference = split_reference(function(u) stats::dnorm(20 - u) * stats::dlnorm(u, 3, .01),
                                     c(0, exp(3) - 1, exp(3), exp(3) + 1, Inf))),
    list(priors = list(a = prior("normal", list(0, .3)), b = prior("beta", list(.5, .5))), value = 0,
         reference = 2 / pi * split_reference(function(t) stats::dnorm(0 - sin(t)^2, 0, .3),
                                              c(0, pi / 4, pi / 2))),
    list(priors = list(a = prior("normal", list(0, .01)), b = prior("beta", list(.5, .5))), value = .999,
         reference = 2 / pi * split_reference(function(t) stats::dnorm(.999 - sin(t)^2, 0, .01),
                                              c(0, asin(sqrt(.9)), asin(sqrt(.999)), pi / 2))),
    list(priors = list(a = prior("normal", list(0, 10)), b = prior("gamma", list(1e4, 1e4))), value = 1,
         reference = split_reference(function(u) stats::dnorm(1 - u, 0, 10) * stats::dgamma(u, 1e4, 1e4),
                                     c(0, .9, 1, 1.1, Inf)))
  )
  for(case in cases){
    expect_equal(height(density_of(case$priors), case$value), case$reference, tolerance = 1e-8)
  }
  # the references agree with the review's values (5 significant digits)
  expect_equal(cases[[1L]]$reference, .54134, tolerance = 1e-4)
  expect_equal(cases[[2L]]$reference, .012256, tolerance = 1e-4)
  expect_equal(cases[[3L]]$reference, .38973, tolerance = 1e-4)

  # normal x half-normal multiplier with a very narrow and a very wide scale
  for(sigma in c(1e-3, 1e3)){
    slope <- prior("normal", list(0, 1))
    attr(slope, "multiply_by") <- "s"
    priors <- list(a = prior("normal", list(0, 1)), b = slope,
                   s = prior("normal", list(0, sigma), list(0, Inf)))
    z <- 1 / (4 * sigma^2)
    density <- density_of(priors)
    expect_equal(height(density, 0), besselK(z, 0, expon.scaled = TRUE) / (2 * pi * sigma),
                 tolerance = 1e-8)
    expect_equal(
      height(density, 1.5),
      split_reference(function(m) stats::dnorm(1.5, 0, sqrt(1 + m^2)) * 2 * stats::dnorm(m, 0, sigma),
                      c(0, sigma * c(.1, 1, 3, 10), Inf)),
      tolerance = 1e-8
    )
  }
})

test_that("multiplier quadratures resolve the location peak of a narrow multiplied normal", {

  # a + b * s with b ~ N(b_m, b_s) and b_s <= |b_m| / 2: in s the integrand
  # peaks at s* = (v - a_m) / b_m with local SD sqrt(a_s^2 + b_s^2 s*^2) / |b_m|.
  # References: integrate() at rel.tol 1e-12 with stats:: densities over pieces
  # around that peak; they agree with the review's values to the digits given.
  split_reference <- function(f, points){
    sum(vapply(seq_len(length(points) - 1L), function(i){
      stats::integrate(f, points[i], points[i + 1L], rel.tol = 1e-12,
                       subdivisions = 5000L)$value
    }, numeric(1)))
  }
  density_of <- function(priors){
    .prior_linear_combination_density(priors, c(a = 1, b = 1), n_grid = 4096)
  }
  height <- function(density, value){
    ordinate <- prior_density_ordinate(density, value)
    expect_identical(ordinate$method, "conditional_normal_mixture")
    expect_true(ordinate$provenance$integration$converged)
    as.numeric(.prior_linear_density_height(density, value))
  }
  scale_mixture <- function(a, b, s){
    attr(b, "multiply_by") <- "s"
    list(a = a, b = b, s = s)
  }

  # gamma(3, 2) multiplier: without a breakpoint at the peak every piece missed
  # it (4.9e-115 instead of .1226)
  priors <- scale_mixture(prior("normal", list(0, .001)), prior("normal", list(3, .001)),
                          prior("gamma", list(3, 2)))
  width <- sqrt(.001^2 + (.001 * .5)^2) / 3
  reference <- split_reference(
    function(s) stats::dnorm(1.5, 3 * s, sqrt(.001^2 + (.001 * s)^2)) * stats::dgamma(s, 3, 2),
    c(0, .5 + c(-30, -10, -3, -1, 0, 1, 3, 10, 30) * width, Inf)
  )
  expect_equal(reference, .1226265, tolerance = 1e-6)
  expect_equal(height(density_of(priors), 1.5), reference, tolerance = 1e-8)

  # inverse-gamma(3, 2) multiplier at the image of its median: the median
  # breakpoint alone found half of the peak (.14695 instead of .29388)
  priors <- scale_mixture(prior("normal", list(.2, 1e-4)), prior("normal", list(3, 1e-4)),
                          prior("invgamma", list(shape = 3, scale = 2)))
  median <- 2 / stats::qgamma(.5, 3)
  value <- .2 + 3 * median
  width <- sqrt(1e-8 + (1e-4 * median)^2) / 3
  reference <- split_reference(
    function(s) stats::dnorm(value, .2 + 3 * s, sqrt(1e-8 + (1e-4 * s)^2)) * stats::dgamma(1 / s, 3, 2) / s^2,
    c(0, median + c(-30, -10, -3, -1, 0, 1, 3, 10, 30) * width, Inf)
  )
  expect_equal(reference, .29388, tolerance = 1e-4)
  expect_equal(height(density_of(priors), value), reference, tolerance = 1e-8)

  # b_s much larger than |b_m| (33 times): the window around s* is not a peak,
  # and breakpoints there made the pieces miss mass elsewhere (-0.7% at -1,
  # -2.3e-4 at -.5)
  priors <- scale_mixture(prior("normal", list(.2, 1e-4)), prior("normal", list(3, 100)),
                          prior("normal", list(0, 1e-3), list(0, Inf)))
  density <- density_of(priors)
  for(value in c(-1, -.5)){
    reference <- split_reference(
      function(s) stats::dnorm(value, .2 + 3 * s, sqrt(1e-8 + (100 * s)^2)) * 2 * stats::dnorm(s, 0, 1e-3),
      c(0, 1e-3 * c(1e-3, .01, .1, .5, 1, 2, 3, 5, 10), Inf)
    )
    expect_equal(height(density, value), reference, tolerance = 1e-8)
  }

  # just beyond the earlier guard b_s <= |b_m| / 10 the integrand is still a
  # narrow peak at s* (the standardized distance grows to |b_m| / b_s ~ 8-10
  # away from it); without peak breakpoints every piece missed it (1e-21 to
  # 3e-18 instead of .036-.113, reported as converged). a ~ N(.2, 1e-4),
  # b ~ N(3, b_s), value .2 (s* = 0). References: 30-digit mpmath tanh-sinh
  # quadrature over dense breakpoints (densities written from their formulas),
  # agreeing with an R QUADPACK reference to 1e-8.
  cases <- list(
    list(s = prior("t", list(1, .5, 3)), b_s = 3 * (.1 * (1 + 1e-12)), reference = .045470734073157164),
    list(s = prior("normal", list(1, .5)), b_s = 3 * .11, reference = .036446362420311275),
    list(s = prior("uniform", list(-1, 2)), b_s = 3 * .12, reference = .11278578719472659)
  )
  for(case in cases){
    priors <- scale_mixture(prior("normal", list(.2, 1e-4)), prior("normal", list(3, case$b_s)), case$s)
    expect_equal(height(density_of(priors), .2), case$reference, tolerance = 1e-8)
  }
})

test_that("conditional-normal breakpoints keep their distance from bounds with infinite density", {

  # A breakpoint much closer to such a bound than the next breakpoint made
  # QUADPACK integrate its piece as if the singularity were at the breakpoint,
  # counting the mass next to the bound twice (2-8% too high); strongly
  # singular betas stopped with non-finite function values. References remove
  # the singularities: for gamma(shape, rate), u = x^(1 / shape) gives
  # g(u) du = rate^shape / Gamma(shape + 1) exp(-rate u) dx; for beta(a, b),
  # u = x^(1 / a) below 1 / 2 and 1 - u = y^(1 / b) above it; integrate() at
  # rel.tol 1e-12 with stats:: densities. They agree with the review's
  # parabolic-cylinder and mpmath values to the digits given.
  split_reference <- function(f, points){
    sum(vapply(seq_len(length(points) - 1L), function(i){
      stats::integrate(f, points[i], points[i + 1L], rel.tol = 1e-12,
                       subdivisions = 5000L)$value
    }, numeric(1)))
  }
  gamma_reference <- function(shape, rate, conditional, points){
    rate^shape / gamma(shape + 1) * split_reference(function(x){
      u <- x^(1 / shape)
      conditional(u) * exp(-rate * u)
    }, c(0, points^shape, Inf))
  }
  beta_reference <- function(a, b, conditional, points){
    edge <- c(0, 1e-6, 1e-3, .01, .1, .3, 1) * .5
    points <- points[points > 0 & points < 1]
    lower <- sort(unique(c(edge, points[points < .5])))
    upper <- sort(unique(c(edge, 1 - points[points > .5])))
    lower <- split_reference(function(x){
      u <- x^(1 / a)
      conditional(u) * (1 - u)^(b - 1)
    }, lower^a) / (a * beta(a, b))
    upper <- split_reference(function(y){
      distance <- y^(1 / b)
      conditional(1 - distance) * (1 - distance)^(a - 1)
    }, upper^b) / (b * beta(a, b))
    lower + upper
  }
  density <- function(priors, weights){
    .prior_linear_combination_density(priors, weights, n_grid = 4096)
  }
  height <- function(density, value){
    ordinate <- prior_density_ordinate(density, value)
    expect_identical(ordinate$method, "conditional_normal_mixture")
    expect_true(ordinate$provenance$integration$converged)
    as.numeric(.prior_linear_density_height(density, value))
  }

  # N(.3, 1) + gamma(.15, 1) at .3
  reference <- gamma_reference(.15, 1, function(u) stats::dnorm(-u), c(1e-3, .1, 1, 3, 10))
  expect_equal(reference, .3817084456, tolerance = 1e-9)
  convolution <- density(list(a = prior("normal", list(.3, 1)), b = prior("gamma", list(.15, 1))),
                         c(a = 1, b = 1))
  expect_equal(height(convolution, .3), reference, tolerance = 1e-8)

  # N(.3, .001) + gamma(.15, .1) at .3 - .001
  reference <- gamma_reference(.15, .1, function(u) stats::dnorm(-.001 - u, 0, .001),
                               c(1e-4, 1e-3, 3e-3, .01, .03, .1))
  expect_equal(reference, 58.15411, tolerance = 1e-6)
  convolution <- density(list(a = prior("normal", list(.3, .001)), b = prior("gamma", list(.15, .1))),
                         c(a = 1, b = 1))
  expect_equal(height(convolution, .299), reference, tolerance = 1e-8)

  # N(.3, .01) + .001 gamma(.1, .1) at .31: the Gaussian-peak point
  # (v - m) / w - s / w is a rounding residue of about 1e-14 above the bound
  reference <- gamma_reference(.1, .1, function(u) stats::dnorm(.01 - .001 * u, 0, .01),
                               c(1e-3, 1, 5, 10, 20, 40, 110, 300))
  expect_equal(reference, 25.6337125, tolerance = 1e-8)
  convolution <- density(list(a = prior("normal", list(.3, .01)), b = prior("gamma", list(.1, .1))),
                         c(a = 1, b = .001))
  expect_equal(height(convolution, .31), reference, tolerance = 1e-8)

  # scale mixture N(0, 1) + N(0, 1) * s with s ~ gamma(.15, 1) at 0
  reference <- gamma_reference(.15, 1, function(s) stats::dnorm(0, 0, sqrt(1 + s^2)),
                               c(1e-3, .1, 1, 3, 10, 30))
  expect_equal(reference, .3859880, tolerance = 1e-6)
  slope <- prior("normal", list(0, 1))
  attr(slope, "multiply_by") <- "s"
  mixture <- density(list(a = prior("normal", list(0, 1)), b = slope, s = prior("gamma", list(.15, 1))),
                     c(a = 1, b = 1))
  expect_equal(height(mixture, 0), reference, tolerance = 1e-8)

  # beta(.1, .1) and beta(.3, .3) plus N(.3, s), which stopped on non-finite
  # function values; digits are lost in 1 - u next to the upper bound (errors
  # up to about 1e-7), so the values are checked at the documented criterion
  tolerance <- .prior_linear_density_refinement_tolerance()
  for(shape in c(.1, .3)){
    for(sd in c(.001, .1, 1)){
      convolution <- density(list(a = prior("normal", list(.3, sd)), b = prior("beta", list(shape, shape))),
                             c(a = 1, b = 1))
      for(offset in c(0, .5, 1)){
        reference <- beta_reference(shape, shape, function(u) stats::dnorm(offset - u, 0, sd),
                                    offset + c(-10, -3, -1, 0, 1, 3, 10) * sd)
        expect_lt(abs(height(convolution, .3 + offset) - reference),
                  tolerance$relative * reference)
      }
    }
  }

  # A narrow Gaussian peak next to such a bound: its breakpoints (at least one
  # local SD from the bound) are kept by the spacing rule. Dropping them left
  # the peak inside the piece from the bound, which missed it: 6e-66 to 7e-45
  # instead of 20-30 reported as converged, or a zero-ordinate stop.
  # N(.3, sd) + gamma(shape, 1) at .3 + k * sd, as in the review's probe.
  # References: 30-digit mpmath tanh-sinh quadrature over dense breakpoints
  # (gamma density written from its formula); with sd = 1e-11 the value's
  # rounding error is 5e-6 of sd, so that case is checked at the criterion.
  cases <- list(
    list(shape = .8, sd = 1e-8, k = 0, reference = 19.963935864753457),
    list(shape = .8, sd = 1e-8, k = .3, reference = 23.795313625905310),
    list(shape = .8, sd = 1e-8, k = 1, reference = 29.555247422099176),
    list(shape = .8, sd = 1e-8, k = 3, reference = 27.884821065620117),
    list(shape = .3, sd = 1e-8, k = 0, reference = 183208.23150700132)
  )
  # the cases share their densities: one per shape and SD, built once (the
  # numerical grid of a convolution with a narrow Gaussian peak is the costly
  # part, and the ordinates read the same density at every k)
  convolutions <- list()
  for(case in cases){
    key <- paste(case$shape, case$sd)
    if(is.null(convolutions[[key]])){
      convolutions[[key]] <- density(
        list(a = prior("normal", list(.3, case$sd)), b = prior("gamma", list(case$shape, 1))),
        c(a = 1, b = 1)
      )
    }
    expect_equal(height(convolutions[[key]], .3 + case$k * case$sd), case$reference, tolerance = 1e-8)
  }
  convolution <- density(list(a = prior("normal", list(.3, 1e-11)), b = prior("gamma", list(.5, 1))),
                         c(a = 1, b = 1))
  reference <- 153441.73487990270
  expect_lt(abs(height(convolution, .3) - reference), tolerance$relative * reference)
})

test_that("conditional-normal breakpoints merge near-coincident points but never a Gaussian peak", {

  height <- function(priors, weights, value){
    density <- .prior_linear_combination_density(priors, weights, n_grid = 4096)
    ordinate <- prior_density_ordinate(density, value)
    expect_identical(ordinate$method, "conditional_normal_mixture")
    expect_true(ordinate$provenance$integration$converged)
    as.numeric(.prior_linear_density_height(density, value))
  }

  # A Gaussian-peak point a rounding error from a support bound left a piece a
  # few ulps wide, and QUADPACK stopped on roundoff. The value is the image of
  # the bound plus one Gaussian SD, as in the review's grid; the references
  # (integrate() at rel.tol 1e-12 with stats:: densities over the whole
  # support) agree with the review's to 1e-12.
  value <- .3 + .001 * 3 + 1
  reference <- stats::integrate(function(u){
    stats::dnorm(value - .3 - .001 * u) * stats::dgamma(u, 2, 1)
  }, 1, 3, rel.tol = 1e-12)$value / diff(stats::pgamma(c(1, 3), 2, 1))
  expect_equal(reference, .24169258799295, tolerance = 1e-12)
  priors <- list(a = prior("normal", list(.3, 1)),
                 b = prior("gamma", list(2, 1), list(lower = 1, upper = 3)))
  expect_equal(height(priors, c(a = 1, b = .001), value), reference, tolerance = 1e-8)

  value <- .3 + .001 * 1 - .01
  reference <- stats::integrate(function(u){
    stats::dnorm(value - .3 - .001 * u, 0, .01) * stats::dbeta(u, 2, 5)
  }, 0, 1, rel.tol = 1e-12)$value
  expect_equal(reference, 25.9220102711423, tolerance = 1e-12)
  priors <- list(a = prior("normal", list(.3, .01)), b = prior("beta", list(2, 5)))
  expect_equal(height(priors, c(a = 1, b = .001), value), reference, tolerance = 1e-8)

  # A Gaussian peak narrower than the merge width 1e-9 * max(1, |u|) keeps its
  # breakpoints: merging them left a peak shoulder at the end of a wide piece
  # (-15.9%, reported as converged). With SD s / |w| = 1e-10 the ordinate is
  # g(1) / |w| + O((s / w)^2) for the gamma(3, 2) density g.
  priors <- list(a = prior("normal", list(0, 1e-10)), b = prior("gamma", list(3, 2)))
  expect_equal(height(priors, c(a = 1, b = 1), 1), stats::dgamma(1, 3, 2), tolerance = 1e-6)
  priors <- list(a = prior("normal", list(0, 1e-7)), b = prior("gamma", list(3, 2)))
  expect_equal(height(priors, c(a = 1, b = 1e3), 1e3), stats::dgamma(1, 3, 2) / 1e3, tolerance = 1e-6)
})

test_that("lockstep mixture grids add the components' absolute changes", {

  # Two grid components whose refinements change in opposite directions: the
  # signed change of the mixture height is 0 at every refinement, the
  # weighted absolute changes are .01, .0099, .000099.
  sequences <- list(
    a = c(1, 1.01, 1.0001, 1.000001, 1.00000001),
    b = c(1, .99, .9999, .999999, .99999999)
  )
  grid <- function(name, level){
    structure(list(name = name, level = level, density = list(x = c(-10, 10))),
              class = "prior_linear_density")
  }
  testthat::local_mocked_bindings(
    .prior_linear_density_grid_height = function(x, value) sequences[[x$name]][x$level + 1L],
    .prior_linear_density_refinement = function(x) grid(x$name, x$level + 1L)
  )
  height <- .prior_linear_mixture_lockstep_height(list(
    list(weight = .5, method = "grid", density = grid("a", 0L)),
    list(weight = .5, method = "grid", density = grid("b", 0L))
  ), 0)
  evaluation <- attr(height, "adaptive_evaluation")
  expect_identical(evaluation$refinements, 3L)
  expect_equal(evaluation$absolute_change, .5 * (1.0001 - 1.000001) + .5 * (.999999 - .9999))
  expect_equal(as.numeric(height), 1)
})

test_that("grid refinement accepts small heights only within the relative criterion", {

  # Refinements of a far-tail height whose changes (1e-15) are far below an
  # absolute floor but 10% of the height: never converged. Relative changes
  # below 1e-4 converge, and an exactly zero height is kept.
  grid <- function(name, level){
    structure(list(name = name, level = level, density = list(x = c(-10, 10))),
              class = "prior_linear_density")
  }
  sequences <- list(
    tail     = 1e-14 * c(1, 1.1, 1.2, 1.3, 1.4),
    relative = 1e-14 * c(1, 1 + 2e-5, 1 + 3e-5, 1 + 3e-5, 1 + 3e-5),
    zero     = rep(0, 5)
  )
  testthat::local_mocked_bindings(
    .prior_linear_density_refinement = function(x) grid(x$name, x$level + 1L)
  )
  refine <- function(name){
    .prior_linear_density_refine_grids(
      list(grid(name, 0L)), 1,
      evaluate = function(density) sequences[[density$name]][density$level + 1L]
    )
  }
  expect_false(refine("tail")$converged)
  relative <- refine("relative")
  expect_true(relative$converged)
  expect_identical(relative$refinements, 1L)
  expect_equal(relative$error_bound, 1e-4 * 1e-14 * (1 + 2e-5))
  zero <- refine("zero")
  expect_true(zero$converged)
  expect_identical(zero$total, 0)
})

test_that("row and leaf conditional-normal ordinates each receive the full evaluation budget", {

  # Normal intercept + x * slope * sigma with sigma ~ half-normal. At 0 row r
  # has the closed-form ordinate exp(z) K0(z) / (2 pi |x_r|), z = 1 / (4 x_r^2)
  # (s = sinh(t) gives the K0 integral, https://dlmf.nist.gov/10.32.E9), and
  # the pooled rows are their average. The Gauss-Kronrod rules resolve these
  # smooth integrands to about 1e-10 relative; the 1e-4 acceptance gate is
  # QUADPACK's conservative error estimate.
  sigma <- prior("normal", list(0, 1), list(0, Inf))
  slope <- prior("normal", list(0, 1))
  attr(slope, "multiply_by") <- "sigma"
  priors <- list(mu_intercept = prior("normal", list(0, 1)), mu_x = slope, sigma = sigma)
  row_ordinate <- function(x){
    besselK(1 / (4 * x^2), 0, expon.scaled = TRUE) / (2 * pi * abs(x))
  }
  # a change-of-variable reference away from 0 (sigma = tan(angle))
  row_reference <- function(x, value){
    stats::integrate(function(angle){
      s <- tan(angle)
      stats::dnorm(value, sd = sqrt(1 + x^2 * s^2)) * 2 * stats::dnorm(s) / cos(angle)^2
    }, 0, pi / 2, rel.tol = 1e-12)$value
  }
  row_ordinate_record <- function(context, rows, value){
    .prior_density_ordinate_from_adaptive(
      list(kind = "density_context_rows",
           arguments = list(context = context, weights = rows)),
      value
    )
  }
  original <- .prior_conditional_normal_ordinate
  budgets <- evaluations <- numeric()
  testthat::local_mocked_bindings(
    .prior_conditional_normal_ordinate = function(spec, value, n_grid){
      result <- original(spec, value, n_grid)
      budgets <<- c(budgets, n_grid)
      evaluations <<- c(evaluations, result$provenance$integration$evaluations)
      result
    }
  )

  # 150 distinct covariate rows with the default marginal_posterior() budget
  budget <- 10000L
  x <- stats::qnorm(seq(.005, .995, length.out = 150L))
  rows <- cbind(mu_intercept = 1, mu_x = x, sigma = 0)
  context <- .prior_density_build_context(priors, names(priors), n_grid = budget)
  result <- row_ordinate_record(context, rows, 0)
  expect_identical(result$provenance$unique_rows, 150L)
  expect_equal(exp(result$log_density), mean(row_ordinate(x)), tolerance = 1e-8)
  expect_length(budgets, 150L)
  expect_true(all(budgets == budget))
  expect_true(all(evaluations <= budget))
  row_integration <- lapply(result$provenance$row_classifications, `[[`, "integration")
  expect_true(all(vapply(row_integration, `[[`, logical(1), "converged")))
  expect_true(all(vapply(row_integration, `[[`, numeric(1), "budget") == budget))
  integration <- .prior_density_ordinate_integration(result$provenance)
  expect_true(integration$converged)
  expect_identical(integration$budget, 150 * budget)
  expect_identical(integration$evaluations, sum(evaluations))

  shifted <- row_ordinate_record(context, rows, .3)
  expect_equal(exp(shifted$log_density),
               mean(vapply(x, row_reference, numeric(1), value = .3)),
               tolerance = 1e-8)

  # a spike-and-slab slope: each of the 60 rows has an exact spike leaf and a
  # slab leaf whose quadrature gets the full budget
  spike_slope <- prior_spike_and_slab(prior("normal", list(0, 1)))
  attr(spike_slope, "multiply_by") <- "sigma"
  spike_priors <- priors
  spike_priors$mu_x <- spike_slope
  x_60 <- stats::qnorm(seq(.01, .99, length.out = 60L))
  rows_60 <- cbind(mu_intercept = 1, mu_x = x_60, sigma = 0)
  spike_context <- .prior_density_build_context(spike_priors, names(spike_priors), n_grid = budget)
  budgets <- evaluations <- numeric()
  spike_result <- row_ordinate_record(spike_context, rows_60, 0)
  expect_equal(exp(spike_result$log_density),
               mean(.5 * row_ordinate(x_60) + .5 * stats::dnorm(0)),
               tolerance = 1e-8)
  expect_length(budgets, 60L)
  expect_true(all(budgets == budget))
  expect_true(.prior_density_ordinate_integration(spike_result$provenance)$converged)

  # the public density height no longer rejects the pooled rows
  density <- .prior_density_from_context_rows(
    .prior_density_build_context(priors, names(priors), n_grid = 512L),
    rows
  )
  height <- .prior_linear_density_height(density, 0)
  expect_equal(as.numeric(height), mean(row_ordinate(x)), tolerance = 1e-8)
  expect_true(attr(height, "numerical_diagnostics")$converged)
})

test_that("mixture prior ordinates evaluate every component exactly at a density jump", {

  # N(0.5, 1)T(0, Inf) jumps at 0; its ordinate there is the one-sided limit
  # inside the support. N(0, 1) + N(0.5, 1)T(0, Inf) has the closed form below
  # (complete the square in the convolution integral).
  truncated <- prior("normal", list(.5, 1), list(0, Inf))
  f_truncated <- function(v) ifelse(v >= 0, stats::dnorm(v, .5) / stats::pnorm(.5), 0)
  f_sum <- function(v){
    stats::dnorm(v, .5, sqrt(2)) * stats::pnorm((v + .5) / sqrt(2)) / stats::pnorm(.5)
  }
  expect_height <- function(density, reference){
    for(value in c(0, -.5, .05)){
      ordinate <- prior_density_ordinate(density, value)
      expect_identical(ordinate$behavior, "regular")
      expect_true(ordinate$exact)
      expect_equal(as.numeric(.prior_linear_density_height(density, value)),
                   reference(value), tolerance = 1e-10)
    }
  }
  mock_fit <- function(samples, prior_list){
    fit <- structure(
      list(mcmc = coda::mcmc.list(coda::mcmc(samples)), sample = nrow(samples),
           monitor = colnames(samples)),
      class = "BayesTools_fit"
    )
    attr(fit, "prior_list") <- prior_list
    fit <- attach_test_parameter_map(fit)
    fit
  }
  set.seed(71)
  n <- 200L
  data <- data.frame(t = factor(c("lo", "mid", "hi"), levels = c("lo", "mid", "hi")))

  # Model mixture (mix_posteriors): the reference level is N(0, 1) or the
  # truncated intercept; the 'mid' level adds a treatment level that is
  # truncated in the first model and fixed at 0 in the second.
  first <- JAGS_formula(~ 1 + t, "mu", data = data, prior_list = list(
    intercept = prior("normal", list(0, 1)),
    t = prior_factor("normal", list(.5, 1), list(0, Inf), contrast = "treatment")
  ))$prior_list
  second <- JAGS_formula(~ 1 + t, "mu", data = data, prior_list = list(
    intercept = truncated,
    t = prior_factor("point", list(location = 0), contrast = "treatment")
  ))$prior_list
  models <- list(
    list(fit = mock_fit(cbind(mu_intercept = stats::rnorm(n), "mu_t[1]" = rng(truncated, n),
                              "mu_t[2]" = rng(truncated, n)), first),
         marglik = bridgesampling_object(0), prior_weights = 1),
    list(fit = mock_fit(cbind(mu_intercept = rng(truncated, n), "mu_t[1]" = 0,
                              "mu_t[2]" = 0), second),
         marglik = bridgesampling_object(0), prior_weights = 1)
  )
  mixed <- mix_posteriors(models, parameters = c("mu_intercept", "mu_t"),
                          is_null_list = list(mu_intercept = c(FALSE, FALSE),
                                              mu_t = c(FALSE, FALSE)),
                          seed = 1, n_samples = n)
  levels <- marginal_posterior(mixed, "mu_t", formula = ~ 1 + t, prior_samples = TRUE)
  reference_level <- .bt_meta_get(levels[["lo"]], "prior_density")
  expect_equal(as.numeric(.prior_linear_density_height(reference_level, 0)),
               .5 * stats::dnorm(0) + .5 * stats::dnorm(0, .5) / stats::pnorm(.5),
               tolerance = 1e-10)
  expect_height(reference_level, function(v) .5 * stats::dnorm(v) + .5 * f_truncated(v))
  # the already exact per-model ordinates are unchanged
  expect_identical(
    vapply(prior_density_ordinate(reference_level, 0)$provenance$components,
           function(component) component$provenance$kind, character(1)),
    c("scalar_affine", "scalar_affine")
  )
  two_term <- .bt_meta_get(levels[["mid"]], "prior_density")
  expect_height(two_term, function(v) .5 * f_sum(v) + .5 * f_truncated(v))
  # the normal + truncated normal component is the closed-form convolution
  closed_form <- prior_density_ordinate(two_term, 0)$provenance$components[[1L]]$provenance
  expect_identical(closed_form$kind, "truncated_normal_convolution")
  expect_null(closed_form$integration)

  # Single fit (as_mixed_posteriors): mixture intercept and a spike-or-normal
  # slope; each indicator combination is its own component.
  single <- JAGS_formula(~ x, "mu", data = data.frame(x = c(-1, 0, 1)), prior_list = list(
    intercept = prior_mixture(list(prior("normal", list(0, 1)), truncated),
                              is_null = c(FALSE, FALSE)),
    x = prior_mixture(list(prior("spike", list(0)), prior("normal", list(0, 1))),
                      is_null = c(TRUE, FALSE))
  ))
  intercept_indicator <- sample(1:2, n, TRUE)
  slope_indicator <- sample(1:2, n, TRUE)
  fit <- coda::mcmc(cbind(
    mu_intercept = ifelse(intercept_indicator == 1L, stats::rnorm(n), rng(truncated, n)),
    mu_x = ifelse(slope_indicator == 1L, 0, stats::rnorm(n)),
    mu_intercept_indicator = intercept_indicator,
    mu_x_indicator = slope_indicator
  ))
  fit <- test_fit_from_chains(fit)
  attr(fit, "prior_list") <- single$prior_list
  fit <- attach_test_parameter_map(fit)
  single_mixed <- as_mixed_posteriors(fit, parameters = c("mu_intercept", "mu_x"))
  single_levels <- marginal_posterior(single_mixed, "mu_x", formula = ~ x, prior_samples = TRUE)
  expect_height(.bt_meta_get(single_levels[["1SD"]], "prior_density"), function(v){
    .25 * (stats::dnorm(v) + stats::dnorm(v, sd = sqrt(2)) + f_truncated(v) + f_sum(v))
  })
  expect_height(.bt_meta_get(single_levels[["0SD"]], "prior_density"), function(v){
    .5 * stats::dnorm(v) + .5 * f_truncated(v)
  })
  expect_identical(
    prior_density_ordinate(.bt_meta_get(single_levels[["0SD"]], "prior_density"), 0)$method,
    "scalar_affine"
  )

  # Conditional mixture: conditioning on the slope's alternative leaves the
  # N(0, 1) + N(0, 1) and truncated + N(0, 1) components.
  context <- .prior_density_build_context(single$prior_list, c("mu_intercept", "mu_x"),
                                          conditional = "mu_x", n_grid = 4096)
  expect_s3_class(context, "prior_density_conditional_context")
  expect_height(.prior_density_from_context(context, c(mu_intercept = 1, mu_x = 1)),
                function(v) .5 * stats::dnorm(v, sd = sqrt(2)) + .5 * f_sum(v))

  # Original-scale intercept under transform_scaled: b0 - (m / s) * b1 with the
  # intercept mixture above and a spike-and-slab standardized slope. Reference:
  # the four component densities, the bounded + normal one by a 1-D
  # convolution integral at rel.tol 1e-10.
  scaled <- JAGS_formula(~ x, "mu", data = data.frame(x = c(1, 2, 3.5, 4, 6, 8.5)), prior_list = list(
    intercept = prior_mixture(list(prior("normal", list(0, 1)), truncated),
                              is_null = c(FALSE, FALSE)),
    x = prior_spike_and_slab(prior("normal", list(0, 1)))
  ), formula_scale = list(x = TRUE))
  ratio <- scaled$formula_scale[["mu_x"]]$mean / scaled$formula_scale[["mu_x"]]$sd
  scaled_indicator <- sample(1:2, n, TRUE)
  slope_inclusion <- stats::rbinom(n, 1, .5)
  posterior <- cbind(
    mu_intercept = ifelse(scaled_indicator == 1L, stats::rnorm(n), rng(truncated, n)),
    mu_x = slope_inclusion * stats::rnorm(n),
    mu_intercept_indicator = scaled_indicator,
    mu_x_indicator = slope_inclusion
  )
  scaled_fit <- structure(
    list(mcmc = coda::mcmc.list(coda::mcmc(posterior)),
         monitor = colnames(posterior), sample = n),
    class = "BayesTools_fit"
  )
  attr(scaled_fit, "prior_list") <- scaled$prior_list
  attr(scaled_fit, "formula_design") <- list(mu = scaled$formula_design)
  attr(scaled_fit, "formula_scale") <- list(mu = scaled$formula_scale)
  scaled_fit <- attach_test_parameter_map(scaled_fit)
  scaled_fit <- .bt_attach_fit_contract(.bt_attach_draw_geometry(.bt_attach_parameter_map(scaled_fit)))
  scaled_mixed <- as_mixed_posteriors(scaled_fit, c("mu_intercept", "mu_x"),
                                      transform_scaled = TRUE, n_prior_samples = 2000)
  original_intercept <- marginal_posterior(scaled_mixed, "mu_intercept", use_formula = FALSE,
                                           prior_samples = TRUE)
  expect_equal(as.numeric(original_intercept),
               posterior[, "mu_intercept"] - ratio * posterior[, "mu_x"])
  expect_height(.bt_meta_get(original_intercept, "prior_density"), function(v){
    .25 * stats::dnorm(v) + .25 * stats::dnorm(v, sd = sqrt(1 + ratio^2)) +
      .25 * f_truncated(v) + .25 * stats::integrate(function(t){
        f_truncated(t) * stats::dnorm(v - t, sd = ratio)
      }, 0, Inf, rel.tol = 1e-10)$value
  })

  # Outside mixtures the same convolution uses the same closed form.
  plain <- .prior_linear_combination_density(
    list(a = prior("normal", list(0, 1)), b = truncated), c(a = 1, b = 1)
  )
  expect_identical(prior_density_ordinate(plain, .05)$method, "truncated_normal_convolution")
  expect_height(plain, f_sum)
})

test_that("mixture components without exact ordinates are refined on their own grids", {

  # An intercept mixture (N(0, 1) | T = N(0.5, 1)T(0, Inf)) and a treatment
  # mixture (0 | T for both coefficients). The densities of T, of T + T,
  # f2(v) = phi((v - 1) / sqrt(2)) (2 Phi(v / sqrt(2)) - 1) / (sqrt(2) Phi(0.5)^2),
  # and of N + T are closed forms; three-term sums by quadrature over f2.
  truncated <- prior("normal", list(.5, 1), list(0, Inf))
  f_truncated <- function(v) ifelse(v >= 0, stats::dnorm(v, .5) / stats::pnorm(.5), 0)
  f_sum <- function(v){
    stats::dnorm(v, .5, sqrt(2)) * stats::pnorm((v + .5) / sqrt(2)) / stats::pnorm(.5)
  }
  f_double <- function(v){
    ifelse(v > 0, stats::dnorm(v, 1, sqrt(2)) * (2 * stats::pnorm(v / sqrt(2)) - 1) /
             stats::pnorm(.5)^2, 0)
  }
  f_normal_double <- function(v){
    stats::integrate(function(u) stats::dnorm(v - u) * f_double(u), 0, Inf, rel.tol = 1e-12)$value
  }
  f_triple <- function(v){
    if(v <= 0) return(0)
    stats::integrate(function(u) f_truncated(u) * f_double(v - u), 0, v, rel.tol = 1e-12)$value
  }
  data <- data.frame(t = factor(c("lo", "mid", "hi"), levels = c("lo", "mid", "hi")))
  priors <- JAGS_formula(~ 1 + t, "mu", data = data, prior_list = list(
    intercept = prior_mixture(list(prior("normal", list(0, 1)), truncated),
                              is_null = c(FALSE, FALSE)),
    t = prior_mixture(list(prior_factor("point", list(location = 0), contrast = "treatment"),
                           prior_factor("normal", list(.5, 1), list(0, Inf), contrast = "treatment")),
                      is_null = c(TRUE, FALSE))
  ))$prior_list
  context <- .prior_density_build_context(priors, c("mu_intercept", "mu_t[1]", "mu_t[2]"),
                                          n_grid = 10000)

  # the level intercept + t[mid] has components N, N + T (Gaussian
  # convolution), T (jump at 0) and T + T (two-term convolution): every
  # component is structural, also at the jump and next to the T + T kink
  level <- .prior_density_from_context(context, c(mu_intercept = 1, "mu_t[1]" = 1, "mu_t[2]" = 0))
  for(value in c(-.05, -.01, 0, .05, 1)){
    height <- .prior_linear_density_height(level, value)
    expect_null(attr(height, "adaptive_evaluation"))
    expect_equal(as.numeric(height),
                 .25 * (stats::dnorm(value) + f_sum(value) + f_truncated(value) + f_double(value)),
                 tolerance = 1e-10)
  }

  # intercept + t[mid] + t[hi] has components N, N + T + T, T and T + T + T;
  # the three-term sums have no structural ordinate and are evaluated on
  # their own grids, refined in lockstep with the documented criterion on the
  # mixture height
  density <- .prior_density_from_context(context, c(mu_intercept = 1, "mu_t[1]" = 1, "mu_t[2]" = 1))
  reference <- function(v){
    .25 * (stats::dnorm(v) + f_normal_double(v) + f_truncated(v) + f_triple(v))
  }
  for(value in c(-.05, 0, .05, 1)){
    height <- .prior_linear_density_height(density, value)
    evaluation <- attr(height, "adaptive_evaluation")
    expect_true(evaluation$converged)
    # T + T + T is exactly zero below its support
    grids <- if(value < 0) 1L else 2L
    expect_identical(evaluation$components, grids)
    components <- attr(height, "component_heights")
    expect_identical(vapply(components, `[[`, character(1), "method"),
                     c("exact", "grid", "exact", if(value < 0) "exact" else "grid"))
    expect_equal(vapply(components, `[[`, numeric(1), "weight"), rep(.25, 4))
    expect_lte(abs(as.numeric(height) - reference(value)), evaluation$error_bound)
  }
})

test_that("model-averaged mean-difference coordinates are exact mixtures of their components", {

  # A RoBMA-style product-space factor prior: the mean-difference slab
  # mNormal(0, .35) and the spike at 0, each with probability 1/2. Every
  # coordinate of the slab is N(0, .35), so the combination with weights d is
  # N(0, .35 ||d||) in the slab and the atom at 0 in the spike: its continuous
  # density is .5 * dnorm(x, 0, .35 ||d||), also for a single coordinate (a
  # level whose mean-difference design row has one nonzero entry), which is
  # not a scalar term.
  data <- data.frame(g = factor(c("a", "b", "c"), levels = c("a", "b", "c")))
  priors <- JAGS_formula(~ 1 + g, "mu", data = data, prior_list = list(
    intercept = prior("normal", list(0, 1)),
    g = prior_mixture(list(prior_factor("mnormal", list(0, .35), contrast = "meandif"),
                           prior_factor("spike", list(0), contrast = "meandif")),
                      is_null = c(FALSE, TRUE))
  ))$prior_list
  context <- .prior_density_build_context(priors, c("mu_intercept", "mu_g[1]", "mu_g[2]"))
  design <- contr.meandif(3)
  weight_sets <- c(
    list(c("mu_g[1]" = 1), c("mu_g[2]" = 1), c("mu_g[2]" = -2)),
    lapply(1:3, function(level) c("mu_g[1]" = design[level, 1], "mu_g[2]" = design[level, 2]))
  )
  for(weights in weight_sets){
    density <- .prior_density_from_context(context, weights)
    sd <- .35 * sqrt(sum(weights^2))
    for(value in c(-.4, .1, 1)){
      ordinate <- prior_density_ordinate(density, value)
      expect_true(ordinate$exact)
      expect_identical(ordinate$behavior, "regular")
      expect_identical(ordinate$method, "finite_mixture")
      expect_equal(exp(ordinate$log_density), .5 * stats::dnorm(value, 0, sd), tolerance = 1e-14)
      expect_equal(as.numeric(.prior_linear_density_height(density, value)),
                   .5 * stats::dnorm(value, 0, sd), tolerance = 1e-14)
    }
    zero <- prior_density_ordinate(density, 0)
    expect_identical(zero$behavior, "point_mass")
    expect_equal(zero$point_mass, .5)
    expect_identical(zero$provenance$continuous_behavior, "regular")
    status <- prior_ordinate_status(density, c(0, .1))
    expect_identical(status$eligible, c(FALSE, TRUE))
    expect_identical(status$condition[[1L]], "BayesTools_point_mass_at_null")
    probability <- .hypothesis_prior_density_prob(
      density, hypothesis_parse("theta > 0.1")$statements[[1L]]$left, "theta"
    )
    expect_equal(as.numeric(probability), .5 * stats::pnorm(.1, 0, sd, lower.tail = FALSE),
                 tolerance = 1e-14)
  }
})

test_that("linear combinations of multivariate t priors are univariate t terms", {

  # A multivariate t vector prior X = mu 1 + z / sqrt(w), z ~ N(0, s^2 I),
  # w ~ Gamma(nu / 2, nu / 2) (the scale-matrix parameterization of the JAGS
  # emitter, checked below) has a'X ~ t(mu sum(a), s ||a||, nu). References:
  # the closed-form t density and distribution function (extraDistr), the
  # Cauchy and Gaussian-convolution integrals by integrate() at rel.tol 1e-12,
  # and a Monte Carlo sample of 1e6 draws of X built as the emitter builds it,
  # compared by bins and regions within 4 binomial standard errors. The bin
  # probability of an ordinate is Simpson's rule over the bin (width .1; its
  # error is below 1e-8, against standard errors above 5e-5). Before, every
  # such combination was a general convolution: 'unknown', with grid values
  # (region probabilities without a structural route).
  syntax <- .JAGS_prior.vector(prior("mt", list(location = 2, scale = .5, df = 3, K = 3)), "p")
  expect_match(syntax, "prior_par_s_p ~ dgamma(1.5, 1.5)", fixed = TRUE)
  expect_match(syntax, "prior_par2_p[i,i] <- 4", fixed = TRUE)
  expect_match(syntax, "p[i] <- prior_par_z_p[i]/sqrt(prior_par_s_p) + 2", fixed = TRUE)

  draw_mt <- function(n, K, location, scale, df){
    z <- matrix(stats::rnorm(n * K, 0, scale), nrow = n, ncol = K)
    location + z / sqrt(stats::rgamma(n, shape = df / 2, rate = df / 2))
  }
  region_probability <- function(density, lower, upper){
    .prior_linear_density_region_probability(density, list(
      intervals = .prior_region_intervals(lower, upper),
      indicator = function(values) values > lower & values < upper
    ))
  }
  continuous_density <- function(density, value){
    exp(prior_density_ordinate(density, value)$log_density)
  }
  integrate_pieces <- function(f, breaks){
    sum(vapply(seq_len(length(breaks) - 1L), function(i){
      stats::integrate(f, breaks[i], breaks[i + 1L], rel.tol = 1e-12)$value
    }, numeric(1)))
  }
  expect_monte_carlo <- function(density, draws, bins, regions, atom = 0){
    n <- length(draws)
    for(center in bins){
      edges <- center + c(-.05, 0, .05)
      heights <- vapply(edges, continuous_density, numeric(1), density = density)
      expected <- (heights[1L] + 4 * heights[2L] + heights[3L]) * .1 / 6
      observed <- mean(draws > edges[1L] & draws < edges[3L])
      expect_lte(abs(observed - expected), 4 * sqrt(expected * (1 - expected) / n))
    }
    for(lower in regions){
      expected <- as.numeric(region_probability(density, lower, Inf))
      observed <- mean(draws > lower)
      expect_lte(abs(observed - expected), 4 * sqrt(expected * (1 - expected) / n))
    }
  }

  data <- data.frame(g = factor(rep(letters[1:4], 3)), h = factor(rep(letters[1:3], each = 4)))
  columns <- c("mu_intercept", paste0("mu_g[", 1:3, "]"), paste0("mu_h[", 1:2, "]"))
  for(contrast in c("meandif", "orthonormal")){
    priors <- JAGS_formula(~ 1 + g + h, "mu", data = data, prior_list = list(
      intercept = prior("normal", list(0, 1)),
      g = prior_factor("mt", list(location = 0, scale = .5, df = 3), contrast = contrast),
      h = prior_factor("mcauchy", list(location = 0, scale = .25), contrast = contrast)
    ))$prior_list
    context <- .prior_density_build_context(priors, columns)
    design <- if(contrast == "meandif") contr.meandif(4) else contr.orthonormal(4)
    level <- function(i) stats::setNames(design[i, ], paste0("mu_g[", 1:3, "]"))
    weight_sets <- list(c("mu_g[2]" = 1), level(1), level(4), level(2) - level(3),
                        c("mu_g[1]" = .3, "mu_g[2]" = -.7, "mu_g[3]" = 2))
    # every check of the contrast is made; the failures are collected and
    # asserted once per contrast
    problems <- expectation_problems({
      for(weights in weight_sets){
        density <- .prior_density_from_context(context, weights)
        scale <- .5 * sqrt(sum(weights^2))
        for(value in c(-1.3, 0, .2, 25)){
          ordinate <- prior_density_ordinate(density, value)
          expect_true(ordinate$exact)
          expect_identical(ordinate$behavior, "regular")
          expect_identical(ordinate$method, "scalar_affine")
          expect_equal(ordinate$log_density,
                       extraDistr::dlst(value, df = 3, mu = 0, sigma = scale, log = TRUE),
                       tolerance = 1e-13)
        }
        record <- ordinate$provenance$multivariate_t[[1L]]
        expect_identical(record$parameter, "mu_g")
        expect_equal(record$weights, weights[weights != 0])
        expect_equal(record$t, c(location = 0, scale = scale, df = 3), tolerance = 1e-15)
        expect_equal(as.numeric(.prior_linear_density_height(density, .2)),
                     extraDistr::dlst(.2, df = 3, mu = 0, sigma = scale), tolerance = 1e-13)
        probability <- region_probability(density, -.4, .9)
        expect_identical(attr(probability, "numerical_diagnostics")$method, "exact")
        expect_equal(as.numeric(probability),
                     diff(extraDistr::plst(c(-.4, .9), df = 3, mu = 0, sigma = scale)),
                     tolerance = 1e-13)
        curve <- .prior_linear_density_to_plot_data(density, n_points = 51, x_range = c(-3, 3))$density
        expect_equal(curve$y, extraDistr::dlst(curve$x, df = 3, mu = 0, sigma = scale),
                     tolerance = 1e-13)
        expect_identical(prior_ordinate_status(density, .2)$eligible, TRUE)
      }

      # a Cauchy level (mcauchy, one degree of freedom) plus the normal
      # intercept is a Gaussian convolution, and a mt level plus a Cauchy level
      # a two-term convolution
      h_level <- stats::setNames(if(contrast == "meandif") contr.meandif(3)[1, ] else contr.orthonormal(3)[1, ],
                                 paste0("mu_h[", 1:2, "]"))
      h_scale <- .25 * sqrt(sum(h_level^2))
      combinations <- list(
        list(weights = c(mu_intercept = 1, h_level), method = "conditional_normal_mixture",
             reference = function(value){
               integrate_pieces(function(x) stats::dcauchy(x, 0, h_scale) * stats::dnorm(value - x),
                                c(-Inf, sort(c(0, value)), Inf))
             }),
        list(weights = c(level(1), h_level), method = "convolution",
             reference = function(value){
               integrate_pieces(function(x){
                 stats::dcauchy(x, 0, h_scale) *
                   extraDistr::dlst(value - x, df = 3, mu = 0, sigma = .5 * sqrt(sum(level(1)^2)))
               }, c(-Inf, sort(c(0, value)), Inf))
             })
      )
      for(combination in combinations){
        density <- .prior_density_from_context(context, combination$weights)
        for(value in c(-.8, .3, 4)){
          ordinate <- prior_density_ordinate(density, value)
          expect_true(ordinate$exact)
          expect_identical(ordinate$method, combination$method)
          expect_equal(exp(ordinate$log_density), combination$reference(value), tolerance = 1e-6)
        }
      }
    })
    expect_identical(problems, character(), info = contrast)
  }

  # a non-factor vector prior with a nonzero location: the location is
  # mu sum(a); two Cauchy vector terms sum to one Cauchy term; the zero
  # combination is the point at 0
  vector_priors <- list(p = prior("mt", list(location = 2, scale = .5, df = 5, K = 3)),
                        q = prior("mcauchy", list(location = -1, scale = .5, K = 2)),
                        r = prior("mcauchy", list(location = 1, scale = .25, K = 2)))
  weights <- c("p[1]" = .5, "p[2]" = 1, "p[3]" = -2)
  density <- .prior_linear_combination_density(vector_priors, weights)
  expect_equal(prior_density_ordinate(density, 1)$log_density,
               extraDistr::dlst(1, df = 5, mu = -1, sigma = .5 * sqrt(5.25), log = TRUE),
               tolerance = 1e-13)
  cauchy <- .prior_linear_combination_density(vector_priors, c("q[1]" = 1, "q[2]" = 1, "r[2]" = -2))
  ordinate <- prior_density_ordinate(cauchy, .5)
  expect_true(ordinate$exact)
  expect_identical(ordinate$method, "scalar_affine")
  expect_equal(exp(ordinate$log_density), stats::dcauchy(.5, -4, .5 * sqrt(2) + .5), tolerance = 1e-13)
  expect_length(ordinate$provenance$multivariate_t, 2L)
  zero <- prior_density_ordinate(.prior_linear_combination_density(vector_priors, c("p[1]" = 0)), 0)
  expect_identical(zero$behavior, "point_mass")
  expect_identical(zero$point_mass, 1)

  # a truncation set after construction (vector priors do not support one) is
  # not dropped: the group keeps the general route, as a truncated mnormal
  # keeps it (the untruncated t was exact at -1, outside the truncation)
  truncated <- vector_priors["p"]
  truncated$p$truncation <- list(lower = 0, upper = Inf)
  ordinate <- prior_density_ordinate(.prior_linear_combination_density(truncated, weights), -1)
  expect_false(ordinate$exact)
  expect_null(ordinate$provenance$multivariate_t)

  # a 'multiply_by' scale: the product of the t combination and the scale
  scaled <- vector_priors["p"]
  attr(scaled$p, "multiply_by") <- "s"
  scaled$s <- prior("lognormal", list(0, .5))
  product <- .prior_linear_combination_density(scaled, weights)
  for(value in c(-3, .5, 6)){
    ordinate <- prior_density_ordinate(product, value)
    expect_true(ordinate$exact)
    expect_identical(ordinate$method, "scale_mixture")
    reference <- integrate_pieces(function(s){
      extraDistr::dlst(value / s, df = 5, mu = -1, sigma = .5 * sqrt(5.25)) / s * stats::dlnorm(s, 0, .5)
    }, sort(unique(c(0, 1, abs(value), Inf))))
    expect_equal(exp(ordinate$log_density), reference, tolerance = 1e-6)
  }

  # Monte Carlo of the multivariate t: a level of a mt factor prior, the
  # normal intercept plus a contrast, and the mixture rule (a model-averaged
  # mixture with a spike, and a spike-and-slab with inclusion Beta(2, 3))
  set.seed(20260926)
  n <- 1e6
  x <- draw_mt(n, 3, 0, .5, 3)
  priors <- JAGS_formula(~ 1 + g, "mu", data = data, prior_list = list(
    intercept = prior("normal", list(0, 1)),
    g = prior_factor("mt", list(location = 0, scale = .5, df = 3), contrast = "meandif")
  ))$prior_list
  context <- .prior_density_build_context(priors, columns[1:4])
  design <- contr.meandif(4)
  expect_monte_carlo(.prior_density_from_context(context, stats::setNames(design[3, ], columns[2:4])),
                     draws = drop(x %*% design[3, ]), bins = c(-1.2, -.3, 0, .45, 1.6),
                     regions = c(-.9, .1, 2))
  contrast_weights <- design[1, ] - design[4, ]
  expect_monte_carlo(.prior_density_from_context(context, stats::setNames(c(1, contrast_weights), columns[1:4])),
                     draws = drop(x %*% contrast_weights) + stats::rnorm(n),
                     bins = c(-2.5, -.6, .1, 1.3), regions = c(-1.5, .4, 3))

  for(kind in c("mixture", "spike_and_slab")){
    slab <- prior_factor("mt", list(location = 0, scale = .5, df = 3), contrast = "orthonormal")
    g <- if(kind == "mixture"){
      prior_mixture(list(slab, prior_factor("spike", list(0), contrast = "orthonormal")),
                    is_null = c(FALSE, TRUE))
    }else{
      prior_spike_and_slab(slab, prior_inclusion = prior("beta", list(2, 3)))
    }
    inclusion <- if(kind == "mixture") .5 else .4
    priors <- JAGS_formula(~ 1 + g, "mu", data = data, prior_list = list(
      intercept = prior("normal", list(0, 1)), g = g
    ))$prior_list
    context <- .prior_density_build_context(priors, columns[1:4])
    weights <- contr.orthonormal(4)[2, ]
    density <- .prior_density_from_context(context, stats::setNames(weights, columns[2:4]))
    scale <- .5 * sqrt(sum(weights^2))
    ordinate <- prior_density_ordinate(density, .3)
    expect_true(ordinate$exact)
    expect_identical(ordinate$method, "finite_mixture")
    expect_equal(exp(ordinate$log_density),
                 inclusion * extraDistr::dlst(.3, df = 3, mu = 0, sigma = scale), tolerance = 1e-13)
    zero <- prior_density_ordinate(density, 0)
    expect_identical(zero$behavior, "point_mass")
    expect_equal(zero$point_mass, 1 - inclusion, tolerance = 1e-15)
    expect_identical(zero$provenance$continuous_behavior, "regular")
    draws <- drop(x %*% weights) * (stats::runif(n) < inclusion)
    expect_monte_carlo(density, draws, bins = c(-1.1, -.2, .35, 1.5), regions = c(-.7, .15, 1.8))
  }
})

test_that("FFT removed-mass diagnostics have probability units", {

  set.seed(135)
  a <- stats::runif(64)
  b <- stats::runif(64)
  a[1:40] <- 0
  b[25:64] <- 0
  a <- a / sum(a)
  b <- b / sum(b)
  distribution <- function(y, mass, scale){
    list(
      density = list(x = (seq_along(y) - 1) * scale,
                     y = y / scale, mass = mass),
      points = data.frame(x = 0, p = 1 - mass), n_grid = length(y)
    )
  }
  clipping <- function(scale, mass_a = 1, mass_b = 1){
    result <- .prior_linear_density_convolve(
      distribution(a, mass_a, scale), distribution(b, mass_b, scale),
      dx = scale
    )
    attr(result, "fft_clipping")[[1L]]
  }
  original <- clipping(1)
  rescaled <- clipping(16)
  mixed <- clipping(16, .5, .25)
  expect_gt(original$clipped_value_count, 0L)
  expect_identical(rescaled$clipped_value_count, original$clipped_value_count)
  expect_equal(rescaled$clipped_negative_mass / original$clipped_negative_mass, 1)
  expect_equal(mixed$clipped_negative_mass / rescaled$clipped_negative_mass, .125)
  expect_equal(mixed$continuous_component_mass, .125)
})

test_that("underflow cannot turn a continuous prior into zero density", {

  priors <- list(a = prior("normal", list(mean = 0, sd = 1e200)),
                 b = prior("normal", list(mean = 0, sd = 1e200)))
  # The convolution is a proper normal with a representable positive height;
  # its FFT product underflows before multiplication by the grid spacing.
  expect_gt(stats::dnorm(0, sd = sqrt(2) * 1e200), 0)
  expect_error(
    .prior_linear_combination_density(priors, c(a = 1, b = 1), n_grid = 256),
    paste0("Continuous prior density is unavailable because its numerical grid ",
           "has no finite positive mass. Rescale the modeled quantity and its ",
           "prior parameters before evaluating this density."),
    fixed = TRUE
  )
})

test_that("unrepresentable continuous grids cannot become atoms or non-finite densities", {

  normal <- prior("normal", list(mean = 1e20, sd = 1))
  expect_identical(prior_density_ordinate(normal, 1e20)$behavior, "regular")
  expect_error(
    .prior_linear_combination_density(list(a = normal), c(a = 1), n_grid = 256),
    paste0("Continuous prior density is unavailable because its numerical range ",
           "collapses to one representable value. Center or rescale the modeled ",
           "quantity and its prior parameters before evaluating this density."),
    fixed = TRUE
  )
  point <- .prior_linear_combination_density(
    list(a = prior("spike", list(location = 1e20))), c(a = 1), n_grid = 256
  )
  expect_equal(point$points, data.frame(x = 1e20, p = 1))

  narrow <- list(a = prior("normal", list(mean = 0, sd = 1e-200)),
                 b = prior("normal", list(mean = 0, sd = 1e-200)))
  expect_true(is.finite(stats::dnorm(0, sd = sqrt(2) * 1e-200)))
  expect_error(
    .prior_linear_combination_density(narrow, c(a = 1, b = 1), n_grid = 256),
    paste0("FFT prior convolution is unavailable because its numerical values ",
           "are non-finite. Rescale the modeled quantity and its prior parameters ",
           "before evaluating this density."),
    fixed = TRUE
  )
})

test_that("boundary-singular prior densities keep exact edge-cell masses", {

  # Shapes below one give an integrable infinite density at a support bound.
  # The bound knot carries the exact CDF mass of its grid cell. The relative
  # tolerance covers the grid renormalisation, which absorbs the O(sqrt(dx))
  # midpoint error of the neighbouring singular cells (about 1.2e-3 for
  # gamma(0.5, 1) on the default grid).
  singular <- list(
    list(prior = prior("beta", list(0.5, 0.5)), lower = TRUE, upper = TRUE),
    list(prior = prior("gamma", list(0.5, 1)), lower = TRUE, upper = FALSE),
    list(prior = prior("beta", list(2, 0.7)), lower = FALSE, upper = TRUE),
    list(prior = prior("beta", list(0.5, 1.5)), lower = TRUE, upper = FALSE)
  )
  for(case in singular){
    density <- .prior_linear_combination_density(list(p = case$prior), c(p = 1))
    x  <- density$density$x
    y  <- density$density$y
    dx <- x[2] - x[1]
    expect_true(all(is.finite(y)))
    if(case$lower){
      expect_equal(x[1], 0)
      expect_equal(y[1] * dx, cdf(case$prior, dx / 2), tolerance = 5e-3)
    }
    if(case$upper){
      expect_equal(x[length(x)], 1)
      expect_equal(y[length(y)] * dx, ccdf(case$prior, 1 - dx / 2), tolerance = 5e-3)
    }
    expect_equal(
      .prior_linear_density_height(density, .3),
      pdf(case$prior, .3)
    )

    sum_density <- .prior_linear_combination_density(
      list(p = case$prior, q = prior("normal", list(0, 1))),
      c(p = 1, q = 1)
    )
    expect_true(all(is.finite(sum_density$density$y)))
    context <- .prior_density_build_context(list(p = case$prior), "p")
    expect_s3_class(.prior_density_from_context(context, c(p = 1)), "prior_linear_density")
  }

  fit <- test_fit_from_chains(coda::mcmc(cbind(p = stats::qgamma(stats::ppoints(64), .5, 1))))
  attr(fit, "prior_list") <- list(p = prior("gamma", list(.5, 1)))
  fit <- attach_test_parameter_map(fit)
  fit <- .bt_attach_parameter_map(fit, monitor_names = "p")
  marginal <- marginal_posterior(
    as_mixed_posteriors(fit, "p"), "p", use_formula = FALSE,
    prior_samples = TRUE, n_samples = 128
  )
  expect_equal(
    .prior_linear_density_height(.bt_meta_get(marginal, "prior_density"), .5),
    stats::dgamma(.5, .5, 1)
  )
})

test_that("boundary-singular densities keep the bound knot when the grid ends one rounding error short", {

  # seq(0, 1, by = 1 / (n - 1)) stops at 1 - 2^-53 for n = 500 and 3000. The
  # knot next to the singular bound then kept a finite but huge ordinate
  # (about 3e7 for beta(.5, .5)) that took almost all of the grid mass after
  # normalisation (grid heights off by -96% to -100%); it now sits on the bound
  # and carries its cell mass. Reference: the prior density; 3e-3 covers the
  # grid renormalisation of the O(sqrt(dx)) neighbouring-cell error (observed
  # at most 1.4e-3 at n = 500).
  cases <- list(
    list(prior = prior("beta", list(.5, .5)), n_grid = 500L),
    list(prior = prior("beta", list(2, .7)),  n_grid = 3000L)
  )
  for(case in cases){
    expect_lt(max(seq(0, 1, by = 1 / (case$n_grid - 1L))), 1)
    density <- .prior_linear_combination_density(
      list(p = case$prior), c(p = 1), n_grid = case$n_grid
    )
    expect_true(all(is.finite(density$density$y)))
    for(value in c(.1, .5, .9)){
      expect_equal(.prior_linear_density_grid_height(density, value),
                   pdf(case$prior, value), tolerance = 3e-3)
    }
  }
})

test_that("exp_lin output transformations keep analytic limits at a zero source knot", {

  # y = 2 x^b: at the source knot x = 0 the density is f(0) / 2 for b = 1, zero
  # for 0 < b < 1, and the knot is dropped for b > 1 (singular) and b < 0
  # (image at infinity). Grid heights are compared with the analytic density
  # of the transformed half-normal / lognormal; 1e-3 covers the source-grid
  # normalisation (captured mass and Riemann versus trapezoid rule).
  half_normal <- prior("normal", list(0, 1), truncation = list(0, Inf))
  lognormal   <- prior("lognormal", list(0, 1))
  transformed <- function(source, b){
    .prior_linear_combination_density(
      list(mu = source), c(mu = 1), output_transformation = "exp_lin",
      output_transformation_arguments = list(a = log(2), b = b)
    )
  }
  height <- function(density, value){
    .prior_linear_density_grid_height(density, value)
  }
  exact <- function(density_x, value, b){
    source <- (value / 2)^(1 / b)
    density_x(source) / abs(2 * b * source^(b - 1))
  }
  half_normal_pdf <- function(x) 2 * stats::dnorm(x)

  identity_map <- transformed(half_normal, 1)
  expect_equal(identity_map$density$x[1], 0)
  expect_equal(height(identity_map, 0), stats::dnorm(0), tolerance = 1e-3)
  expect_equal(height(identity_map, 1), exact(half_normal_pdf, 1, 1), tolerance = 1e-3)

  root_map <- transformed(half_normal, .5)
  expect_equal(root_map$density$x[1], 0)
  expect_identical(root_map$density$y[1], 0)
  expect_equal(height(root_map, 1), exact(half_normal_pdf, 1, .5), tolerance = 1e-3)

  square_map <- transformed(half_normal, 2)
  expect_gt(square_map$density$x[1], 0)
  expect_equal(height(square_map, 1), exact(half_normal_pdf, 1, 2), tolerance = 1e-3)

  inverse_map <- transformed(half_normal, -1)
  expect_true(all(is.finite(inverse_map$density$x)))
  expect_equal(height(inverse_map, 1), exact(half_normal_pdf, 1, -1), tolerance = 1e-3)

  lognormal_map <- transformed(lognormal, 1)
  expect_identical(lognormal_map$density$y[1], 0)
  expect_equal(height(lognormal_map, 1), stats::dlnorm(.5) / 2, tolerance = 1e-3)

  # Saturating transformations of heavy-tailed priors omit the knots whose
  # transformed ordinate is not representable instead of failing.
  cauchy <- list(mu = prior("cauchy", list(0, .707)))
  expect_warning(tanh_map <- .prior_linear_combination_density(cauchy, c(mu = 1),
    output_transformation = "tanh"), class = "BayesTools_prior_curve_unavailable")
  expect_true(all(abs(tanh_map$density$x) <= 1))
  expect_true(all(is.finite(tanh_map$density$y)))
  exp_map <- .prior_linear_combination_density(cauchy, c(mu = 1),
                                              output_transformation = "exp")
  expect_true(all(is.finite(exp_map$density$x) & exp_map$density$x >= 0))
  expect_true(all(is.finite(exp_map$density$y)))
})

test_that("nonlinear output transformations keep dense knots of wide priors", {

  # Heights against the analytic lognormal / tanh-normal densities. The
  # source grid omits 1e-4 per tail and is renormalised, a relative bias of
  # about 2e-4; 1e-3 bounds it with margin.
  exp_map <- .prior_linear_combination_density(
    list(mu = prior("normal", list(0, 8))), c(mu = 1), output_transformation = "exp"
  )
  expect_equal(.prior_linear_density_grid_height(exp_map, 1),
               stats::dlnorm(1, 0, 8), tolerance = 1e-3)
  expect_equal(.prior_linear_density_grid_height(exp_map, 3),
               stats::dlnorm(3, 0, 8), tolerance = 1e-3)

  tanh_map <- .prior_linear_combination_density(
    list(mu = prior("normal", list(0, 4))), c(mu = 1), output_transformation = "tanh"
  )
  expect_equal(.prior_linear_density_grid_height(tanh_map, 0),
               stats::dnorm(0, 0, 4), tolerance = 1e-3)
  expect_equal(.prior_linear_density_grid_height(tanh_map, .5),
               stats::dnorm(atanh(.5), 0, 4) / (1 - .5^2), tolerance = 1e-3)
  expect_true(all(diff(tanh_map$density$x) > 0))
})

test_that("heavy-tailed combinations resolve their narrowest source and mixtures stay bounded", {

  # Normal-type combinations keep the default grid (the narrowest source
  # spans more than 64 of its knots per robust SD).
  normal_sum <- .prior_linear_combination_density(
    list(a = prior("normal", list(0, 1)), b = prior("normal", list(0, 1))),
    c(a = 1, b = 1)
  )
  expect_equal(diff(normal_sum$density$x[1:2]),
               diff(range(normal_sum$density$x)) / (length(normal_sum$density$x) - 1))
  expect_equal(diff(normal_sum$density$x[1:2]),
               2 * 2 * stats::qnorm(1 - 1e-4) / (4096 - 1), tolerance = 1e-10)

  # A Cauchy slab sets a range of about +/-2250; the N(0, .2) source is
  # resolved with at least 64 knots per SD (previously dx was about 1.1 and
  # the height 0.315). Reference: 0.5 phi(0; .2) + 0.5 (N(0, .2) * Cauchy)(0)
  # by quadrature; 1e-3 covers the omitted 1e-4 tails.
  slab <- prior_spike_and_slab(prior("cauchy", list(0, .707)),
                               prior_inclusion = prior("spike", list(.5)))
  reference <- .5 * stats::dnorm(0, 0, .2) + .5 * stats::integrate(
    function(t) stats::dnorm(t, 0, .2) * stats::dcauchy(t, 0, .707),
    -Inf, Inf, rel.tol = 1e-12
  )$value
  heavy <- .prior_linear_combination_density(
    list(a = prior("normal", list(0, .2)), b = slab), c(a = 1, b = 1)
  )
  expect_lte(diff(heavy$density$x[1:2]), .2 / 64)
  expect_equal(.prior_linear_density_grid_height(heavy, 0), reference, tolerance = 1e-3)

  # Refinement halves the source spacing and omits less tail probability, by
  # 10 when polynomial tails would more than double the range.
  # t3 + t30(0, .1) + t30(0, .1) converges to its nested-quadrature reference;
  # Cauchy combinations exceed the grid limit before converging and stop
  # loudly instead of reporting a height biased by their omitted tail mass.
  # (A normal term plus one other term is a Gaussian convolution and two
  # non-normal terms a two-term convolution, both evaluated by quadrature, so
  # these grid vehicles have three terms.) A spike-and-slab mixture is
  # evaluated per component (the slab component is a Gaussian convolution by
  # quadrature), so it matches the reference above.
  student <- .prior_linear_combination_density(
    list(a = prior("t", list(0, 1, 3)), b = prior("t", list(0, .1, 30)),
         c = prior("t", list(0, .1, 30))),
    c(a = 1, b = 1, c = 1)
  )
  student_height <- .prior_linear_density_height(student, 0)
  expect_true(isTRUE(attr(student_height, "adaptive_evaluation")$converged))
  narrow <- function(v) stats::dt(v / .1, 30) / .1
  narrow_sum <- function(u){
    vapply(u, function(value){
      stats::integrate(function(s) narrow(s) * narrow(value - s), -Inf, Inf, rel.tol = 1e-12)$value
    }, numeric(1))
  }
  expect_equal(
    as.numeric(student_height),
    stats::integrate(function(t) stats::dt(t, 3) * narrow_sum(-t), -Inf, Inf, rel.tol = 1e-10)$value,
    tolerance = 1e-4
  )
  cauchy_sum <- .prior_linear_combination_density(
    list(a = prior("t", list(0, .2, 30)), b = prior("cauchy", list(0, .707)),
         c = prior("t", list(0, .2, 30))),
    c(a = 1, b = 1, c = 1)
  )
  expect_error(
    .prior_linear_density_height(cauchy_sum, 0),
    "Adaptive prior-density evaluation did not converge within the documented grid-refinement error criterion.",
    fixed = TRUE
  )
  expect_equal(as.numeric(.prior_linear_density_height(heavy, 0)), reference, tolerance = 1e-8)

  # Density jumps and kinks (half-normal and uniform terms) converge once the
  # spacing strictly halves; references by quadrature over the closed-form
  # density of two half-normals, f2(x) = 4 phi(x / sqrt(2)) (2 Phi(x / sqrt(2))
  # - 1) / sqrt(2) on x > 0, and of two uniforms (triangular).
  half_normal <- prior("normal", list(0, 1), truncation = list(0, Inf))
  half_normal_sum <- function(x){
    ifelse(x > 0, 4 * stats::dnorm(x / sqrt(2)) * (2 * stats::pnorm(x / sqrt(2)) - 1) / sqrt(2), 0)
  }
  triangular <- function(x) ifelse(x < 0 | x > 2, 0, ifelse(x < 1, x, 2 - x))
  uniform_sum <- function(t) triangular(t) * stats::dt((-.2 - t) / .3, 30) / .3
  jumps <- list(
    list(priors = list(a = half_normal, b = half_normal, c = half_normal), value = 1.5,
         reference = stats::integrate(function(t) 2 * stats::dnorm(t) * half_normal_sum(1.5 - t),
                                      0, 1.5, rel.tol = 1e-12)$value),
    list(priors = list(a = half_normal, b = half_normal, c = prior("t", list(0, 1, 30))), value = -1,
         reference = stats::integrate(function(t) half_normal_sum(t) * stats::dt(-1 - t, 30),
                                      0, Inf, rel.tol = 1e-12)$value),
    list(priors = list(a = prior("uniform", list(0, 1)), b = prior("uniform", list(0, 1)),
                       c = prior("t", list(0, .3, 30))), value = -.2,
         reference = stats::integrate(uniform_sum, 0, 1, rel.tol = 1e-12)$value +
           stats::integrate(uniform_sum, 1, 2, rel.tol = 1e-12)$value)
  )
  for(jump in jumps){
    density <- .prior_linear_combination_density(jump$priors, c(a = 1, b = 1, c = 1))
    height  <- .prior_linear_density_height(density, jump$value)
    expect_true(isTRUE(attr(height, "adaptive_evaluation")$converged))
    expect_equal(as.numeric(height), jump$reference, tolerance = 1e-4)
  }

  # Mixing a narrow and a Cauchy model needs about 5e7 knots at the finest
  # spacing (previously 2.4 GB); it now stops before allocating.
  context <- .prior_density_build_context(
    list(mu = list(prior("normal", list(0, .05), prior_weights = 1),
                   prior("cauchy", list(0, .707), prior_weights = 1))),
    "mu"
  )
  expect_error(
    .prior_density_from_context(context, c(mu = 1)),
    "Mixed prior density is unavailable because its components have incompatible scales",
    fixed = TRUE
  )
})

test_that("mixture grids beyond the limit end adaptive refinement as non-convergence", {

  # The mixing guard is a grid-limit condition.
  empty <- data.frame(x = numeric(), p = numeric())
  narrow <- list(density = list(x = seq(-1e-3, 1e-3, length.out = 101), y = rep(500, 101), mass = 1),
                 points = empty, n_grid = 101L)
  wide <- list(density = list(x = seq(-50, 50, length.out = 101), y = rep(.01, 101), mass = 1),
               points = empty, n_grid = 101L)
  expect_error(
    .prior_linear_density_mix(list(narrow, wide), c(.5, .5), dx = 2e-5),
    class = "BayesTools_prior_grid_limit"
  )

  # The initial model mixture fits the grid (about 4.8e5 knots). After halving
  # the spacing each model stays below the limit, but their union at the finest
  # model spacing needs about 3.3e6 knots: refinement of the mixture grid (used
  # for prior probabilities without a structural representation) ends and is
  # reported as not converged, instead of failing with the mixing error meant
  # for incompatible scales in the requested density itself. The height is the
  # weighted sum of the models' own ordinates (both Gaussian convolutions) and
  # never refines the mixture grid; reference by quadrature. So is the region
  # probability (reference: 30-digit mpmath, see
  # test-hypothesis-prior-region-grid.R).
  context <- .prior_density_build_context(
    list(a = list(prior("normal", list(0, .01), prior_weights = 1),
                  prior("t", list(0, 1, 3), prior_weights = 1)),
         b = list(prior("gamma", list(3, 2), prior_weights = 1),
                  prior("normal", list(0, 1), prior_weights = 1))),
    c("a", "b")
  )
  density <- .prior_density_from_context(context, c(a = 1, b = 1))
  expect_lt(length(density$density$x), .prior_linear_density_max_grid())
  side <- hypothesis_parse("theta < .3")$statements[[1L]]$left
  expect_error(
    .hypothesis_prior_density_grid_prob(
      density, .hypothesis_simple_parameter_comparison(side, "theta"),
      .hypothesis_side_expression(side), "theta"
    ),
    "Adaptive prior-probability evaluation did not converge within the documented grid-refinement error criterion.",
    fixed = TRUE
  )
  expect_lt(abs(.hypothesis_prior_density_prob(density, side, "theta") -
                  .2993480255493350221), 1e-8)
  expect_equal(
    as.numeric(.prior_linear_density_height(density, .3)),
    .5 * stats::integrate(function(t) stats::dnorm(.3 - t, 0, .01) * stats::dgamma(t, 3, 2),
                          0, Inf, rel.tol = 1e-12)$value +
      .5 * stats::integrate(function(t) stats::dt(t, 3) * stats::dnorm(.3 - t),
                            -Inf, Inf, rel.tol = 1e-12)$value,
    tolerance = 1e-8
  )
})

test_that("linear group ranges accept omitted source transformations", {

  group <- list(prior = prior("normal", list(0, 1)), weights = c(mu = 1), indices = 1L)
  expect_equal(
    BayesTools:::.prior_linear_group_range(group, tail_prob = .001),
    stats::qnorm(c(.001, .999))
  )
})

test_that("adaptive ordinates stop when a halved grid spacing exceeds the grid limit", {

  density <- structure(
    list(density = list(x = c(-1, 1), y = c(1, 1), mass = 1), points = NULL),
    class = "prior_linear_density"
  )
  # (three terms: a normal plus one other term and two non-normal terms have
  # structural ordinates and would not reach the grid)
  attr(density, "adaptive_evaluation") <- list(
    kind = "linear_combination",
    arguments = list(prior_list = list(a = prior("t", list(0, 1, 30)),
                                       b = prior("uniform", list(0, 1)),
                                       c = prior("uniform", list(0, 1))),
                     weights = c(a = 1, b = 1, c = 1), n_grid = 4096, tail_prob = 1e-4)
  )
  attr(density, "grid_resolution") <- c(spacing = 1e-6, n_grid = 2097152)
  requested <- NULL
  testthat::local_mocked_bindings(
    .prior_linear_combination_density = function(prior_list, weights, n_grid, tail_prob,
                                                 grid_spacing, .record_evaluation){
      requested <<- c(tail_prob = tail_prob, grid_spacing = grid_spacing)
      stop(BayesTools:::.prior_linear_density_grid_limit_error(2, grid_spacing))
    },
    .package = "BayesTools"
  )
  expect_null(BayesTools:::.prior_linear_density_refinement(density))
  expect_equal(requested, c(tail_prob = 1e-7, grid_spacing = 5e-7))
  expect_error(
    BayesTools:::.prior_linear_density_height(density, 0),
    "Adaptive prior-density evaluation did not converge within the documented grid-refinement error criterion.",
    fixed = TRUE
  )
  side <- hypothesis_parse("theta < 0")$statements[[1L]]$left
  expect_error(
    BayesTools:::.hypothesis_prior_density_prob(density, side, "theta"),
    "Adaptive prior-probability evaluation did not converge within the documented grid-refinement error criterion.",
    fixed = TRUE
  )
})

test_that("linear density normalize warns only for large mass deviation", {

  quiet <- BayesTools:::.prior_linear_density_normalize(list(
    density = list(x = 0:1, y = c(1, 1), mass = 1 + 1e-8),
    points = NULL
  ), warn = TRUE)
  expect_equal(quiet$density$mass, 1, tolerance = 1e-12)

  # Intermediate partial masses stay quiet by default.
  expect_silent(
    BayesTools:::.prior_linear_density_normalize(list(
      density = list(x = 0:1, y = c(1, 1), mass = 0.5),
      points = NULL
    ))
  )

  expect_warning(
    noisy <- BayesTools:::.prior_linear_density_normalize(list(
      density = list(x = 0:1, y = c(1, 1), mass = 2.5),
      points = data.frame(x = 0.5, p = 0.5)
    ), warn = TRUE),
    "renormalizing to 1",
    fixed = TRUE
  )
  expect_equal(noisy$density$mass + sum(noisy$points$p), 1, tolerance = 1e-12)

  expect_error(
    BayesTools:::.prior_linear_density_normalize(list(
      density = list(x = 0:1, y = c(0, 0), mass = 0),
      points = NULL
    )),
    "zero total mass",
    fixed = TRUE
  )
})

test_that("linear prior density matches analytic normal sums", {

  density <- BayesTools:::.prior_linear_combination_density(
    prior_list = list(
      x = prior("normal", list(0, 1)),
      y = prior("normal", list(1, 2))
    ),
    weights = c(x = 2, y = -0.5),
    n_grid  = 1024
  )

  x <- density$density$x
  y <- density$density$y
  expected <- stats::dnorm(x, mean = -0.5, sd = sqrt(2^2 + 1^2))
  expected <- expected / (sum(expected) * (x[2] - x[1]))

  expect_equal(
    sum(abs(y - expected)) * (x[2] - x[1]),
    0,
    # the L1 distance of the 1024-point grid to the normalized density is
    # 5.4e-4
    tolerance = 2e-3
  )
  expect_equal(density$density$mass, 1, tolerance = 1e-8)
})

test_that("linear prior ordinates adapt across center and omitted tails", {

  density <- BayesTools:::.prior_linear_combination_density(
    prior_list = list(
      x = prior("normal", list(0, 1)),
      y = prior("normal", list(0, 1))
    ),
    weights   = c(x = 1, y = 1),
    n_grid    = 512,
    tail_prob = 1e-3
  )

  # A normal sum has an exact structural ordinate, which is returned directly
  # instead of refining the grid.
  skewed <- BayesTools:::.prior_linear_combination_density(
    prior_list = list(
      x = prior("t", list(0, 1, 30)),
      y = prior("gamma", list(3, 2)),
      z = prior("gamma", list(2, 2))
    ),
    weights   = c(x = 1, y = 1, z = 1),
    n_grid    = 512,
    tail_prob = 1e-3
  )
  # the two gamma terms sum to gamma(5, 2)
  skewed_reference <- function(value){
    stats::integrate(function(t) stats::dt(value - t, 30) * stats::dgamma(t, 5, 2),
                     0, Inf, rel.tol = 1e-12)$value
  }

  evaluate_density <- BayesTools:::.prior_linear_combination_density
  refinement_calls <- 0L
  testthat::local_mocked_bindings(
    .prior_linear_combination_density = function(...) {

      refinement_calls <<- refinement_calls + 1L
      evaluate_density(...)
    },
    .package = "BayesTools"
  )

  exact_center <- BayesTools:::.prior_linear_density_height(density, 0)
  exact_tail   <- BayesTools:::.prior_linear_density_height(density, 8)
  expect_identical(refinement_calls, 0L)
  expect_equal(exact_center, stats::dnorm(0, sd = sqrt(2)), tolerance = 1e-12)
  expect_equal(exact_tail, stats::dnorm(8, sd = sqrt(2)), tolerance = 1e-12)

  # A t30 plus two gamma terms has no structural ordinate and is refined (a
  # normal plus one other term would be a Gaussian convolution, two non-normal
  # terms a two-term convolution); the reference is the convolution integral.
  center <- BayesTools:::.prior_linear_density_height(skewed, 0)
  expect_identical(refinement_calls, 2L)
  # Each refinement halves the source spacing (2046 knots over [-3.39, 13.6]
  # initially) and omits 1000 times less tail probability.
  expect_equal(
    attr(center, "adaptive_evaluation")[c("n_grid", "tail_prob", "refinements")],
    list(n_grid = 32768L, tail_prob = 1e-9, refinements = 2L)
  )
  refinement_calls <- 0L
  tail <- BayesTools:::.prior_linear_density_height(skewed, 14)
  expect_gt(14, max(skewed$density$x))
  expect_identical(refinement_calls, 4L)
  expect_lt(
    abs(as.numeric(center) / skewed_reference(0) - 1),
    1e-4
  )
  expect_lt(
    abs(as.numeric(tail) / skewed_reference(14) - 1),
    1e-4
  )
  expect_true(isTRUE(attr(center, "adaptive_evaluation")$converged))
  expect_true(isTRUE(attr(tail, "adaptive_evaluation")$converged))
  expect_gt(attr(tail, "adaptive_evaluation")$refinements, 0)

  # The normal sum also has an exact region probability; its grid evaluation
  # (used for combinations without a structural representation) refines once.
  refinement_calls <- 0L
  side <- hypothesis_parse("theta < 0")$statements[[1L]]$left
  probability <- BayesTools:::.hypothesis_prior_density_prob(
    density, side, "theta"
  )
  expect_equal(probability, .5, tolerance = 1e-15)
  expect_identical(refinement_calls, 0L)
  probability <- BayesTools:::.hypothesis_prior_density_grid_prob(
    density, BayesTools:::.hypothesis_simple_parameter_comparison(side, "theta"),
    BayesTools:::.hypothesis_side_expression(side), "theta"
  )
  expect_lt(abs(probability / .5 - 1), 1e-4)
  expect_identical(refinement_calls, 1L)

  diagnostics <- attr(density, "numerical_diagnostics", exact = TRUE)
  expect_equal(diagnostics$tail_probability_per_source, 1e-3)
  expect_equal(
    diagnostics$intended_captured_probability_per_continuous_source,
    .998
  )
  expect_true(is.list(diagnostics$grid_normalization))
  expect_true(is.list(diagnostics$fft_clipping))
})

test_that("prior heights use exact ordinates at density jumps and zero outside support", {

  # Model-averaged prior with a component truncated at the null: the grid
  # cannot converge across the jump, the exact mixture ordinate is the
  # right-limit 0.5 phi(0) + 0.5 phi(0; .5, 1) / (1 - Phi(0; .5, 1)).
  prior_list <- list(mu = list(
    prior("normal", list(0, 1), prior_weights = 1),
    prior("normal", list(.5, 1), truncation = list(0, Inf), prior_weights = 1)
  ))
  context <- .prior_density_build_context(prior_list, "mu")
  mixture <- .prior_density_from_context(context, c(mu = 1))
  jump <- .5 * stats::dnorm(0) + .5 * stats::dnorm(0, .5, 1) / stats::pnorm(0, .5, 1, lower.tail = FALSE)
  expect_equal(.prior_linear_density_height(mixture, 0), jump, tolerance = 1e-12)
  expect_equal(exp(prior_density_ordinate(mixture, 0)$log_density), jump, tolerance = 1e-12)
  expect_equal(.prior_linear_density_height(mixture, -.3), .5 * stats::dnorm(-.3),
               tolerance = 1e-12)

  fit <- test_fit_from_chains(coda::mcmc(cbind(mu = stats::qnorm(stats::ppoints(64), .2, .5))))
  attr(fit, "prior_list") <- list(mu = prior("normal", list(0, 1)))
  fit <- attach_test_parameter_map(fit)
  fit <- .bt_attach_parameter_map(fit, monitor_names = "mu")
  posterior <- marginal_posterior(as_mixed_posteriors(fit, "mu"), "mu",
                                  use_formula = FALSE, prior_samples = TRUE,
                                  n_samples = 64)
  posterior <- .bt_meta_set(posterior, "prior_density", mixture)
  bf <- Savage_Dickey_BF(posterior, null_hypothesis = 0, silent = TRUE)
  expect_true(is.finite(bf) && bf > 0)

  # Outside the exactly known support the continuous height is zero, with or
  # without an exact structural ordinate.
  half_normal <- prior("normal", list(0, 1), truncation = list(0, Inf))
  shifted <- .prior_linear_combination_density(
    list(p = prior("point", list(.5)), a = half_normal), c(p = 1, a = 1)
  )
  expect_identical(.prior_linear_density_height(shifted, .4), 0)
  convolved <- .prior_linear_combination_density(
    list(a = half_normal, b = half_normal), c(a = 1, b = 1)
  )
  expect_identical(prior_density_ordinate(convolved, -1)$behavior, "zero")
  expect_identical(.prior_linear_density_height(convolved, -1), 0)
  convolved <- .prior_linear_combination_density(
    list(a = half_normal, b = half_normal, c = half_normal), c(a = 1, b = 1, c = 1)
  )
  expect_identical(prior_density_ordinate(convolved, -1)$behavior, "unknown")
  expect_identical(.prior_linear_density_height(convolved, -1), 0)
  transformed <- .prior_linear_combination_density(
    list(a = half_normal, b = half_normal), c(a = 1, b = 1),
    output_transformation = "exp"
  )
  expect_identical(.prior_linear_density_height(transformed, .5), 0)
  expect_identical(
    .prior_linear_density_support_hull(attr(transformed, "adaptive_evaluation")),
    c(1, Inf)
  )

  # An ordered term has no exactly known support here, so no zero is implied.
  ordered <- prior_ordered(prior("normal", list(0, 1)))
  attr(ordered, "levels") <- 3
  ordered <- .prior_ordered_default_bound(ordered, "mu_f")
  expect_null(.prior_linear_combination_support_hull(
    list(mu_intercept = half_normal, mu_f = ordered),
    c(mu_intercept = 1, "mu_f[1]" = 1)
  ))
})

test_that("linear prior density handles multiply_by products and point mass", {

  priors <- list(
    beta = prior_mixture(
      list(
        prior("spike", list(0), prior_weights = 1),
        prior("normal", list(0, 1), prior_weights = 1)
      ),
      is_null = c(TRUE, FALSE)
    ),
    sigma = prior("cauchy", list(0, 1), list(0, 5))
  )
  attr(priors$beta, "multiply_by") <- "sigma"

  density <- BayesTools:::.prior_linear_combination_density(
    prior_list = priors,
    weights    = c(beta = 1),
    n_grid     = 512
  )

  expect_equal(BayesTools:::.prior_linear_density_point_mass(density, 0), 0.5, tolerance = 1e-8)
  expect_gt(BayesTools:::.prior_linear_density_height(density, 0), 0)
})

test_that("a multiply_by scale with its own weight is rejected as dependent", {

  # x * sigma + sigma shares sigma between both terms (density at 1: 0.280 by
  # Monte Carlo); convolving them as independent gave 0.383.
  x <- prior("normal", list(0, 1))
  attr(x, "multiply_by") <- "sigma"
  priors <- list(x = x, sigma = prior("normal", list(0, 1), truncation = list(0, Inf)))
  expect_error(
    .prior_linear_combination_density(priors, c(x = 1, sigma = 1)),
    paste0("The prior density of this linear combination is unavailable because 'sigma' ",
           "enters it both as the 'multiply_by' scale of other coefficients and with its ",
           "own weight, which makes the terms dependent. Evaluate the terms separately."),
    fixed = TRUE
  )
  context <- .prior_density_build_context(priors, c("x", "sigma"))
  expect_error(.prior_density_from_context(context, c(x = 1, sigma = 1)),
               "enters it both as the 'multiply_by' scale", fixed = TRUE)

  # Each term alone keeps its density.
  expect_s3_class(.prior_linear_combination_density(priors, c(x = 1), n_grid = 256),
                  "prior_linear_density")
  expect_s3_class(.prior_linear_combination_density(priors, c(sigma = 1), n_grid = 256),
                  "prior_linear_density")
})

test_that("product densities count each mixed-measure component once", {

  make_dist <- function(inclusion){
    p <- prior_spike_and_slab(
      prior("normal", list(0, 1)),
      prior("spike", list(inclusion))
    )
    BayesTools:::.prior_linear_group_distribution(
      group = list(
        prior = p,
        weights = c(x = 1),
        indices = 1L
      ),
      dx = .02,
      tail_prob = 1e-4,
      source_transforms = c(x = NA_character_),
      n_grid = 256
    )
  }

  lhs <- make_dist(.5)
  rhs <- make_dist(.75)
  product <- BayesTools:::.prior_linear_density_product(
    lhs,
    rhs,
    n_grid = 256
  )

  expect_equal(
    BayesTools:::.prior_linear_density_point_mass(product, 0),
    1 - .5 * .75,
    tolerance = 1e-12
  )
  expect_equal(product$density$mass, .5 * .75, tolerance = 1e-12)

  scaled <- BayesTools:::.prior_linear_density_product(
    lhs,
    BayesTools:::.prior_linear_density_point(.25),
    n_grid = 256
  )
  expect_equal(
    BayesTools:::.prior_linear_density_point_mass(scaled, 0),
    .5,
    tolerance = 1e-12
  )
  expect_equal(scaled$density$mass, .5, tolerance = 1e-12)
})

test_that("linear prior density treats zero-weight combinations as point priors", {

  priors <- list(beta = prior("normal", list(0, 1)))

  empty_density <- BayesTools:::.prior_linear_combination_density(
    prior_list = priors,
    weights    = numeric(),
    n_grid     = 128
  )
  expect_equal(BayesTools:::.prior_linear_density_point_mass(empty_density, 0), 1)
  expect_null(empty_density$density)

  zero_density <- BayesTools:::.prior_linear_combination_density(
    prior_list = priors,
    weights    = c(beta = 0),
    n_grid     = 128
  )
  expect_equal(BayesTools:::.prior_linear_density_point_mass(zero_density, 0), 1)
  expect_null(zero_density$density)

  context <- BayesTools:::.prior_density_context(
    prior_list   = priors,
    column_names = "beta",
    n_grid       = 128
  )
  context_density <- BayesTools:::.prior_density_from_context(
    context,
    weights = c(beta = 0)
  )
  expect_equal(BayesTools:::.prior_linear_density_point_mass(context_density, 0), 1)
  expect_null(context_density$density)
})

test_that("linear prior density preserves every finite nonzero coefficient", {

  priors <- list(beta = prior("normal", list(0, 1)))
  tiny_weight <- .Machine$double.eps

  density <- BayesTools:::.prior_linear_combination_density(
    prior_list = priors,
    weights    = c(beta = tiny_weight),
    n_grid     = 256
  )

  expect_false(is.null(density$density))
  expect_equal(
    BayesTools:::.prior_linear_density_point_mass(density, 0),
    0
  )
  expect_equal(
    range(density$density$x) / tiny_weight,
    stats::qnorm(c(1e-4, 1 - 1e-4)),
    tolerance = 1e-8
  )

  support <- BayesTools:::.posterior_support_from_prior_list_weights(
    priors,
    c(beta = tiny_weight)
  )
  expect_equal(support$bounds, c(-Inf, Inf))
})


test_that("linear prior density rejects non-finite coefficient weights", {

  priors <- list(
    x = prior("normal", list(0, 1)),
    y = prior("normal", list(0, 1))
  )

  for(bad_weight in c(NA_real_, NaN)){
    expect_error(
      BayesTools:::.prior_linear_combination_density(
        prior_list = priors,
        weights    = c(x = 1, y = bad_weight),
        n_grid     = 128
      ),
      "The 'weights' argument cannot contain NA/NaN values.",
      fixed = TRUE
    )
  }

  for(bad_weight in c(Inf, -Inf)){
    expect_error(
      BayesTools:::.prior_linear_combination_density(
        prior_list = priors,
        weights    = c(x = 1, y = bad_weight),
        n_grid     = 128
      ),
      "The 'weights' argument must contain only finite values.",
      fixed = TRUE
    )
  }
})


test_that("linear prior density honors named scalar source transforms", {
  p <- prior("lognormal", list(0, 1))

  expect_equal(
    BayesTools:::.prior_linear_scalar_range(
      p,
      weight = 1,
      tail_prob = .025,
      source_transform = c(beta = "log")
    ),
    stats::qnorm(c(.025, .975)),
    tolerance = 1e-8
  )
})


test_that("row-wise prior densities mix row predictions, not averaged weights", {
  context <- BayesTools:::.prior_density_context(
    prior_list   = list(beta = prior("normal", list(0, 1))),
    column_names = "beta",
    n_grid       = 1024
  )

  row_density <- BayesTools:::.prior_density_from_context_rows(
    context,
    weights = matrix(c(1, 2), ncol = 1, dimnames = list(NULL, "beta"))
  )
  averaged_density <- BayesTools:::.prior_density_from_context(
    context,
    weights = c(beta = 1.5)
  )

  density_second_moment <- function(d){
    x <- d$density$x
    y <- d$density$y
    dx <- x[2] - x[1]
    sum(x^2 * y) * dx + sum(d$points$x^2 * d$points$p)
  }

  # the 1024-point grid truncated at the tails misses 0.3% of the second moment
  expect_equal(density_second_moment(row_density), mean(c(1^2, 2^2)), tolerance = .01)
  expect_equal(density_second_moment(averaged_density), 1.5^2, tolerance = .01)
})

test_that("row-wise prior densities transform the row mixture once", {

  context <- BayesTools:::.prior_density_context(
    prior_list   = list(mu_intercept = prior("normal", list(0, 1)),
                        mu_x         = prior("normal", list(0, 1))),
    column_names = c("mu_intercept", "mu_x"),
    n_grid       = 4096
  )
  weights <- rbind(c(mu_intercept = 1, mu_x = .5), c(mu_intercept = 1, mu_x = 2))
  sds <- sqrt(1 + weights[, "mu_x"]^2)

  # Rows are N(0, 1 + w^2) on the linear-predictor scale, so the transformed
  # mixture is an equal mixture of lognormal (exp) or tanh-normal densities.
  # The grid keeps the size of an untransformed row mixture (previously 25.7M
  # knots for two rows); 1e-3 covers the omitted 1e-4 source tails.
  exp_density <- BayesTools:::.prior_density_from_context_rows(
    context, weights, output_transformation = "exp"
  )
  expect_lte(length(exp_density$density$x), 2 * 4096)
  for(value in c(.5, 1, 2)){
    expect_equal(BayesTools:::.prior_linear_density_grid_height(exp_density, value),
                 mean(stats::dlnorm(value, 0, sds)), tolerance = 1e-3)
  }
  tanh_density <- BayesTools:::.prior_density_from_context_rows(
    context, weights, output_transformation = "tanh"
  )
  for(value in c(-.5, 0, .5)){
    expect_equal(BayesTools:::.prior_linear_density_grid_height(tanh_density, value),
                 mean(stats::dnorm(atanh(value), 0, sds)) / (1 - value^2),
                 tolerance = 1e-3)
  }

  symmetric <- rbind(c(mu_intercept = 1, mu_x = .5), c(mu_intercept = 1, mu_x = -.5))
  symmetric_density <- BayesTools:::.prior_density_from_context_rows(
    context, symmetric, output_transformation = "exp"
  )
  expect_lte(length(symmetric_density$density$x), 2 * 4096)
})

test_that("row-wise prior densities preserve bitwise-distinct design rows", {

  context <- BayesTools:::.prior_density_context(
    prior_list = list(beta = prior("point", list(location = 1))),
    column_names = "beta",
    n_grid = 64
  )
  nearby <- 1 + .Machine$double.eps
  density <- BayesTools:::.prior_density_from_context_rows(
    context,
    weights = matrix(
      c(1, nearby),
      ncol = 1,
      dimnames = list(NULL, "beta")
    )
  )

  expect_identical(density$points$x, c(1, nearby))
  expect_equal(density$points$p, c(.5, .5))
})

test_that("conditional log-intercept prior densities mix the conditioned models", {

  formula_scale <- list(mu = formula_scale_for_test(~ x, list(x = list(mean = 5, sd = 2))))
  attr(formula_scale$mu, "log_intercept") <- TRUE
  slab <- prior("normal", list(0, 1))
  prior_list <- list(
    mu_intercept = prior("lognormal", list(0, .5)),
    mu_x = prior_spike_and_slab(slab, prior_inclusion = prior("point", list(.5)))
  )
  columns <- c("mu_intercept", "mu_x")

  conditional <- .generate_transformed_prior_densities(
    prior_list, columns, formula_scale, conditional = "mu_x"
  )
  # Reference: the unconditional density of the prior list filtered to the
  # alternative (slab) component, computed through the unconditional bypass.
  filtered <- .generate_transformed_prior_densities(
    list(mu_intercept = prior_list$mu_intercept, mu_x = slab), columns, formula_scale
  )
  unconditional <- .generate_transformed_prior_densities(prior_list, columns, formula_scale)
  for(value in c(.5, 1, 1.5, 3)){
    expect_equal(
      .prior_linear_density_grid_height(conditional$mu_intercept, value),
      .prior_linear_density_grid_height(filtered$mu_intercept, value),
      tolerance = 1e-8
    )
    expect_equal(
      as.numeric(.prior_linear_density_height(conditional$mu_intercept, value)),
      as.numeric(.prior_linear_density_height(filtered$mu_intercept, value)),
      tolerance = 1e-8
    )
  }
  expect_false(isTRUE(all.equal(
    .prior_linear_density_grid_height(conditional$mu_intercept, 1),
    .prior_linear_density_grid_height(unconditional$mu_intercept, 1)
  )))

  # Public route: conditional unscaling of a log(intercept) fit.
  posterior <- cbind(
    mu_intercept   = stats::qlnorm(stats::ppoints(20), 0, .5),
    mu_x           = c(rep(0, 8), seq(.1, 1, length.out = 12)),
    mu_x_indicator = c(rep(0L, 8), rep(1L, 12))
  )
  fit <- test_fit_from_chains(coda::mcmc(posterior))
  attr(fit, "prior_list") <- prior_list
  attr(fit, "formula_scale") <- formula_scale
  fit <- attach_test_parameter_map(fit)
  fit <- .bt_attach_parameter_map(fit, monitor_names = colnames(posterior))
  mixed <- as_mixed_posteriors(fit, columns, conditional = "mu_x", transform_scaled = TRUE)
  expect_equal(
    as.numeric(.prior_linear_density_height(.bt_meta_get(mixed, "prior_densities")$mu_intercept, 1)),
    as.numeric(.prior_linear_density_height(filtered$mu_intercept, 1)),
    tolerance = 1e-8
  )
})

test_that("marginal posteriors of log-intercept unscaled intercepts use the log-scale combination", {

  # log(intercept) scaling: the unscaled intercept is
  # Y = exp(log(b0) - r b1) = b0 exp(-r b1), r = mean(x) / sd(x), with the
  # positive fitted intercept b0 ~ N(0, .5)T(0, Inf) and the standardized
  # slope b1 ~ N(0, 1). Its density is f(y) = int f_b0(y e^(r t)) e^(r t)
  # phi(t) dt; its log is linear in (log(b0), b1), so the prior density is the
  # exp of the log-scale combination, its support (0, Inf), and it is the
  # scale product of b0 and the lognormal exp(-r b1).
  formula <- ~ x
  attr(formula, "log(intercept)") <- TRUE
  scaled <- JAGS_formula(formula, "mu", data = data.frame(x = c(1, 2, 3.5, 4, 6, 8.5)), prior_list = list(
    intercept = prior("normal", list(0, .5), list(0, Inf)),
    x = prior("normal", list(0, 1))
  ), formula_scale = list(x = TRUE))
  ratio <- scaled$formula_scale[["mu_x"]]$mean / scaled$formula_scale[["mu_x"]]$sd
  set.seed(3)
  n <- 50L
  posterior <- cbind(mu_intercept = abs(stats::rnorm(n, .3, .1)), mu_x = stats::rnorm(n, .1, .2))
  scaled_fit <- structure(
    list(mcmc = coda::mcmc.list(coda::mcmc(posterior)),
         monitor = colnames(posterior), sample = n),
    class = "BayesTools_fit"
  )
  attr(scaled_fit, "prior_list") <- scaled$prior_list
  attr(scaled_fit, "formula_design") <- list(mu = scaled$formula_design)
  attr(scaled_fit, "formula_scale") <- list(mu = scaled$formula_scale)
  scaled_fit <- attach_test_parameter_map(scaled_fit)
  scaled_fit <- .bt_attach_fit_contract(.bt_attach_draw_geometry(.bt_attach_parameter_map(scaled_fit)))
  scaled_mixed <- as_mixed_posteriors(scaled_fit, c("mu_intercept", "mu_x"), transform_scaled = TRUE)

  reference <- function(y){
    stats::integrate(function(t){
      exp(log(2) + stats::dnorm(y * exp(ratio * t), 0, .5, log = TRUE) + ratio * t +
            stats::dnorm(t, log = TRUE))
    }, -Inf, Inf, rel.tol = 1e-12)$value
  }
  for(prior_samples in c(FALSE, TRUE)){
    intercept <- marginal_posterior(scaled_mixed, "mu_intercept", use_formula = FALSE,
                                    prior_samples = prior_samples)
    expect_equal(as.numeric(intercept),
                 posterior[, "mu_intercept"] * exp(-ratio * posterior[, "mu_x"]))
    support <- .bt_meta_get(intercept, "support")
    expect_identical(support$bounds, c(0, Inf))
    expect_true(support$exact)
  }
  density <- .bt_meta_get(intercept, "prior_density")
  expect_identical(
    .bt_meta_get(intercept, "linear_weights")[c("mu_intercept", "mu_x")],
    c(mu_intercept = 1, mu_x = 0)
  )
  # the scale product has exact ordinates and heights (point hypotheses are
  # eligible) and quadrature region probabilities
  for(value in c(.05, .5, 2)){
    ordinate <- prior_density_ordinate(density, value)
    expect_true(ordinate$exact)
    expect_identical(ordinate$method, "scale_mixture")
    expect_equal(exp(ordinate$log_density), reference(value), tolerance = 1e-10)
    expect_equal(as.numeric(.prior_linear_density_height(density, value)),
                 reference(value), tolerance = 1e-10)
  }
  expect_true(prior_ordinate_status(density, .5)$eligible)
  probability <- .hypothesis_prior_density_prob(
    density, hypothesis_parse("theta > 0.5")$statements[[1L]]$left, "theta"
  )
  expect_equal(as.numeric(probability), stats::integrate(function(t){
    2 * stats::pnorm(.5 * exp(ratio * t), 0, .5, lower.tail = FALSE) * stats::dnorm(t)
  }, -Inf, Inf, rel.tol = 1e-12)$value, tolerance = 1e-10)

  # the marginal of the linear predictor at x = 0 (log(Y)) on the original
  # scale: the log image of the scale product, with density f(e^z) e^z
  predictor <- marginal_posterior(scaled_mixed, "mu_intercept", formula = formula,
                                  prior_samples = TRUE)
  expect_equal(as.numeric(predictor[["intercept"]]), log(as.numeric(intercept)))
  predictor_density <- .bt_meta_get(predictor[["intercept"]], "prior_density")
  expect_true(prior_ordinate_status(predictor_density, -1)$eligible)
  for(value in c(-3, -1, .5)){
    ordinate <- prior_density_ordinate(predictor_density, value)
    expect_true(ordinate$exact)
    expect_equal(exp(ordinate$log_density), reference(exp(value)) * exp(value),
                 tolerance = 1e-10)
    expect_equal(as.numeric(.prior_linear_density_height(predictor_density, value)),
                 reference(exp(value)) * exp(value), tolerance = 1e-10)
  }
  predictor_probability <- .hypothesis_prior_density_prob(
    predictor_density, hypothesis_parse("theta > -0.7")$statements[[1L]]$left, "theta"
  )
  expect_equal(as.numeric(predictor_probability), stats::integrate(function(t){
    2 * stats::pnorm(exp(-.7) * exp(ratio * t), 0, .5, lower.tail = FALSE) * stats::dnorm(t)
  }, -Inf, Inf, rel.tol = 1e-12)$value, tolerance = 1e-10)
  # its support (the real line) and atoms (none) are declared from structure,
  # so Savage-Dickey runs: the exact prior ordinate (reference integral) over
  # the Gaussian kernel sum of the draws at the null (no support bound)
  level <- predictor[["intercept"]]
  expect_identical(.bt_meta_get(level, "support")$bounds, c(-Inf, Inf))
  expect_true(posterior_atoms_free(level))
  bf <- hypothesis_BF(level, hypothesis = "x = -1", parameter = "x")
  draws <- as.numeric(level)
  expect_equal(attr(bf, "raw_BF")[[1L]],
               reference(exp(-1)) * exp(-1) /
                 mean(stats::dnorm(-1, draws, stats::bw.nrd0(draws))),
               tolerance = 1e-9)
  # its exp (the predictor on the original scale) is the scale product again
  exp_predictor <- marginal_posterior(scaled_mixed, "mu_intercept", formula = formula,
                                      prior_samples = TRUE, transformation = "exp")
  exp_density <- .bt_meta_get(exp_predictor[["intercept"]], "prior_density")
  for(value in c(.05, .5, 2)){
    ordinate <- prior_density_ordinate(exp_density, value)
    expect_true(ordinate$exact)
    expect_equal(exp(ordinate$log_density), reference(value), tolerance = 1e-10)
  }
})

test_that("formula marginals of log-intercept combinations derive supports, components and atoms from structure", {

  # log(intercept) scaling with an intercept mixture of the point 1.5 and
  # N(1, .5)T(.5, 2), and a spike-and-slab standardized slope: on the
  # original (transform_scaled) scale the linear predictor at x is
  # log(b0) + k(x) b1, linear in (log(b0), b1). Independent derivation from
  # the priors: the component (point, spike) is the point log(1.5), the
  # component (truncated, spike) the interval [log(.5), log(2)], and the
  # components with the slab (k(x) != 0 at the three levels) the real line;
  # the atom log(1.5) has the draw frequency of (point, spike) as its mass.
  formula <- ~ x
  attr(formula, "log(intercept)") <- TRUE
  truncated <- prior("normal", list(1, .5), list(.5, 2))
  scaled <- JAGS_formula(formula, "mu", data = data.frame(x = c(1, 2, 3.5, 4, 6, 8.5)), prior_list = list(
    intercept = prior_mixture(list(prior("point", list(1.5)), truncated), is_null = c(FALSE, FALSE)),
    x = prior_spike_and_slab(prior("normal", list(0, 1)))
  ), formula_scale = list(x = TRUE))
  set.seed(5)
  n <- 200L
  intercept_indicator <- sample(1:2, n, TRUE)
  slope_inclusion <- stats::rbinom(n, 1, .5)
  posterior <- cbind(
    mu_intercept = ifelse(intercept_indicator == 1L, 1.5, rng(truncated, n)),
    mu_x = slope_inclusion * stats::rnorm(n),
    mu_intercept_indicator = intercept_indicator,
    mu_x_indicator = slope_inclusion
  )
  fit <- structure(
    list(mcmc = coda::mcmc.list(coda::mcmc(posterior)),
         monitor = colnames(posterior), sample = n),
    class = "BayesTools_fit"
  )
  attr(fit, "prior_list") <- scaled$prior_list
  attr(fit, "formula_design") <- list(mu = scaled$formula_design)
  attr(fit, "formula_scale") <- list(mu = scaled$formula_scale)
  fit <- attach_test_parameter_map(fit)
  fit <- .bt_attach_fit_contract(.bt_attach_draw_geometry(.bt_attach_parameter_map(fit)))
  mixed <- as_mixed_posteriors(fit, c("mu_intercept", "mu_x"), transform_scaled = TRUE)
  levels <- marginal_posterior(mixed, "mu_x", formula = formula, prior_samples = TRUE)

  # the slope's spike-and-slab components are c("alternative", "null")
  slab_first <- attr(scaled$prior_list$mu_x, "components")
  expect_identical(slab_first, c("alternative", "null"))
  expected_keys <- cbind(intercept_indicator, ifelse(slope_inclusion == 1L, 1L, 2L))
  expected_support <- function(key){
    if(key[[2L]] == 1L){
      return(list(bounds = c(-Inf, Inf), points = numeric(), type = "interval"))
    }
    if(key[[1L]] == 1L){
      return(list(bounds = rep(log(1.5), 2L), points = log(1.5), type = "points"))
    }
    list(bounds = log(c(.5, 2)), points = numeric(), type = "interval")
  }
  atom_mass <- mean(intercept_indicator == 1L & slope_inclusion == 0L)
  for(level in names(levels)){
    marginal <- levels[[level]]
    support <- .bt_meta_get(marginal, "support")
    expect_identical(support$bounds, c(-Inf, Inf))
    expect_equal(support$points, log(1.5))
    expect_identical(support$type, "mixed")
    expect_true(support$exact)

    atoms <- .bt_meta_get(marginal, "atoms")
    expect_true(atoms$declared)
    expect_equal(as.numeric(atoms$locations), log(1.5))
    expect_equal(atoms$mass, atom_mass)

    components <- .bt_meta_get(marginal, "components")
    keys <- unname(components$keys[components$index, , drop = FALSE])
    expect_equal(keys, unname(expected_keys), ignore_attr = TRUE)
    for(key_i in seq_len(nrow(components$keys))){
      expected <- expected_support(components$keys[key_i, ])
      observed <- components$supports[[key_i]]
      expect_equal(observed$bounds, expected$bounds)
      expect_equal(observed$points, expected$points)
      expect_identical(observed$type, expected$type)
      expect_true(observed$exact)
    }
  }
})

test_that("plot_transformed_prior exposes transformed prior plotting as a public wrapper", {

  prior_list <- list(
    mu_intercept = prior("normal", list(0, 1)),
    mu_x = prior_mixture(
      list(
        prior("spike", list(0), prior_weights = 1),
        prior("normal", list(1, .25), prior_weights = 3)
      ),
      is_null = c(TRUE, FALSE)
    )
  )
  formula_scale <- list(mu = formula_scale_for_test(~ x, list(x = list(mean = 5, sd = 2))))
  attr(formula_scale$mu, "log_intercept") <- FALSE

  law <- transformed_prior_density(prior_list, names(prior_list), formula_scale, "mu_x",
                                   omit_identity = TRUE)
  expect_s3_class(law, "prior_linear_density")
  expect_identical(attr(law, "formula_coefficient_target"), "mu_x")
  expect_equal(attr(law, "formula_coefficient_transform")$matrix["mu_x", c("mu_intercept", "mu_x")],
               c(mu_intercept = 0, mu_x = .5))
  expect_equal(law$points, data.frame(x = 0, p = .25))
  expect_equal(exp(prior_density_ordinate(law, .5)$log_density), .75 * stats::dnorm(.5, .5, .125))
  expect_null(transformed_prior_density(prior_list, names(prior_list), parameter = "mu_x",
                                        omit_identity = TRUE))
  identity <- transformed_prior_density(prior_list, names(prior_list), parameter = "mu_x")
  expect_equal(exp(prior_density_ordinate(identity, 1)$log_density), .75 * stats::dnorm(1, 1, .25))

  plot <- plot_transformed_prior(
    prior_list    = prior_list,
    column_names  = c("mu_intercept", "mu_x"),
    formula_scale = formula_scale,
    parameter     = "mu_x",
    n_points      = 128,
    plot_type     = "ggplot",
    par_name      = "x"
  )

  expect_s3_class(plot, "ggplot")
  expect_true(any(vapply(plot$layers, function(layer) inherits(layer$geom, "GeomLine"), logical(1))))
  expect_true(any(vapply(plot$layers, function(layer) inherits(layer$geom, "GeomSegment"), logical(1))))

  device_file <- tempfile(fileext = ".pdf")
  grDevices::pdf(device_file)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_silent(plot_transformed_prior(
    prior_list    = prior_list,
    column_names  = c("mu_intercept", "mu_x"),
    formula_scale = formula_scale,
    parameter     = "mu_x",
    n_points      = 64,
    plot_type     = "base"
  ))
})

test_that("plot_transformed_prior returns NULL only for untransformed identity parameters", {

  prior_list <- list(
    mu_intercept = prior("normal", list(0, 1)),
    mu_x         = prior("normal", list(0, 1))
  )

  expect_null(plot_transformed_prior(
    prior_list   = prior_list,
    column_names = c("mu_intercept", "mu_x"),
    parameter    = "mu_x",
    plot_type    = "ggplot"
  ))

  transformed_plot <- plot_transformed_prior(
    prior_list     = prior_list,
    column_names   = c("mu_intercept", "mu_x"),
    parameter      = "mu_x",
    transformation = "exp",
    x_range        = c(-2, 2),
    n_points       = 64,
    plot_type      = "ggplot"
  )

  expect_s3_class(transformed_plot, "ggplot")
  expect_error(
    plot_transformed_prior(
      prior_list   = prior_list,
      column_names = c("mu_intercept", "mu_x"),
      parameter    = "mu_z"
    ),
    "Parameter 'mu_z' was not found in 'column_names'.",
    fixed = TRUE
  )

  # a coefficient of the fitted space without a prior is refused, not NULL
  expect_error(
    transformed_prior_density(prior_list, c(names(prior_list), "mu_z"),
                              parameter = "mu_z", omit_identity = TRUE),
    "has no prior for it", fixed = TRUE
  )
  expect_error(
    plot_transformed_prior(
      prior_list     = prior_list,
      column_names   = c("mu_intercept", "mu_x", "mu_z"),
      parameter      = "mu_z",
      transformation = "exp",
      plot_type      = "ggplot"
    ),
    "The prior density of 'mu_z' is unavailable: 'prior_list' has no prior for it.",
    fixed = TRUE
  )
})

test_that("plot_transformed_prior draws raw coefficients without multiply_by", {

  # the monitored slope is its own N(0, 1) prior; multiply_by = "sigma" scales
  # only the linear predictor
  x_prior <- prior("normal", list(0, 1))
  attr(x_prior, "multiply_by") <- "sigma"
  prior_list <- list(
    mu_intercept = prior("normal", list(0, 1)),
    mu_x         = x_prior,
    sigma        = prior("lognormal", list(0, .5))
  )
  formula_scale <- list(mu = formula_scale_for_test(~ x, list(x = list(mean = 3, sd = 2))))
  attr(formula_scale$mu, "log_intercept") <- FALSE
  columns <- c("mu_intercept", "mu_x", "sigma")

  # original-scale raw slope b / s ~ N(0, 1 / s); raw intercept
  # b0 - (m / s) b ~ N(0, sqrt(1 + (m / s)^2))
  expected <- list(
    mu_x         = function(x) stats::dnorm(x, 0, 1 / 2),
    mu_intercept = function(x) stats::dnorm(x, 0, sqrt(1 + (3 / 2)^2))
  )
  densities <- .generate_transformed_prior_densities(prior_list, columns, formula_scale)
  for(parameter in names(expected)){
    for(value in c(0, .3, 1)){
      expect_equal(
        as.numeric(.prior_linear_density_height(densities[[parameter]], value)),
        expected[[parameter]](value),
        tolerance = 1e-6
      )
    }
    # plotted grid values; 1e-3 covers the display interpolation (~1e-4)
    plot <- plot_transformed_prior(
      prior_list, columns, formula_scale, parameter,
      n_points = 101, plot_type = "ggplot"
    )
    line <- ggplot2::ggplot_build(plot)$data[[1]]
    expect_lt(max(abs(line$y - expected[[parameter]](line$x))), 1e-3)
  }
})

test_that("plotted prior densities evaluate the exact route at every plotted value", {

  # References: closed forms (normal sum, skew-normal sum of a normal and a
  # half-normal, lognormal image) and integrate() at rel.tol 1e-12. The
  # interpolated grid was 8% low at 5 in the normal-sum tail (its sources are
  # truncated at 1e-4 per tail), 6.8% low at the peak of a conditional-normal
  # curve, and 43% off next to a row-mixture jump.
  plotted <- function(density, x_range, n_points = 101){
    .prior_linear_density_to_plot_data(density, n_points = n_points, x_range = x_range)$density
  }
  normal_sum <- .prior_linear_combination_density(
    list(a = prior("normal", list(0, 1)), b = prior("normal", list(0, 1))), c(a = 1, b = 1)
  )
  curve <- plotted(normal_sum, c(-5, 5))
  expect_equal(curve$y, stats::dnorm(curve$x, 0, sqrt(2)), tolerance = 1e-14)

  half_normal <- prior("normal", list(0, 1), list(0, Inf))
  skewed <- .prior_linear_combination_density(
    list(a = prior("normal", list(0, .1)), b = half_normal), c(a = 1, b = 1)
  )
  curve <- plotted(skewed, c(-.5, 3))
  expect_equal(curve$y, 2 * stats::dnorm(curve$x, 0, sqrt(1.01)) * stats::pnorm(10 * curve$x / sqrt(1.01)),
               tolerance = 1e-10)

  slope <- prior("normal", list(0, 1))
  attr(slope, "multiply_by") <- "s"
  mixture <- .prior_linear_combination_density(
    list(a = prior("normal", list(0, 1)), b = slope, s = prior("lognormal", list(0, 1))), c(a = 1, b = 1)
  )
  curve <- plotted(mixture, c(-4, 4), n_points = 21)
  reference <- vapply(curve$x, function(value){
    sum(vapply(list(c(0, 1), c(1, Inf)), function(piece){
      stats::integrate(function(s) stats::dnorm(value, 0, sqrt(1 + s^2)) * stats::dlnorm(s),
                       piece[1L], piece[2L], rel.tol = 1e-12)$value
    }, numeric(1)))
  }, numeric(1))
  expect_equal(curve$y, reference, tolerance = 1e-8)

  context <- .prior_density_context(list(a = half_normal, b = prior("normal", list(0, 1))), c("a", "b"))
  rows <- .prior_density_from_context_rows(context, rbind(c(a = 1, b = 0), c(a = 1, b = 1)))
  curve <- plotted(rows, c(-2, 3))
  expect_equal(curve$y, .5 * ifelse(curve$x >= 0, 2 * stats::dnorm(curve$x), 0) +
                 .5 * stats::dnorm(curve$x, 0, sqrt(2)) * 2 * stats::pnorm(curve$x / sqrt(2)),
               tolerance = 1e-12)

  transformed <- .prior_linear_combination_density(
    list(a = prior("normal", list(0, 1)), b = prior("normal", list(0, 1))), c(a = 1, b = 1),
    output_transformation = "exp"
  )
  curve <- plotted(transformed, c(.01, 5))
  expect_equal(curve$y, stats::dlnorm(curve$x, 0, sqrt(2)), tolerance = 1e-12)
})

test_that("plotted quadrature routes share one batched quadrature on a bounded display grid", {

  # A route with quadrature leaves is plotted on at most 200 equally spaced
  # values plus the values it must include, and all regular values share one
  # batched quadrature: no per-value QUADPACK piece is integrated (the
  # per-value quadrature at each of 1000 values took 1-3.5 s per overlay).
  # References: integrate() at rel.tol 1e-12 and closed forms; the batched
  # quadrature's relative tolerance is 1e-8.
  pieces <- 0L
  piece <- .prior_conditional_normal_piece
  local_mocked_bindings(.prior_conditional_normal_piece = function(...){
    pieces <<- pieces + 1L
    piece(...)
  })

  # the transform-scaled intercept of a t-slab coefficient: N(0, 1) + 2.5 T,
  # T ~ t(0, .5, 3), a Gaussian convolution with its peak at the offset 0
  convolution <- .prior_linear_combination_density(
    list(a = prior("normal", list(0, 1)), b = prior("t", list(0, .5, 3))), c(a = 1, b = 2.5)
  )
  curve <- .prior_linear_density_to_plot_data(convolution, x_range = c(-8, 8))$density
  expect_lte(length(curve$x), 200L)
  expect_true(0 %in% curve$x)
  expect_lte(abs(curve$x[which.max(curve$y)]), 16 * .Machine$double.eps * max(abs(curve$x)))
  reference <- vapply(curve$x, function(value){
    stats::integrate(function(u) stats::dnorm(value - 2.5 * u) * stats::dt(u / .5, 3) / .5,
                     -Inf, Inf, rel.tol = 1e-12)$value
  }, numeric(1))
  expect_equal(curve$y, reference, tolerance = 1e-8)

  # a mixture with an atom at 1, a jump at 1.5 (a t(0, .5, 3) term truncated
  # to [.5, Inf) next to the spike) and a Gaussian convolution
  a <- prior_mixture(list(prior("spike", list(1), prior_weights = 1),
                          prior("normal", list(1, .3), prior_weights = 1)), is_null = c(TRUE, FALSE))
  b <- prior_mixture(list(prior("spike", list(0), prior_weights = 1),
                          prior("t", list(0, .5, 3), list(.5, Inf), prior_weights = 1)),
                     is_null = c(TRUE, FALSE))
  mixture <- .prior_linear_combination_density(list(a = a, b = b), c(a = 1, b = 1))
  plot_data <- .prior_linear_density_to_plot_data(mixture, x_range = c(-1, 4))
  curve <- plot_data$density
  expect_lte(length(curve$x), 205L)
  jump_delta <- 1e-6 * 5
  expect_true(all(c(1, 1.5, 1.5 - jump_delta) %in% curve$x))
  # 1.5 is a lower bound whose plotted value is the limit inside the support,
  # so a value just inside it would repeat that value
  expect_false((1.5 + jump_delta) %in% curve$x)
  expect_equal(plot_data$points1$x, 1)
  expect_equal(plot_data$points1$y, .25)
  truncated_t <- function(u){
    ifelse(u >= .5, stats::dt(u / .5, 3) / .5 / stats::pt(1, 3, lower.tail = FALSE), 0)
  }
  reference <- vapply(curve$x, function(value){
    convolution <- stats::integrate(function(u) stats::dnorm(value - u, 1, .3) * truncated_t(u),
                                    .5, Inf, rel.tol = 1e-12)$value
    .25 * truncated_t(value - 1) + .25 * stats::dnorm(value, 1, .3) + .25 * convolution
  }, numeric(1))
  expect_equal(curve$y, reference, tolerance = 1e-8)

  # a peak off every structural point: N(0, 1) + G, G ~ gamma(3, 1); the vertex
  # of the parabola through the largest plotted value and its neighbours is
  # plotted, so the plotted maximum is the density's maximum (optimize() at
  # tol 1e-10 over the reference) to 1e-7
  skewed <- .prior_linear_combination_density(
    list(a = prior("normal", list(0, 1)), b = prior("gamma", list(3, 1))), c(a = 1, b = 1)
  )
  curve <- .prior_linear_density_to_plot_data(skewed, x_range = c(-5, 15))$density
  skewed_reference <- function(value){
    stats::integrate(function(u) stats::dnorm(value - u) * stats::dgamma(u, 3, 1),
                     0, Inf, rel.tol = 1e-12)$value
  }
  maximum <- stats::optimize(skewed_reference, c(0, 5), maximum = TRUE, tol = 1e-10)
  expect_equal(max(curve$y), maximum$objective, tolerance = 1e-7)
  expect_identical(pieces, 0L)
})

test_that("plotted densities draw a support bound with one value outside it", {

  # The plotted value at a finite support bound is the density's limit inside
  # the support, so the display grid adds the value 1e-6 of the plotted range
  # outside the bound (below a lower bound, above an upper bound) and not the
  # one inside it, which repeated the value at the bound (the first two points
  # of the exp(affine) scale-intercept prior coincided in the plot). The
  # inside value stays where the density at the bound is unavailable,
  # and both sides where one term's support ends and another's
  # starts. References: the scale-product offset f(0+) E[1 / W] in closed
  # form, and truncated-t densities with integrate() at rel.tol 1e-12.
  z0 <- -0.98946052195266332
  intercept <- .prior_linear_combination_density(
    list(b0 = prior("normal", list(0, 1 / sqrt(8)), list(0, Inf)), b1 = prior("normal", list(0, .5))),
    c(b0 = 1, b1 = z0), source_transforms = c(b0 = "log", b1 = NA), output_transformation = "exp"
  )
  curve <- .prior_linear_density_to_plot_data(intercept, x_range = c(0, 2))$density
  # the bound is repeated once, with density 0 (the edge of density.prior())
  expect_identical(curve$x[1:2], c(0, 0))
  expect_identical(curve$y[1L], 0)
  expect_equal(curve$y[2L], 2 * stats::dnorm(0, 0, 1 / sqrt(8)) * exp((.5 * z0)^2 / 2), tolerance = 1e-12)
  expect_gt(min(diff(curve$x[-1L])), 1e-3)
  expect_lte(length(curve$x), 201L)

  # an upper bound: the negated product of a gamma(2, 1) term and a
  # lognormal scale has support (-Inf, 0]
  term <- prior("gamma", list(2, 1))
  attr(term, "multiply_by") <- "s"
  negated <- .prior_linear_combination_density(
    list(b = term, s = prior("lognormal", list(0, .5))), c(b = 1),
    output_transformation = "lin", output_transformation_arguments = list(a = 0, b = -1)
  )
  curve <- .prior_linear_density_to_plot_data(negated, x_range = c(-5, 1))$density
  delta <- 1e-6 * 6
  expect_true(all(c(0, delta) %in% curve$x))
  expect_false(-delta %in% curve$x)
  expect_equal(curve$y[curve$x == delta], 0)

  # A singular bound stays off the curve without an artificial edge to zero
  # or a nearby point whose arbitrary height would dominate the vertical axis.
  term <- prior("gamma", list(.5, 1))
  attr(term, "multiply_by") <- "s"
  singular <- .prior_linear_combination_density(
    list(b = term, s = prior("lognormal", list(0, .5))), c(b = 1)
  )
  curve <- .prior_linear_density_to_plot_data(singular, x_range = c(0, 5))$density
  expect_identical(prior_density_ordinate(singular, 0)$behavior, "infinite")
  expect_gt(curve$x[1L], 1e-3)
  expect_false((1e-6 * 5) %in% curve$x)
  expect_true(all(is.finite(curve$y)))
  expect_equal(curve$y[1L], exp(prior_density_ordinate(singular, curve$x[1L])$log_density), tolerance = 1e-8)

  # one term's support ends at 1 and another's starts there: both sides
  a <- prior_mixture(list(prior("spike", list(0)), prior("normal", list(0, .3))), is_null = c(TRUE, FALSE))
  b <- prior_mixture(list(prior("t", list(0, .5, 3), list(1, Inf)), prior("t", list(0, .5, 3), list(-Inf, 1))),
                     is_null = c(FALSE, FALSE))
  split <- .prior_linear_combination_density(list(a = a, b = b), c(a = 1, b = 1))
  curve <- .prior_linear_density_to_plot_data(split, x_range = c(-2, 4))$density
  delta <- 1e-6 * 6
  at <- c(1 - delta, 1, 1 + delta)
  expect_true(all(at %in% curve$x))
  upper_part <- function(u) ifelse(u >= 1, stats::dt(u / .5, 3) / .5 / stats::pt(2, 3, lower.tail = FALSE), 0)
  lower_part <- function(u) ifelse(u <= 1, stats::dt(u / .5, 3) / .5 / stats::pt(2, 3), 0)
  convolution <- function(value, part, lower, upper){
    stats::integrate(function(u) stats::dnorm(value - u, 0, .3) * part(u), lower, upper, rel.tol = 1e-12)$value
  }
  reference <- vapply(at, function(value){
    .25 * (upper_part(value) + lower_part(value)) +
      .25 * convolution(value, upper_part, 1, Inf) + .25 * convolution(value, lower_part, -Inf, 1)
  }, numeric(1))
  expect_equal(curve$y[match(at, curve$x)], reference, tolerance = 1e-8)
})

test_that("allocated variance prior plots retain regular densities without singular-boundary spikes", {

  # Kearon's group variance has the form Z = 2 U T^2, where U is uniform
  # and T is half-normal. Integrating f_T(t) / (2 t^2) from sqrt(z / 2)
  # to infinity gives this closed form, independently of the route quadrature.
  scale <- .86
  reference <- function(z){
    lower <- sqrt(z / 2)
    stats::dnorm(lower, sd = scale) / lower -
      stats::pnorm(lower / scale, lower.tail = FALSE) / scale^2
  }
  for(mass in c(1, .75)){
    density <- .prior_allocation_product_density(
      prior("normal", list(0, scale), list(0, Inf)),
      multipliers = list(.prior_allocation_point(0, 1 - mass),
                         .prior_allocation_share(1, 1, 2, mass)),
      n_grid = 256, square = TRUE
    )
    before <- density
    plot_data <- .prior_linear_density_to_plot_data(density, n_points = 1000, x_range = c(0, 2))
    curve <- plot_data$density
    expect_gt(min(curve$x), 1e-3)
    expect_false(2e-6 %in% curve$x)
    expect_true(all(is.finite(curve$y)))
    expect_equal(curve$y, mass * reference(curve$x), tolerance = 1e-8)
    expect_identical(density, before)
    expect_identical(prior_density_ordinate(density, 0)$behavior,
                     if(mass == 1) "infinite" else "point_mass")
    if(mass < 1){
      expect_identical(plot_data$points1$x, 0)
      expect_identical(plot_data$points1$y, 1 - mass)
    }else{
      expect_null(plot_data$points1)
    }
  }

  # A decreasing transformation maps the singular lower bound to an upper
  # bound. Its regular curve still has the same densities and declared atom.
  reflected <- .prior_linear_density_to_plot_data(
    density, n_points = 1000, x_range = c(0, 2),
    transformation = "lin", transformation_arguments = list(a = 0, b = -1)
  )
  expect_true(all(reflected$density$x < 0))
  expect_equal(reflected$density$y, .75 * reference(-reflected$density$x), tolerance = 1e-8)
  expect_identical(reflected$points1$x, 0)
  expect_identical(reflected$points1$y, .25)
})

test_that("allocation products of a point scale and a Beta share match the analytic density", {

  # Y = c sqrt(k S), S ~ Beta(a, b): with u = y / c,
  # log f(y) = log Beta(u^2 / k; a, b) + log(2 u) - log(c k). The logarithms
  # avoid c^2 k, which leaves the double range for c below 1e-154 or above
  # 1e154 (the density at 2e-162 was 19% low, and 1e-200 and 1e200 failed).
  product <- function(location, a, b, k, square = FALSE){
    .prior_allocation_product_density(
      prior("point", list(location)),
      multipliers = list(.prior_allocation_share(a, b, k, 1)),
      n_grid = 64, square = square
    )
  }
  for(location in c(2e-162, 1e-200, 1e200, .7)){
    density <- product(location, 2, 3, 2)
    u <- sqrt(2) * c(.3, .6, .9)
    observed <- vapply(u * location, function(y) prior_density_ordinate(density, y)$log_density, numeric(1))
    reference <- stats::dbeta(u^2 / 2, 2, 3, log = TRUE) + log(2 * u) - log(location) - log(2)
    expect_equal(observed, reference, tolerance = 1e-10)
  }

  # Z = c^2 k S is a scaled Beta; c^2 k is representable here.
  density <- product(.7, 2, 3, 2, square = TRUE)
  scale <- .7^2 * 2
  z <- scale * c(.3, .6, .9)
  observed <- vapply(z, function(value) prior_density_ordinate(density, value)$log_density, numeric(1))
  expect_equal(observed, stats::dbeta(c(.3, .6, .9), 2, 3, log = TRUE) - log(scale), tolerance = 1e-10)

  # The support hull of the product on the SD scale: a point leaf and a share
  # give [0, c sqrt(k)]; a half-normal leaf has an infinite upper end, and the
  # zero lower end of the leaf times a finite multiplier stays zero.
  expect_equal(.prior_allocation_product_hull(attr(density, "adaptive_evaluation")$arguments),
               c(0, .7 * sqrt(2)), tolerance = 1e-14)
  hull <- function(source, multipliers){
    .prior_allocation_product_hull(list(
      source_prior = source, multipliers = .prior_allocation_validate_multipliers(multipliers)))
  }
  expect_identical(hull(prior("normal", list(0, .86), list(0, Inf)),
                        list(.prior_allocation_share(1, 1, 2, 1))), c(0, Inf))
  expect_equal(hull(prior("uniform", list(1, 3)),
                    list(.prior_allocation_point(.5, .4), .prior_allocation_share(1, 1, 4, .6))),
               c(0, 6), tolerance = 1e-14)
  expect_equal(hull(prior("uniform", list(1, 3)), list(.prior_allocation_point(.5, 1))),
               c(.5, 1.5), tolerance = 1e-14)
})

test_that("valid constructions are silent and unrepresentable inputs are refused clearly", {

  # the natural density of an inverse-moment prior reaches its range limit at
  # the support bound 0 of the grid: no BayesTools_numerical_range_limit
  # warning for a valid construction
  invmoment <- prior("invmoment", list(location = 0, tau = 1, df = 3, order = 1))
  expect_silent(.prior_linear_combination_density(list(a = invmoment), c(a = 1), n_grid = 256))
  expect_silent(.prior_linear_density_to_plot_data(
    .prior_linear_combination_density(list(a = invmoment), c(a = 1), n_grid = 256), n_points = 100))

  # an infinite numerical range
  for(weight in c(1e308, -1e308)){
    expect_error(.prior_linear_combination_density(list(a = prior("normal", list(0, 1))), c(a = weight), n_grid = 256),
                 "its numerical range is not finite. Rescale the modeled quantity", fixed = TRUE)
  }
  expect_error(.prior_linear_combination_density(list(a = prior("normal", list(0, 1e308))), c(a = 10), n_grid = 256),
               "its numerical range is not finite.", fixed = TRUE)
  # the refusal is a numerical condition naming the prior and its parameter
  # (the upper quantile of the prior warns of its range limit first)
  condition <- expect_error(suppressWarnings(
    .prior_linear_combination_density(list(sigma = prior("invgamma", list(0.01, 0.0104))), c(sigma = 1), n_grid = 256)),
    class = "BayesTools_numerical_unavailable")
  expect_s3_class(condition, "BayesTools_numerical_condition")
  expect_identical(condition$operation, "density")
  expect_identical(condition$family, "invgamma")
  expect_match(conditionMessage(condition),
               "The continuous prior density of InvGamma(0.01, 0.0104) for 'sigma' is unavailable", fixed = TRUE)

  # atoms with a non-finite location or probability are no longer dropped
  expect_error(.prior_linear_density_aggregate_points(data.frame(x = c(1, Inf), p = c(.5, .5))),
               "non-finite location or probability", fixed = TRUE)
  expect_error(.prior_linear_density_aggregate_points(data.frame(x = c(1, 2), p = c(.5, NA_real_))),
               "non-finite location or probability", fixed = TRUE)
  expect_identical(.prior_linear_density_aggregate_points(data.frame(x = c(2, 1, 1), p = c(.25, .5, .25))),
                   data.frame(x = c(1, 2), p = c(.75, .25)))
  expect_identical(nrow(.prior_linear_density_aggregate_points(data.frame(x = numeric(), p = numeric()))), 0L)
  expect_identical(nrow(.prior_linear_density_aggregate_points(data.frame(x = 1, p = 0))), 0L)
})

test_that("the conditional-normal peak width keeps SDs above the square root of the double range", {

  width <- function(additive_sd, product_sd, product_mean, centre){
    .prior_conditional_normal_peak_width(
      list(additive_sd = additive_sd, product_sd = product_sd, product_mean = product_mean), centre)
  }
  # identical to sqrt(a^2 + (b c)^2) / |m| where the squares are representable
  expect_equal(width(3, 2, -4, c(0, 1, -5)), sqrt(9 + (2 * c(0, 1, -5))^2) / 4, tolerance = 1e-15)
  expect_identical(width(0, 0, 1, 3), 0)
  # 1e200 squared leaves the double range, the width does not
  expect_equal(width(1e200, 0, 1, 2), 1e200, tolerance = 1e-15)
  expect_equal(width(3e200, 4e200, 2, 1), 2.5e200, tolerance = 1e-15)
  expect_equal(width(1, 1e200, 1, c(-1, 1)), rep(1e200, 2L), tolerance = 1e-15)
  expect_identical(width(Inf, 1, 1, 1), Inf)
})

test_that("a Gaussian convolution whose mean absorbs the integrated term names the cause", {

  # N(1e6, 1) + gamma(.5, 1): near the multiplier 0 the product mean vanishes
  # in the additive mean 1e6 (it was reported as lost representable range)
  priors <- list(a = prior("normal", list(1e6, 1)), b = prior("gamma", list(shape = .5, rate = 1)))
  density <- .prior_linear_combination_density(priors, c(a = 1, b = 1), n_grid = 4096)
  ordinate <- prior_density_ordinate(density, 1e6 + 1)
  expect_false(ordinate$exact)
  expect_true(is.na(ordinate$log_density))
  expect_match(ordinate$reason, "The conditional mean at a quadrature node, which the additive mean absorbs",
               fixed = TRUE)
  centered <- .prior_linear_combination_density(
    list(a = prior("normal", list(0, 1)), b = prior("gamma", list(shape = .5, rate = 1))), c(a = 1, b = 1), n_grid = 4096)
  expect_true(prior_density_ordinate(centered, 1)$exact)
})

test_that("a log-transformed source needs a declared positive support", {

  # the declared support decides before any quantile is logged (the base-R
  # "NaNs produced" warning and a misleading collapsed-range error)
  for(source in list(prior("normal", list(0, 1)), prior("normal", list(0, 1), list(-1, 3)),
                     prior("t", list(0, 1, 3)), prior("point", list(-1)))){
    warned <- FALSE
    condition <- withCallingHandlers(
      tryCatch(.prior_linear_combination_density(list(a = source), c(a = 1), source_transforms = c(a = "log"),
                                                 n_grid = 128), error = identity),
      warning = function(w){ warned <<- TRUE; invokeRestart("muffleWarning") })
    expect_identical(conditionMessage(condition), "A log-transformed prior source must have positive support.")
    expect_false(warned)
  }
  positive <- .prior_linear_combination_density(list(a = prior("lognormal", list(0, 1))), c(a = 1),
                                                source_transforms = c(a = "log"), n_grid = 128)
  expect_equal(prior_density_ordinate(positive, 0)$log_density, stats::dnorm(0, log = TRUE), tolerance = 1e-10)
  gamma_source <- .prior_linear_combination_density(list(a = prior("gamma", list(shape = 2, rate = 1))), c(a = 1),
                                                    source_transforms = c(a = "log"), n_grid = 128)
  expect_s3_class(gamma_source, "prior_linear_density")
})

test_that("the warning of an unavailable prior curve names 'prior = FALSE' only beside a posterior", {

  # gamma(.5) + gamma(.5): the limit at the support end 0 has no structural classification
  density <- .prior_linear_combination_density(
    list(a = prior("gamma", list(shape = .5, rate = 1)), b = prior("gamma", list(shape = .5, rate = 1))),
    c(a = 1, b = 1), n_grid = 256
  )
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  conditions <- list()
  withCallingHandlers(
    plot(density, n_points = 100),
    warning = function(w){ conditions[[length(conditions) + 1L]] <<- w; invokeRestart("muffleWarning") })
  expect_length(conditions, 1L)
  expect_s3_class(conditions[[1L]], "BayesTools_prior_curve_unavailable")
  expect_false(grepl("prior = FALSE", conditionMessage(conditions[[1L]]), fixed = TRUE))
  expect_match(conditionMessage(conditions[[1L]]), "Available curve points and declared atoms are retained.",
               fixed = TRUE)
})

test_that("plotted curves name structurally unclassified support ends instead of unresolved evaluations", {

  # gamma(.5) + gamma(.5): the limit at the support end 0 has no structural
  # classification; it is not a numerical evaluation that failed
  density <- .prior_linear_combination_density(
    list(a = prior("gamma", list(shape = .5, rate = 1)), b = prior("gamma", list(shape = .5, rate = 1))),
    c(a = 1, b = 1), n_grid = 256
  )
  conditions <- list()
  data <- withCallingHandlers(
    .prior_linear_density_to_plot_data(density, n_points = 100),
    warning = function(w){ conditions[[length(conditions) + 1L]] <<- w; invokeRestart("muffleWarning") })
  expect_length(conditions, 1L)
  expect_s3_class(conditions[[1L]], "BayesTools_prior_curve_unavailable")
  expect_null(conditions[[1L]]$unresolved_values)
  expect_identical(conditions[[1L]]$structural_values, 0)
  # a prior-only plot has no 'prior' argument to name as a remedy
  expect_identical(
    conditionMessage(conditions[[1L]]),
    paste0("The prior density curve is partially unavailable: the density limit at 1 coordinate ",
           "(a support end) on the source scale has no structural classification and is not drawn. ",
           "Available curve points and declared atoms are retained.")
  )
  expect_true(length(data$density$x) > 50L)

  # beside a posterior, 'prior = FALSE' draws the posterior alone
  conditions <- list()
  data <- withCallingHandlers(
    .prior_linear_density_to_plot_data(density, n_points = 100, posterior_plot = TRUE),
    warning = function(w){ conditions[[length(conditions) + 1L]] <<- w; invokeRestart("muffleWarning") })
  expect_length(conditions, 1L)
  expect_identical(
    conditionMessage(conditions[[1L]]),
    paste0("The prior density curve is partially unavailable: the density limit at 1 coordinate ",
           "(a support end) on the source scale has no structural classification and is not drawn. ",
           "Available curve points and declared atoms are retained; use 'prior = FALSE' to draw the posterior alone.")
  )

  # a rejected numerical evaluation keeps its unresolved coordinate and message
  share <- prior("beta", list(.5, .5))
  scaled <- prior("beta", list(.5, .5))
  attr(scaled, "multiply_by") <- "s"
  product <- .prior_linear_combination_density(list(b = scaled, s = share), c(b = 1), n_grid = 256)
  conditions <- list()
  withCallingHandlers(
    .prior_linear_density_to_plot_data(product, n_points = 100),
    warning = function(w){ conditions[[length(conditions) + 1L]] <<- w; invokeRestart("muffleWarning") })
  expect_length(conditions, 1L)
  expect_length(conditions[[1L]]$unresolved_values, 1L)
  expect_null(conditions[[1L]]$structural_values)
  expect_match(conditionMessage(conditions[[1L]]), "numerical evaluations were unresolved at 1 evaluation coordinate",
               fixed = TRUE)
})

test_that("deterministic point locations are added once, and lost declarations are refused", {

  # 1e16 + 1 - 1e16 is 1 in one extended-precision sum and 0 or 1 pairwise
  # (by the order of the terms)
  skip_if(sum(c(1e16, 1, -1e16)) != 1, "sum() has no extended precision on this platform")
  points <- list(a = prior("point", list(1e16)), b = prior("point", list(1)), c = prior("point", list(-1e16)))
  orders <- list(c("a", "b", "c"), c("a", "c", "b"), c("b", "a", "c"), c("b", "c", "a"), c("c", "a", "b"), c("c", "b", "a"))
  for(order in orders){
    weights <- stats::setNames(rep(1, 3L), order)
    expect_identical(.prior_linear_combination_density(points[order], weights, n_grid = 128)$points$x, 1)
    transforms <- stats::setNames(rep(NA_character_, 3L), order)
    route <- .prior_density_route_linear(points[order], weights, transforms, 128)
    expect_identical(route$type, "atom")
    expect_identical(route$locations, 1)
    with_normal <- c(points[order], list(z = prior("normal", list(0, 1))))
    scalar <- .prior_density_route_scalar_parts(with_normal, c(weights, z = 1), c(transforms, z = NA_character_))
    expect_identical(scalar$offset, 1)
  }

  # a finite nonzero weight and location whose product leaves the double range
  # is no atom at zero
  lost <- list(a = prior("point", list(1e-200)))
  expect_error(.prior_linear_combination_density(lost, c(a = 1e-200), n_grid = 128),
               "Numerical scale folding of finite nonzero declarations lost representable range",
               class = "BayesTools_numerical_unavailable")
  route <- .prior_density_route_linear(lost, c(a = 1e-200), c(a = NA_character_), 128)
  expect_identical(route$type, "unknown")
  expect_identical(.prior_linear_combination_density(lost, c(a = 1e100), n_grid = 128)$points$x, 1e-100)

  # a spike-and-slab prior with inclusion 0 never evaluates its slab, which
  # may be unevaluable (normal(1, 1e-20) has a collapsed numerical range)
  slab <- prior("normal", list(1, 1e-20))
  absent <- .prior_linear_combination_density(
    list(a = prior_spike_and_slab(slab, prior_inclusion = prior("spike", list(0)))), c(a = 1), n_grid = 128)
  expect_null(absent$density)
  expect_identical(absent$points$x, 0)
  expect_identical(prior_density_ordinate(absent, 0)$point_mass, 1)
  expect_error(.prior_linear_combination_density(
    list(a = prior_spike_and_slab(slab, prior_inclusion = prior("spike", list(1)))), c(a = 1), n_grid = 128),
    "numerical range collapses to one representable value", fixed = TRUE)

  # a numeric 'multiply_by' scale must be one finite value
  for(value in list(Inf, -Inf, NA_real_, NaN)){
    scaled <- prior("normal", list(0, 1))
    attr(scaled, "multiply_by") <- value
    expect_error(.prior_linear_combination_density(list(a = scaled), c(a = 1), n_grid = 128),
                 "Numeric 'multiply_by' values must be finite for deterministic prior densities.", fixed = TRUE)
  }
  scaled <- prior("normal", list(0, 1))
  attr(scaled, "multiply_by") <- 2
  doubled <- .prior_linear_combination_density(list(a = scaled), c(a = 1), n_grid = 128)
  expect_equal(prior_density_ordinate(doubled, 1)$log_density, stats::dnorm(1, 0, 2, log = TRUE), tolerance = 1e-10)
})

test_that("the convolution route adds the deterministic point locations once", {

  # 1e16 + 1 - 1e16 is 1 in one extended-precision sum and 0 or 1 pairwise
  # (by the order of the terms), here on the convolution route of two gamma terms
  skip_if(sum(c(1e16, 1, -1e16)) != 1, "sum() has no extended precision on this platform")
  points <- list(a = prior("point", list(1e16)), b = prior("point", list(1)), c = prior("point", list(-1e16)))
  gammas <- list(g = prior("gamma", list(2, 1)), h = prior("gamma", list(3, 1)))
  orders <- list(c("a", "b", "c"), c("a", "c", "b"), c("b", "a", "c"), c("b", "c", "a"), c("c", "a", "b"), c("c", "b", "a"))
  for(order in orders){
    priors <- c(points[order], gammas)
    weights <- stats::setNames(rep(1, 5L), names(priors))
    transforms <- stats::setNames(rep(NA_character_, 5L), names(priors))
    route <- .prior_density_route_linear(priors, weights, transforms, 128)
    expect_identical(route$type, "convolution")
    expect_identical(route$spec$offset, 1)
    # the sum Gamma(2) + Gamma(3) + 1 at 2 is the Gamma(5) density at 1; the
    # ordinate is accepted at a relative error of 1e-4
    ordinate <- prior_density_ordinate(.prior_linear_combination_density(priors, weights, n_grid = 128), 2)
    expect_true(ordinate$exact)
    expect_equal(exp(ordinate$log_density), stats::dgamma(1, 5, 1), tolerance = 1e-4)
  }
})

test_that("the Cauchy merge does not overwrite a source named like the merged term", {

  # C(0, 1) + C(0, 2) + N(5, 1) with the normal source named ".cauchy_sum": the
  # merged Cauchy term C(0, 3) takes another name, so the normal term is kept.
  priors <- list(a = prior("cauchy", list(0, 1)), b = prior("cauchy", list(0, 2)),
                 .cauchy_sum = prior("normal", list(5, 1)))
  weights <- c(a = 1, b = 1, .cauchy_sum = 1)
  merged <- .prior_density_route_cauchy_terms(priors, weights, stats::setNames(rep(NA_character_, 3L), names(weights)))
  expect_identical(names(merged$weights), c(".cauchy_sum", ".cauchy_sum_"))
  expect_identical(merged$prior_list$.cauchy_sum, priors$.cauchy_sum)
  expect_equal(merged$prior_list$.cauchy_sum_$parameters$scale, 3)

  density <- .prior_linear_combination_density(priors, weights, n_grid = 256)
  for(value in c(0, 5, 8)){
    reference <- stats::integrate(function(y) stats::dcauchy(value - y, 0, 3) * stats::dnorm(y, 5, 1),
                                  -Inf, Inf, rel.tol = 1e-12)$value
    ordinate <- prior_density_ordinate(density, value)
    expect_identical(ordinate$behavior, "regular")
    expect_equal(exp(ordinate$log_density), reference, tolerance = 1e-6)
  }
  region <- list(intervals = .prior_region_intervals(-Inf, 0), indicator = function(x) x <= 0)
  expect_equal(as.numeric(.prior_linear_density_region_probability(density, region)),
               stats::integrate(function(y) stats::pcauchy(-y, 0, 3) * stats::dnorm(y, 5, 1),
                                -Inf, Inf, rel.tol = 1e-10)$value, tolerance = 1e-6)
})

test_that("a mixture expansion beyond the leaf cap is named by its route reason and refusal", {

  # four leaves exceed the cap of floor(42 / 15) = 2 initial quadrature rules
  student <- function(shift, df){
    prior_mixture(lapply(1:4, function(i) prior("t", list(shift * i, 1, df), prior_weights = 1)),
                  is_null = rep(FALSE, 4))
  }
  capped_reason <- "The mixture expansion of this combination exceeds the leaf cap."
  priors <- list(a = student(1, 4), b = student(-1, 5), c = prior("t", list(0, 1, 6)))
  weights <- c(a = 1, b = 1, c = 1)
  route <- .prior_density_route_linear(priors, weights, NULL, 42)
  expect_identical(route$type, "unknown")
  expect_identical(route$reason, capped_reason)
  expect_identical(route$provenance$kind, "general_convolution")
  expect_identical(prior_density_ordinate(
    .prior_linear_combination_density(priors, weights, n_grid = 42), 0)$reason, capped_reason)
  # a larger budget expands the leaves; three terms without a mixture are a
  # general convolution
  expect_identical(.prior_density_route_linear(priors, weights, NULL, 4000)$type, "mixture")
  general <- .prior_density_route_linear(list(a = prior("t", list(0, 1, 4)), b = prior("t", list(0, 1, 5)),
                                              c = prior("t", list(0, 1, 6))), weights, NULL, 42)
  expect_identical(general$reason, "General numerical convolutions are not structurally classified.")

  # the product of a capped mixture is refused with its own message
  multiplied <- student(1, 4)
  attr(multiplied, "multiply_by") <- "s"
  product_priors <- list(a = prior("normal", list(0, 1)), b = multiplied,
                         s = prior("cauchy", list(0, 1), list(0, 5)))
  product <- .prior_density_route_linear(product_priors, c(a = 1, b = 1), NULL, 42)
  expect_identical(product$reason, "The mixture expansion of this product exceeds the leaf cap.")
  expect_identical(product$provenance$cause, "leaf_cap")
  expect_error(.prior_linear_density_check_grid(product),
               "the mixture expansion of its 'multiply_by' product exceeds the leaf cap", fixed = TRUE)
  expect_error(.prior_linear_density_check_grid(product, quantity = "probability"),
               "the mixture expansion of its 'multiply_by' product exceeds the leaf cap",
               fixed = TRUE, class = "BayesTools_prior_region_route_unavailable")
  other <- .prior_density_route_linear(list(a = prior("normal", list(0, 1)),
    b = structure(prior("normal", list(0, 1)), multiply_by = "s"),
    c = structure(prior("normal", list(0, 1)), multiply_by = "s"),
    s = prior("cauchy", list(0, 1), list(0, 5)), t = prior("cauchy", list(0, 1), list(0, 5))),
    c(a = 1, b = 1, c = 1), NULL, 42)
  expect_null(other$provenance$cause)
})

test_that("allocation products of two shares are exact for point, mixture and spike-and-slab scale priors", {

  # Y = T sqrt(k S_1 S_2) with S_1 ~ Beta(1.5, 2.5) and S_2 ~ Beta(4, 2), whose
  # product is Beta(1.5, 4.5) exactly (Beta(a, b) x Beta(a + b, c)), and k = 2.
  # The product routes do not reduce the pair, so the one-share law is an
  # independent reference: for a point T = t, log f(y) = log Beta(u^2 / k; a, b)
  # + log(2 u) - log(t k), u = y / t, also at t = 2e-162 and 1e200, where t^2 k
  # would leave the double range (the logarithms are added, and the end is
  # t sqrt(k)). Ordinates are accepted at a relative error
  # estimate of 1e-4, so they meet the references within 1e-4 on the log scale.
  k <- 2
  product <- function(source, weight = 1, square = FALSE){
    multipliers <- list(.prior_allocation_share_product(c(1.5, 4), c(2.5, 2), k, weight))
    if(weight < 1) multipliers <- c(list(.prior_allocation_point(0, 1 - weight)), multipliers)
    .prior_allocation_product_density(source, multipliers, n_grid = 1024, square = square)
  }
  log_ordinates <- function(density, y) vapply(y, function(value) prior_density_ordinate(density, value)$log_density, numeric(1))
  for(location in c(2e-162, 1e200, .7)){
    density <- product(prior("point", list(location)))
    u <- sqrt(k) * c(.3, .6, .9)
    expect_lt(max(abs(log_ordinates(density, u * location) -
                        (stats::dbeta(u^2 / k, 1.5, 4.5, log = TRUE) + log(2 * u) - log(location) - log(k)))),
              1e-4, label = location)
    expect_identical(density$points, data.frame(x = numeric(), p = numeric()))
  }
  # a point T and the square: Z = t^2 k P is a scaled Beta(1.5, 4.5)
  density <- product(prior("point", list(.7)), square = TRUE)
  z <- .7^2 * k * c(.3, .6, .9)
  expect_lt(max(abs(log_ordinates(density, z) - (stats::dbeta(c(.3, .6, .9), 1.5, 4.5, log = TRUE) - log(.7^2 * k)))),
            1e-4)
  # far below the double range of exp(): the variance of T = 1 times
  # sqrt(S_1 S_2), S_1 ~ Beta(2, 2), S_2 ~ Beta(4, 100), is Beta(2, 102) at e^-700
  density <- .prior_allocation_product_density(prior("point", list(1)),
    list(.prior_allocation_share_product(c(2, 4), c(2, 100), 1, 1)), n_grid = 1024, square = TRUE)
  expect_lt(abs(prior_density_ordinate(density, exp(-700))$log_density - stats::dbeta(exp(-700), 2, 102, log = TRUE)),
            1e-4)

  # continuous, mixture and spike-and-slab scale priors with a gate (an atom
  # at 0 of probability 0.3): the gate and each component weight their leaves
  # (one share: the reference)
  one_share <- function(source, y){
    log_ordinates(.prior_allocation_product_density(source, list(.prior_allocation_share(1.5, 4.5, k, 1)), n_grid = 1024), y)
  }
  gamma <- prior("gamma", list(2, 2))
  halfnormal <- prior("normal", list(0, 1), list(0, Inf))
  y <- c(1e-6, .2, 1, 4)
  density <- product(gamma, weight = .7)
  expect_lt(max(abs(log_ordinates(density, y) - (log(.7) + one_share(gamma, y)))), 1e-4)
  expect_identical(density$points$x, 0)
  expect_lt(abs(density$points$p - .3), 1e-15)
  mixture <- prior_mixture(list(prior("gamma", list(2, 2), prior_weights = 1),
                                prior("normal", list(0, 1), list(0, Inf), prior_weights = 3)),
                           components = c("a", "b"))
  density <- product(mixture)
  expected <- log(.25 * exp(one_share(gamma, y)) + .75 * exp(one_share(halfnormal, y)))
  expect_lt(max(abs(log_ordinates(density, y) - expected)), 1e-4)
  slab <- prior_spike_and_slab(gamma, prior("point", list(.4)))
  density <- product(slab, weight = .7)
  expect_lt(max(abs(log_ordinates(density, y) - (log(.4 * .7) + one_share(gamma, y)))), 1e-4)
  expect_identical(density$points$x, 0)
  expect_lt(abs(density$points$p - (1 - .4 * .7)), 1e-15)
  expect_identical(.prior_allocation_product_atoms(slab, list(
    .prior_allocation_point(0, .3), .prior_allocation_share_product(c(1.5, 4), c(2.5, 2), k, .7))), 0)

  # the original-scale factor c folded into the scale k c^2: the fitted law at
  # y / c divided by c, on the same quadrature nodes
  fitted <- .prior_density_route_allocation_product(list(
    source_prior = gamma, n_grid = 1024L, multipliers = list(.prior_allocation_share_product(c(1.5, 4), c(2.5, 2), k, 1))))
  for(scale in c(1e-100, 1e-3, 1e3)){
    original <- .prior_density_route_allocation_product(list(
      source_prior = gamma, n_grid = 1024L,
      multipliers = list(.prior_allocation_share_product(c(1.5, 4), c(2.5, 2), k * scale^2, 1))))
    difference <- vapply(y, function(value){
      .prior_density_route_ordinate(original, scale * value)$log_density -
        (.prior_density_route_ordinate(fitted, value)$log_density - log(scale))
    }, numeric(1))
    expect_lt(max(abs(difference)), 1e-10, label = scale)
  }

  # the support hull of the product: [0, t sqrt(k)] for a point, [0, Inf) for
  # a half-normal
  hull <- function(source){
    .prior_allocation_product_hull(list(source_prior = source, multipliers = .prior_allocation_validate_multipliers(
      list(.prior_allocation_share_product(c(1.5, 4), c(2.5, 2), k, 1)))))
  }
  expect_equal(hull(prior("point", list(.7))), c(0, .7 * sqrt(k)), tolerance = 1e-14)
  expect_identical(hull(halfnormal), c(0, Inf))
})

test_that("a positive point scale times two shares evaluates the product kernel at the mapped value", {

  # Legendre duplication: S_1 ~ Beta(a, b), S_2 ~ Beta(a + 1/2, b) give
  # sqrt(S_1 S_2) = Q ~ Beta(2 a, 2 b), so a point scale t gives the SD
  # Y = t sqrt(k) Q and the variance V = t^2 k Q^2 in closed form. The leaf
  # evaluates h(2 log(y / (t sqrt(k)))) 2 / y, whose kernel is accepted at a
  # log error of 1e-6; probabilities integrate h (bounds 1e-8 absolute).
  route <- function(a, b, t, k, square = FALSE){
    .prior_density_route_allocation_product(list(
      source_prior = prior("point", list(t)), n_grid = 1024L,
      multipliers = list(.prior_allocation_share_product(c(a, a + .5), c(b, b), k, 1)),
      output_transformation_arguments = if(square) list(a = 0, b = 2)
    ))
  }
  log_sd <- function(y, a, b, t, k){
    scale <- t * sqrt(k)
    stats::dbeta(y / scale, 2 * a, 2 * b, log = TRUE) - log(scale)
  }
  log_variance <- function(v, a, b, t, k){
    q <- sqrt(v / (t^2 * k))
    stats::dbeta(q, 2 * a, 2 * b, log = TRUE) - log(2 * t^2 * k * q)
  }
  ordinate <- function(route, value) .prior_density_route_ordinate(route, value)
  probability <- function(route, lower, upper){
    result <- .prior_density_route_region(route, list(intervals = matrix(c(lower, upper), 1L),
                                                     indicator = function(x) x > lower & x < upper))
    expect_true(result$converged)
    result$probability
  }
  cases <- list(c(.05, .05, 1, 1), c(.05, .05, .7, 2), c(.5, .65, 1, 1), c(1, .65, 2, 1e-3), c(.25, 1, 1, 1))
  for(case in cases){
    a <- case[1L]; b <- case[2L]; t <- case[3L]; k <- case[4L]
    info <- paste(case, collapse = ", ")
    top <- t * sqrt(k)
    sd <- route(a, b, t, k)
    variance <- route(a, b, t, k, square = TRUE)
    y <- top * c(1e-12, 1e-8, .3, .7, 1 - 1e-8)
    results <- lapply(y, ordinate, route = sd)
    expect_true(all(vapply(results, `[[`, logical(1), "exact")), label = info)
    expect_lt(max(abs(vapply(results, `[[`, numeric(1), "log_density") - log_sd(y, a, b, t, k))), 1e-6, label = info)
    v <- y^2
    expect_lt(max(abs(vapply(v, function(value) ordinate(variance, value)$log_density, numeric(1)) -
                        log_variance(v, a, b, t, k))), 1e-6, label = info)
    # regions next to both ends and in the interior (the complement of the
    # upper tail reaches 0)
    for(bounds in list(c(0, top * 1e-8), c(top * .3, top * .7), c(top * (1 - 1e-8), Inf))){
      reference <- diff(stats::pbeta(pmin(bounds / top, 1), 2 * a, 2 * b))
      expect_lt(abs(probability(sd, bounds[1L], bounds[2L]) - reference), 1e-8, label = paste(info, bounds[1L]))
      expect_lt(abs(probability(variance, bounds[1L]^2, bounds[2L]^2) - reference), 1e-8, label = paste(info, bounds[1L]))
    }
    # the plotted density
    expect_lt(max(abs(log(.prior_density_route_density(sd, y)) - log_sd(y, a, b, t, k))), 1e-6, label = info)
  }

  # the values at 0 and at the upper bound t sqrt(k): Q ~ Beta(1, 1.3) has the
  # SD density 1.3 / (t sqrt(k)) at 0; Q ~ Beta(2, 1.3) the variance density
  # 1 / (2 B(2, 1.3) t^2 k) at 0 and a zero SD density; Beta(0.1, 0.1) is
  # infinite at both ends, as is the variance of Beta(1, 1.3) at 0
  at <- function(route, value) ordinate(route, value)[c("behavior", "log_density", "exact")]
  expect_equal(at(route(.5, .65, .7, 2), 0), list(behavior = "regular", log_density = log(1.3 / (.7 * sqrt(2))), exact = TRUE),
               tolerance = 1e-14)
  expect_identical(at(route(.5, .65, .7, 2, square = TRUE), 0)$behavior, "infinite")
  expect_identical(at(route(1, .65, .7, 2), 0)$behavior, "zero")
  expect_equal(at(route(1, .65, .7, 2, square = TRUE), 0),
               list(behavior = "regular", log_density = -lbeta(2, 1.3) - log(2 * .7^2 * 2), exact = TRUE), tolerance = 1e-14)
  expect_identical(at(route(.05, .05, 1, 1), 0)$behavior, "infinite")
  # the upper end t sqrt(k): 1 sqrt(1) = 1 is a double, certified by
  # error-free arithmetic, where the ordinate is the limit from inside (Q ~
  # Beta(0.1, 0.1) infinite, Beta(1, 1.3) zero, Beta(0.5, 1) the regular 0.5);
  # 1 sqrt(2) is irrational, and its double is refused; zero clearly above
  # either end, and the regular limit of Beta(0.5, 1) a relative 1e-9 below it
  for(end in list(list(.05, .05, "infinite"), list(.5, .65, "zero"), list(.25, .5, "regular"))){
    expect_identical(at(route(end[[1L]], end[[2L]], 1, 1), 1)[c("behavior", "exact")],
                     list(behavior = end[[3L]], exact = TRUE), label = end[[1L]])
    irrational <- ordinate(route(end[[1L]], end[[2L]], 1, 2), sqrt(2))
    expect_false(irrational$exact, label = end[[1L]])
    expect_match(irrational$reason, "certified not to be a double", fixed = TRUE)
    for(k in c(1, 2)){
      expect_identical(at(route(end[[1L]], end[[2L]], 1, k), sqrt(k) * (1 + 1e-15))[c("behavior", "exact")],
                       list(behavior = "zero", exact = TRUE), label = paste(end[[1L]], k))
    }
  }
  expect_equal(at(route(.25, .5, 1, 1), 1)$log_density, log(.5), tolerance = 1e-14)
  expect_equal(at(route(.25, .5, 1, 1), 1 - 1e-9),
               list(behavior = "regular", log_density = stats::dbeta(1, .5, 1, log = TRUE), exact = TRUE), tolerance = 1e-8)
})

test_that("displays of a point scale times shares end at the leaf's end", {

  # A point scale 1 times one share S ~ Beta(1, b) or two shares Beta(0.25, b)
  # x Beta(0.75, b) (B = sqrt(S_1 S_2) ~ Beta(0.5, 2 b)), singular at the end
  # of its support for b < 1: the SD is sqrt(k) S^(1/2) or sqrt(k) B, the
  # variance k S or k B^2. The display range of the variance ended at
  # (sqrt(k))^2, one unit in the last place below k for k = 3 and 0.37; the knot
  # there took the density next to the singular end (about 1e13), and the
  # stored grid, normalized by its rectangle sum, fell to 1e-8 to 1e-12 of the
  # density (the one-share SD, whose end rounds with its map, likewise for
  # k = 3 and 0.37). The stored grid is the closed-form density up to that
  # normalization, without a knot next to the end, and the plotted values are
  # the density. For k = 2 the variance range ends at (sqrt(2))^2, one unit
  # above 2, and keeps it (one share: a last knot of density 0 there).
  closed_form <- function(k, b, two, square){
    top <- if(square) k else sqrt(k)
    density <- if(!two){
      if(square) function(v) stats::dbeta(v / top, 1, b) / top else
        function(y) stats::dbeta((y / top)^2, 1, b) * 2 * y / top^2
    }else{
      if(square) function(v) stats::dbeta(sqrt(v / top), .5, 2 * b) / (2 * top * sqrt(v / top)) else
        function(y) stats::dbeta(y / top, .5, 2 * b) / top
    }
    list(top = top, density = density)
  }
  for(k in c(3, .37, 2)) for(b in c(.05, .3)) for(two in c(FALSE, TRUE)) for(square in c(TRUE, FALSE)){
    info <- paste(k, b, two, square)
    multiplier <- if(two) .prior_allocation_share_product(c(.25, .75), c(b, b), k, 1) else .prior_allocation_share(1, b, k, 1)
    density <- .prior_allocation_product_density(prior("point", list(1)), list(multiplier), square = square)
    truth <- closed_form(k, b, two, square)
    x <- density$density$x
    y <- density$density$y * density$density$mass
    step <- x[3L] - x[2L]
    if(k == 2 && square && !two){
      expect_identical(x[length(x)], sqrt(2)^2, info = info)
    }else{
      expect_gt(truth$top - x[length(x)], step / 2, label = info)
    }
    inside <- x > .05 * truth$top & x < .95 * truth$top
    ratio <- y[inside] / truth$density(x[inside])
    expect_lt(max(ratio) / min(ratio) - 1, 1e-4, label = info)
    expect_gt(min(ratio), 1e-3, label = info)
    curve <- .prior_linear_density_to_plot_data(density)$density
    plotted <- curve$x > 0 & curve$x < truth$top & curve$y > 0
    expect_lt(max(abs(curve$y[plotted] / truth$density(curve$x[plotted]) - 1)), 1e-6, label = info)
  }
})

test_that("nonsingular point-scale displays are the route density on the whole grid, and posterior plots overlay it", {

  # Without a singular end (at 0 or at the upper end) the stored grid of a
  # point scale 1 times one share Beta(1, b) or two shares Beta(1, b) x
  # Beta(1.5, b) is the route density at every knot (y * mass, without a
  # rescaling), including the knots next to both ends.
  for(k in c(3, .37, 2)) for(b in c(1, 2)) for(two in c(FALSE, TRUE)) for(square in c(TRUE, FALSE)){
    info <- paste(k, b, two, square)
    multiplier <- if(two) .prior_allocation_share_product(c(1, 1.5), c(b, b), k, 1) else .prior_allocation_share(1, b, k, 1)
    density <- .prior_allocation_product_density(prior("point", list(1)), list(multiplier), square = square)
    route <- .prior_density_route_from_adaptive(attr(density, "adaptive_evaluation"))
    grid <- density$density
    exact <- .prior_density_route_density(route, grid$x)
    positive <- exact > 0
    expect_lt(max(abs(grid$y[positive] * grid$mass / exact[positive] - 1)), 1e-12, label = info)
    expect_true(all(grid$y[!positive] == 0), label = info)
    # the grid covers the probability of its interval (in place of the
    # earlier check of the rectangle normalization's constant)
    expect_stored_grid_coverage(density, info)
  }

  # a posterior plot with the prior overlays the density of the point-scale
  # mixture (0.6 and 1 times sqrt(3 S), S ~ Beta(1, 0.3), whose stored grid
  # had collapsed at the inner singular end) at its closed form
  skip_if_not_installed("ggplot2")
  closed_form <- function(x){
    (stats::dbeta((x / (.6 * sqrt(3)))^2, 1, .3) * 2 * x / (3 * .36) + stats::dbeta(x^2 / 3, 1, .3) * 2 * x / 3) / 2
  }
  density <- .prior_allocation_product_density(prior_mixture(list(prior("point", list(.6)), prior("point", list(1)))),
                                               list(.prior_allocation_share(1, .3, 3, 1)))
  draws <- structure(seq(.12, .88, length.out = 257) * sqrt(3), class = c("mixed_posteriors.simple", "mixed_posteriors"))
  posterior_metadata(draws, "prior_density") <- density
  posterior_metadata(draws, "atoms") <- posterior_atom_attribute()
  posterior_metadata(draws, "support") <- posterior_support_attribute(c(0, sqrt(3)))
  posterior <- structure(list(x = draws), class = c("as_mixed_posteriors", "mixed_posteriors"))
  built <- ggplot2::ggplot_build(plot_posterior(posterior, "x", plot_type = "ggplot", prior = TRUE, n_points = 101))
  errors <- vapply(built$data, function(layer){
    if(is.null(layer$x) || is.null(layer$y)) return(Inf)
    keep <- layer$x > .05 * sqrt(3) & layer$x < .96 * sqrt(3) & abs(layer$x - .6 * sqrt(3)) > .02
    if(!any(keep)) return(Inf)
    max(abs(layer$y[keep] / closed_form(layer$x[keep]) - 1))
  }, numeric(1))
  expect_lt(min(errors), 1e-8)
})

test_that("the point-scale leaf compares values with its physical upper end and resolves concentrated lower tails", {

  # Q = sqrt(S_1 S_2) ~ Beta(0.5, 2 b) for S_1 ~ Beta(0.25, b), S_2 ~
  # Beta(0.75, b): with a point scale 1 the SD is sqrt(k) Q, singular at its
  # upper end sqrt(k) for b = 0.05 and regular for b = 0.5 (f(sqrt(k)) =
  # 0.5 / sqrt(k)), the variance k Q^2 (f(k) = 0.25 / k). The hull advertised
  # exp(log(k) / 2), one unit in the last place below sqrt(2), where the
  # ordinate returned a finite 2.66e13 as regular, and for k = 0.001 a variance
  # above the hull rounded to the endpoint's logarithm and was infinite. The
  # hull, the ordinate and the plotted density use the end sqrt(k) (k)
  # computed in double arithmetic. Where error-free arithmetic certifies the
  # end as a double (the variance end k of t = 1, the SD end sqrt(1)), its
  # ordinate is the limit from inside; the irrational SD ends sqrt(2),
  # sqrt(0.001) and sqrt(1e100) (no double of these k is a square of a
  # rational) are within their rounding and refused. A relative 1e-9 on
  # either side the values are resolved (zero above; within 1e-6 of the end's
  # limit below for b = 0.5), and the plotted density draws the end's limit.
  leaf <- function(b, k, square){
    .prior_allocation_leaf_route(list(point = 1), .prior_allocation_share_product(c(.25, .75), c(b, b), k, 1),
                                 1024L, if(square) list(a = 0, b = 2))
  }
  for(k in c(1, 2, 1e-3, 1e100)) for(b in c(.05, .5)) for(square in c(FALSE, TRUE)){
    info <- paste(k, b, square)
    route <- leaf(b, k, square)
    top <- if(square) k else sqrt(k)
    expect_identical(.prior_beta_product_power_hull(route$spec), c(0, top), info = info)
    values <- top * (1 + c(-1e-9, 0, 1e-9))
    results <- lapply(values, function(value) .prior_density_route_ordinate(route, value))
    exact_end <- square || k == 1
    end_behavior <- if(!exact_end) "unknown" else if(b < .5) "infinite" else "regular"
    expect_identical(vapply(results, `[[`, character(1), "behavior"), c("regular", end_behavior, "zero"), info = info)
    expect_identical(vapply(results, `[[`, logical(1), "exact"), c(TRUE, exact_end, TRUE), info = info)
    if(!exact_end){
      expect_match(results[[2L]]$reason, "within the rounding of the upper end", fixed = TRUE)
    }else if(b == .5){
      expect_lt(abs(results[[2L]]$log_density - (log(.5 / top) - if(square) log(2) else 0)), 1e-12, label = info)
    }
    plotted <- .prior_density_route_density(route, values)
    if(b < .5){
      expect_true(is.finite(plotted[1L]) && plotted[2L] == Inf && plotted[3L] == 0, label = info)
    }else{
      end <- log(.5 / top) - if(square) log(2) else 0
      expect_lt(abs(results[[1L]]$log_density - end), 1e-6, label = info)
      expect_lt(max(abs(log(plotted[1:2]) - end)), 1e-6, label = info)
      expect_identical(plotted[3L], 0, info = info)
    }
  }

  # P(SD < q) for Dirichlet(a, a) shares of a point scale 1 (k = 1): the cut of
  # the lower tail at u_hi - 60 / a_min lay in the bulk of U for large a, so it
  # was refused from the median on for a = 100 and from the 1% quantile on for
  # a = 200. Reference P(S_1 S_2 < x) = F(x) + int_x^1 F(x / s) f(s) ds
  # (stats::integrate() at 1e-12), bound 1e-8 absolute.
  region <- function(route, lower, upper){
    result <- .prior_density_route_region(route, list(intervals = matrix(c(lower, upper), 1L),
                                                     indicator = function(x) x > lower & x < upper))
    expect_true(result$converged)
    result$probability
  }
  reference <- function(x, a){
    stats::pbeta(x, a, a) + stats::integrate(function(s) stats::pbeta(x / s, a, a) * stats::dbeta(s, a, a),
                                             x, 1, rel.tol = 1e-12, subdivisions = 2000L)$value
  }
  for(a in c(50, 100, 200)){
    route <- .prior_allocation_leaf_route(list(point = 1), .prior_allocation_share_product(c(a, a), c(a, a), 1, 1),
                                          4096L, NULL)
    set.seed(1)
    q <- stats::quantile(sqrt(stats::rbeta(2e5, a, a) * stats::rbeta(2e5, a, a)), c(.01, .5, .9, .99, .999), names = FALSE)
    for(value in q){
      info <- paste(a, value)
      expected <- reference(value^2, a)
      expect_lt(abs(region(route, 0, value) - expected), 1e-8, label = info)
      expect_lt(abs(region(route, value, Inf) - (1 - expected)), 1e-8, label = info)
    }
  }
  # by the duplication identity (Q ~ Beta(2 a, 2 b)): next to the upper end, where
  # the complement's density underflows at every node, and at the 1e-6
  # quantile and the median of concentrated shares
  for(a in c(50, 1000)){
    route <- .prior_allocation_leaf_route(list(point = 1), .prior_allocation_share_product(c(a, a + .5), c(a, a), 1, 1),
                                          4096L, NULL)
    for(value in c(1 - 1e-8, stats::qbeta(c(1e-6, .5), 2 * a, 2 * a))){
      expect_lt(abs(region(route, 0, value) - stats::pbeta(value, 2 * a, 2 * a)), 1e-8, label = paste(a, value))
    }
  }
})

test_that("a mixture of point scales times a share keeps every singular end out of its stored grid", {

  # An equal mixture of the point scales 0.6 and 1 times sqrt(3 S),
  # S ~ Beta(1, 0.3): the SD grid hits the smaller leaf's end 0.6 sqrt(3) at
  # an interior knot, whose density next to that end (about 1e9) dominated the
  # rectangle sum, so the stored heights fell to 5.6e-9 of the density (1.25e-9
  # at the SD 0.5026 against 0.2217). Every singular leaf end on the grid now
  # leaves it. The stored grid is proportional to the closed form
  # sum_t 0.5 Beta((x / (t sqrt(3)))^2; 1, 0.3) 2 x / (3 t^2) in the bulk
  # (its rectangle normalization of a singular density is a display
  # representation), and the plotted density equals it.
  closed_form <- function(x, square){
    terms <- vapply(c(.6, 1), function(t){
      top <- if(square) 3 * t^2 else sqrt(3) * t
      if(square) stats::dbeta(x / top, 1, .3) / top else stats::dbeta((x / top)^2, 1, .3) * 2 * x / top^2
    }, numeric(length(x)))
    rowSums(matrix(terms, ncol = 2L)) / 2
  }
  source <- prior_mixture(list(prior("point", list(.6)), prior("point", list(1))))
  for(square in c(FALSE, TRUE)){
    density <- .prior_allocation_product_density(source, list(.prior_allocation_share(1, .3, 3, 1)), square = square)
    top <- if(square) 3 else sqrt(3)
    inner <- if(square) .6^2 * 3 else .6 * sqrt(3)
    grid <- density$density
    bulk <- grid$x > .05 * top & grid$x < .96 * top & abs(grid$x - inner) > .02 * top
    ratio <- grid$y[bulk] * grid$mass / closed_form(grid$x[bulk], square)
    expect_lt(max(ratio) / min(ratio) - 1, 1e-10, label = square)
    expect_true(all(ratio > .5 & ratio < 2), label = square)
    plotted <- .prior_linear_density_to_plot_data(density, n_points = 101)$density
    selected <- plotted$x > .05 * top & plotted$x < .96 * top
    expect_lt(max(abs(plotted$y[selected] / closed_form(plotted$x[selected], square) - 1)), 1e-10, label = square)
  }
})

test_that("a point scale times shares refuses values within the margin of its end and resolves the others", {

  # Y = t^2 k S (the variance) and t sqrt(k S) (the SD), S ~ Beta(1, 0.3). The
  # one-share leaf compared values with exp(a) and inverted them by
  # subtracting logarithms: at the end 18.75 (t = 2.5, k = 3) the density was
  # a regular 8.9e8 and point tests were admitted, 5 units in the last place
  # below it 21% low, and one unit above it infinite. It is now the
  # 'beta_product_power' leaf of the share, whose end t (t k) (t sqrt(k)) is
  # computed in double arithmetic within 4 eps of the exact end: a value within
  # that rounding has no side of the end, and a value below it whose density
  # moves by more than 1e-4 over the rounding of its mapped argument (here
  # within about 0.7 * 4 eps / 1e-4, h ~ (-u)^-0.7) has no density resolved to
  # 1e-4; both are refused with a numerical reason, unless error-free
  # arithmetic certifies the end as a double (18.75 = 2.5^2 3), whose rounding
  # is then zero. The double end 1.0800000000000001 of
  # t = 0.6, k = 3 lies above the exact end 1.07999999999999992006..., where
  # the next double below had a regular density and a Bayes factor of 8.3e10
  # (one share and two). References: mpmath at 85 digits of
  # b (1 - u)^(b - 1) / top (variance, u = y / top) and
  # 2 y b (1 - u)^(b - 1) / top^2 (SD, u = (y / top)^2) at the exact end, and
  # P(Y > y) = (1 - u)^b (.work/tmp/alloc-defects/fix2/py/refs.py).
  region <- function(density, lower, upper){
    route <- .prior_density_route_from_adaptive(attr(density, "adaptive_evaluation"))
    .prior_density_route_region(route, list(intervals = .prior_region_intervals(lower, upper),
                                            contains = function(x) x > lower & x < upper))$probability
  }
  refused <- function(density, value, behavior, pattern){
    ordinate <- prior_density_ordinate(density, value)
    expect_false(ordinate$exact, label = value)
    expect_identical(ordinate$behavior, behavior, label = value)
    expect_match(ordinate$reason, pattern, fixed = TRUE, label = value)
    status <- prior_ordinate_status(density, value)
    expect_false(status$eligible, label = value)
    expect_identical(status$condition, "BayesTools_inexact_ordinate", label = value)
  }
  side <- "within the rounding of the upper end of the prior support"
  # the double nearest to an irrational end (0.6^2 3, sqrt(0.37)), and the
  # doubles within its rounding below it, are refused as images certified not
  # to be a double
  inexact <- "certified not to be a double"
  near <- "changes its density by more than a relative 1e-4"
  variance <- .prior_allocation_product_density(prior("point", list(2.5)), list(.prior_allocation_share(1, .3, 3, 1)),
                                                square = TRUE)
  # the end t^2 k = 18.75 is a double, certified by error-free arithmetic: its
  # ordinate is the limit from inside (infinite), the next double above it is
  # outside the support, and the doubles below it are resolved (reference
  # 0.3 (1 - u)^-0.7 / 18.75, 1 - u = (18.75 - y) / 18.75 from the exact
  # difference 18.75 - y)
  at_end <- prior_density_ordinate(variance, 18.75)
  expect_identical(at_end[c("behavior", "exact")], list(behavior = "infinite", exact = TRUE))
  next_above <- prior_density_ordinate(variance, 18.750000000000007)
  expect_identical(next_above[c("behavior", "log_density", "exact")], list(behavior = "zero", log_density = -Inf, exact = TRUE))
  for(y in c(18.749999999999982, 18.75 - 2^-48)){
    next_below <- prior_density_ordinate(variance, y)
    expect_true(next_below$exact, label = y)
    expect_lt(abs(next_below$log_density - (log(.3) - .7 * log((18.75 - y) / 18.75) - log(18.75))), 1e-12, label = y)
  }
  above <- prior_density_ordinate(variance, 18.75 * (1 + 1e-12))
  expect_identical(above$behavior, "zero")
  expect_true(above$exact)
  below <- prior_density_ordinate(variance, 18.74999998125)
  expect_true(below$exact)
  expect_lt(abs(exp(below$log_density) / 31924.19624907178995688733 - 1), 1e-10)
  expect_lt(abs(region(variance, 18.74999998125, Inf) / 0.001995262336141119716812707 - 1), 1e-10)

  for(two in c(FALSE, TRUE)){
    multiplier <- if(two) .prior_allocation_share_product(c(.25, .75), c(.3, .3), 3, 1) else .prior_allocation_share(1, .3, 3, 1)
    rounded <- .prior_allocation_product_density(prior("point", list(.6)), list(multiplier), square = TRUE)
    refused(rounded, 1.0799999999999998, "unknown", inexact)
    refused(rounded, 1.0800000000000001, "unknown", side)
  }
  rounded <- .prior_allocation_product_density(prior("point", list(.6)), list(.prior_allocation_share(1, .3, 3, 1)),
                                               square = TRUE)
  inside <- prior_density_ordinate(rounded, 1.0799999989200002)
  expect_true(inside$exact)
  expect_lt(abs(exp(inside$log_density) / 554239.6338403223339565204 - 1), 1e-6)
  draws <- structure(seq(.03, .97, length.out = 257) * 1.08, class = c("marginal_posterior.simple", "marginal_posterior"))
  posterior_metadata(draws, "prior_density") <- rounded
  posterior_metadata(draws, "atoms") <- posterior_atom_attribute()
  posterior_metadata(draws, "support") <- posterior_support_attribute(c(0, 1.08))
  expect_error(hypothesis_BF(draws, hypothesis = "x = 1.0799999999999998", parameter = "x"),
               class = "BayesTools_inexact_ordinate")

  # the SD end sqrt(0.37) is half a unit in the last place above its double
  sd <- .prior_allocation_product_density(prior("point", list(1)), list(.prior_allocation_share(1, .3, .37, 1)))
  refused(sd, sqrt(.37), "unknown", inexact)
  refused(sd, 0.6082762530298214, "regular", near)
  refused(sd, 0.6082762530298208, "regular", near)
  ordinate <- prior_density_ordinate(sd, 0.6082762524215457)
  expect_true(ordinate$exact)
  expect_lt(abs(exp(ordinate$log_density) / 1211516.650500827356798667 - 1), 1e-6)
  expect_lt(abs(region(sd, 0.6082762524215457, Inf) / 0.002456456061206800612056505 - 1), 1e-6)

  # an end far from the value: t = 2^-481, k = 1, at t (1 - 2^-34) the
  # ordinate, the region above it and the public Bayes factor are those of
  # db950c7a (log density 348.904668096464605..., P(Y > y) =
  # 0.001046653771998960... by mpmath at 85 digits, the reviewer's edges.py)
  t <- 2^-481
  tiny <- .prior_allocation_product_density(prior("point", list(t)), list(.prior_allocation_share(1, .3, 1, 1)),
                                            n_grid = 64)
  x <- t * (1 - 2^-34)
  ordinate <- prior_density_ordinate(tiny, x)
  expect_true(ordinate$exact)
  expect_lt(abs(ordinate$log_density - 348.904668096464605031369439331), 1e-10)
  expect_lt(abs(region(tiny, x, Inf) / 0.00104665377199896056879703408 - 1), 1e-10)
  draws <- structure(seq(.03 * t, .97 * t, length.out = 257), class = c("marginal_posterior.simple", "marginal_posterior"))
  posterior_metadata(draws, "prior_density") <- tiny
  posterior_metadata(draws, "atoms") <- posterior_atom_attribute()
  posterior_metadata(draws, "support") <- posterior_support_attribute(c(0, t))
  # the statement's value is the double R's parser reads from the text, a
  # neighbouring double where R's long double is double (Apple silicon); one
  # unit in the last place moves this log density by 4e-6
  statement_value <- format(x, digits = 17)
  x_read <- eval(parse(text = statement_value)[[1L]])
  bf <- hypothesis_BF(draws, hypothesis = paste("x =", statement_value), parameter = "x", include_densities = TRUE)
  expect_lt(abs(log(bf$prior_density) - prior_density_ordinate(tiny, x_read)$log_density), 1e-10)
  if(identical(x_read, x)){
    expect_lt(abs(log(bf$prior_density) - 348.904668096464605031369439331), 1e-10)
  }

  # the image of a bound of a scale prior within its rounding of the share's
  # end: exp(1) on [1, Inf) times sqrt(3 S) next to the SD sqrt(3), whose
  # image 0.99999999999999989 of the bound 1 lies one unit in the last place
  # below the share's end, and U[0.9, 1] times sqrt(1e20 S_1 S_2) at the SD
  # 10000000000.000002, whose log image of the bound 1 lies 4.4e-16 above the
  # end 0 of the law, where a certificate had admitted a flat integrand that
  # the rounded factor argument kept positive (the reviewer's cert.R). The
  # corner 1 * sqrt(3 * 1) is irrational: no double is the image, so the
  # double sqrt(3) nearest to it is refused as well, as are the doubles next
  # to it.
  for(b in c(.5, 2)){
    density <- .prior_allocation_product_density(prior("exp", list(1), list(1, Inf)),
                                                 list(.prior_allocation_share(1, b, 3, 1)), n_grid = 1024)
    # sqrt(3) and the doubles next to it (spacing 2^-52 in [1, 2))
    for(x in sqrt(3) + c(-1, 0, 1) * 2^-52){
      ordinate <- prior_density_ordinate(density, x)
      expect_false(ordinate$exact, label = paste(b, x))
      expect_match(ordinate$reason, "image of a truncation bound of the scale prior", fixed = TRUE, label = paste(b, x))
    }
  }
  density <- .prior_allocation_product_density(prior("uniform", list(.9, 1)),
                                               list(.prior_allocation_share_product(c(.25, .75), c(.3, .3), 1e20, 1)),
                                               n_grid = 1024)
  # the image 1 sqrt(1e20) = 1e10 of the bound 1 is a double, certified by
  # error-free arithmetic, and the outer end of the support: the next double
  # above it is outside the support
  ordinate <- prior_density_ordinate(density, 10000000000.000002)
  expect_identical(ordinate[c("behavior", "log_density", "exact")], list(behavior = "zero", log_density = -Inf, exact = TRUE))
})

test_that("the rounding of a point scale's end, carried through the density, refuses unresolved ordinates", {

  # The margin |e| 4 eps |top| / 1e-4 covered only the end's power
  # h ~ (-u)^e: a Beta(1e14, 1) share (e = 0), whose density e^(1e14 u) moves
  # by 1e14 times the rounding of u, was 1.6% off 4 units in the last place
  # below the SD end 0.3 sqrt(1.5) with an exact flag, and two Beta(1e12, 1)
  # shares (e = 1) 1.5e-4 off on both scales (the reviewer's point.R and its
  # references by mpmath at 85 digits, .work/tmp/alloc-defects/review3). The
  # rounding of the mapped argument, carried through h, is compared with the
  # tolerance: these are refused, also in the bulk of the concentrated two
  # shares, which double precision does not resolve.
  refused <- function(route, value){
    ordinate <- .prior_density_route_ordinate(route, value)
    expect_false(ordinate$exact, label = value)
    expect_identical(ordinate$behavior, "regular", label = value)
    expect_match(ordinate$reason, "changes its density by more than a relative 1e-4", fixed = TRUE, label = value)
    expect_true(is.na(.prior_density_route_density(route, value)), label = value)
  }
  leaf <- function(t, multiplier, square){
    .prior_allocation_leaf_route(list(point = t), multiplier, 1024L, if(square) list(a = 0, b = 2))
  }
  refused(leaf(.3, .prior_allocation_share(1e14, 1, 1.5, 1), FALSE), 0.36742346141747634)
  for(square in c(FALSE, TRUE)){
    route <- leaf(.3, .prior_allocation_share_product(c(1e12, 1e12), c(1, 1), 1.5, 1), square)
    refused(route, route$spec$top - 1.04e4 * route$spec$top_rounding)
    refused(route, route$spec$top * (1 - 2e-12))
  }

  # far enough from the end its rounding stays below the tolerance: t = 2^-481,
  # k = 1 and a Beta(1, 0.3) share at t (1 - 2^-m) (SD) and t^2 (1 - 2^-m)
  # (variance) are exact and the closed forms
  # log(0.6) + log1p(-2^-m) - log(t) - 0.7 log(2^(1 - m) - 2^(-2 m)) and
  # log(0.3) + 0.7 m log(2) - 2 log(t) for m = 31 to 40 (the ends t and t^2
  # are doubles, certified by error-free arithmetic, so their rounding is
  # zero); at the irrational SD end t sqrt(2), 2^-38 below it, the rounding
  # 4 eps of the end moves h ~ (-u)^-0.7 by 1.7e-4 and the ordinate is refused
  t <- 2^-481
  refused(leaf(t, .prior_allocation_share(1, .3, 2, 1), FALSE),
          leaf(t, .prior_allocation_share(1, .3, 2, 1), FALSE)$spec$top * (1 - 2^-38))
  for(square in c(FALSE, TRUE)){
    route <- leaf(t, .prior_allocation_share(1, .3, 1, 1), square)
    for(m in 31:40){
      value <- if(square) t^2 * (1 - 2^-m) else t * (1 - 2^-m)
      expected <- if(square) log(.3) + .7 * m * log(2) - 2 * log(t) else
        log(.6) + log1p(-2^-m) - log(t) - .7 * log(2^(1 - m) - 2^(-2 * m))
      ordinate <- .prior_density_route_ordinate(route, value)
      expect_true(ordinate$exact, label = paste(square, m))
      expect_lt(abs(ordinate$log_density - expected), 1e-9, label = paste(square, m))
      expect_lt(abs(log(.prior_density_route_density(route, value)) - expected), 1e-9, label = paste(square, m))
    }
  }
})

test_that("the end of a point scale is t sqrt(k), and t (t k) for the variance", {

  # t = 1.1 2^-537, k = 2^1000, uniform shares, the variance (t (t k)): t^2 rounded to
  # the smallest subnormal, so the end t^2 k was 2^-74 = 5.29e-23 instead of
  # 6.41e-23, the density 21% high (57% for two shares) and values above
  # 2^-74 certified zero with error 0; the public point and region Bayes
  # factors (0.97276485412338 and 0.87777046302373 at db950c7a) failed on a
  # zero prior. References: mpmath at 85 digits (the reviewer's
  # point-reference.py, .work/tmp/alloc-defects/review3/probes-codex): value,
  # log density and P(Y > value) of one share, then of two.
  t <- 1.1 * 2^-537
  k <- 2^1000
  route <- function(two){
    .prior_density_route_allocation_product(list(
      source_prior = prior("point", list(t)), n_grid = 1024L, output_transformation_arguments = list(a = 0, b = 2),
      multipliers = list(if(two) .prior_allocation_share_product(c(1, 1), c(1, 1), k, 1) else .prior_allocation_share(1, 1, k, 1))
    ))
  }
  references <- list(
    c(4.7645603283054395e-23, 51.102271001827303, 0.25619834710743812, 49.884810564495643, 0.036047282859645965),
    c(5.2939559203393959e-23, 51.102271001827303, 0.17355371900826166, 49.444799526873936, 0.016016231728388127)
  )
  for(two in c(FALSE, TRUE)){
    leaf <- route(two)
    expect_identical(leaf$components[[1L]]$spec$top, t * (t * k), label = two)
    for(reference in references){
      info <- paste(two, reference[1L])
      ordinate <- .prior_density_route_ordinate(leaf, reference[1L])
      tail <- .prior_density_route_region(leaf, list(intervals = .prior_region_intervals(reference[1L], Inf),
                                                     contains = function(x) x > reference[1L]))
      expect_true(ordinate$exact, label = info)
      expect_true(tail$converged, label = info)
      if(two){
        expect_lt(abs(ordinate$log_density - reference[4L]), 1e-5, label = info)
        expect_lt(abs(tail$probability / reference[5L] - 1), 1e-6, label = info)
      }else{
        expect_lt(abs(ordinate$log_density - reference[2L]), 1e-10, label = info)
        expect_lt(abs(tail$probability / reference[3L] - 1), 1e-10, label = info)
      }
    }
  }
  density <- .prior_allocation_product_density(prior("point", list(t)), list(.prior_allocation_share(1, 1, k, 1)),
                                               n_grid = 64L, square = TRUE)
  top <- t * (t * k)
  draws <- structure(seq(.03 * top, .97 * top, length.out = 257), class = c("marginal_posterior.simple", "marginal_posterior"))
  posterior_metadata(draws, "prior_density") <- density
  posterior_metadata(draws, "atoms") <- posterior_atom_attribute()
  posterior_metadata(draws, "support") <- posterior_support_attribute(c(0, top))
  x <- "5.2939559203393959e-23"
  point <- hypothesis_BF(draws, hypothesis = paste("x =", x), parameter = "x")
  region <- hypothesis_BF(draws, hypothesis = paste("x >", x), parameter = "x")
  expect_lt(abs(attr(point, "raw_BF")[[1L]] / 0.97276485412338054 - 1), 1e-8)
  expect_lt(abs(attr(region, "raw_BF")[[1L]] / 0.87777046302373152 - 1), 1e-8)

  # an end that double precision does not represent refuses the leaf: the
  # variance end 1e-400 of t = 1e-200, k = 1
  expect_error(.prior_allocation_point_map(1e-200, 1, list(a = 0, b = 2)), class = "BayesTools_numerical_condition")
  expect_error(.prior_allocation_point_map(1e-160, 1e-320, NULL), class = "BayesTools_numerical_condition")
})

test_that("point-scale regions refuse collapsed and unresolved intervals instead of dropping their mass", {

  # The variance of a point scale 1 times k S, k = 1: S ~ Beta(a, 1) on [0, 1].
  # The region (0.125, 0.12500000000000003) has probability 2.8e-17 (a = 1),
  # but both endpoints map to log(0.125): the interval was dropped and the
  # probability reported as 0 with error 0. Distinct endpoints that collapse
  # are refused with a numerical condition, as db950c7a did; an interval that
  # survives the map but is a few units in the last place wide, or ends next
  # to the end of the support, has a probability whose error (the rounding of
  # the mapped endpoints and of the tails) exceeds 1e-4 of it and is refused;
  # a wider one is resolved (reference sqrt(hi) - sqrt(lo) for a = 0.5, mpmath
  # at 50 digits).
  route <- function(a, point = 1, b = 1, k = 1){
    .prior_density_route_allocation_product(list(
      source_prior = prior("point", list(point)), n_grid = 1024L,
      multipliers = list(.prior_allocation_share(a, b, k, 1)), output_transformation_arguments = list(a = 0, b = 2)
    ))
  }
  region <- function(route, lower, upper){
    .prior_density_route_region(route, list(intervals = .prior_region_intervals(lower, upper),
                                            contains = function(x) x > lower & x < upper))
  }
  for(a in c(.5, 1, 2)){
    expect_error(region(route(a), .125, 0.12500000000000003), class = "BayesTools_numerical_condition")
    narrow <- region(route(a), .5, 0.50000000000000011)
    expect_false(narrow$converged, label = a)
    expect_true(is.na(narrow$probability), label = a)
    expect_match(narrow$messages, "relative error estimate", fixed = TRUE)
  }
  wide <- region(route(.5), .5, 0.500000001110223)
  expect_true(wide$converged)
  expect_lt(abs(wide$probability / 7.850462289060993305752509e-10 - 1), 1e-6)
  expect_gt(wide$absolute_error, 0)
  # next to the end 18.75 of t = 2.5, k = 3 and a Beta(1, 0.3) share, the
  # tail above 18.749999999999982 was 11% high (3.45e-5 against 3.11e-5) with
  # an error of 0; the end is a double, certified by error-free arithmetic, and
  # the tail is (1 - u)^0.3 with 1 - u = (18.75 - y) / 18.75 (an exact
  # difference), while next to the end 0.6^2 3, which is no double, it is refused
  near <- region(route(1, 2.5, .3, 3), 18.749999999999982, Inf)
  expect_true(near$converged)
  expect_lt(abs(near$probability / ((18.75 - 18.749999999999982) / 18.75)^.3 - 1), 1e-10)
  expect_error(region(route(1, .6, .3, 3), 1.0799999999999998, Inf), class = "BayesTools_numerical_condition")
  # a probability below .Machine$double.xmin / 1e-4 is not carried to the
  # tolerance: the variance S, S ~ Beta(2, 1) (P(S < y) = y^2), on
  # (0, 1e-161) was 1.2% low and on (0, 1.9e-162) zero, both converged with an
  # error of 0; they are refused, and (0, 1e-140) is right
  for(upper in c(1e-161, 1.9e-162)){
    expect_error(region(route(2), 0, upper), "below the resolution of double precision",
                 class = "BayesTools_numerical_condition")
  }
  tiny <- region(route(2), 0, 1e-140)
  expect_true(tiny$converged)
  expect_lt(abs(tiny$probability / 1e-140^2 - 1), 1e-10)
  # two Beta(1, 0.3) shares: the variance endpoints 0.081333659013190035 and
  # 0.081333659013190049 map to distinct u but one w = (-u)^0.6 of the
  # quadrature; alone the interval gave the generic zero-integral diagnostic,
  # and in a union with (0.999, 1.1) it disappeared. It is a collapsed
  # inversion.
  two <- .prior_density_route_allocation_product(list(
    source_prior = prior("point", list(1)), n_grid = 1024L, output_transformation_arguments = list(a = 0, b = 2),
    multipliers = list(.prior_allocation_share_product(c(1, 1), c(.3, .3), 1, 1))
  ))
  ends <- c(0.081333659013190035, 0.081333659013190049)
  expect_error(region(two, ends[1L], ends[2L]), "collapsed", class = "BayesTools_numerical_condition")
  expect_error(region(two, c(ends[1L], .999), c(ends[2L], 1.1)), "collapsed", class = "BayesTools_numerical_condition")
})

test_that("one-share allocated SDs keep the image of a truncation bound of the scale prior", {

  # Y = T sqrt(2 S), S ~ Beta(1, 2). The image s = (y / q)^2 / 2 of a finite
  # bound q of T is a jump of the integrand over the share. At small SDs the
  # quantile images crowd next to it within the merge width of 1e-9 and the
  # bound's image was merged away, so the piece across the jump missed the
  # mass in between with no sign in its error estimate: exact ordinates were
  # 2.1% low at 0.01 for an exp(1) scale on [50, Inf), 0.1% at 0.3, and 0.3%
  # at 0.001 for Cauchy and inverse-gamma scales on [2, Inf); at 1e-4 the
  # exp(1) ordinate was refused as zero. References: f(y) = int f_T(t)
  # f_W(y / t) / t dt, W = sqrt(2 S), by mpmath 1.3.0 tanh-sinh quadrature at
  # 70 digits over t split at the bounds and at the share's edge t = y / sqrt(2)
  # (90 digits agree within 1e-15; R's integrate() within 2e-15). The
  # half-normal scale is an untruncated control.
  ordinates <- function(source, y){
    density <- .prior_allocation_product_density(source, list(.prior_allocation_share(1, 2, 2, 1)), n_grid = 1024)
    lapply(y, function(value) prior_density_ordinate(density, value))
  }
  check <- function(source, y, reference, label){
    results <- ordinates(source, y)
    expect_true(all(vapply(results, `[[`, logical(1), "exact")), label = label)
    log_density <- vapply(results, `[[`, numeric(1), "log_density")
    expect_lt(max(abs(log_density - log(reference))), 1e-4, label = label)
  }
  check(prior("exp", list(1), list(50, Inf)), c(1e-4, .01, .03, .1, .3),
        c(7.697801397687759e-08, 7.697801249357612e-06, 2.309340018779329e-05,
          7.697786563204508e-05, 2.309300366165947e-04), "exp(1) on [50, Inf)")
  check(prior("cauchy", list(0, 1), list(2, Inf)), 1e-3, 1.568104208297248e-04, "Cauchy on [2, Inf)")
  check(prior("invgamma", list(1, 1), list(2, Inf)), 1e-3, 1.462647831596638e-04, "inverse gamma on [2, Inf)")
  check(prior("normal", list(0, 1), list(0, Inf)), c(1e-3, .3, 2),
        c(1.502506684173231, 0.9974399392665542, 0.05829194611968500), "half-normal")

  # the region probability of the exp(1) scale on [50, Inf) and the point and
  # region Bayes factors that use the route: P(Y < y) = int_50^Inf e^(50 - t)
  # (y^2 / t^2 - y^4 / (4 t^4)) dt (the Beta(1, 2) share's CDF 1 - (1 - s)^2),
  # by mpmath at 50 digits
  density <- .prior_allocation_product_density(prior("exp", list(1), list(50, Inf)),
                                               list(.prior_allocation_share(1, 2, 2, 1)), n_grid = 1024)
  route <- .prior_density_route_from_adaptive(attr(density, "adaptive_evaluation"))
  for(case in list(c(.01, 3.848900661765051293431802e-8), c(.3, 0.000034639805891075433306768))){
    region <- .prior_density_route_region(route, list(intervals = .prior_region_intervals(0, case[1L]),
                                                      contains = function(x) x > 0 & x < case[1L]))
    expect_lt(abs(region$probability / case[2L] - 1), 1e-6, label = case[1L])
  }
  set.seed(1)
  draws <- structure(abs(stats::rnorm(20000, .3, .1)), class = c("marginal_posterior.simple", "marginal_posterior"))
  posterior_metadata(draws, "prior_density") <- density
  posterior_metadata(draws, "atoms") <- posterior_atom_attribute()
  posterior_metadata(draws, "support") <- posterior_support_attribute(c(0, Inf))
  point <- hypothesis_BF(draws, hypothesis = "x = 0.3", parameter = "x", include_densities = TRUE)
  expect_lt(abs(point$prior_density / 2.309300366165947e-04 - 1), 1e-4)
  region <- hypothesis_BF(draws, hypothesis = "x < 0.3", parameter = "x")
  posterior_odds <- mean(draws < .3) / mean(draws >= .3)
  prior_odds <- 0.000034639805891075433306768 / (1 - 0.000034639805891075433306768)
  expect_lt(abs(as.data.frame(region)$BF10 / (posterior_odds / prior_odds) - 1), 1e-6)

  # Next to the end 2 sqrt(2) of the support with a scale bounded above
  # (normal(0, 1) on [0, 2]) the integrand lives on [s_U, 1], and the jump at
  # s_U is located to about 1e-16: at a relative distance 1e-13 from the end
  # the value was 5e-4 low with a quadrature error estimate of 1e-14. The
  # location's rounding enters the error estimate, so such values are refused;
  # at 1e-9 the value is exact (reference as above).
  results <- ordinates(prior("normal", list(0, 1), list(0, 2)), c(2.8284271219177635, 2.8284271247459074))
  expect_true(results[[1L]]$exact)
  expect_lt(abs(results[[1L]]$log_density - log(3.199780061236119e-19)), 1e-4)
  expect_false(results[[2L]]$exact)
  expect_identical(results[[2L]]$behavior, "regular")
  expect_true(is.na(results[[2L]]$log_density))
  # the plotted value there is a display estimate, not an exact density: it
  # is drawn (5.3e-4 below the reference 3.1963603380538713e-27, mpmath at 60
  # digits in the reviewer's reference.py) while the ordinate is refused
  upper <- .prior_allocation_product_density(prior("normal", list(0, 1), list(0, 2)),
                                             list(.prior_allocation_share(1, 2, 2, 1)), n_grid = 1024)
  plotted <- .prior_density_route_density(.prior_density_route_from_adaptive(attr(upper, "adaptive_evaluation")),
                                          2.8284271247459074)
  expect_true(is.finite(plotted) && plotted > 0)
  expect_lt(abs(plotted / 3.1963603380538713e-27 - 1), 1e-3)
  expect_false(prior_ordinate_status(upper, 2.8284271247459074)$eligible)
})

test_that("one-share allocated SDs keep their bound images at a share scale near the smallest normal double", {

  # T ~ U[1, 2] times sqrt(k S), S ~ Beta(1, 1), k = .Machine$double.xmin: for
  # x < sqrt(k) the density is f(x) = int_1^2 2 x / (k t^2) dt = x / k and
  # P(0 < X < x) = int_1^2 x^2 / (k t^2) dt = x^2 / (2 k) (closed forms).
  # k s and (x / q)^2 rounded to subnormals before the scaling by k: the image
  # of the bound 2 was 2.22e-16 instead of 1.67e-16, and exact ordinates were
  # 12% to 32% off (2.28e146 at x = 3.85e-162 against 1.73e146); the region
  # probability was 2.12e-16 against 3.33e-16.
  k <- .Machine$double.xmin
  density <- .prior_allocation_product_density(prior("uniform", list(1, 2)), list(.prior_allocation_share(1, 1, k, 1)),
                                               n_grid = 1024)
  for(n in c(1.3, 2, 3)){
    x <- sqrt(2^-1074) * sqrt(n)
    ordinate <- prior_density_ordinate(density, x)
    expect_true(ordinate$exact, label = n)
    expect_lt(abs(ordinate$log_density - log(x / k)), 1e-10, label = n)
  }
  x <- sqrt(2^-1074) * sqrt(3)
  route <- .prior_density_route_from_adaptive(attr(density, "adaptive_evaluation"))
  region <- .prior_density_route_region(route, list(intervals = .prior_region_intervals(0, x),
                                                    contains = function(value) value > 0 & value < x))
  expect_lt(abs(region$probability / ((x / sqrt(k))^2 / 2) - 1), 1e-12)
  spec <- route$components[[1L]]$spec
  expect_identical(.prior_scale_product_map_inverse(spec, x / 2), (x / 2 / sqrt(k))^2)
  expect_identical(.prior_scale_product_map(spec, 1e-16), sqrt(k) * sqrt(1e-16))
})

test_that("a scale-product piece too narrow for quadrature is bounded, and mixtures keep the cause of a refusal", {

  # An exponential scale on [1, Inf) times sqrt(3 S) at the SD
  # sqrt(3) (1 - 2^-46): the image (1 - 2^-46)^2 of the bound 1 lies 128 units
  # of eps below the share's end, and the protected point left a piece 128
  # units wide, below the cutoff of 4096 units (a conservative policy, not a
  # resolution limit), so both ordinates were refused (at the SD sqrt(3)
  # itself, whose image is within its rounding of the end, they are). The
  # piece is not integrated but bounded (the share's probability of it times
  # the supremum of t f_T(t) / |d|). References: mpmath at 85 digits of
  # f(x) = (2 x / k) int_1^Inf e^(1 - t) f_S(x^2 / (k t^2)) / t^2 dt
  # (.work/tmp/alloc-defects/fix2/py/refs.py).
  references <- c("0.5" = 0.5152129459472247977092907, "2" = 0.3919296839462805831713149)
  for(b in c(.5, 2)){
    density <- .prior_allocation_product_density(prior("exp", list(1), list(1, Inf)),
                                                 list(.prior_allocation_share(1, b, 3, 1)), n_grid = 1024)
    ordinate <- prior_density_ordinate(density, sqrt(3) * (1 - 2^-46))
    expect_true(ordinate$exact, label = b)
    expect_lt(abs(exp(ordinate$log_density) / references[[as.character(b)]] - 1), 1e-6, label = b)
    integration <- .prior_density_ordinate_integration(ordinate$provenance$components[[1L]]$provenance)
    expect_true(any(integration$bounded_pieces), label = b)
  }

  # a mixture (the allocation route) keeps the observed cause of a refused
  # component instead of "no structural value": a uniform scale on
  # [1, 1 + 2^-51] has all its density in the bounded piece between the two
  # bound images, and a requested value with a subnormal distance has no
  # value at full precision
  narrow <- .prior_allocation_product_density(prior("uniform", list(1, 1 + 2^-51)),
                                              list(.prior_allocation_share(1.5, 1, 3, 1)), n_grid = 1024)
  status <- prior_ordinate_status(narrow, 0.1)
  expect_false(status$eligible)
  expect_match(status$reason, "rejected by its diagnostics ('relative error estimate Inf')", fixed = TRUE)
  wide <- .prior_allocation_product_density(prior("uniform", list(1, 2)), list(.prior_allocation_share(1, 1, 1, 1)),
                                            n_grid = 1024)
  ordinate <- prior_density_ordinate(wide, 1e-310)
  expect_false(ordinate$exact)
  expect_match(ordinate$reason, "distance of the requested value", fixed = TRUE)
  expect_no_match(prior_ordinate_status(wide, 1e-310)$reason, "no structural value", fixed = TRUE)
})

test_that("two-share allocated SDs keep the images of a truncation bound of the scale prior", {

  # T ~ U[1, 1 + 2^-25] times sqrt(3 S_1 S_2), S_1 ~ Beta(0.25, 0.3),
  # S_2 ~ Beta(0.75, 0.3): the log images of the two bounds of T are 6e-8
  # apart, and the merge width of 1e-9 (relative in u) removed the image
  # -14.914122846632383 of the bound 1 in favour of a quantile image 1.2e-9
  # away, so the ordinate at SD 0.001 was 2.0% low (8.4891) with an exact
  # flag, in single and batched (plotted) evaluations. References: the
  # average over T of the density of T sqrt(3 P), where sqrt(P) has the
  # Beta(0.5, 0.6) law (Gamma duplication), by mpmath at 60 and 85 digits (the
  # reviewer's reference.py and focus_ref.py); the kernel of the law is
  # accepted at 1e-6.
  source <- prior("uniform", list(1, 1 + 2^-25))
  multiplier <- .prior_allocation_share_product(c(.25, .75), c(.3, .3), 3, 1)
  for(square in c(FALSE, TRUE)){
    density <- .prior_allocation_product_density(source, list(multiplier), square = square)
    route <- .prior_density_route_from_adaptive(attr(density, "adaptive_evaluation"))
    value <- if(square) 9.9999999999999995e-7 else .001
    reference <- if(square) 4331.1675333529804109883715445489 else 8.6623350667059604379129001159715
    ordinate <- prior_density_ordinate(density, value)
    expect_true(ordinate$exact, label = square)
    expect_lt(abs(exp(ordinate$log_density) / reference - 1), 1e-5, label = square)
    expect_lt(abs(.prior_density_route_density(route, value) / reference - 1), 1e-5, label = square)
  }

  # the closed-form bound of the law's probability of a short interval
  # (.prior_beta_product_log_interval_bound()) holds the kernel's estimate of
  # it, without being far above it
  law <- .prior_beta_product_law(c(.25, .75), c(.3, .3))
  for(interval in list(c(-2, -2 + 1e-10), c(-15, -15 + 1e-12), c(-1e-6, 0))){
    width <- diff(interval)
    estimate <- exp(.prior_beta_product_log_h(law, mean(interval))) * width
    bound <- exp(.prior_beta_product_log_interval_bound(law, interval[1L], interval[2L]))
    if(interval[2L] < 0){
      expect_gte(bound, estimate * (1 - 1e-4))
      expect_lt(bound, 1e3 * estimate)
    }else{
      # next to u = 0, where h ~ (-u)^(b_1 + b_2 - 1) is singular, against
      # the probability by quadrature
      probability <- .prior_beta_product_probability(law, interval[1L], interval[2L], 4096L)$value
      expect_gte(bound, probability)
    }
  }
})

test_that("two-share allocated SDs end their hull at 2 sqrt(k) and check bound images before certifying zero", {

  # T ~ U(1, 2) times sqrt(k S_1 S_2), uniform shares: the hull ended at
  # 2 exp(log(k) / 2), a few units in the last place below the end 2 sqrt(k)
  # (2.8544953854119068e45 against 2.8544953854119198e45 for k = 2^300), and
  # the hull certified values between them zero, with an upper tail of
  # probability 0 and error 0 (analytic density 6.9e-75 and tail 1.5e-44 at
  # the midpoint; the reviewer's hull.R and scale-reference.py,
  # .work/tmp/alloc-defects/review3). The hull now ends at 2 sqrt(k), and an
  # ordinate or a region endpoint whose image of the bound 2 lies within its
  # band of the end 0 of the law is refused before the hull certifies
  # anything, on the SD and, after inversion, on the variance; values clearly
  # above the end are zero. The images 2 sqrt(k) = 2^(1 + power / 2) and 4 k
  # of the bound 2 are doubles, certified by error-free arithmetic: values
  # above them are zero (an ordinate; a region with that endpoint is still
  # refused), and the value between the rounded end and the end, a neighbour
  # served from its side, has a density (6.9e-75 at k = 2^300) that the
  # quadrature does not resolve, so it is refused with a classed condition.
  region <- function(route, lower){
    .prior_density_route_region(route, list(intervals = .prior_region_intervals(lower, Inf),
                                            contains = function(v) v > lower))
  }
  for(power in c(300, 700, 900)) for(square in c(FALSE, TRUE)){
    info <- paste(power, square)
    k <- 2^power
    density <- .prior_allocation_product_density(prior("uniform", list(1, 2)),
                                                 list(.prior_allocation_share_product(c(1, 1), c(1, 1), k, 1)),
                                                 n_grid = 64L, square = square)
    route <- .prior_density_route_from_adaptive(attr(density, "adaptive_evaluation"))
    leaf <- if(identical(route$type, "mixture")) route$components[[1L]] else route
    if(identical(leaf$type, "transform")) leaf <- leaf$source
    expect_identical(.prior_scale_product_hull(leaf$spec), c(0, 2 * sqrt(k)), info = info)
    end <- if(square) 4 * k else 2 * sqrt(k)
    rounded <- 2 * exp(log(k) / 2)
    if(square) rounded <- rounded^2
    for(x in c((rounded + end) / 2, end * (1 + 2^-50))){
      ordinate <- prior_density_ordinate(density, x)
      if(x > end){
        expect_true(ordinate$exact, label = paste(info, x))
        expect_identical(ordinate$log_density, -Inf, label = paste(info, x))
      }else{
        expect_false(ordinate$exact, label = paste(info, x))
        expect_identical(prior_ordinate_status(density, x)$condition, "BayesTools_inexact_ordinate",
                         label = paste(info, x))
      }
      expect_error(region(route, x), class = "BayesTools_numerical_condition", label = paste(info, x))
    }
    above <- end * (1 + 1e-9)
    ordinate <- prior_density_ordinate(density, above)
    expect_true(ordinate$exact, label = info)
    expect_identical(ordinate$log_density, -Inf, label = info)
    expect_identical(region(route, above)$probability, 0, label = info)
  }
})

test_that("the location error of a scale product bounds the integral over the band of a bound's image", {

  # A uniform scale on [1, 1 + 2^-51] times sqrt(3 S), S ~ Beta(1.5, 1), at
  # SD 0.1: the integrand over the share lives between the two bound images,
  # which are a few units in the last place apart, so both ends of each band
  # lie outside it and the integrand there was zero; the location error was
  # zero where the whole density (2e15 times a width of 3e-18) is at stake.
  # The bound is the band's share probability times the supremum of
  # t f_T(t) / |d| over the support: at least the density itself,
  # f(0.1) = 3 (0.1)^2 / 3^1.5 (1 + O(2^-51)) = 0.01 / sqrt(3) (closed form of
  # the density 3 w^2 / k^1.5 of W = sqrt(k S) at T = 1), so the value is
  # refused.
  spec <- .prior_scale_product_spec(
    offset = 0, scale = 1, factor = prior("uniform", list(1, 1 + 2^-51)),
    multiplier = prior("beta", list(alpha = 1.5, beta = 1)),
    sources = list(additive = character(), multiplied = "scale", multiplier = "share"),
    map = list(type = "sqrt", scale = 3)
  )
  setup <- .prior_scale_product_breakpoint_setup(spec)
  reference <- 0.01 / sqrt(3)
  expect_gte(.prior_scale_product_location_error(spec, 0.1, setup), reference * (1 - 1e-12))
  ordinate <- .prior_scale_product_ordinate(spec, 0.1, 1024L)
  expect_false(ordinate$exact)
  expect_true(is.na(ordinate$log_density))

  # the supremum of a density on an interval: at the stationary point inside
  # (the normal mean), at the nearer end otherwise, infinite at a singular end
  normal <- prior("normal", list(1, 2))
  expect_equal(.prior_density_interval_log_supremum(normal, 0, 3), stats::dnorm(1, 1, 2, log = TRUE) + log1p(1e-8))
  expect_equal(.prior_density_interval_log_supremum(normal, 2, 3), stats::dnorm(2, 1, 2, log = TRUE) + log1p(1e-8))
  expect_identical(.prior_density_interval_log_supremum(prior("beta", list(1, .5)), .5, 1), Inf)
  expect_identical(.prior_density_interval_log_supremum(normal, 5, 4), -Inf)

  # concentrated modes: the density was evaluated at the rounded mode, far
  # outside the peak (lognormal(0.1, 1e-18) on [1.1, 1.11]: e^-2367 against
  # e^40.43), or the mode below the double range was left out (lognormal(0, 30)
  # on [0, 1e-300], mode 1.4e-391), and likewise for shifted moment and
  # inverse-moment priors with tau = 2^-120 on [1, 1 + 2^-52]. The bound is at
  # least the closed-form maximum (mpmath at 60 digits, the reviewer's
  # bounds.py), and the narrow share interval of the scale product of that
  # lognormal with sqrt(S), S ~ Beta(1, 1), at the SD 0.5 holds the mass
  # 0.5 exp(-0.2) of the ordinate integral, so its bounded piece has that
  # much error instead of 0.
  cases <- list(
    list(prior("lognormal", list(.1, 1e-18)), 1.1, 1.11, 40.4275931406881494934499772702),
    list(prior("lognormal", list(0, 30)), 0, 1e-300, 445.679864085133171882806433572),
    list(prior("moment", list(location = 1, tau = 2^-120, order = 1)), 1, 1 + 2^-52, 40.3630394809519911326708296725),
    list(prior("invmoment", list(location = 1, tau = 2^-120, order = 1, df = 3)), 1, 1 + 2^-52,
         41.0959074323518544062139099762)
  )
  for(case in cases){
    bound <- .prior_density_interval_log_supremum(case[[1L]], case[[2L]], case[[3L]])
    expect_gte(bound, case[[4L]], label = case[[1L]]$distribution)
    expect_lt(bound, case[[4L]] + 1e-6, label = case[[1L]]$distribution)
  }
  spec <- .prior_scale_product_spec(
    offset = 0, scale = 1, factor = prior("lognormal", list(.1, 1e-18)),
    multiplier = prior("beta", list(alpha = 1, beta = 1)),
    sources = list(additive = character(), multiplied = "scale", multiplier = "share"),
    map = list(type = "sqrt", scale = 1)
  )
  piece <- .prior_scale_product_bounded_piece(function(lower, upper){
    .prior_scale_product_interval_bound(spec, .5, lower, upper)
  })(0.20468268826949471, 0.20468268826949615)
  expect_identical(piece$value, 0)
  expect_gte(piece$abs.error, 0.40936537653899092479)
})

test_that("density suprema stay bounds at extreme parameters", {

  # The normal and lognormal bounds squared the distance and the SD
  # separately, which under- or overflow (normal(0, 1e-162) on
  # [2e-162, 3e-162], normal(0, 5e153) on [1.4e154, 1.5e154] and
  # lognormal(0, 1e90) on [0.5, 2] were bounded by -Inf), and the closed-form
  # mode heights cancel for large shapes (Gamma(1e14, 1e14): 14.5 against a
  # log density of 15.2 in the interval). The distance is standardized before
  # it is squared and each height is raised by 8 eps times the magnitudes of
  # its terms, so every bound is at least the log density at a point of the
  # interval, or there is none (NA; the reviewer's bounds.R,
  # .work/tmp/alloc-defects/review3).
  cases <- list(
    list(prior("normal", list(0, 1e-162)), 2e-162, 3e-162, stats::dnorm(2e-162, 0, 1e-162, log = TRUE)),
    list(prior("normal", list(0, 5e153)), 1.4e154, 1.5e154, stats::dnorm(1.4e154, 0, 5e153, log = TRUE)),
    list(prior("normal", list(0, 1e155)), -1e155, 1e155, stats::dnorm(0, 0, 1e155, log = TRUE)),
    list(prior("lognormal", list(0, 1e90)), .5, 2, stats::dlnorm(.5, 0, 1e90, log = TRUE)),
    list(prior("lognormal", list(700, 1e-150)), exp(700) * (1 + 1e-12), exp(700) * (1 + 2e-12),
         stats::dlnorm(exp(700) * (1 + 1e-12), 700, 1e-150, log = TRUE)),
    list(prior("gamma", list(1e14, 1e14)), 1 - 1e-5, 1 + 1e-5, stats::dgamma((1e14 - 1) / 1e14, 1e14, 1e14, log = TRUE)),
    list(prior("invgamma", list(1e14, 1e14)), 1 - 1e-5, 1 + 1e-5,
         stats::dgamma((1e14 + 1) / 1e14, 1e14, 1e14, log = TRUE) - 2 * log(1e14 / (1e14 + 1))),
    list(prior("beta", list(1e14, 1e14)), .5 - 1e-5, .5 + 1e-5, stats::dbeta(.5, 1e14, 1e14, log = TRUE)),
    list(prior("t", list(0, 1, 1e15)), -.1, .1, stats::dt(0, 1e15, log = TRUE))
  )
  for(case in cases){
    info <- paste(case[[1L]]$distribution, case[[2L]])
    bound <- .prior_density_interval_log_supremum(case[[1L]], case[[2L]], case[[3L]])
    expect_true(is.na(bound) || bound >= case[[4L]], label = info)
  }
  # ordinary bounds stay tight (within 1e-6 of the height in the interval)
  expect_lt(.prior_density_interval_log_supremum(prior("normal", list(0, 1e-162)), 2e-162, 3e-162) -
              stats::dnorm(2e-162, 0, 1e-162, log = TRUE), 1e-6)
  expect_lt(.prior_density_interval_log_supremum(prior("gamma", list(2, 3)), 0, 1) -
              stats::dgamma(1 / 3, 2, 3, log = TRUE), 1e-6)

  # the narrow piece next to the bound image of a half-normal(1e-162) scale
  # times sqrt(S_1 S_2) (uniform shares) at the SD 1.5e-162 was omitted with
  # value 0 and error 0; its bound is at least the positive lower bound
  # (hi - lo) min(h) 2 phi(max t) / max m of its contribution, 2.9287e146
  spec <- .prior_scale_product_spec(
    offset = 0, scale = 1, factor = prior("normal", list(0, 1e-162), list(0, Inf)),
    multiplier = .prior_beta_product_law(c(1, 1), c(1, 1)),
    sources = list(additive = character(), multiplied = "scale", multiplier = "shares"),
    map = list(type = "sqrt_exp", scale = 1)
  )
  lower <- log(.5)
  piece <- .prior_scale_product_bounded_piece(function(a, b){
    .prior_scale_product_interval_bound(spec, 1.5e-162, a, b)
  })(lower, lower + 2^-47)
  expect_identical(piece$value, 0)
  expect_gte(piece$abs.error, 2.9287219639164529e146)
})

test_that("display densities of two-share laws singular at a product of one are batched", {

  # b_1 + b_2 < 1 makes the density of u = log(S_1 S_2) behave as
  # (-u)^(b_1 + b_2 - 1) at u = 0, where the map is sqrt(k) > 0; the coordinate
  # v = -(-u)^(b_1 + b_2) on [-1, 0] removes it, so the display values are
  # batched (accepted at a relative error of 1e-8) instead of one ordinate
  # each (about 60 s for the Dirichlet(0.3, 0.3) x Dirichlet(0.3, 0.3) grid, 73 s
  # for the second law, and one usable knot with n_grid = 32). They meet the
  # per-value ordinates within 1e-6 relative (measured 2e-12); the time bound
  # is generous (about a second each).
  halfnormal <- prior("normal", list(0, 1), list(0, Inf))
  cases <- list(
    list(source = prior("gamma", list(2, 2)), multiplier = .prior_allocation_share_product(c(.3, .3), c(.3, .3), 2, 1)),
    list(source = halfnormal, multiplier = .prior_allocation_share_product(c(.6, 1.1), c(.25, .25), 1, 1)),
    list(source = halfnormal, multiplier = .prior_allocation_share_product(c(.6, 1.1), c(.05, .05), 1, 1))
  )
  for(case in cases){
    for(square in c(FALSE, TRUE)){
      info <- paste(c(case$multiplier$alpha, case$multiplier$beta, square), collapse = " ")
      elapsed <- system.time(
        density <- .prior_allocation_product_density(case$source, list(case$multiplier), square = square)
      )[["elapsed"]]
      expect_lt(elapsed, 20, label = info)
      route <- .prior_density_route_from_adaptive(attr(density, "adaptive_evaluation"))
      x <- density$density$x[unique(round(seq(2, length(density$density$x), length.out = 12)))]
      ordinates <- vapply(x, function(value) exp(.prior_density_route_ordinate(route, value)$log_density), numeric(1))
      expect_lt(max(abs(.prior_density_route_density(route, x) / ordinates - 1)), 1e-6, label = info)
      small <- .prior_allocation_product_density(case$source, list(case$multiplier), n_grid = 32L, square = square)
      expect_gte(length(small$density$x), 30, label = info)
    }
  }
  # a budget that leaves too few usable display values of a two-share law is
  # reported (a scale prior singular at its upper bound 1 takes per-value
  # ordinates, whose rules need more than 16 evaluations); one-share laws keep
  # their earlier results at small budgets: for Gamma(2, 2) times the square
  # root of an arcsine share at 16 to 64, origin/development (ed857748) gives a
  # curve of one knot at 0 and continuous mass 1, without atoms; the knot now
  # holds the exact density there (the rectangle sum of the earlier grid made
  # its height 1)
  expect_error(
    .prior_allocation_product_density(prior("beta", list(.5, .5)),
                                      list(.prior_allocation_share_product(c(1, 2), c(1, 1), 1, 1)), n_grid = 16L),
    "resolved at only 0 of its 16 display values with the evaluation budget n_grid = 16", fixed = TRUE
  )
  for(n_grid in c(16L, 32L, 64L)){
    small <- .prior_allocation_product_density(prior("gamma", list(2, 2)), list(.prior_allocation_share(.5, .5, 1, 1)),
                                               n_grid = n_grid)
    expect_s3_class(small, "prior_linear_density")
    expect_identical(small$density[c("x", "mass")], list(x = 0, mass = 1), info = as.character(n_grid))
    ordinate <- prior_density_ordinate(small, 0)
    expect_true(ordinate$exact, info = as.character(n_grid))
    expect_lt(abs(small$density$y / exp(ordinate$log_density) - 1), 1e-10, label = n_grid)
    expect_identical(nrow(small$points), 0L, info = as.character(n_grid))
  }
})

test_that("allocation multipliers are validated", {

  leaf <- prior("point", list(1))
  expect_error(.prior_allocation_product_density(leaf, list(.prior_allocation_share(1, 1, 2, .6))),
               "Allocation multiplier probabilities must sum to one.", fixed = TRUE)
  expect_error(.prior_allocation_product_density(leaf, list(.prior_allocation_point(1, .5),
                                                            .prior_allocation_share(1, 1, 2, .6))),
               "Allocation multiplier probabilities must sum to one.", fixed = TRUE)
  expect_error(.prior_allocation_product_density(leaf, list(.prior_allocation_share(-1, 1, 2, 1))),
               "Allocation multipliers must be point or Beta-share components", fixed = TRUE)
  expect_error(.prior_allocation_product_density(leaf, list(.prior_allocation_point(-1, 1))),
               "Allocation multipliers must be point or Beta-share components", fixed = TRUE)
  expect_error(.prior_allocation_product_density(leaf, list(.prior_allocation_point(1, NA_real_))),
               "Allocation multipliers must be point or Beta-share components", fixed = TRUE)
  expect_error(.prior_allocation_product_density(leaf, list()),
               "Allocation multipliers must be point or Beta-share components", fixed = TRUE)
  # a product of two shares needs two positive shapes of each kind
  expect_error(.prior_allocation_product_density(leaf, list(.prior_allocation_share_product(c(1, -1), c(1, 1), 2, 1))),
               "Allocation multipliers must be point or Beta-share components", fixed = TRUE)
  expect_error(.prior_allocation_product_density(leaf, list(.prior_allocation_share_product(1, c(1, 1), 2, 1))),
               "Allocation multipliers must be point or Beta-share components", fixed = TRUE)
  # weights are renormalized by their total within the tolerance
  density <- .prior_allocation_product_density(
    leaf, list(.prior_allocation_point(1, .5 + 1e-10), .prior_allocation_share(1, 1, 2, .5)))
  expect_identical(density$points$x, 1)
})

# Plotted curves of the prior densities of the support-edge tests.
.edge_curve <- function(density, ...){
  .prior_linear_density_to_plot_data(density, n_points = 101, ...)$density
}

# The first two points (lower) and the last two points (upper) of a curve: a
# bound repeated with density 0 on the outer side, then its density.
expect_support_edge <- function(curve, lower = NULL, upper = NULL){
  n <- length(curve$x)
  if(!is.null(lower)){
    expect_identical(curve$x[1:2], c(lower$x, lower$x))
    expect_identical(curve$y[1L], 0)
    expect_equal(curve$y[2L], lower$y, tolerance = 1e-12)
  }
  if(!is.null(upper)){
    expect_equal(curve$x[(n - 1L):n], c(upper$x, upper$x), tolerance = 1e-14)
    expect_equal(curve$y[n - 1L], upper$y, tolerance = 1e-12)
    expect_identical(curve$y[n], 0)
  }
}

test_that("plotted prior curves drop to zero at the lower bound of a half-normal prior", {

  # density.prior() repeats a truncation bound with density 0 (truncate_end):
  # a density that jumps from 0 to a positive value at a finite support bound
  # is drawn with a vertical edge, (lower, 0) then (lower, f), and (upper, f)
  # then (upper, 0) at an upper bound. Reference: the closed-form density (the
  # closed-form route is exact, tolerance 1e-12).
  scale <- .86
  half_normal <- .prior_linear_combination_density(
    list(x = prior("normal", list(0, scale), list(0, Inf))), c(x = 1), n_grid = 512
  )
  curve <- .edge_curve(half_normal)
  expect_support_edge(curve, lower = list(x = 0, y = 2 * stats::dnorm(0, 0, scale)))
  expect_length(curve$x, 102L)
  expect_false(is.unsorted(curve$x))
  expect_equal(curve$y[-1L], 2 * stats::dnorm(curve$x[-1L], 0, scale), tolerance = 1e-12)

  # the same prior reached through the posterior-sample metadata, the path of
  # the prior curves of the RoBMA plots
  theta <- .bt_meta_update(
    structure(abs(stats::qnorm(seq(.01, .99, length.out = 64))),
              class = c("mixed_posteriors.simple", "mixed_posteriors"),
              prior_list = list(prior("normal", list(0, scale), list(0, Inf)))),
    prior_density = half_normal
  )
  attached <- .plot_data_attached_prior_density(list(theta = theta), "theta", n_points = 101)$density
  expect_identical(attached, curve)
})

test_that("plotted prior curves drop to zero at both bounds of a uniform prior and one of its root", {

  # Uniform(0, 2) directly and as 2 B for B ~ Beta(1, 1) under a linear map (the
  # shape of the variance allocation multiplier of a heterogeneity prior): the
  # density .5 jumps at 0 and 2. Its square root sqrt(2 B), through exp_lin, has
  # the density t on (0, sqrt(2)): 0 at 0 (no zero value is added there) and
  # sqrt(2) at the upper bound. References: closed forms, tolerance 1e-12.
  uniform <- .prior_linear_combination_density(
    list(x = prior("uniform", list(0, 2))), c(x = 1), n_grid = 512
  )
  both <- list(lower = list(x = 0, y = .5), upper = list(x = 2, y = .5))
  expect_support_edge(.edge_curve(uniform), lower = both$lower, upper = both$upper)
  beta_unit <- prior("beta", list(1, 1))
  doubled <- .prior_linear_combination_density(
    list(source = beta_unit), c(source = 1), n_grid = 512,
    output_transformation = "lin", output_transformation_arguments = list(a = 0, b = 2)
  )
  curve <- .edge_curve(doubled)
  expect_support_edge(curve, lower = both$lower, upper = both$upper)
  expect_equal(curve$y[2:(length(curve$y) - 1L)], rep(.5, length(curve$y) - 2L), tolerance = 1e-12)

  root <- .prior_linear_combination_density(
    list(source = beta_unit), c(source = 1), n_grid = 512,
    output_transformation = "exp_lin", output_transformation_arguments = list(a = log(2) / 2, b = .5)
  )
  curve <- .edge_curve(root)
  n <- length(curve$x)
  expect_support_edge(curve, upper = list(x = sqrt(2), y = sqrt(2)))
  expect_identical(curve$x[1L], 0)
  expect_identical(curve$y[1L], 0)
  expect_gt(curve$x[2L], 0)
  expect_equal(curve$y[-n], curve$x[-n], tolerance = 1e-12)
})

test_that("plotted prior curve edges follow the plotted range and the transformation", {

  # A bound outside the plotted range has no zero value; a bound strictly
  # inside it has the whole edge, below which the density is 0 (references:
  # closed forms, tolerance 1e-12).
  scale <- .86
  half_normal <- .prior_linear_combination_density(
    list(x = prior("normal", list(0, scale), list(0, Inf))), c(x = 1), n_grid = 512
  )
  uniform <- .prior_linear_combination_density(
    list(x = prior("uniform", list(0, 2))), c(x = 1), n_grid = 512
  )
  curve <- .edge_curve(half_normal, x_range = c(.5, 3))
  expect_identical(curve$x[1L], .5)
  expect_equal(curve$y[1L], 2 * stats::dnorm(.5, 0, scale), tolerance = 1e-12)
  expect_false(anyDuplicated(curve$x) > 0L)
  curve <- .edge_curve(uniform, x_range = c(.5, 1.5))
  expect_false(anyDuplicated(curve$x) > 0L)
  expect_true(all(curve$y == .5))
  curve <- .edge_curve(half_normal, x_range = c(-1, 3))
  at_zero <- which(curve$x == 0)
  expect_length(at_zero, 2L)
  expect_identical(at_zero[2L], at_zero[1L] + 1L)
  expect_identical(curve$y[at_zero[1L]], 0)
  expect_equal(curve$y[at_zero[2L]], 2 * stats::dnorm(0, 0, scale), tolerance = 1e-12)
  expect_true(all(curve$y[curve$x < 0] == 0))
  expect_equal(curve$y[curve$x > 0], 2 * stats::dnorm(curve$x[curve$x > 0], 0, scale), tolerance = 1e-12)
  curve <- .edge_curve(uniform, x_range = c(-1, 3))
  expect_identical(sum(curve$x == 0), 2L)
  expect_identical(sum(curve$x == 2), 2L)
  inner <- curve$x > 0 & curve$x < 2
  expect_equal(curve$y[inner], rep(.5, sum(inner)), tolerance = 1e-12)
  expect_true(all(curve$y[curve$x < 0 | curve$x > 2] == 0))

  # a transformation maps the edge by the rules of density.prior(): the
  # logarithm sends the bound 0 to -Inf, which is dropped with its zero value,
  # and the bound 2 to log(2), where the density of log(T) is 2 f(2) = 1
  log_map <- list(fun = log, inv = exp, jac = function(x) 1 / x)
  curve <- .edge_curve(half_normal, transformation = log_map)
  expect_true(all(is.finite(curve$x)))
  expect_false(anyDuplicated(curve$x) > 0L)
  curve <- .edge_curve(uniform, transformation = log_map)
  expect_true(all(is.finite(curve$x)))
  n <- length(curve$x)
  expect_equal(curve$x[(n - 1L):n], rep(log(2), 2L), tolerance = 1e-14)
  expect_equal(curve$y[n - 1L], 1, tolerance = 1e-12)
  expect_identical(curve$y[n], 0)
  expect_false(anyDuplicated(curve$x[-((n - 1L):n)]) > 0L)

  # a plotted range on the transformed scale: 1 + 3 T has the support [1, 7],
  # whose lower bound is inside the range [.1, 4] and upper bound outside it
  curve <- .edge_curve(uniform, x_range = c(.1, 4), transformation = "lin",
                       transformation_arguments = list(a = 1, b = 3), transformation_settings = TRUE)
  at_edge <- which(curve$x == 1)
  expect_length(at_edge, 2L)
  expect_identical(at_edge[2L], at_edge[1L] + 1L)
  expect_identical(curve$y[at_edge[1L]], 0)
  expect_equal(curve$y[at_edge[2L]], .5 / 3, tolerance = 1e-12)
  expect_true(all(curve$y[curve$x < 1] == 0))
  expect_equal(curve$y[curve$x > 1], rep(.5 / 3, sum(curve$x > 1)), tolerance = 1e-12)
  expect_identical(attr(curve, "x_range"), c(.1, 4))
  expect_false(anyDuplicated(curve$x[curve$x > 1]) > 0L)

  # a decreasing map keeps the zero value on the outer side of each bound: 1 - 3 T
  # has the support [-5, 1]; below the lower bound of T (plotted at 1) the
  # plotted values continue to the right, above its upper bound (plotted at -5)
  # to the left
  curve <- .edge_curve(uniform, x_range = c(-6, 2), transformation = "lin",
                       transformation_arguments = list(a = 1, b = -3), transformation_settings = TRUE)
  at_edge <- which(curve$x == 1)
  expect_length(at_edge, 2L)
  expect_equal(curve$y[at_edge], c(.5 / 3, 0), tolerance = 1e-12)
  expect_identical(at_edge[2L], at_edge[1L] + 1L)
  at_edge <- which(curve$x == -5)
  expect_length(at_edge, 2L)
  expect_equal(curve$y[at_edge], c(0, .5 / 3), tolerance = 1e-12)
  expect_identical(at_edge[2L], at_edge[1L] + 1L)
  inner <- curve$x > -5 & curve$x < 1
  expect_equal(curve$y[inner], rep(.5 / 3, sum(inner)), tolerance = 1e-12)
  curve <- .edge_curve(uniform, transformation = "lin", transformation_arguments = list(a = 0, b = -1))
  n <- length(curve$x)
  expect_equal(curve$x[1:2], c(0, 0))
  expect_equal(curve$y[1:2], c(0, .5), tolerance = 1e-12)
  expect_equal(curve$x[(n - 1L):n], c(-2, -2), tolerance = 1e-14)
  expect_equal(curve$y[(n - 1L):n], c(.5, 0), tolerance = 1e-12)

  # exp_lin maps the source bound 0 to 0 with the analytic limits of
  # density.prior(): exp(1) T keeps the edge (0, 0), (0, f(0) / exp(1)), and
  # sqrt(T) has the density 0 at 0. Reference: density.prior() of the same
  # prior on the same grid (both evaluate the closed form, tolerance 1e-12).
  for(arguments in list(list(a = 1, b = 1), list(a = 0, b = .5))){
    curve <- .edge_curve(half_normal, x_range = c(0, 3), transformation = "exp_lin",
                         transformation_arguments = arguments)
    reference <- density(prior("normal", list(0, scale), list(0, Inf)), x_range = c(0, 3),
                         n_points = 101, transformation = "exp_lin",
                         transformation_arguments = arguments)
    expect_identical(curve$x[1:2], c(0, 0))
    expect_identical(curve$y[1L], 0)
    expect_equal(curve$x, reference$x, tolerance = 1e-12)
    expect_equal(curve$y, reference$y, tolerance = 1e-12)
  }
  expect_equal(curve$y[2L], 0)
})

test_that("plotted curves keep the edge at an output-transformed bound that rounds outside its source support", {

  # The inverse image of a mapped bound can round one step outside the source
  # support: (0.1 + 0.3 - 0.1) / 0.3 is 1.0000000000000002, so the route density
  # of 0.1 + 0.3 U is 0 at its upper bound 0.4, as it is for sqrt(5 B) at
  # sqrt(5). The plotted value at the bound is the one-sided limit inside the
  # support, which prior_density_ordinate() returns there or, where it refuses
  # the bound's double, keeps with the refusal, and the edge (bound, f),
  # (bound, 0) follows. References: the closed forms (1 / b
  # for a + b U, 2 y / c for sqrt(c B)) and the ordinate, tolerance 1e-12.
  u01 <- prior("uniform", list(0, 1))
  b11 <- prior("beta", list(1, 1))
  ordinate <- function(density, value){
    exp(prior_density_ordinate(density, value)$log_density)
  }
  shifted <- function(a, b){
    .prior_linear_combination_density(
      list(s = u01), c(s = 1), n_grid = 64,
      output_transformation = "lin", output_transformation_arguments = list(a = a, b = b)
    )
  }
  root <- function(c){
    .prior_linear_combination_density(
      list(s = b11), c(s = 1), n_grid = 64,
      output_transformation = "exp_lin", output_transformation_arguments = list(a = log(c) / 2, b = .5)
    )
  }
  # both edges of a + b U: bounds a and a + b with the value 1 / |b|, equal to the
  # ordinate there
  expect_shifted_edges <- function(a, b, ...){
    density <- shifted(a, b)
    curve <- .edge_curve(density, ...)
    n <- length(curve$x)
    bounds <- sort(c(a, a + b))
    expect_equal(curve$x[1:2], rep(bounds[1L], 2L), tolerance = 1e-14)
    expect_equal(curve$x[(n - 1L):n], rep(bounds[2L], 2L), tolerance = 1e-14)
    expect_identical(curve$y[1L], 0)
    expect_identical(curve$y[n], 0)
    expect_equal(curve$y[2L], 1 / abs(b), tolerance = 1e-12)
    expect_equal(curve$y[n - 1L], 1 / abs(b), tolerance = 1e-12)
    expect_equal(curve$y[2L], ordinate(density, curve$x[2L]), tolerance = 1e-12)
    expect_equal(curve$y[n - 1L], ordinate(density, curve$x[n]), tolerance = 1e-12)
    expect_false(is.unsorted(curve$x))
  }

  # 0.1 + 0.3 U
  expect_gt((.1 + .3 - .1) / .3, 1)
  expect_shifted_edges(.1, .3)
  curve <- .edge_curve(shifted(.1, .3))
  expect_equal(curve$y[-c(1L, length(curve$y))], rep(1 / .3, length(curve$y) - 2L), tolerance = 1e-12)

  # The upper bound of sqrt(c B) is exp(a) for the rounded a = log(c) / 2,
  # whose computed double lies within the rounding of exp() on an open side:
  # its ordinate is refused, and keeps the regular limit at the end, which the
  # plot draws as the edge (the ordinate of a certified double is that limit)
  expect_edge_limit <- function(density, bound, y){
    at_bound <- prior_density_ordinate(density, bound)
    if(isTRUE(at_bound$exact)){
      expect_equal(y, exp(at_bound$log_density), tolerance = 1e-12)
    }else{
      expect_s3_class(at_bound$provenance$numerical_condition, "BayesTools_numerical_unavailable")
      expect_equal(y, exp(at_bound$provenance$end_limit), tolerance = 1e-12)
    }
  }

  # sqrt(5 B): the density 2 y / 5 on (0, sqrt(5)) is 0 at the lower bound (no
  # edge there) and 2 / sqrt(5) at the upper bound
  curve <- .edge_curve(root(5))
  n <- length(curve$x)
  expect_equal(curve$x[(n - 1L):n], rep(sqrt(5), 2L), tolerance = 1e-14)
  expect_equal(curve$y[n - 1L], 2 / sqrt(5), tolerance = 1e-12)
  expect_edge_limit(root(5), curve$x[n], curve$y[n - 1L])
  expect_identical(curve$y[n], 0)
  expect_identical(curve$x[1L], 0)
  expect_identical(curve$y[1L], 0)
  expect_gt(curve$x[2L], 0)
  expect_equal(curve$y[-n], 2 * curve$x[-n] / 5, tolerance = 1e-12)

  # sqrt(c B) for c = 2, ..., 30 (c = 5 rounded outside, among others)
  for(c in 2:30){
    density <- root(c)
    curve <- .edge_curve(density)
    n <- length(curve$x)
    expect_equal(curve$x[(n - 1L):n], rep(sqrt(c), 2L), tolerance = 1e-14)
    expect_equal(curve$y[n - 1L], 2 / sqrt(c), tolerance = 1e-12)
    expect_edge_limit(density, curve$x[n], curve$y[n - 1L])
    expect_identical(curve$y[n], 0)
    expect_identical(curve$y[1L], 0)
    expect_gt(curve$x[2L], 0)
  }

  # the 30 cases a + b U (a in 0, .1, .2, .7, -1.3; b in .1, .3, .7, 1.3, 2.9, 3.7) and a
  # decreasing map a - |b| U: both bounds have the edge
  for(a in c(0, .1, .2, .7, -1.3)){
    for(b in c(.1, .3, .7, 1.3, 2.9, 3.7)){
      expect_shifted_edges(a, b)
    }
  }
  for(a in c(.7, 1.3, 2.9)){
    for(b in c(-.1, -.3, -.7, -1.3, -2.9)){
      expect_shifted_edges(a, b)
    }
  }

  # a bound strictly inside the plotted range has the whole edge with zeros beyond
  # it, and a bound outside the range none
  curve <- .edge_curve(shifted(.1, .3), x_range = c(0, 1))
  at_bound <- which(curve$x == .4)
  expect_length(at_bound, 2L)
  expect_equal(curve$y[at_bound], c(1 / .3, 0), tolerance = 1e-12)
  expect_identical(at_bound[2L], at_bound[1L] + 1L)
  expect_true(all(curve$y[curve$x > .4] == 0))
  curve <- .edge_curve(shifted(.1, .3), x_range = c(.2, .35))
  expect_false(anyDuplicated(curve$x) > 0L)
  expect_equal(curve$y, rep(1 / .3, length(curve$y)), tolerance = 1e-12)

  # a plotted transformation maps the edge: 1 + 2 (0.1 + 0.3 U) has the bound 1.8
  # and the density 1 / .6
  curve <- .edge_curve(shifted(.1, .3), transformation = "lin",
                       transformation_arguments = list(a = 1, b = 2))
  n <- length(curve$x)
  expect_equal(curve$x[(n - 1L):n], rep(1.8, 2L), tolerance = 1e-14)
  expect_equal(curve$y[(n - 1L):n], c(1 / .6, 0), tolerance = 1e-12)

  # only the plotted value at a bound changes: the route density used by grids is
  # the route's own (0 at the rounded bound), and the interior plotted values are
  # the route's densities
  route <- .prior_density_route_from_adaptive(
    attr(shifted(.1, .3), "adaptive_evaluation", exact = TRUE)
  )
  expect_identical(.prior_density_route_density(route, .1 + .3), 0)
  curve <- .edge_curve(shifted(.1, .3))
  inner <- seq(3L, length(curve$x) - 2L)
  expect_identical(curve$y[inner], .prior_density_route_density(route, curve$x[inner]))
})

test_that("plotted curves keep the edge at a bound of a scalar affine prior that rounds outside its source support", {

  # w U + o for U ~ U(0, 1) and a point term o (the scalar route with an
  # offset): the inverse image (o + w - o) / w of the upper bound rounds just
  # above 1 for (w, o) = (.1, .2), (.3, .1), (.3, .7), where prior_density_ordinate()
  # was 0 (outside the support) and so was the edge. The ordinate there is the
  # one-sided limit 1 / |w|, so both bounds of every combination have the edge
  # (bound, 0), (bound, 1 / |w|). References: the closed form 1 / |w| and the
  # ordinate, tolerance 1e-12.
  affine <- function(w, o){
    .prior_linear_combination_density(
      list(s = prior("uniform", list(0, 1)), p = prior("point", list(o))),
      c(s = w, p = 1), n_grid = 64
    )
  }
  expect_affine_edges <- function(w, o, ...){
    density <- affine(w, o)
    label <- sprintf("w = %g, o = %g", w, o)
    expect_identical(
      .prior_density_route_from_adaptive(attr(density, "adaptive_evaluation", exact = TRUE))$type,
      "scalar", info = label
    )
    curve <- .edge_curve(density, ...)
    n <- length(curve$x)
    bounds <- sort(c(o, o + w))
    expect_equal(curve$x[1:2], rep(bounds[1L], 2L), tolerance = 1e-14, info = label)
    expect_equal(curve$x[(n - 1L):n], rep(bounds[2L], 2L), tolerance = 1e-14, info = label)
    expect_identical(curve$y[1L], 0, info = label)
    expect_identical(curve$y[n], 0, info = label)
    expect_equal(curve$y[2L], 1 / abs(w), tolerance = 1e-12, info = label)
    expect_equal(curve$y[n - 1L], 1 / abs(w), tolerance = 1e-12, info = label)
    expect_equal(
      curve$y[n - 1L], exp(prior_density_ordinate(density, curve$x[n])$log_density),
      tolerance = 1e-12, info = label
    )
    expect_false(is.unsorted(curve$x), info = label)
    expect_equal(curve$y[-c(1L, n)], rep(1 / abs(w), n - 2L), tolerance = 1e-12, info = label)
  }

  # the rounded combinations and the 12 combinations of the probe, w in .1, .3,
  # .7, 1.3 and o in .1, .2, .7, and the decreasing maps
  for(combination in list(c(.1, .2), c(.3, .1), c(.3, .7))){
    expect_gt((combination[2L] + combination[1L] - combination[2L]) / combination[1L], 1)
  }
  for(w in c(.1, .3, .7, 1.3, -.1, -.3, -.7, -1.3)){
    for(o in c(.1, .2, .7, -.35)){
      expect_affine_edges(w, o)
    }
  }

  # a bound strictly inside the plotted range keeps the whole edge, with zeros
  # beyond it
  curve <- .edge_curve(affine(.1, .2), x_range = c(0, 1))
  upper <- .2 + .1
  at_bound <- which(abs(curve$x - upper) < 1e-14)
  expect_length(at_bound, 2L)
  expect_equal(curve$y[at_bound], c(10, 0), tolerance = 1e-12)
  expect_identical(at_bound[2L], at_bound[1L] + 1L)
  expect_true(all(curve$y[curve$x > upper + 1e-14] == 0))
})

test_that("plotted quadrature curves drop to zero at a support bound and keep interior jumps", {

  # A quadrature route (an exponential(1) term scaled by a lognormal(0, .5)
  # factor, a scale product) with a positive density at its bound 0: the
  # density at 0 is f_X(0) E[1 / W] = exp(.5^2 / 2), and the bound is repeated
  # with density 0 as for the closed forms (it was drawn without it); the other
  # values are integrate() references at rel.tol 1e-12, split around the peak
  # of the scale density, within the batched quadrature's 1e-8.
  term <- prior("exp", list(1))
  attr(term, "multiply_by") <- "s"
  scaled <- .prior_linear_combination_density(
    list(b = term, s = prior("lognormal", list(0, .5))), c(b = 1)
  )
  curve <- .edge_curve(scaled, x_range = c(0, 6))
  expect_identical(curve$x[1:2], c(0, 0))
  expect_identical(curve$y[1L], 0)
  expect_equal(curve$y[2L], exp(.5^2 / 2), tolerance = 1e-8)
  expect_lte(length(curve$x), 205L)
  inner <- curve$x > 0
  reference <- vapply(curve$x[inner], function(value){
    sum(vapply(list(c(0, .5), c(.5, 1), c(1, 2), c(2, Inf)), function(piece){
      stats::integrate(function(w) exp(-value / w) / w * stats::dlnorm(w, 0, .5),
                       piece[1L], piece[2L], rel.tol = 1e-12)$value
    }, numeric(1)))
  }, numeric(1))
  expect_equal(curve$y[inner], reference, tolerance = 1e-8)

  # an interior jump: the bound 1.5 of the truncated t term is inside the
  # support of the normal term (positive on both sides), so no value with
  # density 0 is added there (the value just outside the bound still is)
  a <- prior_mixture(list(prior("spike", list(1), prior_weights = 1),
                          prior("normal", list(1, .3), prior_weights = 1)), is_null = c(TRUE, FALSE))
  b <- prior_mixture(list(prior("spike", list(0), prior_weights = 1),
                          prior("t", list(0, .5, 3), list(.5, Inf), prior_weights = 1)),
                     is_null = c(TRUE, FALSE))
  jump <- .prior_linear_combination_density(list(a = a, b = b), c(a = 1, b = 1))
  curve <- .edge_curve(jump, x_range = c(-1, 4))
  expect_false(anyDuplicated(curve$x) > 0L)
  expect_true(all(curve$y > 0))
})

test_that("plotted curves interpolated from a numerical grid drop to zero at an exact support bound", {

  # Three gamma(.3, 1) terms have no structural route (three non-normal terms):
  # the curve is interpolated from the numerical grid. The support hull of its
  # provenance is [0, Inf), so the curve leaves the bound 0 by the edge
  # (0, 0) -> (0, the grid's value at 0); there is no edge for a plotted range
  # that starts above the bound. The grid is the reference of its own curve.
  terms <- lapply(1:3, function(i) prior("gamma", list(.3, 1)))
  names(terms) <- c("a", "b", "c")
  gamma_sum <- .prior_linear_combination_density(terms, c(a = 1, b = 1, c = 1), n_grid = 512)
  expect_identical(
    .prior_density_route_from_adaptive(attr(gamma_sum, "adaptive_evaluation", exact = TRUE))$type,
    "unknown"
  )
  expect_identical(gamma_sum$density$x[1L], 0)
  curve <- .edge_curve(gamma_sum)
  expect_identical(curve$x[1:2], c(0, 0))
  expect_identical(curve$y[1L], 0)
  expect_equal(curve$y[2L], gamma_sum$density$y[1L] * gamma_sum$density$mass, tolerance = 1e-12)
  expect_false(is.unsorted(curve$x))
  curve <- .edge_curve(gamma_sum, x_range = c(.5, 3))
  expect_false(anyDuplicated(curve$x) > 0L)
  expect_true(all(curve$y > 0))
})

test_that("batched densities compute the single-value breakpoints and integrals for all values at once", {

  # The batched plans compute the breakpoints of all values together; they
  # are identical to the single-value breakpoints of the ordinates, including
  # peak windows, scale points, the thinning next to singular bounds (Beta
  # shares at 0 and 1) and the merging of close points.
  multipliers <- list(
    prior("normal", list(0, 1), list(0, Inf)), prior("normal", list(1, 2), list(-1, 3)),
    prior("beta", list(.5, 1.5)), prior("beta", list(1.5, .5)), prior("beta", list(.3, .3)),
    prior("gamma", list(.5, 1)), prior("invgamma", list(1, .15)), prior("lognormal", list(0, 1)),
    prior("cauchy", list(0, 1), list(0, 5)), prior("uniform", list(-2, 3))
  )
  values <- c(0, 1e-12, -1e-9, -3.7, -.41, .2, .2, .7 + 1e-15, 2.9, 55, -1e7)
  for(multiplier in multipliers){
    bounds <- unlist(multiplier$truncation[c("lower", "upper")], use.names = FALSE)
    setup <- .prior_conditional_normal_breakpoint_setup(multiplier, bounds)
    for(config in list(c(0, 0, 0, 1), c(.7, 0, 1, .3), c(0, 1, -2.5, .3), c(.7, 1, 0, 4))){
      spec <- list(additive_mean = config[1L], additive_sd = config[2L],
                   product_mean = config[3L], product_sd = config[4L],
                   multiplier = multiplier, bounds = bounds)
      expect_identical(
        .prior_conditional_normal_breakpoints_values(spec, values, setup),
        lapply(values, function(value){
          .prior_conditional_normal_breakpoints(spec, value, setup = setup)
        })
      )
    }
  }
  for(map in list(NULL, list(type = "sqrt", scale = 2.5))){
    for(share in list(prior("beta", list(1.5, .5)), prior("beta", list(2, .7)))){
      spec <- .prior_scale_product_spec(
        offset = .2, scale = -1.7, factor = prior("t", list(0, 1, 3)),
        multiplier = share, sources = list(), map = map
      )
      setup <- .prior_scale_product_breakpoint_setup(spec)
      distances <- (values - spec$offset) / spec$scale
      expect_identical(
        .prior_scale_product_breakpoints_values(spec, distances, setup),
        lapply(distances, .prior_scale_product_breakpoints, spec = spec, setup = setup)
      )
    }
  }
  # the images of a truncated factor's bounds are kept by both (protected
  # from merging and from the thinning next to a share singular at 0), also
  # where they crowd towards the share's zero with the quantile images
  for(factor in list(prior("exp", list(1), list(50, Inf)), prior("normal", list(0, 1), list(.5, 2)))){
    for(share in list(prior("beta", list(1, 2)), prior("beta", list(.5, 1.5)))){
      spec <- .prior_scale_product_spec(
        offset = 0, scale = 1, factor = factor, multiplier = share, sources = list(),
        map = list(type = "sqrt", scale = 2)
      )
      setup <- .prior_scale_product_breakpoint_setup(spec)
      distances <- c(1e-6, 1e-4, .01, .3, 1, 30, 70)
      single <- lapply(distances, .prior_scale_product_breakpoints, spec = spec, setup = setup)
      expect_identical(.prior_scale_product_breakpoints_values(spec, distances, setup), single)
      bounds <- unlist(factor$truncation, use.names = FALSE)
      for(i in seq_along(distances)){
        images <- (distances[i] / bounds)^2 / 2
        images <- images[images > 0 & images < 1]
        expect_true(all(images %in% single[[i]]), info = paste(factor$distribution, share$parameters$alpha, distances[i]))
      }
    }
  }

  # The batched quadrature computes the nodes and the value-independent terms
  # of the split integrand once per distinct interval: every value's integral
  # is identical to its integral computed alone, and to the integral of the
  # unsplit integrand.
  x <- seq(-4, 4, length.out = 61)
  spec <- list(additive_mean = 0, additive_sd = 0, product_mean = 0, product_sd = 1,
               multiplier = prior("normal", list(0, 1), list(0, Inf)), bounds = c(0, Inf))
  plans <- list(
    .prior_conditional_normal_density_plan(spec, x),
    .prior_scale_product_density_plan(.prior_scale_product_spec(
      offset = 0, scale = 1, factor = prior("t", list(0, 1, 3)),
      multiplier = prior("beta", list(2, 2)), sources = list()
    ), x)
  )
  for(plan in plans){
    expect_true(plan$batch)
    batched <- .prior_density_quadrature_batch(plan$integrand, plan$breakpoints)
    expect_false(anyNA(batched))
    alone <- vapply(seq_along(plan$breakpoints), function(j){
      .prior_density_quadrature_batch(
        list(shared = plan$integrand$shared,
             value  = function(shared, index) plan$integrand$value(shared, rep(j, length(index))),
             log_value = function(shared, index) plan$integrand$log_value(shared, rep(j, length(index)))),
        plan$breakpoints[j]
      )
    }, numeric(1))
    expect_identical(batched, alone)
    unsplit <- list(shared = function(nodes) list(nodes = nodes),
      value = function(shared, index) plan$integrand$value(plan$integrand$shared(shared$nodes), index),
      log_value = function(shared, index) plan$integrand$log_value(plan$integrand$shared(shared$nodes), index))
    expect_identical(.prior_density_quadrature_batch(unsplit, plan$breakpoints), batched)
  }
})

test_that("quadrature coordinates and source maps cover every transport kind", {

  coordinate <- function(lower, upper, logarithmic = TRUE){
    .prior_density_quadrature_coordinate(lower, upper, logarithmic)
  }
  # finite pieces: the logarithmic transport needs one sign and nonzero ends
  expect_equal(coordinate(-1, 1)$kind, 0)
  expect_equal(coordinate(0, 5)$kind, 0)
  expect_equal(coordinate(1, 100, FALSE)$kind, 0)
  positive <- coordinate(1, 100)
  expect_equal(positive$kind, 2)
  expect_equal(c(positive$lower, positive$upper), c(0, log(100)))
  negative <- coordinate(-100, -1)
  expect_equal(negative$kind, -2)
  expect_equal(c(negative$lower, negative$upper), c(0, log(100)))
  # a narrow piece whose rounded logarithms cannot place the nodes takes the
  # affine power-of-two transport (scale 2^floor(log2(5)) = 4)
  narrow <- coordinate(5, 5 + 5e-13)
  expect_equal(narrow$kind, 3)
  expect_equal(narrow$log_scale, log(4))
  expect_equal(c(narrow$lower, narrow$upper), c(5, 5 + 5e-13) / 4)
  # infinite pieces: the anchor and a power-of-two scale (zero without logarithms)
  expect_equal(coordinate(3, Inf)$kind, 1)
  expect_equal(coordinate(-Inf, -3)$kind, -1)
  expect_equal(coordinate(3, Inf)$log_scale, log(2))
  expect_identical(coordinate(3, Inf, FALSE)$log_scale, 0)
  # no representable transport at all
  expect_error(coordinate(5, 5 + 8.9e-16), "no representable affine interior correspondence",
               class = "BayesTools_numerical_unavailable")

  nodes <- c(.25, .5)
  expect_equal(.prior_density_quadrature_source(nodes, 2L, 0, 0)$source, exp(nodes))
  expect_equal(.prior_density_quadrature_source(nodes, -2L, 0, 0)$source, -exp(nodes))
  expect_equal(.prior_density_quadrature_source(nodes, 2L, 0, 0)$log_jacobian, nodes)
  # x = anchor +- 2^k (1 - t) / t
  infinite <- .prior_density_quadrature_source(nodes, 1L, 3, log(2))
  expect_equal(infinite$source, 3 + 2 * (1 - nodes) / nodes)
  expect_equal(infinite$log_jacobian, log(2) - 2 * log(nodes))
  expect_equal(.prior_density_quadrature_source(nodes, -1L, -3, log(2))$source, -3 - 2 * (1 - nodes) / nodes)
  affine <- .prior_density_quadrature_source(c(1, 1.5), 3L, 0, log(4))
  expect_equal(affine$source, c(4, 6))
  expect_equal(affine$log_jacobian, rep(log(4), 2L))
})

test_that("the batched quadrature integrates every piece kind and isolates failing values", {

  integrand <- list(shared = function(source) list(x = source),
                    value = function(shared, index) 1 / abs(shared$x),
                    log_value = function(shared, index) -log(abs(shared$x)))
  decay <- list(shared = function(source) list(x = source),
                value = function(shared, index) 1 / shared$x^2,
                log_value = function(shared, index) -2 * log(abs(shared$x)))
  # 1 / |x| over (2, 8) and (-8, -2) is log(4); the narrow piece (5, 5 + 5e-13)
  # is log(narrow[2] / narrow[1]); x^-2 over (1, Inf) and (-Inf, -1) is 1
  narrow <- c(5, 5 + 5e-13)
  expect_equal(.prior_density_quadrature_batch(integrand, list(c(2, 8), c(-8, -2), narrow)),
               c(log(4), log(4), log(narrow[2L] / narrow[1L])), tolerance = 1e-8)
  expect_equal(.prior_density_quadrature_batch(decay, list(c(1, Inf), c(-Inf, -1), c(1, 2, Inf))),
               c(1, 1, 1), tolerance = 1e-8)
  # a piece across zero is a finite piece without the logarithmic transport
  square <- list(shared = function(source) list(x = source),
                 value = function(shared, index) shared$x^2,
                 log_value = function(shared, index) 2 * log(abs(shared$x)))
  expect_equal(.prior_density_quadrature_batch(square, list(c(-1, 3))), 28 / 3, tolerance = 1e-8)

  # a piece without a representable transport (5, 5 + 8.9e-16) discards its own
  # value only; the other values equal their integrals alone
  pieces <- list(c(2, 8), c(5, 5 + 8.9e-16), c(-8, -2), c(1, 3))
  out <- .prior_density_quadrature_batch(integrand, pieces)
  expect_identical(is.na(out), c(FALSE, TRUE, FALSE, FALSE))
  expect_equal(out[c(1L, 3L, 4L)], c(log(4), log(4), log(3)), tolerance = 1e-8)
  expect_identical(out[1L], .prior_density_quadrature_batch(integrand, pieces[1L]))
  expect_identical(.prior_density_quadrature_batch(integrand, list(c(5, 5 + 8.9e-16))), NA_real_)
  expect_identical(.prior_density_quadrature_batch(integrand, list()), numeric())

  # the refinement of a value ends (NA) beyond the interval cap; the cap is
  # not reached by a smooth integrand
  oscillation <- function(x, index) sin(50 * x)^2
  tolerance <- .prior_density_quadrature_tolerance()
  expect_equal(.prior_density_quadrature_batch(oscillation, list(c(0, 10)), tolerance),
               5 - sin(1000) / 200, tolerance = 1e-7)
  tolerance$max_intervals <- 3L
  capped <- .prior_density_quadrature_batch(oscillation, list(c(0, 10), c(0, .1)), tolerance)
  expect_identical(is.na(capped), c(TRUE, FALSE))
  expect_equal(capped[2L], .05 - sin(10) / 200, tolerance = 1e-8)
})

test_that("a piece narrow against its magnitude takes the affine transport", {

  coordinate <- function(lower, upper) .prior_density_quadrature_coordinate(lower, upper, TRUE)
  # the relative width (b - a) / max(|a|, |b|) decides: below 1e-3 the affine
  # power-of-two transport, above it the logarithmic one
  for(piece in list(c(5, 5 * (1 + 1e-9)), c(5, 5 * (1 + 5e-4)), c(-5 * (1 + 5e-4), -5))){
    expect_equal(coordinate(piece[1L], piece[2L])$kind, 3)
  }
  expect_equal(coordinate(5, 5 * (1 + 2e-3))$kind, 2)
  expect_equal(coordinate(-5 * (1 + 2e-3), -5)$kind, -2)

  # the logarithms of the ends of a narrow piece differ by about its relative
  # width, so the logarithmic transport moved the nodes and the integral by
  # relative errors of 1e-13 to 1e-9; the affine one is exact to rounding
  inverse <- list(shared = function(source) list(x = source),
                  value = function(shared, index) 1 / abs(shared$x),
                  log_value = function(shared, index) -log(abs(shared$x)))
  root <- list(shared = function(source) list(x = source),
               value = function(shared, index) abs(shared$x)^-0.5,
               log_value = function(shared, index) -0.5 * log(abs(shared$x)))
  for(relative_width in c(1e-12, 1e-9, 1e-7, 1e-5, 5e-4)){
    piece <- c(5, 5 * (1 + relative_width))
    width <- piece[2L] - piece[1L]
    # the integrals of 1 / x and x^-1/2 from their widths (no cancellation);
    # the ratios are compared, an absolute tolerance would hide a narrow piece
    inverse_reference <- log1p(width / piece[1L])
    root_reference <- 2 * width / (sqrt(piece[2L]) + sqrt(piece[1L]))
    expect_equal(.prior_density_quadrature_batch(inverse, list(piece, -rev(piece))) / inverse_reference,
                 c(1, 1), tolerance = 1e-13)
    expect_equal(.prior_density_quadrature_batch(root, list(piece, -rev(piece))) / root_reference,
                 c(1, 1), tolerance = 1e-13)
  }
})

test_that("the quadrature density of a truncated-normal convolution is its closed form", {

  density <- .prior_linear_combination_density(
    list(a = prior("normal", list(0, 1)), b = prior("normal", list(1, 2), list(0, Inf))),
    c(a = 1, b = 1), n_grid = 256
  )
  route <- .prior_density_route_from_adaptive(attr(density, "adaptive_evaluation"))
  expect_identical(route$type, "truncated_normal_convolution")
  testthat::local_mocked_bindings(
    .prior_density_route_ordinate = function(...) stop("The closed form needs no ordinate.")
  )
  x <- c(-1, 0, 2.5)
  expect_identical(.prior_density_route_quadrature_density(route, x),
                   .prior_truncated_normal_convolution_density(route$spec, x))
})

test_that("route-product display grids batch the values of leaves with a singular integrand", {

  # X = A + B * S with A, B ~ N(0, 1) and a share S ~ Beta(1.5, .5), whose
  # density is infinite at 1 (an ordered level's cumulative share): the
  # batched bisection cannot reach 1e-8 next to the singularity, so plotted
  # curves take the per-value ordinates, while the display grid of a route
  # product batches all values with the ordinates' acceptance criterion
  # (relative error estimate at most 1e-4). Reference: s = 1 - w^2 removes the
  # singularity, f(x) = int_0^1 2 phi(x; 0, sqrt(1 + s^2)) s^(1/2) / B(1.5, .5) dw,
  # integrate() at rel.tol 1e-12.
  spec <- list(additive_mean = 0, additive_sd = 1, product_mean = 0, product_sd = 1,
               multiplier = prior("beta", list(1.5, .5)), bounds = c(0, 1), sources = list())
  route <- list(type = "conditional_normal", spec = spec, n_grid = 4096L)
  reference <- function(value){
    stats::integrate(function(w){
      s <- 1 - w^2
      2 * stats::dnorm(value, 0, sqrt(1 + s^2)) * sqrt(s) / beta(1.5, .5)
    }, 0, 1, rel.tol = 1e-12)$value
  }
  x <- seq(-4, 4, length.out = 41)
  expected <- vapply(x, reference, numeric(1))
  pieces <- 0L
  piece <- .prior_conditional_normal_piece
  local_mocked_bindings(.prior_conditional_normal_piece = function(...){
    pieces <<- pieces + 1L
    piece(...)
  })

  batched <- .prior_density_route_density(route, x, batch_singular = TRUE)
  expect_identical(pieces, 0L)
  expect_lte(max(abs(batched / expected - 1)), 1e-4)
  ordinates <- .prior_density_route_density(route, x)
  expect_gt(pieces, 0L)
  expect_lte(max(abs(ordinates / expected - 1)), 1e-8)

  pieces <- 0L
  grid <- .prior_linear_density_route_product(
    route, range = c(-4, 4), points = .prior_linear_density_empty_points(), n_grid = 41L
  )
  expect_identical(pieces, 0L)
  # the coalesced grid (knots rebuilt from the spacing, the curve normalized to
  # its continuous mass) interpolates the batched values
  expect_equal(grid$density$x, x, tolerance = 1e-12)
  expect_equal(grid$density$y / sum(grid$density$y), batched / sum(batched), tolerance = 1e-9)
})

test_that("route-product display grids take per-value ordinates for leaves with a strong singularity", {

  # Next to a density that is infinite at a finite bound with exponent below
  # 0.1 (e.g. a Beta share with shape < 0.1 there) the batched bisection's
  # error estimate is not reliable: values accepted at an estimate of 1e-4
  # were up to 4.3e-4 off. Such leaves are not batched, so their display-grid
  # values are the per-value ordinates. References: integrals over the Beta
  # term with s = u^(1 / a) on [0, 1/2] and s = 1 - v^(1 / b) on [1/2, 1],
  # which remove both bound singularities, integrate() at rel.tol 1e-13; the
  # bound checked is the ordinates' acceptance criterion 1e-4.
  beta_integral <- function(kernel, a, b){
    lower <- stats::integrate(function(u){
      s <- u^(1 / a)
      kernel(s) * (1 - s)^(b - 1) / (a * beta(a, b))
    }, 0, .5^a, rel.tol = 1e-13, subdivisions = 2000L)$value
    upper <- stats::integrate(function(v){
      s <- 1 - v^(1 / b)
      kernel(s) * s^(a - 1) / (b * beta(a, b))
    }, 0, .5^b, rel.tol = 1e-13, subdivisions = 2000L)$value
    lower + upper
  }
  check_leaf <- function(route, x, kernel, a, b){
    plan <- if(route$type == "scale_product"){
      .prior_scale_product_density_plan(route$spec, x, singular = TRUE)
    }else{
      .prior_conditional_normal_density_plan(route$spec, x, singular = TRUE)
    }
    expect_false(plan$batch)
    expect_null(plan$integrand)
    grid <- .prior_density_route_density(route, x, batch_singular = TRUE)
    expect_identical(grid, .prior_density_route_density(route, x))
    expected <- vapply(x, function(value) beta_integral(function(s) kernel(s, value), a, b),
                       numeric(1))
    expect_lte(max(abs(grid / expected - 1)), 1e-4)
  }

  # an ordered level with a half-normal total and Dirichlet(0.05) allocations
  # of four coefficients: the total times its Beta(0.05, 0.15) share, on the
  # 1024-value display grid of the product range (its 4th and 6th values were
  # 3.0e-4 and 4.3e-4 off)
  df <- data.frame(y = seq_len(10), f = ordered(rep(letters[1:5], 2), levels = letters[1:5]))
  formula_info <- JAGS_formula(y ~ f, "mu", data = df, prior_list = list(
    intercept = prior("normal", list(0, 1)),
    f = prior_ordered(prior("normal", list(0, 1), list(0, Inf)),
                      allocation = prior("dirichlet", list(alpha = rep(.05, 4))))
  ))
  level <- .prior_linear_combination_density(
    list(mu_f = formula_info$prior_list[["mu_f"]]),
    stats::setNames(c(1, 0, 0, 0), paste0("mu_f[", 1:4, "]"))
  )
  route <- .prior_density_route_from_adaptive(attr(level, "adaptive_evaluation", exact = TRUE))
  expect_identical(route$type, "scale_product")
  expect_equal(unlist(route$spec$multiplier$parameters), c(alpha = .05, beta = .15))
  range <- .prior_linear_density_range(level)
  x <- seq(range[1L], range[2L], length.out = 1024L)[c(2L, 4L, 6L, 50L, 400L)]
  check_leaf(route, x, function(s, value) 2 * stats::dnorm(value / s) / s, .05, .15)

  # a conditional-normal leaf A + B S, A ~ N(0, .3), B ~ N(2, 1),
  # S ~ Beta(0.05, 0.5) (1.4e-4 and 1.6e-4 off at -1.75 and 4 / 3), and a
  # scale product L S with L ~ gamma(2, 2) and S ~ Beta(0.3, 0.05), strong at
  # its upper bound (2.8e-4 off at 0.002)
  normal_leaf <- list(type = "conditional_normal", n_grid = 1024L, spec = list(
    additive_mean = 0, additive_sd = .3, product_mean = 2, product_sd = 1,
    multiplier = prior("beta", list(.05, .5)), bounds = c(0, 1), sources = list()
  ))
  check_leaf(normal_leaf, seq(-4, 4, length.out = 97)[c(1, 27, 28, 45, 49, 53, 65, 66, 97)],
             function(s, value) stats::dnorm(value, 2 * s, sqrt(.3^2 + s^2)), .05, .5)
  product_leaf <- list(type = "scale_product", n_grid = 1024L, spec = .prior_scale_product_spec(
    offset = 0, scale = 1, factor = prior("gamma", list(2, 2)),
    multiplier = prior("beta", list(.3, .05)), sources = list()
  ))
  check_leaf(product_leaf, c(.002, .01, .05, .2, 1, 2.5),
             function(s, value) stats::dgamma(value / s, 2, 2) / s, .3, .05)

  # a singular leaf whose exponents are at least 0.1 keeps the batch
  for(shape in list(c(.1, .3), c(.5, 1.5))){
    batched <- .prior_scale_product_density_plan(.prior_scale_product_spec(
      offset = 0, scale = 1, factor = prior("normal", list(0, 1), list(0, Inf)),
      multiplier = prior("beta", as.list(shape)), sources = list(),
      map = list(type = "sqrt", scale = 2)
    ), c(.1, 1), singular = TRUE)
    expect_false(batched$batch)
    expect_false(is.null(batched$integrand))
  }
  expect_false(.prior_density_strong_singularity(prior("beta", list(.1, .3))))
  expect_true(.prior_density_strong_singularity(prior("beta", list(.3, .05))))
  expect_true(.prior_density_strong_singularity(prior("gamma", list(.05, 1))))
  expect_false(.prior_density_strong_singularity(prior("gamma", list(.5, 1))))
  expect_false(.prior_density_strong_singularity(prior("normal", list(0, 1), list(0, Inf))))
})

test_that("row mixtures without atoms build their numerical grid only for grid consumers", {

  # Normal intercept + x * slope * sigma (sigma half-normal) over 12 distinct
  # design rows: every row's product component has an exact display grid, so
  # the mixture's grid is deferred until a grid field is read. The deferred
  # density equals the eagerly built one (the same builder) once built.
  sigma <- prior("normal", list(0, 1), list(0, Inf))
  slope <- prior("normal", list(0, 1))
  attr(slope, "multiply_by") <- "sigma"
  priors <- list(mu_intercept = prior("normal", list(0, 1)), mu_x = slope, sigma = sigma)
  context <- .prior_density_build_context(priors, names(priors), n_grid = 256L)
  rows <- cbind(mu_intercept = 1, mu_x = stats::qnorm(seq(.05, .95, length.out = 12L)), sigma = 0)
  builds <- 0L
  build <- .prior_density_rows_grid
  local_mocked_bindings(.prior_density_rows_grid = function(...){
    builds <<- builds + 1L
    build(...)
  })
  eager_of <- function(rows){
    local_mocked_bindings(.prior_density_rows_atom_free = function(...) FALSE)
    .prior_density_from_context_rows(context, rows)
  }
  eager <- eager_of(rows)
  expect_false(inherits(eager$density, "prior_linear_density_deferred"))
  builds <- 0L

  deferred <- .prior_density_from_context_rows(context, rows)
  expect_s3_class(deferred$density, "prior_linear_density_deferred")
  expect_identical(attr(deferred, "adaptive_evaluation"), attr(eager, "adaptive_evaluation"))
  expect_identical(deferred$points, eager$points)
  expect_identical(deferred$n_grid, eager$n_grid)
  expect_identical(deferred$density$mass, eager$density$mass)

  # ordinates, exact heights and region probabilities use the route only
  for(value in c(-1, 0, .4)){
    expect_identical(prior_density_ordinate(deferred, value), prior_density_ordinate(eager, value))
    expect_identical(.prior_linear_density_height(deferred, value),
                     .prior_linear_density_height(eager, value))
  }
  region <- list(intervals = matrix(c(-.5, 1), 1L), indicator = function(x) x > -.5 & x < 1)
  expect_identical(
    .prior_density_route_region(.prior_density_route_from_adaptive(attr(deferred, "adaptive_evaluation")), region),
    .prior_density_route_region(.prior_density_route_from_adaptive(attr(eager, "adaptive_evaluation")), region)
  )
  # plots over a given range evaluate the route at the plotted values
  expect_identical(.prior_linear_density_to_plot_data(deferred, x_range = c(-3, 3)),
                   .prior_linear_density_to_plot_data(eager, x_range = c(-3, 3)))
  expect_identical(builds, 0L)

  # the first grid read builds the grid once; fields and the grid-reading
  # consumers then equal the eager density's
  expect_identical(deferred$density$x, eager$density$x)
  expect_identical(deferred$density[["y"]], eager$density$y)
  expect_identical(names(deferred$density), names(eager$density))
  expect_identical(.prior_linear_density_materialize(deferred), eager)
  expect_identical(.prior_linear_density_to_plot_data(deferred),
                   .prior_linear_density_to_plot_data(eager))
  expect_identical(.prior_linear_density_grid_height(deferred, .3),
                   .prior_linear_density_grid_height(eager, .3))
  expect_identical(builds, 1L)

  # rows with a point mass (a row without a weight is the point at zero, a
  # spike-and-slab slope has atoms) build their grid eagerly
  zero_row <- rbind(rows[1:2, ], c(mu_intercept = 0, mu_x = 0, sigma = 0))
  expect_false(inherits(.prior_density_from_context_rows(context, zero_row)$density,
                        "prior_linear_density_deferred"))
  spike_priors <- priors
  spike_priors$mu_x <- prior_spike_and_slab(prior("normal", list(0, 1)))
  attr(spike_priors$mu_x, "multiply_by") <- "sigma"
  spike_context <- .prior_density_build_context(spike_priors, names(spike_priors), n_grid = 256L)
  expect_false(inherits(.prior_density_from_context_rows(spike_context, rows[1:2, ])$density,
                        "prior_linear_density_deferred"))
})

test_that("materialized deferred grids keep their producer's attributes and kept row mixtures build", {

  priors  <- list(a = prior("normal", list(0, 1)), b = prior("normal", list(0, .01)))
  weights <- c(a = 1, b = 1)
  eager    <- .prior_linear_combination_density(priors, weights, .defer = FALSE)
  deferred <- .prior_linear_combination_density(priors, weights)
  expect_true(.prior_linear_density_is_deferred(deferred))
  # a producer's attribute (as JAGS_formula_prior_density() adds) stays
  attr(deferred, "producer_target") <- "mu_x"
  built <- .prior_linear_density_materialize(deferred)
  expect_identical(attr(built, "producer_target"), "mu_x")
  attr(built, "producer_target") <- NULL
  expect_identical(built, eager)

  # a deferred row mixture kept from before the kinds were recorded
  # (each from a fresh object, whose grid is not yet built)
  context <- .prior_density_build_context(priors, names(priors), n_grid = 256L)
  rows    <- rbind(c(a = 1, b = 1), c(a = 1, b = 2))
  eager_rows <- .prior_linear_density_materialize(.prior_density_from_context_rows(context, rows))
  kept <- .prior_density_from_context_rows(context, rows)
  expect_true(.prior_linear_density_is_deferred(kept))
  attr(kept$density, "kind") <- NULL
  expect_identical(.prior_linear_density_materialize(unserialize(serialize(kept, NULL))), eager_rows)
  other <- .prior_density_from_context_rows(context, rows)
  attr(other$density, "kind") <- "other"
  expect_error(.prior_linear_density_materialize(other), "unknown kind", fixed = TRUE)
})

test_that("large combinations without atoms build their numerical grid only for grid consumers", {

  # N(0, 1) + N(0, .01): the narrow source sets 64 knots per robust scale
  # (.0074) over the +/-3.7 range of the wide one, so the grid has 2^16 knots
  # and, the combination being atom-free, is deferred until a grid field is
  # read. Its route needs no grid, and the grid built later is the eager one.
  priors <- list(a = prior("normal", list(0, 1)), b = prior("normal", list(0, .01)))
  weights <- c(a = 1, b = 1)
  builds <- 0L
  build <- .prior_linear_combination_grid
  local_mocked_bindings(.prior_linear_combination_grid = function(...){
    builds <<- builds + 1L
    build(...)
  })
  eager <- .prior_linear_combination_density(priors, weights, .defer = FALSE)
  expect_false(inherits(eager$density, "prior_linear_density_deferred"))
  expect_identical(eager$n_grid, .prior_linear_density_large_grid())
  builds <- 0L

  deferred <- .prior_linear_combination_density(priors, weights)
  expect_s3_class(deferred$density, "prior_linear_density_deferred")
  expect_identical(attr(deferred, "adaptive_evaluation"), attr(eager, "adaptive_evaluation"))
  expect_identical(attr(deferred, "weights"), attr(eager, "weights"))
  expect_identical(deferred$points, eager$points)
  expect_identical(deferred$n_grid, eager$n_grid)
  expect_identical(deferred$density$mass, eager$density$mass)
  expect_true(prior_density_has_provenance(deferred))

  # ordinates, exact heights, region probabilities and plots over a given
  # range evaluate the route
  for(value in c(-1, 0, .4)){
    expect_identical(prior_density_ordinate(deferred, value), prior_density_ordinate(eager, value))
    expect_identical(.prior_linear_density_height(deferred, value),
                     .prior_linear_density_height(eager, value))
  }
  region <- list(intervals = matrix(c(-.5, 1), 1L), indicator = function(x) x > -.5 & x < 1)
  expect_identical(
    .prior_density_route_region(.prior_density_route_from_adaptive(attr(deferred, "adaptive_evaluation")), region),
    .prior_density_route_region(.prior_density_route_from_adaptive(attr(eager, "adaptive_evaluation")), region)
  )
  expect_identical(.prior_linear_density_to_plot_data(deferred, x_range = c(-3, 3)),
                   .prior_linear_density_to_plot_data(eager, x_range = c(-3, 3)))
  expect_identical(builds, 0L)

  # the first grid read builds the grid once
  expect_identical(deferred$density$x, eager$density$x)
  expect_identical(deferred$density[["y"]], eager$density$y)
  expect_identical(names(deferred$density), names(eager$density))
  expect_identical(.prior_linear_density_materialize(deferred), eager)
  expect_identical(builds, 1L)

  # an affine output map keeps the deferral (its requested grid size is the
  # density's); a nonlinear map, which can warn or fail on grid values, a
  # constant map (one atom) and a grid below the large size are built at once
  affine_arguments <- list(a = 1, b = 2)
  affine <- .prior_linear_combination_density(priors, weights, output_transformation = "lin",
                                              output_transformation_arguments = affine_arguments)
  affine_eager <- .prior_linear_combination_density(priors, weights, output_transformation = "lin",
                                                    output_transformation_arguments = affine_arguments,
                                                    .defer = FALSE)
  expect_s3_class(affine$density, "prior_linear_density_deferred")
  expect_identical(affine$n_grid, affine_eager$n_grid)
  expect_identical(.prior_linear_density_materialize(affine), affine_eager)
  builds <- 0L
  nonlinear <- .prior_linear_combination_density(priors, weights, output_transformation = "exp")
  constant <- .prior_linear_combination_density(priors, weights, output_transformation = "lin",
                                                output_transformation_arguments = list(a = 2, b = 0))
  small <- .prior_linear_combination_density(
    list(a = prior("normal", list(0, 1)), b = prior("normal", list(0, .1))), weights
  )
  for(density in list(nonlinear, constant, small)){
    expect_false(inherits(density$density, "prior_linear_density_deferred"))
  }
  expect_identical(builds, 3L)
  expect_identical(constant$points$x, 2)
  expect_null(constant$density)

  # the density of a context defers the same grid with its own record, and
  # builds it with the numerical diagnostics of the context
  context <- .prior_density_build_context(priors, names(priors), n_grid = 4096L)
  context_deferred <- .prior_density_from_context(context, weights)
  context_eager <- .prior_density_from_context(context, weights, .defer = FALSE)
  expect_s3_class(context_deferred$density, "prior_linear_density_deferred")
  expect_identical(attr(context_deferred, "adaptive_evaluation"), attr(context_eager, "adaptive_evaluation"))
  expect_identical(context_deferred$n_grid, context_eager$n_grid)
  expect_identical(prior_density_ordinate(context_deferred, .2), prior_density_ordinate(context_eager, .2))
  expect_identical(.prior_linear_density_materialize(context_deferred), context_eager)
  expect_true(is.list(attr(context_eager, "numerical_diagnostics")$grid_normalization))
})

test_that("ordered levels without atoms build their numerical grid only for grid consumers", {

  # A level of an ordered term is its total times an allocation share, and its
  # grid is the route quadrature of up to 1024 product values, so a level
  # without atoms (a continuous total with Dirichlet allocations, the default
  # Dirichlet(1, ...) included) defers it at any grid size. The middle level is
  # one share, as is the top level beside a normal intercept.
  data <- data.frame(shape = ordered(c("lo", "mid", "hi")))
  ordered_priors <- function(total, allocation = NULL){
    JAGS_formula(~ shape, "mu", data, list(intercept = prior("normal", list(0, 1)),
      shape = prior_ordered(total, allocation)))$prior_list
  }
  priors <- ordered_priors(prior("normal", list(0, 1)))
  expect_identical(priors$mu_shape$allocation$type, "default_dirichlet")
  builds <- 0L
  build <- .prior_linear_combination_grid
  local_mocked_bindings(.prior_linear_combination_grid = function(...){
    builds <<- builds + 1L
    build(...)
  })
  for(weights in list(c("mu_shape[1]" = 1), c(mu_intercept = 1, "mu_shape[2]" = 1))){
    eager <- .prior_linear_combination_density(priors, weights, n_grid = 256L, .defer = FALSE)
    builds <- 0L
    deferred <- .prior_linear_combination_density(priors, weights, n_grid = 256L)
    expect_s3_class(deferred$density, "prior_linear_density_deferred")
    expect_identical(attr(deferred, "adaptive_evaluation"), attr(eager, "adaptive_evaluation"))
    expect_identical(deferred$points, eager$points)
    expect_identical(deferred$n_grid, eager$n_grid)
    expect_identical(deferred$density$mass, eager$density$mass)
    for(value in c(-.5, .2, 1)){
      expect_identical(prior_density_ordinate(deferred, value), prior_density_ordinate(eager, value))
    }
    expect_identical(builds, 0L)
    expect_identical(.prior_linear_density_materialize(deferred), eager)
    expect_identical(builds, 1L)
  }

  # the grid size a deferred density reports is the built grid's at any grid
  # size; full totals (fixed shares of 1), whose capped product grids keep
  # their size, build at once
  for(n_grid in c(1023L, 1025L, 2047L)){
    for(weights in list(c("mu_shape[1]" = 1), c(mu_intercept = 1, "mu_shape[2]" = 1))){
      expect_identical(.prior_linear_combination_density(priors, weights, n_grid = n_grid)$n_grid,
                       .prior_linear_combination_density(priors, weights, n_grid = n_grid, .defer = FALSE)$n_grid)
    }
  }
  uniform_total <- prior_factor_levels(prior_ordered(prior("uniform", list(0, 1))), c("lo", "mid", "hi"))
  two_totals <- list(g = uniform_total, h = uniform_total)
  two_weights <- c("g[1]" = 1, "g[2]" = 1, "h[1]" = 1, "h[2]" = 1)
  two_density <- .prior_linear_combination_density(two_totals, two_weights, n_grid = 2047L)
  expect_identical(two_density$n_grid,
                   .prior_linear_combination_density(two_totals, two_weights, n_grid = 2047L, .defer = FALSE)$n_grid)
  # a product grid whose spacing differs from the combination's by about the
  # resampling tolerance, where the built grid's rounding decides, builds at once
  boundary <- c("g[1]" = 341 * (1 + sqrt(.Machine$double.eps) + 32 * .Machine$double.eps))
  boundary_density <- .prior_linear_combination_density(two_totals["g"], boundary, n_grid = 1025L)
  expect_false(inherits(boundary_density$density, "prior_linear_density_deferred"))
  expect_identical(boundary_density$n_grid,
                   .prior_linear_combination_density(two_totals["g"], boundary, n_grid = 1025L, .defer = FALSE)$n_grid)

  # a fixed allocation (a share can be 0), a total with atoms, and a product of
  # shares (the difference of the two levels), whose quadrature can resolve no
  # value, build at once
  for(case in list(
    list(priors = ordered_priors(prior("normal", list(0, 1)), c(.4, .6)), weights = c("mu_shape[1]" = 1)),
    list(priors = ordered_priors(prior_spike_and_slab(prior("normal", list(0, 1)))),
         weights = c("mu_shape[1]" = 1)),
    list(priors = priors, weights = c("mu_shape[1]" = 1, "mu_shape[2]" = -1))
  )){
    density <- .prior_linear_combination_density(case$priors, case$weights, n_grid = 256L)
    expect_false(inherits(density$density, "prior_linear_density_deferred"))
  }
  # an output map applies to the built grid, whose values an affine map can
  # collapse, so a level with one builds (and refuses) at once
  affine <- .prior_linear_combination_density(priors, c("mu_shape[1]" = 1), n_grid = 256L,
    output_transformation = "lin", output_transformation_arguments = list(a = 1, b = 2))
  expect_false(inherits(affine$density, "prior_linear_density_deferred"))
  expect_error(.prior_linear_combination_density(priors, c("mu_shape[1]" = 1), n_grid = 256L,
    output_transformation = "lin", output_transformation_arguments = list(a = 1e16, b = 1)),
    "collapses or changes orientation", fixed = TRUE)
  # a total whose numerical range collapses (normal(1, 1e-20)) refuses its
  # levels at once, in combinations and in design rows
  collapsed <- ordered_priors(prior("normal", list(1, 1e-20)))
  expect_error(.prior_linear_combination_density(collapsed, c("mu_shape[1]" = 1), n_grid = 256L),
               "collapses to one representable value", fixed = TRUE)
  collapsed_context <- .prior_density_build_context(collapsed, c("mu_intercept", "mu_shape[1]", "mu_shape[2]"),
                                                    n_grid = 256L)
  collapsed_row <- c(mu_intercept = 0, "mu_shape[1]" = 1, "mu_shape[2]" = 0)
  expect_error(.prior_density_from_context_rows(collapsed_context, rbind(collapsed_row, collapsed_row)),
               "collapses to one representable value", fixed = TRUE)
  # every refusal of the total's grid at the level's spacing stays at
  # construction: a spacing the total's range cannot hold (a weight of 1e-100)
  # and a total whose grid knots coincide (two adjacent doubles)
  adjacent <- ordered_priors(prior("uniform", list(1, 1 + .Machine$double.eps)))
  for(case in list(list(priors = priors, weights = c("mu_shape[1]" = 1e-100)),
                   list(priors = adjacent, weights = c("mu_shape[1]" = 1)))){
    eager_error <- tryCatch(.prior_linear_combination_density(case$priors, case$weights, n_grid = 256L,
                                                              .defer = FALSE), error = identity)
    expect_s3_class(eager_error, "error")
    expect_error(.prior_linear_combination_density(case$priors, case$weights, n_grid = 256L),
                 conditionMessage(eager_error), fixed = TRUE)
  }
  # design rows refuse at once with the error of their eager build
  eager_rows_of <- function(context, rows){
    local_mocked_bindings(.prior_density_rows_atom_free = function(...) FALSE)
    .prior_density_from_context_rows(context, rows)
  }
  tiny_context <- .prior_density_build_context(priors, c("mu_intercept", "mu_shape[1]", "mu_shape[2]"),
                                               n_grid = 256L)
  tiny_row <- c(mu_intercept = 0, "mu_shape[1]" = 1e-100, "mu_shape[2]" = 0)
  tiny_eager <- tryCatch(eager_rows_of(tiny_context, rbind(tiny_row, tiny_row)), error = identity)
  expect_s3_class(tiny_eager, "error")
  expect_error(.prior_density_from_context_rows(tiny_context, rbind(tiny_row, tiny_row)),
               conditionMessage(tiny_eager), fixed = TRUE)

  # a numeric multiply_by of 0 makes a row the point 0 although its
  # standardized weight is not 0, so such rows build at once with their atom
  zero_scaled <- list(x = prior("normal", list(0, 1)),
                      g = prior_factor_levels(prior_ordered(prior("normal", list(0, 1))), c("lo", "mid", "hi")))
  attr(zero_scaled$x, "multiply_by") <- 0
  zero_context <- .prior_density_build_context(zero_scaled, c("x", "g[1]", "g[2]"), n_grid = 256L)
  zero_rows <- rbind(c(x = 1, "g[1]" = 0, "g[2]" = 0), c(x = 0, "g[1]" = 1, "g[2]" = 1))
  zero_density <- .prior_density_from_context_rows(zero_context, zero_rows)
  expect_false(inherits(zero_density$density, "prior_linear_density_deferred"))
  expect_identical(zero_density, eager_rows_of(zero_context, zero_rows))
  expect_identical(zero_density$points$x, 0)

  # a row whose multiplier also enters with its own weight is refused by its
  # build, with or without an ordered prior in the context, so it refuses at once
  for(with_ordered in c(TRUE, FALSE)){
    dependent <- list(x = prior("normal", list(0, 1)), sigma = prior("normal", list(0, 1)))
    attr(dependent$x, "multiply_by") <- "sigma"
    dependent_rows <- rbind(c(x = 1, sigma = 1), c(x = 0, sigma = 1))
    if(with_ordered){
      dependent$g <- zero_scaled$g
      dependent_rows <- cbind(dependent_rows, "g[1]" = c(0, 1), "g[2]" = c(0, 0))
    }
    dependent_context <- .prior_density_build_context(dependent, colnames(dependent_rows), n_grid = 256L)
    dependent_eager <- tryCatch(eager_rows_of(dependent_context, dependent_rows), error = identity)
    expect_s3_class(dependent_eager, "error")
    expect_error(.prior_density_from_context_rows(dependent_context, dependent_rows),
                 conditionMessage(dependent_eager), fixed = TRUE)
  }

  # the design rows of the levels (a marginal_posterior() level) defer as well
  # (each coefficient is one Beta share; both together are the total)
  context <- .prior_density_build_context(priors, c("mu_intercept", "mu_shape[1]", "mu_shape[2]"),
                                          n_grid = 256L)
  rows <- rbind(c(mu_intercept = 1, "mu_shape[1]" = 1, "mu_shape[2]" = 0),
                c(mu_intercept = 1, "mu_shape[1]" = 0, "mu_shape[2]" = 1))
  eager_rows <- local({
    local_mocked_bindings(.prior_density_rows_atom_free = function(...) FALSE)
    .prior_density_from_context_rows(context, rows)
  })
  deferred_rows <- .prior_density_from_context_rows(context, rows)
  expect_s3_class(deferred_rows$density, "prior_linear_density_deferred")
  expect_identical(deferred_rows$n_grid, eager_rows$n_grid)
  expect_identical(deferred_rows$points, eager_rows$points)
  expect_identical(prior_density_ordinate(deferred_rows, .3), prior_density_ordinate(eager_rows, .3))
  expect_identical(.prior_linear_density_materialize(deferred_rows), eager_rows)

  # a row whose every source is a rounding residue (a uniform range of 64
  # representable values) is a point: such rows, a row without an ordered term
  # beside an ordered prior, and contexts without one build at once with that atom
  residue_eps <- .Machine$double.eps
  residue <- list(x = prior("uniform", list(1, 1 + 64 * residue_eps)), y = prior("normal", list(0, 1)),
                  g = zero_scaled$g)
  residue_cases <- list(
    list(priors = c("x", "g"), rows = rbind(c(x = 1, "g[1]" = 0, "g[2]" = 0),
                                            c(x = 1, "g[1]" = 0, "g[2]" = 0))),
    list(priors = c("x", "y"), rows = rbind(c(x = 1, y = 0), c(x = 1, y = 0))),
    list(priors = c("x", "y"), rows = rbind(c(x = 1, y = 0), c(x = 0, y = 1)))
  )
  for(case in residue_cases){
    residue_context <- .prior_density_build_context(residue[case$priors], colnames(case$rows), n_grid = 256L)
    residue_density <- .prior_density_from_context_rows(residue_context, case$rows)
    expect_false(inherits(residue_density$density, "prior_linear_density_deferred"))
    expect_identical(residue_density, eager_rows_of(residue_context, case$rows))
    expect_gt(nrow(residue_density$points), 0L)
  }
  # so is a product row whose linear part and multiplier are both rounding
  # residues, alone and beside a continuous row
  product_residue <- list(x = prior("uniform", list(1, 1 + 64 * residue_eps)),
                          sigma = prior("uniform", list(1, 1 + 64 * residue_eps)),
                          y = prior("normal", list(0, 1)))
  attr(product_residue$x, "multiply_by") <- "sigma"
  for(product_rows in list(rbind(c(x = 1, sigma = 0, y = 0), c(x = 1, sigma = 0, y = 0)),
                           rbind(c(x = 1, sigma = 0, y = 0), c(x = 0, sigma = 0, y = 1)))){
    product_context <- .prior_density_build_context(product_residue, colnames(product_rows), n_grid = 256L)
    product_density <- .prior_density_from_context_rows(product_context, product_rows)
    expect_false(inherits(product_density$density, "prior_linear_density_deferred"))
    expect_identical(product_density, eager_rows_of(product_context, product_rows))
    expect_gt(nrow(product_density$points), 0L)
  }

  # an invalid source map and non-finite weights refuse at once
  scalar_context <- .prior_density_build_context(list(x = prior("normal", list(0, 1))), "x", n_grid = 256L)
  scalar_rows <- rbind(c(x = 1), c(x = 1))
  log_eager <- tryCatch(local({
    local_mocked_bindings(.prior_density_rows_atom_free = function(...) FALSE)
    .prior_density_from_context_rows(scalar_context, scalar_rows, source_transforms = c(x = "log"))
  }), error = identity)
  expect_s3_class(log_eager, "error")
  expect_error(.prior_density_from_context_rows(scalar_context, scalar_rows, source_transforms = c(x = "log")),
               conditionMessage(log_eager), fixed = TRUE)
  infinite_rows <- rbind(c(x = Inf), c(x = Inf))
  infinite_eager <- tryCatch(eager_rows_of(scalar_context, infinite_rows), error = identity)
  expect_s3_class(infinite_eager, "error")
  expect_error(.prior_density_from_context_rows(scalar_context, infinite_rows),
               conditionMessage(infinite_eager), fixed = TRUE)
  bad_map <- list(fun = identity, inv = identity, jac = function(x) rep(1, length(x)),
                  output_support = c(1, -1))
  bad_map_eager <- tryCatch(local({
    local_mocked_bindings(.prior_density_rows_atom_free = function(...) FALSE)
    .prior_density_from_context_rows(scalar_context, scalar_rows, output_transformation = bad_map)
  }), error = identity)
  expect_s3_class(bad_map_eager, "error")
  expect_error(.prior_density_from_context_rows(scalar_context, scalar_rows, output_transformation = bad_map),
               conditionMessage(bad_map_eager), fixed = TRUE)
  # only the affine map with valid coefficients keeps the deferral; every other
  # map (a custom map with a non-callable component, an unknown name, an
  # invalid coefficient) is applied, and refused, at once
  for(map in list(list(transformation = list(fun = 0, inv = identity, jac = function(x) rep(1, length(x))),
                       arguments = NULL),
                  list(transformation = "not_a_map", arguments = NULL),
                  list(transformation = "lin", arguments = list(a = "invalid", b = 1)))){
    map_eager <- tryCatch(local({
      local_mocked_bindings(.prior_density_rows_atom_free = function(...) FALSE)
      .prior_density_from_context_rows(scalar_context, scalar_rows, output_transformation = map$transformation,
                                       output_transformation_arguments = map$arguments)
    }), error = identity)
    expect_s3_class(map_eager, "error")
    expect_error(.prior_density_from_context_rows(scalar_context, scalar_rows,
                                                  output_transformation = map$transformation,
                                                  output_transformation_arguments = map$arguments),
                 conditionMessage(map_eager), fixed = TRUE)
  }
  affine_rows <- .prior_density_from_context_rows(scalar_context, scalar_rows, output_transformation = "lin",
                                                  output_transformation_arguments = list(a = 1, b = 2))
  expect_s3_class(affine_rows$density, "prior_linear_density_deferred")

  # a product without a structural route (a log source) is the numerical
  # product of its factors' grids, whose range here underflows to the atom 0:
  # such rows build at once with that atom
  tiny_product <- list(x = prior("uniform", list(1, 2)), sigma = prior("uniform", list(1e-200, 2e-200)))
  attr(tiny_product$x, "multiply_by") <- "sigma"
  tiny_product_rows <- rbind(c(x = 1e-200, sigma = 0), c(x = 1e-200, sigma = 0))
  tiny_product_context <- .prior_density_build_context(tiny_product, colnames(tiny_product_rows), n_grid = 256L)
  tiny_product_density <- .prior_density_from_context_rows(tiny_product_context, tiny_product_rows,
                                                           source_transforms = c(x = "log"))
  expect_false(inherits(tiny_product_density$density, "prior_linear_density_deferred"))
  expect_identical(tiny_product_density, local({
    local_mocked_bindings(.prior_density_rows_atom_free = function(...) FALSE)
    .prior_density_from_context_rows(tiny_product_context, tiny_product_rows, source_transforms = c(x = "log"))
  }))
})

# A small fitted object whose formula parameter is standardized (x), with one
# more parameter (sigma) outside the formula.
transformed_density_test_fit <- function(x_prior = prior("normal", list(0, 1))){

  scaled <- JAGS_formula(
    ~ x, "mu",
    data = data.frame(x = c(1, 2, 3.5, 4, 6, 8.5)),
    prior_list = list(intercept = prior("normal", list(0, 1)), x = x_prior),
    formula_scale = list(x = TRUE)
  )
  set.seed(4)
  n <- 40L
  posterior <- cbind(
    mu_intercept = stats::rnorm(n),
    mu_x         = stats::rnorm(n, .2, .2),
    sigma        = abs(stats::rnorm(n, 1, .1))
  )
  fit <- structure(
    list(mcmc = coda::mcmc.list(coda::mcmc(posterior)),
         monitor = colnames(posterior), sample = n),
    class = "BayesTools_fit"
  )
  attr(fit, "prior_list") <- c(scaled$prior_list, list(sigma = prior("gamma", list(2, 2))))
  attr(fit, "formula_design") <- list(mu = scaled$formula_design)
  attr(fit, "formula_scale") <- list(mu = scaled$formula_scale)
  fit <- attach_test_parameter_map(fit)
  .bt_attach_fit_contract(.bt_attach_draw_geometry(.bt_attach_parameter_map(fit)))
}

# The values of a density, without the record of the context it was built from
# (which holds the evaluation arguments, not the density).
transformed_density_payload <- function(density){

  values <- attributes(density)
  values[["adaptive_evaluation"]] <- NULL
  out <- unclass(density)
  attributes(out) <- values
  out
}

# Reference: .generate_transformed_prior_densities() without a memo, which is the
# pre-memo computation of every prior column of the list.
test_that("transformed prior densities are computed once per fit and only for the requested parameters", {

  fit <- transformed_density_test_fit()
  original <- BayesTools:::.prior_linear_combination_density
  calls <- 0L
  testthat::local_mocked_bindings(
    .prior_linear_combination_density = function(...){
      calls <<- calls + 1L
      original(...)
    },
    .package = "BayesTools"
  )
  request <- function(parameters, n_prior_samples = 512L, fit. = fit){
    as_mixed_posteriors(fit., parameters, transform_scaled = TRUE, n_prior_samples = n_prior_samples)
  }
  densities <- function(samples) .bt_meta_get(samples, "prior_densities")

  # only the prior columns of the requested parameters are built
  calls <- 0L
  intercept <- request("mu_intercept")
  expect_identical(names(densities(intercept)), "mu_intercept")
  first_cost <- calls
  expect_gt(first_cost, 0L)

  # the same request again, and a subset of it, build nothing
  calls <- 0L
  again <- request("mu_intercept")
  expect_identical(calls, 0L)
  expect_identical(densities(again)$mu_intercept, densities(intercept)$mu_intercept)

  # a wider request builds only the columns that are new
  calls <- 0L
  both <- request(c("mu_intercept", "mu_x"))
  expect_identical(names(densities(both)), c("mu_intercept", "mu_x"))
  expect_gt(calls, 0L)
  expect_lt(calls, 2L * first_cost)
  expect_identical(densities(both)$mu_intercept, densities(intercept)$mu_intercept)
  calls <- 0L
  request(c("mu_x", "mu_intercept"))
  expect_identical(calls, 0L)

  # every column equals the unmemoized computation from the same inputs
  prior_list <- attr(fit, "prior_list")
  column_names <- colnames(as.matrix(fit$mcmc[[1L]]))
  reference <- .generate_transformed_prior_densities(
    prior_list, column_names, attr(fit, "formula_scale"), n_grid = 512L
  )
  all_columns <- request(c("mu_intercept", "mu_x", "sigma"))
  expect_identical(names(densities(all_columns)), c("mu_intercept", "mu_x", "sigma"))
  for(column in names(reference)){
    expect_identical(
      transformed_density_payload(densities(all_columns)[[column]]),
      transformed_density_payload(reference[[column]]),
      info = column
    )
  }

  # any change of an input is recomputed and never answered from the memo
  calls <- 0L
  request("mu_intercept", n_prior_samples = 1024L)
  expect_gt(calls, 0L)
  # (the memo keeps two input sets: use the original one so that the changed
  # prior below displaces the grid of 1024 instead)
  calls <- 0L
  request(c("mu_intercept", "mu_x"))
  expect_identical(calls, 0L)
  changed <- fit
  attr(changed, "prior_list")$mu_x <- prior("normal", list(0, 2))
  calls <- 0L
  shifted <- request(c("mu_intercept", "mu_x"), fit. = changed)
  expect_gt(calls, 0L)
  shifted_reference <- .generate_transformed_prior_densities(
    attr(changed, "prior_list"), column_names, attr(fit, "formula_scale"), n_grid = 512L
  )
  for(column in c("mu_intercept", "mu_x")){
    expect_identical(
      transformed_density_payload(densities(shifted)[[column]]),
      transformed_density_payload(shifted_reference[[column]]),
      info = column
    )
  }
  expect_false(identical(
    transformed_density_payload(densities(shifted)$mu_x),
    transformed_density_payload(densities(both)$mu_x)
  ))
  # ... while the original inputs are still answered from their own entry
  calls <- 0L
  request(c("mu_intercept", "mu_x"))
  expect_identical(calls, 0L)

  # what was derived from a fitted map is dropped when the map's tables are
  # replaced, so a fit with edited metadata never reuses the old densities
  edited <- fit
  edited_map <- attr(edited, "parameter_map")
  edited_map$quantities$display_label[[1L]] <- "relabelled"
  attr(edited, "parameter_map") <- edited_map
  request(c("mu_intercept", "mu_x"))
  calls <- 0L
  request(c("mu_intercept", "mu_x"))
  expect_identical(calls, 0L)
  request(c("mu_intercept", "mu_x"), fit. = edited)
  expect_gt(calls, 0L)

  # the memo is bounded and does not consume random numbers
  set.seed(9)
  seed <- .Random.seed
  for(n_grid in seq(600L, by = 100L, length.out = 8L)){
    request("mu_x", n_prior_samples = n_grid)
  }
  expect_identical(.Random.seed, seed)
  memo <- BayesTools:::.bt_prior_density_memo(fit)
  expect_identical(length(memo$entries), BayesTools:::.bt_prior_density_memo_limit())

  # a fit without a parameter map has nothing to memoize against and computes
  expect_null(BayesTools:::.bt_prior_density_memo(structure(list(), class = "BayesTools_fit")))
  calls <- 0L
  .generate_transformed_prior_densities(prior_list, column_names, attr(fit, "formula_scale"), n_grid = 512L)
  .generate_transformed_prior_densities(prior_list, column_names, attr(fit, "formula_scale"), n_grid = 512L)
  expect_gt(calls, first_cost)
})

# Reference: the unmemoized computation of the same inputs (no memo), which is
# what a recomputation after eviction has to reproduce bit for bit.
test_that("the transformed prior density memo keeps the two most recently used input sets of a fit", {

  fit <- transformed_density_test_fit()
  original <- BayesTools:::.prior_linear_combination_density
  calls <- 0L
  testthat::local_mocked_bindings(
    .prior_linear_combination_density = function(...){
      calls <<- calls + 1L
      original(...)
    },
    .package = "BayesTools"
  )
  columns <- c("mu_intercept", "mu_x")
  payloads <- function(densities){
    stats::setNames(lapply(columns, function(column){
      transformed_density_payload(densities[[column]])
    }), columns)
  }
  # the density builds and the density payloads of a request with one grid
  built <- function(n_prior_samples){
    calls <<- 0L
    samples <- as_mixed_posteriors(fit, columns, transform_scaled = TRUE, n_prior_samples = n_prior_samples)
    list(calls = calls, payload = payloads(.bt_meta_get(samples, "prior_densities")))
  }
  prior_list <- attr(fit, "prior_list")
  column_names <- colnames(as.matrix(fit$mcmc[[1L]]))
  reference <- function(n_grid){
    payloads(.generate_transformed_prior_densities(
      prior_list, column_names, attr(fit, "formula_scale"), n_grid = n_grid
    ))
  }

  expect_identical(BayesTools:::.bt_prior_density_memo_limit(), 2L)
  memo <- BayesTools:::.bt_prior_density_memo(fit)
  set.seed(11)
  seed <- .Random.seed

  # three distinct input sets (grids A, B, C); a hit moves its set to the front
  a1 <- built(512L)
  b1 <- built(768L)
  expect_gt(a1$calls, 0L)
  expect_gt(b1$calls, 0L)
  expect_length(memo$entries, 2L)
  expect_identical(built(768L)$calls, 0L)
  expect_identical(built(512L)$calls, 0L)

  # the third set evicts the least recently used one: B, although A is older,
  # because A was used last
  c1 <- built(1024L)
  expect_gt(c1$calls, 0L)
  expect_length(memo$entries, 2L)
  expect_identical(built(512L)$calls, 0L)
  expect_identical(built(1024L)$calls, 0L)

  # a re-request after eviction builds the same densities again, and evicts the
  # set used least recently (now A)
  b2 <- built(768L)
  expect_identical(b2$calls, b1$calls)
  expect_identical(b2$payload, b1$payload)
  expect_length(memo$entries, 2L)
  expect_identical(built(1024L)$calls, 0L)
  a2 <- built(512L)
  expect_identical(a2$calls, a1$calls)
  expect_identical(a2$payload, a1$payload)
  expect_length(memo$entries, 2L)

  # with and without eviction the values are those of the unmemoized computation
  expect_identical(a1$payload, reference(512L))
  expect_identical(b1$payload, reference(768L))
  expect_identical(c1$payload, reference(1024L))
  expect_identical(a2$payload, reference(512L))
  expect_identical(b2$payload, reference(768L))
  expect_identical(.Random.seed, seed)
})

for(weight_scale in c(1e-200, 1e200)){
  test_that(paste("N03 independent normal scale identity at", weight_scale), {

    vector_prior <- prior("mnormal", list(mean = 0, sd = 1, K = 2))
    scalar <- BayesTools:::.prior_linear_vector_scalar_prior(
      vector_prior, c(weight_scale, weight_scale)
    )
    expect_identical(scalar$distribution, "normal")
    # Var(w1 X1 + w2 X2) = (w1 sigma)^2 + (w2 sigma)^2.
    # Dividing by the independently known scale avoids absolute tolerances
    # treating a positive 1e-200-scale SD as a structural zero.
    expect_equal(scalar$parameters$sd / weight_scale, sqrt(2), tolerance = 1e-14)
    expect_identical(scalar$parameters$mean, 0)
  })
}

test_that("combined normal scale remains finite when the norm overflows", {

  vector_prior <- prior("mnormal", list(mean = 0, sd = 1e-200, K = 2))
  scalar <- BayesTools:::.prior_linear_vector_scalar_prior(
    vector_prior, c(1.3e308, -1.3e308)
  )
  expect_identical(scalar$distribution, "normal")
  expect_equal(scalar$parameters$sd / 1.3e108, sqrt(2), tolerance = 1e-12)
})

test_that("only all-zero normal weights give the structural zero", {

  scalar <- BayesTools:::.prior_linear_vector_scalar_prior(
    prior("mnormal", list(mean = 3, sd = 1, K = 2)), c(0, 0)
  )
  expect_true(is.prior.point(scalar))
  expect_identical(scalar$parameters$location, 0)
})

test_that("empty weights retain the structural zero without warnings", {

  vector_prior <- prior("mnormal", list(mean = 0, sd = 1, K = 2))
  expect_no_warning(scalar <- BayesTools:::.prior_linear_vector_scalar_prior(vector_prior, numeric()))
  expect_true(is.prior.point(scalar))
  expect_identical(scalar$parameters$location, 0)
})

test_that("subnormal weights keep a representable combined normal scale", {

  weights <- c(1e-320, 1e-320)
  vector_prior <- prior("mnormal", list(mean = 0, sd = 1e308, K = 2))
  scalar <- BayesTools:::.prior_linear_vector_scalar_prior(vector_prior, weights)
  expect_identical(scalar$distribution, "normal")
  expect_equal(scalar$parameters$sd / (1e308 * max(abs(weights))), sqrt(2), tolerance = 1e-12)
})

test_that("t projections preserve scale, location and degrees of freedom", {

  scalar <- BayesTools:::.prior_linear_vector_scalar_prior(
    prior("mt", list(location = 2, scale = 3, df = 7, K = 2)), c(.6, .8)
  )
  expect_identical(scalar$distribution, "t")
  expect_equal(unlist(scalar$parameters[c("location", "scale", "df")], use.names = FALSE),
               c(2.8, 3, 7), tolerance = 1e-14)
})

test_that("accepted subnormal quadrature reports unavailable full precision", {

  route <- list(type = "conditional_normal", n_grid = 1024L, spec = list(
    additive_mean = 0, additive_sd = 0, product_mean = 0, product_sd = 1,
    multiplier = prior("beta", list(2, 2)), bounds = c(0, 1), sources = list()
  ))
  ordinate <- BayesTools:::.prior_density_route_ordinate(route, 38)
  expect_identical(ordinate$behavior, "regular")
  expect_false(ordinate$exact)
  expect_true(is.na(ordinate$log_density))
  expect_true(ordinate$provenance$integration$converged)
  expect_identical(ordinate$provenance$integration$message, "OK")
  expect_match(ordinate$reason, "not representable at full precision", fixed = TRUE)
  condition <- tryCatch(BayesTools:::.prior_linear_density_exact_height(ordinate), error = identity)
  expect_s3_class(condition, "error")
  message <- conditionMessage(condition)
  expect_match(message, "unavailable", fixed = TRUE)
  expect_match(message, ordinate$reason, fixed = TRUE)
  expect_false(grepl("rejected by diagnostics", message, fixed = TRUE))
  expect_false(grepl("n_samples", message, fixed = TRUE))
})

test_that("full-precision quadrature returns its height with diagnostics", {

  route <- list(type = "conditional_normal", n_grid = 1024L, spec = list(
    additive_mean = 0, additive_sd = 0, product_mean = 0, product_sd = 1,
    multiplier = prior("beta", list(2, 2)), bounds = c(0, 1), sources = list()
  ))
  ordinate <- BayesTools:::.prior_density_route_ordinate(route, 37)
  height <- BayesTools:::.prior_linear_density_exact_height(ordinate)
  expect_true(ordinate$exact)
  expect_true(is.finite(height) && height > .Machine$double.xmin)
  expect_identical(as.numeric(height), exp(ordinate$log_density))
  expect_true(attr(height, "numerical_diagnostics")$converged)
})

test_that("rejected real quadrature keeps its diagnostic remedy", {

  priors <- list(a = prior("normal", list(0, 1)), b = prior("normal", list(0, 1)),
                 s = prior("beta", list(.1, .1)))
  attr(priors$b, "multiply_by") <- "s"
  spec <- BayesTools:::.prior_conditional_normal_spec(
    priors, BayesTools:::.prior_linear_split_multiply_groups(priors, c(a = 1, b = 1)),
    c(a = NA_character_, b = NA_character_)
  )
  ordinate <- BayesTools:::.prior_conditional_normal_ordinate(spec, 0, n_grid = 21)
  expect_false(ordinate$provenance$integration$converged)
  expect_error(BayesTools:::.prior_linear_density_exact_height(ordinate),
               "Conditional-normal prior density was rejected by diagnostics: integration reported",
               fixed = TRUE)
})

test_that("a multivariate t projection whose norm overflows before scaling keeps its structural route", {

  # scale 1e-308 and weights 1.3e308: the projected scale 1.3 sqrt(2) is
  # representable although the norm of the weights is not
  vector_t <- prior("mt", list(location = 0, scale = 1e-308, df = 5, K = 2))
  weights <- c("p[1]" = 1.3e308, "p[2]" = 1.3e308)
  transforms <- stats::setNames(rep(NA_character_, 2L), names(weights))
  terms <- .prior_density_route_vector_t_terms(list(p = vector_t), weights, transforms)
  expect_false(is.null(terms))
  expect_equal(terms$prior_list$p$parameters$scale, 1.3 * sqrt(2), tolerance = 1e-14)
  expect_identical(terms$prior_list$p$parameters$location, 0)
  expect_identical(.prior_density_route_linear(list(p = vector_t), weights, transforms, 128)$type, "scalar")
  density <- .prior_linear_combination_density(list(p = vector_t), weights, n_grid = 128)
  ordinate <- prior_density_ordinate(density, 1)
  expect_identical(ordinate$behavior, "regular")
  expect_true(ordinate$exact)
  expect_equal(ordinate$log_density, extraDistr::dlst(1, df = 5, mu = 0, sigma = 1.3 * sqrt(2), log = TRUE),
               tolerance = 1e-12)
  # a zero combination is still the point at 0, not a scalar t
  zero <- prior_density_ordinate(.prior_linear_combination_density(
    list(p = prior("mt", list(location = 2, scale = .5, df = 5, K = 2))), c("p[1]" = 0)), 0)
  expect_identical(zero$behavior, "point_mass")
})

for(location in c(0, 1e-200)){
  test_that(paste("N03 location identity for overflowing positive normal weights at", location), {

    scalar <- BayesTools:::.prior_linear_vector_scalar_prior(
      prior("mnormal", list(mean = location, sd = 1e-200, K = 2)), c(1.3e308, 1.3e308)
    )
    expect_identical(scalar$distribution, "normal")
    if(location == 0){
      expect_identical(scalar$parameters$mean, 0)
    }else{
      # E[w1 X1 + w2 X2] = w1 E[X1] + w2 E[X2].
      expect_equal(scalar$parameters$mean / 1e108, 2.6, tolerance = 1e-14)
    }
    expect_equal(scalar$parameters$sd / 1.3e108, sqrt(2), tolerance = 1e-12)
  })
  test_that(paste("N03 location identity for overflowing positive t weights at", location), {

    scalar <- BayesTools:::.prior_linear_vector_scalar_prior(
      prior("mt", list(location = location, scale = 1e-200, df = 7, K = 2)), c(1.3e308, 1.3e308)
    )
    expect_identical(scalar$distribution, "t")
    if(location == 0){
      expect_identical(scalar$parameters$location, 0)
    }else{
      expect_equal(scalar$parameters$location / 1e108, 2.6, tolerance = 1e-14)
    }
    expect_equal(scalar$parameters$scale / 1.3e108, sqrt(2), tolerance = 1e-12)
    expect_identical(scalar$parameters$df, 7)
  })
  test_that(paste("N03 bound independent point-factor location at", location), {

    point_factor <- prior_factor_levels(
      prior_factor("point", list(location = location), contrast = "independent"), c("a", "b")
    )
    scalar <- BayesTools:::.prior_linear_vector_scalar_prior(point_factor, c(1.3e308, 1.3e308))
    expect_true(is.prior.point(scalar))
    if(location == 0){
      expect_identical(scalar$parameters$location, 0)
    }else{
      expect_equal(scalar$parameters$location / 1e108, 2.6, tolerance = 1e-14)
    }
  })
}

test_that("invalid point-factor weights cannot become a structural zero", {

  point_factor <- prior_factor_levels(
    prior_factor("point", list(location = 0), contrast = "independent"), c("a", "b")
  )
  expect_error(BayesTools:::.prior_linear_vector_scalar_prior(point_factor, c(Inf, 1)), "location")
  expect_error(BayesTools:::.prior_linear_vector_scalar_prior(point_factor, c(NA_real_, 1)),
               "The 'weights' must be defined.", fixed = TRUE)
})

test_that("subnormal base product retains the independent normal scale", {

  vector_prior <- prior("mnormal", list(mean = 0, sd = 1.5e-8, K = 4))
  scalar <- BayesTools:::.prior_linear_vector_scalar_prior(vector_prior, rep(1e-300, 4))
  expect_identical(scalar$distribution, "normal")
  # Four independent equal-weight normals have SD = 2 * weight * source SD.
  # This exercises the subnormal base branch; the 1e-12 relative tolerance
  # allows ordinary log/exp rounding.
  expect_equal(scalar$parameters$sd / (1e-300 * 1.5e-8), 2, tolerance = 1e-12)
})

test_that("multivariate point projection retains a finite tiny location", {

  scalar <- BayesTools:::.prior_linear_vector_scalar_prior(
    prior("mpoint", list(location = 1e-200, K = 2)), c(1.3e308, 1.3e308)
  )
  expect_true(is.prior.point(scalar))
  expect_equal(scalar$parameters$location / 1e108, 2.6, tolerance = 1e-14)
})

test_that("centered mean-difference point factor retains structural zero", {

  point_factor <- prior_factor_levels(
    prior_factor("point", list(location = 0), contrast = "meandif"), c("a", "b", "c")
  )
  scalar <- BayesTools:::.prior_linear_vector_scalar_prior(point_factor, c(1.3e308, 1.3e308))
  expect_true(is.prior.point(scalar))
  expect_identical(scalar$parameters$location, 0)
})

test_that("unrepresentable normal scales and invalid weights remain refused", {

  vector_prior <- prior("mnormal", list(mean = 0, sd = 2, K = 2))
  expect_error(BayesTools:::.prior_linear_vector_scalar_prior(vector_prior, c(1e308, 1e308)),
               "must be finite", fixed = TRUE)
  expect_error(BayesTools:::.prior_linear_vector_scalar_prior(vector_prior, c(Inf, 1)),
               "The 'mean' must be defined.", fixed = TRUE)
  expect_error(BayesTools:::.prior_linear_vector_scalar_prior(vector_prior, c(NA_real_, 1)),
               "The 'weights' must be defined.", fixed = TRUE)
})


test_that("consumed numeric scales survive stored recipes and retained Cauchy siblings", {

  scaled <- prior("uniform", list(-1, 1)); attr(scaled, "multiply_by") <- 2
  plain <- prior("uniform", list(-2, 2))
  for(siblings in list(list(y = prior("uniform", list(-1, 1)), z = prior("uniform", list(-1, 1))),
                       list(y = prior("cauchy", list(0, 1)), z = prior("cauchy", list(0, 1))))){
    priors <- c(list(x = scaled), siblings)
    reference_priors <- c(list(x = plain), siblings)
    weights <- c(x = 1, y = 1, z = 1)
    route <- .prior_density_route_linear(priors, weights, NULL, 4096L)
    reference <- .prior_density_route_linear(reference_priors, weights, NULL, 4096L)
    if(identical(route$type, "unknown")){
      actual_grid <- .prior_density_route_recipe_grid(route$recipe)
      reference_grid <- .prior_density_route_recipe_grid(reference$recipe)
      expect_equal(actual_grid$density$x, reference_grid$density$x, tolerance = 0)
      expect_equal(actual_grid$density$y, reference_grid$density$y, tolerance = 0)
      expect_identical(actual_grid$points, reference_grid$points)
      expect_identical(route$recipe$weights, c(x = 2, y = 1, z = 1))
      expect_null(attr(route$recipe$prior_list$x, "multiply_by", exact = TRUE))
      expect_identical(route$recipe$prior_list$x$parameters, scaled$parameters)
      expect_identical(route$additive_measure$support, reference$additive_measure$support)
    }else{
      expect_equal(.prior_density_route_ordinate(route, 0)$log_density,
        .prior_density_route_ordinate(reference, 0)$log_density, tolerance = 1e-12)
    }
  }
})

test_that("the product grid does not depend on the unit of its terms", {

  product_grid <- function(rate){
    first <- prior("gamma", list(2, rate))
    second <- prior("gamma", list(3, rate))
    attr(first, "multiply_by") <- "s"
    attr(second, "multiply_by") <- "s"
    priors <- list(b1 = first, b2 = second, s = prior("lognormal", list(0, .5)))
    density <- .prior_linear_combination_density(priors, c(b1 = 1, b2 = 1))$density
    # rescaled to the unit rate: Z = G * S with G ~ gamma(5, 1) and S the lognormal
    x <- density$x * rate
    y <- density$y / rate
    list(x = x, y = y, heights = stats::approx(x, y, xout = c(2, 5, 10))$y, mean = sum(x * y) * (x[2] - x[1]))
  }
  reference <- vapply(c(2, 5, 10), function(z){
    stats::integrate(function(s) stats::dgamma(z / s, 5, 1) / s * stats::dlnorm(s, 0, .5), 0, Inf, rel.tol = 1e-10)$value
  }, numeric(1))

  unit <- product_grid(1)
  # the grid's own quadrature error is about 1e-3 relative at these heights
  expect_equal(unit$heights, reference, tolerance = 2e-3)
  expect_equal(unit$mean, 5 * exp(.5^2 / 2), tolerance = 2e-3)
  for(rate in c(1e3, 1e8, 1e9, 3e9, 1e10)){
    scaled <- product_grid(rate)
    expect_equal(scaled$heights, unit$heights, tolerance = 1e-12)
    expect_equal(scaled$mean, unit$mean, tolerance = 1e-12)
    expect_equal(scaled$y, unit$y, tolerance = 1e-10)
  }
})

test_that("a two-term convolution ordinate takes the one-sided limit only at the exact ends of its support", {

  # The upper end of 0.1 A + 0.2 B with A, B on [0, 1] is the exact sum
  # 0.30000000000000001665 of the doubles 0.1 and 0.2, the midpoint of the
  # doubles 0.3 and 0.1 + 0.2 = 0.30000000000000004, so neither is the end:
  # the second lies outside the support (density zero), the first inside it,
  # 2.8e-17 below the end, where the density of the uniform pair is
  # 1.39e-15 (it vanishes linearly at the end) and the quadrature, whose
  # breakpoints round by more than that distance, cannot resolve it (it gave
  # 1.15e-15): it is refused with a classed condition. e7bc232b took both
  # doubles as the end and served the limit 0 for the uniform pair.
  beta <- prior("beta", list(.5, .5))
  uniform <- prior("uniform", list(0, 1))
  pair <- function(term, weights) .prior_linear_combination_density(list(a = term, b = term), weights)
  beta_pair <- pair(beta, c(a = .1, b = .2))
  uniform_pair <- pair(uniform, c(a = .1, b = .2))

  for(law in list(beta_pair, uniform_pair)){
    beyond <- prior_density_ordinate(law, .1 + .2)
    expect_identical(beyond$behavior, "zero")
    expect_true(beyond$exact)
    expect_match(beyond$reason, "outside the prior support", fixed = TRUE)
    inside <- prior_density_ordinate(law, .3)
    expect_false(inside$exact)
    expect_s3_class(inside$provenance$numerical_condition, "BayesTools_numerical_unavailable")
  }
  expect_identical(as.numeric(.prior_linear_density_height(uniform_pair, .1 + .2)), 0)
  # interior values are unchanged
  expect_identical(prior_density_ordinate(beta_pair, .15)$behavior, "regular")
  expect_equal(as.numeric(.prior_linear_density_height(uniform_pair, .15)), 5, tolerance = 1e-9)

  # the end of 0.1 A + 0.7 B is 0.79999999999999996114, between 0.1 + 0.7
  # (2.8e-17 inside) and 0.8 (8.3e-17 outside): 0.8 has the density zero
  # outside the support, and 0.1 + 0.7 is refused as above
  beta_wide <- pair(beta, c(a = .1, b = .7))
  uniform_wide <- pair(uniform, c(a = .1, b = .7))
  expect_identical(.1 + .7 == .8, FALSE)
  for(law in list(beta_wide, uniform_wide)){
    above <- prior_density_ordinate(law, .8)
    expect_identical(above$behavior, "zero")
    expect_true(above$exact)
    expect_match(above$reason, "outside the prior support", fixed = TRUE)
    below <- prior_density_ordinate(law, .1 + .7)
    expect_false(below$exact)
    expect_s3_class(below$provenance$numerical_condition, "BayesTools_numerical_unavailable")
  }
  outside <- prior_density_ordinate(beta_wide, .8 + 1e-6)
  expect_identical(outside$behavior, "zero")
  expect_match(outside$reason, "outside the prior support", fixed = TRUE)
  # 1e-10 inside the end, beyond the rounding of the quadrature, the density
  # of the uniform pair is the closed form (m - x) / 0.07 at the end m
  inside <- prior_density_ordinate(uniform_wide, .8 - 1e-10)
  expect_true(inside$exact)
  expect_equal(exp(inside$log_density), (.1 + .7 - (.8 - 1e-10)) / .07, tolerance = 1e-4)

  # the batched plan takes the same classification
  spec <- .prior_density_route_linear(list(a = uniform, b = uniform), c(a = .1, b = .7), NULL, 128L)$spec
  plan <- .prior_convolution_density_plan(spec, c(.4, .8, .1 + .7, .9))
  expect_identical(plan$zero, c(FALSE, TRUE, FALSE, TRUE))
  expect_identical(plan$special, c(FALSE, FALSE, TRUE, FALSE))
})

test_that("convolution breakpoints keep the images of support bounds beside a singular bound", {

  combination <- function(priors, weights = c(a = 1, b = 1)){
    .prior_linear_combination_density(priors, weights, n_grid = 4096L)
  }
  ordinate_matches <- function(density, x, reference, tolerance = 1e-6, reported = TRUE){
    ordinate <- prior_density_ordinate(density, x)
    expect_true(ordinate$exact)
    expect_identical(ordinate$behavior, "regular")
    estimate <- exp(ordinate$log_density)
    expect_equal(estimate, reference, tolerance = tolerance)
    if(reported) expect_lte(abs(estimate - reference), ordinate$provenance$integration$absolute_error)
  }
  region_matches <- function(priors, x, reference){
    spec <- .prior_density_route_linear(priors, c(a = 1, b = 1), NULL, 4096L)$spec
    expect_equal(.prior_convolution_region(spec, matrix(c(0, x), nrow = 1), 4096L)$value, reference, tolerance = 1e-6)
  }

  # Gamma(.1, rate) + Gamma(.1, rate) = Gamma(.2, rate) in any unit
  for(rate in c(1, 1e3, 1e6)){
    priors <- list(a = prior("gamma", list(.1, rate)), b = prior("gamma", list(.1, rate)))
    x <- .2 / rate
    ordinate_matches(combination(priors), x, stats::dgamma(x, .2, rate))
    region_matches(priors, x, stats::pgamma(x, .2, rate))
  }
  # ... and in either order of unequal shapes
  for(rate in c(1, 1e6)){
    for(shapes in list(c(.6, .3), c(.3, .6))){
      priors <- list(a = prior("gamma", list(shapes[1], rate)), b = prior("gamma", list(shapes[2], rate)))
      x <- 1 / rate
      ordinate_matches(combination(priors), x, stats::dgamma(x, .9, rate))
      region_matches(priors, x, stats::pgamma(x, .9, rate))
    }
  }
  # a gamma term first and a very narrow uniform term: a mean over [x - w, x]
  width <- 1e-8
  for(x in c(1, 5)){
    reference <- stats::integrate(function(a) stats::dgamma(a, 2, 1), x - width, x, rel.tol = 1e-12, abs.tol = 0)$value / width
    ordinate_matches(combination(list(a = prior("gamma", list(2, 1)), b = prior("uniform", list(0, width)))), x, reference)
    ordinate_matches(combination(list(a = prior("uniform", list(0, width)), b = prior("gamma", list(2, 1)))), x, reference,
                     reported = FALSE)
  }
  # regular ordinates next to the shared end of the support stay available
  for(shapes in list(c(.3, 2), c(2, .3))){
    density <- combination(list(a = prior("gamma", list(shapes[1], 1)), b = prior("gamma", list(shapes[2], 1))))
    for(x in c(1e-8, 1e-6, 5e-6)){
      ordinate_matches(density, x, stats::dgamma(x, 2.3, 1))
    }
  }
})

test_that("a linear combination with an expression-valued source has no prior law", {

  expression_normal <- prior("normal", list(0, expression(tau)))
  expression_point  <- prior("point", list(location = expression(2 * theta)))
  numeric_normal    <- prior("normal", list(0, 1))
  expect_unavailable <- function(condition, sources){
    expect_s3_class(condition, "BayesTools_formula_prior_density_unavailable")
    expect_s3_class(condition, "BayesTools_formula_measure_unavailable")
    expect_identical(condition$reason, "expression_prior_law_unavailable")
    expect_identical(condition$sources, sources)
    expect_match(condition$detail, "^The priors? of .* parameters given as expressions, which only JAGS evaluates$")
    expect_match(conditionMessage(condition), "so the prior density is unavailable.", fixed = TRUE)
  }
  combine <- function(prior_list, weights){
    tryCatch(.prior_linear_combination_density(prior_list, weights), error = identity)
  }
  route <- function(prior_list, weights) .prior_density_route_linear(prior_list, weights, NULL)

  # simple priors, a sum with a numeric source, and mixture components
  for(source in list(expression_normal, expression_point)){
    expect_unavailable(combine(list(x = source), c(x = 1)), "x")
    expect_unavailable(combine(list(a = numeric_normal, x = source), c(a = 1, x = 2)), "x")
  }
  expect_unavailable(combine(list(x = prior_mixture(list(numeric_normal, expression_point),
    is_null = c(FALSE, FALSE))), c(x = 1)), "x")
  expect_unavailable(combine(list(x = prior_spike_and_slab(expression_normal, prior("spike", list(0.5)))),
    c(x = 1)), "x")
  expect_unavailable(combine(list(a = expression_normal, b = expression_point), c(a = 1, b = 1)), c("a", "b"))

  # the 'multiply_by' owner of a source is a source of the combination
  scaled <- numeric_normal
  attr(scaled, "multiply_by") <- "s"
  expect_unavailable(combine(list(x = scaled, s = expression_point), c(x = 1)), "s")

  # factor priors: the nonzero level weights decide
  factor_prior <- prior_factor("mnormal", list(0, expression(tau)), contrast = "meandif")
  columns <- .prior_linear_prior_columns("f", factor_prior)
  expect_unavailable(combine(list(f = factor_prior), stats::setNames(c(1, rep(0, length(columns) - 1L)), columns)), "f")

  # a source with a zero weight is not read
  reference <- .prior_linear_combination_density(list(a = numeric_normal), c(a = 1))
  free <- combine(list(a = numeric_normal, x = expression_point), c(a = 1, x = 0))
  expect_s3_class(free, "prior_linear_density")
  expect_identical(free$density, reference$density)
  expect_identical(free$points, reference$points)
  expect_identical(.prior_linear_expression_sources(list(a = numeric_normal, x = expression_point), c(a = 1, x = 0)),
    character())
  expect_identical(.prior_linear_expression_sources(list(a = numeric_normal, x = expression_point), c(a = 1, x = 2)), "x")

  # numeric priors keep their law
  scaled_normal <- .prior_linear_combination_density(list(x = numeric_normal), c(x = 2))
  expect_lt(max(abs(scaled_normal$density$y - stats::dnorm(scaled_normal$density$x, 0, 2))), 1e-4)

  # the structural routes make the same difference
  for(source in list(expression_normal, expression_point)){
    unknown <- route(list(x = source), c(x = 1))
    expect_identical(unknown$type, "unknown")
    expect_identical(unknown$provenance$kind, "expression_prior_law_unavailable")
    expect_identical(unknown$provenance$sources, "x")
    expect_match(unknown$reason, "^The prior of 'x' has parameters given as expressions, which only JAGS evaluates$")
    expect_true(.bt_formula_route_law_unavailable(unknown))
    expect_identical(.bt_formula_route_unknown_reason(unknown, "expression_prior_law_unavailable"), unknown$reason)
    expect_null(.bt_formula_route_numerical_scale_reason(unknown))
  }
  expect_identical(route(list(a = numeric_normal, x = expression_point), c(a = 1, x = 0))$type, "scalar")
  expect_false(identical(route(list(x = numeric_normal), c(x = 1))$type, "unknown"))
  expect_identical(route(list(x = scaled, s = expression_point), c(x = 1))$provenance$sources, "s")
})

test_that("a rounding-residue weight does not set the grid spacing of a linear prior density", {

  # the weight of a centered predictor equal to its mean is a rounding residue: it asks for the
  # 2,097,153 knots of its own scale, while the density of the sum is that of the intercept alone
  residue <- as.numeric(scale(c(1.1, 2.2, 3.3, 4.4, 5.5)))[3L]
  expect_lt(abs(residue), 1e-15)
  for(priors in list(
    list(a = prior("normal", list(0, 5)), b = prior("normal", list(0, 1))),
    list(a = prior("normal", list(0, 1)), b = prior("normal", list(0, 1))))){
    reference <- .prior_linear_combination_density(priors, c(a = 1))
    expect_length(reference$density$x, .prior_linear_density_default_grid())
    density <- .prior_linear_combination_density(priors, c(a = 1, b = residue))
    expect_length(density$density$x, .prior_linear_density_default_grid())
    expect_equal(density$density$x, reference$density$x, tolerance = 1e-12)
    expect_equal(density$density$y, reference$density$y, tolerance = 1e-9)
    expect_equal(density$density$mass, reference$density$mass, tolerance = 1e-12)
    sd <- priors$a$parameters[["sd"]]
    expect_equal(prior_density_ordinate(density, 1)$log_density, stats::dnorm(1, 0, sd, log = TRUE), tolerance = 1e-9)
  }

  # a component whose spacing the grid can represent keeps setting it
  refined <- .prior_linear_combination_density(
    list(a = prior("normal", list(0, 5)), b = prior("normal", list(0, 1))), c(a = 1, b = 1e-2))
  expect_gt(length(refined$density$x), 10 * .prior_linear_density_default_grid())
})

test_that("the five rows of an intercept and a centered predictor with equal-scale priors mix like the exact-zero rows", {

  # rows of cbind(1, scale(c(1.1, 2.2, 3.3, 4.4, 5.5))), both priors Normal(0, 1): the residue weight
  # -2.55e-16 of the third row asked for the spacing that stopped the mix with BayesTools_prior_grid_limit
  x <- as.numeric(scale(c(1.1, 2.2, 3.3, 4.4, 5.5)))
  exact <- x
  exact[3L] <- 0
  context <- .prior_density_build_context(
    list(a = prior("normal", list(0, 1)), b = prior("normal", list(0, 1))), c("a", "b"))
  reference <- .prior_density_from_context_rows(context, cbind(a = 1, b = exact))
  mixed <- .prior_density_from_context_rows(context, cbind(a = 1, b = x))
  expect_lt(length(mixed$density$x), .prior_linear_density_max_grid())
  expect_length(mixed$density$x, length(reference$density$x))
  expect_equal(mixed$density$x, reference$density$x, tolerance = 1e-12)
  expect_equal(mixed$density$y, reference$density$y, tolerance = 1e-9)
  expect_equal(mixed$density$mass, reference$density$mass, tolerance = 1e-12)
})

test_that("only a simple component whose demanded spacing is below the coordinate resolution is a point at its mean", {

  locations <- function(priors, weights, source_transforms = NULL){
    groups <- .prior_linear_weight_groups(priors, weights)
    if(is.null(source_transforms)) source_transforms <- stats::setNames(rep(NA_character_, length(weights)), names(weights))
    # the range of the sum is that of the untransformed sources (a log source of a Normal prior has none)
    group_ranges <- do.call(rbind, lapply(groups, .prior_linear_group_range,
      tail_prob = .prior_linear_density_tail_prob(),
      source_transforms = stats::setNames(rep(NA_character_, length(weights)), names(weights))))
    .prior_linear_residue_locations(groups,
      vapply(groups, .prior_linear_group_robust_scale, numeric(1), source_transforms = source_transforms),
      source_transforms, c(sum(group_ranges[, 1L]), sum(group_ranges[, 2L])))
  }
  unequal <- list(a = prior("normal", list(0, 5)), b = prior("normal", list(0, 1)))
  equal   <- list(a = prior("normal", list(0, 1)), b = prior("normal", list(0, 1)))

  # the spacing a component demands is its scale / 64 knots per scale; the coordinates of the sum
  # of two Normal(0, 1) terms reach 3.7 (the 1e-4 tails), whose double resolution is 8.3e-16
  expect_identical(.prior_linear_density_points_per_scale(), 64)
  expect_identical(unname(locations(equal, c(a = 1, b = 2.55e-16))), c(NA_real_, 0))
  expect_identical(unname(locations(unequal, c(a = 1, b = 2.55e-16))), c(NA_real_, 0))
  expect_identical(unname(locations(equal, c(a = 1, b = 1e-14))), c(NA_real_, 0))
  # a representable demanded spacing keeps setting the grid
  expect_identical(unname(locations(equal, c(a = 1, b = 1e-12))), c(NA_real_, NA_real_))
  expect_identical(unname(locations(equal, c(a = 1, b = 1e-10))), c(NA_real_, NA_real_))
  expect_identical(unname(locations(unequal, c(a = 1, b = 1e-10))), c(NA_real_, NA_real_))
  expect_identical(unname(locations(unequal, c(a = 1, b = 1e-3))), c(NA_real_, NA_real_))
  expect_identical(unname(locations(unequal, c(a = 1))), NA_real_)
  # the resolution is that of the coordinates of the combination: a lone tiny component resolves itself
  expect_identical(unname(locations(unequal["b"], c(b = 2.55e-16))), NA_real_)
  # source transformations that carry no name of the weights (the additive builder passes the
  # transformations of the whole combination to its multiplier term) are none
  groups <- .prior_linear_weight_groups(unequal, c(a = 1, b = 2.55e-16))
  expect_identical(
    .prior_linear_residue_locations(groups, c(5 / 1.349, 2.55e-16 / 1.349), c(other = NA_character_), c(-18.6, 18.6)),
    c(NA_real_, 0))
  # a nonzero mean is carried by the point: weight times the prior mean
  shifted <- list(a = prior("normal", list(0, 5)), b = prior("normal", list(3, 1)))
  expect_equal(unname(locations(shifted, c(a = 1, b = 1e-17))), c(NA_real_, 3e-17), tolerance = 1e-12)
  # a component with a source transformation, a mixture or an undefined mean keeps its own spacing
  expect_identical(unname(suppressWarnings(locations(unequal, c(a = 1, b = 1e-17), c(a = NA_character_, b = "log")))),
    c(NA_real_, NA_real_))
  mixture <- list(a = prior("normal", list(0, 5)),
    b = prior_mixture(list(prior("normal", list(0, 1)), prior("normal", list(1, 1))), is_null = c(FALSE, FALSE)))
  expect_identical(unname(locations(mixture, c(a = 1, b = 1e-17))), c(NA_real_, NA_real_))
  undefined <- list(a = prior("normal", list(0, 5)), b = prior("t", list(0, 1, 1)))
  expect_identical(unname(locations(undefined, c(a = 1, b = 1e-17))), c(NA_real_, NA_real_))
})
