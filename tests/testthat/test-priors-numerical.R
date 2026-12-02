skip_if_not_test_profile("unit")

test_that("ordinary truncated densities preserve available natural tail range results", {

  normal <- prior("normal", list(0, 1))
  truncated <- prior("normal", list(0, 1), list(lower = 0, upper = Inf))
  expect_warning(expect_identical(pdf(normal, 40), 0), NA)
  expect_warning(expect_identical(pdf(truncated, 40), 0), NA)
  expect_equal(lpdf(truncated, 40), stats::dnorm(40, log = TRUE) + log(2),
               tolerance = 2e-13)
})

test_that("inverse-gamma coordinates retain scale and subnormal root precision", {

  scale <- 1e-310
  p <- prior("invgamma", list(shape = 3, scale = scale))
  expected <- -1 - log(2) - log(scale)
  expect_equal(lpdf(p, scale), expected, tolerance = 3e-13)
  ordinate <- prior_density_ordinate(p, scale)
  expect_true(ordinate$exact)
  expect_equal(ordinate$log_density, expected, tolerance = 3e-13)
  expect_equal(cdf(p, scale), stats::pgamma(1, 3, lower.tail = FALSE), tolerance = 2e-15)
  expect_equal(ccdf(p, scale), stats::pgamma(1, 3), tolerance = 2e-15)
  values <- quant(p, c(.1, .5, .9))
  expect_true(all(is.finite(values) & values > 0))
  expect_equal(values / scale, 1 / stats::qgamma(c(.1, .5, .9), 3, lower.tail = FALSE),
               tolerance = 3e-12)
  expect_warning(pdf(p, scale), class = "BayesTools_numerical_range_limit")
  # Exact shape-1 identity. qgamma's positive subnormal root rounds to 2*minsub;
  # using its rounded logarithm would move the final ordinary value by 22%.
  expect_equal(.qinvgamma_prior(-744, 1, scale, lower.tail = FALSE, log.p = TRUE),
               exp(log(scale) + 744), tolerance = 2e-13)
  expect_equal(.pinvgamma_prior(1, 1, scale, lower.tail = FALSE, log.p = TRUE),
               log(scale), tolerance = 2e-13)
  expect_equal(.pinvgamma_prior(1, 1, scale, lower.tail = FALSE) / scale, 1,
               tolerance = 2e-13)
})

test_that("tiny Gamma shapes use available log tails and declare the remaining limit", {

  a <- .Machine$double.xmin * .Machine$double.eps
  expect_identical(.pinvgamma_prior(2, a, 1), a)
  # Two direct 460/520-digit references at exact binary64 a and radial r=.5/1.
  expect_equal(.pinvgamma_prior(c(2, 1), a, 1, log.p = TRUE),
               c(-745.02029479342605, -745.95700388038331), tolerance = 3e-13)
  expect_equal(.dinvgamma_prior(.5, a, 1, log = TRUE),
               log(a) - 2 + log(2), tolerance = 3e-13)
  warning <- NULL
  values <- withCallingHandlers(.pinvgamma_prior(c(.5, NA_real_, NaN), a, 1, log.p = TRUE),
    BayesTools_numerical_unavailable = function(condition){
      warning <<- condition
      invokeRestart("muffleWarning")
    })
  expect_true(is.nan(values[1L]))
  expect_identical(values[2:3], c(NA_real_, NaN))
  expect_s3_class(warning, "BayesTools_numerical_condition")
  expect_identical(warning$indices, 1L)
  expect_null(warning$call)
  expect_identical(warning$family, "invgamma")
  expect_identical(warning$requested_scale, "log")
  # Analytic upper-tail bound establishes this correctly rounded natural zero.
  expect_warning(expect_identical(.pinvgamma_prior(.5, a, 1), 0), NA)
  # Domain-invalid low-level values remain distinct from valid unavailability.
  expect_warning(expect_true(is.nan(.pinvgamma_prior(1, -1, 1))), NA)
  expect_identical(.dinvgamma_prior(1, -1, 1, log = TRUE), -Inf)
})

test_that("truncated quantile refusals name the representability cause", {

  # The true quantile lies closer to the truncation bound than a double can
  # represent: the value is unavailable (quantile NaN with a warning; sampling
  # and initial values stop) and the messages say why.
  cause <- paste0(
    "For a truncated prior this can happen when its quantiles lie closer to ",
    "the truncation bound than double precision can represent"
  )
  tiny <- prior("gamma", list(.001, .001), truncation = list(0, 100))
  expect_warning(
    value <- quant(tiny, .3),
    cause, class = "BayesTools_numerical_unavailable", fixed = TRUE
  )
  expect_true(is.nan(value))

  # the truncated moment priors name the same cause
  far_tail <- prior("moment", list(location = 0, tau = 1, order = 2), truncation = list(1e8, Inf))
  expect_warning(
    value <- quant(far_tail, .3),
    cause, class = "BayesTools_numerical_unavailable", fixed = TRUE
  )
  expect_true(is.nan(value))

  # an available truncated quantile does not warn
  moderate <- prior("gamma", list(.01, 1), truncation = list(0, 10))
  expect_warning(available <- quant(moderate, .3), NA)
  expect_true(is.finite(available) && available > 0)

  refusal <- paste0(
    "The gamma prior sampling is numerically unavailable. This consumer ",
    "requires finite representable values. ", cause,
    "; for initial values, declare their range with the prior attribute 'init_range', ",
    "or use a less extreme prior."
  )
  set.seed(1)
  expect_error(rng(moderate, 1e4), refusal, class = "BayesTools_prior_rng_unavailable", fixed = TRUE)
  expect_error(JAGS_get_inits(list(theta = tiny), chains = 1, seed = 1),
               refusal, class = "BayesTools_prior_rng_unavailable", fixed = TRUE)

  # untruncated priors keep their messages
  expect_error(.prior_numerical_finite(Inf, "normal"),
    "The normal prior sampling is numerically unavailable. This consumer requires finite representable values.",
    class = "BayesTools_prior_rng_unavailable", fixed = TRUE)
  expect_error(.prior_numerical_finite(Inf, "normal", truncated = TRUE), cause,
               class = "BayesTools_prior_rng_unavailable", fixed = TRUE)
  # a non-finite initial value of an untruncated prior names the attribute too
  expect_error(.prior_numerical_finite(Inf, "invgamma", operation = "initialization"),
    paste0("The invgamma prior initialization is numerically unavailable. This consumer requires ",
           "finite representable values; for initial values, declare their range with the prior ",
           "attribute 'init_range', or use a less extreme prior."),
    class = "BayesTools_numerical_unavailable", fixed = TRUE)
})

test_that("nonlocal scale coordinates and high-order quantiles remain finite", {

  expect_warning(expect_identical(.qmoment_prior(.5, 0, .125, 1), 0), NA)
  expect_warning(expect_identical(.qinvmoment_prior(.5, 0, 1, 1000, 3), 0), NA)
  p <- prior("invmoment", list(tau = 1e308, order = 1, df = 1))
  expect_equal(cdf(p, 2e154), .739750061093476738, tolerance = 2e-14)
  expect_equal(ccdf(p, 2e154), .260249938906523262, tolerance = 2e-14)
  expected <- log(.5) - .25 - lgamma(.5) - log(2e154)
  expect_equal(lpdf(p, 2e154), expected, tolerance = 3e-13)
  high <- prior("invmoment", list(tau = 1, order = 1000, df = 3))
  q <- quant(high, c(.1, .5, .9))
  expect_true(all(is.finite(q)))
  expect_identical(q[2L], 0)
  expect_equal(q[1L], -q[3L], tolerance = 2e-13)
  expect_equal(cdf(high, q[c(1L, 3L)]), c(.1, .9), tolerance = 3e-12)
  moment <- prior("moment", list(tau = 1e308, order = 2))
  expect_true(is.finite(moment$parameters$mode))
  expect_true(is.finite(quant(moment, .9)))
  largest <- prior("moment", list(tau = .Machine$double.xmax))
  expect_true(is.finite(largest$parameters$mode))
  expect_equal(log(largest$parameters$mode),
               (log(2) + log(.Machine$double.xmax)) / 2, tolerance = 2e-15)
})

test_that("inverse-moment final magnitudes retain original probability and parameter precision", {

  orders <- c(100, 1000, .Machine$integer.max, 1e308)
  # Independent 460/520-digit exact-binary Gamma references under the certified
  # leading identity. The order-100 control retains its normal qgamma root.
  distances <- c(5.014348381131724187, 5.001442219288464544,
                 5.000000000671967197, 5)
  for(i in seq_along(orders)){
    for(lower_tail in c(TRUE, FALSE)){
      expected <- if(lower_tail) c(-distances[i], distances[i]) else c(distances[i], -distances[i])
      expect_equal(.qinvmoment_prior(c(.1, .9), 0, 1, orders[i], 1, lower.tail = lower_tail),
                   expected, tolerance = 3e-13)
      expect_equal(.qinvmoment_prior(log(c(.1, .9)), 0, 1, orders[i], 1,
                                    lower.tail = lower_tail, log.p = TRUE),
                   expected, tolerance = 3e-13)
    }
  }
  expect_equal(.qinvmoment_prior(.1, .25, 4, 1e308, 1), -9.75, tolerance = 3e-13)
  expect_equal(.qinvmoment_prior(.9, 2, 1e308, 1e308, 1), 5e154, tolerance = 3e-13)
  expect_equal(.qinvmoment_prior(.1, 0, 1e-310, 1e308, 1) / sqrt(1e-310), -5,
               tolerance = 3e-13)
  expect_identical(.qinvmoment_prior(c(0, .5, 1), .25, 1, 1e308, 1), c(-Inf, .25, Inf))
  expect_identical(.qinvmoment_prior(c(-Inf, -log(2), 0), .25, 1, 1e308, 1, log.p = TRUE),
                   c(-Inf, .25, Inf))
  expect_warning(overflow <- .qinvmoment_prior(.1, 0, 1, 1e308, .001),
                 class = "BayesTools_numerical_range_limit")
  expect_identical(overflow, -Inf)
  expect_error(.prior_numerical_finite(overflow, "invmoment"), class = "BayesTools_prior_rng_unavailable")
  expect_warning(unavailable <- .qinvmoment_prior(.1, 0, 1, 1e308,
    .Machine$double.xmin * .Machine$double.eps), class = "BayesTools_numerical_unavailable")
  expect_true(is.nan(unavailable))
  expect_warning(collapsed <- .qinvmoment_prior(.1, 1e308, 1, 1e308, 1),
                 class = "BayesTools_numerical_unavailable")
  expect_true(is.nan(collapsed))
  # Native acceptance of large finite integer orders does not change the public cap.
  expect_error(prior("invmoment", list(tau = 1, order = 1e308, df = 1)), "'order'", fixed = TRUE)
})

test_that("far-tail and central truncations retain normalization and conditional quantiles", {

  gamma <- prior("gamma", list(shape = 1, rate = 1), list(lower = 800, upper = Inf))
  expect_equal(lpdf(gamma, 801), -1, tolerance = 2e-13)
  expect_equal(pdf(gamma, 801), exp(-1), tolerance = 2e-13)
  expect_equal(cdf(gamma, 801), -expm1(-1), tolerance = 2e-13)
  expect_equal(ccdf(gamma, 801), exp(-1), tolerance = 2e-13)
  expect_equal(quant(gamma, c(0, .5, 1)), c(800, 800 + log(2), Inf), tolerance = 2e-13)
  moment <- prior("moment", list(mode = .5), list(lower = 14, upper = Inf))
  log_mass <- -log(2) + stats::pchisq(14^2 / .125, 3, lower.tail = FALSE, log.p = TRUE)
  reference <- 2 * log(14.001) + stats::dnorm(14.001, sd = sqrt(.125), log = TRUE) - log(.125)
  expect_equal(lpdf(moment, 14.001), reference - log_mass, tolerance = 4e-12)
  expect_equal(quant(moment, .5), sqrt(.125 * stats::qchisq(log_mass, 3, lower.tail = FALSE, log.p = TRUE)),
               tolerance = 2e-13)
  priors <- list(
    prior("moment", list(tau = .125), list(lower = -1e-8, upper = 1e-8)),
    prior("invmoment", list(tau = 1, df = 3), list(lower = -.01, upper = .01))
  )
  for(p in priors){
    q <- quant(p, c(0, .25, .5, .75, 1))
    expect_true(all(is.finite(q)))
    expect_identical(q[c(1L, 3L, 5L)], c(p$truncation$lower, 0, p$truncation$upper))
    expect_equal(q[2L], -q[4L], tolerance = 3e-12)
    expect_equal(cdf(p, q[c(2L, 4L)]), c(.25, .75), tolerance = 3e-11)
    expect_equal(cdf(p, c(NA_real_, NaN)), c(NA_real_, NaN))
  }
  shifted <- prior("moment", list(tau = .125, location = .25), list(lower = -.75, upper = 1.25))
  expect_identical(quant(shifted, .5), .25)
  near_symmetric <- prior("moment", list(tau = .125, location = 1e-300), list(lower = -1, upper = 1))
  expect_warning(unavailable <- quant(near_symmetric, .5), class = "BayesTools_numerical_unavailable")
  expect_true(is.nan(unavailable))
})

test_that("unresolved normalization refuses once before evaluator and bridge work", {

  p <- prior("invgamma", list(shape = .Machine$double.xmin * .Machine$double.eps, scale = 1),
             list(lower = .4, upper = .5))
  expect_error(.prior_simple_lpdf_evaluator(p), class = "BayesTools_numerical_unavailable")
  expect_error(lpdf(p, .45), class = "BayesTools_numerical_unavailable")
  expect_error(JAGS_marglik_priors(c(theta = .45), list(theta = p)),
               class = "BayesTools_numerical_unavailable")
  ordinate <- prior_density_ordinate(p, .45)
  expect_identical(ordinate$behavior, "regular")
  expect_false(ordinate$exact)
  expect_true(is.na(ordinate$log_density))
  expect_match(ordinate$reason, "truncation mass", fixed = TRUE)
  expect_error(.prior_nonlocal_log_interval_mass(prior("moment", list(mode = .5)), c(0, 1), 2),
               "equal lengths", fixed = TRUE)
})

test_that("ordinary Gamma subnormal truncation refuses unreliable backend normalization", {

  shape <- .Machine$double.xmin * .Machine$double.eps
  p <- prior("gamma", list(shape = shape, rate = 1), list(lower = 1, upper = 2))
  expect_identical(p$parameters$shape, shape)
  expect_error(.prior_simple_lpdf_evaluator(p), class = "BayesTools_numerical_unavailable")
  expect_error(pdf(p, c(1.5, 2)), class = "BayesTools_numerical_unavailable")
  expect_error(lpdf(p, c(1.5, 2)), class = "BayesTools_numerical_unavailable")
  expect_error(cdf(p, 1.5), class = "BayesTools_numerical_unavailable")
  expect_error(quant(p, .5), class = "BayesTools_numerical_unavailable")
  expect_error(rng(p, 4), class = "BayesTools_prior_rng_unavailable")
  expect_error(.generate_prior_sample_matrix(list(theta = p), 4), class = "BayesTools_prior_rng_unavailable")
  expect_error(JAGS_get_inits(list(theta = p), chains = 1, seed = 631),
               class = "BayesTools_numerical_unavailable")
  expect_error(JAGS_marglik_priors(c(theta = 1.5), list(theta = p)),
               class = "BayesTools_numerical_unavailable")
  ordinate <- prior_density_ordinate(p, 1.5)
  expect_identical(ordinate$behavior, "regular")
  expect_false(ordinate$exact)
  expect_true(is.na(ordinate$log_density))
  expect_identical(quant(p, c(0, 1)), c(1, 2))
  expect_identical(cdf(p, c(1, 2)), c(0, 1))
  whole <- prior("gamma", list(shape = shape, rate = 1))
  expect_identical(.prior_simple_log_C(whole), 0)
  expect_identical(.prior_C(whole), 1)
  # Independent 50/80-digit E1 limit references. At these adjacent normal
  # shapes the finite-shape correction is far below binary64 resolution.
  for(a in c(.Machine$double.xmin, 2 * .Machine$double.xmin)){
    supported <- prior("gamma", list(shape = a, rate = 1), list(lower = 1, upper = 2))
    expect_equal(pdf(supported, c(1.5, 2)), c(.8725390239209256, .3969162523528322),
                 tolerance = 2e-12)
    expect_equal(lpdf(supported, c(1.5, 2)), c(-.13634789934882265, -.9240299718006036),
                 tolerance = 2e-12)
    expect_equal(cdf(supported, 1.5), .7001522459316267, tolerance = 2e-12)
  }
})

test_that("nonlocal missing pairs and unrepresentable narrow quantiles are explicit", {

  p <- prior("moment", list(tau = .125))
  out <- .prior_nonlocal_log_interval_mass(p, c(NA_real_, NaN, 0), c(NaN, NA_real_, 0))
  expect_identical(out, c(NA_real_, NaN, -Inf))
  narrow <- prior("moment", list(tau = .125), list(lower = 1, upper = 1 + .Machine$double.eps))
  condition <- NULL
  value <- tryCatch(withCallingHandlers(quant(narrow, .5),
    BayesTools_numerical_unavailable = function(warning){
      condition <<- warning
      if(inherits(warning, "warning")) invokeRestart("muffleWarning")
    }), BayesTools_numerical_unavailable = function(error){
      condition <<- error
      NaN
    })
  expect_true(is.nan(value))
  expect_s3_class(condition, "BayesTools_numerical_unavailable")
  expect_identical(quant(narrow, c(0, 1)), c(1, 1 + .Machine$double.eps))
})

test_that("uniform budgets remain unchanged and finite-required consumers are strict", {

  set.seed(604)
  ig <- rng(prior("invgamma", list(shape = 3, scale = 1e-310)), 8)
  after_ig <- .Random.seed
  set.seed(604)
  stats::runif(8)
  expect_identical(.Random.seed, after_ig)
  expect_true(all(is.finite(ig) & ig > 0))
  p <- prior("invmoment", list(tau = 1, order = 1000, df = 3))
  set.seed(605)
  draws <- rng(p, 8)
  after <- .Random.seed
  set.seed(605)
  uniforms <- matrix(stats::runif(16), nrow = 2)
  expect_identical(.Random.seed, after)
  expect_identical(sign(draws), ifelse(uniforms[2L, ] < .5, -1, 1))
  # Check the declared signed Gamma law for both the ordinary-root and
  # certified leading-log-root branches.
  expect_equal(.pinvmoment_prior(abs(draws), 0, 1, 1000, 3, lower.tail = FALSE) * 2,
               uniforms[1L, ], tolerance = 4e-12)
  set.seed(608)
  extreme <- .rinvmoment_prior(8, 0, 1, 1e308, 1)
  extreme_after <- .Random.seed
  set.seed(608)
  extreme_uniforms <- matrix(stats::runif(16), nrow = 2)
  expect_identical(.Random.seed, extreme_after)
  # At this exact accepted native order, the certified correction is far below
  # binary64 resolution; the original size draw supplies the final magnitude.
  expect_equal(extreme, ifelse(extreme_uniforms[2L, ] < .5, -1, 1) / extreme_uniforms[1L, ],
               tolerance = 3e-13)
  truncated <- prior("moment", list(mode = .5), list(lower = 14, upper = Inf))
  set.seed(606)
  bounded <- rng(truncated, 8)
  bounded_after <- .Random.seed
  set.seed(606)
  u <- stats::runif(8)
  expect_identical(.Random.seed, bounded_after)
  expect_equal(bounded, quant(truncated, u), tolerance = 0)
  range_prior <- prior("invmoment", list(tau = 1, df = 1e-310))
  set.seed(607)
  expect_warning(raw <- rng(range_prior, 8), class = "BayesTools_numerical_range_limit")
  range_after <- .Random.seed
  set.seed(607)
  stats::runif(16)
  expect_identical(.Random.seed, range_after)
  expect_true(all(is.infinite(raw)))
  expect_error(.prior_numerical_finite(raw, "invmoment"), class = "BayesTools_prior_rng_unavailable")
  expect_warning(expect_error(
    .generate_prior_sample_matrix(list(theta = range_prior), 8, seed = 607),
    class = "BayesTools_prior_rng_unavailable"), class = "BayesTools_numerical_range_limit")
  expect_warning(expect_error(
    JAGS_get_inits(list(theta = range_prior), chains = 1, seed = 607),
    class = "BayesTools_numerical_unavailable"), class = "BayesTools_numerical_range_limit")
  expect_warning(expect_error(
    density(range_prior, x_range = c(-10, 10), n_points = 16, n_samples = 8, force_samples = TRUE),
    class = "BayesTools_prior_rng_unavailable"), class = "BayesTools_numerical_range_limit")
})

test_that("bounded R sampling retains exact inverse-CDF sign boundaries", {

  requested <- integer()
  priors <- list(
    prior("moment", list(mode = .5, location = .25), list(lower = -.75, upper = 1.25)),
    prior("invmoment", list(tau = 1, df = 3), list(lower = -.01, upper = .01)))
  testthat::with_mocked_bindings({
    for(p in priors){
      expect_warning(draws <- rng(p, 3), NA)
      expect_identical(draws, rep(p$parameters$location, 3))
    }
    near_symmetric <- prior("moment", list(tau = .125, location = 1e-300),
                            list(lower = -1, upper = 1))
    expect_error(rng(near_symmetric, 3), class = "BayesTools_prior_rng_unavailable")
  }, runif = function(n){
    requested <<- c(requested, n)
    rep(.5, n)
  }, .package = "stats")
  expect_identical(requested, c(3, 3, 3))
})

test_that("nonlocal moment integrals retain values without raw PDF tail warnings", {

  priors <- list(
    prior("moment", list(mode = .5), list(lower = -Inf, upper = 0)),
    prior("invmoment", list(mode = .5, df = 6), list(lower = -Inf, upper = 0)))
  # Closed forms of the half-line moment (order 1) and inverse-moment priors truncated
  # at their location 0 from above (the quantile-space integrals agree to about 1e-12;
  # the density quadrature that gave the earlier pinned values was accurate to 1e-11).
  moment_tau <- .5^2 / 2
  moment_mean <- sqrt(2 * moment_tau) * gamma(2) / gamma(1.5)
  inverse_tau <- .5^2 * 7 / 2
  inverse_mean <- sqrt(inverse_tau) * gamma(5 / 2) / gamma(3)
  expected <- list(
    c(-moment_mean, sqrt(moment_tau * 3 - moment_mean^2)),
    c(-inverse_mean, sqrt(inverse_tau * gamma(2) / gamma(3) - inverse_mean^2)))
  for(i in seq_along(priors)){
    expect_warning(values <- c(mean(priors[[i]]), sd(priors[[i]])), NA)
    expect_equal(values, expected[[i]], tolerance = 1e-11)
  }
  unresolved <- prior("invmoment", list(tau = 1, order = 1000,
    df = .Machine$double.xmin * .Machine$double.eps), list(lower = -1, upper = 1))
  expect_error(mean(unresolved), class = "BayesTools_numerical_unavailable")
  expect_error(sd(unresolved), class = "BayesTools_numerical_unavailable")
})

test_that("inverse moments retain finite logs and refuse unresolved offset arithmetic", {

  lognormal <- prior("lognormal", list(meanlog = 0, sdlog = 40))
  moment <- .prior_density_inverse_moment(lognormal, 1024)
  expect_identical(moment$value, Inf)
  expect_identical(moment$log_value, 800)
  expect_true(moment$available)
  spec <- list(additive_mean = 0, additive_sd = 0, product_mean = 0, product_sd = 1,
               multiplier = lognormal, bounds = c(0, Inf), sources = list())
  ordinate <- .prior_conditional_normal_offset_ordinate(spec, 0, 1024)
  expect_identical(ordinate$behavior, "regular")
  expect_true(ordinate$exact)
  expect_equal(ordinate$log_density, 799.0810614667953, tolerance = 2e-13)
  huge <- .prior_density_inverse_moment(prior("lognormal", list(0, 1.5e154)), 1024)
  expect_true(is.finite(huge$log_value))
  expect_identical(huge$log_value, (1.5e154 * .5) * 1.5e154)
  expect_false(huge$available)
  spec$multiplier <- prior("lognormal", list(0, 1.5e154))
  unavailable <- .prior_conditional_normal_offset_ordinate(spec, 0, 1024)
  expect_identical(unavailable$behavior, "regular")
  expect_false(unavailable$exact)
  expect_true(is.na(unavailable$log_density))
  mapped <- .prior_scale_product_inverse_moment(list(multiplier = prior("beta", list(2^60, 2^60)),
                                                   map = list(scale = 1)), 1024)
  expect_false(mapped$available)
  expect_true(is.na(mapped$log_value))
  expect_match(mapped$reason, "shape shift", fixed = TRUE)
  moderate <- .prior_scale_product_inverse_moment(list(multiplier = prior("beta", list(2, 3)),
                                                     map = list(scale = 2)), 1024)
  expect_true(moderate$available)
  expect_equal(moderate$log_value, lbeta(1.5, 3) - lbeta(2, 3) - log(2) / 2, tolerance = 2e-15)
})

test_that("public inference refuses unavailable inverse-moment ordinates", {

  slope <- prior("normal", list(0, 1))
  attr(slope, "multiply_by") <- "s"
  context <- .prior_density_context(
    list(b = slope, s = prior("lognormal", list(0, 1.5e154))), "b", n_grid = 1024)
  density <- .prior_density_from_context_rows(
    context, matrix(c(1, 2), ncol = 1, dimnames = list(NULL, "b")))
  ordinate <- prior_density_ordinate(density, 0)
  expect_identical(ordinate$behavior, "regular")
  expect_false(ordinate$exact)
  expect_true(is.na(ordinate$log_density))
  status <- prior_ordinate_status(density, 0)
  expect_false(status$eligible)
  expect_identical(status$condition, "BayesTools_inexact_ordinate")
  posterior <- structure(seq(-1, 1, length.out = 200),
    class = c("marginal_posterior.simple", "marginal_posterior", "numeric"))
  posterior <- .bt_meta_set(posterior, "prior_density", density)
  posterior <- .bt_meta_set(posterior, "atoms", posterior_atom_attribute())
  expect_error(hypothesis_BF(posterior = posterior, hypothesis = "theta = 0", parameter = "theta"),
               class = "BayesTools_inexact_ordinate")
})
test_that("nonlocal JAGS starts require usable normalized log density without redrawing", {

  requested <- integer()
  priors <- list(prior("moment", list(mode = .5, location = .25), list(lower = -.75, upper = 1.25)),
    prior("invmoment", list(tau = 1, df = 3), list(lower = -.01, upper = .01)))
  testthat::with_mocked_bindings({
    for(p in priors){
      expect_identical(rng(p, 1L), p$parameters$location)
      expect_identical(quant(p, .5), p$parameters$location)
      condition <- tryCatch(.JAGS_init.simple(p, "theta"), error = identity)
      expect_s3_class(condition, "BayesTools_numerical_unavailable")
      expect_identical(condition$operation, "initialization")
      expect_identical(condition$indices, 1L)
      expect_identical(condition$values, p$parameters$location)
    }
  }, runif = function(n){requested <<- c(requested, n); rep(.5, n)}, .package = "stats")
  expect_identical(requested, c(1L, 1, 1L, 1))
  for(p in priors){
    set.seed(616)
    expected <- rng(p, 1L)
    seed <- .Random.seed
    set.seed(616)
    observed <- .JAGS_init.simple(p, "theta")$theta
    expect_identical(observed, expected)
    expect_identical(.Random.seed, seed)
    expect_true(is.finite(lpdf(p, observed)))
  }
})
test_that("nonlocal finite starts retain range and unresolved normalized-density refusals", {

  priors <- list(prior("moment", list(tau = 1)),
    prior("invmoment", list(tau = 1, order = 1000, df = .Machine$double.xmin * .Machine$double.eps), list(lower = -1, upper = 1)))
  values <- c(1e200, .5)
  for(i in seq_along(priors)){
    testthat::with_mocked_bindings({
      condition <- tryCatch(.JAGS_init.simple(priors[[i]], "theta"), error = identity)
      available <- .Call("BayesTools_native_range_environment", PACKAGE = "BayesTools")$available
      expect_s3_class(condition, if(i == 1L && available) "BayesTools_numerical_range_limit" else "BayesTools_numerical_unavailable")
      expect_identical(condition$operation, "initialization")
      expect_identical(condition$values, values[i])
      expect_identical(condition$indices, 1L)
      if(i == 1L && available){
        expect_identical(condition$log_density, -Inf)
        expect_s3_class(condition$parent, "BayesTools_numerical_range_limit")
      }
    }, rng = function(...) values[i])
  }
})

test_that("log-omega weight moments of a huge normal SD are range limits, not base errors", {

  # sd^2 leaves the double range above about 1.34e154: the moment of the
  # weight exp(X) is far beyond the largest double (it stopped with "missing
  # value where TRUE/FALSE needed" and NaN warnings)
  for(sd in c(1.5e154, 1e200)){
    weights <- prior_weightfunction("one-sided", c(.05), wf_independent(prior("normal", list(0, sd)), scale = "log_omega"))
    for(moment in list(function() mean(weights), function() var(weights))){
      warned <- FALSE
      condition <- withCallingHandlers(
        tryCatch(moment(), error = identity),
        warning = function(w){ warned <<- TRUE; invokeRestart("muffleWarning") })
      expect_s3_class(condition, "BayesTools_numerical_range_limit")
      expect_match(conditionMessage(condition), "The moment of the weight exceeds the largest representable double",
                   fixed = TRUE)
      expect_false(warned)
    }
  }
  # a representable normal SD keeps its closed form
  moderate <- prior_weightfunction("one-sided", c(.05), wf_independent(prior("normal", list(.25, .5)), scale = "log_omega"))
  expect_equal(mean(moderate)[2L], exp(.25 + .5^2 / 2), tolerance = 1e-12)
})

test_that("closed-form variances and degenerate spike-and-slab moments are stable", {

  # the ratios to the expected values are compared: an absolute tolerance
  # larger than the variance would pass a variance of 0

  # small sdlog: expm1() instead of exp() - 1 (the variance was 0)
  expect_equal(var(prior("lognormal", list(0, 1e-9))) / 1e-18, 1, tolerance = 1e-9)
  expect_equal(var(prior("lognormal", list(0, 1))), (exp(1) - 1) * exp(1), tolerance = 1e-14)
  # rate^2 and (a + b)^2 leave the double range, the ratios do not
  expect_equal(var(prior("gamma", list(shape = 1e100, rate = 1e160))) / 1e-220, 1, tolerance = 1e-12)
  expect_equal(var(prior("gamma", list(shape = 3, rate = 2))), 3 / 4, tolerance = 1e-14)
  expect_equal(var(prior("beta", list(1e160, 1e160))) / 1.25e-161, 1, tolerance = 1e-12)
  # the complement of the mean is beta / (alpha + beta), not 1 - mean (0 when the
  # mean rounds to 1): Beta(1e16, 1) has the variance of Beta(1, 1e16)
  expect_equal(var(prior("beta", list(1e16, 1))) / 1e-32, 1, tolerance = 1e-12)
  expect_equal(var(prior("beta", list(1, 1e16))) / 1e-32, 1, tolerance = 1e-12)
  expect_equal(var(prior("beta", list(1e16, 1))) / var(prior("beta", list(1, 1e16))), 1, tolerance = 1e-12)
  expect_equal(var(prior("beta", list(2, 3))), 2 * 3 / (25 * 6), tolerance = 1e-14)
  expect_equal(var(prior("invgamma", list(shape = 1e10, scale = 1e160))), 1e290, tolerance = 1e-9)
  expect_equal(var(prior("invgamma", list(shape = 4, scale = 3))), 9 / (9 * 2), tolerance = 1e-14)

  # a spike-and-slab prior with inclusion 0 or 1: the spike or the slab alone
  never <- prior_spike_and_slab(prior("cauchy", list(0, 1)), prior_inclusion = prior("spike", list(0)))
  expect_identical(mean(never), 0)
  expect_identical(var(never), 0)
  always <- prior_spike_and_slab(prior("normal", list(1e8, 1)), prior_inclusion = prior("spike", list(1)))
  expect_equal(mean(always), 1e8)
  expect_equal(var(always), 1, tolerance = 1e-12)
  partial <- prior_spike_and_slab(prior("normal", list(2, 3)), prior_inclusion = prior("spike", list(.5)))
  expect_equal(var(partial), .5 * (9 + 4) - 1, tolerance = 1e-14)
})

test_that("truncated non-normal moments integrate in quantile space", {

  relative <- function(value, reference, tolerance = 1e-6){
    expect_gt(value, 0)
    expect_lt(abs(value / reference - 1), tolerance)
  }
  # half-line moment and inverse-moment closed forms (truncation at the location 0), r = order
  moment_reference <- function(mode, r = 1){
    tau <- mode^2 / (2 * r)
    m1 <- sqrt(2 * tau) * gamma(r + 1) / gamma(r + .5)
    c(m1, tau * (2 * r + 1) - m1^2)
  }
  inverse_reference <- function(mode, df, r = 1){
    tau <- mode^2 * ((df + 1) / (2 * r))^(1 / r)
    m1 <- sqrt(tau) * gamma((df - 1) / (2 * r)) / gamma(df / (2 * r))
    c(m1, tau * gamma((df - 2) / (2 * r)) / gamma(df / (2 * r)) - m1^2)
  }
  cases <- list(
    list(prior("lognormal", list(10, .5), truncation = list(lower = 1)),
         c(exp(10 + .125), (exp(.25) - 1) * exp(20 + .25))),
    list(prior("moment", list(mode = 1e-4), truncation = list(lower = 0)), moment_reference(1e-4)),
    list(prior("moment", list(mode = 3e-3), truncation = list(lower = 0)), moment_reference(3e-3)),
    list(prior("invmoment", list(mode = 1e5, df = 3), truncation = list(lower = 0)), inverse_reference(1e5, 3)))
  for(case in cases){
    relative(mean(case[[1L]]), case[[2L]][1L])
    relative(var(case[[1L]]), case[[2L]][2L])
    relative(sd(case[[1L]]), sqrt(case[[2L]][2L]))
  }
  # a location far from the interval's scale: the variance of Cauchy(1e8, 1) on [1e8 - 2, 1e8 + 2] is
  # shift invariant, 2 / atan(2) - 1 (it was -4.9e6)
  shifted <- prior("cauchy", list(1e8, 1), truncation = list(lower = 1e8 - 2, upper = 1e8 + 2))
  expect_equal(mean(shifted), 1e8, tolerance = 1e-12)
  relative(var(shifted), 2 / atan(2) - 1)
  expect_equal(sd(shifted), sqrt(2 / atan(2) - 1), tolerance = 1e-6)

  # ordinary truncated priors agree with the integrals of their density to 1e-8 relative
  ordinary <- list(
    prior("gamma", list(2, 1), truncation = list(lower = .5, upper = 6)),
    prior("lognormal", list(0, .5), truncation = list(lower = .3, upper = 4)),
    prior("beta", list(2, 3), truncation = list(lower = .1, upper = .8)),
    prior("t", list(0, 1, 5), truncation = list(lower = -1, upper = 3)),
    prior("exp", list(2), truncation = list(upper = 1)),
    prior("uniform", list(0, 4), truncation = list(lower = 1, upper = 3)),
    prior("invgamma", list(4, 3), truncation = list(lower = .4, upper = 3)))
  for(p in ordinary){
    lower <- p$truncation[["lower"]]
    upper <- p$truncation[["upper"]]
    if(is.infinite(lower)) lower <- 0
    m <- stats::integrate(function(x) x * pdf(p, x), lower, upper, rel.tol = 1e-12)$value
    v <- stats::integrate(function(x) (x - m)^2 * pdf(p, x), lower, upper, rel.tol = 1e-12)$value
    relative(mean(p), m, 1e-8)
    relative(var(p), v, 1e-8)
  }

  # an integral that does not meet its error bound, or a quantile function that is unavailable, is refused
  p <- prior("lognormal", list(0, .5), truncation = list(lower = .3, upper = 4))
  testthat::local_mocked_bindings(integrate = function(f, lower, upper, ...){
    list(value = 1, abs.error = 1, message = "maximum number of subdivisions reached")
  }, .package = "stats")
  for(moment in list(function() mean(p), function() var(p), function() sd(p))){
    expect_error(moment(), "numerically unavailable", class = "BayesTools_numerical_unavailable")
  }
})

test_that("truncated moments refuse an unavailable quantile function", {

  p <- prior("gamma", list(2, 1), truncation = list(lower = .5, upper = 6))
  testthat::local_mocked_bindings(quant = function(x, p, ...){
    rep(NaN, length(p))
  })
  for(moment in list(function() mean(p), function() var(p))){
    expect_error(moment(), "The quantile function is unavailable at supported precision",
      class = "BayesTools_numerical_unavailable")
  }
})

test_that("joint prior methods keep plain-formula values or refuse at double-precision range edges", {

  # mnormal: the covariance diag(sd^2) must be representable; it was 0 or Inf
  # (log densities Inf and -Inf) for sd below 1e-154 or above 1e154
  for(sd in c(1e-200, 1e-162, 1e200)){
    expect_error(lpdf(prior("mnormal", list(mean = 0, sd = sd, K = 2)), c(0, 0)),
                 "The covariance sd^2 of the coordinates is not representable in double precision",
                 fixed = TRUE, class = "BayesTools_numerical_range_limit")
  }
  expect_equal(lpdf(prior("mnormal", list(mean = 0, sd = 1e-100, K = 2)), c(0, 0)),
               200 * log(10) - log(2 * pi), tolerance = 1e-12)
  expect_equal(lpdf(prior("mnormal", list(mean = 1, sd = 2, K = 3)), c(3, 1, -1)),
               sum(stats::dnorm(c(3, 1, -1), 1, 2, log = TRUE)), tolerance = 1e-14)

  # a truncated normal whose interval mass is a rounding ulp of 0.5 is
  # unresolved: no cdf, ccdf, quantile or log density from rounding noise
  narrow <- prior("normal", list(0, 1), list(0, 1e-16))
  for(refused in list(function() cdf(narrow, 5e-17), function() ccdf(narrow, 5e-17),
                      function() quant(narrow, .5), function() lpdf(narrow, 5e-17))){
    expect_error(refused(), "The positive truncation mass could not be resolved at supported precision",
                 fixed = TRUE, class = "BayesTools_numerical_unavailable")
  }
  resolved <- prior("normal", list(0, 1), list(0, 1e-10))
  expect_equal(cdf(resolved, 5e-11) + ccdf(resolved, 5e-11), 1, tolerance = 1e-14)
  expect_equal(cdf(resolved, 5e-11), .5, tolerance = 1e-5)
  expect_equal(quant(resolved, .5), 5e-11, tolerance = 1e-5)
  # far tails are resolved by their own log probabilities
  tail <- prior("normal", list(0, 1), list(30, 30 + 1e-3))
  expect_equal(cdf(tail, 30 + 5e-4) + ccdf(tail, 30 + 5e-4), 1, tolerance = 1e-14)
  expect_true(is.finite(lpdf(tail, 30 + 5e-4)))

  # Dirichlet marginals use the sum of the other concentrations: the
  # complementary concentration of a component of Dirichlet(1e16, 1) is 1,
  # while sum(alpha) - alpha[1] is 0
  dirichlet <- prior("dirichlet", list(alpha = c(1e16, 1)))
  x <- 1 - 1e-15
  expect_equal(mlpdf(dirichlet, x),
               matrix(c(stats::dbeta(x, 1e16, 1, log = TRUE), stats::dbeta(x, 1, 1e16, log = TRUE)), nrow = 1L),
               tolerance = 1e-12)
  expect_equal(mcdf(dirichlet, x),
               matrix(c(stats::pbeta(x, 1e16, 1), stats::pbeta(x, 1, 1e16)), nrow = 1L), tolerance = 1e-12)

  # the multivariate-t marginal tails are stats::pt, as for the scalar prior
  vector_t <- prior("mt", list(location = 0, scale = 1, df = 3, K = 2))
  scalar_t <- prior("t", list(location = 0, scale = 1, df = 3))
  expect_equal(unname(mccdf(vector_t, 1e6)[1L, ]), rep(ccdf(scalar_t, 1e6), 2L), tolerance = 1e-14)
  expect_gt(mccdf(vector_t, 1e6)[1L, 1L], 0)
  expect_equal(unname(mcdf(vector_t, -1e6)[1L, ]), rep(cdf(scalar_t, -1e6), 2L), tolerance = 1e-14)
  expect_equal(unname(mcdf(vector_t, .3)[1L, ]), rep(stats::pt(.3, 3), 2L), tolerance = 1e-14)
})

test_that("JAGS precision syntax of a huge scale stays positive and unrepresentable ones are refused", {

  # the square of the scale overflows at 1e155, the square of its inverse does not
  syntax <- JAGS_add_priors("model{}", list(mu = prior("normal", list(0, 1e155))))
  precision <- as.numeric(strsplit(strsplit(syntax, "dnorm(0,", fixed = TRUE)[[1L]][2L], ")", fixed = TRUE)[[1L]][1L])
  expect_gt(precision, 0)
  expect_equal(precision, (1 / 1e155)^2, tolerance = 1e-10)

  for(prior_object in list(
    prior("normal", list(0, 1e170)),
    prior("normal", list(0, 1e-200)),
    prior("lognormal", list(0, 1e170)),
    prior("t", list(0, 1e170, 3)),
    prior("mnormal", list(0, 1e170, 2))
  )){
    error <- tryCatch(
      JAGS_add_priors("model{}", list(mu = prior_object)),
      error = function(e) e
    )
    expect_s3_class(error, "BayesTools_numerical_unavailable")
    expect_match(conditionMessage(error), "JAGS syntax is numerically unavailable", fixed = TRUE)
    expect_match(conditionMessage(error), "is not representable in double precision", fixed = TRUE)
    expect_match(conditionMessage(error), "use a scale between 7.5e-155 and 6.3e161", fixed = TRUE)
  }

  # the message states the accepted range: the scales inside it are accepted
  # (with a subnormal precision above 6.7e153), the nearest scales outside it
  # are refused (the former message named 1e-150 to 1e150, although 1e-154 and
  # 1e160 are accepted too)
  for(scale in c(7.5e-155, 1e-154, 1e154, 1e160, 6.3e161)){
    syntax <- JAGS_add_priors("model{}", list(mu = prior("normal", list(0, scale))))
    precision <- as.numeric(strsplit(strsplit(syntax, "dnorm(0,", fixed = TRUE)[[1L]][2L], ")", fixed = TRUE)[[1L]][1L])
    expect_gt(precision, 0)
    expect_true(is.finite(precision))
  }
  for(scale in c(7.4e-155, 1e-155, 6.4e161)){
    error <- tryCatch(JAGS_add_priors("model{}", list(mu = prior("normal", list(0, scale)))), error = function(e) e)
    expect_s3_class(error, "BayesTools_numerical_unavailable")
    expect_match(conditionMessage(error), "use a scale between 7.5e-155 and 6.3e161", fixed = TRUE)
  }
})

test_that("a multivariate-t initial scale mixture that underflows to zero is refused", {

  error <- tryCatch(
    JAGS_get_inits(
      list(p = prior("mt", list(location = 0, scale = 1, df = 0.001, K = 2))),
      chains = 2, seed = 1
    ),
    error = function(e) e
  )
  expect_s3_class(error, "BayesTools_numerical_unavailable")
  expect_match(conditionMessage(error), "mt prior initialization is numerically unavailable", fixed = TRUE)
  expect_match(conditionMessage(error), "use a larger 'df'", fixed = TRUE)

  inits <- JAGS_get_inits(
    list(p = prior("mt", list(location = 0, scale = 1, df = 3, K = 2))),
    chains = 2, seed = 1
  )
  expect_true(all(vapply(inits, function(init) init[["prior_par_s_p"]] > 0, logical(1))))
})

