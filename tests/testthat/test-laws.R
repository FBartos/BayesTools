test_that("a scalar law records canonical parameters and physical support", {
  x <- prior("Normal", list(sd = 2, mean = -1), list(upper = 3), prior_weights = 4)
  expect_s3_class(x, "bt_law")
  expect_identical(x$distribution, "normal")
  expect_equal(x$parameters, list(mean = -1, sd = 2))
  expect_equal(c(x$lower, x$upper, x$weight), c(-Inf, 3, 4))
  expect_null(x$contrast)
  expect_identical(prior("gamma", list(shape = 2, scale = 4)), prior("gamma", list(2, .25)))
  expect_identical(prior("exp", list(scale = 2)), prior("exponential", list(.5)))
  expect_identical(prior("uniform", list(a = 0, b = 1)), prior("unif", list(lower = 0, upper = 1)))
  expect_equal(prior("beta", list(2, 1))$upper, 1)
  expect_identical(prior_factor("mnormal", list(0, 1))$contrast, "meandif")
  expect_identical(prior_factor("point", list(0), contrast = "dummy")$contrast, "treatment")
  # The contrast decides between univariate and multivariate distributions.
  for (contrast in c("meandif", "orthonormal")) for (case in list(list("normal", list(0, 1)), list("t", list(0, 1, 4)), list("cauchy", list(0, 1)), list("uniform", list(-1, 1)))) {
    expect_error(prior_factor(case[[1L]], case[[2L]], contrast = contrast), "multivariate", class = "BayesTools_invalid_law")
  }
  for (contrast in c("treatment", "independent")) for (case in list(list("mnormal", list(0, 1)), list("mpoint", list(0)), list("mt", list(0, 1, 4)))) {
    expect_error(prior_factor(case[[1L]], case[[2L]], contrast = contrast), class = "BayesTools_invalid_law")
  }
  for (contrast in c("meandif", "orthonormal", "treatment", "independent")) {
    expect_error(prior_factor("dirichlet", list(c(1, 1)), contrast = contrast), class = "BayesTools_invalid_law")
  }
  mt <- prior_factor("mt", list(0, 1, 4))
  expect_identical(mt$scale, prior("invchi", list(1, 4)))
  expect_identical(mt$factor_law, prior("t", list(0, 1, 4)))
  expect_error(prior_factor("mt", list(0, 1, 4), list(0, Inf)), "truncation", class = "BayesTools_invalid_law")
  expect_error(prior_factor("mt", list(.1, 1, 4)), "zero location", class = "BayesTools_invalid_law")
})

test_that("truncated probability laws normalize and invert on their own support", {
  cases <- list(
    prior("normal", list(1, 2), list(-1, 3)),
    prior("student-t", list(-.75, 2.5, 5), list(-1, 1)),
    prior("cauchy", list(2, .5), list(-2, 4)),
    prior("gamma", list(3, 2), list(upper = 3)),
    prior("inverse-gamma", list(3, 2), list(.25, 4)),
    prior("beta", list(2, 3), list(-1, .6)),
    prior("betaprime", list(2, 1.5, .5), list(.1, 4)),
    prior("uniform", list(-1, 3), list(0, 5)),
    prior("exponential", list(1.5), list(upper = 2)),
    prior("lognormal", list(.25, .75), list(.01, 3))
  )
  p <- c(0, .01, .25, .5, .99, 1)
  for (law in cases) {
    bounds <- c(law$lower, law$upper)
    area <- stats::integrate(function(x) exp(bt_log_density(law, x)), law$lower, law$upper,
                             rel.tol = 1e-10)$value
    expect_equal(area, 1, tolerance = 1e-8, info = law$distribution)
    expect_equal(bt_quantile(law, c(0, 1)), bounds)
    expect_equal(bt_cdf(law, bounds), c(0, 1))
    expect_equal(bt_log_density(law, bounds + c(-1, 1)), c(-Inf, -Inf))
    expect_equal(bt_cdf(law, bt_quantile(law, p)), p, tolerance = 1e-9, info = law$distribution)
  }
  expect_equal(bt_log_density(prior("beta", list(.5, .5)), c(0, 1)), c(Inf, Inf))
  expect_equal(bt_log_density(prior("gamma", list(1, 3)), 0), log(3))
  expect_equal(bt_log_density(prior("invgamma", list(1, 3)), 0), -Inf)
})

test_that("density parameterizations agree with reference expressions", {
  x <- c(.25, 1, 3)
  expect_equal(bt_log_density(prior("normal", list(2, .5)), x), stats::dnorm(x, 2, .5, log = TRUE))
  expect_equal(bt_log_density(prior("t", list(2, .5, 4)), x),
               stats::dt((x - 2) / .5, 4, log = TRUE) - log(.5))
  expect_equal(bt_log_density(prior("cauchy", list(2, .5)), x), stats::dcauchy(x, 2, .5, log = TRUE))
  expect_equal(bt_log_density(prior("gamma", list(2, 3)), x), log(9 * x) - 3 * x)
  expect_equal(bt_log_density(prior("invgamma", list(2, 3)), x), log(9) - 3 * log(x) - 3 / x)
  expect_equal(bt_cdf(prior("invgamma", list(2, 3)), x), (1 + 3 / x) * exp(-3 / x))
  expect_equal(bt_log_density(prior("lognormal", list(1, .5)), x),
               stats::dnorm(log(x), 1, .5, log = TRUE) - log(x))
})

test_that("JAGS receives precisions, rates and correctly oriented bounds", {
  expect_identical(bt_law_jags(prior("normal", list(-1, 2)), "a"), "a ~ dnorm(-1, 0.25)")
  expect_identical(bt_law_jags(prior("normal", list(0, .5), list(lower = 1)), "b[2]"),
                   "b[2] ~ dnorm(0, 4) T(1,)")
  expect_identical(bt_law_jags(prior("t", list(-1, 2, 4)), "a"), "a ~ dt(-1, 0.25, 4)")
  expect_identical(bt_law_jags(prior("cauchy", list(1, .5)), "a"), "a ~ dt(1, 4, 1)")
  expect_identical(bt_law_jags(prior("lognormal", list(.5, 2)), "a"), "a ~ dlnorm(0.5, 0.25)")
  expect_identical(bt_law_jags(prior("gamma", list(2, 3)), "x"), "x ~ dgamma(2, 3)")
  expect_identical(bt_law_jags(prior("exp", list(.5)), "x"), "x ~ dexp(0.5)")
  expect_identical(bt_law_jags(prior("beta", list(2, 1), list(upper = .5)), "x"),
                   "x ~ dbeta(2, 1) T(,0.5)")
  expect_identical(bt_law_jags(prior("uniform", list(0, 4), list(1, 5)), "u"), "u ~ dunif(1, 4)")
  expect_identical(bt_law_jags(prior("invgamma", list(2, 3), list(.5, 4)), "v[i]"),
                   "bt_recip_v[i] ~ dgamma(2, 3) T(0.25,2)\nv[i] <- 1 / bt_recip_v[i]")
})

test_that("point laws are atomic and deterministic", {
  x <- prior("spike", list(0))
  expect_identical(x$distribution, "point")
  expect_identical(bt_law_jags(x, "x"), "x <- 0")
  expect_equal(bt_log_density(x, c(-1, 0, 1)), c(-Inf, 0, -Inf))
  expect_equal(bt_cdf(x, c(-1, 0, 1)), c(0, 1, 1))
  expect_equal(bt_quantile(x, c(0, .1, 1)), rep(0, 3))
  expect_equal(bt_rng(x, 4L), rep(0, 4))
})

test_that("inverse sampling is reproducible and respects upper-tail truncation", {
  x <- prior("normal", list(0, 1), list(5, 5.5))
  set.seed(87)
  y <- bt_rng(x, 2000L)
  set.seed(87)
  expect_identical(bt_rng(x, 2000L), y)
  expect_true(all(y > 5 & y < 5.5))
  expected <- (stats::pnorm(5, lower.tail = FALSE) - stats::pnorm(5.25, lower.tail = FALSE)) /
    (stats::pnorm(5, lower.tail = FALSE) - stats::pnorm(5.5, lower.tail = FALSE))
  expect_equal(bt_cdf(x, 5.25), expected, tolerance = 1e-10)
  expect_lt(abs(mean(y <= 5.25) - expected), 5 * sqrt(expected * (1 - expected) / length(y)))
  expect_identical(bt_rng(x, 0), numeric())
})

test_that("quantiles next to a truncation bound do not round past it", {
  p <- c(10^-(1:20), stats::ppoints(100L), 1 - 10^-seq(1, 15.5, length.out = 2000L))
  laws <- list(prior("gamma", list(.5, 1), list(0, 1)), prior("normal", list(0, .5), list(-.3, .9)),
               prior("t", list(.2, .75, 2), list(0, .5)), prior("t", list(-2, 1, 3), list(0, .1)),
               prior("normal", list(-1.81, 1.63), list(0, Inf)), prior("normal", list(2e4, 1e4), list(-1e3, 0)))
  for (law in laws) {
    x <- bt_quantile(law, p)
    expect_true(all(x >= law$lower & x <= law$upper))
    middle <- p > 1e-3 & p < .999
    expect_equal(bt_cdf(law, x[middle]), p[middle], tolerance = 1e-10)
  }
  # A quantile that is really outside is still refused
  shifted <- function(p, mean, sd, lower.tail, log.p) stats::qnorm(p, mean, sd, lower.tail, log.p) - 1e-6
  registry <- .law_registry
  registry$normal$q <- shifted
  testthat::local_mocked_bindings(.law_registry = registry)
  expect_error(bt_quantile(laws[[5L]], 1e-10), "cannot be represented", class = "BayesTools_invalid_law")
})

test_that("invalid inputs and modified laws fail before evaluation", {
  expect_error(prior("other", list()), class = "BayesTools_law_error")
  expect_error(prior("normal", list(sd = 1, sd = 2)), class = "BayesTools_invalid_law")
  expect_error(prior("normal", list(0, 0)), class = "BayesTools_invalid_law")
  expect_error(prior("normal", list(0, 1), list(lower = 6)), class = "BayesTools_prior_truncation_mass")
  expect_error(prior("point", list(0), list(lower = 1)), class = "BayesTools_invalid_law")
  expect_error(prior("gamma", list(-1, 1)), class = "BayesTools_invalid_law")
  expect_error(prior("uniform", list(1, 0)), class = "BayesTools_invalid_law")
  expect_error(prior("beta", list(.5, .5), prior_weights = 0), class = "BayesTools_invalid_law")
  x <- prior("normal", list(0, 1))
  expect_error(bt_quantile(x, 1.1), class = "BayesTools_invalid_law")
  expect_error(bt_rng(x, -1), class = "BayesTools_invalid_law")
  expect_error(bt_law_jags(x, "x <- 1"), class = "BayesTools_invalid_law")
  x$parameters$sd <- -2
  expect_error(bt_log_density(x, 0), class = "BayesTools_invalid_law")
})

test_that("sparse Beta variables are sampled on the logit scale", {
  expect_equal(exp(bt_log_density(prior("betaprime", list(1, .5, 1/25)), 0)), 12.5)
  skip_if_not_installed("rjags")
  d <- data.frame(x = c(-1, 1))
  design <- bt_design(~ x, d)
  model <- bt_regression(design, "for (i in 1:N) { y[i] ~ dnorm(0, 1) }", list(y = c(0, 0)),
    c(stats::setNames(rep(list(prior("normal", list(0, 1))), 2), design$ids),
      list(one = prior("beta", list(.1, .3)), two = prior("beta", list(2, .05)))))
  expect_match(model$program, "dbtbetalogit", fixed = TRUE)
  fit <- bt_fit(model, chains = 2, sample = 20000, burnin = 500, adapt = 500, seed = 2, silent = TRUE)
  x <- as.matrix(fit$population)[, c("one", "two")]
  values <- cbind(x, x^2, x[, 1] < 1e-6)
  exact <- c(.25, 2 / 2.05, .1 * 1.1 / (.4 * 1.4), 2 * 3 / (2.05 * 3.05), stats::pbeta(1e-6, .1, .3))
  batch <- rowsum(unname(values), rep(1:40, each = 1000)) / 1000
  expect_lt(max(abs(colMeans(values) - exact) / (apply(batch, 2, stats::sd) / sqrt(40))), 4.5)
})

test_that("the tail of a law decides which of its moments are finite", {
  expect_identical(bt_tail_index(prior("normal", list(0, 1))), Inf)
  expect_identical(bt_tail_index(prior("lognormal", list(0, 2))), Inf)
  expect_equal(bt_tail_index(prior("t", list(0, 1, 3))), 3)
  expect_equal(bt_tail_index(prior("cauchy", list(0, 1), list(0, Inf))), 1)
  expect_identical(bt_tail_index(prior("cauchy", list(0, 1), list(0, 10))), Inf)
  # The log density falls by the index plus one per unit of log(x).
  for (law in list(prior("invgamma", list(.4, .3)), prior("betaprime", list(2, 1.5, 3)), prior("invchi", list(1, 2.5)), prior("invmoment", list(1, 1.7)))) {
    expect_equal(-diff(bt_log_density(law, c(1e6, 1e7))) / log(10) - 1, bt_tail_index(law), tolerance = 1e-4)
  }
})

test_that("the order of a law at zero is the power of its probability near zero", {
  at <- c(1e-2, 1e-3)
  laws <- list(prior("normal", list(0, 1), list(0, Inf)), prior("gamma", list(.4, 2)), prior("beta", list(1.7, 2)), prior("betaprime", list(.6, 2, 1)),
               prior("moment", list(mode = .4), list(0, Inf)), prior("moment", list(mode = .4)),
               prior("moment", list(mode = .4, location = .3), list(0, Inf)), prior("invmoment", list(mode = .4, df = 1, location = .6), list(0, Inf)))
  for (law in laws) {
    inside <- log(bt_cdf(law, at) - bt_cdf(law, if (law$lower < 0) -at else 0 * at))
    expect_equal(-diff(inside) / log(10), bt_zero_order(law), tolerance = .03)
  }
  expect_identical(bt_zero_order(prior("invmoment", list(mode = .4, df = 1), list(0, Inf))), Inf)
  expect_identical(bt_zero_order(prior("uniform", list(1, 2))), Inf)
})

test_that("a rescaled prior is the prior of a multiple", {
  laws <- list(prior("normal", list(.3, 2)), prior("t", list(0, 1, 4)), prior("cauchy", list(0, .7)), prior("laplace", list(0, 1)),
               prior("moment", list(mode = .4)), prior("invmoment", list(mode = .4, df = 1)), prior("gamma", list(2, 3)),
               prior("invgamma", list(1, .15)), prior("invchi", list(1, .5)), prior("betaprime", list(1, 1, 2)), prior("exponential", list(2)), prior("lognormal", list(.2, .5)),
               prior("uniform", list(-1, 2)))
  at <- c(-.8, .1, .9, 2.4)
  for (law in laws) {
    center <- if (law$distribution == "normal") .3 else 0
    new <- bt_rescale(law, 2.5)
    expect_equal(bt_law_probability(new, center + 2.5 * at)$below, bt_law_probability(law, center + at)$below)
  }
  # Bounds and points stay, and so do improper priors.
  half <- bt_rescale(prior("normal", list(0, 1), list(.5, Inf)), 2)
  expect_equal(bt_law_probability(half, 1)$above, stats::pnorm(-.5) / stats::pnorm(-.25))
  same <- list(prior("point", list(.2)), prior_jeffreys("location"), prior_jeffreys("scale"), prior_jeffreys("gamma_shape"))
  expect_identical(lapply(same, bt_rescale, 3), same)
  mixture <- bt_rescale(prior_mixture(list(prior("point", list(0)), prior("normal", list(0, 1), prior_weights = 3))), 2)
  expect_equal(bt_law_probability(mixture, 2)$above, .75 * stats::pnorm(-1))
  spike <- bt_rescale(prior_spike_and_slab(prior("cauchy", list(0, 1)), .3), 2)
  expect_identical(c(spike$law$parameters$scale, spike$probability), c(2, .3))
  expect_output(print(spike), "included with probability 0.3")
  expect_output(print(prior_spike_and_slab(prior_lkj(2), .3)), "LKJ(2), included", fixed = TRUE)
  expect_error(bt_rescale(prior_R2(), 2), "prior of a coefficient or an SD")
  expect_identical(bt_rescale(prior_g(), 2)$multiplier, 2)
  # the ranges, labels and displays of a factor prior are those of the prior with this scale
  for (contrast in c("orthonormal", "meandif")) {
    factor <- function(scale) prior_factor("mt", list(0, scale, 4), contrast = contrast)
    expect_equal(bt_rescale(factor(.5), 2), factor(1))
    expect_equal(bt_rescale(bt_rescale(factor(.5), 2), 3), factor(3))
  }
  expect_equal(bt_rescale(prior_ordered(prior("normal", list(0, 1))), 2)$total$parameters$sd, 2)
  expect_error(bt_rescale(prior("normal", list(0, 1)), 0), "positive number")
  expect_error(bt_rescale(prior("beta", list(1, 1)), 2), "cannot be rescaled")
})
