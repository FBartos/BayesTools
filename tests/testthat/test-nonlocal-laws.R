test_that("nonlocal modes specify distance from the zero of the density", {
  x <- prior("moment", list(-.5))
  expect_identical(x, prior("pmom", list(tau = .125)))
  expect_identical(x$parameters, list(location = 0, tau = .125, order = 1))
  inverse <- prior("invmoment", list(-.5, 3))
  expect_identical(inverse, prior("pimom", list(tau = .5, nu = 3)))
  for (law in list(x, inverse)) {
    expect_equal(bt_log_density(law, 0), -Inf)
    expect_equal(bt_cdf(law, 0), .5)
    expect_equal(bt_quantile(law, .5), 0)
    mode <- optimize(function(v) bt_log_density(law, v), c(.1, .9), maximum = TRUE, tol = 1e-8)
    expect_equal(mode$maximum, .5, tolerance = 1e-5)
  }
  for (width in c(.4, .5, .75, 1)) {
    law <- prior("invmoment", list(.5, 3), list(-width, width))
    expect_equal(bt_quantile(law, .5), 0)
    expect_identical(bt_quantile(law, bt_cdf(law, 0)), 0)
  }
  for (p in list(list(), list(0), list(.5, 1), list(mode = .5, tau = .2),
                 list(tau = .2, order = 1.5), list(mode = NA_real_))) {
    expect_error(prior("moment", p), class = "BayesTools_invalid_law")
  }
  expect_error(prior("invmoment", list(.5)), class = "BayesTools_invalid_law")
  expect_error(prior("invmoment", list(tau = 2, df = 1, nu = 1)), class = "BayesTools_invalid_law")
  expect_error(prior("invmoment", list(.5, 0)), class = "BayesTools_invalid_law")
})

test_that("nonlocal densities include their full constants at general order", {
  d <- c(-2, -.8, -.2, .3, 1)
  tau <- .25
  x <- .1 + d
  for (r in 1:3) {
    p <- list(location = .1, tau = tau, order = r)
    mom <- prior("moment", p)
    expected <- dnorm(d, 0, sqrt(tau)) * (d^2 / tau)^r / prod(2*seq_len(r)-1)
    expect_equal(exp(bt_log_density(mom, x)), expected, tolerance = 1e-10)
    df <- 2.5
    inv <- prior("inverse-moment", c(p, list(df = df)))
    expected <- r * tau^(df/2) * abs(d)^(-df-1) * exp(-(tau/d^2)^r) / gamma(df/(2*r))
    expect_equal(exp(bt_log_density(inv, x)), expected, tolerance = 1e-10)
  }
})

test_that("nonlocal probabilities, inverse CDF and JAGS use the retained mass on each side", {
  set.seed(102L)
  for (kind in c("moment", "invmoment")) {
    p <- list(location = .125, mode = .45, order = 2)
    if (kind == "invmoment") p$df <- 4
    for (limits in list(c(-Inf, Inf), c(-.5, .75), c(-.5, 1.25), c(-.8, .125), c(.3, 1))) {
      law <- prior(kind, p, as.list(limits))
      prob <- c(.01, .2, .5, .8, .99)
      q <- bt_quantile(law, prob)
      expect_equal(bt_cdf(law, q), prob, tolerance = 1e-7)
      density <- function(x) exp(bt_log_density(law, x))
      area <- integrate(density, limits[1], limits[2], rel.tol = 1e-9)
      expect_equal(area$value, 1, tolerance = 1e-6)
      expect_equal(integrate(density, limits[1], q[2])$value, prob[2], tolerance = 1e-5)
      model <- bt_model("model { }", list(), list(theta = law))
      fit <- bt_fit(model, chains = 2L, sample = 1500L, burnin = 100L, adapt = 100L, seed = 41L)
      draws <- as.matrix(fit$population)[, "theta"]
      expect_true(all(draws >= law$lower & draws <= law$upper))
      expect_lt(max(abs(ecdf(draws)(q) - prob)), .05)
      expect_lt(max(abs(ecdf(bt_rng(law, 3000L))(q) - prob)), .05)
    }
  }
})

test_that("the BCG moment law enters the bridge on its physical scale", {
  y <- c(-.61, -.52, -.44, -.25)
  law <- prior("moment", list(-.5))
  model <- bt_model("model { for (i in 1:4) { y[i] ~ dnorm(mu, 16) } }",
                    list(y = y), list(mu = law))
  fit <- bt_fit(model, chains = 2L, sample = 1000L, burnin = 200L, adapt = 500L, seed = 13L)
  ll <- function(theta) sum(dnorm(y, theta[["mu"]], .25, log = TRUE))
  estimate <- bt_bridge(fit, ll, seed = 71L)$logml
  # The first-order moment prior multiplies the conjugate normal prior by mu^2 / tau.
  reference <- integrate(function(x) vapply(x, function(mu) {
    prod(dnorm(y, mu, .25)) * dnorm(mu, sd = sqrt(.125)) * mu^2 / .125
  }, 0), -Inf, Inf)
  expect_lt(abs(estimate - log(reference$value)), .08)
})
