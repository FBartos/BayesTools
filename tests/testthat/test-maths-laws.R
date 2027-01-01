test_that("conditional scalar ordinates and quantiles agree with physical integrals", {
  # Integrate unnormalized kernels on the reported scale, without Gamma or
  # Beta CDFs. The same integrals give the two conditional sign probabilities.
  check <- function(law, kernel, at) {
    area <- function(to) stats::integrate(kernel, law$lower, to,
                                         rel.tol = 1e-11, abs.tol = 1e-13)$value
    mass <- area(law$upper)
    prob <- area(at) / mass
    expect_equal(exp(bt_log_density(law, at)), kernel(at) / mass, tolerance = 1e-8)
    expect_equal(bt_cdf(law, at), prob, tolerance = 1e-8)
    expect_equal(bt_quantile(law, prob), at, tolerance = 1e-8)
  }
  interval <- list(-1.1, 2.4)
  check(prior("moment", list(location = .2, tau = .5, order = 2), interval),
        function(x) (x - .2)^4 * exp(-(x - .2)^2), .9)
  check(prior("invmoment", list(location = .2, tau = .5, order = 2, df = 3), interval),
        function(x) {
          d <- abs(x - .2)
          ifelse(d == 0, 0, d^(-4) * exp(-.25 / d^4))
        }, -.4)
  check(prior("invchi", list(1.2, 5), list(.3, 3)),
        function(x) x^(-6) * exp(-3.6 / x^2), 1.1)
  check(prior("betaprime", list(2, 3, 2), list(.2, 6)),
        function(x) x / (2 + x)^5, 2.5)
  expect_equal(bt_sampler_scale(prior("normal", list(4, 1.7))), 1.7)
})

test_that("mixture jumps, gaps and independent component probabilities agree", {
  spike <- prior("point", list(0), prior_weights = 2)
  slab <- prior("uniform", list(1, 3), prior_weights = 5)
  law <- bt_mixture(list(spike, spike, slab, prior("point", list(4))))
  x <- c(-1, 0, .5, 2, 3, 4)
  expected <- (4 * (x >= 0) + 5 * pmin(1, pmax(0, (x - 1) / 2)) + (x >= 4)) / 10
  expect_equal(bt_cdf(law, x), expected)
  expect_equal(bt_quantile(law, c(.3, .4, .65, .9, .92)), c(0, 0, 2, 3, 4))
  expect_equal(bt_spike_gate(law)$probability, .6)
  cases <- bt_components(list(law, bt_mixture(list(spike, slab))))
  joint <- outer(c(2, 2, 5, 1), c(2, 5)) / 70
  expect_equal(sort(vapply(cases, function(z) z$probability, 0)), sort(c(joint)))
})

test_that("truncated gate probability is the integrated Bernoulli success rate", {
  law <- prior("beta", list(3, 2), list(.6, .9))
  # Integrate p^2 (1-p) and p^3 (1-p) directly.
  x <- c(.6, .9)
  mean_p <- diff(x^4 / 4 - x^5 / 5) / diff(x^3 / 3 - x^4 / 4)
  expect_equal(bt_gate_mean(law), mean_p, tolerance = 1e-11)
})

test_that("display densities retain the continuous mass and the atom", {
  mixed <- bt_mixture(list(prior("point", list(0)), prior("uniform", list(0, 4), prior_weights = 3)))
  layers <- bt_prepare_plot(mixed, transform = "sqrt", xlim = c(0, 2))$layers
  curve <- layers[[1L]]$data
  # P(sqrt(X) <= y) = 1/4 + 3 y^2/16 for 0 <= y <= 2.
  expect_gt(nrow(curve), 10L)
  expect_equal(curve$y, 3 * curve$x / 8, tolerance = 1e-10)
  expect_equal(layers[[2L]]$data$mass, .25)
  expect_equal(bt_transform_poles(prior("gamma", list(.3, 2)), "sqrt")$x, 0)
  expect_equal(bt_distribution_range(draws = c(2, 5, 9), weights = c(1, 4, 1))$quantiles[["q25"]], 5)
  triangle <- data.frame(x = c(0, 1, 2), y = c(0, 1, 0))
  expect_equal(.bt_curve_quantiles(triangle, .5), 1)
  expect_equal(.bt_excess_metrics(triangle$x, triangle$y, .5), list(width = 1, area = .25))
})
