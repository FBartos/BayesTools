test_that("conditional Gaussian ordinates keep support, identity and RNG", {
  x <- stats::qnorm((1:1200 - .5) / 1200)
  at <- c(-2, -.5, 0, 1, 2)
  set.seed(87L)
  before <- .Random.seed
  rows <- cbind(rep(0, length(x)), 1)
  a <- bt_ordinate(x, at, gaussian = rows, control = list(samples = 60L))
  b <- bt_ordinate(x, at, gaussian = rows, control = list(samples = 120L))
  expect_identical(before, .Random.seed)
  expect_true(all(a$ids %in% b$ids))
  expect_equal(length(unique(a$ids)), 60L)
  expect_equal(a$values, stats::dnorm(at), tolerance = 1e-10)
  expect_true(a$exact)
  half <- bt_ordinate(abs(x), at, gaussian = rows, lower = 0)
  expect_equal(half$values, ifelse(at < 0, 0, 2 * stats::dnorm(at)), tolerance = 1e-10)
  expect_error(bt_ordinate(x, at, gaussian = rows, lower = 0), class = "bt_ordinate_error")
  expect_error(bt_ordinate(x, at, gaussian = rows, ids = rep(1, length(x))), class = "bt_ordinate_error")
})

test_that("the importance-weighted identity uses a fitted proposal and no mass correction", {
  x <- stats::qnorm((1:1000 - .5) / 1000)
  rows <- cbind(rep(0, length(x)), 1)
  result <- bt_ordinate(x, 0, gaussian = rows, method = "IWMDE", control = list(samples = Inf))
  proposal <- stats::dnorm(x, mean(x), stats::sd(x))
  reference <- mean(proposal * stats::dnorm(0) / stats::dnorm(x))
  expect_equal(result$values, reference, tolerance = 1e-10)
  expect_equal(result$normalization_relative_error, abs(reference / stats::dnorm(0) - 1), tolerance = 1e-10)
  expect_equal(result$sampling_relative_mcse, 0)
  compact <- bt_ordinate(abs(x), 0, gaussian = rows, lower = 0, method = "IWMDE")
  expect_lt(compact$finite_terms, length(x))
  expect_length(compact$ids, length(x))
})

test_that("numerical rows agree with full-support analytic calculations", {
  x <- stats::qnorm((1:300 - .5) / 300)
  at <- c(-1, 0, .3)
  result <- bt_ordinate(x, at, function(i, t) -t^2 / 2 + i)
  expect_equal(result$values, stats::dnorm(at), tolerance = 1e-5)
  expect_lt(result$normalization_relative_error, 1e-5)
  expect_false(result$exact)
  tau <- stats::qexp((1:300 - .5) / 300)
  result <- bt_ordinate(tau, 0, function(i, t) -t, lower = 0)
  expect_equal(result$values, 1, tolerance = 1e-5)
  expect_error(bt_ordinate(x, at, function(i, t) list()), class = "bt_ordinate_error")
  expect_error(bt_density_control("IWMDE", list(samples = -1)), class = "bt_ordinate_error")
  expect_error(bt_density_control("qCMDE", list(samples = 70, samples = 50)), class = "bt_ordinate_error")
})

test_that("a mixed prior separates atoms, continuous ordinates and directions", {
  positive <- prior("normal", list(0, .5), list(0, Inf))
  m <- bt_model("model { y ~ dnorm(x,1) }", list(y = 0), list(x = positive),
                nulls = list(x = prior("point", list(0))))
  p <- bt_linear_probability(m, c(x = -2), 0, conditional = FALSE)
  expect_equal(p$atom, .5)
  expect_equal(p$density, stats::dnorm(0))
  expect_equal(p$below, .5)
  expect_equal(p$above, 0)
  p <- bt_linear_probability(m, c(x = -2), -.1)
  expect_equal(p$density, 2 * stats::dnorm(.1))
  expect_equal(p$below, 2 * stats::pnorm(-.1))
  expect_equal(p$above + p$below + p$atom, 1)
  expect_error(bt_linear_probability(m, c(x = 0), 0), class = "BayesTools_linear_target_unavailable")
})

test_that("the continuous ordinate retains its full conditioned mass", {
  active <- rep(c(TRUE, FALSE, TRUE, FALSE), c(50, 25, 50, 25))
  x <- stats::qnorm((1:100 - .5) / 100)
  design <- list(chain = rep(1, 150), active = active)
  d <- bt_ordinate(x, 0, gaussian = cbind(rep(0, 100), 1), population = design)
  expect_equal(d$active_mass, 2 / 3)
  expect_equal(d$values, stats::dnorm(0) * 2 / 3)
  expect_identical(d$uncertainty_scope, "complete_conditioned_chain")
  expect_true(d$relative_mcse > 0)
  s <- bt_ordinate(x, 0, gaussian = cbind(rep(0, 100), 1), population = design,
                   control = list(samples = 60L))
  expect_identical(s$uncertainty_scope, "selected_active_rows_with_mass_bound")
  expect_equal(s$relative_mcse, s$active_mass_relative_mcse + s$active_branch_relative_mcse)
})

test_that("a scalar chart preserves ordered totals, fixed shares and joint gates", {
  d <- bt_design(~ g * x, data.frame(g = ordered(rep(letters[1:3], 4)), x = 1:12),
                 contrast = "cumulative")
  law <- prior_ordered(prior("normal", list(0, .25)), allocation = list(alpha = c(2, 1)), id = "shared")
  fixed <- prior_ordered(prior("normal", list(0, .4)), allocation = c(.25, .75))
  spec <- bt_regression(d, "for(i in 1:N){ y[i] ~ dnorm(eta[i],4) }",
    list(y = rep(c(0, .1, .2), 4)), priors = list(intercept = prior("normal", list(0, 1)),
      g = law, x = prior_regularized("ridge", .5), "g:x" = fixed),
    nulls = list(g = prior("point", list(0))))
  w <- setNames(c(1, 1, 1, 1, 0), d$ids[-1L])
  coordinates <- bt_linear_coordinates(spec, w)
  expect_length(coordinates$ordered, 2L)
  expect_equal(length(coordinates$weights), 3L)
  open <- stats::dnorm(0, sd = sqrt(.25^2 + .5^2 + (.4 * .25)^2))
  closed <- stats::dnorm(0, sd = sqrt(.5^2 + (.4 * .25)^2))
  expect_equal(bt_linear_probability(spec, w, 0, TRUE, "g")$density, open)
  expect_equal(bt_linear_probability(spec, w, 0, FALSE)$density, mean(c(open, closed)))
  expect_error(bt_linear_probability(spec, w[1L], 0), "random allocation",
               class = "BayesTools_linear_target_unavailable")
})

test_that("a terminal excursion contributes to the batch Monte Carlo error", {
  x <- stats::qnorm((1:103 - .5) / 103)
  law <- cbind(c(rep(0, 102), 3), 1)
  p <- bt_ordinate(x, 0, gaussian = law)
  expect_gt(p$relative_mcse, 0)
})

test_that("a structurally fixed offset contributes no unconditional inclusion gate", {
  m <- bt_model("model { y ~ dnorm(x + offset,1) }", list(y = 0),
                list(x = prior("normal", list(0, 1)), offset = prior("point", list(.2))),
                nulls = list(x = prior("point", list(0))))
  p <- bt_linear_probability(m, c(x = 1, offset = 1), .2, conditional = TRUE)
  expect_equal(p$atom, 0)
  expect_equal(p$density, stats::dnorm(0))
  avg <- bt_linear_probability(m, c(x = 1, offset = 1), .2, conditional = FALSE)
  expect_equal(avg$atom, .5)
  fit <- bt_fit(m, chains = 1L, sample = 300L, burnin = 100L, adapt = 500L, seed = 35L)
  z <- bt_project(fit, rbind(c(x = 1, offset = 1), c(x = 1, offset = 0)), conditional = TRUE)
  expect_equal(z$values[, 1L], z$values[, 2L] + .2)
  expect_identical(z$event, fit$events[, "x"])
})
