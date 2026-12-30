half <- prior("normal", list(0, 1), list(0, Inf))

test_that("prior draws have the laws, the gates and the null priors of the model", {
  gated <- function(gate) {
    bt_regression(bt_design(~ 0 + x + z, data.frame(x = 1:2, z = c(1, 0)), scale = FALSE), "y ~ dnorm(eta[1], 1)", list(y = 0),
                  list(mu_x = prior("normal", list(1, 2)), mu_z = half, tau = prior("beta", list(2, 1))),
                  list(mu_x = prior("point", list(0)), mu_z = prior("normal", list(-5, .1))), gate_prior = gate)
  }
  model <- gated(bt_gate_prior(c(x = .5, z = .5), rate = prior("beta", list(1, 3))))
  set.seed(1)
  out <- bt_prior_draws(model, 20000)
  expect_identical(colnames(out$values), names(model$priors))
  open <- out$gates[, model$groups[["mu_z"]]]
  expect_lt(abs(mean(open) - .25), 4.5 * sqrt(.25 * .75 / 20000))
  # The shared rate makes the gates dependent.
  expect_lt(abs(mean(rowSums(out$gates) == 2) - .1), 4.5 * sqrt(.1 * .9 / 20000))
  expect_identical(out$points[, "mu_x"], !out$gates[, "x"])
  expect_false(any(out$points[, c("mu_z", "tau")]))
  expect_lt(max(out$values[!open, "mu_z"]), -4)
  expect_true(all(out$values[open, "mu_z"] > 0))
  expect_true(all(out$values[!out$gates[, model$groups[["mu_x"]]], "mu_x"] == 0))
  # One draw in every interval of equal probability
  expect_identical(sort(ceiling(out$values[, "tau"]^2 * 20000)), as.numeric(1:20000))
  expect_identical(dim(bt_prior_draws(model, 10, "tau")$gates), c(10L, 0L))
  expect_error(bt_prior_draws(model, 10, "other"), "coordinates", class = "bt_error")
})

test_that("prior draws keep aliases and the gates of a closed total", {
  design <- bt_design(~ x + z, data.frame(x = c(-1, 0, 1), z = c(1, 0, 1)), scale = FALSE)
  uniform <- prior("uniform", list(1, 3))
  slope <- function(by) { law <- prior("normal", list(0, 1)); attr(law, "multiply_by") <- by; law }
  zero <- prior("point", list(0))
  model <- bt_regression(design, "y ~ dnorm(eta[1], 1)", list(y = 0), list(mu_intercept = uniform, mu_x = slope("k"), mu_z = slope(1)),
                         aliases = c(k = "mu_intercept"))
  out <- bt_prior_draws(model, 1000)
  expect_identical(out$values[, "k"], out$values[, "mu_intercept"])
  expect_identical(colnames(bt_prior_draws(model, 10, "k")$values), "k")
  gate <- bt_gate_prior(c(x = .5, z = .5, A = .5), total = "A", required = TRUE)
  model <- bt_regression(design, "y ~ dnorm(eta[1], 1)", list(y = 0), list(mu_intercept = zero, mu_x = slope("A"), mu_z = slope("A"), A = prior("point", list(1))),
                         nulls = list(mu_x = zero, mu_z = zero, A = zero), gate_prior = gate)
  out <- bt_with_seed(1, bt_prior_draws(model, 30000))
  exact <- bt_linear_probability(model, c(mu_x = 1), 0, FALSE)$atom
  expect_equal(exact, 1 / 3)
  expect_lt(abs(mean(out$values[, "mu_x"] == 0) - exact), 4.5 * sqrt(exact * (1 - exact) / 30000))
  effective <- bt_with_seed(1, bt_gate_draws(gate, 30000))
  expect_false(any(effective[!effective[, "A"], c("x", "z")]))
  expect_error(bt_gate_draws(gate, 10, NA), "effective", class = "BayesTools_gate_prior_error")
  # A sampler visits gates under a closed total without the weights of an open one.
  gate <- bt_gate_prior(c(x = .5, z = .5, A = .5), total = "A", required = TRUE, weight = function(open) ifelse(open[, "x"], 0, -Inf))
  raw <- bt_with_seed(1, bt_gate_draws(gate, 30000, FALSE))
  expect_lt(abs(mean(raw[, "x"]) - 5 / 6), 4.5 * sqrt(5 / 36 / 30000))
  expect_lt(abs(mean(raw[!raw[, "A"], "x"]) - 2 / 3), 4.5 * sqrt(2 / 9 / 15000))
})

test_that("a constant in units of a parameter is no atom of a contrast of effects", {
  skip_if_not_installed("rjags")
  design <- bt_design(~ 0 + x + z, data.frame(x = c(-1, 1, -1, 1), z = c(1, 1, -1, -1)), scale = FALSE)
  by_s <- function(law) { attr(law, "multiply_by") <- "s"; law }
  point <- function(x) prior("point", list(x))
  model <- bt_regression(design, "for (i in 1:N) { y[i] ~ dnorm(eta[i], 1) }", list(y = c(-2, 1, -1, 2)),
                         list(mu_x = by_s(point(1)), mu_z = by_s(prior("normal", list(0, 1))), s = prior("uniform", list(1, 3))),
                         list(mu_z = by_s(point(0))))
  fit <- bt_fit(model, chains = 1, sample = 500, burnin = 100, adapt = 100, seed = 1, silent = TRUE)
  open <- fit$events[, model$groups[["mu_z"]]]
  population <- as.matrix(fit$population)
  for (conditional in c(TRUE, FALSE)) {
    out <- bt_effect_draws(fit, c(mu_x = 1, mu_z = -2), conditional)
    expect_equal(out$values, unname((population[, "mu_x"] - 2 * population[, "mu_z"]) * population[, "s"])[out$event])
    expect_false(any(out$atom))
    expect_identical(unname(out$event), if (conditional) unname(open) else rep(TRUE, 500))
    expect_length(out$atom, length(out$values))
  }
  named <- bt_effect_draws(fit, c(mu_x = 1, mu_z = 0), TRUE, event = model$groups[["mu_z"]])
  expect_identical(unname(named$event), unname(open))
  expect_equal(named$values, unname(population[open, "s"]))
  expect_false(any(bt_effect_draws(fit, c(mu_z = 1))$atom))
  expect_identical(bt_effect_draws(fit, c(mu_z = 1), FALSE)$atom, unname(!open))
  expect_error(bt_effect_draws(fit, c(mu_x = 1, other = 1)), class = "bt_error")
  # The multiplier cancels its own multiple.
  out <- bt_effect_draws(fit, c(mu_x = 1, mu_z = 1, s = -1), FALSE)
  expect_identical(out$atom, unname(!open))
  expect_true(all(out$values[!open] == 0))
  # Constants with the same multiplier cancel up to rounding.
  model <- bt_regression(design, "for (i in 1:N) { y[i] ~ dnorm(eta[i], 1) }", list(y = c(-2, 1, -1, 2)),
                         list(mu_x = by_s(point(.3)), mu_z = by_s(point(.1)), s = prior("uniform", list(1, 3)), w = prior("normal", list(0, 1))),
                         list(w = point(0)))
  fit <- bt_fit(model, chains = 1, sample = 500, burnin = 100, adapt = 100, seed = 1, silent = TRUE)
  out <- bt_effect_draws(fit, c(mu_x = 1, mu_z = -3, w = 1), FALSE)
  expect_identical(out$atom, unname(!fit$events[, "w"]))
  expect_true(all(out$values[out$atom] == 0))
  # A multiplier that is zero
  model <- bt_regression(design, "for (i in 1:N) { y[i] ~ dnorm(eta[i], 1) }", list(y = c(-2, 1, -1, 2)),
                         list(mu_x = by_s(prior("normal", list(0, 1))), mu_z = point(1), s = point(1)), list(s = point(0)))
  fit <- bt_fit(model, chains = 1, sample = 500, burnin = 100, adapt = 100, seed = 1, silent = TRUE)
  expect_identical(bt_effect_draws(fit, c(mu_x = 1), FALSE)$atom, unname(!fit$events[, "s"]))
})

test_that("a share of an SD in a model without gates has the prior of its product", {
  program <- bt_program()
  program$primitive("tau", half)
  share <- program$partition(c("a", "b"), c(1, 1), "part")
  node <- program$define(paste("tau * sqrt(", share[["a"]], ")"))
  model <- bt_model(paste(c("model {", bt_program_code(program), paste0("y ~ dnorm(0, 1 / (1 + ", node, "^2)) }")), collapse = "\n"),
                    list(y = 1), program$priors)
  out <- bt_with_seed(1, bt_program_law(model, program, node, "tau"))(.5)
  exact <- stats::integrate(function(v) 2 * stats::dnorm(.5 / sqrt(v)) / sqrt(v), 0, 1)$value
  expect_equal(out$density, exact, tolerance = 2e-3)
  expect_identical(out$atom, 0)
})

test_that("a share of an SD has the prior of its product", {
  program <- bt_program()
  program$primitive("tau", half, .8, "tau")
  parts <- bt_variance_allocation(program, random_variance_allocation("root", c("a", "b"), sd_source = random_sd_source("tau"), weights = c(1, 2),
                                                                      inclusion = list(b = .5), gate_action = "redistribute"),
                                  list(a = "sd", b = "sd"), function(node, id) list(node = "tau"))
  node <- function(id) parts[[id]]$sources[[1]]$node
  model <- bt_model(paste(c("model {", bt_program_code(program), paste0("y ~ dnorm(0, 1 / (1 + ", node("a"), "^2)) }")), collapse = "\n"),
                    list(y = 1), program$priors, nulls = program$nulls)
  law <- function(id, ...) bt_with_seed(1, bt_program_law(model, program, node(id), "tau", ...))
  # A share of a is Beta(1, 2), or one without b.
  product <- function(f, a, b) stats::integrate(function(v) f(sqrt(v)) * stats::dbeta(v, a, b), 0, 1, rel.tol = 1e-9)$value
  density <- function(at, m) 2 * stats::dnorm(at / m) / m
  above <- function(at, m) 2 * stats::pnorm(-at / m)
  for (at in c(.2, 1)) {
    out <- law("a")(at)
    expect_equal(out$density, .8 * (product(function(m) density(at, m), 1, 2) + density(at, 1)) / 2, tolerance = 2e-3)
    expect_equal(out$above, .8 * (product(function(m) above(at, m), 1, 2) + above(at, 1)) / 2, tolerance = 2e-3)
    expect_equal(out$below + out$above, 1)
    open <- law("b", open = names(model$gates), scale = 2)(at)
    expect_equal(open$density, product(function(m) density(at, 2 * m), 2, 1), tolerance = 6e-3)
  }
  expect_equal(law("a")(0)$atom, .2, tolerance = 1e-2)
  expect_equal(law("b")(0)$atom, 1 - .8 * .5, tolerance = 1e-2)
  # The second one is a multiple up to a value of two.
  for (other in c(program$define("tau^2"), program$define("(tau + 2 - abs(tau - 2)) / 2"))) {
    expect_error(bt_program_law(model, program, other, "tau"), "not a multiple", class = "BayesTools_linear_target_unavailable")
  }
  expect_error(bt_program_law(model, program, node("a"), "alloc1gate2"), "continuous prior", class = "BayesTools_linear_target_unavailable")
})

test_that("the prior of a share knows its limit at zero and its atoms", {
  law <- function(sd, alpha, nulls = NULL, scale = 1) {
    program <- bt_program()
    program$primitive("tau", sd, if (is.null(nulls)) 1 else .5, if (!is.null(nulls)) "tau")
    share <- program$partition(c("a", "b"), alpha, "part")
    node <- program$define(paste("tau * sqrt(", share[["a"]], ")"))
    model <- bt_model(paste(c("model {", bt_program_code(program), paste0("y ~ dnorm(0, 1 / (1 + ", node, "^2)) }")), collapse = "\n"),
                      list(y = 1), program$priors, nulls = if (is.null(nulls)) list() else nulls)
    bt_with_seed(1, bt_program_law(model, program, node, "tau"))
  }
  # The root of a Beta(1/2, 1) share is uniform and the product exponential.
  out <- law(prior("gamma", list(2, 1)), c(.5, 1))(c(0, .1, 1))
  expect_equal(out$density, c(NA, stats::dexp(c(.1, 1))), tolerance = 2e-3)
  expect_identical(is.na(out$error), c(TRUE, FALSE, FALSE))
  expect_equal(out$below, stats::pexp(c(0, .1, 1)), tolerance = 2e-3)
  # A share that rounds to zero is not a model without the SD.
  out <- law(half, c(.01, .01))(c(0, .5))
  expect_identical(out$atom, c(0, 0))
  expect_identical(is.na(out$density), c(TRUE, FALSE))
  expect_equal(out$below + out$above, c(1, 1))
  # The mean of the inverse root of a share is infinite.
  expect_identical(law(half, c(.5, 1))(0)$density, NA_real_)
  expect_equal(law(half, c(2, 1))(0)$density, 4 / 3 * stats::dnorm(0) * 2, tolerance = .01)
  # Shares that round to one are no constant multiples.
  expect_identical(attr(law(prior("uniform", list(.5, 2)), c(.05, .05)), "breaks"), 0)
  expect_equal(law(half, c(1, 1), list(tau = prior("point", list(0), prior_weights = .5)))(0)$atom, .5, tolerance = .01)
  expect_error(law(half, c(1, 1), list(tau = prior("point", list(.5), prior_weights = .5))), "null of zero", class = "BayesTools_linear_target_unavailable")
  # A multiple can be zero without a gate, and its constant values move the bounds.
  program <- bt_program()
  program$primitive("tau", prior("uniform", list(1, 2)))
  program$primitive("a", bt_mixture(list(prior("point", list(0)), prior("point", list(3)))))
  node <- program$define("tau * a")
  model <- bt_model(paste(c("model {", bt_program_code(program), paste0("y ~ dnorm(0, 1 / (1 + ", node, "^2)) }")), collapse = "\n"),
                    list(y = 1), program$priors)
  product <- bt_with_seed(1, bt_program_law(model, program, node, "tau"))
  expect_equal(unlist(product(0)[1:4]), c(density = 0, below = 0, above = .5, atom = .5), tolerance = .02)
  expect_identical(attr(product, "breaks"), c(0, 3, 6))
  # Shares of open terms that all round to zero
  program <- bt_program()
  program$primitive("tau", half)
  split <- random_variance_allocation("root", c("a", "b"), sd_source = random_sd_source("tau"), weights = c(.01, .01), inclusion = list(a = .5, b = .5),
                                      gate_action = "redistribute")
  node <- bt_variance_allocation(program, split, list(a = "sd", b = "sd"), function(node, id) list(node = "tau"))$a$sources[[1]]$node
  model <- bt_model(paste(c("model {", bt_program_code(program), paste0("y ~ dnorm(0, 1 / (1 + ", node, "^2)) }")), collapse = "\n"),
                    list(y = 1), program$priors, nulls = program$nulls)
  expect_error(bt_with_seed(1, bt_program_law(model, program, node, "tau")), "double precision", class = "BayesTools_linear_target_unavailable")
})

test_that("an alias of the coordinate is a part of the quantity", {
  design <- bt_design(~ x, data.frame(x = c(-1, 0, 1)), scale = FALSE)
  slope <- prior("normal", list(0, 1))
  attr(slope, "multiply_by") <- "k"
  model <- bt_regression(design, "y ~ dnorm(eta[1], 1)", list(y = 0), list(mu_intercept = prior("uniform", list(1, 3)), mu_x = slope),
                         aliases = c(k = "mu_intercept"))
  program <- bt_program(model$priors)
  square <- program$define("mu_intercept * k")
  expect_error(bt_program_law(model, program, square, "mu_intercept"), "not a multiple", class = "BayesTools_linear_target_unavailable")
})

test_that("prior draws of coefficients with a joint prior keep their gates and shared scales", {
  data <- expand.grid(f = factor(1:3), g = factor(1:3))
  data$x <- seq_len(9)
  design <- bt_design(~ f + g + x, data, contrast = c(f = "orthonormal", g = "cumulative"))
  zero <- prior("point", list(0))
  laws <- list(intercept = prior("normal", list(0, 1)), f = prior_factor("mcauchy", list(0, 1), contrast = "orthonormal"),
               g = prior_ordered(prior("normal", list(0, 1))), x = prior("normal", list(0, 1)))
  model <- bt_regression(design, "y ~ dnorm(eta[1], 1)", list(y = 0), laws, list(f = zero, g = zero),
                         gate_prior = bt_gate_prior(c(f = .5, g = .5), rate = prior("beta", list(1, 3))))
  n <- 40000
  out <- bt_with_seed(1, bt_prior_draws(model, n))
  expect_false(anyNA(out$values))
  expect_false(anyNA(out$points))
  f <- design$ids[design$terms == "f"]
  g <- design$ids[design$terms == "g"]
  expect_identical(unname(out$points[, c(f, g)]), unname(!out$gates[, c("f", "f", "g", "g")]))
  expect_true(all(out$values[!out$gates[, "f"], f] == 0))
  close <- function(x, p) expect_lt(abs(mean(x) - p), 4.5 * sqrt(p * (1 - p) / length(x)))
  # The shared rate of inclusion, a Cauchy coordinate, and both increments of the ordered factor
  close(out$gates[, "f"] & out$gates[, "g"], .1)
  close(abs(out$values[out$gates[, "f"], f[1]]) < 1, .5)
  own <- out$values[out$gates[, "g"], g]
  expect_true(all(sign(own[, 1]) == sign(own[, 2])))
  close(own[, 1] / rowSums(own) < .3, .3)
})

test_that("the law of a multiple refuses a joint prior on either side of a gate", {
  design <- bt_design(~ x + z, data.frame(x = c(-1, 0, 1), z = c(1, 0, 1)), scale = FALSE)
  zero <- prior("point", list(0))
  ridge <- prior_regularized("ridge", .1)
  for (sides in list(list(prior("normal", list(0, 1)), ridge), list(ridge, zero))) {
    model <- bt_regression(design, "y ~ dnorm(eta[1], 1)", list(y = 0),
                           list(intercept = zero, x = sides[[1]], z = prior("normal", list(0, 1)), tau = prior("exponential", list(1))),
                           nulls = list(x = sides[[2]]))
    program <- bt_program(model$priors)
    node <- program$define("tau * abs(mu_x)")
    expect_error(bt_program_law(model, program, node, "tau"), "joint prior", class = "BayesTools_linear_target_unavailable")
  }
})

test_that("the law of a multiple uses the prior of each gate state", {
  design <- bt_design(~ x, data.frame(x = c(-1, 0, 1)), scale = FALSE)
  zero <- prior("point", list(0))
  normal <- prior("normal", list(0, 1))
  above <- stats::integrate(function(z) 2 * stats::dnorm(z) * exp(-.1 / z), 0, Inf)$value
  for (sides in list(list(zero, normal), list(normal, zero))) {
    model <- bt_regression(design, "y ~ dnorm(eta[1], 1)", list(y = 0),
                           list(intercept = zero, x = sides[[1]], tau = prior("exponential", list(1))), nulls = list(x = sides[[2]]))
    program <- bt_program(model$priors)
    node <- program$define("tau * abs(mu_x)")
    out <- bt_with_seed(1, bt_program_law(model, program, node, "tau"))(c(0, .1))
    expect_equal(out$below + out$above + out$atom, c(1, 1))
    expect_lt(abs(out$atom[1] - .5), .01)
    expect_lt(abs(out$above[2] - above / 2), .01)
    # The inverse of a normal coordinate has no mean.
    expect_identical(out$density[1], NA_real_)
  }

  # A spike in a mixture, as the alternative and as the null
  mixture <- bt_mixture(list(zero, normal))
  for (sides in list(list(mixture, NULL), list(normal, mixture), list(mixture, normal))) {
    model <- bt_regression(design, "y ~ dnorm(eta[1], 1)", list(y = 0),
                           list(intercept = zero, x = sides[[1]], tau = prior("exponential", list(1))),
                           nulls = Filter(Negate(is.null), list(x = sides[[2]])))
    program <- bt_program(model$priors)
    node <- program$define("tau * abs(mu_x)")
    out <- bt_with_seed(1, bt_program_law(model, program, node, "tau"))(c(0, .1))
    expect_equal(out$below + out$above + out$atom, c(1, 1))
    # A mixture has the weight of its two components.
    expect_lt(abs(out$atom[1] - if (is.null(sides[[2]])) 1 / 2 else 1 / 3), .01)
  }

  # The null of a gate does not matter where the gate is open.
  model <- bt_regression(design, "y ~ dnorm(eta[1], 1)", list(y = 0),
                         list(intercept = zero, x = prior("beta", list(2, 2)), tau = prior("exponential", list(1))),
                         nulls = list(x = prior("beta", list(.5, 1))))
  program <- bt_program(model$priors)
  node <- program$define("tau * sqrt(mu_x)")
  expect_identical(bt_with_seed(1, bt_program_law(model, program, node, "tau"))(0)$density, NA_real_)
  expect_lt(abs(bt_with_seed(1, bt_program_law(model, program, node, "tau", open = "x"))(0)$density - 1.6), .05)
})
