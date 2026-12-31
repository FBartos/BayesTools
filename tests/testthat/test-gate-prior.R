test_that("the joint prior of gates agrees with direct sums over configurations", {
  p <- c(a = .4, b = .4, c = .4, d = .4)
  states <- as.matrix(expand.grid(a = 0:1, b = 0:1, c = 0:1, d = 0:1))
  values <- c(a = 1, b = .5, c = 2, d = 1)
  flat <- function(open) numeric(nrow(open))
  set.seed(1)
  for (total in list(NULL, "t")) for (rate in list(NULL, prior("beta", list(2, 3)))) for (required in c(FALSE, TRUE)) {
    q <- c(p, if (!is.null(total)) c(t = .7))
    open <- if (is.null(total)) states else rbind(cbind(states, t = 0), cbind(states, t = 1))
    # The same prior by counts, or as a product, and as a table
    for (prior in list(bt_gate_prior(q, rate, total, required), bt_gate_prior(q, rate, total, required, weight = flat))) {
      mass <- bt_gate_probability(prior, open)
      k <- rowSums(states)
      direct <- if (is.null(rate)) .4^k * .6^(4 - k) else exp(lbeta(2 + k, 7 - k) - lbeta(2, 3))
      if (required) direct[k == 0] <- 0
      direct <- direct / sum(direct)
      if (!is.null(total)) direct <- c(.3 * (k == 0), .7 * direct)
      expect_equal(mass, direct)
      expect_equal(prior$configurations, sum(mass > 0))
      expect_equal(bt_gate_inclusion(prior), drop(crossprod(open, mass))[names(q)])
      for (given in c(list(character(), "b"), if (!is.null(total)) list("t", c("a", "t")))) {
        part <- mass * (rowSums(open[, given, drop = FALSE]) == length(given))
        on <- if (is.null(total)) 1 else open[, "t"]
        sums <- tapply(part, drop(open[, names(values)] %*% values) + 3 * on, sum)
        sums <- sums[sums > 0]
        expect_equal(bt_gate_sum(prior, values, given, offset = 3),
                     data.frame(value = as.numeric(names(sums)), probability = as.vector(sums) / sum(sums)))
      }
      draws <- bt_gate_draws(prior, 2e4)
      seen <- as.vector(table(factor(drop(draws %*% 2^(seq_along(q) - 1)), drop(open %*% 2^(seq_along(q) - 1)))))
      expect_true(all(seen[mass == 0] == 0))
      expect_lt(max(abs(seen / 2e4 - mass)[mass > 0] / sqrt(mass * (1 - mass) / 2e4)[mass > 0]), 4.5)
    }
  }
})

test_that("a Gauss rule replaces many different sums", {
  p <- stats::setNames(seq(.2, .8, length.out = 10), letters[1:10])
  prior <- bt_gate_prior(p)
  values <- stats::setNames(sqrt(1:10 + .3), names(p))
  all <- bt_gate_sum(prior, values)
  few <- bt_gate_sum(prior, values, nodes = 10L)
  expect_gt(nrow(all), 1000)
  expect_identical(nrow(few), 13L)
  expect_equal(few[c(1, 2, 13), ], all[c(1, 2, nrow(all)), ], ignore_attr = TRUE)   # the empty state and the extremes
  expect_true(all(few$probability > 0))
  expect_equal(sum(few$probability), 1)
  smooth <- function(x) sum(x$probability * stats::pbeta(.4, 1 + x$value, 5))
  expect_equal(smooth(few), smooth(all), tolerance = 1e-6)
  signed <- bt_gate_sum(prior, values - 2, nodes = 10L)
  expect_false(is.unsorted(signed$value))
  expect_equal(sum(signed$value * signed$probability), sum((values - 2) * p))

  # Concentrations that differ by two orders of magnitude
  alpha <- stats::setNames(c(.1, .15, .23, .31, .52, .81, 40), letters[1:7])
  prior <- bt_gate_prior(stats::setNames(rep(.25, 7), names(alpha)))
  for (q in c(.001, .01, .3)) {
    law <- function(x) sum(x$probability * ifelse(x$value == 0, 1, stats::pbeta(q, x$value, 30)))
    expect_equal(law(bt_gate_sum(prior, alpha, nodes = 20L)), law(bt_gate_sum(prior, alpha)), tolerance = 1e-4)
  }
})

test_that("missing states of the gates are summed out", {
  p <- c(a = .3, b = .5, c = .8, t = .4)
  states <- as.matrix(expand.grid(a = 0:1, b = 0:1, c = 0:1, t = 0:1))
  pattern <- as.matrix(expand.grid(a = c(0, 1, NA), b = c(0, NA), c = c(1, NA), t = c(0, 1, NA)))
  weighted <- bt_gate_prior(p, total = "t", weight = function(open) rowSums(open))
  shared <- bt_gate_prior(replace(p, 1:3, .5), rate = prior("beta", list(1, 1)), total = "t", required = TRUE)
  for (prior in list(bt_gate_prior(p, total = "t"), weighted, shared)) {
    all <- bt_gate_probability(prior, states)
    expect_equal(sum(all), 1)
    expected <- apply(pattern, 1, function(on) sum(all[colSums(t(states) != on, na.rm = TRUE) == 0]))
    expect_equal(bt_gate_probability(prior, pattern), unname(expected))
  }
  expect_error(bt_gate_probability(shared, replace(states, 1, 2)), "zero, one and NA", class = "BayesTools_gate_prior_error")
})

test_that("gate priors are checked against their request and model", {
  bad <- "BayesTools_gate_prior_error"
  # Samplers change one gate at a time.
  one <- function(open) ifelse(rowSums(open) == 1, 0, -Inf)
  expect_error(bt_gate_prior(c(a = .5, b = .5), weight = one), "changes of one gate", class = "BayesTools_gate_prior_unavailable")
  expect_equal(bt_gate_prior(c(a = .5, b = .5, t = .5), total = "t", weight = one)$configurations, 3)
  beta <- prior("beta", list(1, 1))
  expect_error(bt_gate_prior(c(.5, .5)), class = bad)
  expect_error(bt_gate_prior(c(a = .5, b = 1)), class = bad)
  expect_error(bt_gate_prior(c(a = .5, b = .4), rate = beta), class = bad)
  expect_error(bt_gate_prior(c(a = .5, b = .5), rate = prior("beta", list(1, 1), list(0, .5))), class = bad)
  expect_error(bt_gate_prior(c(a = .5), total = "b"), class = bad)
  expect_error(bt_gate_prior(c(a = .5, b = .5), weight = function(open) 1), class = bad)
  many <- stats::setNames(rep(.5, 21), letters[1:21])
  expect_error(bt_gate_prior(many, weight = function(open) numeric(nrow(open))), class = "BayesTools_gate_prior_unavailable")
  expect_equal(bt_gate_prior(many, rate = beta)$configurations, 2^21)

  d <- data.frame(x = 1:4)
  design <- bt_design(~ x, d)
  compile <- function(p) bt_regression(design, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 1) }", list(y = c(1, 3, 2, 4)),
    stats::setNames(rep(list(prior("normal", list(0, 1))), 2), design$ids),
    stats::setNames(list(prior("point", list(0))), design$ids[2]), gate_prior = bt_gate_prior(p, required = TRUE))
  expect_error(compile(c(z = .5)), "gates of this model")
  expect_error(compile(c(x = .3)), "gates of this model")
})

test_that("dilution is the determinant of the correlations of the included terms", {
  set.seed(2)
  X <- cbind(1, a = stats::rnorm(40), b = 0, c = stats::rnorm(40))
  X[, 3] <- X[, 2] + .5 * stats::rnorm(40)
  terms <- c("1", "a", "b", "c")
  sources <- as.list(stats::setNames(nm = terms))
  weight <- bt_gate_dilution(X, terms, sources, c("a", "b", "c"), power = .5, base = "1")
  states <- as.matrix(expand.grid(a = 0:1, b = 0:1, c = 0:1)) == 1
  expected <- apply(states, 1, function(open) .5 * log(det(stats::cor(X[, -1])[open, open, drop = FALSE])))
  expected[rowSums(states) < 1] <- 0
  expect_equal(weight(states), expected)
  X[, 3] <- 2 * X[, 2]
  weight <- bt_gate_dilution(X, terms, sources, c("a", "b", "c"), power = 1, base = "1")
  expect_equal(weight(states) == -Inf, unname(states[, "a"] & states[, "b"]))
  expect_error(bt_gate_dilution(X, terms, sources, c("b", "c"), power = 1, base = c("1", "a")), "span the columns of b",
               class = "BayesTools_gate_prior_unavailable")
  invalid <- lapply(list(NULL, character(), "", NA_character_, 1), function(a) utils::modifyList(sources, list(a = a), keep.null = TRUE))
  for (s in c(invalid, list(sources[-2], c(sources, list(a = "b"))))) {
    expect_error(bt_gate_dilution(X, terms, s, c("a", "b", "c"), power = 1, base = "1"), "source predictors",
                 class = "BayesTools_gate_prior_error")
  }
  # Terms numbered as in the 'assign' attribute of a model matrix
  X[, 3] <- X[, 2]^2
  weight <- bt_gate_dilution(X, 0:3, list("0" = "1", "1" = "a", "2" = "a", "3" = "c"), 1:2, power = 1, always = 3L, base = 0L)
  expect_equal(weight(cbind(TRUE, TRUE)), log(1 - summary(stats::lm(X[, 4] ~ X[, 2:3]))$r.squared))
  # Factors are names of terms too.
  numbered <- list("0" = "1", "1" = "a", "2" = "a", "3" = "c")
  reordered <- factor(c(3, 1, 2), levels = c(3, 1, 2))
  states <- as.matrix(expand.grid(0:1, 0:1, 0:1)) == 1
  expect_identical(bt_gate_dilution(X, 0:3, numbered, reordered, power = 1, base = 0L)(states),
                   bt_gate_dilution(X, 0:3, numbered, c(3, 1, 2), power = 1, base = 0L)(states))
  expect_error(bt_gate_dilution(X, c(0:2, NA), numbered, 1:2, power = 1, base = 0L), "distinct terms", class = "BayesTools_gate_prior_error")
  # A single column or row, and no row
  one <- function(X) bt_gate_dilution(X, c("a", "b")[seq_len(ncol(X))], list(a = "x", b = "z"), c("a", "b")[seq_len(ncol(X))], power = 1)
  expect_equal(one(cbind(1:8))(cbind(c(FALSE, TRUE))), c(0, 0))
  expect_equal(one(cbind(2, 3))(cbind(c(TRUE, TRUE), c(FALSE, TRUE))), c(0, -Inf))
  expect_error(one(matrix(0, 0, 2)), "finite matrix", class = "BayesTools_gate_prior_error")
  # Multiples of the first base column, with and without rounding errors
  x <- 10 + stats::qnorm(1:20 / 21)
  for (k in c(.15, .3, .5, .7, 2)) {
    expect_error(bt_gate_dilution(cbind(x, k * x, cos(1:20)), c("x", "kx", "z"), list(kx = "x", z = "z"), c("kx", "z"), power = 1, base = "x"),
                 "span the columns of kx", class = "BayesTools_gate_prior_unavailable")
  }
})

# The weights of a design as bt_r2_gate_prior() computes them
design_dilution <- function(formula, data, base = "intercept", center = TRUE, weights = NULL, scale = TRUE) {
  design <- bt_design(formula, data, scale = scale, center = center, weights = weights)
  terms <- setdiff(unique(design$terms), base)
  if (is.null(weights)) weights <- rep(1, nrow(data))
  weight <- bt_gate_dilution(design$matrix * sqrt(weights), design$terms, design$sources, terms, power = 1, base = base)
  states <- as.matrix(expand.grid(stats::setNames(rep(list(0:1), length(terms)), terms))) == 1
  list(weight = weight(states), states = states)
}

test_that("dilution penalizes the overlap of different predictors only", {
  dilute <- function(x, z, terms = c("x", "x2", "z", "xz"), power = 1, ...) {
    X <- cbind(1, x, x^2, z, x * z)
    bt_gate_dilution(X, c("1", "x", "x2", "z", "xz"), list(x = "x", x2 = "x", z = "z", xz = c("z", "x")), terms, power, base = "1", ...)
  }
  configurations <- function(terms) as.matrix(expand.grid(stats::setNames(rep(list(0:1), length(terms)), terms))) == 1
  x <- 1:8
  z <- c(2, 1, 4, 3, 6, 5, 8, 7)
  states <- configurations(c("x", "x2", "z", "xz"))
  weight <- exp(dilute(x, z)(states))
  names(weight) <- apply(states, 1, function(open) paste(colnames(states)[open], collapse = ","))
  # Projections and correlations computed outside of this package
  expected <- c("x,x2" = 1, "x,z" = .181406, "x2,z" = .219928, "x,x2,z" = .181406, "x,xz" = 1, "x,z,xz" = .181406,
                "x2,z,xz" = .219928, "x,x2,z,xz" = .181406)
  expect_lt(max(abs(weight[names(expected)] - expected)), 1e-6)
  expect_equal(unname(weight[rowSums(states) == 1]), rep(1, 4))
  # One group {x}, and the interaction loses the included terms of x and of z.
  expect_equal(weight[["x,z"]], 1 - stats::cor(x, z)^2)
  expect_equal(weight[["x2,z"]], 1 - stats::cor(x^2, z)^2)
  expect_equal(dilute(x, z, power = .5)(states), .5 * log(unname(weight)))

  joint <- bt_gate_prior(c(x = .5, x2 = .5, z = .5), weight = dilute(x, z, c("x", "x2", "z")))
  expect_lt(max(abs(bt_gate_inclusion(joint) - c(.423235, .430135, .283506))), 1e-6)

  # A term that the prior always includes counts as an included one.
  open <- configurations(c("x", "x2", "xz"))
  expect_equal(dilute(x, z, c("x", "x2", "xz"), always = "z")(open), dilute(x, z, c("x", "x2", "xz", "z"))(cbind(open, TRUE)))

  # The origin and the unit of a predictor have no effect on models with its lower-order terms.
  hierarchical <- (states[, "x"] | !states[, "x2"]) & (states[, "x"] & states[, "z"] | !states[, "xz"])
  expect_equal(exp(dilute(30 - 5 * x, .1 * z + 2)(states))[hierarchical], unname(weight[hierarchical]))
})

test_that("a group loses the included terms of some of its predictors only", {
  set.seed(4)
  x <- stats::rnorm(40)
  z <- .5 * x^2 + stats::rnorm(40)
  u <- .5 * x + stats::rnorm(40)
  v <- x * z + .5 * x * z * u + stats::rnorm(40)
  X <- cbind(x, x^2, z, u, v, x * z, x^2 * z, x * z * u)
  sources <- list(x = "x", x2 = "x", z = "z", u = "u", v = "v", xz = c("x", "z"), x2z = c("z", "x"), xzu = c("u", "z", "x"))
  terms <- names(sources)
  weight <- bt_gate_dilution(cbind(1, X), c("1", terms), sources, terms, power = 1, base = "1")
  # The squared volume of the residuals of a group after a regression on other terms
  volume <- function(terms, on = character()) {
    residuals <- as.matrix(stats::lm.fit(cbind(1, X[, names(sources) %in% on]), X[, names(sources) %in% terms, drop = FALSE])$residuals)
    det(crossprod(residuals))
  }
  check <- function(...) {
    parts <- list(...)
    open <- unlist(lapply(parts, `[[`, 1))
    exp(weight(matrix(terms %in% open, 1))) * prod(vapply(parts, function(p) volume(p[[1]], unlist(p[-1])), 0)) / volume(open)
  }
  # Each group with the terms that it loses
  expect_equal(check(list(c("x", "x2")), list("z")), 1)
  expect_equal(check(list(c("xz", "x2z"))), 1)
  expect_equal(check(list("x"), list("z"), list(c("xz", "x2z"), c("x", "z"))), 1)
  expect_equal(check(list(c("xz", "x2z")), list("xzu", c("xz", "x2z"))), 1)
  expect_equal(check(list("v"), list("u"), list(c("xz", "x2z")), list("xzu", c("u", "xz", "x2z"))), 1)
  expect_equal(weight(matrix(terms %in% c("xz", "x2z", "xzu"), 1)), 0)
  expect_lt(weight(matrix(terms %in% c("v", "xz"), 1)), -.1)
})

test_that("terms that span the columns of others have no joint model", {
  # A cubic polynomial has full rank.
  month <- (0:11) / 12
  for (n in c(12, 1200)) for (center in c(TRUE, FALSE)) {
    out <- design_dilution(~ x + I(x^2) + I(x^3) + poly(x, 2), data.frame(x = rep_len(month, n)), center = center)
    alias <- out$states[, "poly(x, 2)"] & (out$states[, "x"] | out$states[, "I(x^2)"])
    expect_equal(out$weight, ifelse(unname(alias), -Inf, 0))
  }
  data <- data.frame(x = 1:12 + .1, z = c(2, 1, 4, 3, 6, 5, 8, 7, 1, 2, 9, 3))
  for (center in c(TRUE, FALSE)) {
    out <- design_dilution(~ x + I(x^2) + poly(x, 2) + z, data, center = center)
    value <- out$weight
    states <- out$states
    terms <- colnames(states)
    expect_equal(value == -Inf, unname(states[, "poly(x, 2)"] & (states[, "x"] | states[, "I(x^2)"])))
    # Both bases of the quadratic polynomial have the same weight.
    at <- function(...) value[colSums(t(states) != terms %in% c(...)) == 0]
    expect_equal(at("poly(x, 2)", "z"), at("x", "I(x^2)", "z"))
    expect_lt(at("poly(x, 2)", "z"), -.01)
    expect_equal(c(at("poly(x, 2)"), at("x", "I(x^2)")), c(0, 0))
  }
  # The original values, only scaled, and standardized
  for (scaling in list(c(FALSE, FALSE), c(FALSE, TRUE), c(TRUE, TRUE))) {
    dilute <- function(formula, ...) design_dilution(formula, data.frame(...), center = scaling[1], scale = scaling[2])$weight
    expect_equal(dilute(~ x + I(x + 10), x = stats::qnorm(1:50 / 51)), c(0, 0, 0, -Inf))
    # Independent terms with a small part of their own
    expect_equal(dilute(~ x + floor(x), x = rep(0:1000, each = 2) + c(0, .5)), rep(0, 4))
    expect_equal(dilute(~ sin(2 * pi * x) + cos(2 * pi * x) + x, x = 2020 + (0:47) / 12), c(0, 0, 0, 0, 0, 0, 0, 0))
  }
})

test_that("dilution finds dependent terms next to the terms of every model", {
  linear <- c("intercept", "x")
  both <- c(0, 0, 0, -Inf)
  set.seed(5)
  data <- data.frame(x = stats::rnorm(40, 2), z = stats::rnorm(40, 2))
  for (center in c(TRUE, FALSE)) {
    for (n in c(12, 48)) {
      out <- design_dilution(~ x + I(x^2) + I((x - 2)^2), data.frame(x = seq_len(n) / 12), linear, center)
      expect_equal(out$weight, both)
    }
    expect_equal(design_dilution(~ x + z + x:z + I(x * z), data, c(linear, "z"), center)$weight, both)
  }
  # Three values have a linear and a quadratic trend. The order of the rows and frequencies do not matter.
  three <- ~ x + I(x^2) + log(x)
  for (x in list(rep(1:3, each = 40), rep(1:3, 40))) expect_equal(design_dilution(three, data.frame(x), linear)$weight, both)
  expect_equal(design_dilution(three, data.frame(x = 1:3), linear, weights = rep(40000, 3))$weight, both)
})

test_that("dilution projects out polynomials of years", {
  # The same models in units without rounding errors
  set.seed(10)
  x <- 2020 + (0:47) / 12
  t <- (0:47) / 24 - 1
  data <- data.frame(x, z = sin(3 * t) + .1 * stats::rnorm(48), w = sin(3 * t) + .1 * stats::rnorm(48))
  residual <- function(y, degree) stats::residuals(stats::lm(y ~ stats::poly(t, degree)))
  powers <- c("intercept", "x", "I(x^2)", "I(x^3)")
  for (center in c(TRUE, FALSE)) {
    out <- design_dilution(~ x + I(x^2) + I(x^3) + z + w, data, powers, center)
    expect_equal(exp(out$weight[4]), 1 - stats::cor(residual(data$z, 3), residual(data$w, 3))^2, tolerance = 1e-4)
    out <- design_dilution(~ x + I(x^2) + I(x^3) + z, data, powers[-4], center)
    expect_equal(exp(out$weight[4]), 1 - stats::cor(residual(data$z, 2), residual(t^3, 2))^2, tolerance = 1e-4)
  }
  expect_error(design_dilution(~ x + poly(x, 2), data, powers[1:2]), "span the columns of poly", class = "BayesTools_gate_prior_unavailable")
  square <- data.frame(x = t, w = (t - 1)^2)
  expect_error(design_dilution(~ x + I(x^2) + w, square, powers[-4]), "span the columns of w", class = "BayesTools_gate_prior_unavailable")
})

test_that("dilution refuses columns whose dependence rounding errors hide", {
  refuse <- function(formula, x) for (center in c(TRUE, FALSE)) {
    expect_error(design_dilution(formula, data.frame(x), center = center), "Subtract an origin.*or remove one of the terms",
                 class = "BayesTools_gate_prior_unavailable")
  }
  quartic <- ~ x + I(x^2) + I(x^3) + I(x^4)
  refuse(quartic, 2000:2007)
  refuse(~ x + I(x^2) + I(x^3), 2020 + (0:29) / 365)
  refuse(~ sin(2 * pi * x) + sin(2 * pi * (x - 2020)), 2020 + (0:47) / 12)
  # The same models without the origin
  expect_equal(design_dilution(quartic, data.frame(x = 0:7))$weight, rep(0, 16))
  expect_equal(design_dilution(~ x + I(x^2) + I(x^3), data.frame(x = (0:29) / 365))$weight, rep(0, 8))
  # Two columns at a small angle
  angle <- function(size) bt_gate_dilution(cbind(c(1, 0), c(1, size)), c("a", "b"), list(a = "x", b = "x"), c("a", "b"), power = 1)(cbind(TRUE, TRUE))
  expect_equal(c(angle(1e-14), angle(1e-8)), c(-Inf, 0))
  for (size in c(1e-12, 1e-10)) expect_error(angle(size), "Rounding errors", class = "BayesTools_gate_prior_unavailable")
  # The same limits next to the first column of every model
  x <- 1:20
  next_to <- function(size) {
    X <- cbind(x, x * (1 + size * sin(3 * x)), cos(x))
    bt_gate_dilution(X, c("x", "k", "z"), list(k = "x", z = "z"), c("k", "z"), power = 1, base = "x")(cbind(TRUE, TRUE))
  }
  expect_error(next_to(1e-14), "span the columns of k", class = "BayesTools_gate_prior_unavailable")
  for (size in c(1e-12, 1e-10)) expect_error(next_to(size), "Rounding errors", class = "BayesTools_gate_prior_unavailable")
  expect_equal(next_to(1e-7), next_to(1e-3), tolerance = .01)
})

test_that("a model space counts the models of the draws", {
  joint <- bt_gate_prior(c(x = .5, z = .4, all = .6), total = "all")
  model <- list(inclusion = c(x = .5, z = .4, all = .6, w = .25), gate_prior = joint)
  states <- rbind(c(1, 0, 1, 0), c(1, 0, 1, 0), c(1, 1, 0, 0), c(0, 1, 0, 0), c(1, 1, 1, 0), c(1, 0, 1, 0), c(0, 0, 0, 0), c(0, 1, 1, 0)) == 1
  colnames(states) <- names(model$inclusion)
  space <- .model_space(model, states)
  # A closed total closes x and z.
  expect_identical(rowSums(space$states), c(2, 2, 0, 0, 3, 2, 0, 2))
  expect_equal(space$gates$prior_prob, c(.3, .24, .6, .25))
  expect_equal(space$gates$post_prob, c(.5, .25, .625, 0))
  # Without a visit, the odds are at most one to the number of other draws.
  expect_equal(space$gates$inclusion_BF, c(1 * .7 / .3, 1 / 3 * .76 / .24, 5 / 3 * .4 / .6, 1 / 7 * 3))
  expect_identical(unname(space$included), rbind(rep(FALSE, 4), c(TRUE, FALSE, TRUE, FALSE), c(FALSE, TRUE, TRUE, FALSE), c(TRUE, TRUE, TRUE, FALSE)))
  prior <- .75 * c(.4, .6 * .5 * .6, .6 * .5 * .4, .6 * .5 * .4)
  expect_equal(space$models$prior_prob, prior)
  expect_equal(space$models$post_prob, c(3, 3, 1, 1) / 8)
  expect_equal(space$models$inclusion_BF, c(3 / 5, 3 / 5, 1 / 7, 1 / 7) * (1 - prior) / prior)
  # Four sets of x and z with the total, one without it, with and without w
  expect_equal(space$n_models, 10)
  space <- .model_space(list(inclusion = c(w = .25)), states[, "w", drop = FALSE])
  expect_equal(space$models$prior_prob, .75)
  expect_equal(space$n_models, 2)
  expect_error(bt_model_space(1), class = "bt_error")
  # The prior excludes z and requires x.
  joint <- bt_gate_prior(c(x = .5, z = .5), weight = function(open) ifelse(open[, "x"] & !open[, "z"], 0, -Inf))
  space <- .model_space(list(inclusion = c(x = .5, z = .5), gate_prior = joint), cbind(x = rep(TRUE, 3), z = FALSE))
  expect_equal(space$gates$prior_prob, c(1, 0))
  expect_identical(c(space$gates$inclusion_BF, space$models$inclusion_BF), rep(NA_real_, 3))
  # The sum of the probabilities rounds to less than one.
  for (p in c(.2, .8)) {
    joint <- bt_gate_prior(c(a = p, b = p, c = p, d = p), weight = function(open) ifelse(open[, "a"], 0, -Inf))
    expect_identical(bt_gate_inclusion(joint)[["a"]], 1)
    expect_equal(bt_gate_inclusion(joint)[-1], c(b = p, c = p, d = p))
  }
  expect_identical(bt_gate_inclusion(bt_gate_prior(c(x = .3), required = TRUE)), c(x = 1))
})

test_that("the model space of a fit has the probabilities of its gates", {
  skip_if_not_installed("rjags")
  normal <- prior("normal", list(0, 1))
  zero <- prior("point", list(0))
  design <- bt_design(~ 0 + x + z, data.frame(x = c(1, 0), z = c(1, 0)), scale = FALSE)
  ids <- design$ids
  joint <- bt_gate_prior(c(x = .5, z = .5), weight = function(open) ifelse(open[, "z"], -Inf, 0))
  model <- bt_regression(design, "for (i in 1:N) { y[i] ~ dnorm(eta[i], 1) }", list(y = c(1, 0)), stats::setNames(list(normal, normal), ids),
                         stats::setNames(list(zero, zero), ids), gate_prior = joint)
  space <- bt_model_space(bt_fit(model, chains = 2, sample = 4000, burnin = 200, adapt = 200, seed = 1))
  odds <- stats::dnorm(1, 0, sqrt(2)) / stats::dnorm(1)
  expect_equal(space$gates$post_prob, c(odds / (1 + odds), 0), tolerance = .03)
  expect_equal(space$gates$inclusion_BF, c(odds, NA), tolerance = .06)
  expect_equal(space$n_models, 2)
  # No model has the only term of this contrast.
  expect_error(bt_linear_probability(model, stats::setNames(1, ids[2]), 0), "no eligible prior population", class = "bt_error")
  expect_error(bt_model_space(bt_fit(bt_model("model { y ~ dnorm(x, 1) }", list(y = 1), list(x = normal)), chains = 1, sample = 50,
                                     burnin = 50, adapt = 50, seed = 1)), "no gates", class = "bt_error")
})

test_that("models with a shared inclusion rate agree with enumeration", {
  skip_if_not_installed("rjags")
  set.seed(4)
  n <- 50
  k <- 13
  data <- as.data.frame(matrix(stats::rnorm(n * k), n, dimnames = list(NULL, paste0("x", seq_len(k)))))
  y <- .5 * data$x1 + .35 * data$x2 + .25 * data$x3 + stats::rnorm(n)
  design <- bt_design(~ ., data, scale = FALSE)
  X <- design$matrix
  rate <- prior("beta", list(1, 4))
  gates <- stats::setNames(rep(.2, k), design$terms[-1])
  joint <- bt_gate_prior(gates, rate = rate)
  compile <- function(...) bt_regression(design, ..., priors = stats::setNames(
      c(list(prior("normal", list(0, 1))), rep(list(prior("normal", list(0, .5), prior_weights = 1)), k)), design$ids),
    nulls = stats::setNames(rep(list(prior("point", list(0), prior_weights = 4)), k), design$ids[-1]), gate_prior = joint)

  # The coefficients integrate out of the Gaussian model of every state.
  A <- crossprod(X)
  b <- drop(crossprod(X, y))
  states <- as.matrix(expand.grid(rep(list(0:1), k)))
  open <- rowSums(states)
  fitted <- apply(states == 1, 1, function(on) {
    use <- c(TRUE, on)
    R <- chol(A[use, use] + diag(c(1, rep(4, sum(on))), sum(use)))
    sum(on) * log(2) - sum(log(diag(R))) + sum(backsolve(R, b[use], transpose = TRUE)^2) / 2
  })
  log_joint <- fitted + lbeta(1 + open, 4 + k - open) - lbeta(1, 4)
  mass <- exp(log_joint - max(log_joint))
  inclusion <- drop(crossprod(states, mass)) / sum(mass)

  model <- compile(character(), list(), gaussian = list(likelihood = bt_gaussian(design, y), sd = "1"))
  sampler <- bt_gaussian_sampler(model)
  fit <- bt_fit(model, chains = 2, sample = 10000, burnin = 500, adapt = 500, seed = 1, silent = TRUE,
                samplers = list(gates = TRUE, blocks = TRUE, gaussian = sampler))
  expect_lt(max(abs(colMeans(fit$events[, names(gates)]) - inclusion)), .025)

  # Ordinary updates of a model with a separate likelihood
  model <- compile("for(i in 1:N){ y[i] ~ dnorm(eta[i], 1) }", list(y = y))
  fit <- bt_fit(model, chains = 2, sample = 10000, burnin = 500, adapt = 500, seed = 1, silent = TRUE, samplers = list(gates = TRUE))
  expect_lt(max(abs(colMeans(fit$events[, names(gates)]) - inclusion)), .03)
})

test_that("the terms inside and outside of a budget can share one inclusion rate", {
  set.seed(1)
  data <- data.frame(x = stats::rnorm(20), z = stats::rnorm(20), w = stats::rnorm(20))
  design <- bt_design(~ x + z + w, data)
  p <- bt_program()
  budget <- bt_r2_budget(p, prior_R2(inclusion = .5), design, c(x = .5, z = .5))
  p$primitive("intercept", prior("point", list(0)))
  p$primitive("w", prior("normal", list(0, 1)), .5)
  beta <- c(p$define("coefficient1"), bt_r2_coefficients(p, budget, "x"), bt_r2_coefficients(p, budget, "z"), "w")
  model <- bt_regression(design, bt_program_code(p), list(), p$priors, p$nulls,
                         gaussian = list(likelihood = bt_gaussian(design, data$x), coefficients = beta, sd = "1"))
  joint <- bt_r2_gate_prior(model, budget, rate = prior("beta", list(2, 2)))
  states <- as.matrix(expand.grid(x = 0:1, z = 0:1, w = 0:1))
  open <- rowSums(states)
  expect_equal(bt_gate_probability(joint, states), beta(2 + open, 5 - open) / beta(2, 2))
  expect_equal(bt_r2_law(model, budget, 1L)(0)$atom, .5)
})

test_that("evidence and contrast laws use the joint prior of the gates", {
  skip_if_not_installed("rjags")
  data <- data.frame(x = c(-1, 1, -1, 1, 0, 2), z = c(1, 1, -1, -1, 1, 0))
  y <- c(.2, 1.1, -.4, .9, .3, 1.5)
  design <- bt_design(~ x + z, data, scale = FALSE)
  joint <- bt_gate_prior(c(x = .5, z = .5), weight = function(open) log(c(1, 2, 3, 0)))
  law <- prior("normal", list(0, .5))
  zero <- prior("point", list(0))
  model <- bt_regression(design, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 1) }", list(y = y),
    stats::setNames(list(law, law, law), design$ids), stats::setNames(list(zero, zero), design$ids[2:3]), gate_prior = joint)
  fit <- bt_fit(model, chains = 2, sample = 3000, burnin = 500, adapt = 500, seed = 1, silent = TRUE)
  expect_false(any(fit$events[, "x"] & fit$events[, "z"]))
  marginal <- function(columns) {
    X <- design$matrix[, columns, drop = FALSE]
    V <- diag(6) + tcrossprod(X) / 4
    -(6 * log(2 * pi) + as.numeric(determinant(V)$modulus) + sum(y * solve(V, y))) / 2
  }
  exact <- log(sum(exp(c(marginal(1), marginal(1:2), marginal(c(1, 3)))) * c(1, 2, 3) / 6))
  bridge <- bt_bridge(fit, seed = 1)
  expect_equal(bridge$n_states_covered, 3)
  expect_lt(abs(bridge$logml - exact), max(.03, 4 * bridge$bridge$mcse_logml))
  # x is open with probability 1/3, z with probability 1/2 and never both.
  difference <- stats::setNames(c(1, -1), design$ids[2:3])
  expect_equal(bt_linear_probability(model, difference, 0, conditional = FALSE)$atom, 1 / 6)
  expect_equal(bt_linear_probability(model, difference, .5, conditional = TRUE)$below, stats::pnorm(1))
})

test_that("evidence covers the configurations that a joint prior admits", {
  skip_if_not_installed("rjags")
  data <- as.data.frame(sapply(1:9, function(j) stats::qnorm(((j * 1:40 * .618) %% 1) * .98 + .01)))
  y <- .4 * data$V1 + sin(1:40)
  design <- bt_design(~ ., data, scale = FALSE)
  joint <- bt_gate_prior(stats::setNames(rep(.5, 9), design$terms[-1]), weight = function(open) ifelse(rowSums(open) < 2, 0, -Inf))
  model <- function(total = NULL) bt_regression(design, character(), list(),
    stats::setNames(c(list(prior("point", list(0))), rep(list(prior("normal", list(0, .5))), 9)), design$ids),
    stats::setNames(rep(list(prior("point", list(0))), 9), design$ids[-1]), gate_prior = if (is.null(total)) joint else total,
    gaussian = list(likelihood = bt_gaussian(design, y), sd = "1"))
  bridge <- bt_bridge(bt_fit(model(), chains = 2, sample = 5000, burnin = 500, adapt = 500, seed = 2, silent = TRUE,
                             samplers = list(gaussian = bt_gaussian_sampler(model()))), seed = 1)
  gain <- vapply(1:9, function(j) -log1p(sum(data[[j]]^2) / 4) / 2 + sum(data[[j]] * y)^2 / (4 + sum(data[[j]]^2)) / 2, 0)
  exact <- log(mean(exp(c(0, gain)))) - 20 * log(2 * pi) - sum(y^2) / 2
  expect_equal(bridge$n_states_declared, 10)
  expect_true(bridge$usable_evidence)
  expect_lt(abs(bridge$logml - exact), .05)

  # A regression does not close its terms with a total gate.
  closing <- bt_gate_prior(stats::setNames(rep(.5, 9), design$terms[-1]), total = "V9")
  expect_error(model(closing), "must own a coordinate that multiplies", class = "bt_error")
})

test_that("the dilution of many terms agrees with enumeration in R", {
  set.seed(3)
  n <- 60
  common <- stats::rnorm(n)
  data <- as.data.frame(lapply(stats::setNames(nm = letters[1:12]), function(id) common + stats::rnorm(n)))
  data$f <- gl(3, 1, n)
  design <- bt_design(~ a + b + c + d + e + f + g + h + i + j + k + l + I(a^2) + a:b + c:f + a:b:c, data)
  terms <- setdiff(unique(design$terms), "intercept")
  weight <- bt_gate_dilution(design$matrix, design$terms, design$sources, terms, power = 1, base = "intercept")
  # The definition: orthonormal columns of each group without the lower terms
  direct <- function(open) {
    own <- design$sources[terms[open]]
    group <- vapply(own, function(s) paste(sort(s), collapse = ":"), "")
    columns <- function(terms) design$matrix[, design$terms %in% c("intercept", terms), drop = FALSE]
    blocks <- lapply(unique(group), function(g) {
      reads <- own[[match(g, group)]]
      lower <- names(own)[vapply(own, function(s) all(s %in% reads) && length(s) < length(reads), NA)]
      base <- columns(lower)
      qr.Q(qr(stats::lm.fit(base, design$matrix[, design$terms %in% names(own)[group == g], drop = FALSE])$residuals))
    })
    as.numeric(determinant(crossprod(do.call(cbind, blocks)))$modulus)
  }
  p <- stats::setNames(rep(.5, length(terms)), terms)
  joint <- bt_gate_prior(p, weight = weight)
  open <- rbind(bt_gate_draws(joint, 30), matrix(stats::runif(30 * length(terms)) < .5, 30))
  value <- apply(open, 1L, direct)
  expect_equal(weight(open), value, tolerance = 1e-8)
  # The table has the odds of these weights, and its sums those of the table
  mass <- bt_gate_probability(joint, open)
  expect_equal(log(mass / mass[1L]), value - value[1L], tolerance = 1e-8)
  expect_equal(sum(joint$probability), 1)
  draws <- bt_gate_draws(joint, 2e4)
  inclusion <- bt_gate_inclusion(joint)
  expect_lt(max(abs(colMeans(draws) - inclusion) / sqrt(inclusion * (1 - inclusion) / 2e4)), 4.5)
  pattern <- matrix(NA_real_, 1L, length(terms), dimnames = list(NULL, terms))
  pattern[, c("a", "a:b")] <- c(1, 0)
  expect_lt(abs(bt_gate_probability(joint, pattern) - mean(draws[, "a"] & !draws[, "a:b"])), .02)
  # Dependent terms have a limit of their own
  data$m <- data$a + data$b
  aliased <- bt_design(~ a + b + c + d + e + g + h + i + j + k + l + m + f, data)
  own <- setdiff(unique(aliased$terms), "intercept")
  expect_error(bt_gate_prior(stats::setNames(rep(.5, 13), own), weight = bt_gate_dilution(aliased$matrix, aliased$terms, aliased$sources, own, 1, base = "intercept")),
               "not linearly dependent", class = "BayesTools_gate_prior_unavailable")
})

test_that("heredity excludes interactions without their lower-order terms", {
  p <- c(a = .5, b = .3, c = .5, ab = .5, abc = .4)
  states <- as.matrix(expand.grid(lapply(p, function(x) 0:1)))
  on <- function(gate) states[, gate] == 1
  independent <- apply(states, 1L, function(z) prod(ifelse(z == 1, p, 1 - p)))
  lower <- list(ab = c("a", "b"), abc = c("ab", "c"))
  allowed <- list(strong = (!on("ab") | on("a") & on("b")) & (!on("abc") | on("ab") & on("c")),
                  weak = (!on("ab") | on("a") | on("b")) & (!on("abc") | on("ab") | on("c")))
  for (type in names(allowed)) {
    prior <- bt_gate_prior(p, weight = bt_gate_heredity(lower, type))
    expected <- independent * allowed[[type]]
    expect_equal(bt_gate_probability(prior, states), expected / sum(expected))
    expect_equal(prior$configurations, sum(allowed[[type]]))
  }
  # the prior of the states that a chain visits needs no copies of the 2^20 cells
  p <- stats::setNames(rep(c(.5, .4), 10), letters[1:20])
  model <- list(gate_prior = bt_gate_prior(p, weight = bt_gate_heredity(list(c = c("a", "b")))), inclusion = p)
  states <- matrix(stats::runif(5000 * 20) < .5, 5000, dimnames = list(NULL, names(p)))
  allowed <- !states[, "c"] | states[, "a"] & states[, "b"]
  expect_equal(.gate_log_mass(model, states),
               ifelse(allowed, drop(states %*% stats::qlogis(p)) + sum(log1p(-p)) - log(1 - .5 * (1 - .5 * .4)), -Inf))
  p <- c(a = .5, b = .3, c = .5, ab = .5, abc = .4)
  states <- as.matrix(expand.grid(lapply(p, function(x) 0:1)))
  # terms of every model
  always <- stats::setNames(list(c("", "b"), "a"), c("ab", ""))
  expect_equal(bt_gate_heredity(always)(states == 1) == 0, unname((!on("ab") | on("b")) & on("a")))
  expect_error(bt_gate_heredity(list("a")), "List the gates", class = "BayesTools_gate_prior_error")
  expect_error(bt_gate_heredity(lower, "some"), "heredity", class = "BayesTools_gate_prior_error")
  expect_error(bt_gate_prior(p[-1], weight = bt_gate_heredity(lower)), "all gates", class = "BayesTools_gate_prior_error")
})

test_that("opposite values of two gates cancel", {
  gates <- bt_gate_prior(c(a = .5, b = .5))
  for (value in c(.5, 1/3, .1, 1e-8, 7e5/3)) {
    expect_equal(bt_gate_sum(gates, c(a = value, b = -value)), data.frame(value = c(-value, 0, value), probability = c(.25, .5, .25)))
  }
  sums <- bt_gate_sum(bt_gate_prior(c(a = .5, b = .5, c = .5)), c(a = .1, b = .2, c = -.3))
  expect_identical(sum(sums$value == 0), 1L)
  expect_equal(sums$probability[sums$value == 0], .25)
  # An offset can cancel as well. Small values stay.
  expect_equal(bt_gate_sum(gates, c(a = 1/3, b = 1e-9), offset = -1/3)$value, c(-1/3, -1/3 + 1e-9, 0, 1e-9))
})
