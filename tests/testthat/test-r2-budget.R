# y ~ x + f + (1 + x | g) + (1 | h) with a budget over all terms
budget_model <- function(r2, random = TRUE, terms = c(x = .6, f = .5)) {
  set.seed(1)
  data <- data.frame(x = stats::rnorm(60), f = factor(rep_len(c("a", "b", "c"), 60)))
  g <- rep(1:10, 6)
  h <- rep(1:5, each = 12)
  y <- .5 * data$x + stats::rnorm(10, 0, .7)[g] + stats::rnorm(60)
  design <- bt_design(~ x + f, data)
  p <- bt_program(list(sigma = prior("lognormal", list(0, 1))))
  budget <- bt_r2_budget(p, r2, design, terms,
                         if (random) list(g = c("random_intercept", "x"), h = "random_intercept") else list())
  p$primitive("intercept", prior("normal", list(0, 2)))
  coefficients <- c(p$define("coefficient1"), unlist(lapply(names(terms), function(term) bt_r2_coefficients(p, budget, term, "sigma"))))
  groups <- list(g = list(Z = design$matrix[, 1:2], group = g), h = list(Z = design$matrix[, 1, drop = FALSE], group = h))
  gaussian <- list(coefficients = coefficients, sd = "sigma")
  sd <- character()
  if (random) {
    # The variance of a random slope is relative to the mean square of x.
    moment <- c(1, mean(design$matrix[, 2]^2), 1)
    sd <- vapply(1:3, function(i) p$define(sprintf("sqrt(%s / %.17g)", budget$leaves$variance[!is.na(budget$leaves$block)][i], moment[i])), "")
    zero <- p$define("0")
    gaussian$loadings <- list(g = matrix(c(sd[1], zero, zero, sd[2]), 2), h = matrix(sd[3]))
  }
  gaussian$likelihood <- bt_gaussian(design, y, random = if (random) groups else list())
  bind <- function(joint = NULL) bt_regression(design, bt_program_code(p), list(), p$priors, p$nulls, gaussian = gaussian, gate_prior = joint)
  model <- bind()
  joint <- bt_r2_gate_prior(model, budget)
  if (!is.null(joint)) model <- bind(joint)
  list(model = model, budget = budget, program = p, design = design, coefficients = coefficients, sd = sd,
       moment = if (random) moment)
}

# Independent prior draws of all coordinates and the quantities that follow
budget_draws <- function(case, n) {
  model <- case$model
  x <- vapply(names(model$priors), function(id) if (id == "sigma") rep(1, n) else bt_rng(model$priors[[id]], n), numeric(n))
  open <- if (length(model$gates)) bt_gate_draws(model$gate_prior, n)
  for (id in colnames(open)) x[!open[, id], model$groups[colnames(x)] %in% id | colnames(x) == id] <- 0
  states <- bt_r2_states(case$budget, if (is.null(open)) matrix(TRUE, n, 0) else open)
  list(values = bt_program_values(case$program, x, case$design), states = states)
}

test_that("a program gives the same quantities to JAGS and to R", {
  p <- bt_program()
  p$primitive("a", prior("normal", list(0, 1)), .3, "label")
  p$primitive("never", prior("normal", list(0, 1)), 0)
  sticks <- p$partition(c("x", "z", "w"), c(1, 2, 3), "stick")
  amounts <- p$partition(c("x", "z"), c(1, 2), "amount", amounts = TRUE)
  total <- p$define("a * equals(a, 2)")
  expect_identical(p$events, c(a = "label"))
  expect_identical(names(p$nulls), "a")
  expect_identical(p$priors$never$distribution, "point")
  expect_equal(p$priors$stick1$parameters, list(alpha = 1, beta = 5))
  expect_equal(unlist(lapply(p$priors[c("amount1", "amount2")], function(law) law$parameters$shape), use.names = FALSE), 1:2)
  draws <- cbind(a = c(2, 3), stick1 = .5, stick2 = .2, amount1 = 1, amount2 = c(1, 3))
  values <- bt_program_values(p, draws)
  at <- function(ids) unname(vapply(ids, function(id) values[[id]], numeric(2)))
  expect_equal(at(sticks), matrix(c(.5, .1, .4), 2, 3, byrow = TRUE))
  expect_equal(at(amounts), cbind(c(.5, .25), c(.5, .75)))
  expect_equal(values[[total]], c(2, 0))
  expect_identical(bt_program_code(p)[[total]], paste(total, "<- a * equals(a, 2)"))
  bad <- "BayesTools_program_error"
  expect_error(p$primitive("a", prior("normal", list(0, 1))), "Duplicate", class = bad)
  expect_error(p$partition("x", 0, "s"), "positive concentration", class = bad)
  p$define("log(a - 5)")
  expect_error(suppressWarnings(bt_program_values(p, draws)), "Nonfinite", class = bad)
})

test_that("the prior laws of a budget describe its compiled quantities", {
  n <- 1e5
  close <- function(values, law) {
    at <- stats::quantile(values[values != 0], c(.15, .5, .9), names = FALSE)
    below <- vapply(at, function(q) mean(values < q), 0)
    expect_lt(max(abs(law(at)$below - below) / sqrt(below * (1 - below) / length(values))), 4.5)
    expect_equal(law(0)$atom, mean(values == 0), tolerance = .03)
  }
  concentration <- c(x = 1, f = 2, random_intercept = .5)
  half <- list(x = .6, "x | g" = .4, "1 | h" = .7)
  cases <- list(
    fixed = list(bt_r2(share = prior("beta", list(2, 1), list(.1, .9))), c(x = 1, f = 1)),
    remove = list(bt_r2(inclusion = half, concentration = concentration)),
    total = list(bt_r2(inclusion = .5, total_inclusion = .8)),
    redistribute = list(bt_r2(inclusion = half, concentration = concentration, gate_action = "redistribute")),
    absent = list(bt_r2(concentration = c(concentration, w = 1)), c(x = 1, f = 0)))
  for (case in cases) {
    case <- do.call(budget_model, if (length(case) > 1) list(case[[1]], terms = case[[2]]) else case)
    set.seed(2)
    draws <- budget_draws(case, n)
    leaves <- case$budget$leaves
    law <- function(...) bt_r2_law(case$model, case$budget, ...)
    variance <- vapply(leaves$amount, function(id) draws$values[[id]], numeric(n)) * draws$states
    explained <- rowSums(variance)
    row <- function(...) match(c(...), leaves$label)
    for (i in list(row("x"), row("1 | g"), row("x | g"), row("x", "x | g"), row("1 | g", "1 | h"), seq_len(nrow(leaves)))) {
      close(rowSums(variance[, i, drop = FALSE]) / (1 + explained), law(i))
    }
    # The gates act on the SDs and the coefficients of the model.
    for (i in 1:3) {
      close(draws$values[[case$sd[i]]], law(row(c("1 | g", "x | g", "1 | h")[i]), "sd", scale = 1 / sqrt(case$moment[i])))
    }
    if (leaves$probability[row("f")] > 0) {
      contrast <- stats::setNames(c(.7, -1.3), case$design$ids[3:4])
      b <- drop(vapply(case$coefficients[3:4], function(id) draws$values[[id]], numeric(n)) %*% contrast)
      close(b, law(quantity = "coefficient", weights = contrast))
      open <- b != 0
      at <- stats::quantile(b[open], c(.2, .8), names = FALSE)
      expect_equal(law(quantity = "coefficient", weights = contrast, conditional = TRUE)(at)$below, c(.2, .8), tolerance = .03)
    }
  }
})

test_that("the compiled budget joins the sampler", {
  skip_if_not_installed("rjags")
  laplace <- budget_model(bt_r2(kernel = "laplace"), FALSE, c(x = 1, f = 1))
  expect_null(bt_r2_sampler(laplace$model, laplace$budget))
  for (action in c("remove", "redistribute")) {
    case <- budget_model(bt_r2(inclusion = list(x = .5, "x | g" = .5, "1 | h" = .5), gate_action = action), terms = c(x = .5, f = 1))
    parts <- bt_r2_sampler(case$model, case$budget, list(NULL, NULL, 1L, 3L, 4L))
    expect_same_posterior(case$model, bt_gaussian_sampler(case$model, budget = parts, sd = "sigma",
                                                          coefficients = stats::setNames(list(1), case$design$ids[1])))
  }
})

test_that("a budget refuses what it cannot represent", {
  data <- data.frame(x = c(-1, 0, 1, 2), z = c(-2, 0, 2, 4), one = 1)
  design <- bt_design(~ x + z, data, scale = FALSE)
  budget <- function(r2 = bt_r2(), terms = c(x = 1, z = 1), ...) bt_r2_budget(bt_program(), r2, design, terms, ...)
  bad <- "BayesTools_r2_error"
  none <- "BayesTools_r2_unavailable"
  expect_error(budget(terms = c(w = 1)), "each term of the design", class = bad)
  expect_error(budget(bt_r2(concentration = c(x = 1))), "every variance unit", class = bad)
  expect_error(budget(bt_r2(inclusion = list(w = .5))), "Its terms are x, z.", class = bad)
  expect_error(budget(bt_r2(kernel = "normal"), blocks = list(g = "x")), "exact term kernel", class = none)
  expect_error(budget(bt_r2(kernel = "normal", concentration = c(x = 1, z = 1, w = 1))), "exact term kernel", class = none)
  expect_error(budget(terms = numeric()), "No terms", class = bad)
  case <- budget_model(bt_r2(), terms = c(x = 1, f = 0))
  law <- function(...) bt_r2_law(case$model, case$budget, ...)
  ids <- case$design$ids
  expect_error(law(2L), "excluded", class = none)
  expect_error(law(quantity = "coefficient", weights = stats::setNames(1, ids[3])), "excluded", class = none)
  expect_error(law(quantity = "coefficient", weights = stats::setNames(c(1, 1), ids[2:3])), "no common share", class = none)
  expect_error(law(quantity = "coefficient", weights = c(w = 1)), "no common share", class = none)
  expect_error(law(c(1L, 3L)), "one term or the whole", class = none)
  expect_equal(bt_gate_mean(prior("beta", list(2, 6))), .25, tolerance = 1e-6)
  expect_error(bt_gate_mean(2), class = "BayesTools_invalid_law")
})
