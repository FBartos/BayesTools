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
    absent = list(bt_r2(concentration = c(concentration, w = 1)), c(x = 1, f = 0)),
    many = list(bt_r2(inclusion = .3, concentration = c(concentration, a = 9, b = 30))),
    slopes = list(bt_r2(inclusion = half, share = prior("point", list(0)))))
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
      if (all(leaves$probability[i] == 0)) next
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

test_that("a fixed total fixes the quantities of some configurations", {
  point <- function(x) prior("point", list(x))
  for (action in c("remove", "redistribute")) for (share in list(point(.3), prior("beta", list(1, 1)))) {
    r2 <- bt_r2(total = point(.4), share = share, gate_action = action, inclusion = .5)
    case <- budget_model(r2, terms = c(x = .5, f = .5))
    leaves <- case$budget$leaves
    states <- as.matrix(expand.grid(rep(list(c(TRUE, FALSE)), 5)))
    colnames(states) <- leaves$id
    set.seed(3)
    # The values of every quantity under the prior in every configuration
    prior <- case$model
    draws <- lapply(seq_len(nrow(states)), function(i) {
      x <- vapply(names(prior$priors), function(id) if (id == "sigma") rep(1, 5) else bt_rng(prior$priors[[id]], 5), numeric(5))
      for (id in colnames(states)[!states[i, ]]) x[, prior$groups[colnames(x)] %in% id | colnames(x) == id] <- 0
      values <- bt_program_values(case$program, x, case$design)
      variance <- vapply(leaves$amount, function(id) values[[id]], numeric(5)) * rep(states[i, ], each = 5)
      list(variance = variance, b = values[[case$coefficients[2]]], b2 = values[[case$coefficients[3]]])
    })
    fixed <- function(f) vapply(draws, function(d) { v <- abs(f(d)); diff(range(v)) < 1e-10 }, NA)
    atoms <- function(...) bt_r2_atoms(case$model, case$budget, states, ...)
    for (i in list(1L, 3L, 4L, c(1L, 4L), 1:5)) {
      expect_identical(unname(atoms(i)), fixed(function(d) rowSums(d$variance[, i, drop = FALSE]) / (1 + rowSums(d$variance))))
    }
    expect_identical(unname(atoms(4L, "sd")), fixed(function(d) d$variance[, 4]))
    # A level that has a varying part of the leaf is fixed only at zero.
    expect_identical(unname(atoms(4L, "sd", shares = list(point(.5)))), unname(atoms(4L, "sd")))
    expect_identical(unname(atoms(4L, "sd", shares = list(prior("beta", list(1, 2))))), unname(!states[, 4]))
    weights <- stats::setNames(1, case$design$ids[2])
    expect_identical(unname(atoms(quantity = "coefficient", weights = weights)), fixed(function(d) d$b))
    weights <- stats::setNames(1, case$design$ids[3])
    expect_identical(unname(atoms(quantity = "coefficient", weights = weights)), fixed(function(d) d$b2))
  }
  case <- budget_model(bt_r2(inclusion = .5), terms = c(x = .5, f = .5))
  states <- rbind(TRUE, c(FALSE, rep(TRUE, 4)))
  colnames(states) <- case$budget$leaves$id
  expect_identical(unname(bt_r2_atoms(case$model, case$budget, states, 1L)), c(FALSE, TRUE))
})

test_that("sparse budgets reach every part of their range", {
  skip_if_not_installed("rjags")
  d <- data.frame(x = rep(c(-1, 1), 10), z = rep(c(-1, -1, 1, 1), 5), g = rep(1:5, each = 4))
  fit <- function(formula, y, r2, blocks = list()) {
    design <- bt_design(formula, d, scale = FALSE)
    p <- bt_program(list(sd = prior("point", list(1))))
    terms <- setdiff(design$terms, "intercept")
    budget <- bt_r2_budget(p, r2, design, stats::setNames(rep(1, length(terms)), terms), blocks)
    beta <- c(p$define("0"), vapply(terms, function(term) bt_r2_coefficients(p, budget, term), ""))
    p$primitive("intercept", prior("point", list(0)))
    gaussian <- list(coefficients = beta, sd = "1", likelihood = bt_gaussian(design, y, random = if (length(blocks))
      list(g = list(Z = matrix(d$x), group = d$g)) else list()))
    if (length(blocks)) gaussian$loadings <- list(g = matrix(p$define(paste0("sqrt(", budget$leaves$variance[2], ")"))))
    model <- bt_regression(design, bt_program_code(p), list(), p$priors, gaussian = gaussian)
    sampler <- bt_gaussian_sampler(model, budget = bt_r2_sampler(model, budget))
    out <- bt_fit(model, chains = 2, sample = 10000, burnin = 1000, adapt = 1000, seed = 1, silent = TRUE, samplers = list(gaussian = sampler))
    values <- bt_program_values(p, as.matrix(out$population), design)
    list(total = as.matrix(out$population)[, "budgetTotal"], shares = vapply(budget$leaves$share, function(id) values[[id]], numeric(20000)))
  }
  error <- function(x) apply(rowsum(as.matrix(x), rep(1:40, each = 500)) / 500, 2, stats::sd) / sqrt(40)

  # A strong signal needs totals near one.
  sparse <- prior("beta", list(.4, .4))
  r <- fit(~ x, 2 * d$x, bt_r2(total = sparse))$total
  logit <- seq(-20, 20, .001)
  b <- exp(logit / 2)
  height <- exp(.4 * logit - .8 * log1p(exp(logit))) * (exp(-10 * (b - 2)^2) + exp(-10 * (b + 2)^2))
  exact <- c(sum(stats::plogis(logit) * height), sum(height[logit > 1])) / sum(height)
  values <- cbind(r, r > stats::plogis(1))
  expect_lt(max(abs(colMeans(values) - exact) / error(values)), 4.5)

  # Without a signal the shares keep their prior.
  for (case in list(fit(~ x + z, 0 * d$x, bt_r2(concentration = .1)),
                    fit(~ x, 0 * d$x, bt_r2(share = prior("beta", list(.3, .3))), list(g = "x")))) {
    expect_equal(rowSums(case$shares), rep(1, 20000))
    expect_gt(min(case$shares), 0)
  }
  shares <- fit(~ x + z, 0 * d$x, bt_r2(concentration = .1))$shares[, 1]
  values <- cbind(shares, (shares - .5)^2, shares < .01)
  exact <- c(.5, .25 / 1.2, stats::pbeta(.01, .1, .1))
  expect_lt(max(abs(colMeans(values) - exact) / error(values)), 4.5)
})

test_that("a coordinate that never moves is found on its sampling scale", {
  skip_if_not_installed("rjags")
  design <- bt_design(~ x, data.frame(x = c(-1, 0, 1)))
  model <- bt_model("model { y ~ dnorm(mu, 1) }", list(y = 1), list(mu = prior("normal", list(0, 1)), share = prior("beta", list(.3, .3))))
  fit <- bt_fit(model, chains = 2, sample = 200, burnin = 100, adapt = 100, seed = 1, silent = TRUE)
  frozen <- function(nodes) {
    execution <- fit$execution
    execution$chains <- lapply(execution$chains, function(chain) { chain[, nodes] <- .4; chain })
    bt_frozen(.bind_fit(fit$model, execution, 1L))
  }
  expect_length(bt_frozen(fit), 0)
  expect_identical(frozen(model$bindings[["mu"]]), "mu")
  expect_length(frozen(model$bindings[["share"]]), 0)
  expect_identical(frozen(model$logit_nodes[["share"]]), "share")
})

test_that("tiny coordinates and shares are not zeros", {
  design <- bt_design(~ x + z, data.frame(x = c(-1, 1, -1, 1), z = c(-1, -1, 1, 1)), scale = FALSE)
  p <- bt_program()
  budget <- bt_r2_budget(p, bt_r2(concentration = .25, inclusion = .5, gate_action = "redistribute"), design, c(x = .5, z = .5))
  coefficients <- c(bt_r2_coefficients(p, budget, "x"), bt_r2_coefficients(p, budget, "z"))
  env <- list2env(list(coefficient2 = c(1e-9, 1, 0, 0), coefficient3 = c(1, 0, 1, 0), budgetTotal = .5, amount1 = c(1, 1e-20, 1, 1), amount2 = 1),
                  parent = baseenv())
  # The comparison of JAGS has this tolerance.
  env$equals <- function(x, y) as.numeric(abs(x - y) <= 16 * .Machine$double.eps)
  for (id in names(p$expressions)) env[[id]] <- eval(p$expressions[[id]], env)
  expect_equal(unname(vapply(coefficients, function(id) env[[id]], numeric(4))), cbind(c(sqrt(.5), 1, 0, 0), c(sqrt(.5), 0, 1, 0)))
})

test_that("the compiled budget joins the sampler", {
  skip_if_not_installed("rjags")
  # With small concentrations the open leaves can have a tiny share.
  for (action in c("remove", "redistribute")) {
    case <- budget_model(bt_r2(concentration = if (action == "remove") 1 else .25, inclusion = list(x = .5, "x | g" = .5, "1 | h" = .5),
                               gate_action = action), terms = c(x = .5, f = 1))
    expect_error(bt_r2_sampler(case$model, case$budget), "several terms share", class = "BayesTools_sampler_declaration_error")
    parts <- bt_r2_sampler(case$model, case$budget, list(NULL, NULL, 1L, 2L, 1L))
    expect_same_posterior(case$model, bt_gaussian_sampler(case$model, budget = parts, sd = "sigma",
                                                          coefficients = stats::setNames(list(1), case$design$ids[1])))
  }
})

test_that("budgets with normal and Laplace coefficients join the sampler", {
  skip_if_not_installed("rjags")
  # Two orthogonal predictors, for which the coefficients integrate in closed
  # form given the residual SD and the two parts of the budget.
  d <- data.frame(x = rep(c(-1, 1), 12), z = rep(c(-1, -1, 1, 1), 6))
  set.seed(5)
  y <- .35 * d$x + .2 * d$z + stats::rnorm(24)
  design <- bt_design(~ x + z, d, scale = FALSE)
  estimate <- colMeans(y * d)
  square <- sum((y - mean(y))^2) - 24 * sum(estimate^2)
  middle <- function(from, to, n) from + (seq_len(n) - .5) * (to - from) / n
  at <- expand.grid(s = exp(middle(-1.2, 1.2, 60)), r = middle(0, 1, 200), share = stats::qbeta(middle(0, 1, 100), .8, .6))
  marginal <- function(b, sd, kernel) {   # b ~ N(beta, s^2/24), beta with prior SD 'sd'
    e <- at$s / sqrt(24)
    if (kernel == "normal") return(stats::dnorm(b, 0, sqrt(e^2 + sd^2), log = TRUE))
    c <- sd / sqrt(2)
    part <- function(b) e^2 / (2 * c^2) + b / c + stats::pnorm(-b / e - e / c, log.p = TRUE)
    log(exp(part(b)) + exp(part(-b))) - log(2 * c)
  }
  # Given the data, b has the mean estimate + e^2 d log(marginal) / d estimate.
  slope <- function(sd, kernel) {
    estimate[[2]] + at$s^2 / 24 * (marginal(estimate[[2]] + 1e-4, sd, kernel) - marginal(estimate[[2]] - 1e-4, sd, kernel)) / 2e-4
  }
  # 'z' is the coefficient of the second predictor.
  values <- function(s, r, share, open, z) cbind(log(s), log(s)^2, r, r^2, share, share^2, r * share, open, open * r, z)
  for (kernel in c("normal", "laplace")) for (action in c("none", "remove", "redistribute")) {
    p <- bt_program(list(sigma = prior("lognormal", list(0, .5))))
    r2 <- if (action == "none") bt_r2(concentration = c(x = .8, z = .6), kernel = kernel) else
      bt_r2(concentration = c(x = .8, z = .6), kernel = kernel, inclusion = list(x = .4), gate_action = action)
    budget <- bt_r2_budget(p, r2, design, c(x = if (action == "none") 1 else .4, z = 1))
    p$primitive("intercept", prior("normal", list(0, 1)))
    coefficients <- c(p$define("coefficient1"), bt_r2_coefficients(p, budget, "x", "sigma"), bt_r2_coefficients(p, budget, "z", "sigma"))
    model <- bt_regression(design, bt_program_code(p), list(), p$priors, p$nulls,
                           gaussian = list(coefficients = coefficients, sd = "sigma", likelihood = bt_gaussian(design, y)))
    joint <- bt_gaussian_sampler(model, budget = bt_r2_sampler(model, budget), sd = "sigma",
                                 coefficients = stats::setNames(list(1), design$ids[1]))
    expect_length(joint$plan$normal$columns$column, 3L)
    fit <- bt_fit(model, chains = 2, sample = 20000, burnin = 500, adapt = 500, seed = 7, silent = TRUE,
                  samplers = list(gates = TRUE, blocks = TRUE, gaussian = joint))
    draws <- as.matrix(fit$population)
    program <- bt_program_values(p, draws, design)
    f <- at$r / (1 - at$r)
    fz <- function(open) at$s * sqrt(f * if (!open && action == "redistribute") 1 else 1 - at$share)
    height <- lapply(c(TRUE, FALSE), function(open) {
      stats::dnorm(log(at$s), 0, .5, log = TRUE) - 21 * log(at$s) - square / (2 * at$s^2) +
        stats::dnorm(mean(y), 0, sqrt(1 + at$s^2 / 24), log = TRUE) +
        marginal(estimate[[1]], if (open) at$s * sqrt(f * at$share) else 0 * at$s, if (open) kernel else "normal") +
        marginal(estimate[[2]], fz(open), kernel) +
        if (action == "none") log(open) else log(if (open) .4 else .6)
    })
    weight <- lapply(height, function(h) exp(h - max(unlist(height))))
    exact <- (colSums(weight[[1]] * values(at$s, at$r, at$share, 1, slope(fz(TRUE), kernel))) +
                colSums(weight[[2]] * values(at$s, at$r, at$share, 0, slope(fz(FALSE), kernel)))) / sum(unlist(weight))
    open <- if (action == "none") rep(1, nrow(draws)) else fit$events[, "x"] * 1
    x <- values(draws[, "sigma"], draws[, "budgetTotal"], program[[budget$fractions$x]], open, program[[coefficients[3]]])
    batch <- rowsum(unname(x), rep(1:40, each = 1000)) / 1000
    expect_lt(max(abs(colMeans(x) - exact) / (apply(batch, 2, stats::sd) / sqrt(40) + 2e-4)), 4.5, label = paste(kernel, action))
  }
  # A factor and a sparse allocation against separate updates
  for (kernel in c("normal", "laplace")) {
    case <- budget_model(bt_r2(kernel = kernel, concentration = .4, inclusion = list(f = .5)), FALSE, c(x = 1, f = .5))
    parts <- bt_r2_sampler(case$model, case$budget)
    declare <- function(parts) bt_gaussian_sampler(case$model, budget = parts, sd = "sigma", coefficients = stats::setNames(list(1), case$design$ids[1]))
    expect_same_posterior(case$model, declare(parts))
    # The declaration, not the name of a coordinate, states its design column.
    parts$units[[1L]]$columns <- 3L
    parts$units[[2L]]$columns <- 2L
    expect_identical(declare(parts)$plan$normal$columns$column, c(1L, 3L, 2L, 4L))
  }
  # So that another coefficient keeps the residual SD that it depends on.
  p <- bt_program(list(sigma = prior("lognormal", list(0, .5)), intercept = prior("normal", list(0, 1)), x = prior("point", list(0)),
                       z = prior("normal", list(0, 1)), r2 = prior("beta", list(1, 1)), a = prior("normal", list(0, 1))))
  model <- bt_regression(design, bt_program_code(p), list(), p$priors, gaussian = list(
    likelihood = bt_gaussian(design, y),
    coefficients = c("coefficient1", p$define("sigma * sqrt(r2 / (1 - r2)) * coefficient3"), p$define("sigma * a"))))
  joint <- bt_gaussian_sampler(model, coefficients = stats::setNames(list(1), design$ids[1]), sd = "sigma", program = p, budget = list(
    r2 = "r2", parts = character(), units = list(list(coefficients = design$ids[3], columns = 2L, map = matrix(1), kernel = TRUE))))
  expect_identical(joint$coefficients, design$ids[1])
  expect_identical(joint$plan$sd, 0L)
  expect_s3_class(bt_fit(model, chains = 1, sample = 50, burnin = 0, adapt = 0, seed = 1, silent = TRUE, samplers = list(gaussian = joint)), "bt_fit")
  # Binomial data, for which half of the updates start from an approximation.
  # The gates exclude the model with both terms, one of which has two parts.
  d$f <- factor(rep(c("a", "b", "c"), each = 8))
  design <- bt_design(~ x + f, d, scale = FALSE)
  trials <- rep(c(2, 5, 9), 8)
  successes <- stats::rbinom(24, trials, stats::plogis(-1 + .6 * d$x))
  for (kernel in c("exact", "laplace")) {
    p <- bt_program()
    budget <- bt_r2_budget(p, bt_r2(kernel = kernel, inclusion = .5, gate_action = "redistribute"), design, c(x = .5, f = .5))
    p$primitive("intercept", prior("normal", list(0, 2)))
    coefficients <- c(p$define("coefficient1"), bt_r2_coefficients(p, budget, "x"), bt_r2_coefficients(p, budget, "f"))
    gates <- bt_gate_prior(c(x = .5, f = .5), weight = function(open) log(c(.2, .3, .5, 0)[1 + open %*% 1:2]))
    model <- bt_regression(design, bt_program_code(p), list(), p$priors, p$nulls, gate_prior = gates,
      gaussian = list(likelihood = bt_binomial(design, successes, trials), coefficients = coefficients, effects = character(),
        replay = sprintf("for (i in 1:N) { y[i] ~ dbin(ilogit(%s * X[i,1] + %s * X[i,2] + %s * X[i,3] + %s * X[i,4]), trials[i]) }",
                         coefficients[1], coefficients[2], coefficients[3], coefficients[4]), replay_data = list(y = successes, trials = trials)))
    expect_same_posterior(model, bt_gaussian_sampler(model, budget = bt_r2_sampler(model, budget),
                                                     coefficients = stats::setNames(list(1), design$ids[1])))
  }
})

test_that("realized shares describe the parts of a budget that can be present", {
  design <- bt_design(~ x, data.frame(x = c(-1, 0, 1, 2)), scale = FALSE)
  realize <- function(...) {
    p <- bt_program()
    budget <- bt_r2_budget(p, bt_r2(...), design, c(x = 1), list(g = "x", h = "x"))
    set.seed(5)
    draws <- vapply(p$priors, bt_rng, numeric(8), n = 8)
    events <- draws[, names(p$events), drop = FALSE] > 0
    events[] <- stats::runif(length(events)) < .5
    draws[, colnames(events)] <- draws[, colnames(events)] * events
    result <- function(i) bt_r2_draws(budget, bt_program_values(p, draws[i, , drop = FALSE]), events[i, , drop = FALSE])
    all <- result(1:8)
    # A single draw gives the row of all draws.
    for (i in 1:8) expect_equal(result(i), lapply(all, function(x) if (is.matrix(x)) x[i, , drop = FALSE] else x[i]))
    all
  }
  for (action in c("remove", "redistribute")) {
    out <- realize(inclusion = list("x | g" = .5, "x | h" = .5), gate_action = action)
    expect_identical(colnames(out$weights), c("x: g", "x: h"))
    expect_equal(rowSums(out$weights), ifelse(rowSums(out$variance[, -1]) > 0, 1, NA))
    expect_equal(out$fixed_share[, "x"], out$variance[, 1] / rowSums(out$variance))
  }
  # Without a second random part, or without either part
  out <- realize(inclusion = list("x | h" = 0))
  expect_null(out$weights)
  expect_true(all(out$fixed_share < 1))
  out <- realize(inclusion = list("x | g" = 0, "x | h" = 0))
  expect_null(out$fixed_share)
  out <- realize(share = prior("point", list(1)))
  expect_null(out$weights)
  expect_null(out$fixed_share)
  expect_identical(unname(out$included[, "x"]), rep(TRUE, 8))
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
