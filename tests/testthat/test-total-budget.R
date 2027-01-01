# Thirteen trials with two predictors, one of them a factor
split_data <- data.frame(
  y = c(-.89, -1.59, -1.35, -1.44, -.22, -.79, -1.62, .01, -.47, -1.37, -.34, .45, -.02),
  v = c(.326, .195, .415, .020, .051, .007, .223, .004, .056, .073, .012, .533, .071),
  x = c(1.02, 1.99, .79, .59, -1.4, .79, -1.0, -1.4, -.45, .59, -1.07, -.03, .1),
  f = factor(c("a", "a", "a", "b", "b", "b", "c", "c", "c", "a", "b", "c", "b"))
)
split_model <- function(formula, r2 = prior_R2(), terms = NULL, total_inclusion = 1, data = split_data, observed = TRUE,
                        total = prior("normal", list(0, .5), list(0, Inf)),
                        intercept = prior("normal", list(0, 1)), null = NULL) {
  design <- bt_design(formula, data, contrast = "orthonormal", center = "columns")
  if (!is.null(terms)) r2$inclusion <- as.list(terms)
  budget <- bt_total_budget(design, r2, total, total_inclusion = total_inclusion)
  likelihood <- if (observed) "for(i in 1:N){ y[i] ~ dnorm(eta[i], 1 / (v[i] + tau^2)) }" else "zero ~ dnorm(eta[1], 1.0E-12)"
  model <- bt_regression(design, likelihood, if (observed) list(y = data$y, v = data$v) else list(zero = 0),
                         list(intercept = intercept), if (is.null(null)) list() else list(intercept = null), budget = budget)
  # Coefficients by the names of their terms
  id <- function(term) design$ids[design$terms == term]
  list(model = model, budget = budget, design = design, id = id)
}
split_fit <- function(case, sample = 4000) bt_fit(case$model, chains = 4, burnin = 500, sample = sample, adapt = 500, seed = 1, silent = TRUE)

# The marginal likelihood of rows of slopes and residual SDs without the intercept
split_likelihood <- function(b, tau, X, data = split_data) {
  w <- 1 / outer(tau^2, data$v, "+")
  r <- matrix(data$y, length(tau), nrow(data), byrow = TRUE) - b %*% t(X)
  precision <- rowSums(w) + 1
  .5 * (rowSums(log(w)) - log(precision) - rowSums(w * r^2) + rowSums(w * r)^2 / precision)
}
split_grid <- function(n) (seq_len(n) - .5) / n

test_that("one predictor and the residual divide the total heterogeneity", {
  case <- split_model(~ x)
  draws <- as.matrix(bt_samples(split_fit(case)$population))
  X <- case$design$matrix[, case$id("x"), drop = FALSE]
  grid <- expand.grid(total = stats::qnorm(.5 + split_grid(200) / 2) * .5, share = split_grid(200), sign = c(-1, 1))
  b <- grid$sign * grid$total * sqrt(grid$share / mean(X^2))
  tau <- grid$total * sqrt(1 - grid$share)
  weight <- exp(split_likelihood(cbind(b), tau, X))
  exact <- vapply(list(b, b^2, tau, tau^2, grid$total, grid$share), stats::weighted.mean, 0, w = weight)
  own <- bt_total_budget_draws(case$budget, draws)
  sampled <- cbind(draws[, case$id("x")], draws[, case$id("x")]^2, draws[, "tau"], draws[, "tau"]^2, own$total, own$R2)
  expect_lt(max(abs(colMeans(sampled) - exact) / apply(sampled, 2, stats::sd)), .05)
})

test_that("inclusion follows the marginal likelihoods for all destinations of an excluded share", {
  data <- split_data
  data$z <- c(-1, 1, 0, 1, -1, 0, 1, -1, 1, 0, -1, 0, 0)
  for (action in c("absorb", "redistribute", "remove")) {
    case <- split_model(~ x + z, prior_R2(gate_action = action), c(x = .5, z = .5), .5, data)
    fit <- split_fit(case)
    X <- case$design$matrix[, c(case$id("x"), case$id("z"))]
    m <- colMeans(X^2)
    g <- expand.grid(total = stats::qnorm(.5 + split_grid(40) / 2) * .5, share = split_grid(40), part = split_grid(40), s1 = c(-1, 1), s2 = c(-1, 1))
    evidence <- function(open) {
      part <- cbind(g$part, 1 - g$part) * rep(open, each = nrow(g))
      if (action == "redistribute" && any(open > 0)) part <- part / rowSums(part)
      value <- split_likelihood(cbind(g$s1, g$s2) * g$total * sqrt(g$share * part) / rep(sqrt(m), each = nrow(g)),
                                g$total * sqrt(1 - g$share * if (action == "remove") 1 else rowSums(part)), X, data)
      mean(exp(value))
    }
    p <- c(4 * exp(split_likelihood(matrix(0, 1, 2), 0, X, data)), evidence(c(0, 0)), evidence(c(1, 0)), evidence(c(0, 1)), evidence(c(1, 1)))
    p <- p / sum(p)
    expect_lt(max(abs(colMeans(fit$events)[c("x", "z", "tau")] - c(p[3] + p[5], p[4] + p[5], 1 - p[1]))), .025)
    # A closed total closes the effects.
    draws <- as.matrix(bt_samples(fit$population))
    expect_identical(unname(draws[, case$id("x")] != 0), unname(fit$events[, "x"]))
    expect_identical(unname(draws[, "tau"] != 0), unname(fit$events[, "tau"]))
  }
})

test_that("the graph, the prior draws and the prior laws agree", {
  case <- split_model(~ x + f, prior_R2(prior("beta", list(2, 3)), concentration = c(x = 2, f = .7)), observed = FALSE)
  ids <- case$design$ids
  graph <- as.matrix(bt_samples(split_fit(case, 10000)$population))
  prior <- bt_with_seed(1, bt_prior_draws(case$model, 40000))
  x <- case$id("x")
  contrasts <- list(stats::setNames(1, x), stats::setNames(c(1, 0), ids[3:4]), stats::setNames(c(.3, -1), ids[3:4]), c(tau = 1),
                    stats::setNames(c(1, -.5), c(x, "tau")), stats::setNames(c(1, -.7), ids[1:2]))
  for (w in contrasts) {
    a <- drop(graph[, names(w), drop = FALSE] %*% w)
    b <- drop(prior$values[, names(w), drop = FALSE] %*% w)
    at <- stats::quantile(b, c(.1, .3, .6, .9))
    law <- bt_linear_density(case$model, w, at)
    expect_lt(max(abs(vapply(at, function(x) mean(a < x), 0) - law$below)), .025)
    expect_lt(max(abs(law$below - c(.1, .3, .6, .9))), .01)
    expect_equal(law$below + law$above, rep(1, 4))
    step <- 1e-3
    near <- bt_linear_density(case$model, w, c(at - step, at + step))$below
    expect_lt(max(abs((near[5:8] - near[1:4]) / (2 * step) / law$density - 1)), .02)
    cells <- bt_linear_partition(case$model, w, unname(at))
    expect_equal(cells[c(1, 3, 5, 7, 9)], unname(diff(c(0, law$below, 1))))
  }
  # Zero is the origin of the multiples unless another coordinate moves it.
  expect_identical(bt_linear_probability(case$model, stats::setNames(1, case$id("x")), 0)$density, NA_real_)
  expect_true(is.finite(bt_linear_probability(case$model, stats::setNames(c(1, 1), case$design$ids[1:2]), 0)$density))
})

test_that("removed shares leave the other priors as they are and reduce the total", {
  r2 <- function(action) prior_R2(prior("beta", list(2, 3)), concentration = c(x = 2, f = .7), gate_action = action)
  half <- c(x = .5, f = .5)
  case <- split_model(~ x + f, r2("remove"), half, .8, observed = FALSE)
  graph <- split_fit(case, 10000)
  draws <- as.matrix(bt_samples(graph$population))
  open <- graph$events[, "tau"]
  some <- open & (graph$events[, "x"] | graph$events[, "f"])
  own <- bt_total_budget_draws(case$budget, draws)
  laws <- list(list(bt_total_budget_total(case$budget), own$total[open]), list(bt_total_budget_share(case$budget), own$R2[some]),
               list(case$model$priors$tau, draws[open, "tau"]))
  for (part in laws) {
    law <- part[[1L]]
    at <- bt_quantile(law, c(.1, .3, .6, .9))
    expect_lt(max(abs(vapply(at, function(x) mean(part[[2L]] < x), 0) - c(.1, .3, .6, .9))), .02)
    step <- 1e-3
    slope <- (bt_cdf(law, at + step) - bt_cdf(law, at - step)) / (2 * step)
    expect_equal(slope, exp(bt_log_density(law, at)), tolerance = .02)
  }
  # The residual and an included term have the priors of the model with all terms.
  whole <- split_model(~ x + f, r2("absorb"), observed = FALSE)
  at <- c(.05, .2, .4)
  for (id in c(case$id("x"), "tau")) {
    w <- stats::setNames(1, id)
    expect_equal(bt_linear_density(case$model, w, at, conditional = TRUE)$density, bt_linear_density(whole$model, w, at)$density, tolerance = .02)
  }
  # The total is the declared one without an optional term.
  expect_identical(bt_total_budget_total(whole$budget), whole$budget$total)
  expect_identical(bt_total_budget_total(split_model(~ x + f, r2("absorb"), half)$budget), whole$budget$total)
  expect_match(bt_law_info(bt_total_budget_total(case$budget))$label, "without the shares of excluded terms")
})

test_that("inclusion gives the priors atoms at zero", {
  case <- split_model(~ x + f, terms = c(x = .5, f = .4), total_inclusion = .8, observed = FALSE)
  all <- bt_linear_probability(case$model, stats::setNames(1, case$id("x")), 0, conditional = FALSE)
  expect_lt(abs(all$atom - (1 - .5 * .8)), .01)
  expect_identical(bt_linear_probability(case$model, stats::setNames(1, case$id("x")), 0)$atom, 0)
  parts <- bt_linear_partition(case$model, c(tau = 1), .2, FALSE, separate_atoms = TRUE)
  expect_equal(sum(parts$continuous) + parts$atoms[[1]]$probability, 1)
  expect_lt(abs(parts$atoms[[1]]$probability - .2), .01)
  sum <- bt_linear_probability(case$model, stats::setNames(c(1, 1), case$design$ids[1:2]), 0, conditional = FALSE)
  expect_true(is.finite(sum$density) && sum$atom == 0)
})

test_that("the joint density of the coefficients and the residual is normalized", {
  case <- split_model(~ x + f, prior_R2(prior("beta", list(2, 3)), concentration = c(x = 2, f = .7)))
  # The mean of q / p over draws from p is one for any density q.
  set.seed(1)
  draws <- bt_prior_draws(case$model, 200000, case$budget$ids)$values
  sds <- c(.15, .2, .2, .25)
  q <- rowSums(vapply(1:4, function(j) stats::dnorm(draws[, j], 0, sds[j], log = TRUE), numeric(nrow(draws)))) + log(2)
  ratio <- exp(q - bt_total_budget_density(case$budget, draws))
  expect_lt(abs(mean(ratio) - 1), 5 * stats::sd(ratio) / sqrt(length(ratio)))
  expect_lt(stats::sd(ratio) / sqrt(length(ratio)), .04)
  # One dimension by quadrature
  one <- split_model(~ x)
  marginal <- stats::integrate(function(tau) exp(bt_total_budget_density(one$budget, matrix(c(rep(.3, length(tau)), tau), ncol = 2, dimnames = list(NULL, c(one$id("x"), "tau"))))), 0, Inf, rel.tol = 1e-8)$value
  expect_equal(marginal, bt_linear_probability(one$model, stats::setNames(1, one$id("x")), .3)$density, tolerance = .01)
})

test_that("the joint density in a state of the gates follows the draws", {
  for (action in c("absorb", "redistribute", "remove")) {
    case <- split_model(~ x + f, prior_R2(prior("beta", list(2, 3)), concentration = c(x = 2, f = .7), gate_action = action), c(x = .5, f = .5))
    draws <- bt_with_seed(1, bt_prior_draws(case$model, 200000, case$budget$ids))
    for (term in c("x", "f")) {
      ids <- c(case$id(term), "tau")
      rows <- draws$gates[, term] & !draws$gates[, setdiff(c("x", "f"), term)]
      own <- draws$values[rows, ids]
      sds <- c(rep(.15, length(ids) - 1L), .25)
      q <- rowSums(vapply(seq_along(ids), function(j) stats::dnorm(own[, j], 0, sds[j], log = TRUE), numeric(nrow(own)))) + log(2)
      ratio <- exp(q - bt_total_budget_density(case$budget, own, term))
      expect_lt(abs(mean(ratio) - 1), 5 * stats::sd(ratio) / sqrt(length(ratio)))
      expect_lt(stats::sd(ratio) / sqrt(length(ratio)), .08)
    }
  }
  # The product of two independent beta variables whose shapes add up is a beta variable.
  budget <- split_model(~ x + f, prior_R2(prior("beta", list(3, 2)), concentration = c(x = 1, f = 2)), c(x = .5, f = .5))$budget
  r <- c(1e-6, .01, .3, .8, .999)
  expect_equal(BayesTools:::.budget_share_density(budget, "x")(log(r), log1p(-r)), stats::dbeta(r, 1, 4, log = TRUE), tolerance = 1e-6)
  budget <- split_model(~ x + f, prior_R2(prior("beta", list(1, 1), list(.2, .9))), c(x = .5, f = .5))$budget
  whole <- stats::integrate(function(r) exp(BayesTools:::.budget_share_density(budget, "x")(log(r), log1p(-r))), 0, .9, subdivisions = 500L)$value
  expect_equal(whole, 1, tolerance = 1e-5)
})

test_that("the marginal likelihood agrees with integration over the total and its shares", {
  log_mean <- function(value) log(mean(exp(value - max(value)))) + max(value)
  data <- transform(split_data, v = 10 * v)
  constant <- sum(stats::dnorm(0, 0, 1, log = TRUE) * nrow(data))
  likelihood <- function(theta) {
    ids <- setdiff(names(theta), "tau")
    sum(stats::dnorm(data$y, drop(matrices[, ids] %*% theta[ids]), sqrt(data$v + theta[["tau"]]^2), log = TRUE))
  }
  grid <- expand.grid(total = stats::qnorm(.5 + split_grid(200) / 2) * .5, share = split_grid(200), sign = c(-1, 1))
  for (action in c("always", "absorb", "remove")) {
    inclusion <- if (action == "always") 1 else .5
    r2 <- if (action == "remove") prior_R2(gate_action = "remove") else prior_R2()
    case <- split_model(~ x, r2, terms = c(x = inclusion), total_inclusion = if (inclusion < 1) .8 else 1, data = data)
    matrices <- case$design$matrix
    X <- matrices[, case$id("x"), drop = FALSE]
    with <- log_mean(split_likelihood(cbind(grid$sign * grid$total * sqrt(grid$share / mean(X^2))), grid$total * sqrt(1 - grid$share), X, data))
    left <- if (action == "remove") grid$total * sqrt(1 - grid$share) else grid$total
    without <- log_mean(split_likelihood(matrix(0, nrow(grid)), left, X, data))
    none <- split_likelihood(matrix(0, 1), 0, X, data)
    exact <- constant + if (inclusion == 1) with else log(.8 * .5 * exp(with) + .8 * .5 * exp(without) + .2 * exp(none))
    expect_lt(abs(bt_bridge(split_fit(case), likelihood, seed = 1)$logml - exact), .03)
  }
})

test_that("a total that cannot be divided is refused", {
  design <- bt_design(~ x, split_data)
  half <- prior("normal", list(0, 1), list(0, Inf))
  expect_error(bt_total_budget(design, prior_R2(), prior("normal", list(0, 1))), class = "BayesTools_total_budget_error")
  expect_error(bt_total_budget(design, prior_R2(), prior("point", list(1))), class = "BayesTools_total_budget_error")
  expect_error(bt_total_budget(design, prior_R2(kernel = "normal"), half), class = "BayesTools_total_budget_unavailable")
  expect_error(bt_r2_budget(bt_program(), prior_R2(gate_action = c(a = "absorb")), design, c(x = 1)), "'remove'", class = "BayesTools_r2_error")
  for (wrong in list("drop", c("remove", "redistribute"), NA, 1)) expect_error(prior_R2(gate_action = wrong), "gate_action", class = "BayesTools_law_error")
  destination <- function(...) unlist(bt_total_budget(design, prior_R2(...), half, .5)[c("redistribute", "remove")], use.names = FALSE)
  expect_identical(destination(), c(FALSE, FALSE))
  expect_identical(destination(gate_action = "absorb"), c(FALSE, FALSE))
  expect_identical(destination(gate_action = c(a = "redistribute")), c(TRUE, FALSE))
  expect_identical(destination(gate_action = c(a = "remove")), c(FALSE, TRUE))
  destination <- function(...) bt_r2_budget(bt_program(), prior_R2(...), design, c(x = .5))$redistribute
  expect_identical(c(destination(), destination(gate_action = "remove"), destination(gate_action = c(a = "redistribute"))), c(FALSE, FALSE, TRUE))
  expect_error(bt_total_budget(design, prior_R2(concentration = c(z = 1)), half), class = "BayesTools_total_budget_error")
  budget <- bt_total_budget(design, prior_R2(), half)
  expect_error(bt_regression(design, "y ~ dnorm(eta[1], 1)", list(y = 0), stats::setNames(list(half, half), design$ids), budget = budget),
               class = "BayesTools_total_budget_error")
})

test_that("the density of an explained share is a product of beta variables at all shapes", {
  density <- function(share, concentration, r) {
    budget <- split_model(~ x + f, prior_R2(share, concentration = concentration), c(x = .5, f = .5))$budget
    BayesTools:::.budget_share_density(budget, "x")(log(r), log1p(-r))
  }
  r <- c(1e-6, .1, .5, .9, .999)
  # Beta(a + b, c) times Beta(a, b) is Beta(a, b + c)
  for (shape in list(c(1, 1, .05), c(1, .02, 1), c(.1, .1, 3), c(1, 1, 25), c(5, 10, 20))) {
    own <- density(prior("beta", list(shape[1] + shape[2], shape[3])), c(x = shape[1], f = shape[2]), r)
    expect_lt(max(abs(own - stats::dbeta(r, shape[1], shape[2] + shape[3], log = TRUE))), 5e-4)
  }
  # A bounded share has no density above its upper bound.
  for (concentration in c(.5, 1, 2)) {
    own <- density(prior("beta", list(1, 1), list(.2, .7)), concentration, c(0, .1, .5, .7, .9, 1))
    expect_true(all(is.finite(own[2:3])))
    expect_identical(own[4:6], rep(-Inf, 3))
    # At zero it is the mean of the inverse share for a uniform part.
    expect_equal(own[1], c(Inf, log(log(3.5) / .5), -Inf)[match(concentration, c(.5, 1, 2))])
  }
})

test_that("contrasts with other coordinates have the density of all their states", {
  half <- list(prior("normal", list(0, 1)), prior("normal", list(0, 2)))
  cases <- list(
    split_model(~ x, terms = c(x = .4), intercept = prior_mixture(half)),
    split_model(~ x, terms = c(x = .4), intercept = prior("normal", list(0, 1), prior_weights = .5),
                null = prior("normal", list(0, .2), prior_weights = .5)),
    split_model(~ x, terms = c(x = .4), total_inclusion = .5, intercept = prior_mixture(list(prior("point", list(0)), half[[1]])))
  )
  sds <- list(c(1, 2), c(1, .2), c(0, 1))
  for (k in seq_along(cases)) {
    case <- cases[[k]]
    draws <- bt_with_seed(1, bt_prior_draws(case$model, 400000, c(case$id("intercept"), case$id("x"))))$values
    own <- lapply(c(.1, .3), function(at) {
      bt_linear_probability(case$model, stats::setNames(c(1, 1), c(case$id("intercept"), case$id("x"))), at, conditional = FALSE)
    })
    own <- list(density = vapply(own, `[[`, 0, "density"), below = vapply(own, `[[`, 0, "below"), atom = vapply(own, `[[`, 0, "atom"))
    direct <- vapply(c(.1, .3), function(at) mean(rowMeans(vapply(setdiff(sds[[k]], 0), function(sd) {
      stats::dnorm(at, draws[, case$id("x")], sd)
    }, numeric(nrow(draws)))) * length(setdiff(sds[[k]], 0)) / 2), 0)
    if (k < 3) {
      expect_equal(own$density, direct, tolerance = .01)
      expect_equal(own$atom, c(0, 0))
    }
    expect_lt(max(abs(own$below - vapply(c(.1, .3), function(at) mean(rowSums(draws) < at), 0))), .004)
  }
  expect_equal(bt_linear_probability(cases[[3]]$model, stats::setNames(c(1, 1), c(cases[[3]]$id("intercept"), cases[[3]]$id("x"))), 0, conditional = FALSE)$atom,
               .5 * (1 - .5 * .4), tolerance = .02)
})

test_that("sparse divisions leave every term a positive share", {
  for (concentration in c(.1, .02)) {
    case <- split_model(~ x + f, prior_R2(concentration = concentration, gate_action = "redistribute"), c(x = .5, f = .5))
    for (id in c(case$id("x"), case$id("f")[1])) {
      own <- bt_linear_probability(case$model, stats::setNames(1, id), 0)
      expect_equal(own$atom, 0)
      expect_equal(own$below, .5, tolerance = .01)
    }
  }
})

test_that("a term without a gate is excluded with the total", {
  data <- transform(split_data, v = 10 * v)
  case <- split_model(~ x + f, terms = c(x = 1, f = .5), total_inclusion = .5, data = data)
  x <- stats::setNames(1, case$id("x"))
  expect_equal(bt_linear_probability(case$model, x, 0, conditional = FALSE)$atom, .5, tolerance = .01)
  expect_equal(bt_linear_probability(case$model, x, 0, conditional = TRUE)$atom, 0)
  fit <- split_fit(case, 500)
  tau <- fit$events[, "tau"]
  expect_true(any(!tau))
  row <- matrix(1, 1, 1, dimnames = list(NULL, case$id("x")))
  expect_identical(drop(bt_project(fit, row)$atom), !tau)
  expect_equal(nrow(bt_project(fit, row, conditional = TRUE)$values), sum(tau))
})

test_that("the support of a contrast respects the common total", {
  uniform <- prior("uniform", list(0, 1))
  case <- split_model(~ x, total = uniform)
  size <- sqrt(mean(case$design$matrix[, case$id("x")]^2))
  w <- function(...) { w <- c(...); stats::setNames(w, c(case$id("x"), "tau")[seq_along(w)]) }
  expect_equal(bt_continuous_support(case$model, w(size)), c(-1, 1))
  expect_equal(bt_continuous_support(case$model, w(size, 1)), c(-1, sqrt(2)))
  bounded <- split_model(~ x, prior_R2(prior("uniform", list(.2, .8))), total = prior("uniform", list(.3, .7)))
  expect_equal(bt_continuous_support(bounded$model, c(tau = 1)), c(.3 * sqrt(.2), .7 * sqrt(.8)))
  expect_equal(bt_continuous_support(split_model(~ x, prior_R2(prior("uniform", list(.2, .8))), c(x = .5), total = prior("uniform", list(.3, .7)))$model, c(tau = 1)),
               c(.3 * sqrt(.2), .7))
  removed <- function(terms) {
    split_model(~ x, prior_R2(prior("uniform", list(.2, .8)), gate_action = "remove"), terms, total = prior("uniform", list(.3, .7)))
  }
  optional <- removed(c(x = .5))
  expect_equal(bt_continuous_support(optional$model, c(tau = 1)), c(.3 * sqrt(.2), .7 * sqrt(.8)))
  total <- bt_total_budget_total(optional$budget)
  expect_equal(c(total$lower, total$upper), c(.3 * sqrt(.2), .7))
  # One of two terms has any part of the share.
  pair <- split_model(~ x + f, prior_R2(prior("uniform", list(.2, .8)), gate_action = "remove"), c(x = .5, f = .5), total = prior("uniform", list(.3, .7)))
  expect_equal(bt_continuous_support(pair$model, w(size, 1), conditional = TRUE, event = "x"), c(.7 * (sqrt(.2) - sqrt(.8)), .7 * sqrt(2)))
})

test_that("values at a point need the point to determine them", {
  case <- split_model(~ x, terms = c(x = .5), intercept = prior("point", list(.2)))
  x <- stats::setNames(1, case$id("x"))
  parts <- bt_linear_partition(case$model, x, numeric(0), conditional = FALSE, separate_atoms = TRUE, eval_weights = list(stats::setNames(1, case$id("intercept")), x))
  expect_equal(parts$atoms[[1]]$values, c(.2, 0))
  case <- split_model(~ x, terms = c(x = .5))
  expect_error(bt_linear_partition(case$model, x, numeric(0), conditional = FALSE, separate_atoms = TRUE, eval_weights = list(stats::setNames(1, case$id("intercept")))),
               "not deterministic")
})

test_that("a budget belongs to its design and states its inclusion", {
  design <- bt_design(~ x, split_data)
  half <- prior("normal", list(0, .5), list(0, Inf))
  budget <- bt_total_budget(design, prior_R2(inclusion = .25), half)
  expect_equal(budget$terms, c(x = .25))
  other <- bt_design(~ x, split_data, scale = FALSE)
  expect_error(bt_regression(other, "y ~ dnorm(tau, 1)", list(y = 0), list(intercept = prior("normal", list(0, 1))), budget = budget),
               class = "BayesTools_total_budget_error")
  expect_error(bt_total_budget(design, prior_R2(prior("point", list(.5))), half), class = "BayesTools_total_budget_unavailable")
  draws <- matrix(c(.1, .2), 1, dimnames = list(NULL, budget$ids))
  expect_error(bt_total_budget_density(budget, draws, "z"), class = "BayesTools_total_budget_error")
  draws[, "tau"] <- -1
  expect_identical(bt_total_budget_density(budget, draws, "x"), -Inf)
})

test_that("states without the total are counted once", {
  data <- as.data.frame(bt_with_seed(1, matrix(stats::rnorm(13 * 8), 13)))
  data <- cbind(split_data[c("y", "v")], data)
  case <- split_model(stats::reformulate(names(data)[-(1:2)]), terms = stats::setNames(rep(.5, 8), names(data)[-(1:2)]), total_inclusion = .5, data = data)
  expect_equal(BayesTools:::.bridge_declared_states(split_fit(case, 100), NULL, max_states = 256L)$total, 257)
})

test_that("the limits along a line are where the density ends", {
  design <- bt_design(~ x + z, data.frame(x = c(-1, 0, 1, 2, 4), z = c(2, -1, 0, 1, -3)))
  set.seed(1)
  for (action in c("absorb", "redistribute", "remove")) {
    budget <- bt_total_budget(design, prior_R2(prior("beta", list(2, 2), list(.2, .7)), gate_action = action),
                              prior("normal", list(0, 1), list(.1, 1.5)), .5)
    n <- 60L
    open <- cbind(x = rep(c(TRUE, TRUE, FALSE), length.out = n), z = rep(c(TRUE, FALSE), length.out = n), tau = TRUE)
    colnames(open)[1:2] <- names(budget$terms)
    r2 <- .2 + .5 * stats::runif(n)
    part <- stats::runif(n)
    share <- cbind(part, 1 - part) * open[, 1:2]
    if (action == "redistribute") share <- share / pmax(rowSums(share), 1e-300)
    explained <- r2 * share * (.1 + 1.4 * stats::runif(n))^2
    total <- ifelse(rowSums(share) > 0, rowSums(explained) / pmax(r2 * rowSums(share), 1e-300), 1)
    residual <- if (action == "remove") total * (1 - r2) else total - rowSums(explained)
    size <- vapply(names(budget$terms), function(term) mean(design$matrix[, budget$columns[[term]]]^2), 0)
    draws <- cbind(sqrt(sweep(explained, 2L, size, "/")) * sample(c(-1, 1), 2 * n, TRUE), sqrt(residual))
    colnames(draws) <- c(unlist(budget$columns), budget$id)
    draws <- draws[, budget$ids]
    direction <- matrix(stats::rnorm(3 * n), n, dimnames = dimnames(draws)) * open[, c(1, 2, 3)]
    line <- bt_total_budget_line(budget, draws, direction, open)
    density <- function(step) bt_total_budget_density(budget, draws + step * direction, open)
    expect_true(all(is.finite(density(0))))
    expect_true(all(line[, "lower"] < 0 & line[, "upper"] > 0))
    for (side in c("lower", "upper")) {
      expect_true(all(is.finite(density(line[, side] * (1 - 1e-6)))))
      expect_true(all(density(line[, side] * (1 + 1e-6)) == -Inf))
    }
    # The scale is the smaller of the steps that double the total and the explained variance
    steps <- vapply(c("total", "explained"), function(part) vapply(seq_len(n), function(i) {
      variance <- function(step) bt_total_budget_draws(budget, draws[i, , drop = FALSE] + step * direction[i, , drop = FALSE])[[part]]^2
      curve <- (variance(1) + variance(-1)) / 2 - variance(0)
      center <- (variance(-1) - variance(1)) / (4 * curve)
      if (curve > 1e-12 && variance(center) > 1e-12) sqrt(variance(center) / curve) else Inf
    }, 0), numeric(n))
    expect_equal(ifelse(is.na(line[, "scale"]), Inf, line[, "scale"]), pmin(steps[, "total"], steps[, "explained"]), tolerance = 1e-6)
    expect_true(any(steps[, "explained"] < steps[, "total"]))
  }
  still <- bt_total_budget_line(budget, draws, 0 * direction, open)
  expect_true(all(is.na(still[, c("center", "scale")])) && all(is.infinite(still[, c("lower", "upper")])))
})

test_that("the density is finite at coefficients of zero", {
  design <- bt_design(~ x, data.frame(x = c(-1, 1, -1, 1)), scale = FALSE)
  total <- prior("normal", list(0, .5), list(0, Inf))
  at <- function(share, concentration = 1, x = 0, tau = .3, ...) {
    budget <- bt_total_budget(design, prior_R2(prior("beta", share), concentration = concentration), total)
    bt_total_budget_density(budget, cbind(mu_x = x, tau = tau), ...)
  }
  # (R, T) = (x^2 / T^2, T) has the density 2 dnorm(T) / (2 sqrt(R)) for Beta(1/2, 1), and dR dT = 2 |x| tau / T^3 dx dtau, over two signs
  expect_equal(at(list(.5, 1)), log(2 * stats::dnorm(.3, 0, .5) / (2 * .3)), tolerance = 1e-8)
  for (a in c(.2, 1, 2)) expect_equal(at(list(a, 1)), at(list(a, 1), x = 3e-9), tolerance = 1e-6)
  expect_identical(at(list(1, 1), tau = 0), -Inf)
  # shares near one, whose complement is below the precision of the share
  far <- at(list(1, .5), x = 1, tau = 1e-9)
  expect_equal(far, at(list(1, .5), x = 1, tau = 1e-6), tolerance = 1e-6)
  expect_equal(at(list(1, 1), open = "tau"), bt_log_density(total, .3))
  budget <- bt_total_budget(design, prior_R2(), total)
  expect_error(bt_total_budget_density(budget, cbind(tau = .3)), class = "BayesTools_total_budget_error")
  expect_error(bt_total_budget_line(budget, cbind(mu_x = 1, tau = .3), cbind(mu_x = 1, tau = 0), cbind(tau = TRUE)),
               class = "BayesTools_total_budget_error")
})

test_that("contrasts of a divided total distinguish models, events and rounded points", {
  effect <- prior("normal", list(0, 1))
  design <- bt_design(~ x, data.frame(x = c(-1, 1, -1, 1)), scale = FALSE)
  budget <- bt_total_budget(design, prior_R2(), prior("normal", list(0, .5), list(0, Inf)))
  model <- function(...) bt_regression(design, "y ~ dnorm(eta[1],1)", list(y = 0), list(intercept = effect, u = effect), budget = budget, ...)
  weights <- c(mu_x = 1, u = 1, mu_intercept = -1)
  free <- model()
  alias <- model(aliases = c(u = "mu_intercept"))
  density <- function(model, weights) bt_linear_probability(model, weights, .1)$density
  expect_equal(density(alias, weights), density(alias, c(mu_x = 1)))
  expect_gt(density(alias, weights), 2 * density(free, weights))
  expect_equal(density(alias, weights), density(alias, c(mu_x = 1)))

  case <- split_model(~ x, terms = c(x = .4), total_inclusion = .5, null = prior("point", list(0)))
  x <- stats::setNames(1, case$id("x"))
  expect_equal(bt_linear_probability(case$model, x, 0, TRUE, event = "intercept")$atom, .8, tolerance = .02)
  either <- bt_linear_partition(case$model, x, 0, TRUE, event = c("intercept", "x"))
  expect_equal(either[2L], 1 - .2 / (1 - .5 * .8), tolerance = .02)
  # The intercept is excluded with an open total and x: .5 * .2 of .5 + .5 * .2
  intercept <- stats::setNames(1, case$id("intercept"))
  expect_equal(bt_linear_probability(case$model, intercept, 0, TRUE, event = c("intercept", "x"))$atom, 1 / 6)

  point <- split_model(~ x, terms = c(x = .4), intercept = prior("point", list(.1)))
  weights <- stats::setNames(c(1, 3), c(point$id("x"), point$id("intercept")))
  expect_equal(bt_linear_probability(point$model, weights, .3), bt_linear_probability(point$model, weights, 3 * .1), tolerance = 1e-8)
  expect_equal(bt_linear_probability(point$model, weights, .3, FALSE)$atom, .6, tolerance = .02)
})

test_that("a coefficient that cannot be near zero has two intervals", {
  design <- bt_design(~ x, data.frame(x = c(-1, 1, -1, 1)), scale = FALSE)
  budget <- bt_total_budget(design, prior_R2(prior("beta", list(1, 1), list(.2, .8))), prior("uniform", list(.3, .7)))
  model <- bt_regression(design, "y ~ dnorm(eta[1],1)", list(y = 0), list(intercept = prior("normal", list(0, 1))), budget = budget)
  expect_error(bt_continuous_support(model, c(mu_x = 1)), "disconnected")
  expect_equal(bt_continuous_support(model, c(mu_x = 1), at = .3), c(.3 * sqrt(.2), .7 * sqrt(.8)))
  expect_equal(bt_continuous_support(model, c(mu_x = 1), at = -.3), -c(.7 * sqrt(.8), .3 * sqrt(.2)))
  expect_error(bt_continuous_support(model, c(mu_x = 1), at = .1), "outside")
  expect_equal(bt_continuous_support(model, c(tau = 1)), c(.3 * sqrt(.2), .7 * sqrt(.8)))
})

test_that("the density of one of two terms agrees with a product of shares", {
  design <- bt_design(~ x + z, data.frame(x = c(-1, 1, -1, 1), z = c(-1, -1, 1, 1)), scale = FALSE)
  total <- prior("normal", list(0, .5), list(0, Inf))
  at <- function(x, z = 0, alpha = c(x = .5, z = 1), open = "x") {
    budget <- bt_total_budget(design, prior_R2(concentration = alpha), total, inclusion = .5)
    bt_total_budget_density(budget, cbind(mu_x = x, mu_z = z, tau = .3), open)
  }
  # The product of a uniform and a beta(1/2, 1) variable has the density 1 / sqrt(r) - 1.
  exact <- function(x) {
    t <- sqrt(x^2 + .3^2)
    bt_log_density(total, t) + log(.3 * (t - x) / t^3)
  }
  expect_equal(at(0), exact(0), tolerance = 1e-5)
  expect_equal(at(.1), exact(.1), tolerance = 1e-6)
  expect_true(all(is.finite(c(at(0, 0, c(x = 1, z = 1), c("x", "z")), at(0, .1, c(x = .3, z = 1), c("x", "z"))))))
  expect_error(at(NA_real_), class = "BayesTools_total_budget_error")

  budget <- bt_total_budget(design, prior_R2(), total)
  draws <- cbind(mu_x = .4, mu_z = .1, tau = .3)
  direction <- cbind(mu_x = 1, mu_z = 0, tau = 0)
  expect_equal(bt_total_budget_line(budget, draws, direction[, c(3, 1, 2), drop = FALSE]), bt_total_budget_line(budget, draws, direction))
})

test_that("supports of a bounded total follow the gates of other terms", {
  design <- bt_design(~ x, data.frame(x = c(-1, 1, -1, 1)), scale = FALSE)
  model <- function(terms, total_inclusion = 1, intercept = prior("normal", list(0, 1))) {
    budget <- bt_total_budget(design, prior_R2(prior("beta", list(1, 1), list(.6, .8))), prior("uniform", list(.3, .4)), terms[["x"]], total_inclusion)
    bt_regression(design, "y ~ dnorm(eta[1],1)", list(y = 0), list(intercept = intercept), budget = budget)
  }
  optional <- model(c(x = .5))
  expect_error(bt_continuous_support(optional, c(tau = 1)), "disconnected")
  expect_equal(bt_continuous_support(optional, c(tau = 1), at = .2), c(.3 * sqrt(.2), .4 * sqrt(.4)))
  expect_equal(bt_continuous_support(optional, c(tau = 1), at = .35), c(.3, .4))
  expect_equal(bt_continuous_support(optional, c(tau = 1), connected = FALSE), c(.3 * sqrt(.2), .4))
  # The inclusion of a term needs an open total.
  both <- model(c(x = .5), .5, prior("uniform", list(-.01, .01)))
  expect_error(bt_continuous_support(both, c(mu_x = 1, mu_intercept = 1), TRUE, "x", at = 0), "outside")
  expect_equal(bt_continuous_support(both, c(mu_x = 1, mu_intercept = 1), TRUE, "tau", at = 0), c(-.01, .01))
  expect_equal(bt_continuous_support(both, c(tau = 1, mu_intercept = 1), TRUE, "x", connected = FALSE), c(.3 * sqrt(.2) - .01, .4 * sqrt(.4) + .01))
  closing <- model(c(x = 1), .5, prior("uniform", list(-.01, .01)))
  expect_equal(bt_continuous_support(closing, c(mu_x = 1, mu_intercept = 1), at = 0), c(-.01, .01))
})

test_that("constants that cancel leave a point at zero", {
  design <- bt_design(~ x, data.frame(x = c(-1, 1, -1, 1)), scale = FALSE)
  budget <- bt_total_budget(design, prior_R2(), prior("normal", list(0, .5), list(0, Inf)), .4)
  model <- bt_regression(design, "y ~ dnorm(eta[1],1)", list(y = 0), budget = budget,
                         list(intercept = prior("point", list(.1)), u = prior("point", list(.3))))
  expect_equal(bt_linear_probability(model, c(mu_x = 1, mu_intercept = 3, u = -1), 0, FALSE)$atom, .6, tolerance = .02)
})

test_that("a contrast of the effect and 13 optional terms has a support and an event", {
  set.seed(1)
  data <- as.data.frame(matrix(stats::rnorm(520), 40, 13))
  design <- bt_design(stats::reformulate(names(data)), data)
  null <- prior("point", list(0), prior_weights = .5)
  budget <- bt_total_budget(design, prior_R2(), prior("normal", list(0, .5), list(0, Inf)), .5, .5)
  model <- bt_regression(design, "y ~ dnorm(eta[1],1)", list(y = 0), list(intercept = prior("normal", list(0, 1), prior_weights = .5)),
                         list(intercept = null), budget = budget)
  weights <- stats::setNames(rep(1, 14), design$ids)
  expect_equal(bt_continuous_support(model, weights, TRUE, at = .1), c(-Inf, Inf))
  expect_equal(bt_continuous_support(model, weights, connected = FALSE), c(-Inf, Inf))
  # The intercept is excluded with an open total and any term
  some <- .5 * (1 - .5^13)
  atom <- bt_linear_probability(model, weights[1L], 0, TRUE, event = c("intercept", names(data)))$atom
  expect_equal(atom, .5 * some / (.5 + .5 * some))
  expect_error(bt_linear_law(model, weights), class = "BayesTools_linear_target_unavailable")
})

test_that("states stay apart in a model of many terms", {
  set.seed(1)
  data <- as.data.frame(matrix(stats::rnorm(6000), 100, 60))
  names(data)[59:60] <- c("collapse", "recycle0")
  design <- bt_design(stats::reformulate(names(data)), data)
  budget <- bt_total_budget(design, prior_R2(), prior("uniform", list(0, 1)), total_inclusion = .5)
  model <- bt_regression(design, "y ~ dnorm(eta[1],1)", list(y = 0), list(intercept = prior("normal", list(0, 1), prior_weights = .5)),
                         list(intercept = prior("point", list(0), prior_weights = .5)), budget = budget)
  weights <- stats::setNames(rep(1, 61), design$ids)
  for (w in list(weights, rev(weights))) {
    expect_equal(bt_continuous_support(model, w, TRUE, names(data)), c(-Inf, Inf))
    # The total and the intercept are independent
    expect_equal(sort(.linear_states(model, w, FALSE)$probability), rep(.25, 4))
    expect_equal(bt_linear_probability(model, w, 0, FALSE)$atom, .25, tolerance = .05)
  }
  # Draws of different states keep their own densities
  terms <- stats::setNames(rep(c(.5, 1), c(2, 58)), names(data))
  budget <- bt_total_budget(design, prior_R2(inclusion = as.list(terms)), prior("uniform", list(0, 1)))
  draws <- matrix(.01, 2, 61, dimnames = list(NULL, budget$ids))
  open <- matrix(TRUE, 2, 61, dimnames = list(NULL, c(names(terms), budget$id)))
  open[2, "V1"] <- FALSE
  alone <- c(bt_total_budget_density(budget, draws[1, , drop = FALSE]), bt_total_budget_density(budget, draws[2, , drop = FALSE], names(terms)[-1]))
  expect_equal(bt_total_budget_density(budget, draws, open), alone)
  expect_false(isTRUE(all.equal(alone[1], alone[2])))
})

test_that("bt_explained_variance() is the variance of the linear predictor over the rows", {
  data <- data.frame(x = c(-1, 0, 1, 2, 4), f = factor(c("a", "b", "a", "c", "b")))
  design <- bt_design(~ x + f, data)
  draws <- matrix(c(3, .2, .4, -.3, 1, 0, .5, .1), 2, byrow = TRUE, dimnames = list(NULL, design$ids))
  value <- draws %*% t(design$matrix)
  result <- bt_explained_variance(design, draws)
  expect_equal(result$total, rowMeans((value - rowMeans(value))^2))
  w <- c(1, 0, 2, 1, 1) / 5
  expect_equal(bt_explained_variance(design, draws, w)$total, drop((value - drop(value %*% w))^2 %*% w))
  x <- draws[, 2] %*% t(design$matrix[, 2])
  expect_equal(unname(result$terms[, 1]), rowMeans((x - rowMeans(x))^2))
  expect_error(bt_explained_variance(design, draws[, -1]), class = "BayesTools_r2_error")
})

test_that("a shared inclusion rate and dilution change the probabilities of the models", {
  data <- split_data
  set.seed(2)
  data$z <- data$x + stats::rnorm(13, 0, .4)
  data$w <- c(-1, 1, 0, 1, -1, 0, 1, -1, 1, 0, -1, 0, 0)
  shared <- prior("beta", list(1, 2))
  slopes <- function(open, case, n = 4000L) {
    # The marginal likelihood by simulation of the divided total
    g <- data.frame(total = abs(stats::rnorm(n)) * .5, share = stats::runif(n))
    part <- matrix(stats::rexp(3 * n), n)
    part <- part / rowSums(part) * rep(open, each = n)
    X <- case$design$matrix[, vapply(c("x", "z", "w"), case$id, "")]
    size <- g$total * sqrt(g$share * part) / rep(sqrt(colMeans(sweep(X, 2, colMeans(X))^2)), each = n)
    mean(exp(split_likelihood(size * sample(c(-1, 1), 3 * n, TRUE), g$total * sqrt(1 - g$share * rowSums(part)), X, data)))
  }
  states <- as.matrix(expand.grid(x = c(FALSE, TRUE), z = c(FALSE, TRUE), w = c(FALSE, TRUE)))
  for (total_inclusion in c(.6, 1)) for (dilution in 0:1) {
    case <- split_model(~ x + z + w, prior_R2(inclusion = shared, dilution = dilution), total_inclusion = total_inclusion, data = data)
    prior <- vapply(rowSums(states), function(k) beta(1 + k, 2 + 3 - k) / beta(1, 2), 0)
    if (dilution) prior <- prior * apply(states, 1, function(open) if (any(open)) det(stats::cor(data[c("x", "z", "w")])[open, open, drop = FALSE]) else 1)
    prior <- prior / sum(prior)
    joint <- case$budget$gate_prior
    expect_equal(bt_gate_probability(joint, cbind(states, tau = TRUE)[, joint$gates, drop = FALSE]), total_inclusion * prior, tolerance = 1e-8)
    fit <- split_fit(case, 10000)
    evidence <- bt_with_seed(1L, apply(states, 1, slopes, case = case, n = 100000L))
    zero <- if (total_inclusion < 1) mean(exp(split_likelihood(matrix(0, 1, 1), 0, matrix(0, 13, 1), data))) else 0
    posterior <- c(total_inclusion * prior * evidence, (1 - total_inclusion) * zero)
    posterior <- posterior / sum(posterior)
    open <- fit$events[, c("x", "z", "w")]
    expect_lt(max(abs(colMeans(open) - colSums(states * posterior[1:8]))), .02)
    declared <- BayesTools:::.bridge_declared_states(fit, NULL)
    expect_equal(declared$total, 8 + (total_inclusion < 1))
    expect_equal(sum(exp(vapply(declared$descriptors, `[[`, 0, "log_prior"))), 1)
  }
})

test_that("a mixture is a prior of the total", {
  laws <- list(prior("normal", list(0, .5), list(0, Inf)), prior("invgamma", list(2, .3), prior_weights = 3))
  case <- split_model(~ x, total = prior_mixture(laws))
  draws <- as.matrix(bt_samples(split_fit(case)$population))
  X <- case$design$matrix[, case$id("x"), drop = FALSE]
  part <- lapply(laws, function(law) {
    grid <- expand.grid(total = bt_quantile(law, split_grid(200)), share = split_grid(200), sign = c(-1, 1))
    cbind(grid, b = grid$sign * grid$total * sqrt(grid$share / mean(X^2)), tau = grid$total * sqrt(1 - grid$share), weight = law$weight)
  })
  grid <- do.call(rbind, part)
  weight <- grid$weight * exp(split_likelihood(cbind(grid$b), grid$tau, X))
  own <- bt_total_budget_draws(case$budget, draws)
  sampled <- cbind(draws[, case$id("x")], draws[, "tau"], own$total)
  exact <- vapply(list(grid$b, grid$tau, grid$total), stats::weighted.mean, 0, w = weight)
  expect_lt(max(abs(colMeans(sampled) - exact) / apply(sampled, 2, stats::sd)), .05)
  # The density is the one of a mixture of declarations
  point <- cbind(.2, .3)
  colnames(point) <- c(case$id("x"), "tau")
  each <- vapply(laws, function(law) bt_total_budget_density(split_model(~ x, total = law)$budget, point), 0)
  expect_equal(exp(bt_total_budget_density(case$budget, point)), sum(exp(each) * c(1, 3)) / 4)
  expect_error(split_model(~ x, total = prior_mixture(c(laws, list(prior("point", list(.2)))))), class = "BayesTools_total_budget_error")
})

test_that("a total away from zero has a support with many optional terms", {
  set.seed(1)
  data <- as.data.frame(matrix(stats::rnorm(800), 50, 16))
  design <- bt_design(stats::reformulate(names(data)), data)
  budget <- bt_total_budget(design, prior_R2(), prior("uniform", list(.3, .4)), .5)
  model <- bt_regression(design, "y ~ dnorm(eta[1],1)", list(y = 0), list(intercept = prior("normal", list(0, 1))), budget = budget)
  support <- bt_continuous_support(model, stats::setNames(1, design$ids[2]))
  expect_equal(support, c(-1, 1) * .4 * drop(budget$basis[[1]]$map))
})

test_that("the priors of the parts agree with draws of the budget", {
  data <- transform(split_data, z = c(-1, 1, 0, 1, -1, 0, 1, -1, 1, 0, -1, 0, 0))
  half <- prior("normal", list(0, .5), list(0, Inf))
  cases <- list(
    split_model(~ x + f, data = data)$budget,
    split_model(~ x + z, prior_R2(gate_action = "redistribute"), c(x = .5, z = .3), .6, data)$budget,
    bt_total_budget(bt_design(~ x + z, data), prior_R2(inclusion = prior("beta", list(1, 2))), prior_mixture(list(half, prior("gamma", list(2, 8), prior_weights = 2))))
  )
  p <- c(.05, .3, .6, .95)
  for (budget in cases) {
    set.seed(1)
    n <- 2e5
    gates <- if (is.null(budget$gate_prior)) {
      out <- matrix(stats::runif(n * length(budget$terms)) < rep(budget$terms, each = n), n, dimnames = list(NULL, names(budget$terms)))
      cbind(out, tau = stats::runif(n) < budget$total_inclusion)
    } else bt_gate_draws(budget$gate_prior, n)
    draws <- .budget_simulation(budget, n, gates)
    on <- if ("tau" %in% colnames(gates)) gates[, "tau"] else rep(TRUE, n)
    share <- bt_total_budget_share(budget)
    open <- on & rowSums(gates[, names(budget$terms), drop = FALSE]) > 0
    expect_equal(share$weight, sum(open) / sum(on), tolerance = .01)
    values <- draws$part * bt_quantile(budget$share, stats::runif(n))
    expect_lt(max(abs(bt_cdf(share, stats::quantile(values[open], p)) - p)), .006)
    total <- if (inherits(budget$total, "bt_mixture")) {
      ifelse(stats::runif(n) < 1 / 3, bt_quantile(half, stats::runif(n)), stats::rgamma(n, 2, 8))
    } else bt_quantile(budget$total, stats::runif(n))
    for (id in budget$ids) {
      law <- budget$priors[[id]]
      own <- if (id == "tau") on else on & gates[, law$part]
      value <- (total * draws$multiple[, id])[own]
      expect_lt(max(abs(bt_cdf(law, stats::quantile(value, p)) - p)), .008)
      expect_equal(bt_cdf(law, bt_quantile(law, p)), p, tolerance = 1e-5)
      # the density is the slope of the distribution function
      at <- bt_quantile(law, c(.6, .9))
      expect_equal(exp(bt_log_density(law, at)), (bt_cdf(law, at + 1e-4) - bt_cdf(law, at - 1e-4)) / 2e-4, tolerance = 1e-3)
    }
    part <- bt_total_budget_fraction(budget$priors$tau, list(prior("beta", list(1, 1)), prior("beta", list(2, 1))))
    value <- (total * draws$multiple[, "tau"] * sqrt(stats::runif(n) * stats::rbeta(n, 2, 1)))[on]
    expect_lt(max(abs(bt_cdf(part, stats::quantile(value, p)) - p)), .008)
  }
  expect_error(bt_total_budget_fraction(half, list(prior("beta", list(1, 1)))), class = "BayesTools_total_budget_error")
  expect_error(bt_total_budget_fraction(cases[[1L]]$priors$tau, list(prior("beta", list(1, 1), list(0, 1)), half)), class = "BayesTools_total_budget_error")
  expect_error(bt_total_budget_fraction(cases[[1L]]$priors[[1L]], list(prior("beta", list(1, 1)))), class = "BayesTools_total_budget_error")
})

test_that("the posterior densities of the total and of the share agree with integration", {
  case <- split_model(~ x)
  draws <- as.matrix(bt_samples(split_fit(case, 1000)$population))[, case$budget$ids]
  X <- case$design$matrix[, case$id("x"), drop = FALSE]
  loglik <- function(i, moved) split_likelihood(moved[, case$id("x"), drop = FALSE], moved[, "tau"], X)
  cells <- function(total, share) mean(vapply(c(-1, 1), function(sign) {
    mean(exp(split_likelihood(cbind(sign * total * sqrt(share / mean(X^2))), total * sqrt(1 - share), X)))
  }, 0))
  g <- expand.grid(q = split_grid(300), share = split_grid(300))
  evidence <- cells(stats::qnorm(.5 + g$q / 2) * .5, g$share)
  half <- prior("normal", list(0, .5), list(0, Inf))
  for (at in c(0, .2, .6)) {
    # a prior times the ratio of the marginal likelihoods
    exact <- exp(bt_log_density(half, at)) * cells(rep(at, 2000), split_grid(2000)) / evidence
    plan <- bt_total_budget_polar(case$budget, "total", draws, names(case$budget$terms), loglik)
    expect_equal(bt_ordinate(plan, at)$values, exact, tolerance = .06)
  }
  for (at in c(.1, .3, .8)) {
    exact <- cells(stats::qnorm(.5 + split_grid(2000) / 2) * .5, rep(at, 2000)) / evidence
    plan <- bt_total_budget_polar(case$budget, "R2", draws, names(case$budget$terms), loglik)
    expect_equal(bt_ordinate(plan, at)$values, exact, tolerance = .06)
  }
})

test_that("the residual variance can depend on other parameters", {
  # Two groups with SDs tau and tau * exp(g), whose mean variance divides the total
  data <- split_data
  late <- rep(c(0, 1), length.out = 13)
  design <- bt_design(~ x, data)
  value <- function(draws) mean(1 - late) + mean(late) * exp(2 * draws[, "g"])
  half <- prior("normal", list(0, .5), list(0, Inf))
  budget <- bt_total_budget(design, prior_R2(), half, unit_variance = list(ids = "g", node = "unitVariance", log_value = function(draws) log(value(draws))))
  model <- bt_regression(design, c("unitVariance <- (1 - meanLate) + meanLate * exp(2 * g)",
                                   "for(i in 1:N){ y[i] ~ dnorm(eta[i], 1 / (v[i] + pow(tau * exp(g * late[i]), 2))) }"),
                         list(y = data$y, v = data$v, late = late, meanLate = mean(late)), list(intercept = prior("normal", list(0, 1)), g = prior("normal", list(0, .5))),
                         budget = budget)
  fit <- bt_fit(model, chains = 4, burnin = 500, sample = 4000, adapt = 500, seed = 1, silent = TRUE)
  draws <- as.matrix(bt_samples(fit$population))
  x <- design$matrix[, 2L]
  id <- design$ids[2L]
  loglik <- function(b, tau, g) {
    w <- 1 / (outer(tau^2 * exp(2 * g), late) + outer(tau^2, 1 - late) + rep(data$v, each = length(tau)))
    r <- matrix(data$y, length(tau), 13L, byrow = TRUE) - outer(b, x)
    precision <- rowSums(w) + 1
    .5 * (rowSums(log(w)) - log(precision) - rowSums(w * r^2) + rowSums(w * r)^2 / precision) - 13 / 2 * log(2 * pi)
  }
  grid <- expand.grid(total = stats::qnorm(.5 + split_grid(60) / 2) * .5, share = split_grid(60), g = stats::qnorm(split_grid(60)) * .5, sign = c(-1, 1))
  b <- grid$sign * grid$total * sqrt(grid$share / mean(x^2))
  tau <- grid$total * sqrt((1 - grid$share) / value(cbind(g = grid$g)))
  weight <- exp(loglik(b, tau, grid$g))
  exact <- vapply(list(b, tau, grid$g, grid$total, grid$share), stats::weighted.mean, 0, w = weight)
  own <- bt_total_budget_draws(budget, draws)
  sampled <- cbind(draws[, id], draws[, "tau"], draws[, "g"], own$total, own$R2)
  expect_lt(max(abs(colMeans(sampled) - exact) / apply(sampled, 2, stats::sd)), .06)

  evidence <- bt_bridge(fit, function(theta) {
    sum(stats::dnorm(data$y, theta[["mu_intercept"]] + theta[[id]] * x, sqrt(data$v + (theta[["tau"]] * exp(theta[["g"]] * late))^2), log = TRUE))
  })
  expect_lt(abs(evidence$logml - log(mean(weight))), .03)

  # The prior of tau averages over that of the other parameter.
  set.seed(1)
  n <- 2e5
  whole <- .5 * abs(stats::rnorm(n))
  share <- stats::runif(n)
  exact <- whole * sqrt((1 - share) / value(cbind(g = .5 * stats::rnorm(n))))
  p <- c(.1, .5, .9)
  expect_lt(max(abs(bt_cdf(model$priors$tau, stats::quantile(exact, p)) - p)), .01)
  expect_equal(bt_linear_probability(model, stats::setNames(c(1, 1), c(id, "tau")), .3)$above,
               mean(sample(c(-1, 1), n, TRUE) * whole * sqrt(share / mean(x^2)) + exact > .3), tolerance = .02)
})

test_that("the joint density of several draws has the unit variance of each draw", {
  design <- bt_design(~ x + z, data.frame(x = c(-1, 0, 1, 2), z = c(1, -1, 0, 1)))
  half <- prior("normal", list(0, .5), list(0, Inf))
  budget <- bt_total_budget(design, prior_R2(inclusion = .5), half, total_inclusion = .5,
                            unit_variance = list(ids = "g", node = "unitVariance", log_value = function(draws) 2 * draws[, "g"]))
  draws <- cbind(mu_x = c(.1, -.2, .3), mu_z = c(.2, .1, -.1), tau = c(.3, .2, .4), g = c(-1, 0, 1.5))
  each <- vapply(1:3, function(i) bt_total_budget_density(budget, draws[i, , drop = FALSE]), 0)
  expect_equal(bt_total_budget_density(budget, draws), each)
  plain <- bt_total_budget(design, prior_R2(inclusion = .5), half, total_inclusion = .5)
  moved <- draws
  moved[, "tau"] <- draws[, "tau"] * exp(draws[, "g"])
  expect_equal(each, bt_total_budget_density(plain, moved) + draws[, "g"])
  open <- matrix(TRUE, 3L, 3L, dimnames = list(NULL, c("x", "z", "tau")))
  expect_equal(bt_total_budget_density(budget, draws, open), each)
  open[2L, ] <- FALSE
  expect_equal(bt_total_budget_density(budget, draws, open)[2L], 0)
})

test_that("the priors of a divided total are exact at zero", {
  design <- bt_design(~ x, data.frame(x = c(-1, 0, 1, 2)))
  half <- prior("normal", list(0, .5), list(0, Inf))
  budget <- bt_total_budget(design, prior_R2(prior("uniform", list(.25, 1))), half)
  size <- 1 / sqrt(budget$basis$x$moment[1L])
  # The mean of 1 / sqrt(share) over the uniform share, and half of it for each sign
  exact <- 2 * stats::dnorm(0, 0, .5) / 2 * mean((stats::qunif((1:1e5 - .5) / 1e5, .25, 1))^-.5) / size
  expect_equal(exp(bt_log_density(budget$priors$mu_x, 0)), exact, tolerance = .001)
  expect_equal(exp(bt_log_density(budget$priors$mu_x, 1e-5)), exact, tolerance = .03)

  density <- function(share, inclusion, formula = ~ x + z, ..., at = 0, total_inclusion = 1) {
    design <- bt_design(formula, data.frame(x = c(-1, 0, 1, 2), z = c(1, -1, 0, 1)))
    exp(bt_log_density(bt_total_budget_share(bt_total_budget(design, prior_R2(share, inclusion = inclusion, ...), half, total_inclusion = total_inclusion)), at))
  }
  # One term has the whole share if it is included.
  expect_equal(density(prior("beta", list(1, 1)), .5, ~ x), 1)
  # One of two terms has a uniform part of the share, with the probability 2 / 3.
  at <- c(0, 1e-5, .1, .5)
  for (total in c(1, .5)) expect_equal(density(prior("beta", list(2, 2)), .5, at = at, total_inclusion = total), 2 * (1 - at), tolerance = 1e-4)
  # Truncated below .6, the part has the density 6 / P(share < .6) times the integral of 1 - share.
  expect_equal(density(prior("beta", list(2, 2), list(0, .6)), .5), 2 / 3 * 6 * .42 / stats::pbeta(.6, 2, 2), tolerance = .001)
  expect_equal(density(prior("beta", list(1, 1)), .5), Inf)
  expect_equal(density(prior("beta", list(1, 1)), list(x = 1, z = .5), concentration = c(x = 2, z = 1)), .5 * 1 + .5 * 2, tolerance = 1e-4)
})

test_that("a divided total keeps its components, its support and its inclusion", {
  data <- split_data
  design <- bt_design(~ x, data)
  half <- function(sd) prior("normal", list(0, sd), list(0, Inf))
  code <- "for(i in 1:N){ y[i] ~ dnorm(eta[i], 1 / (v[i] + pow(tau, 2))) }"
  fit <- function(budget, ...) {
    model <- bt_regression(design, code, list(y = data$y, v = data$v), list(intercept = prior("normal", list(0, 1))), budget = budget, ...)
    bt_fit(model, chains = 2, burnin = 200, sample = 2000, adapt = 200, seed = 1, silent = TRUE)
  }
  mixture <- fit(bt_total_budget(design, prior_R2(), bt_mixture(list(half(1), half(.2)))))
  expect_setequal(mixture$total_component, 1:2)
  total <- bt_total_budget_draws(mixture$model$structured$budget, as.matrix(bt_samples(mixture$population)))$total
  expect_gt(mean(total[mixture$total_component == 1L]), 1.2 * mean(total[mixture$total_component == 2L]))

  compulsory <- bt_total_budget(design, prior_R2(), half(.5), total_inclusion = .4)
  model <- bt_regression(design, code, list(y = data$y, v = data$v), list(intercept = prior("normal", list(0, 1))), budget = compulsory)
  expect_equal(unname(bt_model_inclusion(model)["x"]), .4)
  expect_equal(unname(bt_model_inclusion(model, given = TRUE)["x"]), 1)

  limited <- bt_total_budget(design, prior_R2(), prior("uniform", list(0, .6)),
                             unit_variance = list(ids = "g", node = "unitVariance", log_value = function(draws) rep(log(.04), nrow(draws))))
  model <- bt_regression(design, c("unitVariance <- .04 + 0 * g", sub("pow(tau, 2)", ".04 * pow(tau, 2)", code, fixed = TRUE)), list(y = data$y, v = data$v),
                         list(intercept = prior("normal", list(0, 1)), g = prior("normal", list(0, 1))), budget = limited)
  expect_equal(range(bt_continuous_support(model, c(tau = 1))), c(0, Inf))
  expect_equal(range(bt_continuous_support(model, c(tau = -1))), c(-Inf, 0))
  # sqrt(1 - share) * total / .2
  set.seed(1)
  exact <- .6 * stats::runif(2e5) * sqrt(stats::runif(2e5)) / .2
  expect_equal(bt_cdf(model$priors$tau, 1), mean(exact < 1), tolerance = .01)
})

test_that("the density of a realized share keeps its power near zero", {
  # A share with the law beta(2, 2) times a uniform variable has the density 3 (1 - r)^2.
  design <- bt_design(~ x + z, data.frame(x = c(-1, 0, 1, 2), z = c(1, -1, 0, 1)))
  budget <- bt_total_budget(design, prior_R2(prior("beta", list(2, 2)), inclusion = .5), prior("normal", list(0, .5), list(0, Inf)))
  draws <- cbind(mu_x = c(.2, .3), mu_z = 0, tau = c(.3, .4))
  open <- cbind(x = c(TRUE, TRUE), z = FALSE, tau = TRUE)
  plan <- bt_total_budget_polar(budget, "R2", draws, open, function(i, moved) numeric(length(i)))
  at <- function(r) {
    z <- plan$inverse(1:2, rep(r, 2))
    exp(z$log_kernel + z$log_jacobian)
  }
  expect_equal(at(0), c(3, 3), tolerance = 1e-3)
  expect_equal(at(1e-6), c(3, 3), tolerance = 1e-3)
  expect_equal(at(.4), rep(3 * .36, 2), tolerance = 1e-3)

  # Either term alone has the share times a uniform variable, and both have the share.
  at <- c(0, 1e-300, 1e-18, .01, .3, .9, 1)
  for (shape in list(c(50, 50), c(20, 10), c(1.05, 2), c(3, 1))) {
    law <- bt_total_budget_share(bt_total_budget(design, prior_R2(prior("beta", as.list(shape)), inclusion = .5), prior("normal", list(0, .5), list(0, Inf))))
    exact <- 2 / 3 * (sum(shape) - 1) / (shape[1] - 1) * stats::pbeta(at, shape[1] - 1, shape[2], lower.tail = FALSE) + stats::dbeta(at, shape[1], shape[2]) / 3
    expect_lt(max(abs(exp(bt_log_density(law, at)) - exact)), 1e-5)
  }
  # Several concentrations have a limit of the density at an end that values close to it do not reach.
  open <- cbind(x = c(TRUE, FALSE, TRUE), z = c(FALSE, TRUE, TRUE), tau = TRUE)
  draws <- cbind(mu_x = c(.2, 0, .3), mu_z = c(0, .2, .1), tau = .3)
  for (case in list(list(c(1, 1), c(1, 1), 1, c(0, 0, 1)), list(c(1, 1), c(.02, .02), 1, c(0, 0, 1)), list(c(2, 2), c(1, 2), 0, c(6, 0, 0)),
                    list(c(1.001, 2), c(1, 1), 0, c(2001, 2001, 0)))) {
    budget <- bt_total_budget(design, prior_R2(prior("beta", as.list(case[[1]])), concentration = c(x = case[[2]][1], z = case[[2]][2]), inclusion = .5),
                              prior("normal", list(0, .5), list(0, Inf)))
    expect_equal(exp(bt_log_density(bt_total_budget_share(budget), case[[3]])), mean(case[[4]]), tolerance = 1e-6)
    plan <- bt_total_budget_polar(budget, "R2", draws, open, function(i, moved) numeric(length(i)))
    expect_equal(exp(plan$inverse(1:3, rep(case[[3]], 3))$log_kernel), case[[4]], tolerance = 1e-6)
  }
})

test_that("the conditional densities of a removed share agree with integration over the declared total", {
  design <- bt_design(~ x + z, data.frame(x = c(-1, 0, 1, 2), z = c(1, -1, 0, 1)))
  budget <- function(share, total, inclusion = .5) bt_total_budget(design, prior_R2(share, inclusion = inclusion, gate_action = "remove"), total)
  flat <- function(i, moved) numeric(length(i))
  # The total and the share are uniform on (.3, .7) and (.2, .8). The division is uniform.
  limited <- budget(prior("uniform", list(.2, .8)), prior("uniform", list(.3, .7)))
  joint <- function(t, r) {
    tau <- t * sqrt(1 - r)
    ends <- c(max(t, .3, tau / sqrt(.8)), min(.7, tau / sqrt(.2)))
    if (ends[1L] >= ends[2L]) return(0)
    stats::integrate(function(total) 2 * t^3 / (total^2 * (total^2 - tau^2)) / .4 / .6, ends[1L], ends[2L], rel.tol = 1e-10)$value
  }
  t <- c(.19, .35, .55, .65, .68)
  r <- c(.1, .45, .6, .4, .5)
  draws <- cbind(mu_x = t * sqrt(r / limited$basis$x$moment[1]), mu_z = 0, tau = t * sqrt(1 - r))
  total <- bt_total_budget_polar(limited, "total", draws, "x", flat)
  share <- bt_total_budget_polar(limited, "R2", draws, "x", flat)
  exact <- mapply(joint, t, r)
  expect_equal(exp(total$log_kernel(1:5, t)), exact, tolerance = 1e-5)
  expect_equal(exp(share$inverse(1:5, r)$log_kernel), exact, tolerance = 1e-5)
  for (i in 1:5) for (side in c("lower", "upper")) {
    step <- if (side == "lower") 1e-5 else -1e-5
    end <- c(total[[side]][i], share$limits[[side]][i])
    expect_gt(joint(end[1L] + step, r[i]), 0)
    expect_equal(joint(end[1L] - step, r[i]), 0)
    expect_gt(joint(t[i], end[2L] + step), 0)
    if (end[2L] > 0) expect_equal(joint(t[i], end[2L] - step), 0)
  }
  # With all terms the total has its declared prior, and without any it is the residual SD.
  both <- bt_total_budget_polar(limited, "total", cbind(mu_x = .2, mu_z = .2, tau = .3), c("x", "z"), flat)
  expect_equal(c(both$lower, both$upper), c(.3, .7))
  expect_equal(both$log_kernel(1, .5) - both$log_kernel(1, .4), 0)
  none <- bt_total_budget_polar(limited, "total", cbind(mu_x = 0, mu_z = 0, tau = .3), character(), flat)
  expect_equal(c(none$lower, none$upper), c(.3, .7) * sqrt(c(.2, .8)))
  alone <- function(tau) stats::integrate(function(total) 2 * tau / total^2 / .4 / .6, max(.3, tau / sqrt(.8)), min(.7, tau / sqrt(.2)))$value
  expect_equal(exp(none$log_kernel(1, .3)), alone(.3), tolerance = 1e-5)

  # The residual SD has the density f(0) E (1 - R)^(-1 / 2) at zero.
  at_zero <- function(budget) exp(bt_total_budget_polar(budget, "total", cbind(mu_x = 0, mu_z = 0, tau = .3), character(), flat)$log_kernel(1, 0))
  half <- prior("normal", list(0, .5), list(0, Inf))
  expect_equal(at_zero(budget(prior("beta", list(1, 1)), half)), 2 * 2 * stats::dnorm(0, 0, .5), tolerance = 1e-5)
  expect_equal(at_zero(budget(prior("beta", list(2, 2)), prior_mixture(list(half, prior("uniform", list(0, 2)))))),
               beta(2, 1.5) / beta(2, 2) * (2 * stats::dnorm(0, 0, .5) + .5) / 2, tolerance = 1e-5)
  expect_equal(at_zero(budget(prior("beta", list(1, 1)), prior("gamma", list(2, 4)))), 0)
  expect_equal(at_zero(budget(prior("beta", list(1, .5)), half)), Inf)

  # The prior of the total can be infinite at its upper limit.
  pole <- budget(prior("beta", list(.5, .5)), prior("beta", list(2, .5)))
  tau <- c(.2, .4, .6, .8)
  exact <- vapply(tau, function(tau) {
    stats::integrate(function(a) {
      total <- 1 - (1 - tau) * sin(a)^2
      stats::dbeta(tau^2 / total^2, .5, .5) * 2 * tau / total^2 * .75 * total * 2 * sqrt(1 - tau) * cos(a)
    }, 0, pi / 2, rel.tol = 1e-9)$value
  }, 0)
  none <- bt_total_budget_polar(pole, "total", cbind(mu_x = 0, mu_z = 0, tau = tau), character(), flat)
  expect_equal(exp(none$log_kernel(1:4, tau)), exact, tolerance = 1e-5)
  # One of two terms: (RX, R(1 - X), 1 - R) is uniform, so that R* is uniform and T* = T * beta(4, 1)
  pole <- budget(prior("beta", list(2, 1)), prior("beta", list(5, .5)))
  one <- bt_total_budget_polar(pole, "total", cbind(mu_x = .6 * sqrt(.5 / pole$basis$x$moment[1]), mu_z = 0, tau = .6 * sqrt(.5)), "x", flat)
  expect_equal(exp(one$log_kernel(1, .6)), stats::dbeta(.6, 4, 1.5), tolerance = 1e-5)
  # The density of an SD is zero below zero.
  density <- .removed_residual(budget(prior("beta", list(1, 1)), half))
  expect_equal(exp(density(c(-1, 0, .1, 0, -.1), NULL, NULL))[c(1, 2, 4, 5)], c(0, 1, 1, 0) * 4 * stats::dnorm(0, 0, .5), tolerance = 1e-5)
})

test_that("a coefficient does not cross the gap around zero of a share with a lower limit", {
  design <- bt_design(~ x, data.frame(x = c(-1, 1, -1, 1)), scale = FALSE)
  for (action in c("absorb", "redistribute", "remove")) {
    budget <- bt_total_budget(design, prior_R2(prior("beta", list(1, .5), list(1e-8, 1)), inclusion = .5, gate_action = action), prior("beta", list(2, 1)))
    x <- c(.25, .75, -.75)
    line <- bt_total_budget_line(budget, cbind(mu_x = x, tau = .0003), cbind(mu_x = rep(1, 3), tau = 0), "x")
    expect_true(all(x[1:2] + line[1:2, "lower"] > 0) && x[3] + line[3, "upper"] < 0)
  }
})

test_that("the lower limit of a total with a share up to one is dropped only if an excluded share leaves the model", {
  design <- bt_design(~ x + z, data.frame(x = c(-1, 1, -1, 1), z = c(-1, -1, 1, 1)), scale = FALSE)
  open <- cbind(x = c(FALSE, TRUE, TRUE), z = c(FALSE, FALSE, TRUE), tau = TRUE)
  draws <- cbind(mu_x = c(0, .15, .12), mu_z = c(0, 0, .09), tau = .4)
  for (action in c("absorb", "redistribute", "remove")) {
    budget <- bt_total_budget(design, prior_R2(inclusion = .5, gate_action = action), prior("uniform", list(.25, 1)))
    plan <- bt_total_budget_plan(budget, 1.3 * draws[, "tau"], draws, cbind(mu_x = 0, mu_z = 0, tau = rep(1 / 1.3, 3)), open,
                                 function(i, value) numeric(length(i)), lower = 0)
    # The explained variance is .15^2 in the last two models.
    expected <- if (action == "remove") c(0, 0, .2) else c(.25, .2, .2)
    expect_equal(plan$limits$lower, 1.3 * expected, tolerance = 1e-12)
    expect_identical(plan$limits$lower == 0, expected == 0)
  }
})

test_that("the density of a residual SD integrates to one if it is infinite at zero", {
  design <- bt_design(~ x, data.frame(x = c(-1, 0, 1, 2)))
  # The density of weight * tau with an excluded term, where the share has a uniform prior up to 'upper'
  check <- function(shape, upper = 1, unit = 1, weight = 1, n = 50) {
    budget <- bt_total_budget(design, prior_R2(prior("beta", list(1, 1), list(0, upper)), inclusion = .5, gate_action = "remove"), prior("gamma", list(shape, 1)),
                              unit_variance = list(ids = "g", node = "unitVariance", log_value = function(draws) 2 * log(draws[, "g"])))
    tau <- stats::rgamma(n, shape) / unit * sqrt(1 - upper * stats::runif(n))
    plan <- bt_total_budget_plan(budget, weight * tau, cbind(mu_x = 0, tau = tau, g = unit), cbind(mu_x = 0, tau = rep(1 / weight, n)), character(),
                                 function(i, value) numeric(length(i)), lower = 0)
    expect_identical(range(plan$limits$lower), c(0, 0))
    at <- c(.05, .2)
    exact <- vapply(at, function(t) stats::integrate(function(q) 2 / upper * stats::dgamma(t / q, shape), sqrt(1 - upper), 1, rel.tol = 1e-9)$value, 0)
    expect_equal(bt_ordinate(plan, at * weight / unit)$values * weight / unit, exact, tolerance = 1e-4)
  }
  set.seed(1)
  for (shape in c(.1, .5)) for (unit in c(1, 1.3, 3)) check(shape, unit = unit)
  for (upper in c(.5, .8)) for (unit in c(1, 1.3)) check(.1, upper, unit, n = 100)
  for (weight in c(1.3, 3)) check(.1, weight = weight)
  # A total with a positive lower limit, where a share up to one still lets the residual reach zero
  budget <- bt_total_budget(design, prior_R2(prior("beta", list(1, .05)), inclusion = .5, gate_action = "remove"), prior("uniform", list(.25, 1)))
  tau <- stats::runif(100, .25, 1) * sqrt(stats::rbeta(100, .05, 1))
  plan <- bt_total_budget_plan(budget, 1.3 * tau, cbind(mu_x = 0, tau = tau), cbind(mu_x = 0, tau = rep(1 / 1.3, 100)), character(),
                               function(i, value) numeric(length(i)), lower = 0)
  expect_identical(range(plan$limits$lower), c(0, 0))
  at <- c(.05, .2)
  expect_equal(bt_ordinate(plan, 1.3 * at)$values * 1.3, .1 * at^-.9 * (1 - .25^.9) / (.75 * .9), tolerance = 1e-4)
})

test_that("the prior of a total without the shares of excluded terms is exact near zero", {
  design <- bt_design(~ x, data.frame(x = c(-1, 0, 1, 2)))
  law <- function(share, total) bt_total_budget_total(bt_total_budget(design, prior_R2(share, inclusion = .5, gate_action = "remove"), total))
  # Without the term the total is T * sqrt(1 - R).
  unit <- prior("uniform", list(0, 1))
  for (b in c(.6, .7, 1, 2)) {
    exact <- function(t) .5 + .5 * b / (b - .5) * (1 - t^(2 * b - 1))
    expect_equal(exp(bt_log_density(law(prior("beta", list(1, b)), unit), c(0, .01, .5))), exact(c(0, .01, .5)), tolerance = 1e-5)
  }
  expect_equal(exp(bt_log_density(law(prior("beta", list(1, .5)), prior("uniform", list(.2, .8))), c(0, 1e-6, .1))), rep(log(4) / .6 / 2, 3), tolerance = 1e-5)
  # Totals with the same share have priors of their own, in any order.
  for (u in c(1, 2, 1)) {
    expect_equal(exp(bt_log_density(law(prior("beta", list(1, 1)), prior("uniform", list(0, u))), c(0, .25))), (1.5 - c(0, .25) / u) / u, tolerance = 1e-5)
  }
  rare <- bt_total_budget_total(bt_total_budget(design, prior_R2(inclusion = 1e-6, gate_action = "remove"), unit))
  expect_equal(c(exp(bt_log_density(rare, .25)), bt_cdf(rare, .25)), c(1.5, .4375), tolerance = .005)
})

test_that("the prior of a share does not depend on the names and keeps the range of a single term", {
  data <- data.frame(R2 = c(-1, 0, 1, 2), year = c(1, -1, 0, 1))
  data$score <- data$R2
  half <- prior("normal", list(0, .5), list(0, Inf))
  laws <- lapply(c("R2", "score"), function(name) {
    budget <- bt_total_budget(bt_design(stats::reformulate(c(name, "year")), data),
                              prior_R2(prior("beta", list(2, 1)), inclusion = stats::setNames(list(.25, 1), c(name, "year"))), half)
    c(bt_cdf(bt_total_budget_share(budget), c(.3, .5)), bt_cdf(budget$priors[[paste0("mu_", name)]], c(-.1, 0)))
  })
  expect_equal(laws[[1L]], laws[[2L]])
  for (action in c("absorb", "redistribute", "remove")) {
    law <- bt_total_budget_share(bt_total_budget(bt_design(~ year, data), prior_R2(prior("uniform", list(.2, .8)), inclusion = .5, gate_action = action), half))
    expect_equal(c(law$lower, bt_quantile(law, c(0, .5))), c(.2, .2, .5), tolerance = 1e-6)
  }
  law <- bt_total_budget_share(bt_total_budget(bt_design(~ year, data), prior_R2(prior("uniform", list(.35, .8))), half))
  expect_equal(exp(bt_log_density(law, c(.34, .35, .8, .81))), c(0, 1, 1, 0) / .45)
})

test_that("a part of the residual uses the same draws as its unit variance", {
  design <- bt_design(~ x, split_data)
  # The unit variance is 9 (1 - g) + g with a uniform g, and the part has the share g of tau^2.
  budget <- bt_total_budget(design, prior_R2(), prior("normal", list(0, .5), list(0, Inf)),
                            unit_variance = list(ids = "g", node = "unitVariance", log_value = function(draws) log(9 - 8 * draws[, "g"])))
  model <- bt_regression(design, c("unitVariance <- 9 - 8 * g", "for(i in 1:N){ y[i] ~ dnorm(eta[i], 1 / (v[i] + unitVariance * pow(tau, 2))) }"),
                         list(y = split_data$y, v = split_data$v),
                         list(intercept = prior("normal", list(0, 1)), g = prior("beta", list(1, 1))), budget = budget)
  # P(T sqrt(1 - R) < x) for a half-normal T and a uniform R
  below <- function(x) {
    z <- x / .5
    2 * stats::pnorm(z) - 1 + 2 * z * (stats::dnorm(z) - z * stats::pnorm(-z))
  }
  exact <- stats::integrate(function(g) below(.1 * sqrt((9 - 8 * g) / g)), 0, 1)$value
  law <- bt_total_budget_part(model, function(draws) list(draws = draws, log_factor = log(draws[, "g"]) / 2), "g")
  expect_equal(bt_cdf(law, .1), exact, tolerance = .003)
  # A callback can replace the draws that the unit variance uses.
  changed <- bt_total_budget_part(model, function(draws) {
    draws[, "g"] <- 1 - draws[, "g"]
    list(draws = draws, log_factor = log(draws[, "g"]) / 2)
  }, "g")
  expect_equal(bt_cdf(changed, .1), exact, tolerance = .003)

  # Factors over many orders of magnitude keep exact quantiles.
  wide <- bt_total_budget_part(model, function(draws) list(draws = draws, log_factor = 3 * stats::qcauchy(draws[, "g"])), "g")
  p <- c(.01, .025, .5, .975, .99)
  expect_equal(bt_cdf(wide, bt_quantile(wide, p)), p, tolerance = 1e-5)
  for (share in list(c(1, Inf), c(0, 1))) expect_error(bt_total_budget_fraction(budget$priors$tau, list(share)), class = "BayesTools_total_budget_error")
  for (result in list(1, list(draws = 1, log_factor = 0), list(draws = matrix(.5, 40000, 1, dimnames = list(NULL, "g")), log_factor = array(0, c(1, 1, 2))))) expect_error(bt_total_budget_part(model, function(draws) result, "g"), class = "BayesTools_total_budget_error")
})

test_that("the order and the tail of a coordinate follow the prior of the share", {
  design <- bt_design(~ x, data.frame(x = seq(-1, 1, length.out = 9)))
  budget <- function(share, total = prior("uniform", list(1, 2))) bt_total_budget(design, prior_R2(share), total, inclusion = 1)
  for (shape in c(.25, 1.5)) {
    declared <- budget(prior("gamma", list(shape, 1), list(0, 1)))
    # The coefficient is proportional to the root of the share.
    expect_equal(bt_zero_order(declared$priors[["mu_x"]]), 2 * shape)
  }
  # The remaining SD is proportional to the root of one minus the share.
  expect_equal(bt_zero_order(budget(prior("moment", list(mode = .4, location = 1), list(0, 1)))$priors[["tau"]]), 6)
  expect_identical(bt_zero_order(budget(prior("invmoment", list(mode = .4, location = 1, df = 3), list(0, 1)))$priors[["tau"]]), Inf)
  heavy <- budget(prior("beta", list(1, 1)), prior("cauchy", list(0, 1), list(0, Inf)))
  expect_equal(bt_tail_index(heavy$priors[["tau"]]), 1)
  expect_identical(bt_tail_index(bt_total_budget_share(heavy)), Inf)
  expect_true(bt_light_tails(bt_total_budget_share(heavy)))
})
