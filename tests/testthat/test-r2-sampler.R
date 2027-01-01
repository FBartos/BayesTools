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
  r <- fit(~ x, 2 * d$x, prior_R2(total = sparse))$total
  logit <- seq(-20, 20, .001)
  b <- exp(logit / 2)
  height <- exp(.4 * logit - .8 * log1p(exp(logit))) * (exp(-10 * (b - 2)^2) + exp(-10 * (b + 2)^2))
  exact <- c(sum(stats::plogis(logit) * height), sum(height[logit > 1])) / sum(height)
  values <- cbind(r, r > stats::plogis(1))
  expect_lt(max(abs(colMeans(values) - exact) / error(values)), 4.5)

  # Without a signal the shares keep their prior.
  for (case in list(fit(~ x + z, 0 * d$x, prior_R2(concentration = .1)),
                    fit(~ x, 0 * d$x, prior_R2(share = prior("beta", list(.3, .3))), list(g = "x")))) {
    expect_equal(rowSums(case$shares), rep(1, 20000))
    expect_gt(min(case$shares), 0)
  }
  shares <- fit(~ x + z, 0 * d$x, prior_R2(concentration = .1))$shares[, 1]
  values <- cbind(shares, (shares - .5)^2, shares < .01)
  exact <- c(.5, .25 / 1.2, stats::pbeta(.01, .1, .1))
  expect_lt(max(abs(colMeans(values) - exact) / error(values)), 4.5)
})

test_that("the compiled budget joins the sampler", {
  skip_if_not_installed("rjags")
  # With small concentrations the open leaves can have a tiny share.
  for (kernel in c("exact", "normal", "laplace")) for (action in c("remove", "redistribute")) {
    case <- budget_model(prior_R2(concentration = if (action == "remove") 1 else .25, inclusion = list(x = .5, "sd(x | g)" = .5, "sd(1 | h)" = .5),
                               gate_action = action, kernel = kernel), terms = c(x = .5, f = 1))
    expect_error(bt_r2_sampler(case$model, case$budget), "several terms share", class = "BayesTools_sampler_declaration_error")
    parts <- bt_r2_sampler(case$model, case$budget, list(NULL, NULL, 1L, 2L, 1L))
    expect_same_posterior(case$model, bt_gaussian_sampler(case$model, budget = parts, sd = "sigma",
                                                          coefficients = stats::setNames(list(1), case$design$ids[1])))
  }
})

test_that("the sampler moves effects that the data leave open", {
  skip_if_not_installed("rjags")
  sampled <- function(design, y, inclusion = .5) {
    p <- bt_program(list(sigma = prior("lognormal", list(0, 1))))
    terms <- setdiff(design$terms, "intercept")
    budget <- bt_r2_budget(p, prior_R2(), design, stats::setNames(rep(inclusion, length(terms)), terms))
    p$primitive("intercept", prior("normal", list(0, 2)))
    beta <- c(p$define("coefficient1"), unlist(lapply(terms, function(term) bt_r2_coefficients(p, budget, term, "sigma"))))
    bind <- function(joint = NULL) bt_regression(design, bt_program_code(p), list(), p$priors, p$nulls, gate_prior = joint,
                                                 gaussian = list(coefficients = beta, sd = "sigma", likelihood = bt_gaussian(design, y)))
    model <- bind(bt_r2_gate_prior(bind(), budget))
    expect_same_posterior(model, bt_gaussian_sampler(model, budget = bt_r2_sampler(model, budget), sd = "sigma",
                                                     coefficients = stats::setNames(list(1), design$ids[1])))
    list(model = model, budget = budget)
  }
  set.seed(3)
  # Without four of the cells, the columns of the interaction are linearly dependent.
  d <- expand.grid(f = factor(c("a", "b", "c")), h = factor(c("u", "v", "w")), rep = 1:6)
  d <- d[!(d$f != "c" & d$h != "w"), ]
  design <- bt_design(~ f * h, d)
  X <- design$matrix[, design$terms == "f:h"]
  expect_lt(qr(X)$rank, ncol(X))
  sampled(design, .5 * (d$f == "a") + stats::rnorm(nrow(d)))
  # A level without rows
  d <- data.frame(g = factor(rep(c("a", "b", "c"), c(4, 8, 12)), levels = c("a", "b", "c", "never")))
  design <- bt_design(~ g, d, center = "columns")
  case <- sampled(design, .5 * (d$g == "a") + stats::rnorm(nrow(d)), inclusion = 1)
  # The first draw can have the direction of the column of zeros.
  zero <- colSums(design$matrix[, 2:4]^2) == 0
  expect_identical(sum(zero), 1L)
  sampler <- bt_gaussian_sampler(case$model, budget = bt_r2_sampler(case$model, case$budget), sd = "sigma",
                                 coefficients = stats::setNames(list(1), design$ids[1]))
  fit <- bt_fit(case$model, chains = 1, sample = 100, burnin = 100, adapt = 100, seed = 1, silent = TRUE, samplers = list(gaussian = sampler),
                inits = bt_initial(case$model, stats::setNames(as.numeric(zero), design$ids[2:4])))
  expect_true(all(is.finite(as.matrix(fit$population))))
})

test_that("the sampler takes the fixed share of a term and the weights of the blocks", {
  skip_if_not_installed("rjags")
  case <- budget_model(prior_R2(share = list(x = prior("beta", list(6, 2))), weights = c(g = 4, h = 1)), terms = c(x = 1, f = 1))
  parts <- bt_r2_sampler(case$model, case$budget, list(NULL, NULL, 1L, 2L, 1L))
  expect_same_posterior(case$model, bt_gaussian_sampler(case$model, budget = parts, sd = "sigma",
                                                        coefficients = stats::setNames(list(1), case$design$ids[1])))
})

test_that("a budget has a stated place and one joint prior and can be empty", {
  set.seed(5)
  d <- data.frame(x = stats::rnorm(20), z = stats::rnorm(20), u = stats::rnorm(20), v = stats::rnorm(20))
  design <- bt_design(~ x + z + u + v, d)
  half <- c(x = .5, z = .5, u = .5, v = .5)
  expect_error(bt_r2_budget(bt_program(), prior_R2(), design, half, prefix = "sigma"), "'before'", class = "BayesTools_r2_error")
  p <- bt_program()
  budget <- bt_r2_budget(p, prior_R2(inclusion = .5), design, half)
  p$primitive("intercept", prior("point", list(0)))
  beta <- c(p$define("coefficient1"), vapply(names(half), function(term) bt_r2_coefficients(p, budget, term), ""))
  for (joint in list(list(bt_gate_prior(half[1:2]), bt_gate_prior(half[3:4])), bt_gate_prior(half[1:2], rate = prior("beta", list(1, 1))))) {
    model <- bt_regression(design, bt_program_code(p), list(), p$priors, p$nulls, gate_prior = joint,
                           gaussian = list(likelihood = bt_gaussian(design, d$x), coefficients = beta, sd = "1"))
    expect_error(bt_r2_law(model, budget), "one joint prior", class = "BayesTools_r2_unavailable")
  }

  p <- bt_program()
  budget <- bt_r2_budget(p, prior_R2(inclusion = 0), design, 0 * half)
  values <- list2env(stats::setNames(rep(list(c(.1, .2)), 4L), budget$leaves$amount))
  empty <- bt_r2_draws(budget, values, matrix(TRUE, 2L, 0L))
  expect_identical(empty$total, c(0, 0))
  expect_identical(dim(empty$shares), c(2L, 0L))
  expect_identical(empty$included, matrix(NA, 2L, 0L, dimnames = list(NULL, NULL)))
})

test_that("two predictors have a budget and a joint prior of their gates each", {
  # The mean has a shared inclusion rate, and the SD a dilution prior.
  set.seed(6)
  n <- 40
  d <- data.frame(x = stats::rnorm(n), z = stats::rnorm(n))
  d$z <- .7 * d$x + .7 * d$z
  spread <- exp(.5 * d$z)
  y <- .4 * d$x + spread * stats::rnorm(n)
  designs <- list(mu = bt_design(~ x + z, d), sigma = bt_design(~ x + z, d, prefix = "sigma"))
  rows <- bt_rows(y, "gaussian", lapply(designs, function(design) list(design = design)), average = TRUE)
  declarations <- list(mu = prior_R2(inclusion = prior("beta", list(1, 1)), gate_action = "redistribute"), sigma = prior_R2(inclusion = .5, dilution = 1))
  half <- c(x = .5, z = .5)
  p <- bt_program(list(sigma = prior("lognormal", list(0, .5))))
  budgets <- list(mu = bt_r2_budget(p, declarations$mu, designs$mu, half),
                  sigma = bt_r2_budget(p, declarations$sigma, designs$sigma, half, prefix = "sigma", before = 3L))
  expect_identical(budgets$sigma$leaves$id, c("sigma_x", "sigma_z"))
  expect_identical(budgets$sigma$total, "sigma_budgetTotal")
  p$primitive("intercept", prior("normal", list(0, 1)))
  p$primitive("sigma_intercept", prior("point", list(0)))
  coefficients <- c(p$define("coefficient1"), vapply(c("x", "z"), function(term) bt_r2_coefficients(p, budgets$mu, term, "sigma"), ""),
                    p$define("coefficient4"), vapply(c("x", "z"), function(term) bt_r2_coefficients(p, budgets$sigma, term, .8), ""))
  bind <- function(joint = NULL) {
    bt_regression(rows$design, bt_program_code(p), list(), p$priors, p$nulls, gate_prior = joint,
                  gaussian = list(likelihood = rows, coefficients = coefficients, scalars = list(average = "sigma")))
  }
  model <- bind()
  expect_error(bt_r2_gate_prior(model, budgets$sigma), "in the R-squared prior", class = "BayesTools_r2_unavailable")
  joint <- lapply(names(budgets), function(id) bt_r2_gate_prior(model, budgets[[id]], gates = budgets[[id]]$leaves$id))
  model <- bind(joint)
  expect_error(bind(joint[c(1L, 1L)]), "one joint prior", class = "BayesTools_gate_prior_error")

  # The laws and the states of the prior
  states <- as.matrix(expand.grid(rep(list(0:1), 4)))
  colnames(states) <- unlist(lapply(joint, `[[`, "terms"))
  mass <- bt_gate_probability(joint[[1L]], states) * bt_gate_probability(joint[[2L]], states)
  expect_equal(sum(mass), 1)
  expect_equal(exp(BayesTools:::.gate_log_mass(model, states)), mass)
  overlap <- stats::cor(d$x, d$z)^2
  expect_equal(bt_gate_probability(joint[[2L]], cbind(sigma_x = 1, sigma_z = 1)), (1 - overlap) / (4 - overlap))
  expect_equal(bt_gate_probability(joint[[1L]], cbind(x = 1, z = 1)), 1 / 3)
  draws <- bt_prior_draws(model, 1e5)
  expect_lt(max(abs(tabulate(1 + drop(draws$gates[, colnames(states)] %*% 2^(0:3)), 16) / 1e5 - mass)), 4.5 * .5 / sqrt(1e5))
  values <- bt_program_values(p, draws$values, rows$design)
  for (id in names(budgets)) {
    r2 <- bt_r2_draws(budgets[[id]], values, draws$gates)$total
    law <- bt_r2_law(model, budgets[[id]])(c(.05, .2, .6))$below
    expect_lt(max(abs(vapply(c(.05, .2, .6), function(at) mean(r2 < at), 0) - law)), 4.5 * .5 / sqrt(1e5), label = id)
  }
  b <- values[[coefficients[5L]]]
  law <- bt_r2_law(model, budgets$sigma, quantity = "coefficient", weights = stats::setNames(1, designs$sigma$ids[2L]), scale = .8)
  expect_lt(max(abs(vapply(c(-.3, .1, 1), function(at) mean(b < at), 0) - law(c(-.3, .1, 1))$below)), 4.5 * .5 / sqrt(1e5))

  skip_if_not_installed("rjags")
  samplers <- list(
    bt_gaussian_sampler(model, coefficients = stats::setNames(list(1), designs$mu$ids[1L]), budget = bt_r2_sampler(model, budgets$mu), sd = "sigma", predictor = "mu"),
    bt_gaussian_sampler(model, budget = bt_r2_sampler(model, budgets$sigma, scale = .8), predictor = "sigma"))
  expect_true("sigma" %in% samplers[[1L]]$nodes)
  expect_identical(lapply(samplers, function(own) length(own$plan$table_gates)), list(2L, 2L))
  expect_same_posterior(model, samplers)
  # The evidence is the average over the configurations of both priors.
  fit <- bt_fit(model, chains = 2, sample = 20000, burnin = 500, adapt = 1000, seed = 4, silent = TRUE, samplers = list(gates = TRUE, gaussian = samplers))
  space <- bt_model_space(fit)
  expect_equal(space$n_models, 16)
  expect_equal(space$gates$prior_prob, unname(vapply(space$gates$gate, function(gate) sum(mass[states[, gate] == 1]), 0)))
  bridge <- bt_bridge(fit, seed = 1)
  expect_equal(bridge$n_states_declared, 16)
  prior <- lapply(c(coefficients, "sigma"), function(id) values[[id]])
  X <- designs$mu$matrix
  log_sd <- tcrossprod(do.call(cbind, prior[5:6]), X[, 2:3])
  value <- bt_row_loglik(rows, list(mu = t(tcrossprod(do.call(cbind, prior[1:3]), X)), sigma = t(log_sd), average = prior[[7L]]))
  total <- colSums(value)
  height <- exp(total - max(total))
  expect_lt(abs(bridge$logml - max(total) - log(mean(height))), max(.05, 4.5 * stats::sd(height) / mean(height) / sqrt(1e5)))
})

test_that("the random effects of two predictors share the budget of each", {
  skip_if_not_installed("rjags")
  # Correlated effects on the mean
  set.seed(8)
  n <- 60
  g <- rep(1:10, each = 6)
  d <- data.frame(x = stats::rnorm(n))
  y <- .4 * d$x + stats::rnorm(10, 0, .7)[g] + exp(.3 * d$x + stats::rnorm(10, 0, .4)[g]) * stats::rnorm(n)
  designs <- list(mu = bt_design(~ x, d), sigma = bt_design(~ x, d, prefix = "sigma"))
  Z <- designs$mu$matrix
  moment <- mean(Z[, 2]^2)
  rows <- bt_rows(y, "gaussian", average = TRUE, list(
    mu = list(design = designs$mu, random = list(g = list(Z = Z, group = g))),
    sigma = list(design = designs$sigma, random = list(sigma_h = list(Z = Z[, 1, drop = FALSE], group = g)))))
  p <- bt_program(list(sigma = prior("lognormal", list(0, .5)), rho = prior("uniform", list(-1, 1))))
  budgets <- list(mu = bt_r2_budget(p, prior_R2(inclusion = .5), designs$mu, c(x = 1), list(g = c("random_intercept", "x"))),
                  sigma = bt_r2_budget(p, prior_R2(inclusion = .5), designs$sigma, c(x = 1), list(h = "random_intercept"), prefix = "sigma", before = 2L))
  p$primitive("intercept", prior("normal", list(0, 1)))
  p$primitive("sigma_intercept", prior("point", list(0)))
  coefficients <- c(p$define("coefficient1"), bt_r2_coefficients(p, budgets$mu, "x", "sigma"), p$define("coefficient3"), bt_r2_coefficients(p, budgets$sigma, "x"))
  # The random effects on the mean are in units of the average SD.
  sds <- c(bt_r2_sds(p, budgets$mu, "random_intercept", "g", 1, scale = "sigma")$relative, bt_r2_sds(p, budgets$mu, "x", "g", moment, scale = "sigma")$relative,
           bt_r2_sds(p, budgets$sigma, "random_intercept", "h", 1)$sd)
  loadings <- list(g = matrix(c(sds[1L], p$define(sprintf("rho * %s", sds[2L])), p$define("0"), p$define(sprintf("%s * sqrt(1 - rho * rho)", sds[2L]))), 2), sigma_h = matrix(sds[3L]))
  effects <- sprintf("z%d", 1:30)
  model <- bt_regression(rows$design, bt_program_code(p), list(), p$priors, p$nulls,
                         auxiliary = stats::setNames(rep(list(prior("normal", list(0, 1))), 30), effects),
                         gaussian = list(likelihood = rows, coefficients = coefficients, loadings = loadings, effects = effects, scalars = list(average = "sigma")))
  # the row of the covariance factor of each random leaf
  scaled <- as.list(ifelse(budgets$mu$leaves$term == "x", 2L, 1L))
  samplers <- list(
    bt_gaussian_sampler(model, coefficients = stats::setNames(list(1), designs$mu$ids[1L]), budget = bt_r2_sampler(model, budgets$mu, scaled), sd = "sigma",
                        correlations = c(rho = "g"), predictor = "mu"),
    bt_gaussian_sampler(model, budget = bt_r2_sampler(model, budgets$sigma), predictor = "sigma"))
  expect_true(all(c("sigma", "rho") %in% samplers[[1L]]$nodes))
  # Without the coefficient that depends on it, the average SD keeps its own sampler.
  expect_identical(bt_gaussian_sampler(model, character(), sd = "sigma", program = p, predictor = "mu")$plan[c("sd", "predictor")], list(sd = 0L, predictor = 1L))
  expect_same_posterior(model, samplers, lapply(names(designs), function(id) bt_gaussian_sampler(model, character(), predictor = id)))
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
    r2 <- if (action == "none") prior_R2(concentration = c(x = .8, z = .6), kernel = kernel) else
      prior_R2(concentration = c(x = .8, z = .6), kernel = kernel, inclusion = list(x = .4), gate_action = action)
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
  for (kernel in c("normal", "laplace")) for (contrast in c("meandif", "treatment")) {
    case <- budget_model(prior_R2(kernel = kernel, concentration = .4, inclusion = list(f = .5)), FALSE, c(x = 1, f = .5), contrast)
    parts <- bt_r2_sampler(case$model, case$budget)
    declare <- function(parts) bt_gaussian_sampler(case$model, budget = parts, sd = "sigma", coefficients = stats::setNames(list(1), case$design$ids[1]))
    expect_same_posterior(case$model, declare(parts))
    expect_length(parts$units, if (contrast == "meandif") 2L else 3L)
    if (contrast == "meandif") next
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
  design <- bt_design(~ x + f, d, scale = FALSE, contrast = "treatment")
  trials <- rep(c(2, 5, 9), 8)
  successes <- stats::rbinom(24, trials, stats::plogis(-1 + .6 * d$x))
  for (kernel in c("exact", "laplace")) {
    p <- bt_program()
    budget <- bt_r2_budget(p, prior_R2(kernel = kernel, inclusion = .5, gate_action = "redistribute"), design, c(x = .5, f = .5))
    p$primitive("intercept", prior("normal", list(0, 2)))
    coefficients <- c(p$define("coefficient1"), bt_r2_coefficients(p, budget, "x"), bt_r2_coefficients(p, budget, "f"))
    gates <- bt_gate_prior(c(x = .5, f = .5), weight = function(open) log(c(.2, .3, .5, 0)[1 + open %*% 1:2]))
    model <- bt_regression(design, bt_program_code(p), list(), p$priors, p$nulls, gate_prior = gates,
      gaussian = list(likelihood = bt_latent_gaussian(design, successes, "logit", trials), coefficients = coefficients, effects = character(),
        replay = sprintf("for (i in 1:N) { y[i] ~ dbin(ilogit(%s * X[i,1] + %s * X[i,2] + %s * X[i,3] + %s * X[i,4]), trials[i]) }",
                         coefficients[1], coefficients[2], coefficients[3], coefficients[4]), replay_data = list(y = successes, trials = trials)))
    expect_same_posterior(model, bt_gaussian_sampler(model, budget = bt_r2_sampler(model, budget),
                                                     coefficients = stats::setNames(list(1), design$ids[1])))
  }
})

test_that("a smooth term has a share of the budget for the SD of its coefficients", {
  set.seed(4)
  n <- 60
  d <- data.frame(x = stats::rnorm(n), f = factor(rep_len(letters[1:4], n)))
  g <- rep(1:10, 6)
  design <- bt_design(~ x + f, d)
  y <- .4 * d$x + stats::rnorm(4, 0, .5)[d$f] + stats::rnorm(10, 0, .5)[g] + stats::rnorm(n)
  declare <- function(kernel, action, inclusion = .5) {
    p <- bt_program(list(sigma = prior("lognormal", list(0, .5))))
    budget <- bt_r2_budget(p, prior_R2(kernel = kernel, inclusion = inclusion, gate_action = action, concentration = if (kernel == "exact") 1 else .5), design,
                           c(x = inclusion, f = inclusion), list(g = "random_intercept"), smooths = "f")
    p$primitive("intercept", prior("normal", list(0, 2)))
    coefficients <- c(p$define("coefficient1"), bt_r2_coefficients(p, budget, "x", "sigma"), bt_r2_coefficients(p, budget, "f", "sigma"))
    sd <- bt_r2_sds(p, budget, "random_intercept", "g", 1, scale = "sigma")
    bind <- function(joint = NULL) bt_regression(design, bt_program_code(p), list(), p$priors, p$nulls, gate_prior = joint, gaussian = list(
      likelihood = bt_gaussian(design, y, random = list(g = list(Z = design$matrix[, 1, drop = FALSE], group = g))), coefficients = coefficients,
      sd = "sigma", loadings = list(g = matrix(sd$relative))))
    model <- bind()
    joint <- bt_r2_gate_prior(model, budget)
    list(program = p, budget = budget, coefficients = coefficients, model = if (is.null(joint)) model else bind(joint))
  }

  # The laws of the prior. The share is the expected variance given the SD.
  X <- design$matrix[, design$terms == "f"]
  size <- sum(apply(X, 2, function(v) mean((v - mean(v))^2)))
  for (action in c("remove", "redistribute")) {
    case <- declare("exact", action)
    draws <- bt_with_seed(1, bt_prior_draws(case$model, 1e5))
    draws$values[, "sigma"] <- 1
    values <- bt_program_values(case$program, draws$values, design)
    leaf <- match("f", case$budget$leaves$label)
    b <- do.call(cbind, mget(case$coefficients[3:5], envir = values))
    z <- draws$values[, design$ids[3:5]]
    amount <- values[[case$budget$leaves$amount[leaf]]]
    expect_equal(unname(b), unname(z * sqrt(amount / size)))
    laws <- list(sd = list(sqrt(amount / size) * draws$gates[, "f"], c(.1, .5, 2)), coefficient = list(b[, 1] - b[, 2], c(-.6, .2, 1)),
                 r2 = list(bt_r2_draws(case$budget, values, draws$gates)$variance[, leaf] / (1 + rowSums(bt_r2_draws(case$budget, values, draws$gates)$variance)), c(.05, .2, .6)))
    for (quantity in names(laws)) {
      at <- laws[[quantity]][[2L]]
      weights <- if (quantity == "coefficient") stats::setNames(c(1, -1), design$ids[3:4])
      law <- bt_r2_law(case$model, case$budget, leaf, quantity, weights = weights, scale = if (quantity == "sd") 1 / sqrt(size) else 1)(at)
      expect_lt(max(abs(vapply(at, function(a) mean(laws[[quantity]][[1L]] < a), 0) - law$below)), 4.5 * .5 / sqrt(1e5), label = paste(action, quantity))
    }
  }
  expect_identical(bt_r2_atoms(case$model, case$budget, draws$gates[1:50, ], quantity = "coefficient",
                               weights = stats::setNames(1, design$ids[3])), unname(!draws$gates[1:50, "f"]))
  expect_error(bt_r2_budget(bt_program(), prior_R2(), design, c(x = 1, f = 1), smooths = "h"), "smooth", class = "BayesTools_r2_error")
  expect_error(bt_r2_budget(bt_program(), prior_R2(), design, c(x = 1, f = 1), list(g = "f"), smooths = "f"), "random slopes", class = "BayesTools_r2_unavailable")

  skip_if_not_installed("rjags")
  for (kernel in c("exact", "laplace")) for (action in c("remove", "redistribute")) {
    case <- declare(kernel, action)
    parts <- bt_r2_sampler(case$model, case$budget)
    joint <- bt_gaussian_sampler(case$model, budget = parts, sd = "sigma", coefficients = stats::setNames(list(1), design$ids[1]))
    expect_true(any(vapply(joint$plan$normal$scales, function(scale) length(scale$columns) == 3L, NA)))
    expect_same_posterior(case$model, joint)
  }
  # Several columns have one multiplier each.
  parts$units[[2L]]$map[1L, 2L] <- 1
  expect_error(bt_gaussian_sampler(case$model, budget = parts, sd = "sigma"), "one positive multiplier", class = "BayesTools_sampler_declaration_error")
})

test_that("the two parts of a spline divide the share of one term", {
  set.seed(4)
  n <- 40
  d <- data.frame(x = stats::rnorm(n), w = stats::rnorm(n))
  g <- rep(1:8, 5)
  design <- bt_design(bt_expand_smooths(~ s(x, k = 5) + w), d)
  parts <- c("linear(s(x, k = 5))", "smooth(s(x, k = 5))")
  y <- .5 * d$x + sin(2 * d$x) + .3 * d$w + stats::rnorm(8, 0, .5)[g] + stats::rnorm(n)
  # The probabilities of the line and of the curve
  declare <- function(action, p1, p2) {
    p <- bt_program(list(sigma = prior("lognormal", list(0, .5))))
    terms <- stats::setNames(c(p1, p2, .5), c(parts, "w"))
    budget <- bt_r2_budget(p, prior_R2(gate_action = action, inclusion = if (p1 < 1) .5), design, terms, list(g = "random_intercept"), smooths = parts[2])
    p$primitive("intercept", prior("normal", list(0, 2)))
    coefficients <- c(p$define("coefficient1"), unlist(lapply(names(terms), function(term) bt_r2_coefficients(p, budget, term, "sigma"))))
    sd <- bt_r2_sds(p, budget, "random_intercept", "g", 1, scale = "sigma")
    bind <- function(joint = NULL) bt_regression(design, bt_program_code(p), list(), p$priors, p$nulls, gate_prior = joint, gaussian = list(
      likelihood = bt_gaussian(design, y, random = list(g = list(Z = design$matrix[, 1, drop = FALSE], group = g))), coefficients = coefficients,
      sd = "sigma", loadings = list(g = matrix(sd$relative))))
    model <- bind()
    joint <- bt_r2_gate_prior(model, budget)
    list(program = p, budget = budget, model = if (is.null(joint)) model else bind(joint))
  }
  draw <- function(case, n = 1e5) {
    draws <- bt_with_seed(1, bt_prior_draws(case$model, n))
    bt_r2_draws(case$budget, bt_program_values(case$program, draws$values, design), draws$gates)
  }

  # y ~ s(x) + w + (1 | g) has three units with a third of the R-squared each.
  case <- declare("remove", 1, 1)
  expect_identical(case$budget$units, c("s(x, k = 5)", "w", "random_intercept"))
  shares <- draw(declare("redistribute", 1, 1))
  both <- rowSums(shares$variance[, 1:2]) / rowSums(shares$variance)
  within <- shares$variance[, 1] / rowSums(shares$variance[, 1:2])
  expect_lt(abs(mean(within) - .5), .005)
  expect_lt(max(abs(stats::quantile(within, 1:9 / 10) - 1:9 / 10)), .01)
  open <- shares$variance[, 3] > 0
  expect_lt(max(abs(c(mean(both[open]) - 1 / 3, mean(both[!open]) - 1 / 2))), .005)

  for (action in c("remove", "redistribute")) for (probability in list(c(.5, .5), c(1, .5), c(0, 1))) {
    case <- declare(action, probability[1], probability[2])
    r <- draw(case)
    for (leaf in which(case$budget$leaves$probability > 0)) {
      own <- r$variance[, leaf] / (1 + rowSums(r$variance))
      law <- bt_r2_law(case$model, case$budget, leaf)(c(.05, .2, .6))
      expect_lt(max(abs(vapply(c(.05, .2, .6), function(a) mean(own < a), 0) - law$below)), 4.5 * .5 / sqrt(1e5))
    }
  }
  expect_error(bt_r2_budget(bt_program(), prior_R2(concentration = c(x = 1, w = 1)), design, stats::setNames(rep(1, 3), c(parts, "w")), smooths = parts[2]),
               "s(x, k = 5)", fixed = TRUE, class = "BayesTools_r2_error")

  skip_if_not_installed("rjags")
  for (action in c("remove", "redistribute")) for (probability in list(c(.5, .5), c(1, 1), c(1, 0))) {
    case <- declare(action, probability[1], probability[2])
    joint <- bt_gaussian_sampler(case$model, budget = bt_r2_sampler(case$model, case$budget), sd = "sigma",
                                 coefficients = stats::setNames(list(1), design$ids[1]))
    expect_same_posterior(case$model, joint)
  }
})

test_that("a budget without any part has no gate of its total", {
  design <- bt_design(~ x, data.frame(x = 1:5))
  p <- bt_program()
  bt_r2_budget(p, prior_R2(inclusion = 0, total_inclusion = .45), design, c(x = 0))
  expect_length(p$events, 0L)
})

test_that("the joint sampler covers budgets whose terms are excluded", {
  skip_if_not_installed("rjags")
  # Without any gate, the last parts of the budget have no effect on the data.
  set.seed(8)
  d <- data.frame(x = stats::rnorm(40), z = stats::rnorm(40), v = stats::rnorm(40))
  design <- bt_design(~ x + z + v, d)
  y <- .5 * d$x + stats::rnorm(40)
  # So do terms that only the concentrations name.
  for (included in list(c(x = 1, z = 0, v = 0), c(x = 0, z = 0, v = 0), c(x = 1))) {
    design <- bt_design(stats::reformulate(names(included)), d)
    p <- bt_program(list(sigma = prior("lognormal", list(0, 1))))
    budget <- bt_r2_budget(p, prior_R2(concentration = c(x = 1, z = 1, v = 1)), design, included)
    p$primitive("intercept", prior("normal", list(0, 2)))
    coefficients <- c(p$define("coefficient1"), unlist(lapply(names(included), function(term) bt_r2_coefficients(p, budget, term, "sigma"))))
    model <- bt_regression(design, bt_program_code(p), list(), p$priors, p$nulls,
                           gaussian = list(coefficients = coefficients, sd = "sigma", likelihood = bt_gaussian(design, y)))
    expect_length(model$gates, 0L)
    expect_same_posterior(model, bt_gaussian_sampler(model, budget = bt_r2_sampler(model, budget), sd = "sigma",
                                                     coefficients = stats::setNames(list(1), design$ids[1])))
  }
})
