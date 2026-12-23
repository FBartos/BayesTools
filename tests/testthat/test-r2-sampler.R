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

test_that("the compiled budget joins the sampler", {
  skip_if_not_installed("rjags")
  # With small concentrations the open leaves can have a tiny share.
  for (kernel in c("exact", "normal", "laplace")) for (action in c("remove", "redistribute")) {
    case <- budget_model(bt_r2(concentration = if (action == "remove") 1 else .25, inclusion = list(x = .5, "x | g" = .5, "1 | h" = .5),
                               gate_action = action, kernel = kernel), terms = c(x = .5, f = 1))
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
      gaussian = list(likelihood = bt_latent_gaussian(design, successes, "logit", trials), coefficients = coefficients, effects = character(),
        replay = sprintf("for (i in 1:N) { y[i] ~ dbin(ilogit(%s * X[i,1] + %s * X[i,2] + %s * X[i,3] + %s * X[i,4]), trials[i]) }",
                         coefficients[1], coefficients[2], coefficients[3], coefficients[4]), replay_data = list(y = successes, trials = trials)))
    expect_same_posterior(model, bt_gaussian_sampler(model, budget = bt_r2_sampler(model, budget),
                                                     coefficients = stats::setNames(list(1), design$ids[1])))
  }
})
