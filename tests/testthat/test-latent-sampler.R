# A grid evaluates the posterior of a mixed model with two rows per group.
expect_latent_posterior <- function(family, size) {
  skip_if_not_installed("rjags")
  case <- latent_case(family)
  model <- latent_model(case)
  expected <- latent_reference(case, size)
  run <- function(control) {
    fit <- bt_fit(model, chains = 2, sample = 12000, burnin = 1000, adapt = 1000, seed = 4, silent = TRUE, samplers = control)
    x <- latent_values(case, as.matrix(fit$population))
    batch <- rowsum(unname(x), rep(1:48, each = 500)) / 500
    expect_lt(max(abs(colMeans(x) - expected) / (apply(batch, 2, stats::sd) / sqrt(48))), 4.5, label = paste("deviation for", family))
    fit
  }
  alone <- run(NULL)
  expect_true("BayesTools::LatentRows" %in% names(alone$execution$samplers))
  scale <- if (family == "student") list(sd = "sigma")
  unit <- stats::setNames(rep(list(1), length(case$design$ids)), case$design$ids)
  joint <- run(list(gaussian = do.call(bt_gaussian_sampler, c(list(model, unit, list(tau = list(rows = list(g = 1)))), scale))))
  expect_true("BayesTools::GaussianReduced" %in% names(joint$execution$samplers))
  expect_false(any(c("BayesTools::LatentRows", "base::Slice") %in% names(joint$execution$samplers)))
  joint
}

test_that("logistic and probit mixed models reproduce the posterior", {
  fit <- bt_refit(expect_latent_posterior("logit", 30), sample = 100)
  expect_identical(nrow(as.matrix(fit$population)), 24200L)
  expect_latent_posterior("probit", 30)
})

test_that("Poisson mixed models reproduce the posterior", {
  expect_latent_posterior("poisson", 30)
})

test_that("negative binomial mixed models reproduce the posterior", {
  expect_latent_posterior("negbinomial", 17)
})

test_that("mixed models with t errors reproduce the posterior", {
  expect_latent_posterior("student", 17)
})

test_that("the latent variables and effects of a likelihood have starts", {
  case <- latent_case("logit")
  model <- latent_model(case)
  starts <- list(btLatent = c(case$trials / 4, case$y - case$trials / 2), btEffect = numeric(10))
  expect_equal(.auxiliary_starts(model, NULL), starts, ignore_attr = TRUE)
  own <- list(btEffect = rep(1, 10), tau = 2)
  expect_equal(.auxiliary_starts(model, own)[c("btLatent", "btEffect", "tau")], c(starts[1], own), ignore_attr = TRUE)
  chains <- .auxiliary_starts(model, list(list(tau = 1), own))
  expect_equal(chains[[1]][c("tau", "btLatent", "btEffect")], c(list(tau = 1), starts), ignore_attr = TRUE)
  expect_equal(chains[[2]]$btEffect, own$btEffect)
  plain <- bt_model("model { y ~ dbin(p, 4) }", list(y = 2), list(p = prior("beta", list(1, 1))))
  expect_null(.auxiliary_starts(plain, NULL))
})

test_that("bindings of likelihoods with latent variables are checked", {
  case <- latent_case("logit")
  bad <- "bt_invalid_model"
  terms <- list(g = list(Z = matrix(1, 20, 1), group = case$group))
  expect_error(bt_latent_gaussian(case$design, case$y, "logit", case$trials, random = terms, max_work = 1), class = "bt_gaussian_work_error")
  expect_error(latent_model(case, sd = "tau"), class = bad)
  expect_error(latent_model(case, shape = "tau"), class = bad)
  expect_error(latent_model(case, effects = case$binding$effects[-1]), "auxiliary law per group effect", class = bad)
  expect_error(latent_model(case, replay = character()), class = bad)
  counts <- latent_case("negbinomial")
  expect_error(latent_model(counts, shape = -1), "Supply the 'shape'", class = bad)
  expect_error(latent_model(counts, shape = NULL), "Supply the 'shape'", class = bad)

  # The reduction assumes standard normal innovations and the same design.
  wide <- case
  wide$auxiliary[[3]] <- prior("normal", list(0, 2))
  expect_error(latent_model(wide), "standard normal", class = bad)
  other <- case
  other$design <- bt_design(~ x, transform(case$data, x = 2 * x), scale = FALSE)
  names(other$laws)[1:2] <- other$design$ids
  expect_error(latent_model(other), "same design", class = bad)
})

test_that("joint budget updates reproduce the posterior of rare events", {
  skip_if_not_installed("rjags")
  set.seed(35)
  group <- rep(1:6, each = 4)
  data <- data.frame(x = stats::rnorm(24))
  trials <- rep(c(1, 4, 30, 60), 6)
  y <- stats::rbinom(24, trials, stats::plogis(-4 + .6 * data$x + stats::rnorm(6, 0, .5)[group]))
  design <- bt_design(~ x, data)
  X <- design$matrix
  effects <- sprintf("z%d", 1:6)
  half <- function(law) { law$weight <- .5; law }
  laws <- c(stats::setNames(list(prior("normal", list(-3, 1)), half(prior("normal", list(0, 1), prior_weights = 1))), design$ids),
            list(r = prior("beta", list(1, 3)), part = prior("beta", list(1, 1.5)), random = half(prior("point", list(1)))))
  code <- c("W <- r / (1 - r)", "slope <- sqrt(W * part) * coefficient2 / (abs(coefficient2) + equals(coefficient2, 0))",
            "loading <- sqrt(W * (1 - part)) * random")
  model <- bt_regression(design, code, list(), laws,
    nulls = c(stats::setNames(list(prior("point", list(0), prior_weights = .5)), design$ids[2]),
              list(random = prior("point", list(0), prior_weights = .5))),
    auxiliary = stats::setNames(rep(list(prior("normal", list(0, 1))), 6), effects),
    gaussian = list(likelihood = bt_latent_gaussian(design, y, "logit", trials, random = list(g = list(Z = matrix(1, 24, 1), group = group))),
      coefficients = c("coefficient1", "slope"), loadings = list(g = matrix("loading")), effects = effects,
      replay = c(sprintf("u[%d] <- loading * %s", 1:6, effects),
                 "for (i in 1:N) { y[i] ~ dbin(ilogit(coefficient1 * X[i,1] + slope * X[i,2] + u[g[i]]), trials[i]) }"),
      replay_data = list(y = y, trials = trials, g = group)))
  joint <- bt_gaussian_sampler(model, budget = list(r2 = "r", parts = "part", units = list(
    list(coefficients = design$ids[2], columns = 2L, map = matrix(1), gate = "x"), list(random = "random", rows = list(g = 1)))))
  fit <- bt_fit(model, chains = 2, sample = 15000, burnin = 500, adapt = 1000, seed = 6, silent = TRUE,
                samplers = list(gates = TRUE, blocks = TRUE, gaussian = joint))
  used <- names(fit$execution$samplers)
  expect_true("BayesTools::GaussianReduced" %in% used)
  expect_false("BayesTools::LatentRows" %in% used)
  values <- function(b0, gate, r, part, sign, z) {
    W <- r / (1 - r)
    slope <- gate[, 1] * sqrt(W * part) * sign
    u <- gate[, 2] * sqrt(W * (1 - part)) * z
    cbind(b0, b0^2, gate, gate[, 1] * gate[, 2], r, log(W), part, slope, u[, 1:3], z[, 4], z[, 5]^2)
  }
  draws <- as.matrix(fit$population)
  x <- values(draws[, design$ids[1]], fit$events[, c("x", "random")] == 1, draws[, "r"], draws[, "part"],
              sign(draws[, design$ids[2]]), draws[, effects])

  # Means and errors of 1.6e7 independent draws from the prior, weighted by
  # the likelihood (effective sample size 205,000)
  expected <- c(-3.48604, 12.23652, .84285, .52734, .44014, .32770, -.91998, .49453, .43060, -.12052, .11340, .18027, -.25879, .95562)
  error <- c(.00086, .00670, .00040, .00105, .00121, .00054, .00268, .00046, .00109, .00129, .00142, .00139, .00213, .00315)
  batch <- rowsum(unname(x), rep(1:60, each = 500)) / 500
  expect_lt(max(abs(colMeans(x) - expected) / sqrt(error^2 + apply(batch, 2, stats::var) / 60)), 4.5)
})

test_that("a total is sampled over the flat likelihood of separated data", {
  skip_if_not_installed("rjags")
  # The coefficient sqrt(r / (1 - r)) has a uniform r and 100 trials on each
  # side of zero that the sign of x separates.
  data <- data.frame(x = rep(c(-1, 1), 20))
  design <- bt_design(~ x, data, scale = FALSE)
  X <- design$matrix
  model <- bt_regression(design, "slope <- sqrt(r / (1 - r)) * coefficient2 / abs(coefficient2)", list(),
    c(stats::setNames(list(prior("point", list(0)), prior("normal", list(0, 1))), design$ids), list(r = prior("beta", list(1, 1)))),
    gaussian = list(likelihood = bt_latent_gaussian(design, 5 * (data$x > 0), "logit", rep(5, 40)), coefficients = c("coefficient1", "slope"),
      effects = character(), replay = "for (i in 1:N) { y[i] ~ dbin(ilogit(slope * X[i,2]), 5) }", replay_data = list(y = 5 * (data$x > 0))))
  joint <- bt_gaussian_sampler(model, budget = list(r2 = "r", parts = character(), units = list(
    list(coefficients = design$ids[2], columns = 2L, map = matrix(1)))))
  fit <- bt_fit(model, chains = 2, sample = 10000, burnin = 500, adapt = 500, seed = 6, silent = TRUE,
                samplers = list(gaussian = joint))
  draws <- as.matrix(fit$population)
  slope <- sqrt(draws[, "r"] / (1 - draws[, "r"])) * sign(draws[, design$ids[2]])
  density <- function(b) stats::plogis(b)^200 * b / (1 + b^2)^2
  above <- function(at) stats::integrate(density, at, Inf, rel.tol = 1e-10)$value
  at <- c(5, 8, 12, 20)
  x <- outer(slope, at, ">")
  batch <- rowsum(1 * x, rep(1:40, each = 500)) / 500
  error <- apply(batch, 2, stats::sd) / sqrt(40)
  expect_lt(max(abs(colMeans(x) - vapply(at, above, 0) / above(0)) / error), 4.5)
  expect_lt(max(error), .012)
})
