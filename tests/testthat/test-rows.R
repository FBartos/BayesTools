# A model with a predictor for the mean and for one other parameter, each with
# group effects and gates. Outliers are responses that the model does not fit.
rows_case <- function(family, groups = 12L, outliers = FALSE) {
  set.seed(5)
  n <- groups * 5L
  g <- rep(seq_len(groups), each = 5L)
  x <- stats::rnorm(n)
  a <- stats::rnorm(groups, 0, .7)
  b <- .3 * a + stats::rnorm(groups, 0, .4)
  mean <- .8 + .3 * x + a[g] + b[g] * x
  spread <- stats::rnorm(groups, 0, .35)[g] + .2 * x
  y <- switch(family, gaussian = mean + exp(spread - .2) * if (outliers) stats::rt(n, 1.5) else stats::rnorm(n), student = mean + exp(spread - .2) * stats::rt(n, 4),
              negbinomial = stats::rnbinom(n, mu = exp(mean), size = exp(spread + .7)))
  other <- if (family == "negbinomial") "shape" else "sigma"
  data <- data.frame(x)
  first <- bt_design(~ x, data, scale = FALSE)
  second <- bt_design(~ x, data, prefix = other, scale = FALSE)
  predictors <- list(list(design = first, random = list(g = list(Z = cbind(1, x), group = g))),
                     list(design = second, random = list(h = list(Z = matrix(1, n, 1), group = g))))
  rows <- bt_rows(y, family, stats::setNames(predictors, c("mu", other)))
  normal <- function(mean, sd) prior("normal", list(mean, sd))
  half <- function(sd) prior("normal", list(0, sd), list(0, Inf))
  zero <- prior("point", list(0))
  ids <- rows$design$ids
  effects <- c(sprintf("z%d", seq_len(2L * groups)), sprintf("v%d", seq_len(groups)))
  list(rows = rows, ids = ids, y = y, x = x, g = g, groups = groups, other = other, effects = effects, family = family,
       laws = c(stats::setNames(list(normal(0, 2), normal(0, 1), normal(0, 1), normal(0, .5)), ids),
                list(t1 = half(1), t2 = half(1), rho = prior("uniform", list(-1, 1)), tv = half(.7)),
                if (family == "student") list(nu = prior("gamma", list(2, .1), list(1, Inf)))),
       nulls = stats::setNames(rep(list(zero), 4L), c(ids[2L], ids[4L], "t2", "tv")),
       loadings = list(g = matrix(c("t1", "rho * t2", "0", "t2 * sqrt(1 - rho * rho)"), 2), h = matrix("tv")))
}

rows_model <- function(case, nulls = case$nulls, laws = case$laws, ...) {
  bt_regression(case$rows$design, character(), list(), laws, nulls,
                auxiliary = stats::setNames(rep(list(prior("normal", list(0, 1))), length(case$effects)), case$effects),
                gaussian = utils::modifyList(list(likelihood = case$rows, loadings = case$loadings, effects = case$effects,
                                                  scalars = if (case$family == "student") c(nu = "nu")), list(...)))
}

rows_samplers <- function(case, model) {
  unit <- function(ids) stats::setNames(rep(list(1), length(ids)), ids)
  list(bt_gaussian_sampler(model, unit(case$ids[1:2]), list(t1 = list(rows = list(g = 1)), t2 = list(rows = list(g = 2))),
                           correlations = c(rho = "g"), predictor = "mu"),
       bt_gaussian_sampler(model, unit(case$ids[3:4]), list(tv = list(rows = list(h = 1))), predictor = case$other))
}

# The same posterior from the samplers of JAGS
rows_reference <- function(case) {
  law <- switch(case$family, gaussian = "dnorm(m[i], exp(-2 * l[i]))", student = "dt(m[i], exp(-2 * l[i]), nu)",
                negbinomial = "dnegbin(1 / (1 + exp(m[i] - l[i])), exp(l[i]))")
  id <- case$ids
  syntax <- c("model {", sprintf("for (i in 1:n) { m[i] <- B1 + B2 * x[i] + t1 * z[g[i], 1] + t2 * (rho * z[g[i], 1] + sqrt(1 - rho * rho) * z[g[i], 2]) * x[i]
      l[i] <- B3 + B4 * x[i] + tv * v[g[i]]
      y[i] ~ %s }", law), "for (k in 1:G) { z[k, 1] ~ dnorm(0, 1); z[k, 2] ~ dnorm(0, 1); v[k] ~ dnorm(0, 1) }", "}")
  laws <- case$laws
  names(laws)[1:4] <- names <- paste0("B", 1:4)
  nulls <- case$nulls
  names(nulls)[1:2] <- c("B2", "B4")
  model <- bt_model(paste(syntax, collapse = "\n"), list(y = case$y, x = case$x, g = case$g, n = length(case$y), G = case$groups), laws, nulls = nulls)
  list(model = model, names = stats::setNames(c(id, setdiff(names(laws), names)), names(laws)))
}

test_that("rows have the densities of their families", {
  set.seed(1)
  y <- c(-2, 0, .3, 1, 4, 30)
  counts <- c(0, 0, 1, 3, 20, 1e4)
  design <- function(id) list(design = bt_design(~ 1, data.frame(y), prefix = id))
  all <- function(ids) lapply(stats::setNames(nm = ids), design)
  eta <- matrix(stats::rnorm(12, 0, 2), 6)
  log_sd <- matrix(stats::rnorm(12, 0, 1.5), 6)
  weights <- c(1, 2, .5, 1, 3, 1)
  expect_equal(bt_row_loglik(bt_rows(y, "gaussian", all(c("mu", "sigma")), size = weights), list(mu = eta, sigma = log_sd)),
               stats::dnorm(y, eta, exp(log_sd) / sqrt(weights), log = TRUE), ignore_attr = TRUE)
  expect_equal(bt_row_loglik(bt_rows(y, "gaussian", all("mu")), list(mu = eta, sigma = c(.5, 2))),
               stats::dnorm(y, eta, rep(c(.5, 2), each = 6), log = TRUE), ignore_attr = TRUE)
  student <- function(nu) stats::dt((y - eta) / exp(log_sd), nu, log = TRUE) - log_sd
  expect_equal(bt_row_loglik(bt_rows(y, "student", all(c("mu", "sigma"))), list(mu = eta, sigma = log_sd, nu = c(.4, 3e3))),
               student(rep(c(.4, 3e3), each = 6)), ignore_attr = TRUE, tolerance = 1e-9)
  nu <- matrix(stats::rnorm(12, 1, 2), 6)
  expect_equal(bt_row_loglik(bt_rows(y, "student", all(c("mu", "sigma", "nu"))), list(nu = nu, mu = eta, sigma = log_sd)),
               student(1 + exp(nu)), ignore_attr = TRUE, tolerance = 1e-9)
  for (shape in list(log_sd, log_sd + 9)) {
    expect_equal(bt_row_loglik(bt_rows(counts, "negbinomial", all(c("mu", "shape"))), list(mu = eta, shape = shape)),
                 stats::dnbinom(counts, mu = exp(eta), size = exp(shape), log = TRUE), ignore_attr = TRUE, tolerance = 1e-8)
  }
})

test_that("Gaussian forms of rows have the likelihood as their mean", {
  # E exp(k d - w (x1^2 - x0^2) / 2) over their law at x0 is the ratio of the
  # likelihoods at x1 = x0 + d and x0.
  y <- c(-3, -.5, .01, 1, 4)
  sd <- c(0, .3, -.5, 1, .7)
  set.seed(2)
  for (nu in c(.7, 4)) for (shift in c(-.5, .4)) {
    rows <- bt_rows(y, "student", lapply(stats::setNames(nm = c("mu", "sigma")), function(id) list(design = bt_design(~ 1, data.frame(y), prefix = id))))
    form <- .Call(BayesTools:::C_bt_row_draws, as.double(rows$data), c(numeric(5), sd), log(nu), 1L, 20000L)
    ratio <- exp(form[6:10, ] * shift - form[1:5, ] * shift^2 / 2)
    expected <- stats::dt((y - shift) / exp(sd), nu) / stats::dt(y / exp(sd), nu)
    expect_lt(max(abs(rowMeans(ratio) - expected) / (apply(ratio, 1, stats::sd) / sqrt(20000))), 4.5)
  }
})

test_that("models with predictors for two parameters reproduce the posterior", {
  skip_if_not_installed("rjags")
  for (family in c("gaussian", "negbinomial", "outliers")) {
    case <- if (family == "outliers") rows_case("gaussian", outliers = TRUE) else rows_case(family)
    model <- rows_model(case)
    summaries <- function(fit, gates, names) {
      x <- as.matrix(fit$population)[, names(names)]
      scales <- names %in% c("t1", "tv")
      x[, scales] <- log(pmax(x[, scales], 1e-2))
      x <- cbind(x, fit$events[, gates], x[, 1L]^2, x[, 3L]^2, x[, 6L]^2)
      batch <- rowsum(unname(x), rep(1:40, each = nrow(x) / 40)) / (nrow(x) / 40)
      list(mean = colMeans(x), error = apply(batch, 2, stats::var) / 40)
    }
    fit <- bt_fit(model, chains = 2, sample = 5000, burnin = 500, adapt = 1000, seed = 2, silent = TRUE,
                  samplers = list(gates = TRUE, gaussian = rows_samplers(case, model)))
    expect_identical(names(fit$execution$samplers), rep("BayesTools::GaussianReduced", 2))
    plain <- rows_reference(case)
    old <- bt_fit(plain$model, chains = 2, sample = 10000, burnin = 1000, adapt = 1000, seed = 3, silent = TRUE, samplers = list(gates = TRUE))
    new <- summaries(fit, names(model$gates), stats::setNames(nm = unname(plain$names)))
    old <- summaries(old, names(plain$model$gates), plain$names)
    expect_lt(max(abs(new$mean - old$mean) / sqrt(new$error + old$error + 1e-20)), 4.5, label = paste("deviation for", family))
  }
})

test_that("the graph given the effects has the likelihood", {
  skip_if_not_installed("rjags")
  case <- rows_case("student", 4L)
  model <- rows_model(case, list())
  fit <- bt_fit(model, chains = 1, sample = 20, burnin = 10, adapt = 100, seed = 2, silent = TRUE, samplers = list(gaussian = rows_samplers(case, model)))
  draws <- as.matrix(fit$population)
  x <- draws[c(1, 11), ]
  z <- lapply(1:2, function(s) matrix(x[s, sprintf("z%d", 1:8)], 4))
  linear <- lapply(1:2, function(s) {
    p <- x[s, ]
    u <- p[["t1"]] * z[[s]][case$g, 1]
    w <- p[["t2"]] * (p[["rho"]] * z[[s]][case$g, 1] + sqrt(1 - p[["rho"]]^2) * z[[s]][case$g, 2])
    list(mu = p[[case$ids[1]]] + p[[case$ids[2]]] * case$x + u + w * case$x,
         sigma = p[[case$ids[3]]] + p[[case$ids[4]]] * case$x + p[["tv"]] * p[sprintf("v%d", 1:4)][case$g])
  })
  value <- function(name) vapply(linear, `[[`, numeric(20), name)
  expected <- colSums(bt_row_loglik(case$rows, list(mu = value("mu"), sigma = value("sigma"), nu = unname(x[, "nu"]))))
  score <- bt_jags_target(fit)
  expect_equal(diff(vapply(1:2, function(s) score(x[s, ]), 0)), diff(expected), tolerance = 1e-8)
})

test_that("predictors are named by their parameters", {
  case <- rows_case("gaussian")
  expect_identical(case$rows$design$terms, c("intercept", "x", "sigma_intercept", "sigma_x"))
  expect_identical(case$rows$design$variables, c("x", "sigma_x"))
  # Priors by term, and one shared prior for all slopes of the mean
  laws <- case$laws[-(1:4)]
  normal <- prior("normal", list(0, 1))
  model <- bt_regression(case$rows$design, character(), list(),
    c(list(intercept = normal, x = normal, sigma_intercept = normal, sigma_x = normal), laws),
    auxiliary = stats::setNames(rep(list(normal), length(case$effects)), case$effects),
    gaussian = list(likelihood = case$rows, loadings = case$loadings, effects = case$effects))
  expect_named(model$priors, c(case$ids, names(laws)), ignore.order = TRUE)
  data <- data.frame(x = 1:3, sigma_x = 3:1)
  parts <- list(mu = list(design = bt_design(~ sigma_x, data)), sigma = list(design = bt_design(~ x, data, prefix = "sigma")))
  expect_error(bt_rows(1:3, "gaussian", parts), "Several predictors", class = "bt_error")
})

test_that("declarations of rows are checked", {
  case <- rows_case("student")
  bad <- "bt_invalid_model"
  y <- c(1, 2, 0)
  own <- function(id = "mu") stats::setNames(list(list(design = bt_design(~ 1, data.frame(y), prefix = id))), id)
  expect_error(bt_rows(y, "weibull", own()), "family", class = bad)
  expect_error(bt_rows(y, "gaussian", own("sigma")), "'mu' first", class = bad)
  expect_error(bt_rows(y, "gaussian", c(own(), own("nu"))), "named by the parameters", class = bad)
  expect_error(bt_rows(y + .5, "negbinomial", own()), "whole-number", class = bad)
  expect_error(bt_rows(y, "negbinomial", own(), size = 1:3), "size", class = bad)
  expect_error(bt_rows(y[-1], "gaussian", own()), "one row per observation", class = bad)
  one <- list(Z = matrix(1, 3, 1), group = 1:3)
  twice <- c(own(), own("sigma"))
  twice$mu$random <- twice$sigma$random <- list(g = one)
  expect_error(bt_rows(y, "gaussian", twice), "name of its own", class = bad)
  expect_error(bt_rows(y, "gaussian", twice["mu"], max_work = 1), class = "bt_gaussian_work_error")
  expect_error(rows_model(case, scalars = NULL), "'scalars' 'nu'", class = bad)
  expect_error(rows_model(case, scalars = c(nu = -1)), "scalars", class = bad)
  expect_error(rows_model(case, effects = case$effects[-1]), "auxiliary law per group effect", class = bad)
  expect_error(rows_model(case, sd = "t1"), "Bind this likelihood", class = bad)
  model <- rows_model(case)
  expect_error(bt_gaussian_sampler(model, predictor = "nu"), "predictor", class = "BayesTools_sampler_declaration_error")
  expect_error(bt_fit(model, chains = 1, sample = 10), "Declare a sampler of the random effects of 'mu'", class = "BayesTools_sampler_unavailable")
  expect_error(bt_fit(model, chains = 1, sample = 10, samplers = list(gaussian = rows_samplers(case, model)[1])), "'sigma'", class = "BayesTools_sampler_unavailable")
  # One SD of the effects on both parameters
  tied <- case
  tied$laws$tv <- tied$nulls$tv <- NULL
  tied$loadings$h <- matrix("t1")
  model <- rows_model(tied)
  samplers <- list(bt_gaussian_sampler(model, loadings = list(t1 = list(rows = list(g = 1))), predictor = "mu"), bt_gaussian_sampler(model, predictor = "sigma"))
  skip_if_not_installed("rjags")
  expect_error(bt_fit(model, chains = 1, sample = 10, silent = TRUE, samplers = list(gaussian = samplers)), "Another parameter of the likelihood")
})

test_that("draws of the parameters of rows are checked", {
  case <- rows_case("student")
  bad <- "bt_invalid_model"
  expect_error(bt_row_loglik(case$rows, list(mu = 1)), "parameters", class = bad)
  expect_error(bt_row_loglik(case$rows, list(mu = matrix(0, 60, 1), sigma = matrix(0, 60, 1), nu = -1)), "positive 'nu'", class = bad)
})
