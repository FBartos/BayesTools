# A model with a predictor for the mean and for one other parameter, each with
# group effects and gates. Outliers are responses that the model does not fit.
# With an average SD, the parameter 's' is its value and the unit of the effects
# on the mean.
rows_case <- function(family, groups = 12L, outliers = FALSE, average = FALSE) {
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
  weights <- if (average) rep_len(c(1, 2, .5), n)
  rows <- bt_rows(y, family, stats::setNames(predictors, c("mu", other)), size = weights, average = average)
  normal <- function(mean, sd) prior("normal", list(mean, sd))
  half <- function(sd) prior("normal", list(0, sd), list(0, Inf))
  zero <- prior("point", list(0))
  ids <- rows$design$ids
  effects <- c(sprintf("z%d", seq_len(2L * groups)), sprintf("v%d", seq_len(groups)))
  slope <- normal(0, 1)
  if (average) attr(slope, "multiply_by") <- "s"
  list(rows = rows, ids = ids, y = y, x = x, g = g, groups = groups, other = other, effects = effects, family = family, weights = weights,
       laws = c(stats::setNames(list(normal(0, 2), slope, if (average) zero else normal(0, 1), normal(0, .5)), ids),
                if (average) list(s = prior("lognormal", list(0, 1))),
                list(t1 = half(1), t2 = half(1), rho = prior("uniform", list(-1, 1)), tv = half(.7)),
                if (family == "student") list(nu = prior("gamma", list(2, .1), list(1, Inf)))),
       nulls = stats::setNames(rep(list(zero), 4L), c(ids[2L], ids[4L], "t2", "tv")),
       loadings = list(g = matrix(c("t1", "rho * t2", "0", "t2 * sqrt(1 - rho * rho)"), 2), h = matrix("tv")))
}

rows_model <- function(case, nulls = case$nulls, laws = case$laws, ...) {
  bt_regression(case$rows$design, character(), list(), laws, nulls,
                auxiliary = stats::setNames(rep(list(prior("normal", list(0, 1))), length(case$effects)), case$effects),
                gaussian = utils::modifyList(list(likelihood = case$rows, loadings = case$loadings, effects = case$effects,
                                                  scalars = c(if (case$family == "student") c(nu = "nu"), if (!is.null(case$weights)) c(average = "s"))), list(...)))
}

rows_samplers <- function(case, model) {
  unit <- function(ids) stats::setNames(rep(list(1), length(ids)), ids)
  average <- !is.null(case$weights)
  list(bt_gaussian_sampler(model, if (average) stats::setNames(list(1, "s"), case$ids[1:2]) else unit(case$ids[1:2]), sd = if (average) "s", lapply(list(t1 = 1, t2 = 2), function(row) list(rows = list(g = row), multiplier = if (average) "s" else 1)),
                           correlations = c(rho = "g"), predictor = "mu"),
       bt_gaussian_sampler(model, unit(case$ids[if (average) 4L else 3:4]), list(tv = list(rows = list(h = 1))), predictor = case$other))
}

# The same posterior from the samplers of JAGS
rows_reference <- function(case) {
  law <- switch(case$family, gaussian = "dnorm(m[i], exp(-2 * l[i]))", student = "dt(m[i], exp(-2 * l[i]), nu)",
                negbinomial = "dnegbin(1 / (1 + exp(m[i] - l[i])), exp(l[i]))")
  id <- case$ids
  average <- !is.null(case$weights)
  if (average) law <- "dnorm(m[i], w[i] * exp(-2 * l[i]))"
  syntax <- c("model {", sprintf("for (i in 1:n) { m[i] <- B1 + %1$s * (B2 * x[i] + t1 * z[g[i], 1] + t2 * (rho * z[g[i], 1] + sqrt(1 - rho * rho) * z[g[i], 2]) * x[i])
      l[i] <- %2$s B4 * x[i] + tv * v[g[i]]
      y[i] ~ %3$s }", if (average) "s" else "1", if (average) "log(s) - shift +" else "B3 +", law),
      if (average) "for (i in 1:n) { e[i] <- w[i] * exp(2 * (B4 * x[i] + tv * v[g[i]])) }
      shift <- .5 * log(sum(e) / sum(w))", "for (k in 1:G) { z[k, 1] ~ dnorm(0, 1); z[k, 2] ~ dnorm(0, 1); v[k] ~ dnorm(0, 1) }", "}")
  laws <- case$laws
  names(laws)[1:4] <- names <- paste0("B", 1:4)
  if (average) {
    laws$B3 <- NULL
    attr(laws$B2, "multiply_by") <- NULL
  }
  nulls <- case$nulls
  names(nulls)[1:2] <- c("B2", "B4")
  model <- bt_model(paste(syntax, collapse = "\n"), c(list(y = case$y, x = case$x, g = case$g, n = length(case$y), G = case$groups), if (average) list(w = case$weights)), laws, nulls = nulls)
  list(model = model, names = stats::setNames(c(if (average) id[-3L] else id, setdiff(names(laws), names)), names(laws)))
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
  # The predictor spreads the variances around their weighted average.
  spread <- sweep(exp(2 * log_sd), 2, colSums(weights * exp(2 * log_sd)) / sum(weights), "/")
  sd <- rep(c(.5, 2), each = 6) * sqrt(spread)
  expect_equal(bt_row_loglik(bt_rows(y, "gaussian", all(c("mu", "sigma")), size = weights, average = TRUE), list(mu = eta, sigma = log_sd, average = c(.5, 2))),
               stats::dnorm(y, eta, sd / sqrt(weights), log = TRUE), ignore_attr = TRUE)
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

test_that("rows have the densities of positive, bounded and inflated responses", {
  set.seed(3)
  n <- 7L
  design <- function(id) list(design = bt_design(~ 1, data.frame(y = numeric(n)), prefix = id))
  all <- function(ids) lapply(stats::setNames(nm = ids), design)
  draw <- function(sd) matrix(stats::rnorm(2 * n, 0, sd), n)
  m <- draw(1.5)
  s <- draw(1.5)
  e <- draw(2)
  value <- function(family, y, parameters, scalars = NULL, size = NULL) {
    unname(bt_row_loglik(bt_rows(y, family, all(names(parameters)), size = size), c(parameters, scalars)))
  }
  same <- function(a, b) expect_equal(a, unname(b), tolerance = 1e-9, ignore_attr = TRUE)
  y <- c(1e-4, .02, .3, 1, 4, 30, 2e3)
  gamma <- function(mean, shape) stats::dgamma(y, shape, shape / mean, log = TRUE)
  same(value("gamma", y, list(mu = m, shape = s)), gamma(exp(m), exp(s)))
  same(value("gamma", y, list(mu = log(y) + m / 1e3, shape = s + 12)), gamma(y * exp(m / 1e3), exp(s + 12)))
  same(value("gamma", y, list(mu = m), list(shape = c(.3, 5))), gamma(exp(m), rep(c(.3, 5), each = n)))
  same(value("inverse_gaussian", y, list(mu = m, shape = s)),
       .5 * (s - log(2 * pi) - 3 * log(y)) - exp(s) * (y - exp(m))^2 / (2 * exp(2 * m) * y))

  y <- c(1e-9, 1e-3, .2, .5, .9, .999, 1 - 1e-9)
  phi <- exp(s + 1)
  same(value("beta", y, list(mu = m, phi = s + 1)), stats::dbeta(y, phi * stats::plogis(m), phi * stats::plogis(-m), log = TRUE))
  trials <- c(1, 1, 4, 10, 10, 50, 3)
  y <- c(0, 1, 0, 3, 10, 21, 2)
  a <- phi * stats::plogis(m)
  b <- phi * stats::plogis(-m)
  same(value("beta_binomial", y, list(mu = m, phi = s + 1), size = trials), lchoose(trials, y) + lbeta(y + a, trials - y + b) - lbeta(a, b))
  # with little overdispersion it is binomial
  expect_equal(value("beta_binomial", y, list(mu = m), list(phi = c(1e9, 1e10)), trials), stats::dbinom(y, trials, stats::plogis(m), log = TRUE), tolerance = 1e-6)
  same(value("cloglog", y, list(mu = m), size = trials), stats::dbinom(y, trials, -expm1(-exp(m)), log = TRUE))

  y <- c(0, 0, 0, 1, 3, 20, 400)
  none <- matrix(y == 0, n, 2)
  p <- stats::plogis(e)
  poisson <- stats::dpois(y, exp(m), log = TRUE)
  negbinomial <- stats::dnbinom(y, mu = exp(m), size = exp(s), log = TRUE)
  inflated <- function(density) log(p * none + (1 - p) * exp(density))
  hurdle <- function(density, zero) ifelse(none, log(p), log1p(-p) + density - log1p(-exp(zero)))
  same(value("zero_inflated_poisson", y, list(mu = m, zi = e)), ifelse(none, inflated(poisson), log1p(-p) + poisson))
  same(value("zero_inflated_negbinomial", y, list(mu = m, shape = s, zi = e)), ifelse(none, inflated(negbinomial), log1p(-p) + negbinomial))
  same(value("hurdle_poisson", y, list(mu = m, hu = e)), hurdle(poisson, -exp(m)))
  same(value("hurdle_negbinomial", y, list(mu = m, shape = s, hu = e)), hurdle(negbinomial, stats::dnbinom(0, mu = exp(m), size = exp(s), log = TRUE)))
  p <- rep(c(.2, .7), each = n)
  same(value("hurdle_negbinomial", y, list(mu = m, shape = s), list(hu = c(.2, .7))),
       hurdle(negbinomial, stats::dnbinom(0, mu = exp(m), size = exp(s), log = TRUE)))

  expect_error(value("beta", rep(1, n), list(mu = m, phi = s)), "between zero and one", class = "bt_invalid_model")
  expect_error(value("gamma", rep(0, n), list(mu = m, shape = s)), "positive", class = "bt_invalid_model")
  expect_error(value("cloglog", y, list(mu = m), size = rep(1, n)), "trials", class = "bt_invalid_model")
  expect_error(value("hurdle_poisson", y, list(mu = m), list(hu = c(.5, 1.5))), "below one", class = "bt_invalid_model")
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
  for (family in c("gaussian", "negbinomial", "outliers", "average")) {
    case <- if (family %in% c("outliers", "average")) rows_case("gaussian", outliers = family == "outliers", average = family == "average") else rows_case(family)
    model <- rows_model(case)
    summaries <- function(fit, gates, names) {
      x <- as.matrix(fit$population)[, names(names)]
      scales <- names %in% c("t1", "tv", "s")
      x[, scales] <- log(pmax(x[, scales], 1e-2))
      x <- cbind(x, fit$events[, gates], x^2)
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

test_that("densities of the mean's coefficients integrate rows with their own SDs", {
  skip_if_not_installed("rjags")
  case <- rows_case("gaussian", average = TRUE)
  model <- rows_model(case, case$nulls[case$ids[2L]])
  fit <- bt_fit(model, chains = 2, sample = 100, burnin = 100, adapt = 200, seed = 2, silent = TRUE,
                samplers = list(gates = TRUE, gaussian = rows_samplers(case, model)))
  x <- as.matrix(fit$population)
  spread <- vapply(seq_len(nrow(x)), function(i) x[i, case$ids[4L]] * case$x + x[i, "tv"] * x[i, sprintf("v%d", seq_len(case$groups))][case$g], case$y)
  row_sd <- t(spread) - log(colSums(case$weights * exp(2 * spread)) / sum(case$weights)) / 2 + log(x[, "s"])
  row_sd <- exp(row_sd)
  loadings <- cbind(x[, "t1"], x[, "rho"] * x[, "t2"], x[, "t2"] * sqrt(1 - x[, "rho"]^2))
  X <- cbind(1, case$x)
  # The other coefficient and the group effects are integrated. The slope has
  # the prior s * Normal(0, 1), or is zero.
  at <- c(0, .4)
  parts <- vapply(seq_len(nrow(x)), function(i) {
    s <- x[i, "s"]
    L <- matrix(c(loadings[i, 1:2], 0, loadings[i, 3L]), 2)
    V <- diag(row_sd[i, ]^2 / case$weights) + s^2 * tcrossprod(X %*% L) * outer(case$g, case$g, "==") + 4
    precision <- sum(case$x * solve(V, case$x)) * s^2 + 1
    mean <- sum(case$x * solve(V, case$y)) * s / precision
    odds <- exp(mean^2 * precision / 2) / sqrt(precision)
    c(odds / (1 + odds), stats::dnorm(at, mean, 1 / sqrt(precision)))
  }, c(0, 0, 0))
  weights <- stats::setNames(1, case$ids[2L])
  multipliers <- stats::setNames(list(1, "s"), case$ids[1:2])
  own <- bt_gaussian_ordinate(fit, case$rows, weights, at, sd = x[, "s"], loadings = loadings, coefficients = multipliers, row_sd = row_sd)
  expect_equal(own$values, unname(drop(parts[2:3, ] %*% parts[1L, ])) / sum(parts[1L, ]), tolerance = 1e-8)
  odds <- bt_gaussian_inclusion(fit, case$rows, sd = x[, "s"], loadings = loadings, coefficients = multipliers, row_sd = row_sd)
  expect_equal(odds$log_odds, stats::qlogis(mean(parts[1L, ])), tolerance = 1e-8)
  expect_error(bt_gaussian_ordinate(fit, case$rows, weights, 0, loadings = loadings, coefficients = multipliers), "row_sd", class = "bt_invalid_model")
  # Coefficients that the declaration of the likelihood replaces
  other <- rows_model(case, case$nulls[case$ids[2L]], coefficients = c("coefficient1", "s * coefficient2", "coefficient3", "coefficient4"))
  other <- bt_fit(other, chains = 1, sample = 100, burnin = 10, adapt = 100, seed = 2, silent = TRUE, samplers = list(gaussian = rows_samplers(case, other)))
  rows <- seq_len(100)
  for (f in list(function(...) bt_gaussian_ordinate(other, case$rows, weights, 0, ...), function(...) bt_gaussian_inclusion(other, case$rows, ...))) {
    expect_error(f(sd = x[rows, "s"], loadings = loadings[rows, ], row_sd = row_sd[rows, ]), "State their multipliers", class = "BayesTools_ordinate_unavailable")
  }
})

test_that("the level of the predictor of an SD with an average is free", {
  skip_if_not_installed("rjags")
  set.seed(8)
  data <- data.frame(year = rep(2020:2024, 24), y = stats::rnorm(120) * exp(.25 * (rep(2020:2024, 24) - 2022)))
  slope <- vapply(c(0, 2022), function(origin) {
    data$year <- data$year - origin
    rows <- bt_rows(data$y, "gaussian", list(mu = list(design = bt_design(~ 1, data)), sigma = list(design = bt_design(~ 0 + year, data, prefix = "sigma", scale = FALSE), offset = .1 * data$year)),
                    average = TRUE)
    laws <- stats::setNames(list(prior("normal", list(0, 1)), prior("normal", list(0, 1)), prior("lognormal", list(0, 1))), c(rows$design$ids, "s"))
    model <- bt_regression(rows$design, character(), list(), laws, gaussian = list(likelihood = rows, scalars = c(average = "s")))
    fit <- bt_fit(model, chains = 2, sample = 1000, burnin = 200, adapt = 300, seed = 1, silent = TRUE,
                  samplers = list(gaussian = list(bt_gaussian_sampler(model, stats::setNames(list(1), rows$design$ids[2L]), predictor = "sigma"))))
    mean(as.matrix(fit$population)[, rows$design$ids[2L]])
  }, 0)
  expect_equal(slope[1L], slope[2L], tolerance = 1e-6)
  expect_gt(slope[1L], .05)
})

test_that("the graph given the effects has the likelihood", {
  skip_if_not_installed("rjags")
  for (family in c("student", "gaussian")) {
    average <- family == "gaussian"
    case <- rows_case(family, 4L, average = average)
    model <- rows_model(case, list())
    fit <- bt_fit(model, chains = 1, sample = 20, burnin = 10, adapt = 100, seed = 2, silent = TRUE, samplers = list(gaussian = rows_samplers(case, model)))
    draws <- as.matrix(fit$population)
    x <- draws[c(1, 11), ]
    z <- lapply(1:2, function(s) matrix(x[s, sprintf("z%d", 1:8)], 4))
    linear <- lapply(1:2, function(s) {
      p <- x[s, ]
      u <- p[["t1"]] * z[[s]][case$g, 1]
      w <- p[["t2"]] * (p[["rho"]] * z[[s]][case$g, 1] + sqrt(1 - p[["rho"]]^2) * z[[s]][case$g, 2])
      list(mu = p[[case$ids[1]]] + (if (average) p[["s"]] else 1) * (p[[case$ids[2]]] * case$x + u + w * case$x),
           sigma = p[[case$ids[3]]] + p[[case$ids[4]]] * case$x + p[["tv"]] * p[sprintf("v%d", 1:4)][case$g])
    })
    value <- function(name) vapply(linear, `[[`, numeric(20), name)
    scalar <- if (average) list(average = unname(x[, "s"])) else list(nu = unname(x[, "nu"]))
    expected <- colSums(bt_row_loglik(case$rows, c(list(mu = value("mu"), sigma = value("sigma")), scalar)))
    score <- bt_jags_target(fit)
    expect_equal(diff(vapply(1:2, function(s) score(x[s, ]), 0)), diff(expected), tolerance = 1e-8)
  }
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
  expect_error(bt_rows(y, "gaussian", own(), average = TRUE), "average", class = bad)
  expect_error(bt_rows(y, "student", c(own(), own("sigma")), average = TRUE), "average", class = bad)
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

test_that("joint priors and flat likelihoods reproduce the posterior", {
  skip_if_not_installed("rjags")
  # A g prior moves several coefficients with every coordinate. The data have no
  # overdispersion, so that the likelihood of the shape is flat to the right.
  set.seed(41)
  n <- 40
  data <- data.frame(a = stats::rnorm(n))
  data$b <- .9 * data$a + sqrt(.19) * stats::rnorm(n)
  y <- stats::rpois(n, exp(1 + .5 * data$a))
  predictors <- list(mu = list(design = bt_design(~ a + b, data, scale = FALSE)), shape = list(design = bt_design(~ 1, data, prefix = "shape", scale = FALSE)))
  rows <- bt_rows(y, "negbinomial", predictors)
  ids <- rows$design$ids
  law <- function(sd) prior("normal", list(0, sd))
  laws <- c(stats::setNames(list(law(2), law(3)), ids[c(1L, 4L)]), list(slopes = prior_g(1, terms = c("a", "b"), sigma = 1)))
  model <- bt_regression(rows$design, character(), list(), laws, gaussian = list(likelihood = rows))
  unit <- function(at) stats::setNames(rep(list(1), length(at)), ids[at])
  samplers <- list(gaussian = list(bt_gaussian_sampler(model, unit(1:3), predictor = "mu"), bt_gaussian_sampler(model, unit(4), predictor = "shape")))
  fits <- lapply(list(samplers, NULL), function(samplers) {
    bt_fit(model, chains = 6, sample = if (is.null(samplers)) 10000 else 5000, burnin = 1000, adapt = 500, seed = 2, silent = TRUE, samplers = samplers)
  })
  summaries <- lapply(fits, function(fit) {
    x <- as.matrix(fit$population)[, ids]
    x <- cbind(x, x^2, x[, 4L] > 6)
    batch <- rowsum(unname(x), rep(1:60, each = nrow(x) / 60)) / (nrow(x) / 60)
    list(mean = colMeans(x), error = apply(batch, 2, stats::var) / 60)
  })
  expect_lt(max(abs(summaries[[1L]]$mean - summaries[[2L]]$mean) / sqrt(summaries[[1L]]$error + summaries[[2L]]$error)), 4.5)
  shape <- matrix(as.matrix(fits[[1L]]$population)[, ids[4L]], ncol = 6)
  expect_lt(max(apply(shape, 2, function(x) max(rle(x)$lengths))), 10)
})

test_that("a precision with its posterior over many orders of magnitude mixes", {
  skip_if_not_installed("rjags")
  # Pairs of equal outcomes leave a precision near zero.
  design <- bt_design(~ 1, data.frame(y = rep(c(0, 2), 5)))
  rows <- bt_rows(rep(c(0, 2), 5), "beta_binomial", list(mu = list(design = design)), size = rep(2, 10))
  p <- bt_program(c(stats::setNames(list(prior("normal", list(0, 1))), rows$design$ids), list(precision = prior("gamma", list(.01, .01)))))
  model <- bt_regression(rows$design, character(), list(), p$priors, gaussian = list(likelihood = rows, scalars = list(phi = "precision")))
  joint <- bt_gaussian_sampler(model, program = p)
  expect_true("precision" %in% joint$nodes)
  expect_identical(joint$plan$positive, list(at = 2L, scalar = 1L, power = 1))
  expect_false("precision" %in% bt_gaussian_sampler(model)$nodes)
  fit <- bt_fit(model, chains = 4, sample = 5000, burnin = 500, adapt = 500, seed = 1, silent = TRUE, samplers = list(gaussian = joint))
  above <- as.matrix(fit$population)[, "precision"] > c(.1)
  mean <- stats::plogis(seq(-8, 8, .05))
  weight <- stats::dnorm(stats::qlogis(mean))
  u <- seq(-40, 8, .02)
  height <- vapply(exp(u), function(v) sum(weight * (mean * (1 + mean * v) * (1 - mean) * (1 + (1 - mean) * v) / (1 + v)^2)^5), 0) *
    stats::dgamma(exp(u), .01, .01) * exp(u) * .02
  # The likelihood is constant below the grid.
  rest <- sum(weight * (mean * (1 - mean))^5) * stats::pgamma(exp(-40.01), .01, .01)
  exact <- sum(height[u > log(.1)]) / (sum(height) + rest)
  batch <- colMeans(matrix(above, 500))
  expect_lt(abs(mean(batch) - exact), 4.5 * stats::sd(batch) / sqrt(length(batch)))
  expect_gt(bt_chain_stats(cbind(log(as.matrix(fit$population)[, "precision"])), rep(1:4, each = 5000))$ESS, 2000)
})

test_that("a design of several predictors has the basis of each", {
  set.seed(1)
  data <- data.frame(x = stats::rnorm(20, 5, 2), z = stats::rnorm(20, -3))
  designs <- list(bt_design(~ x * z, data), bt_design(~ x, data, prefix = "sigma"))
  joint <- bt_rows(stats::rnorm(20), "gaussian", list(mu = list(design = designs[[1L]]), sigma = list(design = designs[[2L]])))$design
  basis <- bt_basis(joint)
  for (design in designs) expect_identical(basis[design$ids, design$ids], bt_basis(design))
  expect_identical(sum(basis != 0), sum(bt_basis(designs[[1L]]) != 0) + sum(bt_basis(designs[[2L]]) != 0))
  bad <- "BayesTools_design_error"
  expect_error(bt_design_at(joint, data), "several predictors", class = bad)
  expect_error(bt_original_design(joint, data), "several predictors", class = bad)
  expect_error(bt_grid(joint, "x"), "several predictors", class = bad)
})

ordered_case <- function(family, groups = 12L, disc = TRUE) {
  set.seed(8)
  n <- groups * 8L
  g <- rep(seq_len(groups), each = 8L)
  x <- stats::rnorm(n)
  noise <- if (family == "cumulative_logit") stats::rlogis(n) else stats::rnorm(n)
  y <- findInterval(.7 * x + stats::rnorm(groups)[g] + exp(-.3 * x * disc) * noise, c(-1, .2, 1.4)) + 1
  data <- data.frame(x)
  predictors <- list(mu = list(design = bt_design(~ x, data, scale = FALSE), random = list(g = list(Z = matrix(1, n, 1), group = g))))
  if (disc) predictors$disc <- list(design = bt_design(~ x, data, prefix = "disc", scale = FALSE))
  list(rows = bt_rows(y, family, predictors, size = 4), y = y, x = x, g = g, n = n, groups = groups, disc = disc, family = family)
}
ordered_model <- function(case) {
  normal <- prior("normal", list(0, 1))
  zero <- prior("point", list(0))
  thresholds <- paste0("threshold", 1:3)
  ids <- case$rows$design$ids
  laws <- c(stats::setNames(list(zero, normal, zero, normal)[seq_along(ids)], ids), list(t = prior("normal", list(0, 1), list(0, Inf))),
            stats::setNames(rep(list(prior("t", list(0, 2.5, 3))), 3), thresholds))
  effects <- paste0("z", seq_len(case$groups))
  bt_regression(case$rows$design, character(), list(), laws, auxiliary = stats::setNames(rep(list(normal), case$groups), effects),
                gaussian = list(likelihood = case$rows, loadings = list(g = matrix("t")), effects = effects,
                                scalars = c(if (!case$disc) list(disc = 1), stats::setNames(as.list(thresholds), thresholds))))
}

test_that("ordered categories have the probabilities between the thresholds", {
  y <- c(1, 2, 3, 4, 1)
  design <- function(id) list(design = bt_design(~ 1, data.frame(y), prefix = id))
  set.seed(4)
  mu <- matrix(stats::rnorm(10, 0, 3), 5)
  disc <- matrix(stats::rnorm(10), 5)
  tau <- list(threshold1 = c(-2, 0), threshold2 = c(-1, .5), threshold3 = c(3, .6))
  bounds <- rbind(-Inf, do.call(rbind, tau), Inf)
  for (family in c("logit", "probit")) {
    F <- if (family == "logit") stats::plogis else stats::pnorm
    at <- function(k) exp(disc) * (bounds[cbind(c(k), rep(1:2, each = 5))] - mu)
    rows <- bt_rows(y, paste0("cumulative_", family), list(mu = design("mu"), disc = design("disc")), size = 4)
    expect_equal(exp(bt_row_loglik(rows, c(list(mu = mu, disc = disc), tau))), F(at(y + 1)) - F(at(y)), tolerance = 1e-10, ignore_attr = TRUE)
    one <- bt_rows(y, paste0("cumulative_", family), list(mu = design("mu")), size = 4)
    far <- bt_row_loglik(one, c(list(mu = matrix(c(40, 40, -40, -40, 0), 5), disc = 1), lapply(tau, `[`, 1L)))
    expect_true(all(is.finite(far)))
    expect_identical(sum(bt_row_loglik(one, list(mu = matrix(0, 5), disc = 1, threshold1 = 1, threshold2 = 0, threshold3 = 2))), -Inf)
  }
  expect_error(bt_rows(y, "cumulative_logit", list(mu = design("mu"))), "number of categories", class = "bt_invalid_model")
  expect_error(bt_rows(y, "cumulative_logit", list(mu = design("mu")), size = 3), "from 1 to 'size'", class = "bt_invalid_model")
})

test_that("a cumulative model reproduces the posterior", {
  skip_if_not_installed("rjags")
  for (family in c("cumulative_logit", "cumulative_probit")) {
    case <- ordered_case(family, disc = family == "cumulative_probit")
    model <- ordered_model(case)
    ids <- case$rows$design$ids
    samplers <- list(bt_gaussian_sampler(model, stats::setNames(list(1), ids[2L]), list(t = list(rows = list(g = 1))), predictor = "mu"))
    if (case$disc) samplers <- c(samplers, list(bt_gaussian_sampler(model, stats::setNames(list(1), ids[4L]), predictor = "disc")))
    start <- list(threshold1 = -1, threshold2 = 0, threshold3 = 1)
    fit <- bt_fit(model, chains = 4, sample = 5000, burnin = 1000, adapt = 500, seed = 2, silent = TRUE, inits = start, samplers = list(gaussian = samplers))
    cdf <- if (family == "cumulative_logit") "ilogit" else "phi"
    syntax <- sprintf("model { for (k in 1:3) { raw[k] ~ dt(0, 0.16, 3) }
      tau <- sort(raw)
      for (j in 1:G) { u[j] ~ dnorm(0, 1) }
      for (i in 1:n) { m[i] <- b * x[i] + s * u[g[i]]
        for (k in 1:3) { F[i, k] <- %s(%s * (tau[k] - m[i])) }
        p[i, 1] <- F[i, 1]
        p[i, 2] <- F[i, 2] - F[i, 1]
        p[i, 3] <- F[i, 3] - F[i, 2]
        p[i, 4] <- 1 - F[i, 3]
        y[i] ~ dcat(p[i, 1:4]) }
      b ~ dnorm(0, 1)
      s ~ dnorm(0, 1) T(0,)
      %s }", cdf, if (case$disc) "exp(d * x[i])" else "1", if (case$disc) "d ~ dnorm(0, 1)" else "")
    reference <- rjags::jags.model(textConnection(syntax), c(case[c("y", "x", "g", "n")], list(G = case$groups)), n.chains = 2, quiet = TRUE,
                                   inits = lapply(1:2, function(s) list(.RNG.name = "base::Mersenne-Twister", .RNG.seed = s)))
    stats::update(reference, 1000, progress.bar = "none")
    names <- c("tau[1]", "tau[2]", "tau[3]", "b", "s", if (case$disc) "d")
    old <- as.matrix(rjags::coda.samples(reference, c("tau", "b", "s", if (case$disc) "d"), 10000, progress.bar = "none"))[, names]
    new <- as.matrix(fit$population)[, c(names(start), ids[2L], "t", if (case$disc) ids[4L])]
    summaries <- lapply(list(new, old), function(x) {
      x <- unname(cbind(x, x^2))
      batch <- rowsum(x, rep(1:40, each = nrow(x) / 40)) / (nrow(x) / 40)
      list(mean = colMeans(x), error = apply(batch, 2, stats::var) / 40)
    })
    expect_lt(max(abs(summaries[[1]]$mean - summaries[[2]]$mean) / sqrt(summaries[[1]]$error + summaries[[2]]$error)), 4.5, label = family)
  }
})

test_that("the thresholds of a design without an intercept have the exact posterior", {
  skip_if_not_installed("rjags")
  normal <- function(sd) prior("normal", list(0, sd))
  data <- data.frame(x = rep(rep(c(-1, 1), each = 5), 2), g = rep(1:2, each = 10), y = rep(c(1, 1, 1, 1, 2), 4))
  # group slopes given their mean, then the threshold and this mean
  t <- seq(-4, 6, .08)
  a <- seq(-8, 8, .08)
  b <- seq(-6, 6, .08)
  mass <- function(x) stats::pnorm(x)^4 * stats::pnorm(-x)
  group <- mass(outer(t, a, "-")) * mass(outer(t, a, "+"))
  posterior <- (group %*% stats::dnorm(outer(a, b, "-")))^2 * outer(stats::dnorm(t, 0, 1.5), stats::dnorm(b))
  exact <- c(sum(rowSums(posterior) * t), sum(rowSums(posterior) * t^2), sum(colSums(posterior) * b^2)) / sum(posterior)
  design <- bt_design(~ 0 + x, data, scale = FALSE)
  rows <- bt_rows(data$y, "cumulative_probit", list(mu = list(design = design, random = list(g = list(Z = matrix(data$x), group = data$g)))), size = 2)
  model <- bt_regression(rows$design, character(), list(), c(stats::setNames(list(normal(1)), design$ids), list(threshold1 = normal(1.5))),
                         auxiliary = list(z1 = normal(1), z2 = normal(1)),
                         gaussian = list(likelihood = rows, scalars = list(disc = 1, threshold1 = "threshold1"), effects = c("z1", "z2"), loadings = list(g = matrix("1"))))
  fit <- bt_fit(model, chains = 2, sample = 6000, burnin = 1000, adapt = 500, seed = 5, silent = TRUE, inits = list(threshold1 = 1),
                samplers = list(gaussian = bt_gaussian_sampler(model)))
  draws <- as.matrix(fit$population)
  draws <- cbind(draws[, "threshold1"], draws[, "threshold1"]^2, draws[, design$ids]^2)
  batch <- rowsum(draws, rep(1:60, each = 200)) / 200
  expect_lt(max(abs(colMeans(draws) - exact) / sqrt(apply(batch, 2, stats::var) / 60)), 4.5)
})

test_that("only thresholds with one continuous prior have the constant of their order", {
  skip_if_not_installed("rjags")
  normal <- function(mean) prior("normal", list(mean, 1))
  y <- rep(1:4, 3)
  design <- bt_design(~ x, data.frame(x = seq(-1, 1, length.out = 12)), scale = FALSE)
  rows <- bt_rows(y, "cumulative_probit", list(mu = list(design = design)), size = 4)
  ids <- paste0("threshold", 1:3)
  compile <- function(scalars, laws = list()) {
    bt_regression(rows$design, character(), list(), c(stats::setNames(list(prior("point", list(0)), normal(0)), design$ids), laws),
                  gaussian = list(likelihood = rows, scalars = c(list(disc = 1), scalars)))
  }
  at <- list(threshold1 = -1, threshold2 = 0, threshold3 = 1)
  direct <- sum(bt_row_loglik(rows, c(list(mu = matrix(0.4 * design$matrix[, 2L]), disc = 1), at)))
  value <- function(model, inits = NULL) {
    fit <- bt_fit(model, chains = 1, sample = 100, burnin = 100, adapt = 100, seed = 1, silent = TRUE, inits = inits)
    bt_jags_target(fit)(c(stats::setNames(0.4, design$ids[2L]), if (!is.null(inits)) unlist(inits)))
  }
  own <- stats::setNames(as.list(ids), ids)
  expect_equal(value(compile(at)), direct, tolerance = 1e-10, ignore_attr = TRUE)
  expect_equal(value(compile(own, stats::setNames(rep(list(normal(0)), 3), ids)), at), direct + log(6), tolerance = 1e-10, ignore_attr = TRUE)
  message <- "same continuous prior"
  expect_error(compile(own, stats::setNames(lapply(-1:1, normal), ids)), message, class = "bt_invalid_model")
  expect_error(compile(own, stats::setNames(rep(list(bt_mixture(list(normal(0), normal(1)))), 3), ids)), message, class = "bt_invalid_model")
  expect_error(compile(c(own[1:2], at[3L]), stats::setNames(rep(list(normal(0)), 2), ids[1:2])), message, class = "bt_invalid_model")
  expect_error(compile(rev(stats::setNames(rev(at), names(at)))), "increase", class = "bt_invalid_model")
})

test_that("a positive parameter on the logit scale keeps its own sampler", {
  skip_if_not_installed("rjags")
  y <- rep(0:2, c(8, 4, 8))
  design <- bt_design(~ 1, data.frame(y))
  rows <- bt_rows(y, "beta_binomial", list(mu = list(design = design)), size = rep(2, 20))
  # phi and the log odds of the mean on a grid
  phi <- (1:400 - .5) / 400
  mu <- seq(-6, 6, .05)
  mass <- function(shape) {
    law <- prior("beta", list(shape, 2))
    own <- outer(phi, mu, Vectorize(function(p, m) sum(c(8, 4, 8) * (lbeta(0:2 + p * stats::plogis(m), 2 - 0:2 + p * stats::plogis(-m)) - lbeta(p * stats::plogis(m), p * stats::plogis(-m))))))
    # the prior probability of each cell, which is unbounded at zero
    weight <- exp(own - max(own)) %*% stats::dnorm(mu) * diff(stats::pbeta(0:400 / 400, shape, 2))
    sum(weight * phi) / sum(weight)
  }
  for (shape in c(.25, 1)) {
    model <- bt_regression(rows$design, character(), list(), c(stats::setNames(list(prior("normal", list(0, 1))), design$ids), list(phi = prior("beta", list(shape, 2)))),
                           gaussian = list(likelihood = rows, scalars = list(phi = "phi")))
    declaration <- bt_gaussian_sampler(model, stats::setNames(list(1), design$ids), positive = "phi")
    expect_length(declaration$nodes, if (shape < .5) 1L else 2L)
    fit <- bt_fit(model, chains = 2, sample = 6000, burnin = 1000, adapt = 500, seed = 3, silent = TRUE, samplers = list(gaussian = declaration))
    draws <- as.matrix(fit$population)[, "phi"]
    batch <- colMeans(matrix(draws, 200))
    expect_lt(abs(mean(draws) - mass(shape)) / (stats::sd(batch) / sqrt(60)), 4.5)
  }
})

test_that("an intercept can be a function of a parameter with its own prior", {
  skip_if_not_installed("rjags")
  set.seed(4)
  n <- 60
  g <- rep(1:12, each = 5)
  x <- as.numeric(scale(stats::rnorm(n)))
  eta <- stats::rnorm(12, 0, .5)[g]
  cases <- list(
    shape = list(family = "gamma", y = stats::rgamma(n, exp(.7 + eta + .4 * x), exp(.7 + eta + .4 * x)), link = "log(%s)", law = prior("gamma", list(.01, .01))),
    zi = list(family = "zero_inflated_poisson", y = stats::rbinom(n, 1, stats::plogis(.5 + eta)) * stats::rpois(n, 3), link = "logit(%s)", law = prior("beta", list(.3, .3))),
    hu = list(family = "hurdle_poisson", y = stats::rbinom(n, 1, stats::plogis(.5 + eta)) * (1 + stats::rpois(n, 2)), link = "logit(%s)", law = prior("beta", list(.5, .5))),
    nu = list(family = "student", y = stats::rt(n, 4), link = "log(%s - 1)", law = prior("gamma", list(2, .1), list(1, Inf)), scalars = c(sigma = "s")),
    phi = list(family = "beta", y = stats::rbeta(n, 2 * exp(eta), 2 * exp(eta)), link = "log(%s)", law = prior("betaprime", list(1, 1, 1))),
    sigma = list(family = "student", y = exp(eta) * stats::rt(n, 5), link = "log(%s)", law = prior("invgamma", list(2, 1)), scalars = c(nu = "s")))
  normal <- prior("normal", list(0, .5))
  data <- data.frame(x)
  for (name in names(cases)) {
    case <- cases[[name]]
    designs <- list(bt_design(~ 1, data), bt_design(~ x, data, prefix = name))
    rows <- bt_rows(case$y, case$family, stats::setNames(list(list(design = designs[[1L]]), list(design = designs[[2L]], random = list(g = list(Z = matrix(1, n, 1), group = g)))), c("mu", name)))
    ids <- rows$design$ids
    effects <- sprintf("z%d", 1:12)
    link <- sprintf(case$link, "p")
    model <- bt_regression(rows$design, character(), list(), c(stats::setNames(list(normal, prior("point", list(0)), normal), ids), list(p = case$law, t = prior("normal", list(0, 1), list(0, Inf))),
                                                              if (length(case$scalars)) list(s = prior("gamma", list(4, 2), list(1, Inf)))),
                           stats::setNames(list(prior("point", list(0))), ids[3L]), auxiliary = stats::setNames(rep(list(prior("normal", list(0, 1))), 12), effects),
                           gaussian = list(likelihood = rows, coefficients = c("coefficient1", link, "coefficient3"), loadings = list(g = matrix("t")), effects = effects, scalars = case$scalars))
    declare <- function(intercept) list(bt_gaussian_sampler(model, stats::setNames(list(1), ids[1L]), predictor = "mu"),
                                        bt_gaussian_sampler(model, stats::setNames(c(intercept, list(1)), ids[if (length(intercept)) 2:3 else 3L]), list(t = list(rows = list(g = 1))), predictor = name))
    joint <- declare(list(link))
    expect_true(ids[2L] %in% joint[[2L]]$coefficients)
    expect_false(ids[2L] %in% declare(list())[[2L]]$coefficients)
    expect_same_posterior(model, joint, declare(list()))
  }
  expect_error(bt_gaussian_sampler(model, stats::setNames(list("log(other)"), ids[2L]), predictor = "sigma"), "multiplier", class = "BayesTools_sampler_declaration_error")
})
