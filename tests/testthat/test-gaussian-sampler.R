# Two terms, one of them with a random slope, and random intercepts share
# one R-squared budget. 'form' chooses the coordinates of the partition.
budget_case <- function(form = "ratios", table = NULL, sigma = "lognormal", redistribute = FALSE) {
  set.seed(21)
  g <- rep(1:6, each = 5)
  data <- data.frame(x = stats::rnorm(30), f = factor(rep(c("a", "b", "c"), 10)))
  y <- .4 * data$x + c(0, .3, .8)[data$f] + stats::rnorm(6, 0, .5)[g] + stats::rnorm(30)
  design <- bt_design(~ x + f, data)
  alpha <- c(x = 1, f = .8, g = 1.5)
  Z <- cbind(1, data$x)
  gaussian <- bt_gaussian(design, y, random = list(g = list(Z = Z, group = g)))
  map <- lapply(c(x = "x", f = "f"), function(term) {
    solve(chol(crossprod(scale(design$matrix[, design$terms == term, drop = FALSE], scale = FALSE)) / 30))
  })
  normal <- prior("normal", list(0, 1), prior_weights = 1)
  half <- function(law) { law$weight <- .5; law }
  laws <- c(list(prior("normal", list(0, 1))), rep(list(half(normal)), 3))
  names(laws) <- design$ids
  laws$sigma <- if (sigma == "lognormal") prior("lognormal", list(0, .5)) else prior("invgamma", list(4, 3))
  laws$r <- prior("beta", list(1, 2))
  laws$share <- prior("beta", list(1, 1.5))
  laws$slope <- half(prior("point", list(1)))
  if (form == "ratios") {
    laws$part1 <- prior("beta", list(alpha[[1]], sum(alpha[2:3])))
    laws$part2 <- prior("beta", list(alpha[[2]], alpha[[3]]))
    code <- c("phi1 <- part1", "phi2 <- (1 - part1) * part2", "phi3 <- (1 - part1) * (1 - part2)")
  } else {
    for (j in 1:3) laws[[paste0("part", j)]] <- prior("gamma", list(alpha[[j]], 1))
    code <- sprintf("phi%d <- part%d / (part1 + part2 + part3)", 1:3, 1:3)
  }
  direction <- function(j) sprintf("(%s) / sqrt(%s + equals(%s, 0))", "%s", paste0("pow(coefficient", j, ",2)", collapse = "+"),
                                   paste0("pow(coefficient", j, ",2)", collapse = "+"))
  f <- which(design$terms == "f")
  coefficient <- c("coefficient1", sprintf("sigma * sqrt(W * phi1 * fixed) * %.17g * %s", map$x[1], sprintf(direction(2), "coefficient2")),
    vapply(1:2, function(i) sprintf("sigma * sqrt(W * phi2) * %s",
      sprintf(direction(f), paste(sprintf("(%.17g) * coefficient%d", map$f[i, ], f), collapse = " + "))), ""))
  # Excluded parts keep their share of W, or the included terms divide it and
  # the only included part of x has the whole share of this term.
  code <- c("W <- r / (1 - r) / retained", code, if (!redistribute) c("retained <- 1", "fixed <- share", "random <- 1 - share") else
    c("open <- 1 - equals(coefficient2, 0)", "retained <- phi3 + phi1 * max(open, slope) + phi2 * (1 - equals(pow(coefficient3,2) + pow(coefficient4,2), 0))",
      "fixed <- 1 - slope * (1 - share)", "random <- 1 - open * share"))
  joint <- if (!is.null(table)) bt_gate_prior(c(x = .5, f = .5, slope = .5), weight = function(states) log(table))
  model <- bt_regression(design, code, list(), laws, gate_prior = joint,
    nulls = c(stats::setNames(rep(list(prior("point", list(0), prior_weights = .5)), 3), design$ids[-1L]),
              list(slope = prior("point", list(0), prior_weights = .5))),
    gaussian = list(likelihood = gaussian, coefficients = coefficient,
                    loadings = list(g = matrix(c("sqrt(W * phi3)", "0", "0", "sqrt(W * phi1 * random) * slope"), 2))))
  units <- list(
    list(share = "share", coefficients = design$ids[2L], columns = 2L, map = map$x, gate = "x", random = "slope", rows = list(g = 2)),
    list(coefficients = design$ids[f], columns = f, map = map$f, gate = "f"),
    list(random = TRUE, rows = list(g = 1)))
  list(model = model, units = units, redistribute = redistribute, parts = if (form == "ratios") c("part1", "part2") else paste0("part", 1:3),
       gaussian = gaussian, map = map, alpha = alpha, ids = design$ids)
}

# Independent draws from the prior, weighted by the integrated likelihood.
budget_reference <- function(case, draws, table = NULL, sigma = "lognormal") {
  gate <- matrix(stats::runif(3 * draws) < .5, draws)
  amount <- vapply(case$alpha, function(a) stats::rgamma(draws, a), numeric(draws))
  r <- stats::rbeta(draws, 1, 2)
  share <- stats::rbeta(draws, 1, 1.5)
  phi <- amount / rowSums(amount)
  v <- r / (1 - r) * phi / budget_retained(case, phi, gate)
  within <- budget_within(case, share, gate)
  sigma <- if (sigma == "lognormal") stats::rlnorm(draws, 0, .5) else 1 / stats::rgamma(draws, 4, rate = 3)
  u <- matrix(stats::rnorm(2 * draws), draws)
  beta <- cbind(stats::rnorm(draws),
                gate[, 1] * sigma * sqrt(v[, 1] * within[, 1]) * case$map$x[1] * sample(c(-1, 1), draws, TRUE),
                gate[, 2] * sigma * sqrt(v[, 2]) * u %*% t(case$map$f) / sqrt(rowSums(u^2)))
  loading <- cbind(sqrt(v[, 3]), 0, sqrt(v[, 1] * within[, 2]) * gate[, 3])
  weight <- bt_gaussian_loglik(case$gaussian, beta, sigma, loading)
  weight <- exp(weight - max(weight))
  if (!is.null(table)) weight <- weight * table[1 + gate %*% c(1, 2, 4)]
  list(x = budget_values(gate, r, share, sigma, beta), weight = weight)
}

budget_retained <- function(case, phi, gate) {
  if (!case$redistribute) return(1)
  phi[, 1] * (gate[, 1] | gate[, 3]) + phi[, 2] * gate[, 2] + 1 - phi[, 1] - phi[, 2]
}

# The fractions of the fixed and the random part of x
budget_within <- function(case, share, gate) {
  if (!case$redistribute) return(cbind(share, 1 - share))
  cbind(ifelse(gate[, 3], share, 1), ifelse(gate[, 1], 1 - share, 1))
}

budget_values <- function(gate, r, share, sigma, beta) {
  cbind(gate, r = r, log(r / (1 - r)), share, log(sigma), beta, abs(beta[, -1L]), gate[, 1] * gate[, 2], gate[, 1] * gate[, 3])
}

budget_compare <- function(form, sd, table = NULL, sigma = "lognormal", redistribute = FALSE, sweeps = 1L) {
  case <- budget_case(form, table, sigma, redistribute)
  joint <- bt_gaussian_sampler(case$model, budget = list(r2 = "r", parts = case$parts, units = case$units, redistribute = redistribute), sd = sd,
                               sweeps = sweeps, coefficients = if (is.null(sd)) list())
  fit <- bt_fit(case$model, chains = 2, sample = 10000, burnin = 500, adapt = 500, seed = 5, silent = TRUE,
                samplers = list(gates = TRUE, blocks = TRUE, gaussian = joint))
  expect_true("BayesTools::GaussianReduced" %in% names(fit$execution$samplers))
  draws <- as.matrix(fit$population)
  phi <- if (form == "ratios") cbind(draws[, "part1"], (1 - draws[, "part1"]) * draws[, "part2"]) else
    draws[, c("part1", "part2")] / rowSums(draws[, paste0("part", 1:3)])
  gate <- fit$events[, c("x", "f", "slope")] == 1
  W <- draws[, "r"] / (1 - draws[, "r"]) / budget_retained(case, phi, gate)
  z <- draws[, case$ids]
  norm <- sqrt(rowSums(z[, 3:4]^2)) + !gate[, 2]
  beta <- cbind(z[, 1], gate[, 1] * draws[, "sigma"] * sqrt(W * phi[, 1] * budget_within(case, draws[, "share"], gate)[, 1]) * case$map$x[1] * sign(z[, 2]),
                draws[, "sigma"] * sqrt(W * phi[, 2]) * z[, 3:4] %*% t(case$map$f) / norm)
  x <- budget_values(gate, draws[, "r"], draws[, "share"], draws[, "sigma"], beta)
  set.seed(6)
  reference <- budget_reference(case, 4e5, table, sigma)
  w <- reference$weight / sum(reference$weight)
  expect_gt(1 / sum(w^2), 5000)
  mean <- colSums(w * reference$x)
  error <- colSums(w^2 * sweep(reference$x, 2, mean)^2)
  batch <- rowsum(unname(x), rep(1:40, each = 500)) / 500
  expect_lt(max(abs(colMeans(x) - mean) / sqrt(error + apply(batch, 2, stats::var) / 40)), 4)
}

test_that("joint budget updates reproduce the posterior", {
  skip_if_not_installed("rjags")
  budget_compare("ratios", "sigma")
  budget_compare("amounts", NULL, sweeps = 3L)
  budget_compare("ratios", "sigma", table = c(1, .2, .5, .3, .9, 0, .4, .8), sigma = "invgamma")
  budget_compare("amounts", "sigma", redistribute = TRUE)
  budget_compare("ratios", NULL, table = c(1, .2, .5, .3, .9, 0, .4, .8), redistribute = TRUE)
})

test_that("concentrated budgets with data reproduce numerical integration", {
  # One unit with one coefficient: b^2 = r / (1 - r)
  units <- function(a) list(list(alpha = a, fixed = TRUE, random = FALSE, c = 1, d = 1, open = FALSE, columns = 1L, map = matrix(1)))
  set.seed(9)
  for (a in c(1, 15, 40)) for (P in c(20, 400)) {
    g <- .4 * P
    x <- t(.Call(BayesTools:::C_bt_budget_chain, units(a), c(a, 4 * a, FALSE), matrix(P), g, Inf, 20000L))
    b <- x[, 4]
    r <- function(b) b^2 / (1 + b^2)
    density <- function(b) stats::dbeta(r(b), a, 4 * a) * 2 * abs(b) / (1 + b^2)^2 * exp(g * b - P * b^2 / 2 - g^2 / P / 2)
    moment <- function(f) sum(vapply(list(c(-4, 0), c(0, 4)), function(ends) {
      stats::integrate(function(b) f(b) * density(b), ends[1], ends[2], rel.tol = 1e-8, subdivisions = 1000L)$value
    }, 0))
    values <- cbind(b, b^2, r(b))
    exact <- c(moment(identity), moment(function(b) b^2), moment(r)) / moment(function(b) 1 + 0 * b)
    batch <- rowsum(values, rep(1:40, each = 500)) / 500
    expect_lt(max(abs(colMeans(values) - exact) / (apply(batch, 2, stats::sd) / sqrt(40))), 4.5, label = paste("deviation for", a, P))
  }
})

test_that("a budget declaration must match the model", {
  case <- budget_case()
  declare <- function(units = case$units, parts = case$parts, ...) {
    bt_gaussian_sampler(case$model, budget = list(r2 = "r", parts = parts, units = units), ...)
  }
  bad <- "BayesTools_sampler_declaration_error"
  expect_named(declare(sd = "sigma"), c("nodes", "coefficients", "loadings", "correlations", "call", "plan"))
  change <- function(j, ...) { units <- case$units; units[[j]] <- utils::modifyList(units[[j]], list(...)); units }
  expect_error(bt_gaussian_sampler(NULL), class = bad)
  expect_error(declare(parts = rev(case$parts)), "partition", class = bad)
  expect_error(declare(parts = "part1"), class = bad)
  expect_error(declare(units = case$units[1:2]), class = bad)
  expect_error(declare(units = change(1, share = NULL)), "one share", class = bad)
  expect_error(declare(units = change(1, gate = "f")), class = bad)
  expect_error(declare(units = change(2, gate = NULL)), class = bad)
  expect_error(declare(units = change(2, map = diag(3))), "Map", class = bad)
  expect_error(declare(units = change(1, random = "other")), class = bad)
  expect_error(declare(sd = "tau"), class = bad)
  expect_error(declare(units = change(3, rows = list(g = 2))), "one SD", class = bad)
  expect_error(declare(coefficients = stats::setNames(list(1), case$ids[2L])), class = bad)
  expect_error(declare(coefficients = stats::setNames(list("other"), case$ids[1L])), class = bad)
  expect_error(bt_gaussian_sampler(case$model, budget = list(r2 = "r")), class = bad)

  # A wrong scale or design column is found at the first update.
  skip_if_not_installed("rjags")
  run <- function(units) bt_fit(case$model, chains = 1, sample = 10, burnin = 0, adapt = 0, seed = 1, silent = TRUE,
                                samplers = list(gaussian = declare(units)))
  expect_error(run(change(1, map = 2 * case$map$x)), "does not match its coefficients")
  units <- change(3, rows = list(g = 2))
  units[[1L]]$rows <- list(g = 1)
  expect_error(run(units), "does not own")
})

test_that("budget updates sample wide and concentrated priors without data", {
  chain <- function(a, b, alpha, share, redistribute = FALSE, open = c(FALSE, FALSE), n = 40000L) {
    units <- list(list(alpha = alpha[1], fixed = TRUE, random = TRUE, c = share[1], d = share[2], open = open[1], columns = 1L, map = matrix(1)),
                  list(alpha = alpha[2], fixed = TRUE, random = FALSE, c = 1, d = 1, open = FALSE, columns = 2:4, map = diag(3)),
                  list(alpha = alpha[3], fixed = FALSE, random = TRUE, c = 1, d = 1, open = open[2], columns = integer(), map = matrix(0, 0, 0)))
    t(.Call(BayesTools:::C_bt_budget_chain, units, c(a, b, redistribute), diag(1e-12, 4), numeric(4), stats::qlogis(c(.3, .6, .5)), n))
  }
  set.seed(8)
  cases <- list(list(1, 1, c(1, 1, 1), c(1, 1)), list(6, 3, c(.5, 2, 4), c(3, .7)), list(.6, 8, c(5, .6, 1), c(.8, 2)))
  # The units with an open half divide the total. The only open half of a
  # unit has its whole amount.
  cases <- c(cases, list(c(cases[[1L]], TRUE), c(cases[[2L]], list(TRUE, c(TRUE, FALSE))), c(cases[[3L]], list(TRUE, c(FALSE, TRUE)))))
  for (case in cases) {
    x <- do.call(chain, case)
    use <- if (length(case) > 5L) case[[6L]] else c(FALSE, FALSE)
    first <- x[, 4] + x[, 7]
    if (length(case) > 4L) first <- ifelse(x[, 1] == use[1], first, if (use[1]) x[, 7] else x[, 4])
    part <- cbind(first, x[, 5], x[, 9])
    all <- rowSums(part)
    W <- (x[, 1] | use[1]) * first + x[, 2] * x[, 5] + use[2] * x[, 9]
    if (length(case) == 4L) W <- all else W[W == 0] <- all[W == 0]
    alpha <- case[[3]]
    values <- cbind(x[, 1], x[, 2], W / (1 + W), (W / (1 + W))^2, part / all, x[, 4] / (x[, 4] + x[, 7]), sign(x[, 11]))
    expected <- c(.3, .6, case[[1]] / (case[[1]] + case[[2]]),
                  prod(case[[1]] + 0:1) / prod(case[[1]] + case[[2]] + 0:1), alpha / sum(alpha), case[[4]][1] / sum(case[[4]]), 0)
    batch <- rowsum(values, rep(1:40, each = 1000)) / 1000
    expect_lt(max(abs(colMeans(values) - expected) / (apply(batch, 2, stats::sd) / sqrt(40))), 4)
  }
})

test_that("coefficients with their own priors join the sampler", {
  model <- sampler_case()$model
  joint <- bt_gaussian_sampler(model, sd = "sigma")
  expect_setequal(joint$nodes, c("coefficient1", "bton5", "bsZ1C1", "bsZ2C1", "bsZ3C1", "bsZ3C2", "bsLocal1", "bsLocal2", "bsGlobal1",
                                 "bt_precision_bsGlobal3", unname(model$gates), "coefficient4", "bt_recip_sigma"))
  some <- bt_gaussian_sampler(model, coefficients = list(mu_intercept = 1, mu_x1 = "sigma"))
  expect_equal(some$nodes, "coefficient1")   # x2 shares the scale of x1

  expect_setequal(joint$coefficients, model$design$ids)
  skip_if_not_installed("rjags")
  expect_same_posterior(model, joint)
})

test_that("SDs of random effects with their own priors join the sampler", {
  set.seed(8)
  group <- rep(1:10, each = 6)
  block <- rep_len(1:5, 60)
  d <- data.frame(x = stats::rnorm(60))
  y <- .4 * d$x + stats::rnorm(10, 0, .7)[group] + stats::rnorm(60, 0, 1.4)
  design <- bt_design(~ x, d, scale = FALSE)
  unit <- function(law) { attr(law, "multiply_by") <- "sigma"; law }
  zero <- prior("point", list(0))
  # Two SDs in units of the outcome, one in units of the residual SD
  model <- bt_regression(design, character(), list(),
    c(stats::setNames(list(prior("normal", list(0, 2)), unit(prior("cauchy", list(0, .5)))), design$ids),
      list(s1 = prior("invgamma", list(2, 1)), s2 = prior("normal", list(0, .5), list(0, Inf)), s3 = prior("invchi", list(.5, 3)),
           z = prior("uniform", list(-1, 1)), sigma = prior("lognormal", list(0, .5)))),
    c(stats::setNames(list(zero), design$ids[2]), list(s1 = zero, s3 = zero)),
    gaussian = list(likelihood = bt_gaussian(design, y, random = list(g = list(Z = cbind(1, d$x), group = group),
                                                                     h = list(Z = matrix(1, 60), group = block))),
                    sd = "sigma", loadings = list(g = matrix(c("s1/sigma", "s2/sigma*z", "0", "s2/sigma*sqrt(1-z*z)"), 2), h = matrix("s3"))))
  loadings <- list(s1 = list(rows = list(g = 1)), s2 = list(rows = list(g = 2)), s3 = list(rows = list(h = 1), multiplier = "sigma"))
  joint <- bt_gaussian_sampler(model, loadings = loadings, sd = "sigma")
  expect_equal(joint$loadings, c("s1", "s2", "s3"))
  expect_equal(joint$nodes[4:7], c("bt_recip_bton3", "s2", "bt_precision_bton5", "sigma"))
  expect_equal(bt_gaussian_sampler(model, loadings = loadings)$coefficients, design$ids)
  bad <- "BayesTools_sampler_declaration_error"
  expect_error(bt_gaussian_sampler(model, loadings = list(tau = list(rows = list(g = 1)))), class = bad)
  expect_error(bt_gaussian_sampler(model, loadings = list(s1 = list(rows = list(g = 1)), s2 = list(rows = list(g = 1:2)))), class = bad)
  expect_error(bt_gaussian_sampler(model, loadings = list(s1 = list(rows = list(g = 1), multiplier = "z"))), class = bad)
  for (rows in list(NULL, list(1), list(k = 1), list(g = 3), list(g = c(1, 1)))) {
    expect_error(bt_gaussian_sampler(model, loadings = list(s1 = list(rows = rows))), "rows", class = bad)
  }
  # The residual SD stays separate when the program uses it elsewhere.
  program <- bt_program()
  expect_true("sigma" %in% bt_gaussian_sampler(model, loadings = loadings, sd = "sigma", program = program)$nodes)
  expect_false("sigma" %in% bt_gaussian_sampler(model, loadings = loadings[-2], sd = "sigma", program = program)$nodes)
  expect_identical(program$define("2 * sigma"), "value1")
  expect_true(.program_depends(program, c("s1", "s2 * value1"), "sigma"))
  expect_false(.program_depends(program, "s1", "sigma", "s1"))
  # A name without a declaration can depend on anything.
  expect_true(.program_depends(program, "s1", "sigma"))
  skip_if_not_installed("rjags")
  expect_same_posterior(model, joint)
  # A wrong description of the loadings stops the fit.
  loadings$s3$multiplier <- 1
  expect_error(bt_fit(model, chains = 1, sample = 10, burnin = 0, adapt = 0, seed = 1, silent = TRUE,
                      samplers = list(gaussian = bt_gaussian_sampler(model, loadings = loadings, sd = "sigma"))), "joint sampler")
})

test_that("the correlation of distant times can underflow", {
  skip_if_not_installed("rjags")
  # The first correlation to this power is below the range of normal doubles.
  set.seed(1)
  time <- c(1, 2)[rep(1:2, 20)]
  design <- bt_design(~ 1, data.frame(time))
  model <- bt_regression(design, character(), list(),
    c(stats::setNames(list(prior("normal", list(0, 1))), design$ids),
      list(tau = prior("normal", list(0, 1), list(0, Inf)), rho = prior("uniform", list(.482, .484)), sigma = prior("lognormal", list(0, .5)))),
    gaussian = list(likelihood = bt_gaussian(design, stats::rnorm(40), random = list(g = list(Z = diag(2)[time, ], group = rep(1:20, each = 2)))),
                    sd = "sigma", loadings = list(g = matrix(c("tau/sigma", "tau/sigma*pow(rho,1015)", "0", "tau/sigma*sqrt(1-pow(rho,2030))"), 2))))
  joint <- bt_gaussian_sampler(model, loadings = list(tau = list(rows = list(g = 1:2))), sd = "sigma")
  fit <- bt_fit(model, chains = 1, sample = 200, burnin = 50, adapt = 500, seed = 1, silent = TRUE, samplers = list(gaussian = joint))
  expect_gt(stats::sd(as.matrix(fit$population)[, "tau"]), 0)
})

test_that("a residual SD that the sampler cannot draw stays separate or is refused", {
  set.seed(4)
  d <- data.frame(x = stats::rnorm(40), g = rep(1:8, 5))
  design <- bt_design(~ x, d)
  likelihood <- bt_gaussian(design, d$x + stats::rnorm(40), random = list(g = list(Z = matrix(1, 40), group = d$g)))
  normal <- stats::setNames(rep(list(prior("normal", list(0, 1))), 2), design$ids)
  p <- bt_program(c(normal, list(sigma = prior("lognormal", list(0, .5)))))
  twice <- p$define("2 * sigma")
  precision <- p$define("pow(sigma,-2)")
  model <- function(sd = "sigma", nulls = list(), code = character(), tau = "0.5") {
    bt_regression(design, c(bt_program_code(p), code), list(), p$priors, nulls,
                  gaussian = list(likelihood = likelihood, sd = sd, loadings = list(g = matrix(tau))))
  }
  bad <- "BayesTools_sampler_declaration_error"
  # Another function of the parameter is the residual SD.
  expect_error(bt_gaussian_sampler(model(twice), sd = "sigma"), "another quantity", class = bad)
  expect_identical(bt_gaussian_sampler(model(twice), sd = "sigma", program = p)$plan$sd, 0L)
  # The prior of another node depends on it.
  own <- model(code = paste0("tau ~ dnorm(0,", precision, ") T(0,)"), tau = "tau")
  expect_identical(bt_gaussian_sampler(own, sd = "sigma", program = p)$plan$sd, 0L)
  # A monitor of that node does not make it independent.
  own <- bt_regression(design, c(bt_program_code(p), paste0("tau ~ dnorm(0,", precision, ") T(0,)")), list(), p$priors, derived = c(tau = "tau"),
                       gaussian = list(likelihood = likelihood, loadings = list(g = matrix("tau"))))
  expect_identical(bt_gaussian_sampler(own, sd = "sigma", program = p)$plan$sd, 0L)
  # A gate chooses between two priors.
  p$priors$sigma$weight <- .5
  gated <- model(nulls = list(sigma = prior("point", list(1), prior_weights = .5)))
  expect_error(bt_gaussian_sampler(gated, sd = "sigma"), class = bad)
  expect_identical(bt_gaussian_sampler(gated, sd = "sigma", program = p)$plan$sd, 0L)
})

test_that("a correlation joins the residual SD and the SDs of its block", {
  # Two observations per group with exchangeable effects. Their normalized
  # sum and difference are independent with variances a and b.
  set.seed(12)
  group <- rep(1:14, each = 2)
  d <- data.frame(x = stats::rnorm(28))
  y <- .5 * d$x + .7 * stats::rnorm(14)[group] + stats::rnorm(28, 0, .8)
  design <- bt_design(~ x, d, scale = FALSE)
  slope <- prior("normal", list(0, .5))
  attr(slope, "multiply_by") <- "sigma"
  build <- function(nulls, correlation = prior("uniform", list(-1, 1))) bt_regression(design, character(), list(),
    c(stats::setNames(list(prior("point", list(0)), slope), design$ids),
      list(tau = prior("normal", list(0, 1), list(0, Inf)), rho = correlation, sigma = prior("lognormal", list(0, .5)))),
    nulls, gaussian = list(likelihood = bt_gaussian(design, y, random = list(g = list(Z = diag(2)[rep(1:2, 14), ], group = group))),
                           sd = "sigma", loadings = list(g = matrix(c("tau/sigma", "rho*tau/sigma", "0", "tau/sigma*sqrt(1-rho*rho)"), 2))))
  model <- build(list(tau = prior("point", list(0))))
  loadings <- list(tau = list(rows = list(g = 1:2)))
  declare <- function(..., of = model) bt_gaussian_sampler(of, loadings = loadings, ...)
  joint <- declare(sd = "sigma", correlations = c(rho = "g"))
  expect_equal(joint$correlations, "rho")
  expect_true("rho" %in% joint$nodes)
  # It stays separate without the residual SD or an SD of its block.
  expect_length(declare(correlations = c(rho = "g"))$correlations, 0)
  expect_length(bt_gaussian_sampler(model, sd = "sigma", correlations = c(rho = "g"))$correlations, 0)
  expect_length(declare(sd = "sigma", correlations = c(rho = "g"), of = build(list(), prior("beta", list(.4, 2))))$correlations, 0)
  bad <- "BayesTools_sampler_declaration_error"
  expect_error(declare(sd = "sigma", correlations = c(rho = "h")), class = bad)
  expect_error(declare(sd = "sigma", correlations = c(other = "g")), class = bad)

  skip_if_not_installed("rjags")
  sum2 <- function(x, z = x) c(sum((x[c(TRUE, FALSE)] + x[c(FALSE, TRUE)]) * (z[c(TRUE, FALSE)] + z[c(FALSE, TRUE)])),
                               sum((x[c(TRUE, FALSE)] - x[c(FALSE, TRUE)]) * (z[c(TRUE, FALSE)] - z[c(FALSE, TRUE)]))) / 2
  middle <- function(from, to, n) from + (seq_len(n) - .5) * (to - from) / n
  at <- rbind(expand.grid(s = exp(middle(-2, 1.5, 90)), t = middle(0, 5, 120), r = middle(-1, 1, 80)),
              expand.grid(s = exp(middle(-2, 1.5, 90)), t = 0, r = middle(-1, 1, 80)))
  a <- at$s^2 + at$t^2 * (1 + at$r)
  b <- at$s^2 + at$t^2 * (1 - at$r)
  xx <- sum2(d$x)[1] / a + sum2(d$x)[2] / b
  xy <- sum2(d$x, y)[1] / a + sum2(d$x, y)[2] / b
  center <- xy / (xx + 4 / at$s^2)
  height <- -7 * log(a * b) - log1p(xx * at$s^2 / 4) / 2 - (sum2(y)[1] / a + sum2(y)[2] / b - xy * center) / 2 +
    stats::dnorm(log(at$s), 0, .5, log = TRUE) + ifelse(at$t > 0, stats::dnorm(at$t, log = TRUE) + log(2 * 5 / 120), 0)
  weight <- exp(height - max(height))
  for (scale in c("cor", "fisher_z", "logit")) {
    gated <- scale == "cor"
    fit <- if (gated) bt_fit(model, chains = 2, sample = 20000, burnin = 500, adapt = 500, seed = 4, silent = TRUE,
                             samplers = list(gates = TRUE, blocks = TRUE, gaussian = joint)) else {
      # The coordinate of this correlation is its Fisher transformation, or
      # the logit of (1 + r) / 2, which is twice as large.
      always <- build(list(), .correlation_law(prior("normal", list(0, if (scale == "logit") 1.4 else .7)), scale, -1))
      bt_fit(always, chains = 2, sample = 20000, burnin = 500, adapt = 500, seed = 4, silent = TRUE,
             samplers = list(blocks = TRUE, gaussian = declare(sd = "sigma", correlations = c(rho = "g"), of = always)))
    }
    draws <- as.matrix(fit$population)
    values <- function(s, t, r) cbind(log(s), log(s)^2, t, t^2, r, r^2, r * t, r * log(s), t == 0)
    x <- cbind(values(draws[, "sigma"], draws[, "tau"], draws[, "rho"]), draws[, design$ids[2]] * draws[, "sigma"])
    keep <- weight * (if (gated) 1 else (at$t > 0) * stats::dnorm(atanh(at$r), 0, .7) / (1 - at$r^2))
    exact <- colSums(keep * cbind(values(at$s, at$t, at$r), center)) / sum(keep)
    batch <- rowsum(unname(x), rep(1:40, each = 1000)) / 1000
    expect_lt(max(abs(colMeans(x) - exact) / (apply(batch, 2, stats::sd) / sqrt(40) + 1e-4)), 4.5)
  }
})

test_that("a coefficient at the bound of its prior moves", {
  skip_if_not_installed("rjags")
  d <- data.frame(x = rep(c(-1, 1), 50))
  y <- -d$x + rep(c(1, 1, -1, -1), 25)
  design <- bt_design(~ x, d, scale = FALSE)
  model <- bt_regression(design, character(), list(),
    stats::setNames(list(prior("point", list(0)), prior("normal", list(0, 1), list(0, Inf))), design$ids),
    gaussian = list(likelihood = bt_gaussian(design, y), sd = "1"))
  fit <- bt_fit(model, chains = 2, sample = 10000, burnin = 500, adapt = 500, seed = 3, silent = TRUE,
                samplers = list(gaussian = bt_gaussian_sampler(model)))
  b <- as.matrix(fit$population)[, design$ids[2]]
  # A normal density with mean -100/101 above zero
  u <- stats::pnorm(b, -100 / 101, 1 / sqrt(101), lower.tail = FALSE) / stats::pnorm(-100 / sqrt(101))
  values <- cbind(u, u^2)
  batch <- rowsum(values, rep(1:40, each = 500)) / 500
  expect_lt(max(abs(colMeans(values) - c(1/2, 1/3)) / (apply(batch, 2, stats::sd) / sqrt(40))), 4.5)
})

test_that("mutually exclusive terms exchange their places", {
  skip_if_not_installed("rjags")
  d <- data.frame(x = rep(c(-1, 1), 10), z = rep(c(-1, -1, 1, 1), 5))
  y <- .3 * d$x + .1 * d$z + rep(c(1, -1, -1, 1), 5)
  design <- bt_design(~ x + z, d, scale = FALSE)
  zero <- prior("point", list(0))
  normal <- prior("normal", list(0, 1))
  # The models without, with either and with both terms. In the second prior
  # the empty model, through which single changes would lead, is impossible.
  for (mass in list(c(.01, .5, .49, 0), c(0, .35, .6, .05))) {
    weight <- function(open) log(mass[1 + open %*% 1:2])
    model <- bt_regression(design, character(), list(), stats::setNames(list(normal, normal, normal), design$ids),
      nulls = stats::setNames(list(zero, zero), design$ids[-1]), gate_prior = bt_gate_prior(c(x = .5, z = .5), weight = weight),
      gaussian = list(likelihood = bt_gaussian(design, y), sd = "1"))
    fit <- bt_fit(model, chains = 1, sample = 10000, burnin = 500, adapt = 500, seed = 5, silent = TRUE,
                  samplers = list(gaussian = bt_gaussian_sampler(model)))
    open <- fit$events[, c("x", "z")]
    gain <- exp(c(sum(y * d$x), sum(y * d$z))^2 / 42) / sqrt(21)
    exact <- mass * c(1, gain, prod(gain))
    state <- outer(drop(open %*% 1:2), 0:3, "==")
    batch <- rowsum(1 * state, rep(1:40, each = 250)) / 250
    expect_lt(max(abs(colMeans(state) - exact / sum(exact)) / (apply(batch, 2, stats::sd) / sqrt(40) + 1e-4)), 4.5)
    expect_gt(mean(state[-1, 2] & state[-10000, 3]), .01)
  }
})

test_that("a mixture as the only unknown quantity can be sampled", {
  skip_if_not_installed("rjags")
  d <- data.frame(x = rep(c(-1, 1), 10))
  design <- bt_design(~ x, d, scale = FALSE)
  model <- bt_regression(design, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 1) }", list(y = .2 * d$x),
    stats::setNames(list(prior("point", list(0)), bt_mixture(list(prior("point", list(0)), prior("normal", list(0, 1))))), design$ids))
  fit <- bt_fit(model, chains = 2, sample = 4000, burnin = 500, adapt = 500, seed = 1, silent = TRUE, samplers = list(blocks = TRUE))
  # The Bayes factor of the Normal component is exp(4^2 / 42) / sqrt(21).
  slab <- exp(16 / 42) / sqrt(21)
  expect_lt(abs(mean(as.matrix(fit$population)[, design$ids[2]] != 0) - slab / (1 + slab)), .03)
})

test_that("binomial coefficients with t priors join the sampler", {
  set.seed(18)
  group <- rep(1:8, each = 5)
  d <- data.frame(x1 = stats::rnorm(40), x2 = stats::rnorm(40))
  trials <- rep(c(1, 3, 12, 30, 2), 8)
  y <- stats::rbinom(40, trials, stats::plogis(-2 + .5 * d$x1 + stats::rnorm(8, 0, .6)[group]))
  design <- bt_design(~ x1 + x2, d)
  effects <- sprintf("z%d", 1:8)
  model <- bt_regression(design, character(), list(),
    c(stats::setNames(list(prior("normal", list(0, 2)), prior("t", list(0, .7, 3)), prior("cauchy", list(0, .5))), design$ids),
      list(tau = prior("t", list(0, 1, 4), list(0, Inf)))),
    stats::setNames(rep(list(prior("point", list(0))), 2), design$ids[-1]),
    auxiliary = stats::setNames(rep(list(prior("normal", list(0, 1))), 8), effects),
    gaussian = list(likelihood = bt_latent_gaussian(design, y, "logit", trials, random = list(g = list(Z = matrix(1, 40, 1), group = group))),
      loadings = list(g = matrix("tau")), effects = effects,
      replay = c(sprintf("u[%d] <- tau * %s", 1:8, effects), sprintf(
        "for (i in 1:N) { y[i] ~ dbin(ilogit(%s * X[i,1] + %s * X[i,2] + %s * X[i,3] + u[g[i]]), trials[i]) }",
        design$ids[1], design$ids[2], design$ids[3])),
      replay_data = list(y = y, trials = trials, g = group)))
  joint <- bt_gaussian_sampler(model, loadings = list(tau = list(rows = list(g = 1))))
  expect_setequal(joint$coefficients, design$ids)
  skip_if_not_installed("rjags")
  expect_same_posterior(model, joint)
})

test_that("the correlations of random effects can have an inclusion", {
  set.seed(9)
  n <- 72
  g <- rep(1:12, each = 6)
  d <- data.frame(x = stats::rnorm(n), v = stats::rnorm(n))
  b <- stats::rnorm(12)
  y <- .3 * d$x + .6 * b[g] + (.5 * b + .3 * stats::rnorm(12))[g] * d$x + stats::rnorm(n, 0, .8)
  design <- bt_design(~ x, d)
  half <- function(scale) prior("normal", list(0, scale), list(0, Inf))
  # Two SDs with gates and three effects or two
  declare <- function(k, predictor = FALSE) {
    p <- bt_program(list(sigma = prior("lognormal", list(0, .5))))
    plan <- bt_covariance(matrix(1, 1, k), matrix(1), "us", labels = letters[seq_len(k)])
    L <- bt_correlation_factor(p, plan, "ran1", inclusion = .5, label = "g: cor")
    sds <- vapply(seq_len(k), function(i) p$primitive(paste0("tau", i), half(1), if (i == 1L) 1 else .5, paste("tau", i)), "")
    loadings <- L
    for (i in seq_len(k)) for (j in seq_len(i)) loadings[i, j] <- p$define(paste(sds[i], "*", L[i, j], if (!predictor) "/ sigma"))
    p$primitive("intercept", prior("normal", list(0, 1)))
    p$primitive("x", prior("normal", list(0, 1)))
    Z <- cbind(1, design$matrix[, 2], d$v)[, seq_len(k)]
    effects <- sprintf("z%d", seq_len(12 * k))
    likelihood <- if (predictor) bt_rows(y, "gaussian", list(mu = list(design = design, random = list(g = list(Z = Z, group = g))))) else
      bt_gaussian(design, y, random = list(g = list(Z = Z, group = g)))
    gaussian <- c(list(likelihood = likelihood, coefficients = paste0("coefficient", 1:2), loadings = list(g = loadings)),
                  if (predictor) list(effects = effects, scalars = c(sigma = "sigma")) else list(sd = "sigma"))
    model <- bt_regression(design, bt_program_code(p), list(), p$priors, p$nulls, gaussian = gaussian,
                           auxiliary = if (predictor) stats::setNames(rep(list(prior("normal", list(0, 1))), 12 * k), effects) else list())
    spread <- function(i) list(rows = list(g = i), multiplier = 1)
    correlations <- grep("^ran1", names(p$priors), value = TRUE)
    if (!predictor && k > 2L) correlations <- "ran1correlated"
    sampler <- bt_gaussian_sampler(model, stats::setNames(list(1, 1), design$ids), stats::setNames(lapply(seq_len(k), spread), paste0("tau", seq_len(k))),
                                   sd = if (!predictor) "sigma", correlations = stats::setNames(rep("g", length(correlations)), correlations),
                                   program = p, predictor = if (predictor) "mu")
    list(model = model, sampler = sampler)
  }
  case <- declare(2L)
  expect_identical(case$sampler$correlations, "ran1correlation")

  skip_if_not_installed("rjags")
  expect_same_posterior(case$model, case$sampler)
  three <- declare(3L, TRUE)
  expect_length(three$sampler$plan$gates, 3L)
  expect_same_posterior(three$model, three$sampler, bt_gaussian_sampler(three$model, character(), predictor = "mu"))

  # A correlation needs two effects. Models that differ only in the gate of an
  # absent one are the same model.
  fit <- bt_fit(three$model, chains = 2, sample = 4000, burnin = 500, adapt = 500, seed = 3, silent = TRUE, samplers = list(gates = TRUE, gaussian = three$sampler))
  two <- function(states) states[, "tau2"] | states[, "tau3"]
  space <- bt_model_space(fit, list(ran1correlated = two))
  events <- fit$events
  used <- two(events)
  expect_identical(space$states[, "ran1correlated"], events[, "ran1correlated"] & used)
  own <- space$gates[space$gates$gate == "ran1correlated", ]
  share <- mean(events[used, "ran1correlated"])
  expect_equal(unlist(own[-1L]), c(prior_prob = .5, post_prob = share, n_draws = sum(used), inclusion_BF = share / (1 - share)))
  expect_equal(space$n_models, 7)
  expect_equal(sum(space$models$prior_prob), 1)
  expect_equal(sort(unique(space$models$prior_prob)), c(.125, .25))
  expect_equal(sum(space$models$post_prob), 1)
  expect_equal(bt_model_space(fit)$n_models, 8)
  # The functions receive the states of all gates in one order.
  position <- match(c("tau2", "tau3"), names(three$model$gates))
  expect_equal(bt_model_space(fit, list(ran1correlated = function(states) rowSums(states[, position]) > 0))$n_models, 7)
  # one gate below another: none, tau2, both, and both with the correlation
  below <- list(tau3 = function(states) states[, "tau2"], ran1correlated = function(states) states[, "tau2"] & states[, "tau3"])
  nested <- bt_model_space(fit, below)
  expect_equal(nested$n_models, 4)
  expect_equal(sort(nested$models$prior_prob), c(.125, .125, .25, .5))
  # a function sees the closed gates of those before it
  direct <- bt_model_space(fit, list(tau3 = function(states) states[, "tau2"], ran1correlated = function(states) states[, "tau3"]))
  expect_identical(direct$models, nested$models)
  expect_equal(direct$n_models, 4)
  every <- bt_model_space(fit, list(tau2 = function(states) rep(TRUE, nrow(states)), tau3 = function(states) !states[, "tau2"],
                                    ran1correlated = function(states) xor(states[, "tau2"], states[, "tau3"])))
  expect_equal(every$n_models, 5)
  expect_equal(sum(every$models$prior_prob), 1)
  expect_error(bt_model_space(fit, rev(below)), "depend only")
  # the last function needs no list of its models
  gates <- c(paste0("g", 1:16), "both")
  wide  <- list(inclusion = stats::setNames(rep(.5, 17), gates))
  expect_equal(.count_models(wide, gates, list(), list(both = function(states) states[, "g1"] & states[, "g2"])), 2^16 + 2^14)
  expect_error(bt_model_space(fit, list(tau2 = function(states) states[, "tau3"], tau3 = function(states) states[, "tau2"])), "depend only")
  expect_error(bt_model_space(fit, list(other = two)), "prior of their own")
  expect_error(bt_model_space(fit, list(ran1correlated = function(states) 1)), "TRUE or FALSE")
})

test_that("a correlation that vanishes over a part of its range keeps its posterior", {
  skip_if_not_installed("rjags")
  # Times that are 1800 apart: the correlation of the effects is zero in
  # double precision for most values of rho. Without two observations of a
  # group the posterior of rho is its prior.
  set.seed(3)
  group <- seq_len(30)
  time <- rep(1:2, 15)
  design <- bt_design(~ 1, data.frame(time))
  model <- bt_regression(design, character(), list(),
    c(stats::setNames(list(prior("normal", list(0, 1))), design$ids),
      list(tau = prior("normal", list(0, 1), list(0, Inf)), rho = prior("uniform", list(0, 1)), sigma = prior("lognormal", list(0, .5)))),
    gaussian = list(likelihood = bt_gaussian(design, stats::rnorm(30), random = list(g = list(Z = diag(2)[time, ], group = group))),
                    sd = "sigma", loadings = list(g = matrix(c("tau/sigma", "tau/sigma*pow(rho,1800)", "0", "tau/sigma*sqrt(1-pow(rho,3600))"), 2))))
  joint <- bt_gaussian_sampler(model, loadings = list(tau = list(rows = list(g = 1:2))), sd = "sigma", correlations = c(rho = "g"))
  expect_identical(joint$correlations, "rho")
  fit <- bt_fit(model, chains = 2, sample = 10000, burnin = 500, adapt = 500, seed = 1, silent = TRUE, samplers = list(gaussian = joint))
  rho <- as.matrix(fit$population)[, "rho"]
  error <- function(x) stats::sd(rowMeans(matrix(x, 40, byrow = TRUE))) / sqrt(40)
  expect_lt(abs(mean(rho) - .5) / error(rho), 4)
  expect_lt(abs(mean(rho < .5) - .5) / error(rho < .5), 4)
})
