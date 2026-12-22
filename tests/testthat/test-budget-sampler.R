# Two terms, one of them with a random slope, and random intercepts share
# one R-squared budget. 'form' chooses the coordinates of the partition.
budget_case <- function(form = "ratios", table = NULL, sigma = "lognormal") {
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
  coefficient <- c("coefficient1", sprintf("sigma * sqrt(W * phi1 * share) * %.17g * %s", map$x[1], sprintf(direction(2), "coefficient2")),
    vapply(1:2, function(i) sprintf("sigma * sqrt(W * phi2) * %s",
      sprintf(direction(f), paste(sprintf("(%.17g) * coefficient%d", map$f[i, ], f), collapse = " + "))), ""))
  code <- c("W <- r / (1 - r)", code)
  data_list <- list()
  if (!is.null(table)) data_list <- list(accepted = 1, ratio = table)
  bind <- function(extra) bt_regression(design, c(code, extra), data_list, laws,
    nulls = c(stats::setNames(rep(list(prior("point", list(0), prior_weights = .5)), 3), design$ids[-1L]),
              list(slope = prior("point", list(0), prior_weights = .5))),
    gaussian = list(likelihood = gaussian, coefficients = coefficient,
                    loadings = list(g = matrix(c("sqrt(W * phi3)", "0", "0", "sqrt(W * phi1 * (1 - share)) * slope"), 2))))
  model <- if (is.null(table)) bind(NULL) else {
    nodes <- bind("accepted ~ dbern(ratio[1])")$gates[c("x", "f", "slope")]
    bind(sprintf("accepted ~ dbern(ratio[1 + %s + 2*%s + 4*%s])", nodes[[1L]], nodes[[2L]], nodes[[3L]]))
  }
  units <- list(
    list(share = "share", coefficients = design$ids[2L], columns = 2L, map = map$x, gate = "x", random = "slope", loadings = 3L),
    list(coefficients = design$ids[f], columns = f, map = map$f, gate = "f"),
    list(random = TRUE, loadings = 1L))
  list(model = model, units = units, parts = if (form == "ratios") c("part1", "part2") else paste0("part", 1:3),
       gaussian = gaussian, map = map, alpha = alpha, ids = design$ids)
}

# Independent draws from the prior, weighted by the integrated likelihood.
budget_reference <- function(case, draws, table = NULL, sigma = "lognormal") {
  gate <- matrix(stats::runif(3 * draws) < .5, draws)
  amount <- vapply(case$alpha, function(a) stats::rgamma(draws, a), numeric(draws))
  r <- stats::rbeta(draws, 1, 2)
  v <- r / (1 - r) * amount / rowSums(amount)
  share <- stats::rbeta(draws, 1, 1.5)
  sigma <- if (sigma == "lognormal") stats::rlnorm(draws, 0, .5) else 1 / stats::rgamma(draws, 4, rate = 3)
  u <- matrix(stats::rnorm(2 * draws), draws)
  beta <- cbind(stats::rnorm(draws),
                gate[, 1] * sigma * sqrt(v[, 1] * share) * case$map$x[1] * sample(c(-1, 1), draws, TRUE),
                gate[, 2] * sigma * sqrt(v[, 2]) * u %*% t(case$map$f) / sqrt(rowSums(u^2)))
  loading <- cbind(sqrt(v[, 3]), 0, sqrt(v[, 1] * (1 - share)) * gate[, 3])
  weight <- bt_gaussian_loglik(case$gaussian, beta, sigma, loading)
  weight <- exp(weight - max(weight))
  if (!is.null(table)) weight <- weight * table[1 + gate %*% c(1, 2, 4)]
  list(x = budget_values(gate, r, share, sigma, beta), weight = weight)
}

budget_values <- function(gate, r, share, sigma, beta) {
  cbind(gate, r = r, log(r / (1 - r)), share, log(sigma), beta, abs(beta[, -1L]), gate[, 1] * gate[, 2], gate[, 1] * gate[, 3])
}

budget_compare <- function(form, sd, table = NULL, sigma = "lognormal") {
  case <- budget_case(form, table, sigma)
  joint <- if (!is.null(table)) list(gates = c("x", "f", "slope"), probability = table / sum(table))
  budget <- bt_r2_gaussian(case$model, "r", case$parts, case$units, sd = sd, gate_table = joint,
                           direct = if (!is.null(sd)) stats::setNames(1L, case$ids[1L]))
  fit <- bt_fit(case$model, chains = 2, sample = 10000, burnin = 500, adapt = 500, seed = 5, silent = TRUE,
                samplers = list(gates = TRUE, blocks = TRUE, budget = budget))
  expect_true("BayesTools::R2Gaussian" %in% names(fit$execution$samplers))
  draws <- as.matrix(fit$population)
  W <- draws[, "r"] / (1 - draws[, "r"])
  phi <- if (form == "ratios") cbind(draws[, "part1"], (1 - draws[, "part1"]) * draws[, "part2"]) else
    draws[, c("part1", "part2")] / rowSums(draws[, paste0("part", 1:3)])
  gate <- fit$events[, c("x", "f", "slope")] == 1
  z <- draws[, case$ids]
  norm <- sqrt(rowSums(z[, 3:4]^2)) + !gate[, 2]
  beta <- cbind(z[, 1], gate[, 1] * draws[, "sigma"] * sqrt(W * phi[, 1] * draws[, "share"]) * case$map$x[1] * sign(z[, 2]),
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
  budget_compare("amounts", NULL)
  budget_compare("ratios", "sigma", table = c(1, .2, .5, .3, .9, 0, .4, .8), sigma = "invgamma")
})

test_that("a budget declaration must match the model", {
  case <- budget_case()
  declare <- function(units = case$units, parts = case$parts, ...) bt_r2_gaussian(case$model, "r", parts, units, ...)
  bad <- "BayesTools_sampler_declaration_error"
  expect_named(declare(sd = "sigma"), c("nodes", "call", "plan"))
  change <- function(j, ...) { units <- case$units; units[[j]] <- utils::modifyList(units[[j]], list(...)); units }
  expect_error(bt_r2_gaussian(NULL, "r", case$parts, case$units), class = bad)
  expect_error(declare(parts = rev(case$parts)), "partition", class = bad)
  expect_error(declare(parts = "part1"), class = bad)
  expect_error(declare(units = case$units[1:2]), class = bad)
  expect_error(declare(units = change(1, share = NULL)), "one share", class = bad)
  expect_error(declare(units = change(1, gate = "f")), class = bad)
  expect_error(declare(units = change(2, gate = NULL)), class = bad)
  expect_error(declare(units = change(2, map = diag(3))), "Map", class = bad)
  expect_error(declare(units = change(1, random = "other")), class = bad)
  expect_error(declare(sd = "tau"), class = bad)
  expect_error(declare(direct = c(x = 2L)), class = bad)
  expect_error(declare(gate_table = list(gates = "x", probability = 1)), class = bad)

  # A wrong scale or design column is found at the first update.
  skip_if_not_installed("rjags")
  run <- function(units) bt_fit(case$model, chains = 1, sample = 10, burnin = 0, adapt = 0, seed = 1, silent = TRUE,
                                samplers = list(budget = declare(units)))
  expect_error(run(change(1, map = 2 * case$map$x)), "does not match its coefficients")
  expect_error(run(change(3, loadings = 3L)), "does not own")
})

test_that("budget updates sample wide and concentrated priors without data", {
  chain <- function(a, b, alpha, share, n = 40000L) {
    units <- list(list(alpha = alpha[1], fixed = TRUE, random = TRUE, c = share[1], d = share[2], columns = 1L, map = matrix(1)),
                  list(alpha = alpha[2], fixed = TRUE, random = FALSE, c = 1, d = 1, columns = 2:4, map = diag(3)),
                  list(alpha = alpha[3], fixed = FALSE, random = TRUE, c = 1, d = 1, columns = integer(), map = matrix(0, 0, 0)))
    t(.Call(BayesTools:::C_bt_budget_chain, units, c(a, b), diag(1e-12, 4), numeric(4), stats::qlogis(c(.3, .6, .5)), n))
  }
  set.seed(8)
  for (case in list(list(1, 1, c(1, 1, 1), c(1, 1)), list(6, 3, c(.5, 2, 4), c(3, .7)), list(.6, 8, c(5, .6, 1), c(.8, 2)))) {
    x <- do.call(chain, case)
    part <- cbind(x[, 4] + x[, 7], x[, 5], x[, 9])
    W <- rowSums(part)
    alpha <- case[[3]]
    values <- cbind(x[, 1], x[, 2], W / (1 + W), (W / (1 + W))^2, part / W, x[, 4] / part[, 1], sign(x[, 11]))
    expected <- c(.3, .6, case[[1]] / (case[[1]] + case[[2]]),
                  prod(case[[1]] + 0:1) / prod(case[[1]] + case[[2]] + 0:1), alpha / sum(alpha), case[[4]][1] / sum(case[[4]]), 0)
    batch <- rowsum(values, rep(1:40, each = 1000)) / 1000
    expect_lt(max(abs(colMeans(values) - expected) / (apply(batch, 2, stats::sd) / sqrt(40))), 4)
  }
})
