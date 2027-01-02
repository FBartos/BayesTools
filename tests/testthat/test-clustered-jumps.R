test_that("a switch in a prior cannot make jumps depend on the first chain", {
  y <- c(1.04, .81)
  sites <- list(branch = list(node = "branch", role = "branch", scale = 1),
                delta = list(node = "delta", role = "coefficient", scale = 1),
                z = list(node = "z", role = "innovation", scale = 1),
                mu = list(node = "mu", role = "coefficient", scale = 1))
  groups <- list(list(method = "FiniteReadout", nodes = "branch"),
                 list(method = "FactorSlice", nodes = c("mu", "delta", "z")))
  cluster <- list(innovations = "z", group = c(1L, 1L), y = y, se = c(.2, .2), sign = 1,
                  branch = "branch", loading = "a", mean = "loc[]", precision = "prec[]")
  init <- function(branch) list(branch = branch, mu = .12, z = .3, delta = .98)
  for (law in c("dnorm(m[branch], 1)", "dunif(m[branch], 2)")) {
    model <- bt_model(sprintf("model {
      branch ~ dcat(prob[])
      delta ~ %s
      z ~ dnorm(0, 1)
      a <- 0.15
      for (i in 1:2) {
        loc[i] <- mu + pow(delta, 2) + a * z
        prec[i] <- 25
        y[i] ~ dnorm(loc[i], prec[i])
      }
    }", law), list(m = c(-1, .9), prob = c(.45, .55), y = y),
    list(mu = prior("normal", list(0, .1))), derived = c(label = "branch", d = "delta", e = "z"))
    program <- bt_sampler_program(model, groups, sites, branches = 2L,
                                  jumps = list(nodes = c("branch", "delta", "mu"), cluster = cluster))
    second <- function(first) {
      fit <- bt_fit(program, chains = 2L, adapt = 200L, burnin = 100L, sample = 60L,
                    seed = 521783L, cores = 1L, inits = list(init(first), init(1)))
      as.matrix(fit$execution$chains[[2L]])
    }
    expect_identical(second(1), second(2), label = law)
  }
})

test_that("jumps connect models whose priors have other locations and disjoint intervals", {
  # Only the first branch uses x. Starting both branches at a = 0 contradicts the
  # recorded threshold, and no update at fixed x can change the branch.
  low <- c(-1.5, 1)
  high <- c(.5, 1.5)
  model <- bt_model("model {
    branch ~ dcat(prob[])
    a ~ dnorm(m[branch], 1)
    above ~ dbern(step(a - .25))
    x ~ dunif(low[branch], high[branch])
    y ~ dnorm(mu + equals(branch, 1) * x, 4)
  }", list(prob = c(.45, .55), m = c(.5, 1.5), above = 1, y = .35, low = low, high = high),
  list(mu = prior("normal", list(0, .3))), derived = c(label = "branch", value = "x"))
  sites <- list(branch = list(node = "branch", role = "branch", scale = 1),
                x = list(node = "x", role = "coefficient", scale = .5),
                a = list(node = "a", role = "parameter", scale = 1),
                mu = list(node = "mu", role = "coefficient", scale = .3))
  groups <- list(list(method = "FiniteReadout", nodes = "branch"),
                 list(method = "FactorSlice", nodes = c("a", "mu", "x")))
  program <- bt_sampler_program(model, groups, sites, branches = 2L, jumps = names(sites))
  fit <- bt_fit(program, chains = 2L, sample = 5000L, burnin = 300L, adapt = 300L, cores = 1L, seed = 291337L,
                inits = lapply(1:2, function(j) list(branch = j, mu = .12, x = mean(c(low[j], high[j])), a = .8)))
  draws <- as.matrix(fit$population)
  chain <- bt_sample_info(fit$population)$chain
  second <- draws[, "label"] == 2
  expect_true(all(tapply(second, chain, function(x) any(x) && !all(x))))
  expect_true(all(draws[, "value"] > low[second + 1] & draws[, "value"] < high[second + 1]))
  # Integrate mu and a, and the uniform prior of x with its density 1 / 2
  s <- sqrt(.3^2 + 1 / 4)
  weight <- c(.45, .55) * stats::pnorm(c(.5, 1.5) - .25) *
    c(diff(stats::pnorm(c(low[1L], high[1L]), .35, s)) / 2, stats::dnorm(.35, 0, s))
  expect_lt(abs(mean(second) - weight[2L] / sum(weight)), 5 * bt_mean_mcse(as.numeric(second), chain))
})

test_that("one coin selects the study vector and both endpoints score its mixture", {
  center <- c(.25, -.4)
  precision <- c(4, 9)
  # The first seed selects the Student product and the second the normal product.
  for (seed in c(12L, 1L)) {
    set.seed(seed)
    heavy <- runif(1) < .1
    expect_identical(heavy, seed == 12L)
    residual <- replicate(2L, {
      z <- rnorm(1)
      if (heavy) z / sqrt(mean(rnorm(8)^2)) else z
    })
    expected <- center + residual / sqrt(precision)
    density <- prod(sqrt(precision)) *
      (.9 * prod(dnorm(residual)) + .1 * prod(dt(residual, 8)))
    set.seed(seed)
    result <- .Call(BayesTools:::C_bt_jump_innovations, center, precision)
    expect_equal(result[1:2], expected)
    expect_equal(result[3:4], rep(log(density), 2L))
  }
})

test_that("a clustered jump preserves branch probabilities and conditional moments", {
  # A flat selection function in the second branch exercises both components
  # of the proposal while retaining an exact Gaussian posterior in each study.
  y <- .4 + rep(c(.7, -.7), 6L)
  n <- length(y)
  z <- paste0("z", seq_len(n))
  model <- bt_model(paste(c(
    "model { branch ~ dcat(prob[])",
    "  loading <- branch - 1",
    sprintf("  %s ~ dnorm(0, 1)", z),
    sprintf("  loc[%d] <- mu + loading * %s", seq_len(n), z),
    "  weight[1] <- 1",
    "  weight[2] <- 1",
    "  for (i in 1:N) {",
    "    prec[i] <- 4",
    "    y[i] ~ dnorm(loc[i], prec[i])",
    "  }",
    "}"), collapse = "\n"),
    list(prob = c(.45, .55), y = y, N = n), list(mu = prior("normal", list(0, .5))),
    derived = c(label = "branch", setNames(z, z)))
  sites <- list(branch = list(node = "branch", role = "branch", scale = 1))
  for (node in z) sites[[node]] <- list(node = node, role = "innovation", scale = 1)
  mu <- unname(model$bindings["mu"])
  sites[[mu]] <- list(node = mu, role = "coefficient", scale = .5)
  # Include the innovations in the declared sweep so that we observe
  # the jump before any independent conjugate refresh.
  groups <- list(list(method = "FiniteReadout", nodes = "branch", coarse = FALSE),
                 list(method = "FactorSlice", nodes = c(mu, z), coarse = FALSE))
  cluster <- list(innovations = z, group = seq_len(n), y = y, se = rep(.5, n), sign = 1, branch = "branch",
                  loading = "loading", mean = "loc[]", precision = "prec[]",
                  labels = 2L, cuts = 0, weights = "weight[]")
  declare <- function(x) {
    bt_sampler_program(model, groups, sites, branches = 2L,
                       jumps = list(nodes = c("branch", mu), cluster = x))
  }
  run <- function(program) {
    bt_fit(program, chains = 4L, sample = 4000L, burnin = 100L, adapt = 200L, seed = 381219L,
           cores = 1L, silent = TRUE)
  }
  fit <- run(declare(cluster))
  draw <- as.matrix(fit$population)
  chain <- bt_sample_info(fit$population)$chain
  check <- function(x, target) {
    expect_lt(abs(mean(x) - target), 5 * bt_mean_mcse(x, chain),
              label = paste(deparse(substitute(x)), collapse = " "))
  }

  # The residual contrasts have variance v. The independent sample mean
  # has variance v/n plus the prior variance of mu.
  v <- c(.25, 1.25)
  weight <- c(.45, .55) * dnorm(mean(y), sd = sqrt(v/n + .25)) *
    exp(-.5 * ((n - 1) * log(v) + sum((y - mean(y))^2) / v))
  weight <- weight / sum(weight)
  active <- as.numeric(draw[, "label"] == 2)
  check(active, weight[2])
  # A poorly mixing label would make its probability check uninformative.
  # Require the precision of at least 1,000 independent draws.
  expect_lt(bt_mean_mcse(active, chain), sqrt(prod(weight) / 1000))
  location <- sum(y) / (n + 4 * v)
  check(draw[, "mu"], sum(weight * location))
  check(draw[, "mu"]^2, sum(weight * (location^2 + v / (n + 4 * v))))

  # Under branch 2, the conditional innovations have mean .8 (y - mu)
  # and variance .2. Their squared standardized norm is chi-squared.
  innovation <- draw[, z]
  shift <- matrix(y, nrow(draw), n, byrow = TRUE) - draw[, "mu"]
  residual <- sqrt(5) * (innovation - .8 * shift)
  check(rowMeans(innovation), weight[2] * .8 * (mean(y) - location[2]))
  check((1 - active) * (rowMeans(innovation^2) - 1), 0)
  check(active * rowMeans(residual), 0)
  check(active * (rowMeans(residual^2) - 1), 0)
  check(active * ((rowSums(residual^2) > stats::qchisq(.99, n)) - .01), 0)

  invalid <- cluster
  invalid$innovations <- mu
  expect_error(declare(invalid), class = "bt_invalid_model")
  invalid <- cluster
  invalid$group[1] <- n + 1L
  expect_error(run(declare(invalid)), "Invalid group of a clustered jump", class = "bt_engine_backend_error")
})

test_that("a bounded location and a shared study effect retain their selected density", {
  # Both responses are below zero. Observing two successes adds the
  # below-zero weight divided by the reporting probability for each row.
  y <- c(-.25, -.05)
  model <- bt_model(paste(c(
    "model { branch ~ dcat(prob[])",
    "  z ~ dnorm(0, 1)",
    "  loading <- branch / 3",
    "  w[1] <- 1",
    "  w[2] <- .3",
    "  for (i in 1:2) {",
    "    loc[i] <- mu + loading * z",
    "    prec[i] <- 4",
    "    y[i] ~ dnorm(loc[i], prec[i])",
    "    mass[i] <- low[branch] + (1 - low[branch]) * phi(2 * loc[i])",
    "    seen[i] ~ dbern(low[branch] / mass[i])",
    "  }",
    "}"), collapse = "\n"),
    list(prob = c(.35, .65), low = c(1, .3), y = y, seen = c(1, 1)),
    list(mu = prior("beta", list(2, 5))), derived = c(label = "branch", effect = "z"))
  mu <- unname(model$bindings["mu"])
  sites <- list(branch = list(node = "branch", role = "branch", scale = 1),
                z = list(node = "z", role = "innovation", scale = 1))
  sites[[mu]] <- list(node = mu, role = "coefficient", scale = .2)
  groups <- list(list(method = "FiniteReadout", nodes = "branch", coarse = FALSE),
                 list(method = "FactorSlice", nodes = c(mu, "z"), coarse = FALSE))
  cluster <- list(innovations = "z", group = c(1L, 1L), y = y, se = c(.5, .5),
                  sign = 1, branch = "branch", loading = "loading", mean = "loc[]",
                  precision = "prec[]", labels = 2L, cuts = 0, weights = "w[]")
  program <- bt_sampler_program(model, groups, sites, branches = 2L,
                                jumps = list(nodes = c("branch", mu), cluster = cluster))
  fit <- bt_fit(program, chains = 2L, sample = 5000L, burnin = 200L, adapt = 300L,
                cores = 1L, seed = 39117L, silent = TRUE)
  draw <- as.matrix(fit$population)
  chain <- bt_sample_info(fit$population)$chain

  # Integrate in the original coordinates, including the beta prior
  # exactly once. The jump uses a logit coordinate for mu.
  reference <- function(n) {
    grid <- expand.grid(mu = (seq_len(n) - .5) / n, z = (seq_len(4*n) - .5) * 4/n - 8,
                        label = 1:2)
    loc <- grid$mu + grid$label * grid$z / 3
    low <- c(1, .3)[grid$label]
    weight <- c(.35, .65)[grid$label] * dbeta(grid$mu, 2, 5) * dnorm(grid$z)
    for (v in y) weight <- weight * dnorm(v, loc, .5) * low /
      (pnorm(0, loc, .5) * low + pnorm(0, loc, .5, lower.tail = FALSE))
    selected <- grid$label == 2
    colSums(weight * cbind(selected, grid$mu, selected * grid$z, selected * grid$z^2)) / sum(weight)
  }
  exact <- reference(160L)
  expect_lt(max(abs(reference(80L) - exact)), .001)
  selected <- draw[, "label"] == 2
  values <- cbind(selected, draw[, "mu"], selected * draw[, "effect"], selected * draw[, "effect"]^2)
  for (j in seq_along(exact)) {
    expect_lt(abs(mean(values[, j]) - exact[j]), 5 * bt_mean_mcse(values[, j], chain) + .001)
  }
})
