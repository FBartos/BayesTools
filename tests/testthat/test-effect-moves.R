# Two arms in each of six groups. The first block has two correlated effects
# by arm. The second has one effect of a group, correlated between groups. The
# rest of the total variance is integrated into the residual variance.
.effect_model <- function(total = prior("normal", list(0, 1), list(0, Inf))) {
  group <- rep(1:6, each = 2L)
  arm <- rep(0:1, 6L)
  d <- data.frame(arm = arm, dose = c(-1, .5, 2, 0, -.5, -1)[group])
  R <- outer(1:6, 1:6, function(i, j) .6^abs(i - j))
  y <- c(.9, .1, .3, .6, 1.4, 1.2, -.2, .4, .5, -.3, .2, .7)
  data <- list(y = y, group = group, Z = cbind(1 - arm, arm), K = t(chol(R)))
  ids <- paste0("auxiliary", 1:18)
  code <- c(
    "L[1] <- 1", "L[2] <- cor", "L[3] <- sqrt(1 - pow(cor, 2))",
    "one <- tau * sqrt(share)", "two <- tau * sqrt((1 - share) * inner)",
    sprintf("a[%d,%d] <- auxiliary%d", rep(1:6, each = 2L), rep(1:2, 6L), 1:12), sprintf("b[%d] <- auxiliary%d", 1:6, 13:18),
    "for(g in 1:6){",
    "  u[g,1] <- L[1]*a[g,1]",
    "  u[g,2] <- L[2]*a[g,1] + L[3]*a[g,2]",
    "  v[g] <- inprod(K[g,1:6], b[1:6])",
    "}",
    "for(i in 1:N){",
    "  mean[i] <- eta[i] + one*inprod(Z[i,1:2], u[group[i],1:2]) + two*v[group[i]]",
    "  y[i] ~ dnorm(mean[i], 1/(.09 + pow(tau, 2)*(1 - share)*(1 - inner)))",
    "}")
  normal <- prior("normal", list(0, 1))
  model <- bt_regression(bt_design(~ arm + dose, d), code, data,
    priors = list(intercept = normal, arm = prior("normal", list(.2, .7)), dose = prior("normal", list(0, .5)),
                  tau = total, share = prior("beta", list(2, 1.5)), inner = prior("beta", list(2, 2)),
                  cor = prior("uniform", list(-1, 1))),
    nulls = list(arm = prior("point", list(0)), dose = prior("point", list(0))),
    auxiliary = setNames(rep(list(normal), 18L), sprintf("z%d", 1:18)))
  effects <- list(scale = list(root = "tau", shares = c("share", "inner"), paths = cbind(c(1, -1, -1), c(0, 1, -1))),
    blocks = list(
      list(innovations = matrix(ids[1:12], 6L, byrow = TRUE), design = data$Z, group = group, loading = "one",
           factor = "L[]", covariance = "cor", leaf = 1L),
      list(innovations = matrix(ids[13:18], 6L), design = matrix(1, 12L, 1L), group = group, group_factor = data$K,
           loading = "two", leaf = 2L)))
  nodes <- c("tau", "share", "inner")
  sites <- setNames(lapply(nodes, function(id) list(node = id, id = id, role = "parameter", scale = 1)), nodes)
  list(model = model, effects = effects, data = data, R = R,
       program = function(effects) bt_sampler_program(model, list(list(method = "FactorSlice", nodes = nodes)), sites, effects = effects))
}

# Posterior means by Gauss-Legendre quadrature over the covariance parameters.
# The coefficients and the random effects have closed-form integrals.
.effect_posterior <- function(m, size = c(30L, 8L)) {
  rule <- function(n) {
    k <- seq_len(n - 1L)
    J <- matrix(0, n, n)
    J[cbind(k, k + 1L)] <- J[cbind(k + 1L, k)] <- k/sqrt(4*k^2 - 1)
    e <- eigen(J, symmetric = TRUE)
    cbind((e$values + 1)/2, e$vectors[1L, ]^2)
  }
  scale <- rule(size[1L])
  other <- rule(size[2L])
  X <- unname(m$model$design$matrix)
  mean <- c(0, .2, 0)
  variance <- c(1, .49, .25)
  sums <- numeric(9L)
  total <- 0
  same <- outer(m$data$group, m$data$group, "==")
  arms <- tcrossprod(m$data$Z)
  known <- m$R[m$data$group, m$data$group]
  grid <- as.matrix(expand.grid(seq_len(size[1L]), seq_len(size[2L]), seq_len(size[2L]), seq_len(size[2L])))
  for (i in seq_len(nrow(grid))) {
    rules <- rbind(scale[grid[i, 1L], ], other[grid[i, -1L], ])
    at <- rules[, 1L]
    tau <- 3*at[1L]
    cor <- 2*at[4L] - 1
    rest <- tau^2*(1 - at[2L])
    V <- tau^2*at[2L]*same*(arms + cor*(1 - arms)) + rest*at[3L]*known + diag(.09 + rest*(1 - at[3L]), 12L)
    base <- prod(rules[, 2L])*dnorm(tau)*dbeta(at[2L], 2, 1.5)*dbeta(at[3L], 2, 2)
    for (open in list(c(TRUE, FALSE, FALSE), c(TRUE, TRUE, FALSE), c(TRUE, FALSE, TRUE), c(TRUE, TRUE, TRUE))) {
      x <- X[, open, drop = FALSE]
      D <- diag(variance[open], sum(open))
      C <- chol(V + x %*% D %*% t(x))
      r <- backsolve(C, m$data$y - x %*% mean[open], transpose = TRUE)
      w <- base*exp(-sum(log(diag(C))) - .5*sum(r^2))
      b <- numeric(3L)
      b[open] <- mean[open] + D %*% t(x) %*% backsolve(C, r)
      total <- total + w
      sums <- sums + w*c(b, open[2:3], tau, at[2:3], cor)
    }
  }
  setNames(sums/total, c("intercept", "arm", "dose", "arm open", "dose open", "tau", "share", "inner", "cor"))
}

test_that("joint moves of random effects keep the posterior", {
  m <- .effect_model()
  target <- .effect_posterior(m)
  fit <- bt_fit(m$program(m$effects), chains = 4L, sample = 10000L, burnin = 500L, adapt = 500L, seed = 11L)
  draws <- as.matrix(fit$population)
  draws <- cbind(draws[, c("mu_intercept", "mu_arm", "mu_dose")], fit$events[, c("arm", "dose")],
                 draws[, c("tau", "share", "inner", "cor")])
  chain <- bt_sample_info(fit$population)$chain
  for (j in seq_along(target)) {
    error <- bt_mean_mcse(draws[, j], chain)
    expect_lt(abs(mean(draws[, j]) - target[[j]]), 4*error + .002, label = names(target)[j])
  }
})

test_that("fixed effects join the moves only inside the random-effect design", {
  group <- c(1, 1, 1, 2, 2, 3)
  z <- c(0, 1, 2, 0, 1, 1)
  X <- cbind(1, z, c(0, 1, 4, 0, 1, 1), c(2, 2, 2, -1, -1, 0))
  block <- list(innovations = matrix(paste0("z", 1:6), 3L, byrow = TRUE), design = cbind(1, z), group = group,
                loading = "s", factor = "L[]")
  # The change of the random effects along each direction equals the change of the fixed effects.
  follows <- function(unit, K = diag(3L)) {
    x <- X[, unit$columns + 1L, drop = FALSE]
    C <- matrix(unit$combination, ncol(x))
    B <- array(unit$weights, c(3L, 2L, ncol(C)))
    for (j in seq_len(ncol(C))) expect_equal(rowSums(cbind(1, z)*(K %*% B[, , j])[group, ]), c(x %*% C[, j]))
  }
  plan <- .effect_block(block, X, gate = c(0L, 1L, 2L, 3L), controlled = c(1L, 1L, 2L))
  expect_identical(plan$innovations, paste0("z", 1:6))
  expect_identical(lapply(plan$units, `[[`, "columns"), list(0L, 1L, 3L))
  # A gate that also controls something else cannot switch.
  expect_identical(vapply(plan$units, `[[`, TRUE, "whole"), c(FALSE, TRUE, FALSE))
  for (unit in plan$units) follows(unit)

  # Correlated groups solve through their factor. An absent coefficient is not observed.
  K <- t(chol(matrix(c(1, .5, .2, .5, 1, .4, .2, .4, 1), 3L)))
  known <- .effect_block(c(block[c("innovations", "design", "group", "loading", "factor")], list(group_factor = K)), X)
  follows(known$units[[1L]], K)

  # Indicators of single observations are outside the design, but their sum is the intercept.
  X <- cbind(z == 0, z == 1, z == 2) + 0
  block$design <- matrix(1, 6L, 1L)
  block$innovations <- matrix(paste0("z", 1:3), 3L)
  cells <- .effect_block(block, X)$units
  expect_length(cells, 1L)
  expect_equal(abs(cells[[1L]]$combination), rep(1/sqrt(3), 3L))

  block$design <- cbind(1, c(z[-6L], 0))
  block$innovations <- matrix(paste0("z", 1:6), 3L)
  expect_identical(.effect_block(block, X)$observed, list(0:1, 0:1, 0L))
  block$group <- group + 1
  expect_error(.effect_block(block, X), class = "bt_invalid_model")
})

test_that("a declaration that does not match the model is refused", {
  m <- .effect_model()
  run <- function(effects) bt_fit(m$program(effects), chains = 1L, sample = 10L, burnin = 0L, adapt = 50L, seed = 1L)
  wrong <- m$effects
  wrong$blocks[[1L]]$loading <- "two"
  expect_error(run(wrong), "changed the likelihood")
  wrong <- m$effects
  wrong$scale$paths <- -wrong$scale$paths
  expect_error(run(wrong), "changed the likelihood")
  wrong <- m$effects
  wrong$blocks[[1L]]$factor <- NULL
  expect_error(run(wrong), "Invalid covariance factor")
  wrong <- m$effects
  wrong$blocks[[2L]]$innovations[1L] <- "tau"
  expect_error(run(wrong), "standard normal innovations")
})

test_that("a gate switches in the joint moves only with all its coefficients", {
  m <- .effect_model()
  units <- function(model, ...) .effect_plan(c(m$effects, list(...)), model)$blocks[[1L]]$units
  whole <- function(units) vapply(units, `[[`, TRUE, "whole")
  expect_identical(whole(units(m$model)), c(FALSE, TRUE, TRUE))
  expect_identical(whole(units(m$model, hold = m$model$gates[["arm"]])), c(FALSE, FALSE, TRUE))

  # The second coefficient of the factor is a constant, but also gated.
  d <- data.frame(x = factor(rep(1:3, 4)), group = rep(1:4, each = 3L))
  point <- prior("point", list(0))
  auxiliary <- setNames(rep(list(prior("normal", list(0, 1))), 12L), sprintf("z%d", 1:12))
  model <- bt_regression(bt_design(~ x, d, contrast = "treatment"),
    "for(i in 1:N){ y[i] ~ dnorm(eta[i], 1) }", list(y = rep(0, 12L)),
    priors = list(mu_intercept = prior("normal", list(0, 1)), `mu_x[1]` = prior("normal", list(0, 1)),
                  `mu_x[2]` = prior("point", list(.3))),
    nulls = list(`mu_x[1]` = point, `mu_x[2]` = point), auxiliary = auxiliary, expanded = TRUE)
  block <- list(innovations = matrix(paste0("auxiliary", 1:12), 4L, byrow = TRUE),
                design = unname(model$design$matrix), group = d$group, loading = "s", factor = "L[]")
  plan <- .effect_plan(list(blocks = list(block)), model)
  expect_length(plan$coefficients, 2L)
  expect_identical(whole(plan$blocks[[1L]]$units), c(FALSE, FALSE))
})

test_that("known group factors can be negative and shares cannot be gated", {
  block <- list(innovations = matrix(c("z1", "z2"), 2L), design = matrix(1, 4L, 1L), group = c(1, 1, 2, 2),
                loading = "s", group_factor = c(-1, 2))
  X <- matrix(1, 4L, 1L)
  signed <- .effect_block(block, X)
  expect_identical(signed$observed, list(0L, 0L))
  expect_equal(signed$units[[1L]]$weights, c(-1, .5))
  expect_equal(.effect_block(modifyList(block, list(group_factor = diag(c(-1, 2)))), X)$units[[1L]]$weights, c(-1, .5))

  m <- .effect_model()
  m$effects$scale$shares <- "arm"
  m$effects$scale$paths <- matrix(c(1, -1), 2L)
  expect_error(.effect_plan(m$effects, m$model), "continuous parameter", class = "bt_invalid_model")
})

test_that("joint moves refuse a total that can be negative and shares that are not a tree", {
  signed <- .effect_model(prior("normal", list(0, 1)))
  expect_error(bt_fit(signed$program(signed$effects), chains = 1L, sample = 100L, burnin = 100L, adapt = 100L, seed = 1L),
               "prior on positive values")
  m <- .effect_model()
  m$effects$scale$paths[3L, ] <- c(0, -1)
  expect_error(m$program(m$effects), "Invalid shares of the variance components")
})

# Eight groups with an independent effect and eight with a related one, each
# with a switch.
.pair_model <- function(gates = TRUE, crossed = FALSE) {
  group <- rep(1:8, c(3L, 1L, 2L, 2L, 1L, 3L, 2L, 2L))
  other <- if (crossed) c(1L, 2L, 3L, 2L, 4L, 4L, 5L, 6L, 6L, 7L, 7L, 8L, 7L, 1L, 5L, 6L) else group
  n <- length(group)
  R <- outer(1:8, 1:8, function(i, j) .8^abs(i - j))
  y <- c(.8, .9, .5, .9, .7, .3, .6, .1, -.1, -.4, -.2, -.6, -.1, -.5, .2, -.2)
  data <- list(y = y, group = group, other = other, K = t(chol(R)))
  ids <- paste0("auxiliary", 1:16)
  code <- c(
    sprintf("one <- tau * sqrt(share)%s", if (gates) " * first" else ""),
    sprintf("two <- tau * sqrt(1 - share)%s", if (gates) " * second" else ""),
    sprintf("a[%d] <- auxiliary%d", 1:8, 1:8), sprintf("b[%d] <- auxiliary%d", 1:8, 9:16),
    "for(g in 1:8){ v[g] <- inprod(K[g,1:8], b[1:8]) }",
    "for(i in 1:N){ y[i] ~ dnorm(eta[i] + one*a[group[i]] + two*v[other[i]], 16) }")
  normal <- prior("normal", list(0, 1))
  on <- prior("point", list(1))
  off <- prior("point", list(0))
  model <- bt_regression(bt_design(~ 1, data.frame(y = y)), code, data,
    priors = c(list(intercept = normal, tau = prior("normal", list(0, 1), list(0, Inf)), share = prior("beta", list(2, 1.5))),
               if (gates) list(first = on, second = prior("point", list(1), prior_weights = 2))),
    nulls = if (gates) list(first = off, second = off) else list(), auxiliary = setNames(rep(list(normal), 16L), sprintf("z%d", 1:16)))
  effects <- list(scale = list(root = "tau", shares = "share", paths = cbind(c(1, -1)), gates = if (gates) c("first", "second")), pairs = list(c(2L, 1L)), blocks = list(
    list(innovations = matrix(ids[1:8]), design = matrix(1, n, 1L), group = group, loading = "one", leaf = 1L, gate = if (gates) "first"),
    list(innovations = matrix(ids[9:16]), design = matrix(1, n, 1L), group = other, group_factor = data$K, loading = "two", leaf = 2L,
         gate = if (gates) "second")))
  sites <- setNames(lapply(c("tau", "share"), function(id) list(node = id, id = id, role = "parameter", scale = 1)), c("tau", "share"))
  list(model = model, effects = effects, data = data, R = R,
       program = function(effects) bt_sampler_program(model, list(list(method = "FactorSlice", nodes = names(sites))), sites, effects = effects))
}

test_that("two effects share their variance, and switch when they have the same groups", {
  for (moves in c("all", "crossed", "variances", "ungated")) {
    gates <- moves != "ungated"
    m <- .pair_model(gates, moves == "crossed")
    expect_identical(m$program(m$effects)$sampler_plan_spec$effects$pairs[[1L]]$same, moves != "crossed")
    # The variance of an effect that is out of the model alone
    if (moves == "variances") m$effects$pairs <- NULL
    group <- m$data$group
    other <- m$data$other
    n <- length(group)
    grid <- expand.grid(tau = (seq_len(400L) - .5)/100, share = (seq_len(100L) - .5)/100)
    sets <- if (gates) expand.grid(first = 0:1, second = 0:1) else data.frame(first = 1, second = 1)
    sums <- 0
    for (k in seq_len(nrow(sets))) {
      open <- unlist(sets[k, ])
      w <- vapply(seq_len(nrow(grid)), function(i) {
        v <- grid$tau[i]^2*c(grid$share[i], 1 - grid$share[i])*open
        C <- chol(1 + diag(1/16, n) + v[1L]*outer(group, group, "==") + v[2L]*m$R[other, other])
        exp(-sum(log(diag(C))) - .5*sum(backsolve(C, m$data$y, transpose = TRUE)^2))
      }, 1)*dnorm(grid$tau)*dbeta(grid$share, 2, 1.5)*(if (gates) .5*c(1, 2)[1L + open[2L]] else 1)
      sums <- sums + c(sum(w), colSums(w*cbind(grid$tau, grid$share, open[1L], open[2L], open[1L]*open[2L])))
    }
    target <- setNames(sums[-1L]/sums[1L], c("tau", "share", "first", "second", "both"))
    fit <- bt_fit(m$program(m$effects), chains = 4L, sample = 10000L, burnin = 500L, adapt = 500L, seed = 5L)
    draws <- as.matrix(fit$population)[, c("tau", "share")]
    if (gates) draws <- cbind(draws, fit$events[, c("first", "second")], both = fit$events[, "first"]*fit$events[, "second"])
    chain <- bt_sample_info(fit$population)$chain
    for (j in colnames(draws)) {
      error <- bt_mean_mcse(draws[, j], chain)
      expect_lt(abs(mean(draws[, j]) - target[[j]]), 4*error + .001, label = paste(moves, j))
    }
  }
})

test_that("a pair of effects needs the same rows and matching variances", {
  m <- .pair_model()
  wrong <- m$effects
  wrong$blocks[[1L]]$design <- 2*wrong$blocks[[1L]]$design
  expect_error(m$program(wrong), "in the same rows", class = "bt_invalid_model")
  wrong <- m$effects
  wrong$blocks[[1L]]$gate <- "tau"
  expect_error(m$program(wrong), "indicator of a random effect", class = "bt_invalid_model")
  run <- function(effects) bt_fit(m$program(effects), chains = 1L, sample = 10L, burnin = 0L, adapt = 50L, seed = 1L)
  wrong <- m$effects
  wrong$scale$gates <- NULL
  wrong$blocks[[1L]]["gate"] <- list(NULL)
  wrong$blocks[[2L]]["gate"] <- list(NULL)
  expect_error(run(wrong), "variances of a joint move do not match")
  wrong <- m$effects
  wrong$scale$gates <- "first"
  expect_error(m$program(wrong), "one indicator for every variance", class = "bt_invalid_model")
  # An indicator on hold keeps its own sampler.
  held <- m$program(c(m$effects, hold = "none"))$sampler_plan_spec$effects$pairs[[1L]]
  expect_identical(held$free, c(1L, 1L))
  held <- m$program(c(m$effects, hold = unname(m$model$gates[["second"]])))$sampler_plan_spec$effects$pairs[[1L]]
  expect_identical(held$free, c(1L, 0L))
})

test_that("shifts of two effects between connected groups leave their sum unchanged", {
  m <- .pair_model(crossed = TRUE)
  plan <- .decompose_pairs(m$program(m$effects)$sampler_plan_spec)
  pair <- plan$effects$pairs[[1L]]
  first <- pair$left[m$data$group, , drop = FALSE]
  second <- (m$data$K %*% pair$right)[m$data$other, , drop = FALSE]
  # The groups of the first effect are connected as 1, 2, 6 and 7, as 3, and as 4, 5 and 8.
  expect_identical(pair$same, FALSE)
  expect_identical(max(m$program(m$effects)$sampler_plan_spec$effects$pairs[[1L]]$sets[[1L]]), 3L)
  expect_equal(first, second)
  expect_equal(crossprod(pair$left), diag(3L))
  expect_equal(crossprod(pair$right), diag(pair$size))
  expect_identical(qr(cbind(first, 1))$rank, 3L)
})

test_that("effects switch with proposals from an approximate likelihood", {
  # Two crossed effects and the variance of the estimates. The approximation can
  # have other means and precisions than the likelihood, leave out the effects,
  # and have precisions that depend on them.
  group <- rep(1:6, c(3L, 1L, 2L, 2L, 1L, 3L))
  other <- c(1L, 2L, 3L, 2L, 4L, 4L, 5L, 5L, 1L, 6L, 6L, 3L)
  n <- length(group)
  y <- c(.9, .7, .2, .8, .3, .1, -.2, -.5, .6, -.4, -.1, 0)
  x <- rep(c(1, .8, 1.3), 4L)
  R <- .6^abs(outer(1:6, 1:6, "-"))
  data <- list(y = y, group = group, other = other, x = x, K = t(chol(R)))
  ids <- paste0("auxiliary", 1:12)
  code <- c(
    "one <- tau * sqrt(first * share)", "two <- tau * sqrt(second * (1 - share) * split)",
    "spread <- tau * sqrt(third * (1 - share) * (1 - split))",
    sprintf("a[%d] <- auxiliary%d", 1:6, 1:6), sprintf("b[%d] <- auxiliary%d", 1:6, 7:12),
    "for(g in 1:6){ v[g] <- inprod(K[g,1:6], b[1:6]) }",
    "for(i in 1:N){ near[i] <- eta[i] + x[i]*(one*a[group[i]] + two*v[other[i]]) }",
    "for(i in 1:N){ rough[i] <- .7/(1/16 + pow(spread, 2)) }", "for(i in 1:N){ precision[i] <- rough[i]/.7 }",
    "for(i in 1:N){ bent[i] <- rough[i]*exp(.5*near[i]) }", "for(i in 1:N){ mu[i] <- near[i] + 0*bent[i] }",
    "for(i in 1:N){ y[i] ~ dnorm(mu[i], precision[i]) }")
  switches <- c("first", "second", "third")
  on <- setNames(rep(list(prior("point", list(1))), 3L), switches)
  off <- setNames(rep(list(prior("point", list(0))), 3L), switches)
  model <- bt_regression(bt_design(~ 1, data.frame(y = y)), code, data,
    priors = c(list(intercept = prior("normal", list(0, 1)), tau = prior("normal", list(0, 1), list(0, Inf)),
                    share = prior("beta", list(1, 2)), split = prior("beta", list(2, 1.5))), on),
    nulls = off, auxiliary = setNames(rep(list(prior("normal", list(0, 1))), 12L), sprintf("z%d", 1:12)))
  effects <- function(working) list(
    scale = list(root = "tau", shares = c("share", "split"), paths = rbind(c(1, 0), c(-1, 1), c(-1, -1)), gates = switches),
    pairs = list(1:2), working = working, blocks = list(
      list(innovations = matrix(ids[1:6]), design = matrix(x), group = group, loading = "one", leaf = 1L, gate = "first"),
      list(innovations = matrix(ids[7:12]), design = matrix(x), group = other, group_factor = data$K, loading = "two",
           leaf = 2L, gate = "second")))
  parameters <- c("tau", "share", "split")
  sites <- setNames(lapply(parameters, function(id) list(node = id, id = id, role = "parameter", scale = 1)), parameters)
  program <- function(...) bt_sampler_program(model, list(list(method = "FactorSlice", nodes = parameters)), sites, effects = effects(...))

  # A designated trade also runs between its regular turns.
  shares <- function(pair = NULL) {
    working <- list(y = y, mean = "mu[]", precision = "precision[]")
    working$frequent <- pair
    fit <- bt_fit(program(working), chains = 1L, sample = 40L, burnin = 0L, adapt = 500L, seed = 53L)
    as.matrix(fit$population)[, "share"]
  }
  expect_true(any(shares() != shares(c(1L, 3L))))
  expect_error(shares(c(1L, 1L)), "two different leaves")

  grid <- expand.grid(tau = (seq_len(50L) - .5)/16, share = (seq_len(20L) - .5)/20, split = (seq_len(20L) - .5)/20)
  variance <- grid$tau^2*cbind(grid$share, (1 - grid$share)*grid$split, (1 - grid$share)*(1 - grid$split))
  prior <- dnorm(grid$tau)*dbeta(grid$share, 1, 2)*dbeta(grid$split, 2, 1.5)
  sums <- 0
  for (k in 0:7) {
    open <- bitwAnd(k, c(1L, 2L, 4L)) > 0L
    w <- prior*apply(variance, 1L, function(v) {
      v <- v*open
      C <- chol(1 + diag(1/16 + v[3L], n) + outer(x, x)*(v[1L]*outer(group, group, "==") + v[2L]*R[other, other]))
      exp(-sum(log(diag(C))) - .5*sum(backsolve(C, y, transpose = TRUE)^2))
    })
    sums <- sums + c(sum(w), colSums(w*cbind(as.matrix(grid), t(replicate(nrow(grid), as.numeric(open))), open[1L]*open[2L])))
  }
  target <- setNames(sums[-1L]/sums[1L], c(parameters, switches, "both"))
  for (working in list(list(y = y, mean = "mu[]", precision = "precision[]"), list(y = y + .05, mean = "mu[]", precision = "rough[]"),
                       list(y = y, mean = "eta[]", precision = "precision[]"), list(y = y, mean = "mu[]", precision = "bent[]"))) {
    fit <- bt_fit(program(working), chains = 4L, sample = 10000L, burnin = 500L, adapt = 500L, seed = 3L)
    draws <- cbind(as.matrix(fit$population)[, parameters], fit$events[, switches], both = fit$events[, "first"]*fit$events[, "second"])
    chain <- bt_sample_info(fit$population)$chain
    for (j in names(target)) {
      error <- bt_mean_mcse(draws[, j], chain)
      expect_lt(abs(mean(draws[, j]) - target[[j]]), 4*error + .001, label = paste(working$mean, working$precision, j))
      expect_lt(error, .01)
    }
  }
  # One indicator of two components does not switch in a joint move.
  shared <- effects(NULL)
  shared$scale$gates[2L] <- "first"
  shared$blocks[[2L]]$gate <- "first"
  plan <- bt_sampler_program(model, list(list(method = "FactorSlice", nodes = parameters)), sites, effects = shared)$sampler_plan_spec$effects
  expect_identical(plan$scale$free, c(0L, 0L, 1L))
  expect_identical(plan$pairs[[1L]]$free, c(0L, 0L))
  factored <- effects(NULL)
  factored$blocks[[2L]]$factor <- "two"
  expect_error(bt_sampler_program(model, list(list(method = "FactorSlice", nodes = parameters)), sites, effects = factored),
               "needs one effect of each", class = "bt_invalid_model")
  factored$pairs <- NULL
  plan <- bt_sampler_program(model, list(list(method = "FactorSlice", nodes = parameters)), sites, effects = factored)$sampler_plan_spec$effects
  expect_null(plan$blocks[[2L]]$group_factor)
})

test_that("an effect with a zero factor keeps its standard normal distribution", {
  group <- rep(1:3, each = 3L)
  y <- c(.05, .1, -.2, -.2, -.55, .13, .45, .05, .12)
  ids <- c("tau", "share", sprintf("auxiliary%d", 1:3))
  code <- c("one <- tau * sqrt(share)", "two <- tau * sqrt(1 - share)", sprintf("a[%d] <- auxiliary%d", 1:3, 1:3),
            "for(i in 1:N){ mu[i] <- eta[i] + one*known[group[i]]*a[group[i]] }",
            "for(i in 1:N){ precision[i] <- 1/(1/16 + pow(two, 2)) }",
            "for(i in 1:N){ y[i] ~ dnorm(mu[i], precision[i]) }")
  known <- c(0, .9, 1.2)
  normal <- prior("normal", list(0, 1))
  model <- bt_regression(bt_design(~ 1, data.frame(y = y)), code, list(group = group, known = known, y = y),
    priors = list(intercept = normal, tau = prior("uniform", list(0, 1.3)), share = prior("beta", list(2, 2))),
    auxiliary = setNames(rep(list(normal), 3L), paste0("z", 1:3)))
  sites <- setNames(lapply(ids, function(id) list(node = id, id = id, role = "parameter", scale = 1)), ids)
  effects <- list(scale = list(root = "tau", shares = "share", paths = cbind(c(1, -1))),
                  working = list(y = y, mean = "mu[]", precision = "precision[]"),
                  blocks = list(list(innovations = matrix(ids[3:5]), design = matrix(1, 9L, 1L), group = group,
                                     group_factor = known, loading = "one", leaf = 1L)))
  fit <- bt_fit(bt_sampler_program(model, list(list(method = "FactorSlice", nodes = ids)), sites, effects = effects),
                chains = 2L, sample = 5000L, burnin = 300L, adapt = 300L, seed = 141L)
  z <- as.matrix(fit$population)[, "z1"]
  expect_false(any(z == 0))
  expect_lt(abs(mean(z^2) - 1), 4*bt_mean_mcse(z^2, bt_sample_info(fit$population)$chain))
})
