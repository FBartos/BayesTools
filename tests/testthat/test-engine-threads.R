# Parallel chains run in threads of this process, each with its own JAGS model.

# The updates of JAGS can differ in the last bit between two models
same <- function(x, y) expect_equal(x, y, tolerance = 1e-8)

test_that("the number of cores does not change the draws, the states or the samplers", {
  data <- list(y = c(0.3, 1.1, -0.4, 0.8), g = c(1, 1, 2, 2))
  program <- "model {
    mu ~ dnorm(0, 1)
    tau ~ dgamma(2, 1)
    for (j in 1:2) { b[j] ~ dnorm(mu, tau) }
    for (i in 1:4) { y[i] ~ dt(b[g[i]], 2, 4) }
  }"
  run <- function(cores, plan = NULL) {
    bt_run(program, data, c("mu", "tau", "b"), chains = 3L, sample = 50L, burnin = 20L, adapt = 100L, thin = 2L,
           seed = 5L, cores = cores, sampler_plan = plan)
  }
  one <- run(1L)
  for (cores in 2:4) {
    many <- run(cores)
    same(many$chains, one$chains)
    same(many$end_state, one$end_state)
    expect_identical(many$samplers, one$samplers)
  }
  # Extended with another number of cores
  same(bt_extend(many, 30L, cores = 1L)$chains, bt_extend(one, 30L, cores = 2L)$chains)
  same(run(2L, list(version = 2L, groups = list()))$chains, one$chains)
})

test_that("samplers with their own state per likelihood run in parallel", {
  case <- latent_case("negbinomial")
  model <- latent_model(case)
  joint <- bt_gaussian_sampler(model, stats::setNames(list(1, 1), case$design$ids), list(tau = list(rows = list(g = 1))))
  fit <- function(cores) {
    bt_fit(model, samplers = list(gaussian = joint), chains = 3L, sample = 100L, burnin = 50L, adapt = 50L,
           seed = 3L, cores = cores)
  }
  expect_true(any(grepl("GaussianReduced", names(fit(1L)$execution$samplers))))
  same(fit(3L)$execution$chains, fit(1L)$execution$chains)
})

test_that("a failure in one of the parallel chains is reported", {
  # The mean of z leaves [0, 1] while it is monitored
  program <- "model { x ~ dnorm(0, 1); z ~ dbern(x) }"
  inits <- list(list(x = 0.5), list(x = 0.5))
  expect_error(bt_run(program, list(), "z", chains = 2L, cores = 2L, sample = 1000L, burnin = 0L, adapt = 0L,
                      seed = 1L, inits = inits), "Invalid parent values", class = "bt_engine_backend_error")
})

test_that("parallel chains stop at a time limit", {
  program <- "model { for (i in 1:2000) { x[i] ~ dnorm(0, 1) } }"
  started <- proc.time()[["elapsed"]]
  setTimeLimit(elapsed = 1, transient = TRUE)
  on.exit(setTimeLimit())
  stopped <- expect_error(bt_run(program, list(), "x[1]", chains = 2L, cores = 2L, sample = 1e8, burnin = 0L,
                                 adapt = 0L, seed = 1L), "time limit")
  # Not a failure of JAGS, after which a caller could try again
  expect_false(inherits(stopped, "bt_engine_error"))
  setTimeLimit()
  expect_lt(proc.time()[["elapsed"]] - started, 30)
  run <- bt_run(program, list(), "x[1]", chains = 2L, cores = 2L, sample = 10L, burnin = 0L, adapt = 0L, seed = 1L)
  expect_identical(vapply(run$chains, nrow, 1L), c(10L, 10L))
})

test_that("samplers of the glm module, which share a workspace, run one chain after another", {
  loaded <- "glm" %in% rjags::list.modules()
  rjags::load.module("glm", quiet = TRUE)
  if (!loaded) on.exit(rjags::unload.module("glm", quiet = TRUE))
  program <- "model {
    a ~ dnorm(0, 0.1)
    b ~ dnorm(0, 0.1)
    for (i in 1:40) { logit(p[i]) <- a + b * x[i]; y[i] ~ dbern(p[i]) }
  }"
  data <- list(x = seq(-2, 2, length.out = 40), y = rep(c(0, 0, 1, 1), 10))
  run <- function(cores) {
    bt_run(program, data, c("a", "b"), chains = 2L, sample = 500L, burnin = 100L, adapt = 100L, seed = 41L, cores = cores)
  }
  one <- run(1L)
  expect_true(any(startsWith(names(one$samplers), "glm::")))
  same(run(2L)$chains, one$chains)
})
