test_that("a clustered jump preserves branch probabilities and conditional moments", {
  model <- bt_model(paste(
    "model { branch ~ dcat(prob[])",
    "  loading <- branch - 1",
    "  z ~ dnorm(0, 1)",
    "  loc[1] <- mu + loading * z",
    "  prec[1] <- 4",
    "  y[1] ~ dnorm(loc[1], prec[1]) }", sep = "\n"),
    list(prob = c(.45, .55), y = .8), list(mu = prior("normal", list(0, .5))),
    derived = c(label = "branch", innovation = "z"))
  sites <- list(branch = list(node = "branch", role = "branch", scale = 1),
                z = list(node = "z", role = "innovation", scale = 1))
  mu <- unname(model$bindings["mu"])
  sites[[mu]] <- list(node = mu, role = "coefficient", scale = .5)
  groups <- list(list(method = "FiniteReadout", nodes = "branch", coarse = FALSE))
  cluster <- list(innovations = "z", group = 1L, y = .8, se = .5, sign = 1, branch = "branch",
                  loading = "loading", mean = "loc[]", precision = "prec[]")
  declare <- function(x) {
    bt_sampler_program(model, groups, sites, branches = 2L,
                       jumps = list(nodes = c("branch", mu), cluster = x))
  }
  run <- function(program) {
    bt_fit(program, chains = 2L, sample = 2500L, burnin = 100L, adapt = 200L, seed = 182L,
           cores = 1L, silent = TRUE)
  }
  draw <- as.matrix(run(declare(cluster))$population)
  # Integrate the Gaussian coefficient and the independent random intercept.
  variance <- c(.5, 1.5)
  weight <- c(.45, .55) * dnorm(.8, sd = sqrt(variance))
  weight <- weight / sum(weight)
  expect_lt(abs(mean(draw[, "label"] == 2) - weight[2]), .04)
  expect_lt(abs(mean(draw[, "mu"]) - sum(weight * .25 * .8 / variance)), .04)
  expect_lt(abs(mean(draw[, "innovation"]) - weight[2] * .8 / variance[2]), .05)

  invalid <- cluster
  invalid$innovations <- mu
  expect_error(declare(invalid), class = "bt_invalid_model")
  invalid <- cluster
  invalid$group <- 2L
  expect_error(run(declare(invalid)), "Invalid group of a clustered jump", class = "bt_engine_backend_error")
})
