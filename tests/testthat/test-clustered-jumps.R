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
