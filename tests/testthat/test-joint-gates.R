.check_gate_conditional <- function(y, loading, weight, cut, sample, seed) {
  # Selection weights enter the proposal only. The target is Gaussian.
  design <- bt_design(~ 1, data.frame(y))
  m <- bt_regression(design, c(
    "w[1] <- 1", "w[2] <- weight",
    "for (i in 1:N) {",
    "  mu[i] <- eta[i] + loading * z",
    "  prec[i] <- 16",
    "  y[i] ~ dnorm(mu[i], prec[i])",
    "}"), list(y = y, loading = loading, weight = weight),
    priors = list(intercept = prior("normal", list(0, .5)), z = prior("normal", list(0, 1))),
    nulls = list(intercept = prior("point", list(0))))
  sites <- lapply(m$sites, function(site) {
    site$role <- if (is.null(site$law)) "indicator" else if (site$id == "z") "innovation" else "intercept"
    site$scale <- .5
    site
  })
  id <- design$ids
  key <- unname(m$groups[id])
  own <- Filter(function(s) identical(s$id, id) && !is.null(s$law), sites)[[1L]]$node
  plan <- list(location = list(ids = id, group = 1L, groups = key, nodes = own, mean = 0, sd = .5),
               innovations = "z", sizes = 1L, membership = rep(1L, 4L), loadings = "loading",
               mean = "mu[]", precision = "prec[]", y = y, se = rep(.25, 4L), cuts = cut,
               sign = 1, branch = "N", labels = 4L, weights = "w[]")
  program <- function(declaration) {
    bt_sampler_program(m, list(list(method = "GatedSlice", nodes = own)), sites, joint_gates = declaration)
  }
  fit <- function(declaration) {
    bt_fit(program(declaration), chains = 2L, sample = sample, burnin = 200L, adapt = 200L, seed = seed)
  }
  result <- fit(plan)
  v <- loading^2 + 1 / (16 * length(y))
  probability <- stats::plogis(stats::dnorm(mean(y), 0, sqrt(v + .25), log = TRUE) -
                                 stats::dnorm(mean(y), 0, sqrt(v), log = TRUE))
  chain <- rep(1:2, each = sample)
  compare <- function(draws, expected) {
    expect_lt(abs(mean(draws) - expected), 4 * bt_mean_mcse(as.numeric(draws), chain))
  }
  compare(result$events[, key], probability)
  compare(as.matrix(result$population)[, id], probability * .25 * mean(y) / (v + .25))
  compare(as.matrix(result$population)[, "z"], loading * mean(y) * ((1 - probability) / v + probability / (v + .25)))

  list(plan = plan, program = program, fit = fit)
}

test_that("a joint gate proposal recovers Gaussian inclusion and moment identities", {
  case <- .check_gate_conditional(c(.25, .6, .35, .9), .4, .15, 1.96, 4000L, 29621L)
  plan <- case$plan
  program <- case$program
  fit <- case$fit
  own <- plan$location$nodes
  invalid <- plan
  invalid$location$group <- 0L
  expect_error(program(invalid), class = "bt_invalid_model")
  invalid <- plan
  invalid$membership[2L] <- 2L
  expect_error(fit(invalid), "Invalid gate grouping")
  invalid <- plan
  invalid$loadings <- own
  expect_error(fit(invalid), "change a proposal input")
})

test_that("the gate proposal uses the same anchor in both directions", {
  # With a small random intercept and a sharp change in weights, an
  # anchor at the current coefficient biases the posterior mean.
  .check_gate_conditional(c(.1, .2, .3, .4), .035, .1, 2.58, 16000L, 181919L)
})

test_that("a negative-direction proposal preserves active and dormant moments for two gates", {
  # Only the proposal has selection weights. The exact target is Gaussian.
  x <- seq(.25, 2, .25)
  y <- c(-.22, -.38, -.30, -.48, -.40, -.14, -.28, -.35)
  design <- bt_design(~ x, data.frame(x), scale = FALSE)
  slab <- prior("normal", list(0, .5))
  spike <- prior("point", list(0))
  m <- bt_regression(design, c(
    "w[1] <- 1", "w[2] <- .7", "loading <- .035",
    "for (i in 1:N) {",
    "  mu[i] <- eta[i] + loading * z",
    "  prec[i] <- 16",
    "  y[i] ~ dnorm(mu[i], prec[i])",
    "}"), list(y = y),
    priors = list(intercept = slab, x = slab, z = prior("normal", list(0, 1))),
    nulls = list(intercept = spike, x = spike))
  ids <- design$ids
  sites <- lapply(m$sites, function(site) {
    site$role <- if (is.null(site$law)) "indicator" else if (site$id == "z") "innovation" else
      if (site$id == ids[1]) "intercept" else "coefficient"
    site$scale <- .5
    site
  })
  own <- vapply(ids, function(id) {
    Filter(function(s) identical(s$id, id) && !is.null(s$law), sites)[[1L]]$node
  }, "", USE.NAMES = FALSE)
  groups <- unname(m$groups[ids])
  plan <- list(location = list(ids = ids, group = 1:2, groups = groups, nodes = own,
                               mean = c(0, 0), sd = c(.5, .5)),
               innovations = "z", sizes = 1L, membership = rep(1L, 8L), loadings = "loading",
               mean = "mu[]", precision = "prec[]", y = y, se = rep(.25, 8L), cuts = .8,
               sign = -1, branch = "N", labels = 8L, weights = "w[]")
  steps <- lapply(own, function(node) list(method = "GatedSlice", nodes = node))
  program <- bt_sampler_program(m, steps, sites, joint_gates = plan)
  fit <- bt_run(program$program, program$data, unique(c(program$monitor, own)),
                sampler_plan = program$sampler_plan_spec, modules = "BayesTools",
                chains = 2L, sample = 2400L, burnin = 150L, adapt = 150L, seed = 449651L)
  draws <- do.call(rbind, lapply(fit$chains, as.matrix))
  active <- draws[, m$gates[[groups[1]]]]
  raw <- draws[, own[1]]

  # Integrate the four equally probable masks. In each, Cov(intercept, y) = u 1'.
  mask <- expand.grid(a = 0:1, b = 0:1)
  moments <- vapply(1:4, function(j) {
    u <- .25 * mask$a[j]
    V <- diag(1 / 16, 8L) + .035^2 + u + .25 * mask$b[j] * tcrossprod(x)
    precision <- solve(V)
    score <- precision %*% y
    log_mass <- -.5 * (as.numeric(determinant(V)$modulus) + sum(y * score))
    c(log_mass, (u * sum(score))^2 + u - u^2 * sum(precision))
  }, numeric(2))
  target <- stats::weighted.mean(moments[2, ], exp(moments[1, ]))
  chain <- rep(1:2, each = 2400L)
  compare <- function(values, expected) {
    expect_lt(abs(mean(values) - expected), 5 * bt_mean_mcse(values, chain))
  }
  compare(active * raw^2, target)
  compare((1 - active) * raw, 0)
})
