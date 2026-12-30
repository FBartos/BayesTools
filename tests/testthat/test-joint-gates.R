test_that("a joint gate proposal recovers Gaussian inclusion and moment identities", {
  # One random intercept with loading .4. The selection weights in the
  # proposal differ deliberately from the Gaussian target.
  y <- c(.25, .6, .35, .9)
  design <- bt_design(~ 1, data.frame(y))
  m <- bt_regression(design, c(
    "w[1] <- 1", "w[2] <- .15", "loading <- .4",
    "for (i in 1:N) {",
    "  mu[i] <- eta[i] + loading * z",
    "  prec[i] <- 16",
    "  y[i] ~ dnorm(mu[i], prec[i])",
    "}"), list(y = y),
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
               mean = "mu[]", precision = "prec[]", y = y, se = rep(.25, 4L), cuts = 1.96,
               sign = 1, branch = "N", labels = 4L, weights = "w[]")
  program <- function(declaration) {
    bt_sampler_program(m, list(list(method = "GatedSlice", nodes = own)), sites, joint_gates = declaration)
  }
  fit <- function(declaration) {
    bt_fit(program(declaration), chains = 2L, sample = 4000L, burnin = 200L, adapt = 200L, seed = 29621)
  }
  result <- fit(plan)
  v <- .4^2 + 1 / (16 * length(y))
  probability <- stats::plogis(stats::dnorm(mean(y), 0, sqrt(v + .25), log = TRUE) -
                                 stats::dnorm(mean(y), 0, sqrt(v), log = TRUE))
  chain <- rep(1:2, each = 4000L)
  compare <- function(draws, expected) {
    expect_lt(abs(mean(draws) - expected), 4 * bt_mean_mcse(as.numeric(draws), chain))
  }
  compare(result$events[, key], probability)
  compare(as.matrix(result$population)[, id], probability * .25 * mean(y) / (v + .25))
  compare(as.matrix(result$population)[, "z"], .4 * mean(y) * ((1 - probability) / v + probability / (v + .25)))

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
