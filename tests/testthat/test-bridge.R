test_that("a binding exposes declared IDs, normalized laws and exact fixed parameters", {
  y <- c(.1, -.2, .15, .12, -.04, .09)
  model <- bt_model("model{ for(i in 1:6){ y[i] ~ dnorm(mu, pow(sd, -2)) } }",
    list(y = y), list(effect = prior("normal", list(0, .5), list(0, Inf)),
                      scale = prior("point", list(.25))), nodes = c("mu", "sd"))
  fit <- bt_fit(model, chains = 2L, sample = 1200L, burnin = 150L, adapt = 500L, seed = 12L)
  likelihood <- function(parameters, outcome) {
    sum(dnorm(outcome, parameters[["effect"]], parameters[["scale"]], log = TRUE))
  }
  expected <- log(integrate(function(x) {
    vapply(x, function(mu) 2 * dnorm(mu, 0, .5) * prod(dnorm(y, mu, .25)), 0)
  }, 0, Inf, rel.tol = 1e-10)$value)
  set.seed(91L)
  before <- .Random.seed
  one <- bt_bridge(fit, likelihood, outcome = y, seed = 13L)
  expect_identical(before, .Random.seed)
  expect_equal(one$source, fit$source)
  expect_s3_class(one$bridge, "bridge")
  expect_lt(abs(one$logml - expected), .12)
  restored <- unserialize(serialize(fit, NULL))
  expect_equal(one$logml, bt_bridge(restored, likelihood, outcome = y, seed = 13L)$logml)
  other <- bt_bridge(fit, likelihood, outcome = y, method = "warp3", repetitions = 2L, seed = 14L)
  expect_s3_class(other$bridge, "bridge_list")
  expect_lt(max(abs(other$bridge$logml - expected)), .12)
  expect_identical(other$logml, median(other$bridge$logml))
  expect_error(bt_bridge(fit, function(x) rep(0, 2), seed = 1L), class = "bt_bridge_error")
  expect_identical(before, .Random.seed)
  wrong <- function(draws) list(values = draws[1L, , drop = FALSE], laws = model$priors)
  expect_error(bt_bridge(fit, likelihood, outcome = y, extra = wrong), class = "bt_bridge_error")
})

test_that("a fixed model has an exact likelihood and no proposal", {
  model <- bt_model("model { y ~ dnorm(mu, 1) }", list(y = -.1),
                    list(mu = prior("point", list(.2))))
  fit <- bt_fit(model, chains = 1L, sample = 20L, burnin = 0L, adapt = 0L, seed = 13L)
  f <- function(x) dnorm(-.1, x[["mu"]], 1, log = TRUE)
  result <- bt_bridge(fit, f)
  expect_null(result$bridge)
  expect_identical(result$method, "exact")
  expect_equal(result$logml, dnorm(-.1, .2, 1, log = TRUE))
  expect_error(bt_bridge(fit, function(x) NA_real_), class = "bt_bridge_error")
  expect_error(bt_bridge(fit, f, seed = -1L), class = "bt_bridge_error")
  mixture <- bt_model("model { y ~ dnorm(mu, 1) }", list(y = -.1),
                      list(mu = prior("normal", list(0, .5))),
                      nulls = list(mu = prior("point", list(0))))
  averaged <- bt_fit(mixture, chains = 1L, sample = 80L, burnin = 50L, adapt = 100L, seed = 7L)
  expect_error(bt_bridge(averaged, f), class = "bt_bridge_error")
})

test_that("regression evidence retains the original full likelihood", {
  y <- c(.01, -.1, .25, .12, .31)
  d <- bt_design(~x, data.frame(x = seq_along(y)))
  normal <- prior("normal", list(0, .2))
  model <- bt_regression(d, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 4) }",
    list(y = y), list(mu_intercept = normal, mu_x = normal))
  fit <- bt_fit(model, chains = 2L, sample = 1000L, burnin = 100L, adapt = 350L, seed = 23L)
  f <- function(parameters, outcome, design) {
    mean <- as.numeric(design$matrix %*% parameters[design$ids])
    sum(dnorm(outcome, mean, .5, log = TRUE))
  }
  M <- diag(.25, length(y)) + .2^2 * tcrossprod(d$matrix)
  expected <- -.5 * (length(y) * log(2*pi) + as.numeric(determinant(M)$modulus) +
                    sum(y * solve(M, y)))
  expect_lt(abs(bt_bridge(fit, f, outcome = y, design = d, seed = 3L)$logml - expected), .06)
})
