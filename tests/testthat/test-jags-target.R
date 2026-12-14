test_that("a private JAGS graph replays normalized factors and leaves the fit and RNG alone", {
  y <- c(-.2,.3,.7)
  model <- bt_model("model {
      location <- exp(logScale) * beta + fixed
      for(i in 1:3){ y[i] ~ dnorm(location,4) }
      probability <- ilogit(beta)
      k ~ dbin(probability, 8)
    }", list(y = y, k = 3L),
    list(effect = prior("normal", list(1,.4)), log_width = prior("normal", list(0, .3)),
         constant = prior("point", list(.1))),
    nodes = c("beta", "logScale", "fixed"), derived = c(reported = "location"))
  fit <- bt_fit(model, chains = 2L, sample = 350L, burnin = 150L, adapt = 1000L, seed = 41L)
  before <- serialize(fit, NULL)
  set.seed(377)
  seed <- .Random.seed
  score <- bt_jags_target(fit)
  x <- rbind(c(log_width = -.4, effect = .1), c(.5,.4), c(-.1,-.9), c(-.4,.1))
  expected <- apply(x, 1L, function(v) {
    mean <- exp(v[1L])*v[2L] + .1
    sum(stats::dnorm(y, mean, .5, log = TRUE)) + stats::dbinom(3L, 8L, stats::plogis(v[2L]), log = TRUE)
  })
  expect_equal(score(x), unname(expected), tolerance = 1e-8)
  expect_equal(score(x[2L, ]), unname(expected[2L]), tolerance = 1e-8)
  expect_equal(attr(score, "bt_batch")(cbind(x, constant = .1)), unname(expected), tolerance = 1e-8)
  expect_identical(before, serialize(fit, NULL))
  expect_identical(seed, .Random.seed)
  expect_error(score(x[,1L,drop=FALSE]), class = "bt_jags_target_error")
  expect_error(score(cbind(x, extra = 1)), class = "bt_jags_target_error")
  expect_error(score(cbind(x, constant = 0)), "fixed")
  expect_error(score(c(effect = 0, log_width = NA_real_)), "finite")
  expect_error(score(matrix(1, 2, 2)), class = "bt_jags_target_error")
  expect_identical(score(x), unserialize(serialize(score, NULL))(x))
})

test_that("a regression counts aliases once and bridges on the original coordinates", {
  y <- c(.2, -.1, .4, .6)
  dat <- data.frame(x = c(-1, 0, 1, 2))
  d <- bt_design(~x, dat, scale = FALSE)
  model <- bt_regression(d, "for(i in 1:N){ y[i] ~ dnorm(eta[i] + same, 1) }", list(y = y),
                         list(intercept = prior("normal", list(0, .5)), x = prior("normal", list(0, .3))),
                         aliases = c(same = "mu_x"))
  fit <- bt_fit(model, chains = 2L, sample = 1500L, burnin = 200L, adapt = 1000L, seed = 72L)
  score <- bt_jags_target(fit)
  proposal <- c(mu_x = -.2, mu_intercept = .1, same = -.2)
  expected <- sum(stats::dnorm(y, .1 - .2*(dat$x + 1), 1, log = TRUE))
  expect_equal(score(proposal), expected, tolerance = 1e-8)
  expect_equal(score(proposal[-3L]), expected, tolerance = 1e-8)
  proposal["same"] <- .2
  expect_error(score(proposal), "alias")
  V <- diag(4) + .25 + .09*tcrossprod(dat$x + 1)
  exact <- -.5 * (4*log(2*pi) + log(det(V)) + sum(y*solve(V,y)))
  estimate <- bt_bridge(fit, seed = 421L)
  expect_lt(abs(estimate$logml - exact), .03)
})

test_that("whole observed vectors and all-fixed models preserve constants", {
  P <- matrix(c(3, .7, .7, 2), 2)
  y <- c(-.5, .2)
  model <- bt_model("model {
    offsets[1] <- mu
    offsets[2] <- 2*mu
    y[1:2] ~ dmnorm(offsets[], precision[,])
  }", list(y = y, precision = P), list(mu = prior("point", list(.15))))
  fit <- bt_fit(model, chains = 1L, sample = 6L, burnin = 0L, adapt = 0L, seed = 1L)
  residual <- y - c(.15,.3)
  exact <- -log(2*pi) + .5 * (log(det(P)) - sum(residual * (P %*% residual)))
  score <- bt_jags_target(fit)
  expect_equal(score(numeric()), exact, tolerance = 1e-8)
  expect_equal(score(matrix(numeric(), 5L, 0L)), rep(exact, 5L), tolerance = 1e-8)
  expect_equal(bt_bridge(fit)$logml, exact, tolerance = 1e-8)
})

test_that("the target refuses missing laws, inactive coordinates and invalid proposals", {
  fit <- function(model) bt_fit(model, chains = 1L, sample = 100L, burnin = 100L, adapt = 1000L, seed = 14L)
  normal <- prior("normal", list(0,1))
  latent <- bt_model("model { latent ~ dnorm(0,1); y ~ dnorm(mu + latent,1) }",
                     list(y = .1), list(mu = normal))
  expect_error(bt_jags_target(fit(latent)), "latent", class = "bt_jags_target_error")
  gated <- bt_model("model { y ~ dnorm(mu,1) }", list(y=.2), list(mu=normal),
                    nulls = list(mu = prior("point", list(0))))
  expect_error(bt_jags_target(fit(gated)), class = "bt_jags_target_error")
  compound <- bt_model("model { y ~ dnorm(0,1/variance) }", list(y=.2),
                       list(variance = prior("invgamma", list(2, 1))))
  score <- bt_jags_target(fit(compound))
  expect_equal(score(c(variance=.5)),dnorm(.2,0,sqrt(.5),log=TRUE),tolerance=1e-8)
  prior_only <- bt_model("model { }", list(), list(mu = normal))
  expect_error(bt_jags_target(fit(prior_only)), "no observed")
  direct <- bt_model("model { y ~ dnorm(mu,1) }", list(y=.2), list(mu=prior("uniform",list(0,1))))
  score <- bt_jags_target(fit(direct))
  expect_error(score(c(mu = -1)), "support")
  expect_equal(score(c(mu = .3)), stats::dnorm(.2, .3, 1, log = TRUE), tolerance = 1e-8)
})

test_that("serialized scoring recipes run in fresh worker processes", {
  fit <- bt_fit(bt_model("model { y ~ dnorm(mu,4) }", list(y = .3), list(mu = prior("normal", list(0,1)))),
                chains = 1L, sample = 40L, burnin = 50L, adapt = 250L, seed = 17L)
  score <- bt_jags_target(fit)
  worker <- parallel::makePSOCKcluster(1L)
  on.exit(parallel::stopCluster(worker))
  parallel::clusterCall(worker, function(paths) {
    .libPaths(paths)
    loadNamespace("BayesTools")
    TRUE
  }, .libPaths())
  x <- cbind(mu = c(.2, -.3))
  value <- parallel::clusterCall(worker, score, x)[[1L]]
  expect_equal(value, score(x), tolerance = 1e-8)
})
