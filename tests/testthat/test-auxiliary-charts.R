test_that("a centered auxiliary still exposes a standard-normal innovation to the bridge", {
  d <- bt_design(~1, data.frame(y = .2))
  laws <- list(intercept = prior("normal", list(0, .5)), tau = prior("point", list(.3)))
  z <- list(innovation = prior("normal", list(0,1)))
  chart <- list(innovation = list(node = "studyMean", mean = "coefficient1", sd = "tau"))
  code <- "y ~ dnorm(eta[1] + tau*auxiliary1, 25)"
  model <- bt_regression(d, code, list(y = .2), laws, derived = c(center = "studyMean"),
                         auxiliary = z, auxiliary_charts = chart)
  fit <- bt_fit(model, chains = 2L, sample = 1200L, burnin = 150L, adapt = 1000L, seed = 87L)
  x <- as.matrix(fit$population)
  expect_lt(max(abs(x[, "center"] - x[, "mu_intercept"] - .3*x[, "innovation"])), 1e-8)
  score <- function(theta) {
    stats::dnorm(.2, theta[["mu_intercept"]] + theta[["tau"]]*theta[["innovation"]], .2, log = TRUE)
  }
  exact <- stats::dnorm(.2, 0, sqrt(.5^2 + .3^2 + .2^2), log = TRUE)
  expect_lt(abs(bt_bridge(fit, score, seed = 43L)$logml - exact), .03)
  expect_equal(bt_bridge(fit,seed=43L)$logml,bt_bridge(fit,score,seed=43L)$logml,tolerance=1e-8)
  expect_error(bt_regression(d, code, list(y = .2), laws, auxiliary = z,
                             auxiliary_charts = list(other = chart[[1L]])), "existing standard-normal")
  expect_error(bt_regression(d, code, list(y = .2), laws, auxiliary = list(innovation = prior("t", list(0,1,3))),
                             auxiliary_charts = chart), "standard Normal")
  chart$innovation$sd <- "tau * 2"
  expect_error(bt_regression(d, code, list(y = .2), laws, auxiliary = z, auxiliary_charts = chart), "scalar node")
})

test_that("a second binding reuses one coefficient law for sampling, projection and evidence", {
  d <- bt_design(~1,data.frame(y=.2))
  law <- list(intercept=prior("normal",list(0,.5)))
  code <- "y ~ dnorm(eta[1]+other,25)"
  m <- bt_regression(d,code,list(y=.2),law,aliases=c(other="mu_intercept"))
  fit <- bt_fit(m,chains=2,sample=1200,burnin=100,adapt=500,seed=431)
  x <- as.matrix(fit$population)
  expect_identical(x[,"other"],x[,"mu_intercept"])
  w <- c(mu_intercept=1,other=1)
  expect_equal(bt_linear_law(m,w)$sd,1)
  expect_equal(bt_linear_coordinates(m,w)$weights,c(mu_intercept=2))
  difference <- bt_project(fit,matrix(c(1,-1),nrow=1,dimnames=list(NULL,names(w))))
  expect_true(all(difference$atom))
  expect_true(all(difference$values==0))
  result <- bt_bridge(fit,function(t) dnorm(.2,t["mu_intercept"]+t["other"],.2,log=TRUE),seed=43)
  expect_lt(abs(result$logml - dnorm(.2,0,sqrt(1.04),log=TRUE)),.015)
  expect_error(bt_regression(d,code,list(y=.2),law,aliases=c(other="missing")),"ungated")
})
