test_that("a transformed scalar prior has one physical coordinate", {
  Z <- diag(3)
  colnames(Z) <- letters[1:3]
  base <- prior("normal", list(.4, .6))
  for (link in c("fisher_z", "logit")) {
    plan <- bt_covariance(Z, matrix(1,3,3), "ar", base, cor_scale = link)
    law <- plan$laws$correlation
    rho <- c(-.8, 0, .6)
    mult <- if (link == "logit") 2 else 1
    expect_equal(bt_cdf(law, rho), pnorm(mult * atanh(rho), .4, .6))
    expect_equal(bt_quantile(law, bt_cdf(law, rho)), rho, tolerance = 1e-5)
    expect_equal(bt_log_density(law, rho),
                 dnorm(mult * atanh(rho), .4, .6, log = TRUE) + log(mult / (1 - rho^2)))
    draws <- cbind(correlation = rho)
    expect_equal(bt_covariance_at(plan, draws)$weights[, 4L], rho^2)
  }
})

test_that("LKJ partial correlations reconstruct a normalized covariance", {
  Z <- diag(3)
  colnames(Z) <- letters[1:3]
  plan <- bt_covariance(Z, matrix(1,3,3), "us", prior_lkj(2))
  draws <- cbind(share1 = .1, share2 = .5, cpc2x1 = .4, cpc3x1 = .8, cpc3x2 = .3)
  result <- bt_covariance_at(plan, draws)
  L <- rbind(c(1,0,0), c(-.2,sqrt(.96),0), c(.6,-.4*.8,sqrt(.84)*.8))
  s <- sqrt(3 * c(.1,.45,.45))
  expect_equal(sum(result$sd^2), 3)
  actual <- Reduce("+", Map("*", plan$kernels, result$weights[1,]))
  expect_equal(actual, tcrossprod(L * s), tolerance = 1e-5)
  expect_error(bt_covariance(Z, diag(3), "id", weights = rep(1,3)), "shares")
})

test_that("Fisher coordinates retain the lower CAR density", {
  Z <- diag(2)
  colnames(Z) <- letters[1:2]
  p <- bt_covariance(Z, matrix(1,2,2), "car", prior("normal", list(0,1), list(0,Inf)),
                     index = c(1,3), cor_scale = "fisher_z")
  expect_equal(exp(bt_log_density(p$laws$correlation, 0)), 2 * dnorm(0))
})

test_that("the Fisher prior has the correct limiting CS density", {
  Z <- diag(3)
  colnames(Z) <- letters[1:3]
  base <- prior("normal", list(0, 1), list(atanh(-.5), Inf))
  law <- bt_covariance(Z, matrix(1,3,3), "cs", base, cor_scale = "fisher_z")$laws$correlation
  expect_equal(bt_log_density(law, -.5), bt_log_density(base, atanh(-.5)) - log(.75))
  expect_identical(bt_quantile(law, 0), -.5)
  invalid <- prior("normal", list(0, 1), list(atanh(-.5) - 1e-10, Inf))
  expect_error(bt_covariance(Z, matrix(1,3,3), "cs", invalid, cor_scale = "fisher_z"),
               class = "BayesTools_invalid_law")
})
