test_that("a scalar mixture tracks inclusion and point membership independently", {
  normal <- prior("normal",list(0,.35))
  alternative <- bt_mixture(list(normal,prior("point",list(.2))))
  m <- bt_model("model{ y ~ dnorm(x,16) }",list(y=.15),list(x=alternative),
                nulls=list(x=prior("point",list(0))))
  expect_equal(m$inclusion[["x"]],2/3)
  f <- bt_fit(m,sample=2500,adapt=500,burnin=100,chains=2,seed=93)
  on <- f$events[,"x"]
  point <- on & f$choices$x$on==2L
  atom <- bt_sample_masks(f$population)$atom[,"x"]
  expect_identical(atom,!on | point)
  expect_true(all(as.matrix(f$population)[point,"x"]==.2))
  expected <- dnorm(.15,c(0,0,.2),sqrt(.25^2+c(0,.35,0)^2))
  observed <- c(mean(!on),mean(on & !point),mean(point))
  expect_lt(max(abs(observed-expected/sum(expected))),.05)
  expect_equal(bt_linear_law(m,c(x=1),FALSE)$probability, rep(1/3,3))
  expect_equal(bt_linear_probability(m,c(x=1),.2,FALSE)$atom,1/3)
  expect_equal(bt_law_probability(alternative,.2)$atom,.5)
  expect_equal(bt_cdf(alternative,.2),.5+.5*pnorm(.2,0,.35))
  expect_equal(bt_quantile(alternative,.6),.2)
  br_mix <- bt_bridge(f, seed = 93L)
  expect_true(isTRUE(br_mix$product_space))
  expect_lt(abs(br_mix$logml - log(mean(expected))), max(0.04, 4 * br_mix$bridge$mcse_logml))
  expect_equal(bt_model_modules(m,"BayesTools")$modules,"BayesTools")
  expect_null(m$modules)
  expect_error(bt_model_modules(m,"/local/pkg"),class="bt_error")
  expect_error(bt_initial(m,c(x=.1),branch="null"),class="bt_error")
})
