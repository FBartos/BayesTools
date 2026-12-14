test_that("model probabilities retain structural zeros and repeated evidence", {
  x <- structure(list(logml=c(-1e5,-1e5+2)),class="bt_bridge_result")
  y <- structure(list(logml=c(-1e5-2,-1e5+1)),class="bt_bridge_result")
  expect_equal(logml(x),-1e5+1)
  expect_equal(bf(x,y,log=TRUE)$bf,c(2,1))
  expect_equal(bayes_factor(x,y)$bf_median_based,exp(1.5))
  expect_equal(unname(post_prob(x,y)[,1]),plogis(c(2,1)))
  expect_equal(post_prob(1e6,-1e6,prior_prob=c(0,1),model_names=c("A","B")),c(A=0,B=1))
  expect_error(post_prob(x,y,prior_prob=c(0,0)),class="bt_bridge_error")
})

test_that("a numeric vector contains models, repetitions require a bridge record", {
  expect_equal(post_prob(c(-2,-3),model_names=c("A","B")),c(A=plogis(1),B=plogis(-1)))
  z <- exp(c(-2,-1,-3,-4))
  expect_equal(unname(post_prob(c(-2,-1),c(-3,-4))),z/sum(z))
  expect_equal(unname(post_prob(-2,-3)),c(plogis(1),plogis(-1)))
})

test_that("BayesTools dispatch owns the output while retaining comparison classes", {
  x <- bf(-1,-2)
  y <- bf(c(-1,-1.2),c(-2,-2.1))
  expect_s3_class(x,"bt_bf")
  expect_s3_class(x,"bf_default")
  expect_s3_class(y,"bt_bf_repetitions")
  expect_s3_class(y,"bf_bridge_list")
  expect_equal(as.data.frame(x)$value,exp(1))
  expect_equal(as.data.frame(y)$value[1:2],exp(c(1,.9)))
})
