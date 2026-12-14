test_that("a generic gated factor and exact readout preserve a Gaussian mixture", {
  d <- data.frame(x=factor(rep(letters[1:3],2)))
  y <- c(.25,-.2,.35,-.1,.05,.22)
  design <- bt_design(~x,d,contrast="treatment")
  model <- bt_regression(design,"for(i in 1:N){ y[i] ~ dnorm(eta[i],25) }",list(y=y),
    priors=list(intercept=prior("point",list(0)),x=prior("normal",list(0,.3))),
    nulls=list(x=prior("point",list(0))))
  fit <- bt_fit(model,chains=2,sample=3000,burnin=300,adapt=500,seed=192,
    samplers=list(gates=TRUE,blocks=TRUE,probabilities="x"))
  expect_true(all(c("BayesTools::FactorSlice","BayesTools::FiniteReadout") %in%
    names(fit$execution$samplers)))
  V <- .04*diag(6)
  logp <- function(M) -.5*(as.numeric(determinant(M,logarithm=TRUE)$modulus)+sum(y*solve(M,y)))
  X <- design$matrix[,-1,drop=FALSE]
  probability <- plogis(logp(V+.09*tcrossprod(X))-logp(V))
  expect_lt(abs(mean(fit$events[,"x"])-probability),.05)
  extended <- bt_refit(fit,50,adapt=100)
  expect_length(extended$execution$reports,2)
  expect_identical(extended$execution$samplers,fit$execution$samplers)
})
