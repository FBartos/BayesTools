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

test_that("a previously marked model loads its engine in a clean worker", {
  m <- bt_model("model { y ~ dnorm(x,1) }",list(y=.2),
    list(x=prior("normal",list(0,1))),nulls=list(x=prior("point",list(0))))
  f <- bt_fit(m,samplers=list(gates=TRUE),chains=1L,sample=50L,burnin=100L,adapt=500L,seed=421)
  worker <- parallel::makePSOCKcluster(1L)
  on.exit(parallel::stopCluster(worker))
  parallel::clusterCall(worker,function(paths) { .libPaths(paths); NULL },.libPaths())
  g <- parallel::clusterCall(worker, function(m) {
    BayesTools::bt_fit(m,chains=1L,sample=50L,burnin=100L,adapt=500L,seed=421)
  }, f$model)[[1L]]
  expect_identical(f$execution$samplers,g$execution$samplers)
  expect_identical(as.matrix(f$population),as.matrix(g$population))
})

test_that("a directional group respects the dormant refresh policy", {
  d <- data.frame(x=factor(rep(letters[1:3],2)))
  design <- bt_design(~x,d,contrast="treatment")
  model <- bt_regression(design,"for(i in 1:N){ y[i] ~ dnorm(eta[i],25) }",list(y=rep(0,6)),
    priors=list(intercept=prior("point",list(0)),x=prior("normal",list(0,.3))),
    nulls=list(x=prior("point",list(0))))
  for (enabled in c(TRUE,FALSE)) {
    f <- bt_fit(model,chains=1,sample=120,burnin=30,adapt=200,seed=192,
                samplers=list(gates=enabled,blocks=TRUE))
    records <- f$execution$reports[[1L]]$workers[[1L]]
    expect_length(records,1L)
    expect_identical(records[[1L]][[2L]],"FactorSlice")
    expect_identical(records[[1L]][[1L]][9L]>0,enabled)
  }
})

test_that("a failed monitor cannot leak session state into subsequent runs", {
  m <- bt_model("model { y ~ dnorm(x,1) }", list(y=.2), list(x=prior("normal",list(0,1))),
                nulls=list(x=prior("point",list(0))))
  fit <- bt_fit(m, samplers=list(gates=TRUE), chains=1L, sample=20L, burnin=0L, adapt=50L, seed=1L)
  marked <- fit$model
  expect_error(
    bt_run(marked$program, marked$data, monitor="nonexistent_node",
           chains=1L, sample=10L, burnin=0L, adapt=10L, seed=1L,
           modules="BayesTools", sampler_plan=marked$sampler_plan_spec),
    "nonexistent_node", class = "bt_engine_monitor_error"
  )
  fit2 <- bt_fit(marked, chains=1L, sample=20L, burnin=0L, adapt=50L, seed=1L)
  expect_identical(as.matrix(fit2$population), as.matrix(fit$population))
  expect_length(fit2$execution$reports[[1L]]$workers[[1L]], 1L)
})
