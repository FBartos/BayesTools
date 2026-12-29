test_that("a non-JAGS target reuses the normalized bridge on the same coordinates", {
  fit <- bt_fit(bt_model("model { y ~ dbin(p, n) }", list(y=4,n=7),
                         list(p=prior("beta",list(2,3)))),
                sample=1800L, burnin=100L, adapt=100L, chains=2L, seed=82L)
  truth <- lchoose(7,4) + lbeta(6,6) - lbeta(2,3)
  fn <- function(x,y) dbeta(x[1L],2,3,log=TRUE) + dbinom(y,7,x[1L],log=TRUE)
  for (method in c("normal","warp3")) {
    direct <- bt_bridge(fit, method=method, repetitions=2L, seed=9L)
    backend <- bt_bridge_draws(fit$population, fn, y=4, lower=c(p=0), upper=c(p=1),
                                method=method, repetitions=2L, seed=9L)
    expect_equal(backend$bridge$logml, direct$bridge$logml, tolerance=1e-8)
    expect_lt(abs(backend$logml-truth), .02)
  }
  expect_error(bt_bridge_draws(fit$population, fn, lower=c(q=0)), class="bt_bridge_error")
  expect_error(bt_bridge_draws(bt_samples(fit$population,n=500,seed=1), fn), class="bt_bridge_error")
  expect_error(bt_bridge_draws(bt_draws(cbind(x=1:10),log_weights=1:10), fn), class="bt_bridge_error")
  expect_error(bt_bridge_draws(bt_draws(cbind(x=1:10),constants=c(y=1)), fn), class="bt_bridge_error")
})

test_that("summaries retain model probabilities and structural atoms", {
  status <- c("sampled","exact","failed","excluded")
  w <- bt_model_weights(c(-1000,-1000,NA,NA), c(3,1,0,0), status)
  expect_equal(w, c(.75,.25,0,0))
  expect_error(bt_model_weights(c(-1000,-1000,NA,NA), c(3,1,1,0),status),class="bt_missing_evidence")
  expect_error(bt_model_weights(c(a=1,b=2),c(b=1,a=1),status[1:2]),class="bt_samples_error")
  a <- bt_draws(cbind(mu=c(0,2),df=c(4,8)))
  b <- bt_draws(matrix(numeric(),1,0), constants=c(mu=1,df=Inf))
  pop <- bt_samples(bt_ensemble(list(a,b),log(w[1:2])))
  tab <- bt_summary(pop, c(.1,.5,.9))
  expect_equal(tab$mean, c(1,Inf))
  expect_equal(tab$sd, c(sqrt(.75),NA))
  expect_equal(tab$q0.5,c(1,8))
  expect_equal(tab$q0.9,c(2,Inf))
  expect_error(bt_summary(pop,c(-.1,.5)), class="bt_samples_error")
})

test_that("weighted design moments agree with an expanded frequency design", {
  d <- data.frame(x=c(1,3,4,6), f=factor(c("a","b","a","b")))
  n <- c(2L,1L,4L,3L)
  model <- bt_design(~x*f,d,weights=n)
  expanded <- bt_design(~x*f,d[rep(1:4,n),])
  expect_equal(model$center,expanded$center)
  expect_equal(model$scale,expanded$scale)
  expect_equal(bt_design_at(model,d),bt_design_at(expanded,d))
  expect_error(bt_design(~x,d,weights=c(1,2,-1,4)),class="error")
  expect_error(bt_design(~x,d,weights=c(1,0,0,0)),class="error")
  expect_identical(prior_R2()$kernel,"exact")
  expect_equal(prior_R2(inclusion=list(a=.5,b=prior("beta",list(2,1))))$inclusion$a,.5)
  expect_equal(bt_gate(prior("normal",list(0,1)),0)$probability,0)
  expect_error(bt_gate(prior("normal",list(0,1)),1.1))
  expect_error(prior_R2(total=prior("point",list(1))))
  expect_error(prior_R2(concentration=c(2,3)))
})

test_that("a physical initial value uses the declared primitive", {
  m <- bt_model("model { y ~ dnorm(0,1/(s*t)^2) }",list(y=1),
    list(scale=prior("invgamma",list(2,1)),other=prior("invchi",list(1,3))), nodes=c("s","t"))
  init <- bt_initial(m,c(scale=.5, other=.25))
  expect_equal(init,list(bt_recip_s=2,bt_precision_t=16))
  expect_error(bt_initial(m,c(unknown=1)),class="bt_error")
  expect_error(bt_initial(m,c(other=-1)),class="bt_error")
  f <- bt_fit(m,inits=init,chains=1,sample=50,burnin=100,adapt=500,seed=91)
  expect_true(all(as.matrix(f$population)>0))
})

test_that("a rounded reported probability retains the original logit for evidence", {
  m <- bt_model("model{ y ~ dbin(p,5) }", list(y=5), list(p=prior("beta",list(.2,.2))))
  f <- bt_fit(m,chains=2,sample=5000,adapt=500,burnin=300,seed=41)
  z <- .bridge_binding(f,NULL)$block[, "p"]
  expect_true(all(is.finite(z)))
  expect_equal(stats::plogis(z), unname(as.matrix(f$population)[,"p"]),tolerance=1e-10)
  expect_equal(mean(as.matrix(f$population)),5.2/5.4,tolerance=.01)
  exact <- lbeta(5.2,.2)-lbeta(.2,.2)
  for (method in c("normal","warp3")) {
    result <- bt_bridge(f,seed=12,method=method)
    expect_lt(abs(result$logml-exact),5*result$bridge$mcse_logml)
  }
  expect_error(bt_initial(m,c(p=1)),class="bt_error")
  initial <- bt_initial(m,c(p=.3))
  expect_equal(initial,list(btOdds1=qlogis(.3)))
})

test_that("a hypothesis can use selectors but cannot execute arbitrary calls", {
  resolve <- function(label) list(weights=setNames(1,label),offset=0)
  sides <- bt_tokens("g[a=1] > 0","=|>")
  expect_identical(sides$terms,c("g[a=1]","0"))
  x <- bt_affine("2*x - y/3 + 5",resolve)
  expect_equal(x$weights,c(x=2,y=-1/3))
  expect_equal(x$offset,5)
  for (bad in c("x*y","system(1)","*x","x; y","x/0")) {
    expect_error(bt_affine(bad,resolve),class="BayesTools_hypothesis_statement")
  }
  expect_error(prior_R2(dilution=-.01),class="BayesTools_invalid_law")
})

test_that("small requested quantile names survive data-frame construction", {
  x <- bt_draws(cbind(theta=1:4))
  expect_named(bt_summary(x,c(1e-5,.5,.99999)),c("parameter","mean","sd","q1e-05","q0.5","q0.99999"))
})

test_that("attaching the domain generics preserves ordinary linear-model diagnostics", {
  fit <- stats::lm(y ~ x, data.frame(y=c(1,2,1,3,4), x=1:5))
  expect_equal(dffits(fit),stats::dffits(fit))
})
