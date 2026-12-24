test_that("a gated correlation start uses its own physical value", {
  law <- bt_covariance(cbind(a=1,b=c(-1,1)),diag(2),"us",prior("normal",list(0,1)),
                       cor_scale="fisher_z")$laws$correlation
  m <- bt_model("model{y ~ dnorm(mu+rho,1)}",list(y=.2),
                list(mu=prior("normal",list(0,1)),rho=law),nulls=list(rho=prior("point",list(0))))
  for (x in list(c(rho=.5),c(mu=.2,rho=.5),c(mu=2,rho=.5))) {
    expect_equal(bt_initial(m,x,branch="alternative")$bton2Primitive,atanh(.5))
  }
})

test_that("prior support and quantiles account for separate branches", {
  uniform <- function(a,b,weight=1) prior("uniform",list(a,b),prior_weights=weight)
  law <- bt_mixture(list(uniform(0,1,3),uniform(2,3,7)))
  model <- function(law) bt_model("model{y ~ dnorm(x,1)}",list(y=.2),list(x=law))
  expect_equal(bt_quantile(law,.3),1,tolerance=1e-10)
  expect_equal(bt_log_density(law,c(-.1,1.5,4)),rep(-Inf,3))
  expect_error(bt_continuous_support(model(law),c(x=1)),class="bt_error")
  point <- prior("point",list(-10))
  mixed <- bt_mixture(list(point,uniform(0,1)))
  expect_equal(bt_continuous_support(model(mixed),c(x=1)),c(0,1))
  expect_error(bt_continuous_support(model(bt_mixture(list(point,point))),c(x=1)),class="bt_error")
  tiny <- bt_mixture(list(prior("normal",list(0,1e-11)),prior("normal",list(1e-11,1e-11))))
  p <- c(.1,.5,.9)
  expect_equal(bt_cdf(tiny,bt_quantile(tiny,p)),p,tolerance=1e-8)
  m <- bt_regression(bt_design(~x,data.frame(x=c(-1,0,1)),scale=FALSE),
    "for(i in 1:N){ y[i] ~ dnorm(eta[i]+z,1) }",list(y=c(0,.5,1)),
    list(intercept=prior("point",list(0)),x=bt_mixture(list(prior("normal",list(0,1)),prior("point",list(.5))))),
    aliases=c(z="mu_x"))
  f <- bt_fit(m,chains=1L,sample=250L,burnin=100L,adapt=500L,seed=1L)
  atoms <- bt_sample_masks(f$population)$atom
  expect_identical(atoms[,"z"],atoms[,"mu_x"])
  expect_true(any(atoms[,"z"]))
})

test_that("selectors, units and empirical probability boundaries survive projection", {
  resolve <- function(label) list(weights=setNames(1,label),offset=0)
  expect_equal(bt_affine("2*g[a=1]-g[a=2]",resolve)$weights,c("g[a=1]"=2,"g[a=2]"=-1))
  expect_named(bt_affine("x{1} - x{2}",resolve)$weights,c("x{1}","x{2}"))
  expect_named(bt_affine("factor(k)[6] - log( x )",resolve,calls=c("factor","log"))$weights,c("factor(k)[6]","log(x)"))
  expect_error(bt_affine("factor(k)[6]",resolve),class="BayesTools_hypothesis_statement")
  expect_named(bt_affine("g:h[A,B] + g:h[B,A]",resolve)$weights,c("g:h[A,B]","g:h[B,A]"))
  expect_error(bt_affine("1e308 * 10 * x",resolve),class="BayesTools_hypothesis_statement")
  expect_error(bt_design(~x,data.frame(x=rep(.1,3)),weights=rep(1,3)))
  for (n in c(10,1000,4000)) {
    a <- bt_draws(cbind(x=rep(.1,n)))
    b <- bt_draws(cbind(x=rep(10,n)))
    expect_identical(bt_summary(a)$sd,0)
    for (p in c(.5,.8,.95)) {
      mix <- bt_ensemble(list(a,b),log(c(p,1-p)))
      expect_equal(bt_summary(mix,probs=p)[[4L]],.1)
      expect_equal(bt_summary(mix,probs=p+1e-6)[[4L]],10)
    }
  }
})

test_that("a balanced prefix preserves both sides of a weighted jump", {
  for (n in c(1:9, 511L, 4000L, 10001L)) {
    w <- rep(1/n,n)
    expect_equal(.weight_prefix(w),seq_len(n)/n,tolerance=1e-14)
  }
  for (p in c(.2,.5,.95)) {
    a <- bt_draws(cbind(x=rep(-1,5001L)))
    b <- bt_draws(cbind(x=rep(1,1111L)))
    mix <- bt_ensemble(list(a,b),log(c(p,1-p)))
    expect_identical(as.numeric(bt_summary(mix,probs=p+c(-1e-10,0,1e-10))[1,4:6]),c(-1,-1,1))
  }
})

test_that("bt_summary quantile column names are invariant to options(scipen)", {
  a <- bt_draws(cbind(x = seq_len(20) / 10))
  for (sc in c(-6L, 0L, 9L)) {
    old <- options(scipen = sc)
    tab <- bt_summary(a, c(.025, .5, .975))
    options(old)
    expect_identical(names(tab), c("parameter", "mean", "sd", "q0.025", "q0.5", "q0.975"))
  }
})
