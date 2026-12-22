test_that("a nonleading isotropic unit shares one SD and leads the partial-correlation vine", {
  Z <- cbind(one=1, x=c(-2,-1,0,1,2), f1=c(1,0,-1,1,0), f2=c(0,1,0,-1,0))
  unit <- list(label="f",columns=3:4,cells=c("f[a]","f[b]","f[c]"),
               weights=cbind(c(-1,1,0)/sqrt(2),c(-1,-1,2)/sqrt(6)))
  plan <- bt_covariance(Z,matrix(1,5,5),"us",prior_lkj(1.5),
                        weights=c(1,2,3),units=list(unit))
  expect_identical(plan$sd_labels,c("one","x","f"))
  expect_identical(plan$sd_index,c(1L,2L,3L,3L))
  expect_identical(plan$vine_order,c(3L,4L,1L,2L))
  expect_identical(names(plan$laws),c("share1","share2","cpc3x1","cpc3x2","cpc4x1","cpc4x2","cpc4x3"))
  expect_equal(plan$variance_multiplier,3)
  expect_equal(plan$laws$share1$parameters,list(alpha=1,beta=5))
  expect_equal(plan$laws$share2$parameters,list(alpha=2,beta=3))
  expect_equal(unname(vapply(plan$laws[-(1:2)],function(x) x$parameters$alpha,0)),c(2.5,2,2.5,2,1.5))
  expect_false(any(plan$pairs[,1]==4 & plan$pairs[,2]==3))
  # Independent lower-triangular construction and permutation of the
  # observation covariance. All five free partials are nonzero.
  z <- c(.25,-.2,.3,.55,-.4)
  L <- diag(4)
  L[3,1:3] <- c(z[1],z[2]*sqrt(1-z[1]^2),sqrt(prod(1-z[1:2]^2)))
  L[4,] <- c(z[3],z[4]*sqrt(1-z[3]^2),z[5]*sqrt(prod(1-z[3:4]^2)),sqrt(prod(1-z[3:5]^2)))
  corr <- tcrossprod(L)[c(3,4,1,2),c(3,4,1,2)]
  sd <- sqrt(3*c(.2,.32,.48,.48))
  draws <- matrix(c(.2,.4,(z+1)/2),nrow=1L,dimnames=list(NULL,names(plan$laws)))
  result <- bt_covariance_at(plan,draws)
  expect_equal(as.numeric(result$sd),sd,tolerance=1e-10)
  expected <- Z %*% (corr * tcrossprod(sd)) %*% t(Z)
  actual <- Reduce("+",Map(function(x,k) x*k,as.numeric(result$weights),plan$kernels))
  expect_equal(actual,expected,tolerance=1e-10)
  expect_equal(as.numeric(result$cor),corr[plan$pairs],tolerance=1e-10)
  expect_length(bt_covariance_code(plan),9L)
})

test_that("unit partitions respect identity and unsupported structures", {
  v <- list(label="f",columns=1:2,cells=c("a","b"),weights=diag(2))
  w <- list(label="g",columns=3:4,cells=c("x","y"),weights=diag(2))
  Z <- diag(4)
  colnames(Z) <- letters[1:4]
  plan <- bt_covariance(Z,diag(4),"diag",units=list(v,w))
  expect_identical(plan$sd_index,c(1L,1L,2L,2L))
  expect_identical(names(plan$laws),"share1")
  expect_error(bt_covariance(Z,diag(4),"us",units=list(v,w)),
               class="BayesTools_random_effects_exchangeable_units_unavailable")
  expect_error(bt_covariance(Z,diag(4),"diag",units=list(v,v)),class="bt_error")
  expect_error(bt_covariance(Z,diag(4),"us",units=list(v),weights=rep(1,4)),class="bt_error")
  one <- bt_covariance(Z[,1:2],diag(4),"us",units=list(v))
  expect_length(one$laws,0L)
  expect_equal(nrow(one$pairs),2L)
  expect_error(bt_covariance(Z[,1:2],diag(4),"us",prior_lkj(),units=list(v)),class="bt_error")
})
