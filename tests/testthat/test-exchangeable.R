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

test_that("several units have the LKJ density restricted to their identity blocks", {
  unit <- function(label,columns) list(label=label,columns=columns,cells=paste0(label,seq_along(columns)),weights=diag(length(columns)))
  check <- function(p, units, order, eta) {
    Z <- matrix(stats::rnorm(6*p),6L,dimnames=list(NULL,paste0("z",seq_len(p))))
    plan <- bt_covariance(Z,matrix(1,6,6),"us",prior_lkj(eta),units=units)
    expect_identical(plan$vine_order,order)
    owner <- seq_len(p)
    for (own in units) owner[own$columns] <- own$columns[1L]
    free <- which(outer(owner,owner,"!=") & lower.tri(diag(p)),arr.ind=TRUE)
    ids <- grep("^cpc",names(plan$laws),value=TRUE)
    expect_length(ids,nrow(free))
    at <- function(u) {
      draws <- matrix(c(rep(.5,length(plan$laws)-length(ids)),u),1L,dimnames=list(NULL,names(plan$laws)))
      value <- bt_covariance_at(plan,draws)
      # the expressions of the JAGS model and the factor give the same matrix
      env <- as.list(draws[1L,])
      R <- diag(p)
      R[rbind(plan$pairs,plan$pairs[,2:1])] <- value$cor
      expect_equal(vapply(bt_covariance_code(plan),function(x) eval(str2lang(x),env),0,USE.NAMES=FALSE),as.numeric(value$weights))
      L <- matrix(vapply(plan$factor,function(x) if (is.null(x)) 0 else eval(x,env),0),p)
      expect_equal(tcrossprod(L),R[order,order])
      R
    }
    # the density of the partial correlations divided by the Jacobian of the free correlations
    ratio <- replicate(5L, {
      u <- stats::runif(length(ids),.1,.9)
      step <- 1e-5
      J <- vapply(seq_along(u),function(k) {
        h <- replace(numeric(length(u)),k,step)
        (at(u+h)[free]-at(u-h)[free])/(2*step)
      },numeric(length(u)))
      laws <- sum(mapply(function(x,law) stats::dbeta(x,law$parameters$alpha,law$parameters$beta,log=TRUE),u,plan$laws[ids]))
      laws-log(abs(det(J)))-(eta-1)*log(det(at(u)))
    })
    expect_lt(diff(range(ratio)),1e-5)
  }
  set.seed(1)
  check(5L,list(unit("f",2:3),unit("g",4:5)),c(2L,3L,1L,4L,5L),1.7)
  check(7L,list(unit("f",c(1L,3L)),unit("g",c(2L,5L,7L))),c(2L,5L,7L,1L,3L,4L,6L),.8)
  check(6L,list(unit("f",1:2),unit("g",3:4),unit("h",5:6)),1:6,1)
})

test_that("unit partitions respect identity and unsupported structures", {
  v <- list(label="f",columns=1:2,cells=c("a","b"),weights=diag(2))
  w <- list(label="g",columns=3:4,cells=c("x","y"),weights=diag(2))
  Z <- diag(4)
  colnames(Z) <- letters[1:4]
  plan <- bt_covariance(Z,diag(4),"diag",units=list(v,w))
  expect_identical(plan$sd_index,c(1L,1L,2L,2L))
  expect_identical(names(plan$laws),"share1")
  expect_error(bt_covariance(Z,diag(4),"diag",units=list(v,v)),class="bt_error")
  expect_error(bt_covariance(Z,diag(4),"us",units=list(v),weights=rep(1,4)),class="bt_error")
  one <- bt_covariance(Z[,1:2],diag(4),"us",units=list(v))
  expect_length(one$laws,0L)
  expect_equal(nrow(one$pairs),2L)
  expect_error(bt_covariance(Z[,1:2],diag(4),"us",prior_lkj(),units=list(v)),class="bt_error")
})
