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

test_that("EllipticalSlice preserves exact coupled Gaussian targets and rejects invalid supports", {
  G <- 6L
  R_mat <- outer(seq_len(G), seq_len(G), function(i, j) 0.7^abs(i - j))
  L <- t(chol(R_mat))
  y <- c(0.8, -0.3, 0.5, 0.2, -0.6, 0.4)
  prec_y <- 4.0
  # Analytic conjugate posterior for z ~ N(0, I_G), y | z ~ N(L z, prec_y^-1 I_G)
  Q_post <- diag(G) + prec_y * crossprod(L)
  S_post <- solve(Q_post)
  m_post <- as.numeric(S_post %*% (prec_y * crossprod(L, y)))
  sd_post <- sqrt(diag(S_post))

  nodes <- paste0("z", seq_len(G))
  code <- paste(c(
    "model {",
    sprintf("  z[%d] <- %s", seq_len(G), nodes),
    "  for (i in 1:6) { mu[i] <- inprod(L[i, 1:6], z[1:6]); y[i] ~ dnorm(mu[i], 4) }",
    "}"
  ), collapse = "\n")
  m <- bt_model(
    code,
    list(y = y, L = L),
    priors = setNames(rep(list(prior("normal", list(0, 1))), G), nodes)
  )
  sites <- setNames(lapply(nodes, function(nm) {
    list(node = nm, id = nm, role = "innovation", scale = 1, dimension = 1L, distribution = "normal")
  }), nodes)
  m_ess <- bt_sampler_program(m, list(list(method = "EllipticalSlice", nodes = nodes, coarse = FALSE)), sites)
  fit <- bt_fit(m_ess, chains = 2L, sample = 3000L, burnin = 300L, adapt = 100L, seed = 701L)
  expect_identical(names(fit$execution$samplers), "BayesTools::EllipticalSlice")
  draws <- as.matrix(fit$population)[, nodes, drop = FALSE]
  info <- bt_sample_info(fit$population)
  for (j in seq_len(G)) {
    mcse <- bt_mean_mcse(draws[, j], info$chain)
    expect_lt(abs(mean(draws[, j]) - m_post[j]), 4.5 * mcse + 0.005)
  }
  expect_lt(max(abs(apply(draws, 2L, stats::sd) - sd_post)), 0.06)

  # Invalid supports: bounded normal, non-zero mean, non-unit SD, and non-normal must fail cleanly
  for (bad_prior in list(
    prior("normal", list(0, 1), list(0, Inf)),
    prior("normal", list(1, 1)),
    prior("normal", list(0, 2)),
    prior("exponential", list(1))
  )) {
    mb <- bt_model("model { y ~ dnorm(x, 1) }", list(y = 0.2), list(x = bad_prior))
    sb <- list(x = list(node = "x", id = "x", role = "innovation", scale = 1,
                        dimension = 1L, distribution = bad_prior$distribution))
    mp <- bt_sampler_program(mb, list(list(method = "EllipticalSlice", nodes = "x", coarse = FALSE)), sb)
    expect_error(bt_fit(mp, chains = 1L, sample = 10L, burnin = 0L, adapt = 10L, seed = 1L),
                 "EllipticalSlice requires unbounded i.i.d. dnorm")
  }
})

test_that("VarianceComponents samples the total and the shares of three variances exactly", {
  squares <- c(4, 0.6, 0.3)
  n <- c(20, 8, 3)
  code <- "model {
    v[1] <- pow(tau, 2) * a
    v[2] <- pow(tau, 2) * (1 - a) * b
    v[3] <- pow(tau, 2) * (1 - a) * (1 - b)
    for (j in 1:3) { squares[j] ~ dgamma(n[j] / 2, 1 / (2 * (v[j] + 0.05))) }
  }"
  m <- bt_model(code, list(squares = squares, n = n),
                priors = list(tau = prior("normal", list(0, 1), list(0, Inf)), a = prior("beta", list(1, 2)), b = prior("beta", list(1, 1))))
  nodes <- c("tau", "a", "b")
  sites <- setNames(lapply(nodes, function(node) list(node = node, id = node, role = "parameter", scale = 1)), nodes)
  paths <- rbind(c(1, 0), c(-1, 1), c(-1, -1))
  program <- function(paths) bt_sampler_program(m, list(list(method = "VarianceComponents", nodes = nodes, paths = paths)), sites)
  fit <- bt_fit(program(paths), chains = 2L, sample = 10000L, burnin = 500L, adapt = 500L, seed = 11L)
  expect_identical(names(fit$execution$samplers), "BayesTools::VarianceComponents")

  # Exact moments from a midpoint rule over all three parameters
  cells <- (seq_len(100) - 0.5) / 100
  grid <- expand.grid(tau = 3 * cells, a = cells, b = cells)
  v <- grid$tau^2 * cbind(grid$a, (1 - grid$a) * grid$b, (1 - grid$a) * (1 - grid$b)) + 0.05
  density <- dnorm(grid$tau, log = TRUE) + dbeta(grid$a, 1, 2, log = TRUE)
  for (j in 1:3) density <- density + dgamma(squares[j], n[j] / 2, 1 / (2 * v[, j]), log = TRUE)
  weight <- exp(density - max(density))
  weight <- weight / sum(weight)

  draws <- as.matrix(fit$population)[, nodes]
  chain <- bt_sample_info(fit$population)$chain
  for (node in nodes) for (power in 1:2) {
    expect_lt(abs(mean(draws[, node]^power) - sum(weight * grid[[node]]^power)), 4 * bt_mean_mcse(draws[, node]^power, chain) + 1e-3)
  }

  # A chain that starts on the boundary leaves it
  start <- bt_fit(program(paths), chains = 1L, sample = 200L, burnin = 100L, adapt = 100L, seed = 12L,
                  inits = list(list(tau = 0, a = 0, b = 1)))
  start <- as.matrix(start$population)[, nodes]
  expect_true(all(start > 0) && all(start[, c("a", "b")] < 1))

  for (invalid in list(paths[1:2, ], 2 * paths, rbind(c(1, 0), c(-1, 1), c(0, -1)), cbind(c(1, -1, -1), 0))) {
    expect_error(program(invalid), "Invalid shares of the variance components")
  }
  m <- bt_model(code, list(squares = squares, n = n),
                priors = list(tau = prior("normal", list(0, 1)), a = prior("beta", list(1, 2)), b = prior("beta", list(1, 1))))
  expect_error(bt_fit(program(paths), chains = 1L, sample = 100L, burnin = 100L, adapt = 100L, seed = 13L), "prior on positive values")
})

test_that("cluster block covariance working chart validates single-cluster block alignment", {
  d <- data.frame(x = c(1, 1, 1, 1))
  design <- bt_design(~ 1, d)
  m <- bt_regression(
    design,
    "for(i in 1:N){ y[i] ~ dnorm(eta[i], 1) }",
    list(y = c(0.1, 0.2, 0.3, 0.4)),
    priors = list(intercept = prior("normal", list(0, 1))),
    nulls = list(intercept = prior("point", list(0)))
  )
  id0 <- m$design$ids[1L]
  g <- unname(m$gates[[1L]])
  s_on <- Filter(function(s) identical(s$id, id0) && identical(s$active, 1L), m$sites)[[1L]]$node
  sites <- list()
  sites[[s_on]] <- list(id = id0, node = s_on, role = "intercept", gate = g, active = 1L,
                       scale = 1, transport = c(0, 1, 1))
  sites[[g]] <- list(id = id0, node = g, role = "indicator", scale = 1,
                     working = list(y = c(0.1, 0.2, 0.3, 0.4), X = matrix(1, 4, 1), weight = rep(1, 4),
                                    blocks = list(1:2, 3:4), covariance = c("M1[]", "M2[]"),
                                    loading = "lam", membership = c(1, 2, 1, 2), predictor = "eta"))
  expect_error(
    bt_sampler_program(m, list(list(method = "LocationBlock", nodes = c(s_on, g), coarse = FALSE)), sites),
    "single cluster"
  )
})
