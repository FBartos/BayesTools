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

test_that("GaussianJoint needs indicators that switch its coefficients alone", {
  X <- unname(cbind(rep(c(1, -1), 4L), rep(c(1, 1, -1, -1), 2L)))
  y <- c(.4, .1, -.2, .3, .5, -.1, .2, 0)
  normal <- prior("normal", list(0, .5))
  zero <- prior("point", list(0))
  build <- function(slab = normal, null = zero, scale = "tau", tau = prior("normal", list(0, .4), list(0, Inf))) {
    bt_model("model { for (i in 1:8) { prec[i] <- 1 / (.25 + pow(tau, 2)); y[i] ~ dnorm(X[i, 1] * a + X[i, 2] * b, prec[i]) } }",
             list(y = y, X = X), list(a = slab, b = normal, tau = tau),
             groups = c("a", "b", scale), nulls = list(a = null, b = zero, tau = zero))
  }
  declare <- function(m, ids = c("a", "b"), ...) {
    sites <- lapply(m$sites, function(site) {
      site$role <- if (is.null(site$law)) "indicator" else if (site$id == "tau") "scale" else "coefficient"
      site$scale <- .5
      site
    })
    own <- unlist(lapply(ids, function(id) Filter(function(site) site$id == id && !is.null(site$law), m$sites)[[1L]]$node))
    gaussian <- list(ids = ids, index = 1:2, nodes = own, y = y, X = m$data$X, fixed_offset = numeric(8L), mean = c(0, 0), sd = c(.5, .5),
                     group = 1:2, inclusion = c(.5, .5))
    # Names of the nodes do not matter
    bt_sampler_program(m, list(list(method = "GaussianJoint", nodes = c(own, m$gates[m$groups[ids]]))), sites, gaussian = utils::modifyList(gaussian, list(...)))
  }
  expect_no_error(declare(build()))
  expect_error(declare(build(), group = 2:1), "Inconsistent indicator", class = "bt_invalid_model")
  expect_error(declare(build(), group = c(1L, NA)), "number of its indicator", class = "bt_invalid_model")
  expect_error(declare(build(), group = c(0L, 2L)), "list these indicators first", class = "bt_invalid_model")
  expect_error(declare(build(slab = zero, null = normal)), "declared normal priors", class = "bt_invalid_model")
  expect_error(declare(build(slab = prior("normal", list(0, .5), list(0, Inf)))), "declared normal priors", class = "bt_invalid_model")
  expect_error(declare(build(), sd = c(.5, 1)), "declared normal priors", class = "bt_invalid_model")
  expect_error(declare(build(null = prior("point", list(.2)))), "Inconsistent indicator", class = "bt_invalid_model")
  for (tau in list(prior("normal", list(0, .4), list(0, Inf)), prior("point", list(.6)), prior("invgamma", list(4, 1.8)))) {
    expect_error(declare(build(scale = "a", tau = tau)), "must not control other parameters", class = "bt_invalid_model")
  }

  # Joint priors matter for the indicators of a scale as well
  design <- bt_design(~ 0 + a + b, data.frame(a = X[, 1L], b = X[, 2L]), scale = FALSE)
  regression <- function(gate_prior = NULL, slab = normal, excluded = design$ids) {
    parameters <- c(stats::setNames(list(slab, normal), design$ids),
                    list(s = prior("normal", list(0, .5), list(0, Inf)), t = prior("normal", list(0, .5), list(0, Inf))))
    bt_regression(design, "for (i in 1:N) { prec[i] <- 1 / (.25 + pow(s, 2) + pow(t, 2)); y[i] ~ dnorm(eta[i], prec[i]) }", list(y = y),
                  parameters, stats::setNames(rep(list(zero), length(excluded)), excluded), gate_prior = gate_prior)
  }
  joint <- function(excluded, ...) {
    bt_gate_prior(stats::setNames(rep(.5, length(excluded)), names(regression(excluded = excluded)$gates)), ...)
  }
  sampled <- function(m, ...) {
    gated <- design$ids %in% names(m$nulls)
    sites <- lapply(m$sites, function(site) {
      site$role <- if (is.null(site$law)) "indicator" else if (site$id %in% design$ids) "coefficient" else "scale"
      site$scale <- .5
      site
    })
    own <- unlist(lapply(design$ids, function(id) Filter(function(site) site$id == id && !is.null(site$law), m$sites)[[1L]]$node))
    gaussian <- list(ids = design$ids, index = 1:2, nodes = own, y = y, X = m$data$X, fixed_offset = numeric(8L), mean = c(0, 0), sd = c(.5, .5),
                     group = if (all(gated)) 1:2 else c(0L, 0L), inclusion = rep(.5, sum(gated)))
    bt_sampler_program(m, list(list(method = "GaussianJoint", nodes = unname(c(own, m$gates)))), sites, gaussian = gaussian)
  }
  for (excluded in list(design$ids, c("s", "t"))) {
    expect_no_error(sampled(regression(excluded = excluded)))
    expect_no_error(sampled(regression(joint(excluded), excluded = excluded)))
    expect_error(sampled(regression(joint(excluded, rate = prior("beta", list(.25, .25))), excluded = excluded)), "independent priors", class = "bt_invalid_model")
    expect_error(sampled(regression(joint(excluded, required = TRUE), excluded = excluded)), "independent priors", class = "bt_invalid_model")
  }
  expect_error(sampled(regression(slab = structure(normal, multiply_by = 3))), "declared normal priors", class = "bt_invalid_model")
})

test_that("GaussianJoint evaluates declared variances and a slope as the model does", {
  X <- cbind(rep(1, 8L))
  y <- c(.45, -.10, .62, .15, .90, .05, .38, .71)
  v <- c(.02, .05, .10, .04, .15, .03, .08, .12)
  z <- sqrt(v)
  m <- bt_model("model {
    for (i in 1:8) {
      mean[i] <- X[i, 1] * b + slope * z[i]
      prec[i] <- 1 / (v[i] + pow(tau, 2))
      y[i] ~ dnorm(mean[i], prec[i])
    }
  }", list(y = y, X = X, v = v, z = z), list(
    b = prior("normal", list(.1, .5)), slope = prior("cauchy", list(0, 1), list(0, Inf)),
    tau = prior("normal", list(0, .5), list(0, Inf))))
  site <- function(node, role) list(node = node, id = node, role = role, scale = .5)
  sites <- list(b = site("b", "intercept"), slope = site("slope", "bias_slope"), tau = site("tau", "scale"))
  gaussian <- list(ids = "b", index = 1L, nodes = "b", y = y, X = X, fixed_offset = numeric(8L), mean = .1, sd = .5,
                   group = 0L, inclusion = numeric(), variance = v, slope = z)
  program <- function(...) bt_sampler_program(m, list(list(method = "GaussianJoint", nodes = names(sites))), sites,
                                              gaussian = utils::modifyList(gaussian, list(...)))
  fit <- bt_fit(program(), chains = 2L, sample = 6000L, burnin = 200L, adapt = 100L, seed = 31L)
  draws <- as.matrix(fit$population)[, names(sites)]

  # Quadrature of tau and the slope, with the coefficient integrated exactly
  u <- (seq_len(400L) - .5) / 400
  slope <- u / (1 - u)
  tau <- 2.5 * u
  cells <- lapply(tau, function(t) {
    C <- diag(v + t^2) + .5^2
    r <- y - .1
    S <- solve(C, cbind(r, z))
    fitted <- outer(rep(1, length(slope)), r) - outer(slope, z)
    log_mass <- -.5 * c(determinant(C)$modulus) - .5 * (sum(r * S[, 1L]) - 2 * slope * sum(z * S[, 1L]) + slope^2 * sum(z * S[, 2L])) +
      stats::dnorm(t, 0, .5, log = TRUE) + stats::dcauchy(slope, log = TRUE) - 2 * log1p(-u)
    cbind(log_mass, .1 + .5^2 * drop(fitted %*% solve(C, rep(1, 8L))), slope, t)
  })
  cells <- do.call(rbind, cells)
  weight <- exp(cells[, 1L] - max(cells[, 1L]))
  weight <- weight / sum(weight)
  chain <- bt_sample_info(fit$population)$chain
  for (j in 1:3) expect_lt(abs(mean(draws[, j]) - sum(weight * cells[, j + 1L])), 4 * bt_mean_mcse(draws[, j], chain) + 1e-3)
  for (cut in c(.2, .6)) {
    expect_lt(abs(mean(draws[, "slope"] < cut) - sum(weight * (cells[, 3L] < cut))), 4 * bt_mean_mcse(as.numeric(draws[, "slope"] < cut), chain) + 5e-3)
  }

  run <- function(...) bt_fit(program(...), chains = 1L, sample = 10L, burnin = 0L, adapt = 10L, seed = 1L)
  expect_error(run(variance = 2 * v), "declared Gaussian likelihood differs")
  expect_error(run(slope = -z), "declared Gaussian likelihood differs")
  expect_error(program(variance = -v), class = "bt_invalid_model")
  expect_error(program(slope = z[-1L]), class = "bt_invalid_model")
  expect_error(program(offset = "mean[]"), class = "bt_invalid_model")
  other <- sites
  for (role in c("parameter", "indicator", "coefficient", "bias_slope")) {
    other$slope$role <- role
    expect_error(bt_sampler_program(m, list(list(method = "GaussianJoint", nodes = names(sites))), other,
                                    gaussian = gaussian[names(gaussian) != "slope"]), class = "bt_invalid_model")
  }
  gated <- sites
  gated$slope$gate <- "switch"
  expect_error(bt_sampler_program(m, list(list(method = "GaussianJoint", nodes = names(sites))), gated, gaussian = gaussian),
               class = "bt_invalid_model")

  # A slope alone is compared with the model as well
  fixed <- bt_model("model { for (i in 1:8) { mean[i] <- X[i, 1] * b + slope * z[i]; prec[i] <- 1 / v[i]; y[i] ~ dnorm(mean[i], prec[i]) } }",
                    list(y = y, X = X, v = v, z = z), list(b = prior("normal", list(.1, .5)), slope = prior("normal", list(0, 1))))
  known <- gaussian[names(gaussian) != "variance"]
  known$slope <- -z
  known <- bt_sampler_program(fixed, list(list(method = "GaussianJoint", nodes = c("b", "slope"))), sites[c("b", "slope")], gaussian = known)
  for (start in c(0, .5)) {
    expect_error(bt_fit(known, chains = 1L, sample = 10L, burnin = 0L, adapt = 10L, seed = 1L, inits = list(slope = start)),
                 "declared Gaussian likelihood differs")
  }

  # A forgotten indicator of b is refused, and zeros do not hide a null of tau other than zero
  fit_gated <- function(group, null, start) {
    model <- bt_model("model { for (i in 1:8) { mean[i] <- X[i, 1] * b; prec[i] <- 1 / (v[i] + pow(tau, 2)); y[i] ~ dnorm(mean[i], prec[i]) } }",
      list(y = y, X = X, v = v), list(b = prior("normal", list(.1, .5)), tau = prior("normal", list(0, .5), list(0, Inf))),
      nulls = list(b = prior("point", list(0)), tau = prior("point", list(null))))
    own <- lapply(model$sites, function(site) {
      site$role <- if (is.null(site$law)) "indicator" else if (site$id == "tau") "scale" else "intercept"
      site$scale <- .5
      site
    })
    own <- bt_sampler_program(model, list(list(method = "GaussianJoint", nodes = c("bton1", "btgate1", "btgate2", "bton2"))), own,
      gaussian = utils::modifyList(gaussian, list(nodes = "bton1", slope = NULL, group = group, inclusion = rep(.5, group))))
    bt_fit(own, chains = 1L, sample = 10L, burnin = 0L, adapt = 10L, seed = 1L, inits = list(bton1 = 0, btgate1 = start, btgate2 = start, bton2 = 0))
  }
  expect_error(fit_gated(0L, 0, 0), class = "bt_invalid_model")
  for (start in 0:1) {
    expect_no_error(suppressWarnings(fit_gated(1L, 0, start)))
    expect_error(fit_gated(1L, .25, start), "declared Gaussian likelihood differs")
  }
})

# Labels 2 to 5 add a share, a positive slope, minus a negative one, and a simplex
.jump_mixture <- function() {
  z <- c(.9, .3, .6, .1, .8, .4, .2, .7)
  X <- cbind(z, rev(z)^2)
  v <- c(.03, .05, .04, .08, .05, .03, .06, .04)
  y <- c(.62, .20, .49, -.05, .41, .33, .02, .55)
  model <- bt_model("model {
    label ~ dcat(mass)
    share ~ dunif(0, 2)
    up ~ dt(0, 1, 1) T(0, )
    down ~ dnorm(0, 4) T(, 0)
    part[1:3] ~ ddirch(alpha)
    slope <- equals(label, 2) * share + equals(label, 3) * up - equals(label, 4) * down
    for (i in 1:8) {
      mean[i] <- b + slope * X[i, 1] + equals(label, 5) * inprod(X[i, 1:2], part[1:2])
      y[i] ~ dnorm(mean[i], 1 / (v[i] + pow(tau, 2)))
    }
  }", list(y = y, X = X, v = v, mass = c(.3, .2, .2, .1, .2), alpha = c(1, 1, 1)),
  list(b = prior("normal", list(.1, .5)), tau = prior("normal", list(0, .4), list(0, Inf))),
  nulls = list(b = prior("point", list(0)), tau = prior("point", list(0))))
  sites <- list()
  for (site in model$sites) {
    site$role <- if (is.null(site$law)) "indicator" else if (site$id == "tau") "scale" else "intercept"
    site$scale <- if (is.null(site$law)) 1 else bt_sampler_scale(site$law)
    sites[[site$node]] <- site
  }
  own <- function(node, role, active, dimension = 1L) {
    list(node = node, id = node, role = role, gate = "label", active = active, scale = .5, dimension = dimension)
  }
  sites$label <- list(node = "label", id = "label", role = "branch", scale = 1, dimension = 1L)
  sites$share <- own("share", "weight", 2)
  sites$up <- own("up", "bias_slope", 3)
  sites$down <- own("down", "bias_slope", 4)
  sites[["part[1:3]"]] <- own("part[1:3]", "weight", 5, 3L)
  list(model = model, sites = sites, y = y, v = v, X = X, mass = c(.3, .2, .2, .1, .2))
}

# Probability of every cell, and the means of b and tau when they are in the
# model and of the added location. The intercept is integrated exactly.
.jump_reference <- function(d) {
  u <- (seq_len(300L) - .5) / 300
  wide <- (seq_len(100L) - .5) / 100
  added <- list(cbind(0, 0, 0), cbind(2 * u, 0, 0), cbind(u / (1 - u), 0, log(2 / pi) - log((1 - u)^2 + u^2)),
                cbind(2.5 * u, 0, stats::dnorm(2.5 * u, 0, .5, log = TRUE) + log(5)))
  w <- as.matrix(expand.grid(wide, wide))
  added[[5L]] <- cbind(w[, 1L] * (1 - w[, 2L]), w[, 2L], log(2 * (1 - w[, 2L])))
  rows <- list()
  for (label in 1:5) for (spread in 0:1) for (effect in 0:1) {
    A <- added[[label]]
    taus <- if (spread) 2 * wide else 0
    cells <- do.call(rbind, lapply(taus, function(t) {
      P <- 1 / (d$v + t^2)
      r <- outer(rep(1, nrow(A)), d$y) - A[, 1:2, drop = FALSE] %*% t(d$X)
      value <- .5 * sum(log(P)) - .5 * drop(r^2 %*% P) + A[, 3L] + if (spread) log(2 * stats::dnorm(t, 0, .4)) else 0
      center <- 0
      if (effect) {
        Q <- 4 + sum(P)
        center <- (.4 + drop(r %*% P)) / Q
        value <- value + .5 * log(4 / Q) + .5 * Q * center^2 - .5 * 4 * .1^2
      }
      cbind(value, center, t, A[, 1L])
    }))
    size <- (if (spread) 2 else 1) / nrow(cells)
    rows[[length(rows) + 1L]] <- cbind(log_mass = cells[, 1L] + log(size) + log(d$mass[label] / 4), label, spread, effect,
                                       b = cells[, 2L], tau = cells[, 3L], added = cells[, 4L])
  }
  rows <- do.call(rbind, rows)
  weight <- exp(rows[, 1L] - max(rows[, 1L]))
  list(rows = rows, weight = weight / sum(weight))
}

test_that("jumps between the models of a mixture preserve every model and its parameters", {
  d <- .jump_mixture()
  gates <- unname(d$model$gates)
  bt_program <- function(jumps) {
    groups <- lapply(c(gates, "label"), function(node) list(method = "ScreenedFinite", nodes = node))
    bt_sampler_program(d$model, c(groups, list(list(method = "GatedSlice", nodes = "part[1:3]"))),
                       d$sites, branches = 5L, jumps = jumps)
  }
  fit <- bt_fit(bt_model_add_monitors(bt_program(names(d$sites)), c("label", "share", "up", "down", "part[1]", "part[3]")),
                chains = 2L, sample = 15000L, burnin = 200L, adapt = 1000L, seed = 63L)
  draws <- do.call(rbind, lapply(fit$execution$chains, as.matrix))
  chain <- rep(1:2, each = 15000L)
  truth <- .jump_reference(d)
  label <- draws[, "label"]
  effect <- draws[, d$model$gates[["b"]]]
  spread <- draws[, d$model$gates[["tau"]]]
  added <- draws[, "share"] * (label == 2) + draws[, "up"] * (label == 3) + draws[, "down"] * (label == 4) +
    draws[, "part[1]"] * (label == 5)
  same <- function(draw, exact) {
    expect_lt(abs(mean(draw) - sum(truth$weight * exact)), 4 * bt_mean_mcse(as.numeric(draw), chain) + 2e-3)
  }
  R <- truth$rows
  for (j in 1:5) {
    same(label == j, R[, "label"] == j)
    same(label == j & effect == 1, R[, "label"] == j & R[, "effect"] == 1)
    same(label == j & spread == 1, R[, "label"] == j & R[, "spread"] == 1)
    if (j > 1) same(pmin(abs(added), 2) * (label == j), pmin(abs(R[, "added"]), 2) * (R[, "label"] == j))
  }
  same(draws[, "b"], R[, "b"])
  same(draws[, "tau"], R[, "tau"])
  # Parameters that are out of the model follow their priors
  expect_lt(abs(mean(draws[label != 2, "share"]) - 1), .02)
  expect_lt(abs(mean(draws[label != 3, "up"] < 1) - .5), .02)
  expect_lt(abs(mean(draws[label != 5, "part[3]"]) - 1 / 3), .01)

  # The label changes less often when all other parameters keep their values
  held <- bt_fit(bt_model_add_monitors(bt_program(NULL), "label"), chains = 1L, sample = 3000L, burnin = 200L, adapt = 1000L, seed = 63L)
  changes <- function(x) mean(diff(as.numeric(x)) != 0)
  expect_gt(changes(label[chain == 1L]), 1.5 * changes(as.matrix(held$execution$chains[[1L]])[, "label"]))

  # An extension prepares the same jumps again
  more <- bt_refit(fit, 100L, adapt = 1000L)
  expect_identical(more$execution$samplers, fit$execution$samplers)
  expect_error(bt_program(c(names(d$sites), "other")), class = "bt_invalid_model")
  expect_error(bt_program(setdiff(names(d$sites), "label")), class = "bt_invalid_model")
  d$sites[["part[1:3]"]]$dimension <- NULL
  groups <- list(list(method = "ScreenedFinite", nodes = "label"))
  unclaimed <- bt_sampler_program(d$model, groups, d$sites, branches = 5L, jumps = names(d$sites))
  expect_error(bt_fit(unclaimed, chains = 1L, sample = 10L, burnin = 0L, adapt = 10L, seed = 1L), "declared sampler for every vector")
})

test_that("models whose priors depend on other parameters are fitted without jumps", {
  model <- bt_model("model { label ~ dcat(mass); other ~ dnorm(center, 100)
    mu <- equals(label, 1) * 2 + equals(label, 2) * pow(other, 2); y ~ dnorm(mu, 4) }", list(y = 2, mass = c(1, 6)), list(center = prior("normal", list(0, 2))))
  site <- function(node, role, ...) list(node = node, id = node, role = role, scale = 1, ...)
  sites <- list(label = site("label", "branch"), other = site("other", "parameter", gate = "label", active = 2L),
                center = site("center", "parameter", gate = "label", active = 2L))
  program <- bt_sampler_program(model, list(list(method = "ScreenedFinite", nodes = "label")), sites, branches = 2L, jumps = names(sites))
  fit <- bt_fit(bt_model_add_monitors(program, "label"), chains = 2L, sample = 20000L, burnin = 200L, adapt = 500L, seed = 4L)
  two <- as.numeric(do.call(c, lapply(fit$execution$chains, function(x) as.matrix(x)[, "label"])) == 2)
  evidence <- c(stats::dnorm(2, 2, .5), 6 * stats::integrate(function(x) stats::dnorm(2, x^2, .5) * stats::dnorm(x, 0, sqrt(4.01)), -8, 8, subdivisions = 1000L)$value)
  expect_lt(abs(mean(two) - evidence[2L] / sum(evidence)), 4 * bt_mean_mcse(two, rep(1:2, each = 20000L)))
})

test_that("jumps reject levels, locations and bounds that depend on a switch", {
  site <- function(node, role) list(node = node, id = node, role = role, scale = 1)
  for (law in c("dnorm(at[label], 4)", "dunif(at[label], 3)", "dbin(.5, at[label])")) {
    model <- bt_model(sprintf("model { label ~ dcat(mass); x ~ %s; y ~ dnorm(b + x, 4) }", law),
                      list(y = 1, mass = c(1, 2), at = c(1, 2)), list(b = prior("normal", list(0, 1))))
    sites <- list(label = site("label", "branch"), x = site("x", if (startsWith(law, "dbin")) "indicator" else "parameter"), b = site("b", "intercept"))
    program <- bt_sampler_program(model, list(list(method = "ScreenedFinite", nodes = "label")), sites, branches = 2L, jumps = names(sites))
    expect_error(bt_fit(program, chains = 1L, sample = 10L, burnin = 0L, adapt = 10L, seed = 4L), "switches with fixed levels", label = law)
  }
})

test_that("jumps connect switches that single updates cannot change", {
  # The label determines the gate. Both halves of the prior have the same likelihood at zero.
  model <- bt_model("model { label ~ dcat(mass); gate ~ dbern(step(label - 2.5)); y ~ dnorm(mu + .2 * (gate - .5), 4) }",
                    list(y = 0, mass = c(1, 1, 3, 3)), list(mu = prior("normal", list(0, .3))), derived = c(g = "gate"))
  site <- function(node, role) list(node = node, id = node, role = role, scale = .3)
  sites <- list(label = site("label", "branch"), gate = site("gate", "indicator"), mu = site("mu", "intercept"))
  program <- bt_sampler_program(model, list(list(method = "FiniteReadout", nodes = "label"), list(method = "FiniteReadout", nodes = "gate"),
                                            list(method = "FactorSlice", nodes = "mu")), sites, branches = 4L, jumps = names(sites))
  fit <- bt_fit(program, chains = 2L, sample = 5000L, burnin = 300L, adapt = 300L, seed = 7L,
                inits = list(list(label = 1, gate = 0), list(label = 3, gate = 1)))
  gate <- as.matrix(fit$population)[, "g"]
  chain <- bt_sample_info(fit$population)$chain
  for (j in 1:2) expect_lt(abs(mean(gate[chain == j]) - .75), 4 * bt_mean_mcse(gate[chain == j], chain[chain == j]))
})

test_that("jumps reach a prior far from its bounds", {
  # The mean shifts by about 6 between the models, which have the same evidence by symmetry
  for (upper in c("", "100")) {
    model <- bt_model(sprintf("model { label ~ dcat(mass); b ~ dnorm(6, 2500)T(3, %s); for (i in 1:10) { y[i] ~ dnorm(mu + equals(label, 2) * b, 25) } }", upper),
                      list(y = rep(3, 10), mass = c(1, 1)), list(mu = prior("normal", list(0, 2))), derived = c(model = "label"))
    sites <- list(label = list(node = "label", role = "branch", scale = 1), mu = list(node = "mu", role = "intercept", scale = 2),
                  b = list(node = "b", role = "parameter", scale = .02, gate = "label", active = 2L))
    program <- bt_sampler_program(model, list(list(method = "FiniteReadout", nodes = "label"), list(method = "FactorSlice", nodes = c("mu", "b"))),
                                  sites, branches = 2L, jumps = names(sites))
    fit <- bt_fit(program, chains = 2L, sample = 3000L, burnin = 200L, adapt = 300L, seed = 3L, inits = rep(list(list(label = 1, mu = 3)), 2L))
    two <- as.matrix(fit$population)[, "model"] == 2
    expect_lt(abs(mean(two) - .5), 4 * bt_mean_mcse(as.numeric(two), bt_sample_info(fit$population)$chain))
  }
})

test_that("models with an improper prior of a positive parameter are fitted without jumps", {
  y <- c(.7, .1, .9, .4, .5, .3, .2, .6)
  x <- rep(c(1, -1), 4L)
  model <- bt_model("model { label ~ dcat(mass); for (i in 1:8) { y[i] ~ dnorm(m + equals(label, 2) * b * x[i], 1 / pow(s, 2)) } }",
                    list(y = y, x = x, mass = c(1, 1)), list(m = prior("normal", list(0, 1)), b = prior("normal", list(0, 1)), s = prior_jeffreys("scale")))
  sites <- lapply(model$sites, function(site) {
    site$role <- if (site$id == "s") "scale" else "coefficient"
    site$scale <- bt_sampler_scale(site$law)
    if (site$id == "b") site[c("gate", "active")] <- list("label", 2L)
    site
  })
  sites$label <- list(node = "label", id = "label", role = "branch", scale = 1)
  names(sites) <- vapply(sites, function(site) site$node, "")
  program <- bt_sampler_program(model, list(list(method = "ScreenedFinite", nodes = "label")), sites, branches = 2L, jumps = names(sites))
  expect_null(program$sampler_plan_spec$jumps)
  fit <- bt_fit(bt_model_add_monitors(program, "label"), chains = 2L, sample = 10000L, burnin = 200L, adapt = 500L, seed = 4L)
  two <- as.numeric(do.call(c, lapply(fit$execution$chains, function(own) as.matrix(own)[, "label"])) == 2)
  evidence <- function(b) {
    stats::integrate(Vectorize(function(s) {
      R <- chol(diag(s^2, 8L) + 1 + b * tcrossprod(x))
      exp(-sum(log(diag(R))) - sum(backsolve(R, y, transpose = TRUE)^2) / 2) / s
    }), 0, Inf)$value
  }
  expect_lt(abs(mean(two) - evidence(1) / (evidence(0) + evidence(1))), 4 * bt_mean_mcse(two, rep(1:2, each = 10000L)))
})

test_that("an improper prior of an auxiliary parameter prevents jumps as well", {
  design <- bt_design(~ x, data.frame(x = rep(c(-1, 1), 4L)), scale = FALSE)
  normal <- prior("normal", list(0, .5))
  plan <- function(law) {
    model <- bt_regression(design, "for (i in 1:N) { y[i] ~ dnorm(eta[i], pow(auxiliary1, -2)) }", list(y = c(.45, .32, .5, .75, .22, .17, .69, .1)),
                           stats::setNames(list(normal, normal), design$ids), stats::setNames(list(prior("point", list(0))), design$ids[2L]),
                           auxiliary = list(s = law))
    sites <- lapply(c(model$sites, list(auxiliary1 = list(node = "auxiliary1", id = "s", law = law))), function(site) {
      site$role <- if (is.null(site$law)) "indicator" else if (site$id == "s") "scale" else "coefficient"
      site$scale <- if (is.null(site$law)) 1 else bt_sampler_scale(site$law)
      site
    })
    names(sites) <- vapply(sites, function(site) site$node, "")
    bt_sampler_program(model, list(list(method = "ScreenedFinite", nodes = unname(model$gates))), sites, jumps = names(sites))$sampler_plan_spec$jumps
  }
  expect_null(plan(prior_jeffreys("scale")))
  expect_type(plan(prior("normal", list(0, .5), list(0, Inf))), "list")
})
