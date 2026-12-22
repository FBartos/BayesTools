# The joint sampler and the separate samplers have the same posterior.
expect_same_posterior <- function(model, joint) {
  run <- function(gaussian, sample) {
    fit <- bt_fit(model, chains = 2, sample = sample, burnin = 1000, adapt = 1000, seed = 2, silent = TRUE,
                  samplers = c(list(gates = TRUE, blocks = TRUE), gaussian))
    x <- as.matrix(fit$population)
    scales <- grep("sigma|scale|local", colnames(x))
    x[, scales] <- log(x[, scales])
    x[, -scales] <- tanh(x[, -scales])
    x <- cbind(x, fit$events[, names(model$gates)], x[, 2L] * x[, 3L])
    batch <- rowsum(unname(x), rep(seq_len(40), each = nrow(x) / 40)) / (nrow(x) / 40)
    list(mean = colMeans(x), error = apply(batch, 2, stats::var) / 40)
  }
  new <- run(list(gaussian = joint), 10000)
  old <- run(NULL, 40000)
  # A product of two terms that exclude each other is constant.
  expect_lt(max(abs(new$mean - old$mean) / sqrt(new$error + old$error + 1e-20)), 4.5)
}

# Almost every prior of one coefficient, in one Gaussian model
sampler_case <- function() {
  set.seed(3)
  d <- data.frame(x1 = stats::rnorm(40), x4 = stats::rnorm(40), f = factor(rep_len(c("a", "b", "c"), 40)))
  d$x2 <- .8 * d$x1 + .6 * stats::rnorm(40)
  d$x3 <- stats::rnorm(40)
  y <- .4 * d$x1 + .3 * (d$f == "b") + 1.3 * stats::rnorm(40) + .5
  design <- bt_design(~ x1 + x2 + x3 + x4 + f, d, contrast = c(f = "orthonormal"))
  unit <- function(law) { attr(law, "multiply_by") <- "sigma"; law }
  zero <- function(weight) prior("point", list(0), prior_weights = weight)
  shrink <- unit(prior_regularized("lasso", prior("cauchy", list(0, .5), list(0, Inf)), terms = c("x1", "x2")))
  factor <- unit(prior_factor("mcauchy", list(0, .5), contrast = "orthonormal"))
  priors <- list(prior("t", list(0, 2, 3)), shrink, shrink, unit(prior("normal", list(0, .5), list(-.3, 2))), prior("laplace", list(.3, .3)), factor, factor)
  nulls <- stats::setNames(list(zero(1), zero(2), zero(1), zero(1)), design$ids[c(2, 5, 6, 7)])
  likelihood <- bt_gaussian(design, y)
  model <- bt_regression(design, character(), list(), c(stats::setNames(priors, design$ids), list(sigma = prior("invgamma", list(3, 3)))),
                         nulls, gaussian = list(likelihood = likelihood, sd = "sigma"))
  list(model = model, likelihood = likelihood)
}

# Random intercepts and one coefficient. The effects of a group enter its
# two rows only, so that a product grid evaluates the posterior.
binomial_case <- function() {
  set.seed(33)
  group <- rep(1:10, each = 2)
  data <- data.frame(x = rep(c(-.5, .5), 10))
  offset <- rep(c(.2, -.1, 0, .3), 5)
  trials <- rep(c(1, 3, 12, 40), 5)
  y <- stats::rbinom(20, trials, stats::plogis(-1 + .8 * data$x + offset + stats::rnorm(10, 0, .7)[group]))
  design <- bt_design(~ x, data, scale = FALSE)
  half <- prior("normal", list(0, 1), list(0, Inf))
  laws <- c(stats::setNames(list(prior("normal", list(0, 1.5)), prior("normal", list(0, 1))), design$ids), list(tau = half))
  effects <- sprintf("z%d", 1:10)
  auxiliary <- stats::setNames(rep(list(prior("normal", list(0, 1))), 10), effects)
  binding <- list(likelihood = bt_binomial(design, y, trials, offset, list(g = list(Z = matrix(1, 20, 1), group = group))),
    loadings = list(g = matrix("tau")), effects = effects,
    replay = c(sprintf("u[%d] <- tau * %s", 1:10, effects),
               sprintf("for (i in 1:N) { y[i] ~ dbin(ilogit(%s * X[i,1] + %s * X[i,2] + u[g[i]] + o[i]), trials[i]) }",
                       design$ids[1], design$ids[2])),
    replay_data = list(y = y, trials = trials, o = offset, g = group))
  list(data = data, offset = offset, trials = trials, y = y, group = group, design = design, laws = laws,
       auxiliary = auxiliary, binding = binding)
}

random_loading <- function(q) {
  L <- matrix(stats::rnorm(q^2), q)
  L[upper.tri(L)] <- 0
  L
}

lower_values <- function(loadings) unlist(lapply(loadings, function(L) L[lower.tri(L, diag = TRUE)]))
