# The joint sampler and the separate samplers have the same posterior.
expect_same_posterior <- function(model, joint, reference = NULL) {
  run <- function(gaussian, sample) {
    fit <- bt_fit(model, chains = 2, sample = sample, burnin = 1000, adapt = 1000, seed = 2, silent = TRUE,
                  samplers = c(list(gates = TRUE, blocks = TRUE), gaussian))
    x <- as.matrix(fit$population)
    # A gate that is open in every draw is no scale.
    positive <- apply(x, 2, function(v) min(v) > 0 && any(v != 1))
    scales <- intersect(grep("sigma|scale|local", colnames(x)), which(positive))
    x[, scales] <- log(x[, scales])
    x[, -scales] <- tanh(x[, -scales])
    x <- cbind(x, fit$events[, names(model$gates)], x[, 2L] * x[, 3L])
    batch <- rowsum(unname(x), rep(seq_len(40), each = nrow(x) / 40)) / (nrow(x) / 40)
    list(mean = colMeans(x), error = apply(batch, 2, stats::var) / 40)
  }
  new <- run(list(gaussian = joint), 10000)
  old <- run(if (!is.null(reference)) list(gaussian = reference), 40000)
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
latent_case <- function(family) {
  set.seed(33)
  group <- rep(1:10, each = 2)
  data <- data.frame(x = rep(c(-.5, .5), 10))
  offset <- rep(c(.2, -.1, 0, .3), 5)
  trials <- if (family %in% c("logit", "probit")) rep(c(1, 3, 12, 40), 5)
  eta <- c(logit = -1, probit = -.6, poisson = .7, negbinomial = 1, student = 2)[[family]] +
    (family != "student") * .8 * data$x + offset + stats::rnorm(10, 0, .7)[group]
  y <- switch(family, logit = stats::rbinom(20, trials, stats::plogis(eta)), probit = stats::rbinom(20, trials, stats::pnorm(eta)),
              poisson = stats::rpois(20, exp(eta)), negbinomial = stats::rnbinom(20, size = 2, mu = exp(eta)),
              student = eta + 1.2 * stats::rt(20, 3))
  # The t model has two more scales, and no slope in return.
  design <- if (family == "student") bt_design(~ 1, data) else bt_design(~ x, data, scale = FALSE)
  half <- prior("normal", list(0, 1), list(0, Inf))
  laws <- c(stats::setNames(list(prior("normal", list(0, 1.5)), prior("normal", list(0, 1)))[seq_along(design$ids)], design$ids), list(tau = half))
  if (family == "negbinomial") laws$shape <- prior("invgamma", list(1.5, 2))
  if (family == "student") laws <- c(laws, list(sigma = prior("lognormal", list(0, .5)), shape = prior("gamma", list(3, .5), list(1, Inf))))
  effects <- sprintf("z%d", 1:10)
  auxiliary <- stats::setNames(rep(list(prior("normal", list(0, 1))), 10), effects)
  law <- switch(family, logit = "dbin(ilogit(eta[i]), trials[i])", probit = "dbin(phi(eta[i]), trials[i])",
                poisson = "dpois(exp(eta[i]))", negbinomial = "dnegbin(shape / (shape + exp(eta[i])), shape)",
                student = "dt(eta[i], 1 / sigma^2, shape)")
  # The loadings of a t model are in units of its scale.
  binding <- list(likelihood = bt_latent_gaussian(design, y, family, trials, offset, list(g = list(Z = matrix(1, 20, 1), group = group))),
    loadings = list(g = matrix(if (family == "student") "(tau / sigma)" else "tau")), effects = effects,
    replay = c(sprintf("u[%d] <- tau * %s", 1:10, effects),
               sprintf("for (i in 1:N) { eta[i] <- %s + u[g[i]] + o[i] }", paste0(design$ids, "*X[i,", seq_along(design$ids), "]", collapse = "+")),
               sprintf("for (i in 1:N) { y[i] ~ %s }", law)),
    replay_data = c(list(y = y, o = offset, g = group), if (!is.null(trials)) list(trials = trials)))
  if ("shape" %in% names(laws)) binding$shape <- "shape"
  if ("sigma" %in% names(laws)) binding$sd <- "sigma"
  list(family = family, data = data, offset = offset, trials = trials, y = y, group = group, design = design, laws = laws,
       auxiliary = auxiliary, binding = binding)
}

latent_model <- function(case, ...) {
  bt_regression(case$design, character(), list(), case$laws, auxiliary = case$auxiliary, gaussian = utils::modifyList(case$binding, list(...)))
}

# Posterior means of the coefficients, of the log scales, and of functions of
# the group effects, by quadrature
latent_reference <- function(case, size) {
  family <- case$family
  q <- length(case$design$ids)
  scales <- names(case$laws)[-seq_len(q)]
  axes <- list(b0 = if (family == "student") c(-1, 4.5) else c(-3.5, 3), b1 = c(-2.5, 3.5), tau = c(-6, 1.5), sigma = c(-2.5, 2), shape = c(-1.5, 6))
  if (family == "student") axes$shape <- c(1e-6, 4.2)
  axes <- lapply(axes[c("b0", if (q > 1L) "b1", scales)], function(x) seq(x[1L], x[2L], length.out = size))
  grid <- expand.grid(axes)
  value <- 0
  for (j in seq_along(case$laws)) {
    at <- grid[[j]]
    value <- value + if (j <= q) bt_log_density(case$laws[[j]], at) else bt_log_density(case$laws[[j]], exp(at)) + at
  }
  # Hermite nodes from the eigenvalues of the Jacobi matrix
  J <- matrix(0, 30, 30)
  J[cbind(1:29, 2:30)] <- J[cbind(2:30, 1:29)] <- sqrt(1:29)
  nodes <- eigen(J, symmetric = TRUE)
  mass <- nodes$vectors[1, ]^2
  nodes <- nodes$values
  keep <- is.finite(value) & value > max(value) - 40
  grid <- grid[keep, ]
  value <- value[keep]
  slope <- if (q > 1L) grid$b1 else 0
  if ("shape" %in% scales) shape <- exp(grid$shape)
  if ("sigma" %in% scales) sigma <- exp(grid$sigma)
  first <- second <- matrix(0, nrow(grid), 10)
  for (g in 1:10) {
    density <- 0
    for (i in which(case$group == g)) {
      eta <- grid$b0 + case$data$x[i] * slope + case$offset[i] + outer(exp(grid$tau), nodes)
      y <- case$y[i]
      density <- density + switch(family, logit = stats::dbinom(y, case$trials[i], stats::plogis(eta), log = TRUE),
        probit = stats::dbinom(y, case$trials[i], stats::pnorm(eta), log = TRUE), poisson = stats::dpois(y, exp(eta), log = TRUE),
        negbinomial = matrix(stats::dnbinom(y, size = shape, mu = exp(eta), log = TRUE), nrow(eta)),
        student = matrix(stats::dt((y - eta) / sigma, shape, log = TRUE) - log(sigma), nrow(eta)))
    }
    top <- do.call(pmax, as.data.frame(density))
    density <- exp(density - top)
    total <- drop(density %*% mass)
    first[, g] <- density %*% (mass * nodes) / total
    second[, g] <- density %*% (mass * nodes^2) / total
    value <- value + log(total) + top
  }
  weight <- exp(value - max(value))
  colSums(weight / sum(weight) * cbind(as.matrix(grid), first, exp(grid$tau) * first[, 1], second[, 4]))
}

latent_values <- function(case, draws) {
  z <- draws[, names(case$auxiliary)]
  scales <- setdiff(names(case$laws), case$design$ids)
  cbind(draws[, case$design$ids], log(draws[, scales, drop = FALSE]), z, draws[, "tau"] * z[, 1], z[, 4]^2)
}

random_loading <- function(q) {
  L <- matrix(stats::rnorm(q^2), q)
  L[upper.tri(L)] <- 0
  L
}

lower_values <- function(loadings) unlist(lapply(loadings, function(L) L[lower.tri(L, diag = TRUE)]))
