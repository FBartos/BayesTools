# Two balanced one-way designs, including a variance component on the
# maximum likelihood boundary. Compare a gate, separate evidence estimates,
# boundary densities and the exact posterior under the declared priors.
library(BayesTools)

# Integrating the normal intercept adds n to the variance of the grand
# mean direction. Between-batch contrasts have variance b, residual
# contrasts variance s^2. The reference mesh is 0.01 on [0,4]^2.
reference <- function(y, batch) {
  sizes <- table(batch)
  stopifnot(length(unique(sizes)) == 1L)
  n <- length(y)
  q <- length(sizes)
  m <- n/q
  means <- tapply(y, batch, mean)
  within <- sum((y - means[batch])^2)
  between <- m * sum((means - mean(y))^2)
  sigma <- seq(.01, 4, by = .01)
  tau <- seq(0, 4, by = .01)
  b <- outer(sigma^2, m * tau^2, "+")
  ll <- -.5 * (n * log(2*pi) + (n-q) * log(sigma^2) + within/sigma^2 +
    (q-1) * log(b) + between/b + log(b+n) + n * mean(y)^2 / (b+n))
  ws <- rep(.01, length(sigma))
  ws[length(ws)] <- .005
  wt <- c(.005, ws)
  null <- ll[, 1L] + log(2 * dnorm(sigma) * ws)
  null_ml <- max(null) + log(sum(exp(null - max(null))))
  joint <- ll + log(outer(2 * dnorm(sigma) * ws, 2 * dnorm(tau) * wt))
  mass <- exp(joint - max(joint))
  logml <- max(joint) + log(sum(mass))
  mass <- mass / sum(mass)
  estimates <- c(alpha = sum(mass * n * mean(y)/(b+n)),
                 sigma = sum(rowSums(mass) * sigma), tau = sum(colSums(mass) * tau))
  density <- colSums(mass) / wt
  cdf <- c(0, cumsum(.005 * (head(density, -1) + tail(density, -1))))
  list(logml = logml, null = null_ml, estimates = estimates,
       curve = data.frame(tau, density, cdf))
}

# The group effects are sampled by JAGS. The evidence callback uses their
# normalized marginal likelihood, so the bridge has only population parameters.
batch_fit <- function(y, batch, type) {
  half <- prior("normal", list(0, 1), list(0, Inf))
  laws <- list(alpha = prior("normal", list(0, 1)), sigma = half,
               tau = if (type == "null") prior("point", list(0)) else half)
  nulls <- if (type == "spike") list(tau = prior("point", list(0))) else list()
  groups <- if (type == "centered") {
    "for (j in 1:J) { mu[j] ~ dnorm(alpha, pow(tau, -2)) }"
  } else {
    "for (j in 1:J) { z[j] ~ dnorm(0, 1)
                       mu[j] <- alpha + tau * z[j] }"
  }
  code <- paste("model {", groups,
    "for (i in 1:N) { y[i] ~ dnorm(mu[batch[i]], pow(sigma, -2)) }", "}", sep = "\n")
  data <- list(y = y, N = length(y), J = nlevels(batch), batch = as.integer(batch))
  fit <- bt_fit(bt_model(code, data, laws, nulls = nulls), chains = 4L,
                adapt = 1000L, burnin = 1000L, sample = 10000L, seed = 1L)
  x <- as.matrix(fit$population)
  stopifnot(identical(colnames(x), names(laws)))
  if (type == "spike") {
    stopifnot(identical(unname(fit$events[, "tau"]), unname(x[, "tau"] > 0)))
    return(list(log_bf = qlogis(mean(fit$events[, "tau"])), draws = x))
  }
  parts <- split(y, batch)
  n <- lengths(parts)
  means <- vapply(parts, mean, 0)
  within <- sum(vapply(parts, function(v) sum((v - mean(v))^2), 0))
  log_likelihood <- function(theta) {
    variance <- theta[["sigma"]]^2
    b <- variance + n * theta[["tau"]]^2
    -.5 * (length(y) * log(2*pi) + (length(y) - length(n)) * log(variance) +
      within / variance + sum(log(b) + n * (means - theta[["alpha"]])^2 / b))
  }
  ZZ <- tcrossprod(model.matrix(~ 0 + batch))
  for (i in 1:5) {
    V <- diag(x[i, "sigma"]^2, length(y)) + x[i, "tau"]^2 * ZZ
    r <- y - x[i, "alpha"]
    direct <- -.5 * (length(y) * log(2*pi) + as.numeric(determinant(V)$modulus) + sum(r * solve(V, r)))
    stopifnot(abs(log_likelihood(x[i, ]) - direct) < 1e-5)
  }
  estimate <- bt_bridge(fit, log_likelihood, seed = 1L)
  list(logml = estimate$logml, draws = x, chain = bt_sample_info(fit$population)$chain)
}

diagnose <- function(fit, curve) {
  tau <- fit$draws[, "tau"]
  chains <- split(tau, fit$chain)
  as_chains <- function(x) coda::mcmc.list(lapply(x, coda::mcmc))
  near <- lapply(chains, function(x) as.numeric(x < .05))
  rates <- vapply(near, mean, 0)
  c(mean = mean(tau), ESS = unname(coda::effectiveSize(as_chains(chains))),
    Rhat = unname(coda::gelman.diag(as_chains(chains), autoburnin = FALSE)$psrf[1, 1]),
    tail_ESS = unname(coda::effectiveSize(as_chains(near))),
    tail_min = min(rates), tail_max = max(rates), exact = curve$cdf[curve$tau == .05])
}

# The saved brms reference uses the original matched priors from
# tests/scenarios/results/dyestuff/bayes-factor-dyestuff*.txt.
batch_case <- function(name, brms_reference) {
  data(list = name, package = "lme4", envir = environment())
  df <- get(name)
  df$y <- as.numeric(scale(df$Yield))
  exact <- reference(df$y, df$Batch)
  ml <- lme4::lmer(y ~ 1 + (1 | Batch), data = df, REML = FALSE)
  types <- c("noncentered", "centered", "null", "spike")
  fits <- lapply(setNames(types, types), function(type) batch_fit(df$y, df$Batch, type))
  estimates <- rbind(exact = exact$estimates,
    lme4 = c(lme4::fixef(ml)[[1]], sigma(ml), sqrt(lme4::VarCorr(ml)$Batch[1, 1])),
    noncentered = colMeans(fits$noncentered$draws), centered = colMeans(fits$centered$draws))
  # Normalize p(tau | sigma, y) on [0, Inf) separately at each selected
  # draw. The population intercept and group means are integrated out.
  log_sd <- function(fit) {
    q <- nlevels(df$Batch)
    n <- nrow(df)
    between <- n / q * sum((tapply(df$y, df$Batch, mean) - mean(df$y))^2)
    kernel <- function(i, tau) {
      b <- fit$draws[i, "sigma"]^2 + n / q * tau^2
      -.5 * ((q - 1) * log(b) + between / b + log(b + n) + n * mean(df$y)^2 / (b + n) + tau^2)
    }
    value <- bt_ordinate(fit$draws[, "tau"], 0, log_kernel = kernel, lower = 0, chain = fit$chain,
                         control = list(normalization_points = 2048L))
    stopifnot(is.finite(value$relative_mcse), value$normalization_relative_error < 1e-4)
    c(log_bf = log(2 * dnorm(0)) - value$log_values, relative_mcse = value$relative_mcse,
      max_relative_change = value$normalization_relative_error)
  }
  bf <- c(exact = exact$logml - exact$null,
          bridge = fits$noncentered$logml - fits$null$logml,
          centered_bridge = fits$centered$logml - fits$null$logml,
          brms_historical = brms_reference, inclusion = fits$spike$log_bf,
          SD_noncentered = log_sd(fits$noncentered), SD_centered = log_sd(fits$centered))
  diagnostics <- rbind(noncentered = diagnose(fits$noncentered, exact$curve),
                       centered = diagnose(fits$centered, exact$curve))
  curve <- exact$curve
  curve$noncentered <- ecdf(fits$noncentered$draws[, "tau"])(curve$tau)
  curve$centered <- ecdf(fits$centered$draws[, "tau"])(curve$tau)
  print(name)
  print(estimates)
  print(bf)
  print(diagnostics)
  stopifnot(max(abs(estimates["noncentered", ] - exact$estimates)) < .04,
            abs(fits$null$logml - exact$null) < .05, abs(fits$noncentered$logml - exact$logml) < .05,
            abs(bf["exact"] - bf["inclusion"]) < .25, max(abs(curve$noncentered - curve$cdf)) < .04)
  list(curve = curve, estimates = estimates, log_bf = bf, diagnostics = diagnostics, draws = fits$spike$draws)
}
dyestuff <- list(Dyestuff = batch_case("Dyestuff", 2.384), Dyestuff2 = batch_case("Dyestuff2", -1.131))
