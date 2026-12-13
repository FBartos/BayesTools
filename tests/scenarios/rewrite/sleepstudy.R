# Random intercepts, correlated and independent slopes, and heterogeneous
# compound symmetry. Each person has one complete series of ten days.
library(BayesTools)
data("sleepstudy", package = "lme4")
d <- sleepstudy[order(sleepstudy$Subject, sleepstudy$Days), ]
d$y <- as.numeric(scale(d$Reaction))
d$x <- as.numeric(scale(d$Days))
d$day <- factor(d$Days)
J <- nlevels(d$Subject)
K <- nlevels(d$day)
stopifnot(all(table(d$Subject, d$day) == 1L))
Y <- matrix(d$y, nrow = K, ncol = J)
x <- d$x[seq_len(K)]
X <- cbind(1, x)
day_sd <- paste0("sdDay", seq_len(K))
a_id <- paste0("intercept", seq_len(J))
b_id <- paste0("slope", seq_len(J))

subject_model <- function(type) {
  unit <- prior("normal", list(0, 1))
  half <- prior("normal", list(0, 1), list(0, Inf))
  zero <- prior("point", list(0))
  laws <- list(alpha = unit, beta = unit, sigma = half)
  nulls <- list()
  extra <- character()
  data <- list(Y = Y, x = x, J = J, K = K)
  if (startsWith(type, "hcs")) {
    laws[day_sd] <- rep(list(half), K)
    point <- prior("point", list(.9))
    laws$rho <- if (type == "hcs_null") point else prior("uniform", list(-1/9, 1))
    if (type == "hcs_test") nulls$rho <- point
    # The all-ones eigenspace and its orthogonal complement span the
    # whole admissible compound symmetry family, including negative rho.
    code <- c(sprintf("scaleDay[%d] <- %s", seq_len(K), day_sd),
      "for (j in 1:J) {
        for (k in 1:K) { z[k,j] ~ dnorm(0, 1) }
        avg[j] <- mean(z[1:K,j])
        for (k in 1:K) {
          e[k,j] <- scaleDay[k] * (sqrt(1-rho) * (z[k,j] - avg[j]) + sqrt(1+(K-1)*rho) * avg[j])
          Y[k,j] ~ dnorm(alpha + beta*x[k] + e[k,j], pow(sigma, -2))
        }
      }")
  } else {
    laws$sdA <- half
    laws$sdB <- if (type == "intercept") zero else half
    # For two coefficients LKJ(1) induces a uniform correlation.
    laws$rho <- if (type %in% c("intercept", "independent")) zero else prior("uniform", list(-1, 1))
    if (type == "slope_spike") nulls$sdB <- zero
    group <- if (type == "intercept") {
      "eta[j] ~ dnorm(alpha, pow(sdA, -2))
       a[j] <- eta[j] - alpha
       b[j] <- 0"
    } else {
      "z1[j] ~ dnorm(0, 1)
       z2[j] ~ dnorm(0, 1)
       a[j] <- sdA * z1[j]
       b[j] <- sdB * (rho*z1[j] + sqrt(1-rho*rho)*z2[j])"
    }
    code <- c("for (j in 1:J) {", group,
      "for (k in 1:K) {
        Y[k,j] ~ dnorm(alpha + a[j] + (beta + b[j])*x[k], pow(sigma, -2))
      }", "}", sprintf("%s <- a[%d]", a_id, seq_len(J)), sprintf("%s <- b[%d]", b_id, seq_len(J)))
    extra <- setNames(c(a_id, b_id), c(a_id, b_id))
  }
  bt_model(paste(c("model {", code, "}"), collapse = "\n"), data, laws, nulls = nulls, derived = extra)
}

# Within each subject, integrate the normalized Gaussian random effects
# over their full support. The sampler sees exactly the population laws.
subject_score <- function(hcs) {
  force(hcs)
  function(theta) {
    rho <- theta[["rho"]]
    if (hcs) {
      scales <- theta[day_sd]
      V <- rho * tcrossprod(scales)
      diag(V) <- scales^2
    } else {
      sd <- theta[c("sdA", "sdB")]
      W <- tcrossprod(sd) * matrix(c(1, rho, rho, 1), 2)
      V <- X %*% W %*% t(X)
    }
    diag(V) <- diag(V) + theta[["sigma"]]^2
    U <- chol(V)
    r <- Y - (theta[["alpha"]] + theta[["beta"]] * x)
    -.5 * (J*K*log(2*pi) + 2*J*sum(log(diag(U))) + sum(backsolve(U, r, transpose = TRUE)^2))
  }
}
# Independently construct observation-space covariance from the latent
# loading map used by the JAGS code, then solve the stacked system directly.
check_score <- function(theta, hcs) {
  rho <- theta[["rho"]]
  if (hcs) {
    P <- matrix(1/K, K, K)
    L <- theta[day_sd] * (sqrt(1-rho)*(diag(K)-P) + sqrt(1+(K-1)*rho)*P)
  } else {
    L <- cbind(theta[["sdA"]] + x * rho * theta[["sdB"]], x * theta[["sdB"]] * sqrt(1-rho^2))
  }
  V <- tcrossprod(kronecker(diag(J), L)) + diag(theta[["sigma"]]^2, J*K)
  r <- d$y - theta[["alpha"]] - theta[["beta"]] * d$x
  -.5 * (J*K*log(2*pi) + as.numeric(determinant(V)$modulus) + sum(r * solve(V, r)))
}

run_model <- function(type) {
  hcs <- startsWith(type, "hcs")
  model <- subject_model(type)
  fit <- bt_fit(model, chains = 4L, adapt = 1000L, burnin = if (hcs) 2000L else 1000L,
    sample = if (hcs || type == "slope_spike") 5000L else 4000L, seed = if (hcs) 31L else 1L)
  x <- as.matrix(fit$population)
  if (length(model$gates)) {
    gate <- fit$events[, names(model$gates)]
    return(list(active = sum(gate), total = length(gate), draws = x))
  }
  ids <- names(model$priors)
  stopifnot(!length(intersect(ids, c(a_id, b_id))), !length(model$auxiliary))
  score <- subject_score(hcs)
  for (i in 1:3) {
    theta <- x[i, ids]
    stopifnot(abs(score(theta) - check_score(theta, hcs)) < 1e-5)
  }
  estimate <- bt_bridge(fit, score, seed = 1L)
  print(data.frame(type, logml = estimate$logml), row.names = FALSE)
  list(logml = estimate$logml, estimates = colMeans(x[, ids]), draws = x,
       chain = bt_sample_info(fit$population)$chain)
}
types <- c("intercept", "slope", "independent", "slope_spike", "hcs", "hcs_null", "hcs_test")
models <- lapply(setNames(types, types), run_model)

# brms entries are the saved matched-prior runs in tests/scenarios/results/sleepstudy.
bf <- function(a, b) models[[a]]$logml - models[[b]]$logml
evidence <- data.frame(test = c("random slope", "correlation", "HCS free vs 0.9"),
  bridge = c(bf("slope", "intercept"), bf("slope", "independent"), bf("hcs", "hcs_null")),
  brms_historical = c(17.388, 3.091, NA_real_))
print(evidence, row.names = FALSE)
gates <- do.call(rbind, lapply(models[c("slope_spike", "hcs_test")], function(fit) {
  on <- fit$active
  off <- fit$total - on
  # The observed counts convey the resolution of an all-included chain.
  data.frame(included = on, excluded = off, log_BF = if (on && off) log(on / off) else NA_real_)
}))
print(gates)
stopifnot(abs(gates["hcs_test", "log_BF"] - evidence$bridge[3]) < .3)
stopifnot(max(abs(evidence$bridge[1:2] - evidence$brms_historical[1:2])) < .25)

# Conditional density at the HCS point null. Use the rank-one update to
# diagonal noise to vary rho while holding every other parameter fixed.
hcs_density <- function(draws, chain) {
  means <- draws[, "alpha"] + outer(draws[, "beta"], x)
  ss <- J * means^2 - 2 * sweep(means, 2, rowSums(Y), "*") +
    matrix(rowSums(Y^2), nrow(draws), K, byrow = TRUE)
  kernel <- function(i, rho) {
    sd <- draws[i, day_sd, drop = FALSE]
    diagonal <- draws[i, "sigma"]^2 + (1 - rho)*sd^2
    v <- sd / diagonal
    denominator <- 1 + rho * rowSums(sd*v)
    projection <- v %*% Y - rowSums(v * means[i, , drop = FALSE])
    residual <- rowSums(ss[i, , drop = FALSE] / diagonal) - rho*rowSums(projection^2)/denominator
    -.5 * (J*K*log(2*pi) + J*(rowSums(log(diagonal)) + log(denominator)) + residual)
  }
  score <- subject_score(TRUE)
  for (i in 1:8) {
    theta <- draws[i, ]
    stopifnot(abs(score(theta) - kernel(i, theta[["rho"]])) < 1e-5)
  }
  result <- bt_ordinate(draws[, "rho"], .9, log_kernel = kernel, lower = -1/9, upper = 1,
    chain = chain, control = list(normalization_points = 1024L))
  c(log_bf = log(dunif(.9, -1/9, 1)) - result$log_values, relative_mcse = result$relative_mcse,
    discrepancy = result$normalization_relative_error)
}
density_result <- hcs_density(models$hcs$draws, models$hcs$chain)
print(density_result)
stopifnot(is.finite(density_result["relative_mcse"]), density_result["discrepancy"] < 1e-4)

# Compare variance estimates, fitted means and conditional subject effects.
ml <- list(
  intercept = lme4::lmer(y ~ x + (1 | Subject), d, REML = FALSE),
  slope = lme4::lmer(y ~ x + (1 + x | Subject), d, REML = FALSE),
  independent = lme4::lmer(y ~ x + (1 + x || Subject), d, REML = FALSE),
  days = lme4::lmer(y ~ Days + (1 + Days | Subject), d, REML = FALSE),
  hcs = lme4::lmer(y ~ x + cs(0 + day | Subject), d, REML = FALSE)
)
estimates <- function(model, parameterization) {
  random <- lme4::VarCorr(model)
  scales <- unlist(lapply(random, attr, "stddev"), use.names = FALSE)
  corr <- attr(random[[1]], "correlation")
  c(unname(lme4::fixef(model)), sigma(model), scales,
    if (parameterization != "independent" && ncol(corr) > 1) corr[2, 1])
}
slope <- models$slope$draws
m <- mean(d$Days)
s <- sd(d$Days)
variance <- slope[, "sdB"]^2
covariance <- slope[, "rho"] * slope[, "sdA"] * slope[, "sdB"]
rawA <- sqrt(slope[, "sdA"]^2 - 2*m/s * covariance + (m/s)^2 * variance)
rawB <- slope[, "sdB"] / s
raw <- cbind(alpha = slope[, "alpha"] - slope[, "beta"] * m/s, beta = slope[, "beta"]/s,
             sigma = slope[, "sigma"], sdA = rawA, sdB = rawB,
             rho = (covariance - m/s * variance) / (s * rawA * rawB))
stopifnot(max(abs(raw[, "alpha"] + raw[, "beta"] * 9 -
  (slope[, "alpha"] + slope[, "beta"] * (9 - m)/s))) < 1e-5)
# Recorded brms estimates for the same fixed and random effects.
historical <- list(
  intercept = c(-.005, .535, .554, .696),
  slope = c(-.006, .531, .459, .704, .322, .668),
  independent = c(-.009, .531, .459, .706, .326),
  days = c(-.836, .184, .459, .520, .112, -.029)
)
comparison <- lapply(names(ml), function(name) {
  fit <- if (name == "days") colMeans(raw) else models[[name]]$estimates
  if (name == "intercept") fit <- fit[1:4]
  if (name == "independent") fit <- fit[1:5]
  result <- data.frame(model = name, parameter = names(fit), BayesTools = unname(fit),
                       lme4 = estimates(ml[[name]], name))
  if (name != "hcs") {
    result$brms_historical <- historical[[name]]
    stopifnot(max(abs(fit - historical[[name]])) < .07)
  }
  result
})
print(do.call(rbind, comparison[1:4]), row.names = FALSE)
print(comparison[[5]], row.names = FALSE)

agreement <- lapply(c("intercept", "slope", "independent"), function(name) {
  model <- ml[[name]]
  draws <- models[[name]]$draws
  ranef <- lme4::ranef(model)$Subject[levels(d$Subject), , drop = FALSE]
  effects <- data.frame(subject = levels(d$Subject), alpha = colMeans(draws[, a_id]),
    beta = colMeans(draws[, b_id]), lme4_alpha = ranef[, 1],
    lme4_beta = if (ncol(ranef) > 1L) ranef[, 2] else 0)
  alpha <- mean(draws[, "alpha"])
  beta <- mean(draws[, "beta"])
  predictions <- data.frame(fixed = alpha + beta * d$x, lme4 = unname(fitted(model)))
  predictions$conditional <- predictions$fixed + effects$alpha[d$Subject] + d$x * effects$beta[d$Subject]
  stopifnot(cor(effects$alpha, effects$lme4_alpha) > .95,
            cor(predictions$conditional, predictions$lme4) > .99)
  if (name != "intercept") stopifnot(cor(effects$beta, effects$lme4_beta) > .95)
  list(model = name, effects = effects, predictions = predictions)
})

# Each new subject receives one pair of correlated coefficients per draw,
# shared across all ten days. The population prediction sets both to zero.
set.seed(1L)
z <- matrix(rnorm(2*nrow(slope)), ncol = 2L)
a <- slope[, "sdA"] * z[, 1]
b <- slope[, "sdB"] * (slope[, "rho"] * z[, 1] + sqrt(1 - slope[, "rho"]^2) * z[, 2])
population <- slope[, "alpha"] + outer(slope[, "beta"], x)
sampled <- population + a + outer(b, x)
new <- data.frame(Subject = factor("new"), Days = 0:9, x = x)
new$lme4 <- predict(ml$slope, newdata = new, allow.new.levels = TRUE)
new$population <- colMeans(population)
new$population_sd <- apply(population, 2, sd)
new$sampled <- colMeans(sampled)
new$sampled_sd <- apply(sampled, 2, sd)
new$brms_historical <- c(-.840, -.656, -.472, -.287, -.103, .081, .266, .450, .634, .819)
new$brms_historical_sd <- c(.558, .561, .589, .637, .703, .781, .868, .962, 1.061, 1.163)
stopifnot(max(abs(new$sampled - new$population)) < .05,
          max(abs(new$sampled_sd - new$brms_historical_sd)) < .08)
print(new, row.names = FALSE)
