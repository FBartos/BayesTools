# Allocate the sleepstudy signal variance to the random intercept and
# Days, then split Days between the fixed and random slopes. The analyzed
# response and predictor are both standardized. One scalar predictor's
# exact R-squared direction is a fair sign, independent of its magnitude.
library(BayesTools)
data <- lme4::sleepstudy
data$y <- as.numeric(scale(data$Reaction))
data$x <- as.numeric(scale(data$Days))
group <- factor(data$Subject)
m <- mean(data$x^2)
flat <- prior("beta", list(1, 1))
laws <- list(alpha = prior("normal", list(0, 1)), sigma = prior("normal", list(0, 1), list(0, Inf)),
             total = flat, days = flat, fixed = flat, rho = prior("uniform", list(-1, 1)))

# The bivariate LKJ(1) correlation is uniform. Orthogonal centered columns
# make the correlation cross term disappear from the row-averaged budget.
model <- bt_model("model {
  positive ~ dbern(.5)
  variance <- pow(sigma, 2) * total / (1 - total)
  slope <- (2*positive - 1) * sqrt(variance * days * fixed / moment)
  sd0 <- sqrt(variance * (1 - days))
  sd1 <- sqrt(variance * days * (1 - fixed) / moment)
  for(j in 1:J) {
    z[j] ~ dnorm(0,1)
    w[j] ~ dnorm(0,1)
    intercept[j] <- alpha + sd0*z[j]
    beta[j] <- slope + sd1*(rho*z[j] + sqrt(1 - pow(rho,2))*w[j])
  }
  for(i in 1:N) {
    y[i] ~ dnorm(intercept[group[i]] + x[i]*beta[group[i]], pow(sigma,-2))
  }
}", list(y = data$y, x = data$x, N = nrow(data), group = as.integer(group),
         J = nlevels(group), moment = m), laws, derived = c(slope = "slope", sd0 = "sd0", sd1 = "sd1"))
fit <- bt_fit(model, chains = 4L, adapt = 1000L, burnin = 1000L, sample = 4000L, seed = 1L)

# Integrate the subject-specific intercepts and slopes over their joint
# Gaussian distribution and sum over both possible global slope signs.
rows <- split(seq_len(nrow(data)), group)
Y <- vapply(rows, function(i) data$y[i], numeric(length(rows[[1L]])))
x <- data$x[rows[[1L]]]
stopifnot(all(vapply(rows, function(i) identical(x, data$x[i]), logical(1))))
Z <- cbind(1, x)
score <- function(theta) {
  noise <- theta[["sigma"]]^2
  total <- noise * theta[["total"]] / (1 - theta[["total"]])
  days <- total * theta[["days"]]
  slope <- sqrt(days * theta[["fixed"]] / m)
  v0 <- total - days
  v1 <- days * (1 - theta[["fixed"]]) / m
  cross <- theta[["rho"]] * sqrt(v0 * v1)
  covariance <- matrix(c(v0, cross, cross, v1), 2L)
  U <- chol(diag(noise, length(x)) + Z %*% covariance %*% t(Z))
  centered <- Y - theta[["alpha"]]
  z <- backsolve(U, cbind(centered - slope*x, centered + slope*x), transpose = TRUE)
  loglik <- -.5 * colSums(matrix(z^2, ncol = 2L))
  max(loglik) + log(mean(exp(loglik - max(loglik)))) -
    ncol(Y) * sum(log(diag(U))) - length(Y) * log(2*pi) / 2
}
logml <- bt_bridge(fit, score, seed = 1L)$logml
baseline <- as.numeric(tail(strsplit(readLines("tests/scenarios/results/r2-random/marginal-likelihood.txt"), " +")[[1L]], 1L))
print(c(bridge = logml, retained_bridge = baseline))

# Compare response-scale parameters and the same variance proportions
# calculated at the maximum likelihood fit.
measure <- function(slope, sigma, sd0, sd1, rho) {
  fixed <- slope^2 * m
  days <- fixed + sd1^2 * m
  variance <- days + sd0^2
  cbind(slope, sigma, sd_intercept = sd0, sd_slope = sd1, correlation = rho,
        R2_total = variance / (variance + sigma^2), R2_marginal = fixed / (variance + sigma^2),
        share_Days = days / variance, share_intercept = sd0^2 / variance, fixed_share = fixed / days)
}
draws <- as.matrix(fit$population)
budget <- measure(draws[, "slope"], draws[, "sigma"], draws[, "sd0"], draws[, "sd1"], draws[, "rho"])
stopifnot(max(abs(budget[, "R2_total"] - draws[, "total"])) < 1e-8,
          max(abs(budget[, "R2_marginal"] - draws[, "total"]*draws[, "days"]*draws[, "fixed"])) < 1e-8)
ml <- lme4::lmer(y ~ x + (1 + x | Subject), data, REML = FALSE)
V <- lme4::VarCorr(ml)$Subject
plugin <- measure(lme4::fixef(ml)[["x"]], sigma(ml), sqrt(V[1L,1L]), sqrt(V[2L,2L]), cov2cor(V)[1L,2L])
bounds <- t(apply(budget, 2, quantile, probs = c(.025, .975)))
comparison <- data.frame(parameter = colnames(budget), BayesTools = colMeans(budget), lme4 = plugin[1L, ],
                         lower = bounds[,1L], upper = bounds[,2L], row.names = NULL)
print(comparison)
stopifnot(abs(logml - baseline) < .25, all(comparison$lme4 >= comparison$lower &
                                          comparison$lme4 <= comparison$upper))
plot_budget <- function(x) {
  old <- par(mar = c(4,8,2,1))
  on.exit(par(old))
  index <- seq_len(nrow(x))
  plot(x$BayesTools, index, xaxt = "s", yaxt = "n", xlab = "Estimate", ylab = "",
       pch = 16, col = "#0072B2", xlim = range(0,x$upper))
  segments(x$lower, index, x$upper, index, col = "#0072B2", lwd = 2)
  points(x$lme4, index, pch = 4, col = "#D55E00", lwd = 2)
  axis(2, at = index, labels = x$parameter, las = 1)
  legend("bottomleft", c("BayesTools", "lme4"), col = c("#0072B2", "#D55E00"),
         pch = c(16, 4), bty = "n")
}
if (interactive()) plot_budget(comparison)
