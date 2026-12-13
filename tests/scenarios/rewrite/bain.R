# Department survey. One unit represents ten percentage points on each scale.
# Match bain's fractional Gaussian prior. JAGS integrates the residual SD,
# while bain uses the plug-in covariance of the linear model.
library(BayesTools)
departments <- transform(datasets::attitude, rating = (rating - 65) / 10,
                         complaints = (complaints - mean(complaints)) / 10,
                         raises = (raises - mean(raises)) / 10)
n <- nrow(departments)
sigma <- prior("normal", list(0, 1), list(0, Inf))
fit <- function(model) {
  bt_fit(model, chains = 4L, adapt = 1000L, burnin = 1000L, sample = 5000L, seed = 1L)
}

# For the point comparison average exact Gaussian conditionals given
# sigma and all other coordinates. Compare the interval with both the
# full model and its complement. The priors have no atoms at the bounds.
measure <- function(fitted, coordinate, sd, column, remainder) {
  w <- setNames(1, coordinate)
  draws <- as.matrix(fitted$population)
  z <- draws[, coordinate]
  noise <- draws[, "sigma"]^2
  precision <- 1 / sd^2 + sum(column^2) / noise
  score <- drop(remainder %*% column) / noise
  conditional <- cbind(score / precision, 1 / sqrt(precision))
  law <- function(at) bt_linear_probability(fitted$model, w, at)
  density <- bt_ordinate(z, 0, gaussian = conditional, chain = bt_sample_info(fitted$population)$chain,
                         control = list(samples = Inf))
  p <- law(.1)$below - law(-.1)$below
  q <- mean(abs(z) < .1)
  data.frame(target = c("equal to zero", "interval vs unrestricted", "interval vs complement"),
             Fit = c(density$values, q, q), Com = c(law(0)$density, p, p),
             BF = c(density$values / law(0)$density, q / p, (q / p) / ((1 - q) / (1 - p))))
}

# Is the average department rating 65%, above it or between 64% and 66%?
# The augmented constraint matrix, including both interval limits, has rank 2.
mean_lm <- lm(rating ~ 1, data = departments)
mean_sd <- sqrt(vcov(mean_lm)[1, 1] * n / 2)
mean_model <- bt_model("model { for(i in 1:N) { y[i] ~ dnorm(mu, pow(sigma, -2)) } }",
                       list(y = departments$rating, N = n),
                       list(mu = prior("normal", list(0, mean_sd)), sigma = sigma))
mean_fit <- fit(mean_model)
mean_rows <- nrow(as.matrix(mean_fit$population))
mean_response <- matrix(departments$rating, mean_rows, n, byrow = TRUE)
mean_table <- measure(mean_fit, "mu", mean_sd, rep(1, n), mean_response)
greater <- bt_test(mean_fit, c(mu = 1), ">", 0)
point_above <- data.frame(target = "above 65% vs below", Fit = greater$posterior,
                          Com = greater$prior, BF = exp(greater$log_bf))
print(rbind(mean_table[1, ], point_above, mean_table[-1, ]), row.names = FALSE)
set.seed(1)
print(bain::bain(mean_lm, "Intercept = 0; Intercept > 0; -0.1 < Intercept < 0.1", standardize = FALSE))

# Does a ten-point improvement in complaint handling predict over five
# rating points? Is the raises slope zero or within one rating point?
# The constraints give rank 3 and a bivariate prior center of (.5, 0).
regression <- lm(rating ~ complaints + raises, data = departments)
slopes <- c("complaints", "raises")
V <- vcov(regression)[slopes, slopes] * n / 3
loading <- V[1, 2] / V[2, 2]
residual_sd <- sqrt(V[1, 1] - loading^2 * V[2, 2])
# A triangular change of coordinates preserves the covariance. Holding
# the independent complaints residual fixed changes both slopes as raises moves.
model <- bt_model("model {
  complaints <- deviation + loading * raises
  for(i in 1:N) {
    eta[i] <- intercept + complaints * x[i] + raises * z[i]
    y[i] ~ dnorm(eta[i], pow(sigma, -2))
  }
}", list(y = departments$rating, N = n, x = departments$complaints, z = departments$raises,
         loading = loading),
    list(intercept = prior("normal", list(0, 1)),
         deviation = prior("normal", list(.5, residual_sd)),
         raises = prior("normal", list(0, sqrt(V[2, 2]))), sigma = sigma),
    derived = c(complaints = "complaints"))
adjusted <- fit(model)
samples <- as.matrix(adjusted$population)
complaints <- bt_test(adjusted, c(deviation = 1, raises = loading), ">", .5)
high <- data.frame(target = "complaints > 0.5 vs below", Fit = complaints$posterior,
                   Com = complaints$prior, BF = exp(complaints$log_bf))
adjusted_response <- matrix(departments$rating, nrow(samples), n, byrow = TRUE) -
  samples[, "intercept"] - outer(samples[, "deviation"], departments$complaints)
adjusted_design <- departments$raises + loading * departments$complaints
raises <- measure(adjusted, "raises", sqrt(V[2, 2]), adjusted_design, adjusted_response)
print(rbind(high, raises), row.names = FALSE)
set.seed(1)
print(bain::bain(regression, "complaints > 0.5; raises = 0; -0.1 < raises < 0.1", standardize = FALSE))
