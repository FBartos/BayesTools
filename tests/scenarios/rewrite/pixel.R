# Conditional predictions for the irregularly observed dog-days in Pixel.
library(BayesTools)
data("Pixel", package = "nlme")
d <- as.data.frame(Pixel)
d$Dog <- factor(as.character(d$Dog), levels = as.character(1:10))
d$pixel_z <- as.numeric(scale(d$pixel))
d$day_s <- as.numeric(scale(d$day))
d$day_s2 <- d$day_s^2
d$day_f <- factor(d$day)
days <- sort(unique(d$day))
dog <- as.integer(d$Dog)
side <- interaction(d$Dog, d$Side, drop = TRUE)
time <- as.integer(d$day_f)
J <- nlevels(d$Dog)
Tdays <- length(days)
stopifnot(all(days[time] == d$day))
slopes <- lme4::lmer(pixel_z ~ day_s + day_s2 + (1 + day_s | Dog) + (1 | Dog:Side), d, REML = FALSE)
ar1 <- lme4::lmer(pixel_z ~ day_s + day_s2 + (1 | Dog:Side) + ar1(0 + day_f | Dog), d, REML = FALSE)
classes <- vapply(lme4::getReCovs(ar1), function(block) class(block)[1L], character(1L))
stopifnot(identical(unname(classes), c("Covariance.us", "Covariance.ar1")))

grid <- expand.grid(Dog = levels(d$Dog), day = days)
missing_days <- grid[!paste(grid$Dog, grid$day) %in% paste(d$Dog, d$day), ]
missing_days$Dog <- factor(missing_days$Dog, levels = levels(d$Dog))
missing_days$Side <- factor("L", levels = levels(d$Side))
missing_days$day_f <- factor(missing_days$day, levels = levels(d$day_f))
missing_days$day_s <- (missing_days$day - mean(d$day)) / stats::sd(d$day)
missing_days$day_s2 <- missing_days$day_s^2
left <- match(paste(missing_days$Dog, "L", sep = "."), levels(side))
stopifnot(!anyNA(left))

# All latent dog-days are present, including days with no observed side.
# Sampling their states jointly gives predictions conditional on the
# observed days while retaining the serial dependence between missing days.
P <- nrow(d) + nrow(missing_days)
prediction_ids <- paste0("prediction", seq_len(P))
pixel_model <- function(type) {
  unit <- prior("normal", list(0, 1))
  half <- prior("normal", list(0, 1), list(0, Inf))
  laws <- list(alpha = unit, linear = unit, quadratic = unit, sigma = half, dogSD = half,
               sideSD = half, rho = prior("uniform", list(if (type == "car") 0 else -1, 1)))
  data <- list(y = d$pixel_z, N = nrow(d), P = P, J = J, S = nlevels(side),
               x = c(d$day_s, missing_days$day_s), dog = c(dog, as.integer(missing_days$Dog)),
               side = c(as.integer(side), left))
  if (type == "slope") {
    # LKJ(1) on a two-coefficient block has a uniform correlation.
    laws$slopeSD <- half
    random <- "for (j in 1:J) {
      z[j] ~ dnorm(0, 1)
      w[j] ~ dnorm(0, 1)
      intercept[j] <- dogSD*z[j]
      slope[j] <- slopeSD*(rho*z[j] + sqrt(1-pow(rho,2))*w[j])
    }"
    dog_mean <- "intercept[dog[i]] + x[i]*slope[dog[i]]"
  } else {
    data$K <- Tdays
    data$day <- c(time, as.integer(missing_days$day_f))
    data$gap <- if (type == "car") diff(days) else rep(1, Tdays - 1L)
    random <- "for (k in 2:K) {
      transition[k] <- pow(rho, gap[k-1])
      innovationSD[k] <- sqrt(1-pow(transition[k],2))
    }
    for (j in 1:J) {
      for (t in 1:K) { innovation[j,t] ~ dnorm(0, 1) }
      state[j,1] <- innovation[j,1]
      for (k in 2:K) {
        state[j,k] <- transition[k]*state[j,k-1] + innovationSD[k]*innovation[j,k]
      }
    }"
    dog_mean <- "dogSD*state[dog[i],day[i]]"
  }
  code <- c("model {", random,
    "for (s in 1:S) { sideZ[s] ~ dnorm(0, 1) }",
    "for (i in 1:P) {",
    paste("  eta[i] <- alpha + linear*x[i] + quadratic*pow(x[i],2) + sideSD*sideZ[side[i]] +", dog_mean),
    "}", "for (i in 1:N) { y[i] ~ dnorm(eta[i], pow(sigma,-2)) }",
    sprintf("%s <- eta[%d]", prediction_ids, seq_len(P)), "}")
  bt_model(paste(code, collapse = "\n"), data, laws, derived = setNames(prediction_ids, prediction_ids))
}

# Marginal likelihood on the population coordinates. Integrate over the
# normalized latent laws in each dog's complete observation block.
pixel_score <- function(type) {
  blocks <- lapply(split(seq_len(nrow(d)), dog), function(idx) {
    u <- d$day_s[idx]
    t <- if (type == "ar1") time[idx] else d$day[idx]
    list(y = d$pixel_z[idx], x = u, x2 = u^2, pair_sum = outer(u, u, "+"), product = tcrossprod(u),
         same_side = outer(as.integer(side[idx]), as.integer(side[idx]), "=="), lag = abs(outer(t, t, "-")))
  })
  function(theta) {
    s <- theta[["dogSD"]]
    r <- theta[["rho"]]
    b <- theta[["sideSD"]]^2
    v <- theta[["sigma"]]^2
    if (type == "slope") q <- theta[["slopeSD"]]
    deviance <- nrow(d) * log(2*pi)
    for (block in blocks) {
      G <- if (type == "slope") {
        s^2 + s*q*r * block$pair_sum + q^2 * block$product
      } else s^2 * r^block$lag
      M <- G + b * block$same_side
      diag(M) <- diag(M) + v
      R <- chol(M)
      residual <- block$y - theta[["alpha"]] - theta[["linear"]]*block$x - theta[["quadratic"]]*block$x2
      deviance <- deviance + 2 * sum(log(diag(R))) + sum(backsolve(R, residual, transpose = TRUE)^2)
    }
    -.5 * deviance
  }
}

# Check the score with one dense covariance obtained from the innovation
# loading map, independent of the lag and pairwise formulas above.
pixel_dense <- function(type, theta) {
  r <- theta[["rho"]]
  Z <- stats::model.matrix(~0 + Dog, d)
  if (type == "slope") {
    b <- theta[["slopeSD"]] * d$day_s
    L <- cbind(Z * (theta[["dogSD"]] + r*b), Z * (sqrt(1-r^2)*b))
  } else {
    gap <- if (type == "ar1") rep(1, Tdays - 1L) else diff(days)
    A <- diag(Tdays)
    for (k in 2:Tdays) {
      h <- r^gap[k-1L]
      A[k, ] <- h * A[k-1L, ]
      A[k, k] <- sqrt(1-h^2)
    }
    L <- theta[["dogSD"]] * kronecker(diag(J), A)[(dog-1L)*Tdays + time, , drop = FALSE]
  }
  S <- stats::model.matrix(~0 + side)
  M <- tcrossprod(cbind(L, S * theta[["sideSD"]])) + diag(theta[["sigma"]]^2, nrow(d))
  residual <- d$pixel_z - theta[["alpha"]] - theta[["linear"]]*d$day_s - theta[["quadratic"]]*d$day_s2
  -.5 * (nrow(d)*log(2*pi) + as.numeric(determinant(M)$modulus) + sum(residual*solve(M, residual)))
}

run_pixel <- function(type) {
  model <- pixel_model(type)
  fit <- bt_fit(model, chains = 4L, adapt = 100L, burnin = 500L, sample = 10000L, thin = 10L, seed = 1L)
  x <- as.matrix(fit$population)
  ids <- names(model$priors)
  stopifnot(nrow(x) == 40000L, !length(intersect(ids, prediction_ids)))
  score <- pixel_score(type)
  for (i in c(1L, 20000L, 40000L)) {
    theta <- x[i, ids]
    stopifnot(abs(score(theta) - pixel_dense(type, theta)) < 1e-5)
  }
  logml <- bt_bridge(fit, score, seed = 1L)$logml
  estimates <- colMeans(x[, ids])
  print(data.frame(model = type, parameter = ids, mean = estimates,
                   SD = apply(x[, ids], 2L, stats::sd)), row.names = FALSE)
  print(c(logml = logml))
  means <- colMeans(x[, prediction_ids])
  list(estimates = estimates, logml = logml, fitted = means[seq_len(nrow(d))],
       unobserved = means[nrow(d) + seq_len(nrow(missing_days))])
}
slope_fit <- run_pixel("slope")
ar_fit <- run_pixel("ar1")
car_fit <- run_pixel("car")

# Historical low-dimensional integration and matched-prior brms values
# come from tests/scenarios/results/pixel, including the slope comparison.
evidence <- data.frame(structure = c("slope", "ar1", "car"),
  lme4_logLik = c(as.numeric(stats::logLik(slopes)), as.numeric(stats::logLik(ar1)), NA_real_),
  integration_historical = c(-74.287, -69.973, -71.846),
  bridge = c(slope_fit$logml, ar_fit$logml, car_fit$logml),
  brms_historical = c(-74.249, NA_real_, NA_real_))
evidence$log_BF_vs_slope <- evidence$bridge - evidence$bridge[1L]
print(evidence)
stopifnot(max(abs(evidence$bridge - evidence$integration_historical)) < .25)
brms <- c(alpha = .333, linear = .094, quadratic = -.285, sigma = .283,
          dogSD = .723, sideSD = .633, rho = -.054, slopeSD = .347)
print(rbind(BayesTools = slope_fit$estimates, brms_historical = brms))
stopifnot(max(abs(slope_fit$estimates - brms)) < .05)
agreement <- c(fitted_slope = cor(stats::fitted(slopes), slope_fit$fitted),
               fitted_ar = cor(stats::fitted(ar1), ar_fit$fitted),
               missing_ar = cor(stats::predict(ar1, newdata = missing_days), ar_fit$unobserved),
               fitted_ar_car = cor(ar_fit$fitted, car_fit$fitted),
               missing_ar_car = cor(ar_fit$unobserved, car_fit$unobserved))
print(agreement)
stopifnot(all(agreement[1:3] > .95))
print(data.frame(missing_days[, c("Dog", "day")],
                 lme4_AR1 = stats::predict(ar1, newdata = missing_days),
                 BayesTools_AR1 = ar_fit$unobserved, BayesTools_CAR = car_fit$unobserved), row.names = FALSE)
