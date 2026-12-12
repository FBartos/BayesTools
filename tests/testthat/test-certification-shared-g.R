skip_if_not_test_profile("certification")
skip_if_not_installed("rjags")
skip_if_not_installed("bridgesampling")
skip_if_not_installed("BayesFactor")

# Centred Gaussian regression. Under the same flat intercept and Jeffreys
# scale prior in both models, the fixed-g BF depends only on n, p and R2.
# Liang et al. (2008), eq. 17 integrates this BF under the hyper-g law.
.g_check_fit <- function(x, y, group, seed, sample = 24000L, scale = FALSE, chains = 1L){

  sigma <- prior_jeffreys("scale")
  intercept <- prior_jeffreys("location")
  attr(sigma, "init_range") <- stats::sd(y) * c(.8, 1.2)
  attr(intercept, "init_range") <- mean(y) + stats::sd(y) * c(-.1, .1)
  terms <- if(ncol(x)) stats::reformulate(names(x)) else ~ 1
  priors <- c(list(intercept = intercept), if(ncol(x)) list(JZS = group))
  JAGS_fit(
    "model{ for(i in 1:N){ y[i] ~ dnorm(mu[i], 1/pow(sigma,2)) } }",
    data = list(y = y, N = length(y)), prior_list = list(sigma = sigma),
    formula_list = list(mu = terms), formula_data_list = list(mu = x),
    formula_prior_list = list(mu = priors), formula_scale_list = list(mu = scale),
    chains = chains, adapt = 500, burnin = 1500, sample = sample, seed = seed, parallel = FALSE)
}

test_that("shared g bridge sampling agrees with fixed g, hyper-g and regression JZS", {

  data <- data.frame(scale(attitude, scale = FALSE))
  x <- data[c("complaints", "learning")]
  y <- data$rating
  n <- length(y)
  p <- ncol(x)
  r2 <- summary(stats::lm(y ~ ., data = x))$r.squared
  logml <- function(fit){
    JAGS_bridgesampling(fit, log_posterior = function(parameters, data){
      sum(stats::dnorm(data$y, parameters$mu, parameters$sigma, log = TRUE))
    }, data = list(y = y), seed = 1)$logml
  }
  null <- logml(.g_check_fit(x[FALSE], y, NULL, 10))
  fixed <- .35
  expected <- (n - 1 - p)/2 * log1p(n * fixed) - (n - 1)/2 * log1p(n * fixed * (1 - r2))
  estimate <- logml(.g_check_fit(x, y, prior_g(g = prior("point", list(fixed))), 10)) - null
  expect_lt(abs(estimate - expected), .05)

  # Positive series for 2F1((n-1)/2, 1; (p+a)/2; R2).
  a <- 3
  k <- 0:499
  terms <- cumprod(c(1, r2 * ((n - 1)/2 + k) / ((p + a)/2 + k)))
  expect_lt(tail(terms, 1), 1e-12)
  expected <- log((a - 2) / (p + a - 2) * sum(terms))
  estimate <- logml(.g_check_fit(x, y, prior_g(g = prior_hyper_g(a)), 20)) - null
  expect_lt(abs(estimate - expected), .05)

  target <- BayesFactor::extractBF(BayesFactor::lmBF(
    rating ~ complaints + learning, data = attitude, progress = FALSE), logbf = TRUE)$bf
  for(fit in list(.g_check_fit(x, y, prior_g(), 30),
                  .g_check_fit(x, y, prior_g(), 40, scale = TRUE),
                  .g_check_fit(transform(x, complaints = complaints * 100), y, prior_g(), 50))){
    expect_lt(abs(logml(fit) - null - target), .05)
  }
})

test_that("gated JZS model probabilities agree with the 64 enumerated models", {

  data <- data.frame(scale(attitude, scale = FALSE))
  x <- data[setdiff(names(data), "rating")]
  all <- BayesFactor::extractBF(BayesFactor::regressionBF(rating ~ ., data = attitude,
    whichModels = "all", progress = FALSE), logbf = TRUE)
  codes <- 2^(seq_along(x) - 1L)
  index <- vapply(strsplit(gsub(" ", "", rownames(all)), "+", fixed = TRUE), function(label){
    sum(codes[match(label, names(x))])
  }, numeric(1))
  expect_setequal(index, 1:63)
  ref <- numeric(64)
  ref[index + 1L] <- all$bf
  # The posterior inclusion odds for complaints are over 1000 to one.
  # Use a known prior tilt for adequate visits to configurations lacking
  # complaints. Reweight back to equal model probabilities below.
  gates <- stats::setNames(lapply(c(.001, rep(.5, 5)), function(p) prior("point", list(p))), names(x))
  fit <- .g_check_fit(x, data$rating, prior_g(inclusion = gates), 20261221, sample = 45000L, chains = 3L)
  samples <- as.matrix(coda::as.mcmc.list(fit))[, paste0("mu_", names(x), "_indicator")]
  id <- drop(samples %*% codes)
  weights <- ifelse(samples[, 1] == 1, 999, 1)
  target <- exp(ref) / sum(exp(ref))
  # The reweighted indicator ratio has influence function w (I - p)/E[w].
  # Batch means for the serial dependence. Five SE for 64 comparisons.
  for(i in 0:63){
    event <- id == i
    estimate <- stats::weighted.mean(event, weights)
    influence <- weights * (event - estimate) / mean(weights)
    batches <- colMeans(matrix(influence, nrow = 1500))
    mcse <- stats::sd(batches) / sqrt(length(batches))
    expect_lt(abs(estimate - target[i+1]), 5 * mcse, label = paste("model", i))
  }
})
