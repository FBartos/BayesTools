skip_if_not_test_profile("certification")
skip_if_not_installed("rjags")

test_that("a compound-symmetric budget agrees with an independent JAGS precision model", {

  set.seed(345)
  data <- expand.grid(f = factor(1:3), g = factor(1:12))
  N <- nrow(data)
  y <- stats::rnorm(N) + rep(stats::rnorm(12), each = 3)
  p <- list(intercept = prior("normal", list(0, 1)),
            R2 = prior_R2(random = R2_random(), model = R2_model(sigma = 1)))
  re <- prior_random(covariance = random_covariance(cor = prior("uniform", list(-.4, .7)), cor_scale = "cor"))
  obj <- JAGS_fit(
    "model{for(i in 1:N){ y[i] ~ dnorm(mu[i],1) }}",
    data = list(y = y, N = N), formula_list = list(mu = ~ cs(f | g)),
    formula_data_list = list(mu = data), formula_prior_list = list(mu = p),
    formula_random_prior_list = list(mu = re),
    chains = 2, sample = 5000, adapt = 500, burnin = 1000, seed = 10L, parallel = FALSE)
  posterior <- as.matrix(coda::as.mcmc.list(obj))
  fit <- cbind(intercept = posterior[, "mu_intercept"], r = posterior[, "mu_R2"], rho = posterior[, "mu__xREx__g_rho"])

  # The inverse of the three-level compound-symmetry matrix is
  # (I - rho/(1 + 2 rho) 11') / (1 - rho). The budget has one child,
  # so its variance on each row equals the odds of the total R-squared.
  code <- "model{
    intercept ~ dnorm(0,1)
    r ~ dbeta(1,1)
    rho ~ dunif(-0.4,0.7)
    sd <- sqrt(r/(1-r))
    for(j in 1:3){
      zero[j] <- 0
      for(k in 1:3){
        Q[j,k] <- (equals(j,k) - rho/(1+2*rho))/(1-rho)
      }
    }
    for(h in 1:12){
      z[h,1:3] ~ dmnorm(zero[],Q[,])
    }
    for(i in 1:N){
      y[i] ~ dnorm(intercept+sd*z[group[i],level[i]],1)
    }
  }"
  raw <- JAGS_fit(code, data = list(N = N, y = y, group = as.integer(data$g), level = as.integer(data$f)),
                  add_parameters = c("intercept", "r", "rho"),
                  chains = 2, sample = 5000, adapt = 500, burnin = 1000, seed = 24L, parallel = FALSE)
  ref <- as.matrix(coda::as.mcmc.list(raw))[, colnames(fit)]
  # Five combined MCSEs. One hundred nonoverlapping blocks of length 100
  # per fit, ending at chain boundaries.
  batch_se <- function(X) apply(X, 2, function(y) stats::sd(colMeans(matrix(y, nrow = 100))) / 10)
  se <- sqrt(batch_se(fit)^2 + batch_se(ref)^2)
  expect_lt(max(abs(colMeans(fit) - colMeans(ref)) / se), 5)
})
