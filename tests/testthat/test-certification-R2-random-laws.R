skip_if_not_test_profile("certification")
skip_if_not_installed("rjags")

# With one standardized fixed and one random term, W~BetaPrime(2, 3) and
# lambda~Beta(1,1), the two squared slopes follow the Dirichlet-prime law.
# Given beta, s^2 / (1 + beta^2) is BetaPrime(1, 4), and the independent
# group slope estimates have variance 1/4 + s^2. The group design is centred
# and orthogonal to the intercept. Every remaining normal factor cancels.
.R2_slope_reference <- function(x, means, slope){

  likelihood <- function(beta){
    stats::integrate(function(u){
      variance <- 1/4 + (1 + beta^2) * (1 - u) / u
      residual <- if(slope) means - beta else means
      fixed <- if(slope) 1 else exp(-2 * length(means) * (0.4 - beta)^2)
      fixed * variance^(-length(means) / 2) * exp(-sum(residual^2) / (2 * variance)) * 4 * u^3
    }, 0, 1, rel.tol = 1e-10)$value
  }
  integrand <- function(beta) vapply(beta, likelihood, numeric(1)) * abs(beta) * 3 / (1 + beta^2)^4
  evidence <- stats::integrate(integrand, -Inf, 0, rel.tol = 1e-8)$value +
    stats::integrate(integrand, 0, Inf, rel.tol = 1e-8)$value
  evidence / likelihood(x)
}

.R2_slope_example <- function(seed, means, slope){

  d <- data.frame(x = rep(c(-1, 1), 2 * length(means)), g = factor(rep(seq_along(means), each = 4L)))
  y <- if(slope) d$x * means[d$g] else 0.4 * d$x + means[d$g]
  y <- y + rep(c(-0.2, 0.3, 0.2, -0.3), length(means))
  formula <- if(slope) ~ x + (0 + x | g) else ~ x + (1 | g)
  intercept <- if(slope) prior("normal", list(0, 1)) else prior("point", list(0))
  JAGS_fit(
    "model{ for(i in 1:N){ y[i] ~ dnorm(mu[i], 1) } }",
    data = list(y = y, N = length(y)),
    formula_list = list(mu = formula), formula_data_list = list(mu = d),
    formula_prior_list = list(mu = list(intercept = intercept,
      R2 = prior_R2(total = prior("beta", list(2, 3)), random = R2_random(), model = R2_model(sigma = 1)))),
    formula_random_prior_list = list(mu = prior_random()),
    chains = 2L, adapt = 500L, burnin = 1000L, sample = 12000L, seed = seed, parallel = FALSE)
}

test_that("a mixed-model slope point Bayes factor agrees with independent quadrature", {

  means <- c(0.1, 0.2, 0.3, 0.4, 0.5, 0.7)
  for(slope in c(FALSE, TRUE)){
    reference <- .R2_slope_reference(0.4, means, slope)
    # Independent chains, with a second seed to expose the sampling error
    # of the posterior KDE. Across four validation seeds absolute log BF
    # errors were at most 0.014 (intercept) and 0.031 (slope).
    errors <- vapply(c(31, 35), function(seed){
      fit <- .R2_slope_example(seed, means, slope)
      result <- hypothesis_BF(fit, "x = 0.4", seed = 41, include_densities = TRUE)
      expect_equal(result$prior_density, 3 * 0.4 / (1 + 0.4^2)^4, tolerance = 1e-8)
      log(attr(result, "raw_BF") / reference)
    }, numeric(1))
    expect_lt(max(abs(errors)), 0.1)
    expect_lt(abs(mean(errors)), 0.05)
  }
})
