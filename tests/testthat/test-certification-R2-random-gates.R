skip_if_not_test_profile("certification")
skip_if_not_installed("rjags")
skip_if_not_installed("bridgesampling")

# Conditional posteriors of every combination of three independently gated
# leaves against the eight separate models. Fixed-off leaves retain the same
# coordinates, variance split and full LKJ matrix. The comparison uses the
# MCSE of configuration indicators and the uncertainty in each bridge.
.R2_split_configuration_check <- function(action){

  set.seed(631)
  n <- 24L
  data <- data.frame(x = as.numeric(scale(rep(c(-1, -0.5, 0.1, 0.3, 0.7, 1), 4))),
                     g = factor(rep(1:4, each = 6L)))
  data$y <- 0.22 * data$x + rep(c(-0.2, 0.1, 0.35, -0.1), each = 6L) + stats::rnorm(n)
  labels <- c("x", "1 | g", "x | g")
  p <- c(0.5, 0.45, 0.55)
  gates <- stats::setNames(lapply(p, function(prob) prior("spike", list(prob))), labels)
  model <- function(inclusion, chains, sample, seed){
    JAGS_fit(
      model_syntax = "model{ for(i in 1:N){ y[i] ~ dnorm(mu[i], 1) } }",
      data = list(y = data$y, N = n), formula_list = list(mu = ~ x + (1 + x | g)),
      formula_data_list = list(mu = data),
      formula_prior_list = list(mu = list(intercept = prior("normal", list(0, 1)),
        R2 = prior_R2(random = R2_random(), model = R2_model(sigma = 1),
          total = prior("beta", list(1.5, 3)), inclusion = inclusion, gate_action = action))),
      formula_random_prior_list = list(mu = prior_random()),
      chains = chains, adapt = 500, burnin = 1000, sample = sample, seed = seed, parallel = FALSE)
  }
  configurations <- as.matrix(expand.grid(rep(list(c(FALSE, TRUE)), 3L)))
  log_mass <- apply(configurations, 1L, function(on) sum(ifelse(on, log(p), log1p(-p))))
  gated <- model(gates, 3, 15000, 123)
  chains <- coda::as.mcmc.list(gated)
  columns <- paste0("mu_R2_gate[", 1:3, "]")
  observed <- se_observed <- logml <- se_logml <- numeric(8)
  for(i in seq_len(8L)){
    on <- configurations[i, ]
    indicator <- coda::as.mcmc.list(lapply(chains, function(chain){
      matches <- as.matrix(chain[, columns]) == matrix(on, nrow(chain), 3L, byrow = TRUE)
      coda::mcmc(as.numeric(rowSums(matches) == 3L))
    }))
    observed[i] <- mean(unlist(indicator, use.names = FALSE))
    se_observed[i] <- sqrt(observed[i] * (1 - observed[i]) / sum(coda::effectiveSize(indicator)))
    closed <- if(!all(on)) stats::setNames(rep(list(prior("spike", list(0))), sum(!on)), labels[!on])
    fit <- model(closed, 2, 4000, 210 + i)
    bridge <- JAGS_bridgesampling(fit, log_posterior = function(parameters, data){
      sum(stats::dnorm(data$y, parameters[["mu"]], 1, log = TRUE))
    }, data = list(y = data$y), repetitions = 3, seed = 134 + i)
    logml[i] <- bridge$logml
    se_logml[i] <- max(stats::median(bridge$repetitions$mcse), stats::sd(bridge$repetitions$logml) / sqrt(3))
  }
  expected <- exp(log_mass + logml - max(log_mass + logml))
  expected <- expected / sum(expected)
  # Jacobian of softmax for independent log marginal likelihood estimates.
  se_expected <- sqrt(rowSums(((diag(expected) - tcrossprod(expected)) %*% diag(se_logml))^2))
  data.frame(observed, expected, logml, se_logml, se_observed, se_expected,
             z = (observed - expected) / sqrt(se_observed^2 + se_expected^2))
}

test_that("a mixed model with gates agrees with the separate configurations of its full tree", {

  results <- lapply(c(remove = "remove", redistribute = "redistribute"), .R2_split_configuration_check)
  for(action in names(results)){
    expect_lt(max(abs(results[[action]]$z)), 4, label = paste("standardized differences under", action))
  }
  expect_equal(results$remove$logml[8L], results$redistribute$logml[8L])
  expect_gt(max(abs(results$remove$logml[2:7] - results$redistribute$logml[2:7])), 0.1)
})

test_that("closing one slope retains the full LKJ law for the other two coefficients", {

  # In an LKJ(1) matrix of dimension three, (1 + rho) / 2 for the
  # surviving pair is Beta(1.5, 1.5), compared with a uniform for LKJ(1)
  # in dimension two. The observation is independent of every budget node.
  set.seed(73)
  data <- data.frame(x = stats::rnorm(24), z = stats::rnorm(24), g = factor(rep(1:4, each = 6L)))
  fit <- JAGS_fit(
    "model{ y ~ dnorm(0, 1) }", data = list(y = 0),
    formula_list = list(mu = ~ x + z + (1 + x + z | g)), formula_data_list = list(mu = data),
    formula_prior_list = list(mu = list(intercept = prior("normal", list(0, 1)),
      R2 = prior_R2(random = R2_random(), model = R2_model(sigma = 1),
                    inclusion = list("x | g" = prior("point", list(0)))))),
    formula_random_prior_list = list(mu = prior_random(cor = prior_lkj(eta = 1))),
    chains = 1, adapt = 100, burnin = 100, sample = 12000, seed = 134, parallel = FALSE)
  catalog <- parameter_catalog(fit)
  rho <- function(name) as.numeric(as.matrix(parameter_draws(fit, parameter_catalog_resolve(catalog, name))))
  expect_true(all(is.na(rho("(mu) cor(intercept,x)"))))
  u <- (rho("(mu) cor(intercept,z)") + 1) / 2
  for(q in c(0.1, 0.25, 0.75, 0.9)){
    p <- stats::pbeta(q, 1.5, 1.5)
    indicator <- as.numeric(u <= q)
    se <- sqrt(p * (1 - p) / coda::effectiveSize(indicator))
    expect_lt(abs(mean(indicator) - p) / se, 4)
  }
})
