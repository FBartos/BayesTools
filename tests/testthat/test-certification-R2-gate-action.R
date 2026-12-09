skip_if_not_test_profile("certification")
skip_if_not_installed("rjags")
skip_if_not_installed("bridgesampling")

# The posterior probabilities of the eight configurations of a three-term
# R-squared budget with fixed inclusion gates (pi = 0.5, 0.4, 0.6) in one
# gated fit agree with the probabilities from bridge-sampled fits of the
# single models, in which the closed terms carry a point prior at zero (an
# absent term of the budget), under both gate actions: the gated fit
# averages over models whose priors are exactly those of the separate fits.
# The data carry a real signal on x and f. The gated probabilities' Monte
# Carlo errors use the effective sample size of each configuration's
# indicator over 4 x 20000 draws; the bridge probabilities' errors propagate
# the larger of the median bridge MCSE and the spread of 3 repetitions of
# each log marginal likelihood (3 x 6000 draws per single fit) by simulation.
# The test asserts that every standardized difference of the eight
# probabilities is below 4 under each action, that the actions give the
# same log marginal likelihood for the full model and differ by more than
# 0.1 for some partial configuration, and that the model without terms binds
# the empty configuration under "remove" only, with log marginal likelihoods
# of the two actions within 4 standard errors.

R2_gate_action_cert_data <- local({
  set.seed(20261206)
  n <- 60L
  data <- data.frame(x = stats::rnorm(n), z = stats::rnorm(n), f = factor(rep(c("a", "b", "c"), length.out = n)))
  data$y <- 0.35 * data$x + 0.45 * (data$f == "c") + stats::rnorm(n)
  data
})

R2_gate_action_cert_configurations <- function(action){

  data <- R2_gate_action_cert_data
  n <- nrow(data)
  terms <- c("x", "z", "f")
  pi <- c(x = 0.5, z = 0.4, f = 0.6)
  syntax <- "model{ for(i in 1:N){ y[i] ~ dnorm(mu[i], 1 / pow(sigma, 2)) } }"
  prior_list <- list(sigma = prior("lognormal", list(0, 1)))
  budget <- function(inclusion = NULL){
    prior_R2(terms = terms, total = prior("beta", list(1.5, 2)), allocation = R2_dirichlet(c(x = 1, z = 0.5, f = 2)),
             inclusion = inclusion, gate_action = action, model = R2_model(contrast = "meandif"))
  }
  configurations <- as.matrix(expand.grid(x = c(FALSE, TRUE), z = c(FALSE, TRUE), f = c(FALSE, TRUE)))
  log_prior <- apply(configurations, 1L, function(open) sum(ifelse(open, log(pi), log1p(-pi))))

  gated <- JAGS_fit(model_syntax = syntax, data = list(y = data$y, N = n), prior_list = prior_list,
    formula_list = list(mu = ~ x + z + f), formula_data_list = list(mu = data),
    formula_prior_list = list(mu = list(intercept = prior("normal", list(0, 5)),
      R2 = budget(lapply(as.list(pi), function(p) prior("spike", list(p)))))),
    chains = 4, adapt = 1000, burnin = 2000, sample = 20000, seed = 5, silent = TRUE)
  chains <- coda::as.mcmc.list(gated)
  gate_columns <- paste0("mu_R2_gate[", 1:3, "]")
  observed <- se_observed <- numeric(nrow(configurations))
  for(k in seq_len(nrow(configurations))){
    hit <- coda::as.mcmc.list(lapply(chains, function(chain){
      gates <- as.matrix(chain[, gate_columns])
      coda::mcmc(as.numeric(apply(gates == matrix(configurations[k, ], nrow(gates), 3L, byrow = TRUE), 1L, all)))
    }))
    observed[k] <- mean(unlist(hit))
    se_observed[k] <- sqrt(observed[k] * (1 - observed[k]) / max(sum(coda::effectiveSize(hit)), 1))
  }

  logml <- se_logml <- numeric(nrow(configurations))
  empty_bound <- NA
  for(k in seq_len(nrow(configurations))){
    priors <- list(intercept = prior("normal", list(0, 5)), R2 = budget())
    for(term in terms[!configurations[k, ]]) priors[[term]] <- prior("spike", list(0))
    fit <- JAGS_fit(model_syntax = syntax, data = list(y = data$y, N = n), prior_list = prior_list,
      formula_list = list(mu = ~ x + z + f), formula_data_list = list(mu = data), formula_prior_list = list(mu = priors),
      chains = 3, adapt = 1000, burnin = 1000, sample = 6000, seed = 10 + k, silent = TRUE)
    marglik <- JAGS_bridgesampling(fit,
      log_posterior = function(parameters, data) sum(stats::dnorm(data$y, parameters[["mu"]], parameters[["sigma"]], log = TRUE)),
      data = list(y = data$y, N = n), prior_list = prior_list, formula_list = list(mu = ~ x + z + f),
      formula_data_list = list(mu = data), formula_prior_list = list(mu = priors), repetitions = 3, seed = 100 + k)
    logml[k] <- marglik$logml
    se_logml[k] <- max(stats::median(marglik$repetitions$mcse), stats::sd(marglik$repetitions$logml) / sqrt(3))
    # the model without terms: is the budget bound (its total and shares
    # drawn and unused)?
    if(k == 1L) empty_bound <- "mu_R2" %in% names(attr(fit, "prior_list"))
  }
  log_posterior <- log_prior + logml
  expected <- exp(log_posterior - max(log_posterior))
  expected <- expected / sum(expected)
  set.seed(1)
  simulated <- replicate(4000, {
    lp <- log_prior + stats::rnorm(length(logml), logml, se_logml)
    w <- exp(lp - max(lp))
    w / sum(w)
  })
  se_expected <- apply(simulated, 1L, stats::sd)

  list(observed = observed, expected = expected, logml = logml, se_logml = se_logml, empty_bound = empty_bound,
       z = (observed - expected) / sqrt(se_observed^2 + se_expected^2))
}

test_that("a gated fit and bridge-sampled single models agree on all configurations under both gate actions", {

  results <- lapply(c(remove = "remove", redistribute = "redistribute"), R2_gate_action_cert_configurations)
  for(action in names(results)){
    expect_lt(max(abs(results[[action]]$z)), 4, label = paste0("largest standardized difference (", action, ")"))
  }
  # the actions agree on the full model (the last configuration), which
  # compiles to the same model under both, and differ where some but not all
  # terms are closed
  expect_identical(results$remove$logml[8], results$redistribute$logml[8])
  expect_gt(max(abs(results$remove$logml[2:7] - results$redistribute$logml[2:7])), 0.1)
  # the model without terms (the first configuration): "remove" binds the
  # budget as its empty configuration (the total and the shares drawn and
  # unused, proper, integrating to one), "redistribute" drops it; the
  # marginal likelihoods agree within their errors
  expect_true(results$remove$empty_bound)
  expect_false(results$redistribute$empty_bound)
  expect_false(identical(results$remove$logml[1], results$redistribute$logml[1]))
  expect_lt(abs(results$remove$logml[1] - results$redistribute$logml[1]) /
              sqrt(results$remove$se_logml[1]^2 + results$redistribute$se_logml[1]^2), 4,
            label = "standardized difference of the log marginal likelihoods of the model without terms")
})
