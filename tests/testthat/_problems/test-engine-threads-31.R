# Extracted from test-engine-threads.R:31

# setup ------------------------------------------------------------------------
library(testthat)
test_env <- simulate_test_env(package = "BayesTools", path = "..")
attach(test_env, warn.conflicts = FALSE)

# test -------------------------------------------------------------------------
model <- latent_model(latent_case("negbinomial"))
fit <- function(cores) {
    bt_fit(model, samplers = list(gaussian = bt_gaussian_sampler(model, shape = "shape")), chains = 3L, sample = 100L, burnin = 50L, adapt = 50L,
           seed = 3L, cores = cores)
  }
