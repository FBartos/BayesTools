skip_if_not_test_profile("certification")
skip_if_not_installed("rjags")

# Statements on one linear combination of the levels of a factor term that an
# R-squared budget owns (R/hypothesis-model-R2.R) take their prior probability
# from the exact law of the budget term restricted to the combination. Two
# designs whose laws take tens of seconds each (budgets with several terms):
# the interaction of two treatment-coded factors, and a mean-difference factor
# beside a random intercept that the budget also owns.
#
# The references are prior probabilities from 160,000 draws of the JAGS prior
# of the same models (their generated JAGS syntax with the likelihood
# removed, the data of the fits, sampled with rjags 5-5 and JAGS 5.0.2 from
# seed 4277, 2026-12-04), with their Monte Carlo standard errors (effective
# sample size of the indicator). A prior probability of the exact law has a
# numerical error below 1e-6 and is compared within four standard errors of
# the reference; one from prior draws (n_samples = 2) could not be.

.R2_levels_certification_references <- list(
  interaction = c(p = 0.3259313, se = 1.166516e-03),  # f:g[f=b, g=v] - f:g[f=c, g=v] > 0.35
  random      = c(p = 0.3445313, se = 1.188038e-03)   # f[b] - f[c] > 0.35
)
.R2_levels_certification_data <- function(){
  set.seed(11)
  data <- data.frame(x = stats::rnorm(60), f = factor(rep(c("a", "b", "c"), 20)),
                     g = factor(rep(c("u", "v", "w"), each = 20)), grp = factor(rep(1:6, 10)))
  data$y <- 0.3 * data$x + 0.6 * (data$f == "b") + stats::rnorm(60)
  data
}
.R2_levels_certification_fit <- function(budget, formula, random = NULL){
  data <- .R2_levels_certification_data()
  JAGS_fit(
    model_syntax = "model{ for(i in 1:N){ y[i] ~ dnorm(mu[i], 1 / pow(sigma, 2)) } }",
    data = list(y = data$y, N = nrow(data)), prior_list = list(sigma = prior("invgamma", list(1, 1))),
    formula_list = list(mu = formula), formula_data_list = list(mu = data),
    formula_prior_list = list(mu = list(intercept = prior("normal", list(0, 5)), R2 = budget)),
    formula_random_prior_list = if(!is.null(random)) list(mu = random),
    chains = 1, adapt = 100, burnin = 200, sample = 1000, seed = 3, silent = TRUE)
}
.R2_levels_certification_draws <- function(fit, aliases){
  catalog <- parameter_catalog(fit, apply_modifiers = FALSE)
  vapply(aliases, function(alias){
    as.numeric(as.matrix(parameter_draws(fit, parameter_catalog_resolve(catalog, alias = alias))))
  }, numeric(nrow(as.matrix(BayesTools:::.fit_to_posterior(fit)))))
}


test_that("a contrast of the cells of a budget interaction is tested on its exact law", {

  fit <- .R2_levels_certification_fit(prior_R2(model = R2_model(contrast = "treatment")), ~ x + f * g)
  statement <- "f:g[f=b, g=v] - f:g[f=c, g=v] > 0.35"
  result    <- hypothesis_BF(fit, statement, n_samples = 2, seed = 1, include_probabilities = TRUE,
                             apply_modifiers = FALSE)
  reference <- .R2_levels_certification_references$interaction
  expect_lt(abs(result$prior_prob_alt - reference[["p"]]), 4 * reference[["se"]])
  draws <- .R2_levels_certification_draws(fit, c("f:g[f=b, g=v]", "f:g[f=c, g=v]"))
  expect_identical(result$posterior_prob_alt, mean(draws[, 1L] - draws[, 2L] > 0.35))
})

test_that("a contrast of factor levels of a budget that owns a random intercept is tested on its exact law", {

  fit <- .R2_levels_certification_fit(prior_R2(random = R2_random(), model = R2_model(contrast = "meandif")),
                                      ~ x + f + (1 | grp), random = prior_random())
  statement <- "f[b] - f[c] > 0.35"
  result    <- hypothesis_BF(fit, statement, n_samples = 2, seed = 1, include_probabilities = TRUE,
                             apply_modifiers = FALSE)
  reference <- .R2_levels_certification_references$random
  expect_lt(abs(result$prior_prob_alt - reference[["p"]]), 4 * reference[["se"]])
  draws <- .R2_levels_certification_draws(fit, c("f[b]", "f[c]"))
  expect_identical(result$posterior_prob_alt, mean(draws[, "f[b]"] - draws[, "f[c]"] > 0.35))
})
