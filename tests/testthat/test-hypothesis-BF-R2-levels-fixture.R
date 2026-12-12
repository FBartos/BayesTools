skip_if_not_test_profile("fixture")

# The stored JAGS reference probabilities use the declared coefficients.

# Statements on several levels of a factor term that an R-squared budget owns
# (R/hypothesis-model-R2.R) on the cached fits of test-00-model-fits.R: the
# inclusion event of a gated budget, a budget that splits the factor between
# fixed effects and random slopes, and independent references at nonzero
# thresholds. The synthetic checks are in test-hypothesis-BF-R2-levels.R.
#
# The references are prior probabilities from 160,000 draws of the JAGS prior
# of the models of 'fit_R2_levels_treatment' and 'fit_R2_levels_gated' (their
# generated JAGS syntax with the likelihood removed, sampled with rjags 5-5 and
# JAGS 5.0.2 from seed 4277; review of 2026-12-04), with their Monte Carlo
# standard errors (the draws are independent; gated: the effective sample
# size of the indicator). A prior probability of the exact law of a
# combination has a numerical error below 1e-6 and is compared within four
# standard errors of the reference; one from the package's prior draws within
# four standard errors of the difference of the two independent estimates.

source(testthat::test_path("common-functions.R"))
skip_if_missing_fits(c("fit_R2_levels_treatment", "fit_R2_levels_gated", "fit_R2_random_treatment"))

.R2_levels_fixture_references <- list(
  treatment_contrast  = c(p = 0.3975375,  se = 1.2234721e-03),  # f[b] - f[c] > 0.35
  treatment_reference = c(p = 0.3699875,  se = 1.2070024e-03),  # f[b] - f[a] > 0.35
  treatment_joint     = c(p = 0.11426875, se = 7.9534349e-04),  # f[b] > f[c] & f[c] > 0.1
  gated_averaged      = c(p = 0.24368125, se = 1.0732564e-03),  # f[b] > f[c], conditional = FALSE
  gated_joint         = c(p = 0.54300625, se = 1.2453680e-03)   # f[b] >= f[c] & f[c] >= 0, conditional = FALSE
)
.R2_levels_fixture_draws <- function(fit, levels){
  catalog <- parameter_catalog(fit, apply_modifiers = FALSE)
  vapply(levels, function(level){
    selection <- parameter_catalog_resolve(catalog, alias = paste0("f[", level, "]"))
    as.numeric(as.matrix(parameter_draws(fit, selection)))
  }, numeric(nrow(as.matrix(BayesTools:::.fit_to_posterior(fit)))))
}
.R2_levels_fixture_odds <- function(p) p / (1 - p)


test_that("the prior probabilities of contrasts of treatment levels agree with independent JAGS references", {

  fit   <- readRDS(file.path(temp_fits_dir, "fit_R2_levels_treatment.RDS"))
  draws <- .R2_levels_fixture_draws(fit, c("b", "c"))
  references <- .R2_levels_fixture_references

  # the exact law of the contrast of the two unbalanced levels
  contrast <- hypothesis_BF(fit, apply_modifiers = FALSE, "f[b] - f[c] > 0.35", include_probabilities = TRUE)
  reference <- references$treatment_contrast
  expect_lt(abs(contrast$prior_prob_alt - reference[["p"]]), 4 * reference[["se"]])
  expect_identical(contrast$posterior_prob_alt, mean(draws[, "b"] - draws[, "c"] > 0.35))
  # its sign: central symmetry, although the levels have different scales
  sign <- hypothesis_BF(fit, apply_modifiers = FALSE, "f[b] > f[c]", include_probabilities = TRUE)
  expect_equal(sign$prior_prob_alt, 0.5, tolerance = 1e-6)
  expect_equal(attr(sign, "raw_BF"), .R2_levels_fixture_odds(mean(draws[, "b"] > draws[, "c"])), tolerance = 1e-6)

  # a contrast with the reference level, which is fixed at zero
  level <- hypothesis_BF(fit, apply_modifiers = FALSE, "f[b] - f[a] > 0.35", include_probabilities = TRUE)
  reference <- references$treatment_reference
  expect_lt(abs(level$prior_prob_alt - reference[["p"]]), 4 * reference[["se"]])
  expect_identical(attr(level, "raw_log_BF"), attr(hypothesis_BF(fit, apply_modifiers = FALSE, "f[b] > 0.35"), "raw_log_BF"))

  # a joint region, from the package's prior draws
  n     <- 75000
  joint <- hypothesis_BF(fit, apply_modifiers = FALSE, "f[b] > f[c] & f[c] > 0.1", n_samples = n, seed = 1, include_probabilities = TRUE)
  reference <- references$treatment_joint
  se <- sqrt(reference[["se"]]^2 + reference[["p"]] * (1 - reference[["p"]]) / n)
  expect_lt(abs(joint$prior_prob_alt - reference[["p"]]), 4 * se)
  expect_identical(joint$posterior_prob_alt, mean(draws[, "b"] > draws[, "c"] & draws[, "c"] > 0.1))
})

test_that("contrasts of levels of a gated budget factor are tested within the inclusion of the factor", {

  fit    <- readRDS(file.path(temp_fits_dir, "fit_R2_levels_gated.RDS"))
  draws  <- .R2_levels_fixture_draws(fit, c("b", "c"))
  states <- parameter_gate_states(fit, parameter_catalog_resolve(parameter_catalog(fit, apply_modifiers = FALSE), alias = "f[b]"))
  open   <- states$event
  expect_true(any(open) && !all(open))

  # within the inclusion event: the continuous part of the law is centrally
  # symmetric
  conditional <- hypothesis_BF(fit, apply_modifiers = FALSE, "f[b] > f[c]", include_probabilities = TRUE)
  expect_equal(conditional$prior_prob_alt, 0.5, tolerance = 1e-6)
  expect_equal(attr(conditional, "raw_BF"),
               .R2_levels_fixture_odds(mean(draws[open, "b"] > draws[open, "c"])), tolerance = 1e-6)
  expect_identical(attr(conditional, "footnotes"), paste0(
    "f: conditional on its inclusion (posterior probability ", format(round(mean(open), 3), nsmall = 3), ")."
  ))

  # the model-averaged statement: the closed term (both levels zero) is in
  # the complement, with its prior mass
  closed <- states$prior_atoms$mass
  expect_length(closed, 1L)
  averaged <- hypothesis_BF(fit, apply_modifiers = FALSE, "f[b] > f[c]", conditional = FALSE, include_probabilities = TRUE)
  expect_equal(averaged$prior_prob_alt, (1 - closed) / 2, tolerance = 1e-6)
  reference <- .R2_levels_fixture_references$gated_averaged
  expect_lt(abs(averaged$prior_prob_alt - reference[["p"]]), 4 * reference[["se"]])
  expect_equal(attr(averaged, "raw_BF"),
               .R2_levels_fixture_odds(mean(draws[, "b"] > draws[, "c"])) / .R2_levels_fixture_odds((1 - closed) / 2),
               tolerance = 1e-6)
  expect_null(attr(averaged, "footnotes"))

  # a joint region within the event uses the open draws
  joint <- hypothesis_BF(fit, apply_modifiers = FALSE, "f[b] > f[c] & f[c] > 0", seed = 1, include_probabilities = TRUE)
  expect_identical(joint$posterior_prob_alt, mean(draws[open, "b"] > draws[open, "c"] & draws[open, "c"] > 0))
  expect_identical(attr(joint, "footnotes"), attr(conditional, "footnotes"))

  # the model-averaged joint region with an inclusive boundary holds the closed
  # term (all levels zero) with its prior mass, from the package's prior draws
  n     <- 75000
  joint <- hypothesis_BF(fit, apply_modifiers = FALSE, "f[b] >= f[c] & f[c] >= 0", conditional = FALSE, n_samples = n, seed = 223,
                         include_probabilities = TRUE)
  reference <- .R2_levels_fixture_references$gated_joint
  se <- sqrt(reference[["se"]]^2 + reference[["p"]] * (1 - reference[["p"]]) / n)
  expect_lt(abs(joint$prior_prob_alt - reference[["p"]]), 4 * se)
  expect_gt(joint$prior_prob_alt, closed)
  expect_identical(joint$posterior_prob_alt, mean(draws[, "b"] >= draws[, "c"] & draws[, "c"] >= 0))

  # the lines under the table name the quantity as the statement writes it
  lines <- attr(hypothesis_BF(fit, apply_modifiers = FALSE, c("x > 0", "(mu) x > 0.1", "f[b] > 0")), "footnotes")
  expect_identical(sub(" \\(posterior probability [01]\\.[0-9]{3}\\)\\.$", "", lines), c(
    "x: conditional on its inclusion", "(mu) x: conditional on its inclusion",
    "f[b]: conditional on its inclusion"
  ))
})

test_that("a factor split between fixed effects and random slopes retains symmetric projections", {

  fit <- readRDS(file.path(temp_fits_dir, "fit_R2_random_treatment.RDS"))
  draws <- .R2_levels_fixture_draws(fit, c("b", "c"))
  for(statement in c("f[b] > 0", "f[b] > f[c]")){
    result <- hypothesis_BF(fit, apply_modifiers = FALSE, statement, include_probabilities = TRUE)
    expect_equal(result$prior_prob_alt, 0.5)
  }
  contrast <- hypothesis_BF(fit, apply_modifiers = FALSE, "f[b] - f[c] > 0.35", include_probabilities = TRUE)
  expect_identical(contrast$posterior_prob_alt, mean(draws[, "b"] - draws[, "c"] > 0.35))
  # Independent draws of the projected direction, signal, fraction of
  # the factor among the three units, and its fixed share.
  set.seed(4277)
  n <- 160000L
  f <- attr(fit, "R2_random_inputs")$data$f
  scale <- sqrt(1 / mean(f == "b") + 1 / mean(f == "c"))
  r <- stats::runif(n)
  signal <- r / (1 - r) * stats::rbeta(n, 1, 2) * stats::rbeta(n, 2, 2)
  p <- mean(scale * sqrt(signal) * cos(2 * pi * stats::runif(n)) > 0.35)
  expect_lt(abs(contrast$prior_prob_alt - p), 4 * sqrt(p * (1 - p) / n))
  # the levels are one factor: a joint region is evaluated on their draws
  joint <- hypothesis_BF(fit, apply_modifiers = FALSE, "f[b] > f[c] & f[c] > 0", n_samples = 2000, seed = 1, include_probabilities = TRUE)
  expect_identical(joint$posterior_prob_alt, mean(draws[, "b"] > draws[, "c"] & draws[, "c"] > 0))
})
