skip_if_not_test_profile("fixture")

# ============================================================================ #
# TEST FILE: Original-scale correlations of a fitted external-source block
# ============================================================================ #
#
# PURPOSE:
#   A correlated block with a standardized slope whose SDs are allocated from
#   a row-indexed external SD source has no SD draws. Its original-scale
#   correlations, read from the raw transform and from the catalog, must be
#   those of the block covariance M diag(s) R diag(s) M' computed here from
#   the fitted correlation draws and the relative SDs of the allocation.
#
# MODELS/FIXTURES:
#   - fit_dnode_row_source_us from test-00-model-fits.R
#
# TAGS: @fixture, @JAGS, @random-effects, @scaling
# ============================================================================ #

source(testthat::test_path("common-functions.R"))

test_that("the original-scale correlation of a fitted row-source block is that of its covariance", {

  skip_if_not_installed("rjags")
  skip_if_missing_fits("fit_dnode_row_source_us")
  fit <- readRDS(file.path(temp_fits_dir, "fit_dnode_row_source_us.RDS"))

  fitted <- transform_scale_samples(fit, formula_scale = list())
  original <- transform_scale_samples(fit)
  x <- attr(fit, "formula_design")$mu$source_data$x
  M <- rbind(c(1, -mean(x) / sd(x)), c(0, 1 / sd(x)))
  R_names <- paste0("mu__xREx__g_xRE_CORx_R[", c(1L, 2L, 1L, 2L), ",", c(1L, 1L, 2L, 2L), "]")
  weights <- fitted[, paste0("mu__xRE_ALLOCx_sc__weight[", 1:2, "]")]
  # the SDs of the columns are tau[i] * sqrt(2 * w): the row factor and the
  # common sqrt(2) cancel from the correlation
  expected <- vapply(seq_len(nrow(fitted)), function(i){
    s <- diag(sqrt(weights[i, ]))
    covariance <- M %*% s %*% matrix(fitted[i, R_names], 2L, 2L) %*% s %*% t(M)
    covariance[2L, 1L] / sqrt(covariance[1L, 1L] * covariance[2L, 2L])
  }, numeric(1))
  expect_lt(max(abs(original[, "mu__xREx__g_xRE_CORx_R[2,1]"] - expected)), 1e-12)
  expect_lt(max(abs(original[, "mu__xREx__g_xRE_CORx_L[2,1]"] - expected)), 1e-12)
  # the conversion is material for this design
  expect_gt(max(abs(expected - fitted[, "mu__xREx__g_xRE_CORx_R[2,1]"])), 0.1)

  for(transform_scaled in c(FALSE, TRUE)){
    catalog <- parameter_catalog(fit, transform_scaled = transform_scaled)
    selection <- parameter_catalog_resolve(catalog, "(mu) cor(intercept,x)", namespace = "mu")
    values <- as.numeric(as.matrix(parameter_draws(fit, selection)))
    reference <- if(transform_scaled) expected else unname(fitted[, "mu__xREx__g_xRE_CORx_R[2,1]"])
    expect_lt(max(abs(values - reference)), 1e-12)
    table <- JAGS_estimates_table(fit, transform_scaled = transform_scaled, return_samples = TRUE,
                                  random_effects_summary = "full")
    expect_lt(max(abs(table[, "(mu) cor(intercept,x)"] - reference)), 1e-12)
  }

  # a directional Bayes factor replays the prior, whose draws carry no rows of
  # the declared-positive source monitored in the fit
  hypothesis <- hypothesis_BF(fit, "(mu) cor(intercept,x) < -0.5", transform_scaled = TRUE,
                              n_samples = 300L, seed = 1L, include_probabilities = TRUE)
  expect_lt(abs(hypothesis$posterior_prob_alt - mean(expected < -0.5)), 1e-12)
  expect_gt(hypothesis$BF, 0)
  expect_lt(hypothesis$BF, Inf)
})
