skip_if_not_test_profile("fixture")
source(testthat::test_path("common-functions.R"))

# ============================================================================ #
# TEST FILE: JAGS Formula - group-level effects of fitted models
# ============================================================================ #
#
# PURPOSE:
#   On the cached fits with sampled random-effect blocks (identity, diagonal
#   and LKJ-correlated blocks, factor slopes, variance allocation, SD
#   multipliers, mean-centered sampling), the group effects of every block
#   times its design (JAGS_formula_design_matrix()) are the block
#   contributions of JAGS_predict_formula() on both predictor scales; the
#   blocks without one coefficient vector per group are refused.
# ============================================================================ #

group_effects_fixture_fits <- c(
  "fit_dnode_allocation", "fit_dnode_allocation_external", "fit_dnode_linear_predictor",
  "fit_dnode_lkj", "fit_dnode_mean_centered", "fit_formula_draws_scaled_random",
  "fit_label_allocation", "fit_label_random_factor_slope", "fit_label_random_intercept",
  "fit_label_random_slope", "fit_label_random_slope_only", "fit_lkj_diagonal_K2",
  "fit_lkj_diagonal_K3", "fit_lkj_factor_unit", "fit_random_factor_slope",
  "fit_random_factor_slope2", "fit_random_factor_slope3", "fit_random_intercept",
  "fit_random_slope", "fit_re_summary_allocated", "fit_re_summary_mixture_sd",
  "fit_re_summary_point_components"
)
skip_if_missing_fits(c(group_effects_fixture_fits, "fit_dnode_ar1", "fit_dnode_row_source"))

test_that("group effects times the block design are the block contributions of fitted models", {

  differences <- c()
  for(name in group_effects_fixture_fits){
    fit <- readRDS(file.path(temp_fits_dir, paste0(name, ".RDS")))
    for(random_term in attr(fit, "formula_design")$mu$random_effects){
      block <- random_term$block_name
      if(identical(random_term$structure, "ar1")) next
      contribution <- JAGS_predict_formula(
        fit, "mu", formula_target = "conditional", blocks = block, components = TRUE
      )$random
      groups <- random_term$group_labels[random_term$group_map]
      # a scaled slope without an intercept has no original-scale effects
      scales <- if(identical(name, "fit_label_random_slope_only")) "fitted" else c("fitted", "original")
      for(scale in scales){
        effects <- JAGS_formula_group_effects(fit, "mu", block = block, scale = scale)
        design <- JAGS_formula_design_matrix(fit, "mu", block = block, scale = scale)
        expect_identical(dimnames(effects)[[2L]], colnames(design))
        rows <- match(groups, dimnames(effects)[[1L]])
        reconstructed <- matrix(0, nrow = nrow(design), ncol = dim(effects)[3L])
        for(column in seq_len(ncol(design))){
          reconstructed <- reconstructed + design[, column] * effects[rows, column, ]
        }
        differences[paste(name, block, scale)] <-
          max(abs(reconstructed - contribution)) / max(1, abs(contribution))
      }
    }
  }
  expect_gt(length(differences), 40L)
  expect_identical(names(differences)[differences > 1e-12], character())
})

test_that("group effects of fitted models refuse structured blocks, row sources and unrepresentable scales", {

  structured <- tryCatch(
    JAGS_formula_group_effects(readRDS(file.path(temp_fits_dir, "fit_dnode_ar1.RDS")), "mu", block = "s"),
    error = function(e) e
  )
  expect_s3_class(structured, "BayesTools_group_effects_unavailable")
  expect_identical(structured$reason, "structured_block")
  expect_identical(structured$structure, "ar1")

  row_source <- tryCatch(
    JAGS_formula_group_effects(readRDS(file.path(temp_fits_dir, "fit_dnode_row_source.RDS")), "mu", block = "g"),
    error = function(e) e
  )
  expect_s3_class(row_source, "BayesTools_group_effects_unavailable")
  expect_identical(row_source$reason, "row_indexed_sd_source")

  slope_only <- readRDS(file.path(temp_fits_dir, "fit_label_random_slope_only.RDS"))
  expect_error(
    JAGS_formula_group_effects(slope_only, "mu", block = "g"),
    class = "BayesTools_formula_transform_unavailable"
  )
})
