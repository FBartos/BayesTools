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
#   contributions of JAGS_predict_formula() on both predictor scales, and the
#   effects of LKJ, allocated, gated and multiplied blocks equal the monitored
#   nodes combined directly (latent effects, SDs, Cholesky factors, allocation
#   weights, gates, multipliers); the blocks without one coefficient vector per
#   group are refused.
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
skip_if_missing_fits(c(group_effects_fixture_fits, "fit_dnode_ar1", "fit_dnode_row_source",
                       "fit_R2_random_treatment"))

# The effects and contributions of these fits are of order 1 (below 50 in
# absolute value), in the units of the linear predictor; an absolute error of
# 1e-12 is a few thousand ulps there. Exact zeros are compared exactly.

test_that("group effects times the block design are the block contributions of fitted models", {

  differences <- c()
  nonzero_at_zero <- c()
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
        differences[paste(name, block, scale)] <- max(abs(reconstructed - contribution))
        # where a closed gate makes the contribution an exact zero
        zero <- contribution == 0
        if(any(reconstructed[zero] != 0)){
          nonzero_at_zero <- c(nonzero_at_zero, paste(name, block, scale))
        }
      }
    }
  }
  expect_gt(length(differences), 40L)
  expect_identical(names(differences)[differences > 1e-12], character())
  expect_identical(nonzero_at_zero, c())
})

# The effects of a block from its monitored nodes, as the model syntax combines
# them: coefficient [i, j] = SD[j] * sum_k L[j, k] * Z[i, k] for the latent
# effects Z (groups x columns), the column SDs and the Cholesky factor L of the
# correlation (the identity for a diagonal block). 'sd' is a draws x columns
# matrix.
group_effects_from_nodes <- function(posterior, stem, n_groups, sd){
  n_columns <- ncol(sd)
  z <- function(i, k) posterior[, sprintf("%s_xRE_Zx[%d,%d]", stem, i, k)]
  cholesky <- function(j, k){
    name <- sprintf("%s_xRE_CORx_L[%d,%d]", stem, j, k)
    if(name %in% colnames(posterior)) posterior[, name] else as.numeric(j == k)
  }
  out <- array(0, dim = c(n_groups, n_columns, nrow(posterior)))
  for(i in seq_len(n_groups)){
    for(j in seq_len(n_columns)){
      combination <- 0
      for(k in seq_len(n_columns)){
        combination <- combination + cholesky(j, k) * z(i, k)
      }
      out[i, j, ] <- sd[, j] * combination
    }
  }
  out
}

# Original-scale effects of a block with an intercept and the standardized
# predictor x: u0 + u1 (x - m) / s = (u0 - u1 m / s) + (u1 / s) x.
group_effects_unscale_x <- function(effects, columns, scale_x){
  out <- effects
  x <- match("x", columns)
  out[, x, ] <- effects[, x, ] / scale_x$sd
  out[, 1L, ] <- effects[, 1L, ] - out[, x, ] * scale_x$mean
  out
}

test_that("group effects of fitted models are the monitored nodes combined directly", {

  read_fit <- function(name) readRDS(file.path(temp_fits_dir, paste0(name, ".RDS")))
  posterior_of <- function(fit) as.matrix(BayesTools:::.fit_to_posterior(fit))
  check_block <- function(fit, block, sd, scale_x = NULL){
    posterior <- posterior_of(fit)
    stem <- paste0("mu__xREx__", block)
    effects <- JAGS_formula_group_effects(fit, "mu", block = block, scale = "fitted")
    target <- group_effects_from_nodes(posterior, stem, dim(effects)[1L], sd)
    expect_identical(dim(effects), dim(target))
    expect_lt(max(abs(effects - target)), 1e-12)
    if(!is.null(scale_x)){
      original <- JAGS_formula_group_effects(fit, "mu", block = block)
      expect_lt(max(abs(original - group_effects_unscale_x(target, dimnames(effects)[[2L]], scale_x))), 1e-12)
    }
    invisible(effects)
  }

  # LKJ blocks: the monitored SDs and Cholesky factors (K = 3 and K = 2)
  lkj <- read_fit("fit_dnode_lkj")
  lkj_posterior <- posterior_of(lkj)
  lkj_scale_x <- attr(lkj, "formula_scale")$mu$mu_x
  check_block(lkj, "g", lkj_posterior[, paste0("mu__xREx__g_", c("intercept", "x", "z"))], lkj_scale_x)
  check_block(lkj, "s", lkj_posterior[, paste0("mu__xREx__s_", c("intercept", "x"))], lkj_scale_x)

  # a gated total-variance allocation: g takes the first weight, split into
  # its SD components by the child weights; d the second weight and its gate
  allocated <- read_fit("fit_dnode_allocation")
  allocated_posterior <- posterior_of(allocated)
  allocation_sd <- allocated_posterior[, "mu__xRE_ALLOCx_tot__allocation_sd"]
  weight <- function(name, i) allocated_posterior[, sprintf("mu__xRE_ALLOCx_%s__weight[%d]", name, i)]
  component_g <- allocation_sd * sqrt(weight("tot", 1L))
  check_block(allocated, "g",
              cbind(component_g * sqrt(2 * weight("gc", 1L)), component_g * sqrt(2 * weight("gc", 2L))),
              attr(allocated, "formula_scale")$mu$mu_x)
  gate_d <- allocated_posterior[, "mu__xRE_ALLOCx_tot__include_d_indicator"]
  effects_d <- check_block(allocated, "d", cbind(allocation_sd * gate_d * sqrt(weight("tot", 2L))))
  expect_true(any(gate_d == 0) && any(gate_d == 1))
  expect_identical(c(effects_d[, , gate_d == 0]), numeric(sum(gate_d == 0) * dim(effects_d)[1L]))

  # an LKJ block whose SDs are multiplied by 'sigma' (multiply_by)
  multiplied <- read_fit("fit_R2_random_treatment")
  multiplied_posterior <- posterior_of(multiplied)
  check_block(multiplied, "g",
              multiplied_posterior[, "sigma"] *
                multiplied_posterior[, paste0("mu__xREx__g_", c("intercept", "x", "f[1]", "f[2]"))])

  # a gate-only allocation over a correlated block with a standardized slope:
  # a closed gate makes the effects exact zeros on both scales
  gated <- read_fit("fit_re_summary_allocated")
  gated_posterior <- posterior_of(gated)
  gate_s <- gated_posterior[, "mu__xRE_ALLOCx_s_gate__include_s_indicator"]
  component_s <- gated_posterior[, "mu__xRE_ALLOCx_s_gate__allocation_sd"] * gate_s
  split_s <- function(i) sqrt(2 * gated_posterior[, sprintf("mu__xRE_ALLOCx_s_split__weight[%d]", i)])
  check_block(gated, "s", cbind(component_s * split_s(1L), component_s * split_s(2L)),
              attr(gated, "formula_scale")$mu$mu_x)
  expect_true(any(gate_s == 0) && any(gate_s == 1))
  for(scale in c("fitted", "original")){
    effects_s <- JAGS_formula_group_effects(gated, "mu", block = "s", scale = scale)
    expect_identical(c(effects_s[, , gate_s == 0]), numeric(sum(gate_s == 0) * prod(dim(effects_s)[1:2])))
  }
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
