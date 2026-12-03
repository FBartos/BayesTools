skip_if_not_test_profile("fixture")

# R-squared budgets that own the random effects of their formula
# (R/priors-R2-random.R): the compiled SD arithmetic of the cached fits of
# test-00-model-fits.R. The effective SDs that JAGS monitored
# ('<stem>_xRE_STDx') must equal, draw by draw, the SDs computed here from the
# budget's monitored coordinates and the second moments of the block's design
# columns, derived from the raw data (not from the moments the budget stored).

source(testthat::test_path("common-functions.R"))
skip_if_missing_fits(c("fit_R2_random_treatment", "fit_R2_random_orthonormal"))

test_that("the fitted effective SDs of an unbalanced factor block follow from the budget coordinates", {

  for(model_name in c("fit_R2_random_treatment", "fit_R2_random_orthonormal")){
    fit <- readRDS(file.path(temp_fits_dir, paste0(model_name, ".RDS")))
    inputs <- attr(fit, "R2_random_inputs", exact = TRUE)
    data <- inputs$data
    # the design columns of the block (intercept, x, f) from the raw data
    x_scaled <- (data$x - mean(data$x)) / stats::sd(data$x)
    factor_columns <- switch(inputs$coding,
      treatment   = (outer(as.integer(data$f), seq_len(3), "==") * 1)[, -1],
      orthonormal = {
        helmert <- stats::contr.helmert(3)
        sweep(helmert, 2, sqrt(colSums(helmert^2)), "/")[as.integer(data$f), ]
      })

    posterior <- as.matrix(BayesTools:::.fit_to_posterior(fit))
    # the SD of each column: sigma sqrt(W phi_t (1 - lambda_t) / m_t), with m_t
    # summed over the columns of the term (the units are x, f, random_intercept)
    W <- posterior[, "mu_R2"] / (1 - posterior[, "mu_R2"])
    eta <- posterior[, paste0("prior_par_eta_mu_R2_allocation[", 1:3, "]")]
    phi <- eta / rowSums(eta)
    variance <- cbind(phi[, 3], phi[, 1] * (1 - posterior[, "mu_R2_fixed_share_x"]),
                      phi[, 2] * (1 - posterior[, "mu_R2_fixed_share_f"]))
    m <- c(1, mean(x_scaled^2), sum(colMeans(factor_columns^2)))
    child <- c(1, 2, 3, 3)
    expected <- posterior[, "sigma"] * sqrt(W * sweep(variance[, child], 2, m[child], "/"))
    effective <- posterior[, paste0("mu__xREx__g_xRE_STDx[", 1:4, "]")]
    expect_equal(unname(effective), unname(expected), tolerance = 1e-12, info = inputs$coding)
  }
})
