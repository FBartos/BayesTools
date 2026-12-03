skip_if_not_test_profile("unit")

# Random-coefficient blocks with a standardized predictor whose SDs come from an
# external SD source (random_sd_source()): a row-indexed source allocated over
# the block's columns, as a meta-analytic scale formula on the block compiles
# (RoBMA: brma.mv(random = ~ us(1 + x | id), scale = list(id = ~ z))), or a
# source bound to the block directly. Such a block has no SD draws; its
# original-scale correlations are those of M diag(s) R diag(s) M', which depend
# on the SDs only through their ratios.

.external_scaling_data <- function(){

  data.frame(
    x  = c(14, 17, 20, 23, 26, 13, 16, 19, 22, 25, 28, 12),
    w  = c(3.1, 0.4, 2.2, 1.9, 0.8, 2.6, 1.1, 3.3, 0.2, 2.9, 1.4, 0.6),
    g  = factor(rep(c("a", "b", "c"), 4L)),
    h  = factor(rep(c("u", "v"), each = 6L)),
    id = factor(rep(letters[1:4], each = 3L))
  )
}

.external_scaling_row_source <- function(){

  random_sd_source("tau", shape = "row", positive = TRUE)
}

# A hand-built fit of 'formula' (formula parameter "mu", block 'id') whose SDs
# come from 'sd_source', allocated over the block's columns ('allocation') or
# bound to the block directly; 'fixed_terms' are its fixed slopes, 'extra'
# adds columns (a scalar source).
.external_scaling_fit <- function(formula, sd_source = .external_scaling_row_source(),
                                  allocation = TRUE, fixed_terms = "x", n_draws = 6L,
                                  extra = NULL, extra_priors = list(), seed = 1L){

  data <- .external_scaling_data()
  slopes <- intersect(c("x", "w"), all.vars(formula))
  fixed_priors <- c(list(intercept = prior("normal", list(0, 1))),
                    stats::setNames(rep(list(prior("normal", list(0, 1))), length(fixed_terms)), fixed_terms))
  random <- if(allocation){
    prior_random(allocation = random_variance_allocation("split", "id", target = "sd_component",
      scale = "mean_variance", sd_source = sd_source))
  }else{
    prior_random(id = random_block(sd_source = sd_source))
  }
  compiled <- JAGS_formula(formula, "mu", data, fixed_priors,
    formula_scale = stats::setNames(rep(list(TRUE), length(slopes)), slopes), prior_random = random)
  term <- compiled$formula_design$random_effects[[1L]]
  K <- term$n_columns

  set.seed(seed)
  draws <- matrix(stats::rnorm(n_draws * (1L + length(fixed_terms))), nrow = n_draws,
                  dimnames = list(NULL, paste0("mu_", c("intercept", fixed_terms))))
  if(allocation){
    weights <- matrix(stats::rgamma(n_draws * K, 2), nrow = n_draws)
    weights <- weights / rowSums(weights)
    colnames(weights) <- paste0(term$sd_binding$allocations[[1L]]$weight_name, "[", seq_len(K), "]")
    draws <- cbind(draws, weights)
  }
  if(identical(sd_source$shape, "row")){
    draws <- cbind(draws, matrix(stats::rgamma(n_draws * nrow(data), 3, 6), nrow = n_draws,
      dimnames = list(NULL, paste0("tau[", seq_len(nrow(data)), "]"))))
  }
  layout <- .bt_lkj_layout(K)
  u <- matrix(stats::runif(n_draws * K * (K - 1L) / 2L, 0.05, 0.95), nrow = n_draws)
  R <- .bt_dnode_lkj_correlation(u, K = K, layout = layout)
  L <- R
  for(i in seq_len(n_draws)) L[i, , ] <- t(chol(R[i, , ]))
  R_names <- .random_sd_correlation_matrix_names("mu", "id", "_xRE_CORx_R", K)
  L_names <- .random_sd_correlation_matrix_names("mu", "id", "_xRE_CORx_L", K)
  correlation <- matrix(NA_real_, n_draws, 2L * K * K + ncol(u))
  colnames(correlation) <- c(as.vector(R_names), as.vector(L_names), .random_sd_lkj_primitive_names("mu", "id", K))
  correlation[, as.vector(R_names)] <- matrix(R, nrow = n_draws)
  correlation[, as.vector(L_names)] <- matrix(L, nrow = n_draws)
  correlation[, -seq_len(2L * K * K)] <- u
  n_groups <- nlevels(data$id)
  latent <- matrix(stats::rnorm(n_draws * n_groups * K), nrow = n_draws,
                   dimnames = list(NULL, as.vector(.bt_random_effect_latent_names(term, n_groups, K))))
  draws <- cbind(draws, correlation, latent, extra)

  prior_list <- c(compiled$prior_list, extra_priors)
  fit <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(draws)), prior_list,
    list(mu = compiled$formula_design), list(mu = compiled$formula_scale))
  list(fit = fit, draws = draws, data = data, term = term, R = R, L = L, K = K,
       prior_list = prior_list, formula = formula)
}

# The original-scale correlation matrix of M diag(s) R diag(s) M'.
.external_scaling_expected <- function(R, s, M){

  covariance <- M %*% diag(s, nrow = length(s)) %*% R %*% diag(s, nrow = length(s)) %*% t(M)
  covariance / tcrossprod(sqrt(diag(covariance)))
}

.external_scaling_R <- function(samples, K){

  R_names <- .random_sd_correlation_matrix_names("mu", "id", "_xRE_CORx_R", K)
  array(samples[, as.vector(R_names)], dim = c(nrow(samples), K, K))
}

.external_scaling_weights <- function(case){

  case$draws[, grep("_xRE_ALLOCx_split__weight\\[", colnames(case$draws)), drop = FALSE]
}

test_that("the original-scale correlation of a row-source block follows the issue's formula draw by draw", {

  for(coding in c("declared", "R")){
    formula <- ~ x + us(1 + x | id)
    if(identical(coding, "R")) attr(formula, "coding") <- "R"
    case <- .external_scaling_fit(formula)
    data <- case$data
    k <- mean(data$x) / sd(data$x)
    weights <- .external_scaling_weights(case)
    si <- sqrt(weights[, 1L])
    sx <- sqrt(weights[, 2L])
    r <- case$R[, 2L, 1L]
    hand <- (r * si * sx - k * sx^2) /
      sqrt((si^2 - 2 * k * r * si * sx + k^2 * sx^2) * sx^2)

    original <- transform_scale_samples(case$fit)
    fitted <- transform_scale_samples(case$fit, formula_scale = list())
    expect_lt(max(abs(original[, "mu__xREx__id_xRE_CORx_R[2,1]"] - hand)), 1e-12)
    expect_lt(max(abs(original[, "mu__xREx__id_xRE_CORx_R[1,2]"] - hand)), 1e-12)
    expect_identical(unname(fitted[, "mu__xREx__id_xRE_CORx_R[2,1]"]), r)
    # the Cholesky factor and the LKJ primitive are rewritten consistently
    expect_lt(max(abs(original[, "mu__xREx__id_xRE_CORx_L[2,1]"] - hand)), 1e-12)
    expect_lt(max(abs(original[, "mu__xREx__id_xRE_CORx_lkj_u[1]"] - (hand + 1) / 2)), 1e-12)
    # the allocation weights are the declared shares of the fitted block
    # variance on either scale
    expect_identical(original[, colnames(weights)], fitted[, colnames(weights)])
    expect_false(any(c("mu__xREx__id_intercept", "mu__xREx__id_x") %in% colnames(original)))

    for(transform_scaled in c(FALSE, TRUE)){
      catalog <- parameter_catalog(case$fit, transform_scaled = transform_scaled)
      selection <- parameter_catalog_resolve(catalog, "(mu) cor(intercept,x)", namespace = "mu")
      values <- as.numeric(as.matrix(parameter_draws(case$fit, selection)))
      expect_lt(max(abs(values - if(transform_scaled) hand else r)), 1e-12)
      expect_identical(selection$quantities$source_type,
                       if(transform_scaled) "composite" else "one_to_one_transform")
      share <- parameter_catalog_resolve(catalog, "(mu) split: var_prop(x)", namespace = "mu")
      expect_identical(as.numeric(as.matrix(parameter_draws(case$fit, share))), unname(weights[, 2L]))
      table <- JAGS_estimates_table(case$fit, transform_scaled = transform_scaled, return_samples = TRUE)
      expect_lt(max(abs(table[, "(mu) cor(intercept,x)"] - if(transform_scaled) hand else r)), 1e-12)
    }
  }
})

test_that("the original-scale correlations of a three-column row-source block are those of the block map", {

  for(coding in c("declared", "R")){
    formula <- ~ x + w + us(1 + x + w | id)
    if(identical(coding, "R")) attr(formula, "coding") <- "R"
    case <- .external_scaling_fit(formula, fixed_terms = c("x", "w"), seed = 2L)
    data <- case$data
    M <- rbind(c(1, -mean(data$x) / sd(data$x), -mean(data$w) / sd(data$w)),
               c(0, 1 / sd(data$x), 0),
               c(0, 0, 1 / sd(data$w)))
    weights <- .external_scaling_weights(case)
    original <- .external_scaling_R(transform_scale_samples(case$fit), 3L)
    for(i in seq_len(nrow(weights))){
      expected <- .external_scaling_expected(case$R[i, , ], sqrt(weights[i, ]), M)
      expect_lt(max(abs(original[i, , ] - expected)), 1e-12)
    }
  }
})

test_that("a row-source block with an R-coded factor converts the correlations of its scaled slope", {

  formula <- ~ x + us(1 + g + x | id)
  attr(formula, "coding") <- "R"
  case <- .external_scaling_fit(formula, seed = 3L)
  data <- case$data
  expect_identical(case$term$raw_column_names, c("(Intercept)", "gb", "gc", "x"))
  M <- diag(4L)
  M[1L, 4L] <- -mean(data$x) / sd(data$x)
  M[4L, 4L] <- 1 / sd(data$x)
  weights <- .external_scaling_weights(case)
  original <- .external_scaling_R(transform_scale_samples(case$fit), 4L)
  for(i in seq_len(nrow(weights))){
    expected <- .external_scaling_expected(case$R[i, , ], sqrt(weights[i, ]), M)
    expect_lt(max(abs(original[i, , ] - expected)), 1e-12)
  }
  # the level columns keep their fitted correlations with each other
  expect_lt(max(abs(original[, 2L, 3L] - case$R[, 2L, 3L])), 1e-12)
})

test_that("the original-scale quantities of a row-source block reproduce its linear predictor", {

  formula <- ~ x + us(1 + x | id)
  case <- .external_scaling_fit(formula, seed = 4L)
  data <- case$data
  draws <- case$draws
  K <- case$K
  conditional <- JAGS_evaluate_formula(case$fit, formula, parameter = "mu", data = data,
    prior_list = case$prior_list, formula_target = "conditional", fitted_rows = seq_len(nrow(data)))
  expect_identical(dim(conditional), c(nrow(data), nrow(draws)))

  original <- transform_scale_samples(case$fit)
  M <- rbind(c(1, -mean(data$x) / sd(data$x)), c(0, 1 / sd(data$x)))
  Z <- cbind(1, data$x)
  Z_fitted <- cbind(1, (data$x - mean(data$x)) / sd(data$x))
  weights <- .external_scaling_weights(case)
  latent <- .bt_random_effect_latent_names(case$term, nlevels(data$id), K)
  R_original <- .external_scaling_R(original, K)
  for(i in seq_len(nrow(draws))){
    tau <- draws[i, paste0("tau[", seq_len(nrow(data)), "]")]
    s <- sqrt(K * weights[i, ])
    z <- matrix(draws[i, as.vector(latent)], ncol = K)
    for(row in seq_len(nrow(data))){
      # the fitted random effects of the row's group, mapped to the original scale
      u <- tau[row] * s * (case$L[i, , ] %*% z[as.integer(data$id[row]), ])
      predictor <- original[i, "mu_intercept"] + original[i, "mu_x"] * data$x[row] +
        sum(Z[row, ] * (M %*% u))
      expect_lt(abs(predictor - conditional[row, i]), 1e-10)
      # the reported original-scale correlation and the relative original-scale
      # SDs give the row's random-effect variance of the fitted model
      s_original <- sqrt(diag(M %*% diag(s) %*% case$R[i, , ] %*% diag(s) %*% t(M)))
      variance_original <- tau[row]^2 * drop(t(Z[row, ] * s_original) %*% R_original[i, , ] %*% (Z[row, ] * s_original))
      variance_fitted <- tau[row]^2 * drop(t(Z_fitted[row, ] * s) %*% case$R[i, , ] %*% (Z_fitted[row, ] * s))
      expect_lt(abs(variance_original - variance_fitted), 1e-10 * variance_fitted)
    }
  }
})

test_that("blocks bound directly to an external SD source convert their correlations with the common SD", {

  formula <- ~ x + us(1 + x | id)
  M <- function(data) rbind(c(1, -mean(data$x) / sd(data$x)), c(0, 1 / sd(data$x)))
  direct_row <- .external_scaling_fit(formula, allocation = FALSE, seed = 5L)
  original <- .external_scaling_R(transform_scale_samples(direct_row$fit), 2L)
  for(i in seq_len(dim(original)[1L])){
    expect_lt(max(abs(original[i, , ] - .external_scaling_expected(direct_row$R[i, , ], c(1, 1), M(direct_row$data)))), 1e-12)
  }

  tau <- cbind(tau = c(0.3, 0, 1.2, 0.8, 2, 0.5))
  direct_scalar <- .external_scaling_fit(formula, sd_source = random_sd_source("tau"), allocation = FALSE,
    extra = tau, extra_priors = list(tau = prior("normal", list(0, 1), list(0, Inf))), seed = 6L)
  original <- transform_scale_samples(direct_scalar$fit)
  R_original <- .external_scaling_R(original, 2L)
  for(i in seq_len(nrow(tau))[tau[, 1L] > 0]){
    expect_lt(max(abs(R_original[i, , ] - .external_scaling_expected(direct_scalar$R[i, , ], c(1, 1), M(direct_scalar$data)))), 1e-12)
  }
  # the source itself is a model parameter and keeps its draws; a draw with a
  # zero SD has no correlation, as on the fitted scale
  expect_identical(unname(original[, "tau"]), unname(tau[, 1L]))
  expect_true(is.na(R_original[2L, 2L, 1L]))
  selection <- parameter_catalog_resolve(parameter_catalog(direct_scalar$fit), "(mu) cor(intercept,x)", namespace = "mu")
  expect_identical(as.numeric(as.matrix(parameter_draws(direct_scalar$fit, selection))), unname(R_original[, 2L, 1L]))
})

test_that("only the blocks with an external SD source are marked in the formula-scale structure", {

  data <- .external_scaling_data()
  data$id2 <- factor(rep(c("p", "q", "r"), 4L))
  compiled <- JAGS_formula(~ x + us(1 + x | id) + diag(1 + x | id2), "mu", data,
    list(intercept = prior("normal", list(0, 1)), x = prior("normal", list(0, 1))),
    formula_scale = list(x = TRUE), prior_random = prior_random(
      allocation = random_variance_allocation("split", "id", target = "sd_component",
        scale = "mean_variance", sd_source = .external_scaling_row_source()),
      id2 = random_block(sd = prior("normal", list(0, 1), list(0, Inf)))))
  leaves <- attr(compiled$formula_scale, "random_effect_sd_leaves")
  expect_true(isTRUE(leaves[["__xREx__id"]]$external_sd))
  expect_null(leaves[["__xREx__id2"]]$external_sd)
  expect_identical(leaves[["__xREx__id2"]], compiled$formula_design$random_effects[[2L]]$sd_leaves)
  # a fit whose only block has an external SD source carries the structure
  case <- .external_scaling_fit(~ x + us(1 + x | id))
  expect_true(isTRUE(attr(attr(case$fit, "formula_scale")$mu, "random_effect_sd_leaves")[["__xREx__id"]]$external_sd))
})

test_that("a row-source block that cannot be converted is refused with the block named", {

  formula <- ~ x + us(1 + g:h + g:x | id)
  attr(formula, "coding") <- "R"
  case <- .external_scaling_fit(formula, n_draws = 2L, seed = 7L)
  refusal <- tryCatch(transform_scale_samples(case$fit), error = identity)
  expect_s3_class(refusal, "BayesTools_formula_transform_unavailable")
  expect_identical(refusal$reason, "original_scale_not_identified")
  expect_identical(refusal$parameter, "mu")
  expect_identical(refusal$blocks, "id")
  expect_identical(refusal$terms, c("intercept", "g:h"))
  expect_match(conditionMessage(refusal), "random-effect block 'id'", fixed = TRUE)
  # the fitted scale keeps the block's correlations
  expect_no_error(transform_scale_samples(case$fit, formula_scale = list()))

  # samples without the fitted design of the block cannot relate its SDs
  case <- .external_scaling_fit(~ x + us(1 + x | id), n_draws = 2L)
  scale <- attr(case$fit, "formula_scale")$mu
  refusal <- tryCatch(.apply_random_sd_unscale(case$draws,
    grep("^mu__xREx__", colnames(case$draws), value = TRUE), scale, "mu"), error = identity)
  expect_s3_class(refusal, "BayesTools_formula_transform_unavailable")
  expect_identical(refusal$reason, "random_effect_design_unavailable")
  expect_identical(refusal$blocks, "id")
  expect_identical(refusal$terms, c("intercept", "x"))
})

test_that("the refusal of a linearly dependent block names the block and its dependent terms", {

  # issue #148, section 2
  data <- .external_scaling_data()
  formula <- ~ x + diag(1 + g:h + g:x | id)
  attr(formula, "coding") <- "R"
  compiled <- JAGS_formula(formula, "mu", data,
    list(intercept = prior("normal", list(0, 1)), x = prior("normal", list(0, 1))),
    formula_scale = list(x = TRUE), prior_random = prior_random(
      id = random_block(sd = prior("normal", list(0, 1), list(0, Inf)))))
  sd_names <- unique(compiled$formula_design$random_effects[[1L]]$sd_parameter_names)
  set.seed(8L)
  draws <- cbind(mu_intercept = stats::rnorm(3L), mu_x = stats::rnorm(3L),
                 matrix(stats::rgamma(3L * length(sd_names), 2), 3L, dimnames = list(NULL, sd_names)))
  fit <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(draws)), compiled$prior_list,
    list(mu = compiled$formula_design), list(mu = compiled$formula_scale))

  expect_no_error(JAGS_formula_coefficient_transform(fit, "mu"))
  refusal <- tryCatch(transform_scale_samples(fit), error = identity)
  expect_s3_class(refusal, "BayesTools_formula_transform_unavailable")
  expect_identical(refusal$reason, "original_scale_not_identified")
  expect_identical(refusal$parameter, "mu")
  expect_identical(refusal$blocks, "id")
  expect_identical(refusal$terms, c("intercept", "g:h"))
  expect_match(conditionMessage(refusal),
    "Cannot transform the random-effect block 'id' of formula parameter 'mu' to the original predictor scale: its terms 'intercept', 'g:h' are linearly dependent",
    fixed = TRUE)
  expect_no_match(conditionMessage(refusal), "fitted formula terms", fixed = TRUE)
})
