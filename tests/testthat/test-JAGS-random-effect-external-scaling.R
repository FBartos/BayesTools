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
# adds columns (a scalar source). 'random' replaces the random-effect prior
# (a block with SD parameters gets SD draws), and 'tau' (draws by rows) the
# draws of a row source.
.external_scaling_fit <- function(formula, sd_source = .external_scaling_row_source(),
                                  allocation = TRUE, fixed_terms = "x", n_draws = 6L,
                                  extra = NULL, extra_priors = list(), seed = 1L,
                                  random = NULL, tau = NULL){

  data <- .external_scaling_data()
  slopes <- intersect(c("x", "w"), all.vars(formula))
  fixed_priors <- c(list(intercept = prior("normal", list(0, 1))),
                    stats::setNames(rep(list(prior("normal", list(0, 1))), length(fixed_terms)), fixed_terms))
  own_sd <- !is.null(random)
  if(!own_sd){
    random <- if(allocation){
      prior_random(allocation = random_variance_allocation("split", "id", target = "sd_component",
        scale = "mean_variance", sd_source = sd_source))
    }else{
      prior_random(id = random_block(sd_source = sd_source))
    }
  }
  compiled <- JAGS_formula(formula, "mu", data, fixed_priors,
    formula_scale = stats::setNames(rep(list(TRUE), length(slopes)), slopes), prior_random = random)
  term <- compiled$formula_design$random_effects[[1L]]
  K <- term$n_columns

  set.seed(seed)
  draws <- matrix(stats::rnorm(n_draws * (1L + length(fixed_terms))), nrow = n_draws,
                  dimnames = list(NULL, paste0("mu_", c("intercept", fixed_terms))))
  if(own_sd){
    sd_names <- unique(term$sd_parameter_names)
    draws <- cbind(draws, matrix(stats::rgamma(n_draws * length(sd_names), 2), nrow = n_draws,
                                 dimnames = list(NULL, sd_names)))
  }else if(allocation){
    weights <- matrix(stats::rgamma(n_draws * K, 2), nrow = n_draws)
    weights <- weights / rowSums(weights)
    colnames(weights) <- paste0(term$sd_binding$allocations[[1L]]$weight_name, "[", seq_len(K), "]")
    draws <- cbind(draws, weights)
  }
  if(!own_sd && identical(sd_source$shape, "row")){
    draws <- cbind(draws, matrix(stats::rgamma(n_draws * nrow(data), 3, 6), nrow = n_draws,
      dimnames = list(NULL, paste0("tau[", seq_len(nrow(data)), "]"))))
    if(!is.null(tau)){
      draws[, paste0("tau[", seq_len(nrow(data)), "]")] <- tau
    }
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
       prior_list = prior_list, formula = formula, compiled = compiled)
}

# The fit of 'case' rebuilt from 'draws' (and the formula scale 'scale').
.external_scaling_refit <- function(case, draws = case$draws, scale = case$compiled$formula_scale){

  .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(draws)), case$prior_list,
    list(mu = case$compiled$formula_design), list(mu = scale))
}

# The original-scale correlation of the intercept and x of a two-column block
# from its fitted correlation and relative SDs (the issue's formula).
.external_scaling_hand <- function(case){

  k <- mean(case$data$x) / sd(case$data$x)
  weights <- .external_scaling_weights(case)
  si <- sqrt(weights[, 1L])
  sx <- sqrt(weights[, 2L])
  r <- case$R[, 2L, 1L]
  (r * si * sx - k * sx^2) / sqrt((si^2 - 2 * k * r * si * sx + k^2 * sx^2) * sx^2)
}

.external_scaling_refusal <- function(expr){

  tryCatch(expr, error = identity)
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

test_that("a positive row source cancels from correlation prior dependencies", {

  for(allocated in c(TRUE, FALSE)){
    case <- .external_scaling_fit(~ x + us(1 + x | id), allocation = allocated)
    primitive <- case$term$correlation$primitive_names
    owners <- function(scale){
      parsed <- hypothesis_parse("cor(1, x | id) > 0", case$fit, transform_scaled = scale)
      attr(parsed, "prior_parameters")[[1L]]
    }
    expect_identical(owners(FALSE), primitive)
    expect_setequal(owners(TRUE), c(primitive, if(allocated) "mu__xRE_ALLOCx_split__weight"))
  }
  unknown <- .external_scaling_fit(~ x + us(1 + x | id), sd_source = random_sd_source("tau", shape = "row"))
  expect_error(hypothesis_parse("cor(1, x | id) > 0", unknown$fit), "'tau'",
               class = "BayesTools_hypothesis_prior_unavailable")
})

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

test_that("a scalar source declared strictly positive converts without its draws", {

  formula <- ~ x + us(1 + x | id)
  M <- function(data) rbind(c(1, -mean(data$x) / sd(data$x)), c(0, 1 / sd(data$x)))
  column <- "mu__xREx__id_xRE_CORx_R[2,1]"
  tau <- cbind(tau = c(0.3, 0.6, 1.2, 0.8, 2, 0.5))
  half <- prior("normal", list(0, 1), list(0, Inf))
  scalar_case <- function(sd_source, tau_prior){
    case <- .external_scaling_fit(formula, sd_source = sd_source, allocation = FALSE,
      extra = tau, extra_priors = list(tau = tau_prior), seed = 6L)
    case$without <- .external_scaling_refit(case, case$draws[, colnames(case$draws) != "tau", drop = FALSE])
    case$expected <- vapply(seq_len(nrow(tau)), function(i){
      .external_scaling_expected(case$R[i, , ], c(1, 1), M(case$data))[2L, 1L]
    }, numeric(1))
    case
  }

  # by the declaration, or by a prior whose support excludes zero
  for(case in list(scalar_case(random_sd_source("tau", positive = TRUE), half),
                   scalar_case(random_sd_source("tau"), prior("normal", list(0, 1), list(0.1, Inf))))){
    expect_lt(max(abs(transform_scale_samples(case$without)[, column] - case$expected)), 1e-12)
    selection <- parameter_catalog_resolve(parameter_catalog(case$without), "(mu) cor(intercept,x)", namespace = "mu")
    expect_lt(max(abs(as.numeric(as.matrix(parameter_draws(case$without, selection))) - case$expected)), 1e-12)
    # a supplied zero contradicts the declaration, as for a row source
    contradicted <- case$draws
    contradicted[2L, "tau"] <- 0
    expect_s3_class(.external_scaling_refusal(transform_scale_samples(.external_scaling_refit(case, contradicted))),
                    "BayesTools_random_effect_allocation_out_of_support")
  }

  # a source that can be zero keeps reading its draws
  undeclared <- scalar_case(random_sd_source("tau"), half)
  refusal <- .external_scaling_refusal(transform_scale_samples(undeclared$without))
  expect_s3_class(refusal, "BayesTools_formula_transform_unavailable")
  expect_identical(refusal$reason, "random_effect_sd_unavailable")
  expect_identical(refusal$blocks, "id")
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
    grep("^mu__xREx__", colnames(case$draws), value = TRUE), scale, "mu", apply_modifiers = FALSE), error = identity)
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

test_that("a fit saved before the external-source structure refuses the original-scale quantities of the block", {

  # A fit saved by an earlier version stores no SD-leaf structure for a block
  # whose SDs come from an external SD source, and its stored catalog maps the
  # correlation one to one.
  case <- .external_scaling_fit(~ x + us(1 + x | id), n_draws = 4L, seed = 9L)
  scale <- case$compiled$formula_scale
  attr(scale, "random_effect_sd_leaves") <- NULL
  old <- .external_scaling_refit(case, scale = scale)
  expect_null(attr(attr(old, "formula_scale")$mu, "random_effect_sd_leaves"))
  original_catalog <- parameter_catalog(old)
  selection <- parameter_catalog_resolve(original_catalog, "(mu) cor(intercept,x)", namespace = "mu")
  expect_identical(selection$quantities$source_type, "one_to_one_transform")

  expect_refit <- function(expr){
    refusal <- .external_scaling_refusal(expr)
    expect_s3_class(refusal, "BayesTools_refit_required")
    expect_identical(refusal$parameter, "mu")
    expect_identical(refusal$blocks, "id")
    expect_identical(refusal$terms, c("intercept", "x"))
    expect_match(conditionMessage(refusal), "random-effect block 'id'", fixed = TRUE)
  }
  expect_refit(transform_scale_samples(old))
  expect_refit(parameter_draws(old, selection))
  expect_refit(parameter_prior_density(old, selection))
  expect_refit(JAGS_estimates_table(old, transform_scaled = TRUE))
  expect_refit(JAGS_estimates_table(old, transform_scaled = TRUE, random_effects_summary = "raw"))

  # the fitted scale, the fixed coefficients, and the allocation shares
  # (declared in fitted units) keep working
  fitted <- transform_scale_samples(old, formula_scale = list())
  expect_identical(unname(fitted[, "mu__xREx__id_xRE_CORx_R[2,1]"]), case$R[, 2L, 1L])
  fitted_selection <- parameter_catalog_resolve(parameter_catalog(old, transform_scaled = FALSE),
                                                "(mu) cor(intercept,x)", namespace = "mu")
  expect_identical(as.numeric(as.matrix(parameter_draws(old, fitted_selection))), case$R[, 2L, 1L])
  expect_no_error(JAGS_estimates_table(old, transform_scaled = FALSE))
  expect_no_error(JAGS_formula_coefficient_transform(old, "mu"))
  share <- parameter_catalog_resolve(original_catalog, "(mu) split: var_prop(x)", namespace = "mu")
  expect_identical(as.numeric(as.matrix(parameter_draws(old, share))),
                   unname(.external_scaling_weights(case)[, 2L]))

  # a fit that carries the structure is not affected
  hand <- .external_scaling_hand(case)
  expect_lt(max(abs(transform_scale_samples(case$fit)[, "mu__xREx__id_xRE_CORx_R[2,1]"] - hand)), 1e-12)
})

test_that("a table that excludes the block of a fit saved before the external-source structure keeps working", {

  case <- .external_scaling_fit(~ x + us(1 + x | id), n_draws = 4L, seed = 13L)
  other <- JAGS_formula(~ w, "log_tau", case$data,
    list(intercept = prior("normal", list(0, 1)), w = prior("normal", list(0, 1))),
    formula_scale = list(w = TRUE))
  set.seed(13L)
  draws <- cbind(case$draws, matrix(stats::rnorm(8L), nrow = 4L,
                                    dimnames = list(NULL, c("log_tau_intercept", "log_tau_w"))))
  two_formula_fit <- function(mu_scale){
    .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(draws)), c(case$prior_list, other$prior_list),
      list(mu = case$compiled$formula_design, log_tau = other$formula_design),
      list(mu = mu_scale, log_tau = other$formula_scale))
  }
  scale <- case$compiled$formula_scale
  attr(scale, "random_effect_sd_leaves") <- NULL
  old <- two_formula_fit(scale)
  current <- two_formula_fit(case$compiled$formula_scale)
  table <- function(fit, ...) JAGS_estimates_table(fit, transform_scaled = TRUE, ...)

  # a fixed-only and an other-formula table exclude the block
  for(mode in c("standard", "full", "raw")){
    for(selection in list(list(keep_parameters = "mu_x"), list(keep_formulas = "log_tau"))){
      expected <- as.data.frame(do.call(table, c(list(current, random_effects_summary = mode), selection)))
      expect_identical(as.data.frame(do.call(table, c(list(old, random_effects_summary = mode), selection))), expected)
    }
  }
  expect_identical(rownames(table(old, keep_parameters = "mu_x", random_effects_summary = "raw")),
                   rownames(table(old, keep_parameters = "mu_x", random_effects_summary = "none")))
  # a table that shows the block refuses it
  for(mode in c("standard", "full", "raw")){
    refusal <- .external_scaling_refusal(table(old, keep_formulas = "mu", random_effects_summary = mode))
    expect_s3_class(refusal, "BayesTools_refit_required")
    expect_identical(refusal$blocks, "id")
  }
})

test_that("the original-scale correlations of a row source that is not declared positive follow its draws", {

  row_source <- random_sd_source("tau", shape = "row")
  n_rows <- nrow(.external_scaling_data())
  tau <- matrix(rep(c(0.4, 0.9, 1.3), length.out = 4L * n_rows), nrow = 4L)
  tau[2L, ] <- 0
  case <- .external_scaling_fit(~ x + us(1 + x | id), sd_source = row_source, n_draws = 4L,
                                tau = tau, seed = 10L)
  hand <- .external_scaling_hand(case)
  original <- transform_scale_samples(case$fit)
  column <- "mu__xREx__id_xRE_CORx_R[2,1]"
  # a draw whose source is zero in every row has no correlation
  expect_true(is.na(original[2L, column]))
  expect_true(all(is.na(original[2L, grep("_xRE_CORx_(L|lkj_u)", colnames(original))])))
  expect_lt(max(abs(original[-2L, column] - hand[-2L])), 1e-12)
  selection <- parameter_catalog_resolve(parameter_catalog(case$fit), "(mu) cor(intercept,x)", namespace = "mu")
  expect_true(all(paste0("tau[", seq_len(n_rows), "]") %in% selection$quantities$extraction_key[[1L]]$dependencies))
  values <- as.numeric(as.matrix(parameter_draws(case$fit, selection)))
  expect_identical(values, unname(original[, column]))

  expect_row_refusal <- function(fit, reason){
    selection <- parameter_catalog_resolve(parameter_catalog(fit), "(mu) cor(intercept,x)", namespace = "mu")
    for(refusal in list(.external_scaling_refusal(transform_scale_samples(fit)),
                        .external_scaling_refusal(parameter_draws(fit, selection)))){
      expect_s3_class(refusal, "BayesTools_formula_transform_unavailable")
      expect_identical(refusal$reason, reason)
      expect_identical(refusal$blocks, "id")
      expect_identical(refusal$terms, c("intercept", "x"))
    }
  }
  # zero in some rows only: the correlation differs between rows
  partial <- case$draws
  partial[3L, "tau[5]"] <- 0
  expect_row_refusal(.external_scaling_refit(case, partial), "random_effect_correlation_row_dependent")
  # no draws of a source without a positivity declaration, or of some of its
  # rows only (one row monitored): the rows without draws may be zero
  unmonitored <- case$draws[, !startsWith(colnames(case$draws), "tau["), drop = FALSE]
  expect_row_refusal(.external_scaling_refit(case, unmonitored), "random_effect_sd_unavailable")
  one_row <- case$draws[, !colnames(case$draws) %in% paste0("tau[", 2:n_rows, "]"), drop = FALSE]
  one_row[, "tau[1]"] <- 0.7
  expect_row_refusal(.external_scaling_refit(case, one_row), "random_effect_sd_unavailable")
  # draws replayed without the rows (as prior draws, which carry no rows of a
  # deterministic source)
  refusal <- .external_scaling_refusal(parameter_draws(
    JAGS_with_draws(case$fit, coda::mcmc.list(coda::mcmc(unmonitored))), selection))
  expect_s3_class(refusal, "BayesTools_formula_transform_unavailable")
  expect_identical(refusal$reason, "random_effect_sd_unavailable")
  expect_identical(refusal$blocks, "id")
  # the fitted scale keeps the fitted correlations
  expect_identical(unname(transform_scale_samples(.external_scaling_refit(case, partial),
    formula_scale = list())[, column]), case$R[, 2L, 1L])

  # a source declared strictly positive is set to 1 without its draws, and
  # its draws, where present, must honour the declaration
  positive <- .external_scaling_fit(~ x + us(1 + x | id), n_draws = 4L, seed = 10L)
  positive_hand <- .external_scaling_hand(positive)
  no_rows <- positive$draws[, !startsWith(colnames(positive$draws), "tau["), drop = FALSE]
  without <- .external_scaling_refit(positive, no_rows)
  expect_lt(max(abs(transform_scale_samples(without)[, column] - positive_hand)), 1e-12)
  # the recipe of a fit with the rows reads them where present, never requires
  # them: draws replayed without the rows (prior draws) convert
  positive_selection <- parameter_catalog_resolve(parameter_catalog(positive$fit), "(mu) cor(intercept,x)", namespace = "mu")
  expect_true(all(paste0("tau[", seq_len(n_rows), "]") %in% positive_selection$quantities$extraction_key[[1L]]$dependencies))
  replayed <- JAGS_with_draws(positive$fit, coda::mcmc.list(coda::mcmc(no_rows)))
  expect_lt(max(abs(as.numeric(as.matrix(parameter_draws(replayed, positive_selection))) - positive_hand)), 1e-12)
  expect_lt(max(abs(as.numeric(as.matrix(parameter_draws(positive$fit, positive_selection,
    model_samples = no_rows))) - positive_hand)), 1e-12)
  contradicted <- positive$draws
  contradicted[1L, "tau[1]"] <- 0
  expect_s3_class(.external_scaling_refusal(transform_scale_samples(.external_scaling_refit(positive, contradicted))),
                  "BayesTools_random_effect_allocation_out_of_support")
})

test_that("the original-scale correlations of the columns a row-source block cannot represent are unavailable", {

  # centering x induces level-specific intercepts in us(1 + g:x | id), which
  # are not columns of the block
  formula <- ~ x + us(1 + g:x | id)
  attr(formula, "coding") <- "R"
  case <- .external_scaling_fit(formula, n_draws = 4L, seed = 11L)
  expect_identical(case$term$raw_column_names, c("(Intercept)", "ga:x", "gb:x", "gc:x"))

  refusal <- .external_scaling_refusal(transform_scale_samples(case$fit))
  expect_s3_class(refusal, "BayesTools_formula_transform_unavailable")
  expect_identical(refusal$reason, "original_scale_not_representable")
  expect_identical(refusal$blocks, "id")
  expect_identical(refusal$terms, "intercept")

  catalog <- parameter_catalog(case$fit)
  intercept <- parameter_catalog_resolve(catalog, "(mu) cor(intercept,g[a]:x)", namespace = "mu")
  refusal <- .external_scaling_refusal(parameter_draws(case$fit, intercept))
  expect_s3_class(refusal, "BayesTools_formula_transform_unavailable")
  expect_identical(refusal$reason, "original_scale_not_representable")
  expect_identical(refusal$blocks, "id")
  expect_null(parameter_prior_density(case$fit, intercept))
  # the slope-only correlations are rescalings of the fitted ones and keep
  # their values and prior law
  slopes <- parameter_catalog_resolve(catalog, "(mu) cor(g[a]:x,g[b]:x)", namespace = "mu")
  expect_lt(max(abs(as.numeric(as.matrix(parameter_draws(case$fit, slopes))) - case$R[, 3L, 2L])), 1e-12)
  expect_s3_class(parameter_prior_density(case$fit, slopes), "prior_linear_density")

  table <- JAGS_estimates_table(case$fit, transform_scaled = TRUE, return_samples = TRUE,
                                random_effects_summary = "full")
  expect_true(all(is.na(table[, "(mu) cor(intercept,g[a]:x)"])))
  expect_lt(max(abs(table[, "(mu) cor(g[a]:x,g[b]:x)"] - case$R[, 3L, 2L])), 1e-12)

  # the fitted scale keeps every correlation
  fitted <- parameter_catalog_resolve(parameter_catalog(case$fit, transform_scaled = FALSE),
                                      "(mu) cor(intercept,g[a]:x)", namespace = "mu")
  expect_identical(as.numeric(as.matrix(parameter_draws(case$fit, fitted))), case$R[, 2L, 1L])
})

test_that("the refusals of a random-effect block name the block and its terms", {

  formula <- ~ x + us(1 + x | id)
  sd_prior <- prior("normal", list(0, 1), list(0, Inf))
  own <- .external_scaling_fit(formula, n_draws = 3L, seed = 12L,
                               random = prior_random(id = random_block(sd = sd_prior)))
  scale <- attr(own$fit, "formula_scale")
  design <- attr(own$fit, "formula_design")
  expect_block <- function(refusal, reason, terms, class = "BayesTools_formula_transform_unavailable"){
    expect_s3_class(refusal, class)
    if(!is.null(reason)) expect_identical(refusal$reason, reason)
    expect_identical(refusal$blocks, "id")
    expect_identical(refusal$terms, terms)
  }

  # an SD column that combines columns of different multipliers
  twice <- sd_prior
  attr(twice, "multiply_by") <- 2
  multiplied <- .external_scaling_fit(formula, n_draws = 3L, seed = 12L,
    random = prior_random(id = random_block(sd = sd_prior, terms = list(intercept = twice))))
  expect_block(.external_scaling_refusal(transform_scale_samples(multiplied$fit)),
               "random_sd_multiplier", "intercept")
  # an incomplete block
  draws <- own$draws[, colnames(own$draws) != "mu__xREx__id_intercept", drop = FALSE]
  expect_block(.external_scaling_refusal(.bt_transform_scale_posterior(draws, scale, formula_design = design)),
               "random_effect_block_incomplete", "intercept")
  # a partial correlation matrix
  draws <- own$draws[, colnames(own$draws) != "mu__xREx__id_xRE_CORx_R[1,1]", drop = FALSE]
  expect_block(.external_scaling_refusal(.bt_transform_scale_posterior(draws, scale, formula_design = design)),
               "random_effect_block_incomplete", c("intercept", "x"))
  # a transformed SD beyond double precision
  draws <- own$draws
  draws[, "mu__xREx__id_intercept"] <- 1e160
  refusal <- .external_scaling_refusal(.bt_transform_scale_posterior(draws, scale, formula_design = design))
  expect_block(refusal, "nonfinite_transform", c("intercept", "x"))
  expect_identical(refusal$parameter, "mu")
  # the allocation coordinates of a row source
  row <- .external_scaling_fit(formula, n_draws = 3L, seed = 12L)
  draws <- row$draws[, !grepl("_xRE_ALLOCx_split__weight", colnames(row$draws)), drop = FALSE]
  expect_block(.external_scaling_refusal(.bt_transform_scale_posterior(draws, attr(row$fit, "formula_scale"),
                 formula_design = attr(row$fit, "formula_design"), prior_list = row$prior_list)),
               NULL, "intercept", class = "BayesTools_refit_monitoring")
})
