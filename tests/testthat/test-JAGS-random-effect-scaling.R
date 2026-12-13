skip_if_not_test_profile("unit")
source(testthat::test_path("common-functions.R"))

make_random_scale_table_fit <- function(formula_result, posterior){

  fit <- structure(
    list(
      mcmc = coda::mcmc.list(coda::mcmc(posterior)),
      sample = nrow(posterior),
      monitor = colnames(posterior)
    ),
    class = "BayesTools_fit"
  )
  attr(fit, "prior_list") <- formula_result$prior_list
  attr(fit, "formula_design") <- list(mu = formula_result$formula_design)
  attr(fit, "formula_scale") <- list(mu = formula_result$formula_scale)

  attach_test_parameter_map(fit)
}

test_that("unscaled samples omit only internal latent and group coefficients", {


  formula_result <- JAGS_formula(
    ~ 1 + x + us(1 + x | id), "mu",
    data.frame(x = c(1, 2, 3, 4), id = factor(c("a", "a", "b", "b"))),
    prior_list = list(
      intercept = prior("normal", list(0, 1)),
      x = prior_spike_and_slab(
        prior("normal", list(0, 1)),
        prior_inclusion = prior("beta", list(2, 2))
      )
    ),
    prior_random = prior_random(id = random_block(
      sd = prior("gamma", list(2, 2)),
      cor = prior_lkj(eta = 1, include_primitives = TRUE),
      monitor = random_monitor(latent = TRUE, coefficients = TRUE,
                               correlation = TRUE)
    ))
  )
  random_term <- formula_result$formula_design$random_effects[[1L]]
  internal_names <- c("mu__xREx__id_xRE_Zx[1,1]",
                      "mu__xREx__id_xRE_COEFx[1,1]")
  retained_names <- c("mu_x_inclusion", "mu_intercept",
                      random_term$sd_parameter_names,
                      random_term$correlation$primitive_names,
                      "mu_x", "mu_x_indicator")
  posterior_names <- c(internal_names[1L], retained_names,
                       internal_names[2L])
  posterior <- matrix(
    c(.1, .2, .3, .4, .5, .6, .7, .8, .9,
      1, 1.1, 1.2, 1.3, 1.4, 1.5, .2, .4, .6,
      0, 2, 0, 0, 1, 0, .1, .22, .36),
    nrow = 3L, dimnames = list(NULL, posterior_names)
  )
  fit <- make_random_scale_table_fit(formula_result, posterior)
  attr(fit, "formula_scale") <- NULL
  original_fit <- serialize(fit, NULL)
  expected <- matrix(
    c(.4, .5, .6, .7, .8, .9, 1, 1.1, 1.2,
      1.3, 1.4, 1.5, .2, .4, .6, 0, 2, 0, 0, 1, 0),
    nrow = 3L, dimnames = list(NULL, retained_names)
  )

  coordinates <- parameter_coordinates(fit)
  retained_rows <- match(retained_names, coordinates$coordinate_name)
  expect_true(any(coordinates$internal[retained_rows]))
  for(formula_scale in list(NULL, list())){
    samples <- transform_scale_samples(fit, formula_scale)
    expect_true(is.matrix(samples))
    expect_true(is.numeric(samples))
    expect_identical(dim(samples), c(3L, 7L))
    expect_identical(colnames(samples), retained_names)
    expect_identical(samples, expected)
  }
  expect_identical(serialize(fit, NULL), original_fit)
})

test_that("removing every random coordinate retains a zero-column matrix", {


  formula_result <- JAGS_formula(
    ~ 1 + diag(1 | id), "mu", data.frame(id = factor(c("a", "a", "b", "b"))),
    prior_list = list(intercept = prior("point", list(0))),
    prior_random = prior_random(id = random_block(
      sd = prior("point", list(1)),
      monitor = random_monitor(latent = TRUE, coefficients = TRUE,
                               correlation = FALSE)
    ))
  )
  posterior <- matrix(c(1, 2, 3, 1, 2, 3), nrow = 3L,
                      dimnames = list(NULL, c("mu__xREx__id_xRE_Zx[1,1]",
                                             "mu__xREx__id_xRE_COEFx[1,1]")))
  fit <- make_random_scale_table_fit(formula_result, posterior)
  original_fit <- serialize(fit, NULL)
  samples <- transform_scale_samples(fit, formula_scale = list())

  expect_true(is.matrix(samples))
  expect_true(is.numeric(samples))
  expect_identical(dim(samples), c(3L, 0L))
  expect_identical(samples, matrix(numeric(), nrow = 3L, ncol = 0L,
                                  dimnames = list(NULL, character())))
  expect_identical(serialize(fit, NULL), original_fit)
})

test_that("JAGS_estimates_table suppresses fixed warnings for random-only scaled slopes", {


  df <- data.frame(
    x = c(1, 2, 3, 4),
    id = factor(c("a", "a", "b", "b"))
  )
  formula_result <- JAGS_formula(
    formula = ~ 1 + diag(0 + x | id),
    parameter = "mu",
    data = df,
    prior_list = list(intercept = prior("normal", list(0, 1))),
    formula_scale = list(x = TRUE),
    prior_random = prior_random(
      id = random_block(
        sd = prior("gamma", list(2, 2)),
        monitor = random_monitor(
          latent = FALSE,
          coefficients = FALSE,
          correlation = FALSE
        )
      )
    )
  )
  posterior <- matrix(
    rep(c(0, 2), 3),
    nrow = 3,
    byrow = TRUE,
    dimnames = list(NULL, c("mu_intercept", "mu__xREx__id_x"))
  )
  fit <- make_random_scale_table_fit(formula_result, posterior)

  samples <- expect_silent(JAGS_estimates_table(
    fit,
    transform_scaled = TRUE,
    random_effects_summary = "standard",
    remove_diagnostics = TRUE,
    return_samples = TRUE
  ))

  expect_equal(
    unname(samples[, "(mu) sd(x)"]),
    rep(2 / formula_result$formula_scale$mu_x$sd, nrow(samples)),
    tolerance = 1e-12
  )
})

test_that("JAGS_estimates_table suppresses fixed warnings for homogeneous random-only slopes", {


  df <- data.frame(
    x = c(1, 2, 3, 4),
    id = factor(c("a", "a", "b", "b"))
  )
  formula_result <- JAGS_formula(
    formula = ~ 1 + id(0 + x | id),
    parameter = "mu",
    data = df,
    prior_list = list(intercept = prior("normal", list(0, 1))),
    formula_scale = list(x = TRUE),
    prior_random = prior_random(
      id = random_block(
        sd = prior("gamma", list(2, 2)),
        monitor = random_monitor(
          latent = FALSE,
          coefficients = FALSE,
          correlation = FALSE
        )
      )
    )
  )
  random_term <- formula_result$formula_design$random_effects[[1]]
  posterior <- matrix(
    rep(c(0, 2), 3),
    nrow = 3,
    byrow = TRUE,
    dimnames = list(NULL, c("mu_intercept", random_term$sd_parameter_names))
  )
  fit <- make_random_scale_table_fit(formula_result, posterior)

  samples <- expect_silent(JAGS_estimates_table(
    fit,
    transform_scaled = TRUE,
    random_effects_summary = "standard",
    remove_diagnostics = TRUE,
    return_samples = TRUE
  ))

  expect_equal(
    unname(samples[, "(mu) sd"]),
    rep(2 / formula_result$formula_scale$mu_x$sd, nrow(samples)),
    tolerance = 1e-12
  )
})

test_that("JAGS_estimates_table treats sd as a valid random-only predictor name", {


  df <- data.frame(
    sd = c(1, 2, 3, 4),
    id = factor(c("a", "a", "b", "b"))
  )
  formula_result <- JAGS_formula(
    formula = ~ 1 + diag(0 + sd | id),
    parameter = "mu",
    data = df,
    prior_list = list(intercept = prior("normal", list(0, 1))),
    formula_scale = list(sd = TRUE),
    prior_random = prior_random(
      id = random_block(
        sd = prior("gamma", list(2, 2)),
        monitor = random_monitor(
          latent = FALSE,
          coefficients = FALSE,
          correlation = FALSE
        )
      )
    )
  )
  random_term <- formula_result$formula_design$random_effects[[1]]
  posterior <- matrix(
    rep(c(0, 2), 3),
    nrow = 3,
    byrow = TRUE,
    dimnames = list(NULL, c("mu_intercept", random_term$sd_parameter_names))
  )
  fit <- make_random_scale_table_fit(formula_result, posterior)

  samples <- expect_silent(JAGS_estimates_table(
    fit,
    transform_scaled = TRUE,
    random_effects_summary = "standard",
    remove_diagnostics = TRUE,
    return_samples = TRUE
  ))

  expect_equal(
    unname(samples[, "(mu) sd(sd)"]),
    rep(2 / formula_result$formula_scale$mu_sd$sd, nrow(samples)),
    tolerance = 1e-12
  )
})

test_that("JAGS_estimates_table still warns about genuinely unused scale entries", {


  df <- data.frame(
    x = c(1, 2, 3, 4),
    id = factor(c("a", "a", "b", "b"))
  )
  formula_result <- JAGS_formula(
    formula = ~ 1 + diag(0 + x | id),
    parameter = "mu",
    data = df,
    prior_list = list(intercept = prior("normal", list(0, 1))),
    formula_scale = list(x = TRUE),
    prior_random = prior_random(
      id = random_block(
        sd = prior("gamma", list(2, 2)),
        monitor = random_monitor(
          latent = FALSE,
          coefficients = FALSE,
          correlation = FALSE
        )
      )
    )
  )
  formula_result$formula_scale$mu_z <- list(mean = 0, sd = 1)
  random_term <- formula_result$formula_design$random_effects[[1]]
  posterior <- matrix(
    rep(c(0, 2), 3),
    nrow = 3,
    byrow = TRUE,
    dimnames = list(NULL, c("mu_intercept", random_term$sd_parameter_names))
  )
  fit <- make_random_scale_table_fit(formula_result, posterior)

  warnings <- character()
  samples <- withCallingHandlers(
    JAGS_estimates_table(
      fit,
      transform_scaled = TRUE,
      random_effects_summary = "standard",
      remove_diagnostics = TRUE,
      return_samples = TRUE
    ),
    warning = function(w){
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )

  expect_length(warnings, 1L)
  expect_match(warnings, "mu_z", fixed = TRUE)
  expect_false(grepl("mu_x", warnings, fixed = TRUE))
  expect_equal(
    unname(samples[, "(mu) sd(x)"]),
    rep(2 / formula_result$formula_scale$mu_x$sd, nrow(samples)),
    tolerance = 1e-12
  )
})

test_that("JAGS_estimates_table unscales diagonal random intercept-slope blocks without correlations", {


  df <- data.frame(
    x = c(1, 2, 3, 4),
    id = factor(c("a", "a", "b", "b"))
  )
  formula_result <- JAGS_formula(
    formula = ~ 1 + diag(1 + x | id),
    parameter = "mu",
    data = df,
    prior_list = list(intercept = prior("normal", list(0, 1))),
    formula_scale = list(x = TRUE),
    prior_random = prior_random(
      id = random_block(
        sd = prior("gamma", list(2, 2)),
        monitor = random_monitor(
          latent = FALSE,
          coefficients = FALSE,
          correlation = FALSE
        )
      )
    )
  )
  random_term <- formula_result$formula_design$random_effects[[1]]
  posterior <- matrix(
    rep(c(0, 1, 2), 3),
    nrow = 3,
    byrow = TRUE,
    dimnames = list(
      NULL,
      c("mu_intercept", random_term$sd_parameter_names)
    )
  )
  fit <- make_random_scale_table_fit(formula_result, posterior)

  samples <- expect_silent(JAGS_estimates_table(
    fit,
    transform_scaled = TRUE,
    random_effects_summary = "standard",
    remove_diagnostics = TRUE,
    return_samples = TRUE
  ))

  scale_info <- formula_result$formula_scale$mu_x
  expected_intercept_sd <- sqrt(1^2 + (scale_info$mean / scale_info$sd)^2 * 2^2)
  expected_slope_sd <- 2 / scale_info$sd

  expect_equal(
    unname(samples[, "(mu) sd(intercept)"]),
    rep(expected_intercept_sd, nrow(samples)),
    tolerance = 1e-12
  )
  expect_equal(
    unname(samples[, "(mu) sd(x)"]),
    rep(expected_slope_sd, nrow(samples)),
    tolerance = 1e-12
  )
})

test_that("exchangeable factor random slopes unscale with their scaled interactions", {


  df <- data.frame(
    x = c(1, 2, 3, 4, 5, 6),
    g = factor(c("u", "v", "w", "u", "v", "w")),
    id = factor(c("a", "a", "a", "b", "b", "b"))
  )
  formula_result <- JAGS_formula(
    formula = ~ 1 + diag(1 + g * x | id),
    parameter = "mu",
    data = df,
    prior_list = list(intercept = prior("normal", list(0, 1))),
    formula_scale = list(x = TRUE),
    prior_random = prior_random(
      id = random_block(
        sd = prior("gamma", list(2, 2)),
        contrasts = c(g = "meandif"),
        monitor = random_monitor(
          latent = FALSE,
          coefficients = FALSE,
          correlation = FALSE
        )
      )
    )
  )
  random_term <- formula_result$formula_design$random_effects[[1]]
  # The mean-difference term g and its interaction g:x are each one
  # exchangeable unit with one SD.
  expect_identical(
    unname(random_term$sd_leaves$leaf_terms),
    c("intercept", "g", "x", "g__xXx__x")
  )
  fitted_sd <- c(1, 2, 4, 5)
  posterior <- matrix(
    rep(c(0, fitted_sd), 3),
    nrow = 3,
    byrow = TRUE,
    dimnames = list(
      NULL,
      c("mu_intercept", unique(random_term$sd_parameter_names))
    )
  )
  fit <- make_random_scale_table_fit(formula_result, posterior)

  samples <- expect_silent(JAGS_estimates_table(
    fit,
    transform_scaled = TRUE,
    random_effects_summary = "standard",
    remove_diagnostics = TRUE,
    return_samples = TRUE
  ))

  # Diagonal block: original-scale SDs combine each coefficient with its
  # scaled interaction through the unscaling coefficients -m/s and 1/s; every
  # column of the unit g has the same variance weights, so its SD is certified.
  scale_info <- formula_result$formula_scale$mu_x
  ratio <- scale_info$mean / scale_info$sd
  expected <- c(
    "(mu) sd(intercept)" = sqrt(1^2 + ratio^2 * 4^2),
    "(mu) sd(g)"         = sqrt(2^2 + ratio^2 * 5^2),
    "(mu) sd(x)"         = 4 / scale_info$sd,
    "(mu) sd(g:x)"       = 5 / scale_info$sd
  )
  for(row in names(expected)){
    expect_equal(
      unname(samples[, row]),
      rep(expected[[row]], nrow(samples)),
      tolerance = 1e-12,
      info = row
    )
  }
})

test_that("JAGS_estimates_table keeps fixed and random scaled slope transforms together", {


  df <- data.frame(
    x = c(1, 2, 3, 4),
    id = factor(c("a", "a", "b", "b"))
  )
  formula_result <- JAGS_formula(
    formula = ~ 1 + x + diag(0 + x | id),
    parameter = "mu",
    data = df,
    prior_list = list(
      intercept = prior("normal", list(0, 1)),
      x = prior("normal", list(0, 1))
    ),
    formula_scale = list(x = TRUE),
    prior_random = prior_random(
      id = random_block(
        sd = prior("gamma", list(2, 2)),
        monitor = random_monitor(
          latent = FALSE,
          coefficients = FALSE,
          correlation = FALSE
        )
      )
    )
  )
  random_term <- formula_result$formula_design$random_effects[[1]]
  posterior <- matrix(
    rep(c(10, 4, 2), 3),
    nrow = 3,
    byrow = TRUE,
    dimnames = list(
      NULL,
      c("mu_intercept", "mu_x", random_term$sd_parameter_names)
    )
  )
  fit <- make_random_scale_table_fit(formula_result, posterior)

  samples <- expect_silent(JAGS_estimates_table(
    fit,
    transform_scaled = TRUE,
    random_effects_summary = "standard",
    remove_diagnostics = TRUE,
    return_samples = TRUE
  ))

  scale_info <- formula_result$formula_scale$mu_x
  expect_equal(
    unname(samples[, "(mu) intercept"]),
    rep(10 - scale_info$mean / scale_info$sd * 4, nrow(samples)),
    tolerance = 1e-12
  )
  expect_equal(
    unname(samples[, "(mu) x"]),
    rep(4 / scale_info$sd, nrow(samples)),
    tolerance = 1e-12
  )
  expect_equal(
    unname(samples[, "(mu) sd(x)"]),
    rep(2 / scale_info$sd, nrow(samples)),
    tolerance = 1e-12
  )
})

test_that("original-scale accessors exclude internal random coordinates", {


  df <- data.frame(
    x = c(1, 2, 3, 4),
    id = factor(c("a", "a", "b", "b"))
  )
  formula_result <- JAGS_formula(
    formula = ~ 1 + x + diag(1 + x | id),
    parameter = "mu",
    data = df,
    prior_list = list(
      intercept = prior("normal", list(0, 1)),
      x = prior("normal", list(0, 1))
    ),
    formula_scale = list(x = TRUE),
    prior_random = prior_random(
      id = random_block(
        sd = prior("gamma", list(2, 2)),
        monitor = random_monitor(
          latent = TRUE,
          coefficients = TRUE,
          correlation = FALSE
        )
      )
    )
  )
  random_term <- formula_result$formula_design$random_effects[[1]]
  internal_names <- c(
    "mu__xREx__id_xRE_Zx[1,1]",
    "mu__xREx__id_xRE_COEFx[1,1]"
  )
  posterior_names <- c(
    "mu_intercept",
    "mu_x",
    random_term$sd_parameter_names,
    internal_names
  )
  posterior <- matrix(
    rep(seq_along(posterior_names), each = 3L),
    nrow = 3L,
    dimnames = list(NULL, posterior_names)
  )
  fit <- make_random_scale_table_fit(formula_result, posterior)

  transformed_fit <- transform_scale_samples(fit)
  expect_false(any(internal_names %in% colnames(transformed_fit)))
  expect_true(all(c("mu_intercept", "mu_x") %in% colnames(transformed_fit)))

  transformed_matrix <- BayesTools:::.bt_transform_scale_posterior(
    posterior,
    list(mu = formula_result$formula_scale)
  )
  expect_false(any(internal_names %in% colnames(transformed_matrix)))

  raw_fitted <- JAGS_estimates_table(
    fit,
    transform_scaled = FALSE,
    random_effects_summary = "raw",
    remove_diagnostics = TRUE,
    return_samples = TRUE
  )
  expect_true(any(grepl("z\\(", colnames(raw_fitted))))
  expect_true(any(grepl("coef\\(", colnames(raw_fitted))))

  raw_original <- JAGS_estimates_table(
    fit,
    transform_scaled = TRUE,
    random_effects_summary = "raw",
    remove_diagnostics = TRUE,
    return_samples = TRUE
  )
  expect_false(any(grepl("z\\(", colnames(raw_original))))
  expect_false(any(grepl("coef\\(", colnames(raw_original))))
})

.undefined_correlation_table_fit <- function(source_sd, source_rho){

  df <- data.frame(
    x = c(4, 5, 6, 8),
    id = factor(c("a", "a", "b", "b"))
  )
  formula_result <- JAGS_formula(
    formula = ~ 1 + x + random(1 + x | id, name = "id", covariance = "us"),
    parameter = "mu",
    data = df,
    prior_list = list(
      intercept = prior("normal", list(0, 1)),
      x = prior("normal", list(0, 1))
    ),
    formula_scale = list(x = TRUE),
    prior_random = prior_random(
      id = random_block(
        sd = prior("normal", list(0, 1), truncation = list(0, Inf)),
        cor = prior_lkj(eta = 1, include_primitives = TRUE),
        monitor = random_monitor(
          latent = FALSE,
          coefficients = FALSE,
          correlation = TRUE
        )
      )
    )
  )
  random_term <- formula_result$formula_design$random_effects[[1]]
  R_names <- as.vector(outer(
    seq_len(2),
    seq_len(2),
    Vectorize(function(row, column){
      paste0(random_term$parameter_stem, "_xRE_CORx_R[", row, ",", column, "]")
    })
  ))
  L_names <- as.vector(
    BayesTools:::.bt_random_effect_cholesky_names(random_term, 2L)
  )
  rows <- lapply(seq_along(source_rho), function(draw){
    source_cor <- matrix(c(1, source_rho[draw], source_rho[draw], 1), 2, 2)
    c(0, 0, source_sd[draw, ], as.vector(source_cor),
      as.vector(t(chol(source_cor))), (source_rho[draw] + 1) / 2,
      source_rho[draw])
  })
  posterior <- do.call(rbind, rows)
  colnames(posterior) <- c(
    "mu_intercept", "mu_x", random_term$sd_parameter_names, R_names, L_names,
    random_term$correlation$primitive_names, random_term$correlation$cpc_names
  )

  make_random_scale_table_fit(formula_result, posterior)
}

test_that("transform_scaled selects fixed and random summary scales at every depth", {


  data <- data.frame(x = c(2, 4, 7, 9), id = factor(c("a", "a", "b", "b")))
  compiled <- JAGS_formula(
    ~ 1 + x + us(1 + x | id), "mu", data,
    prior_list = list(
      intercept = prior("normal", list(0, 1)),
      x = prior("normal", list(0, 1))
    ),
    formula_scale = list(x = TRUE),
    prior_random = prior_random(id = random_block(
      sd = prior("gamma", list(2, 2)), cor = prior_lkj(eta = 1),
      monitor = random_monitor(latent = FALSE, coefficients = FALSE, correlation = TRUE)
    ))
  )
  term <- compiled$formula_design$random_effects[[1L]]
  fixed <- cbind(c(0.2, -0.4, 0.8, 1.1), c(0.5, 0.7, -0.2, 0.3))
  sd <- rbind(c(1.2, 0.3), c(0.8, 0.5), c(1.5, 0.7), c(0.6, 0.4))
  rho <- c(0.65, -0.2, 0.35, -0.5)
  R_names <- outer(seq_len(2L), seq_len(2L), function(row, column){
    paste0(term$parameter_stem, "_xRE_CORx_R[", row, ",", column, "]")
  })
  correlations <- t(vapply(rho, function(r){
    as.vector(matrix(c(1, r, r, 1), 2L))
  }, numeric(4L)))
  L_names <- sub("_xRE_CORx_R", "_xRE_CORx_L", R_names, fixed = TRUE)
  cholesky <- t(vapply(rho, function(r) c(1, r, 0, sqrt(1 - r^2)), numeric(4L)))
  posterior <- cbind(fixed, sd, correlations, cholesky)
  colnames(posterior) <- c("mu_intercept", "mu_x", term$sd_parameter_names,
                           as.vector(R_names), as.vector(L_names))
  fit <- make_random_scale_table_fit(compiled, posterior)
  original_fit <- serialize(fit, NULL)

  # Independent covariance oracle: b = A u for x_s = (x - mean(x)) / sd(x).
  A <- rbind(c(1, -mean(data$x) / stats::sd(data$x)), c(0, 1 / stats::sd(data$x)))
  expected_fixed <- fixed %*% t(A)
  expected <- t(vapply(seq_along(rho), function(i){
    G <- diag(sd[i, ]) %*% matrix(c(1, rho[i], rho[i], 1), 2L) %*% diag(sd[i, ])
    covariance <- A %*% G %*% t(A)
    c(sqrt(diag(covariance)), covariance[1L, 2L] / sqrt(prod(diag(covariance))))
  }, numeric(3L)))
  random_rows <- c("(mu) sd(intercept)", "(mu) sd(x)", "(mu) cor(intercept,x)")

  for(mode in c("standard", "full")){
    for(transform_scaled in c(FALSE, TRUE)){
      samples <- JAGS_estimates_table(
        fit, transform_scaled = transform_scaled, random_effects_summary = mode,
        remove_diagnostics = TRUE, return_samples = TRUE
      )
      expected_random <- if(transform_scaled) expected else cbind(sd, rho)
      expect_equal(unname(samples[, random_rows]), unname(expected_random), tolerance = 1e-12)
      expect_equal(
        unname(samples[, c("(mu) intercept", "(mu) x")]),
        if(transform_scaled) unname(expected_fixed) else unname(fixed), tolerance = 1e-12
      )
      if(mode == "full"){
        expect_equal(
          unname(samples[, c("(mu) var(intercept)", "(mu) var(x)")]),
          unname(expected_random[, 1:2]^2), tolerance = 1e-12
        )
      }else{
        expect_false(any(grepl("var(", colnames(samples), fixed = TRUE)))
      }
      table <- JAGS_estimates_table(
        fit, transform_scaled = transform_scaled, random_effects_summary = mode,
        remove_diagnostics = TRUE
      )
      quantities <- attr(table, "quantities")
      ids <- quantities$quantity_id[match(random_rows, quantities$row)]
      expect_false(anyNA(ids))
      expect_identical(nzchar(ids), rep(transform_scaled, length(random_rows)))
    }
  }

  # Catalog quantities keep their original-scale meaning independently of tables.
  for(i in seq_along(random_rows)){
    draws <- parameter_draws(fit, parameter_catalog_resolve(parameter_catalog(fit), random_rows[i]))
    expect_equal(as.numeric(as.matrix(draws)), expected[, i], tolerance = 1e-12)
  }
  lower_only <- posterior[, !colnames(posterior) %in%
    c(as.vector(R_names), L_names[upper.tri(L_names)]), drop = FALSE]
  lower_fit <- make_random_scale_table_fit(compiled, lower_only)
  for(mode in c("standard", "full")){
    lower_samples <- JAGS_estimates_table(lower_fit, transform_scaled = TRUE,
      random_effects_summary = mode, remove_diagnostics = TRUE, return_samples = TRUE)
    expect_equal(unname(lower_samples[, random_rows]), unname(expected), tolerance = 1e-12)
  }
  correlation_only <- make_random_scale_table_fit(compiled,
    posterior[, !colnames(posterior) %in% as.vector(L_names), drop = FALSE])
  raw_correlation <- JAGS_estimates_table(correlation_only, transform_scaled = TRUE,
    random_effects_summary = "raw", remove_diagnostics = TRUE, return_samples = TRUE)
  expect_equal(as.numeric(raw_correlation[, "(mu) cor(x,intercept | id)"]),
               expected[, 3L], tolerance = 1e-12)
  for(transform_scaled in c(FALSE, TRUE)){
    raw <- JAGS_estimates_table(
      fit, transform_scaled = transform_scaled, random_effects_summary = "raw",
      remove_diagnostics = TRUE, return_samples = TRUE
    )
    sd_columns <- grep("sd(", colnames(raw), fixed = TRUE)
    expect_length(sd_columns, 2L)
    expect_equal(
      unname(as.matrix(raw)[, sd_columns]),
      if(transform_scaled) unname(expected[, 1:2]) else unname(sd), tolerance = 1e-12
    )
    expect_equal(
      as.numeric(raw[, "(mu) cor(x,intercept | id)"]),
      if(transform_scaled) expected[, 3L] else rho, tolerance = 1e-12
    )
  }
  expect_identical(serialize(fit, NULL), original_fit)
})

test_that("estimates tables report the share of draws with a defined original-scale correlation", {


  # A zero slope SD (e.g., an excluded spike-and-slab SD) leaves the
  # original-scale intercept-slope correlation undefined (0/0): draws 3 and 4
  # are missing and the row summarizes the 3 defined draws of 5.
  fit <- .undefined_correlation_table_fit(
    source_sd = rbind(c(1, 2), c(0.5, 1.5), c(0.7, 0), c(0.3, 0), c(1, 1)),
    source_rho = c(0.8, -0.3, 0.4, 0.1, 0.2)
  )
  expected_footnote <- c(
    "(mu) cor(intercept,x)" = paste0(
      "(mu) cor(intercept,x): summarized over 3 of 5 draws where the ",
      "correlation is defined, i.e. both SDs are positive."
    )
  )
  for(transform_scaled in c(FALSE, TRUE)){
    samples <- JAGS_estimates_table(
      fit,
      transform_scaled = transform_scaled,
      return_samples = TRUE
    )
    expect_equal(
      which(is.na(samples[, "(mu) cor(intercept,x)"])),
      c(3L, 4L)
    )
    for(mode in c("standard", "full")){
      table <- JAGS_estimates_table(
        fit,
        transform_scaled = transform_scaled,
        random_effects_summary = mode
      )
      expect_identical(
        attr(table, "footnotes"),
        expected_footnote,
        info = paste(mode, transform_scaled)
      )
    }
  }

  table <- JAGS_estimates_table(fit, footnotes = "User note.")
  expect_identical(
    attr(table, "footnotes"),
    c("User note.", expected_footnote)
  )
  expect_output(
    print(table),
    "summarized over 3 of 5 draws where the correlation is defined, i.e. both SDs are positive.",
    fixed = TRUE
  )
  # The row footnote follows its row when the table is subset.
  expect_identical(
    attr(
      update(table, remove_parameters = "(mu) cor(intercept,x)"),
      "footnotes"
    ),
    "User note."
  )
  expect_identical(
    attr(table[c("(mu) sd(x)", "(mu) cor(intercept,x)"), ], "footnotes"),
    c("User note.", expected_footnote)
  )
  expect_null(attr(
    JAGS_estimates_table(fit)[c("(mu) sd(intercept)", "(mu) sd(x)"), ],
    "footnotes"
  ))
  simplified <- JAGS_estimates_table(
    fit,
    formula_prefix = FALSE,
    simplify_names = TRUE
  )
  expect_identical(
    unname(attr(simplified, "footnotes")),
    paste0(
      "cor(intercept,x): summarized over 3 of 5 draws where the correlation ",
      "is defined, i.e. both SDs are positive."
    )
  )

  # Raw original-scale correlation coordinates are reported per row as well;
  # the Cholesky and LKJ coordinates exist only for positive-definite
  # correlation matrices. On the fitted scale every draw is defined.
  raw <- JAGS_estimates_table(
    fit,
    transform_scaled = TRUE,
    random_effects_summary = "raw"
  )
  raw_footnotes <- attr(raw, "footnotes")
  correlation_rows <- c(
    "(mu) cor(x,intercept | id)", "(mu) cor(intercept,x | id)",
    "(mu) cor(x,x | id)"
  )
  expect_identical(
    unname(raw_footnotes[correlation_rows]),
    paste0(
      correlation_rows, ": summarized over 3 of 5 draws where the ",
      "correlation is defined, i.e. both SDs are positive."
    )
  )
  # cor(intercept,intercept) needs only the intercept SD, positive in all draws.
  expect_false("(mu) cor(intercept,intercept | id)" %in% names(raw_footnotes))
  coordinate_rows <- setdiff(names(raw_footnotes), correlation_rows)
  expect_setequal(
    coordinate_rows,
    c(
      "(mu) cor_chol(intercept,intercept | id)",
      "(mu) cor_chol(x,intercept | id)",
      "(mu) cor_chol(intercept,x | id)",
      "(mu) cor_chol(x,x | id)",
      "(mu) lkj_u(intercept,x | id)",
      "(mu) lkj_cpc(intercept,x | id)"
    )
  )
  expect_true(all(grepl(
    ": summarized over 3 of 5 draws where the correlation matrix is positive definite.$",
    raw_footnotes[coordinate_rows]
  )))
  expect_null(attr(
    JAGS_estimates_table(fit, random_effects_summary = "raw"),
    "footnotes"
  ))

  # Every draw defined: no footnote.
  defined <- .undefined_correlation_table_fit(
    source_sd = rbind(c(1, 2), c(0.5, 1.5), c(0.7, 0.2)),
    source_rho = c(0.8, -0.3, 0.4)
  )
  for(transform_scaled in c(FALSE, TRUE)){
    expect_null(attr(
      JAGS_estimates_table(defined, transform_scaled = transform_scaled),
      "footnotes"
    ))
  }
})

test_that("original-scale correlations of singular draws with positive SDs are +-1", {


  # With a zero scaled intercept SD and a positive scaled slope SD, the
  # original-scale intercept -u1 m / s and slope u1 / s are perfectly
  # correlated: cor = -sign(m) = -1 (m = mean(x) > 0), although the covariance
  # is singular. Only a zero original-scale SD leaves the correlation missing.
  source_sd <- rbind(c(1, 2), c(0, 1), c(0, 2), c(0.7, 0), c(0, 0))
  source_rho <- c(0.8, 0.5, -0.7, 0.4, 0.3)
  fit <- .undefined_correlation_table_fit(source_sd, source_rho)
  scale_info <- attr(fit, "formula_scale")$mu$mu_x
  expect_gt(scale_info$mean, 0)
  M <- matrix(
    c(1, -scale_info$mean / scale_info$sd, 0, 1 / scale_info$sd),
    nrow = 2,
    byrow = TRUE
  )
  source_cov <- diag(source_sd[1, ]) %*%
    matrix(c(1, source_rho[1], source_rho[1], 1), 2, 2) %*%
    diag(source_sd[1, ])
  expected_cov <- M %*% source_cov %*% t(M)
  expected <- c(
    expected_cov[1, 2] / sqrt(prod(diag(expected_cov))),
    -1, -1, NA, NA
  )

  draws <- parameter_draws(
    fit,
    parameter_catalog_resolve(parameter_catalog(fit), "(mu) cor(intercept,x)")
  )
  values <- as.numeric(as.matrix(draws[[1]]))
  expect_equal(values, expected, tolerance = 1e-12)
  expect_true(all(abs(values) <= 1, na.rm = TRUE))

  for(transform_scaled in c(FALSE, TRUE)){
    table <- JAGS_estimates_table(fit, transform_scaled = transform_scaled)
    expect_identical(
      unname(attr(table, "footnotes")),
      paste0(
        "(mu) cor(intercept,x): summarized over ",
        if(transform_scaled) "3" else "1", " of 5 draws where the ",
        "correlation is defined, i.e. both SDs are positive."
      )
    )
    samples <- JAGS_estimates_table(
      fit, transform_scaled = transform_scaled, return_samples = TRUE
    )
    expect_equal(
      unname(samples[, "(mu) cor(intercept,x)"]),
      if(transform_scaled) expected else c(source_rho[1L], rep(NA_real_, 4L)),
      tolerance = 1e-12
    )
  }

  # The monitored correlation matrix follows the same rule entrywise; the
  # Cholesky factor and LKJ primitives exist only for positive-definite
  # correlation matrices.
  transformed <- transform_scale_samples(fit)
  R_21 <- "mu__xREx__id_xRE_CORx_R[2,1]"
  R_11 <- "mu__xREx__id_xRE_CORx_R[1,1]"
  L_21 <- "mu__xREx__id_xRE_CORx_L[2,1]"
  u_1  <- "mu__xREx__id_xRE_CORx_lkj_u[1]"
  expect_equal(unname(transformed[, R_21]), expected, tolerance = 1e-12)
  expect_equal(unname(transformed[, R_11]), c(1, 1, 1, 1, NA))
  expect_equal(which(is.na(transformed[, L_21])), 2:5)
  expect_equal(which(is.na(transformed[, u_1])), 2:5)

  # Depending on the slope SD, the perfect correlation rounds to exactly -1 or
  # to just inside it, where chol() succeeds. Singularity is decided from the
  # zero scaled SD, so the Cholesky and LKJ coordinates are missing in every
  # singular draw.
  slope_sd <- exp(seq(log(0.01), log(100), length.out = 100))
  singular <- transform_scale_samples(.undefined_correlation_table_fit(
    source_sd = cbind(0, slope_sd),
    source_rho = rep(0.37, length(slope_sd))
  ))
  expect_lte(max(abs(singular[, R_21] + 1)), 1e-12)
  expect_true(all(is.na(singular[, L_21])))
  expect_true(all(is.na(singular[, u_1])))
})

test_that("original-scale random-effect SDs beyond the double range are refused", {


  df <- data.frame(
    x = c(1, 2, 3, 4),
    id = factor(c("a", "a", "b", "b"))
  )
  formula_result <- JAGS_formula(
    formula = ~ 1 + diag(1 + x | id),
    parameter = "mu",
    data = df,
    prior_list = list(intercept = prior("normal", list(0, 1))),
    formula_scale = list(x = TRUE),
    prior_random = prior_random(
      id = random_block(
        sd = prior("gamma", list(2, 2)),
        monitor = random_monitor(
          latent = FALSE,
          coefficients = FALSE,
          correlation = FALSE
        )
      )
    )
  )
  sd_names <- formula_result$formula_design$random_effects[[1L]]$sd_parameter_names
  transformed <- function(sd_values){
    posterior <- matrix(
      c(0, sd_values), nrow = 1L,
      dimnames = list(NULL, c("mu_intercept", sd_names))
    )
    transform_scale_samples(make_random_scale_table_fit(formula_result, posterior))
  }

  # The SDs are squared on the way: 1e100 stays representable, 1e200 and 1e-200
  # do not, and a zero SD stays a zero SD.
  large <- transformed(c(1e100, 1e100))
  expect_true(all(is.finite(large[, sd_names])))
  expect_true(all(large[, sd_names] > 0))
  expect_equal(unname(transformed(c(0, 0))[, sd_names]), c(0, 0))
  for(sd_value in c(1e200, 1e-200)){
    refused <- tryCatch(transformed(c(sd_value, sd_value)), error = identity)
    expect_s3_class(refused, "BayesTools_formula_transform_unavailable")
    expect_identical(refused$reason, "nonfinite_transform")
    expect_match(
      conditionMessage(refused),
      paste0("Original-scale random-effect SDs of block 'id' are unavailable: ",
             "the transformed SD of 1 draw is not representable in double ",
             "precision although the fitted-scale SDs are finite."),
      fixed = TRUE
    )
  }

  # With a correlation the same overflow is refused; a representable draw next
  # to it is not.
  expect_s3_class(
    tryCatch(
      transform_scale_samples(.undefined_correlation_table_fit(
        source_sd = rbind(c(1, 1), c(1e200, 1e200)), source_rho = c(0.3, 0.3)
      )),
      error = identity
    ),
    "BayesTools_formula_transform_unavailable"
  )
  expect_no_error(transform_scale_samples(.undefined_correlation_table_fit(
    source_sd = rbind(c(1, 1), c(1e100, 1e100)), source_rho = c(0.3, 0.3)
  )))
})

test_that("larger blocks define correlations entrywise in singular draws", {


  # (1 + x + z | id) with a zero scaled intercept SD. Draw 1: the
  # original-scale intercept is a linear combination of both slopes, so the
  # covariance has rank 2, yet every SD is positive and every correlation is
  # defined. Draw 2 also has a zero z-slope SD: correlations involving z are
  # missing, while the intercept is -u1 m_x / s_x, perfectly correlated with
  # the x slope (cor = -1).
  df <- data.frame(
    x = c(4, 5, 6, 8, 3, 7),
    z = c(10, 14, 11, 16, 12, 9),
    id = factor(c("a", "a", "b", "b", "c", "c"))
  )
  formula_result <- JAGS_formula(
    formula = ~ 1 + x + z + random(1 + x + z | id, name = "id", covariance = "us"),
    parameter = "mu",
    data = df,
    prior_list = list(
      intercept = prior("normal", list(0, 1)),
      x = prior("normal", list(0, 1)),
      z = prior("normal", list(0, 1))
    ),
    formula_scale = list(x = TRUE, z = TRUE),
    prior_random = prior_random(
      id = random_block(
        sd = prior("normal", list(0, 1), truncation = list(0, Inf)),
        cor = prior_lkj(eta = 1),
        monitor = random_monitor(
          latent = FALSE,
          coefficients = FALSE,
          correlation = TRUE
        )
      )
    )
  )
  random_term <- formula_result$formula_design$random_effects[[1]]
  R_names <- outer(
    seq_len(3),
    seq_len(3),
    Vectorize(function(row, column){
      paste0(random_term$parameter_stem, "_xRE_CORx_R[", row, ",", column, "]")
    })
  )
  L_names <- BayesTools:::.bt_random_effect_cholesky_names(random_term, 3L)
  source_sd <- rbind(c(0, 1, 2), c(0, 1, 0))
  source_cor <- matrix(
    c(1, 0.3, -0.2, 0.3, 1, 0.4, -0.2, 0.4, 1),
    nrow = 3
  )
  posterior <- t(vapply(seq_len(2), function(draw){
    c(0, 0, 0, source_sd[draw, ], as.vector(source_cor),
      as.vector(t(chol(source_cor))))
  }, numeric(24)))
  colnames(posterior) <- c(
    "mu_intercept", "mu_x", "mu_z", random_term$sd_parameter_names,
    as.vector(R_names), as.vector(L_names)
  )
  fit <- make_random_scale_table_fit(formula_result, posterior)

  x_scale <- formula_result$formula_scale$mu_x
  z_scale <- formula_result$formula_scale$mu_z
  M <- rbind(
    c(1, -x_scale$mean / x_scale$sd, -z_scale$mean / z_scale$sd),
    c(0, 1 / x_scale$sd, 0),
    c(0, 0, 1 / z_scale$sd)
  )
  expected_cov <- M %*% diag(source_sd[1, ]) %*% source_cor %*%
    diag(source_sd[1, ]) %*% t(M)
  expected_cor <- stats::cov2cor(expected_cov)
  expect_lt(abs(det(expected_cor)), 1e-12)
  expected <- list(
    "intercept,x" = c(expected_cor[1, 2], -1),
    "intercept,z" = c(expected_cor[1, 3], NA),
    "x,z"         = c(expected_cor[2, 3], NA)
  )

  for(pair in names(expected)){
    name <- paste0("(mu) cor(", pair, ")")
    value <- as.numeric(as.matrix(parameter_draws(
      fit,
      parameter_catalog_resolve(parameter_catalog(fit), name)
    )[[1]]))
    expect_equal(value, expected[[pair]], tolerance = 1e-12, info = name)
  }
  footnotes <- attr(
    JAGS_estimates_table(fit, transform_scaled = TRUE, remove_diagnostics = TRUE),
    "footnotes"
  )
  expect_identical(
    unname(footnotes),
    paste0(
      c("(mu) cor(intercept,z)", "(mu) cor(x,z)"),
      ": summarized over 1 of 2 draws where the correlation is defined, ",
      "i.e. both SDs are positive."
    )
  )
})

test_that("original-scale correlations are defined entrywise and clamp rounding only", {

  correlation <- BayesTools:::.random_sd_transformed_correlation(
    covariance = matrix(c(4, 2, 0, 2, 1, 0, 0, 0, 0), nrow = 3),
    sd = c(2, 1, 0),
    group_key = "id"
  )
  expect_identical(correlation[1:2, 1:2], matrix(1, 2, 2))
  expect_true(all(is.na(correlation[3, ])))
  expect_true(all(is.na(correlation[, 3])))

  # A rounding excess of at most 1e-8 is set to +-1.
  rounded <- BayesTools:::.random_sd_transformed_correlation(
    covariance = matrix(c(1, -(1 + 1e-12), -(1 + 1e-12), 1), nrow = 2),
    sd = c(1, 1),
    group_key = "id"
  )
  expect_identical(rounded[1, 2], -1)
  expect_error(
    BayesTools:::.random_sd_transformed_correlation(
      covariance = matrix(c(1, 1.5, 1.5, 1), nrow = 2),
      sd = c(1, 1),
      group_key = "id"
    ),
    paste0(
      "Internal error: an original-scale random-effect correlation of block ",
      "'id' exceeds 1 in absolute value by 0.5."
    ),
    fixed = TRUE
  )
})

test_that("parameter_draws declares undefined correlation draws for ensemble tables", {


  # Zero slope SDs in draws 3 and 4 leave the original-scale correlation
  # undefined (NA).
  fit <- .undefined_correlation_table_fit(
    source_sd = rbind(c(1, 2), c(0.5, 1.5), c(0.7, 0), c(0.3, 0), c(1, 1)),
    source_rho = c(0.8, -0.3, 0.4, 0.1, 0.2)
  )

  # Built as RoBMA's multivariate heterogeneity summary does
  # (RoBMA 04d283e9, R/heterogeneity-mv.R:491-528,
  # .brma_mv_correlation_sample_lists(): catalog rows with quantity "cor"
  # owned by a random block, resolved and drawn with
  # parameter_draws(model_samples = posterior_samples) at :515, one numeric
  # vector per correlation at :525; .summary_heterogeneity_brma_mv_one() at
  # :459-487 appends them to tau and tau2 and calls ensemble_estimates_table()
  # at :473).
  catalog <- parameter_catalog(fit)
  quantities <- catalog$quantities
  selected <- quantities[
    quantities$namespace == "mu" &
      quantities$owner_type == "random_block" &
      quantities$quantity == "cor" &
      !quantities$internal &
      quantities$status != "unavailable",
    ,
    drop = FALSE
  ]
  expect_equal(nrow(selected), 1L)
  posterior_samples <- as.matrix(coda::as.mcmc.list(fit)[[1L]])
  selection <- parameter_catalog_resolve(
    catalog = catalog,
    alias = selected$canonical_name[1L],
    namespace = selected$namespace[1L]
  )
  draws <- parameter_draws(fit, selection, model_samples = posterior_samples)
  expect_identical(
    .bt_meta_get(draws, "undefined_draws"),
    c("(mu) cor(intercept,x)" = "correlation")
  )
  expect_identical(
    .bt_meta_get(parameter_draws(fit, selection), "undefined_draws"),
    .bt_meta_get(draws, "undefined_draws")
  )
  sd_samples <- JAGS_estimates_table(fit, transform_scaled = TRUE, return_samples = TRUE)[
    , c("(mu) sd(intercept)", "(mu) sd(x)")
  ]
  var_samples <- rowMeans(sd_samples^2)

  # RoBMA's current extraction, as.numeric(draws[[1L]][, 1L])
  # (heterogeneity-mv.R:525 and :749), drops the declaration: the table stops clearly.
  undeclared <- as.numeric(draws[[1L]][, 1L])
  expect_error(
    ensemble_estimates_table(
      samples = list(tau = sqrt(var_samples), tau2 = var_samples,
                     "cor(intercept,x)" = undeclared),
      parameters = c("tau", "tau2", "cor(intercept,x)")
    ),
    "The posterior draws of 'cor(intercept,x)' contain missing values.",
    fixed = TRUE
  )

  # Keeping the declaration on the extracted vector summarizes the defined
  # draws and footnotes their share.
  declared <- as.numeric(draws[[1L]][, 1L])
  declared <- .bt_meta_set(declared, "undefined_draws", .bt_meta_get(draws, "undefined_draws")[[1L]])
  samples_list <- list(tau = sqrt(var_samples), tau2 = var_samples,
                       "cor(intercept,x)" = declared)
  estimates <- ensemble_estimates_table(
    samples = samples_list,
    parameters = names(samples_list),
    probs = c(.025, .975),
    title = "Heterogeneity Estimates (id):"
  )
  defined <- declared[!is.na(declared)]
  expect_equal(length(defined), 3L)
  expect_equal(estimates["cor(intercept,x)", "Mean"], mean(defined))
  expect_equal(estimates["cor(intercept,x)", "Median"], stats::median(defined))
  expect_identical(
    unname(attr(estimates, "footnotes")),
    paste0(
      "cor(intercept,x): summarized over 3 of 5 draws where the correlation ",
      "is defined, i.e. both SDs are positive."
    )
  )
})

test_that("correlation footnotes count only draws retained by conditioning", {

  correlation_prior <- prior_none()
  attr(correlation_prior, "random_summary") <- "cor"
  model_samples <- cbind(
    "(mu) cor(a,b)" = c(0.1, NA, NA, 0.3, NA),
    "(mu) sd(a)"    = c(NA, 1, 1, 1, 1)
  )
  coordinates <- data.frame(
    coordinate_name = character(),
    role = character(),
    stringsAsFactors = FALSE
  )
  footnotes <- BayesTools:::.bt_random_effect_summary_correlation_footnotes(
    model_samples = model_samples,
    parameter_names = colnames(model_samples),
    prior_list = list("(mu) cor(a,b)" = correlation_prior),
    coordinates = coordinates,
    included = list("(mu) cor(a,b)" = c(TRUE, TRUE, FALSE, TRUE, FALSE))
  )
  expect_identical(
    footnotes,
    c("(mu) cor(a,b)" = paste0(
      "(mu) cor(a,b): summarized over 2 of 3 draws where the correlation is ",
      "defined, i.e. both SDs are positive."
    ))
  )
  expect_null(BayesTools:::.bt_random_effect_summary_correlation_footnotes(
    model_samples = model_samples,
    parameter_names = colnames(model_samples),
    prior_list = list("(mu) cor(a,b)" = correlation_prior),
    coordinates = coordinates,
    included = list("(mu) cor(a,b)" = c(TRUE, FALSE, FALSE, TRUE, FALSE))
  ))
})

test_that("scaled predictors are centered in terms without a free intercept", {


  # Maintainer decision M52 (c): `~ 0 + x` with scaled x fits
  # mu = b (x - m) / s, so the original-scale intercept is -b m / s.
  df <- data.frame(
    x = c(3, 7, 3, 7),
    id = factor(c("a", "a", "b", "b"))
  )
  m <- mean(df$x)
  s <- stats::sd(df$x)
  formula_result <- JAGS_formula(
    formula = ~ 0 + x,
    parameter = "mu",
    data = df,
    prior_list = list(x = prior("normal", list(0, 1))),
    formula_scale = list(x = TRUE)
  )
  b <- c(0.75, 0.8, 0.7)
  fit <- make_random_scale_table_fit(formula_result, cbind(mu_x = b))

  expect_equal(
    unname(drop(JAGS_evaluate_formula(fit, parameter = "mu", data = data.frame(x = 0)))),
    -b * m / s,
    tolerance = 1e-12
  )
  samples <- JAGS_estimates_table(
    fit,
    transform_scaled = TRUE,
    return_samples = TRUE
  )
  expect_equal(unname(samples[, "(mu) intercept"]), -b * m / s, tolerance = 1e-12)
  expect_equal(unname(samples[, "(mu) x"]), b / s, tolerance = 1e-12)
  table <- JAGS_estimates_table(fit, transform_scaled = TRUE)
  expect_true("(mu) intercept" %in% rownames(table))
  expect_false("(mu) intercept" %in% rownames(JAGS_estimates_table(fit)))

  # The random analogue `(0 + x | id)` implies the group intercept -u m / s.
  random_result <- JAGS_formula(
    formula = ~ 1 + diag(0 + x | id),
    parameter = "mu",
    data = df,
    prior_list = list(intercept = prior("normal", list(0, 1))),
    formula_scale = list(x = TRUE),
    prior_random = prior_random(
      id = random_block(
        sd = prior("gamma", list(2, 2)),
        monitor = random_monitor(
          latent = FALSE,
          coefficients = TRUE,
          correlation = FALSE
        )
      )
    )
  )
  random_term <- random_result$formula_design$random_effects[[1]]
  coefficient_names <- BayesTools:::.bt_random_effect_coefficient_names(
    random_term = random_term,
    n_groups = 2L,
    n_columns = 1L
  )
  u <- c(1, -1)
  posterior <- matrix(
    c(0, 2, u),
    nrow = 1L,
    dimnames = list(NULL, c(
      "mu_intercept",
      random_term$sd_parameter_names,
      as.vector(coefficient_names)
    ))
  )
  random_fit <- make_random_scale_table_fit(random_result, posterior)
  offsets <- JAGS_evaluate_formula(
    random_fit,
    parameter = "mu",
    data = data.frame(x = c(0, 0), id = factor(c("a", "b"))),
    formula_target = "conditional"
  )
  expect_equal(unname(drop(offsets)), -u * m / s, tolerance = 1e-12)
})

test_that("independent scaled random slopes imply the documented original-scale correlation", {

  # `(1 + x || id)` is independent on the centered scale. The original-scale
  # intercept u0 - u1 m / s and slope u1 / s have correlation
  # -(t1 m / s) / sqrt(t0^2 + (t1 m / s)^2). Reference: the package's marginal
  # covariance Z G Z' for one group at x = 0 and x = 1, which gives
  # Var(a) = c00, Cov(a, b) = c01 - c00, and Var(b) = c11 - 2 c01 + c00.
  df <- data.frame(
    x = c(4, 6, 5, 7, 3, 5),
    id = factor(c("a", "a", "b", "b", "c", "c"))
  )
  m <- mean(df$x)
  s <- stats::sd(df$x)
  formula_result <- JAGS_formula(
    formula = ~ 1 + (1 + x || id),
    parameter = "mu",
    data = df,
    prior_list = list(intercept = prior("normal", list(0, 1))),
    formula_scale = list(x = TRUE),
    prior_random = prior_random(
      id = random_block(sd = prior("gamma", list(2, 2)))
    )
  )
  random_term <- formula_result$formula_design$random_effects[[1]]
  sd_draws <- rbind(c(1, 1), c(0.5, 2), c(2, 0.3))
  posterior <- cbind(0, sd_draws)
  colnames(posterior) <- c("mu_intercept", random_term$sd_parameter_names)
  fit <- coda::mcmc(posterior)
  attr(fit, "formula_design") <- list(mu = formula_result$formula_design)
  attr(fit, "formula_scale") <- list(mu = formula_result$formula_scale)

  vcov <- random_effects_marginal_vcov(
    fit = fit,
    parameter = "mu",
    data = data.frame(x = c(0, 1), id = factor(c("a", "a"), levels = c("a", "b", "c"))),
    posterior_samples = posterior,
    prior_list = formula_result$prior_list
  )$samples
  c00 <- vcov[, 1L, 1L]
  c01 <- vcov[, 1L, 2L]
  c11 <- vcov[, 2L, 2L]
  implied <- (c01 - c00) / sqrt(c00 * (c11 - 2 * c01 + c00))
  documented <- -(sd_draws[, 2L] * m / s) /
    sqrt(sd_draws[, 1L]^2 + (sd_draws[, 2L] * m / s)^2)
  expect_equal(unname(implied), documented, tolerance = 1e-12)
  # The worked magnitude in the documentation: equal SDs and m / s = 2.5.
  expect_equal(-2.5 / sqrt(1 + 2.5^2), -0.9284767, tolerance = 1e-7)
})

test_that("a hand-built formula_scale unscales random-effect SDs like the automatic fit", {

  set.seed(3)
  df <- data.frame(id = factor(rep(letters[1:8], each = 6)), x = rnorm(48, mean = 10, sd = 3))
  m <- mean(df$x)
  s <- stats::sd(df$x)
  df_manual <- df
  df_manual$x <- (df$x - m) / s
  manual_scale <- list(mu = list(mu_x = list(mean = m, sd = s)))
  priors <- list(intercept = prior("normal", list(0, 5)), x = prior("normal", list(0, 2)))
  fit_of <- function(carrier){
    fit <- test_fit_from_chains(coda::mcmc.list(coda::mcmc(as.matrix(carrier))))
    for(name in c("prior_list", "formula_design", "formula_scale")){
      attr(fit, name) <- attr(carrier, name)
    }
    fit <- .bt_attach_parameter_map(fit)
    fit <- .bt_attach_draw_geometry(fit)
    .bt_attach_fit_contract(fit)
  }

  # independent block: the standardized SDs map to the original-scale SDs
  formula <- ~ 1 + x + diag(1 + x | id)
  random_priors <- prior_random(id = random_block(
    sd = prior("normal", list(0, 1), list(0, Inf)),
    monitor = random_monitor(latent = FALSE, coefficients = FALSE, correlation = FALSE)
  ))
  compiled <- JAGS_formula(formula, "mu", df_manual, priors, prior_random = random_priors)
  draws <- .generate_prior_sample_matrix(compiled$prior_list, 4L, seed = 7)
  manual_fit <- fit_of(JAGS_formula_draws(draws, formula, "mu", df_manual, priors,
    prior_random = random_priors))
  auto_fit <- fit_of(JAGS_formula_draws(draws, formula, "mu", df, priors,
    prior_random = random_priors, formula_scale = list(x = TRUE)))
  transformed <- transform_scale_samples(manual_fit, formula_scale = manual_scale)
  sd_columns <- grep("__xREx__", colnames(draws), value = TRUE)
  expect_length(sd_columns, 2L)
  expect_false(isTRUE(all.equal(unname(transformed[, sd_columns]), unname(draws[, sd_columns]))))
  expect_equal(transformed, transform_scale_samples(auto_fit), tolerance = 1e-12)

  # correlated block with a point intercept: the completion carries the same
  # structure that the automatic scaling attaches
  formula <- ~ 1 + x + us(1 + x | id)
  priors$intercept <- prior("point", list(1.5))
  random_priors <- prior_random(id = random_block(
    sd = prior("gamma", list(2, 2)), cor = prior_lkj(eta = 1.5)
  ))
  automatic <- JAGS_formula(formula, "mu", df, priors, prior_random = random_priors,
    formula_scale = list(x = TRUE))
  manual <- JAGS_formula(formula, "mu", df_manual, priors, prior_random = random_priors)
  scale <- .bt_formula_scale_finalize(manual$formula_scale, manual$formula_design,
    prior_list = manual$prior_list, owner_scope = "fit")
  design <- manual$formula_design
  design$formula_scale <- scale
  fit <- structure(list(), class = "BayesTools_fit")
  attr(fit, "formula_scale") <- list(mu = scale)
  attr(fit, "formula_design") <- list(mu = design)
  completed <- .bt_formula_scale_list_complete(manual_scale, fit)$mu
  for(key in c("parameter", "log_intercept", "point_terms",
               "random_effect_sd_leaves", "random_effect_correlation_required")){
    expect_false(is.null(attr(automatic$formula_scale, key, exact = TRUE)))
    expect_identical(attr(completed, key, exact = TRUE), attr(automatic$formula_scale, key, exact = TRUE))
  }
  expect_identical(attr(completed, "random_effect_correlation_required"), "__xREx__id")
})

# Independent reference for the original-scale map of a random-effect block:
# the block's design on a grid of original-scale predictor values and on the
# standardized values satisfies Z_s = Z_o A, so the block coefficients transform
# as u_o = A u_s and their covariance as A Sigma A'.
random_block_unscale_reference <- function(rhs, grid, m, s, contrasts = list()){

  grid_scaled <- grid
  grid_scaled$x <- (grid$x - m) / s
  for(factor_name in names(contrasts)){
    stats::contrasts(grid[[factor_name]]) <- contrasts[[factor_name]]
    stats::contrasts(grid_scaled[[factor_name]]) <- contrasts[[factor_name]]
  }
  Z_original <- stats::model.matrix(rhs, grid)
  Z_scaled <- stats::model.matrix(rhs, grid_scaled)
  A <- qr.solve(Z_original, Z_scaled)
  stopifnot(max(abs(Z_original %*% A - Z_scaled)) < 1e-10)

  A
}

random_block_scale_fit <- function(formula, data, prior_random, extra = NULL, tau = NULL,
                                   compile = JAGS_formula){

  formula_result <- compile(
    formula, "mu", data,
    prior_list = list(intercept = prior("normal", list(0, 1)), x = prior("normal", list(0, 1))),
    formula_scale = list(x = TRUE),
    prior_random = prior_random
  )
  sd_names <- unlist(lapply(formula_result$formula_design$random_effects, function(term){
    unique(term$sd_parameter_names)
  }))
  if(is.null(tau)) tau <- seq_along(sd_names) / 2
  posterior <- matrix(
    rep(c(0, 0, tau, extra$values), 3L), nrow = 3L, byrow = TRUE,
    dimnames = list(NULL, c("mu_intercept", "mu_x", sd_names, extra$names))
  )

  list(
    formula_result = formula_result,
    fit = make_random_scale_table_fit(formula_result, posterior),
    sd_names = sd_names,
    tau = tau
  )
}

random_block_scale_data <- function(){

  set.seed(5)
  data.frame(
    x  = rnorm(36, mean = 10, sd = 2),
    f  = factor(rep(c("a", "b", "c"), length.out = 36)),
    id = factor(rep(paste0("g", 1:6), each = 6))
  )
}

random_block_scale_monitor <- function(correlation = FALSE){

  random_monitor(latent = FALSE, coefficients = FALSE, correlation = correlation)
}

test_that("tiny predictor units retain the original-scale SD map and unit conversion", {


  x <- as.numeric(scale(rep(c(-3, -2, -1, 1, 2, 3), 6L))) * 1e-12 + 5e-11
  results <- lapply(c(1, 1e12), function(units){
    data <- data.frame(x = x * units, id = factor(rep(1:6, each = 6L)))
    m <- mean(data$x)
    s <- stats::sd(data$x)
    setup <- random_block_scale_fit(
      ~ 1 + x + diag(1 + x | id), data,
      prior_random(id = random_block(
        sd = prior("gamma", list(2, 2)), monitor = random_block_scale_monitor()
      )), tau = c(1, 1)
    )
    term <- setup$formula_result$formula_design$random_effects[[1L]]
    A <- BayesTools:::.random_sd_unscale_matrix(
      term$sd_parameter_names, setup$formula_result$formula_scale, "mu",
      random_term = term, source_data = data
    )
    reference <- matrix(c(1, 0, -m / s, 1 / s), 2L)
    expect_equal(A, reference, tolerance = 1e-14)
    expect_equal(cbind(1, data$x) %*% A, cbind(1, (data$x - m) / s),
                 tolerance = 1e-13, ignore_attr = TRUE)
    expected <- c(sqrt(1 + (m / s)^2), 1 / s)
    transformed <- transform_scale_samples(setup$fit)
    mixed <- as_mixed_posteriors(setup$fit, setup$sd_names, transform_scaled = TRUE)
    expect_equal(unname(transformed[1L, setup$sd_names]), expected, tolerance = 1e-13)
    expect_equal(unname(vapply(mixed, `[`, numeric(1), 1L)), expected, tolerance = 1e-13)
    unname(transformed[1L, setup$sd_names])
  })
  expect_equal(results[[1L]][1L], sqrt(2501), tolerance = 1e-13)
  expect_equal(results[[1L]][1L], results[[2L]][1L], tolerance = 1e-13)
  expect_equal(results[[1L]][2L] / 1e12, results[[2L]][2L], tolerance = 1e-13)
})

test_that("tiny-unit correlated blocks retain the covariance cross term", {


  data <- data.frame(
    x = as.numeric(scale(rep(c(-3, -2, -1, 1, 2, 3), 6L))) * 1e-12 + 5e-11,
    id = factor(rep(1:6, each = 6L))
  )
  rho <- 0.4
  tau <- c(0.8, 1.3)
  correlation_names <- outer(1:2, 1:2, Vectorize(function(row, column){
    paste0("mu__xREx__id_xRE_CORx_R[", row, ",", column, "]")
  }))
  setup <- random_block_scale_fit(
    ~ 1 + x + us(1 + x | id), data,
    prior_random(id = random_block(
      sd = prior("gamma", list(2, 2)), cor = prior_lkj(eta = 1),
      monitor = random_block_scale_monitor(correlation = TRUE)
    )),
    extra = list(values = c(1, rho, rho, 1), names = as.vector(correlation_names)),
    tau = tau
  )
  s <- stats::sd(data$x)
  ratio <- mean(data$x) / s
  # Direct entries of A Sigma A', independent of the implementation's map.
  v00 <- tau[1L]^2 - 2 * ratio * rho * tau[1L] * tau[2L] + ratio^2 * tau[2L]^2
  v11 <- tau[2L]^2 / s^2
  v01 <- (rho * tau[1L] * tau[2L] - ratio * tau[2L]^2) / s
  expected_sd <- sqrt(c(v00, v11))
  expected_rho <- v01 / prod(expected_sd)
  transformed <- transform_scale_samples(setup$fit)
  expect_equal(unname(transformed[1L, setup$sd_names]), expected_sd, tolerance = 1e-13)
  expect_equal(unname(transformed[1L, correlation_names[1L, 2L]]), expected_rho,
               tolerance = 1e-13)
  mixed <- as_mixed_posteriors(setup$fit, setup$sd_names, transform_scaled = TRUE)
  expect_equal(unname(vapply(mixed, `[`, numeric(1), 1L)), expected_sd, tolerance = 1e-13)
})

test_that("random-effect SDs of a block with a factor-by-scaled-slope term follow the block design", {


  df <- random_block_scale_data()
  m <- mean(df$x)
  s <- stats::sd(df$x)
  grid <- expand.grid(f = factor(c("a", "b", "c")), x = c(-1, 0, 1, 2))
  block <- function(...){
    prior_random(id = random_block(
      sd = prior("gamma", list(2, 2)), monitor = random_block_scale_monitor(), ...
    ))
  }

  # `f` enters the block through its main effect and through its interaction
  # with the scaled slope: the induced shift of the intercept and of the factor
  # levels (u0 - m / s times the slopes by level) is not carried by coefficient
  # names.
  cases <- list(
    list(R_coded(~ 1 + x + diag(1 + f + f:x | id)), ~ f + f:x, block(), list(), NULL),
    list(~ 1 + x + diag(1 + f * x | id), ~ f * x, block(), list(), NULL),
    list(~ 1 + x + diag(1 + x | id), ~ x, block(), list(), NULL)
  )
  for(case in cases){
    setup <- random_block_scale_fit(case[[1L]], df, case[[3L]], tau = case[[5L]])
    leaves <- setup$formula_result$formula_design$random_effects[[1L]]$sd_leaves
    tau_by_column <- setup$tau[leaves$leaf_index_by_column]
    A <- random_block_unscale_reference(case[[2L]], grid, m, s, case[[4L]])
    expected <- unname(sqrt(diag(A %*% diag(tau_by_column^2, nrow = length(tau_by_column)) %*% t(A))))
    transformed <- transform_scale_samples(setup$fit)
    expect_equal(
      unname(transformed[1L, setup$sd_names]),
      expected[match(seq_along(setup$sd_names), leaves$leaf_index_by_column)],
      tolerance = 1e-10,
      info = paste(deparse(case[[1L]]), paste(names(case[[4L]]), collapse = ","))
    )
  }

  # A mean-difference f is one exchangeable unit. The level slopes of the
  # indicator-coded f:x, with their own SDs, shift its levels on the original
  # scale by P diag(tau_slopes^2) P: the original-scale levels are not
  # exchangeable, and one SD cannot represent them. The accessors refuse the
  # block; the tables keep the identified rows.
  setup <- random_block_scale_fit(R_coded(~ 1 + x + diag(1 + f + f:x | id)), df, block(contrasts = c(f = "meandif")))
  refusal <- expect_error(
    transform_scale_samples(setup$fit),
    class = "BayesTools_formula_transform_unavailable"
  )
  expect_identical(refusal$reason, "original_scale_not_representable")
  table_samples <- function(fit){
    JAGS_estimates_table(fit, transform_scaled = TRUE, random_effects_summary = "standard",
                         remove_diagnostics = TRUE, return_samples = TRUE)
  }
  samples <- table_samples(setup$fit)
  expect_true(all(is.na(samples[, "(mu) sd(f)"])))
  # the analytic intercept SD of centered sum-to-zero level contrasts is
  # sqrt(tau0^2 + (m / s)^2 * sum(tau_slopes_by_level^2) / 9)
  expect_equal(
    unname(samples[1L, "(mu) sd(intercept)"]),
    sqrt(setup$tau[1L]^2 + (m / s)^2 * sum(setup$tau[3:5]^2) / 9),
    tolerance = 1e-12
  )

  # hand-checked case: six rows, SDs 1:6, intercept SD 5.5627730894
  df_small <- data.frame(
    x = 1:6, f = factor(c("a", "b", "c", "a", "b", "c")),
    id = factor(c("u", "u", "u", "v", "v", "v"))
  )
  small <- random_block_scale_fit(
    R_coded(~ 1 + x + diag(1 + f + f:x | id)), df_small, block(contrasts = c(f = "meandif")), tau = c(1, 2, 4, 5, 6)
  )
  expect_equal(
    unname(table_samples(small$fit)[1L, "(mu) sd(intercept)"]),
    5.562773089426212, tolerance = 1e-12
  )
})

test_that("every consumer of the original-scale random-effect SDs uses the block design", {


  df <- random_block_scale_data()
  grid <- expand.grid(f = factor(c("a", "b", "c")), x = c(-1, 0, 1, 2))
  setup <- random_block_scale_fit(
    R_coded(~ 1 + x + diag(1 + f + f:x | id)), df,
    prior_random(id = random_block(
      sd = prior("gamma", list(2, 2)), monitor = random_block_scale_monitor()
    ))
  )
  A <- random_block_unscale_reference(~ f + f:x, grid, mean(df$x), stats::sd(df$x))
  expected <- unname(sqrt(diag(A %*% diag(setup$tau^2) %*% t(A))))
  expect_gt(abs(expected[1L] - setup$tau[1L]), 5)

  # JAGS_estimates_table(transform_scaled = TRUE)
  samples <- JAGS_estimates_table(
    setup$fit, transform_scaled = TRUE, remove_diagnostics = TRUE, return_samples = TRUE
  )
  expect_equal(
    unname(samples[1L, grep("sd(", colnames(samples), fixed = TRUE)]),
    expected, tolerance = 1e-10
  )

  # random-effect summaries through the parameter catalog
  catalog <- parameter_catalog(setup$fit)
  draws <- parameter_draws(setup$fit, parameter_catalog_resolve(catalog, "(mu) sd(f[b])"))
  expect_equal(unname(drop(as.matrix(draws))[1L]), expected[2L], tolerance = 1e-10)

  # mixed posteriors of the SD parameters
  mixed <- as_mixed_posteriors(setup$fit, "mu__xREx__id_f", transform_scaled = TRUE)
  expect_equal(unname(mixed$mu__xREx__id_f[1L, ]), expected[2:3], tolerance = 1e-10)

  # prior draws on the original scale
  prior_draws <- transform_prior_samples(setup$fit, n_samples = 6L, seed = 3)
  raw <- .generate_prior_sample_matrix(setup$formula_result$prior_list, 6L, column_names = NULL, seed = 3)
  expect_equal(
    unname(prior_draws[, setup$sd_names]),
    unname(sqrt(raw[, setup$sd_names]^2 %*% t(A^2))),
    tolerance = 1e-10
  )
})

test_that("a correlated block with a factor-by-scaled-slope term transforms its covariance by the block map", {


  df <- random_block_scale_data()
  grid <- expand.grid(f = factor(c("a", "b", "c")), x = c(-1, 0, 1, 2))
  K <- 6L
  correlation <- matrix(0.3, K, K)
  diag(correlation) <- 1
  correlation_names <- outer(seq_len(K), seq_len(K), Vectorize(function(row, column){
    paste0("mu__xREx__id_xRE_CORx_R[", row, ",", column, "]")
  }))
  setup <- random_block_scale_fit(
    R_coded(~ 1 + x + us(1 + f + f:x | id)), df,
    prior_random(id = random_block(
      sd = prior("gamma", list(2, 2)), cor = prior_lkj(eta = 1),
      monitor = random_block_scale_monitor(correlation = TRUE)
    )),
    extra = list(values = as.vector(correlation), names = as.vector(correlation_names))
  )
  A <- random_block_unscale_reference(~ f + f:x, grid, mean(df$x), stats::sd(df$x))
  covariance <- A %*% diag(setup$tau) %*% correlation %*% diag(setup$tau) %*% t(A)
  transformed <- transform_scale_samples(setup$fit)

  expect_equal(unname(transformed[1L, setup$sd_names]), unname(sqrt(diag(covariance))), tolerance = 1e-10)
  expect_equal(
    unname(matrix(transformed[1L, as.vector(correlation_names)], K, K)),
    unname(stats::cov2cor(covariance)),
    tolerance = 1e-10
  )
})

test_that("blocks that share a grouping variable use their own design", {


  df <- random_block_scale_data()
  grid <- expand.grid(f = factor(c("a", "b", "c")), x = c(-1, 0, 1, 2))
  setup <- random_block_scale_fit(
    R_coded(~ 1 + x + random(1 + x | id, name = "slope", covariance = "diag") +
      random(1 + f + f:x | id, name = "level", covariance = "diag")),
    df,
    prior_random(
      slope = random_block(sd = prior("gamma", list(2, 2)), monitor = random_block_scale_monitor()),
      level = random_block(sd = prior("gamma", list(2, 2)), monitor = random_block_scale_monitor())
    )
  )
  m <- mean(df$x)
  s <- stats::sd(df$x)
  A_slope <- random_block_unscale_reference(~ x, grid, m, s)
  A_level <- random_block_unscale_reference(~ f + f:x, grid, m, s)
  transformed <- transform_scale_samples(setup$fit)

  expect_equal(
    unname(transformed[1L, setup$sd_names]),
    unname(c(sqrt(diag(A_slope %*% diag(setup$tau[1:2]^2) %*% t(A_slope))),
      sqrt(diag(A_level %*% diag(setup$tau[3:8]^2) %*% t(A_level))))),
    tolerance = 1e-10
  )
})

test_that("a block with no original-scale representation keeps the documented drop policy", {


  df <- random_block_scale_data()
  s <- stats::sd(df$x)
  block <- prior_random(id = random_block(
    sd = prior("gamma", list(2, 2)), monitor = random_block_scale_monitor()
  ))

  # `f:x` needs the per-level indicators, which no column of the block carries:
  # the SD of the realized intercept stays the fitted one (documented), and
  # the slopes by level are divided by the SD of the predictor.
  setup <- random_block_scale_fit(~ 1 + x + diag(1 + f:x | id), df, block)
  expect_equal(
    unname(transform_scale_samples(setup$fit)[1L, setup$sd_names]),
    c(setup$tau[1L], setup$tau[-1L] / s), tolerance = 1e-12
  )
  # `(0 + x | g)` implies an intercept that no column carries
  setup <- random_block_scale_fit(~ 1 + x + diag(0 + x | id), df, block)
  expect_equal(
    unname(transform_scale_samples(setup$fit)[1L, setup$sd_names]),
    setup$tau / s, tolerance = 1e-12
  )

  # any other failure of the block design propagates
  setup <- random_block_scale_fit(~ 1 + x + diag(1 + f + f:x | id), df, block)
  design <- attr(setup$fit, "formula_design")
  term <- design$mu$random_effects[[1L]]
  term$raw_column_names <- rev(term$raw_column_names)
  design$mu$random_effects[[1L]] <- term
  attr(setup$fit, "formula_design") <- design
  expect_error(
    transform_scale_samples(setup$fit),
    "do not reproduce the fitted design", fixed = TRUE
  )
})

test_that("a logical predictor in a block with a scaled slope gets design-derived SDs", {


  # `flag` enters the block through its main effect and through `flag:x`; the
  # interaction is indicator coded (flagFALSE:x, flagTRUE:x) and shares one SD.
  # Categorical recoding gives the two columns equal variance weights, allowing
  # for rounding in the numerical basis solve.
  df <- random_block_scale_data()
  df$flag <- rep(c(TRUE, FALSE), 18)
  grid <- expand.grid(flag = c(FALSE, TRUE), x = c(-1, 0, 1, 2))
  setup <- random_block_scale_fit(
    R_coded(~ 1 + x + diag(1 + flag + flag:x | id)), df,
    prior_random(id = random_block(
      sd = prior("gamma", list(2, 2)), monitor = random_block_scale_monitor()
    ))
  )
  A <- random_block_unscale_reference(~ flag + flag:x, grid, mean(df$x), stats::sd(df$x))
  expect_identical(nrow(A), 4L)
  expect_identical(length(setup$sd_names), 3L)
  tau_columns <- setup$tau[c(1L, 2L, 3L, 3L)]
  expected <- unname(sqrt(diag(A %*% diag(tau_columns^2) %*% t(A))))
  # the two indicator columns of the shared SD transform to the same SD
  expect_equal(expected[3L], expected[4L], tolerance = 1e-12)
  expect_gt(abs(expected[1L] - setup$tau[1L]), 5)

  transformed <- transform_scale_samples(setup$fit)
  expect_equal(unname(transformed[1L, setup$sd_names]), expected[1:3], tolerance = 1e-10)

  # original-scale estimates return the design-derived SDs
  samples <- JAGS_estimates_table(
    setup$fit, transform_scaled = TRUE, remove_diagnostics = TRUE, return_samples = TRUE
  )
  expect_equal(
    unname(samples[1L, grep("sd(", colnames(samples), fixed = TRUE)]),
    expected[1:3], tolerance = 1e-10
  )
  table <- as.data.frame(JAGS_estimates_table(setup$fit, transform_scaled = TRUE))
  expect_equal(
    unname(table[grep("sd(", rownames(table), fixed = TRUE), "Mean"]),
    expected[1:3], tolerance = 1e-10
  )
})

test_that("a block saved by BayesTools 0.5.0 with a sum-coded logical unscales its SDs in that basis", {

  # BayesTools 0.5.0 coded a logical in a block by the session's
  # options(contrasts) and recorded that contrast: under contr.sum the column
  # `flag1` with FALSE = 1 and TRUE = -1. The saved block has no codes.
  df <- random_block_scale_data()
  df$flag <- rep(c(TRUE, FALSE), 18)
  compile_050_sum <- function(formula, parameter, data, ...){
    compiled <- .bt_JAGS_formula_compile(formula, parameter, data, ...,
      rebuild = list(coding = "legacy", supplied = NULL, context = "test", parameter = parameter,
                     random_logical_contrasts = list(id = list(flag = "contr.sum"))))
    compiled$formula_design$coding <- NULL
    compiled$formula_design$factor_codes <- NULL
    compiled$formula_design$random_effects[[1L]]$factor_codes <- NULL
    spec <- attr(compiled$formula_scale, "unscale_design", exact = TRUE)
    spec$factor_codes <- NULL
    attr(compiled$formula_scale, "unscale_design") <- spec
    compiled
  }
  setup <- random_block_scale_fit(
    ~ 1 + x + diag(1 + flag + x + flag:x | id), df,
    prior_random(id = random_block(
      sd = prior("gamma", list(2, 2)), monitor = random_block_scale_monitor()
    )),
    compile = compile_050_sum
  )
  block <- setup$formula_result$formula_design$random_effects[[1L]]
  expect_identical(block$raw_column_names, c("(Intercept)", "flag1", "x", "flag1:x"))
  expect_identical(block$contrasts$flag, "contr.sum")
  expect_null(block$factor_codes)

  # the original-scale SDs of the block are those of the map A of its recorded
  # basis, X_scaled = X_original A, whatever the session's contrasts
  m <- mean(df$x)
  s <- stats::sd(df$x)
  grid <- expand.grid(flag = c(FALSE, TRUE), x = c(-1, 0, 1, 2))
  sum_flag <- ifelse(grid$flag, -1, 1)
  Z_original <- cbind(1, sum_flag, grid$x, sum_flag * grid$x)
  Z_scaled <- cbind(1, sum_flag, (grid$x - m) / s, sum_flag * (grid$x - m) / s)
  A <- qr.solve(Z_original, Z_scaled)
  expected <- unname(sqrt(diag(A %*% diag(setup$tau^2) %*% t(A))))
  # centering moves the `flag1:x` SD into the `flag1` one
  expect_gt(abs(expected[2L] - setup$tau[2L]), 1)
  for(session in c("contr.sum", "contr.helmert", "contr.treatment")){
    withr::with_options(list(contrasts = c(session, "contr.poly")), {
      transformed <- transform_scale_samples(setup$fit)
      expect_equal(unname(transformed[1L, setup$sd_names]), expected, tolerance = 1e-10, info = session)
      table <- as.data.frame(JAGS_estimates_table(setup$fit, transform_scaled = TRUE))
      expect_equal(unname(table[grep("sd(", rownames(table), fixed = TRUE), "Mean"]), expected,
        tolerance = 1e-10, info = session)
    })
  }
})

test_that("the weights of a shared random-effect SD leaf are compared relative to their magnitude", {


  # two columns that share leaf "a" (target rows 1 and 2) next to leaf "b" (column 3);
  # `first` and `second` are the weights of the two target rows on the two leaves
  invariant <- function(first, second){
    M <- rbind(
      c(sqrt(first[1L]), 0, sqrt(first[2L])),
      c(sqrt(second[1L]), 0, sqrt(second[2L])),
      0
    )
    .random_sd_shared_leaf_is_invariant(
      M, c("a", "a", "b"), target_columns = 1:2, correlated = FALSE
    )
  }

  # an absolute tolerance would merge weights of order 1e-14
  expect_false(invariant(c(1e-14, 1e-14), c(2e-14, 1e-14)))
  expect_false(invariant(c(1e-14, 2e-14), c(2e-14, 4e-14)))
  expect_true(invariant(c(1, 2) * 1e-14, c(1, 2) * 1e-14 * (1 + 1e-15)))
  # equal weights up to rounding of a few ulps, whatever their magnitude
  expect_true(invariant(c(1, 2), c(1, 2) * (1 + 1e-15)))
  expect_true(invariant(c(1, 2) * 1e6, c(1, 2) * 1e6 * (1 - 1e-15)))
  expect_false(invariant(c(1, 2), c(1, 2) * (1 + 1e-9)))
  # all-zero weights are equal
  expect_true(invariant(c(0, 0), c(0, 0)))
  # Each source leaf has an independent SD scale. A unit weight on one leaf
  # cannot hide zero versus 1e-26 on a second leaf whose SD can be 1e13.
  tiny <- 1e-13
  M <- rbind(c(1, 0, 0), c(0, 1, tiny), c(0, 0, 1))
  expect_false(.random_sd_shared_leaf_is_invariant(M, c("a", "a", "b"), 1:2, FALSE))
  expect_equal(sqrt(diag(M %*% diag(c(1, 1, 1/tiny)^2) %*% t(M)))[1:2],
    c(1, sqrt(2)), tolerance = 2e-15)
  expect_false(invariant(c(1, 0), c(1, 1e-26)))
  expect_true(invariant(c(1, 1e-26), c(1, 1e-26)*(1+1e-15)))
  expect_true(invariant(c(1e-26, 0), c(1e-26, 0)))
  # a correlated block certifies a shared leaf whose columns are one common
  # rescaling of their own fitted columns, and nothing else
  expect_true(.random_sd_shared_leaf_is_invariant(diag(3), c("a", "a", "b"), 1:2, TRUE))
  expect_false(.random_sd_shared_leaf_is_invariant(M, c("a", "a", "b"), 1:2, TRUE))

  # a shared leaf whose columns genuinely transform to different SDs is refused
  # also when the weights are of order 1 / sd(x)^2 for a predictor with a very
  # large SD (`flagFALSE:x` and `flagTRUE:x` share one SD, and only the TRUE
  # level picks up the induced term of `flag:x:z`)
  shared_leaf_samples <- function(x_sd){
    set.seed(11)
    df <- data.frame(
      x  = rnorm(48, 3 * x_sd, x_sd),
      z  = rnorm(48, 1, 1),
      id = factor(rep(paste0("g", 1:8), each = 6)),
      flag = rep(c(TRUE, FALSE), 24)
    )
    formula_result <- JAGS_formula(
      R_coded(~ 1 + x + z + diag(1 + flag + z + flag:z + flag:x + x:z + flag:x:z | id)), "mu", df,
      prior_list = list(
        intercept = prior("normal", list(0, 1)),
        x = prior("normal", list(0, 1)),
        z = prior("normal", list(0, 1))
      ),
      formula_scale = list(x = TRUE, z = TRUE),
      prior_random = prior_random(id = random_block(
        sd = prior("gamma", list(2, 2)), monitor = random_block_scale_monitor()
      ))
    )
    sd_names <- unique(unlist(lapply(formula_result$formula_design$random_effects, function(term){
      term$sd_parameter_names
    })))
    posterior <- matrix(
      rep(c(0, 0, 0, seq_along(sd_names) / 2), 3L), nrow = 3L, byrow = TRUE,
      dimnames = list(NULL, c("mu_intercept", "mu_x", "mu_z", sd_names))
    )
    make_random_scale_table_fit(formula_result, posterior)
  }
  shared <- "mu__xREx__id_flag__xXx__x"
  for(x_sd in c(2, 1e7, 1e8)){
    expect_error(
      transform_scale_samples(shared_leaf_samples(x_sd)),
      paste0("Random-effect SD column '", shared, "' cannot be unscaled because its shared design columns cannot be certified to have a single SD on the original scale."),
      fixed = TRUE, info = paste("sd(x) =", x_sd)
    )
  }
})

test_that("unequal shared logical-column SDs refuse even when a different source leaf has a tiny weight", {

  data <- expand.grid(x = c(-1, 1), z = c(-1, 1), flag = c(FALSE, TRUE),
    id = letters[1:4], repeat_row = 1:2, KEEP.OUT.ATTRS = FALSE)
  data$z <- data$z + 1e-13
  data$id <- factor(data$id)
  ratio <- mean(data$z) / stats::sd(data$z)
  expect_true(ratio != 0)
  for(extra in c(TRUE, FALSE)){
    formula <- if(extra) R_coded(~1+diag(1+x:flag+z:x+z:x:flag|id)) else R_coded(~1+diag(1+x:flag+z:x|id))
    compiled <- JAGS_formula(formula, "mu", data, list(intercept = prior("normal", list(0, 1))),
      formula_scale = list(z = TRUE), prior_random = prior_random(id = random_block(
        sd = prior("gamma", list(2, 2)), monitor = random_block_scale_monitor(),
        terms = if(extra) list("x:flag:z" = prior("gamma", list(2, 2*abs(ratio)))) else NULL)))
    term <- compiled$formula_design$random_effects[[1L]]
    factors <- attr(stats::terms(term$term_formula), "factors")
    find_term <- function(vars) which(vapply(seq_len(ncol(factors)), function(i)
      setequal(rownames(factors)[factors[, i] > 0], vars), logical(1)))
    own <- which(term$assign == find_term(c("x", "flag")))
    false_column <- own[colSums(abs(term$model_matrix[!data$flag, own, drop = FALSE])) > 0]
    true_column <- own[colSums(abs(term$model_matrix[data$flag, own, drop = FALSE])) > 0]
    xz <- which(term$assign == find_term(c("x", "z")))
    expect_length(false_column, 1L); expect_length(true_column, 1L); expect_length(xz, 1L)
    ref <- diag(ncol(term$model_matrix))
    ref[c(false_column, true_column), xz] <- -ratio
    ref[xz, xz] <- 1/stats::sd(data$z)
    leaves <- unique(term$sd_parameter_names)
    posterior <- matrix(1, 3L, length(leaves)+1L, dimnames = list(NULL, c("mu_intercept", leaves)))
    posterior[, "mu_intercept"] <- 0
    if(extra){
      three <- which(term$assign == find_term(c("x", "flag", "z")))
      expect_length(three, 1L)
      ref[true_column, three] <- -ratio
      ref[three, three] <- 1/stats::sd(data$z)
      posterior[, term$sd_parameter_names[three]] <- 1/abs(ratio)
    }
    spec <- .bt_random_effect_unscale_design_spec(term, data)
    A <- .bt_formula_unscale_design_transform(spec, compiled$formula_scale, "mu")$matrix
    expect_identical(A[ref == 0], ref[ref == 0])
    expect_lt(max(abs(A[ref != 0]/ref[ref != 0]-1)), 2e-15)
    tau <- posterior[1L, term$sd_parameter_names]
    expected <- sqrt(diag(ref %*% diag(tau^2) %*% t(ref)))[c(false_column, true_column)]
    expect_equal(unname(expected), if(extra) c(1, sqrt(2)) else rep(sqrt(1+ratio^2), 2L), tolerance = 2e-15)
    fit <- make_random_scale_table_fit(compiled, posterior)
    shared <- term$sd_parameter_names[false_column]
    raw <- JAGS_estimates_table(fit, random_effects_summary = "raw", remove_diagnostics = TRUE)
    expect_equal(as.data.frame(raw)["(mu) id: sd(x:flag)", "Mean"], 1, tolerance = 0)
    fitted <- as_mixed_posteriors(fit, leaves, transform_scaled = FALSE)
    expect_equal(as.numeric(fitted[[shared]]), rep(1, 3L), tolerance = 0)
    if(extra){
      for(request in list(
        function() transform_scale_samples(fit),
        function() as_mixed_posteriors(fit, leaves, transform_scaled = TRUE)
      )){
        refusal <- expect_error(request(), class = "BayesTools_formula_transform_unavailable")
        expect_identical(refusal$reason, "original_scale_not_representable")
      }
      # only the SD of the shared leaf is unavailable (with its note); the other SDs keep their original-scale values
      original <- JAGS_estimates_table(fit, transform_scaled = TRUE, remove_diagnostics = TRUE)
      sd_rows <- rownames(original)[grep("sd(", rownames(original), fixed = TRUE)]
      sd_means <- stats::setNames(as.data.frame(original)[sd_rows, "Mean"], sd_rows)
      expect_identical(names(sd_means)[is.na(sd_means)], "(mu) sd(x:flag)")
      expect_identical(names(attr(original, "footnotes")), "(mu) sd(x:flag)")
      expect_match(attr(original, "footnotes"), "its shared design columns cannot be certified to have a single SD", fixed = TRUE)
      reference_sd <- sqrt(diag(ref %*% diag(tau^2) %*% t(ref)))
      expect_equal(unname(sd_means[c("(mu) sd(intercept)", "(mu) sd(x:z)", "(mu) sd(x:flag:z)")]),
                   unname(reference_sd[c(1L, xz, three)]), tolerance = 1e-10)
    }else{
      expect_equal(unname(transform_scale_samples(fit)[, shared]), rep(expected[1L], 3L), tolerance = 2e-15)
    }
  }
})

# Mixed posteriors of the fixed and SD coordinates of a fitted block, on the
# fitted scale, and the same without the fitted block design in their formula
# state or without any formula state.
random_block_table_samples <- function(fit, parameters, design = c("block", "none", "state")){

  design <- match.arg(design)
  samples <- as_mixed_posteriors(fit, parameters, transform_scaled = FALSE)
  state <- .bt_formula_state_get(samples)
  if(identical(design, "none")){
    state$models[[1L]]$formula_design <- NULL
    samples <- .bt_formula_state_attach(samples, state)
  }else if(identical(design, "state")){
    samples <- .bt_meta_set(samples, "formula_state", NULL)
    for(parameter in names(samples)){
      samples[[parameter]] <- .bt_meta_set(samples[[parameter]], "formula_state", NULL)
    }
  }

  samples
}

random_block_table_stub <- function(parameters){

  stats::setNames(lapply(parameters, function(parameter){
    structure(
      list(BF = 2, prior_probs = c(0.5, 0.5), post_probs = c(0.4, 0.6)),
      class = c("list", "marginal_inference")
    )
  }), parameters)
}

test_that("ensemble and marginal tables unscale random-effect SDs through the block design", {


  df <- random_block_scale_data()
  grid <- expand.grid(f = factor(c("a", "b", "c")), x = c(-1, 0, 1, 2))
  setup <- random_block_scale_fit(
    R_coded(~ 1 + x + diag(1 + f + f:x | id)), df,
    prior_random(id = random_block(
      sd = prior("gamma", list(2, 2)), monitor = random_block_scale_monitor()
    ))
  )
  A <- random_block_unscale_reference(~ f + f:x, grid, mean(df$x), stats::sd(df$x))
  expected <- unname(sqrt(diag(A %*% diag(setup$tau^2) %*% t(A))))
  expect_gt(abs(expected[1L] - setup$tau[1L]), 5)
  parameters <- c("mu__xREx__id_intercept", "mu__xREx__id_f", "mu__xREx__id_f__xXx__x")
  formula_scale <- attr(setup$fit, "formula_scale")

  # the mixed posteriors that transform the SDs at their creation
  original <- as_mixed_posteriors(setup$fit, parameters, transform_scaled = TRUE)
  expect_equal(
    unname(c(mean(original[[1L]]), colMeans(original[[2L]]), colMeans(original[[3L]]))),
    expected, tolerance = 1e-10
  )

  # the tables transform the fitted-scale samples with the design their state carries
  samples <- random_block_table_samples(setup$fit, parameters)
  ensemble <- ensemble_estimates_table(
    samples, parameters, transform_scaled = TRUE, formula_scale = formula_scale
  )
  expect_equal(unname(ensemble[, "Mean"]), expected, tolerance = 1e-10)
  marginal <- marginal_estimates_table(
    samples, random_block_table_stub(parameters), parameters[1L],
    transform_scaled = TRUE, formula_scale = formula_scale
  )
  expect_equal(unname(marginal[1L, "Mean"]), expected[1L], tolerance = 1e-10)
})

test_that("a mixture unscales the random-effect SDs of each model with the design of its own block", {


  # the models share the formula and the SD parameters but not the design of
  # the block: `flag` is logical (two indicator columns of `flag:x` that share
  # one SD) in the first model and numeric in the second
  df <- random_block_scale_data()
  df$flag <- rep(c(TRUE, FALSE), 18)
  df_numeric <- df
  df_numeric$flag <- as.numeric(df$flag)
  m <- mean(df$x)
  s <- stats::sd(df$x)
  block <- prior_random(id = random_block(
    sd = prior("gamma", list(2, 2)), monitor = random_block_scale_monitor()
  ))
  first <- random_block_scale_fit(R_coded(~ 1 + x + diag(1 + flag + flag:x | id)), df, block)
  second <- random_block_scale_fit(
    R_coded(~ 1 + x + diag(1 + flag + flag:x | id)), df_numeric, block, tau = first$tau * 1.5
  )
  A_first <- random_block_unscale_reference(
    ~ flag + flag:x, expand.grid(flag = c(FALSE, TRUE), x = c(-1, 0, 1, 2)), m, s
  )
  A_second <- random_block_unscale_reference(
    ~ flag + flag:x, expand.grid(flag = c(0, 1), x = c(-1, 0, 1, 2)), m, s
  )
  expected_first <- unname(sqrt(diag(
    A_first %*% diag(first$tau[c(1L, 2L, 3L, 3L)]^2) %*% t(A_first)
  )))[1:3]
  expected_second <- unname(sqrt(diag(A_second %*% diag(second$tau^2) %*% t(A_second))))
  # the first model's design would give the second model's draws other SDs
  expect_gt(max(abs(expected_second - expected_first * 1.5)), 1)
  expect_identical(first$sd_names, second$sd_names)
  parameters <- first$sd_names
  formula_scale <- attr(first$fit, "formula_scale")

  models <- list(
    list(fit = first$fit, marglik = bridgesampling_object(0), prior_weights = 0.5),
    list(fit = second$fit, marglik = bridgesampling_object(0), prior_weights = 0.5)
  )
  # with and without fixed coefficients among the mixed parameters
  for(mixture_parameters in list(c("mu_intercept", "mu_x", parameters), parameters)){
    mixed <- mix_posteriors(
      models, mixture_parameters,
      stats::setNames(rep(list(c(FALSE, FALSE)), length(mixture_parameters)), mixture_parameters),
      seed = 1, n_samples = 40
    )
    state <- .bt_formula_state_get(mixed)
    expect_false(is.null(state))
    model <- state$model
    expect_setequal(model, 1:2)
    expect_false(is.null(state$models[[1L]]$formula_design$mu))
    expect_false(is.null(state$models[[2L]]$formula_design$mu))
    transformed <- .transform_scale_samples_list(mixed, formula_scale)
    got <- vapply(parameters, function(parameter) as.numeric(transformed[[parameter]]), numeric(length(model)))
    expect_equal(
      unname(got), unname(rbind(expected_first, expected_second)[model, ]), tolerance = 1e-10,
      info = paste(mixture_parameters, collapse = ",")
    )
  }

  # the model's own design is also what the tables use
  table <- ensemble_estimates_table(
    mixed, parameters, transform_scaled = TRUE, formula_scale = formula_scale
  )
  weights <- tabulate(model, 2L) / length(model)
  expect_equal(
    unname(table[, "Mean"]),
    as.numeric(weights %*% rbind(expected_first, expected_second)), tolerance = 1e-10
  )
})

test_that("tables without the fitted block design refuse random-effect SDs that pairing names cannot map", {


  df <- random_block_scale_data()
  grid <- expand.grid(f = factor(c("a", "b", "c")), x = c(-1, 0, 1, 2))
  m <- mean(df$x)
  s <- stats::sd(df$x)
  block <- prior_random(id = random_block(
    sd = prior("gamma", list(2, 2)), monitor = random_block_scale_monitor()
  ))
  parameters <- list(
    c("mu__xREx__id_intercept", "mu__xREx__id_f", "mu__xREx__id_f__xXx__x"),
    c("mu__xREx__id_intercept", "mu__xREx__id_f", "mu__xREx__id_x", "mu__xREx__id_f__xXx__x"),
    c("mu__xREx__id_intercept", "mu__xREx__id_x")
  )

  # `f` and `f:x` without `x`: the induced shifts of the intercept and of the
  # factor levels are not carried by coefficient names
  setup <- random_block_scale_fit(R_coded(~ 1 + x + diag(1 + f + f:x | id)), df, block)
  formula_scale <- attr(setup$fit, "formula_scale")
  for(design in c("none", "state")){
    samples <- random_block_table_samples(setup$fit, parameters[[1L]], design)
    refusal <- expect_error(
      ensemble_estimates_table(
        samples, parameters[[1L]], transform_scaled = TRUE, formula_scale = formula_scale
      ),
      class = "BayesTools_formula_transform_unavailable"
    )
    expect_identical(refusal$reason, "random_effect_design_unavailable")
    expect_identical(
      conditionMessage(refusal),
      paste0(
        "Cannot transform 'mu__xREx__id_intercept', 'mu__xREx__id_f[1]', 'mu__xREx__id_f[2]', ",
        "'mu__xREx__id_f__xXx__x[1]', 'mu__xREx__id_f__xXx__x[2]', 'mu__xREx__id_f__xXx__x[3]' ",
        "to the original predictor scale: the samples carry no fitted design of the ",
        "random-effect block 'id' of formula parameter 'mu', which is needed to map its ",
        "SDs to the original predictor scale. Create the samples with as_mixed_posteriors() ",
        "or mix_posteriors() from fits that carry their formula design; mixed posteriors of a ",
        "model without a fitted design cannot be mapped to the original predictor scale."
      )
    )
    expect_error(
      marginal_estimates_table(
        samples, random_block_table_stub(parameters[[1L]]), parameters[[1L]][1L],
        transform_scaled = TRUE, formula_scale = formula_scale
      ),
      class = "BayesTools_formula_transform_unavailable"
    )
  }
  # fixed coefficients do not depend on the design of the random blocks
  expect_no_error(ensemble_estimates_table(
    random_block_table_samples(setup$fit, "mu_x", "none"), "mu_x",
    transform_scaled = TRUE, formula_scale = formula_scale
  ))

  # blocks that pairing coefficient names maps exactly keep their values
  cases <- list(
    list(~ 1 + x + diag(1 + f * x | id), ~ f * x, parameters[[2L]]),
    list(~ 1 + x + diag(1 + x | id), ~ x, parameters[[3L]])
  )
  for(case in cases){
    setup <- random_block_scale_fit(case[[1L]], df, block)
    A <- random_block_unscale_reference(case[[2L]], grid, m, s)
    expected <- unname(sqrt(diag(A %*% diag(setup$tau^2, nrow = length(setup$tau)) %*% t(A))))
    for(design in c("none", "state")){
      samples <- random_block_table_samples(setup$fit, case[[3L]], design)
      table <- ensemble_estimates_table(
        samples, case[[3L]], transform_scaled = TRUE,
        formula_scale = attr(setup$fit, "formula_scale")
      )
      expect_equal(
        unname(table[, "Mean"]), expected, tolerance = 1e-10,
        info = paste(deparse(case[[1L]]), design)
      )
    }
  }
})

test_that("a logical predictor in a block with a scaled slope is refused without the block design and mapped with it", {


  # `flagFALSE:x` and `flagTRUE:x` share one term name: pairing names finds the
  # partner `flag` of both, but their induced terms are different
  df <- random_block_scale_data()
  df$flag <- rep(c(TRUE, FALSE), 18)
  grid <- expand.grid(flag = c(FALSE, TRUE), x = c(-1, 0, 1, 2))
  block <- prior_random(id = random_block(
    sd = prior("gamma", list(2, 2)), monitor = random_block_scale_monitor()
  ))
  setup <- random_block_scale_fit(R_coded(~ 1 + x + diag(1 + flag + flag:x | id)), df, block)
  A <- random_block_unscale_reference(~ flag + flag:x, grid, mean(df$x), stats::sd(df$x))
  expected <- unname(sqrt(diag(A %*% diag(setup$tau[c(1L, 2L, 3L, 3L)]^2) %*% t(A))))[1:3]
  expect_gt(abs(expected[1L] - setup$tau[1L]), 5)
  parameters <- setup$sd_names
  expect_identical(length(parameters), 3L)
  formula_scale <- attr(setup$fit, "formula_scale")
  tables <- function(samples){
    ensemble_estimates_table(
      samples, parameters, transform_scaled = TRUE, formula_scale = formula_scale
    )
  }

  # without the design the pairing of names would report 0.5 / 10.7 / 1.02
  for(design in c("none", "state")){
    samples <- random_block_table_samples(setup$fit, parameters, design)
    refusal <- expect_error(tables(samples), class = "BayesTools_formula_transform_unavailable")
    expect_identical(refusal$reason, "random_effect_design_unavailable")
    expect_identical(
      conditionMessage(refusal),
      paste0(
        "Cannot transform 'mu__xREx__id_intercept', 'mu__xREx__id_flag', ",
        "'mu__xREx__id_flag__xXx__x' to the original predictor scale: the samples carry ",
        "no fitted design of the random-effect block 'id' of formula parameter 'mu', ",
        "which is needed to map its SDs to the original predictor scale. Create the ",
        "samples with as_mixed_posteriors() or mix_posteriors() from fits that carry their ",
        "formula design; mixed posteriors of a model without a fitted design cannot be mapped ",
        "to the original predictor scale."
      )
    )
    expect_error(
      marginal_estimates_table(
        samples, random_block_table_stub(parameters), parameters[1L],
        transform_scaled = TRUE, formula_scale = formula_scale
      ),
      class = "BayesTools_formula_transform_unavailable"
    )
  }

  # with the design: mixed posteriors, and a mixture of the SDs alone
  expect_equal(
    unname(tables(random_block_table_samples(setup$fit, parameters, "block"))[, "Mean"]),
    expected, tolerance = 1e-10
  )
  original <- as_mixed_posteriors(setup$fit, parameters, transform_scaled = TRUE)
  expect_equal(
    unname(vapply(original, function(x) mean(as.matrix(x)[, 1L]), numeric(1))),
    expected, tolerance = 1e-10
  )
  mixed <- mix_posteriors(
    list(list(fit = setup$fit, marglik = bridgesampling_object(0), prior_weights = 1)),
    parameters, stats::setNames(rep(list(FALSE), length(parameters)), parameters),
    seed = 1, n_samples = 3
  )
  expect_false(is.null(.bt_formula_state_get(mixed)))
  expect_equal(unname(tables(mixed)[, "Mean"]), expected, tolerance = 1e-10)

  # `(0 + x | g)` documents its drop of the implied intercept: the design path
  # and a mixture of its SDs alone report tau / sd(x); without the design the
  # block is refused, since pairing names is not its documented map either
  s <- stats::sd(df$x)
  setup <- random_block_scale_fit(~ 1 + x + diag(0 + x | id), df, block)
  expect_equal(
    unname(transform_scale_samples(setup$fit)[1L, setup$sd_names]),
    setup$tau / s, tolerance = 1e-12
  )
  mixed <- mix_posteriors(
    list(list(fit = setup$fit, marglik = bridgesampling_object(0), prior_weights = 1)),
    setup$sd_names, stats::setNames(rep(list(FALSE), 1L), setup$sd_names),
    seed = 1, n_samples = 3
  )
  formula_scale <- attr(setup$fit, "formula_scale")
  expect_equal(
    unname(ensemble_estimates_table(
      mixed, setup$sd_names, transform_scaled = TRUE, formula_scale = formula_scale
    )[, "Mean"]),
    setup$tau / s, tolerance = 1e-12
  )
  refusal <- expect_error(
    ensemble_estimates_table(
      random_block_table_samples(setup$fit, setup$sd_names, "none"), setup$sd_names,
      transform_scaled = TRUE, formula_scale = formula_scale
    ),
    class = "BayesTools_formula_transform_unavailable"
  )
  expect_identical(refusal$reason, "random_effect_design_unavailable")
  expect_match(conditionMessage(refusal), "which is needed to map its SDs to the original predictor scale", fixed = TRUE)
})

test_that("a mixture of random-effect SDs with a model that has no formula design attaches no state", {


  df <- random_block_scale_data()
  setup <- random_block_scale_fit(
    ~ 1 + x + diag(1 + x | id), df,
    prior_random(id = random_block(
      sd = prior("gamma", list(2, 2)), monitor = random_block_scale_monitor()
    ))
  )
  plain <- structure(
    list(
      mcmc = coda::mcmc.list(coda::mcmc(cbind(theta = seq(-1, 1, length.out = 20)))),
      sample = 20L, monitor = "theta"
    ),
    class = "BayesTools_fit"
  )
  attr(plain, "prior_list") <- list(theta = prior("normal", list(0, 1)))
  plain <- attach_test_parameter_map(plain)

  mixed <- mix_posteriors(
    list(
      list(fit = setup$fit, marglik = bridgesampling_object(0), prior_weights = 0.5),
      list(fit = plain, marglik = bridgesampling_object(0), prior_weights = 0.5)
    ),
    setup$sd_names, stats::setNames(rep(list(c(FALSE, FALSE)), 2L), setup$sd_names),
    seed = 1, n_samples = 20
  )
  expect_s3_class(mixed, "mixed_posteriors")
  expect_null(.bt_formula_state_get(mixed))
  # the SDs of an exactly paired block are still unscaled by pairing names
  table <- ensemble_estimates_table(
    mixed, setup$sd_names, transform_scaled = TRUE,
    formula_scale = attr(setup$fit, "formula_scale")
  )
  expect_identical(nrow(table), 2L)
})

test_that("the no-design gate admits a block only when pairing names gives its design-derived map", {


  set.seed(7)
  df <- data.frame(
    x  = rnorm(60, 10, 2),
    z  = rnorm(60, -3, 1.5),
    f  = factor(rep(c("a", "b", "c"), 20)),
    id = factor(rep(paste0("g", 1:10), each = 6)),
    flag = rep(c(TRUE, FALSE), 30)
  )
  df$xc <- df$x - mean(df$x)
  df$xs <- rep(c(-3, -2, -1, 0, 1, 2, 3, -3.5, 3.5, 0), 6)

  # shapes: random-effect block, the fixed predictors, the scaled predictors,
  # and the contrasts of the block
  shape <- function(block, fixed, scaled = fixed, contrasts = NULL){
    list(block = block, fixed = fixed, scaled = scaled, contrasts = contrasts)
  }
  shapes <- list(
    shape("diag(1 + x | id)", "x"),
    shape("diag(1 + f * x | id)", "x"),
    shape("diag(1 + f + f:x | id)", "x"),
    shape("diag(1 + f:x | id)", "x"),
    shape("diag(0 + x | id)", "x"),
    shape("diag(0 + f + f:x | id)", "x"),
    shape("diag(0 + f + x + f:x | id)", "x"),
    shape("diag(1 + flag * x | id)", "x"),
    shape("diag(1 + flag + flag:x | id)", "x"),
    shape("diag(0 + flag + flag:x | id)", "x"),
    shape("diag(0 + flag:x | id)", "x"),
    shape("diag(1 + x * z | id)", c("x", "z")),
    shape("diag(1 + x:z | id)", c("x", "z")),
    shape("diag(1 + x + x:z | id)", c("x", "z")),
    shape("diag(1 + x + z + x:z | id)", c("x", "z"), "x"),
    shape("diag(1 + x:z | id)", c("x", "z"), "x"),
    shape("diag(1 + f * x * z | id)", c("x", "z")),
    shape("diag(1 + f + x + z + f:z + x:z + f:x:z | id)", c("x", "z")),
    shape("diag(1 + flag + z + flag:z + flag:x + x:z + flag:x:z | id)", c("x", "z")),
    shape("(1 + f + f:x | id)", "x"),
    shape("(1 + f * x | id)", "x"),
    shape("diag(1 + xc | id)", "xc"),
    shape("diag(1 + f + f:xc | id)", "xc"),
    shape("diag(1 + xs | id)", "xs"),
    shape("diag(1 + flag * x | id)", c("x", "flag")),
    shape("diag(1 + flag + flag:x | id)", c("x", "flag")),
    shape("diag(1 + f * x | id)", "x", contrasts = c(f = "orthonormal")),
    shape("diag(1 + f + f:x | id)", "x", contrasts = c(f = "orthonormal")),
    shape("diag(1 + f * x | id)", "x", contrasts = c(f = "meandif")),
    shape("diag(1 + f + f:x | id)", "x", contrasts = c(f = "meandif")),
    shape("diag(1 + f * x | id)", "x", contrasts = c(f = "independent")),
    shape("diag(0 + f + f:x | id)", "x", contrasts = c(f = "independent"))
  )

  problems <- character()
  admitted <- character()
  refused <- character()
  checked <- 0L
  # every shape in R coding (BayesTools 0.5.0 for a block with an intercept)
  # and in declared coding
  for(coding in c("R", "declared")) for(case in shapes){
    coded <- if(coding == "R") R_coded else identity
    label <- paste0(
      if(coding == "declared") "declared: ",
      case$block, " [", paste(case$fixed, collapse = ","), "; scaled ",
      paste(case$scaled, collapse = ","), "]",
      if(!is.null(case$contrasts)) paste0(" ", unname(case$contrasts))
    )
    formula <- coded(stats::as.formula(paste("~ 1 +", paste(case$fixed, collapse = " + "), "+", case$block)))
    prior_list <- c(
      list(intercept = prior("normal", list(0, 1))),
      stats::setNames(lapply(case$fixed, function(variable) prior("normal", list(0, 1))), case$fixed)
    )
    formula_result <- JAGS_formula(
      formula, "mu", df, prior_list = prior_list,
      formula_scale = stats::setNames(rep(list(TRUE), length(case$scaled)), case$scaled),
      prior_random = prior_random(id = random_block(
        sd = prior("gamma", list(2, 2)), monitor = random_block_scale_monitor(),
        contrasts = case$contrasts
      ))
    )
    design <- formula_result$formula_design
    parameter_scale <- formula_result$formula_scale
    sd_names <- unique(unlist(lapply(design$random_effects, function(term) term$sd_parameter_names)))
    groups <- .random_sd_column_unscale_groups(sd_names, parameter_scale, "mu")
    for(group in groups){
      checked <- checked + 1L
      gate <- .random_sd_name_map_is_exact(group$column_terms, parameter_scale, "mu")
      by_name <- .random_sd_unscale_matrix(group$column_terms, parameter_scale, "mu")
      by_design <- tryCatch(.random_sd_unscale_matrix(
        group$column_terms, parameter_scale, "mu",
        random_term = .random_sd_design_block(design, group$group_key, group$leaf_names),
        source_data = design$source_data
      ), BayesTools_formula_transform_unavailable = function(condition){
        if(!identical(condition$reason, "original_scale_not_representable")) stop(condition)
        condition
      })
      if(gate){
        admitted <- c(admitted, label)
        if(!isTRUE(all.equal(unname(by_name), unname(by_design), tolerance = 1e-10))){
          problems <- c(problems, label)
        }
      }else{
        refused <- c(refused, label)
      }
    }
  }

  # the gate never admits a block whose pairing of names differs from its design map
  expect_identical(problems, character())
  expect_gt(checked, 30L)
  expect_gt(length(admitted), 10L)
  expect_true("diag(1 + x | id) [x; scaled x]" %in% admitted)
  expect_true("diag(1 + f * x | id) [x; scaled x]" %in% admitted)
  # blocks whose induced terms the pairing of names misses or cannot tell apart
  expect_true("diag(1 + f + f:x | id) [x; scaled x]" %in% refused)
  expect_true("diag(1 + flag + flag:x | id) [x; scaled x]" %in% refused)
  expect_true("diag(1 + flag + z + flag:z + flag:x + x:z + flag:x:z | id) [x,z; scaled x,z]" %in% refused)
  # declared coding codes `f:x` by the contrast of `f`, whose columns pair by
  # name; a logical keeps the coding of BayesTools 0.5.0 in both codings
  expect_true("declared: diag(1 + f + f:x | id) [x; scaled x]" %in% admitted)
  expect_true("declared: diag(1 + flag + flag:x | id) [x; scaled x]" %in% refused)
})

test_that("shared random-effect SD leaves keep one coordinate per design column in the name-paired map", {


  # the columns of one shared leaf have one term name; each is its own coordinate
  # and puts no weight on the others
  scale_list <- list(mu_x = list(mean = 10, sd = 2))
  M <- .build_unscale_matrix_by_names(
    c("mu_intercept", "mu_flag", "mu_flag__xXx__x", "mu_flag__xXx__x"),
    scale_list, "mu"
  )
  # Row mu_flag: 1 on its own column and, on each of the two interaction columns
  # of the shared leaf, -mean / sd = -10 / 2 = -5. Both columns carry the
  # constant, which is the only part the exact map drops, so the weight is the
  # same on both and neither column puts weight on the other.
  expect_equal(
    unname(M),
    rbind(
      c(1, 0, 0, 0),
      c(0, 1, -5, -5),
      c(0, 0, 0.5, 0),
      c(0, 0, 0, 0.5)
    ),
    tolerance = 1e-14
  )
  # without a duplicate the map is the same
  expect_equal(
    unname(.build_unscale_matrix_by_names(
      c("mu_intercept", "mu_flag", "mu_flag__xXx__x"), scale_list, "mu"
    )),
    rbind(c(1, 0, 0), c(0, 1, -5), c(0, 0, 0.5)),
    tolerance = 1e-14
  )

  # blocks with a shared leaf that keep the documented drop: the SD of the
  # leaf is the common per-column value tau / sd(x)
  df <- random_block_scale_data()
  df$flag <- rep(c(TRUE, FALSE), 18)
  s <- stats::sd(df$x)
  block <- prior_random(id = random_block(
    sd = prior("gamma", list(2, 2)), monitor = random_block_scale_monitor()
  ))
  setup <- random_block_scale_fit(R_coded(~ 1 + x + diag(0 + flag:x | id)), df, block, tau = 0.8)
  expect_identical(length(setup$sd_names), 1L)
  expect_equal(
    unname(transform_scale_samples(setup$fit)[1L, setup$sd_names]), 0.8 / s, tolerance = 1e-12
  )

  # `0 + flag + flag:x` codes `flag` by `flagTRUE` only (a block without an
  # intercept keeps the contrast coding of its factors), so the induced term of
  # the `flagFALSE:x` column on `1 - flag` has no column: the block has no
  # original-scale representation. Its fallback pairs the false indicator with
  # the true indicator, so original-scale values are unavailable.
  setup <- random_block_scale_fit(~ 1 + x + diag(0 + flag + flag:x | id), df, block, tau = c(0.5, 0.8),
    compile = JAGS_formula_as_050)
  term <- setup$formula_result$formula_design$random_effects[[1L]]
  expect_identical(term$raw_column_names, c("flagTRUE", "flagFALSE:x", "flagTRUE:x"))
  refusal <- expect_error(
    .bt_formula_unscale_design_transform(
      .bt_random_effect_unscale_design_spec(term, setup$formula_result$formula_design$source_data),
      setup$formula_result$formula_scale, "mu"
    ),
    class = "BayesTools_formula_transform_unavailable"
  )
  expect_identical(refusal$reason, "original_scale_not_representable")
  expect_identical(refusal$terms, "flag:x")
  refusal <- expect_error(transform_scale_samples(setup$fit),
    class = "BayesTools_formula_transform_unavailable")
  expect_identical(refusal$reason, "original_scale_not_representable")

  # a block without an intercept is mapped by its design when its scaled design
  # lies in the column space of its original one (full indicator coding of `f`)
  grid <- expand.grid(f = factor(c("a", "b", "c")), x = c(-1, 0, 1, 2))
  setup <- random_block_scale_fit(
    ~ 1 + x + diag(0 + f + f:x | id), df,
    prior_random(id = random_block(
      sd = prior("gamma", list(2, 2)), monitor = random_block_scale_monitor(),
      contrasts = c(f = "independent")
    ))
  )
  A <- random_block_unscale_reference(~ 0 + f + f:x, grid, mean(df$x), s, list(f = diag(3)))
  expect_identical(nrow(A), 6L)
  expect_equal(
    unname(transform_scale_samples(setup$fit)[1L, setup$sd_names]),
    unname(sqrt(diag(A %*% diag(setup$tau^2) %*% t(A)))), tolerance = 1e-10
  )

  # unchanged: `(0 + x | g)` and the block of a logical predictor with a representable design
  setup <- random_block_scale_fit(~ 1 + x + diag(0 + x | id), df, block, tau = 0.5)
  expect_equal(unname(transform_scale_samples(setup$fit)[1L, setup$sd_names]), 0.5 / s, tolerance = 1e-12)
  grid <- expand.grid(flag = c(FALSE, TRUE), x = c(-1, 0, 1, 2))
  setup <- random_block_scale_fit(R_coded(~ 1 + x + diag(1 + flag + flag:x | id)), df, block)
  A <- random_block_unscale_reference(~ flag + flag:x, grid, mean(df$x), s)
  expect_equal(
    unname(transform_scale_samples(setup$fit)[1L, setup$sd_names]),
    unname(sqrt(diag(A %*% diag(setup$tau[c(1L, 2L, 3L, 3L)]^2) %*% t(A))))[1:3],
    tolerance = 1e-10
  )
})

# A synthetic fit whose posterior draws of the random-effect SDs are draws of their
# gamma(2, 2) priors (fitted scale), so that on the original scale they follow the
# prior law of the original-scale SDs: a hypothesis on such an SD has a Bayes factor
# near 1 exactly when the prior law is the law of the original-scale SD.
random_block_prior_draw_fit <- function(formula, data, variable = "x", n = 4000L, seed = 21,
                                        sd_prior = prior("gamma", list(2, 2)),
                                        rsd = function(n) stats::rgamma(n, 2, 2)){

  formula_result <- JAGS_formula(
    formula, "mu", data,
    prior_list = stats::setNames(
      list(prior("normal", list(0, 1)), prior("normal", list(0, 1))),
      c("intercept", variable)
    ),
    formula_scale = stats::setNames(list(TRUE), variable),
    prior_random = prior_random(id = random_block(
      sd = sd_prior, monitor = random_block_scale_monitor()
    ))
  )
  sd_names <- unlist(lapply(formula_result$formula_design$random_effects, function(term){
    unique(term$sd_parameter_names)
  }))
  set.seed(seed)
  posterior <- cbind(
    matrix(
      stats::rnorm(n * 2L, 0, 0.3), n, 2L,
      dimnames = list(NULL, c("mu_intercept", paste0("mu_", variable)))
    ),
    matrix(
      rsd(n * length(sd_names)), n, length(sd_names),
      dimnames = list(NULL, sd_names)
    )
  )

  list(
    formula_result = formula_result,
    fit = make_random_scale_table_fit(formula_result, posterior),
    sd_names = sd_names,
    n = n
  )
}

random_block_density_ordinate <- function(density, values){

  vapply(values, function(value){
    exp(prior_density_ordinate(density, value)$log_density)
  }, numeric(1))
}

# Monte Carlo bound of the log Bayes factor of an event with probability p
# under draws that follow the prior: four standard errors of the log odds.
random_block_bf_bound <- function(p, n){

  4 * sqrt(1 / (n * p * (1 - p)))
}

test_that("the prior law of a pure-rescaling random-effect SD is the fitted law rescaled and the composite SD is refused", {


  df <- random_block_scale_data()
  s <- stats::sd(df$x)
  setup <- random_block_prior_draw_fit(~ 1 + x + diag(1 + x | id), df)
  sd_intercept <- "mu__xREx__id_intercept"
  sd_slope <- "mu__xREx__id_x"
  mixed <- as_mixed_posteriors(setup$fit, setup$sd_names, transform_scaled = TRUE)

  # the stored density of the slope SD is the fitted gamma(2, 2) rescaled: the
  # original-scale SD is tau / sd(x), a pure rescaling (exact ordinates)
  grid <- seq(0.02, 3, length.out = 60)
  densities <- posterior_metadata(mixed, "prior_densities")
  expect_equal(
    random_block_density_ordinate(densities[[sd_slope]], grid),
    stats::dgamma(grid * s, 2, 2) * s, tolerance = 1e-8
  )
  context <- posterior_metadata(mixed, "prior_context")
  expect_false(is.null(context$formula_design$mu))
  marginal <- marginal_posterior(mixed, sd_slope, use_formula = FALSE, prior_samples = TRUE)
  marginal_density <- posterior_metadata(marginal, "prior_density")
  expect_equal(
    random_block_density_ordinate(marginal_density, grid),
    stats::dgamma(grid * s, 2, 2) * s, tolerance = 1e-8
  )
  # prior mass of `sd(x) > 0.5`, and the Bayes factor of posterior = prior draws
  mass <- stats::integrate(
    function(values) random_block_density_ordinate(marginal_density, values), 0.5, Inf
  )$value
  p <- stats::pgamma(0.5 * s, 2, 2, lower.tail = FALSE)
  expect_equal(mass, p, tolerance = 1e-6)
  hypothesis <- as.data.frame(hypothesis_BF(
    marginal, hypothesis = paste0(sd_slope, " > 0.5"), parameter = sd_slope
  ))
  expect_lt(abs(log(hypothesis$BF10)), random_block_bf_bound(p, setup$n))

  # the intercept SD combines the fitted SDs of the intercept and of the slope
  # (mean(x) differs from 0): its law is not the one of a fitted SD
  expect_gt(abs(mean(df$x)), 1)
  expect_null(densities[[sd_intercept]])
  entry <- posterior_metadata(densities, "measure_unavailable")
  expect_identical(entry$column, sd_intercept)
  expect_identical(entry$cause, "random_sd_prior_law_unavailable")
  element <- mixed[[sd_intercept]]
  refusal <- expect_error(
    posterior_measure_check(element, "prior_density"),
    class = "BayesTools_formula_measure_unavailable"
  )
  expect_identical(refusal$reason, "random_sd_prior_law_unavailable")
  refusals <- list(
    marginal = function() marginal_posterior(mixed, sd_intercept, use_formula = FALSE, prior_samples = TRUE),
    plot = function() plot_posterior(mixed, sd_intercept, plot_type = "ggplot", prior = TRUE)
  )
  for(label in names(refusals)){
    refusal <- expect_error(refusals[[label]](), class = "BayesTools_formula_measure_unavailable", info = label)
    expect_identical(refusal$reason, "random_sd_prior_law_unavailable", info = label)
  }
  # what does not read the prior law of the SD keeps working
  expect_no_error(marginal_posterior(mixed, sd_intercept, use_formula = FALSE, prior_samples = FALSE))
  expect_no_error(plot_posterior(mixed, sd_intercept, plot_type = "ggplot", prior = FALSE))
  table <- ensemble_estimates_table(mixed, c(sd_intercept, sd_slope))
  expect_identical(nrow(table), 2L)
  expect_true(all(is.finite(table[, "Mean"])))

  # the fitted-scale control is unchanged: the fitted gamma(2, 2) and a Bayes factor near 1
  control <- as_mixed_posteriors(setup$fit, setup$sd_names, transform_scaled = FALSE)
  control_marginal <- marginal_posterior(control, sd_slope, use_formula = FALSE, prior_samples = TRUE)
  expect_equal(
    random_block_density_ordinate(posterior_metadata(control_marginal, "prior_density"), grid),
    stats::dgamma(grid, 2, 2), tolerance = 1e-8
  )
  p_control <- stats::pgamma(1, 2, 2, lower.tail = FALSE)
  control_bf <- as.data.frame(hypothesis_BF(
    control_marginal, hypothesis = paste0(sd_slope, " > 1"), parameter = sd_slope
  ))$BF10
  expect_lt(abs(log(control_bf)), random_block_bf_bound(p_control, setup$n))
})

test_that("exact-zero means retain pure SD rescaling and nonzero subtraction-centered means refuse it", {


  # mean(x) is exactly zero: no term is induced in the intercept SD (c = 1)
  df <- data.frame(
    x  = rep(c(-3, -2, -1, 0, 1, 2, 3, -3.5, 3.5, 0), 4),
    id = factor(rep(paste0("g", 1:8), each = 5))
  )
  expect_true(mean(df$x) == 0)
  s <- stats::sd(df$x)
  setup <- random_block_prior_draw_fit(~ 1 + x + diag(1 + x | id), df)
  mixed <- as_mixed_posteriors(setup$fit, setup$sd_names, transform_scaled = TRUE)
  densities <- posterior_metadata(mixed, "prior_densities")
  grid <- seq(0.02, 3, length.out = 40)
  expect_equal(
    random_block_density_ordinate(densities[["mu__xREx__id_intercept"]], grid),
    stats::dgamma(grid, 2, 2), tolerance = 1e-8
  )
  expect_equal(
    random_block_density_ordinate(densities[["mu__xREx__id_x"]], grid),
    stats::dgamma(grid * s, 2, 2) * s, tolerance = 1e-8
  )
  marginal <- marginal_posterior(mixed, "mu__xREx__id_intercept", use_formula = FALSE, prior_samples = TRUE)
  p <- stats::pgamma(1, 2, 2, lower.tail = FALSE)
  hypothesis <- as.data.frame(hypothesis_BF(
    marginal, hypothesis = "mu__xREx__id_intercept > 1", parameter = "mu__xREx__id_intercept"
  ))
  expect_lt(abs(log(hypothesis$BF10)), random_block_bf_bound(p, setup$n))

  # Centering by subtraction leaves a nonzero mean and a retained design entry.
  # Its size does not establish a pure rescaling.
  df_centered <- random_block_scale_data()
  df_centered$xc <- df_centered$x - mean(df_centered$x)
  expect_true(mean(df_centered$xc) != 0 && abs(mean(df_centered$xc)) < 1e-12)
  setup <- random_block_prior_draw_fit(~ 1 + xc + diag(1 + xc | id), df_centered, variable = "xc")
  mixed <- as_mixed_posteriors(setup$fit, setup$sd_names, transform_scaled = TRUE)
  term <- setup$formula_result$formula_design$random_effects[[1L]]
  A <- BayesTools:::.random_sd_unscale_matrix(
    term$sd_parameter_names, setup$formula_result$formula_scale, "mu",
    random_term = term, source_data = df_centered
  )
  # The standardization computes the mean and SD with na.rm = TRUE; where R's
  # long double is double (Apple silicon), sd() with and without na.rm can
  # differ in the last bit.
  expect_identical(A[1L, 2L], -mean(df_centered$xc, na.rm = TRUE) / stats::sd(df_centered$xc, na.rm = TRUE))
  expect_true(A[1L, 2L] != 0)
  densities <- posterior_metadata(mixed, "prior_densities")
  expect_null(densities[["mu__xREx__id_intercept"]])
  refusal <- expect_error(
    marginal_posterior(mixed, "mu__xREx__id_intercept", use_formula = FALSE, prior_samples = TRUE),
    class = "BayesTools_formula_measure_unavailable"
  )
  expect_identical(refusal$reason, "random_sd_prior_law_unavailable")
})

test_that("a tiny nonzero predictor mean retains composite SD draws and prior-law refusal", {


  sd_names <- c("mu__xREx__id_intercept", "mu__xREx__id_x")
  base <- rep(c(-3, -2, -1, 1, 2, 3), 6L)
  tau0 <- c(0.25, 0.5, 1, 2)
  tau1 <- c(1e13, 4e13, 1e14, 2e14)
  for(shift in c(1e-13, 0)){
    data <- data.frame(x = base + shift, id = factor(rep(1:6, each = 6L)))
    setup <- random_block_scale_fit(
      ~ 1 + x + diag(1 + x | id), data,
      prior_random(id = random_block(
        sd = prior("gamma", list(2, 2)),
        terms = list(x = prior("gamma", list(2, 2e-14))),
        monitor = random_block_scale_monitor()
      ))
    )
    posterior <- cbind(mu_intercept = 0, mu_x = 0, tau0, tau1)
    colnames(posterior)[3:4] <- sd_names
    fit <- make_random_scale_table_fit(setup$formula_result, posterior)
    mixed <- as_mixed_posteriors(fit, sd_names, transform_scaled = TRUE)
    ratio <- mean(data$x) / stats::sd(data$x)
    expected <- sqrt(tau0^2 + ratio^2 * tau1^2)
    expect_equal(as.numeric(mixed[[sd_names[1L]]]), expected, tolerance = 1e-13)
    expect_equal(unname(transform_scale_samples(fit)[, sd_names[1L]]), expected,
                 tolerance = 1e-13)
    densities <- posterior_metadata(mixed, "prior_densities")
    if(shift != 0){
      expect_true(ratio != 0)
      expect_gt(max(expected - tau0), 5)
      expect_null(densities[[sd_names[1L]]])
      # Prior construction refuses here, before any region consumer is called.
      refusal <- expect_error(
        marginal_posterior(mixed, sd_names[1L], use_formula = FALSE, prior_samples = TRUE),
        class = "BayesTools_formula_measure_unavailable"
      )
      expect_identical(refusal$reason, "random_sd_prior_law_unavailable")
      quantities <- parameter_catalog(fit)$quantities
      key <- quantities$extraction_key[[match("(mu) sd(intercept)", quantities$canonical_name)]]
      expect_identical(key$source_type, "composite")
      expect_identical(BayesTools:::.bt_parameter_catalog_own_scale_dependencies(fit, key), sd_names)
      expect_true(all(sd_names %in% key$dependencies))
    }else{
      expect_identical(ratio, 0)
      grid <- c(0.25, 0.5, 1, 2)
      expect_equal(random_block_density_ordinate(densities[[sd_names[1L]]], grid),
                   stats::dgamma(grid, 2, 2), tolerance = 1e-8)
      s <- stats::sd(data$x)
      slope_grid <- stats::qgamma(c(0.1, 0.5, 0.9), 2, 2e-14) / s
      expect_equal(
        random_block_density_ordinate(densities[[sd_names[2L]]], slope_grid) /
          (stats::dgamma(slope_grid * s, 2, 2e-14) * s),
        rep(1, length(slope_grid)), tolerance = 1e-8
      )
    }
  }
})

# Data of a block with a nearly centered predictor `u` (mean / SD = `ratio`, SD
# 1e4) and a centered predictor `v` with a small SD (1e-3), so that the row of `v`
# in the original-scale map has the large entry 1 / sd(v) on its own coordinate
# and the entry -mean(u) / (sd(u) sd(v)) on the interaction `u:v`, `ratio / sd(v)`
# in size and 1e-12 times the diagonal at `ratio = 1e-12`. `q`, a non-centered
# scaled slope, makes a categorical recoding of `f:q` necessary.
random_block_nearly_centered_data <- function(ratio){

  set.seed(11)
  n <- 60L
  df <- data.frame(
    id = factor(rep(1:10, each = 6L)),
    f  = factor(rep(c("a", "b", "c"), length.out = n)),
    q  = rnorm(n, 10, 2)
  )
  u <- rnorm(n, 0, 1e4)
  u <- u - mean(u)
  v <- rnorm(n, 0, 1e-3)
  df$u <- u + ratio * stats::sd(u)
  df$v <- v - mean(v)

  df
}

# A synthetic fit of the block `rhs` over `u`, `v` (and `q`), whose SD draws are
# draws of their priors: gamma(2, 2) for every SD but the interaction `u:v`, whose
# prior scale is 1e13 times larger, so that a tiny entry on `u:v` matters.
random_block_nearly_centered_fit <- function(rhs, scaled, data, n = 4000L, seed = 21,
                                             coded = identity){

  formula_result <- JAGS_formula(
    coded(stats::as.formula(paste("~ 1 +", paste(scaled, collapse = " + "), "+ diag(", rhs, "| id)"))),
    "mu", data,
    prior_list = stats::setNames(
      rep(list(prior("normal", list(0, 1))), length(scaled) + 1L), c("intercept", scaled)
    ),
    formula_scale = stats::setNames(rep(list(TRUE), length(scaled)), scaled),
    prior_random = prior_random(id = random_block(
      sd = prior("gamma", list(2, 2)),
      terms = list("u:v" = prior("gamma", list(2, 2e-13))),
      monitor = random_block_scale_monitor()
    ))
  )
  term <- formula_result$formula_design$random_effects[[1L]]
  sd_names <- unique(term$sd_parameter_names)
  leaf <- function(name) sub("[[]([0-9]+)[]]$", "", name)
  prior_draws <- function(n){
    vapply(sd_names, function(name) rng(formula_result$prior_list[[leaf(name)]], n), numeric(n))
  }
  set.seed(seed)
  posterior <- cbind(
    matrix(
      stats::rnorm(n * (length(scaled) + 1L), 0, 0.3), n, length(scaled) + 1L,
      dimnames = list(NULL, paste0("mu_", c("intercept", scaled)))
    ),
    prior_draws(n)
  )

  list(
    formula_result = formula_result,
    term = term,
    data = data,
    fit = make_random_scale_table_fit(formula_result, posterior),
    sd_names = sd_names,
    leaves = unique(leaf(sd_names)),
    posterior = posterior[, sd_names, drop = FALSE],
    prior_draws = prior_draws
  )
}

# Elementary affine expansion for the C5 block, independently of the unscaler.
random_block_c5_reference <- function(setup){

  spec <- BayesTools:::.bt_random_effect_unscale_design_spec(setup$term, setup$data)
  cn <- BayesTools:::.bt_formula_unscale_coefficient_names(spec, "mu")
  A <- diag(length(cn))
  dimnames(A) <- list(cn, cn)
  i0 <- match("mu_intercept", cn)
  iu <- match("mu_u", cn)
  iv <- match("mu_v", cn)
  iuv <- match("mu_u__xXx__v", cn)
  mu <- mean(setup$data$u); su <- stats::sd(setup$data$u)
  mv <- mean(setup$data$v); sv <- stats::sd(setup$data$v)
  A[i0, iu] <- -mu / su; A[iu, iu] <- 1 / su
  A[i0, iv] <- -mv / sv; A[iv, iv] <- 1 / sv
  A[c(i0, iu, iv, iuv), iuv] <- c(mu * mv, -mv, -mu, 1) / (su * sv)
  iq <- grep("^mu_f__xXx__q", cn)
  if(length(iq)){
    ib <- c(i0, grep("^mu_f\\[", cn))
    # f:q is indicator coded; intercept/f use the persisted factor contrast.
    B <- cbind(1, spec$contrast_matrices$f)
    A[ib, iq] <- -mean(setup$data$q) / stats::sd(setup$data$q) * solve(B)
    A[iq, iq] <- diag(1 / stats::sd(setup$data$q), length(iq))
  }
  A
}

test_that("categorical recoding preserves tiny numeric affine entries across predictor units", {

  for(units in c(1e-3, 1, 1e3)){
    data <- random_block_nearly_centered_data(4e-13)
    data$v <- data$v * units
    setup <- random_block_nearly_centered_fit(
      "1 + f + f:q + u + v + u:v", c("q", "u", "v"), data, n = 12L, coded = R_coded
    )
    spec <- BayesTools:::.bt_random_effect_unscale_design_spec(setup$term, data)
    A <- BayesTools:::.bt_formula_unscale_design_transform(spec, setup$formula_result$formula_scale, "mu")$matrix
    ref <- random_block_c5_reference(setup)
    expect_identical(A[ref == 0], ref[ref == 0])
    expect_true(all(A[ref != 0] != 0))
    expect_lt(max(abs(A[ref != 0] / ref[ref != 0] - 1)), 2e-14)
    # Full covariance, including an independent correlated control.
    tau <- as.numeric(setup$posterior[1L, ])
    for(rho in c(0, 0.2)){
      R <- matrix(rho, length(tau), length(tau)); diag(R) <- 1
      Sigma <- R * outer(tau, tau)
      got <- A %*% Sigma %*% t(A)
      expected <- ref %*% Sigma %*% t(ref)
      expect_lt(max(abs(got - expected) / sqrt(outer(diag(expected), diag(expected)))), 3e-14)
    }
    expected <- sqrt(setup$posterior^2 %*% t(ref^2))
    got <- transform_scale_samples(setup$fit)[, setup$sd_names, drop = FALSE]
    expect_lt(max(abs(unname(got) / unname(expected) - 1)), 3e-14)
    mixed <- as_mixed_posteriors(setup$fit, setup$leaves, transform_scaled = TRUE)
    mixed_draws <- do.call(cbind, lapply(mixed, function(x) matrix(as.numeric(x), nrow = nrow(expected))))
    expect_identical(dim(mixed_draws), dim(expected))
    expect_lt(max(abs(unname(mixed_draws) / unname(expected) - 1)), 3e-14)
    catalog <- parameter_catalog(setup$fit)
    selection <- parameter_catalog_resolve(catalog, "(mu) sd(v)")
    expect_equal(as.numeric(as.matrix(parameter_draws(setup$fit, selection))), expected[, match("mu__xREx__id_v", setup$sd_names)],
      tolerance = 2e-14)
  }
})

test_that("categorical hierarchy and indicator partitions keep unrelated SD laws pure", {

  data <- expand.grid(f = letters[1:4], g = LETTERS[1:3], d1 = c(FALSE, TRUE),
    d2 = c(FALSE, TRUE), x = c(2, 5), KEEP.OUT.ATTRS = FALSE)
  data$f <- factor(data$f); data$g <- factor(data$g)
  data$id <- factor(rep(1:4, length.out = nrow(data)))
  for(coding in c("meandif", "orthonormal")) for(rhs in c(
    "f*g+f:x", "1+g+f:g+f:x", "1+g+f:g+f:x+d1+d2"
  )){
    compiled <- JAGS_formula(R_coded(stats::as.formula(paste("~1+x+diag(", rhs, "|id)"))), "mu", data,
      list(intercept = prior("normal", list(0, 1)), x = prior("normal", list(0, 1))),
      formula_scale = list(x = TRUE), prior_random = prior_random(id = random_block(
        sd = prior("gamma", list(2, 2)), contrasts = c(f = coding, g = coding),
        monitor = random_block_scale_monitor())))
    term <- compiled$formula_design$random_effects[[1L]]
    spec <- BayesTools:::.bt_random_effect_unscale_design_spec(term, data)
    A <- BayesTools:::.bt_formula_unscale_design_transform(spec, compiled$formula_scale, "mu")$matrix
    untouched <- grep("^mu_g\\[|^mu_d1$|^mu_d2$", rownames(A))
    slopes <- grep("^mu_f__xXx__x", colnames(A))
    # These effects cannot be induced by a function of f alone.
    expect_true(all(A[untouched, slopes, drop = FALSE] == 0))
    expect_identical(unname(rowSums(A[untouched, , drop = FALSE] != 0)), rep(1, length(untouched)))
    laws <- BayesTools:::.random_sd_original_scale_laws(compiled$formula_scale, "mu",
      BayesTools:::.bt_formula_design_random_unscale_view(compiled$formula_design))
    leaves <- unique(term$sd_parameter_names[untouched])
    expect_true(all(leaves %in% names(laws$scale)))
    expect_equal(unname(laws$scale[leaves]), rep(1, length(leaves)), tolerance = 0)
    # Coefficients within the f basis are rounded doubles of the closed-form
    # basis: no claim of exact orthogonality is made about those persisted doubles.
  }
})

test_that("source logical functions retain the elementary Boolean map on a nonproduct grid", {

  data <- expand.grid(f = letters[1:3], d1 = c(FALSE, TRUE), d2 = c(FALSE, TRUE),
    d3 = c(FALSE, TRUE), x = c(2, 5), KEEP.OUT.ATTRS = FALSE)
  data$f <- factor(data$f); data$id <- factor(rep(1:4, length.out = nrow(data)))
  compiled <- JAGS_formula(R_coded(~1+x+diag(1+d2+d1:d2+d1:x+d3+f|id)), "mu", data,
    list(intercept = prior("normal", list(0, 1)), x = prior("normal", list(0, 1))),
    formula_scale = list(x = TRUE), prior_random = prior_random(id = random_block(
      sd = prior("gamma", list(2, 2)), contrasts = c(f = "meandif"), monitor = random_block_scale_monitor())))
  term <- compiled$formula_design$random_effects[[1L]]
  spec <- BayesTools:::.bt_random_effect_unscale_design_spec(term, data)
  A <- BayesTools:::.bt_formula_unscale_design_transform(spec, compiled$formula_scale, "mu")$matrix
  factors <- attr(stats::terms(spec$formula), "factors")
  find_term <- function(vars) which(vapply(seq_len(ncol(factors)), function(i)
    setequal(rownames(factors)[factors[, i] > 0], vars), logical(1)))
  source <- which(spec$assign == find_term(c("d1", "x")))
  target <- which(spec$assign == find_term(c("d1", "d2")))
  expect_length(source, 2L); expect_length(target, 2L)
  ratio <- mean(data$x) / stats::sd(data$x)
  expected <- diag(nrow(A))
  expected[source, source] <- diag(1 / stats::sd(data$x), 2L)
  # FALSE/TRUE sources are 1-d1 and d1; d1 is the sum of its two d2 cells.
  expected[1L, source] <- c(-ratio, 0)
  expected[target, source] <- rbind(c(ratio, -ratio), c(ratio, -ratio))
  expect_identical(A[expected == 0], expected[expected == 0])
  expect_equal(unname(A), expected, tolerance = 2e-14)
})

test_that("random rank refusal precedes dropping and matrix support keeps its boundary", {

  data <- expand.grid(f = letters[1:3], f2 = c("u", "v"), x = c(2, 5), KEEP.OUT.ATTRS = FALSE)
  data$f <- factor(data$f); data$f2 <- factor(data$f2)
  data$id <- factor(rep(1:4, length.out = nrow(data)))
  priors <- list(intercept = prior("normal", list(0, 1)), x = prior("normal", list(0, 1)))
  block <- prior_random(id = random_block(sd = prior("gamma", list(2, 2)), monitor = random_block_scale_monitor()))
  compiled <- JAGS_formula(R_coded(~1+x+diag(0+x+x:f:f2|id)), "mu", data, priors,
    formula_scale = list(x = TRUE), prior_random = block)
  term <- compiled$formula_design$random_effects[[1L]]
  refusal <- expect_error(BayesTools:::.random_sd_unscale_matrix(term$sd_parameter_names,
    compiled$formula_scale, "mu", term, data), class = "BayesTools_formula_transform_unavailable")
  expect_identical(refusal$reason, "original_scale_not_identified")
  data$M <- I(cbind(a = data$x, b = seq_len(nrow(data))))
  data$M1 <- I(matrix(seq_len(nrow(data)), ncol = 1L))
  for(variable in c("M", "M1")){
    formula <- stats::as.formula(paste0("~1+x+diag(1+x+", variable, "+x:", variable, "|id)"))
    compiled <- JAGS_formula(formula, "mu", data, priors,
      formula_scale = list(x = TRUE), prior_random = block)
    term <- compiled$formula_design$random_effects[[1L]]
    request <- function() BayesTools:::.random_sd_unscale_matrix(term$sd_parameter_names,
      compiled$formula_scale, "mu", term, data)
    if(variable == "M"){
      expect_error(request(), class = "BayesTools_refit_required")
    }else{
      m <- mean(data$x); s <- stats::sd(data$x)
      expected <- diag(c(1, 1/s, 1, 1/s))
      expected[1L, 2L] <- expected[3L, 4L] <- -m/s
      expect_equal(unname(request()), expected, tolerance = 2e-15)
    }
  }
})

test_that("an entry of the original-scale map that the draws keep makes the SD a composite, however small beside its row", {


  # The SD of `v` reads the SD of `u:v` through the entry -mean(u) / (sd(u) sd(v))
  # of its row, which is 4e-13 times its large diagonal entry 1 / sd(v) and still
  # retained by both design-transform paths. With SD-prior scales 1e13
  # apart the entry decides the law of the SD, so it is a composite whose prior
  # law is refused; a relative threshold on the row made it a rescaling of the
  # fitted SD, with the prior event probability 0.46 where it is above 0.9.
  designs <- list(
    categorical_basis = list(rhs = "1 + f + f:q + u + v + u:v", scaled = c("q", "u", "v")),
    name_paired   = list(rhs = "1 + u + v + u:v",           scaled = c("u", "v"))
  )
  sd_v <- "mu__xREx__id_v"
  sd_uv <- "mu__xREx__id_u__xXx__v"
  for(method in names(designs)){
    design <- designs[[method]]
    setup <- random_block_nearly_centered_fit(
      design$rhs, design$scaled, random_block_nearly_centered_data(4e-13), coded = R_coded
    )
    formula_scale <- setup$formula_result$formula_scale
    spec <- BayesTools:::.bt_random_effect_unscale_design_spec(setup$term, setup$data)
    expect_identical(
      BayesTools:::.bt_formula_unscale_design_transform(spec, formula_scale, "mu")$method,
      method, info = method
    )

    A <- BayesTools:::.random_sd_unscale_matrix(
      column_terms = setup$term$sd_parameter_names, formula_scale = formula_scale,
      prefix = "mu", random_term = setup$term, source_data = setup$data
    )
    i_v <- match(sd_v, setup$term$sd_parameter_names)
    i_uv <- match(sd_uv, setup$term$sd_parameter_names)
    expect_gt(abs(A[i_v, i_v]), 900)
    expect_true(A[i_v, i_uv] != 0, info = method)
    expect_lt(abs(A[i_v, i_uv]) / abs(A[i_v, i_v]), 1e-12)
    expect_identical(which(A[i_v, ] != 0), c(i_v, i_uv), info = method)

    # the classification follows the matrix of the draws: a composite, refused
    laws <- BayesTools:::.random_sd_original_scale_laws(
      formula_scale, "mu",
      BayesTools:::.bt_formula_design_random_unscale_view(setup$formula_result$formula_design)
    )
    expect_identical(unname(laws$refused[sd_v]), "random_sd_prior_law_unavailable", info = method)
    expect_false(sd_v %in% names(laws$scale), info = method)
    expect_equal(laws$scale[[sd_uv]], abs(A[i_uv, i_uv]), tolerance = 1e-10)

    mixed <- as_mixed_posteriors(setup$fit, setup$leaves, transform_scaled = TRUE)
    densities <- posterior_metadata(mixed, "prior_densities")
    expect_null(densities[[sd_v]])
    expect_true(sd_v %in% posterior_metadata(densities, "measure_unavailable")$column, info = method)
    for(request in list(
      marginal = function() marginal_posterior(mixed, sd_v, use_formula = FALSE, prior_samples = TRUE),
      plot = function() plot_posterior(mixed, sd_v, plot_type = "ggplot", prior = TRUE)
    )){
      refusal <- expect_error(request(), class = "BayesTools_formula_measure_unavailable", info = method)
      expect_identical(refusal$reason, "random_sd_prior_law_unavailable", info = method)
    }

    # the draws keep the entry (the composite of the row), and it matters: the
    # prior probability that sd(v) exceeds 0.9 times its rescaling is far above
    # the one of the fitted law that the rescaling would give
    # Independent two-term expansion for this row, including the stored mean.
    composite <- function(tau) sqrt(tau[, sd_v]^2 +
      (mean(setup$data$u) / stats::sd(setup$data$u))^2 * tau[, sd_uv]^2) / stats::sd(setup$data$v)
    expect_equal(as.numeric(mixed[[sd_v]]), composite(setup$posterior), tolerance = 1e-10)
    threshold <- 0.9 * abs(A[i_v, i_v])
    expect_gt(mean(composite(setup$prior_draws(20000L)) > threshold), 0.9)
    expect_lt(stats::pgamma(0.9, 2, 2, lower.tail = FALSE), 0.5)

    # the catalog reads the same entry: the SD depends on the SD of `u:v`
    catalog <- parameter_catalog(setup$fit)$quantities
    key <- catalog$extraction_key[[match("(mu) sd(v)", catalog$canonical_name)]]
    expect_identical(key$source_type, "composite", info = method)
    expect_true(all(c(sd_v, sd_uv) %in%
      BayesTools:::.bt_parameter_catalog_own_scale_dependencies(setup$fit, key)), info = method)

    # Both paths retain the nonzero mean left by subtraction-centering.
    centered <- random_block_nearly_centered_fit(
      design$rhs, design$scaled, random_block_nearly_centered_data(0), coded = R_coded
    )
    A0 <- BayesTools:::.random_sd_unscale_matrix(
      column_terms = centered$term$sd_parameter_names,
      formula_scale = centered$formula_result$formula_scale,
      prefix = "mu", random_term = centered$term, source_data = centered$data
    )
    mixed0 <- as_mixed_posteriors(centered$fit, centered$leaves, transform_scaled = TRUE)
    densities0 <- posterior_metadata(mixed0, "prior_densities")
    expected_entry <- -mean(centered$data$u) / (stats::sd(centered$data$u) * stats::sd(centered$data$v))
    expect_equal(A0[i_v, i_uv], expected_entry, tolerance = 1e-15)
    expect_true(expected_entry != 0)
    expect_null(densities0[[sd_v]])
    refusal <- expect_error(
      marginal_posterior(mixed0, sd_v, use_formula = FALSE, prior_samples = TRUE),
      class = "BayesTools_formula_measure_unavailable"
    )
    expect_identical(refusal$reason, "random_sd_prior_law_unavailable")
    catalog0 <- parameter_catalog(centered$fit)$quantities
    key0 <- catalog0$extraction_key[[match("(mu) sd(v)", catalog0$canonical_name)]]
    expect_identical(key0$source_type, "composite")
    expect_identical(BayesTools:::.bt_parameter_catalog_own_scale_dependencies(centered$fit, key0),
                     c(sd_v, sd_uv))
  }
})

test_that("the SDs of a block with a factor-by-slope term are rescalings or composites by their design row", {


  df <- random_block_scale_data()
  s <- stats::sd(df$x)
  setup <- random_block_prior_draw_fit(R_coded(~ 1 + x + diag(1 + f + f:x | id)), df)
  parameters <- c("mu__xREx__id_intercept", "mu__xREx__id_f", "mu__xREx__id_f__xXx__x")
  mixed <- as_mixed_posteriors(setup$fit, parameters, transform_scaled = TRUE)
  densities <- posterior_metadata(mixed, "prior_densities")
  slopes <- grep("__xXx__x", setup$sd_names, value = TRUE)
  composites <- setdiff(setup$sd_names, slopes)
  expect_identical(length(slopes), 3L)
  expect_identical(length(composites), 3L)

  # the per-level slopes are exact rescalings; the intercept SD and the level SDs
  # absorb the induced shifts and are composites
  grid <- seq(0.02, 3, length.out = 30)
  for(slope in slopes){
    expect_equal(
      random_block_density_ordinate(densities[[slope]], grid),
      stats::dgamma(grid * s, 2, 2) * s, tolerance = 1e-8, info = slope
    )
  }
  for(composite in composites){
    expect_null(densities[[composite]])
  }
  unavailable <- posterior_metadata(densities, "measure_unavailable")
  expect_setequal(unavailable$column, composites)
  expect_true(all(unavailable$cause == "random_sd_prior_law_unavailable"))
  # the elements carry the refusal of their columns
  for(parameter in parameters[1:2]){
    expect_error(
      posterior_measure_check(mixed[[parameter]], "prior_density"),
      class = "BayesTools_formula_measure_unavailable"
    )
  }
  expect_no_error(posterior_measure_check(mixed[[parameters[3L]]], "prior_density"))
  # and the mixed posteriors of the composite SDs alone are still created
  expect_no_error(as_mixed_posteriors(setup$fit, parameters[2L], transform_scaled = TRUE))
})

test_that("a context without the fitted block design refuses the SDs of a scaled block and keeps the others", {


  df <- random_block_scale_data()
  setup <- random_block_prior_draw_fit(~ 1 + x + diag(1 + x | id), df)
  mixed <- as_mixed_posteriors(setup$fit, setup$sd_names, transform_scaled = TRUE)
  context <- posterior_metadata(mixed, "prior_context")
  weights <- function(context, column){
    stats::setNames(as.numeric(context$column_names == column), context$column_names)
  }

  # the design is gone (a context stored by an older version carries none)
  context$formula_design <- NULL
  for(column in setup$sd_names){
    refusal <- expect_error(
      .prior_density_from_context(context, weights(context, column)),
      class = "BayesTools_formula_measure_unavailable", info = column
    )
    expect_identical(refusal$reason, "random_effect_design_unavailable", info = column)
  }
  # the context is not refused where no SD is requested (fixed coefficients)
  expect_no_error(.prior_density_from_context(context, weights(context, "mu_x")))

  # the exported plot of a transformed prior has no design either
  prior_list <- attr(setup$fit, "prior_list")
  formula_scale <- attr(setup$fit, "formula_scale")
  columns <- c("mu_intercept", "mu_x", setup$sd_names)
  refusal <- expect_error(
    plot_transformed_prior(prior_list, columns, formula_scale, parameter = "mu__xREx__id_x"),
    class = "BayesTools_formula_measure_unavailable"
  )
  expect_identical(refusal$reason, "random_effect_design_unavailable")

  # a block without a scaled column keeps its fitted law, which is the law on the original scale
  setup <- random_block_prior_draw_fit(~ 1 + x + (1 | id), df)
  expect_identical(setup$sd_names, "mu__xREx__id_intercept")
  mixed <- as_mixed_posteriors(setup$fit, setup$sd_names, transform_scaled = TRUE)
  context <- posterior_metadata(mixed, "prior_context")
  context$formula_design <- NULL
  grid <- seq(0.02, 3, length.out = 30)
  density <- .prior_density_from_context(context, weights(context, setup$sd_names))
  expect_equal(random_block_density_ordinate(density, grid), stats::dgamma(grid, 2, 2), tolerance = 1e-8)
  expect_null(plot_transformed_prior(
    attr(setup$fit, "prior_list"), c("mu_intercept", "mu_x", setup$sd_names),
    attr(setup$fit, "formula_scale"), parameter = setup$sd_names
  ))
})

test_that("the law of a rescaled SD keeps spike-and-slab and mixture priors, truncation and its support", {


  df <- random_block_scale_data()
  s <- stats::sd(df$x)
  grid <- c(0.1, 0.5, 1, 2)
  sd_density <- function(sd_prior){
    formula_result <- JAGS_formula(
      ~ 1 + x + diag(1 + x | id), "mu", df,
      prior_list = list(intercept = prior("normal", list(0, 1)), x = prior("normal", list(0, 1))),
      formula_scale = list(x = TRUE),
      prior_random = prior_random(id = random_block(sd = sd_prior, monitor = random_block_scale_monitor()))
    )
    columns <- unique(unlist(lapply(names(formula_result$prior_list), function(parameter){
      .prior_linear_prior_columns(parameter, formula_result$prior_list[[parameter]])
    })))
    context <- .prior_density_context(
      formula_result$prior_list, columns, list(mu = formula_result$formula_scale),
      formula_design = list(mu = .bt_formula_design_random_unscale_view(formula_result$formula_design))
    )
    weights <- stats::setNames(as.numeric(columns == "mu__xREx__id_x"), columns)
    list(
      density = .prior_density_from_context(context, weights),
      support = .posterior_support_from_prior_context_weights(context, weights),
      intercept = tryCatch(
        .prior_density_from_context(context, stats::setNames(as.numeric(columns == "mu__xREx__id_intercept"), columns)),
        BayesTools_formula_measure_unavailable = function(e) e
      )
    )
  }

  # a spike at zero stays an atom of the same mass; the continuous part is rescaled
  slab <- sd_density(prior_spike_and_slab(
    prior("gamma", list(2, 2)), prior_inclusion = prior("spike", list(0.5))
  ))
  expect_equal(prior_density_ordinate(slab$density, 0)$point_mass, 0.5, tolerance = 1e-12)
  expect_equal(
    random_block_density_ordinate(slab$density, grid),
    0.5 * stats::dgamma(grid * s, 2, 2) * s, tolerance = 1e-8
  )
  expect_s3_class(slab$intercept, "BayesTools_formula_measure_unavailable")

  mixture <- sd_density(prior_mixture(
    list(prior("gamma", list(2, 2)), prior("gamma", list(5, 3))), is_null = c(FALSE, FALSE)
  ))
  expect_equal(
    random_block_density_ordinate(mixture$density, grid),
    0.5 * stats::dgamma(grid * s, 2, 2) * s + 0.5 * stats::dgamma(grid * s, 5, 3) * s,
    tolerance = 1e-8
  )

  # a truncated SD prior keeps its normalization, and its support is rescaled
  truncated <- sd_density(prior("gamma", list(2, 2), list(0, 3)))
  normalizer <- stats::pgamma(3, 2, 2)
  expect_equal(
    random_block_density_ordinate(truncated$density, grid[grid * s < 3]),
    stats::dgamma(grid[grid * s < 3] * s, 2, 2) * s / normalizer, tolerance = 1e-8
  )
  expect_equal(random_block_density_ordinate(truncated$density, 3 / s + 0.1), 0)
  expect_equal(unname(truncated$support$bounds), c(0, 3 / s), tolerance = 1e-12)
})

test_that("a structured block and a block without a scaled column keep the fitted law of their SDs", {


  set.seed(5)
  df <- data.frame(
    x     = stats::rnorm(36, mean = 10, sd = 2),
    index = factor(rep(c("i1", "i2", "i3"), 12)),
    id    = factor(rep(paste0("g", 1:6), each = 6))
  )
  grid <- c(0.1, 0.5, 1, 2)
  cases <- list(
    list(~ 1 + x + cs(index | id), prior("normal", list(0, 0.5))),
    list(~ 1 + x + ar1(index | id), prior("normal", list(0, 0.5))),
    list(~ 1 + x + (1 | id), NULL)
  )
  for(case in cases){
    formula <- case[[1L]]
    formula_result <- JAGS_formula(
      formula, "mu", df,
      prior_list = list(intercept = prior("normal", list(0, 1)), x = prior("normal", list(0, 1))),
      formula_scale = list(x = TRUE),
      prior_random = prior_random(id = random_block(
        sd = prior("gamma", list(2, 2)), cor = case[[2L]],
        monitor = random_block_scale_monitor()
      ))
    )
    sd_name <- grep("__xREx__id_(sd|intercept)$", names(formula_result$prior_list), value = TRUE)
    expect_identical(length(sd_name), 1L)
    columns <- unique(unlist(lapply(names(formula_result$prior_list), function(parameter){
      .prior_linear_prior_columns(parameter, formula_result$prior_list[[parameter]])
    })))
    context <- .prior_density_context(
      formula_result$prior_list, columns, list(mu = formula_result$formula_scale),
      formula_design = list(mu = .bt_formula_design_random_unscale_view(formula_result$formula_design))
    )
    density <- .prior_density_from_context(context, stats::setNames(as.numeric(columns == sd_name), columns))
    expect_equal(
      random_block_density_ordinate(density, grid), stats::dgamma(grid, 2, 2), tolerance = 1e-8,
      info = deparse(formula)
    )
  }
})

test_that("the prior draws of the level comparisons unscale the random-effect SDs with the block design", {


  df <- random_block_scale_data()
  setup <- random_block_prior_draw_fit(R_coded(~ 1 + x + diag(1 + f + f:x | id)), df)
  mixed <- as_mixed_posteriors(
    setup$fit, c("mu__xREx__id_intercept", "mu__xREx__id_f", "mu__xREx__id_f__xXx__x"),
    transform_scaled = TRUE
  )
  context <- posterior_metadata(mixed, "prior_context")
  design <- attr(setup$fit, "formula_design")

  set.seed(3)
  drawn <- .hypothesis_prior_samples_from_context(context, 40L)
  set.seed(3)
  by_design <- .generate_transformed_prior_samples(
    context$prior_list, context$column_names, 40L,
    formula_scale = context$formula_scale, formula_design = design
  )
  set.seed(3)
  by_names <- .generate_transformed_prior_samples(
    context$prior_list, context$column_names, 40L, formula_scale = context$formula_scale
  )
  expect_equal(drawn[, setup$sd_names], by_design[, setup$sd_names], tolerance = 1e-12)
  # pairing names would leave the intercept SD at its fitted value
  expect_gt(max(abs(by_names[, setup$sd_names[1L]] - by_design[, setup$sd_names[1L]])), 1)
  expect_gt(min(drawn[, setup$sd_names[1L]] - by_names[, setup$sd_names[1L]]), 0)
})

test_that("the formula design is an input of the memo of the transformed prior densities", {


  df <- random_block_scale_data()
  setup <- random_block_prior_draw_fit(~ 1 + x + diag(1 + x | id), df)
  prior_list <- attr(setup$fit, "prior_list")
  formula_scale <- attr(setup$fit, "formula_scale")
  columns <- c("mu_intercept", "mu_x", setup$sd_names)
  memo <- .bt_prior_density_memo(setup$fit)
  with_design <- .generate_transformed_prior_densities(
    prior_list, columns, formula_scale, memo = memo,
    formula_design = .bt_formula_designs_random_unscale_view(attr(setup$fit, "formula_design")),
    apply_modifiers = FALSE
  )
  without_design <- .generate_transformed_prior_densities(
    prior_list, columns, formula_scale, memo = memo,
    apply_modifiers = FALSE
  )
  # the memo does not hand the densities of one design to a call with another
  expect_false(is.null(with_design[["mu__xREx__id_x"]]))
  expect_null(without_design[["mu__xREx__id_x"]])
  expect_identical(
    posterior_metadata(without_design, "measure_unavailable")$cause,
    rep("random_effect_design_unavailable", 2L)
  )
  again <- .generate_transformed_prior_densities(
    prior_list, columns, formula_scale, memo = memo,
    formula_design = .bt_formula_designs_random_unscale_view(attr(setup$fit, "formula_design")),
    apply_modifiers = FALSE
  )
  expect_identical(again[["mu__xREx__id_x"]], with_design[["mu__xREx__id_x"]])
})

test_that("the density plot of a random-effect SD on the original scale takes no bounds from the fitted prior", {


  df <- random_block_scale_data()
  setup <- random_block_prior_draw_fit(
    ~ 1 + x + diag(1 + x | id), df,
    sd_prior = prior("uniform", list(0, 5)), rsd = function(n) stats::runif(n, 0, 5)
  )
  composite <- "mu__xREx__id_intercept"
  pure <- "mu__xREx__id_x"
  mixed  <- as_mixed_posteriors(setup$fit, setup$sd_names, transform_scaled = TRUE)
  fitted <- as_mixed_posteriors(setup$fit, setup$sd_names, transform_scaled = FALSE)
  area <- function(density) sum(diff(density$x) * (utils::head(density$y, -1L) + utils::tail(density$y, -1L)) / 2)
  curve <- function(samples, parameter) .plot_data_samples.simple(samples, parameter, 256, NULL, NULL, FALSE)$density

  # the composite SD has no exact support: its original-scale draws exceed the
  # fitted bound 5 (they are tau_0 + tau_1 mean(x) combinations), and the density
  # covers them with unit area
  draws <- as.numeric(mixed[[composite]])
  expect_gt(mean(draws > 5), .5)
  expect_null(.posterior_support_bounds(mixed[[composite]], interval_only = TRUE))
  density <- curve(mixed, composite)
  expect_equal(min(density$x), 0)
  expect_gte(max(density$x), max(draws))
  expect_equal(area(density), 1, tolerance = .03)

  # both backends of the public plot
  figure <- plot_posterior(mixed, composite, prior = FALSE, plot_type = "ggplot")
  layer <- ggplot2::ggplot_build(figure)$data[[1L]]
  expect_gte(max(layer$x), max(draws))
  expect_equal(area(layer), 1, tolerance = .03)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_no_error(plot_posterior(mixed, composite, prior = FALSE))
  expect_gte(graphics::par("usr")[2L], max(draws))

  # the pure rescaling keeps its rescaled support, and the fitted-scale element
  # of the same model keeps the bounds of its prior
  pure_density <- curve(mixed, pure)
  expect_equal(range(pure_density$x), c(0, 5 / stats::sd(df$x)))
  expect_equal(area(pure_density), 1, tolerance = .03)
  fitted_density <- curve(fitted, composite)
  expect_equal(range(fitted_density$x), c(0, 5))
  expect_equal(area(fitted_density), 1, tolerance = .03)
})

test_that("the posterior plot of a prior with multiply_by keeps the block design of the prior context", {


  df <- random_block_scale_data()
  df$z <- stats::rnorm(nrow(df))
  s <- stats::sd(df$x)
  z_prior <- prior("normal", list(0, 1))
  attr(z_prior, "multiply_by") <- .5
  curves <- list()
  for(multiplied in c(FALSE, TRUE)){
    prior_list <- list(
      intercept = prior("normal", list(0, 1)),
      x = prior_spike_and_slab(prior("normal", list(0, 1)), prior_inclusion = prior("spike", list(.5))),
      z = if(multiplied) z_prior else prior("normal", list(0, 1))
    )
    formula_result <- JAGS_formula(
      ~ 1 + x + z + diag(1 + x | id), "mu", df, prior_list = prior_list,
      formula_scale = list(x = TRUE),
      prior_random = prior_random(id = random_block(
        sd = prior("gamma", list(2, 2)), monitor = random_block_scale_monitor()
      ))
    )
    sd_names <- unlist(lapply(formula_result$formula_design$random_effects, function(term){
      unique(term$sd_parameter_names)
    }))
    set.seed(2)
    n <- 2000L
    inclusion <- stats::rbinom(n, 1, .5)
    posterior <- cbind(
      mu_intercept = stats::rnorm(n), mu_x = inclusion * stats::rnorm(n), mu_x_indicator = inclusion,
      mu_z = stats::rnorm(n),
      matrix(stats::rgamma(n * length(sd_names), 2, 2), n, length(sd_names), dimnames = list(NULL, sd_names))
    )
    fit <- make_random_scale_table_fit(formula_result, posterior)
    mixed <- as_mixed_posteriors(fit, c("mu_x", sd_names), conditional = "mu_x", transform_scaled = TRUE,
                                 apply_modifiers = FALSE)

    # the context rebuilt without the multiplier has the design of the stored context
    context <- .plot_data_prior_context_for_plot(
      posterior_metadata(mixed, "prior_context"), mixed, "mu__xREx__id_x", 64L
    )
    expect_false(is.null(context$formula_design$mu))
    expect_identical(.plot_data_prior_list_without_multiply_by(attr(mixed, "prior_list"))$changed, multiplied)

    # the prior curve of the pure SD is exact (the fitted gamma(2, 2) rescaled)
    figure <- plot_posterior(mixed, "mu__xREx__id_x", prior = TRUE, plot_type = "ggplot")
    prior_layer <- ggplot2::ggplot_build(figure)$data[[1L]]
    inside <- prior_layer$x > .05 & prior_layer$x < 1.2
    expect_gt(sum(inside), 10L)
    expect_equal(prior_layer$y[inside], stats::dgamma(prior_layer$x[inside] * s, 2, 2) * s, tolerance = 1e-8)
    curves[[as.character(multiplied)]] <- prior_layer[, c("x", "y")]
    marginal <- marginal_posterior(mixed, "mu__xREx__id_x", use_formula = FALSE, prior_samples = TRUE)
    expect_equal(
      exp(prior_density_ordinate(posterior_metadata(marginal, "prior_density"), .3)$log_density),
      stats::dgamma(.3 * s, 2, 2) * s, tolerance = 1e-8
    )
  }
  expect_equal(curves[["TRUE"]], curves[["FALSE"]])
})

test_that("the parameter map builds the unscale matrix of a scaled block once", {


  # the support of each composite SD reads one row of the block's unscale
  # matrix, which the map build computes once per block and not once per SD
  df <- random_block_scale_data()
  df$g <- factor(rep(c("p", "q"), length.out = 36))
  block <- prior_random(id = random_block(
    sd = prior("gamma", list(2, 2)), monitor = random_block_scale_monitor()
  ))
  original <- BayesTools:::.bt_parameter_prior_density_random_unscale_matrix
  calls <- 0L
  setup <- testthat::with_mocked_bindings(
    random_block_scale_fit(~ 1 + x + diag(1 + f * g * x | id), df, block),
    .bt_parameter_prior_density_random_unscale_matrix = function(...){
      calls <<- calls + 1L
      original(...)
    },
    .package = "BayesTools"
  )

  expect_gt(length(setup$sd_names), 6L)
  expect_identical(calls, 1L)

  # every SD and variance of the block keeps its exact hull [0, Inf)
  catalog <- parameter_catalog(setup$fit)
  composite <- which(catalog$quantities$quantity %in% c("sd", "var"))
  expect_gt(length(composite), 12L)
  for(support in catalog$quantities$support[composite]){
    expect_true(support$exact)
    expect_identical(unname(support$bounds), c(0, Inf))
  }
})

test_that("a scaled random block with a linearly dependent design keeps the fit and refuses original-scale SDs", {


  # `x:f:f2` without its margins makes the block design linearly dependent: the
  # original-scale coefficients of the block are not identified. The map build
  # does not stop (the fit would be lost), the SDs of the block are composites
  # without an original-scale law, and only original-scale requests refuse.
  df <- random_block_scale_data()
  df$f2 <- factor(rep(c("u", "v"), each = 18))
  block <- prior_random(id = random_block(
    sd = prior("gamma", list(2, 2)), monitor = random_block_scale_monitor()
  ))
  expect_not_identified <- function(expr, label){
    refusal <- expect_error(
      expr, class = "BayesTools_formula_transform_unavailable", info = label
    )
    expect_identical(refusal$reason, "original_scale_not_identified", info = label)
  }

  for(formula in list(
    R_coded(~ 1 + x + diag(1 + x + f + x:f:f2 | id)),
    R_coded(~ 1 + x + diag(1 + x + x:f:f2 | id))
  )){
    label <- paste(deparse(formula), collapse = "")
    setup <- random_block_scale_fit(formula, df, block)
    fit <- setup$fit
    expect_gt(length(setup$sd_names), 6L)

    catalog <- parameter_catalog(fit)
    sd_rows <- which(catalog$quantities$quantity == "sd")
    expect_identical(length(sd_rows), length(setup$sd_names), info = label)
    expect_true(all(vapply(
      catalog$quantities$extraction_key[sd_rows],
      function(key) identical(key$source_type, "composite"), logical(1)
    )), info = label)

    # fitted-scale summaries retain the fitted SDs even though their
    # original-scale counterparts are not identified
    table <- JAGS_estimates_table(fit, remove_diagnostics = TRUE)
    expect_true(all(c("(mu) intercept", "(mu) x") %in% rownames(table)), info = label)
    expect_equal(
      unname(as.data.frame(table)[grep("sd(", rownames(table), fixed = TRUE), "Mean"]),
      setup$tau, tolerance = 1e-12, info = label
    )
    expect_length(attr(table, "warnings"), 0L)
    expect_length(attr(table, "footnotes"), 0L)
    raw <- JAGS_estimates_table(fit, remove_diagnostics = TRUE, random_effects_summary = "raw")
    expect_equal(
      unname(as.data.frame(raw)[grep("sd(", rownames(raw), fixed = TRUE), "Mean"]),
      setup$tau, tolerance = 1e-12, info = label
    )

    # Tables retain unavailable rows as NA; inference requests still refuse.
    for(mode in c("standard", "full", "raw")){
      original <- JAGS_estimates_table(fit, transform_scaled = TRUE,
        random_effects_summary = mode, remove_diagnostics = TRUE)
      sd_rows <- grep("sd(", rownames(original), fixed = TRUE)
      expect_true(all(is.na(as.data.frame(original)[sd_rows, ])))
      expect_true(all(grepl("linearly dependent", attr(original, "footnotes"), fixed = TRUE)))
    }
    expect_not_identified(transform_scale_samples(fit), label)
    expect_not_identified(
      parameter_draws(fit, parameter_catalog_resolve(catalog, "(mu) sd(intercept)")), label
    )
    expect_not_identified(as_mixed_posteriors(fit, setup$sd_names, transform_scaled = TRUE), label)
    # and so does the prior law of an SD on the original scale
    context <- .prior_density_context(
      attr(fit, "prior_list"), c("mu_intercept", "mu_x", setup$sd_names),
      formula_scale = attr(fit, "formula_scale"),
      formula_design = list(mu = .bt_formula_design_random_unscale_view(attr(fit, "formula_design")$mu))
    )
    expect_not_identified(
      .prior_density_from_context(
        context, stats::setNames(as.numeric(context$column_names == setup$sd_names[2L]), context$column_names)
      ),
      label
    )
  }

  # a block with an independent design also has original-scale SDs
  setup <- random_block_scale_fit(~ 1 + x + diag(1 + x + f | id), df, block)
  table <- JAGS_estimates_table(setup$fit, transform_scaled = TRUE, remove_diagnostics = TRUE)
  expect_identical(sum(grepl("sd(", rownames(table), fixed = TRUE)), 4L)
  expect_length(attr(table, "warnings"), 0L)
})

# Compiler-owned synthetic fixtures: no live fitting is needed to exercise the
# persisted block map and all public original-scale consumers.
random_block_fallback_fixture <- function(rhs, contrasts = c(f = "meandif", g = "meandif"),
                                           data = NULL, scaled = c("x", "z"), coded = identity,
                                           compile = JAGS_formula){

  if(is.null(data)){
    set.seed(5)
    n <- 120L
    data <- data.frame(
      f = factor(sample(letters[1:3], n, TRUE)),
      g = factor(sample(LETTERS[1:2], n, TRUE)),
      h = factor(sample(c("p", "q"), n, TRUE)),
      x = rnorm(n, 4, 1.5), z = rnorm(n, -2, 0.8),
      flag = rep(c(FALSE, TRUE), n / 2L),
      id = factor(rep(1:10, length.out = n))
    )
  }
  formula <- coded(stats::as.formula(paste0("~ 1 + diag(", rhs, " | id)")))
  used <- all.vars(formula)
  contrasts <- contrasts[names(contrasts) %in% used]
  scaled <- intersect(scaled, used)
  compiled <- compile(
    formula, "mu", data, list(intercept = prior("normal", list(0, 1))),
    formula_scale = stats::setNames(rep(list(TRUE), length(scaled)), scaled),
    prior_random = prior_random(id = random_block(
      sd = prior("gamma", list(2, 2)),
      contrasts = if(length(contrasts)) contrasts else NULL,
      monitor = random_block_scale_monitor()
    ))
  )
  term <- compiled$formula_design$random_effects[[1L]]
  sd_names <- unique(term$sd_parameter_names)
  posterior <- matrix(1, 4L, length(sd_names) + 1L,
    dimnames = list(NULL, c("mu_intercept", sd_names)))
  posterior[, "mu_intercept"] <- 0
  list(compiled = compiled, term = term, data = data, sd_names = sd_names,
    fit = make_random_scale_table_fit(compiled, posterior))
}

test_that("mixed-coding missing-term fallbacks refuse public original-scale output", {

  for(contrast in c("meandif", "orthonormal")){
    setup <- random_block_fallback_fixture("1 + f + f:x + g:z", c(f = contrast, g = "meandif"))
    fit <- setup$fit
    scale <- setup$compiled$formula_scale
    design <- setup$compiled$formula_design
    names <- setup$sd_names
    catalog <- parameter_catalog(fit)
    sd_rows <- which(catalog$quantities$quantity == "sd")
    expect_length(sd_rows, length(names))
    expect_true(all(vapply(catalog$quantities$extraction_key[sd_rows],
      function(key) identical(key$source_type, "composite"), logical(1))))
    expect_null(.bt_parameter_prior_density_random_unscale_matrix(fit, setup$term, "mu"))
    laws <- .random_sd_original_scale_laws(scale, "mu", design)
    expect_length(laws$scale, 0L)
    expect_identical(laws$refused, stats::setNames(
      rep("original_scale_not_representable", length(names)), names))

    # Elementary map of the representable f/f:x sub-block alone. It is not a
    # representation of the full block, whose g-induced margins are absent.
    B <- cbind(1, setup$term$contrast_matrices$f)
    subblock <- diag(6L)
    subblock[1:3, 4:6] <- -mean(setup$data$x) / stats::sd(setup$data$x) * solve(B)
    subblock[4:6, 4:6] <- diag(1 / stats::sd(setup$data$x), 3L)
    expected <- sqrt(rowSums(subblock^2))
    if(contrast == "meandif"){
      expect_equal(unname(expected[2:3]), rep(2.47579125691111, 2L), tolerance = 1e-13)
    }else{
      expect_equal(unname(expected[2:3]), rep(2.948612134835, 2L), tolerance = 1e-13)
    }

    default <- JAGS_estimates_table(fit, remove_diagnostics = TRUE)
    expect_true("(mu) intercept" %in% rownames(default))
    expect_equal(
      as.data.frame(default)[grep("sd(", rownames(default), fixed = TRUE), "Mean"],
      rep(1, length(names))
    )
    expect_length(attr(default, "warnings"), 0L)
    expect_length(attr(default, "footnotes"), 0L)
    expect_false(.random_sd_block_drops_induced_terms(scale, "mu", setup$term, design$source_data))
    raw <- JAGS_estimates_table(fit, random_effects_summary = "raw", remove_diagnostics = TRUE)
    expect_equal(as.data.frame(raw)[grep("sd(", rownames(raw), fixed = TRUE), "Mean"], rep(1, length(names)))
    owners <- unique(sub("\\[.*$", "", names))
    fitted <- as_mixed_posteriors(fit, owners, transform_scaled = FALSE)
    expect_true(all(vapply(fitted, function(x) all(as.numeric(x) == 1), logical(1))))

    for(request in list(
      function() transform_scale_samples(fit),
      function() as_mixed_posteriors(fit, owners, transform_scaled = TRUE),
      function() parameter_draws(fit, parameter_catalog_resolve(catalog, "(mu) sd(f)"))
    )){
      refusal <- expect_error(request(), class = "BayesTools_formula_transform_unavailable")
      expect_identical(refusal$reason, "original_scale_not_representable")
      if(inherits(refusal, "condition")){
        expect_identical(conditionMessage(refusal), paste0(
          "The original-scale random-effect quantities of block 'id' of formula parameter 'mu' ",
          "are unavailable: the missing-term fallback mixes categorical coding or omits a ",
          "representable contribution. Use the fitted scale ('transform_scaled = FALSE'), ",
          "or include the needed lower-order terms in the block."
        ))
      }
    }
    for(mode in c("standard", "full", "raw")){
      table <- JAGS_estimates_table(fit, transform_scaled = TRUE,
        random_effects_summary = mode, remove_diagnostics = TRUE)
      expect_true(all(is.na(as.data.frame(table)[grep("sd(", rownames(table), fixed = TRUE), ])))
      expect_true(all(grepl("no certified representation", attr(table, "footnotes"), fixed = TRUE)))
    }
    context <- .prior_density_context(attr(fit, "prior_list"), c("mu_intercept", names),
      formula_scale = attr(fit, "formula_scale"),
      formula_design = list(mu = .bt_formula_design_random_unscale_view(design)))
    refusal <- expect_error(.prior_density_from_context(context,
      stats::setNames(as.numeric(context$column_names == names[2L]), context$column_names)),
      class = "BayesTools_formula_transform_unavailable")
    expect_identical(refusal$reason, "original_scale_not_representable")
    expect_match(conditionMessage(refusal), "has no certified original-scale representation", fixed = TRUE)
  }
})

test_that("fallback certification preserves safe drops and exact design maps", {

  controls <- list(
    list("0 + x", c(f = "meandif")),
    list("1 + f:x", c(f = "meandif")),
    list("0 + f + f:x + g:z", c(f = "independent", g = "meandif")),
    list("0 + flag:x", NULL),
    list("1 + flag:x", NULL)
  )
  for(control in controls){
    setup <- random_block_fallback_fixture(control[[1L]], control[[2L]])
    scale <- setup$compiled$formula_scale
    group <- .random_sd_column_unscale_groups(setup$sd_names, scale, "mu")[[1L]]
    spec <- .bt_random_effect_unscale_design_spec(setup$term, setup$data)
    expected <- .build_unscale_matrix_by_names(paste0("mu_", group$column_terms), scale, "mu")
    expect_true(.random_sd_fallback_is_certified(expected, spec, scale, "mu"))
    expect_identical(.random_sd_unscale_matrix(group$column_terms, scale, "mu", setup$term, setup$data), expected)
    actual <- transform_scale_samples(setup$fit)[1L, setup$sd_names]
    by_column <- sqrt(rowSums(expected^2))
    expect_equal(unname(actual), unname(by_column[match(setup$sd_names, setup$term$sd_parameter_names)]), tolerance = 1e-13)
  }
  for(contrast in c("meandif", "orthonormal", "independent")){
    setup <- random_block_fallback_fixture(
      if(contrast == "independent") "0 + f + f:x" else "1 + f + f:x", c(f = contrast))
    scale <- setup$compiled$formula_scale
    group <- .random_sd_column_unscale_groups(setup$sd_names, scale, "mu")[[1L]]
    spec <- .bt_random_effect_unscale_design_spec(setup$term, setup$data)
    exact <- .bt_formula_unscale_design_transform(spec, scale, "mu")$matrix
    expect_identical(.random_sd_unscale_matrix(group$column_terms, scale, "mu", setup$term, setup$data), unname(exact))
  }
  setup <- random_block_fallback_fixture("0 + flag", scaled = "flag")
  expect_equal(unname(transform_scale_samples(setup$fit)[1L, setup$sd_names]),
    1 / stats::sd(setup$data$flag), tolerance = 1e-13)
})

test_that("fallback refusal respects exact zeros, tiny means, rank and range", {

  original <- random_block_fallback_fixture("1 + f + f:x + g:z", coded = R_coded)
  zero <- original$data
  zero$x <- rep(c(-1, 1), nrow(zero) / 2L)
  for(rhs in c("1 + f + f:x + g:z", "0 + flag + flag:x + g:z")){
    # R coding of the block; without an intercept, the codes of BayesTools 0.5.0
    as_050 <- startsWith(rhs, "0")
    coded <- if(as_050) identity else R_coded
    compile <- if(as_050) JAGS_formula_as_050 else JAGS_formula
    setup <- random_block_fallback_fixture(rhs, data = zero, coded = coded, compile = compile)
    expect_true(all(is.finite(transform_scale_samples(setup$fit))))
    tiny <- zero
    tiny$x <- tiny$x + 1e-13
    setup <- random_block_fallback_fixture(rhs, data = tiny, coded = coded, compile = compile)
    expect_true(mean(tiny$x) != 0)
    refusal <- expect_error(transform_scale_samples(setup$fit),
      class = "BayesTools_formula_transform_unavailable")
    expect_identical(refusal$reason, "original_scale_not_representable")
  }
  setup <- random_block_fallback_fixture("0 + flag + flag:x", compile = JAGS_formula_as_050)
  refusal <- expect_error(transform_scale_samples(setup$fit),
    class = "BayesTools_formula_transform_unavailable")
  expect_identical(refusal$reason, "original_scale_not_representable")

  setup <- random_block_fallback_fixture("1 + f + f:x + h + h:z", c(f = "meandif", h = "independent"),
    coded = R_coded)
  scale <- setup$compiled$formula_scale
  group <- .random_sd_column_unscale_groups(setup$sd_names, scale, "mu")[[1L]]
  refusal <- expect_error(.random_sd_unscale_matrix(group$column_terms, scale, "mu", setup$term, setup$data),
    class = "BayesTools_formula_transform_unavailable")
  expect_identical(refusal$reason, "original_scale_not_identified")
  expect_null(.random_sd_unscale_matrix(group$column_terms, scale, "mu", setup$term, setup$data,
    unidentified = "unavailable"))

  scale <- original$compiled$formula_scale
  scale$mu_x$sd <- 1e-320
  group <- .random_sd_column_unscale_groups(original$sd_names, scale, "mu")[[1L]]
  refusal <- expect_error(.random_sd_unscale_matrix(group$column_terms, scale, "mu", original$term, original$data),
    class = "BayesTools_formula_transform_unavailable")
  expect_identical(refusal$reason, "nonfinite_transform")
})

test_that("semantic tables transform fixed effects and individually monitored allocated SDs", {

  data <- data.frame(x = c(2, 4, 6, 8), id = factor(rep(1:2, each = 2)))
  model <- JAGS_formula(~ 1 + x + diag(1 + x | id), "mu", data,
    list(intercept = prior("normal", list(0, 1)), x = prior("normal", list(0, 1))),
    formula_scale = TRUE, prior_random = prior_random(
      split = random_variance_allocation("split", "id", target = "sd_component",
        scale = "mean_variance", sd = prior("gamma", list(2, 1)))))
  term <- model$formula_design$random_effects[[1L]]
  source <- term$sd_binding$allocations[[1L]]$source$name
  sd_names <- term$sd_parameter_names
  for(monitor in c("neither", "intercept", "slope")){
    raw <- cbind(mu_intercept = c(1, 2, 4), mu_x = c(.2, .4, .6), common = c(1, 2, 3))
    colnames(raw)[3L] <- source
    if(monitor != "neither"){
      raw <- cbind(raw, c(.5, 1, 1.5))
      colnames(raw)[4L] <- sd_names[if(monitor == "intercept") 1L else 2L]
    }
    fit <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(raw)), model$prior_list,
      list(mu = model$formula_design), list(mu = model$formula_scale))
    for(original in c(FALSE, TRUE)){
      slope <- raw[, "mu_x"] / if(original) sd(data$x) else 1
      intercept <- raw[, "mu_intercept"] - if(original) mean(data$x) * slope else 0
      for(mode in c("standard", "full")){
        table <- JAGS_estimates_table(fit, random_effects_summary = mode, transform_scaled = original,
          return_samples = TRUE)
        expect_equal(unname(table[, "(mu) x"]), unname(slope))
        expect_equal(unname(table[, "(mu) intercept"]), unname(intercept))
        expect_false(any(grepl("var_prop(", colnames(table), fixed = TRUE)))
        for(k in c("intercept", "x")){
          available <- mode == "full" && ((monitor == "slope" && k == "x") ||
            (monitor == "intercept" && k == "intercept" && !original))
          for(kind in c("sd", "var")){
            name <- paste0("(mu) ", kind, "(", k, ")")
            expect_identical(name %in% colnames(table), available)
            if(available){
              sel <- parameter_catalog_resolve(parameter_catalog(fit, transform_scaled = original), name)
              actual <- as.numeric(as.matrix(parameter_draws(fit, sel)))
              expected <- c(.5, 1, 1.5) / if(original) sd(data$x) else 1
              if(kind == "var") expected <- expected^2
              expect_equal(unname(table[, name]), expected)
              expect_equal(unname(table[, name]), actual)
            }
          }
        }
      }
    }
  }
})

test_that("tables report unavailable induced intercepts as NA with a note", {


  df <- random_block_scale_data()
  block <- prior_random(id = random_block(
    sd = prior("gamma", list(2, 2)), monitor = random_block_scale_monitor()
  ))
  note <- paste0(
    "(mu) sd(intercept): NA: the original-scale value is unavailable because ",
    "centering induces level-specific intercepts that are not columns of the ",
    "random-effect block. Use 'transform_scaled = FALSE' for fitted-scale values."
  )

  # `f:x` induces the level intercepts, which no column of the block carries
  setup <- random_block_scale_fit(R_coded(~ 1 + x + diag(1 + f:x | id)), df, block)
  table <- JAGS_estimates_table(setup$fit, transform_scaled = TRUE)
  expect_true(all(is.na(as.data.frame(table)["(mu) sd(intercept)", ])))
  expect_false(any(is.nan(unlist(as.data.frame(table)["(mu) sd(intercept)", ]))))
  expect_equal(as.data.frame(table)["(mu) sd(f[a]:x)", "Mean"], setup$tau[2L] / stats::sd(df$x))
  expect_identical(attr(table, "footnotes"), stats::setNames(note, "(mu) sd(intercept)"))
  expect_identical(
    attr(table[c("(mu) intercept", "(mu) sd(f[a]:x)"), ], "footnotes"), NULL
  )
  expect_identical(
    attr(table["(mu) sd(intercept)", ], "footnotes"), stats::setNames(note, "(mu) sd(intercept)")
  )
  # fitted-scale rows need no remark at any summary depth
  for(mode in c("standard", "full", "raw")){
    fitted <- JAGS_estimates_table(
      setup$fit, remove_diagnostics = TRUE, random_effects_summary = mode
    )
    expect_length(attr(fitted, "footnotes"), 0L)
    original <- JAGS_estimates_table(setup$fit, transform_scaled = TRUE,
      remove_diagnostics = TRUE, random_effects_summary = mode, return_samples = TRUE)
    intercept <- grep("sd(intercept", colnames(original), fixed = TRUE)
    expect_length(intercept, 1L)
    expect_true(all(is.na(original[, intercept])))
    expect_true(any(grepl("level-specific intercepts", attr(original, "footnotes"), fixed = TRUE)))
    if(mode == "full") expect_true(all(is.na(original[, "(mu) var(intercept)"])))
  }

  # blocks whose design is representable report the intercept of a level
  for(formula in list(~ 1 + x + diag(1 + x | id), R_coded(~ 1 + x + diag(1 + f + f:x | id)))){
    setup <- random_block_scale_fit(formula, df, block)
    table <- JAGS_estimates_table(setup$fit, transform_scaled = TRUE, remove_diagnostics = TRUE)
    expect_length(attr(table, "footnotes"), 0L)
  }
})

# Fixtures of the original-scale availability tests: scaled x (and z), a factor f and a
# logical flag, with draws that repeat one fixed set of SDs (and correlations).
random_availability_data <- function(){

  set.seed(5)
  data.frame(
    x    = rnorm(36, mean = 10, sd = 2),
    z    = rnorm(36, mean = 3, sd = 1.5),
    f    = factor(rep(c("a", "b", "c"), length.out = 36)),
    flag = rep(c(TRUE, FALSE, FALSE), 12),
    id   = factor(rep(paste0("g", 1:6), each = 6))
  )
}

random_availability_fit <- function(formula, data, scaled, correlated = FALSE, tau = NULL, correlation = 0.2){

  formula_result <- JAGS_formula(
    formula, "mu", data,
    prior_list = list(
      intercept = prior("normal", list(0, 1)),
      x = prior("normal", list(0, 1)),
      z = prior("normal", list(0, 1))
    ),
    formula_scale = stats::setNames(as.list(rep(TRUE, length(scaled))), scaled),
    prior_random = prior_random(id = do.call(random_block, c(
      list(sd = prior("gamma", list(2, 2)),
           monitor = random_monitor(latent = FALSE, coefficients = FALSE, correlation = correlated)),
      if(correlated) list(cor = prior_lkj(eta = 1))
    )))
  )
  term <- formula_result$formula_design$random_effects[[1L]]
  sd_names <- unique(term$sd_parameter_names)
  if(is.null(tau)) tau <- seq_along(sd_names) / 2
  extra <- NULL
  if(correlated){
    k <- term$n_columns
    R <- matrix(correlation, k, k)
    diag(R) <- 1
    R_names <- outer(seq_len(k), seq_len(k), function(i, j){
      paste0(term$parameter_stem, "_xRE_CORx_R[", i, ",", j, "]")
    })
    extra <- c(
      stats::setNames(as.vector(R), as.vector(R_names)),
      stats::setNames(as.vector(t(chol(R))), as.vector(.bt_random_effect_cholesky_names(term, k)))
    )
  }
  values <- c(mu_intercept = 0, mu_x = 0, mu_z = 0, stats::setNames(tau, sd_names), extra)
  posterior <- matrix(rep(values, 3L), nrow = 3L, byrow = TRUE, dimnames = list(NULL, names(values)))

  list(fit = make_random_scale_table_fit(formula_result, posterior), term = term, tau = tau,
       sd_names = sd_names, correlation = correlation)
}

random_availability_means <- function(setup, mode = "standard"){

  table <- JAGS_estimates_table(setup$fit, transform_scaled = TRUE, remove_diagnostics = TRUE,
                                random_effects_summary = mode)
  list(table = table, mean = stats::setNames(as.data.frame(table)[["Mean"]], rownames(table)))
}

test_that("a lower-order numeric slope that centering shifts level-specifically is NA in original-scale tables", {


  # B: the centered x of `f:x:z` induces level-specific z slopes, which no column of the block carries
  data <- random_availability_data()
  setup <- random_availability_fit(R_coded(~ 1 + x + z + diag(1 + z + f:x:z | id)), data, "x")
  result <- random_availability_means(setup)
  expect_true(is.na(result$mean[["(mu) sd(z)"]]))
  expect_identical(names(attr(result$table, "footnotes")), "(mu) sd(z)")
  expect_true(startsWith(
    unname(attr(result$table, "footnotes")),
    "(mu) sd(z): NA: the original-scale value is unavailable because centering induces level-specific lower-order effects"
  ))
  expect_equal(result$mean[["(mu) sd(intercept)"]], setup$tau[1L], tolerance = 1e-12)
  expect_equal(unname(result$mean[grep("sd(z:f", names(result$mean), fixed = TRUE)]),
               setup$tau[3:5] / stats::sd(data$x), tolerance = 1e-12)
  # the fitted scale keeps every value, and the summary depths agree
  fitted <- JAGS_estimates_table(setup$fit, remove_diagnostics = TRUE)
  expect_equal(as.data.frame(fitted)["(mu) sd(z)", "Mean"], setup$tau[2L], tolerance = 1e-12)
  full <- random_availability_means(setup, "full")
  expect_identical(names(full$mean)[is.na(full$mean)], c("(mu) sd(z)", "(mu) var(z)"))
  raw <- random_availability_means(setup, "raw")
  expect_identical(names(raw$mean)[is.na(raw$mean)], "(mu) id: sd(z)")
})

test_that("every shifted column group is NA when x and z are scaled", {


  # C: the intercept, x and z all receive level-specific shifts from `f:x:z`
  data <- random_availability_data()
  setup <- random_availability_fit(R_coded(~ 1 + x + z + diag(1 + x + z + f:x:z | id)), data, c("x", "z"))
  result <- random_availability_means(setup)
  expect_identical(
    names(result$mean)[is.na(result$mean)],
    c("(mu) sd(intercept)", "(mu) sd(x)", "(mu) sd(z)")
  )
  expect_equal(unname(result$mean[grep("sd(x:z:f", names(result$mean), fixed = TRUE)]),
               setup$tau[4:6] / (stats::sd(data$x) * stats::sd(data$z)), tolerance = 1e-12)
  notes <- attr(result$table, "footnotes")
  expect_match(notes[["(mu) sd(intercept)"]], "level-specific intercepts", fixed = TRUE)
  expect_match(notes[["(mu) sd(x)"]], "level-specific lower-order effects", fixed = TRUE)
  expect_match(notes[["(mu) sd(z)"]], "level-specific lower-order effects", fixed = TRUE)
})

test_that("a represented lower-order numeric slope keeps its exact original-scale value", {


  # D: without the factor the lower-order slope is represented (the exact map applies)
  data <- random_availability_data()
  setup <- random_availability_fit(~ 1 + x + z + diag(1 + z + x:z | id), data, "x")
  result <- random_availability_means(setup)
  expect_false(anyNA(result$mean))
  expect_length(attr(result$table, "footnotes"), 0L)
  ratio <- mean(data$x) / stats::sd(data$x)
  expect_equal(result$mean[["(mu) sd(z)"]], sqrt(setup$tau[2L]^2 + ratio^2 * setup$tau[3L]^2),
               tolerance = 1e-12)
  expect_equal(result$mean[["(mu) sd(z:x)"]], setup$tau[3L] / stats::sd(data$x), tolerance = 1e-12)
})

test_that("a shifted slope also removes its correlations, not those among represented columns", {


  data <- random_availability_data()
  setup <- random_availability_fit(R_coded(~ 1 + x + z + us(1 + z + f:x:z | id)), data, "x", correlated = TRUE)
  result <- random_availability_means(setup)
  unavailable <- names(result$mean)[is.na(result$mean)]
  expect_identical(unavailable, c("(mu) sd(z)", "(mu) cor(intercept,z)", "(mu) cor(z,z:f[a]:x)",
                                  "(mu) cor(z,z:f[b]:x)", "(mu) cor(z,z:f[c]:x)"))
  expect_equal(unname(result$mean[c("(mu) cor(intercept,z:f[a]:x)", "(mu) cor(z:f[a]:x,z:f[b]:x)")]),
               rep(setup$correlation, 2L), tolerance = 1e-12)
})

test_that("a correlated block certifies a shared logical-column SD of a common rescaling", {


  data <- random_availability_data()
  s_x <- stats::sd(data$x)
  s_z <- stats::sd(data$z)

  diagonal <- random_availability_fit(R_coded(~ 1 + x + z + diag(1 + z + flag:x | id)), data, c("x", "z"))
  correlated <- random_availability_fit(R_coded(~ 1 + x + z + us(1 + z + flag:x | id)), data, c("x", "z"), correlated = TRUE)
  expect_identical(correlated$sd_names, diagonal$sd_names)
  reference <- random_availability_means(diagonal)$mean
  # z and the indicator columns of flag:x are pure rescalings in both blocks:
  # flag[FALSE]:x and flag[TRUE]:x are both divided by sd(x), so their shared
  # SD is certified also in the correlated block
  expect_equal(reference[["(mu) sd(z)"]], diagonal$tau[2L] / s_z, tolerance = 1e-12)
  expect_equal(reference[["(mu) sd(flag:x)"]], diagonal$tau[3L] / s_x, tolerance = 1e-12)

  for(mode in c("standard", "full", "raw")){
    result <- random_availability_means(correlated, mode)
    values <- result$mean
    unavailable <- names(values)[is.na(values)]
    expect_false(any(c("(mu) sd(flag:x)", "(mu) sd(z)", "(mu) cor(z,flag[FALSE]:x)",
                       "(mu) cor(z,flag[TRUE]:x)", "(mu) cor(flag[FALSE]:x,flag[TRUE]:x)") %in% unavailable),
                 info = mode)
    if(mode != "raw"){
      expect_equal(values[["(mu) sd(z)"]], reference[["(mu) sd(z)"]], tolerance = 1e-12, info = mode)
      expect_equal(values[["(mu) sd(flag:x)"]], reference[["(mu) sd(flag:x)"]], tolerance = 1e-12, info = mode)
      expect_equal(unname(values[c("(mu) cor(z,flag[FALSE]:x)", "(mu) cor(z,flag[TRUE]:x)",
                                    "(mu) cor(flag[FALSE]:x,flag[TRUE]:x)")]),
                   rep(correlated$correlation, 3L), tolerance = 1e-12, info = mode)
      # only the intercept rows, which the flag-specific intercepts would shift, are unavailable
      expect_true(all(c("(mu) sd(intercept)", "(mu) cor(intercept,z)") %in% unavailable), info = mode)
      expect_true(all(grepl("intercept", unavailable, fixed = TRUE)), info = mode)
      expect_false("(mu) sd(flag:x)" %in% names(attr(result$table, "footnotes")), info = mode)
    }
  }
  # raw coordinates: the shared SD leaf is its rescaled value
  raw <- random_availability_means(correlated, "raw")
  shared_leaf <- grep("flag", rownames(raw$table)[grep("sd(", rownames(raw$table), fixed = TRUE)], value = TRUE)
  expect_equal(unname(raw$mean[shared_leaf]), correlated$tau[3L] / s_x, tolerance = 1e-12)
  expect_equal(unname(raw$mean[grep("sd(z", names(raw$mean), fixed = TRUE)]), diagonal$tau[2L] / s_z,
               tolerance = 1e-12)
})

test_that("named fallback maps preserve pure random-slope prior rescalings", {


  data <- random_block_scale_data()
  setup <- random_block_scale_fit(
    ~ 1 + x + diag(1 + f:x | id), data,
    prior_random(id = random_block(
      sd = prior("gamma", list(2, 2)), monitor = random_block_scale_monitor()
    ))
  )
  scale <- attr(setup$fit, "formula_scale")$mu
  design <- attr(setup$fit, "formula_design")$mu
  laws <- .random_sd_original_scale_laws(scale, "mu", design)
  slopes <- setup$sd_names[-1L]
  multiplier <- 1 / stats::sd(data$x)
  expect_equal(unname(laws$scale[slopes]), rep(multiplier, length(slopes)), tolerance = 1e-12)
  expect_false(any(slopes %in% names(laws$refused)))

  catalog <- parameter_catalog(setup$fit)
  selection <- parameter_catalog_resolve(catalog, "(mu) sd(intercept)")
  density <- parameter_prior_density(setup$fit, selection)
  expect_false(is.null(density))
  expect_equal(prior_density_ordinate(density, .4)$log_density,
               stats::dgamma(.4, 2, 2, log = TRUE), tolerance = 1e-12)
  owners <- unique(sub("\\[.*$", "", slopes))
  mixed <- as_mixed_posteriors(setup$fit, owners, transform_scaled = TRUE)
  densities <- posterior_metadata(mixed, "prior_densities")
  grid <- c(.1, .4, 1)
  for(slope in slopes){
    expect_equal(random_block_density_ordinate(densities[[slope]], grid),
                 stats::dgamma(grid / multiplier, 2, 2) / multiplier, tolerance = 1e-8)
  }
  for(posterior in mixed){
    expect_no_error(posterior_measure_check(posterior, "prior_density"))
  }
})

test_that("unavailable transformed intercept correlations do not hide valid slope pairs", {

  data <- random_block_scale_data()
  R <- matrix(.25, 4L, 4L)
  diag(R) <- 1
  R_names <- outer(1:4, 1:4, function(i, j) paste0("mu__xREx__id_xRE_CORx_R[", i, ",", j, "]"))
  L_names <- sub("_xRE_CORx_R", "_xRE_CORx_L", R_names, fixed = TRUE)
  setup <- random_block_scale_fit(
    R_coded(~ 1 + x + us(1 + f:x | id)), data,
    prior_random(id = random_block(sd = prior("gamma", list(2, 2)),
      cor = prior_lkj(eta = 1), monitor = random_block_scale_monitor(correlation = TRUE))),
    extra = list(values = c(as.vector(R), as.vector(t(chol(R)))),
                 names = c(as.vector(R_names), as.vector(L_names)))
  )
  for(mode in c("standard", "full", "raw")){
    samples <- JAGS_estimates_table(setup$fit, transform_scaled = TRUE,
      random_effects_summary = mode, return_samples = TRUE, remove_diagnostics = TRUE)
    intercept <- grepl("sd(intercept", colnames(samples), fixed = TRUE) |
      (grepl("cor(", colnames(samples), fixed = TRUE) & grepl("intercept", colnames(samples), fixed = TRUE))
    expect_true(any(intercept))
    expect_true(all(is.na(samples[, intercept])))
    slope_pair <- grepl("cor(f[b]:x,f[a]:x", colnames(samples), fixed = TRUE) |
      grepl("cor(f[a]:x,f[b]:x", colnames(samples), fixed = TRUE)
    expect_true(any(slope_pair))
    expect_equal(as.numeric(samples[, slope_pair]), rep(.25, nrow(samples) * sum(slope_pair)), tolerance = 1e-12)
    table <- JAGS_estimates_table(setup$fit, transform_scaled = TRUE,
      random_effects_summary = mode, remove_diagnostics = TRUE)
    expect_false(any(grepl("both SDs are positive", attr(table, "footnotes"), fixed = TRUE)))
  }
})

test_that("dropping numeric interaction slopes retains an identified intercept", {

  data <- data.frame(x = c(2, 4, 7, 9), z = c(1, 3, 2, 7),
                     id = factor(c("a", "a", "b", "b")))
  for(scaled in list(list(x = TRUE), list(x = TRUE, z = TRUE))){
    compiled <- JAGS_formula(~ 1 + x + z + diag(1 + x:z | id), "mu", data,
      prior_list = list(intercept = prior("normal", list(0, 1)),
                        x = prior("normal", list(0, 1)), z = prior("normal", list(0, 1))),
      formula_scale = scaled,
      prior_random = prior_random(id = random_block(
        sd = prior("gamma", list(2, 2)), monitor = random_block_scale_monitor())))
    sd_names <- compiled$formula_design$random_effects[[1L]]$sd_parameter_names
    posterior <- matrix(rep(c(0, 0, 0, .5, 1), 3L), nrow = 3L, byrow = TRUE,
      dimnames = list(NULL, c("mu_intercept", "mu_x", "mu_z", sd_names)))
    fit <- make_random_scale_table_fit(compiled, posterior)
    shift <- if("z" %in% names(scaled)) mean(data$x) * mean(data$z) /
      (stats::sd(data$x) * stats::sd(data$z)) else 0
    expected <- sqrt(.5^2 + shift^2)
    for(mode in c("standard", "full", "raw")){
      table <- JAGS_estimates_table(fit, transform_scaled = TRUE,
        random_effects_summary = mode, remove_diagnostics = TRUE)
      row <- grep("sd(intercept", rownames(table), fixed = TRUE)
      expect_length(row, 1L)
      expect_equal(as.data.frame(table)[row, "Mean"], expected, tolerance = 1e-12)
      expect_length(attr(table, "footnotes"), 0L)
    }
  }
})

# Allocated random-effect SDs that are pure rescalings on the original predictor
# scale: synthetic fits whose draws are prior draws of the monitored coordinates.
alloc_scale_data <- function(x = NULL){

  set.seed(11)
  data <- data.frame(
    x = stats::rnorm(24L, 5, 3),
    z = stats::rnorm(24L, -2, 0.5),
    flag = rep(c(TRUE, FALSE), 12L),
    g = factor(rep(sprintf("g%d", 1:6), each = 4L)),
    d = factor(rep(c("a", "b", "c"), 8L))
  )
  if(!is.null(x)) data$x <- x
  data
}

# The columns a fit of 'formula_result' monitors: the prior coordinates (a
# direct SD prior of several leaves by its leaves), the inclusion indicators of
# its allocations, and per block the SD leaves and the LKJ nodes.
alloc_scale_columns <- function(formula_result){

  priors <- formula_result$prior_list
  design <- formula_result$formula_design
  leaves <- unlist(lapply(design$random_effects, function(term) term$sd_parameter_names), use.names = FALSE)
  columns <- unlist(lapply(names(priors), function(name){
    prior <- priors[[name]]
    if(is.prior.simplex(prior)){
      return(paste0(name, "[", seq_along(prior$parameters$alpha), "]"))
    }
    if(any(startsWith(leaves, paste0(name, "[")))){
      return(character())
    }
    c(if(is.prior.mixture(prior)) paste0(name, "_indicator"), name)
  }), use.names = FALSE)
  columns <- c(columns, .bt_random_variance_allocation_inclusion_indicator_names(list(mu = design)))
  for(term in design$random_effects){
    columns <- c(columns, unique(term$sd_parameter_names))
    if(identical(term$correlation$type, "lkj")){
      K <- term$n_columns
      columns <- c(columns,
        .prior_monitor_matrix_names(term$correlation$cholesky_name, K),
        .prior_monitor_matrix_names(term$correlation$correlation_name, K),
        term$correlation$primitive_names)
    }
  }
  unique(columns)
}

# 'drop', a pattern of monitored columns removed from the fit (e.g. the
# Dirichlet weights, so that the SDs are read from their monitored leaves)
alloc_scale_fit <- function(formula, prior_random, data = alloc_scale_data(),
                            scale = list(x = TRUE), n = 2000L, seed = 7L, drop = NULL){

  fixed <- list(intercept = prior("normal", list(0, 1)), x = prior("normal", list(0, 1)))
  if("z" %in% all.vars(formula)) fixed$z <- prior("normal", list(0, 1))
  formula_result <- JAGS_formula(formula, "mu", data, prior_list = fixed,
    formula_scale = scale, prior_random = prior_random)
  placeholder <- .prior_monitor_test_fit(formula_result, alloc_scale_columns(formula_result))
  draws <- transform_prior_samples(placeholder, n_samples = n, seed = seed, formula_scale = list())
  if(!is.null(drop)){
    draws <- draws[, !grepl(drop, colnames(draws)), drop = FALSE]
  }
  fit <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(draws)), formula_result$prior_list,
    list(mu = formula_result$formula_design), list(mu = formula_result$formula_scale))

  list(fit = fit, draws = draws, data = data, formula_result = formula_result)
}

alloc_scale_sd_prior <- function(){

  prior("gamma", list(2, 2))
}

alloc_scale_component <- function(scale = "mean_variance", sd = alloc_scale_sd_prior(), alpha = c(1, 2)){

  prior_random(random_variance_allocation(
    name = "gc", terms = "g", target = "sd_component", scale = scale, sd = sd,
    weights = prior("dirichlet", list(alpha = alpha))
  ))
}

alloc_scale_gated_total <- function(){

  random_variance_allocation(
    name = "tot", terms = c(g = "g", d = "d"), scale = "total_variance",
    sd = alloc_scale_sd_prior(), weights = prior("dirichlet", list(alpha = c(1.5, 2.5))),
    inclusion = list(g = prior("beta", list(3, 2)))
  )
}

# The variants: the fixture, and the original-scale SDs that are pure
# rescalings with their factor |c| (1 / sd of their predictor).
alloc_scale_variants <- function(){

  data <- alloc_scale_data()
  c_x <- 1 / stats::sd(data$x)
  c_z <- 1 / stats::sd(data$z)
  center0 <- alloc_scale_data(x = rep(c(-3, -1, 1, 3), 6L))
  stopifnot(mean(center0$x) == 0)
  list(
    mean_var_us = list(
      setup = function() alloc_scale_fit(~ 1 + x + us(1 + x | g), alloc_scale_component()),
      rescaled = c("(mu) sd(x)" = c_x), composite = "(mu) sd(intercept)", correlated = TRUE),
    mean_var_diag = list(
      setup = function() alloc_scale_fit(~ 1 + x + diag(1 + x | g), alloc_scale_component()),
      rescaled = c("(mu) sd(x)" = c_x), composite = "(mu) sd(intercept)", correlated = FALSE),
    total_var_us = list(
      setup = function() alloc_scale_fit(~ 1 + x + us(1 + x | g), alloc_scale_component("total_variance")),
      rescaled = c("(mu) sd(x)" = c_x), composite = "(mu) sd(intercept)", correlated = TRUE),
    two_slopes_us = list(
      setup = function() alloc_scale_fit(~ 1 + x + z + us(1 + x + z | g),
        alloc_scale_component(alpha = c(1, 2, 3)), scale = list(x = TRUE, z = TRUE)),
      rescaled = c("(mu) sd(x)" = c_x, "(mu) sd(z)" = c_z), composite = "(mu) sd(intercept)", correlated = TRUE),
    mean_var_us_center0 = list(
      setup = function() alloc_scale_fit(~ 1 + x + us(1 + x | g), alloc_scale_component(), data = center0),
      rescaled = c("(mu) sd(intercept)" = 1, "(mu) sd(x)" = 1 / stats::sd(center0$x)), composite = character()),
    spike_source = list(
      setup = function() alloc_scale_fit(~ 1 + x + diag(1 + x | g), alloc_scale_component(sd = prior_mixture(list(
        prior("point", list(location = 0)), alloc_scale_sd_prior()), is_null = c(TRUE, FALSE)))),
      rescaled = c("(mu) sd(x)" = c_x), composite = "(mu) sd(intercept)", correlated = FALSE),
    nested_gated = list(
      setup = function() alloc_scale_fit(~ 1 + x + us(1 + x | g) + random(1 | d, name = "d", covariance = "diag"),
        prior_random(alloc_scale_gated_total(), random_variance_allocation(
          name = "gc", parent = allocation_ref("tot", "g"), terms = "g", target = "sd_component",
          scale = "mean_variance", weights = prior("dirichlet", list(alpha = c(1, 2)))))),
      rescaled = c("(mu) g: sd(x)" = c_x), composite = "(mu) g: sd(intercept)", correlated = TRUE),
    block_slope = list(
      setup = function() alloc_scale_fit(~ 1 + x + random(0 + x | g, name = "g", covariance = "diag") +
        random(1 | d, name = "d", covariance = "diag"), prior_random(alloc_scale_gated_total())),
      rescaled = c("(mu) g: sd(x)" = c_x), composite = character()),
    gate_only_slope = list(
      setup = function() alloc_scale_fit(~ 1 + x + random(0 + x | g, name = "g", covariance = "diag"),
        prior_random(random_variance_allocation(name = "tot", terms = c(g = "g"), sd = alloc_scale_sd_prior(),
          inclusion = list(g = prior("beta", list(3, 2)))))),
      rescaled = c("(mu) sd(x)" = c_x), composite = character())
  )
}

# A gate-only slope whose scale prior mixes a point at 3 with Gamma(2, 2), and
# a predictor with sd(x) = 2 exactly (c = 1/2)
alloc_scale_point_mixture_fit <- function(){

  data <- alloc_scale_data(x = 3 + c(4, -4, rep(c(2, -2), 7L), 1, 1, -1, -1, 0, 0, 0, 0))
  stopifnot(stats::sd(data$x) == 2)
  alloc_scale_fit(~ 1 + x + random(0 + x | g, name = "g", covariance = "diag"),
    prior_random(random_variance_allocation(name = "tot", terms = c(g = "g"),
      sd = prior_mixture(list(prior("point", list(location = 3)), alloc_scale_sd_prior()),
        is_null = c(TRUE, FALSE)),
      inclusion = list(g = prior("beta", list(3, 2))))), data = data)
}

# 'fit' with the stored original-scale keys of 'names' carrying 'scale' (an SD
# whose scale leaves the double range cannot be standardized portably from data)
alloc_scale_with_scale <- function(fit, names, scale){

  map <- attr(fit, "parameter_map")
  quantities <- map$quantities
  for(name in names){
    row <- match(name, quantities$canonical_name)
    quantities$extraction_key[[row]]$source_scale <- scale
  }
  attr(fit, "parameter_map") <- .bt_parameter_map_new(map$coordinates, quantities, map$aliases, map$relationships)
  fit
}

alloc_scale_variance_name <- function(name){

  sub("sd(", "var(", name, fixed = TRUE)
}

alloc_scale_selection <- function(fit, name, original = TRUE){

  parameter_catalog_resolve(parameter_catalog(fit, transform_scaled = original, apply_modifiers = FALSE), name)
}

alloc_scale_key <- function(fit, name, original = TRUE){

  quantities <- parameter_catalog(fit, transform_scaled = original)$quantities
  quantities$extraction_key[[match(name, quantities$canonical_name)]]
}

alloc_scale_points <- function(density){

  if(is.null(density$points)) data.frame(x = numeric(), p = numeric()) else density$points
}

alloc_scale_log_ordinates <- function(density, values){

  vapply(values, function(value) prior_density_ordinate(density, value)$log_density, numeric(1))
}

# parameter_prior_density() of the selection, also conditional on its
# inclusion event (as parameter_mixed_posterior(conditional = TRUE) uses it)
alloc_scale_density <- function(fit, name, original = TRUE, conditional = FALSE){

  selection <- alloc_scale_selection(fit, name, original)
  .bt_parameter_prior_density_quantity(.bt_parameter_selection_fit(fit, selection), selection,
    n_grid = .prior_linear_density_default_grid(), tail_prob = .prior_linear_density_tail_prob(),
    conditional = conditional)
}

test_that("allocated SDs that are pure rescalings declare their scale and their allocation dependencies", {

  for(variant in names(alloc_scale_variants())){
    spec <- alloc_scale_variants()[[variant]]
    setup <- spec$setup()
    for(name in names(spec$rescaled)){
      for(variance in c(FALSE, TRUE)){
        quantity <- if(variance) alloc_scale_variance_name(name) else name
        info <- paste(variant, quantity)
        original <- alloc_scale_key(setup$fit, quantity)
        fitted <- alloc_scale_key(setup$fit, quantity, original = FALSE)
        # the fitted-scale key is the composite of the allocation coordinates
        expect_identical(fitted$source_type, "composite", info = info)
        expect_identical(fitted$source_transform, if(variance) "square" else "random_sd", info = info)
        expect_identical(fitted$source_scale, NA_real_, info = info)
        # the original-scale key reads the same coordinates and carries |c|
        expect_identical(original$source_type, "composite", info = info)
        expect_identical(original$source_parameter, "", info = info)
        expect_identical(original$source_transform, if(variance) "random_var" else "random_sd", info = info)
        expect_lt(abs(original$source_scale - spec$rescaled[[name]]), 1e-15 * spec$rescaled[[name]])
        expect_identical(original$dependencies, fitted$dependencies, info = info)
        expect_false(any(grepl("_xRE_CORx_", original$dependencies, fixed = TRUE)), info = info)
        expect_identical(original$allocation_derived, fitted$allocation_derived, info = info)
      }
    }
    # an SD that combines several fitted SDs keeps its composite key
    for(name in spec$composite){
      for(variance in c(FALSE, TRUE)){
        quantity <- if(variance) alloc_scale_variance_name(name) else name
        info <- paste(variant, quantity)
        original <- alloc_scale_key(setup$fit, quantity)
        expect_identical(original$source_scale, NA_real_, info = info)
        expect_identical(original$source_transform, if(variance) "square" else "random_sd", info = info)
        expect_null(parameter_prior_density(setup$fit, alloc_scale_selection(setup$fit, quantity)))
        if(isTRUE(spec$correlated)){
          expect_true(any(grepl("_xRE_CORx_", original$dependencies, fixed = TRUE)), info = info)
        }
      }
    }
  }
})

test_that("the prior law of a rescaled allocated SD is its fitted law rescaled by the scale", {

  variants <- alloc_scale_variants()
  for(variant in setdiff(names(variants), "nested_gated")){
    spec <- variants[[variant]]
    setup <- spec$setup()
    for(name in names(spec$rescaled)){
      for(variance in c(FALSE, TRUE)){
        quantity <- if(variance) alloc_scale_variance_name(name) else name
        factor <- spec$rescaled[[name]]^if(variance) 2 else 1
        for(conditional in c(FALSE, TRUE)){
          info <- paste(variant, quantity, if(conditional) "conditional")
          original <- alloc_scale_density(setup$fit, quantity, conditional = conditional)
          fitted <- alloc_scale_density(setup$fit, quantity, original = FALSE, conditional = conditional)
          expect_false(is.null(original), info = info)
          expect_false(is.null(fitted), info = info)
          # atoms at the mapped locations with the same probabilities
          original_points <- alloc_scale_points(original)
          fitted_points <- alloc_scale_points(fitted)
          expect_identical(nrow(original_points), nrow(fitted_points), info = info)
          if(nrow(fitted_points) > 0L){
            expect_lt(max(abs(original_points$x - factor * fitted_points$x)), 1e-15, label = info)
            expect_lt(max(abs(original_points$p - fitted_points$p)), 1e-15, label = info)
          }
          # route ordinates: f_original(y) = f_fitted(y / factor) / factor
          values <- factor * c(0.005, 0.02, 0.1, 0.3, 0.7, 1, 1.6, 2.5, 4)
          difference <- alloc_scale_log_ordinates(original, values) -
            (alloc_scale_log_ordinates(fitted, values / factor) - log(factor))
          expect_lt(max(abs(difference)), 1e-10, label = info)
        }
      }
    }
  }
})

alloc_scale_key_support <- function(fit, name, original = TRUE){

  quantities <- parameter_catalog(fit, transform_scaled = original)$quantities
  quantities$support[[match(name, quantities$canonical_name)]]
}

test_that("the original-scale law of an allocated slope SD agrees with direct integration of its product", {

  # sd(x) = T sqrt(2 w) / s with T ~ Gamma(2, 2) and w ~ Beta(2, 1), the second
  # share of a mean-variance Dirichlet(1, 2) over K = 2 components
  setup <- alloc_scale_variants()$mean_var_us$setup()
  s <- stats::sd(setup$data$x)
  sd_density <- function(y){
    stats::integrate(function(w){
      2 * w * stats::dgamma(y * s / sqrt(2 * w), 2, 2) * s / sqrt(2 * w)
    }, 0, 1, rel.tol = 1e-12, abs.tol = 0)$value
  }
  values <- c(0.01, 0.05, 0.1, 0.2, 0.4, 0.8, 1.5)
  reference <- log(vapply(values, sd_density, numeric(1)))
  route <- alloc_scale_log_ordinates(parameter_prior_density(
    setup$fit, alloc_scale_selection(setup$fit, "(mu) sd(x)")), values)
  expect_lt(max(abs(route - reference)), 1e-8)
  # the variance v = sd^2: f(v) = f_sd(sqrt(v)) / (2 sqrt(v))
  variances <- values^2
  reference <- log(vapply(sqrt(variances), sd_density, numeric(1)) / (2 * sqrt(variances)))
  route <- alloc_scale_log_ordinates(parameter_prior_density(
    setup$fit, alloc_scale_selection(setup$fit, "(mu) var(x)")), variances)
  expect_lt(max(abs(route - reference)), 1e-8)
})

test_that("the original-scale laws of a gated chain and of a point-mixture scale prior agree with their closed forms", {

  # the gated block-target slope: sd(x) = c T sqrt(W) G with T ~ Gamma(2, 2),
  # W ~ Beta(1.5, 2.5) (total variance, component g) and the gate
  # G ~ Bernoulli(3 / 5); its variance v = sd^2 has f(v) = f_sd(sqrt(v)) / (2 sqrt(v))
  setup <- alloc_scale_variants()$block_slope$setup()
  c_x <- 1 / stats::sd(setup$data$x)
  sd_density <- function(y){
    stats::integrate(function(w){
      stats::dgamma(y / (c_x * sqrt(w)), 2, 2) / (c_x * sqrt(w)) * stats::dbeta(w, 1.5, 2.5)
    }, 0, 1, rel.tol = 1e-12, abs.tol = 0)$value
  }
  values <- c_x * c(0.05, 0.2, 0.6, 1.2, 2.5)
  reference <- vapply(values, sd_density, numeric(1))
  for(conditional in c(FALSE, TRUE)){
    included <- if(conditional) 1 else 3 / 5
    for(variance in c(FALSE, TRUE)){
      name <- if(variance) "(mu) g: var(x)" else "(mu) g: sd(x)"
      info <- paste(name, if(conditional) "conditional")
      density <- alloc_scale_density(setup$fit, name, conditional = conditional)
      expected <- if(variance) included * reference / (2 * values) else included * reference
      route <- alloc_scale_log_ordinates(density, if(variance) values^2 else values)
      expect_lt(max(abs(route - log(expected))), 1e-8, label = info)
      points <- alloc_scale_points(density)
      if(conditional){
        expect_identical(nrow(points), 0L, info = info)
      }else{
        expect_identical(points$x, 0, info = info)
        expect_lt(abs(points$p - 2 / 5), 1e-15, label = info)
      }
    }
  }

  # the gate-only slope with the scale prior 1/2 point(3) + 1/2 Gamma(2, 2) and
  # c = 1/2: sd(x) = c T G has the atoms 0 (gate off, 2/5) and c 3 = 1.5
  # (3/5 * 1/2) and the continuous part 3/10 dgamma(y / c, 2, 2) / c; given
  # the open gate, the atom 1.5 (1/2) and 1/2 dgamma(y / c, 2, 2) / c
  setup <- alloc_scale_point_mixture_fit()
  c_x <- 1 / 2
  values <- c(0.1, 0.4, 0.9, 1.7, 3)
  for(conditional in c(FALSE, TRUE)){
    continuous <- if(conditional) 1 / 2 else 3 / 10
    atoms <- if(conditional){
      data.frame(x = 1.5, p = 1 / 2)
    }else{
      data.frame(x = c(0, 1.5), p = c(2 / 5, 3 / 10))
    }
    for(variance in c(FALSE, TRUE)){
      name <- if(variance) "(mu) var(x)" else "(mu) sd(x)"
      info <- paste(name, if(conditional) "conditional")
      density <- alloc_scale_density(setup$fit, name, conditional = conditional)
      expected <- continuous * stats::dgamma(values / c_x, 2, 2) / c_x
      if(variance) expected <- expected / (2 * values)
      route <- alloc_scale_log_ordinates(density, if(variance) values^2 else values)
      expect_lt(max(abs(route - log(expected))), 1e-12, label = info)
      points <- alloc_scale_points(density)
      expect_identical(points$x, if(variance) atoms$x^2 else atoms$x, info = info)
      expect_lt(max(abs(points$p - atoms$p)), 1e-15, label = info)
    }
  }
})

test_that("draws of a rescaled allocated SD are the fitted SD over the predictor SD and need no correlation coordinates", {

  for(variant in c("mean_var_us", "two_slopes_us", "total_var_us")){
    spec <- alloc_scale_variants()[[variant]]
    setup <- spec$setup()
    for(name in names(spec$rescaled)){
      info <- paste(variant, name)
      # the original-scale slope is the fitted slope over the predictor's SD
      predictor <- sub(".*sd\\((.*)\\)$", "\\1", name)
      fitted <- as.numeric(as.matrix(parameter_draws(setup$fit, alloc_scale_selection(setup$fit, name, FALSE))))
      expected <- fitted / stats::sd(setup$data[[predictor]])
      selection <- alloc_scale_selection(setup$fit, name)
      draws <- as.numeric(as.matrix(parameter_draws(setup$fit, selection)))
      expect_lt(max(abs(draws - expected) / expected), 1e-12, label = info)
      # supplied draws of the declared dependencies alone
      dependencies <- alloc_scale_key(setup$fit, name)$dependencies
      supplied <- setup$draws[, dependencies, drop = FALSE]
      expect_identical(as.numeric(as.matrix(parameter_draws(setup$fit, selection, model_samples = supplied))),
        draws, info = info)
      variance <- alloc_scale_selection(setup$fit, alloc_scale_variance_name(name))
      expect_identical(as.numeric(as.matrix(parameter_draws(setup$fit, variance, model_samples = supplied))),
        draws^2, info = info)
    }
  }
})

test_that("a representable rescaled SD whose square underflows is returned and its variance refused", {

  setup <- alloc_scale_variants()$mean_var_us$setup()
  dependencies <- alloc_scale_key(setup$fit, "(mu) sd(x)")$dependencies
  source <- setup$formula_result$formula_design$random_effects[[1L]]$sd_binding$allocations[[1L]]$source$name
  supplied <- setup$draws[1:5, dependencies, drop = FALSE]
  supplied[1L, source] <- 1e-163
  draws_of <- function(name, original = TRUE){
    as.numeric(as.matrix(parameter_draws(setup$fit, alloc_scale_selection(setup$fit, name, original),
      model_samples = supplied)))
  }
  fitted <- draws_of("(mu) sd(x)", FALSE)
  draws <- draws_of("(mu) sd(x)")
  # the SD of the first draw is positive and representable, its square is not
  expect_true(fitted[[1L]] > 0 && draws[[1L]] > 0 && draws[[1L]]^2 == 0)
  expect_lt(max(abs(draws / (fitted / stats::sd(setup$data$x)) - 1)), 1e-12)
  refusal <- expect_error(draws_of("(mu) var(x)"), class = "BayesTools_formula_transform_unavailable")
  expect_identical(refusal$reason, "nonfinite_transform")
  expect_identical(refusal$draws, 1L)
})

test_that("a rescaled SD read from its monitored leaf is returned where representable and its variance refused", {

  # without the Dirichlet weights the SD is read from its monitored leaf
  setup <- alloc_scale_fit(~ 1 + x + us(1 + x | g), alloc_scale_component(), drop = "__weight")
  key <- alloc_scale_key(setup$fit, "(mu) sd(x)")
  expect_identical(key$dependencies, unique(setup$formula_result$formula_design$random_effects[[1L]]$sd_parameter_names)[[2L]])
  supplied <- setup$draws[1:5, key$dependencies, drop = FALSE]
  # fitted SDs whose rescaled squares underflow (1) and overflow (2), and an
  # exact zero (3) and an infinite SD (4), which pass as on the composite path
  supplied[1:4, 1L] <- c(1e-163, 1e160, 0, Inf)
  leaf <- as.numeric(supplied[, 1L])
  draws_of <- function(name, original = TRUE){
    as.numeric(as.matrix(parameter_draws(setup$fit, alloc_scale_selection(setup$fit, name, original),
      model_samples = supplied)))
  }
  draws <- draws_of("(mu) sd(x)")
  # the SDs are the rescaled leaf; those of draws 1 and 2 are representable, their squares are not
  expect_identical(draws, leaf * key$observed_sd_scale)
  expect_true(draws[[1L]] > 0 && draws[[1L]]^2 == 0)
  expect_true(is.finite(draws[[2L]]) && draws[[2L]]^2 == Inf)
  refusal <- expect_error(draws_of("(mu) var(x)"), class = "BayesTools_formula_transform_unavailable")
  expect_identical(refusal$reason, "nonfinite_transform")
  expect_identical(refusal$draws, 1:2)
  expect_match(conditionMessage(refusal), "the transformed variance of 2 draws is not representable", fixed = TRUE)
  # the fitted scale is unchanged
  expect_identical(draws_of("(mu) var(x)", FALSE), leaf^2)
})

test_that("gate states and supports of a rescaled allocated SD are the fitted ones mapped by its scale", {

  variants <- alloc_scale_variants()
  for(variant in c("spike_source", "nested_gated", "block_slope", "gate_only_slope")){
    spec <- variants[[variant]]
    setup <- spec$setup()
    for(name in names(spec$rescaled)){
      for(variance in c(FALSE, TRUE)){
        quantity <- if(variance) alloc_scale_variance_name(name) else name
        factor <- spec$rescaled[[name]]^if(variance) 2 else 1
        info <- paste(variant, quantity)
        original <- parameter_gate_states(setup$fit, alloc_scale_selection(setup$fit, quantity))
        fitted <- parameter_gate_states(setup$fit, alloc_scale_selection(setup$fit, quantity, FALSE))
        expect_false(is.null(original), info = info)
        expect_identical(original$event, fitted$event, info = info)
        expect_identical(original$continuous, fitted$continuous, info = info)
        expect_identical(original$atom, factor * fitted$atom, info = info)
        expect_true(any(original$atom %in% 0), info = info)
        support <- alloc_scale_key_support(setup$fit, quantity)
        fitted_support <- alloc_scale_key_support(setup$fit, quantity, FALSE)
        expect_identical(support$type, "mixed", info = info)
        expect_identical(support$type, fitted_support$type, info = info)
        expect_identical(support$exact, fitted_support$exact, info = info)
        expect_identical(support$bounds, fitted_support$bounds, info = info)
        expect_identical(support$points, factor * fitted_support$points, info = info)
      }
    }
  }

  # an open gate puts the SD on c times a positive point of the scale prior:
  # sd(x) = 2 exactly makes c = 1/2, and the point 3 gives the SD 1.5 and the
  # variance 2.25
  setup <- alloc_scale_point_mixture_fit()
  expect_identical(alloc_scale_key(setup$fit, "(mu) sd(x)")$source_scale, 0.5)
  for(variance in c(FALSE, TRUE)){
    quantity <- if(variance) "(mu) var(x)" else "(mu) sd(x)"
    expected <- if(variance) 2.25 else 1.5
    original <- parameter_gate_states(setup$fit, alloc_scale_selection(setup$fit, quantity))
    fitted <- parameter_gate_states(setup$fit, alloc_scale_selection(setup$fit, quantity, FALSE))
    expect_identical(sort(unique(stats::na.omit(original$atom))), c(0, expected))
    expect_identical(sort(unique(stats::na.omit(fitted$atom))), c(0, if(variance) 9 else 3))
    expect_identical(is.na(original$atom), is.na(fitted$atom))
    expect_identical(original$event, fitted$event)
    density <- parameter_prior_density(setup$fit, alloc_scale_selection(setup$fit, quantity))
    expect_identical(density$points$x, c(0, expected))
    expect_identical(alloc_scale_key_support(setup$fit, quantity)$points, c(0, expected))
  }
})

test_that("a rescaled allocated SD is governed by its allocation component, a composite SD by the covariance block", {

  edges <- function(fit, name){
    relationships <- parameter_relationships(fit)
    quantities <- parameter_catalog(fit)$quantities
    id <- quantities$quantity_id[match(name, quantities$canonical_name)]
    relationships[relationships$consumer_id == id, , drop = FALSE]
  }
  setup <- alloc_scale_variants()$mean_var_us$setup()
  for(kind in c("sd", "var")){
    slope <- edges(setup$fit, paste0("(mu) ", kind, "(x)"))
    expect_identical(slope$relation, paste0("block_", kind))
    expect_identical(slope$source_type, "allocation_component")
    expect_identical(slope$component, "x")
    intercept <- edges(setup$fit, paste0("(mu) ", kind, "(intercept)"))
    expect_identical(intercept$relation, "block_covariance")
    expect_identical(intercept$source_type, "random_block")
  }
  # the slope has the edges of the fitted-scale map
  fitted <- .bt_parameter_fitted_map(setup$fit)$relationships
  original <- parameter_relationships(setup$fit)
  quantities <- parameter_catalog(setup$fit)$quantities
  ids <- quantities$quantity_id[quantities$canonical_name %in% c("(mu) sd(x)", "(mu) var(x)")]
  original <- original[original$consumer_id %in% ids, , drop = FALSE]
  fitted <- fitted[fitted$consumer_id %in% ids, , drop = FALSE]
  rownames(original) <- rownames(fitted) <- NULL
  expect_identical(original, fitted)

  setup <- alloc_scale_variants()$block_slope$setup()
  for(kind in c("sd", "var")){
    slope <- edges(setup$fit, paste0("(mu) g: ", kind, "(x)"))
    expect_identical(slope$relation, paste0("block_", kind))
    expect_identical(slope$component, "g")
  }
})

test_that("the original-scale law of an allocated slope SD scales inversely with the units of its predictor", {

  values <- c(0.01, 0.05, 0.2, 0.6, 1.5)
  base <- alloc_scale_data()
  reference <- alloc_scale_fit(~ 1 + x + us(1 + x | g), alloc_scale_component(), data = base)
  reference <- parameter_prior_density(reference$fit, alloc_scale_selection(reference$fit, "(mu) sd(x)"))
  for(units in c(1e3, 1e-3)){
    data <- base
    data$x <- data$x * units
    setup <- alloc_scale_fit(~ 1 + x + us(1 + x | g), alloc_scale_component(), data = data)
    density <- parameter_prior_density(setup$fit, alloc_scale_selection(setup$fit, "(mu) sd(x)"))
    # the SD in units u is sd / u: f_u(y) = u f(u y)
    difference <- alloc_scale_log_ordinates(density, values / units) -
      (alloc_scale_log_ordinates(reference, values) + log(units))
    expect_lt(max(abs(difference)), 1e-10, label = paste("units", units))
  }
})

test_that("allocated SDs that combine several fitted SDs keep no prior law on the original scale", {

  # centering by subtraction leaves a numerically nonzero mean: the intercept
  # SD reads the slope SD through the retained entry
  data <- alloc_scale_data()
  data$x <- data$x - mean(data$x)
  expect_true(mean(data$x) != 0 && abs(mean(data$x)) < 1e-14)
  setup <- alloc_scale_fit(~ 1 + x + us(1 + x | g), alloc_scale_component(), data = data)
  for(name in c("(mu) sd(intercept)", "(mu) var(intercept)")){
    expect_identical(alloc_scale_key(setup$fit, name)$source_scale, NA_real_)
    expect_null(parameter_prior_density(setup$fit, alloc_scale_selection(setup$fit, name)))
    expect_null(parameter_gate_states(setup$fit, alloc_scale_selection(setup$fit, name)))
  }
  expect_false(is.null(parameter_prior_density(setup$fit, alloc_scale_selection(setup$fit, "(mu) sd(x)"))))

  # a shared leaf whose columns transform with different factors: only
  # `flagTRUE:x` picks up the induced term of `flag:x:z`
  setup <- alloc_scale_fit(~ 1 + x + z + diag(1 + flag + z + flag:z + flag:x + x:z + flag:x:z | g),
    prior_random(random_variance_allocation(name = "gc", terms = "g", target = "sd_component",
      scale = "mean_variance", sd = alloc_scale_sd_prior())), scale = list(x = TRUE, z = TRUE))
  design <- attr(setup$fit, "formula_design")$mu
  laws <- .random_sd_original_scale_laws(attr(setup$fit, "formula_scale")$mu, "mu",
    .bt_formula_design_random_unscale_view(design))
  shared <- "mu__xREx__g_flag__xXx__x"
  expect_identical(laws$refused[[shared]], "random_sd_prior_law_unavailable")
  leaves <- unique(design$random_effects[[1L]]$sd_parameter_names)
  quantities <- parameter_catalog(setup$fit)$quantities
  rows <- which(quantities$owner_type == "random_block" & quantities$quantity == "sd" &
    vapply(quantities$extraction_key, function(key) identical(leaves[key$index], shared), logical(1)))
  expect_length(rows, 1L)
  name <- quantities$canonical_name[[rows]]
  expect_identical(alloc_scale_key(setup$fit, name)$source_scale, NA_real_)
  expect_null(parameter_prior_density(setup$fit, alloc_scale_selection(setup$fit, name)))
})

test_that("interaction, factor-by-slope and shared logical-by-slope SDs that are pure rescalings get the rescaled law", {

  data <- alloc_scale_data()
  c_x <- 1 / stats::sd(data$x)
  c_z <- 1 / stats::sd(data$z)
  designs <- list(
    interaction = list(
      formula = ~ 1 + x + z + us(1 + x + z + x:z | g), alpha = c(1, 2, 3, 4), scale = list(x = TRUE, z = TRUE),
      rescaled = c("(mu) sd(x:z)" = c_x * c_z),
      composite = c("(mu) sd(intercept)", "(mu) sd(x)", "(mu) sd(z)")),
    factor_slope = list(
      formula = ~ 1 + x + us(1 + x + d + d:x | g), alpha = rep(1, 6), scale = list(x = TRUE),
      rescaled = c("(mu) sd(x)" = c_x, "(mu) sd(x:d[b])" = c_x, "(mu) sd(x:d[c])" = c_x),
      composite = c("(mu) sd(intercept)", "(mu) sd(d[b])", "(mu) sd(d[c])")),
    # the columns flag[FALSE]:x and flag[TRUE]:x share one SD leaf
    logical_shared = list(
      formula = ~ 1 + x + z + us(0 + z + flag:x | g), alpha = c(1, 2), scale = list(x = TRUE, z = TRUE),
      rescaled = c("(mu) sd(z)" = c_z, "(mu) sd(flag:x)" = c_x),
      composite = character())
  )
  for(design in names(designs)){
    spec <- designs[[design]]
    setup <- alloc_scale_fit(spec$formula, alloc_scale_component(alpha = spec$alpha), scale = spec$scale)
    for(name in names(spec$rescaled)){
      info <- paste(design, name)
      scale <- spec$rescaled[[name]]
      key <- alloc_scale_key(setup$fit, name)
      expect_lt(abs(key$source_scale - scale), 1e-14 * scale, label = info)
      expect_false(any(grepl("_xRE_CORx_", key$dependencies, fixed = TRUE)), info = info)
      # the fitted law in the units of c, and the fitted draws times c
      original <- alloc_scale_density(setup$fit, name)
      fitted <- alloc_scale_density(setup$fit, name, original = FALSE)
      values <- scale * c(0.05, 0.3, 1, 2)
      difference <- alloc_scale_log_ordinates(original, values) -
        (alloc_scale_log_ordinates(fitted, values / scale) - log(scale))
      expect_lt(max(abs(difference)), 1e-10, label = info)
      draws <- as.numeric(as.matrix(parameter_draws(setup$fit, alloc_scale_selection(setup$fit, name))))
      fitted_draws <- as.numeric(as.matrix(parameter_draws(setup$fit, alloc_scale_selection(setup$fit, name, FALSE))))
      expect_lt(max(abs(draws / (fitted_draws * scale) - 1)), 1e-12, label = info)
    }
    for(name in spec$composite){
      info <- paste(design, name)
      key <- alloc_scale_key(setup$fit, name)
      expect_identical(key$source_scale, NA_real_, info = info)
      expect_true(any(grepl("_xRE_CORx_", key$dependencies, fixed = TRUE)), info = info)
      expect_null(parameter_prior_density(setup$fit, alloc_scale_selection(setup$fit, name)))
    }
  }
})

test_that("an allocated intercept SD beside induced level intercepts is classified as its direct analog", {

  # The NA that JAGS_estimates_table(transform_scaled = TRUE) reports for the
  # intercept of diag(1 + d:x | g) is a reporting rule that does not redefine
  # the inference accessors or the parameter catalog (jags-formula.md, scaled
  # random blocks; decision-rationale.md). The allocated and the direct SD
  # priors of that block are classified alike, so that a change of the rule
  # changes both.
  formula <- R_coded(~ 1 + x + diag(1 + d:x | g))
  allocated <- alloc_scale_fit(formula, alloc_scale_component(alpha = rep(1, 4)))$fit
  direct <- alloc_scale_fit(formula, prior_random(g = random_block(sd = alloc_scale_sd_prior())))$fit
  c_x <- 1 / stats::sd(alloc_scale_data()$x)
  scales <- c("(mu) sd(intercept)" = 1, "(mu) sd(d[a]:x)" = c_x, "(mu) sd(d[b]:x)" = c_x, "(mu) sd(d[c]:x)" = c_x)
  for(name in names(scales)){
    allocated_key <- alloc_scale_key(allocated, name)
    direct_key <- alloc_scale_key(direct, name)
    expect_identical(direct_key$source_type, "one_to_one_transform", info = name)
    expect_identical(allocated_key$source_type, "composite", info = name)
    expect_identical(allocated_key$source_scale, direct_key$source_scale, info = name)
    expect_lt(abs(allocated_key$source_scale - scales[[name]]), 1e-15 * scales[[name]], label = name)
    expect_false(is.null(parameter_prior_density(allocated, alloc_scale_selection(allocated, name))), info = name)
    expect_false(is.null(parameter_prior_density(direct, alloc_scale_selection(direct, name))), info = name)
  }
})

test_that("a stored map without the rescaling classification keeps its composite behaviour", {

  setup <- alloc_scale_variants()$mean_var_us$setup()
  fit <- setup$fit
  primitive <- attr(fit, "formula_design")$mu$random_effects[[1L]]$correlation$primitive_names
  # the original-scale keys as maps stored before the classification hold them
  map <- attr(fit, "parameter_map")
  quantities <- map$quantities
  for(name in c("(mu) sd(x)", "(mu) var(x)")){
    row <- match(name, quantities$canonical_name)
    key <- quantities$extraction_key[[row]]
    key$source_scale <- NA_real_
    if(identical(key$evaluator, "sd_variance")) key$source_transform <- "square"
    key$dependencies <- c(key$dependencies, primitive)
    quantities$extraction_key[[row]] <- key
  }
  relationships <- .bt_build_parameter_relationships(quantities, attr(fit, "formula_design"),
    attr(fit, "prior_list"), attr(fit, "formula_scale"))
  old_fit <- fit
  attr(old_fit, "parameter_map") <- .bt_parameter_map_new(map$coordinates, quantities, map$aliases, relationships)
  for(name in c("(mu) sd(x)", "(mu) var(x)")){
    selection <- alloc_scale_selection(old_fit, name)
    expect_identical(selection$quantities$extraction_key[[1L]]$source_scale, NA_real_)
    expect_null(parameter_prior_density(old_fit, selection))
    expect_null(parameter_gate_states(old_fit, selection))
    expect_null(parameter_transform(old_fit, selection))
    old <- as.numeric(as.matrix(parameter_draws(old_fit, selection)))
    new <- as.numeric(as.matrix(parameter_draws(fit, alloc_scale_selection(fit, name))))
    expect_lt(max(abs(old - new) / new), 1e-12)
    mixed <- parameter_mixed_posterior(old_fit, selection)
    expect_null(posterior_metadata(mixed, "prior_density"))
    expect_identical(as.numeric(mixed), old)
  }
  edges <- parameter_relationships(old_fit)
  ids <- quantities$quantity_id[quantities$canonical_name %in% c("(mu) sd(x)", "(mu) var(x)")]
  expect_setequal(edges$relation[edges$consumer_id %in% ids], "block_covariance")
})

test_that("an allocated SD read from its monitored leaf as a pure rescaling has the fitted law rescaled", {

  c_x <- 1 / stats::sd(alloc_scale_data()$x)
  spike <- prior_mixture(list(prior("point", list(location = 0)), alloc_scale_sd_prior()), is_null = c(TRUE, FALSE))
  for(covariance in c("us", "diag")){
    formula <- if(identical(covariance, "us")) ~ 1 + x + us(1 + x | g) else ~ 1 + x + diag(1 + x | g)
    for(source in c("gamma", "spike")){
      component <- alloc_scale_component(sd = if(identical(source, "spike")) spike else alloc_scale_sd_prior())
      # without the Dirichlet weights the SDs are read from their monitored leaves
      setup <- alloc_scale_fit(formula, component, drop = "__weight")
      unscaled <- alloc_scale_fit(formula, component, drop = "__weight", scale = list())
      leaf <- unique(setup$formula_result$formula_design$random_effects[[1L]]$sd_parameter_names)[[2L]]
      for(variance in c(FALSE, TRUE)){
        name <- if(variance) "(mu) var(x)" else "(mu) sd(x)"
        factor <- c_x^if(variance) 2 else 1
        info <- paste(covariance, source, name)
        # the key is unchanged: the monitored leaf and its scale
        key <- alloc_scale_key(setup$fit, name)
        expect_identical(key$dependencies, leaf, info = info)
        expect_lt(abs(key$observed_sd_scale - c_x), 1e-15 * c_x, label = info)
        expect_identical(key$source_scale, NA_real_, info = info)
        # the fitted law of the same fit, and the unscaled analog's law, in the units of c
        original <- alloc_scale_density(setup$fit, name)
        expect_false(is.null(original), info = info)
        values <- factor * c(0.02, 0.1, 0.3, 0.7, 1, 1.6, 2.5)
        for(reference in list(alloc_scale_density(setup$fit, name, original = FALSE),
                              alloc_scale_density(unscaled$fit, name))){
          difference <- alloc_scale_log_ordinates(original, values) -
            (alloc_scale_log_ordinates(reference, values / factor) - log(factor))
          expect_lt(max(abs(difference)), 1e-10, label = info)
          expect_identical(alloc_scale_points(original)$x, factor * alloc_scale_points(reference)$x, info = info)
          expect_identical(alloc_scale_points(original)$p, alloc_scale_points(reference)$p, info = info)
        }
        expect_identical(alloc_scale_points(original)$x, if(identical(source, "spike")) 0 else numeric(), info = info)
        # the catalog support places the same atom
        expect_identical(alloc_scale_key_support(setup$fit, name)$points, if(identical(source, "spike")) 0 else numeric(),
          info = info)
        # gate states: the fitted events and continuity, the atoms mapped by c
        selection <- alloc_scale_selection(setup$fit, name)
        states <- parameter_gate_states(setup$fit, selection)
        fitted_states <- parameter_gate_states(setup$fit, alloc_scale_selection(setup$fit, name, FALSE))
        expect_identical(states$event, fitted_states$event, info = info)
        expect_identical(states$continuous, fitted_states$continuous, info = info)
        expect_identical(states$atom, factor * fitted_states$atom, info = info)
        # the draws are the monitored leaf rescaled; the mixed posterior carries the law
        leaf_draws <- setup$draws[, leaf] * key$observed_sd_scale
        expect_identical(as.numeric(as.matrix(parameter_draws(setup$fit, selection))),
          unname(if(variance) leaf_draws^2 else leaf_draws), info = info)
        expect_false(is.null(posterior_metadata(parameter_mixed_posterior(setup$fit, selection), "prior_density")),
          info = info)
      }
      # hypotheses are the fitted-scale hypotheses at the rescaled value
      for(operator in c("=", ">")){
        original <- as.data.frame(hypothesis_BF(setup$fit, paste("(mu) sd(x)", operator, "0.3"),
          transform_scaled = TRUE, seed = 1))$BF10
        fitted <- as.data.frame(hypothesis_BF(setup$fit, paste("(mu) sd(x)", operator, format(0.3 / c_x, digits = 17L)),
          transform_scaled = FALSE, seed = 1))$BF10
        expect_lt(abs(log(original) - log(fitted)), 1e-8, label = paste(covariance, source, operator))
      }
      # the intercept SD combines several fitted SDs
      expect_null(parameter_prior_density(setup$fit, alloc_scale_selection(setup$fit, "(mu) sd(intercept)")))
    }
  }
})

test_that("a rescaling whose square leaves the double range refuses the original-scale prior law", {

  refused <- function(fit, scale, quantity){
    for(name in c("(mu) sd(x)", "(mu) var(x)")){
      selection <- alloc_scale_selection(fit, name)
      refusal <- expect_error(parameter_prior_density(fit, selection),
        class = "BayesTools_formula_measure_unavailable")
      expect_identical(refusal$reason, "numerical_scale_unavailable", info = name)
      expect_identical(refusal$scale, scale, info = name)
      # the message names the public quantity, not its internal name, and the
      # quantity that left the normal double range
      message <- conditionMessage(refusal)
      expect_match(message, paste0(
        "The prior law of an original-scale random-effect ", if(grepl("var(", name, fixed = TRUE)) "variance" else "SD",
        " of block 'g' of formula parameter 'mu' is unavailable: ", quantity, ", with c = "), fixed = TRUE)
      expect_match(message, "lies outside the normal double range", fixed = TRUE)
      expect_false(grepl(alloc_scale_key(fit, name)$summary_name, message, fixed = TRUE), info = name)
      # the events do not depend on the scale, and this SD has no atom
      expect_identical(parameter_gate_states(fit, selection),
        parameter_gate_states(fit, alloc_scale_selection(fit, name, FALSE)), info = name)
      # the fitted scale keeps its law
      expect_false(is.null(parameter_prior_density(fit, alloc_scale_selection(fit, name, FALSE))), info = name)
    }
  }
  # the mixed posterior reads the prior law and refuses with it
  mixed_refused <- function(fit, name, reason){
    refusal <- expect_error(parameter_mixed_posterior(fit, alloc_scale_selection(fit, name)),
      class = "BayesTools_formula_transform_unavailable")
    expect_identical(refusal$reason, reason, info = name)
  }

  # a predictor in units of 1e-160: c = 1 / sd(x) is about 4e159 and c^2 overflows
  data <- alloc_scale_data()
  data$x <- data$x * 1e-160
  setup <- alloc_scale_fit(~ 1 + x + us(1 + x | g), alloc_scale_component(), data = data)
  scale <- alloc_scale_key(setup$fit, "(mu) sd(x)")$source_scale
  expect_lt(abs(scale * stats::sd(data$x) - 1), 1e-14)
  expect_identical(scale^2, Inf)
  refused(setup$fit, scale, "the square of c")
  mixed_refused(setup$fit, "(mu) sd(x)", "numerical_scale_unavailable")
  # the catalog is built: its support places no atom it cannot represent
  expect_identical(alloc_scale_key_support(setup$fit, "(mu) sd(x)")$bounds, c(0, Inf))
  # the SDs c sd are representable and returned; their squares are refused
  fitted <- as.numeric(as.matrix(parameter_draws(setup$fit, alloc_scale_selection(setup$fit, "(mu) sd(x)", FALSE))))
  draws <- as.numeric(as.matrix(parameter_draws(setup$fit, alloc_scale_selection(setup$fit, "(mu) sd(x)"))))
  expect_true(all(is.finite(draws)))
  expect_lt(max(abs(draws / (fitted * scale) - 1)), 1e-15)
  refusal <- expect_error(parameter_draws(setup$fit, alloc_scale_selection(setup$fit, "(mu) var(x)")),
    class = "BayesTools_formula_transform_unavailable")
  expect_identical(refusal$reason, "nonfinite_transform")
  mixed_refused(setup$fit, "(mu) var(x)", "nonfinite_transform")

  # a scale whose square underflows the normal double range
  fit <- alloc_scale_with_scale(alloc_scale_variants()$mean_var_us$setup()$fit, c("(mu) sd(x)", "(mu) var(x)"), 1e-160)
  expect_true(1e-160^2 < .Machine$double.xmin)
  refused(fit, 1e-160, "the square of c")
  mixed_refused(fit, "(mu) sd(x)", "numerical_scale_unavailable")

  # a finite c^2 whose allocation share's scale k c^2 (k = 2 components) overflows
  fit <- alloc_scale_with_scale(alloc_scale_variants()$mean_var_us$setup()$fit, c("(mu) sd(x)", "(mu) var(x)"), 1e154)
  expect_true(is.finite(1e154^2) && !is.finite(2 * 1e154^2))
  refused(fit, 1e154, "the scale k c^2 of its allocation share (k = 2)")
})

test_that("gate states of a rescaled SD refuse only an atom that leaves the double range", {

  # the gate-only slope with a point 3 in its scale prior: its atoms are 0 and c 3
  setup <- alloc_scale_point_mixture_fit()
  names <- c("(mu) sd(x)", "(mu) var(x)")
  states_of <- function(fit, name) parameter_gate_states(fit, alloc_scale_selection(fit, name))
  fitted <- parameter_gate_states(setup$fit, alloc_scale_selection(setup$fit, "(mu) sd(x)", FALSE))
  refused <- function(fit, name, scale, atom){
    refusal <- expect_error(states_of(fit, name), class = "BayesTools_formula_measure_unavailable")
    expect_identical(refusal$reason, "numerical_scale_unavailable", info = name)
    expect_identical(refusal$scale, scale, info = name)
    expect_match(conditionMessage(refusal), paste0("is unavailable: its atom ", atom, ", with c = "), fixed = TRUE)
  }

  # c = 1e300: c^2 overflows (the prior law is refused), but the SD's atoms 0
  # and c 3 are representable; the variance's atom (c 3)^2 is not
  fit <- alloc_scale_with_scale(setup$fit, names, 1e300)
  expect_error(parameter_prior_density(fit, alloc_scale_selection(fit, "(mu) sd(x)")),
    class = "BayesTools_formula_measure_unavailable")
  states <- states_of(fit, "(mu) sd(x)")
  expect_identical(states$event, fitted$event)
  expect_identical(states$continuous, fitted$continuous)
  expect_identical(states$atom, 1e300 * fitted$atom)
  expect_identical(sort(unique(stats::na.omit(states$atom))), c(0, 1e300 * 3))
  refused(fit, "(mu) var(x)", 1e300, "(c * 3)^2")

  # c = 1e308: the SD's atom c 3 overflows
  refused(alloc_scale_with_scale(setup$fit, names, 1e308), "(mu) sd(x)", 1e308, "c * 3")

  # c = 1e-200: the SD's atom c 3 is representable, the variance's rounds to zero
  fit <- alloc_scale_with_scale(setup$fit, names, 1e-200)
  expect_identical(sort(unique(stats::na.omit(states_of(fit, "(mu) sd(x)")$atom))), c(0, 1e-200 * 3))
  refused(fit, "(mu) var(x)", 1e-200, "(c * 3)^2")
})

# The density of T sqrt(k_1 W_1) sqrt(k_2 W_2), T ~ Gamma(2, 2) and
# W_i ~ Beta(a_i, b_i), by a direct two-dimensional integral over
# W_i = sin(t_i)^2 (bounded integrands for a_i, b_i >= 1/2; relative
# tolerances 1e-11 and 1e-10).
alloc_scale_nested_reference <- function(y, a, b, k){

  weight <- function(t, a, b) 2 * exp((2 * a - 1) * log(sin(t)) + (2 * b - 1) * log(cos(t)) - lbeta(a, b))
  vapply(y, function(value){
    stats::integrate(function(t1) vapply(t1, function(t){
      first <- sqrt(k[1L]) * sin(t)
      weight(t, a[1L], b[1L]) * stats::integrate(function(t2){
        m <- first * sqrt(k[2L]) * sin(t2)
        weight(t2, a[2L], b[2L]) * stats::dgamma(value / m, 2, 2) / m
      }, 0, pi / 2, rel.tol = 1e-11, abs.tol = 0, subdivisions = 1000L)$value
    }, numeric(1)), 0, pi / 2, rel.tol = 1e-10, abs.tol = 0, subdivisions = 1000L)$value
  }, numeric(1))
}

test_that("the nested allocation SD has the exact law of its two shares, rescaled by the scale, with its atom at zero", {

  spec <- alloc_scale_variants()$nested_gated
  setup <- spec$setup()
  n_grid <- .prior_linear_density_default_grid()
  tail_prob <- .prior_linear_density_tail_prob()
  # the fitted scale: T ~ Gamma(2, 2) times sqrt(W1) (parent 'tot',
  # total-variance, component g: W1 ~ Beta(1.5, 2.5)) times sqrt(2 W2) (child
  # 'gc', mean-variance over 2 columns, slope x: W2 ~ Beta(2, 1)), with the atom
  # at zero of the parent gate g ~ Beta(3, 2). Ordinates are accepted at a
  # relative error estimate of 1e-4, so they meet the reference within 1e-4 on
  # the log scale.
  sd_values <- c(.01, .1, .3, .8, 2)
  reference <- log(alloc_scale_nested_reference(sd_values, c(1.5, 2), c(2.5, 1), c(1, 2)))

  for(name in c("(mu) g: sd(x)", "(mu) g: var(x)")){
    variance <- grepl("var", name, fixed = TRUE)
    factor <- spec$rescaled[[1L]]^if(variance) 2 else 1
    values <- if(variance) sd_values^2 else sd_values
    for(conditional in c(FALSE, TRUE)){
      info <- paste(name, if(conditional) "conditional")
      original <- alloc_scale_density(setup$fit, name, conditional = conditional)
      fitted <- alloc_scale_density(setup$fit, name, original = FALSE, conditional = conditional)
      expect_null(attr(original, "provenance_unavailable"), info = info)
      expect_null(attr(fitted, "provenance_unavailable"), info = info)
      expect_true(prior_density_has_provenance(original), info = info)
      # the fitted law: the gate's probability times the product density
      # (f(sqrt(v)) / (2 sqrt(v)) for the variance)
      expected <- log(if(conditional) 1 else 3 / 5) + reference - if(variance) log(2 * sd_values) else 0
      fitted_ordinates <- alloc_scale_log_ordinates(fitted, values)
      expect_lt(max(abs(fitted_ordinates - expected)), 1e-4, label = info)
      # the original scale is the fitted law in the units of c: the same
      # quadrature nodes, so the ordinates agree to rounding
      expect_lt(max(abs(alloc_scale_log_ordinates(original, factor * values) - (fitted_ordinates - log(factor)))),
        1e-10, label = info)
      expect_identical(alloc_scale_points(original)$x, factor * alloc_scale_points(fitted)$x, info = info)
      expect_identical(alloc_scale_points(original)$p, alloc_scale_points(fitted)$p, info = info)
      expect_identical(alloc_scale_points(original)$x, if(conditional) numeric() else 0, info = info)
      ordinate <- prior_density_ordinate(original, factor * values[3L])
      expect_identical(ordinate$behavior, "regular", info = info)
      expect_true(ordinate$exact, info = info)
    }
    # the atoms of the support route are those of the grid
    selection <- alloc_scale_selection(setup$fit, name)
    atoms <- .bt_parameter_prior_density_random_component_sd(.bt_parameter_selection_fit(setup$fit, selection),
      alloc_scale_key(setup$fit, name), n_grid, tail_prob, square = variance, atoms_only = TRUE)
    expect_identical(atoms, alloc_scale_points(alloc_scale_density(setup$fit, name))$x, info = name)
  }
})

# A nested allocation as in the nested-allocation figures: a total-variance
# root 'tot' over g and d with Dirichlet(alpha_tot) weights and T ~ Gamma(2, 2),
# split over the columns of us(1 + x | g) by a mean-variance child with
# Dirichlet(alpha_gc) weights.
alloc_scale_nested_example <- function(alpha_tot, alpha_gc){

  alloc_scale_fit(~ 1 + x + us(1 + x | g) + random(1 | d, name = "d", covariance = "diag"), prior_random(
    random_variance_allocation(name = "tot", terms = c(g = "g", d = "d"), scale = "total_variance",
      sd = alloc_scale_sd_prior(), weights = prior("dirichlet", list(alpha = alpha_tot))),
    random_variance_allocation(name = "gc", parent = allocation_ref("tot", "g"), terms = "g",
      target = "sd_component", scale = "mean_variance", weights = prior("dirichlet", list(alpha = alpha_gc)))))
}

test_that("nested allocation SDs of two levels have exact plotted densities and ordinates", {

  # The plotting densities of these SDs were products of density grids, with
  # spikes up to 4.6 times the density for Dirichlet(0.5, 0.5) margins. The
  # curve is now evaluated on the structural route: at the plotted values it
  # meets the direct integral within 1e-6 (the batched quadrature accepts a
  # relative error of 1e-8 and the kernel 1e-6; densities below 7 here), and
  # an ordinate within 1e-4 relative. The stored display grid holds the same
  # route density at its values (y * mass, without a rescaling by the grid's
  # Riemann mass), so it meets the integral within 1e-6 relative as well; a
  # grid whose density is infinite at 0 starts 1e-3 of a step above it.
  cases <- list(list(c(1.5, 2.5), c(1, 2)), list(c(.5, .5), c(.5, .5)), list(c(1, 1), c(1, 1)), list(c(5, 5), c(5, 5)))
  for(case in cases){
    setup <- alloc_scale_nested_example(case[[1L]], case[[2L]])
    for(index in 1:2){
      name <- paste0("(mu) g: sd(", c("intercept", "x")[index], ")")
      info <- paste(c(case[[1L]], case[[2L]], name), collapse = " ")
      density <- parameter_prior_density(setup$fit, alloc_scale_selection(setup$fit, name, FALSE))
      expect_null(attr(density, "provenance_unavailable"), info = info)
      shapes <- list(a = c(case[[1L]][1L], case[[2L]][index]), b = c(case[[1L]][2L], sum(case[[2L]]) - case[[2L]][index]))
      plotted <- .prior_linear_density_to_plot_data(density, n_points = 200)$density
      check <- unique(round(seq(2, length(plotted$x), length.out = 10)))
      expected <- alloc_scale_nested_reference(plotted$x[check], shapes$a, shapes$b, c(1, 2))
      expect_lt(max(abs(plotted$y[check] - expected)), 1e-6, label = info)
      grid <- density$density
      check <- unique(round(seq(1, length(grid$x), length.out = 6)))
      expected <- alloc_scale_nested_reference(grid$x[check], shapes$a, shapes$b, c(1, 2))
      # the first value is 0 where the density vanishes there, and holds 0
      zero <- expected == 0
      expect_identical(grid$y[check][zero], expected[zero], info = info)
      expect_lt(max(abs(grid$y[check][!zero] * grid$mass - expected[!zero]) / expected[!zero]), 1e-6, label = info)
      ordinate <- prior_density_ordinate(density, .3)
      expect_true(ordinate$exact, info = info)
      expect_lt(abs(ordinate$log_density - log(alloc_scale_nested_reference(.3, shapes$a, shapes$b, c(1, 2)))), 1e-4,
        label = info)
    }
  }
})

test_that("plotting densities of three or more shares convolve log-scale cell masses", {

  # T ~ Gamma(2, 2) times sqrt(S_1 S_2 S_3) (scales 1) behind a gate of
  # probability 0.7: the density of W = -log(S_1 S_2 S_3) is closed form for
  # three uniform shares (w^2 e^(-w) / 2) and for S_i ~ Beta(a_i, 1), a = (0.5,
  # 1, 2) (the sum of exponentials with rates a_i: sum_i a_i e^(-a_i w)
  # prod_{j != i} a_j / (a_j - a_i)), and f(y) = int h(w) f_T(y e^(w / 2))
  # e^(w / 2) dw. The plotting density stays without provenance; its stored
  # heights (cell masses over their physical widths, not renormalized) meet
  # these references within 1e-3 relative (a lattice of width 1/512 on the
  # log scale; the product of density grids was off by up to 2.6 times the
  # density, and a Riemann renormalization by up to 98% for the variance).
  n_grid <- .prior_linear_density_default_grid()
  tail_prob <- .prior_linear_density_tail_prob()
  share <- function(alpha) .prior_allocation_share(alpha = alpha, beta = 1, scale = 1, weight = 1)
  cases <- list(
    uniform     = list(shares = list(share(1), share(1), share(1)), h = function(w) w^2 * exp(-w) / 2),
    exponential = list(shares = list(share(.5), share(1), share(2)), h = function(w){
      a <- c(.5, 1, 2)
      rowSums(vapply(1:3, function(i) a[i] * exp(-a[i] * w) * prod(a[-i] / (a[-i] - a[i])), numeric(length(w))))
    })
  )
  for(name in names(cases)){
    case <- cases[[name]]
    reference <- function(y) vapply(y, function(value){
      stats::integrate(function(w){
        exp(log(case$h(w)) + stats::dgamma(value * exp(w / 2), 2, 2, log = TRUE) + w / 2)
      }, 0, Inf, rel.tol = 1e-12, abs.tol = 0)$value
    }, numeric(1))
    for(square in c(FALSE, TRUE)){
      info <- paste(name, if(square) "variance")
      density <- .bt_parameter_prior_density_share_product_grid(
        source_prior = alloc_scale_sd_prior(), terms = list(list(weight = .7, shares = case$shares)),
        zero = .3, n_grid = n_grid, tail_prob = tail_prob, square = square, what = "an SD component"
      )
      expect_match(attr(density, "provenance_unavailable"), "three or more independent allocation shares",
        fixed = TRUE, info = info)
      expect_identical(density$points$x, 0, info = info)
      expect_lt(abs(density$points$p - .3), 1e-12, label = info)
      grid <- density$density
      check <- unique(round(seq(2, length(grid$x) - 1L, length.out = 12)))
      x <- grid$x[check]
      expected <- .7 * if(square) reference(sqrt(x)) / (2 * sqrt(x)) else reference(x)
      expect_lt(max(abs(grid$y[check] * grid$mass / expected - 1)), 1e-3, label = info)
      expect_identical(grid$mass, .7, info = info)
    }
  }
})

test_that("plotted densities of three-level nested SDs and variances match Monte Carlo", {

  # SD = T sqrt(S_1 S_2 S_3) behind the gate of the root's branch (inclusion
  # Beta(7, 3): an atom of 0.3 at 0), with S_1, S_2 the Dirichlet margins of
  # the root's and the middle level's branch and S_3 that of the bottom
  # level's slope (scales 1 for total-variance allocations), no two of them an
  # exact reduction. Reference: Rao-Blackwellized Monte Carlo over 5e5 draws,
  # at each value the estimate with the smaller standard error of
  # f(y) = E[f_T(y / M) / M], M = sqrt(S_1 S_2 S_3), and
  # f(y) = E[f_3(y^2 / Q) 2 y / Q], Q = T^2 S_1 S_2 (f_3 the density of S_3);
  # for a point T = 1 with Beta(0.25, 1) margins the closed form
  # -log(Y) ~ Gamma(3, 1 / 2). f(sqrt(v)) / (2 sqrt(v)) for the variance, times
  # 0.7 without and 1 with conditioning on the gate. At 25 plotted values (of
  # those with a relative standard error below 0.02, at least 5) the public
  # plotted heights meet it within 4 standard errors plus 3e-3 relative (the
  # lattice of width 1/512 and the interpolations add about 1e-3; the errors
  # measured with 1e6 draws were within 1.6 standard errors), and the stored
  # curve holds the mass of its range within 0.01 (Monte Carlo, standard error
  # below 1e-3); the continuous mass and the atom are the declared ones. The cases
  # cover singular ends (Beta(0.5, 0.5) margins, a Beta(0.05, 0.95) margin,
  # Beta(0.25, 1) margins with a point scale), a heavy tail (a half-Cauchy
  # scale), and the inputs whose 1e-10 quantile underflows (a Beta(0.01, 1)
  # margin, a Gamma(0.01, 1) scale), which returned no grid before.
  data <- alloc_scale_data()
  data$e <- data$d
  fit_three <- function(root, middle, bottom, sd){
    weights <- function(alpha) prior("dirichlet", list(alpha))
    alloc_scale_fit(
      ~ 1 + x + diag(1 + x | g) + random(1 | d, name = "d", covariance = "diag") +
        random(1 | e, name = "e", covariance = "diag"),
      prior_random(
        random_variance_allocation("root", terms = c("branch", "e"), sd = sd, weights = weights(root),
          scale = "total_variance", inclusion = list(branch = prior("beta", list(7, 3)))),
        random_variance_allocation("middle", terms = c("lower_branch", "d"),
          parent = allocation_ref("root", "branch"), weights = weights(middle), scale = "total_variance"),
        random_variance_allocation("bottom", terms = "g", target = "sd_component",
          parent = allocation_ref("middle", "lower_branch"), weights = weights(bottom), scale = "total_variance")
      ), data = data, n = 400L
    )$fit
  }
  gamma <- list(prior = prior("gamma", list(2, 2)), d = function(t) stats::dgamma(t, 2, 2))
  cases <- list(
    uniform    = list(shares = list(c(1, 1), c(1, 1), c(1, 1)), scale = gamma),
    arcsine    = list(shares = list(c(.5, .5), c(.5, .5), c(.5, .5)), scale = gamma),
    small      = list(shares = list(c(.05, .95), c(.5, 1.5), c(3, 2)),
                      scale = list(prior = prior("normal", list(0, 1), list(0, Inf)), d = function(t) 2 * stats::dnorm(t))),
    point      = list(shares = list(c(.25, 1), c(.25, 1), c(.25, 1)), scale = list(prior = prior("point", list(1)))),
    halfcauchy = list(shares = list(c(.2, .8), c(1.5, 1), c(3, 2)),
                      scale = list(prior = prior("cauchy", list(0, 1), list(0, Inf)), d = function(t) 2 * stats::dcauchy(t))),
    tiny_share = list(shares = list(c(.01, 1), c(.5, 1), c(1, 1)), scale = gamma),
    tiny_scale = list(shares = list(c(.5, 1), c(1, 1), c(3, 1)),
                      scale = list(prior = prior("gamma", list(.01, 1)), d = function(t) stats::dgamma(t, .01, 1)))
  )
  set.seed(20261202)
  n <- 5e5
  for(name in names(cases)){
    case <- cases[[name]]
    shares <- case$shares
    fit <- fit_three(shares[[1L]], shares[[2L]], rev(shares[[3L]]), case$scale$prior)
    S <- lapply(shares, function(share) stats::rbeta(n, share[1L], share[2L]))
    T <- if(is.null(case$scale$d)) rep(1, n) else rng(case$scale$prior, n)
    M <- sqrt(S[[1L]] * S[[2L]] * S[[3L]])
    Q <- T^2 * S[[1L]] * S[[2L]]
    sd_reference <- function(y){
      if(is.null(case$scale$d)){
        return(cbind(stats::dgamma(-log(y), 3, .5) / y, 0))
      }
      t(vapply(y, function(value){
        estimates <- list(case$scale$d(value / M) / M,
                          stats::dbeta(value^2 / Q, shares[[3L]][1L], shares[[3L]][2L]) * 2 * value / Q)
        estimates <- t(vapply(estimates, function(values) c(mean(values), stats::sd(values) / sqrt(n)), numeric(2)))
        estimates[which.min(estimates[, 2L] / estimates[, 1L]), ]
      }, numeric(2)))
    }
    for(square in c(FALSE, TRUE)){
      quantity <- if(square) "(mu) g: var(x)" else "(mu) g: sd(x)"
      selection <- alloc_scale_selection(fit, quantity, FALSE)
      for(conditional in c(FALSE, TRUE)){
        info <- paste(name, quantity, if(conditional) "conditional")
        density <- if(conditional){
          posterior_metadata(parameter_mixed_posterior(fit, selection, conditional = TRUE, transform_scaled = FALSE),
                             "prior_density")
        }else{
          parameter_prior_density(fit, selection)
        }
        weight <- if(conditional) 1 else .7
        expect_match(attr(density, "provenance_unavailable"), "three or more", fixed = TRUE, info = info)
        expect_equal(density$density$mass, weight, tolerance = 1e-14, info = info)
        expect_equal(sum(density$points$p), 1 - weight, tolerance = 1e-14, info = info)
        plotted <- .prior_linear_density_to_plot_data(density, n_points = 100)$density
        positive <- which(plotted$x > 0)
        index <- positive[unique(round(seq(1, length(positive), length.out = 25)))]
        x <- plotted$x[index]
        y <- if(square) sqrt(x) else x
        reference <- sd_reference(y) / if(square) 2 * y else 1
        relative_error <- reference[, 2L] / reference[, 1L]
        resolved <- relative_error < .02
        expect_gte(sum(resolved), 5, label = info)
        error <- abs(plotted$y[index] / (weight * reference[, 1L]) - 1)
        expect_lte(max((error - 4 * relative_error)[resolved]), 3e-3, label = info)
        # the mass of the stored curve's range: x f(x) by the trapezoid on log(x)
        grid <- density$density
        heights <- grid$x * grid$y * grid$mass
        captured <- sum(diff(log(grid$x)) * (utils::head(heights, -1L) + utils::tail(heights, -1L)) / 2)
        draws <- if(square) (T * M)^2 else T * M
        expect_lt(abs(captured - weight * mean(draws > min(grid$x) & draws < max(grid$x))), 1e-2, label = info)
      }
    }
  }
})

test_that("purely atomic terms of a deeper redistributing allocation stay in its atoms", {

  # Three levels with a point scale T = 1, Dirichlet(0.5, 0.5) margins and a
  # redistributing peer gate of probability 1/2 at each level: the SD of g is
  # the square root of the product of the shares of the open gates, with an
  # atom of 1/8 at 1 when all three peers are closed. That term has no shares,
  # and its empty range failed the width check of the plotting lattice, so
  # parameter_prior_density() returned NULL for the SD and the variance
  # (a1122b7a: the atom and a continuous mass of 7/8). Reference for the
  # continuous part: (3 f_1 + 3 f_2 + f_3) / 8, f_n the density of the square
  # root of a product of n arcsine shares, from the densities h_n of the sums
  # of n logarithms of the shares by nested quadrature (substitutions remove
  # the arcsine ends). The plotted heights meet it within 1e-3 relative below
  # 0.9 (measured 2e-5 for the SD and 1.3e-4 for the variance; next to the
  # singular end at 1 the plot interpolates between its display values).
  data <- alloc_scale_data()
  data$e <- data$d
  data$f <- data$d
  weights <- function() prior("dirichlet", list(c(.5, .5)))
  gate <- prior("beta", list(1, 1))
  fit <- alloc_scale_fit(
    ~ 1 + x + random(0 + x | g, name = "g", covariance = "diag") + random(1 | f, name = "peer", covariance = "diag") +
      random(1 | d, name = "d", covariance = "diag") + random(1 | e, name = "e", covariance = "diag"),
    prior_random(
      random_variance_allocation("root", terms = c("branch", "e"), sd = prior("point", list(1)), weights = weights(),
        scale = "total_variance", inclusion = list(e = gate), gate_action = "redistribute"),
      random_variance_allocation("middle", terms = c("lower_branch", "d"), parent = allocation_ref("root", "branch"),
        weights = weights(), scale = "total_variance", inclusion = list(d = gate), gate_action = "redistribute"),
      random_variance_allocation("bottom", terms = c("g", "peer"), target = "block",
        parent = allocation_ref("middle", "lower_branch"), weights = weights(), scale = "total_variance",
        inclusion = list(peer = gate), gate_action = "redistribute")
    ), data = data, n = 400L
  )$fit
  h1 <- function(v) ifelse(v < 0, exp(v / 2 - log(-expm1(pmin(v, -1e-300))) / 2) / pi, 0)
  h2 <- function(u) vapply(u, function(value){
    -value * stats::integrate(function(theta){
      h1(value * cos(theta)^2) * h1(value * sin(theta)^2) * 2 * sin(theta) * cos(theta)
    }, 0, pi / 2, rel.tol = 1e-10, subdivisions = 1000L)$value
  }, numeric(1))
  h3 <- function(u) vapply(u, function(value){
    -value * stats::integrate(function(r) h2(value * (1 - r^2)) * h1(value * r^2) * 2 * r,
                              0, 1, rel.tol = 1e-9, subdivisions = 1000L)$value
  }, numeric(1))
  sd_reference <- function(y) (3 * h1(2 * log(y)) + 3 * h2(2 * log(y)) + h3(2 * log(y))) / 8 * 2 / y
  for(square in c(FALSE, TRUE)){
    quantity <- if(square) "(mu) g: var(x)" else "(mu) g: sd(x)"
    density <- parameter_prior_density(fit, alloc_scale_selection(fit, quantity, FALSE))
    expect_s3_class(density, "prior_linear_density")
    expect_identical(density$points$x, 1, info = quantity)
    expect_equal(density$points$p, 1 / 8, tolerance = 1e-14, info = quantity)
    expect_equal(density$density$mass, 7 / 8, tolerance = 1e-14, info = quantity)
    plotted <- .prior_linear_density_to_plot_data(density, n_points = 100)$density
    index <- which(plotted$x > 0 & plotted$x < .9)
    index <- index[unique(round(seq(1, length(index), length.out = 15)))]
    x <- plotted$x[index]
    y <- if(square) sqrt(x) else x
    reference <- sd_reference(y) / if(square) 2 * y else 1
    expect_lt(max(abs(plotted$y[index] / reference - 1)), 1e-3, label = quantity)
  }
})

test_that("point hypotheses on nested allocation SDs use their exact prior ordinate", {

  # Savage-Dickey: BF10 = prior / posterior density at the point. The prior
  # ordinate is the direct integral (within 1e-4 relative, its acceptance), and
  # the original-scale hypothesis is the fitted-scale one at the rescaled value.
  setup <- alloc_scale_nested_example(c(1.5, 2.5), c(1, 2))
  hypothesis <- hypothesis_BF(setup$fit, "(mu) g: sd(x) = 0.3", transform_scaled = FALSE, seed = 1)
  diagnostics <- attr(hypothesis, "numerical_diagnostics")[[1L]]
  expect_true(is.finite(as.data.frame(hypothesis)$BF10))
  expect_lt(abs(diagnostics$log_prior - log(alloc_scale_nested_reference(.3, c(1.5, 2), c(2.5, 1), c(1, 2)))), 1e-4)
  expect_lt(abs(log(as.data.frame(hypothesis)$BF10) - (diagnostics$log_prior - diagnostics$log_posterior)), 1e-12)

  spec <- alloc_scale_variants()$nested_gated
  gated <- spec$setup()
  c_x <- spec$rescaled[[1L]]
  for(statement in c(" = 0.3", " > 0.2")){
    value <- as.numeric(sub("^ [=>] ", "", statement))
    original <- as.data.frame(hypothesis_BF(gated$fit, paste0("(mu) g: sd(x)", statement),
      transform_scaled = TRUE, seed = 1))$BF10
    fitted <- as.data.frame(hypothesis_BF(gated$fit, paste0("(mu) g: sd(x)",
      sub("[0-9.]+$", format(value / c_x, digits = 17L), statement)), transform_scaled = FALSE, seed = 1))$BF10
    expect_true(is.finite(original), label = statement)
    expect_lt(abs(log(original) - log(fitted)), 1e-8, label = statement)
  }
})

test_that("hypotheses on a rescaled allocated SD agree with the fitted-scale hypotheses at the rescaled value", {

  log_bf <- function(fit, statement, transform_scaled){
    log(as.data.frame(hypothesis_BF(fit, statement, transform_scaled = transform_scaled, seed = 1))$BF10)
  }
  variants <- alloc_scale_variants()
  for(variant in c("mean_var_us", "gate_only_slope")){
    spec <- variants[[variant]]
    setup <- spec$setup()
    name <- names(spec$rescaled)[[1L]]
    scale <- spec$rescaled[[1L]]
    for(statement in c(" = 0.1", " = 0.3", " > 0.2")){
      value <- as.numeric(sub("^ [=>] ", "", statement))
      fitted_statement <- paste0(name, sub("[0-9.]+$", format(value / scale, digits = 17L), statement))
      expect_lt(abs(log_bf(setup$fit, paste0(name, statement), TRUE) - log_bf(setup$fit, fitted_statement, FALSE)),
        1e-8, label = paste(variant, statement))
    }
  }
})

test_that("conditional hypotheses and zero-boundary refusals of a gated rescaled SD match the fitted scale", {

  spec <- alloc_scale_variants()$block_slope
  setup <- spec$setup()
  name <- names(spec$rescaled)[[1L]]
  scale <- spec$rescaled[[1L]]
  hypothesis <- function(statement, transform_scaled, conditional){
    hypothesis_BF(setup$fit, statement, transform_scaled = transform_scaled, seed = 1, conditional = conditional)
  }
  for(conditional in c(FALSE, TRUE)){
    for(operator in c("=", ">")){
      info <- paste(operator, if(conditional) "conditional")
      original <- as.data.frame(hypothesis(paste(name, operator, "0.3"), TRUE, conditional))$BF10
      fitted <- as.data.frame(hypothesis(paste(name, operator, format(0.3 / scale, digits = 17L)), FALSE,
        conditional))$BF10
      expect_lt(abs(log(original) - log(fitted)), 1e-8, label = info)
    }
    # zero: the point mass of the closed gate, and given the open gate the
    # nonregular product boundary of the scale and the allocation weight
    expected <- if(conditional) "BayesTools_hypothesis_target" else "BayesTools_point_mass_at_null"
    original <- expect_error(hypothesis(paste(name, "= 0"), TRUE, conditional), class = expected)
    fitted <- expect_error(hypothesis(paste(name, "= 0"), FALSE, conditional), class = expected)
    expect_identical(conditionMessage(original), conditionMessage(fitted))
  }
})

# The same block allocation with both components gated and
# gate_action = "redistribute": a closing gate passes its variance to the open
# component, so the slope SD sd(x) = c T M has the multiplier M = 0 when g is
# closed (2/5), M = 1 when g is the sole open component (3/5 * 3/5) and
# M = sqrt(W), W ~ Beta(1.5, 2.5), when both are open (3/5 * 2/5).
alloc_scale_redistributed <- function(sd = alloc_scale_sd_prior(), d = prior("beta", list(2, 3))){

  random_variance_allocation(
    name = "tot", terms = c(g = "g", d = "d"), scale = "total_variance",
    sd = sd, weights = prior("dirichlet", list(alpha = c(1.5, 2.5))),
    inclusion = list(g = prior("beta", list(3, 2)), d = d), gate_action = "redistribute"
  )
}

alloc_scale_redistributed_block <- ~ 1 + x + random(0 + x | g, name = "g", covariance = "diag") +
  random(1 | d, name = "d", covariance = "diag")

# The redistributing parent 'tot' of an SD-component child over us(1 + x | g)
alloc_scale_redistributed_nested <- function(d = prior("beta", list(2, 3)), scale = list(x = TRUE)){

  alloc_scale_fit(~ 1 + x + us(1 + x | g) + random(1 | d, name = "d", covariance = "diag"),
    prior_random(alloc_scale_redistributed(d = d), random_variance_allocation(
      name = "gc", parent = allocation_ref("tot", "g"), terms = "g", target = "sd_component",
      scale = "mean_variance", weights = prior("dirichlet", list(alpha = c(1, 2))))), scale = scale)
}

# The fitted-scale density of sd(x) = T M (T ~ Gamma(2, 2)) by direct
# integration over W; given the open gate g, M = 1 has 3/5 and sqrt(W) 2/5.
alloc_scale_redistributed_density <- function(y, conditional){

  sole <- if(conditional) 3 / 5 else 9 / 25
  shared <- if(conditional) 2 / 5 else 6 / 25
  vapply(y, function(value){
    sole * stats::dgamma(value, 2, 2) + shared * stats::integrate(function(w){
      stats::dgamma(value / sqrt(w), 2, 2) / sqrt(w) * stats::dbeta(w, 1.5, 2.5)
    }, 0, 1, rel.tol = 1e-12, abs.tol = 0)$value
  }, numeric(1))
}

test_that("the original-scale law of a redistributed allocated SD is its fitted law rescaled by the scale", {

  setup <- alloc_scale_fit(alloc_scale_redistributed_block, prior_random(alloc_scale_redistributed()))
  c_x <- 1 / stats::sd(setup$data$x)
  expect_lt(abs(alloc_scale_key(setup$fit, "(mu) g: sd(x)")$source_scale - c_x), 1e-15 * c_x)
  sd_values <- c(0.05, 0.2, 0.6, 1.2, 2.5)
  for(conditional in c(FALSE, TRUE)){
    reference <- alloc_scale_redistributed_density(sd_values, conditional)
    for(variance in c(FALSE, TRUE)){
      name <- if(variance) "(mu) g: var(x)" else "(mu) g: sd(x)"
      factor <- c_x^if(variance) 2 else 1
      values <- if(variance) sd_values^2 else sd_values
      info <- paste(name, if(conditional) "conditional")
      original <- alloc_scale_density(setup$fit, name, conditional = conditional)
      fitted <- alloc_scale_density(setup$fit, name, original = FALSE, conditional = conditional)
      # the atom of the closed gate g (2/5) at c times the fitted atom 0, with
      # its mass; none within the inclusion event
      expect_identical(alloc_scale_points(original)$x, factor * alloc_scale_points(fitted)$x, info = info)
      expect_identical(alloc_scale_points(original)$p, alloc_scale_points(fitted)$p, info = info)
      expect_identical(alloc_scale_points(fitted)$x, if(conditional) numeric() else 0, info = info)
      if(!conditional) expect_lt(abs(alloc_scale_points(fitted)$p - 2 / 5), 1e-15, label = info)
      # f_original(y) = f_fitted(y / factor) / factor, and the fitted law is
      # the direct integral (a variance v has f_sd(sqrt(v)) / (2 sqrt(v)))
      difference <- alloc_scale_log_ordinates(original, factor * values) -
        (alloc_scale_log_ordinates(fitted, values) - log(factor))
      expect_lt(max(abs(difference)), 1e-10, label = info)
      expected <- if(variance) reference / (2 * sd_values) else reference
      expect_lt(max(abs(alloc_scale_log_ordinates(fitted, values) - log(expected))), 1e-8, label = info)
    }
  }

  # the draws are the redistributed fitted draws times c (c^2 for the variance)
  for(name in c("(mu) g: sd(x)", "(mu) g: var(x)")){
    factor <- c_x^if(grepl("var", name, fixed = TRUE)) 2 else 1
    fitted <- factor * as.numeric(as.matrix(parameter_draws(setup$fit, alloc_scale_selection(setup$fit, name, FALSE))))
    draws <- as.numeric(as.matrix(parameter_draws(setup$fit, alloc_scale_selection(setup$fit, name))))
    expect_identical(draws == 0, fitted == 0, info = name)
    expect_lt(max(abs(draws - fitted)), 1e-12 * max(fitted), label = name)
  }

  # hypotheses are the fitted-scale hypotheses at the rescaled value
  for(statement in c(" = 0.3", " > 0.2")){
    value <- as.numeric(sub("^ [=>] ", "", statement))
    original <- as.data.frame(hypothesis_BF(setup$fit, paste0("(mu) g: sd(x)", statement),
      transform_scaled = TRUE, seed = 1))$BF10
    fitted <- as.data.frame(hypothesis_BF(setup$fit, paste0("(mu) g: sd(x)",
      sub("[0-9.]+$", format(value / c_x, digits = 17L), statement)), transform_scaled = FALSE, seed = 1))$BF10
    expect_lt(abs(log(original) - log(fitted)), 1e-8, label = statement)
  }

  # the allocation total is reported on the fitted scale on either view
  for(name in c("(mu) tot: sd_total", "(mu) tot: var_total")){
    original <- alloc_scale_density(setup$fit, name)
    fitted <- alloc_scale_density(setup$fit, name, original = FALSE)
    expect_identical(alloc_scale_points(original), alloc_scale_points(fitted), info = name)
    expect_identical(alloc_scale_log_ordinates(original, sd_values), alloc_scale_log_ordinates(fitted, sd_values),
      info = name)
  }
})

test_that("the fitted-scale law of a redistributed allocated SD does not depend on the scale", {

  setup <- alloc_scale_fit(alloc_scale_redistributed_block, prior_random(alloc_scale_redistributed()))
  names <- c("(mu) g: sd(x)", "(mu) g: var(x)")
  data <- setup$data
  data$x <- data$x * 1e3
  # another stored scale, and the predictor in other units (c / 1000)
  others <- list(
    stored = alloc_scale_with_scale(setup$fit, names, 1e-160),
    units  = alloc_scale_fit(alloc_scale_redistributed_block, prior_random(alloc_scale_redistributed()),
      data = data)$fit
  )
  expect_lt(abs(alloc_scale_key(others$units, names[[1L]])$source_scale * 1e3 -
    alloc_scale_key(setup$fit, names[[1L]])$source_scale), 1e-15)
  values <- c(0.01, 0.1, 0.5, 1.5)
  for(name in names){
    reference <- alloc_scale_density(setup$fit, name, original = FALSE)
    for(other in names(others)){
      info <- paste(other, name)
      fit <- others[[other]]
      density <- alloc_scale_density(fit, name, original = FALSE)
      expect_identical(alloc_scale_points(density), alloc_scale_points(reference), info = info)
      expect_identical(alloc_scale_log_ordinates(density, values), alloc_scale_log_ordinates(reference, values),
        info = info)
      expect_identical(parameter_draws(fit, alloc_scale_selection(fit, name, FALSE)),
        parameter_draws(setup$fit, alloc_scale_selection(setup$fit, name, FALSE)), info = info)
      expect_identical(parameter_gate_states(fit, alloc_scale_selection(fit, name, FALSE)),
        parameter_gate_states(setup$fit, alloc_scale_selection(setup$fit, name, FALSE)), info = info)
    }
  }
})

test_that("a redistributed sole survivor puts the rescaled SD on c times a point of its scale prior", {

  # sd(x) = 2 exactly makes c = 1/2; the scale prior mixes a point at 3 with Gamma(2, 2)
  data <- alloc_scale_data(x = 3 + c(4, -4, rep(c(2, -2), 7L), 1, 1, -1, -1, 0, 0, 0, 0))
  expect_identical(stats::sd(data$x), 2)
  source_prior <- prior_mixture(list(prior("point", list(location = 3)), alloc_scale_sd_prior()),
    is_null = c(TRUE, FALSE))
  setup <- alloc_scale_fit(alloc_scale_redistributed_block,
    prior_random(alloc_scale_redistributed(sd = source_prior)), data = data)
  expect_identical(alloc_scale_key(setup$fit, "(mu) g: sd(x)")$source_scale, 0.5)
  # the structural states of the draws: gates and the source component
  prefix <- "mu__xRE_ALLOCx_tot__"
  g <- setup$draws[, paste0(prefix, "include_g_indicator")] == 1
  d <- setup$draws[, paste0(prefix, "include_d_indicator")] == 1
  point <- setup$draws[, paste0(prefix, "allocation_sd_indicator")] == 1
  expect_true(all(setup$draws[point, paste0(prefix, "allocation_sd")] == 3))
  # 0 with g closed, the point 3 passed whole to the sole survivor g, and
  # continuous otherwise
  fitted_atom <- ifelse(!g, 0, ifelse(!d & point, 3, NA_real_))
  expect_true(any(fitted_atom %in% 3) && anyNA(fitted_atom))

  for(variance in c(FALSE, TRUE)){
    name <- if(variance) "(mu) g: var(x)" else "(mu) g: sd(x)"
    power <- if(variance) 2 else 1
    selection <- alloc_scale_selection(setup$fit, name)
    states <- parameter_gate_states(setup$fit, selection)
    fitted_states <- parameter_gate_states(setup$fit, alloc_scale_selection(setup$fit, name, FALSE))
    expect_identical(fitted_states$atom, fitted_atom^power, info = name)
    expect_identical(states$atom, (fitted_atom / 2)^power, info = name)
    expect_identical(states$event, g, info = name)
    expect_identical(states$event, fitted_states$event, info = name)
    # the support and the prior law place the atoms 0 (2/5) and c 3
    # (3/5 * 3/5 * 1/2)
    expect_identical(alloc_scale_key_support(setup$fit, name)$points, c(0, 1.5^power), info = name)
    expect_identical(alloc_scale_key_support(setup$fit, name, FALSE)$points, c(0, 3^power), info = name)
    mixed <- parameter_mixed_posterior(setup$fit, selection)
    atoms <- posterior_metadata(mixed, "atoms")
    expect_identical(as.numeric(atoms$locations), c(0, 1.5^power), info = name)
    expect_lt(max(abs(atoms$mass - c(mean(!g), mean(g & !d & point)))), 1e-14, label = name)
    prior_points <- posterior_metadata(mixed, "prior_density")$points
    expect_identical(prior_points$x, c(0, 1.5^power), info = name)
    expect_lt(max(abs(prior_points$p - c(2 / 5, 9 / 50))), 1e-15, label = name)
    # within the inclusion event (g open): the sole survivor's atom, 3/5 * 1/2
    conditional <- parameter_mixed_posterior(setup$fit, selection, conditional = TRUE)
    atoms <- posterior_metadata(conditional, "atoms")
    expect_identical(as.numeric(atoms$locations), 1.5^power, info = name)
    expect_lt(abs(atoms$mass - sum(g & !d & point) / sum(g)), 1e-14, label = name)
    prior_points <- posterior_metadata(conditional, "prior_density")$points
    expect_identical(prior_points$x[prior_points$p > 0], 1.5^power, info = name)
    expect_lt(abs(sum(prior_points$p) - 3 / 10), 1e-15, label = name)
  }

  # an atom c 3 that leaves the double range is refused; the representable one is kept
  names <- c("(mu) g: sd(x)", "(mu) g: var(x)")
  fit <- alloc_scale_with_scale(setup$fit, names, 1e300)
  expect_identical(sort(unique(stats::na.omit(parameter_gate_states(fit, alloc_scale_selection(fit, names[[1L]]))$atom))),
    c(0, 1e300 * 3))
  refusal <- expect_error(parameter_gate_states(fit, alloc_scale_selection(fit, names[[2L]])),
    class = "BayesTools_formula_measure_unavailable")
  expect_identical(refusal$reason, "numerical_scale_unavailable")
  expect_match(conditionMessage(refusal), "is unavailable: its atom (c * 3)^2, with c = ", fixed = TRUE)
})

test_that("a redistributed rescaled SD refuses its original-scale law when c^2 or k c^2 leaves the double range", {

  refused <- function(fit, scale, quantity){
    for(name in c("(mu) g: sd(x)", "(mu) g: var(x)")){
      refusal <- expect_error(parameter_prior_density(fit, alloc_scale_selection(fit, name)),
        class = "BayesTools_formula_measure_unavailable")
      expect_identical(refusal$reason, "numerical_scale_unavailable", info = name)
      expect_identical(refusal$scale, scale, info = name)
      expect_match(conditionMessage(refusal), paste0(
        "The prior law of an original-scale random-effect ", if(grepl("var(", name, fixed = TRUE)) "variance" else "SD",
        " of block 'g' of formula parameter 'mu' is unavailable: ", quantity, ", with c = "), fixed = TRUE)
      # the events do not depend on the scale, and the fitted scale keeps its law
      expect_identical(parameter_gate_states(fit, alloc_scale_selection(fit, name))$event,
        parameter_gate_states(fit, alloc_scale_selection(fit, name, FALSE))$event, info = name)
      expect_false(is.null(parameter_prior_density(fit, alloc_scale_selection(fit, name, FALSE))), info = name)
    }
    refusal <- expect_error(parameter_mixed_posterior(fit, alloc_scale_selection(fit, "(mu) g: sd(x)")),
      class = "BayesTools_formula_transform_unavailable")
    expect_identical(refusal$reason, "numerical_scale_unavailable")
  }
  names <- c("(mu) g: sd(x)", "(mu) g: var(x)")

  # a predictor in units of 1e-160: c^2 overflows; the support places no atom
  data <- alloc_scale_data()
  data$x <- data$x * 1e-160
  setup <- alloc_scale_fit(alloc_scale_redistributed_block, prior_random(alloc_scale_redistributed()), data = data)
  scale <- alloc_scale_key(setup$fit, names[[1L]])$source_scale
  expect_identical(scale^2, Inf)
  refused(setup$fit, scale, "the square of c")
  for(name in names){
    support <- alloc_scale_key_support(setup$fit, name)
    expect_identical(support$bounds, c(0, Inf), info = name)
    expect_length(support$points, 0L)
    expect_false(support$exact, info = name)
  }

  # a stored c whose square underflows
  setup <- alloc_scale_fit(alloc_scale_redistributed_block, prior_random(alloc_scale_redistributed()))
  refused(alloc_scale_with_scale(setup$fit, names, 1e-160), 1e-160, "the square of c")

  # a finite c^2 whose share scale k c^2 overflows: the redistributing parent's
  # component g is the only one that can open (d never does), so the child's
  # mean-variance share sqrt(2 W) (k = 2) is the only share of the chain
  setup <- alloc_scale_redistributed_nested(d = prior("spike", list(0)))
  expect_true(is.finite(1e154^2) && !is.finite(2 * 1e154^2))
  refused(alloc_scale_with_scale(setup$fit, names, 1e154), 1e154, "the scale k c^2 of its allocation share (k = 2)")
})

test_that("the SDs of an SD-component child of a redistributing parent have the rescaled law", {

  # the parent component g is the sole one that can open: sd(x) = c T sqrt(2 w)
  # with w ~ Beta(2, 1) when g is open (3/5), and 0 otherwise (2/5)
  setup <- alloc_scale_redistributed_nested(d = prior("spike", list(0)))
  s <- stats::sd(setup$data$x)
  sd_density <- function(y){
    3 / 5 * stats::integrate(function(w){
      2 * w * stats::dgamma(y * s / sqrt(2 * w), 2, 2) * s / sqrt(2 * w)
    }, 0, 1, rel.tol = 1e-12, abs.tol = 0)$value
  }
  values <- c(0.01, 0.05, 0.1, 0.2, 0.4, 0.8, 1.5)
  density <- parameter_prior_density(setup$fit, alloc_scale_selection(setup$fit, "(mu) g: sd(x)"))
  route <- alloc_scale_log_ordinates(density, values)
  expect_lt(max(abs(route - log(vapply(values, sd_density, numeric(1))))), 1e-8)
  expect_identical(alloc_scale_points(density)$x, 0)
  expect_lt(abs(alloc_scale_points(density)$p - 2 / 5), 1e-15)

  # both parent components can open (d with probability 2/5): given the open
  # g, the parent passes T whole when it is the sole open component (3/5) and
  # T sqrt(V), V ~ Beta(1.5, 2.5), otherwise (2/5), so the fitted sd(x) is a
  # mixture of one share and a product of two shares, both exact (ordinates
  # within 1e-4 relative of direct integrals), and the original scale is the
  # fitted law in the units of c
  setup <- alloc_scale_redistributed_nested()
  c_x <- 1 / stats::sd(setup$data$x)
  sd_values <- c(.05, .3, 1.2)
  one_share <- vapply(sd_values, function(y){
    stats::integrate(function(w) 2 * w * stats::dgamma(y / sqrt(2 * w), 2, 2) / sqrt(2 * w), 0, 1,
                     rel.tol = 1e-12, abs.tol = 0)$value
  }, numeric(1))
  two_shares <- alloc_scale_nested_reference(sd_values, c(1.5, 2), c(2.5, 1), c(1, 2))
  for(name in c("(mu) g: sd(x)", "(mu) g: var(x)")){
    variance <- grepl("var", name, fixed = TRUE)
    factor <- c_x^if(variance) 2 else 1
    values <- if(variance) sd_values^2 else sd_values
    for(conditional in c(FALSE, TRUE)){
      info <- paste(name, if(conditional) "conditional")
      original <- alloc_scale_density(setup$fit, name, conditional = conditional)
      fitted <- alloc_scale_density(setup$fit, name, original = FALSE, conditional = conditional)
      expect_null(attr(original, "provenance_unavailable"), info = info)
      weights <- if(conditional) c(3, 2) / 5 else c(9, 6) / 25
      expected <- log(weights[1L] * one_share + weights[2L] * two_shares) - if(variance) log(2 * sd_values) else 0
      fitted_ordinates <- alloc_scale_log_ordinates(fitted, values)
      expect_lt(max(abs(fitted_ordinates - expected)), 1e-4, label = info)
      expect_lt(max(abs(alloc_scale_log_ordinates(original, factor * values) - (fitted_ordinates - log(factor)))),
        1e-10, label = info)
      expect_identical(alloc_scale_points(original)$x, factor * alloc_scale_points(fitted)$x, info = info)
      expect_identical(alloc_scale_points(original)$p, alloc_scale_points(fitted)$p, info = info)
    }
  }
})

test_that("the SDs of an SD-component child of a redistributing parent declare the parent's peer gates", {

  # the gate of the parent's other component d changes the SD the parent
  # passes down, on either scale and without a scaled predictor
  peer <- "mu__xRE_ALLOCx_tot__include_d_indicator"
  cases <- list(
    original = list(scale = list(x = TRUE), original = TRUE),
    fitted   = list(scale = list(x = TRUE), original = FALSE),
    unscaled = list(scale = list(), original = TRUE)
  )
  for(case in names(cases)){
    setup <- alloc_scale_redistributed_nested(scale = cases[[case]]$scale)
    for(name in c("(mu) g: sd(x)", "(mu) g: var(x)", "(mu) g: sd(intercept)")){
      info <- paste(case, name)
      dependencies <- alloc_scale_key(setup$fit, name, cases[[case]]$original)$dependencies
      expect_true(peer %in% dependencies, info = info)
      selection <- alloc_scale_selection(setup$fit, name, cases[[case]]$original)
      expect_identical(
        as.numeric(as.matrix(parameter_draws(setup$fit, selection,
          model_samples = setup$draws[, dependencies, drop = FALSE]))),
        as.numeric(as.matrix(parameter_draws(setup$fit, selection))), info = info)
    }
  }
})

# Allocations scaled by an external scalar SD source 'tau' whose prior is in
# the fit's prior list, and their owned twins: the same allocation with
# sd = that prior. Both fits read the same prior draws; the twin reads the
# draws of tau (and of its mixture indicator, and of the inclusion probability
# of a spike-and-slab) as those of its own scale node. A 'multiply_by'
# attribute of 'spec$tau' stays on the external node, whose multiplier no
# block applies or records. With 'record' the twin is compiled with it, so
# its design records the multiplier its blocks apply; without, both designs
# are those of fits saved without the record (BayesTools 0.5.0, which ignored
# the attribute), and the twin carries the attribute where such a fit keeps it.
alloc_external_twins <- function(spec, n = 100L, seed = 7L, record = TRUE){

  data <- alloc_scale_data()
  fixed <- list(intercept = prior("normal", list(0, 1)), x = prior("normal", list(0, 1)))
  compile <- function(root){
    JAGS_formula(spec$formula, "mu", data, prior_list = fixed, formula_scale = list(x = TRUE),
      prior_random = spec$allocations(root))
  }
  external <- compile(list(sd_source = random_sd_source("tau")))
  external$prior_list$tau <- spec$tau
  columns <- c(alloc_scale_columns(external), if(is.prior.spike_and_slab(spec$tau)) "tau_inclusion")
  draws <- transform_prior_samples(.prior_monitor_test_fit(external, columns),
    n_samples = n, seed = seed, formula_scale = list())
  owned <- compile(list(sd = if(record) spec$tau else .bt_prior_without_multiply_by(spec$tau)))
  node <- owned$formula_design$random_effects[[1L]]$sd_binding$allocations[[1L]]$source$name
  if(!record){
    by <- attr(spec$tau, "multiply_by", exact = TRUE)
    attr(owned$prior_list[[node]], "multiply_by") <- by
    for(i in seq_along(owned$formula_design$random_effects)){
      allocations <- owned$formula_design$random_effects[[i]]$sd_binding$allocations
      for(j in seq_along(allocations)){
        if(identical(allocations[[j]]$source$kind, "prior")){
          attr(owned$formula_design$random_effects[[i]]$sd_binding$allocations[[j]]$source$prior,
               "multiply_by") <- by
        }
      }
    }
    # designs saved without the record, as in test-JAGS-formula-random-multiplier.R
    for(i in seq_along(owned$formula_design$random_effects)){
      owned$formula_design$random_effects[[i]]$sd_multiply_by <- NULL
    }
    for(i in seq_along(external$formula_design$random_effects)){
      external$formula_design$random_effects[[i]]$sd_multiply_by <- NULL
    }
  }
  owned_draws <- draws
  colnames(owned_draws) <- sub("^tau(_indicator|_inclusion)?$", paste0(node, "\\1"), colnames(owned_draws))
  fit <- function(result, draws){
    .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(draws)), result$prior_list,
      list(mu = result$formula_design), list(mu = result$formula_scale))
  }

  list(external = fit(external, draws), owned = fit(owned, owned_draws), draws = draws, data = data)
}

# The variance allocation of 'arguments' whose scale 'root' gives:
# list(sd_source = <the external source>) or list(sd = <the owned prior>)
alloc_external_allocation <- function(root, arguments){

  do.call(random_variance_allocation, c(arguments, root))
}

alloc_external_total <- function(root, inclusion = NULL){

  alloc_external_allocation(root, list(name = "tot", terms = c(g = "g", d = "d"), scale = "total_variance",
    weights = prior("dirichlet", list(alpha = c(1.5, 2.5))), inclusion = inclusion))
}

alloc_external_component <- function(root, kind){

  alloc_external_allocation(root, list(name = "gc", terms = "g", target = "sd_component", scale = kind,
    weights = prior("dirichlet", list(alpha = c(1, 2)))))
}

alloc_external_spike <- function(){

  prior_mixture(list(prior("point", list(location = 0)), alloc_scale_sd_prior()), is_null = c(TRUE, FALSE))
}

alloc_external_variants <- function(){

  block <- ~ 1 + x + random(0 + x | g, name = "g", covariance = "diag") + random(1 | d, name = "d", covariance = "diag")
  gate <- list(g = prior("beta", list(3, 2)))
  list(
    block_target = list(formula = block, tau = alloc_scale_sd_prior(),
      allocations = function(root) prior_random(alloc_external_total(root))),
    block_gated = list(formula = block, tau = alloc_scale_sd_prior(),
      allocations = function(root) prior_random(alloc_external_total(root, gate))),
    block_gated_spike = list(formula = block, tau = alloc_external_spike(),
      allocations = function(root) prior_random(alloc_external_total(root, gate))),
    component_mean = list(formula = ~ 1 + x + us(1 + x | g), tau = alloc_scale_sd_prior(),
      allocations = function(root) prior_random(alloc_external_component(root, "mean_variance"))),
    component_total = list(formula = ~ 1 + x + us(1 + x | g), tau = alloc_scale_sd_prior(),
      allocations = function(root) prior_random(alloc_external_component(root, "total_variance"))),
    component_spike = list(formula = ~ 1 + x + diag(1 + x | g), tau = alloc_external_spike(),
      allocations = function(root) prior_random(alloc_external_component(root, "mean_variance"))),
    component_spike_slab = list(formula = ~ 1 + x + diag(1 + x | g),
      tau = prior_spike_and_slab(alloc_scale_sd_prior(), prior_inclusion = prior("beta", list(2, 2))),
      allocations = function(root) prior_random(alloc_external_component(root, "mean_variance"))),
    gate_only = list(formula = ~ 1 + x + random(0 + x | g, name = "g", covariance = "diag"),
      tau = alloc_scale_sd_prior(), allocations = function(root) prior_random(
        alloc_external_allocation(root, list(name = "tot", terms = c(g = "g"), inclusion = gate)))),
    nested = list(formula = ~ 1 + x + us(1 + x | g) + random(1 | d, name = "d", covariance = "diag"),
      tau = alloc_scale_sd_prior(), allocations = function(root) prior_random(
        alloc_external_total(root, gate), random_variance_allocation(
          name = "gc", parent = allocation_ref("tot", "g"), terms = "g", target = "sd_component",
          scale = "mean_variance", weights = prior("dirichlet", list(alpha = c(1, 2))))))
  )
}

# The prior law of 'name' as plain values: the grid and atoms, the plotting-
# grid reason, and the ordinates at 'values' (the route's evaluation record is
# left out: it carries the scale prior itself, whose allocation metadata an
# owned prior has and an external one has not). A refusal by its classes. The
# routes are those of the default grid; a coarser grid keeps the twins cheap.
alloc_external_law <- function(fit, name, original, conditional, values){

  selection <- alloc_scale_selection(fit, name, original)
  density <- tryCatch(.bt_parameter_prior_density_quantity(.bt_parameter_selection_fit(fit, selection), selection,
    n_grid = 512L, tail_prob = .prior_linear_density_tail_prob(), conditional = conditional), error = identity)
  if(inherits(density, "error")) return(list(refusal = class(density), reason = density$reason))
  if(is.null(density)) return(NULL)
  list(
    density = unclass(density)[c("density", "points", "n_grid")],
    unavailable = attr(density, "provenance_unavailable", exact = TRUE),
    ordinates = lapply(values, function(value){
      unclass(prior_density_ordinate(density, value))[c("log_density", "behavior", "exact")]
    })
  )
}

alloc_external_quantities <- function(fit, original){

  quantities <- parameter_catalog(fit, transform_scaled = original, apply_modifiers = FALSE)$quantities
  quantities[!quantities$internal & quantities$quantity %in%
    c("sd", "var", "sd_total", "var_total", "sd_common", "var_common", "var_prop"), , drop = FALSE]
}

test_that("allocations scaled by an external scalar SD source with a prior have the laws of their owned twins", {

  variants <- alloc_external_variants()
  for(variant in names(variants)){
    twins <- alloc_external_twins(variants[[variant]])
    # the laws given the inclusion event differ only for chains with gates or
    # a point component in the scale prior
    conditionals <- if(variant %in% c("block_target", "component_mean", "component_total")) FALSE else c(FALSE, TRUE)
    for(original in c(FALSE, TRUE)){
      external <- alloc_external_quantities(twins$external, original)
      owned <- alloc_external_quantities(twins$owned, original)
      expect_identical(external$canonical_name, owned$canonical_name, info = variant)
      for(i in seq_len(nrow(external))){
        name <- external$canonical_name[[i]]
        info <- paste(variant, name, if(original) "original" else "fitted")
        values <- if(identical(external$quantity[[i]], "var_prop")) c(0.25, 0.75) else c(0.3, 1)
        expect_identical(external$support[[i]], owned$support[[i]], info = info)
        for(conditional in conditionals){
          law <- alloc_external_law(twins$external, name, original, conditional, values)
          expect_identical(law, alloc_external_law(twins$owned, name, original, conditional, values),
            info = paste(info, if(conditional) "conditional"))
          # on the fitted scale every quantity of the chain has its law
          if(!original && !conditional){
            expect_false(is.null(law) || !is.null(law$refusal), info = info)
          }
        }
        gates <- function(fit){
          tryCatch(parameter_gate_states(fit, alloc_scale_selection(fit, name, original)),
            error = function(condition) class(condition))
        }
        expect_identical(gates(twins$external), gates(twins$owned), info = info)
      }
    }
  }
})

test_that("the laws of an external-source allocation agree with direct integration of their products", {

  # sd(x) = c T sqrt(2 W) with T ~ Gamma(2, 2) the prior of the external
  # source and W ~ Beta(2, 1) (Dirichlet(1, 2), mean-variance over K = 2);
  # c = 1 on the fitted scale, 1 / sd(x) on the original scale
  twins <- alloc_external_twins(alloc_external_variants()$component_mean)
  for(original in c(FALSE, TRUE)){
    c_x <- if(original) 1 / stats::sd(twins$data$x) else 1
    sd_density <- function(y){
      stats::integrate(function(w){
        m <- c_x * sqrt(2 * w)
        stats::dgamma(y / m, 2, 2) / m * stats::dbeta(w, 2, 1)
      }, 0, 1, rel.tol = 1e-12, abs.tol = 0)$value
    }
    values <- c_x * c(0.01, 0.05, 0.1, 0.2, 0.4, 0.8, 1.5)
    reference <- log(vapply(values, sd_density, numeric(1)))
    density <- parameter_prior_density(twins$external,
      alloc_scale_selection(twins$external, "(mu) sd(x)", original))
    expect_s3_class(density, "prior_linear_density")
    expect_identical(nrow(alloc_scale_points(density)), 0L)
    expect_lt(max(abs(alloc_scale_log_ordinates(density, values) - reference)), 1e-8)
  }

  # the gated block slope with T ~ 1/2 point(0) + 1/2 Gamma(2, 2): sd(x) =
  # c T sqrt(W) G, W ~ Beta(1.5, 2.5) and G ~ Bernoulli(3 / 5). The atom at 0
  # has 1 - 3/5 * 1/2 = 7/10 (given the open gate, 1/2), the continuous part
  # 3/10 (given the open gate, 1/2) times the integral over W; the variance
  # v = sd^2 has f(v) = f_sd(sqrt(v)) / (2 sqrt(v)) and the atom 0
  twins <- alloc_external_twins(alloc_external_variants()$block_gated_spike)
  c_x <- 1 / stats::sd(twins$data$x)
  sd_density <- function(y){
    stats::integrate(function(w){
      stats::dgamma(y / (c_x * sqrt(w)), 2, 2) / (c_x * sqrt(w)) * stats::dbeta(w, 1.5, 2.5)
    }, 0, 1, rel.tol = 1e-12, abs.tol = 0)$value
  }
  values <- c_x * c(0.05, 0.2, 0.6, 1.2, 2.5)
  reference <- vapply(values, sd_density, numeric(1))
  for(conditional in c(FALSE, TRUE)){
    continuous <- if(conditional) 1 / 2 else 3 / 10
    for(variance in c(FALSE, TRUE)){
      name <- if(variance) "(mu) g: var(x)" else "(mu) g: sd(x)"
      info <- paste(name, if(conditional) "conditional")
      density <- alloc_scale_density(twins$external, name, conditional = conditional)
      expect_s3_class(density, "prior_linear_density")
      expected <- continuous * if(variance) reference / (2 * values) else reference
      route <- alloc_scale_log_ordinates(density, if(variance) values^2 else values)
      expect_lt(max(abs(route - log(expected))), 1e-8, label = info)
      points <- alloc_scale_points(density)
      expect_identical(points$x, 0, info = info)
      expect_lt(abs(points$p - (1 - continuous)), 1e-15, label = info)
    }
  }
})

test_that("hypotheses on an external-source allocated SD equal those of its owned twin", {

  hypothesis <- function(fit, statement, transform_scaled, conditional = FALSE){
    tryCatch(as.data.frame(hypothesis_BF(fit, statement, transform_scaled = transform_scaled, seed = 1,
      conditional = conditional))$BF10, error = function(condition) class(condition))
  }
  twins <- alloc_external_twins(alloc_external_variants()$component_mean)
  for(transform_scaled in c(FALSE, TRUE)){
    for(statement in c("(mu) sd(x) = 0.1", "(mu) sd(x) = 0.3", "(mu) var(x) = 0.05")){
      info <- paste(statement, transform_scaled)
      external <- hypothesis(twins$external, statement, transform_scaled)
      expect_true(is.numeric(external) && is.finite(external), info = info)
      expect_identical(external, hypothesis(twins$owned, statement, transform_scaled), info = info)
    }
  }
  # a gated SD, original scale: finite point Bayes factors at 0.3, also given
  # the open gate; at zero the point mass of the closed gate and, given the
  # open gate, the nonregular product boundary of the scale and the allocation
  # weight; and the prior probability of a region, sd(x) = c T sqrt(W) G with
  # T ~ Gamma(2, 2), W ~ Beta(1.5, 2.5) and G ~ Bernoulli(3 / 5)
  twins <- alloc_external_twins(alloc_external_variants()$block_gated)
  c_x <- 1 / stats::sd(twins$data$x)
  open_region <- stats::integrate(function(w){
    stats::pgamma(0.3 / (c_x * sqrt(w)), 2, 2, lower.tail = FALSE) * stats::dbeta(w, 1.5, 2.5)
  }, 0, 1, rel.tol = 1e-12, abs.tol = 0)$value
  for(conditional in c(FALSE, TRUE)){
    info <- if(conditional) "conditional" else "unconditional"
    external <- hypothesis(twins$external, "(mu) g: sd(x) = 0.3", TRUE, conditional)
    expect_true(is.numeric(external) && is.finite(external), info = info)
    expect_identical(external, hypothesis(twins$owned, "(mu) g: sd(x) = 0.3", TRUE, conditional), info = info)
    expected <- if(conditional) "BayesTools_hypothesis_target" else "BayesTools_point_mass_at_null"
    for(fit in twins[c("external", "owned")]){
      expect_error(hypothesis_BF(fit, "(mu) g: sd(x) = 0", transform_scaled = TRUE, seed = 1,
        conditional = conditional), class = expected)
    }
    region <- lapply(twins[c("external", "owned")], function(fit){
      as.data.frame(hypothesis_BF(fit, "(mu) g: sd(x) > 0.3", transform_scaled = TRUE, seed = 1,
        conditional = conditional, include_probabilities = TRUE))
    })
    expect_identical(region$external, region$owned, info = info)
    expect_true(is.finite(region$external$BF10), info = info)
    reference <- if(conditional) open_region else 3 / 5 * open_region
    expect_lt(abs(region$external$prior_prob_alt - reference), 1e-10, label = info)
  }
})

test_that("the scale prior of an allocation is its owned prior or an accepted prior of its external scalar node", {

  gamma <- alloc_scale_sd_prior()
  external <- random_sd_source("tau")
  resolve <- function(source, tau){
    .bt_allocation_scale_prior(source, list(other = gamma, tau = tau))
  }
  expect_identical(.bt_allocation_scale_prior(list(kind = "prior", shape = "scalar", name = "s", prior = gamma),
    list()), gamma)
  accepted <- list(gamma, prior("normal", list(0, 1), list(0, Inf)), prior("point", list(location = 0.5)),
    alloc_external_spike(), prior_spike_and_slab(gamma, prior_inclusion = prior("beta", list(2, 2))))
  for(tau in accepted){
    expect_identical(resolve(external, tau), tau)
  }
  # the law of the node, without the 'multiply_by' attribute of an owned or
  # external prior (an applied multiplier of an owned prior scales the
  # blocks' effective SDs, not the node)
  for(by in list(3, "k")){
    marked <- gamma
    attr(marked, "multiply_by") <- by
    expect_identical(resolve(external, marked), gamma)
    expect_identical(.bt_allocation_scale_prior(list(kind = "prior", shape = "scalar", name = "s", prior = marked),
      list()), gamma)
  }
  # a row-shaped source, a node without a prior-list entry, and priors that an
  # owned SD would not accept unchanged
  expect_null(resolve(random_sd_source("tau", shape = "row"), gamma))
  expect_null(.bt_allocation_scale_prior(random_sd_source("sigma"), list(tau = gamma)))
  rejected <- list(
    negative = prior("normal", list(0, 1)),
    negative_point = prior("point", list(location = -1)),
    negative_component = prior_mixture(list(gamma, prior("normal", list(0, 1))), is_null = c(FALSE, FALSE)),
    negative_point_component = prior_mixture(list(prior("point", list(location = -1)), gamma),
      is_null = c(TRUE, FALSE)),
    negative_slab = prior_spike_and_slab(prior("normal", list(0, 1)), prior_inclusion = prior("beta", list(2, 2))),
    vector = prior("mnormal", list(mean = 0, sd = 1, K = 2)),
    expression = prior("gamma", list(shape = 1, rate = expression(r))),
    discrete = prior("bernoulli", list(0.5)),
    weights = prior("dirichlet", list(alpha = c(1, 2))),
    not_a_prior = list(distribution = "gamma")
  )
  for(case in names(rejected)){
    expect_null(resolve(external, rejected[[case]]), info = case)
  }
})

test_that("allocations whose external source has no accepted scale prior keep no prior law", {

  # The gated block allocation of a row-shaped source with a prior-list entry,
  # of a scalar node without one, and of a scalar node whose prior admits
  # negative values: no density, gate states only where they need no scale
  # prior, and the hull declared inexact, without an error.
  variant <- alloc_external_variants()$block_gated
  twins <- alloc_external_twins(variant)
  fit <- function(source, tau, draws){
    result <- JAGS_formula(variant$formula, "mu", twins$data,
      prior_list = list(intercept = prior("normal", list(0, 1)), x = prior("normal", list(0, 1))),
      formula_scale = list(x = TRUE), prior_random = variant$allocations(list(sd_source = source)))
    if(!is.null(tau)) result$prior_list$tau <- tau
    .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(draws)), result$prior_list,
      list(mu = result$formula_design), list(mu = result$formula_scale))
  }
  row_draws <- twins$draws[, !grepl("^tau$|__xREx__", colnames(twins$draws)), drop = FALSE]
  cases <- list(
    row = fit(random_sd_source("tau", shape = "row"), alloc_scale_sd_prior(), row_draws),
    no_prior = fit(random_sd_source("tau"), NULL, twins$draws),
    negative = fit(random_sd_source("tau"), prior("normal", list(0, 1)), twins$draws)
  )
  for(case in names(cases)){
    for(original in c(FALSE, TRUE)){
      quantities <- alloc_external_quantities(cases[[case]], original)
      quantities <- quantities[quantities$quantity %in% c("sd", "var", "sd_total", "var_total", "var_prop"), ]
      expect_identical(nrow(quantities), if(case == "row") 2L else 8L, info = case)
      for(i in seq_len(nrow(quantities))){
        name <- quantities$canonical_name[[i]]
        info <- paste(case, name, original)
        selection <- alloc_scale_selection(cases[[case]], name, original)
        expect_null(parameter_prior_density(cases[[case]], selection), info = info)
        expect_false(quantities$support[[i]]$exact, info = info)
        expect_identical(quantities$support[[i]]$type, "interval", info = info)
        gates <- parameter_gate_states(cases[[case]], selection)
        if(quantities$quantity[[i]] %in% c("sd", "var")){
          expect_null(gates, info = info)
        }else if(quantities$quantity[[i]] %in% c("sd_total", "var_total")){
          expect_false(gates$known, info = info)
        }
      }
    }
  }
})

test_that("the laws of an allocation chain are those of its scale prior without a multiply_by attribute", {

  # The chain reads the raw node T. A 'multiply_by' attribute scales only the
  # linear-predictor term of a formula coefficient, so no block applies or
  # records the multiplier of an external node; an owned SD prior's
  # multiplier is applied to the blocks' effective SDs and recorded, which
  # leaves T and the SDs derived from it declared; a design saved without the
  # record (BayesTools 0.5.0) applied none. A numeric or named attribute on
  # the scale prior, external or owned, recorded or not, leaves the laws of
  # the component SD and variance, of the common SD (the node itself), and of
  # the nested child those of the same prior without it, on both scales: the
  # columns of an allocated block share one multiplier, so an original-scale
  # SD stays the predictor-scale factor times the declared SD (the effective
  # SDs are covered in test-JAGS-formula-random-multiplier.R). The declared
  # prior of the common SD and of its variance carries the attribute only
  # where the design records it, the owned twin compiled with it.
  variants <- alloc_external_variants()
  targets <- list(component_mean = c("(mu) sd(x)", "(mu) var(x)", "(mu) gc: sd_common"),
    nested = c("(mu) g: sd(x)", "(mu) gc: sd_common"))
  recorded_multipliers <- function(fit){
    lapply(attr(fit, "formula_design")$mu$random_effects, function(term){
      if("sd_multiply_by" %in% names(term)) unique(term$sd_multiply_by) else "none"
    })
  }
  for(variant in names(targets)){
    plain <- alloc_external_twins(variants[[variant]])
    conditionals <- if(variant == "nested") c(FALSE, TRUE) else FALSE
    n_blocks <- length(attr(plain$owned, "formula_design")$mu$random_effects)
    for(by in list(3, "k")){
      spec <- variants[[variant]]
      attr(spec$tau, "multiply_by") <- by
      for(record in c(FALSE, TRUE)){
        marked <- alloc_external_twins(spec, record = record)
        expect_identical(recorded_multipliers(marked$external),
          rep(list(if(record) list(NULL) else "none"), n_blocks), info = paste(variant, by, record))
        expect_identical(recorded_multipliers(marked$owned),
          rep(list(if(record) list(by) else "none"), n_blocks), info = paste(variant, by, record))
        if(record && variant == "nested"){
          # the effective SDs of every column of the nested chain carry the
          # multiplier of its root, while the laws below stay the unmarked ones
          compiled <- JAGS_formula(spec$formula, "mu", plain$data, formula_scale = list(x = TRUE),
            prior_list = list(intercept = prior("normal", list(0, 1)), x = prior("normal", list(0, 1))),
            prior_random = spec$allocations(list(sd = spec$tau)))
          effective <- grep("_xRE_STDx\\[[0-9]+\\] = ", strsplit(compiled$formula_syntax, "\n")[[1L]], value = TRUE)
          expect_length(effective, 3L)
          expect_true(all(grepl(paste0("] = ", by, " * "), effective, fixed = TRUE)), info = paste(by))
        }
        for(route in c("external", "owned")){
          for(original in c(FALSE, TRUE)){
            expect_identical(alloc_external_quantities(marked[[route]], original)$support,
              alloc_external_quantities(plain[[route]], original)$support)
            for(name in targets[[variant]]){
              for(conditional in conditionals){
                info <- paste(variant, by, record, route, name, if(original) "original" else "fitted",
                  if(conditional) "conditional")
                law <- alloc_external_law(plain[[route]], name, original, conditional, c(0.3, 1))
                if(!conditional && (!original || variant == "nested")){
                  expect_false(is.null(law) || !is.null(law$refusal), info = info)
                }
                expect_identical(alloc_external_law(marked[[route]], name, original, conditional, c(0.3, 1)), law,
                  info = info)
              }
            }
          }
          if(variant == "component_mean"){
            for(name in c("(mu) gc: sd_common", "(mu) gc: var_common")){
              info <- paste(variant, by, record, route, name)
              declared <- parameter_declared_prior(marked[[route]],
                alloc_scale_selection(marked[[route]], name, FALSE), source = TRUE)
              expect_identical(attr(declared, "multiply_by", exact = TRUE),
                if(record && route == "owned") by, info = info)
              expect_identical(.bt_prior_without_multiply_by(declared), parameter_declared_prior(plain[[route]],
                alloc_scale_selection(plain[[route]], name, FALSE), source = TRUE), info = info)
            }
          }
        }
      }
    }
  }
})

test_that("within-block shares keep the inclusion event of a declared scale prior that is no accepted T", {

  # A source declared strictly positive whose prior is a null/alternative
  # mixture of a point at 1 and a slab that is no accepted scale prior: a
  # normal slab admitting negative values, or a Gamma slab with an
  # expression-valued rate. The share var_prop(x) of the nested child is a
  # ratio in which T cancels. Its inclusion event is the open parent gate and
  # the alternative component of the declared mixture (tau_indicator); its
  # conditional density needs a positive prior probability of that event,
  # which neither declared prior certifies; its unconditional law is the
  # Dirichlet marginal Beta(2, 1).
  spec <- alloc_external_variants()$nested
  result <- JAGS_formula(spec$formula, "mu", alloc_scale_data(),
    prior_list = list(intercept = prior("normal", list(0, 1)), x = prior("normal", list(0, 1))),
    formula_scale = list(x = TRUE),
    prior_random = spec$allocations(list(sd_source = random_sd_source("tau", positive = TRUE))))
  # positive draws of tau with the indicator of a two-component mixture
  result$prior_list$tau <- prior_mixture(list(prior("point", list(location = 1)), alloc_scale_sd_prior()),
    is_null = c(TRUE, FALSE))
  draws <- transform_prior_samples(.prior_monitor_test_fit(result, alloc_scale_columns(result)),
    n_samples = 100L, seed = 7L, formula_scale = list())
  gate <- .bt_random_variance_allocation_inclusion_indicator_names(list(mu = result$formula_design))
  expect_length(gate, 1L)
  event <- draws[, gate] == 1 & draws[, "tau_indicator"] == 2
  expect_true(any(event) && any(!event & draws[, gate] == 1))
  declared <- list(
    negative_slab = prior_mixture(list(prior("point", list(location = 1)), prior("normal", list(0, 1))),
      is_null = c(TRUE, FALSE)),
    expression_rate = prior_mixture(list(prior("point", list(location = 1)),
      prior("gamma", list(2, expression(k)))), is_null = c(TRUE, FALSE))
  )
  name <- "(mu) gc: var_prop(x)"
  values <- c(0.1, 0.25, 0.5, 0.75, 0.9)
  for(case in names(declared)){
    expect_false(.bt_random_sd_prior_accepted(declared[[case]]), info = case)
    priors <- result$prior_list
    priors$tau <- declared[[case]]
    if(case == "expression_rate") priors$k <- prior("point", list(location = 2))
    fit <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(draws)), priors,
      list(mu = result$formula_design), list(mu = result$formula_scale))
    selection <- alloc_scale_selection(fit, name, FALSE)
    plan <- .bt_parameter_gate_plan(fit, selection$quantities)
    expect_identical(plan$kind, "within_block_share", info = case)
    expect_identical(plan$event_gates, c(gate, "tau_indicator"), info = case)
    expect_identical(parameter_gate_states(fit, selection)$event, event, info = case)
    refusal <- expect_error(alloc_scale_density(fit, name, original = FALSE, conditional = TRUE),
      class = "BayesTools_formula_prior_density_unavailable")
    expect_identical(refusal$reason, "positive_block_variance_prior_unavailable", info = case)
    expect_identical(refusal$detail, "positive prior probability of the scale's inclusion event cannot be certified",
      info = case)
    density <- parameter_prior_density(fit, selection)
    expect_lt(max(abs(alloc_scale_log_ordinates(density, values) - stats::dbeta(values, 2, 1, log = TRUE))), 1e-8,
      label = case)
  }
})
