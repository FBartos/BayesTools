skip_if_not_test_profile("unit")

test_that("fixed exponential target underflow remains unavailable", {
  make <- function(slope, logarithmic = TRUE){
    formula <- ~x
    if(logarithmic) attr(formula, "log(intercept)") <- TRUE
    compiled <- JAGS_formula(formula, "mu", data.frame(x = c(0, 1, 2)),
      list(intercept = prior("point", list(if(logarithmic) 1 else 0)),
        x = prior("point", list(slope))), formula_scale = TRUE)
    .parameter_catalog_test_fit(
      coda::mcmc.list(coda::mcmc(cbind(mu_intercept = rep(if(logarithmic) 1 else 0, 3L),
        mu_x = rep(slope, 3L)))), compiled$prior_list,
      list(mu = compiled$formula_design), list(mu = compiled$formula_scale))
  }
  extreme <- make(1000)
  transform <- JAGS_formula_coefficient_transform(extreme, "mu")
  target <- transform$targets[transform$targets$target == "mu_intercept", ]
  expect_identical(target$structural_status, "unavailable")
  expect_true(is.na(target$fixed_value))
  expect_true(!is.na(target$reason) && nzchar(target$reason))
  refusal <- expect_error(as_mixed_posteriors(extreme, "mu_intercept", transform_scaled = TRUE),
    class = "BayesTools_formula_transform_unavailable")
  expect_identical(refusal$reason, "nonfinite_transform")
  expect_equal(as.numeric(as_mixed_posteriors(extreme, "mu_x", transform_scaled = TRUE)$mu_x), rep(1000, 3L))
  moderate <- make(2)
  target <- JAGS_formula_coefficient_transform(moderate, "mu")$targets
  expect_equal(target$fixed_value[target$target == "mu_intercept"], exp(-2), tolerance = 0)
  expect_equal(as.numeric(as_mixed_posteriors(moderate, "mu_intercept", transform_scaled = TRUE)$mu_intercept),
    rep(exp(-2), 3L), tolerance = 0)
  zero <- make(0, FALSE)
  target <- JAGS_formula_coefficient_transform(zero, "mu")$targets
  expect_identical(target$structural_status[target$target == "mu_intercept"], "structural")
  expect_equal(target$fixed_value[target$target == "mu_intercept"], 0, tolerance = 0)
})

.formula_coefficient_density_fit <- function(formula_result,
                                             sampled_columns){

  design <- formula_result$formula_design
  formula_result$formula_scale <- .bt_formula_scale_finalize(formula_result$formula_scale,
    design, prior_list = formula_result$prior_list)
  design$formula_scale <- formula_result$formula_scale
  parameter <- design$parameter
  formula_design <- stats::setNames(list(design), parameter)
  fit <- structure(list(), class = "BayesTools_fit")
  attr(fit, "prior_list") <- formula_result$prior_list
  formula_scale <- NULL
  if("formula_scale" %in% names(formula_result)){
    formula_scale <- stats::setNames(
      list(formula_result$formula_scale),
      parameter
    )
    attr(fit, "formula_scale") <- formula_scale
  }
  attr(fit, "formula_design") <- formula_design
  attr(fit, "parameter_map") <- .bt_build_parameter_map(
    columns = sampled_columns,
    prior_list = formula_result$prior_list,
    formula_design = formula_design,
    formula_scale = formula_scale
  )
  .bt_attach_fit_contract(fit)
}

.formula_coefficient_source_names <- function(formula_result){

  unique(unlist(Map(
    .prior_linear_prior_columns,
    names(formula_result$prior_list),
    formula_result$prior_list
  ), use.names = FALSE))
}

test_that("original-scale shrinkage intercept plots retain point shifts and Gaussian convolution", {
  data <- data.frame(x = c(1, 3, 5))
  weight <- -mean(data$x) / stats::sd(data$x)
  compiled <- function(intercept, slope) {
    JAGS_formula(~ x, "mu", data, list(intercept = intercept, h = slope), formula_scale = TRUE)
  }
  fit <- function(f) .formula_coefficient_density_fit(f, JAGS_to_monitor(f$prior_list))

  # The eager light-tailed convolution loses up to one fine-cell width from
  # each component when seq(by = dx) stops short of its upper quantile.
  ordinary <- compiled(prior("normal", list(1, .6)),
    prior_regularized("ridge", prior("uniform", list(.2, .3))))
  eager <- .prior_linear_combination_density(ordinary$prior_list,
    c(mu_intercept = 1, mu_x = weight), tail_prob = .01, n_grid = 128L, .defer = FALSE)
  deferred <- .prior_linear_combination_density(ordinary$prior_list,
    c(mu_intercept = 1, mu_x = weight), tail_prob = .01, n_grid = 128L)
  eager_limits <- range(eager$density$x)
  cell <- diff(eager$density$x[1:2])
  testthat::local_mocked_bindings(
    .prior_linear_combination_grid = function(...) stop("An intercept plot built the full prior grid."))
  light_curve <- .prior_linear_density_to_plot_data(deferred, n_points = 17)$density
  expect_lte(max(abs(range(light_curve$x) - eager_limits)), 2 * cell)
  light_reference <- vapply(light_curve$x, function(x) stats::integrate(function(tau) {
    stats::dnorm(x, 1, sqrt(.6^2 + (weight * tau)^2)) / .1
  }, .2, .3, rel.tol = 1e-9)$value, numeric(1))
  expect_equal(light_curve$y / light_reference, rep(1, length(light_reference)), tolerance = 1e-6)

  slope <- prior_regularized("horseshoe", .35)
  point <- compiled(prior("point", list(2)), slope)
  shifted <- JAGS_formula_prior_density(fit(point), "mu", target = "mu_intercept")
  expect_true(.prior_linear_density_is_deferred(shifted))
  shifted_curve <- .prior_linear_density_to_plot_data(shifted, n_points = 20)$density
  expect_equal(shifted_curve$y, mpdf(point$prior_list$mu_x, (shifted_curve$x - 2) / weight) / abs(weight))

  gaussian <- compiled(prior("normal", list(1, .6)), slope)
  law <- JAGS_formula_prior_density(fit(gaussian), "mu", target = "mu_intercept")
  expect_true(.prior_linear_density_is_deferred(law))
  # Given lambda, the intercept is N(1, .6^2 + (w * .35 * lambda)^2).
  # Integrate over the independent half-Cauchy(1) local directly.
  reference <- function(x) stats::integrate(function(p) {
    local <- tanpi(p / 2)
    stats::dnorm(x, 1, sqrt(.6^2 + (weight * .35 * local)^2))
  }, 0, 1, rel.tol = 1e-8, abs.tol = 0)$value
  for(limits in list(NULL, c(-2, 3))){
    curve <- .prior_linear_density_to_plot_data(law, x_range = limits, n_points = 17)$density
    expect_gte(length(curve$x), 15)
    indices <- unique(c(1L, which.max(curve$y), length(curve$x)))
    expected <- vapply(curve$x[indices], reference, numeric(1))
    expect_equal(curve$y[indices] / expected, rep(1, length(indices)), tolerance = 1e-5)
  }
})

test_that("shared-lasso factor contrast plots integrate the conditional convolution", {
  data <- data.frame(f = factor(rep(letters[1:4], 2)))
  x <- c(.01, .1, .5, 2)
  fixed <- JAGS_formula(~ f, "mu", data, list(intercept = prior("point", list(0)),
    shrink = prior_regularized("lasso", 1, terms = "f")))
  fixed_weight <- c("mu_f[1]" = 1, "mu_f[2]" = -1)
  expect_null(.bt_regularized_linear_plan(fixed$prior_list, fixed_weight))
  split <- JAGS_formula(~ a + b, "mu", data.frame(a = 1:3, b = c(1, 0, 2)), list(
    intercept = prior("point", list(0)),
    first = prior_regularized("lasso", prior("gamma", list(2, 4)), terms = "a"),
    second = prior_regularized("lasso", prior("gamma", list(2, 4)), terms = "b")))
  expect_null(.bt_regularized_linear_plan(split$prior_list, c(mu_a = 1, mu_b = -1)))
  for(scale in list(prior("cauchy", list(0, .2), list(0, Inf)), prior("gamma", list(2, 4)))){
    compiled <- JAGS_formula(~ f, "mu", data, list(intercept = prior("normal", list(0, 1)),
      shrink = prior_regularized("lasso", scale)))
    fit <- .formula_coefficient_density_fit(compiled, .formula_coefficient_source_names(compiled))
    for(weight in c(1, .5)){
      law <- JAGS_formula_prior_density(fit, "mu", weights = c("mu_f[1]" = 1, "mu_f[2]" = -weight))
      # Independent integration on the scale itself. For equal scales the
      # density is (1+u)exp(-u)/(4*tau), for unequal scales a difference
      # of two exponential densities.
      reference <- vapply(x, function(value) stats::integrate(function(tau){
        u <- value / tau
        kernel <- if(weight == 1) (1 + u) * exp(-u) / 4 else
          (exp(-u) - weight * exp(-u / weight)) / (2 * (1 - weight^2))
        kernel * pdf(scale, tau) / tau
      }, 0, Inf, rel.tol = 1e-10)$value, numeric(1))
      curve <- ggplot2::ggplot_build(plot(law, plot_type = "ggplot", xlim = c(-2, 2), n_points = 401))$data[[1L]]
      expect_equal(stats::approx(curve$x, curve$y, x)$y, reference, tolerance = 1e-7)
      ordinate <- prior_density_ordinate(law, .1)
      expect_equal(exp(ordinate$log_density), reference[2L], tolerance = 1e-7)
      region <- list(intervals = matrix(c(.1, Inf), 1L), indicator = function(x) x > .1)
      tail <- stats::integrate(function(tau){
        u <- .1 / tau
        kernel <- if(weight == 1) (2 + u) * exp(-u) / 4 else
          (exp(-u) - weight^2 * exp(-u / weight)) / (2 * (1 - weight^2))
        kernel * pdf(scale, tau)
      }, 0, Inf, rel.tol = 1e-10)$value
      expect_equal(as.numeric(.prior_linear_density_region_probability(law, region)), tail, tolerance = 1e-7)
    }
    expect_identical(prior_density_ordinate(law, 0)$behavior, if(scale$distribution == "t") "infinite" else "regular")
    # The nearly equal-width convolution has the smooth equal-width limit.
    near <- JAGS_formula_prior_density(fit, "mu", weights = c("mu_f[1]" = -1, "mu_f[2]" = 1 - 1e-14))
    equal <- JAGS_formula_prior_density(fit, "mu", weights = c("mu_f[1]" = 1, "mu_f[2]" = 1))
    expect_equal(prior_density_ordinate(near, .1)$log_density, prior_density_ordinate(equal, .1)$log_density,
                 tolerance = 1e-12)
    wider <- JAGS_formula_prior_density(fit, "mu", weights = c("mu_f[1]" = 1, "mu_f[2]" = -1, "mu_f[3]" = 1))
    expect_warning(plotted <- .prior_linear_density_to_plot_data(wider, x_range = c(-2, 2)),
                   class = "BayesTools_prior_curve_unavailable")
    expect_null(plotted$density)
  }
})

test_that("fixed transforms require every nonzero induced numeric and factor margin", {

  normal <- prior("normal", list(0, 1))
  data <- expand.grid(x = c(-1, 1), z = c(-2, 2), f = letters[1:3], KEEP.OUT.ATTRS = FALSE)
  data$x <- data$x + 1e-9; data$z <- data$z + 1e-9
  data$f <- factor(data$f)
  for(case in list(
    list(formula = ~x:z, priors = list(intercept = normal, "x:z" = normal)),
    list(formula = ~f:x, priors = list(intercept = normal,
      "f:x" = prior_factor("normal", list(0, 1), contrast = "treatment")))
  )){
    scaled <- intersect(c("x", "z"), all.vars(case$formula))
    compiled <- JAGS_formula(case$formula, "mu", data, case$priors,
      formula_scale = stats::setNames(rep(list(TRUE), length(scaled)), scaled))
    refusal <- expect_error(.bt_formula_unscale_design_transform(
      attr(compiled$formula_scale, "unscale_design"), compiled$formula_scale, "mu"),
      class = "BayesTools_formula_transform_unavailable")
    if(inherits(refusal, "condition")){
      expect_identical(refusal$reason, "original_scale_not_representable")
      expect_match(conditionMessage(refusal), "Include the corresponding lower-order terms", fixed = TRUE)
    }
  }
  compiled <- JAGS_formula(~x*z, "mu", data,
    list(intercept = normal, x = normal, z = normal, "x:z" = normal), formula_scale = TRUE)
  fit <- .formula_coefficient_density_fit(compiled, .formula_coefficient_source_names(compiled))
  transform <- JAGS_formula_coefficient_transform(fit, "mu")
  mx <- mean(data$x); mz <- mean(data$z); sx <- stats::sd(data$x); sz <- stats::sd(data$z)
  ref <- rbind(c(1, -mx/sx, -mz/sz, mx*mz/(sx*sz)),
    c(0, 1/sx, 0, -mz/(sx*sz)), c(0, 0, 1/sz, -mx/(sx*sz)), c(0, 0, 0, 1/(sx*sz)))
  expect_equal(unname(transform$matrix), ref, tolerance = 2e-15)
  expect_true(all(transform$matrix[ref != 0] != 0))
  expect_identical(transform$matrix[ref == 0], ref[ref == 0])
  intercept_sources <- transform$dependencies$source[transform$dependencies$target == "mu_intercept"]
  expect_true(all(transform$source_names %in% intercept_sources))
  density <- JAGS_formula_prior_density(fit, "mu", target = "mu_intercept")
  expect_equal(prior_density_ordinate(density, 0)$log_density,
    stats::dnorm(0, 0, sqrt(sum(ref[1L, ]^2)), log = TRUE), tolerance = 2e-12)
})

test_that("categorical rank precedes missing subsets and positional redundant maps remain supported", {

  normal <- prior("normal", list(0, 1))
  data <- expand.grid(f = letters[1:3], f2 = c("u", "v"), x = c(2, 5), KEEP.OUT.ATTRS = FALSE)
  data$f <- factor(data$f); data$f2 <- factor(data$f2)
  compiled <- JAGS_formula(R_coded(~x+x:f:f2), "mu", data,
    list(intercept = normal, x = normal,
      "x:f:f2" = prior_factor("normal", list(0, 1), contrast = "treatment")), formula_scale = list(x = TRUE))
  refusal <- expect_error(.bt_formula_unscale_design_transform(
    attr(compiled$formula_scale, "unscale_design"), compiled$formula_scale, "mu"),
    class = "BayesTools_formula_transform_unavailable")
  expect_identical(refusal$reason, "original_scale_not_identified")
  redundant <- JAGS_formula(~f+f:x, "mu", data,
    list(intercept = normal, f = prior_factor("normal", list(0, 1), contrast = "independent"),
      "f:x" = prior_factor("normal", list(0, 1), contrast = "independent")), formula_scale = list(x = TRUE))
  transform <- .bt_formula_unscale_design_transform(attr(redundant$formula_scale, "unscale_design"), redundant$formula_scale, "mu")
  expect_identical(transform$method, "name_paired")
  slopes <- grep("^mu_f__xXx__x", colnames(transform$matrix))
  margins <- grep("^mu_f\\[", rownames(transform$matrix))
  expect_equal(unname(transform$matrix[margins, slopes]),
    diag(-mean(data$x)/stats::sd(data$x), 3L), tolerance = 0)
})

test_that("large mean to SD ratios do not destroy categorical identifiability", {

  normal <- prior("normal", list(0, 1))
  data <- expand.grid(f = letters[1:3], x = c(2, 5), KEEP.OUT.ATTRS = FALSE)
  data$f <- factor(data$f); data$x <- data$x + 1e9
  compiled <- JAGS_formula(R_coded(~f+f:x), "mu", data,
    list(intercept = normal, f = prior_factor("mnormal", list(0, 1), contrast = "meandif"),
      "f:x" = prior_factor("normal", list(0, 1), contrast = "treatment")), formula_scale = list(x = TRUE))
  spec <- attr(compiled$formula_scale, "unscale_design")
  A <- .bt_formula_unscale_design_transform(spec, compiled$formula_scale, "mu")$matrix
  slopes <- grep("^mu_f__xXx__x", colnames(A))
  target <- c(1L, grep("^mu_f\\[", rownames(A)))
  expected <- -mean(data$x)/stats::sd(data$x) * solve(cbind(1, spec$contrast_matrices$f))
  expect_lt(max(abs(A[target, slopes] - expected)) / max(abs(expected)), 2e-14)
  expect_equal(unname(diag(A)[slopes]), rep(1/stats::sd(data$x), 3L), tolerance = 0)
})

test_that("affine range checks cover early maps and direct random dropping maps", {

  scale <- list(mu_x = list(mean = 0, sd = 1e308), mu_z = list(mean = 0, sd = 1e308))
  for(request in list(
    function() .build_unscale_matrix_by_names("mu_x__xXx__z", scale, "mu"),
    function() .random_sd_unscale_matrix("x__xXx__z", scale, "mu")
  )){
    refusal <- expect_error(request(), class = "BayesTools_formula_transform_unavailable")
    expect_identical(refusal$reason, "nonfinite_transform")
  }
  # Exact zero means stay exactly zero; a final subnormal reciprocal is valid.
  A <- .build_unscale_matrix_by_names(c("mu_intercept", "mu_x"), scale, "mu")
  expect_identical(A[1L, 2L], 0)
  expect_identical(A[2L, 2L], 1/1e308)
  compiled <- JAGS_formula(~x*z, "mu", expand.grid(x = c(-1, 1), z = c(-1, 1)),
    list(intercept = prior("normal", list(0, 1)), x = prior("normal", list(0, 1)),
      z = prior("normal", list(0, 1)), "x:z" = prior("normal", list(0, 1))), formula_scale = TRUE)
  bad <- compiled$formula_scale
  bad$mu_x <- scale$mu_x; bad$mu_z <- scale$mu_z
  refusal <- expect_error(.bt_formula_unscale_design_transform(attr(bad, "unscale_design"), bad, "mu"),
    class = "BayesTools_formula_transform_unavailable")
  expect_identical(refusal$reason, "nonfinite_transform")
  # Do not assume extended precision for base prod() on every R platform.
  sds <- c(1e200, 1e200, 1e-200)
  scale3 <- stats::setNames(lapply(sds, function(s) list(mean = 0, sd = s)), c("mu_x", "mu_z", "mu_w"))
  expected <- 1/prod(sds)
  A <- tryCatch(.build_unscale_matrix_by_names("mu_x__xXx__z__xXx__w", scale3, "mu"), error = identity)
  if(is.finite(expected) && expected != 0){
    expect_false(inherits(A, "error"))
    expect_equal(unname(A[1L, 1L]), expected, tolerance = 2e-15)
  }else{
    expect_s3_class(A, "BayesTools_formula_transform_unavailable")
    expect_identical(A$reason, "nonfinite_transform")
  }
})

test_that("formula coefficient transforms expose the sample transformation", {

  formula_result <- JAGS_formula(
    formula = ~ 1 + x * z,
    parameter = "mu",
    data = data.frame(x = c(2, 4, 6), z = c(-1, 1, 3)),
    prior_list = list(
      intercept = prior("point", list(3)),
      x = prior("normal", list(0, 1)),
      z = prior("normal", list(0, 1)),
      `x:z` = prior("normal", list(0, 1))
    ),
    formula_scale = TRUE
  )
  source_names <- .formula_coefficient_source_names(formula_result)
  sampled_names <- setdiff(source_names, "mu_intercept")
  fit <- .formula_coefficient_density_fit(formula_result, sampled_names)
  transform <- JAGS_formula_coefficient_transform(fit, "mu")

  expect_s3_class(transform, "BayesTools_formula_coefficient_transform")
  expect_identical(transform$schema_version, 4L)
  expect_identical(transform$formula_design_version, 7L)
  expect_identical(transform$parameter_map_version, .bt_parameter_map_version)
  expect_identical(transform$source_names, source_names)
  expect_identical(transform$target_names, source_names)
  expect_identical(
    transform$matrix["mu_intercept", ],
    c(mu_intercept = 1, mu_x = -2, mu_z = -0.5,
      mu_x__xXx__z = 1)
  )
  expect_identical(
    transform$matrix["mu_x", ],
    c(mu_intercept = 0, mu_x = 0.5, mu_z = 0,
      mu_x__xXx__z = -0.25)
  )
  expect_identical(
    transform$dependencies$source[
      transform$dependencies$target == "mu_x"
    ],
    c("mu_x", "mu_x__xXx__z")
  )
  expect_identical(
    transform$sources$monitor_status,
    c("structural", "sampled", "sampled", "sampled")
  )
  expect_identical(
    transform$targets$structural_status,
    rep("dependent", 4L)
  )
  # every scaled target is a linear combination of identity sources
  expect_identical(transform$targets$map_type, rep("affine", 4L))
  expect_identical(transform$targets$support, rep(list(c(-Inf, Inf)), 4L))

  samples <- matrix(
    c(0.2, -0.5, 0.75, -1, 2, 0.4),
    nrow = 2,
    byrow = TRUE,
    dimnames = list(NULL, sampled_names)
  )
  source_samples <- cbind(mu_intercept = 3, samples)
  source_samples <- source_samples[, transform$source_names, drop = FALSE]
  expected <- source_samples %*% t(transform$matrix)
  transformed <- BayesTools:::.bt_transform_scale_posterior(
    samples,
    formula_scale = list(mu = formula_result$formula_scale)
  )
  expect_equal(
    transformed[, transform$target_names, drop = FALSE],
    expected,
    tolerance = 1e-14
  )
})

.formula_coefficient_sample_fit <- function(formula_result, samples){

  design <- formula_result$formula_design
  formula_result$formula_scale <- .bt_formula_scale_finalize(formula_result$formula_scale,
    design, prior_list = formula_result$prior_list)
  design$formula_scale <- formula_result$formula_scale
  parameter <- design$parameter
  formula_design <- stats::setNames(list(design), parameter)
  formula_scale <- stats::setNames(
    list(formula_result$formula_scale),
    parameter
  )
  fit <- test_fit_from_chains(coda::mcmc(samples))
  attr(fit, "prior_list") <- formula_result$prior_list
  attr(fit, "formula_scale") <- formula_scale
  attr(fit, "formula_design") <- formula_design
  attr(fit, "parameter_map") <- .bt_build_parameter_map(
    columns = colnames(samples),
    prior_list = formula_result$prior_list,
    formula_design = formula_design,
    formula_scale = formula_scale
  )
  seal_test_projection(.bt_attach_fit_contract(.bt_attach_draw_geometry(fit)))
}

test_that("unscaled fitted chains return a numeric matrix in chain order", {

  columns <- c("theta", "alpha")
  chains <- coda::mcmc.list(
    coda::mcmc(matrix(c(11, 12, 21, 22), nrow = 2L,
                      dimnames = list(NULL, columns))),
    coda::mcmc(matrix(c(31, 32, 41, 42), nrow = 2L,
                      dimnames = list(NULL, columns)))
  )
  fit <- .parameter_catalog_test_fit(
    chains,
    prior_list = list(theta = prior("normal", list(0, 1)),
                      alpha = prior("normal", list(0, 1)))
  )
  original_fit <- serialize(fit, NULL)
  expected <- matrix(c(11, 21, 12, 22, 31, 41, 32, 42),
                     nrow = 4L, byrow = TRUE,
                     dimnames = list(NULL, columns))

  for(formula_scale in list(NULL, list())){
    samples <- transform_scale_samples(fit, formula_scale)
    expect_true(is.matrix(samples))
    expect_true(is.numeric(samples))
    expect_identical(dim(samples), c(4L, 2L))
    expect_identical(colnames(samples), columns)
    expect_identical(samples, expected)
  }
  expect_identical(serialize(fit, NULL), original_fit)
})

test_that("an empty scale overrides fitted scaling for a single chain", {

  formula_result <- JAGS_formula(
    ~ 1 + x, "mu", data.frame(x = c(2, 4, 6)),
    prior_list = list(intercept = prior("normal", list(0, 1)),
                      x = prior("normal", list(0, 1))),
    formula_scale = list(x = TRUE)
  )
  expected <- matrix(c(2, 3, 4, 5), nrow = 2L, byrow = TRUE,
                     dimnames = list(NULL, c("mu_intercept", "mu_x")))
  fit <- .formula_coefficient_sample_fit(formula_result, expected)
  original_fit <- serialize(fit, NULL)

  samples <- transform_scale_samples(fit, formula_scale = list())
  expect_true(is.matrix(samples))
  expect_true(is.numeric(samples))
  expect_identical(dim(samples), c(2L, 2L))
  expect_identical(colnames(samples), c("mu_intercept", "mu_x"))
  expect_identical(samples, expected)
  expect_identical(
    transform_scale_samples(fit),
    matrix(c(-4, 1.5, -6, 2.5), nrow = 2L, byrow = TRUE,
           dimnames = list(NULL, c("mu_intercept", "mu_x")))
  )
  expect_identical(serialize(fit, NULL), original_fit)

  attr(fit, "formula_scale") <- NULL
  unscaled_fit <- serialize(fit, NULL)
  expect_identical(transform_scale_samples(fit), expected)
  expect_identical(serialize(fit, NULL), unscaled_fit)
})

test_that("scale overrides and prediction data are refused with the cause", {

  formula_result <- JAGS_formula(
    ~ 1 + x, "mu", data.frame(x = c(2, 4, 6)),
    prior_list = list(intercept = prior("normal", list(0, 1)),
                      x = prior("normal", list(0, 1))),
    formula_scale = list(x = TRUE)
  )
  samples <- matrix(c(2, 3, 4, 5), nrow = 2L, byrow = TRUE,
                    dimnames = list(NULL, c("mu_intercept", "mu_x")))
  fit <- .formula_coefficient_sample_fit(formula_result, samples)

  # A formula parameter that the fit does not have is an argument error.
  unknown <- tryCatch(
    transform_scale_samples(
      fit, formula_scale = list(sigma = list(sigma_x = list(mean = 0, sd = 1)))
    ),
    error = identity
  )
  expect_false(inherits(unknown, "BayesTools_refit_required"))
  expect_identical(
    conditionMessage(unknown),
    paste0("The 'formula_scale' argument names unknown formula parameter ",
           "'sigma'. The fitted model has the formula parameter 'mu'.")
  )
  # A fit whose declaration carriers disagree still asks for a refit.
  stripped <- fit
  attr(stripped, "formula_design") <- NULL
  expect_error(
    transform_scale_samples(
      stripped, formula_scale = list(mu = list(mu_x = list(mean = 4, sd = 2)))
    ),
    "Formula declaration carriers disagree.",
    fixed = TRUE,
    class = "BayesTools_refit_required"
  )

  # A standardized predictor must be numeric in prediction data.
  expect_identical(
    dim(JAGS_evaluate_formula(fit, parameter = "mu",
                              data = data.frame(x = c(2, 4)))),
    c(2L, 2L)
  )
  expect_error(
    JAGS_evaluate_formula(fit, parameter = "mu", data = data.frame(x = c("a", "b"))),
    "The predictor 'x' was standardized in the fitted model and must be numeric in 'data'.",
    fixed = TRUE
  )
})

test_that("a formula_scale name on a fit without formula parameters is an argument error", {

  # F314 (3): the unknown-parameter check was skipped when the fit had no
  # formula parameter, and the request reported a missing declaration that a
  # refit cannot supply
  formula_result <- JAGS_formula(
    ~ 1 + x, "mu", data.frame(x = c(2, 4, 6)),
    prior_list = list(intercept = prior("normal", list(0, 1)),
                      x = prior("normal", list(0, 1))),
    formula_scale = list(x = TRUE)
  )
  samples <- matrix(c(2, 3, 4, 5), nrow = 2L, byrow = TRUE,
                    dimnames = list(NULL, c("mu_intercept", "mu_x")))
  fit <- .formula_coefficient_sample_fit(formula_result, samples)
  bare <- fit
  attr(bare, "formula_design") <- NULL
  attr(bare, "formula_scale") <- NULL

  scale <- list(mu = list(mu_x = list(mean = 4, sd = 2)))
  unknown <- tryCatch(transform_scale_samples(bare, formula_scale = scale), error = identity)
  expect_s3_class(unknown, "error")
  expect_false(inherits(unknown, "BayesTools_refit_required"))
  expect_identical(
    conditionMessage(unknown),
    paste0("The 'formula_scale' argument names unknown formula parameter 'mu'. ",
           "The fitted model has no formula parameters.")
  )
  two <- tryCatch(
    transform_scale_samples(bare, formula_scale = c(scale, list(sigma = scale$mu))),
    error = identity
  )
  expect_identical(
    conditionMessage(two),
    paste0("The 'formula_scale' argument names unknown formula parameters 'mu', 'sigma'. ",
           "The fitted model has no formula parameters.")
  )
  # a fit with formula parameters keeps its message, and a fit without a
  # supplied formula_scale is unchanged
  expect_identical(
    conditionMessage(tryCatch(
      transform_scale_samples(fit, formula_scale = list(sigma = scale$mu)), error = identity
    )),
    paste0("The 'formula_scale' argument names unknown formula parameter 'sigma'. ",
           "The fitted model has the formula parameter 'mu'.")
  )
  expect_identical(transform_scale_samples(bare), samples)
})

test_that("formula_scale validation names its entries and the evaluation tolerates no rows", {

  # The entry labels are quoted consistently.
  check <- BayesTools:::.check_formula_scale_info
  expect_error(
    check(list(mu = list(mu_x = list(mean = Inf, sd = 1)))),
    "The 'formula_scale[['mu']][['mu_x']][['mean']]' entry must be finite.",
    fixed = TRUE
  )
  expect_error(
    check(list(mu = list(mu_x = list(mean = 1, sd = -1)))),
    "The 'formula_scale[['mu']][['mu_x']][['sd']]' must be higher than 0.",
    fixed = TRUE
  )
  expect_error(
    check(list(mu = list(mu_x = 1))),
    "The 'formula_scale[['mu']][['mu_x']]' argument must be a list.",
    fixed = TRUE
  )

  formula_result <- JAGS_formula(
    ~ 1 + x, "mu", data.frame(x = c(2, 4, 6)),
    prior_list = list(intercept = prior("normal", list(0, 1)),
                      x = prior("normal", list(0, 1))),
    formula_scale = list(x = TRUE)
  )
  samples <- matrix(c(2, 3, 4, 5), nrow = 2L, byrow = TRUE,
                    dimnames = list(NULL, c("mu_intercept", "mu_x")))
  fit <- .formula_coefficient_sample_fit(formula_result, samples)

  # Zero rows of prediction data give an empty matrix without a warning.
  expect_silent(empty <- JAGS_evaluate_formula(
    fit, parameter = "mu", data = data.frame(x = numeric())
  ))
  expect_identical(dim(empty), c(0L, 2L))

  # A refusal of a scale without a design names the scale's formula parameter.
  scale <- formula_result$formula_scale
  spec <- attr(scale, "unscale_design", exact = TRUE)
  spec$schema_version <- 0L
  attr(scale, "unscale_design") <- spec
  expect_error(
    JAGS_formula_scale_finalize(scale),
    "Formula-scale design metadata for parameter 'mu' are malformed.",
    fixed = TRUE
  )
})

test_that("the original-scale check refuses designs with too many factor-level combinations", {

  set.seed(1)
  n <- 60L
  data <- data.frame(x = stats::rnorm(n))
  priors <- list(intercept = prior("normal", list(0, 1)),
                 x = prior("normal", list(0, 1)))
  for(i in 1:4){
    data[[paste0("f", i)]] <- factor(sample(n))
    priors[[paste0("f", i)]] <- prior_factor("normal", list(0, 1),
                                             contrast = "treatment")
  }
  formula_result <- JAGS_formula(~ x + f1 + f2 + f3 + f4, "mu", data, priors,
                                 formula_scale = list(x = TRUE))
  fit <- .formula_coefficient_density_fit(
    formula_result, .formula_coefficient_source_names(formula_result)
  )
  expect_error(
    JAGS_formula_coefficient_transform(fit, "mu"),
    paste0("Cannot verify the original-scale coefficient transformation for ",
           "formula parameter 'mu' because its design has too many ",
           "factor-level combinations."),
    fixed = TRUE
  )
})

.formula_coefficient_design_matrix <- function(formula_result){

  data_names <- names(formula_result$data)[
    startsWith(names(formula_result$data), "mu_data_")
  ]
  cbind(1, do.call(cbind, lapply(formula_result$data[data_names], as.matrix)))
}

test_that("formula coefficient transforms follow the fitted design for nested slopes", {

  # With R coding, ~ f/x fits one slope per level (full indicator coding of
  # f:x) next to a treatment-coded f, so f:x column k is not coded like f
  # column k.
  data <- data.frame(
    x = c(1, 3, 7, 2, 6, 11, 4, 5, 9),
    f = factor(rep(c("A", "B", "C"), each = 3L), levels = c("A", "B", "C"))
  )
  prior_list <- list(
    intercept = prior("normal", list(0, 1)),
    f = prior_factor("normal", list(0, 1), contrast = "treatment"),
    "f:x" = prior_factor("normal", list(0, 1), contrast = "treatment")
  )
  scaled <- JAGS_formula(R_coded(~ f/x), "mu", data, prior_list,
                         formula_scale = list(x = TRUE))
  original <- JAGS_formula(R_coded(~ f/x), "mu", data, prior_list)
  source_names <- .formula_coefficient_source_names(scaled)
  expect_identical(
    source_names,
    c("mu_intercept", "mu_f[1]", "mu_f[2]",
      "mu_f__xXx__x[1]", "mu_f__xXx__x[2]", "mu_f__xXx__x[3]")
  )
  fit <- .formula_coefficient_density_fit(scaled, source_names)
  transform <- JAGS_formula_coefficient_transform(fit, "mu")

  # Analytic map: a_A = b0 - g_A m / s, (f=B) = b_B - (g_B - g_A) m / s,
  # (f=C) = b_C - (g_C - g_A) m / s, slopes g_k / s.
  m <- mean(data$x)
  s <- stats::sd(data$x)
  expected <- matrix(0, 6L, 6L, dimnames = list(source_names, source_names))
  expected["mu_intercept", c("mu_intercept", "mu_f__xXx__x[1]")] <- c(1, -m / s)
  expected["mu_f[1]", c("mu_f[1]", "mu_f__xXx__x[1]", "mu_f__xXx__x[2]")] <-
    c(1, m / s, -m / s)
  expected["mu_f[2]", c("mu_f[2]", "mu_f__xXx__x[1]", "mu_f__xXx__x[3]")] <-
    c(1, m / s, -m / s)
  for(k in 1:3){
    slope <- paste0("mu_f__xXx__x[", k, "]")
    expected[slope, slope] <- 1 / s
  }
  expect_equal(transform$matrix, expected, tolerance = 1e-12)
  expect_identical(transform$matrix != 0, expected != 0)

  # The fitted linear predictor is reproduced on the original scale; the
  # name-paired map of the review scenario missed it by more than 2.
  coefficients <- rbind(
    c(0.3, -0.7, 1.1, 0.25, -0.4, 0.9),
    c(-1.2, 0.5, 0.2, -0.6, 0.35, 0.15)
  )
  colnames(coefficients) <- source_names
  expect_equal(
    .formula_coefficient_design_matrix(original) %*%
      (transform$matrix %*% t(coefficients)),
    .formula_coefficient_design_matrix(scaled) %*% t(coefficients),
    tolerance = 1e-12
  )

  # Posterior transformation of a fitted object uses the same design map.
  sample_fit <- .formula_coefficient_sample_fit(scaled, coefficients)
  expect_equal(
    transform_scale_samples(sample_fit)[, source_names],
    coefficients %*% t(transform$matrix),
    tolerance = 1e-12
  )

  # Matrices of posterior samples and fits without the BayesTools fit class
  # are not transformed without the fitted design.
  not_fit_message <- paste0(
    "'fit' must be a model fitted with JAGS_fit(); matrices of posterior ",
    "samples and other fit objects are not supported."
  )
  expect_error(
    transform_scale_samples(coefficients, list(mu = scaled$formula_scale)),
    not_fit_message,
    fixed = TRUE
  )
  plain_fit <- coda::mcmc(coefficients)
  attr(plain_fit, "formula_scale") <- list(mu = scaled$formula_scale)
  expect_error(transform_scale_samples(plain_fit), not_fit_message, fixed = TRUE)
})

test_that("JAGS_formula formula-scale metadata carry the fitted design", {

  data <- data.frame(
    x = c(1, 3, 7, 2, 6, 11, 4, 5, 9),
    f = factor(rep(c("A", "B", "C"), each = 3L), levels = c("A", "B", "C"))
  )
  prior_list <- list(
    intercept = prior("normal", list(0, 1)),
    f = prior_factor("normal", list(0, 1), contrast = "treatment"),
    "f:x" = prior_factor("normal", list(0, 1), contrast = "treatment")
  )
  scaled <- JAGS_formula(R_coded(~ f/x), "mu", data, prior_list,
                         formula_scale = list(x = TRUE))
  original <- JAGS_formula(R_coded(~ f/x), "mu", data, prior_list)
  expect_false(is.null(attr(scaled$formula_scale, "unscale_design")))
  # the design keeps its fitted formula-scale copy (compared on bridge rebuilds)
  expect_identical(attr(scaled$formula_design$formula_scale, "unscale_design"),
    attr(scaled$formula_scale, "unscale_design"))
  expect_length(original$formula_scale, 0L)
  expect_identical(attr(original$formula_scale, "unscale_design")$owner_scope, "compiler")

  # formula-scale-only consumers: a posterior matrix and the stored metadata
  source_names <- .formula_coefficient_source_names(scaled)
  coefficients <- rbind(
    c(0.3, -0.7, 1.1, 0.25, -0.4, 0.9),
    c(-1.2, 0.5, 0.2, -0.6, 0.35, 0.15)
  )
  colnames(coefficients) <- source_names
  transformed <- BayesTools:::.bt_transform_scale_posterior(
    coefficients,
    formula_scale = list(mu = scaled$formula_scale)
  )
  expect_equal(
    .formula_coefficient_design_matrix(original) %*% t(transformed[, source_names]),
    .formula_coefficient_design_matrix(scaled) %*% t(coefficients),
    tolerance = 1e-12
  )

  # Formula-scale metadata without the fitted design are refused: pairing
  # coefficient names would miss the contributions of the level slopes.
  legacy_scale <- scaled$formula_scale
  attr(legacy_scale, "unscale_design") <- NULL
  error <- tryCatch(
    BayesTools:::.bt_transform_scale_posterior(coefficients, formula_scale = list(mu = legacy_scale)),
    error = identity
  )
  expect_s3_class(error, "BayesTools_formula_transform_unavailable")
  expect_identical(error$reason, "missing_fitted_design")
})

test_that("design-derived unscaling keeps the coding of logical predictors", {

  # Unstandardized logical predictors are indicator-coded ('lgTRUE'); the
  # synthetic verification design must reproduce that coding. Standardized
  # logical predictors are numeric in the fitted design.
  data <- data.frame(
    x = c(1, 3, 7, 2, 6, 11, 4, 5, 9, 8),
    lg = rep(c(TRUE, FALSE), 5L)
  )
  normal <- prior("normal", list(0, 1))
  prior_list <- list(intercept = normal, x = normal, lg = normal, "x:lg" = normal)
  coefficients <- rbind(
    c(0.3, -0.7, 1.1, 0.25),
    c(-1.2, 0.5, 0.2, -0.6)
  )

  for(formula_scale in list(list(x = TRUE), TRUE)){
    scaled <- JAGS_formula(~ x * lg, "mu", data, prior_list,
                           formula_scale = formula_scale)
    original <- JAGS_formula(~ x * lg, "mu", data, prior_list)
    source_names <- .formula_coefficient_source_names(scaled)
    colnames(coefficients) <- source_names
    transformed <- BayesTools:::.bt_transform_scale_posterior(
      coefficients,
      formula_scale = list(mu = scaled$formula_scale)
    )
    expect_equal(
      .formula_coefficient_design_matrix(original) %*% t(transformed[, source_names]),
      .formula_coefficient_design_matrix(scaled) %*% t(coefficients),
      tolerance = 1e-12
    )
    transform <- JAGS_formula_coefficient_transform(
      .formula_coefficient_density_fit(scaled, source_names),
      "mu"
    )
    expect_equal(
      transform$matrix,
      .build_unscale_matrix_by_names(
        source_names, scaled$formula_scale, "mu"
      ),
      tolerance = 1e-14
    )
  }
})

test_that("formula coefficient transforms refuse terms whose centering is not representable", {

  data <- data.frame(
    x = c(1, 3, 7, 2, 6, 11, 4, 5, 9),
    f = factor(rep(c("A", "B", "C"), each = 3L), levels = c("A", "B", "C")),
    d = c(0, 1, 0, 1, 1, 0, 0, 1, 1)
  )
  cases <- list(
    list(
      formula = ~ x + x:f,
      prior_list = list(
        intercept = prior("normal", list(0, 1)),
        x = prior("normal", list(0, 1)),
        "x:f" = prior_factor("normal", list(0, 1), contrast = "treatment")
      ),
      term = "x:f"
    ),
    list(
      formula = ~ x + x:d,
      prior_list = list(
        intercept = prior("normal", list(0, 1)),
        x = prior("normal", list(0, 1)),
        "x:d" = prior("normal", list(0, 1))
      ),
      term = "x:d"
    )
  )

  for(case in cases){
    formula_result <- JAGS_formula(
      case$formula, "mu", data, case$prior_list,
      formula_scale = list(x = TRUE)
    )
    source_names <- .formula_coefficient_source_names(formula_result)
    fit <- .formula_coefficient_density_fit(formula_result, source_names)
    error <- tryCatch(JAGS_formula_coefficient_transform(fit, "mu"),
                      error = identity)
    expect_s3_class(error, "BayesTools_formula_transform_unavailable")
    expect_identical(error$reason, "original_scale_not_representable")
    expect_identical(error$terms, case$term)
    expect_match(conditionMessage(error), case$term, fixed = TRUE)
    expect_match(conditionMessage(error), "does not contain", fixed = TRUE)

    samples <- matrix(
      c(0.5, 0.2, -0.3, 0.4, 1, -0.2, 0.1, 0.3)[seq_len(2L * length(source_names))],
      nrow = 2L,
      dimnames = list(NULL, source_names)
    )
    sample_fit <- .formula_coefficient_sample_fit(formula_result, samples)
    expect_error(
      transform_scale_samples(sample_fit),
      "does not contain"
    )
  }
})

test_that("design-derived unscaling accepts exact maps under extreme centering", {

  # Centering products up to (m / s)^3 ~ 2e8: the exact name-paired map
  # reproduces the standardized design only to ~1e-7 in floating point, which
  # an absolute 1e-8 bound would reject as "not representable".
  offsets <- c(-0.9, -0.5, -0.2, 0, 0.1, 0.3, 0.6, 1.0, -0.7, 0.4, -0.1, 0.8)
  data <- data.frame(
    year = 2010 + 0.5 * offsets,
    x = 100 + rev(offsets),
    z = 100 + offsets[c(4:12, 1:3)]
  )
  normal <- prior("normal", list(0, 1))
  scale <- list(year = TRUE, x = TRUE, z = TRUE)
  full_priors <- list(
    intercept = normal, year = normal, x = normal, z = normal,
    "year:x" = normal, "year:z" = normal, "x:z" = normal, "year:x:z" = normal
  )
  formula_result <- JAGS_formula(~ year * x * z, "mu", data, full_priors,
                                 formula_scale = scale)
  source_names <- .formula_coefficient_source_names(formula_result)
  fit <- .formula_coefficient_density_fit(formula_result, source_names)
  transform <- JAGS_formula_coefficient_transform(fit, "mu")

  expect_identical(
    transform$matrix,
    .build_unscale_matrix_by_names(
      source_names, formula_result$formula_scale, "mu"
    )
  )
  original <- JAGS_formula(~ year * x * z, "mu", data, full_priors)
  coefficients <- c(0.3, -0.7, 1.1, 0.25, -0.4, 0.9, 0.2, -0.15)
  # absolute error of X_o (A b): about eps * |X_o| |A| |b| < 1e-6 here
  expect_equal(
    .formula_coefficient_design_matrix(original) %*%
      (transform$matrix %*% coefficients),
    .formula_coefficient_design_matrix(formula_result) %*% coefficients,
    tolerance = 1e-6
  )

  # Categorical recoding (nested slopes, m / s ~ 7000) stays exact and keeps
  # its structural zeros.
  nested_data <- data.frame(
    x = 2010 + 0.5 * offsets[1:9],
    f = factor(rep(c("A", "B", "C"), each = 3L), levels = c("A", "B", "C"))
  )
  nested_priors <- list(
    intercept = normal,
    f = prior_factor("normal", list(0, 1), contrast = "treatment"),
    "f:x" = prior_factor("normal", list(0, 1), contrast = "treatment")
  )
  nested <- JAGS_formula(R_coded(~ f/x), "mu", nested_data, nested_priors,
                         formula_scale = list(x = TRUE))
  nested_names <- .formula_coefficient_source_names(nested)
  nested_transform <- JAGS_formula_coefficient_transform(
    .formula_coefficient_density_fit(nested, nested_names),
    "mu"
  )
  m <- mean(nested_data$x)
  s <- stats::sd(nested_data$x)
  expected <- matrix(0, 6L, 6L, dimnames = list(nested_names, nested_names))
  expected["mu_intercept", c("mu_intercept", "mu_f__xXx__x[1]")] <- c(1, -m / s)
  expected["mu_f[1]", c("mu_f[1]", "mu_f__xXx__x[1]", "mu_f__xXx__x[2]")] <-
    c(1, m / s, -m / s)
  expected["mu_f[2]", c("mu_f[2]", "mu_f__xXx__x[1]", "mu_f__xXx__x[3]")] <-
    c(1, m / s, -m / s)
  for(k in 1:3){
    slope <- paste0("mu_f__xXx__x[", k, "]")
    expected[slope, slope] <- 1 / s
  }
  expect_equal(nested_transform$matrix, expected, tolerance = 1e-10)
  expect_identical(nested_transform$matrix != 0, expected != 0)

  # Omitting x:z, which centering year in year:x:z induces, stays rejected
  # at the same scaling.
  reduced_priors <- full_priors[names(full_priors) != "x:z"]
  reduced <- JAGS_formula(~ year * x * z - x:z, "mu", data, reduced_priors,
                          formula_scale = scale)
  reduced_fit <- .formula_coefficient_density_fit(
    reduced,
    .formula_coefficient_source_names(reduced)
  )
  error <- tryCatch(JAGS_formula_coefficient_transform(reduced_fit, "mu"),
                    error = identity)
  expect_s3_class(error, "BayesTools_formula_transform_unavailable")
  expect_identical(error$reason, "original_scale_not_representable")
  expect_identical(error$terms, "year:x:z")
})

test_that("design-derived unscaling applies only to fitted coefficient coordinates", {

  data <- data.frame(
    x = c(1, 3, 7, 2, 6, 11, 4, 5, 9),
    f = factor(rep(c("a", "b", "c"), 3L), levels = c("a", "b", "c"))
  )
  formula_result <- JAGS_formula(
    ~ x * f, "mu", data,
    list(
      intercept = prior("normal", list(0, 1)),
      x = prior("normal", list(0, 1)),
      f = prior_factor("normal", list(0, 1), contrast = "treatment"),
      "x:f" = prior_factor("normal", list(0, 1), contrast = "treatment")
    ),
    formula_scale = list(x = TRUE)
  )
  with_design <- list(mu = formula_result$formula_scale)
  expect_false(is.null(attr(with_design$mu, "unscale_design")))
  without_design <- with_design
  attr(without_design$mu, "unscale_design") <- NULL

  # Level-wise summaries (one column per level, or level-labelled columns)
  # are not the fitted coefficient vector: their names are never paired with
  # the design, and callers map such columns to their fitted coordinates.
  level_columns <- list(
    matrix(c(0, 0.4, -0.2, 0, 0.1, 0.3), nrow = 2, byrow = TRUE,
           dimnames = list(NULL, paste0("mu_x__xXx__f[", 1:3, "]"))),
    cbind(`mu_f[b]` = c(0.5, 1), `mu_f[c]` = c(-1, 0.2),
          `mu_x__xXx__f[b]` = c(0.3, 0.1), `mu_x__xXx__f[c]` = c(-0.4, 0.2))
  )
  for(samples in level_columns){
    expect_error(
      BayesTools:::.bt_transform_scale_posterior(samples, formula_scale = with_design),
      "not the fitted coefficient coordinates"
    )
  }

  # The fitted coefficient coordinates use the verified design map, which
  # equals the name-paired map for this crossed formula; without the design
  # the coefficients are not transformed.
  source_names <- .formula_coefficient_source_names(formula_result)
  coefficients <- matrix(
    c(1, 0.5, 0.2, -0.3, 0.4, -0.1),
    nrow = 1,
    dimnames = list(NULL, source_names)
  )
  expect_equal(
    BayesTools:::.bt_transform_scale_posterior(coefficients, formula_scale = with_design),
    coefficients %*% t(BayesTools:::.build_unscale_matrix_by_names(
      source_names, without_design$mu, "mu"
    )),
    tolerance = 1e-14
  )
  expect_error(
    BayesTools:::.bt_transform_scale_posterior(coefficients, formula_scale = without_design),
    class = "BayesTools_formula_transform_unavailable"
  )
})

test_that("formula prior densities of raw coefficients ignore their multiply_by", {

  # As in fixture fit_complex_mixed: the monitored mu_x node is the raw
  # coefficient with a spike-and-slab N(0, 1) x Spike(0.5) prior; 'sigma'
  # multiplies only its linear-predictor contribution.
  x_prior <- prior_spike_and_slab(prior("normal", list(0, 1), prior_weights = 1))
  attr(x_prior, "multiply_by") <- "sigma"
  formula_result <- JAGS_formula(
    formula = ~ 1 + x,
    parameter = "mu",
    data = data.frame(x = c(-1, 0.5, 2)),
    prior_list = list(
      intercept = prior("normal", list(0, 1)),
      x = x_prior
    )
  )
  expect_identical(attr(formula_result$prior_list$mu_x, "multiply_by"), "sigma")
  source_names <- .formula_coefficient_source_names(formula_result)
  fit <- .formula_coefficient_density_fit(formula_result, source_names)
  attr(fit, "prior_list") <- c(
    attr(fit, "prior_list"),
    list(sigma = prior("lognormal", list(0, 1)))
  )

  density <- JAGS_formula_prior_density(fit, parameter = "mu", target = "mu_x")
  continuous <- density$density
  expect_equal(continuous$mass, 0.5, tolerance = 1e-12)
  expect_equal(continuous$mass * max(continuous$y), 0.5 * stats::dnorm(0),
               tolerance = 1e-3)
  expect_lt(max(abs(continuous$x)), 10)

  ordinate <- prior_density_ordinate(density, 1)
  expect_identical(ordinate$behavior, "regular")
  expect_true(ordinate$exact)
  expect_equal(ordinate$log_density, log(0.5) + stats::dnorm(1, log = TRUE),
               tolerance = 1e-12)
  null_ordinate <- prior_density_ordinate(density, 0)
  expect_identical(null_ordinate$behavior, "point_mass")
  expect_equal(null_ordinate$point_mass, 0.5, tolerance = 1e-12)

  # A supplied (e.g., conditional or model-mixture) context is treated alike.
  context <- .prior_density_build_context(
    prior_list = attr(fit, "prior_list"),
    column_names = c(source_names, "sigma")
  )
  supplied <- JAGS_formula_prior_density(
    fit, parameter = "mu", target = "mu_x", context = context
  )
  expect_equal(
    prior_density_ordinate(supplied, 1)$log_density,
    log(0.5) + stats::dnorm(1, log = TRUE),
    tolerance = 1e-12
  )
})

test_that("formula coefficient transforms require current linked schemas", {

  formula_result <- JAGS_formula(
    formula = ~ 1 + x,
    parameter = "mu",
    data = data.frame(x = c(-1, 0, 1)),
    prior_list = list(
      intercept = prior("normal", list(0, 1)),
      x = prior("normal", list(0, 1))
    )
  )
  source_names <- .formula_coefficient_source_names(formula_result)
  fit <- .formula_coefficient_density_fit(formula_result, source_names)
  transform <- JAGS_formula_coefficient_transform(fit, "mu")
  # unscaled targets are their own sources
  expect_identical(transform$targets$map_type, c("identity", "identity"))
  expect_identical(transform$targets$support, list(c(-Inf, Inf), c(-Inf, Inf)))
  schema <- JAGS_formula_coefficient_transform_schema()
  expect_match(schema$description[schema$field == "targets"], "map type", fixed = TRUE)
  # a log source without an exp output is not a supported map
  expect_identical(
    BayesTools:::.bt_formula_coefficient_map_type(
      weights = c(mu_intercept = 1, mu_x = -2), target = "mu_intercept",
      source_transforms = c("log", "identity"), output_transform = "identity"
    ),
    "unsupported"
  )

  stale_design <- transform
  stale_design$formula_design_version <-
    stale_design$formula_design_version - 1L
  expect_error(
    BayesTools:::.bt_validate_formula_coefficient_transform(stale_design),
    "missing or unsupported"
  )
  stale_transform <- transform
  stale_transform$schema_version <- 3L
  expect_error(BayesTools:::.bt_validate_formula_coefficient_transform(stale_transform),
    "missing or unsupported")

  for(version in c(22:25, .bt_parameter_map_version + 1L)){
    stale_map <- transform
    stale_map$parameter_map_version <- version
    expect_error(BayesTools:::.bt_validate_formula_coefficient_transform(stale_map),
                 "missing or unsupported", class = "BayesTools_refit_required")
  }
})

test_that("formula coefficient transforms exclude random-effect priors", {

  data <- data.frame(
    x = c(-1, 0, 1, -1, 0, 1),
    id = factor(rep(c("a", "b"), each = 3L))
  )
  compile_policies <- list(
    sampled = NULL,
    marginalized = random_effects_compile(marginalized = "block")
  )

  for(policy in compile_policies){
    formula_result <- JAGS_formula(
      formula = ~ 1 + x +
        random(1 | id, name = "block", covariance = "diag"),
      parameter = "mu",
      data = data,
      prior_list = list(
        intercept = prior("normal", list(0, 1)),
        x = prior("normal", list(0, 1))
      ),
      formula_scale = TRUE,
      prior_random = prior_random(
        block = random_block(sd = prior("gamma", list(2, 2)))
      ),
      random_effects_compile = policy
    )
    all_prior_coordinates <- .formula_coefficient_source_names(formula_result)
    expect_true(any(grepl("__xREx__", all_prior_coordinates, fixed = TRUE)))
    fit <- .formula_coefficient_density_fit(
      formula_result,
      all_prior_coordinates
    )

    transform <- JAGS_formula_coefficient_transform(fit, "mu")
    expect_identical(
      transform$source_names,
      c("mu_intercept", "mu_x")
    )
    expect_false(any(grepl("__xREx__", transform$source_names, fixed = TRUE)))

    density <- JAGS_formula_prior_density(
      fit,
      parameter = "mu",
      target = "mu_x"
    )
    ordinate <- prior_density_ordinate(density, 0)
    expect_identical(ordinate$behavior, "regular")
    expect_equal(
      ordinate$log_density,
      stats::dnorm(
        0,
        sd = abs(transform$matrix["mu_x", "mu_x"]),
        log = TRUE
      ),
      tolerance = 1e-12
    )
  }
})

test_that("formula prior density names a single fixed source", {

  formula_result <- JAGS_formula(
    formula = ~ 1 + random(1 | id, name = "block", covariance = "diag"),
    parameter = "mu",
    data = data.frame(id = factor(c("a", "a", "b", "b"))),
    prior_list = list(
      intercept = prior("normal", list(0, 2))
    ),
    prior_random = prior_random(
      block = random_block(sd = prior("gamma", list(2, 2)))
    )
  )
  all_prior_coordinates <- .formula_coefficient_source_names(formula_result)
  fit <- .formula_coefficient_density_fit(
    formula_result,
    all_prior_coordinates
  )

  density <- JAGS_formula_prior_density(
    fit,
    parameter = "mu",
    target = "mu_intercept"
  )
  ordinate <- prior_density_ordinate(density, 0)
  expect_identical(ordinate$behavior, "regular")
  expect_equal(
    ordinate$log_density,
    stats::dnorm(0, sd = 2, log = TRUE),
    tolerance = 1e-12
  )
})

test_that("formula prior densities distinguish structural and dependent targets", {

  continuous_result <- JAGS_formula(
    formula = ~ 1 + x,
    parameter = "mu",
    data = data.frame(x = c(2, 4, 6)),
    prior_list = list(
      intercept = prior("point", list(3)),
      x = prior("normal", list(0, 1))
    ),
    formula_scale = TRUE
  )
  continuous_fit <- .formula_coefficient_density_fit(
    continuous_result,
    "mu_x"
  )
  continuous_transform <- JAGS_formula_coefficient_transform(
    continuous_fit,
    "mu"
  )
  expect_identical(
    continuous_transform$targets$structural_status,
    c("dependent", "dependent")
  )

  continuous_density <- JAGS_formula_prior_density(
    continuous_fit,
    parameter = "mu",
    target = "mu_intercept"
  )
  continuous_ordinate <- prior_density_ordinate(continuous_density, 3)
  expect_identical(continuous_ordinate$behavior, "regular")
  expect_identical(continuous_ordinate$method, "scalar_affine")
  expect_true(continuous_ordinate$exact)
  expect_equal(
    continuous_ordinate$log_density,
    stats::dnorm(3, mean = 3, sd = 2, log = TRUE),
    tolerance = 1e-12
  )

  fixed_result <- JAGS_formula(
    formula = ~ 1 + x,
    parameter = "mu",
    data = data.frame(x = c(2, 4, 6)),
    prior_list = list(
      intercept = prior("point", list(3)),
      x = prior("point", list(0.5))
    ),
    formula_scale = TRUE
  )
  fixed_fit <- .formula_coefficient_density_fit(
    fixed_result,
    character()
  )
  fixed_transform <- JAGS_formula_coefficient_transform(fixed_fit, "mu")
  expect_identical(
    fixed_transform$targets$structural_status,
    c("structural", "structural")
  )
  expect_identical(fixed_transform$targets$fixed_value, c(2, 0.25))

  fixed_density <- JAGS_formula_prior_density(
    fixed_fit,
    parameter = "mu",
    target = "mu_intercept"
  )
  fixed_ordinate <- prior_density_ordinate(fixed_density, 2)
  expect_identical(fixed_ordinate$behavior, "point_mass")
  expect_identical(fixed_ordinate$point_mass, 1)
  expect_true(fixed_ordinate$exact)
})

test_that("log-intercept formula densities apply source and output Jacobians", {

  log_formula <- ~ 1 + x
  attr(log_formula, "log(intercept)") <- TRUE
  formula_result <- JAGS_formula(
    formula = log_formula,
    parameter = "mu",
    data = data.frame(x = c(2, 4, 6)),
    prior_list = list(
      intercept = prior("point", list(2)),
      x = prior("normal", list(0, 1))
    ),
    formula_scale = TRUE
  )
  fit <- .formula_coefficient_density_fit(formula_result, "mu_x")
  transform <- JAGS_formula_coefficient_transform(fit, "mu")

  expect_identical(
    transform$source_transforms,
    c(mu_intercept = "log", mu_x = "identity")
  )
  expect_identical(
    transform$output_transforms,
    c(mu_intercept = "exp", mu_x = "identity")
  )
  # exp(log intercept - slope * mean / sd) and slope / sd
  expect_identical(transform$targets$map_type, c("exp_affine", "affine"))
  expect_identical(transform$targets$support, list(c(0, Inf), c(-Inf, Inf)))

  density <- JAGS_formula_prior_density(
    fit,
    parameter = "mu",
    target = "mu_intercept"
  )
  ordinate <- prior_density_ordinate(density, 1)
  expect_identical(ordinate$behavior, "regular")
  expect_identical(ordinate$method, "named_transform")
  expect_true(ordinate$exact)
  expect_equal(
    ordinate$log_density,
    stats::dlnorm(1, meanlog = log(2), sdlog = 2, log = TRUE),
    tolerance = 1e-12
  )
})

test_that("unscaled log-intercepts retain their positive-scale transform", {

  log_formula <- ~ 1
  attr(log_formula, "log(intercept)") <- TRUE
  formula_result <- JAGS_formula(
    formula = log_formula,
    parameter = "log_tau",
    data = data.frame(row = seq_len(3L)),
    prior_list = list(
      intercept = prior("gamma", list(2, 2))
    ),
    formula_scale = TRUE
  )
  expect_length(formula_result$formula_scale, 0L)
  expect_true(formula_result$formula_design$log_intercept)

  fit <- .formula_coefficient_density_fit(
    formula_result,
    "log_tau_intercept"
  )
  transform <- JAGS_formula_coefficient_transform(fit, "log_tau")

  expect_identical(
    transform$source_transforms,
    c(log_tau_intercept = "log")
  )
  expect_identical(
    transform$output_transforms,
    c(log_tau_intercept = "exp")
  )
  expect_identical(
    transform$matrix,
    matrix(
      1,
      nrow = 1L,
      dimnames = list("log_tau_intercept", "log_tau_intercept")
    )
  )
  # exp(log(s)) is the positive source itself
  expect_identical(transform$targets$map_type, "identity")
  expect_identical(transform$targets$support, list(c(0, Inf)))

  positive_draws <- matrix(
    c(0.25, 1, 4),
    ncol = 1L,
    dimnames = list(NULL, "log_tau_intercept")
  )
  expect_equal(
    .bt_apply_formula_coefficient_transform(positive_draws, transform),
    positive_draws,
    tolerance = 1e-14
  )

  density <- JAGS_formula_prior_density(
    fit,
    parameter = "log_tau",
    target = "log_tau_intercept"
  )
  ordinate <- prior_density_ordinate(density, 1.5)
  expect_identical(ordinate$behavior, "regular")
  expect_identical(ordinate$method, "named_transform")
  expect_true(ordinate$exact)
  expect_equal(
    ordinate$log_density,
    stats::dgamma(1.5, shape = 2, rate = 2, log = TRUE),
    tolerance = 1e-12
  )
})

test_that("formula prior densities preserve model-mixture atoms and fail closed", {

  formula_result <- JAGS_formula(
    formula = ~ 1 + x,
    parameter = "mu",
    data = data.frame(x = c(2, 4, 6)),
    prior_list = list(
      intercept = prior("point", list(0)),
      x = prior("normal", list(0, 1))
    ),
    formula_scale = TRUE
  )
  fit <- .formula_coefficient_density_fit(formula_result, "mu_x")
  mixture_context <- .prior_density_model_mixture_context(
    prior_list = list(
      mu_intercept = list(
        prior("point", list(0), prior_weights = 1),
        prior("point", list(0), prior_weights = 3)
      ),
      mu_x = list(
        prior("point", list(0), prior_weights = 1),
        prior("normal", list(0, 1), prior_weights = 3)
      )
    ),
    column_names = c("mu_intercept", "mu_x"),
    n_grid = 128
  )
  density <- JAGS_formula_prior_density(
    fit,
    parameter = "mu",
    target = "mu_intercept",
    context = mixture_context
  )
  ordinate <- prior_density_ordinate(density, 0)
  expect_identical(ordinate$behavior, "point_mass")
  expect_equal(ordinate$point_mass, 0.25)
  expect_equal(
    ordinate$log_density,
    log(0.75) + stats::dnorm(0, sd = 2, log = TRUE),
    tolerance = 1e-12
  )

  incomplete_context <- .prior_density_context(
    prior_list = list(mu_intercept = prior("point", list(0))),
    column_names = "mu_intercept"
  )
  missing_error <- tryCatch(
    JAGS_formula_prior_density(
      fit,
      parameter = "mu",
      target = "mu_intercept",
      context = incomplete_context
    ),
    error = identity
  )
  expect_s3_class(
    missing_error,
    "BayesTools_formula_prior_density_unavailable"
  )
  expect_identical(missing_error$reason, "missing_source_coordinates")
  expect_identical(missing_error$missing, "mu_x")

  unknown_error <- tryCatch(
    JAGS_formula_prior_density(fit, "mu", "unknown"),
    error = identity
  )
  expect_s3_class(
    unknown_error,
    "BayesTools_formula_prior_density_unavailable"
  )
  expect_identical(unknown_error$reason, "unknown_target")

  stale <- JAGS_formula_coefficient_transform(fit, "mu")
  stale$schema_version <- 0L
  expect_error(
    .bt_validate_formula_coefficient_transform(stale),
    "missing or unsupported"
  )
})

test_that("missing formula parameters retain typed transform unavailability on every density route", {
  # Compiler-produced contract-bearing helper fit; no live JAGS fitting.
  formula_result <- JAGS_formula(
    ~ 1 + x, "mu", data.frame(x = c(1, 2, 3)),
    list(intercept = prior("normal", list(0, 1)),
         x = prior("normal", list(0, 1)))
  )
  fit <- .formula_coefficient_density_fit(
    formula_result, .formula_coefficient_source_names(formula_result)
  )
  routes <- list(
    function(fit) JAGS_formula_coefficient_transform(fit, "sigma"),
    function(fit) JAGS_formula_prior_density(fit, "sigma", target = "sigma_intercept"),
    function(fit) JAGS_formula_prior_density(fit, "sigma", weights = c(sigma_intercept = 1))
  )
  null_design_fit <- fit
  attr(null_design_fit, "formula_design") <- c(JAGS_formula_design(fit), list(sigma = NULL))
  for(current_fit in list(fit, null_design_fit)){
    for(route in routes){
      error <- tryCatch(route(current_fit), error = identity)
      expect_identical(class(error),
        c("BayesTools_formula_transform_unavailable", "error", "condition"))
      expect_identical(error$parameter, "sigma")
      expect_identical(error$reason, "missing_formula_design")
      expect_null(error$call)
      expect_identical(conditionMessage(error),
        "Formula design for parameter 'sigma' is unavailable.")
    }
  }
  expect_s3_class(JAGS_formula_coefficient_transform(fit, "mu"),
                  "BayesTools_formula_coefficient_transform")
  scalar <- JAGS_formula_prior_density(fit, "mu", target = "mu_x")
  weighted <- JAGS_formula_prior_density(fit, "mu", weights = c(mu_x = 1))
  expect_equal(prior_density_ordinate(scalar, .3)$log_density,
               stats::dnorm(.3, log = TRUE), tolerance = 1e-12)
  expect_equal(prior_density_ordinate(weighted, .3)$log_density,
               prior_density_ordinate(scalar, .3)$log_density, tolerance = 1e-12)
  unknown <- tryCatch(JAGS_formula_prior_density(fit, "mu", target = "unknown"),
                     error = identity)
  expect_s3_class(unknown, "BayesTools_formula_prior_density_unavailable")
  expect_identical(unknown$reason, "unknown_target")
  stale_fit <- fit
  attr(stale_fit, "fit_contract") <- NULL
  expect_error(JAGS_formula_coefficient_transform(stale_fit, "sigma"),
               class = "BayesTools_refit_required")
  expect_error(JAGS_formula_prior_density(fit, "sigma", target = character()),
               "'target'")
  expect_error(JAGS_formula_prior_density(fit, "sigma", weights = 1),
               "'weights' must be a named numeric vector of finite target weights.",
               fixed = TRUE)
})

test_that("formula prior densities of weighted target combinations use the combined source weights", {

  data <- data.frame(x = c(2, 4, 6, 9))
  formula_result <- JAGS_formula(
    formula = ~ 1 + x,
    parameter = "mu",
    data = data,
    prior_list = list(
      intercept = prior("normal", list(0, 1)),
      x = prior("normal", list(0, 1))
    ),
    formula_scale = TRUE
  )
  fit <- .formula_coefficient_density_fit(
    formula_result,
    .formula_coefficient_source_names(formula_result)
  )
  # the original intercept is b0 = beta0 - beta1 m / s and the slope
  # b1 = beta1 / s, so b0 + 2 b1 = beta0 + beta1 (2 - m) / s is normal with
  # variance 1 + ((2 - m) / s)^2
  m <- mean(data$x)
  s <- stats::sd(data$x)
  weighted <- JAGS_formula_prior_density(
    fit, "mu", weights = c(mu_intercept = 1, mu_x = 2)
  )
  ordinate <- prior_density_ordinate(weighted, .3)
  expect_true(ordinate$exact)
  expect_equal(
    ordinate$log_density,
    stats::dnorm(.3, sd = sqrt(1 + ((2 - m) / s)^2), log = TRUE),
    tolerance = 1e-12
  )
  expect_identical(attr(weighted, "formula_coefficient_weights"),
                   c(mu_intercept = 1, mu_x = 2))
  # a unit weight is the target's own density
  expect_equal(
    prior_density_ordinate(JAGS_formula_prior_density(fit, "mu", weights = c(mu_x = 1)), .3)$log_density,
    prior_density_ordinate(JAGS_formula_prior_density(fit, "mu", target = "mu_x"), .3)$log_density,
    tolerance = 1e-12
  )

  expect_error(JAGS_formula_prior_density(fit, "mu"),
               "Supply exactly one of 'target' and 'weights'.", fixed = TRUE)
  expect_error(JAGS_formula_prior_density(fit, "mu", target = "mu_x", weights = c(mu_x = 1)),
               "Supply exactly one of 'target' and 'weights'.", fixed = TRUE)
  expect_error(JAGS_formula_prior_density(fit, "mu", weights = c(1, 2)),
               "'weights' must be a named numeric vector of finite target weights.", fixed = TRUE)
  unknown <- tryCatch(
    JAGS_formula_prior_density(fit, "mu", weights = c(mu_z = 1)),
    error = identity
  )
  expect_s3_class(unknown, "BayesTools_formula_prior_density_unavailable")
  expect_identical(unknown$reason, "unknown_target")

  # exp(affine) targets are not linear in the fitted coefficients
  log_formula <- ~ 1 + x
  attr(log_formula, "log(intercept)") <- TRUE
  log_result <- JAGS_formula(
    formula = log_formula,
    parameter = "mu",
    data = data,
    prior_list = list(
      intercept = prior("gamma", list(2, 2)),
      x = prior("normal", list(0, 1))
    ),
    formula_scale = TRUE
  )
  log_fit <- .formula_coefficient_density_fit(
    log_result,
    .formula_coefficient_source_names(log_result)
  )
  nonlinear <- tryCatch(
    JAGS_formula_prior_density(log_fit, "mu", weights = c(mu_intercept = 1, mu_x = 1)),
    error = identity
  )
  expect_s3_class(nonlinear, "BayesTools_formula_prior_density_unavailable")
  expect_s3_class(nonlinear, "BayesTools_formula_transform_unavailable")
  expect_identical(nonlinear$reason, "nonlinear_map")
  expect_identical(
    conditionMessage(nonlinear),
    paste0(
      "Prior density of a weighted combination of target coefficients is ",
      "unavailable: the map of 'mu_intercept' from the fitted coefficients is ",
      "exp_affine, not linear."
    )
  )
  # the affine slope of the same fit stays available: 2 b1 ~ N(0, 2 / s)
  expect_equal(
    prior_density_ordinate(JAGS_formula_prior_density(log_fit, "mu", weights = c(mu_x = 2)), .3)$log_density,
    stats::dnorm(.3, sd = 2 / s, log = TRUE),
    tolerance = 1e-12
  )
})

test_that("formula prior densities of a scaled multi-level factor follow the analytic map", {

  # x * f with a three-level treatment factor and a scaled slope: the original
  # f level k is b_fk - b_xfk m / s and the original slopes are b / s, so every
  # density is a normal law with a known SD.
  data <- data.frame(
    x = c(1, 3, 7, 2, 6, 11, 4, 5, 9),
    f = factor(rep(c("A", "B", "C"), each = 3L), levels = c("A", "B", "C"))
  )
  prior_list <- list(
    intercept = prior("normal", list(0, 1)),
    x = prior("normal", list(0, 1)),
    f = prior_factor("normal", list(0, 1), contrast = "treatment"),
    "x:f" = prior_factor("normal", list(0, 1), contrast = "treatment")
  )
  scaled <- JAGS_formula(~ x * f, "mu", data, prior_list,
                         formula_scale = list(x = TRUE))
  source_names <- .formula_coefficient_source_names(scaled)
  expect_identical(
    source_names,
    c("mu_intercept", "mu_x", "mu_f[1]", "mu_f[2]",
      "mu_x__xXx__f[1]", "mu_x__xXx__f[2]")
  )
  fit <- .formula_coefficient_density_fit(scaled, source_names)
  m <- mean(data$x)
  s <- stats::sd(data$x)
  sd_level <- sqrt(1 + (m / s)^2)
  expected_sd <- c(
    mu_intercept = sd_level, mu_x = 1 / s,
    "mu_f[1]" = sd_level, "mu_f[2]" = sd_level,
    "mu_x__xXx__f[1]" = 1 / s, "mu_x__xXx__f[2]" = 1 / s
  )
  for(target in names(expected_sd)){
    ordinate <- prior_density_ordinate(
      JAGS_formula_prior_density(fit, "mu", target = target), .3
    )
    expect_true(ordinate$exact, info = target)
    expect_equal(ordinate$log_density,
                 stats::dnorm(.3, sd = expected_sd[[target]], log = TRUE),
                 tolerance = 1e-12, info = target)
  }
  # The sources of two levels are independent: the sum has twice the variance.
  combined <- JAGS_formula_prior_density(
    fit, "mu", weights = c("mu_f[1]" = 1, "mu_f[2]" = 1)
  )
  expect_equal(
    prior_density_ordinate(combined, .3)$log_density,
    stats::dnorm(.3, sd = sqrt(2) * sd_level, log = TRUE),
    tolerance = 1e-12
  )
})

test_that("linear targets carry the rendered label of their level combination", {

  data <- data.frame(
    f = factor(rep(c("A", "B", "C"), each = 2L)),
    x = c(1, 3, 2, 6, 4, 5)
  )
  formula_result <- JAGS_formula(
    formula = ~ 1 + f,
    parameter = "mu",
    data = data,
    prior_list = list(
      intercept = prior("normal", list(0, 1)),
      f = prior_factor("mnormal", list(0, 1), contrast = "meandif")
    )
  )
  source_names <- .formula_coefficient_source_names(formula_result)
  set.seed(1)
  samples <- matrix(
    stats::rnorm(200 * length(source_names), sd = .3),
    ncol = length(source_names),
    dimnames = list(NULL, source_names)
  )
  fit <- .formula_coefficient_sample_fit(formula_result, samples)
  levels <- marginal_posterior(
    as_mixed_posteriors(fit, "mu_f"), "mu_f",
    use_formula = FALSE, prior_samples = TRUE
  )
  level_label <- function(level){
    parameter_labels(posterior_metadata(levels[[level]], "quantities"),
                     "table", formula_prefix = FALSE)
  }
  target_quantities <- function(hypothesis){
    posterior_metadata(
      hypothesis_linear_target(levels, hypothesis, "mu_f")$posterior,
      "quantities"
    )
  }

  # the target is no catalog quantity and no fitted-coordinate column; its
  # label combines the rendered labels of its levels
  quantities <- target_quantities("2 * mu_f[A] - mu_f[C] = 0.3")
  expect_identical(quantities$column, ".BayesTools_linear_target")
  expect_identical(quantities$quantity_id, "")
  expect_identical(quantities$dependencies[[1L]], character())
  expect_identical(parameter_labels(quantities, "selector"), ".BayesTools_linear_target")
  expect_identical(
    parameter_labels(quantities, "table", formula_prefix = FALSE),
    paste0("2*", level_label("A"), " - ", level_label("C"))
  )
  expect_identical(
    parameter_labels(quantities, "table"),
    paste0("(mu) 2*", level_label("A"), " - ", level_label("C"))
  )
  expect_identical(
    parameter_labels(target_quantities("mu_f[A] - mu_f[B] > 0"), "table", formula_prefix = FALSE),
    paste0(level_label("A"), " - ", level_label("B"))
  )
  expect_identical(
    parameter_labels(target_quantities("(mu_f[A] + mu_f[B]) / 2 = 0"), "table", formula_prefix = FALSE),
    paste0("0.5*", level_label("A"), " + 0.5*", level_label("B"))
  )
  expect_identical(
    parameter_labels(target_quantities("-mu_f[B] = 0"), "table", formula_prefix = FALSE),
    paste0("-", level_label("B"))
  )
})

test_that("linear targets of factor levels match the canonical prior densities", {

  data <- data.frame(
    f = factor(rep(c("A", "B", "C"), each = 2L)),
    x = c(1, 3, 2, 6, 4, 5)
  )
  formula_result <- JAGS_formula(
    formula = ~ 1 + f,
    parameter = "mu",
    data = data,
    prior_list = list(
      intercept = prior("normal", list(0, 1)),
      f = prior_factor("mnormal", list(0, 1), contrast = "meandif")
    )
  )
  source_names <- .formula_coefficient_source_names(formula_result)
  set.seed(1)
  samples <- matrix(
    stats::rnorm(200 * length(source_names), sd = .3),
    ncol = length(source_names),
    dimnames = list(NULL, source_names)
  )
  fit <- .formula_coefficient_sample_fit(formula_result, samples)
  levels <- marginal_posterior(
    as_mixed_posteriors(fit, "mu_f"), "mu_f",
    use_formula = FALSE, prior_samples = TRUE
  )

  # one level: the catalog quantity with the same coordinate weights has the
  # same prior density (fitted scale)
  catalog <- parameter_catalog(fit)
  level_rows <- which(vapply(catalog$quantities$extraction_key, function(key){
    identical(key$type, "factor_level")
  }, logical(1)))
  for(level in names(levels)){
    target <- hypothesis_linear_target(levels, paste0("mu_f[", level, "] = 0.3"), "mu_f")
    weights <- target$weights[target$weights != 0]
    row <- level_rows[vapply(level_rows, function(i){
      key <- catalog$quantities$extraction_key[[i]]
      setequal(key$dependencies, names(weights)) &&
        isTRUE(all.equal(key$weights[match(names(weights), key$dependencies)],
                         unname(weights), tolerance = 1e-14))
    }, logical(1))]
    expect_gte(length(row), 1L)
    for(i in row){
      selection <- parameter_catalog_resolve(
        catalog, catalog$quantities$canonical_name[[i]],
        namespace = catalog$quantities$namespace[[i]]
      )
      expect_equal(
        prior_density_ordinate(.bt_meta_get(target$posterior, "prior_density"), .3)$log_density,
        prior_density_ordinate(parameter_prior_density(fit, selection), .3)$log_density,
        tolerance = 1e-12
      )
    }
  }

  # a combination of levels: the original-scale density of the same weighted
  # targets (identity maps of an unscaled formula)
  target <- hypothesis_linear_target(levels, "2 * mu_f[A] - mu_f[C] = 0.3", "mu_f")
  formula_density <- JAGS_formula_prior_density(
    fit, "mu", weights = target$weights[target$weights != 0]
  )
  expect_equal(
    prior_density_ordinate(.bt_meta_get(target$posterior, "prior_density"), .3)$log_density,
    prior_density_ordinate(formula_density, .3)$log_density,
    tolerance = 1e-12
  )
  expect_equal(
    as.numeric(target$posterior),
    2 * as.numeric(levels$A) - as.numeric(levels$C)
  )
})

# Reference: .bt_formula_coefficient_transform_uncached(), the construction
# without its memo.
test_that("formula coefficient transforms are built once per distinct arguments", {

  .BayesTools_private$content_memo <- NULL
  withr::defer(.BayesTools_private$content_memo <- NULL)
  original <- .bt_formula_coefficient_transform_uncached
  calls <- 0L
  testthat::local_mocked_bindings(
    .bt_formula_coefficient_transform_uncached = function(...){
      calls <<- calls + 1L
      original(...)
    },
    .package = "BayesTools"
  )

  formula_result <- JAGS_formula(
    formula = ~ 1 + x,
    parameter = "mu",
    data = data.frame(x = c(2, 4, 9)),
    prior_list = list(
      intercept = prior("normal", list(0, 1)),
      x = prior("normal", list(0, 1))
    ),
    formula_scale = TRUE
  )
  source_names <- c("mu_intercept", "mu_x")
  formula_scale <- formula_result$formula_scale
  transform <- function(source_names = c("mu_intercept", "mu_x"),
                        formula_scale. = formula_scale, ...){
    .bt_formula_coefficient_transform(source_names, formula_scale., "mu", ...)
  }

  first <- transform()
  expect_s3_class(first, "BayesTools_formula_coefficient_transform")
  expect_identical(calls, 1L)
  expect_identical(first, original(source_names, formula_scale, "mu"))
  # the same arguments, and equal copies of them (as after saving and loading),
  # return the kept transform
  expect_identical(transform(), first)
  expect_identical(
    transform(
      unserialize(serialize(source_names, NULL)),
      unserialize(serialize(formula_scale, NULL))
    ),
    first
  )
  expect_identical(calls, 1L)

  # every argument decides the transform: a change is computed, equals the
  # construction without the memo, and differs from the first where the
  # argument enters the transform
  moved <- formula_scale
  moved[[1L]]$mean <- moved[[1L]]$mean + 1
  changes <- list(
    scale = list(formula_scale. = moved),
    order = list(source_names = c("mu_x", "mu_intercept")),
    log_intercept = list(log_intercept = TRUE),
    metadata = list(source_metadata = data.frame(
      source = source_names,
      monitor_status = c("structural", "sampled"),
      fixed_value = c(2, NA_real_),
      stringsAsFactors = FALSE
    ))
  )
  for(name in names(changes)){
    before <- calls
    arguments <- changes[[name]]
    changed <- do.call(transform, arguments)
    expect_identical(calls, before + 1L, info = name)
    reference <- do.call(
      original,
      c(list(
        source_names = if(is.null(arguments$source_names)) source_names else arguments$source_names,
        formula_scale = if(is.null(arguments$formula_scale.)) formula_scale else arguments$formula_scale.,
        parameter = "mu"
      ), arguments[setdiff(names(arguments), c("source_names", "formula_scale."))])
    )
    expect_identical(changed, reference, info = name)
    expect_false(identical(changed, first), info = name)
    expect_identical(do.call(transform, arguments), changed, info = name)
    expect_identical(calls, before + 1L, info = name)
  }

  # invalid arguments fail on every call and are never remembered
  before <- calls
  for(i in 1:2){
    expect_error(transform(source_names = c("mu_x", "mu_x")), "unique fitted coordinates")
  }
  expect_error(transform(target_scale = "unknown"), "missing or unsupported")
  expect_error(transform(target_scale = "unknown"), "missing or unsupported")
  expect_identical(calls, before + 4L)
  expect_identical(transform(), first)
})
