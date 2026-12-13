skip_if_not_test_profile("unit")

test_that("compiled axes determine the display contrast independently of the interaction prior", {

  data <- expand.grid(f = factor(c("A", "B")), h = factor(c("p", "q")))
  treatment <- prior_factor("normal", list(0, 1), contrast = "treatment")
  expect_null(factor_display_contrast(treatment))
  expect_error(factor_display_contrast(prior("normal", list(0, 1))), class = "BayesTools_invalid_request")
  for(contrast in c("meandif", "orthonormal")){
    centered <- prior_factor("mnormal", list(0, 1), contrast = contrast)
    expected <- paste0("contr.", contrast)
    expect_identical(factor_display_contrast(centered), expected)
    compiled <- JAGS_formula(~ f * h, "mu", data, list(
      intercept = prior("normal", list(0, 1)), f = centered, h = treatment, `f:h` = treatment))
    map <- compiled$formula_design$name_map
    id <- map$jags_name[map$kind == "fixed" & map$term == "f:h"]
    interaction <- compiled$prior_list[[id]]
    expect_true(is.prior.treatment(interaction))
    expect_identical(factor_display_contrast(interaction), expected)
    expect_null(factor_display_contrast(compiled$prior_list$mu_h))
  }
})

.expanded_formula_atom_fixture <- function(point = FALSE, scaled = TRUE, mixture = FALSE){

  contrast <- if(point) "treatment" else "meandif"
  data <- expand.grid(
    g = factor(c("lo", "mid", "hi"), levels = c("lo", "mid", "hi")),
    x = c(2, 4, 8, 10)
  )
  main <- if(point){
    prior_factor("point", list(1), contrast = contrast)
  }else{
    prior_factor("mnormal", list(0, 0.5), contrast = contrast)
  }
  interaction <- if(point){
    prior_factor("point", list(3), contrast = contrast)
  }else{
    prior_factor("mnormal", list(0, 0.5), contrast = contrast)
  }
  if(mixture){
    interaction <- prior_mixture(list(interaction,
      prior_factor("normal", list(0, 0.5), contrast = contrast)))
  }
  compiled <- JAGS_formula(
    ~ g * x, "mu", data,
    prior_list = list(intercept = prior("normal", list(0, 1)),
      x = prior("normal", list(0, 1)), g = main, "g:x" = interaction),
    formula_scale = if(scaled) list(x = TRUE) else NULL
  )
  values <- .generate_prior_sample_matrix(compiled$prior_list, 32L, seed = 343)
  fit <- structure(list(mcmc = coda::mcmc.list(coda::mcmc(values)),
    sample = 32L, monitor = colnames(values)),
    class = "BayesTools_fit")
  attr(fit, "prior_list") <- compiled$prior_list
  attr(fit, "formula_design") <- list(mu = compiled$formula_design)
  attr(fit, "formula_scale") <- list(mu = compiled$formula_scale)
  fit <- attach_test_parameter_map(fit)
  list(compiled = compiled, fit = fit,
    full = as_mixed_posteriors(fit, names(compiled$prior_list),
      transform_scaled = scaled, n_prior_samples = 32L),
    selected = as_mixed_posteriors(fit, "mu_g",
      transform_scaled = scaled, n_prior_samples = 32L))
}

test_that("scaled formula atom rows retain expanded compiler source weights", {

  fixture <- .expanded_formula_atom_fixture()
  prior_list <- fixture$compiled$prior_list
  factor_design <- attr(prior_list$mu_g, "factor_design")
  weights <- factor_design[2:3, , drop = FALSE]
  colnames(weights) <- .prior_linear_prior_columns("mu_g", prior_list$mu_g)
  rownames(weights) <- c("mu_g[dif: mid]", "mu_g[dif: hi]")
  context <- .prior_density_context(prior_list, colnames(weights),
    formula_scale = attr(fixture$fit, "formula_scale"))
  transform <- JAGS_formula_coefficient_transform(fixture$fit, "mu")
  expected <- weights %*% transform$matrix[colnames(weights), , drop = FALSE]
  standardized <- matrix(0, nrow(weights), length(context$column_names),
    dimnames = list(rownames(weights), context$column_names))
  for(i in seq_len(nrow(weights))){
    row <- .prior_density_context_standardized_weights(context, weights[i, ])
    standardized[i, names(row)] <- row
  }
  expect_equal(standardized[, colnames(expected), drop = FALSE], expected,
    tolerance = 1e-14)
  expect_identical(sort(context$column_names), sort(transform$source_names))
  expect_true(any(expected[, startsWith(colnames(expected), "mu_g__xXx__x"), drop = FALSE] != 0))
  expect_identical(expected[, c("mu_intercept", "mu_x"), drop = FALSE],
    matrix(0, 2L, 2L, dimnames = list(rownames(weights), c("mu_intercept", "mu_x"))))

  atoms <- .posterior_atoms_formula(fixture$selected, prior_list, weights,
    column_name = "contrast")
  expect_true(atoms$declared)
  expect_identical(atoms$mass, numeric())
  expect_identical(dim(atoms$locations), c(0L, 1L))
  # Each row has a nonzero independent, untruncated Gaussian main effect.
  # Its declared law proves non-atomicity independently of observed draw values.
  expect_identical(prior_list$mu_g$distribution, "mnormal")
  expect_identical(prior_list$mu_g$parameters$sd, 0.5)
  levels <- marginal_posterior(fixture$selected, "mu_g", use_formula = FALSE)
  expect_identical(names(levels), c("lo", "mid", "hi"))
  expect_identical(levels[["mid"]], levels[[2L]])
  expect_true(all(vapply(levels, function(level){
    .posterior_atoms_get(level)$declared && length(.posterior_atoms_get(level)$mass) == 0L
  }, logical(1))))
  expect_s3_class(plot_posterior(fixture$selected, "mu_g", prior = TRUE,
    plot_type = "ggplot"), "ggplot")
})

test_that("expanded point formula projections retain full-parent points and zero rows", {

  fixture <- .expanded_formula_atom_fixture(point = TRUE)
  prior_list <- fixture$compiled$prior_list
  weights <- attr(prior_list$mu_g, "factor_design")[1:2, , drop = FALSE]
  colnames(weights) <- .prior_linear_prior_columns("mu_g", prior_list$mu_g)
  rownames(weights) <- c("reference", "mid")
  transform <- JAGS_formula_coefficient_transform(fixture$fit, "mu")
  source_weights <- weights %*% transform$matrix[colnames(weights), , drop = FALSE]
  points <- stats::setNames(rep(0, length(transform$source_names)), transform$source_names)
  points[colnames(weights)] <- 1
  points[startsWith(names(points), "mu_g__xXx__x")] <- 3
  expected <- as.numeric(source_weights %*% points)
  atoms <- .posterior_atoms_formula(fixture$full, prior_list, weights)
  expect_equal(sort(atoms$locations[, 1L]), sort(expected), tolerance = 1e-14)
  expect_equal(atoms$mass, c(0.5, 0.5), tolerance = 0)
  expect_true(atoms$declared)
  unscaled <- .expanded_formula_atom_fixture(point = TRUE, scaled = FALSE)
  ordinary <- .posterior_atoms_formula(unscaled$full, unscaled$compiled$prior_list, weights)
  expect_equal(sort(ordinary$locations[, 1L]), c(0, 1), tolerance = 0)
  expect_equal(ordinary$mass, c(0.5, 0.5), tolerance = 0)
})

test_that("expanded atom rows require actual laws for every active parent", {

  point <- .expanded_formula_atom_fixture(point = TRUE)
  transform <- JAGS_formula_coefficient_transform(point$fit, "mu")
  # Supply a legitimate complete target-space row to isolate law ownership
  # from the separate compact-column allocation regression above.
  weights <- matrix(0, 1L, length(transform$source_names),
    dimnames = list("mid", transform$source_names))
  weights[, "mu_g[1]"] <- 1
  full <- .posterior_atoms_formula(point$full, point$compiled$prior_list, weights)
  selected <- .posterior_atoms_formula(point$selected, point$compiled$prior_list, weights)
  expect_identical(selected, full)

  mixture <- .expanded_formula_atom_fixture(point = TRUE, mixture = TRUE)
  full_mixture <- .posterior_atoms_formula(mixture$full, mixture$compiled$prior_list, weights)
  selected_mixture <- .posterior_atoms_formula(mixture$selected, mixture$compiled$prior_list, weights)
  expect_equal(full_mixture$locations, full$locations, tolerance = 0)
  expect_equal(full_mixture$mass,
    mean(.bt_draws_component(mixture$full$mu_g__xXx__x) == 1L), tolerance = 0)
  expect_null(selected_mixture)

  ordinary <- .expanded_formula_atom_fixture(point = TRUE, scaled = FALSE)
  unknown_weights <- cbind(weights, unknown_source = 1)
  expect_null(.posterior_atoms_formula(ordinary$full,
    ordinary$compiled$prior_list, unknown_weights))
  expect_null(.posterior_atoms_formula(list(), ordinary$compiled$prior_list, weights))
})

test_that("as_mixed_posteriors handles treatment factor-continuous interaction coefficients", {

  df <- data.frame(
    alloc = factor(
      rep(c("alternate", "random", "systematic"), each = 4),
      levels = c("alternate", "random", "systematic")
    ),
    year = seq(1960, 1971, length.out = 12)
  )
  formula_result <- JAGS_formula(
    formula       = ~ alloc * year,
    parameter     = "mu",
    data          = df,
    formula_scale = list(year = TRUE),
    prior_list    = list(
      intercept    = prior("normal", list(0, 1)),
      alloc        = prior_factor("normal", list(0, 1), contrast = "treatment"),
      year         = prior("normal", list(0, 1)),
      "alloc:year" = prior_factor("normal", list(0, 1), contrast = "treatment")
    )
  )
  interaction_prior <- formula_result$prior_list$mu_alloc__xXx__year

  posterior <- matrix(seq_len(20), nrow = 10, ncol = 2)
  colnames(posterior) <- paste0("mu_alloc__xXx__year[", 1:2, "]")
  posterior <- complete_test_posterior(posterior, formula_result$prior_list)
  fit <- test_fit_from_chains(coda::mcmc(posterior))
  attr(fit, "prior_list") <- formula_result$prior_list
  attr(fit, "formula_design") <- list(mu = formula_result$formula_design)
  attr(fit, "formula_scale") <- list(mu = formula_result$formula_scale)
  fit <- attach_test_parameter_map(fit)

  samples <- as_mixed_posteriors(
    model            = fit,
    parameters       = "mu_alloc__xXx__year",
    transform_scaled = TRUE,
    n_prior_samples  = 64
  )

  # mixed columns are the canonical selectors of the level cells
  expect_equal(
    colnames(samples$mu_alloc__xXx__year),
    c(
      "mu_alloc__xXx__year[random]",
      "mu_alloc__xXx__year[systematic]"
    )
  )
  expect_equal(attr(samples$mu_alloc__xXx__year, "factor_design"), attr(interaction_prior, "factor_design"))

  plot_data <- BayesTools:::.plot_data_samples.factor(
    samples                  = samples,
    parameter                = "mu_alloc__xXx__year",
    n_points                 = 32,
    transformation           = NULL,
    transformation_arguments = NULL,
    transformation_settings  = FALSE
  )
  density_entries <- plot_data[vapply(plot_data, inherits, logical(1), what = "density.prior.factor")]

  expect_equal(length(density_entries), 2L)
  expect_equal(
    unname(vapply(density_entries, attr, character(1), which = "level_name")),
    colnames(samples$mu_alloc__xXx__year)
  )

  prior_plot_data <- BayesTools:::.plot_data_prior_factor_density_transformed(
    prior_density_context = .bt_meta_get(samples, "prior_context"),
    samples               = samples,
    parameter             = "mu_alloc__xXx__year",
    prior_list            = attr(samples$mu_alloc__xXx__year, "prior_list"),
    n_points              = 32
  )

  expect_equal(length(prior_plot_data), 2L)
  expect_equal(
    unname(vapply(prior_plot_data, attr, character(1), which = "level_name")),
    colnames(samples$mu_alloc__xXx__year)
  )
})


test_that("marginal estimates unscale fixed-factor interaction summaries", {

  df <- data.frame(
    alloc = factor(
      rep(c("alternate", "random", "systematic"), each = 4),
      levels = c("alternate", "random", "systematic")
    ),
    year = seq(10, 32, length.out = 12)
  )
  formula_result <- JAGS_formula(
    formula       = ~ alloc * year,
    parameter     = "mu",
    data          = df,
    formula_scale = list(year = TRUE),
    prior_list    = list(
      intercept    = prior("normal", list(0, 1)),
      alloc        = prior_factor("normal", list(0, 1), contrast = "treatment"),
      year         = prior("normal", list(0, 1)),
      "alloc:year" = prior_factor("normal", list(0, 1), contrast = "treatment")
    )
  )

  parameter <- "mu_alloc__xXx__year"
  interaction_prior <- formula_result$prior_list[[parameter]]
  posterior <- matrix(seq_len(12), nrow = 6, ncol = 2)
  colnames(posterior) <- paste0(parameter, "[", 1:2, "]")
  fit <- test_fit_from_chains(coda::mcmc(complete_test_posterior(posterior, formula_result$prior_list)))
  attr(fit, "prior_list") <- formula_result$prior_list
  attr(fit, "formula_scale") <- list(mu = formula_result$formula_scale)
  attr(fit, "formula_design") <- list(mu = formula_result$formula_design)
  fit <- attach_test_parameter_map(fit)

  scaled_samples <- as_mixed_posteriors(
    model = fit,
    parameters = parameter
  )
  marginal <- marginal_posterior(
    samples = scaled_samples,
    parameter = parameter,
    use_formula = FALSE
  )
  samples <- stats::setNames(list(marginal), parameter)
  inference <- stats::setNames(
    list(stats::setNames(as.list(rep(1, length(marginal))), names(marginal))),
    parameter
  )

  table <- marginal_estimates_table(
    samples = samples,
    inference = inference,
    parameters = parameter,
    probs = c(0.25, 0.75),
    transform_scaled = TRUE,
    formula_scale = attr(fit, "formula_scale")
  )

  expected_samples <- posterior %*% t(attr(interaction_prior, "factor_design"))
  expected_samples <- expected_samples / formula_result$formula_scale$mu_year$sd
  expected_summary <- cbind(
    Mean = colMeans(expected_samples),
    SD = apply(expected_samples, 2, stats::sd),
    "0.25" = apply(expected_samples, 2, stats::quantile, probs = 0.25),
    "0.75" = apply(expected_samples, 2, stats::quantile, probs = 0.75)
  )

  expect_equal(
    unname(as.matrix(table[, colnames(expected_summary)])),
    unname(expected_summary),
    tolerance = 1e-12
  )
})


test_that("marginal_posterior handles treatment factor-continuous interaction coefficients", {

  df <- data.frame(
    alloc = factor(
      rep(c("alternate", "random", "systematic"), each = 4),
      levels = c("alternate", "random", "systematic")
    ),
    year = seq(1960, 1971, length.out = 12)
  )
  formula_result <- JAGS_formula(
    formula    = ~ alloc * year,
    parameter  = "mu",
    data       = df,
    prior_list = list(
      intercept    = prior("normal", list(0, 1)),
      alloc        = prior_factor("normal", list(0, 1), contrast = "treatment"),
      year         = prior("normal", list(0, 1)),
      "alloc:year" = prior_factor("normal", list(0, 1), contrast = "treatment")
    )
  )
  interaction_prior <- formula_result$prior_list$mu_alloc__xXx__year

  posterior <- matrix(seq_len(20), nrow = 10, ncol = 2)
  colnames(posterior) <- paste0("mu_alloc__xXx__year[", 1:2, "]")
  fit <- test_fit_from_chains(coda::mcmc(complete_test_posterior(posterior, formula_result$prior_list)))
  attr(fit, "prior_list") <- formula_result$prior_list
  fit <- attach_test_parameter_map(fit)

  samples <- as_mixed_posteriors(
    model      = fit,
    parameters = "mu_alloc__xXx__year"
  )
  marginal <- marginal_posterior(
    samples       = samples,
    parameter     = "mu_alloc__xXx__year",
    prior_samples = TRUE,
    use_formula   = FALSE,
    n_samples     = 32
  )
  expected <- posterior %*% t(attr(interaction_prior, "factor_design"))

  expect_equal(names(marginal), c("alternate", "random", "systematic"))
  expect_equal(as.numeric(marginal$alternate), as.numeric(expected[, 1]))
  expect_equal(as.numeric(marginal$random), as.numeric(expected[, 2]))
  expect_equal(as.numeric(marginal$systematic), as.numeric(expected[, 3]))
  expect_equal(
    BayesTools:::.prior_linear_density_point_mass(.bt_meta_get(marginal$alternate, "prior_density"), 0),
    1
  )
  expect_equal(
    BayesTools:::.prior_linear_density_point_mass(.bt_meta_get(marginal$random, "prior_density"), 0),
    0
  )
})


# A fitted object for a formula with a factor interaction, such as `~ g + g:x`,
# `~ g + g:h`, or `~ x + g:x`. Without the main effect of its other component
# (`x` or `h`), the interaction codes `g` by level indicators, so the term has
# one coordinate per level of `g` (including the first); mean-difference and
# orthonormal priors are unavailable for such a term. The main-effect factor
# terms get a factor prior with `contrast` and the interaction (the last term)
# one with `interaction_contrast`. The draws are deterministic normal
# quantiles; interaction coordinate j has mean `slope_means[j]`.
full_rank_interaction_fit <- function(levels, contrast, formula = ~ g + g:x,
                                      slope_means = c(0.3, -0.2, 0.5),
                                      interaction_contrast = contrast) {

  data <- data.frame(
    g = factor(rep(levels, each = 4), levels = levels),
    h = factor(rep(c("u", "v"), 6), levels = c("u", "v")),
    x = seq(-1, 1, length.out = 12)
  )
  factor_prior <- function(term_contrast) {
    distribution <- if (term_contrast %in% c("meandif", "orthonormal")) "mnormal" else "normal"
    prior_factor(distribution, list(0, 1), contrast = term_contrast)
  }
  term_labels <- attr(stats::terms(formula), "term.labels")
  prior_list  <- c(
    list(intercept = prior("normal", list(0, 1))),
    lapply(seq_along(term_labels), function(i) {
      if (identical(term_labels[i], "x")) {
        prior("normal", list(0, 1))
      } else if (i == length(term_labels)) {
        factor_prior(interaction_contrast)
      } else {
        factor_prior(contrast)
      }
    })
  )
  names(prior_list) <- c("intercept", term_labels)
  # R coding: an interaction without its lower-order term codes `g` by level
  # indicators (one coefficient per level), as BayesTools 0.5.0 did
  formula_result <- JAGS_formula(
    formula    = R_coded(formula),
    parameter  = "mu",
    data       = data,
    prior_list = prior_list
  )

  parameters <- paste0("mu_", gsub(":", "__xXx__", c("intercept", term_labels), fixed = TRUE))
  parameter  <- parameters[length(parameters)]
  draws      <- stats::qnorm(stats::ppoints(200))
  columns    <- list()
  for (term_parameter in parameters) {
    term_prior <- formula_result$prior_list[[term_parameter]]
    n_columns  <- if (is.prior.factor(term_prior)) {
      BayesTools:::.get_prior_factor_levels(term_prior)
    } else {
      1L
    }
    column_draws <- if (identical(term_parameter, "mu_intercept")) {
      matrix(draws, ncol = 1)
    } else if (identical(term_parameter, parameter)) {
      vapply(seq_len(n_columns), function(j) slope_means[j] + 0.3 * draws, numeric(length(draws)))
    } else {
      matrix(rev(draws), nrow = length(draws), ncol = n_columns)
    }
    colnames(column_draws) <- if (is.prior.factor(term_prior) && n_columns > 1L) {
      paste0(term_parameter, "[", seq_len(n_columns), "]")
    } else {
      term_parameter
    }
    columns[[term_parameter]] <- column_draws
  }
  posterior <- do.call(cbind, unname(columns))

  fit <- structure(
    list(
      mcmc         = coda::mcmc.list(coda::mcmc(posterior)),
      sample       = nrow(posterior),
      monitor      = colnames(posterior)
    ),
    class = "BayesTools_fit"
  )
  attr(fit, "prior_list")     <- formula_result$prior_list
  attr(fit, "formula_design") <- list(mu = formula_result$formula_design)
  fit <- attach_test_parameter_map(fit)

  list(fit = fit, posterior = posterior, parameter = parameter, parameters = parameters)
}


# Contrasts of the main effect of `g` and of the indicator-coded `g:x` term.
# The term does not use the contrast of `g`, so an independent prior on it
# combines with any contrast of the main effect.
full_rank_interaction_designs <- list(
  c(main = "treatment",   interaction = "treatment"),
  c(main = "independent", interaction = "independent"),
  c(main = "meandif",     interaction = "independent"),
  c(main = "treatment",   interaction = "independent")
)


test_that("full-rank factor-by-continuous interaction slopes are one quantity per level", {

  for (design in full_rank_interaction_designs) {
    for (levels in list(c("a", "b", "c"), c("1", "2", "3"))) {

      info      <- paste0(design[["main"]], " + ", design[["interaction"]], ": ", paste0(levels, collapse = ", "))
      synthetic <- full_rank_interaction_fit(
        levels, design[["main"]], interaction_contrast = design[["interaction"]]
      )
      fit       <- synthetic$fit
      parameter <- synthetic$parameter
      slopes    <- unname(synthetic$posterior[, paste0(parameter, "[", 1:3, "]")])

      # the fitted design gives every level of `g` its own slope coordinate,
      # recorded as the independent (indicator) coding of `g` in the term,
      # while the main effect keeps the contrast of `g`
      expect_equal(
        attr(attr(fit, "prior_list")[[parameter]], "factor_design"),
        diag(3),
        info = info
      )
      expect_identical(
        attr(attr(fit, "prior_list")[[parameter]], "factor_contrasts"),
        c(g = "contr.independent"),
        info = info
      )
      expect_identical(
        attr(attr(fit, "prior_list")$mu_g, "factor_contrasts"),
        c(g = paste0("contr.", design[["main"]])),
        info = info
      )

      samples <- as_mixed_posteriors(fit, synthetic$parameters)
      expect_identical(
        colnames(samples[[parameter]]),
        paste0("mu_g__xXx__x[", levels, "]"),
        info = info
      )

      marginal <- marginal_posterior(
        samples       = samples,
        parameter     = parameter,
        use_formula   = FALSE,
        prior_samples = TRUE
      )
      expect_identical(names(marginal), levels, info = info)

      catalog <- parameter_catalog(fit)
      for (i in seq_along(levels)) {

        level      <- levels[i]
        level_info <- paste0(info, "; level ", level)

        # independent reference: the level's slope is its JAGS column
        selection <- parameter_catalog_resolve(
          catalog, paste0("g:x[", level, "]"), namespace = "mu"
        )
        expect_identical(
          as.numeric(as.matrix(parameter_draws(fit, selection)[[1]])),
          slopes[, i],
          info = level_info
        )
        expect_identical(as.numeric(marginal[[level]]), slopes[, i], info = level_info)

        # The level's point hypothesis is the scalar Savage-Dickey test of its
        # column: each treatment or independent slope coordinate has a
        # N(0, 1) prior (one dnorm per coordinate), and both routes estimate
        # the posterior ordinate from the same draws.
        level_test <- hypothesis_BF(
          marginal,
          hypothesis = paste0("`", parameter, "[", level, "]` = 0"),
          include_densities = TRUE
        )
        column_test <- hypothesis_BF(
          slopes[, i],
          prior      = prior("normal", list(0, 1)),
          hypothesis = "theta = 0",
          parameter  = "theta",
          include_densities = TRUE
        )
        expect_equal(level_test$prior_density, stats::dnorm(0), tolerance = 1e-12, info = level_info)
        expect_equal(level_test$posterior_density, column_test$posterior_density, tolerance = 1e-10, info = level_info)
        expect_equal(level_test$BF, column_test$BF, tolerance = 1e-10, info = level_info)
      }

      main_effect_rows <- switch(
        design[["main"]],
        treatment   = paste0("(mu) g[", levels[-1], "]"),
        independent = paste0("(mu) g[", levels, "]"),
        meandif     = paste0("(mu) g{", 1:2, "}")
      )
      summary_table <- runjags_estimates_table(fit)
      expect_identical(
        rownames(summary_table),
        c(
          "(mu) intercept",
          main_effect_rows,
          paste0("(mu) g[", levels, "]:x")
        ),
        info = info
      )
      expect_equal(
        unname(summary_table[paste0("(mu) g[", levels, "]:x"), "Mean"]),
        colMeans(slopes),
        tolerance = 1e-12,
        info = info
      )

      model_list <- list(
        list(fit = fit, marglik = bridgesampling_object(0), prior_weights = 1),
        list(fit = fit, marglik = bridgesampling_object(0), prior_weights = 1)
      )
      mixed <- mix_posteriors(
        model_list   = model_list,
        parameters   = parameter,
        is_null_list = stats::setNames(list(c(FALSE, FALSE)), parameter),
        seed         = 1,
        n_samples    = 50
      )
      expect_identical(colnames(mixed[[parameter]]), colnames(samples[[parameter]]), info = info)
    }
  }
})


test_that("partially full-rank factor interactions are named by their level cells", {

  synthetic <- full_rank_interaction_fit(c("a", "b", "c"), "treatment", ~ g + g:h)
  fit       <- synthetic$fit
  parameter <- synthetic$parameter
  cells     <- paste0("mu_g__xXx__h[g=", c("a", "b", "c"), ", h=v]")

  # `g` is coded by level indicators and `h` by treatment contrasts: the three
  # coordinates are the cells (a, v), (b, v), and (c, v)
  expect_equal(
    attr(attr(fit, "prior_list")[[parameter]], "factor_design"),
    rbind(matrix(0, 3, 3), diag(3))
  )

  samples <- as_mixed_posteriors(fit, parameter)
  expect_identical(colnames(samples[[parameter]]), cells)

  expect_identical(
    rownames(runjags_estimates_table(fit)),
    c("(mu) intercept", "(mu) g[b]", "(mu) g[c]", paste0("(mu) g[", c("a", "b", "c"), "]:h[v]"))
  )

  selection <- parameter_catalog_resolve(
    parameter_catalog(fit), "mu_g__xXx__h[g=a, h=v]"
  )
  expect_identical(
    as.numeric(as.matrix(parameter_draws(fit, selection)[[1]])),
    unname(synthetic$posterior[, paste0(parameter, "[1]")])
  )
})


test_that("mean-difference and orthonormal priors are unavailable for indicator-coded factor terms", {

  # R coding codes `g` of an interaction without its lower-order term by level
  # indicators (as BayesTools 0.5.0 did); declared coding keeps the contrast

  data <- data.frame(
    g = factor(rep(c("a", "b", "c"), each = 4), levels = c("a", "b", "c")),
    h = factor(rep(c("u", "v"), 6), levels = c("u", "v")),
    x = seq(-1, 1, length.out = 12)
  )
  normal <- prior("normal", list(0, 1))
  message_for <- function(contrast, term, factor, missing_term) {
    paste0(
      "The '", contrast, "' prior of the factor term '", term,
      "' is unavailable: the formula has no term '", missing_term, "', so '",
      term, "' codes '", factor, "' by level indicators and has one ",
      "coefficient per level instead of '", contrast, "' contrast ",
      "coefficients. Add '", missing_term, "' to the formula ",
      "to keep the '", contrast, "' contrast, or use ",
      "prior_factor(contrast = \"independent\") for one independent ",
      "coefficient per level."
    )
  }

  for (contrast in c("meandif", "orthonormal")) {
    factor_prior <- prior_factor("mnormal", list(0, 1), contrast = contrast)

    expect_error(
      JAGS_formula(R_coded(~ g + g:x), "mu", data, list(
        intercept = normal, g = factor_prior, "g:x" = factor_prior
      )),
      message_for(contrast, "g:x", "g", "x"),
      fixed = TRUE
    )
    # default factor priors (as RoBMA's model-averaging constructors supply)
    expect_error(
      JAGS_formula(R_coded(~ g + g:x), "mu", data, list(
        intercept = normal, "__default_factor" = factor_prior
      )),
      message_for(contrast, "g:x", "g", "x"),
      fixed = TRUE
    )
    expect_error(
      JAGS_formula(R_coded(~ g + g:x), "mu", data, list(
        intercept = normal, g = factor_prior,
        "g:x" = prior_spike_and_slab(factor_prior)
      )),
      message_for(contrast, "g:x", "g", "x"),
      fixed = TRUE
    )
    expect_error(
      JAGS_formula(R_coded(~ g:x), "mu", data, list(
        intercept = normal, "g:x" = factor_prior
      )),
      message_for(contrast, "g:x", "g", "x"),
      fixed = TRUE
    )
    expect_error(
      JAGS_formula(R_coded(~ g + g:h), "mu", data, list(
        intercept = normal, g = factor_prior, "g:h" = factor_prior
      )),
      message_for(contrast, "g:h", "g", "h"),
      fixed = TRUE
    )

    # declared coding keeps the contrast in each of these terms
    contrast_columns <- if (contrast == "meandif") {
      contr.meandif(c("a", "b", "c"))
    } else {
      contr.orthonormal(c("a", "b", "c"))
    }
    declared <- list(
      JAGS_formula(~ g + g:x, "mu", data, list(intercept = normal, g = factor_prior, "g:x" = factor_prior)),
      JAGS_formula(~ g + g:x, "mu", data, list(intercept = normal, "__default_factor" = factor_prior)),
      JAGS_formula(~ g + g:x, "mu", data, list(intercept = normal, g = factor_prior,
        "g:x" = prior_spike_and_slab(factor_prior))),
      JAGS_formula(~ g:x, "mu", data, list(intercept = normal, "g:x" = factor_prior))
    )
    for (compiled in declared) {
      expect_identical(attr(compiled$prior_list$mu_g__xXx__x, "factor_contrasts"),
        c(g = paste0("contr.", contrast)), info = contrast)
      expect_equal(unname(compiled$data$mu_data_g__xXx__x),
        unname(contrast_columns[as.integer(data$g), ] * data$x), tolerance = 1e-12, info = contrast)
    }
    declared_gh <- JAGS_formula(~ g + g:h, "mu", data, list(
      intercept = normal, g = factor_prior, "g:h" = factor_prior))
    expect_identical(ncol(declared_gh$data$mu_data_g__xXx__h), 2L, info = contrast)

    # with the lower-order term, the interaction keeps the contrast basis
    reduced <- JAGS_formula(~ g * x, "mu", data, list(
      intercept = normal, g = factor_prior, x = normal, "g:x" = factor_prior
    ))
    reduced_prior <- reduced$prior_list$mu_g__xXx__x
    contrast_matrix <- if (contrast == "meandif") {
      contr.meandif(c("a", "b", "c"))
    } else {
      contr.orthonormal(c("a", "b", "c"))
    }
    expect_equal(BayesTools:::.get_prior_factor_levels(reduced_prior), 2)
    expect_equal(attr(reduced_prior, "factor_design"), unname(contrast_matrix), tolerance = 1e-12)
    expect_equal(
      unname(reduced$data$mu_data_g__xXx__x),
      unname(contrast_matrix[as.integer(data$g), ] * data$x),
      tolerance = 1e-12
    )
    # so does a factor that enters only an interaction with a present margin
    expect_equal(
      BayesTools:::.get_prior_factor_levels(
        JAGS_formula(~ x + g:x, "mu", data, list(
          intercept = normal, x = normal, "x:g" = factor_prior
        ))$prior_list$mu_x__xXx__g
      ),
      2
    )
  }

  # treatment and independent priors keep one coefficient per level
  for (contrast in c("treatment", "independent")) {
    factor_prior <- prior_factor("normal", list(0, 1), contrast = contrast)
    full_rank <- JAGS_formula(R_coded(~ g + g:x), "mu", data, list(
      intercept = normal, g = factor_prior, "g:x" = factor_prior
    ))
    expect_equal(BayesTools:::.get_prior_factor_levels(full_rank$prior_list$mu_g__xXx__x), 3, info = contrast)
    expect_equal(attr(full_rank$prior_list$mu_g__xXx__x, "factor_design"), diag(3), info = contrast)
  }

  # an indicator-coded term does not use the contrast of `g`, so its
  # independent prior combines with a mean-difference main effect; a
  # reduced-rank interaction uses that contrast, so conflicting priors on it
  # and on the main effect are still rejected
  meandif_prior     <- prior_factor("mnormal", list(0, 1), contrast = "meandif")
  independent_prior <- prior_factor("normal", list(0, 1), contrast = "independent")
  mixed <- JAGS_formula(~ g + g:x, "mu", data, list(
    intercept = normal, g = meandif_prior, "g:x" = independent_prior
  ))
  expect_identical(attr(mixed$prior_list$mu_g, "factor_contrasts"), c(g = "contr.meandif"))
  expect_identical(attr(mixed$prior_list$mu_g__xXx__x, "factor_contrasts"), c(g = "contr.independent"))
  expect_equal(
    unname(mixed$data$mu_data_g),
    unname(contr.meandif(c("a", "b", "c"))[as.integer(data$g), ]),
    tolerance = 1e-12
  )
  expect_equal(
    unname(mixed$data$mu_data_g__xXx__x),
    unname(diag(3)[as.integer(data$g), ] * data$x),
    tolerance = 1e-12
  )
  expect_error(
    JAGS_formula(R_coded(~ g * x), "mu", data, list(
      intercept = normal, g = meandif_prior, x = normal, "g:x" = independent_prior
    )),
    "Factor predictor 'g' has conflicting contrast priors across formula terms.",
    fixed = TRUE
  )
  # declared coding accepts an independent prior on any term: one slope per
  # level of `g` next to `x`
  overparameterized <- JAGS_formula(~ g * x, "mu", data, list(
    intercept = normal, g = meandif_prior, x = normal, "g:x" = independent_prior
  ))
  expect_equal(
    unname(overparameterized$data$mu_data_g__xXx__x),
    unname(diag(3)[as.integer(data$g), ] * data$x),
    tolerance = 0
  )

  # a mean-difference point mass at zero (the null-hypothesis prior of
  # RoBMA's model-averaged terms) fixes every coefficient at zero in any basis
  null_term <- JAGS_formula(R_coded(~ g + g:x), "mu", data, list(
    intercept = normal, g = meandif_prior,
    "g:x" = prior_factor("spike", list(0), contrast = "meandif")
  ))
  expect_equal(attr(null_term$prior_list$mu_g__xXx__x, "factor_design"), diag(3))
  expect_identical(attr(null_term$prior_list$mu_g__xXx__x, "factor_contrasts"), c(g = "contr.independent"))
  # declared coding keeps its mean-difference basis
  declared_null <- JAGS_formula(~ g + g:x, "mu", data, list(
    intercept = normal, g = meandif_prior,
    "g:x" = prior_factor("spike", list(0), contrast = "meandif")
  ))
  expect_equal(attr(declared_null$prior_list$mu_g__xXx__x, "factor_design"),
    unname(contr.meandif(c("a", "b", "c"))), tolerance = 1e-12)
})

test_that("interaction priors that depend on a mean-difference or orthonormal basis are unavailable", {

  # Any orthonormal basis of the centred level space gives the same level
  # effects only under a prior that is invariant under rotations of the
  # coefficients: orthonormal and mean-difference priors, zero-mean untruncated
  # normal priors, and zero spikes. Other treatment, independent, and ordered
  # priors would define a different model for each basis.
  data <- expand.grid(
    h = factor(c("u", "v", "w")),
    g = factor(c("a", "b", "c")),
    o = ordered(c("lo", "mid", "hi"))
  )
  normal <- prior("normal", list(0, 1))
  treatment <- function(distribution, parameters, ...){
    prior_factor(distribution, parameters, contrast = "treatment", ...)
  }
  fit_formula <- function(formula, ...){
    JAGS_formula(formula, "mu", data, list(intercept = normal, ...))
  }
  message_for <- function(term, factor, contrast){
    paste0(
      "The prior of the interaction term '", term, "' is unavailable: it depends on the basis of the ",
      contrast, " contrast of '", factor, "', so it would not treat the levels of '", factor,
      "' exchangeably. Use a zero-mean normal prior or a zero spike prior, or a mean-difference ",
      "or orthonormal prior (prior_factor(\"mnormal\", \"mt\" or \"mcauchy\", contrast = ",
      "\"meandif\" or \"orthonormal\")), for '", term, "'."
    )
  }

  for(contrast in c("meandif", "orthonormal")){
    label <- if(contrast == "meandif") "mean-difference" else "orthonormal"
    coded <- prior_factor("mnormal", list(0, 1), contrast = contrast)
    on_hg <- function(prior){
      fit_formula(~ h * g, h = treatment("normal", list(0, 1)), g = coded, "h:g" = prior)
    }

    refused <- list(
      "t"                = treatment("t", list(0, 1, 3)),
      "cauchy"           = treatment("cauchy", list(0, 1)),
      "nonzero mean"     = treatment("normal", list(0.5, 1)),
      "truncated normal" = treatment("normal", list(0, 1), truncation = list(0, Inf)),
      "nonzero point"    = treatment("point", list(1)),
      "t mixture"        = prior_mixture(list(treatment("t", list(0, 1, 3)), treatment("spike", list(0))),
        is_null = c(FALSE, TRUE)),
      "t spike-and-slab" = prior_spike_and_slab(treatment("t", list(0, 1, 3)))
    )
    for(case in names(refused)){
      condition <- expect_error(on_hg(refused[[case]]), class = "BayesTools_formula_transform_unavailable",
        info = paste(contrast, case))
      expect_identical(conditionMessage(condition), message_for("h:g", "g", label), info = paste(contrast, case))
      expect_identical(condition$reason, "basis_dependent_factor_prior")
      expect_identical(condition$terms, "h:g")
      expect_identical(condition$predictors, "g")
      expect_null(conditionCall(condition))
    }

    # the same refusal for an independent-coded t prior under R coding (the
    # meaning of BayesTools 0.5.0) and the default factor prior; declared
    # coding codes every factor of an independent term by level, so the term
    # has no mean-difference or orthonormal factor
    expect_error(
      fit_formula(R_coded(~ h * g), h = treatment("normal", list(0, 1)), g = coded,
        "h:g" = prior_factor("t", list(0, 1, 3), contrast = "independent")),
      message_for("h:g", "g", label), fixed = TRUE, class = "BayesTools_formula_transform_unavailable"
    )
    level_coded <- on_hg(prior_factor("t", list(0, 1, 3), contrast = "independent"))
    expect_identical(attr(level_coded$prior_list$mu_h__xXx__g, "factor_contrasts"),
      c(h = "contr.independent", g = "contr.independent"))
    expect_identical(sum(level_coded$formula_design$assign == 3L), 9L)
    expect_error(
      fit_formula(~ h * g, h = treatment("normal", list(0, 1)), g = coded,
        "__default_factor" = treatment("t", list(0, 1, 3))),
      message_for("h:g", "g", label), fixed = TRUE, class = "BayesTools_formula_transform_unavailable"
    )

    # every ordered prior on a term with a coded factor is refused
    ordered_total <- prior("point", list(0))
    ordered_prior <- prior_ordered(ordered_total, allocation = c(.2, .8))
    condition <- expect_error(
      fit_formula(~ o * g, o = ordered_prior, g = coded, "o:g" = ordered_prior),
      class = "BayesTools_formula_transform_unavailable"
    )
    expect_s3_class(condition, "BayesTools_ordered_unavailable")
    expect_identical(conditionMessage(condition), message_for("o:g", "g", label))
    expect_identical(condition$reason, "basis_dependent_factor_prior")
    expect_identical(condition$terms, "o:g")
    expect_identical(condition$predictors, "g")

    # rotation-invariant priors are accepted on the same term
    accepted <- list(
      "zero-mean normal"       = treatment("normal", list(0, 1)),
      "independent normal"     = prior_factor("normal", list(0, 1), contrast = "independent"),
      "infinite truncation"    = treatment("normal", list(0, 1), truncation = list(-Inf, Inf)),
      "zero spike"             = treatment("spike", list(0)),
      "zero point"             = treatment("point", list(0)),
      "normal and spike"       = prior_mixture(list(treatment("normal", list(0, 1)), treatment("spike", list(0))),
        is_null = c(FALSE, TRUE)),
      "normal spike-and-slab"  = prior_spike_and_slab(treatment("normal", list(0, 1))),
      "mnormal"                = prior_factor("mnormal", list(0, 1), contrast = contrast),
      "mt"                     = prior_factor("mt", list(0, 1, 3), contrast = contrast),
      "mcauchy"                = prior_factor("mcauchy", list(0, 1), contrast = contrast),
      "mpoint"                 = prior_factor("point", list(0), contrast = contrast)
    )
    for(case in names(accepted)){
      outcome <- tryCatch({on_hg(accepted[[case]]); NULL}, error = conditionMessage)
      expect_null(outcome, info = paste(contrast, case))
    }
  }

  # a coded factor in a term that is not an interaction of factors, an indicator-coded
  # factor, and terms without a coded factor are not affected
  coded <- prior_factor("mnormal", list(0, 1), contrast = "meandif")
  t_prior <- prior_factor("t", list(0, 1, 3), contrast = "independent")
  indicator <- fit_formula(R_coded(~ g + g:h), g = coded, "g:h" = t_prior)
  expect_identical(attr(indicator$prior_list$mu_g__xXx__h, "factor_contrasts"),
    c(g = "contr.independent", h = "contr.independent"))
  # declared coding codes both factors of the independent `g:h` by level,
  # whatever the main effect of `g`, so the t prior has no coded factor
  declared_indicator <- fit_formula(~ g + g:h, g = coded, "g:h" = t_prior)
  expect_identical(attr(declared_indicator$prior_list$mu_g__xXx__h, "factor_contrasts"),
    c(g = "contr.independent", h = "contr.independent"))
  expect_identical(sum(declared_indicator$formula_design$assign == 2L), 9L)
  ordered_partner <- fit_formula(~ h * o, h = treatment("normal", list(0, 1)),
    o = prior_ordered(prior("point", list(0)), allocation = c(.2, .8)),
    "h:o" = treatment("t", list(0, 1, 3)))
  expect_false(any(attr(ordered_partner$prior_list$mu_h__xXx__o, "factor_contrasts") %in%
    c("contr.orthonormal", "contr.meandif")))
  uncoded <- fit_formula(~ h * g, h = treatment("normal", list(0, 1)),
    g = treatment("normal", list(0, 1)), "h:g" = treatment("t", list(0, 1, 3)))
  expect_identical(attr(uncoded$prior_list$mu_h__xXx__g, "factor_contrasts"),
    c(h = "contr.treatment", g = "contr.treatment"))
})


test_that("interaction priors symmetric about zero are available when every coded factor has two levels", {

  # A two-level factor has one coordinate, whose basis can only change sign, so
  # any prior symmetric about zero keeps its two levels exchangeable. With a
  # coded factor of three or more levels the rotation rule applies.
  data <- expand.grid(
    h  = factor(c("u", "v", "w")),
    g2 = factor(c("a", "b")),
    g3 = factor(c("a", "b", "c")),
    k  = factor(c("p", "q")),
    o  = ordered(c("lo", "mid", "hi"))
  )
  normal <- prior("normal", list(0, 1))
  treatment <- function(distribution, parameters, ...){
    prior_factor(distribution, parameters, contrast = "treatment", ...)
  }
  fit_formula <- function(formula, ...){
    JAGS_formula(formula, "mu", data, list(intercept = normal, ...))
  }
  accepted <- function(...){
    tryCatch({fit_formula(...); NULL}, error = conditionMessage)
  }
  two_level_message <- function(term, factors){
    paste0(
      "The prior of the interaction term '", term, "' is unavailable: it is not symmetric about zero, ",
      "so it would not treat the two levels of ", paste0("'", factors, "'", collapse = " and "),
      " exchangeably. Use a prior that is symmetric about zero (a zero-centred normal, t, or Cauchy ",
      "prior without asymmetric truncation, or a zero spike prior), or a mean-difference or ",
      "orthonormal prior (prior_factor(\"mnormal\", \"mt\" or \"mcauchy\", contrast = ",
      "\"meandif\" or \"orthonormal\")), for '", term, "'."
    )
  }

  for(contrast in c("meandif", "orthonormal")){
    coded <- prior_factor("mnormal", list(0, 1), contrast = contrast)
    on_hg2 <- function(prior){
      accepted(~ h * g2, h = treatment("normal", list(0, 1)), g2 = coded, "h:g2" = prior)
    }

    # symmetric about zero: accepted
    symmetric <- list(
      "t"                 = treatment("t", list(0, 1, 3)),
      "cauchy"            = treatment("cauchy", list(0, 1)),
      "independent t"     = prior_factor("t", list(0, 1, 3), contrast = "independent"),
      "uniform"           = treatment("uniform", list(-1, 1)),
      "truncated normal"  = treatment("normal", list(0, 1), truncation = list(-2, 2)),
      "truncated t"       = treatment("t", list(0, 1, 3), truncation = list(-3, 3)),
      "moment"            = treatment("moment", list(mode = 0.5)),
      "inverse moment"    = treatment("invmoment", list(mode = 0.5, df = 3)),
      "zero normal"       = treatment("normal", list(0, 1)),
      "zero spike"        = treatment("spike", list(0)),
      "spike and t"       = prior_mixture(list(treatment("spike", list(0)), treatment("t", list(0, 1, 3))),
        is_null = c(TRUE, FALSE)),
      "t spike-and-slab"  = prior_spike_and_slab(treatment("t", list(0, 1, 3))),
      "mt"                = prior_factor("mt", list(0, 1, 3), contrast = contrast)
    )
    for(case in names(symmetric)){
      expect_null(on_hg2(symmetric[[case]]), info = paste(contrast, case))
    }

    # not symmetric about zero: refused with the two-level message
    asymmetric <- list(
      "nonzero mean"       = treatment("normal", list(0.5, 1)),
      "one-sided normal"   = treatment("normal", list(0, 1), truncation = list(0, Inf)),
      "shifted t"          = treatment("t", list(0.5, 1, 3)),
      "asymmetric bounds"  = treatment("normal", list(0, 1), truncation = list(-1, 2)),
      "lognormal"          = treatment("lognormal", list(0, 1)),
      "gamma"              = treatment("gamma", list(2, 1)),
      "uniform"            = treatment("uniform", list(0, 1)),
      "shifted moment"     = treatment("moment", list(mode = 0.5, location = 1)),
      "nonzero point"      = treatment("point", list(1)),
      "mixture with gamma" = prior_mixture(list(treatment("spike", list(0)), treatment("gamma", list(2, 1))),
        is_null = c(TRUE, FALSE))
    )
    for(case in names(asymmetric)){
      condition <- expect_error(
        fit_formula(~ h * g2, h = treatment("normal", list(0, 1)), g2 = coded, "h:g2" = asymmetric[[case]]),
        class = "BayesTools_formula_transform_unavailable", info = paste(contrast, case)
      )
      expect_identical(conditionMessage(condition), two_level_message("h:g2", "g2"), info = paste(contrast, case))
      expect_identical(condition$reason, "basis_dependent_factor_prior")
      expect_identical(condition$terms, "h:g2")
      expect_identical(condition$predictors, "g2")
      expect_false(inherits(condition, "BayesTools_ordered_unavailable"))
    }

    # an ordered prior stays refused, also with a two-level coded factor, and is an ordered refusal
    label <- if(contrast == "meandif") "mean-difference" else "orthonormal"
    ordered_prior <- prior_ordered(prior("point", list(0)), allocation = c(.2, .8))
    condition <- expect_error(
      fit_formula(~ o * g2, o = ordered_prior, g2 = coded, "o:g2" = ordered_prior),
      class = "BayesTools_formula_transform_unavailable"
    )
    expect_s3_class(condition, "BayesTools_ordered_unavailable")
    expect_identical(conditionMessage(condition), paste0(
      "The prior of the interaction term 'o:g2' is unavailable: it depends on the basis of the ", label,
      " contrast of 'g2', so it would not treat the levels of 'g2' exchangeably. Use a zero-mean normal ",
      "prior or a zero spike prior, or a mean-difference or orthonormal prior (prior_factor(\"mnormal\", ",
      "\"mt\" or \"mcauchy\", contrast = \"meandif\" or \"orthonormal\")), for 'o:g2'."))
    expect_identical(condition$reason, "basis_dependent_factor_prior")
    expect_identical(condition$terms, "o:g2")
    expect_identical(condition$predictors, "g2")

    # a coded factor with three levels keeps the rotation rule, alone and next to a two-level one
    centred_t <- treatment("t", list(0, 1, 3))
    condition <- expect_error(
      fit_formula(~ h * g3, h = treatment("normal", list(0, 1)), g3 = coded, "h:g3" = centred_t),
      class = "BayesTools_formula_transform_unavailable"
    )
    expect_match(conditionMessage(condition), "depends on the basis of the", fixed = TRUE)
    expect_identical(condition$predictors, "g3")
    expect_null(accepted(~ h * g3, h = treatment("normal", list(0, 1)), g3 = coded,
      "h:g3" = treatment("normal", list(0, 1))))
    condition <- expect_error(
      fit_formula(~ g2 * g3, g2 = coded, g3 = coded, "g2:g3" = centred_t),
      class = "BayesTools_formula_transform_unavailable"
    )
    expect_identical(condition$predictors, c("g2", "g3"))
    expect_identical(condition$terms, "g2:g3")
    expect_null(accepted(~ g2 * g3, g2 = coded, g3 = coded, "g2:g3" = treatment("normal", list(0, 1))))

    # a three-factor term refers to all of its coded factors
    three <- function(prior){
      accepted(~ h * g3 * k, h = treatment("normal", list(0, 1)), g3 = coded, k = treatment("normal", list(0, 1)),
        "h:g3" = treatment("normal", list(0, 1)), "h:k" = treatment("normal", list(0, 1)),
        "g3:k" = treatment("normal", list(0, 1)), "h:g3:k" = prior)
    }
    expect_match(three(centred_t), "depends on the basis of the", fixed = TRUE)
    expect_null(three(treatment("normal", list(0, 1))))
    expect_null(three(prior_factor("mt", list(0, 1, 3), contrast = contrast)))
  }

  # the message of a term with differently coded factors names each contrast
  condition <- expect_error(
    fit_formula(~ g2 * g3, g2 = prior_factor("mnormal", list(0, 1), contrast = "meandif"),
      g3 = prior_factor("mnormal", list(0, 1), contrast = "orthonormal"),
      "g2:g3" = treatment("t", list(0, 1, 3))),
    class = "BayesTools_formula_transform_unavailable"
  )
  expect_identical(conditionMessage(condition), paste0(
    "The prior of the interaction term 'g2:g3' is unavailable: it depends on the basis of the ",
    "mean-difference contrast of 'g2' and the orthonormal contrast of 'g3', so it would not treat ",
    "the levels of 'g2' and 'g3' exchangeably. Use a zero-mean normal prior or a zero spike prior, or a ",
    "mean-difference or orthonormal prior (prior_factor(\"mnormal\", \"mt\" or \"mcauchy\", contrast = ",
    "\"meandif\" or \"orthonormal\")), for 'g2:g3'."))
  expect_identical(condition$predictors, c("g2", "g3"))

  # two two-level coded factors share one sign-only coordinate
  expect_null(accepted(~ g2 * k, g2 = prior_factor("mnormal", list(0, 1), contrast = "meandif"),
    k = prior_factor("mnormal", list(0, 1), contrast = "orthonormal"),
    "g2:k" = treatment("t", list(0, 1, 3))))
})

test_that("formula marginal posteriors accept predictors that enter only interactions", {

  for (design in full_rank_interaction_designs) {

    contrast  <- paste(design, collapse = " + ")
    synthetic <- full_rank_interaction_fit(
      c("a", "b", "c"), design[["main"]], interaction_contrast = design[["interaction"]]
    )
    fit       <- synthetic$fit
    posterior <- synthetic$posterior
    parameter <- synthetic$parameter
    samples   <- as_mixed_posteriors(fit, synthetic$parameters)

    # independent reference: the linear predictor from the fitted term designs
    g_columns     <- grep("^mu_g\\[", colnames(posterior), value = TRUE)
    level_effects <- posterior[, g_columns, drop = FALSE] %*%
      t(attr(attr(fit, "prior_list")$mu_g, "factor_design"))
    slopes <- posterior[, paste0(parameter, "[", 1:3, "]")]

    # `x` has no main-effect term: it is continuous, varied over -1, 0, 1
    # for the interaction and held at 0 for the main effect of `g`
    marginal <- marginal_posterior(
      samples       = samples,
      parameter     = parameter,
      formula       = ~ g + g:x,
      prior_samples = TRUE,
      n_samples     = 100
    )
    expect_identical(
      names(marginal),
      paste0(rep(c("a", "b", "c"), 3), ", ", rep(c("-1", "0", "1"), each = 3), "SD"),
      info = contrast
    )
    for (level_i in 1:3) {
      for (x_i in 1:3) {
        x <- c(-1, 0, 1)[x_i]
        expect_equal(
          as.numeric(marginal[[(x_i - 1) * 3 + level_i]]),
          unname(posterior[, "mu_intercept"] + level_effects[, level_i] + slopes[, level_i] * x),
          tolerance = 1e-12,
          info = paste(contrast, level_i, x)
        )
      }
    }

    main_effect <- marginal_posterior(
      samples       = samples,
      parameter     = "mu_g",
      formula       = ~ g + g:x,
      prior_samples = TRUE,
      n_samples     = 100
    )
    expect_identical(names(main_effect), c("a", "b", "c"), info = contrast)
    for (level_i in 1:3) {
      expect_equal(
        as.numeric(main_effect[[level_i]]),
        unname(posterior[, "mu_intercept"] + level_effects[, level_i]),
        tolerance = 1e-12,
        info = paste(contrast, level_i)
      )
    }
  }

  # a mean-difference factor `g` without a main-effect term takes its fitted
  # levels and contrast from `x:g` (coded by the contrast, since `x` is in
  # the formula); it is omitted (coded as zero) for the main effect of `x`
  synthetic <- full_rank_interaction_fit(c("a", "b", "c"), "meandif", ~ x + g:x)
  posterior <- synthetic$posterior
  parameter <- synthetic$parameter
  samples   <- as_mixed_posteriors(synthetic$fit, synthetic$parameters)
  design    <- attr(attr(synthetic$fit, "prior_list")[[parameter]], "factor_design")
  expect_equal(design, unname(contr.meandif(c("a", "b", "c"))), tolerance = 1e-12)
  level_slopes <- posterior[, paste0(parameter, "[", 1:2, "]")] %*% t(design)
  slope_cells <- marginal_posterior(
    samples       = samples,
    parameter     = parameter,
    formula       = ~ x + g:x,
    prior_samples = TRUE,
    n_samples     = 100
  )
  expect_identical(
    names(slope_cells),
    paste0(rep(c("-1", "0", "1"), 3), "SD, ", rep(c("a", "b", "c"), each = 3))
  )
  expect_equal(
    as.numeric(slope_cells[["1SD, c"]]),
    unname(posterior[, "mu_intercept"] + posterior[, "mu_x"] + level_slopes[, 3]),
    tolerance = 1e-12
  )
  main_effect <- marginal_posterior(
    samples       = samples,
    parameter     = "mu_x",
    formula       = ~ x + g:x,
    prior_samples = TRUE,
    n_samples     = 100
  )
  expect_identical(names(main_effect), c("-1SD", "0SD", "1SD"))
  expect_equal(
    as.numeric(main_effect[["1SD"]]),
    unname(posterior[, "mu_intercept"] + posterior[, "mu_x"]),
    tolerance = 1e-12
  )

  # a treatment factor `h` without a main-effect term takes its fitted levels
  # and contrast from `g:h`: it is held at its reference level `u`
  synthetic <- full_rank_interaction_fit(c("a", "b", "c"), "treatment", ~ g + g:h)
  posterior <- synthetic$posterior
  samples   <- as_mixed_posteriors(synthetic$fit, synthetic$parameters)
  cells <- marginal_posterior(
    samples       = samples,
    parameter     = synthetic$parameter,
    formula       = ~ g + g:h,
    prior_samples = TRUE,
    n_samples     = 100
  )
  expect_identical(names(cells), c("a, u", "b, u", "c, u", "a, v", "b, v", "c, v"))
  expect_equal(
    as.numeric(cells[["c, v"]]),
    unname(posterior[, "mu_intercept"] + posterior[, "mu_g[2]"] + posterior[, "mu_g__xXx__h[3]"]),
    tolerance = 1e-12
  )
  main_effect <- marginal_posterior(
    samples       = samples,
    parameter     = "mu_g",
    formula       = ~ g + g:h,
    prior_samples = TRUE,
    n_samples     = 100
  )
  expect_identical(
    as.character(attr(main_effect, "data")$h),
    rep("u", 3)
  )
  expect_equal(
    as.numeric(main_effect[["b"]]),
    unname(posterior[, "mu_intercept"] + posterior[, "mu_g[1]"]),
    tolerance = 1e-12
  )
})


test_that("JAGS_evaluate_formula codes indicator-coded terms as fitted, also for draws without a fit", {

  # With R coding, in `~ x + g:z + x:g`, `g:z` precedes `x:g` and codes `g` by
  # level indicators, so it records the independent coding of `g`; `x:g` codes
  # `g` by its fitted contrast. Evaluation through the fitted design (attached to
  # the draws, or built by JAGS_formula_draws() for draws without a fit)
  # reproduces the fitted JAGS data columns.
  data <- data.frame(
    x = c(-2, -1, 1, 2, 3, 4, 0.5, -0.5, 1.5),
    z = c(0.3, -1, 2, 1, -0.5, 0.7, 1.1, -0.2, 0.4),
    g = factor(rep(c("a", "b", "c"), 3), levels = c("a", "b", "c"))
  )
  normal <- prior("normal", list(0, 1))
  term_priors <- list(
    treatment = list(
      "g:z" = prior_factor("normal", list(0, 1), contrast = "treatment"),
      "x:g" = prior_factor("normal", list(0, 1), contrast = "treatment")
    ),
    meandif = list(
      "g:z" = prior_factor("normal", list(0, 1), contrast = "independent"),
      "x:g" = prior_factor("mnormal", list(0, 1), contrast = "meandif")
    )
  )

  for (contrast in names(term_priors)) {
    formula_result <- JAGS_formula(
      R_coded(~ x + g:z + x:g), "mu", data,
      c(list(intercept = normal, x = normal), term_priors[[contrast]])
    )
    prior_list <- formula_result$prior_list
    expect_identical(
      attr(prior_list$mu_g__xXx__z, "factor_contrasts"),
      c(g = "contr.independent"),
      info = contrast
    )
    expect_identical(
      attr(prior_list$mu_x__xXx__g, "factor_contrasts"),
      c(g = paste0("contr.", contrast)),
      info = contrast
    )

    # reference: the fitted JAGS data columns times the coefficients
    coefficients <- list(
      mu_intercept = 0.5,
      mu_x         = -0.25,
      mu_g__xXx__z = c(0.3, -0.6, 0.9),
      mu_x__xXx__g = c(0.4, -0.8)
    )
    expected <- coefficients$mu_intercept +
      coefficients$mu_x * formula_result$data$mu_data_x +
      drop(formula_result$data$mu_data_g__xXx__z %*% coefficients$mu_g__xXx__z) +
      drop(formula_result$data$mu_data_x__xXx__g %*% coefficients$mu_x__xXx__g)
    posterior <- coda::mcmc(matrix(
      unlist(coefficients, use.names = FALSE),
      nrow = 1,
      dimnames = list(NULL, c(
        "mu_intercept", "mu_x",
        paste0("mu_g__xXx__z[", 1:3, "]"),
        paste0("mu_x__xXx__g[", 1:2, "]")
      ))
    ))

    attr(posterior, "formula_design") <- list(mu = formula_result$formula_design)
    prediction <- JAGS_evaluate_formula(posterior, ~ x + g:z + x:g, "mu", data, prior_list)
    expect_equal(unname(drop(prediction)), unname(expected), tolerance = 1e-12, info = contrast)

    # draws without a fit evaluate through the design JAGS_formula_draws() builds
    formula_draws <- JAGS_formula_draws(
      as.matrix(posterior), R_coded(~ x + g:z + x:g), "mu", data,
      c(list(intercept = normal, x = normal), term_priors[[contrast]])
    )
    draws_prediction <- JAGS_evaluate_formula(formula_draws, ~ x + g:z + x:g, "mu", data, prior_list)
    expect_equal(unname(drop(draws_prediction)), unname(expected), tolerance = 1e-12, info = contrast)
  }

  # declared coding codes `g` of `g:z` by its treatment contrast as well, and
  # evaluates through the same design
  declared <- suppressMessages(JAGS_formula(
    ~ x + g:z + x:g, "mu", data, c(list(intercept = normal, x = normal), term_priors$treatment)
  ), classes = "BayesTools_formula_reference_zero")
  expect_identical(attr(declared$prior_list$mu_g__xXx__z, "factor_contrasts"), c(g = "contr.treatment"))
  expect_equal(unname(declared$data$mu_data_g__xXx__z),
    unname(stats::contr.treatment(3)[as.integer(data$g), ] * data$z), tolerance = 0)
  declared_draws <- coda::mcmc(matrix(c(0.5, -0.25, -0.6, 0.9, 0.4, -0.8), nrow = 1,
    dimnames = list(NULL, c("mu_intercept", "mu_x", "mu_g__xXx__z[1]", "mu_g__xXx__z[2]",
      "mu_x__xXx__g[1]", "mu_x__xXx__g[2]"))))
  attr(declared_draws, "formula_design") <- list(mu = declared$formula_design)
  expect_equal(
    unname(drop(JAGS_evaluate_formula(declared_draws, ~ x + g:z + x:g, "mu", data, declared$prior_list))),
    0.5 - 0.25 * data$x + c(0, -0.6, 0.9)[as.integer(data$g)] * data$z +
      c(0, 0.4, -0.8)[as.integer(data$g)] * data$x,
    tolerance = 1e-12
  )
})
