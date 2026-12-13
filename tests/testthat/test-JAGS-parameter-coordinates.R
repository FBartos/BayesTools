skip_if_not_test_profile("unit")

test_that("coordinate dimensions preserve sampled array extents per base", {

  columns <- c(
    "theta", "v[4]", "m[2,1]", "v[2]", "m[1,3]", "cube[2,1,4]"
  )
  coordinates <- .bt_build_parameter_coordinates(
    columns = columns,
    prior_list = list(fixed = prior("point", list(2)))
  )
  expect_identical(coordinates$coordinate_name, c(columns, "fixed"))
  expect_identical(
    coordinates$dimensions,
    c("", "4", "2x3", "4", "2x3", "2x1x4", "")
  )
  expect_identical(
    .bt_build_parameter_coordinates(
      character(), prior_list = list(fixed = prior("point", list(2)))
    )$dimensions,
    ""
  )
})

test_that("parameter map and coordinate schemas are explicit and versioned", {

  map_schema <- parameter_map_schema()
  schema <- parameter_coordinates_schema()
  expect_identical(map_schema$schema_version, .bt_parameter_map_version)
  expect_identical(
    schema$field,
    c(
      "coordinate_name", "monitor_name", "formula_parameter", "role",
      "random_block", "random_name", "term", "column", "index", "dimensions",
      "fitted_scale", "monitor_status", "fixed_value", "display_label",
      "random_grouping", "random_structure", "internal", "convergence_role"
    )
  )
  expect_identical(schema$type[schema$field == "internal"], "logical")
  expect_identical(schema$type[nrow(schema)], "character")
  expect_identical(anyDuplicated(schema$field), 0L)
})

test_that("fitted coordinates classify concrete random coordinates exactly", {

  data <- data.frame(
    x = c(1, 2, 3, 4),
    id = factor(c("a", "a", "b", "b"))
  )
  formula_result <- JAGS_formula(
    formula = ~ 1 + diag(0 + x | id),
    parameter = "mu",
    data = data,
    prior_list = list(intercept = prior("normal", list(0, 1))),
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
  columns <- c(
    "mu_intercept",
    "mu__xREx__id_x",
    "mu__xREx__id_xRE_Zx[1,1]",
    "mu__xREx__id_xRE_COEFx[1,1]"
  )
  coordinates <- build_test_parameter_coordinates(
    columns = columns,
    monitor_names = c(
      "mu_intercept",
      "mu__xREx__id_x",
      "mu__xREx__id_xRE_Zx",
      "mu__xREx__id_xRE_COEFx"
    ),
    prior_list = formula_result$prior_list,
    formula_design = list(mu = formula_result$formula_design),
    formula_scale = list(mu = formula_result$formula_scale)
  )

  expect_s3_class(coordinates, "BayesTools_parameter_coordinates")
  expect_identical(coordinates$coordinate_name, columns)
  expect_identical(anyDuplicated(coordinates$coordinate_name), 0L)
  expect_identical(
    coordinates$role,
    c(
      "fixed_coefficient",
      "random_sd",
      "random_latent",
      "random_group_coefficient"
    )
  )
  expect_identical(
    coordinates$fitted_scale,
    c(
      "fitted_standardized",
      "fitted_covariance",
      "unit_latent",
      "fitted_standardized"
    )
  )
  expect_identical(coordinates$internal, c(FALSE, FALSE, TRUE, TRUE))
  expect_identical(coordinates$random_block, c("", "id", "id", "id"))
  expect_identical(coordinates$column, c("mu_intercept", "x", "x", "x"))
  expect_identical(
    coordinates$display_label,
    c(
      "(mu) intercept",
      "(mu) id: sd(x)",
      "(mu) z(id[a], x)",
      "(mu) coef(id[a], x)"
    )
  )
})

test_that("coordinate map keeps LKJ primitives internal to their random block", {

  data <- data.frame(
    group = factor(
      c("sensitivity", "specificity", "sensitivity", "specificity"),
      levels = c("sensitivity", "specificity")
    ),
    study = factor(c("a", "a", "b", "b"))
  )
  formula_result <- JAGS_formula(
    formula = ~ 1 + us(0 + group | study),
    parameter = "mu",
    data = data,
    prior_list = list(intercept = prior("normal", list(0, 1))),
    prior_random = prior_random(
      study = random_block(
        sd = prior("gamma", list(2, 2)),
        covariance = random_covariance(cor = prior_lkj(eta = 1)),
        monitor = random_monitor(lkj_primitives = TRUE),
        contrasts = c(group = "independent")
      )
    )
  )
  random_term <- formula_result$formula_design$random_effects[[1L]]
  coordinate_names <- c(
    random_term$correlation$primitive_names,
    random_term$correlation$cpc_names
  )
  coordinates <- build_test_parameter_coordinates(
    columns = coordinate_names,
    prior_list = formula_result$prior_list,
    formula_design = list(mu = formula_result$formula_design)
  )

  expect_identical(
    random_term$sd_leaves$leaf_terms_by_column,
    c("group[sensitivity]", "group[specificity]")
  )
  expect_identical(random_term$contrast_owner, "random_block")
  expect_identical(coordinates$coordinate_name, coordinate_names)
  expect_identical(
    coordinates$role,
    rep("random_correlation_coordinate", length(coordinate_names))
  )
  expect_identical(coordinates$formula_parameter, rep("mu", length(coordinate_names)))
  expect_identical(coordinates$random_block, rep("study", length(coordinate_names)))
  expect_identical(coordinates$random_name, rep("study", length(coordinate_names)))
  expect_identical(coordinates$random_grouping, rep("study", length(coordinate_names)))
  expect_identical(coordinates$random_structure, rep("us", length(coordinate_names)))
  expect_identical(coordinates$fitted_scale, rep("unitless", length(coordinate_names)))
  expect_true(all(coordinates$internal))
})

test_that("Dirichlet auxiliary coordinates remain coordinate-only", {

  prior_list <- list(
    weights = prior("dirichlet", list(alpha = c(2, 3)))
  )
  columns <- c(
    "weights[1]",
    "weights[2]",
    "prior_par_eta_weights[1]",
    "prior_par_eta_weights[2]"
  )
  coordinates <- build_test_parameter_coordinates(
    columns = columns,
    prior_list = prior_list
  )
  catalog <- .bt_build_parameter_catalog(
    coordinates = coordinates,
    prior_list = prior_list
  )

  expect_identical(
    coordinates$internal,
    c(FALSE, FALSE, TRUE, TRUE)
  )
  expect_identical(
    catalog$quantities$canonical_name,
    c("weights[1]", "weights[2]")
  )
})

test_that("ordered-allocation and weight-function helpers remain coordinate-only", {

  data <- data.frame(
    f = ordered(rep(c("low", "mid", "high"), 4), levels = c("low", "mid", "high"))
  )
  formula_result <- JAGS_formula(
    ~ f, "mu", data = data,
    prior_list = list(
      intercept = prior("normal", list(0, 1)),
      f = prior_ordered(prior("normal", list(0, 1)))
    )
  )
  ordered_prior_list <- formula_result$prior_list
  eta_name <- .JAGS_prior_dirichlet_eta_name(
    .prior_ordered_dirichlet_records(ordered_prior_list$mu_f)[[1L]]$node
  )
  expect_true(eta_name %in% JAGS_to_monitor(ordered_prior_list))
  ordered_columns <- c(
    "mu_intercept", "mu_f[1]", "mu_f[2]", "mu_f_ordered_total",
    paste0(eta_name, "[", 1:2, "]")
  )
  ordered_samples <- matrix(
    c(0.1, 0.2, 0.3, 0.5, 1.5, 2.5),
    nrow = 1L,
    dimnames = list(NULL, ordered_columns)
  )

  weightfunction_prior_list <- list(
    mu = prior("normal", list(0, 1)),
    omega = prior_weightfunction(steps = c(0.025, 0.05))
  )
  expect_true("eta" %in% JAGS_to_monitor(weightfunction_prior_list))
  weightfunction_columns <- c(
    "mu", paste0("omega[", 1:3, "]"), paste0("eta[", 1:3, "]")
  )
  weightfunction_samples <- matrix(
    c(0.1, 1, 0.6, 0.3, 0.4, 0.3, 0.3),
    nrow = 1L,
    dimnames = list(NULL, weightfunction_columns)
  )

  cases <- list(
    ordered = list(
      samples = ordered_samples,
      prior_list = ordered_prior_list,
      formula_design = list(mu = formula_result$formula_design),
      private = paste0(eta_name, "[", 1:2, "]")
    ),
    weightfunction = list(
      samples = weightfunction_samples,
      prior_list = weightfunction_prior_list,
      formula_design = NULL,
      private = paste0("eta[", 1:3, "]")
    )
  )
  for(case in names(cases)){
    input <- cases[[case]]
    fit <- .parameter_catalog_test_fit(
      coda::mcmc.list(coda::mcmc(input$samples)),
      prior_list = input$prior_list,
      formula_design = input$formula_design
    )
    coordinates <- parameter_coordinates(fit)
    private <- coordinates$coordinate_name %in% input$private
    expect_identical(sum(private), length(input$private), info = case)
    expect_true(all(coordinates$internal[private]), info = case)
    expect_false(any(coordinates$internal[!private]), info = case)
    expect_false(
      any(input$private %in% parameter_catalog(fit)$quantities$canonical_name),
      info = case
    )
    expect_false(
      any(input$private %in% colnames(JAGS_materialize_draws(fit)[[1L]])),
      info = case
    )
  }
})

test_that("formula metadata exposes exact LKJ primitive coordinate priors", {

  data <- data.frame(
    group = factor(rep(c("a", "b", "c"), 2L)),
    study = factor(rep(c("s1", "s2"), each = 3L))
  )
  formula_result <- JAGS_formula(
    formula = ~ 1 + us(0 + group | study),
    parameter = "mu",
    data = data,
    prior_list = list(intercept = prior("normal", list(0, 1))),
    prior_random = prior_random(
      study = random_block(
        sd = prior("gamma", list(2, 2)),
        covariance = random_covariance(cor = prior_lkj(eta = 2)),
        contrasts = c(group = "independent")
      )
    )
  )
  random_term <- formula_result$formula_design$random_effects[[1L]]
  columns <- c(
    "mu_intercept",
    random_term$sd_parameter_names,
    random_term$correlation$primitive_names
  )
  posterior <- matrix(
    0.5,
    nrow = 2L,
    ncol = length(columns),
    dimnames = list(NULL, columns)
  )
  fit <- list(
    mcmc = coda::mcmc.list(coda::mcmc(posterior)),
    monitor = columns,
    sample = nrow(posterior)
  )
  class(fit) <- "BayesTools_fit"
  attr(fit, "prior_list") <- formula_result$prior_list
  attr(fit, "formula_design") <- list(mu = formula_result$formula_design)
  attr(fit, "formula_scale") <- list(mu = formula_result$formula_scale)
  fit <- attach_test_parameter_map(fit, monitor_names = columns)

  coordinate_priors <- JAGS_formula_internal_coordinate_priors(fit)
  alpha <- vapply(
    coordinate_priors,
    function(x) x$parameters$alpha,
    numeric(1)
  )

  expect_identical(
    names(coordinate_priors),
    random_term$correlation$primitive_names
  )
  expect_equal(unname(alpha), c(2.5, 2.5, 2))
  expect_true(all(vapply(coordinate_priors, is.prior, logical(1))))
  expect_true(all(vapply(coordinate_priors, function(x) {
    identical(x$distribution, "beta") &&
      identical(x$parameters$alpha, x$parameters$beta)
  }, logical(1))))
})

test_that("coordinate map owns random SD spike-and-slab auxiliaries", {

  data <- data.frame(
    x_fac3 = factor(
      c("A", "B", "C", "A", "B", "C"),
      levels = c("A", "B", "C")
    ),
    id = factor(c("one", "one", "one", "two", "two", "two"))
  )
  formula_result <- JAGS_formula(
    formula = ~ -1 + x_fac3 + (x_fac3 - 1 || id),
    parameter = "mu",
    data = data,
    prior_list = list(
      x_fac3 = prior_factor(
        "normal",
        list(0, 1),
        contrast = "independent"
      )
    ),
    prior_random = prior_random(
      id = random_block(
        sd = prior_spike_and_slab(
          prior("normal", list(0, 1), list(0, 1))
        )
      )
    )
  )
  random_term <- formula_result$formula_design$random_effects[[1L]]
  sd_names <- random_term$sd_parameter_names
  sd_columns <- random_term$sd_leaves$column_names
  n_sd <- length(sd_names)
  expect_identical(
    random_term$sd_leaves$leaf_terms_by_column,
    paste0("x_fac3[", levels(data$x_fac3), "]")
  )
  sd_base <- unique(BayesTools:::.bt_parameter_coordinates_base(sd_names))
  expect_length(sd_base, 1L)

  columns <- c(
    paste0(sd_base, "_indicator"),
    paste0(sd_base, "_inclusion"),
    sd_names,
    paste0(sd_base, "_variable[", seq_along(sd_names), "]")
  )
  coordinates <- build_test_parameter_coordinates(
    columns = columns,
    monitor_names = c(
      paste0(sd_base, "_indicator"),
      paste0(sd_base, "_inclusion"),
      sd_base,
      paste0(sd_base, "_variable")
    ),
    prior_list = formula_result$prior_list,
    formula_design = list(mu = formula_result$formula_design)
  )
  coordinates <- coordinates[
    match(columns, coordinates$coordinate_name),
    ,
    drop = FALSE
  ]

  expect_identical(
    coordinates$role,
    c(
      "random_inclusion_indicator",
      "random_inclusion_probability",
      rep("random_sd", n_sd),
      rep("random_sd_variable", n_sd)
    )
  )
  expect_identical(coordinates$random_block, rep("id", length(columns)))
  expect_identical(coordinates$formula_parameter, rep("mu", length(columns)))
  expect_identical(
    coordinates$fitted_scale,
    c(
      "unitless",
      "unitless",
      rep("fitted_covariance", 2L * n_sd)
    )
  )
  expect_identical(
    coordinates$column,
    c("", "", sd_columns, sd_columns)
  )
  expect_identical(
    coordinates$internal,
    c(TRUE, TRUE, rep(FALSE, n_sd), rep(TRUE, n_sd))
  )
})

test_that("coordinate labels do not overwrite fixed scale formatting", {

  interaction_prior <- prior("normal", list(0, 1))
  attr(interaction_prior, "parameter") <- "mu"
  log_intercept_prior <- prior("normal", list(0, 1))
  attr(log_intercept_prior, "parameter") <- "log_sigma"
  prior_list <- list(
    mu_x__xXx__z = interaction_prior,
    log_sigma_intercept = log_intercept_prior
  )
  coordinate_names <- names(prior_list)
  coordinates <- build_test_parameter_coordinates(
    columns = coordinate_names,
    prior_list = prior_list
  )

  expect_identical(
    coordinates$display_label,
    c("(mu) x:z", "(log_sigma) intercept")
  )

  # original-scale tables show the exponentiated log intercept
  parts <- BayesTools:::.bt_parameter_coordinates_row_label_parts(
    coordinates = coordinates,
    prior_list = prior_list,
    formula_design = NULL
  )
  expect_identical(
    BayesTools:::.bt_label(
      BayesTools:::.bt_label_parts_log_intercept(
        parts,
        list(log_sigma = structure(list(), log_intercept = TRUE))
      ),
      "table"
    ),
    c("(mu) x:z", "(log_sigma) exp(intercept)")
  )
})

test_that("parameter-map accessors reject missing and malformed fitted objects", {

  samples <- coda::mcmc(matrix(
    1:4,
    ncol = 1L,
    dimnames = list(NULL, "theta")
  ))
  fit <- test_fit_from_chains(samples)
  attr(fit, "prior_list") <- list(theta = prior("normal", list(0, 1)))

  expect_error(
    parameter_map(fit),
    "Refit the model",
    class = "BayesTools_refit_required"
  )

  fit <- attach_test_parameter_map(fit)
  fit <- .bt_attach_draw_geometry(fit)
  fit <- .bt_attach_fit_contract(fit)
  map <- parameter_map(fit)
  coordinates <- parameter_coordinates(fit)
  catalog <- parameter_catalog(fit)
  expect_null(attr(fit, "parameter_registry", exact = TRUE))
  expect_null(attr(fit, "parameter_catalog", exact = TRUE))
  expect_identical(names(map), c(
    "schema_version", "coordinates", "quantities", "aliases", "relationships"
  ))
  expect_identical(map$coordinates, coordinates)
  expect_identical(map$quantities, catalog$quantities)
  expect_identical(map$relationships, catalog$relationships)
  expect_identical(map$aliases, catalog$aliases)
  expect_identical(JAGS_fit_contract(fit)$parameter_map_version,
                   map$schema_version)
  expect_identical(coordinates$coordinate_name, "theta")
  expect_identical(coordinates$role, "parameter")

  malformed <- coordinates
  malformed$coordinate_name <- ""
  map$coordinates <- malformed
  attr(fit, "parameter_map") <- map
  expect_error(
    parameter_coordinates(fit),
    "unique, non-missing coordinate names"
  )
})

test_that("parameter map validates semantic dependencies atomically", {

  map <- .bt_build_parameter_map(columns = "theta")
  broken <- map
  broken$quantities$extraction_key[[1L]] <- list(
    type = "factor_level",
    dependencies = "missing_coordinate",
    weights = 1
  )

  expect_error(
    .bt_validate_parameter_map(broken),
    "unknown coordinate dependencies: 'missing_coordinate'"
  )
})

test_that("structural point parameters are registered when JAGS omits them", {

  coordinates <- build_test_parameter_coordinates(
    columns = "theta",
    prior_list = list(
      theta = prior("normal", list(0, 1)),
      fixed = prior("point", list(0))
    )
  )

  fixed <- coordinates[coordinates$coordinate_name == "fixed", , drop = FALSE]
  expect_equal(nrow(fixed), 1L)
  expect_identical(fixed$monitor_status, "structural")
  expect_identical(fixed$fixed_value, 0)
  expect_identical(fixed$role, "parameter")
  expect_false(fixed$internal)

  monitored <- build_test_parameter_coordinates(
    columns = c("theta", "fixed"),
    monitor_names = c("theta", "fixed"),
    prior_list = list(
      theta = prior("normal", list(0, 1)),
      fixed = prior("point", list(0))
    )
  )
  fixed_monitored <- monitored[
    monitored$coordinate_name == "fixed",
    ,
    drop = FALSE
  ]
  expect_identical(fixed_monitored$monitor_status, "structural")
  expect_identical(fixed_monitored$fixed_value, 0)
})

test_that("point priors with expression locations are derived coordinates", {

  prior_list <- list(
    a = prior("normal", list(0, 1)),
    b = prior("point", list(location = expression(a)))
  )
  expect_identical(JAGS_to_monitor(prior_list), c("a", "b"))

  map <- .bt_build_parameter_map(
    columns = c("a", "b"),
    prior_list = prior_list
  )
  derived <- map$coordinates[map$coordinates$coordinate_name == "b", ]
  expect_identical(derived$monitor_status, "sampled")
  expect_identical(derived$fixed_value, NA_real_)
  quantity <- map$quantities[map$quantities$canonical_name == "b", ]
  expect_identical(quantity$status, "derived")
  expect_identical(quantity$fixed_value, NA_real_)

  # An unmonitored deterministic node is not a structural constant.
  unmonitored <- .bt_build_parameter_map(columns = "a", prior_list = prior_list)
  expect_false("b" %in% unmonitored$coordinates$coordinate_name)

  fit <- .parameter_catalog_test_fit(
    coda::mcmc.list(coda::mcmc(cbind(a = c(-1, 0.5), b = c(-1, 0.5)))),
    prior_list = prior_list
  )
  expect_identical(
    as.numeric(parameter_draws(
      fit,
      parameter_catalog_resolve(parameter_catalog(fit), "b")
    )[[1L]][, 1L]),
    c(-1, 0.5)
  )
})

test_that("structural coordinates retain exact scalar and vector values", {

  factor_prior <- prior_factor(
    "point",
    list(location = -2),
    contrast = "treatment"
  )
  factor_prior <- prior_factor_levels(factor_prior, 3L)
  coordinates <- build_test_parameter_coordinates(
    columns = "theta",
    prior_list = list(
      theta = prior("normal", list(0, 1)),
      scalar = prior("point", list(3.5)),
      vector = prior("mpoint", list(location = 2, K = 3)),
      factor = factor_prior
    )
  )

  structural <- coordinates[coordinates$monitor_status == "structural", ]
  expect_identical(
    structural$coordinate_name,
    c("scalar", "vector[1]", "vector[2]", "vector[3]", "factor[1]", "factor[2]")
  )
  expect_identical(structural$fixed_value, c(3.5, 2, 2, 2, -2, -2))
  expect_true(all(is.na(coordinates$fixed_value[coordinates$monitor_status == "sampled"])))
})

test_that("coordinate map prevents random-block ownership collisions", {

  short_term <- list(
    parameter_stem = "mu__xREx__a",
    parameter = "mu",
    block_name = "a",
    group_label = "group_a",
    has_explicit_name = TRUE,
    structure = "diag",
    column_names = "intercept",
    sd_parameter_names = "mu__xREx__a_intercept",
    sd_leaves = structure(
      list(leaf_terms = c(mu__xREx__a_intercept = "intercept")),
      class = c("BayesTools_random_effect_sd_leaves", "list")
    ),
    group_levels = "one"
  )
  long_term <- list(
    parameter_stem = "mu__xREx__a_b",
    parameter = "mu",
    block_name = "a_b",
    group_label = "group_a_b",
    has_explicit_name = TRUE,
    structure = "diag",
    column_names = "intercept",
    sd_parameter_names = "mu__xREx__a_b_intercept",
    sd_leaves = structure(
      list(leaf_terms = c(mu__xREx__a_b_intercept = "intercept")),
      class = c("BayesTools_random_effect_sd_leaves", "list")
    ),
    group_levels = "one"
  )
  formula_design <- list(
    mu = structure(
      list(
        parameter = "mu",
        name_map = .bt_formula_name_map_empty(),
        random_effects = list(short_term, long_term)
      ),
      class = c("BayesTools_formula_design", "list")
    )
  )
  columns <- c(
    "mu_intercept",
    "mu__xREx__a_intercept",
    "mu__xREx__a_b_intercept"
  )
  coordinates <- build_test_parameter_coordinates(
    columns = columns,
    formula_design = formula_design
  )

  expect_identical(coordinates$random_block, c("", "a", "a_b"))

  samples <- matrix(
    seq_len(6L),
    nrow = 2L,
    dimnames = list(NULL, columns)
  )
  removed <- BayesTools:::.bt_random_effect_summary_filter_raw_columns(
    model_samples = samples,
    coordinates = coordinates,
    remove_random_effects = "a"
  )
  expect_identical(
    colnames(removed),
    c("mu_intercept", "mu__xREx__a_b_intercept")
  )
})

test_that("allocation inclusion indicators stay internal coordinates", {

  data <- data.frame(
    study = factor(c("a", "a", "b", "b")),
    esid = factor(seq_len(4L))
  )
  formula_result <- JAGS_formula(
    formula = ~ 1 +
      random(1 | study, name = "study", covariance = "diag") +
      random(1 | esid, name = "esid", covariance = "diag"),
    parameter = "mu",
    data = data,
    prior_list = list(intercept = prior("normal", list(0, 1))),
    prior_random = prior_random(
      allocation = random_variance_allocation(
        name = "split",
        terms = c(study = "study", esid = "esid"),
        sd = prior("gamma", list(2, 2)),
        inclusion = list(
          study = prior("spike", list(location = 0.5)),
          esid = prior("spike", list(location = 0.5))
        )
      )
    )
  )
  allocation <- formula_result$formula_design$random_allocations[[1L]]
  gates <- .bt_random_variance_allocation_inclusion_indicator_names(
    list(mu = formula_result$formula_design)
  )
  columns <- c(
    "mu_intercept",
    allocation$source$name,
    paste0(allocation$weight_name, "[", 1:2, "]"),
    gates
  )
  coordinates <- build_test_parameter_coordinates(
    columns = columns,
    prior_list = formula_result$prior_list,
    formula_design = list(mu = formula_result$formula_design)
  )
  allocation_columns <- setdiff(columns, "mu_intercept")

  expect_true(all(coordinates$role[coordinates$coordinate_name %in% allocation_columns] == "allocation"))
  expect_true(all(coordinates$internal[coordinates$coordinate_name %in% allocation_columns]))
  expect_false(coordinates$internal[coordinates$coordinate_name == "mu_intercept"])
})

test_that("coordinate schema validation rejects malformed tables", {

  coordinates <- build_test_parameter_coordinates(columns = "theta")
  extra <- coordinates
  extra$extra <- "x"
  expect_error(
    .bt_validate_parameter_coordinates(extra),
    "malformed"
  )

  numeric_name <- coordinates
  numeric_name$coordinate_name <- 1
  expect_error(
    .bt_validate_parameter_coordinates(numeric_name),
    "unique, non-missing coordinate names"
  )
})


test_that("the parameter-map cache is session-local and never saved with a fit", {

  samples <- coda::mcmc(matrix(
    1:4,
    ncol = 1L,
    dimnames = list(NULL, "theta")
  ))
  fit <- test_fit_from_chains(samples)
  attr(fit, "prior_list") <- list(theta = prior("normal", list(0, 1)))
  fit <- attach_test_parameter_map(fit)
  fit <- .bt_attach_draw_geometry(fit)
  fit <- .bt_attach_fit_contract(fit)
  map <- parameter_map(fit)

  # Nothing cacheable may be attached to the object: a cache stored there is
  # serialized into every saved fit and replayed on load, long after the
  # packages that filled it have changed.
  expect_null(attr(map, "runtime_cache", exact = TRUE))
  expect_type(attr(map, "runtime_cache_id", exact = TRUE), "character")

  BayesTools::parameter_map_cache(
    map, provider = "TestPkg", key = "k", compute = function() "stored"
  )
  saved <- serialize(fit, NULL)
  # (grepRaw() searches the bytes; grepl() on rawToChar() output misses the
  # value in a UTF-8 locale, where the serialized bytes are an invalid string)
  expect_length(grepRaw("stored", saved, fixed = TRUE), 0L)

  # A session that never saw this fit holds no entry for it, so the value is
  # recomputed rather than replayed from whenever the fit was written. (A
  # round trip inside one session does legitimately reuse the live entry: the
  # id still points at it and the map tables are unchanged.)
  withr::defer({
    .BayesTools_private$parameter_map_cache <- NULL
    .BayesTools_private$parameter_map_cache_order <- NULL
  })
  .BayesTools_private$parameter_map_cache <- NULL
  .BayesTools_private$parameter_map_cache_order <- NULL

  reloaded <- unserialize(saved)
  expect_identical(
    BayesTools::parameter_map_cache(
      parameter_map(reloaded), provider = "TestPkg", key = "k",
      compute = function() "recomputed"
    ),
    "recomputed"
  )
})


test_that("parameter_map_cache recomputes when its key or the map changes", {

  samples <- coda::mcmc(matrix(
    1:4,
    ncol = 1L,
    dimnames = list(NULL, "theta")
  ))
  fit <- test_fit_from_chains(samples)
  attr(fit, "prior_list") <- list(theta = prior("normal", list(0, 1)))
  fit <- attach_test_parameter_map(fit)
  fit <- .bt_attach_draw_geometry(fit)
  fit <- .bt_attach_fit_contract(fit)

  calls <- 0L
  ask <- function(map, key){
    BayesTools::parameter_map_cache(
      map, provider = "TestPkg", key = key,
      compute = function(){ calls <<- calls + 1L; paste0("value-", calls) }
    )
  }

  map <- parameter_map(fit)
  expect_identical(ask(map, "a"), "value-1")
  expect_identical(ask(map, "a"), "value-1")
  expect_identical(calls, 1L)

  # a different key is a different derivation, even for the same map
  expect_identical(ask(map, "b"), "value-2")
  expect_identical(ask(map, "a"), "value-3")

  # providers cannot read or clobber one another
  expect_identical(
    BayesTools::parameter_map_cache(
      map, provider = "OtherPkg", key = "a", compute = function() "other"
    ),
    "other"
  )
  expect_identical(ask(map, "a"), "value-3")

  # replacing the map's tables invalidates every provider's entry, including
  # entries BayesTools did not create
  replaced <- fit
  attr(replaced, "parameter_map")$quantities$display_label[[1L]] <- "relabelled"
  expect_identical(ask(parameter_map(replaced), "a"), "value-4")
  expect_identical(
    BayesTools::parameter_map_cache(
      parameter_map(replaced), provider = "OtherPkg", key = "a",
      compute = function() "other-recomputed"
    ),
    "other-recomputed"
  )

  # A caller can also replace a returned map table without another fit accessor.
  direct_map <- parameter_map(replaced)
  direct_map$quantities$display_label[[1L]] <- "directly relabelled"
  expect_identical(ask(direct_map, "a"), "value-5")
  expect_identical(ask(direct_map, "a"), "value-5")
  expect_identical(
    BayesTools::parameter_map_cache(
      direct_map, provider = "OtherPkg", key = "a",
      compute = function() "other-directly-recomputed"
    ),
    "other-directly-recomputed"
  )
  malformed <- direct_map
  malformed$coordinates$coordinate_name[1L] <- NA_character_
  expect_error(ask(malformed, "a"), "unique, non-missing coordinate names")

  # A live cache never makes unsupported schema metadata acceptable.
  malformed_schema <- direct_map
  malformed_schema$schema_version <- NA_integer_
  expect_error(ask(malformed_schema, "a"), "Saved version: unknown.", fixed = TRUE, class = "BayesTools_refit_required")
  malformed_fit <- replaced
  attr(malformed_fit, "parameter_map") <- malformed_schema
  expect_error(parameter_map(malformed_fit), "Saved version: unknown.", fixed = TRUE, class = "BayesTools_refit_required")
  malformed_names <- direct_map
  malformed_names$extra <- TRUE
  expect_error(ask(malformed_names, "a"), "metadata are missing, malformed, or unsupported")
  attr(malformed_fit, "parameter_map") <- unclass(direct_map)
  expect_error(parameter_map(malformed_fit), "metadata are missing, malformed, or unsupported")
})

test_that("the parameter-map registry is bounded and evicts the oldest map first", {

  withr::defer({
    .BayesTools_private$parameter_map_cache <- NULL
    .BayesTools_private$parameter_map_cache_order <- NULL
  })
  .BayesTools_private$parameter_map_cache <- NULL
  .BayesTools_private$parameter_map_cache_order <- NULL
  limit <- BayesTools:::.bt_parameter_map_cache_limit()
  ids <- paste0("evict-", seq_len(limit + 3L))
  for(id in ids){
    BayesTools:::.bt_parameter_map_cache(structure(list(), runtime_cache_id = id))
  }
  held <- ls(BayesTools:::.bt_parameter_map_cache_registry())
  expect_length(held, limit)
  expect_false(any(ids[1:3] %in% held))
  expect_true(all(ids[-(1:3)] %in% held))
  expect_identical(.BayesTools_private$parameter_map_cache_order, ids[-(1:3)])

  # A hit does no bookkeeping: looking an old entry up again does not protect
  # it from eviction (insertion order, not recency).
  BayesTools:::.bt_parameter_map_cache(structure(list(), runtime_cache_id = ids[[4L]]))
  BayesTools:::.bt_parameter_map_cache(structure(list(), runtime_cache_id = "evict-new"))
  held <- ls(BayesTools:::.bt_parameter_map_cache_registry())
  expect_length(held, limit)
  expect_false(ids[[4L]] %in% held)
  expect_true("evict-new" %in% held)
})

test_that("fixed coordinates are on the standardized scale only when their design involves a standardized predictor", {

  data <- data.frame(
    x = c(1, 2, 3, 4, 5, 6),
    z = c(2, 1, 4, 3, 6, 5),
    g = factor(rep(c("a", "b"), 3L))
  )
  scales <- function(formula_scale){
    result <- JAGS_formula(
      ~ 1 + x + z + g + x:g, "mu", data,
      prior_list = list(
        intercept = prior("normal", list(0, 1)),
        x = prior("normal", list(0, 1)),
        z = prior("normal", list(0, 1)),
        g = prior_factor("normal", list(0, 1), contrast = "treatment"),
        "x:g" = prior_factor("normal", list(0, 1), contrast = "treatment")
      ),
      formula_scale = formula_scale
    )
    columns <- unlist(lapply(names(result$prior_list), function(name){
      if(.bt_prior_is_factor_family(result$prior_list[[name]])){
        .JAGS_prior_factor_names(name, result$prior_list[[name]])
      }else{
        name
      }
    }), use.names = FALSE)
    coordinates <- build_test_parameter_coordinates(
      columns = columns,
      prior_list = result$prior_list,
      formula_design = list(mu = result$formula_design),
      formula_scale = list(mu = result$formula_scale)
    )
    stats::setNames(coordinates$fitted_scale, coordinates$coordinate_name)
  }

  # nothing is standardized: the plain fitted scale
  expect_true(all(scales(NULL) == "fitted_original"))
  expect_true(all(scales(list(x = FALSE)) == "fitted_original"))

  # a standardized x: the intercept and the terms with x are standardized
  scaled <- scales(list(x = TRUE))
  expect_identical(
    scaled[["mu_intercept"]], "fitted_standardized"
  )
  expect_identical(scaled[["mu_x"]], "fitted_standardized")
  interaction <- startsWith(names(scaled), "mu_x__xXx__g")
  expect_true(any(interaction))
  expect_true(all(scaled[interaction] == "fitted_standardized"))
  expect_identical(scaled[["mu_z"]], "fitted_original")
  factor_term <- startsWith(names(scaled), "mu_g")
  expect_true(any(factor_term))
  expect_true(all(scaled[factor_term] == "fitted_original"))
  expect_identical(
    sort(names(scaled)[scaled == "fitted_original"]),
    sort(c("mu_z", names(scaled)[factor_term]))
  )
})

test_that("the auxiliary coordinates of a coefficient take the fitted scale of the coefficient", {

  data <- data.frame(
    x = c(1, 2, 3, 4, 5, 6),
    z = c(2, 1, 4, 3, 6, 5),
    g = factor(rep(c("a", "b"), 3L))
  )
  coordinates <- function(formula_scale){
    spike_and_slab <- function() prior_spike_and_slab(
      prior("normal", list(0, 1)), prior_inclusion = prior("beta", list(1, 1))
    )
    spike_and_slab_factor <- function() prior_spike_and_slab(
      prior_factor("normal", list(0, 1), contrast = "treatment"),
      prior_inclusion = prior("beta", list(1, 1))
    )
    result <- JAGS_formula(
      ~ 1 + x + z + g + x:g, "mu", data,
      prior_list = list(
        intercept = prior("normal", list(0, 1)),
        x = spike_and_slab(),
        z = spike_and_slab(),
        g = spike_and_slab_factor(),
        "x:g" = spike_and_slab_factor()
      ),
      formula_scale = formula_scale
    )
    # the value, indicator, inclusion probability and slab node of every
    # spike-and-slab coefficient
    columns <- unlist(lapply(names(result$prior_list), function(name){
      prior <- result$prior_list[[name]]
      if(!is.prior.spike_and_slab(prior)){
        return(name)
      }
      variable <- .get_spike_and_slab_variable(prior)
      names_of <- function(node){
        if(.bt_prior_is_factor_family(variable)) .JAGS_prior_factor_names(node, variable) else node
      }
      c(paste0(name, c("_indicator", "_inclusion")), names_of(name),
        names_of(paste0(name, "_variable")))
    }), use.names = FALSE)
    table <- build_test_parameter_coordinates(
      columns = columns,
      prior_list = result$prior_list,
      formula_design = list(mu = result$formula_design),
      formula_scale = list(mu = result$formula_scale)
    )
    stats::setNames(table$fitted_scale, table$coordinate_name)
  }

  # no standardized predictor: the plain fitted scale for every node
  expect_true(all(coordinates(NULL) == "fitted_original"))

  # a standardized x: every node of x, of x:g and of the intercept; none of z, g
  scaled <- coordinates(list(x = TRUE))
  expect_identical(
    sort(names(scaled)[scaled == "fitted_standardized"]),
    sort(c(
      "mu_intercept",
      grep("^mu_x(_|$|__xXx__g)", names(scaled), value = TRUE)
    ))
  )
  expect_true(all(c(
    "mu_x", "mu_x_indicator", "mu_x_inclusion", "mu_x_variable"
  ) %in% names(scaled)[scaled == "fitted_standardized"]))
  interaction <- grep("^mu_x__xXx__g", names(scaled), value = TRUE)
  expect_true(any(grepl("_variable", interaction, fixed = TRUE)))
  expect_true(all(scaled[interaction] == "fitted_standardized"))
  unscaled <- grep("^mu_(z|g)", names(scaled), value = TRUE)
  expect_true(any(grepl("_variable", unscaled, fixed = TRUE)))
  expect_true(all(scaled[unscaled] == "fitted_original"))
})

test_that("saved fits and standalone catalogs require the current parameter-map schema", {

  fit <- JAGS_fit("model{y ~ dnorm(tau, 1)}", data = list(y = 1), prior_list = list(tau = prior("gamma", list(2, 3))),
                  chains = 1L, adapt = 100L, burnin = 100L, sample = 100L, seed = 26L, silent = TRUE)
  catalog <- parameter_catalog(fit)
  selection <- parameter_catalog_resolve(catalog, "tau")
  current <- parameter_map_schema()$schema_version
  expect_identical(JAGS_fit_contract(fit)$parameter_map_version, current)
  expect_identical(JAGS_validate_fit_contract(fit)$parameter_map_version, current)
  expect_equal(as.numeric(as.matrix(parameter_draws(fit, selection))), as.numeric(coda::as.mcmc.list(fit)[[1L]][, "tau"]))
  readers <- list(parameter_map, parameter_coordinates, parameter_relationships,
    JAGS_fit_contract, JAGS_validate_fit_contract, parameter_catalog,
    function(x) parameter_catalog(x, transform_scaled = FALSE),
    function(x) parameter_draws(x, selection), JAGS_extend)
  for(version in c(22:25, current + 1L)){
    message <- sprintf("Saved version: %d. Supported version: %d.", version, current)
    saved <- fit
    attr(saved, "parameter_map")$schema_version <- version
    attr(saved, "fit_contract")$parameter_map_version <- version
    if(version == 22L) attr(saved, "parameter_map")$relationships <- NULL
    for(read in readers) expect_error(read(saved), message, fixed = TRUE, class = "BayesTools_refit_required")
    stale_map <- attr(saved, "parameter_map")
    expect_error(parameter_map_cache(stale_map, "Example", key = 1L, compute = function() TRUE),
      message, fixed = TRUE, class = "BayesTools_refit_required")
    stale_catalog <- catalog
    stale_catalog$schema_version <- version
    expect_error(parameter_catalog_resolve(stale_catalog, "tau"), message, fixed = TRUE, class = "BayesTools_refit_required")
    stale_selection <- selection
    stale_selection$parameter_map_version <- version
    expect_error(parameter_draws(fit, stale_selection), message, fixed = TRUE, class = "BayesTools_refit_required")
  }
  # Neither a cached valid map nor a current contract masks a stale counterpart.
  for(field in c("parameter_map", "fit_contract")){
    saved <- fit
    version_field <- if(field == "parameter_map") "schema_version" else "parameter_map_version"
    attr(saved, field)[[version_field]] <- 25L
    for(read in readers) expect_error(read(saved), "Saved version: 25.", fixed = TRUE, class = "BayesTools_refit_required")
  }
})

# Nodes that the name maps of several formulas list. Each formula is compiled
# alone, so its map also lists the nodes it only references (the external
# random-effect SD sources of its blocks); JAGS_fit() records them in each
# design ('referenced_nodes'), and the combined map of the fit
# (.bt_parameter_coordinates_name_map()) reads the record for a repeated name.

.shared_nodes_unit     <- prior("normal", list(0, 1))
.shared_nodes_positive <- prior("normal", list(0, 1), list(0, Inf))
.shared_nodes_block    <- function(source, shape = "scalar"){
  random_block(sd_source = random_sd_source(source, shape = shape, positive = TRUE))
}
.shared_nodes_frame <- local({
  set.seed(11)
  frame <- data.frame(x = stats::rnorm(32), z = stats::rnorm(32), g = factor(rep(1:8, 4)),
                      h = factor(rep(1:4, each = 8)), k = factor(rep(1:2, each = 16)), m = factor(rep(1:2, 16)))
  frame$w   <- stats::rnorm(32)
  frame$x_z <- frame$x
  frame$z_w <- frame$z
  frame
})
.shared_nodes_data <- local({
  set.seed(12)
  frame <- .shared_nodes_frame
  list(y1 = 0.3 + 0.4 * frame$x + stats::rnorm(8, 0, 0.6)[as.integer(frame$g)] + stats::rnorm(32, 0, 0.7),
       y2 = 0.5 + stats::rnorm(4, 0, 0.6)[as.integer(frame$h)] + stats::rnorm(32, 0, 0.7),
       y3 = stats::rnorm(32), N = 32L)
})
# each formula's outcome: y1 ~ N(mu, s), y2 ~ N(aux or mu_x, s), y3 ~ N(third, s)
.shared_nodes_outcome <- c(mu = "y1", aux = "y2", mu_x = "y2", third = "y3")

.shared_nodes_fit <- function(formula_list, formula_prior_list, random = NULL, prior_list = NULL, s = "0.7",
                              lines = NULL, ...){
  outcome <- .shared_nodes_outcome[names(formula_list)]
  JAGS_fit(paste0("model{ for(i in 1:N){ ", paste(lines, collapse = "\n"), "\n",
                  paste0(outcome, "[i] ~ dnorm(", names(formula_list), "[i], pow(", s, ", -2))", collapse = "\n"), " } }"),
           data = .shared_nodes_data[c(unique(outcome), "N")], prior_list = prior_list, formula_list = formula_list,
           formula_data_list = lapply(formula_list, function(formula) .shared_nodes_frame),
           formula_prior_list = formula_prior_list[names(formula_list)], formula_random_prior_list = random,
           chains = 2, adapt = 100, burnin = 100, sample = 100, seed = 1, silent = TRUE, ...)
}

# The models of the tests below, fitted once per formula order.
.shared_nodes_models <- local({

  unit     <- .shared_nodes_unit
  positive <- .shared_nodes_positive
  block    <- .shared_nodes_block
  ridge    <- function(terms) prior_regularized("ridge", positive, terms = terms)
  specs <- list(
    # the model parameter 'tau' as the SD of the blocks of 'mu' and 'aux';
    # 'third' references nothing
    shared = list(formula_list = list(mu = ~ 1 + x + (1 | g), aux = ~ 1 + (1 | h), third = ~ 1),
                  random = list(mu = prior_random(g = block("tau")), aux = prior_random(h = block("tau"))),
                  formula_prior_list = list(mu = list(intercept = unit, x = unit), aux = list(intercept = unit),
                                            third = list(intercept = unit)),
                  prior_list = list(tau = positive, sigma = positive), s = "sigma"),
    # 'tau' referenced by 'mu' alone
    single = list(formula_list = list(mu = ~ 1 + x + (1 | g), third = ~ 1),
                  random = list(mu = prior_random(g = block("tau"))),
                  formula_prior_list = list(mu = list(intercept = unit, x = unit), third = list(intercept = unit)),
                  prior_list = list(tau = positive)),
    # the model parameters 'tau' and 'tau_b' as the SDs of a block of 'mu' and
    # of 'aux': no name is repeated
    disjoint = list(formula_list = list(mu = ~ 1 + x + (1 | g), aux = ~ 1 + (1 | h)),
                    random = list(mu = prior_random(g = block("tau")), aux = prior_random(h = block("tau_b"))),
                    formula_prior_list = list(mu = list(intercept = unit, x = unit), aux = list(intercept = unit)),
                    prior_list = list(tau = positive, tau_b = positive)),
    # the coefficient 'aux_intercept' of 'aux' as the SD of the block of 'mu'
    coefficient = list(formula_list = list(mu = ~ 1 + x + (1 | g), aux = ~ 1),
                       random = list(mu = prior_random(g = block("aux_intercept"))),
                       formula_prior_list = list(mu = list(intercept = unit, x = unit), aux = list(intercept = positive))),
    # the coefficient 'mu_x_z_w' of 'mu_x' begins with the name of the fixed
    # term 'mu_x_z' of 'mu', whose block it is the SD of
    nested = list(formula_list = list(mu = ~ x_z + (1 | g), mu_x = ~ z_w),
                  random = list(mu = prior_random(g = block("mu_x_z_w"))),
                  formula_prior_list = list(mu = list(intercept = unit, x_z = unit), mu_x = list(intercept = unit, z_w = positive))),
    # the global scale 'mu_x_g_global' that the ridge group 'x_g' of 'mu'
    # defines as the SD of the block of 'aux' ('ridge') and also of the block
    # of 'mu' ('ridge_own')
    ridge = list(formula_list = list(mu = ~ z, aux = ~ 1 + (1 | h)),
                 random = list(aux = prior_random(h = block("mu_x_g_global"))),
                 formula_prior_list = list(mu = list(intercept = unit, x_g = ridge("z")), aux = list(intercept = unit))),
    ridge_own = list(formula_list = list(mu = ~ z + (1 | g), aux = ~ 1 + (1 | h)),
                     random = list(mu = prior_random(g = block("mu_x_g_global")), aux = prior_random(h = block("mu_x_g_global"))),
                     formula_prior_list = list(mu = list(intercept = unit, x_g = ridge("z")), aux = list(intercept = unit)))
  )
  cache <- new.env(parent = emptyenv())
  function(name, order = NULL){
    spec <- specs[[name]]
    if(is.null(order)) order <- names(spec$formula_list)
    key <- paste(name, paste(order, collapse = "/"))
    if(is.null(cache[[key]])){
      spec$formula_list <- spec$formula_list[order]
      cache[[key]] <- do.call(.shared_nodes_fit, spec)
    }
    cache[[key]]
  }
})

.shared_nodes_row <- function(map, name) as.list(map[map$jags_name == name, c("kind", "formula_parameter", "term")])

# The designs of two formulas whose blocks take the model parameter 'tau' as
# their SD, compiled by JAGS_formula() outside a fit: both maps list 'tau',
# and neither design has the record of its references.
.shared_nodes_compiled <- function(){
  list(
    mu  = JAGS_formula(~ 1 + x + (1 | g), "mu", .shared_nodes_frame, list(intercept = .shared_nodes_unit, x = .shared_nodes_unit),
                       prior_random = prior_random(g = .shared_nodes_block("tau")))$formula_design,
    aux = JAGS_formula(~ 1 + (1 | h), "aux", .shared_nodes_frame, list(intercept = .shared_nodes_unit),
                       prior_random = prior_random(h = .shared_nodes_block("tau")))$formula_design
  )
}

# the linear predictor 'mu' (one row) as the row-shaped SD source of its own
# marginalized block ('own') and as the scalar SD source of the block of 'aux'
.shared_nodes_output_fit <- function(own, order){

  formulas <- list(mu = if(own) ~ 1 + (1 | g) else ~ 1, aux = ~ 1 + (1 | h))
  random   <- c(if(own) list(mu = prior_random(g = .shared_nodes_block("mu", shape = "row"))),
                list(aux = prior_random(h = .shared_nodes_block("mu"))))
  JAGS_fit("model{
    y_mu ~ dnorm(mu[1], 1 / (1 + pow(mu[1], 2)))
    for(i in 1:N){ y_aux[i] ~ dnorm(aux[i], 1) }
  }", data = list(y_mu = 0.4, y_aux = c(-0.8, 0.2, 0.5, 1, 0.6, 1.1), N = 6L),
  formula_list = formulas[order],
  formula_data_list = list(mu = data.frame(g = factor(1L)), aux = data.frame(h = factor(rep(1:3, each = 2L)))),
  formula_prior_list = list(mu = list(intercept = .shared_nodes_positive), aux = list(intercept = .shared_nodes_unit)),
  formula_random_prior_list = random,
  formula_random_effects_compile_list = if(own) list(mu = random_effects_compile(marginalized = "g")),
  add_parameters = "mu", chains = 2, adapt = 100, burnin = 100, sample = 100, seed = 41, silent = TRUE)
}

test_that("JAGS_fit() records the nodes of each formula's map that it references, the SD sources it declares", {

  skip_if_not_installed("rjags")
  # every kind of external SD source: the root of an SD-component allocation
  # and its columns ('tau'), a block ('tau_b'), a row-shaped block source
  # ('taurow', a node of the model syntax), and a coefficient of the formula
  # as the source of its own block ('mu_x')
  allocation <- random_variance_allocation(name = "root", terms = "g", sd_source = random_sd_source("tau", positive = TRUE),
                                           weights = prior("dirichlet", list(alpha = c(2, 2))), target = "sd_component")
  fit <- .shared_nodes_fit(
    list(mu = ~ x + (1 + x || g) + (1 | h) + (1 | k) + (1 | m), aux = ~ 1),
    list(mu = list(intercept = .shared_nodes_unit, x = .shared_nodes_positive), aux = list(intercept = .shared_nodes_unit)),
    random = list(mu = prior_random(allocation, h = .shared_nodes_block("tau_b"), k = .shared_nodes_block("taurow", shape = "row"),
                                    m = .shared_nodes_block("mu_x"))),
    prior_list = list(tau = .shared_nodes_positive, tau_b = .shared_nodes_positive),
    lines = "taurow[i] <- 0.5 + 0.01 * i")
  designs <- attr(fit, "formula_design")
  expect_setequal(.bt_random_external_sd_source_names(list(designs$mu$random_effects, designs$mu$random_allocations)),
                  c("tau", "tau_b", "taurow", "mu_x"))
  # the map of 'mu' lists 'tau_b' (the source of a block) and 'mu_x' (its own
  # coefficient); it references 'tau_b' only
  expect_true(all(c("tau_b", "mu_x") %in% designs$mu$name_map$jags_name))
  # (no record for a formula without references)
  expect_identical(lapply(designs, `[[`, "referenced_nodes"), list(mu = "tau_b", aux = NULL))
})

test_that("a node of a formula's map that the formula neither defines nor declares as a source is an internal error", {

  skip_if_not_installed("rjags")
  defined_names <- .bt_formula_defined_names
  local_mocked_bindings(.bt_formula_defined_names = function(...){
    out <- defined_names(...)
    out$mu <- setdiff(out$mu, "mu_intercept")
    out
  }, .package = "BayesTools")
  expect_error(.shared_nodes_fit(list(mu = ~ 1 + x + (1 | g), aux = ~ 1),
                                 list(mu = list(intercept = .shared_nodes_unit, x = .shared_nodes_unit),
                                      aux = list(intercept = .shared_nodes_positive)),
                                 random = list(mu = prior_random(g = .shared_nodes_block("aux_intercept")))),
               "Internal error: the name map of the formula for 'mu' lists the node 'mu_intercept', which the formula neither defines nor declares as a random-effect SD source.",
               fixed = TRUE)
})

test_that("JAGS_extend(), saved fits, and draws rebuilt from a fit keep the record of the referenced nodes", {

  skip_if_not_installed("rjags")
  fit     <- .shared_nodes_models("shared")
  records <- list(mu = "tau", aux = "tau", third = NULL)
  expect_identical(lapply(attr(fit, "formula_design"), `[[`, "referenced_nodes"), records)
  extended <- JAGS_extend(fit, autofit_control = list(sample_extend = 50, max_extend = 1, max_Rhat = 10,
    min_ESS = 1, max_error = 1, max_SD_error = 1, max_time = list(time = 5, unit = "mins")), silent = TRUE)
  expect_identical(lapply(attr(extended, "formula_design"), `[[`, "referenced_nodes"), records)
  path <- tempfile(fileext = ".rds")
  on.exit(unlink(path), add = TRUE)
  saveRDS(fit, path)
  restored <- readRDS(path)
  expect_identical(lapply(attr(restored, "formula_design"), `[[`, "referenced_nodes"), records)
  expect_identical(parameter_coordinates(restored), parameter_coordinates(fit))
  # the design of 'mu' rebuilt from stored draws keeps its record
  draws <- as.matrix(coda::as.mcmc.list(fit))
  attr(draws, "formula_design") <- attr(fit, "formula_design")
  attr(draws, "prior_list")     <- attr(fit, "prior_list")
  rebuilt <- JAGS_formula_draws(draws, ~ 1 + x + (1 | g), "mu", .shared_nodes_frame,
                                list(intercept = .shared_nodes_unit, x = .shared_nodes_unit),
                                prior_random = prior_random(g = .shared_nodes_block("tau")))
  expect_identical(attr(rebuilt, "formula_design")$mu$referenced_nodes, "tau")
  # the carried record is read by its exact name, and checked
  rebuild_with <- function(change){
    carried <- draws
    designs <- attr(fit, "formula_design")
    designs$mu[["referenced_nodes"]] <- NULL
    attr(carried, "formula_design") <- change(designs)
    JAGS_formula_draws(carried, ~ 1 + x + (1 | g), "mu", .shared_nodes_frame,
                       list(intercept = .shared_nodes_unit, x = .shared_nodes_unit),
                       prior_random = prior_random(g = .shared_nodes_block("tau")))
  }
  annotated <- rebuild_with(function(designs){
    designs$mu[["referenced_nodes_annotation"]] <- "tau"
    designs
  })
  expect_null(attr(annotated, "formula_design")$mu[["referenced_nodes"]])
  expect_error(rebuild_with(function(designs){
    designs$mu[["referenced_nodes"]] <- matrix("tau")
    designs
  }), "The record of the nodes that the formula for 'mu' references is malformed.", fixed = TRUE,
  class = "BayesTools_refit_required")
  expect_identical(.bt_parameter_coordinates_name_map(attr(rebuilt, "formula_design")),
                   .bt_parameter_coordinates_name_map(attr(fit, "formula_design")))
})

test_that("a malformed record of the referenced nodes asks for a refit", {

  skip_if_not_installed("rjags")
  # designs compiled outside a fit (no fit of an earlier build is needed),
  # with the records that a fit would write
  designs <- .shared_nodes_compiled()
  designs$aux[["referenced_nodes"]] <- "tau"
  for(record in list(c("tau", "sigma"), 1, NA_character_, list("tau"), matrix("tau"))){
    malformed <- designs
    malformed$mu[["referenced_nodes"]] <- record
    expect_error(.bt_parameter_coordinates_name_map(malformed),
                 "The record of the nodes that the formula for 'mu' references is malformed. Refit the model with this version of BayesTools.",
                 fixed = TRUE, class = "BayesTools_refit_required")
  }
  designs$mu[["referenced_nodes"]] <- "tau"
  expect_identical(sum(.bt_parameter_coordinates_name_map(designs)$jags_name == "tau"), 0L)
  # the record is read by its exact name: a field whose name it begins is no record
  annotated <- .shared_nodes_compiled()
  annotated$mu[["referenced_nodes_annotation"]] <- "tau"
  expect_error(.bt_parameter_coordinates_name_map(annotated), "Formula name maps contain a duplicate JAGS base name",
               class = "BayesTools_refit_required")
})

test_that("a name repeated in the maps of designs without the record is a generated-name collision", {

  skip_if_not_installed("rjags")
  collision <- function(designs){
    for(order in list(names(designs), rev(names(designs)))){
      expect_error(.bt_parameter_coordinates_name_map(designs[order]), "Formula name maps contain a duplicate JAGS base name",
                   class = "BayesTools_refit_required")
    }
  }
  # designs without the record, as an earlier build saved them: both list
  # the model parameter 'tau'
  unrecorded <- .shared_nodes_compiled()
  expect_null(unrecorded$mu[["referenced_nodes"]])
  expect_null(unrecorded$aux[["referenced_nodes"]])
  collision(unrecorded)
  # one of them lists the coefficient of the other
  compiled <- list(
    mu  = JAGS_formula(~ 1 + x + (1 | g), "mu", .shared_nodes_frame, list(intercept = .shared_nodes_unit, x = .shared_nodes_unit),
                       prior_random = prior_random(g = .shared_nodes_block("aux_intercept")))$formula_design,
    aux = JAGS_formula(~ 1, "aux", .shared_nodes_frame, list(intercept = .shared_nodes_positive))$formula_design)
  expect_null(compiled$mu$referenced_nodes)
  collision(compiled)
})

test_that("without a repeated name, the combined map is the bound maps and reads no record", {

  skip_if_not_installed("rjags")
  designs <- attr(.shared_nodes_models("disjoint"), "formula_design")
  # both designs declare a source, and the map of 'mu' lists it
  expect_identical(lapply(designs, `[[`, "referenced_nodes"), list(mu = "tau", aux = "tau_b"))
  reads <- 0L
  local_mocked_bindings(.bt_formula_design_referenced_nodes = function(design){
    reads <<- reads + 1L
    design$referenced_nodes
  }, .package = "BayesTools")
  for(order in list(c("mu", "aux"), c("aux", "mu"))){
    bound <- do.call(rbind, unname(lapply(designs[order], `[[`, "name_map")))
    rownames(bound) <- NULL
    class(bound) <- c("BayesTools_formula_name_map", "data.frame")
    attr(bound, "schema_version") <- .bt_formula_name_map_version
    expect_identical(.bt_parameter_coordinates_name_map(designs[order]), bound)
  }
  expect_identical(reads, 0L)
})

test_that("a node in the name maps of several formulas is the row of the formula that defines it", {

  skip_if_not_installed("rjags")
  combined <- function(fit) .bt_parameter_coordinates_name_map(attr(fit, "formula_design"))
  for(order in list(c("mu", "aux"), c("aux", "mu"))){
    info <- paste(order, collapse = "/")
    # a coefficient of another formula
    map <- combined(.shared_nodes_models("coefficient", order))
    expect_identical(sum(map$jags_name == "aux_intercept"), 1L, info = info)
    expect_identical(.shared_nodes_row(map, "aux_intercept"), list(kind = "fixed", formula_parameter = "aux", term = "intercept"), info = info)
    # a global scale that the prior syntax of 'mu' defines, also when 'mu' uses
    # it as the SD of its own block
    for(name in c("ridge", "ridge_own")){
      map <- combined(.shared_nodes_models(name, order))
      expect_identical(sum(map$jags_name == "mu_x_g_global"), 1L, info = paste(name, info))
      expect_identical(.shared_nodes_row(map, "mu_x_g_global"), list(kind = "generated", formula_parameter = "mu", term = ""),
                       info = paste(name, info))
    }
    # the linear predictor of 'mu', also as the row-shaped source of its own block
    for(own in c(FALSE, TRUE)){
      map <- combined(.shared_nodes_output_fit(own, order))
      expect_identical(sum(map$jags_name == "mu"), 1L, info = paste(own, info))
      expect_identical(.shared_nodes_row(map, "mu"), list(kind = "formula_output", formula_parameter = "mu", term = ""),
                       info = paste(own, info))
    }
  }
  # a coefficient that the map of the referencing formula classifies by its
  # prefix as an auxiliary of its own fixed term
  for(order in list(c("mu", "mu_x"), c("mu_x", "mu"))){
    fit <- .shared_nodes_models("nested", order)
    expect_identical(JAGS_formula_name_map(fit, "mu")$kind[JAGS_formula_name_map(fit, "mu")$jags_name == "mu_x_z_w"], "fixed_auxiliary")
    expect_identical(.shared_nodes_row(combined(fit), "mu_x_z_w"), list(kind = "fixed", formula_parameter = "mu_x", term = "z_w"))
  }
})

# Designs compiled outside a fit (JAGS_fit() refuses two definitions of one
# regularization node earlier): 'mu' and 'mu_x' each define 'mu_x_g_global'
# in a ridge group (they reference nothing), 'mu' also using it as the SD
# source of its own block with 'own'; 'aux' references it, with the record
# that a fit writes.
.shared_nodes_ridge_compiled <- function(own){

  unit  <- .shared_nodes_unit
  ridge <- function(terms) prior_regularized("ridge", .shared_nodes_positive, terms = terms)
  aux   <- JAGS_formula(~ 1 + (1 | h), "aux", .shared_nodes_frame, list(intercept = unit),
                        prior_random = prior_random(h = .shared_nodes_block("mu_x_g_global")))$formula_design
  aux[["referenced_nodes"]] <- "mu_x_g_global"
  list(
    mu   = JAGS_formula(if(own) ~ z + (1 | g) else ~ z, "mu", .shared_nodes_frame, list(intercept = unit, x_g = ridge("z")),
                        prior_random = if(own) prior_random(g = .shared_nodes_block("mu_x_g_global")))$formula_design,
    aux  = aux,
    mu_x = JAGS_formula(~ w, "mu_x", .shared_nodes_frame, list(intercept = unit, g = ridge("w")))$formula_design
  )
}

test_that("a node that one compiled formula defines and another references is the row of the formula that defines it", {

  skip_if_not_installed("rjags")
  for(own in c(FALSE, TRUE)){
    designs <- .shared_nodes_ridge_compiled(own)
    for(order in list(c("mu", "aux"), c("aux", "mu"))){
      map <- .bt_parameter_coordinates_name_map(designs[order])
      expect_identical(map$formula_parameter[map$jags_name == "mu_x_g_global"], "mu", info = paste(own, paste(order, collapse = "/")))
    }
  }
})

test_that("two formulas that each define a node in their name maps are a generated-name collision", {

  skip_if_not_installed("rjags")
  for(own in c(FALSE, TRUE)){
    designs <- .shared_nodes_ridge_compiled(own)
    for(order in list(c("mu", "aux", "mu_x"), c("mu_x", "aux", "mu"), c("aux", "mu_x", "mu"))){
      expect_error(.bt_parameter_coordinates_name_map(designs[order]), "Formula name maps contain a duplicate JAGS base name",
                   class = "BayesTools_refit_required")
    }
  }
})

test_that("a repeated name that the combined map refuses stops the fit before sampling", {

  skip_if_not_installed("rjags")
  # a valid model, the parameter 'tau' as the SD of the blocks of two
  # formulas, with the records suppressed: the combined map then reads a
  # generated-name collision, and JAGS_fit() meets it before the backend
  calls <- 0L
  local_mocked_bindings(
    .bt_rjags_run = function(...){
      calls <<- calls + 1L
      stop("the backend was called")
    },
    .bt_formula_record_referenced_nodes = function(formula_design, defined) formula_design,
    .package = "BayesTools")
  spec <- list(formula_list = list(mu = ~ 1 + x + (1 | g), aux = ~ 1 + (1 | h)),
               formula_prior_list = list(mu = list(intercept = .shared_nodes_unit, x = .shared_nodes_unit),
                                         aux = list(intercept = .shared_nodes_unit)),
               random = list(mu = prior_random(g = .shared_nodes_block("tau")), aux = prior_random(h = .shared_nodes_block("tau"))),
               prior_list = list(tau = .shared_nodes_positive))
  for(order in list(c("mu", "aux"), c("aux", "mu"))){
    spec$formula_list <- spec$formula_list[order]
    expect_error(do.call(.shared_nodes_fit, spec), "Formula name maps contain a duplicate JAGS base name",
                 class = "BayesTools_refit_required")
  }
  expect_identical(calls, 0L)
})

test_that("a model parameter that several formulas reference has no row in the combined name map", {

  skip_if_not_installed("rjags")
  for(order in list(c("mu", "aux", "third"), c("aux", "mu", "third"), c("third", "aux", "mu"))){
    map <- .bt_parameter_coordinates_name_map(attr(.shared_nodes_models("shared", order), "formula_design"))
    expect_identical(sum(map$jags_name == "tau"), 0L, info = paste(order, collapse = "/"))
  }
  # referenced by one formula: that formula's row, as before
  map <- .bt_parameter_coordinates_name_map(attr(.shared_nodes_models("single"), "formula_design"))
  expect_identical(.shared_nodes_row(map, "tau"), list(kind = "generated", formula_parameter = "mu", term = ""))
})

test_that("a coefficient of another formula and a model parameter of two formulas are random-effect SD sources", {

  skip_if_not_installed("rjags")
  frame <- .shared_nodes_frame
  outcome <- function(expr) tryCatch({ force(expr); "ok" }, error = function(e) class(e)[[1L]])
  models <- list(
    coefficient     = list(fit = .shared_nodes_models("coefficient"), source = "aux_intercept", second = "aux", owner = "(aux) intercept"),
    shared          = list(fit = .shared_nodes_models("shared", c("mu", "aux", "third")), source = "tau", second = "aux"),
    shared_reversed = list(fit = .shared_nodes_models("shared", c("aux", "mu", "third")), source = "tau", second = "aux"),
    nested          = list(fit = .shared_nodes_models("nested", c("mu", "mu_x")), source = "mu_x_z_w", second = "mu_x", owner = "(mu_x) z_w"),
    nested_reversed = list(fit = .shared_nodes_models("nested", c("mu_x", "mu")), source = "mu_x_z_w", second = "mu_x", owner = "(mu_x) z_w"))

  for(name in names(models)){
    model  <- models[[name]]$fit
    source <- models[[name]]$source
    second <- models[[name]]$second
    expect_s3_class(model, "BayesTools_fit")
    # each node once in the coordinate table and the catalog; the coefficient
    # of another formula with its owner's label
    coordinates <- parameter_coordinates(model)
    expect_identical(anyDuplicated(coordinates$coordinate_name), 0L)
    expect_identical(sum(coordinates$coordinate_name == source), 1L)
    catalog <- parameter_catalog(model)
    quantities <- catalog$quantities
    expect_identical(anyDuplicated(quantities$canonical_name), 0L)
    if(!is.null(models[[name]]$owner)){
      expect_identical(quantities$display_label[quantities$canonical_name == source], models[[name]]$owner, info = name)
      expect_identical(quantities$formula_parameter[quantities$canonical_name == source], second, info = name)
      expect_true(models[[name]]$owner %in% rownames(runjags_estimates_table(model)))
    }else{
      # a model parameter of two formulas is a model parameter, as 'sigma' that
      # no formula references: the same namespace, label and selector answers
      # in either formula order
      columns <- c("namespace", "formula_parameter", "display_label")
      tau   <- quantities[quantities$canonical_name == "tau", columns]
      sigma <- quantities[quantities$canonical_name == "sigma", columns]
      expect_identical(unlist(tau, use.names = FALSE), c("model", "", "tau"), info = name)
      expect_identical(unlist(sigma, use.names = FALSE), c("model", "", "sigma"), info = name)
      expect_identical(coordinates$formula_parameter[coordinates$coordinate_name == "tau"], "")
      expect_identical(utils::tail(rownames(runjags_estimates_table(model)), 2L), c("tau", "sigma"))
      for(namespace in list(NULL, "model", "mu", "aux")){
        answers <- vapply(c("tau", "sigma"), function(parameter) c(
          resolve = outcome(parameter_catalog_resolve(catalog, parameter, namespace = namespace)),
          BF      = outcome(hypothesis_BF(model, paste(parameter, "> 0.4"), namespace = namespace, seed = 1))
        ), character(2))
        info <- paste(name, if(is.null(namespace)) "NULL" else namespace)
        expect_identical(answers[, "tau"], answers[, "sigma"], info = info)
        expect_identical(unname(answers[, "tau"] == "ok"), rep(is.null(namespace) || namespace == "model", 2L), info = info)
      }
    }
    # each formula keeps its own map, with the source as a reference row
    # (classified by its name's prefix in the nested model)
    reference <- JAGS_formula_name_map(model, "mu")
    expect_identical(reference$kind[reference$jags_name == source],
                     if(grepl("nested", name)) "fixed_auxiliary" else "generated")

    # the conditional linear predictors read the SD source of the other formula
    draws <- as.matrix(coda::as.mcmc.list(model))
    z_g   <- draws[, paste0("mu__xREx__g_xRE_Zx[", seq_len(8L), ",1]")]
    slope <- if(grepl("nested", name)) "mu_x_z" else "mu_x"
    mu    <- draws[, "mu_intercept"] + outer(draws[, slope], frame$x) + draws[, source] * z_g[, as.integer(frame$g)]
    expect_lt(max(abs(JAGS_evaluate_formula(model, parameter = "mu", formula_target = "conditional") - t(mu))), 1e-12)
    other <- if(grepl("nested", name)){
      draws[, "mu_x_intercept"] + outer(draws[, "mu_x_z_w"], frame$z)
    }else{
      matrix(draws[, "aux_intercept"], nrow(draws), 32L)
    }
    if(source == "tau"){
      z_h   <- draws[, paste0("aux__xREx__h_xRE_Zx[", seq_len(4L), ",1]")]
      other <- other + draws[, "tau"] * z_h[, as.integer(frame$h)]
    }
    expect_lt(max(abs(JAGS_evaluate_formula(model, parameter = second, formula_target = if(source == "tau") "conditional") -
                      t(other))), 1e-12)
    # predictions of both formulas; the marginal covariance of the random
    # intercepts is the square of the source, draw by draw
    expect_lt(max(abs(JAGS_predict_formula(model, "mu", formula_target = "conditional")$value - t(mu))), 1e-12)
    expect_lt(max(abs(JAGS_predict_formula(model, second, formula_target = "conditional")$value - t(other))), 1e-12)
    for(parameter in c("mu", if(source == "tau") second)){
      predicted <- JAGS_predict_formula(model, parameter, formula_target = "marginal")
      expect_true(all(is.finite(predicted$value)))
      expect_lt(max(abs(as.numeric(predicted$vcov$samples[, 1L, 1L]) - as.numeric(draws[, source]^2))), 1e-12)
    }

    # continued sampling keeps the maps and the coordinates
    extended <- JAGS_extend(model, autofit_control = list(sample_extend = 50, max_extend = 1, max_Rhat = 10,
      min_ESS = 1, max_error = 1, max_SD_error = 1, max_time = list(time = 5, unit = "mins")), silent = TRUE)
    expect_identical(JAGS_formula_name_map(extended), JAGS_formula_name_map(model))
    expect_identical(parameter_coordinates(extended), parameter_coordinates(model))
  }
  # the catalog row of the shared model parameter does not depend on the order
  rows <- lapply(models[c("shared", "shared_reversed")], function(model){
    quantities <- parameter_catalog(model$fit)$quantities
    quantities[quantities$canonical_name == "tau", c("quantity_id", "namespace", "formula_parameter", "display_label")]
  })
  expect_identical(unlist(rows$shared), unlist(rows$shared_reversed))
})

test_that("a node a formula's prior syntax defines is its own, also as the SD source of its own block", {

  skip_if_not_installed("rjags")
  node <- function(model){
    coordinates <- parameter_coordinates(model)
    quantities  <- parameter_catalog(model)$quantities
    coordinate  <- coordinates[coordinates$coordinate_name == "mu_x_g_global", ]
    quantity    <- quantities[quantities$canonical_name == "mu_x_g_global", ]
    rownames(coordinate) <- NULL
    rownames(quantity)   <- NULL
    list(coordinate = coordinate, quantity = quantity)
  }
  for(order in list(c("mu", "aux"), c("aux", "mu"))){
    control <- node(.shared_nodes_models("ridge", order))
    expect_identical(unlist(control$coordinate[c("formula_parameter", "display_label", "convergence_role")], use.names = FALSE),
                     c("mu", "(mu) x_g_global", "auxiliary"))
    model <- .shared_nodes_models("ridge_own", order)
    expect_s3_class(model, "BayesTools_fit")
    # the coordinate (owner, label, convergence role) and the catalog row
    # (none: the node is internal) of the control
    expect_identical(node(model), control, info = paste(order, collapse = "/"))
  }
})

test_that("a formula's linear predictor as the SD source of another formula is its formula's node", {

  skip_if_not_installed("rjags")
  for(order in list(c("mu", "aux"), c("aux", "mu"))){
    for(own in c(FALSE, TRUE)){
      info  <- paste(own, paste(order, collapse = "/"))
      model <- .shared_nodes_output_fit(own, order)
      coordinates <- parameter_coordinates(model)
      expect_identical(coordinates$formula_parameter[coordinates$coordinate_name == "mu"], "mu", info = info)
      catalog <- parameter_catalog(model)
      expect_identical(catalog$quantities$namespace[catalog$quantities$canonical_name == "mu"], "mu", info = info)
      expect_s3_class(parameter_catalog_resolve(catalog, "mu", namespace = "mu"), "BayesTools_parameter_selection")
    }
  }
})

test_that("priors of two formulas that share an ordered allocation are refused before sampling", {

  skip_if_not_installed("rjags")
  levels <- c("lo", "mid", "hi")
  frames <- list(aux = data.frame(o = ordered(rep(levels, 2), levels = levels)),
                 mu  = data.frame(o = ordered(levels[1:2], levels = levels), g = factor(1:2)))
  priors <- list(intercept = .shared_nodes_unit, o = prior_ordered(.shared_nodes_unit, id = "share"))
  # the shared allocation, also as the row-shaped SD source of a block of 'mu'
  random <- prior_random(g = .shared_nodes_block("prior_par_eta_ordered_alloc_share_o", shape = "row"))
  calls <- 0L
  local_mocked_bindings(.bt_rjags_run = function(...){
    calls <<- calls + 1L
    stop("the backend was called")
  }, .package = "BayesTools")
  for(source in c(FALSE, TRUE)){
    for(order in list(c("aux", "mu"), c("mu", "aux"))){
      formulas <- list(aux = ~ o, mu = if(source) ~ o + (1 | g) else ~ o)
      expect_error(JAGS_fit("model{
        for(i in 1:6){ y_aux[i] ~ dnorm(aux[i], 1) }
        for(i in 1:2){ y_mu[i] ~ dnorm(mu[i], 1) }
      }", data = list(y_aux = c(-0.2, 0.3, 0.1, -0.4, 0.4, 0.6), y_mu = c(0.2, 0.8)),
      formula_list = formulas[order], formula_data_list = frames, formula_prior_list = list(aux = priors, mu = priors),
      formula_random_prior_list = if(source) list(mu = random),
      chains = 2, adapt = 100, burnin = 100, sample = 100, seed = 41, silent = TRUE),
      paste0("The ordered allocation of the factor 'o' with the 'id' \"share\" is shared by the priors of the formulas for '",
             paste(order, collapse = "' and '"), "', which is unavailable. Give the prior_ordered() of each formula its own 'id'."),
      fixed = TRUE, class = "BayesTools_ordered_unavailable")
    }
  }
  expect_identical(calls, 0L)
})

test_that("an ordered allocation shared within a formula, with the model's priors, or fixed, is no refusal", {

  skip_if_not_installed("rjags")
  levels <- c("lo", "mid", "hi")
  set.seed(3)
  frame <- data.frame(o = ordered(rep(levels, 4), levels = levels), x = stats::rnorm(12))
  y     <- stats::rnorm(12)
  share <- prior_ordered(.shared_nodes_unit, id = "share")
  allocation <- "prior_par_eta_ordered_alloc_share_o"
  fit <- function(syntax, formula_list, formula_prior_list, prior_list = NULL, data = list(y = y)){
    JAGS_fit(syntax, data = data, prior_list = prior_list, formula_list = formula_list,
             formula_data_list = lapply(formula_list, function(formula) frame), formula_prior_list = formula_prior_list,
             chains = 1, adapt = 100, burnin = 100, sample = 100, seed = 1, silent = TRUE)
  }
  # two entries of one formula on one ordered factor: one allocation
  within <- fit("model{ for(i in 1:12){ y[i] ~ dnorm(mu[i], 1) } }", list(mu = ~ o * x),
                list(mu = list(intercept = .shared_nodes_unit, o = share, x = .shared_nodes_unit, "o:x" = share)))
  expect_identical(sum(JAGS_formula_name_map(within, "mu")$jags_name == allocation), 1L)
  expect_identical(sum(.bt_parameter_coordinates_base(parameter_coordinates(within)$coordinate_name) == allocation), 2L)
  # a formula and an entry of the model's 'prior_list' (the ordered prior of
  # another formula compiled alone)
  model_prior <- JAGS_formula(~ o, "nu", frame, list(intercept = .shared_nodes_unit, o = share))$prior_list["nu_o"]
  with_model <- fit("model{ for(i in 1:12){ y[i] ~ dnorm(mu[i] + nu_o[1], 1) } }", list(mu = ~ o),
                    list(mu = list(intercept = .shared_nodes_unit, o = share)), prior_list = model_prior)
  expect_identical(sum(JAGS_formula_name_map(with_model, "mu")$jags_name == allocation), 1L)
  expect_identical(sum(.bt_parameter_coordinates_base(parameter_coordinates(with_model)$coordinate_name) == allocation), 2L)
  # a fixed allocation of two formulas emits no node
  fixed <- prior_ordered(.shared_nodes_unit, allocation = c(0.3, 0.7), id = "share")
  two <- fit("model{ for(i in 1:12){ y[i] ~ dnorm(mu[i], 1)\n y2[i] ~ dnorm(aux[i], 1) } }", list(mu = ~ o, aux = ~ o),
             list(mu = list(intercept = .shared_nodes_unit, o = fixed), aux = list(intercept = .shared_nodes_unit, o = fixed)),
             data = list(y = y, y2 = rev(y)))
  expect_s3_class(two, "BayesTools_fit")
  expect_false(any(grepl("ordered_alloc", parameter_coordinates(two)$coordinate_name, fixed = TRUE)))
})

test_that("an internal node of a formula as the SD source of several formulas is refused before sampling", {

  skip_if_not_installed("rjags")
  calls <- 0L
  local_mocked_bindings(.bt_rjags_run = function(...){
    calls <<- calls + 1L
    stop("the backend was called")
  }, .package = "BayesTools")
  # 'N_mu', the number of rows of the data of 'mu', is data that the formula
  # defines and does not list in its name map
  formulas <- list(mu = ~ 1 + x, aux = ~ 1 + (1 | g), third = ~ 1 + (1 | h))
  for(order in list(c("mu", "aux", "third"), c("third", "aux", "mu"))){
    expect_error(.shared_nodes_fit(formulas[order],
      list(mu = list(intercept = .shared_nodes_unit, x = .shared_nodes_unit), aux = list(intercept = .shared_nodes_unit),
           third = list(intercept = .shared_nodes_unit)),
      random = list(aux = prior_random(g = .shared_nodes_block("N_mu")), third = prior_random(h = .shared_nodes_block("N_mu")))),
      paste0("The random-effect SD source 'N_mu' of the formulas for '", paste(setdiff(order, "mu"), collapse = "' and '"),
             "' is an internal node of the formula for 'mu', which is unavailable as a source of several formulas. ",
             "Use a parameter of 'prior_list', or a coefficient of a formula, as the source."),
      fixed = TRUE, class = "BayesTools_random_sd_source_unavailable")
  }
  expect_identical(calls, 0L)
})
