source(testthat::test_path("common-functions.R"), local = environment())

bayestools_registry_flag_columns <- function() {
  c(
    "simple_priors",
    "vector_priors",
    "factor_priors",
    "pub_bias_priors",
    "weightfunction_priors",
    "spike_and_slab_priors",
    "mixture_priors",
    "formulas",
    "random_effects",
    "interactions",
    "expression_priors",
    "multi_formula",
    "autofit",
    "parallel",
    "thinning",
    "add_parameters",
    "assertion_only"
  )
}

bayestools_registry_schema_columns <- function() {
  c("model_name", "has_marglik", bayestools_registry_flag_columns(), "note")
}

bayestools_model_fit_source_file <- function() {
  testthat::test_path("test-00-model-fits.R")
}

.bayestools_random_z_monitors <- function(stem, n_groups, n_columns) {
  as.vector(outer(
    seq_len(n_groups),
    seq_len(n_columns),
    function(group, column) paste0(stem, "[", group, ",", column, "]")
  ))
}

.bayestools_indexed_monitors <- function(name, n) {
  paste0(name, "[", seq_len(n), "]")
}

# The Cholesky factor and correlation cells, LKJ primitives, and (monitored
# with the primitives) partial correlations of a K-term LKJ block. A block
# whose exchangeable unit of `unit_size` columns is first in the vine samples
# only the primitives after its within-unit pairs.
.bayestools_lkj_monitors <- function(stem, K, cpc = FALSE, unit_size = 0L) {
  matrix_cells <- function(matrix_name) {
    .bayestools_random_z_monitors(paste0(stem, "_xRE_CORx_", matrix_name), K, K)
  }
  n_pairs <- K * (K - 1L) / 2L
  free <- seq_len(n_pairs)[seq_len(n_pairs) > unit_size * (unit_size - 1L) / 2L]
  c(
    matrix_cells("L"),
    matrix_cells("R"),
    paste0(stem, "_xRE_CORx_lkj_u[", free, "]"),
    if (cpc) paste0(stem, "_xRE_CORx_lkj_cpc[", free, "]")
  )
}

# The Dirichlet weights of a variance allocation and their gamma auxiliaries.
.bayestools_allocation_weight_monitors <- function(weight, K) {
  c(
    .bayestools_indexed_monitors(weight, K),
    .bayestools_indexed_monitors(paste0("prior_par_eta_", weight), K)
  )
}

.bayestools_find_calls <- function(expr, fun) {
  matches <- list()

  walk <- function(x) {
    if(missing(x)){
      return(invisible(NULL))
    }
    if (is.expression(x)) {
      for (item in as.list(x)) {
        walk(item)
      }
    } else if (is.call(x)) {
      head <- x[[1L]]
      if (is.symbol(head) && identical(as.character(head), fun)) {
        matches[[length(matches) + 1L]] <<- x
      }
      for (item in as.list(x)[-1L]) {
        walk(item)
      }
    }
  }

  walk(expr)
  matches
}

.bayestools_static_string <- function(expr, default = NA_character_) {
  if (is.character(expr) && length(expr) == 1L) {
    return(expr)
  }
  default
}

.bayestools_static_logical <- function(expr, default = FALSE) {
  if (is.logical(expr) && length(expr) == 1L && !is.na(expr)) {
    return(expr)
  }
  default
}

# The save_fit() rows of the fitting test file, parsed once per content of the
# file: every cache check of a run asks for the catalog, and parsing the file
# costs about half a second.
.bayestools_catalog_rows_memo <- new.env(parent = emptyenv())

.bayestools_save_fit_catalog_rows <- function(source_file = bayestools_model_fit_source_file()) {
  if (!file.exists(source_file)) {
    stop("Model fit source file not found: ", source_file, call. = FALSE)
  }
  memo_key <- paste(unname(tools::md5sum(source_file)), "rows", sep = ":")
  if (!is.null(.bayestools_catalog_rows_memo[[memo_key]])) {
    return(.bayestools_catalog_rows_memo[[memo_key]])
  }

  flag_cols <- bayestools_registry_flag_columns()
  calls <- .bayestools_find_calls(parse(source_file), "save_fit")

  rows <- lapply(calls, function(call) {
    args <- as.list(call)[-1L]
    arg_names <- names(args)
    if (is.null(arg_names)) {
      arg_names <- rep("", length(args))
    }

    get_arg <- function(name, position = NULL, default = NULL) {
      named_index <- match(name, arg_names)
      if (!is.na(named_index)) {
        return(args[[named_index]])
      }
      if (!is.null(position) && length(args) >= position && !nzchar(arg_names[[position]])) {
        return(args[[position]])
      }
      default
    }

    model_name <- .bayestools_static_string(get_arg("name", position = 2L))
    note <- .bayestools_static_string(get_arg("note"), default = "")

    flags <- vapply(flag_cols, function(flag) {
      .bayestools_static_logical(get_arg(flag), default = FALSE)
    }, logical(1))

    has_marglik <- !is.null(get_arg("marglik"))
    prior_features <- names(flags)[flags]
    if (length(prior_features) == 0L) {
      prior_features <- "none"
    }

    data.frame(
      model_name = model_name,
      profile = "fixture",
      fit_file = paste0(model_name, ".RDS"),
      marglik_file = if (has_marglik) paste0(model_name, ".RDS") else NA_character_,
      has_marglik = has_marglik,
      as.data.frame(as.list(flags), check.names = FALSE),
      model_family = "generated-fixture",
      formula = NA_character_,
      scale_policy = if (flags[["formulas"]]) "catalog-unverified" else "none",
      prior_features = paste(prior_features, collapse = ","),
      oracle_type = "registry-metadata",
      expected_chains = NA_integer_,
      expected_iterations = NA_integer_,
      expected_parameter_count = NA_integer_,
      tolerance = NA_real_,
      note = note,
      stringsAsFactors = FALSE,
      check.names = FALSE
    )
  })

  catalog <- do.call(rbind, rows)
  catalog$expected_monitor <- I(rep(list(character()), nrow(catalog)))
  catalog$expected_formula_parameters <- I(rep(list(character()), nrow(catalog)))
  catalog$expected_formula_scale <- I(rep(list(character()), nrow(catalog)))
  rownames(catalog) <- NULL
  .bayestools_catalog_rows_memo[[memo_key]] <- catalog
  catalog
}

bayestools_semantic_fit_catalog_overrides <- function() {
  flag_cols <- bayestools_registry_flag_columns()

  catalog_row <- function(model_name, has_marglik, model_family,
                          formula = NA_character_, scale_policy = "none",
                          prior_features, expected_monitor,
                          expected_formula_parameters = character(),
                          expected_formula_scale = character(),
                          oracle_type = "fixture-metadata",
                          expected_chains, expected_iterations,
                          tolerance = NA_real_, flags = list()) {
    list(
      model_name = model_name,
      profile = "fixture",
      has_marglik = has_marglik,
      model_family = model_family,
      formula = formula,
      scale_policy = scale_policy,
      prior_features = prior_features,
      expected_monitor = expected_monitor,
      expected_formula_parameters = expected_formula_parameters,
      expected_formula_scale = expected_formula_scale,
      oracle_type = oracle_type,
      expected_chains = expected_chains,
      expected_iterations = expected_iterations,
      tolerance = tolerance,
      flags = flags
    )
  }

  catalog_rows <- list(
    list(
      model_name = "fit_simple_normal",
      profile = "fixture",
      has_marglik = TRUE,
      model_family = "normal-location-scale",
      formula = NA_character_,
      scale_policy = "none",
      prior_features = "simple",
      expected_monitor = c("m", "s"),
      expected_formula_parameters = character(),
      expected_formula_scale = character(),
      oracle_type = "fixture-metadata",
      expected_chains = 2L,
      expected_iterations = 500L,
      tolerance = NA_real_,
      flags = list(simple_priors = TRUE)
    ),
    list(
      model_name = "fit_simple_spike",
      profile = "fixture",
      has_marglik = TRUE,
      model_family = "normal-location-scale",
      formula = NA_character_,
      scale_policy = "point-prior-fixed",
      prior_features = "simple,point",
      expected_monitor = c("m", "s"),
      expected_formula_parameters = character(),
      expected_formula_scale = character(),
      oracle_type = "fixture-metadata",
      expected_chains = 2L,
      expected_iterations = 500L,
      tolerance = NA_real_,
      flags = list(simple_priors = TRUE)
    ),
    list(
      model_name = "fit_simple_various",
      profile = "fixture",
      has_marglik = FALSE,
      model_family = "prior-only-scalar",
      formula = NA_character_,
      scale_policy = "point-prior-fixed",
      prior_features = "simple,point",
      expected_monitor = c("p1", "p2", "p3", "p4", "p5", "p6", "p7", "p8", "p9", "p10"),
      expected_formula_parameters = character(),
      expected_formula_scale = character(),
      oracle_type = "fixture-metadata",
      expected_chains = 2L,
      expected_iterations = 500L,
      tolerance = NA_real_,
      flags = list(simple_priors = TRUE)
    ),
    list(
      model_name = "fit_simple_pub_bias",
      profile = "fixture",
      has_marglik = FALSE,
      model_family = "prior-only-publication-bias",
      formula = NA_character_,
      scale_policy = "none",
      prior_features = "publication-bias",
      expected_monitor = c("PET", "PEESE"),
      expected_formula_parameters = character(),
      expected_formula_scale = character(),
      oracle_type = "fixture-metadata",
      expected_chains = 2L,
      expected_iterations = 500L,
      tolerance = NA_real_,
      flags = list(pub_bias_priors = TRUE)
    ),
    list(
      model_name = "fit_simple_thin",
      profile = "fixture",
      has_marglik = FALSE,
      model_family = "prior-only-scalar",
      formula = NA_character_,
      scale_policy = "none",
      prior_features = "simple,thinning",
      expected_monitor = "mu",
      expected_formula_parameters = character(),
      expected_formula_scale = character(),
      oracle_type = "fixture-metadata",
      expected_chains = 2L,
      expected_iterations = 300L,
      tolerance = NA_real_,
      flags = list(simple_priors = TRUE, thinning = TRUE)
    ),
    list(
      model_name = "fit_summary0",
      profile = "fixture",
      has_marglik = TRUE,
      model_family = "normal-location-summary",
      formula = NA_character_,
      scale_policy = "none",
      prior_features = "simple,weightfunction-none",
      expected_monitor = "m",
      expected_formula_parameters = character(),
      expected_formula_scale = character(),
      oracle_type = "fixture-metadata",
      expected_chains = 1L,
      expected_iterations = 500L,
      tolerance = NA_real_,
      flags = list(simple_priors = TRUE, weightfunction_priors = TRUE)
    ),
    list(
      model_name = "fit_summary1",
      profile = "fixture",
      has_marglik = TRUE,
      model_family = "normal-location-summary",
      formula = NA_character_,
      scale_policy = "none",
      prior_features = "simple,weightfunction",
      expected_monitor = c("m", "omega[1]", "omega[2]"),
      expected_formula_parameters = character(),
      expected_formula_scale = character(),
      oracle_type = "fixture-metadata",
      expected_chains = 1L,
      expected_iterations = 500L,
      tolerance = NA_real_,
      flags = list(simple_priors = TRUE, weightfunction_priors = TRUE)
    ),
    list(
      model_name = "fit_summary2",
      profile = "fixture",
      has_marglik = TRUE,
      model_family = "normal-location-summary",
      formula = NA_character_,
      scale_policy = "none",
      prior_features = "simple,weightfunction",
      expected_monitor = c("m", "omega[1]", "omega[2]", "omega[3]", "eta[1]", "eta[2]", "eta[3]"),
      expected_formula_parameters = character(),
      expected_formula_scale = character(),
      oracle_type = "fixture-metadata",
      expected_chains = 1L,
      expected_iterations = 500L,
      tolerance = NA_real_,
      flags = list(simple_priors = TRUE, weightfunction_priors = TRUE)
    ),
    list(
      model_name = "fit_summary3",
      profile = "fixture",
      has_marglik = TRUE,
      model_family = "normal-location-summary",
      formula = NA_character_,
      scale_policy = "fixed-selection",
      prior_features = "simple,weightfunction,fixed",
      expected_monitor = c("m", "omega[1]", "omega[2]", "omega[3]"),
      expected_formula_parameters = character(),
      expected_formula_scale = character(),
      oracle_type = "fixture-metadata",
      expected_chains = 1L,
      expected_iterations = 500L,
      tolerance = NA_real_,
      flags = list(simple_priors = TRUE, weightfunction_priors = TRUE)
    ),
    list(
      model_name = "fit_vector_mnormal",
      profile = "fixture",
      has_marglik = FALSE,
      model_family = "prior-only-vector",
      formula = NA_character_,
      scale_policy = "none",
      prior_features = "vector",
      expected_monitor = paste0("p1[", 1:3, "]"),
      expected_formula_parameters = character(),
      expected_formula_scale = character(),
      oracle_type = "fixture-metadata",
      expected_chains = 2L,
      expected_iterations = 500L,
      tolerance = NA_real_,
      flags = list(vector_priors = TRUE)
    ),
    list(
      model_name = "fit_vector_mcauchy",
      profile = "fixture",
      has_marglik = FALSE,
      model_family = "prior-only-vector",
      formula = NA_character_,
      scale_policy = "none",
      prior_features = "vector",
      expected_monitor = paste0("p1[", 1:2, "]"),
      expected_formula_parameters = character(),
      expected_formula_scale = character(),
      oracle_type = "fixture-metadata",
      expected_chains = 2L,
      expected_iterations = 500L,
      tolerance = NA_real_,
      flags = list(vector_priors = TRUE)
    ),
    list(
      model_name = "fit_vector_mt",
      profile = "fixture",
      has_marglik = FALSE,
      model_family = "prior-only-vector",
      formula = NA_character_,
      scale_policy = "none",
      prior_features = "vector",
      expected_monitor = paste0("p1[", 1:2, "]"),
      expected_formula_parameters = character(),
      expected_formula_scale = character(),
      oracle_type = "fixture-metadata",
      expected_chains = 2L,
      expected_iterations = 500L,
      tolerance = NA_real_,
      flags = list(vector_priors = TRUE)
    ),
    list(
      model_name = "fit_factor_orthonormal",
      profile = "fixture",
      has_marglik = FALSE,
      model_family = "prior-only-factor",
      formula = NA_character_,
      scale_policy = "none",
      prior_features = "factor",
      expected_monitor = paste0("p1[", 1:2, "]"),
      expected_formula_parameters = character(),
      expected_formula_scale = character(),
      oracle_type = "fixture-metadata",
      expected_chains = 2L,
      expected_iterations = 500L,
      tolerance = NA_real_,
      flags = list(factor_priors = TRUE)
    ),
    list(
      model_name = "fit_factor_treatment",
      profile = "fixture",
      has_marglik = FALSE,
      model_family = "prior-only-factor",
      formula = NA_character_,
      scale_policy = "none",
      prior_features = "factor",
      expected_monitor = "p1",
      expected_formula_parameters = character(),
      expected_formula_scale = character(),
      oracle_type = "fixture-metadata",
      expected_chains = 2L,
      expected_iterations = 500L,
      tolerance = NA_real_,
      flags = list(factor_priors = TRUE)
    ),
    list(
      model_name = "fit_factor_independent",
      profile = "fixture",
      has_marglik = FALSE,
      model_family = "prior-only-factor",
      formula = NA_character_,
      scale_policy = "none",
      prior_features = "factor",
      expected_monitor = paste0("p1[", 1:3, "]"),
      expected_formula_parameters = character(),
      expected_formula_scale = character(),
      oracle_type = "fixture-metadata",
      expected_chains = 2L,
      expected_iterations = 500L,
      tolerance = NA_real_,
      flags = list(factor_priors = TRUE)
    ),
    list(
      model_name = "fit_factor_meandif",
      profile = "fixture",
      has_marglik = FALSE,
      model_family = "prior-only-factor",
      formula = NA_character_,
      scale_policy = "none",
      prior_features = "factor",
      expected_monitor = paste0("p1[", 1:2, "]"),
      expected_formula_parameters = character(),
      expected_formula_scale = character(),
      oracle_type = "fixture-metadata",
      expected_chains = 2L,
      expected_iterations = 500L,
      tolerance = NA_real_,
      flags = list(factor_priors = TRUE)
    ),
    list(
      model_name = "fit_formula_simple",
      profile = "fixture",
      has_marglik = TRUE,
      model_family = "gaussian-regression",
      formula = "~ x_cont1",
      scale_policy = "none",
      prior_features = "simple,formula",
      expected_monitor = c("mu_intercept", "mu_x_cont1", "sigma"),
      expected_formula_parameters = "mu",
      expected_formula_scale = character(),
      oracle_type = "formula-fixture-metadata",
      expected_chains = 2L,
      expected_iterations = 500L,
      tolerance = NA_real_,
      flags = list(simple_priors = TRUE, formulas = TRUE)
    ),
    list(
      model_name = "fit_formula_treatment",
      profile = "fixture",
      has_marglik = TRUE,
      model_family = "gaussian-regression",
      formula = "~ x_cont1 + x_fac2t",
      scale_policy = "none",
      prior_features = "simple,formula,factor",
      expected_monitor = c("mu_intercept", "mu_x_cont1", "mu_x_fac2t", "sigma"),
      expected_formula_parameters = "mu",
      expected_formula_scale = character(),
      oracle_type = "formula-fixture-metadata",
      expected_chains = 2L,
      expected_iterations = 500L,
      tolerance = NA_real_,
      flags = list(simple_priors = TRUE, factor_priors = TRUE, formulas = TRUE)
    ),
    list(
      model_name = "fit_formula_treatment_positive",
      profile = "fixture",
      has_marglik = TRUE,
      model_family = "gaussian-regression",
      formula = "~ x_cont1 + x_fac2t",
      scale_policy = "none",
      prior_features = "simple,formula,factor,truncated",
      expected_monitor = c("mu_intercept", "mu_x_cont1", "mu_x_fac2t", "sigma"),
      expected_formula_parameters = "mu",
      expected_formula_scale = character(),
      oracle_type = "formula-fixture-metadata",
      expected_chains = 2L,
      expected_iterations = 500L,
      tolerance = NA_real_,
      flags = list(simple_priors = TRUE, factor_priors = TRUE, formulas = TRUE)
    ),
    list(
      model_name = "fit_formula_treatment_negative",
      profile = "fixture",
      has_marglik = TRUE,
      model_family = "gaussian-regression",
      formula = "~ x_cont1 + x_fac2t",
      scale_policy = "none",
      prior_features = "simple,formula,factor,truncated",
      expected_monitor = c("mu_intercept", "mu_x_cont1", "mu_x_fac2t", "sigma"),
      expected_formula_parameters = "mu",
      expected_formula_scale = character(),
      oracle_type = "formula-fixture-metadata",
      expected_chains = 2L,
      expected_iterations = 500L,
      tolerance = NA_real_,
      flags = list(simple_priors = TRUE, factor_priors = TRUE, formulas = TRUE)
    ),
    list(
      model_name = "fit_formula_orthonormal",
      profile = "fixture",
      has_marglik = TRUE,
      model_family = "gaussian-regression",
      formula = "~ x_cont1 + x_fac3o",
      scale_policy = "none",
      prior_features = "simple,formula,factor",
      expected_monitor = c("mu_intercept", "mu_x_cont1", "mu_x_fac3o[1]", "mu_x_fac3o[2]", "sigma"),
      expected_formula_parameters = "mu",
      expected_formula_scale = character(),
      oracle_type = "formula-fixture-metadata",
      expected_chains = 2L,
      expected_iterations = 500L,
      tolerance = NA_real_,
      flags = list(simple_priors = TRUE, factor_priors = TRUE, formulas = TRUE)
    ),
    list(
      model_name = "fit_formula_interaction_cont",
      profile = "fixture",
      has_marglik = FALSE,
      model_family = "gaussian-regression",
      formula = "~ x_cont1 * x_cont2",
      scale_policy = "none",
      prior_features = "simple,formula,interaction",
      expected_monitor = c(
        "mu_intercept",
        "mu_x_cont1",
        "mu_x_cont2",
        "mu_x_cont1__xXx__x_cont2",
        "sigma"
      ),
      expected_formula_parameters = "mu",
      expected_formula_scale = character(),
      oracle_type = "formula-fixture-metadata",
      expected_chains = 2L,
      expected_iterations = 500L,
      tolerance = NA_real_,
      flags = list(simple_priors = TRUE, formulas = TRUE, interactions = TRUE)
    ),
    list(
      model_name = "fit_formula_manual_scaled",
      profile = "fixture",
      has_marglik = FALSE,
      model_family = "gaussian-regression",
      formula = "~ x_cont1 * x_cont2",
      scale_policy = "manual",
      prior_features = "simple,formula,interaction",
      expected_monitor = c(
        "mu_intercept",
        "mu_x_cont1",
        "mu_x_cont2",
        "mu_x_cont1__xXx__x_cont2",
        "sigma"
      ),
      expected_formula_parameters = "mu",
      expected_formula_scale = character(),
      oracle_type = "formula-scale-fixture-metadata",
      expected_chains = 2L,
      expected_iterations = 5000L,
      tolerance = 1e-10,
      flags = list(simple_priors = TRUE, formulas = TRUE, interactions = TRUE)
    ),
    list(
      model_name = "fit_formula_auto_scaled",
      profile = "fixture",
      has_marglik = FALSE,
      model_family = "gaussian-regression",
      formula = "~ x_cont1 * x_cont2",
      scale_policy = "automatic",
      prior_features = "simple,formula,interaction,formula_scale",
      expected_monitor = c(
        "mu_intercept",
        "mu_x_cont1",
        "mu_x_cont2",
        "mu_x_cont1__xXx__x_cont2",
        "sigma"
      ),
      expected_formula_parameters = "mu",
      expected_formula_scale = c("mu_x_cont1", "mu_x_cont2"),
      oracle_type = "formula-scale-fixture-metadata",
      expected_chains = 2L,
      expected_iterations = 5000L,
      tolerance = 1e-10,
      flags = list(simple_priors = TRUE, formulas = TRUE, interactions = TRUE)
    ),
    list(
      model_name = "fit_formula_interaction_mix",
      profile = "fixture",
      has_marglik = FALSE,
      model_family = "gaussian-regression",
      formula = "~ x_cont1 * x_fac3o",
      scale_policy = "none",
      prior_features = "simple,formula,factor,interaction",
      expected_monitor = c(
        "mu_intercept",
        "mu_x_cont1",
        "mu_x_fac3o[1]",
        "mu_x_fac3o[2]",
        "mu_x_cont1__xXx__x_fac3o[1]",
        "mu_x_cont1__xXx__x_fac3o[2]",
        "sigma"
      ),
      expected_formula_parameters = "mu",
      expected_formula_scale = character(),
      oracle_type = "formula-fixture-metadata",
      expected_chains = 2L,
      expected_iterations = 500L,
      tolerance = NA_real_,
      flags = list(simple_priors = TRUE, factor_priors = TRUE, formulas = TRUE, interactions = TRUE)
    ),
    list(
      model_name = "fit_formula_interaction_mix_main",
      profile = "fixture",
      has_marglik = FALSE,
      model_family = "gaussian-regression",
      formula = "~ x_cont1 + x_fac3o",
      scale_policy = "none",
      prior_features = "simple,formula,factor",
      expected_monitor = c(
        "mu_intercept",
        "mu_x_cont1",
        "mu_x_fac3o[1]",
        "mu_x_fac3o[2]",
        "sigma"
      ),
      expected_formula_parameters = "mu",
      expected_formula_scale = character(),
      oracle_type = "formula-fixture-metadata",
      expected_chains = 2L,
      expected_iterations = 500L,
      tolerance = NA_real_,
      flags = list(simple_priors = TRUE, factor_priors = TRUE, formulas = TRUE)
    ),
    list(
      model_name = "fit_formula_interaction_fac",
      profile = "fixture",
      has_marglik = FALSE,
      model_family = "gaussian-regression",
      formula = "~ x_fac2t * x_fac3o",
      scale_policy = "none",
      prior_features = "simple,formula,factor,interaction",
      expected_monitor = c(
        "mu_intercept",
        "mu_x_fac2t",
        "mu_x_fac3o[1]",
        "mu_x_fac3o[2]",
        "mu_x_fac2t__xXx__x_fac3o[1]",
        "mu_x_fac2t__xXx__x_fac3o[2]",
        "sigma"
      ),
      expected_formula_parameters = "mu",
      expected_formula_scale = character(),
      oracle_type = "formula-fixture-metadata",
      expected_chains = 2L,
      expected_iterations = 500L,
      tolerance = NA_real_,
      flags = list(simple_priors = TRUE, factor_priors = TRUE, formulas = TRUE, interactions = TRUE)
    ),
    list(
      model_name = "fit_formula_factor_mixture",
      profile = "fixture",
      has_marglik = FALSE,
      model_family = "gaussian-regression",
      formula = "~ x_cont + x_fac3t",
      scale_policy = "mixture-indicator",
      prior_features = "simple,formula,factor,mixture",
      expected_monitor = c(
        "mu_intercept",
        "mu_x_cont",
        "mu_x_fac3t_indicator",
        "mu_x_fac3t[1]",
        "mu_x_fac3t[2]",
        "sigma"
      ),
      expected_formula_parameters = "mu",
      expected_formula_scale = character(),
      oracle_type = "formula-fixture-metadata",
      expected_chains = 2L,
      expected_iterations = 500L,
      tolerance = NA_real_,
      flags = list(simple_priors = TRUE, factor_priors = TRUE, formulas = TRUE, mixture_priors = TRUE)
    ),
    list(
      model_name = "fit_formula_multi",
      profile = "fixture",
      has_marglik = FALSE,
      model_family = "gaussian-regression",
      formula = "mu: ~ x_cont1; sigma_exp: ~ x_fac2t",
      scale_policy = "multi-formula",
      prior_features = "simple,formula,factor,multi_formula",
      expected_monitor = c(
        "mu_intercept",
        "mu_x_cont1",
        "sigma_exp_intercept",
        "sigma_exp_x_fac2t",
        "sigma"
      ),
      expected_formula_parameters = c("mu", "sigma_exp"),
      expected_formula_scale = character(),
      oracle_type = "formula-fixture-metadata",
      expected_chains = 2L,
      expected_iterations = 500L,
      tolerance = NA_real_,
      flags = list(simple_priors = TRUE, factor_priors = TRUE, formulas = TRUE, multi_formula = TRUE)
    ),
    list(
      model_name = "fit_mixture_simple",
      profile = "fixture",
      has_marglik = FALSE,
      model_family = "prior-only-mixture",
      formula = NA_character_,
      scale_policy = "mixture-indicator",
      prior_features = "mixture",
      expected_monitor = c("mu_indicator", "mu"),
      expected_formula_parameters = character(),
      expected_formula_scale = character(),
      oracle_type = "fixture-metadata",
      expected_chains = 2L,
      expected_iterations = 500L,
      tolerance = NA_real_,
      flags = list(mixture_priors = TRUE)
    ),
    list(
      model_name = "fit_mixture_components",
      profile = "fixture",
      has_marglik = FALSE,
      model_family = "prior-only-mixture",
      formula = NA_character_,
      scale_policy = "mixture-indicator",
      prior_features = "mixture",
      expected_monitor = c("beta_indicator", "beta"),
      expected_formula_parameters = character(),
      expected_formula_scale = character(),
      oracle_type = "fixture-metadata",
      expected_chains = 2L,
      expected_iterations = 500L,
      tolerance = NA_real_,
      flags = list(mixture_priors = TRUE)
    ),
    list(
      model_name = "fit_mixture_spike",
      profile = "fixture",
      has_marglik = FALSE,
      model_family = "prior-only-mixture",
      formula = NA_character_,
      scale_policy = "mixture-indicator",
      prior_features = "mixture,point",
      expected_monitor = c("gamma_indicator", "gamma"),
      expected_formula_parameters = character(),
      expected_formula_scale = character(),
      oracle_type = "fixture-metadata",
      expected_chains = 2L,
      expected_iterations = 500L,
      tolerance = NA_real_,
      flags = list(mixture_priors = TRUE)
    ),
    list(
      model_name = "fit_expression_simple",
      profile = "fixture",
      has_marglik = FALSE,
      model_family = "prior-only-expression",
      formula = NA_character_,
      scale_policy = "expression-linked",
      prior_features = "simple,expression",
      expected_monitor = c("x", "x_sigma"),
      expected_formula_parameters = character(),
      expected_formula_scale = character(),
      oracle_type = "fixture-metadata",
      expected_chains = 2L,
      expected_iterations = 500L,
      tolerance = NA_real_,
      flags = list(simple_priors = TRUE, expression_priors = TRUE)
    ),
    list(
      model_name = "fit_expression_mixture",
      profile = "fixture",
      has_marglik = FALSE,
      model_family = "prior-only-expression",
      formula = NA_character_,
      scale_policy = "expression-linked,mixture-indicator",
      prior_features = "simple,mixture,expression",
      expected_monitor = c("x_indicator", "x", "x_sigma"),
      expected_formula_parameters = character(),
      expected_formula_scale = character(),
      oracle_type = "fixture-metadata",
      expected_chains = 2L,
      expected_iterations = 500L,
      tolerance = NA_real_,
      flags = list(simple_priors = TRUE, mixture_priors = TRUE, expression_priors = TRUE)
    ),
    list(
      model_name = "fit_add_parameters",
      profile = "fixture",
      has_marglik = FALSE,
      model_family = "normal-location-scale",
      formula = NA_character_,
      scale_policy = "additional-monitor",
      prior_features = "simple,add-parameters",
      expected_monitor = c("m", "s", "g"),
      expected_formula_parameters = character(),
      expected_formula_scale = character(),
      oracle_type = "fixture-metadata",
      expected_chains = 2L,
      expected_iterations = 300L,
      tolerance = NA_real_,
      flags = list(simple_priors = TRUE, add_parameters = TRUE)
    ),
    list(
      model_name = "fit_parallel",
      profile = "fixture",
      has_marglik = FALSE,
      model_family = "normal-location-scale",
      formula = NA_character_,
      scale_policy = "parallel-chains",
      prior_features = "simple,parallel",
      expected_monitor = c("m", "s"),
      expected_formula_parameters = character(),
      expected_formula_scale = character(),
      oracle_type = "fixture-metadata",
      expected_chains = 2L,
      expected_iterations = 300L,
      tolerance = NA_real_,
      flags = list(simple_priors = TRUE, parallel = TRUE)
    )
  )

  catalog_rows <- c(catalog_rows, list(
    catalog_row(
      "fit_weightfunction_onesided2",
      has_marglik = FALSE,
      model_family = "prior-only-weightfunction",
      scale_policy = "weightfunction-cumulative",
      prior_features = "weightfunction",
      expected_monitor = c("omega[1]", "omega[2]"),
      expected_chains = 2L,
      expected_iterations = 500L,
      flags = list(weightfunction_priors = TRUE)
    ),
    catalog_row(
      "fit_weightfunction_onesided3",
      has_marglik = FALSE,
      model_family = "prior-only-weightfunction",
      scale_policy = "weightfunction-cumulative",
      prior_features = "weightfunction",
      expected_monitor = c("omega[1]", "omega[2]", "omega[3]", "eta[1]", "eta[2]", "eta[3]"),
      expected_chains = 2L,
      expected_iterations = 500L,
      flags = list(weightfunction_priors = TRUE)
    ),
    catalog_row(
      "fit_weightfunction_twosided",
      has_marglik = FALSE,
      model_family = "prior-only-weightfunction",
      scale_policy = "weightfunction-cumulative",
      prior_features = "weightfunction",
      expected_monitor = c("omega[1]", "omega[2]", "omega[3]"),
      expected_chains = 2L,
      expected_iterations = 500L,
      flags = list(weightfunction_priors = TRUE)
    ),
    catalog_row(
      "fit_weightfunction_fixed",
      has_marglik = FALSE,
      model_family = "prior-only-weightfunction",
      scale_policy = "weightfunction-fixed",
      prior_features = "weightfunction,fixed",
      expected_monitor = c("omega[1]", "omega[2]"),
      expected_chains = 2L,
      expected_iterations = 500L,
      flags = list(weightfunction_priors = TRUE)
    ),
    catalog_row(
      "fit_wf_independent_gamma",
      has_marglik = FALSE,
      model_family = "prior-only-weightfunction",
      scale_policy = "weightfunction-independent",
      prior_features = "weightfunction,gamma",
      expected_monitor = c("omega[1]", "omega[2]"),
      expected_chains = 1L,
      expected_iterations = 300L,
      flags = list(weightfunction_priors = TRUE)
    ),
    catalog_row(
      "fit_wf_independent_log",
      has_marglik = FALSE,
      model_family = "prior-only-weightfunction",
      scale_policy = "weightfunction-independent-log",
      prior_features = "weightfunction,log_omega",
      expected_monitor = c("omega[1]", "omega[2]", "log_omega[2]"),
      expected_chains = 1L,
      expected_iterations = 300L,
      flags = list(weightfunction_priors = TRUE)
    ),
    catalog_row(
      "fit_bias_heterogeneous_wf",
      has_marglik = FALSE,
      model_family = "prior-only-publication-bias-mixture",
      scale_policy = "mixture-indicator,weightfunction",
      prior_features = "publication-bias,weightfunction,mixture",
      expected_monitor = c("bias_indicator", paste0("omega[", 1:5, "]")),
      expected_chains = 1L,
      expected_iterations = 1000L,
      flags = list(pub_bias_priors = TRUE, weightfunction_priors = TRUE, mixture_priors = TRUE)
    ),
    catalog_row(
      "fit_bias_petpeese_hetero_wf",
      has_marglik = FALSE,
      model_family = "prior-only-publication-bias-mixture",
      scale_policy = "mixture-indicator,weightfunction",
      prior_features = "publication-bias,weightfunction,mixture,PET,PEESE",
      expected_monitor = c("bias_indicator", paste0("omega[", 1:5, "]"), "PET", "PEESE"),
      expected_chains = 1L,
      expected_iterations = 1200L,
      flags = list(pub_bias_priors = TRUE, weightfunction_priors = TRUE, mixture_priors = TRUE)
    ),
    catalog_row(
      "fit_selection_kernel_summary",
      has_marglik = FALSE,
      model_family = "normal-location-selection-kernel",
      scale_policy = "mixture-indicator,selection-kernel",
      prior_features = "simple,publication-bias,weightfunction,mixture,selection-kernel",
      expected_monitor = c("mu_indicator", "mu", "bias_indicator", "omega[1]", "omega[2]", "alpha", "phack_kind", "pi_null"),
      expected_chains = 1L,
      expected_iterations = 100L,
      flags = list(simple_priors = TRUE, pub_bias_priors = TRUE, weightfunction_priors = TRUE, mixture_priors = TRUE)
    ),
    catalog_row(
      "fit_spike_slab_simple",
      has_marglik = FALSE,
      model_family = "prior-only-spike-and-slab",
      scale_policy = "spike-and-slab-indicator",
      prior_features = "spike-and-slab",
      expected_monitor = c("mu_indicator", "mu_inclusion", "mu", "mu_variable"),
      expected_chains = 2L,
      expected_iterations = 500L,
      flags = list(spike_and_slab_priors = TRUE)
    ),
    catalog_row(
      "fit_spike_slab_factor",
      has_marglik = FALSE,
      model_family = "prior-only-factor-spike-and-slab",
      scale_policy = "spike-and-slab-indicator",
      prior_features = "factor,spike-and-slab",
      expected_monitor = c("beta_indicator", "beta_inclusion", "beta[1]", "beta[2]", "beta_variable[1]", "beta_variable[2]"),
      expected_chains = 2L,
      expected_iterations = 500L,
      flags = list(factor_priors = TRUE, spike_and_slab_priors = TRUE)
    ),
    catalog_row(
      "fit_random_intercept",
      has_marglik = FALSE,
      model_family = "gaussian-regression-random-effects",
      formula = "~ 1 + (1 || id)",
      scale_policy = "random-effects",
      prior_features = "simple,formula,random-effects",
      expected_monitor = c(
        "mu_intercept", "mu__xREx__id_intercept", "sigma",
        .bayestools_random_z_monitors("mu__xREx__id_xRE_Zx", 10L, 1L)
      ),
      expected_formula_parameters = "mu",
      oracle_type = "formula-fixture-metadata",
      expected_chains = 2L,
      expected_iterations = 500L,
      flags = list(simple_priors = TRUE, formulas = TRUE, random_effects = TRUE)
    ),
    catalog_row(
      "fit_random_slope",
      has_marglik = FALSE,
      model_family = "gaussian-regression-random-effects",
      formula = "~ 1 + (0 + x_cont1 || id)",
      scale_policy = "random-effects",
      prior_features = "simple,formula,random-effects",
      expected_monitor = c(
        "mu_intercept", "mu__xREx__id_x_cont1", "sigma",
        .bayestools_random_z_monitors("mu__xREx__id_xRE_Zx", 10L, 1L)
      ),
      expected_formula_parameters = "mu",
      oracle_type = "formula-fixture-metadata",
      expected_chains = 2L,
      expected_iterations = 500L,
      flags = list(simple_priors = TRUE, formulas = TRUE, random_effects = TRUE)
    ),
    catalog_row(
      "fit_random_factor_slope",
      has_marglik = FALSE,
      model_family = "gaussian-regression-random-effects",
      formula = "~ 1 + x_cont1 + (x_fac3 || id)",
      scale_policy = "random-effects",
      prior_features = "simple,formula,factor,random-effects",
      expected_monitor = c(
        "mu_intercept", "mu_x_cont1", "mu__xREx__id_intercept",
        "mu__xREx__id_x_fac3[1]", "mu__xREx__id_x_fac3[2]", "sigma",
        .bayestools_random_z_monitors("mu__xREx__id_xRE_Zx", 10L, 3L)
      ),
      expected_formula_parameters = "mu",
      oracle_type = "formula-fixture-metadata",
      expected_chains = 2L,
      expected_iterations = 500L,
      flags = list(simple_priors = TRUE, factor_priors = TRUE, formulas = TRUE, random_effects = TRUE)
    ),
    catalog_row(
      "fit_random_factor_slope2",
      has_marglik = FALSE,
      model_family = "gaussian-regression-random-effects",
      formula = "~ 1 + x_fac3 + (x_fac3 || id)",
      scale_policy = "random-effects",
      prior_features = "simple,formula,factor,random-effects",
      expected_monitor = c(
        "mu_intercept", "mu_x_fac3[1]", "mu_x_fac3[2]",
        "mu__xREx__id_intercept",
        "mu__xREx__id_x_fac3", "sigma",
        .bayestools_random_z_monitors("mu__xREx__id_xRE_Zx", 10L, 3L)
      ),
      expected_formula_parameters = "mu",
      oracle_type = "formula-fixture-metadata",
      expected_chains = 2L,
      expected_iterations = 500L,
      flags = list(simple_priors = TRUE, factor_priors = TRUE, formulas = TRUE, random_effects = TRUE)
    ),
    catalog_row(
      "fit_random_factor_slope3",
      has_marglik = FALSE,
      model_family = "gaussian-regression-random-effects",
      formula = "~ -1 + x_fac3 + (x_fac3 - 1 || id)",
      scale_policy = "random-effects,spike-and-slab-indicator",
      prior_features = "simple,formula,factor,random-effects,spike-and-slab",
      expected_monitor = c(
        "mu_x_fac3[1]", "mu_x_fac3[2]", "mu_x_fac3[3]",
        "mu_intercept",
        "mu__xREx__id_x_fac3_indicator",
        "mu__xREx__id_x_fac3_inclusion",
        "mu__xREx__id_x_fac3[1]", "mu__xREx__id_x_fac3[2]",
        "mu__xREx__id_x_fac3[3]",
        "mu__xREx__id_x_fac3_variable[1]", "mu__xREx__id_x_fac3_variable[2]",
        "mu__xREx__id_x_fac3_variable[3]",
        "sigma",
        .bayestools_random_z_monitors("mu__xREx__id_xRE_Zx", 10L, 3L)
      ),
      expected_formula_parameters = "mu",
      oracle_type = "formula-fixture-metadata",
      expected_chains = 2L,
      expected_iterations = 500L,
      flags = list(simple_priors = TRUE, factor_priors = TRUE, formulas = TRUE, random_effects = TRUE)
    ),
    catalog_row(
      "fit_spike_factors",
      has_marglik = FALSE,
      model_family = "gaussian-regression",
      formula = "~ x_fac2i + x_fac3o + x_fac3t + x_fac3md - 1",
      scale_policy = "point-prior-fixed",
      prior_features = "formula,factor,point",
      expected_monitor = c(
        "mu_x_fac2i[1]", "mu_x_fac2i[2]",
        "mu_x_fac3o[1]", "mu_x_fac3o[2]",
        "mu_x_fac3t[1]", "mu_x_fac3t[2]",
        "mu_x_fac3md[1]", "mu_x_fac3md[2]",
        "mu_intercept", "sigma"
      ),
      expected_formula_parameters = "mu",
      oracle_type = "formula-fixture-metadata",
      expected_chains = 2L,
      expected_iterations = 500L,
      flags = list(factor_priors = TRUE, formulas = TRUE)
    ),
    catalog_row(
      "fit_joint_complex",
      has_marglik = FALSE,
      model_family = "gaussian-regression",
      formula = "~ x_cont1 + x_fac3t",
      scale_policy = "mixture-indicator,spike-and-slab-indicator,multiply-by",
      prior_features = "simple,formula,factor,mixture,spike-and-slab",
      expected_monitor = c(
        "mu_intercept_indicator", "mu_intercept",
        "mu_x_cont1_indicator", "mu_x_cont1",
        "mu_x_fac3t_indicator", "mu_x_fac3t_inclusion",
        "mu_x_fac3t[1]", "mu_x_fac3t[2]",
        "mu_x_fac3t_variable[1]", "mu_x_fac3t_variable[2]",
        "sigma_indicator", "sigma"
      ),
      expected_formula_parameters = "mu",
      oracle_type = "formula-fixture-metadata",
      expected_chains = 2L,
      expected_iterations = 500L,
      flags = list(
        simple_priors = TRUE, factor_priors = TRUE, spike_and_slab_priors = TRUE,
        mixture_priors = TRUE, formulas = TRUE
      )
    ),
    catalog_row(
      "fit_expression_spike_slab",
      has_marglik = FALSE,
      model_family = "prior-only-expression",
      scale_policy = "expression-linked,spike-and-slab-indicator",
      prior_features = "simple,expression,spike-and-slab",
      expected_monitor = c(
        "x_indicator", "x_inclusion", "x", "x_variable", "x_sigma"
      ),
      expected_chains = 2L,
      expected_iterations = 500L,
      flags = list(simple_priors = TRUE, spike_and_slab_priors = TRUE, expression_priors = TRUE)
    ),
    catalog_row(
      "fit_no_autofit",
      has_marglik = FALSE,
      model_family = "normal-location",
      scale_policy = "no-autofit",
      prior_features = "simple",
      expected_monitor = "m",
      expected_chains = 2L,
      expected_iterations = 100L,
      flags = list(simple_priors = TRUE)
    ),
    catalog_row(
      "fit_autofit_error",
      has_marglik = FALSE,
      model_family = "normal-location",
      scale_policy = "autofit-max-error",
      prior_features = "simple,autofit",
      expected_monitor = "m",
      expected_chains = 2L,
      expected_iterations = NA_integer_,
      flags = list(simple_priors = TRUE, autofit = TRUE)
    ),
    catalog_row(
      "fit_autofit_ess",
      has_marglik = FALSE,
      model_family = "normal-location",
      scale_policy = "autofit-min-ess",
      prior_features = "simple,autofit",
      expected_monitor = "m",
      expected_chains = 2L,
      expected_iterations = NA_integer_,
      flags = list(simple_priors = TRUE, autofit = TRUE)
    ),
    catalog_row(
      "fit_marginal_0",
      has_marglik = TRUE,
      model_family = "gaussian-regression",
      formula = "~ x_cont1 + x_fac2t + x_cont1 * x_fac3md",
      scale_policy = "point-prior-fixed,multiply-by",
      prior_features = "formula,factor,interaction,point",
      expected_monitor = c(
        "mu_intercept", "mu_x_cont1", "mu_x_fac2t",
        "mu_x_fac3md[1]", "mu_x_fac3md[2]",
        "mu_x_cont1__xXx__x_fac3md[1]", "mu_x_cont1__xXx__x_fac3md[2]",
        "sigma"
      ),
      expected_formula_parameters = "mu",
      oracle_type = "formula-fixture-metadata",
      expected_chains = 2L,
      expected_iterations = 500L,
      flags = list(factor_priors = TRUE, formulas = TRUE, interactions = TRUE)
    ),
    catalog_row(
      "fit_marginal_1",
      has_marglik = TRUE,
      model_family = "gaussian-regression",
      formula = "~ x_cont1 + x_fac2t + x_cont1 * x_fac3md",
      scale_policy = "multiply-by",
      prior_features = "formula,factor,interaction",
      expected_monitor = c(
        "mu_intercept", "mu_x_cont1", "mu_x_fac2t",
        "mu_x_fac3md[1]", "mu_x_fac3md[2]",
        "mu_x_cont1__xXx__x_fac3md[1]", "mu_x_cont1__xXx__x_fac3md[2]",
        "sigma"
      ),
      expected_formula_parameters = "mu",
      oracle_type = "formula-fixture-metadata",
      expected_chains = 2L,
      expected_iterations = 500L,
      flags = list(factor_priors = TRUE, formulas = TRUE, interactions = TRUE)
    ),
    catalog_row(
      "fit_marginal_ss",
      has_marglik = FALSE,
      model_family = "gaussian-regression",
      formula = "~ x_cont1 + x_fac2t + x_cont1 * x_fac3md",
      scale_policy = "mixture-indicator,spike-and-slab-indicator,multiply-by",
      prior_features = "formula,factor,interaction,mixture,spike-and-slab",
      expected_monitor = c(
        "mu_intercept",
        "mu_x_cont1_indicator", "mu_x_cont1",
        "mu_x_fac2t_indicator", "mu_x_fac2t_inclusion",
        "mu_x_fac2t", "mu_x_fac2t_variable",
        "mu_x_fac3md_indicator", "mu_x_fac3md_inclusion",
        "mu_x_fac3md[1]", "mu_x_fac3md[2]",
        "mu_x_fac3md_variable[1]", "mu_x_fac3md_variable[2]",
        "mu_x_cont1__xXx__x_fac3md_indicator",
        "mu_x_cont1__xXx__x_fac3md_inclusion",
        "mu_x_cont1__xXx__x_fac3md[1]", "mu_x_cont1__xXx__x_fac3md[2]",
        "mu_x_cont1__xXx__x_fac3md_variable[1]", "mu_x_cont1__xXx__x_fac3md_variable[2]",
        "sigma"
      ),
      expected_formula_parameters = "mu",
      oracle_type = "formula-fixture-metadata",
      expected_chains = 2L,
      expected_iterations = 500L,
      flags = list(
        factor_priors = TRUE, spike_and_slab_priors = TRUE, mixture_priors = TRUE,
        formulas = TRUE, interactions = TRUE
      )
    ),
    catalog_row(
      "fit_pet",
      has_marglik = TRUE,
      model_family = "prior-only-publication-bias",
      prior_features = "publication-bias,PET",
      expected_monitor = c("mu", "PET"),
      expected_chains = 1L,
      expected_iterations = 2000L,
      flags = list(pub_bias_priors = TRUE)
    ),
    catalog_row(
      "fit_peese",
      has_marglik = TRUE,
      model_family = "prior-only-publication-bias",
      prior_features = "publication-bias,PEESE",
      expected_monitor = c("mu", "PEESE"),
      expected_chains = 1L,
      expected_iterations = 2000L,
      flags = list(pub_bias_priors = TRUE)
    ),
    catalog_row(
      "fit_missing",
      has_marglik = TRUE,
      model_family = "prior-only-scalar",
      prior_features = "simple",
      expected_monitor = "mu",
      expected_chains = 1L,
      expected_iterations = 2000L,
      flags = list(simple_priors = TRUE)
    ),
    catalog_row(
      "fit_wf_onesided",
      has_marglik = TRUE,
      model_family = "prior-only-weightfunction",
      scale_policy = "weightfunction-cumulative",
      prior_features = "weightfunction",
      expected_monitor = c("omega[1]", "omega[2]"),
      expected_chains = 1L,
      expected_iterations = 2000L,
      flags = list(weightfunction_priors = TRUE)
    ),
    catalog_row(
      "fit_wf_twosided",
      has_marglik = TRUE,
      model_family = "prior-only-weightfunction",
      scale_policy = "weightfunction-cumulative",
      prior_features = "weightfunction",
      expected_monitor = c("omega[1]", "omega[2]", "omega[3]"),
      expected_chains = 1L,
      expected_iterations = 2000L,
      flags = list(weightfunction_priors = TRUE)
    ),
    catalog_row(
      "fit_wf_missing",
      has_marglik = TRUE,
      model_family = "prior-only-scalar",
      prior_features = "simple",
      expected_monitor = "mu",
      expected_chains = 1L,
      expected_iterations = 2000L,
      flags = list(simple_priors = TRUE)
    ),
    catalog_row(
      "fit_orthonormal_0",
      has_marglik = TRUE,
      model_family = "gaussian-regression",
      formula = "~ 1",
      prior_features = "formula,factor",
      expected_monitor = c("mu_intercept", "sigma"),
      expected_formula_parameters = "mu",
      oracle_type = "formula-fixture-metadata",
      expected_chains = 4L,
      expected_iterations = 4000L,
      flags = list(factor_priors = TRUE, formulas = TRUE)
    ),
    catalog_row(
      "fit_orthonormal_1",
      has_marglik = TRUE,
      model_family = "gaussian-regression",
      formula = "~ x_fac3o",
      prior_features = "formula,factor",
      expected_monitor = c("mu_intercept", "mu_x_fac3o[1]", "mu_x_fac3o[2]", "sigma"),
      expected_formula_parameters = "mu",
      oracle_type = "formula-fixture-metadata",
      expected_chains = 4L,
      expected_iterations = 4000L,
      flags = list(factor_priors = TRUE, formulas = TRUE)
    ),
    catalog_row(
      "fit_complex_mixed",
      has_marglik = FALSE,
      model_family = "gaussian-regression-optional",
      formula = "~ x_cont1 + x_fac2t + x_fac3t",
      scale_policy = "mixture-indicator,spike-and-slab-indicator,multiply-by,weightfunction",
      prior_features = "formula,publication-bias,weightfunction,mixture,spike-and-slab",
      expected_monitor = c(
        "mu_intercept_indicator", "mu_intercept",
        "mu_x_cont1_indicator", "mu_x_cont1_inclusion",
        "mu_x_cont1", "mu_x_cont1_variable",
        "mu_x_fac2t_indicator", "mu_x_fac2t",
        "mu_x_fac3t_indicator", "mu_x_fac3t[1]", "mu_x_fac3t[2]",
        "sigma_indicator", "sigma",
        "bias_indicator", "omega[1]", "omega[2]", "omega[3]", "omega[4]", "PET"
      ),
      expected_formula_parameters = "mu",
      oracle_type = "formula-fixture-metadata",
      expected_chains = 1L,
      expected_iterations = 500L,
      flags = list(
        pub_bias_priors = TRUE, weightfunction_priors = TRUE, spike_and_slab_priors = TRUE,
        mixture_priors = TRUE, formulas = TRUE
      )
    ),
    catalog_row(
      "fit_simple_formula_mixed",
      has_marglik = FALSE,
      model_family = "gaussian-regression-optional",
      formula = "~ x_cont1 + x_fac2t + x_fac3t",
      scale_policy = "multiply-by",
      prior_features = "simple,formula,factor",
      expected_monitor = c("mu_intercept", "mu_x_cont1", "mu_x_fac2t", "mu_x_fac3t[1]", "mu_x_fac3t[2]", "sigma"),
      expected_formula_parameters = "mu",
      oracle_type = "formula-fixture-metadata",
      expected_chains = 1L,
      expected_iterations = 500L,
      flags = list(simple_priors = TRUE, factor_priors = TRUE, formulas = TRUE)
    ),
    catalog_row(
      "fit_complex_bias",
      has_marglik = FALSE,
      model_family = "prior-only-publication-bias-optional",
      scale_policy = "mixture-indicator,weightfunction",
      prior_features = "publication-bias,weightfunction,mixture,PET,PEESE",
      expected_monitor = c("mu", "bias_indicator", "omega[1]", "omega[2]", "omega[3]", "omega[4]", "PET", "PEESE"),
      expected_chains = 1L,
      expected_iterations = 500L,
      flags = list(pub_bias_priors = TRUE, weightfunction_priors = TRUE, mixture_priors = TRUE)
    ),
    catalog_row(
      "fit_dual_param_regression",
      has_marglik = TRUE,
      model_family = "gaussian-dual-parameter-regression",
      formula = "mu: ~ x_mu; log_sigma: ~ x_sigma",
      scale_policy = "automatic,log-intercept",
      prior_features = "simple,formula,formula_scale",
      expected_monitor = c("mu_intercept", "mu_x_mu", "log_sigma_intercept", "log_sigma_x_sigma"),
      expected_formula_parameters = c("mu", "log_sigma"),
      expected_formula_scale = c(mu = "mu_x_mu", log_sigma = "log_sigma_x_sigma"),
      oracle_type = "formula-scale-fixture-metadata",
      expected_chains = 2L,
      expected_iterations = 500L,
      flags = list(simple_priors = TRUE, formulas = TRUE),
      tolerance = 1e-10
    ),
    catalog_row(
      "fit_dnode_allocation",
      has_marglik = FALSE,
      model_family = "gaussian-regression-random-effects",
      formula = '~ 1 + x + us(1 + x | g) + random(1 | d, name = "d", covariance = "diag")',
      scale_policy = "random-effects,variance-allocation,automatic",
      prior_features = "simple,formula,random-effects,variance-allocation",
      expected_monitor = c(
        "mu_intercept", "mu_x", "mu__xRE_ALLOCx_tot__allocation_sd",
        .bayestools_allocation_weight_monitors("mu__xRE_ALLOCx_tot__weight", 2L),
        "mu__xRE_ALLOCx_tot__include_d_prob",
        .bayestools_allocation_weight_monitors("mu__xRE_ALLOCx_gc__weight", 2L),
        "mu__xRE_ALLOCx_tot__include_d_indicator", "mu__xREx__g_intercept", "mu__xREx__g_x",
        .bayestools_lkj_monitors("mu__xREx__g", 2L),
        .bayestools_random_z_monitors("mu__xREx__g_xRE_Zx", 6L, 2L),
        "mu__xREx__d_intercept",
        .bayestools_random_z_monitors("mu__xREx__d_xRE_Zx", 3L, 1L)
      ),
      expected_formula_parameters = "mu",
      expected_formula_scale = c(mu = "mu_x"),
      oracle_type = "formula-fixture-metadata",
      expected_chains = 1L,
      expected_iterations = 100L,
      flags = list(simple_priors = TRUE, formulas = TRUE, random_effects = TRUE, assertion_only = TRUE)
    ),
    catalog_row(
      "fit_dnode_allocation_external",
      has_marglik = FALSE,
      model_family = "gaussian-regression-random-effects",
      formula = '~ 1 + random(1 | g, name = "g", covariance = "diag") + random(1 | d, name = "d", covariance = "diag")',
      scale_policy = "random-effects,variance-allocation,external-sd-source",
      prior_features = "simple,formula,random-effects,variance-allocation",
      expected_monitor = c(
        "mu_intercept",
        .bayestools_allocation_weight_monitors("mu__xRE_ALLOCx_tot__weight", 2L),
        "tau", "mu__xREx__g_intercept",
        .bayestools_random_z_monitors("mu__xREx__g_xRE_Zx", 6L, 1L),
        "mu__xREx__d_intercept",
        .bayestools_random_z_monitors("mu__xREx__d_xRE_Zx", 3L, 1L)
      ),
      expected_formula_parameters = "mu",
      oracle_type = "formula-fixture-metadata",
      expected_chains = 1L,
      expected_iterations = 100L,
      flags = list(simple_priors = TRUE, formulas = TRUE, random_effects = TRUE, assertion_only = TRUE)
    ),
    catalog_row(
      "fit_dnode_correlation",
      has_marglik = FALSE,
      model_family = "gaussian-regression-random-effects",
      formula = '~ 1 + cs(t | g) + ar1(t | s) + car(time | d) + hcs(t | p)',
      scale_policy = "random-effects,scalar-correlation",
      prior_features = "simple,formula,random-effects,scalar-correlation",
      expected_monitor = c(
        "mu_intercept", "mu__xREx__g_sd", "mu__xREx__g_rho_logit", "mu__xREx__s_sd", "mu__xREx__s_rho_z", "mu__xREx__d_sd", "mu__xREx__d_rho_logit",
        .bayestools_indexed_monitors("mu__xREx__p_t", 4L),
        "mu__xREx__p_rho_z", "mu__xREx__g_rho",
        .bayestools_random_z_monitors("mu__xREx__g_xRE_Zx", 6L, 4L),
        "mu__xREx__s_rho",
        .bayestools_random_z_monitors("mu__xREx__s_xRE_Zx", 4L, 4L),
        "mu__xREx__d_rho",
        .bayestools_random_z_monitors("mu__xREx__d_xRE_Zx", 3L, 4L),
        "mu__xREx__p_rho",
        .bayestools_random_z_monitors("mu__xREx__p_xRE_Zx", 3L, 4L)
      ),
      expected_formula_parameters = "mu",
      oracle_type = "formula-fixture-metadata",
      expected_chains = 1L,
      expected_iterations = 100L,
      flags = list(simple_priors = TRUE, formulas = TRUE, random_effects = TRUE, assertion_only = TRUE)
    ),
    catalog_row(
      "fit_dnode_lkj",
      has_marglik = FALSE,
      model_family = "gaussian-regression-random-effects",
      formula = '~ 1 + x + z + us(1 + x + z | g) + us(1 + x | s)',
      scale_policy = "random-effects,lkj,automatic",
      prior_features = "simple,formula,random-effects,lkj",
      expected_monitor = c(
        "mu_intercept", "mu_x", "mu_z", "mu__xREx__g_intercept", "mu__xREx__g_x", "mu__xREx__g_z", "mu__xREx__s_intercept", "mu__xREx__s_x",
        .bayestools_lkj_monitors("mu__xREx__g", 3L, cpc = TRUE),
        .bayestools_random_z_monitors("mu__xREx__g_xRE_Zx", 6L, 3L),
        .bayestools_lkj_monitors("mu__xREx__s", 2L),
        .bayestools_random_z_monitors("mu__xREx__s_xRE_Zx", 4L, 2L)
      ),
      expected_formula_parameters = "mu",
      expected_formula_scale = c(mu = "mu_x"),
      oracle_type = "formula-fixture-metadata",
      expected_chains = 1L,
      expected_iterations = 100L,
      flags = list(simple_priors = TRUE, formulas = TRUE, random_effects = TRUE, assertion_only = TRUE)
    ),
    catalog_row(
      "fit_dnode_omega_cumulative",
      has_marglik = FALSE,
      model_family = "normal-location-weightfunction",
      scale_policy = "weightfunction",
      prior_features = "simple,weightfunction",
      expected_monitor = c(
        "m",
        .bayestools_indexed_monitors("omega", 5L),
        .bayestools_indexed_monitors("eta", 3L)
      ),
      expected_chains = 1L,
      expected_iterations = 100L,
      flags = list(simple_priors = TRUE, weightfunction_priors = TRUE, assertion_only = TRUE)
    ),
    catalog_row(
      "fit_dnode_omega_binary",
      has_marglik = FALSE,
      model_family = "normal-location-weightfunction",
      scale_policy = "weightfunction",
      prior_features = "simple,weightfunction",
      expected_monitor = c(
        "m",
        .bayestools_indexed_monitors("omega", 3L)
      ),
      expected_chains = 1L,
      expected_iterations = 100L,
      flags = list(simple_priors = TRUE, weightfunction_priors = TRUE, assertion_only = TRUE)
    ),
    catalog_row(
      "fit_dnode_omega_log_independent",
      has_marglik = FALSE,
      model_family = "normal-location-weightfunction",
      scale_policy = "weightfunction",
      prior_features = "simple,weightfunction",
      expected_monitor = c(
        "m",
        .bayestools_indexed_monitors("omega", 3L),
        "log_omega[2]", "log_omega[3]"
      ),
      expected_chains = 1L,
      expected_iterations = 100L,
      flags = list(simple_priors = TRUE, weightfunction_priors = TRUE, assertion_only = TRUE)
    ),
    catalog_row(
      "fit_dnode_omega_fixed",
      has_marglik = FALSE,
      model_family = "normal-location-weightfunction",
      scale_policy = "weightfunction",
      prior_features = "simple,weightfunction",
      expected_monitor = c(
        "m",
        .bayestools_indexed_monitors("omega", 3L)
      ),
      expected_chains = 1L,
      expected_iterations = 100L,
      flags = list(simple_priors = TRUE, weightfunction_priors = TRUE, assertion_only = TRUE)
    ),
    catalog_row(
      "fit_dnode_omega_bias_mixture",
      has_marglik = FALSE,
      model_family = "normal-location-publication-bias",
      scale_policy = "mixture-indicator,weightfunction",
      prior_features = "simple,publication-bias,weightfunction,mixture,add-parameters",
      expected_monitor = c(
        "m", "bias_indicator",
        .bayestools_indexed_monitors("omega", 5L),
        "PET",
        .bayestools_indexed_monitors("eta_component_2", 3L),
        "omega_ratio_component_3", "log_omega_component_4[2]", "log_omega_component_4[3]"
      ),
      expected_chains = 1L,
      expected_iterations = 100L,
      flags = list(simple_priors = TRUE, pub_bias_priors = TRUE, weightfunction_priors = TRUE, mixture_priors = TRUE, add_parameters = TRUE, assertion_only = TRUE)
    ),
    catalog_row(
      "fit_dnode_mixture",
      has_marglik = FALSE,
      model_family = "normal-location-mixture",
      scale_policy = "mixture-indicator,spike-and-slab-indicator,weightfunction",
      prior_features = "simple,spike-and-slab,mixture,publication-bias,weightfunction,add-parameters",
      expected_monitor = c(
        "m", "a_indicator", "a_inclusion", "a", "a_variable", "b_indicator", "b", "bias_indicator",
        .bayestools_indexed_monitors("omega", 3L),
        "PET", "PEESE", "b_component_1", "b_component_3", "PET_1", "PEESE_1",
        .bayestools_indexed_monitors("eta_component_3", 3L)
      ),
      expected_chains = 1L,
      expected_iterations = 100L,
      flags = list(simple_priors = TRUE, pub_bias_priors = TRUE, weightfunction_priors = TRUE, spike_and_slab_priors = TRUE, mixture_priors = TRUE, add_parameters = TRUE, assertion_only = TRUE)
    ),
    catalog_row(
      "fit_dnode_mixture_factor",
      has_marglik = FALSE,
      model_family = "gaussian-regression",
      formula = '~ 1 + x + t',
      scale_policy = "mixture-indicator,spike-and-slab-indicator",
      prior_features = "simple,formula,factor,spike-and-slab,mixture,add-parameters",
      expected_monitor = c(
        "mu_intercept", "mu_x_indicator", "mu_x_inclusion", "mu_x", "mu_x_variable", "mu_t_indicator",
        .bayestools_indexed_monitors("mu_t", 3L),
        .bayestools_indexed_monitors("mu_t_component_2", 3L)
      ),
      expected_formula_parameters = "mu",
      oracle_type = "formula-fixture-metadata",
      expected_chains = 1L,
      expected_iterations = 100L,
      flags = list(simple_priors = TRUE, factor_priors = TRUE, spike_and_slab_priors = TRUE, mixture_priors = TRUE, formulas = TRUE, add_parameters = TRUE, assertion_only = TRUE)
    ),
    catalog_row(
      "fit_dnode_linear_predictor",
      has_marglik = FALSE,
      model_family = "gaussian-regression-random-effects",
      formula = '~ 1 + x + d + expression(0.25 * z[i]) + us(1 + x | g) + ar1(t | s)',
      scale_policy = "random-effects,lkj,scalar-correlation,multiply-by,automatic",
      prior_features = "simple,formula,factor,random-effects,expression,multiply-by,add-parameters",
      expected_monitor = c(
        "mu_intercept", "mu_x", "mu_d[1]", "mu_d[2]", "mu__xREx__g_intercept", "mu__xREx__g_x", "mu__xREx__s_sd", "mu__xREx__s_rho_z", "b_scale",
        .bayestools_indexed_monitors("mu", 24L),
        .bayestools_lkj_monitors("mu__xREx__g", 2L),
        .bayestools_random_z_monitors("mu__xREx__g_xRE_Zx", 6L, 2L),
        "mu__xREx__s_rho",
        .bayestools_random_z_monitors("mu__xREx__s_xRE_Zx", 4L, 4L)
      ),
      expected_formula_parameters = "mu",
      expected_formula_scale = c(mu = "mu_x"),
      oracle_type = "formula-fixture-metadata",
      expected_chains = 1L,
      expected_iterations = 100L,
      flags = list(simple_priors = TRUE, factor_priors = TRUE, formulas = TRUE, random_effects = TRUE, add_parameters = TRUE, assertion_only = TRUE)
    ),
    catalog_row(
      "fit_dnode_mean_centered",
      has_marglik = FALSE,
      model_family = "gaussian-regression-random-effects",
      formula = '~ 1 + x + id(1 | g)',
      scale_policy = "random-effects,mean-centered",
      prior_features = "simple,formula,random-effects,add-parameters",
      expected_monitor = c(
        "mu_intercept", "mu_x", "mu__xREx__g_sd",
        .bayestools_indexed_monitors("mu", 24L),
        .bayestools_random_z_monitors("mu__xREx__g_xRE_Zx", 6L, 1L)
      ),
      expected_formula_parameters = "mu",
      oracle_type = "formula-fixture-metadata",
      expected_chains = 1L,
      expected_iterations = 100L,
      flags = list(simple_priors = TRUE, formulas = TRUE, random_effects = TRUE, add_parameters = TRUE, assertion_only = TRUE)
    ),
    catalog_row(
      "fit_dnode_ar1",
      has_marglik = FALSE,
      model_family = "gaussian-regression-random-effects",
      formula = '~ 1 + ar1(t | s)',
      scale_policy = "random-effects,scalar-correlation",
      prior_features = "simple,formula,random-effects,scalar-correlation",
      expected_monitor = c(
        "mu_intercept", "mu__xREx__s_sd", "mu__xREx__s_rho_z", "mu__xREx__s_rho",
        .bayestools_random_z_monitors("mu__xREx__s_xRE_Zx", 4L, 4L)
      ),
      expected_formula_parameters = "mu",
      oracle_type = "formula-fixture-metadata",
      expected_chains = 1L,
      expected_iterations = 100L,
      flags = list(simple_priors = TRUE, formulas = TRUE, random_effects = TRUE, assertion_only = TRUE)
    ),
    catalog_row(
      "fit_dnode_row_source",
      has_marglik = FALSE,
      model_family = "gaussian-regression-random-effects",
      formula = '~ 1 + x + random(1 | g, name = "g", covariance = "diag") + diag(1 + x | s)',
      scale_policy = "random-effects,variance-allocation,external-sd-source",
      prior_features = "simple,formula,random-effects,variance-allocation,add-parameters",
      expected_monitor = c(
        "mu_intercept", "mu_x",
        .bayestools_allocation_weight_monitors("mu__xRE_ALLOCx_tot__weight", 2L),
        "mu__xRE_ALLOCx_tot__include_g_prob",
        .bayestools_allocation_weight_monitors("mu__xRE_ALLOCx_sc__weight", 2L),
        "tau_scale",
        .bayestools_indexed_monitors("tau", 24L),
        .bayestools_indexed_monitors("mu", 24L),
        "mu__xRE_ALLOCx_tot__include_g_indicator",
        .bayestools_random_z_monitors("mu__xREx__g_xRE_Zx", 6L, 1L),
        .bayestools_random_z_monitors("mu__xREx__s_xRE_Zx", 4L, 2L)
      ),
      expected_formula_parameters = "mu",
      oracle_type = "formula-fixture-metadata",
      expected_chains = 1L,
      expected_iterations = 100L,
      flags = list(simple_priors = TRUE, formulas = TRUE, random_effects = TRUE, add_parameters = TRUE, assertion_only = TRUE)
    ),
    catalog_row(
      "fit_dnode_row_source_us",
      has_marglik = FALSE,
      model_family = "gaussian-regression-random-effects",
      formula = '~ 1 + x + us(1 + x | g)',
      scale_policy = "random-effects,variance-allocation,external-sd-source,automatic",
      prior_features = "simple,formula,random-effects,variance-allocation,add-parameters",
      expected_monitor = c(
        "mu_intercept", "mu_x",
        .bayestools_allocation_weight_monitors("mu__xRE_ALLOCx_sc__weight", 2L),
        "tau_scale",
        .bayestools_indexed_monitors("tau", 24L),
        .bayestools_lkj_monitors("mu__xREx__g", 2L),
        .bayestools_random_z_monitors("mu__xREx__g_xRE_Zx", 6L, 2L)
      ),
      expected_formula_parameters = "mu",
      expected_formula_scale = c(mu = "mu_x"),
      oracle_type = "formula-fixture-metadata",
      expected_chains = 1L,
      expected_iterations = 100L,
      flags = list(simple_priors = TRUE, formulas = TRUE, random_effects = TRUE, add_parameters = TRUE, assertion_only = TRUE)
    ),
    catalog_row(
      "fit_dnode_row_source_values",
      has_marglik = FALSE,
      model_family = "gaussian-regression-random-effects",
      formula = '~ 1 + x + random(1 | g, name = "g", covariance = "diag") + diag(1 + x | s)',
      scale_policy = "random-effects,variance-allocation,external-sd-source",
      prior_features = "simple,formula,random-effects,variance-allocation,add-parameters",
      expected_monitor = c(
        "mu_intercept", "mu_x",
        .bayestools_allocation_weight_monitors("mu__xRE_ALLOCx_tot__weight", 2L),
        "mu__xRE_ALLOCx_tot__include_g_prob",
        .bayestools_allocation_weight_monitors("mu__xRE_ALLOCx_sc__weight", 2L),
        "tau_scale",
        .bayestools_indexed_monitors("tau", 24L),
        .bayestools_indexed_monitors("mu", 24L),
        "mu__xRE_ALLOCx_tot__include_g_indicator",
        .bayestools_random_z_monitors("mu__xREx__g_xRE_Zx", 6L, 1L),
        .bayestools_random_z_monitors("mu__xREx__s_xRE_Zx", 4L, 2L)
      ),
      expected_formula_parameters = "mu",
      oracle_type = "formula-fixture-metadata",
      expected_chains = 1L,
      expected_iterations = 100L,
      flags = list(simple_priors = TRUE, formulas = TRUE, random_effects = TRUE, add_parameters = TRUE, assertion_only = TRUE)
    ),
    catalog_row("fit_formula_multiplier_state", has_marglik = FALSE,
      model_family = "gaussian-regression", formula = "~ x", scale_policy = "automatic,multiply-by",
      prior_features = "point,formula,mixture,multiply-by",
      expected_monitor = c("mu_intercept", "mu_x", "sigma_indicator", "sigma", "mu[1]", "mu[2]", "mu[3]"),
      expected_formula_parameters = "mu", expected_formula_scale = "mu_x",
      oracle_type = "formula-fixture-metadata", expected_chains = 2L, expected_iterations = 500L,
      flags = list(formulas = TRUE, simple_priors = TRUE, mixture_priors = TRUE, add_parameters = TRUE, assertion_only = TRUE)),
    catalog_row("fit_formula_multiplier_zero", has_marglik = FALSE,
      model_family = "gaussian-regression", formula = "~ x", scale_policy = "automatic,multiply-by",
      prior_features = "point,formula,multiply-by",
      expected_monitor = c("mu_intercept", "mu_x", "sigma", "dummy", "mu[1]", "mu[2]", "mu[3]"),
      expected_formula_parameters = "mu", expected_formula_scale = "mu_x",
      oracle_type = "formula-fixture-metadata", expected_chains = 2L, expected_iterations = 500L,
      flags = list(formulas = TRUE, simple_priors = TRUE, add_parameters = TRUE, assertion_only = TRUE)),
    catalog_row("fit_hypothesis_sigma_units", has_marglik = FALSE,
      model_family = "gaussian-regression", formula = "~ x + f", scale_policy = "automatic,multiply-by",
      prior_features = "simple,formula,factor,multiply-by",
      expected_monitor = c("mu_intercept", "mu_x", "mu_f[1]", "mu_f[2]", "sigma"),
      expected_formula_parameters = "mu", expected_formula_scale = "mu_x",
      oracle_type = "formula-fixture-metadata", expected_chains = 2L, expected_iterations = 1000L,
      flags = list(simple_priors = TRUE, factor_priors = TRUE, formulas = TRUE, assertion_only = TRUE)),
    catalog_row("fit_formula_multiplier_missing", has_marglik = FALSE,
      model_family = "gaussian-regression", formula = "~ 1", scale_policy = "none",
      prior_features = "point,formula",
      expected_monitor = c("mu_intercept", "dummy", "mu[1]", "mu[2]", "mu[3]"),
      expected_formula_parameters = "mu", oracle_type = "formula-fixture-metadata",
      expected_chains = 2L, expected_iterations = 500L,
      flags = list(formulas = TRUE, simple_priors = TRUE, add_parameters = TRUE, assertion_only = TRUE)),
    catalog_row("fit_fitted_scale_no_map", has_marglik = FALSE,
      model_family = "gaussian-regression", formula = "~ g:x", scale_policy = "automatic",
      prior_features = "simple,formula,factor,interaction,formula_scale",
      expected_monitor = c("mu_intercept", paste0("mu_g__xXx__x[", 1:3, "]")),
      expected_formula_parameters = "mu", expected_formula_scale = c(mu = "mu_x"),
      oracle_type = "formula-fixture-metadata", expected_chains = 1L, expected_iterations = 200L,
      flags = list(simple_priors = TRUE, factor_priors = TRUE, formulas = TRUE, interactions = TRUE,
        assertion_only = TRUE)),
    catalog_row("fit_fitted_scale_ordered", has_marglik = FALSE,
      model_family = "gaussian-regression", formula = "~ x + f", scale_policy = "automatic,ordered-allocation",
      prior_features = "simple,formula,factor,ordered,formula_scale",
      expected_monitor = c("mu_intercept", "mu_x", "mu_f[1]", "mu_f[2]", "mu_f_ordered_total",
        .bayestools_indexed_monitors("prior_par_eta_mu_f_ordered_alloc_f_1", 2L)),
      expected_formula_parameters = "mu", expected_formula_scale = c(mu = "mu_x"),
      oracle_type = "formula-fixture-metadata", expected_chains = 1L, expected_iterations = 100L,
      flags = list(simple_priors = TRUE, factor_priors = TRUE, formulas = TRUE, assertion_only = TRUE)),
    catalog_row("fit_fitted_scale_support_low", has_marglik = FALSE,
      model_family = "gaussian-regression", formula = "~ x", scale_policy = "automatic,spike-and-slab-indicator",
      prior_features = "simple,formula,formula_scale,spike-and-slab,truncated",
      expected_monitor = c("mu_intercept", "mu_x_indicator", "mu_x_inclusion", "mu_x", "mu_x_variable"),
      expected_formula_parameters = "mu", expected_formula_scale = c(mu = "mu_x"),
      oracle_type = "formula-fixture-metadata", expected_chains = 1L, expected_iterations = 600L,
      flags = list(simple_priors = TRUE, spike_and_slab_priors = TRUE, formulas = TRUE, assertion_only = TRUE)),
    catalog_row("fit_fitted_scale_support_high", has_marglik = FALSE,
      model_family = "gaussian-regression", formula = "~ x", scale_policy = "automatic,spike-and-slab-indicator",
      prior_features = "simple,formula,formula_scale,spike-and-slab,truncated",
      expected_monitor = c("mu_intercept", "mu_x_indicator", "mu_x_inclusion", "mu_x", "mu_x_variable"),
      expected_formula_parameters = "mu", expected_formula_scale = c(mu = "mu_x"),
      oracle_type = "formula-fixture-metadata", expected_chains = 1L, expected_iterations = 600L,
      flags = list(simple_priors = TRUE, spike_and_slab_priors = TRUE, formulas = TRUE, assertion_only = TRUE)),
    catalog_row("fit_fitted_scale_support_null", has_marglik = FALSE,
      model_family = "gaussian-regression", formula = "~ x", scale_policy = "automatic,spike-and-slab-indicator",
      prior_features = "point,formula,formula_scale,spike-and-slab",
      expected_monitor = c("mu_intercept", "mu_x_indicator", "mu_x_inclusion", "mu_x", "mu_x_variable"),
      expected_formula_parameters = "mu", expected_formula_scale = c(mu = "mu_x"),
      oracle_type = "formula-fixture-metadata", expected_chains = 1L, expected_iterations = 600L,
      flags = list(simple_priors = TRUE, spike_and_slab_priors = TRUE, formulas = TRUE, assertion_only = TRUE)),
    catalog_row(
      "fit_dnode_multiplied",
      has_marglik = FALSE,
      model_family = "gaussian-regression",
      formula = '~ 1 + x + z',
      scale_policy = "multiply-by",
      prior_features = "simple,formula,multiply-by",
      expected_monitor = c("mu_intercept", "mu_x", "mu_z", "b_scale"),
      expected_formula_parameters = "mu",
      oracle_type = "formula-fixture-metadata",
      expected_chains = 1L,
      expected_iterations = 100L,
      flags = list(simple_priors = TRUE, formulas = TRUE, assertion_only = TRUE)
    ),
    catalog_row("fit_dnode_point_expression", has_marglik = FALSE,
      model_family = "gaussian-regression", formula = "~ x", scale_policy = "none",
      prior_features = "point,simple,formula,expression",
      expected_monitor = c("mu_intercept", "mu_x", "theta", "delta", paste0("mu[", 1:24, "]")),
      expected_formula_parameters = "mu", oracle_type = "formula-fixture-metadata",
      expected_chains = 1L, expected_iterations = 100L,
      flags = list(simple_priors = TRUE, formulas = TRUE, expression_priors = TRUE,
        add_parameters = TRUE, assertion_only = TRUE)),
    catalog_row("fit_dnode_point_expression_scaled", has_marglik = FALSE,
      model_family = "gaussian-regression", formula = "~ x", scale_policy = "automatic",
      prior_features = "point,simple,formula,formula_scale,expression",
      expected_monitor = c("mu_intercept", "mu_x", "theta", paste0("mu[", 1:24, "]")),
      expected_formula_parameters = "mu", expected_formula_scale = c(mu = "mu_x"),
      oracle_type = "formula-fixture-metadata",
      expected_chains = 1L, expected_iterations = 100L,
      flags = list(simple_priors = TRUE, formulas = TRUE, expression_priors = TRUE,
        add_parameters = TRUE, assertion_only = TRUE)),
    catalog_row("fit_dnode_point_expression_exact", has_marglik = FALSE,
      model_family = "gaussian-regression", formula = "~ x + z", scale_policy = "none",
      prior_features = "point,simple,formula,expression",
      expected_monitor = c("mu_intercept", "mu_x", "mu_z", "theta"),
      expected_formula_parameters = "mu", oracle_type = "formula-fixture-metadata",
      expected_chains = 1L, expected_iterations = 100L,
      flags = list(simple_priors = TRUE, formulas = TRUE, expression_priors = TRUE,
        assertion_only = TRUE)),
    catalog_row(
      "fit_label_log_intercept",
      has_marglik = FALSE,
      model_family = "gaussian-regression",
      formula = '~ 1 + x',
      scale_policy = "automatic,log-intercept",
      prior_features = "simple,formula,formula_scale",
      expected_monitor = c("mu_intercept", "mu_x"),
      expected_formula_parameters = "mu",
      expected_formula_scale = c(mu = "mu_x"),
      oracle_type = "formula-fixture-metadata",
      expected_chains = 1L,
      expected_iterations = 200L,
      flags = list(simple_priors = TRUE, formulas = TRUE, assertion_only = TRUE)
    ),
    catalog_row(
      "fit_label_ordered",
      has_marglik = FALSE,
      model_family = "gaussian-regression",
      formula = '~ 1 + f',
      scale_policy = "ordered-allocation",
      prior_features = "simple,formula,factor,ordered",
      expected_monitor = c(
        "mu_intercept", "mu_f[1]", "mu_f[2]", "mu_f_ordered_total",
        .bayestools_indexed_monitors("prior_par_eta_mu_f_ordered_alloc_f_1", 2L)
      ),
      expected_formula_parameters = "mu",
      oracle_type = "formula-fixture-metadata",
      expected_chains = 1L,
      expected_iterations = 100L,
      flags = list(simple_priors = TRUE, factor_priors = TRUE, formulas = TRUE, assertion_only = TRUE)
    ),
    catalog_row(
      "fit_ordered_literal_point",
      has_marglik=FALSE,model_family="gaussian-regression",formula='~ 1 + f',
      scale_policy="ordered-allocation",prior_features="simple,formula,factor,ordered,point",
      expected_monitor=c("mu_intercept",paste0("mu_f[",1:3,"]"),"mu_f_ordered_total"),
      expected_formula_parameters="mu",oracle_type="formula-fixture-metadata",
      expected_chains=1L,expected_iterations=100L,
      flags=list(simple_priors=TRUE,factor_priors=TRUE,formulas=TRUE,assertion_only=TRUE)
    ),
    catalog_row(
      "fit_label_random_slope",
      has_marglik = FALSE,
      model_family = "gaussian-regression-random-effects",
      formula = '~ 1 + x + (1 + x || g)',
      scale_policy = "random-effects,automatic",
      prior_features = "simple,formula,random-effects",
      expected_monitor = c(
        "mu_intercept", "mu_x", "mu__xREx__g_intercept", "mu__xREx__g_x",
        .bayestools_random_z_monitors("mu__xREx__g_xRE_Zx", 4L, 2L)
      ),
      expected_formula_parameters = "mu",
      expected_formula_scale = c(mu = "mu_x"),
      oracle_type = "formula-fixture-metadata",
      expected_chains = 1L,
      expected_iterations = 200L,
      flags = list(simple_priors = TRUE, formulas = TRUE, random_effects = TRUE, assertion_only = TRUE)
    ),
    catalog_row(
      "fit_label_random_slope_only",
      has_marglik = FALSE,
      model_family = "gaussian-regression-random-effects",
      formula = '~ 1 + x + (0 + x || g)',
      scale_policy = "random-effects,automatic",
      prior_features = "simple,formula,random-effects",
      expected_monitor = c(
        "mu_intercept", "mu_x", "mu__xREx__g_x",
        .bayestools_random_z_monitors("mu__xREx__g_xRE_Zx", 4L, 1L)
      ),
      expected_formula_parameters = "mu",
      expected_formula_scale = c(mu = "mu_x"),
      oracle_type = "formula-fixture-metadata",
      expected_chains = 1L,
      expected_iterations = 200L,
      flags = list(simple_priors = TRUE, formulas = TRUE, random_effects = TRUE, assertion_only = TRUE)
    ),
    catalog_row(
      "fit_label_random_intercept",
      has_marglik = FALSE,
      model_family = "gaussian-regression-random-effects",
      formula = '~ 1 + x + (1 | g)',
      scale_policy = "random-effects,automatic",
      prior_features = "simple,formula,random-effects",
      expected_monitor = c(
        "mu_intercept", "mu_x", "mu__xREx__g_intercept",
        .bayestools_random_z_monitors("mu__xREx__g_xRE_Zx", 4L, 1L)
      ),
      expected_formula_parameters = "mu",
      expected_formula_scale = c(mu = "mu_x"),
      oracle_type = "formula-fixture-metadata",
      expected_chains = 1L,
      expected_iterations = 200L,
      flags = list(simple_priors = TRUE, formulas = TRUE, random_effects = TRUE, assertion_only = TRUE)
    ),
    catalog_row(
      "fit_label_random_factor_slope",
      has_marglik = FALSE,
      model_family = "gaussian-regression-random-effects",
      formula = '~ 1 + f + (1 + f || g)',
      scale_policy = "random-effects",
      prior_features = "simple,formula,factor,random-effects",
      expected_monitor = c(
        "mu_intercept", "mu_f[1]", "mu_f[2]", "mu__xREx__g_intercept", "mu__xREx__g_f[1]", "mu__xREx__g_f[2]",
        .bayestools_random_z_monitors("mu__xREx__g_xRE_Zx", 4L, 3L)
      ),
      expected_formula_parameters = "mu",
      oracle_type = "formula-fixture-metadata",
      expected_chains = 1L,
      expected_iterations = 200L,
      flags = list(simple_priors = TRUE, factor_priors = TRUE, formulas = TRUE, random_effects = TRUE, assertion_only = TRUE)
    ),
    catalog_row(
      "fit_label_allocation",
      has_marglik = FALSE,
      model_family = "gaussian-regression-random-effects",
      formula = '~ 1 + x + (1 | g) + random(1 | d, name = "d", covariance = "diag")',
      scale_policy = "random-effects,variance-allocation,automatic",
      prior_features = "simple,formula,random-effects,variance-allocation",
      expected_monitor = c(
        "mu_intercept", "mu_x", "mu__xRE_ALLOCx_tot__allocation_sd",
        .bayestools_allocation_weight_monitors("mu__xRE_ALLOCx_tot__weight", 2L),
        "mu__xREx__g_intercept",
        .bayestools_random_z_monitors("mu__xREx__g_xRE_Zx", 5L, 1L),
        "mu__xREx__d_intercept",
        .bayestools_random_z_monitors("mu__xREx__d_xRE_Zx", 4L, 1L)
      ),
      expected_formula_parameters = "mu",
      expected_formula_scale = c(mu = "mu_x"),
      oracle_type = "formula-fixture-metadata",
      expected_chains = 1L,
      expected_iterations = 200L,
      flags = list(simple_priors = TRUE, formulas = TRUE, random_effects = TRUE, assertion_only = TRUE)
    ),
    catalog_row(
      "fit_re_summary_allocated",
      has_marglik = FALSE,
      model_family = "gaussian-regression-random-effects",
      formula = '~ 1 + x + us(1 + x | g) + us(1 + x | s) + us(1 + x | t) + us(1 + x | p)',
      scale_policy = "random-effects,lkj,variance-allocation,mixture-indicator,spike-and-slab-indicator,automatic",
      prior_features = "simple,formula,random-effects,lkj,variance-allocation,mixture,spike-and-slab",
      expected_monitor = c(
        "mu_intercept", "mu_x", "mu__xRE_ALLOCx_g_split__allocation_sd", "mu__xRE_ALLOCx_s_gate__allocation_sd", "mu__xRE_ALLOCx_s_gate__include_s_prob", "mu__xRE_ALLOCx_t_split__allocation_sd_indicator", "mu__xRE_ALLOCx_t_split__allocation_sd",
        .bayestools_allocation_weight_monitors("mu__xRE_ALLOCx_g_split__weight", 2L),
        .bayestools_allocation_weight_monitors("mu__xRE_ALLOCx_s_split__weight", 2L),
        .bayestools_allocation_weight_monitors("mu__xRE_ALLOCx_t_split__weight", 2L),
        "mu__xREx__p_intercept_indicator", "mu__xREx__p_intercept_inclusion", "mu__xREx__p_intercept", "mu__xREx__p_intercept_variable", "mu__xREx__p_x_indicator", "mu__xREx__p_x_inclusion", "mu__xREx__p_x", "mu__xREx__p_x_variable", "mu__xRE_ALLOCx_s_gate__include_s_indicator", "mu__xREx__g_intercept", "mu__xREx__g_x",
        .bayestools_lkj_monitors("mu__xREx__g", 2L),
        .bayestools_random_z_monitors("mu__xREx__g_xRE_Zx", 4L, 2L),
        "mu__xREx__s_intercept", "mu__xREx__s_x",
        .bayestools_lkj_monitors("mu__xREx__s", 2L),
        .bayestools_random_z_monitors("mu__xREx__s_xRE_Zx", 4L, 2L),
        "mu__xREx__t_intercept", "mu__xREx__t_x",
        .bayestools_lkj_monitors("mu__xREx__t", 2L),
        .bayestools_random_z_monitors("mu__xREx__t_xRE_Zx", 4L, 2L),
        .bayestools_lkj_monitors("mu__xREx__p", 2L),
        .bayestools_random_z_monitors("mu__xREx__p_xRE_Zx", 4L, 2L)
      ),
      expected_formula_parameters = "mu",
      expected_formula_scale = c(mu = "mu_x"),
      oracle_type = "formula-fixture-metadata",
      expected_chains = 1L,
      expected_iterations = 200L,
      flags = list(simple_priors = TRUE, spike_and_slab_priors = TRUE, mixture_priors = TRUE, formulas = TRUE, random_effects = TRUE, assertion_only = TRUE)
    ),
    catalog_row(
      "fit_re_summary_linear_predictor",
      has_marglik = FALSE,
      model_family = "gaussian-regression",
      formula = '~ 0 + x + z',
      scale_policy = "none",
      prior_features = "simple,formula,add-parameters",
      expected_monitor = c(
        "mu_x", "mu_z", "mu_intercept",
        .bayestools_indexed_monitors("mu", 6L)
      ),
      expected_formula_parameters = "mu",
      oracle_type = "formula-fixture-metadata",
      expected_chains = 1L,
      expected_iterations = 100L,
      flags = list(simple_priors = TRUE, formulas = TRUE, add_parameters = TRUE, assertion_only = TRUE)
    ),
    catalog_row(
      "fit_re_summary_point_components",
      has_marglik = FALSE,
      model_family = "gaussian-regression-random-effects",
      formula = '~ 1 + x + f + (1 | g)',
      scale_policy = "random-effects,mixture-indicator,spike-and-slab-indicator",
      prior_features = "formula,factor,random-effects,mixture,spike-and-slab",
      expected_monitor = c(
        "mu_intercept_indicator", "mu_intercept", "mu_x_indicator", "mu_x_inclusion", "mu_x", "mu_x_variable", "mu_f_indicator", "mu_f_inclusion", "mu_f[1]", "mu_f[2]", "mu_f_variable[1]", "mu_f_variable[2]", "mu__xREx__g_intercept_indicator", "mu__xREx__g_intercept_inclusion", "mu__xREx__g_intercept", "mu__xREx__g_intercept_variable",
        .bayestools_random_z_monitors("mu__xREx__g_xRE_Zx", 4L, 1L)
      ),
      expected_formula_parameters = "mu",
      oracle_type = "formula-fixture-metadata",
      expected_chains = 1L,
      expected_iterations = 200L,
      flags = list(factor_priors = TRUE, spike_and_slab_priors = TRUE, mixture_priors = TRUE, formulas = TRUE, random_effects = TRUE, assertion_only = TRUE)
    ),
    catalog_row(
      "fit_re_summary_mixture_sd",
      has_marglik = FALSE,
      model_family = "gaussian-regression-random-effects",
      formula = '~ 1 + (1 | g)',
      scale_policy = "random-effects,mixture-indicator",
      prior_features = "simple,formula,random-effects,mixture",
      expected_monitor = c(
        "mu_intercept", "mu__xREx__g_intercept_indicator", "mu__xREx__g_intercept",
        .bayestools_random_z_monitors("mu__xREx__g_xRE_Zx", 4L, 1L)
      ),
      expected_formula_parameters = "mu",
      oracle_type = "formula-fixture-metadata",
      expected_chains = 1L,
      expected_iterations = 200L,
      flags = list(simple_priors = TRUE, mixture_priors = TRUE, formulas = TRUE, random_effects = TRUE, assertion_only = TRUE)
    ),
    catalog_row(
      "fit_formula_draws_scaled_random",
      has_marglik = FALSE,
      model_family = "gaussian-regression-random-effects",
      formula = "~ 1 + x * d + diag(1 | g)",
      scale_policy = "automatic,random-effects",
      prior_features = "simple,factor,formula,interaction,random-effects",
      expected_monitor = c(
        "mu_intercept", "mu_x", "mu_d[1]", "mu_d[2]",
        "mu_x__xXx__d[1]", "mu_x__xXx__d[2]", "mu__xREx__g_intercept",
        .bayestools_random_z_monitors("mu__xREx__g_xRE_Zx", 6L, 1L)
      ),
      expected_formula_parameters = "mu",
      expected_formula_scale = c(mu = "mu_x"),
      oracle_type = "formula-fixture-metadata",
      expected_chains = 1L,
      expected_iterations = 100L,
      tolerance = 1e-14,
      flags = list(simple_priors = TRUE, factor_priors = TRUE, formulas = TRUE,
        random_effects = TRUE, interactions = TRUE, assertion_only = TRUE)
    ),
    catalog_row(
      "fit_formula_draws_expression_data",
      has_marglik = FALSE,
      model_family = "gaussian-regression-expression",
      formula = "~ 1 + x + expression(v[i])",
      scale_policy = "none",
      prior_features = "simple,formula,expression-data",
      expected_monitor = c("mu_intercept", "mu_x"),
      expected_formula_parameters = "mu",
      oracle_type = "formula-fixture-metadata",
      expected_chains = 1L,
      expected_iterations = 100L,
      tolerance = 1e-14,
      flags = list(simple_priors = TRUE, formulas = TRUE, assertion_only = TRUE)
    ),
    catalog_row(
      "fit_R2_random_treatment",
      has_marglik = FALSE,
      model_family = "gaussian-regression-random-effects",
      formula = "~ x + f + (1 + x + f | g)",
      scale_policy = "automatic,random-effects",
      prior_features = "simple,formula,random-effects,R2-budget",
      expected_monitor = c(
        "mu_intercept", "mu_x", "prior_par_z_mu_x", "mu_f[1]", "mu_f[2]", "prior_par_z_mu_f[1]",
        "prior_par_z_mu_f[2]", "mu_R2", .bayestools_indexed_monitors("mu_R2_allocation", 3L),
        .bayestools_indexed_monitors("prior_par_eta_mu_R2_allocation", 3L), "mu_R2_fixed_share_x",
        "mu_R2_fixed_share_f", "sigma", .bayestools_indexed_monitors("mu__xREx__g_xRE_STDx", 4L),
        "mu__xREx__g_intercept", "mu__xREx__g_x", "mu__xREx__g_f[1]", "mu__xREx__g_f[2]",
        .bayestools_lkj_monitors("mu__xREx__g", 4L),
        .bayestools_random_z_monitors("mu__xREx__g_xRE_Zx", 6L, 4L)
      ),
      expected_formula_parameters = "mu",
      expected_formula_scale = c(mu = "mu_x"),
      oracle_type = "formula-fixture-metadata",
      expected_chains = 1L,
      expected_iterations = 100L,
      flags = list(simple_priors = TRUE, formulas = TRUE, random_effects = TRUE, add_parameters = TRUE,
        assertion_only = TRUE)
    ),
    catalog_row(
      "fit_R2_random_orthonormal",
      has_marglik = FALSE,
      model_family = "gaussian-regression-random-effects",
      formula = "~ x + f + (1 + x + f | g)",
      scale_policy = "automatic,random-effects",
      prior_features = "simple,formula,random-effects,R2-budget",
      expected_monitor = c(
        "mu_intercept", "mu_x", "prior_par_z_mu_x", "mu_f[1]", "mu_f[2]", "prior_par_z_mu_f[1]",
        "prior_par_z_mu_f[2]", "mu_R2", .bayestools_indexed_monitors("mu_R2_allocation", 3L),
        .bayestools_indexed_monitors("prior_par_eta_mu_R2_allocation", 3L), "mu_R2_fixed_share_x",
        "mu_R2_fixed_share_f", "sigma", .bayestools_indexed_monitors("mu__xREx__g_xRE_STDx", 4L),
        "mu__xREx__g_intercept", "mu__xREx__g_x", "mu__xREx__g_f",
        # the exchangeable unit of 'f' samples no within-unit correlation
        .bayestools_lkj_monitors("mu__xREx__g", 4L, unit_size = 2L),
        .bayestools_random_z_monitors("mu__xREx__g_xRE_Zx", 6L, 4L)
      ),
      expected_formula_parameters = "mu",
      expected_formula_scale = c(mu = "mu_x"),
      oracle_type = "formula-fixture-metadata",
      expected_chains = 1L,
      expected_iterations = 100L,
      flags = list(simple_priors = TRUE, formulas = TRUE, random_effects = TRUE, add_parameters = TRUE,
        assertion_only = TRUE)
    ),
    catalog_row(
      "fit_R2_levels_treatment",
      has_marglik = FALSE,
      model_family = "gaussian-regression",
      formula = "~ x + f",
      prior_features = "simple,formula,R2-budget",
      expected_monitor = c(
        "mu_intercept", "mu_x", "prior_par_z_mu_x", "mu_f[1]", "mu_f[2]", "prior_par_z_mu_f[1]",
        "prior_par_z_mu_f[2]", "mu_R2", .bayestools_indexed_monitors("mu_R2_allocation", 2L),
        .bayestools_indexed_monitors("prior_par_eta_mu_R2_allocation", 2L), "sigma"
      ),
      expected_formula_parameters = "mu",
      oracle_type = "formula-fixture-metadata",
      expected_chains = 1L,
      expected_iterations = 1000L,
      flags = list(simple_priors = TRUE, formulas = TRUE, assertion_only = TRUE)
    ),
    catalog_row(
      "fit_R2_levels_gated",
      has_marglik = FALSE,
      model_family = "gaussian-regression",
      formula = "~ x + f",
      prior_features = "simple,formula,spike-and-slab,R2-budget",
      expected_monitor = c(
        "mu_intercept", "mu_x", "prior_par_z_mu_x", "mu_f[1]", "mu_f[2]", "prior_par_z_mu_f[1]",
        "prior_par_z_mu_f[2]", "mu_R2", "mu_R2_full", "mu_R2_indicator", "mu_R2_rate",
        .bayestools_indexed_monitors("mu_R2_gate", 2L), .bayestools_indexed_monitors("mu_R2_open", 2L),
        .bayestools_indexed_monitors("mu_R2_allocation", 2L),
        .bayestools_indexed_monitors("prior_par_eta_mu_R2_allocation", 2L), "mu_R2_variable", "sigma"
      ),
      expected_formula_parameters = "mu",
      oracle_type = "formula-fixture-metadata",
      expected_chains = 1L,
      expected_iterations = 2000L,
      flags = list(simple_priors = TRUE, formulas = TRUE, spike_and_slab_priors = TRUE, assertion_only = TRUE)
    ),
    catalog_row(
      "fit_convergence_observed_data",
      has_marglik = FALSE,
      model_family = "normal-regression-monitored-data",
      scale_policy = "monitored-data",
      prior_features = "simple,add-parameters",
      expected_monitor = c(
        "mu", "b", "N",
        .bayestools_indexed_monitors("x", 10L),
        .bayestools_indexed_monitors("y", 10L)
      ),
      expected_chains = 2L,
      expected_iterations = 100L,
      flags = list(simple_priors = TRUE, add_parameters = TRUE, assertion_only = TRUE)
    ),
    catalog_row(
      "fit_lkj_diagonal_K2",
      has_marglik = FALSE,
      model_family = "gaussian-regression-random-effects",
      formula = '~ 1 + x + z + (1 + x | id)',
      scale_policy = "random-effects,lkj,automatic",
      prior_features = "simple,formula,random-effects,lkj",
      expected_monitor = c(
        "mu_intercept", "mu_x", "mu_z", "mu__xREx__id_intercept", "mu__xREx__id_x",
        .bayestools_lkj_monitors("mu__xREx__id", 2L),
        .bayestools_random_z_monitors("mu__xREx__id_xRE_Zx", 6L, 2L)
      ),
      expected_formula_parameters = "mu",
      expected_formula_scale = c(mu = "mu_x"),
      oracle_type = "formula-fixture-metadata",
      expected_chains = 2L,
      expected_iterations = 300L,
      flags = list(simple_priors = TRUE, formulas = TRUE, random_effects = TRUE, assertion_only = TRUE)
    ),
    catalog_row(
      "fit_lkj_diagonal_K3",
      has_marglik = FALSE,
      model_family = "gaussian-regression-random-effects",
      formula = '~ 1 + x + z + (1 + x + z | id)',
      scale_policy = "random-effects,lkj",
      prior_features = "simple,formula,random-effects,lkj",
      expected_monitor = c(
        "mu_intercept", "mu_x", "mu_z", "mu__xREx__id_intercept", "mu__xREx__id_x", "mu__xREx__id_z",
        .bayestools_lkj_monitors("mu__xREx__id", 3L),
        .bayestools_random_z_monitors("mu__xREx__id_xRE_Zx", 6L, 3L)
      ),
      expected_formula_parameters = "mu",
      oracle_type = "formula-fixture-metadata",
      expected_chains = 2L,
      expected_iterations = 300L,
      flags = list(simple_priors = TRUE, formulas = TRUE, random_effects = TRUE, assertion_only = TRUE)
    ),
    catalog_row(
      "fit_lkj_factor_unit",
      has_marglik = FALSE,
      model_family = "gaussian-regression-random-effects",
      formula = '~ 1 + x + f + us(1 + x + f | id)',
      scale_policy = "random-effects,lkj,exchangeable-unit",
      prior_features = "simple,formula,factor,random-effects,lkj",
      expected_monitor = c(
        "mu_intercept", "mu_x", "mu_f[1]", "mu_f[2]", "mu_f[3]",
        "mu__xREx__id_intercept", "mu__xREx__id_x", "mu__xREx__id_f",
        .bayestools_lkj_monitors("mu__xREx__id", 5L, unit_size = 3L),
        .bayestools_random_z_monitors("mu__xREx__id_xRE_Zx", 6L, 5L)
      ),
      expected_formula_parameters = "mu",
      oracle_type = "formula-fixture-metadata",
      expected_chains = 2L,
      expected_iterations = 500L,
      flags = list(simple_priors = TRUE, factor_priors = TRUE, formulas = TRUE, random_effects = TRUE)
    ),
    catalog_row(
      "fit_hypothesis_hcs",
      has_marglik = FALSE,
      model_family = "gaussian-regression-random-effects",
      formula = '~ 1 + hcs(f | id)',
      scale_policy = "random-effects,structured-correlation",
      prior_features = "simple,formula,random-effects,hcs",
      expected_monitor = c(
        "mu_intercept", .bayestools_indexed_monitors("mu__xREx__id_f", 4L), "mu__xREx__id_rho"
      ),
      expected_formula_parameters = "mu",
      oracle_type = "formula-fixture-metadata",
      expected_chains = 2L,
      expected_iterations = 300L,
      flags = list(simple_priors = TRUE, formulas = TRUE, random_effects = TRUE, assertion_only = TRUE)
    ),
    catalog_row(
      "fit_hypothesis_car",
      has_marglik = FALSE,
      model_family = "gaussian-regression-random-effects",
      formula = '~ 1 + car(time | id)',
      scale_policy = "random-effects,structured-correlation",
      prior_features = "simple,formula,random-effects,car",
      expected_monitor = c("mu_intercept", "mu__xREx__id_sd", "mu__xREx__id_rho"),
      expected_formula_parameters = "mu",
      oracle_type = "formula-fixture-metadata",
      expected_chains = 2L,
      expected_iterations = 300L,
      flags = list(simple_priors = TRUE, formulas = TRUE, random_effects = TRUE, assertion_only = TRUE)
    ),
    catalog_row(
      "fit_hypothesis_spike_ar1",
      has_marglik = FALSE,
      model_family = "gaussian-regression-random-effects",
      formula = '~ 1 + ar1(f | id)',
      scale_policy = "random-effects,structured-correlation,spike-and-slab-indicator",
      prior_features = "simple,formula,random-effects,ar1,spike-and-slab",
      expected_monitor = c(
        "mu_intercept",
        "mu__xREx__id_sd_indicator", "mu__xREx__id_sd_inclusion", "mu__xREx__id_sd",
        "mu__xREx__id_sd_variable",
        "mu__xREx__id_rho_z_indicator", "mu__xREx__id_rho_z_inclusion", "mu__xREx__id_rho_z",
        "mu__xREx__id_rho_z_variable", "mu__xREx__id_rho"
      ),
      expected_formula_parameters = "mu",
      oracle_type = "formula-fixture-metadata",
      expected_chains = 2L,
      expected_iterations = 300L,
      flags = list(simple_priors = TRUE, spike_and_slab_priors = TRUE, formulas = TRUE, random_effects = TRUE, assertion_only = TRUE)
    )
  ))

  overrides <- do.call(rbind, lapply(catalog_rows, function(row) {
    flags <- as.list(rep(FALSE, length(flag_cols)))
    names(flags) <- flag_cols
    flags[names(row$flags)] <- row$flags

    data.frame(
      model_name = row$model_name,
      profile = row$profile,
      fit_file = paste0(row$model_name, ".RDS"),
      marglik_file = if (isTRUE(row$has_marglik)) paste0(row$model_name, ".RDS") else NA_character_,
      has_marglik = row$has_marglik,
      as.data.frame(flags, check.names = FALSE),
      model_family = row$model_family,
      formula = row$formula,
      scale_policy = row$scale_policy,
      prior_features = row$prior_features,
      oracle_type = row$oracle_type,
      expected_chains = row$expected_chains,
      expected_iterations = row$expected_iterations,
      expected_parameter_count = length(row$expected_monitor),
      tolerance = row$tolerance,
      stringsAsFactors = FALSE,
      check.names = FALSE
    )
  }))

  overrides$expected_monitor <- I(lapply(catalog_rows, `[[`, "expected_monitor"))
  overrides$expected_formula_parameters <- I(lapply(catalog_rows, `[[`, "expected_formula_parameters"))
  overrides$expected_formula_scale <- I(lapply(catalog_rows, `[[`, "expected_formula_scale"))
  rownames(overrides) <- NULL
  overrides
}

bayestools_expected_fit_catalog <- function() {
  catalog <- .bayestools_save_fit_catalog_rows()
  overrides <- bayestools_semantic_fit_catalog_overrides()

  missing_overrides <- setdiff(overrides$model_name, catalog$model_name)
  if (length(missing_overrides) > 0L) {
    stop(
      "Semantic fit catalog overrides are not generated by test-00-model-fits.R: ",
      paste(missing_overrides, collapse = ", "),
      call. = FALSE
    )
  }

  for (model_name in overrides$model_name) {
    catalog_index <- match(model_name, catalog$model_name)
    override_index <- match(model_name, overrides$model_name)

    for (column in names(overrides)) {
      catalog[[column]][catalog_index] <- overrides[[column]][override_index]
    }
  }

  rownames(catalog) <- NULL
  catalog
}

.bayestools_catalog_row <- function(catalog, model_name) {
  row_index <- match(model_name, catalog$model_name)
  if (is.na(row_index)) {
    stop("Model '", model_name, "' is not in the expected fit catalog.", call. = FALSE)
  }
  catalog[row_index, , drop = FALSE]
}

expect_registry_schema <- function(registry) {
  testthat::expect_s3_class(registry, "data.frame")

  required_columns <- bayestools_registry_schema_columns()
  missing_columns <- setdiff(required_columns, names(registry))
  testthat::expect_equal(
    length(missing_columns),
    0L
  )
  extra_columns <- setdiff(names(registry), required_columns)
  testthat::expect_equal(
    length(extra_columns),
    0L
  )

  testthat::expect_false(anyDuplicated(registry$model_name) > 0L)
  testthat::expect_type(registry$model_name, "character")
  testthat::expect_false(anyNA(registry$model_name))
  testthat::expect_true(all(nzchar(registry$model_name)))
  testthat::expect_type(registry$note, "character")
  testthat::expect_false(anyNA(registry$note))
  testthat::expect_true(all(nzchar(registry$note)))
  for (flag in c("has_marglik", bayestools_registry_flag_columns())) {
    testthat::expect_type(registry[[flag]], "logical")
    testthat::expect_false(anyNA(registry[[flag]]))
  }

  invisible(registry)
}

expect_registry_matches_expected_catalog <- function(registry, catalog = bayestools_expected_fit_catalog()) {
  expect_registry_schema(registry)

  missing_models <- setdiff(catalog$model_name, registry$model_name)
  testthat::expect_equal(
    length(missing_models),
    0L
  )
  extra_models <- setdiff(registry$model_name, catalog$model_name)
  testthat::expect_equal(
    length(extra_models),
    0L
  )

  for (model_name in catalog$model_name) {
    expected <- .bayestools_catalog_row(catalog, model_name)
    actual <- registry[match(model_name, registry$model_name), , drop = FALSE]

    for (flag in c("has_marglik", bayestools_registry_flag_columns())) {
      testthat::expect_identical(
        unname(actual[[flag]]),
        unname(expected[[flag]])
      )
    }
    testthat::expect_identical(
      unname(actual$note),
      unname(expected$note)
    )
  }

  invisible(registry)
}

expect_registry_artifact_policy <- function(registry) {
  expect_registry_schema(registry)

  expected_fit_files <- paste0(registry$model_name, ".RDS")
  actual_fit_files <- basename(list.files(temp_fits_dir, pattern = "\\.RDS$", full.names = FALSE))
  testthat::expect_setequal(
    actual_fit_files,
    expected_fit_files
  )

  expected_marglik_files <- paste0(registry$model_name[registry$has_marglik], ".RDS")
  actual_marglik_files <- basename(list.files(temp_marglik_dir, pattern = "\\.RDS$", full.names = FALSE))
  testthat::expect_setequal(
    actual_marglik_files,
    expected_marglik_files
  )

  invisible(TRUE)
}

expect_expected_fit_catalog_schema <- function(catalog) {
  testthat::expect_s3_class(catalog, "data.frame")

  required_columns <- c(
    "model_name", "profile", "fit_file", "marglik_file", "has_marglik",
    bayestools_registry_flag_columns(),
    "model_family", "formula", "scale_policy", "prior_features",
    "oracle_type", "expected_chains",
    "expected_iterations", "expected_parameter_count", "tolerance", "note",
    "expected_monitor", "expected_formula_parameters", "expected_formula_scale"
  )
  testthat::expect_setequal(names(catalog), required_columns)

  character_columns <- c(
    "model_name", "profile", "fit_file", "marglik_file", "model_family",
    "formula", "scale_policy", "prior_features",
    "oracle_type", "note"
  )
  for (column in character_columns) {
    testthat::expect_type(catalog[[column]], "character")
  }

  for (flag in c("has_marglik", bayestools_registry_flag_columns())) {
    testthat::expect_type(catalog[[flag]], "logical")
    testthat::expect_false(anyNA(catalog[[flag]]), info = flag)
  }

  testthat::expect_false(anyDuplicated(catalog$model_name) > 0L)
  testthat::expect_false(anyNA(catalog$model_name))
  testthat::expect_true(all(nzchar(catalog$model_name)))
  testthat::expect_false(anyNA(catalog$fit_file))
  testthat::expect_true(all(nzchar(catalog$fit_file)))
  testthat::expect_equal(catalog$fit_file, paste0(catalog$model_name, ".RDS"))
  testthat::expect_equal(is.na(catalog$marglik_file), !catalog$has_marglik)
  testthat::expect_equal(
    catalog$marglik_file[catalog$has_marglik],
    paste0(catalog$model_name[catalog$has_marglik], ".RDS")
  )
  testthat::expect_true(all(catalog$profile %in% bayestools_known_test_profiles))
  testthat::expect_true(all(nzchar(catalog$model_family)))
  testthat::expect_true(all(nzchar(catalog$scale_policy)))
  testthat::expect_true(all(nzchar(catalog$prior_features)))
  testthat::expect_true(all(nzchar(catalog$oracle_type)))
  testthat::expect_true(all(nzchar(catalog$note)))

  list_columns <- c("expected_monitor", "expected_formula_parameters", "expected_formula_scale")
  for (column in list_columns) {
    testthat::expect_true(is.list(catalog[[column]]), info = column)
    testthat::expect_equal(length(catalog[[column]]), nrow(catalog), info = column)
    testthat::expect_true(
      all(vapply(catalog[[column]], is.character, logical(1))),
      info = column
    )
  }

  semantic_rows <- vapply(catalog$expected_monitor, length, integer(1)) > 0L
  testthat::expect_true(all(semantic_rows))
  testthat::expect_false(any(catalog$oracle_type == "registry-metadata"))
  testthat::expect_equal(
    catalog$expected_parameter_count[semantic_rows],
    vapply(catalog$expected_monitor[semantic_rows], length, integer(1))
  )
  testthat::expect_true(all(is.na(catalog$expected_parameter_count[!semantic_rows])))

  invisible(catalog)
}

expect_cache_completion_marker <- function(name = "model-fit",
                                           catalog = bayestools_expected_fit_catalog()) {
  marker_file <- .test_cache_indicator_file(name)
  testthat::expect_true(file.exists(marker_file))

  marker <- .test_cache_marker_values(marker_file)
  marker_value <- function(key) {
    if (!key %in% names(marker)) {
      return(NA_character_)
    }
    unname(marker[[key]])
  }

  testthat::expect_identical(marker_value("name"), name)
  testthat::expect_false(is.na(marker_value("completed_at")))
  testthat::expect_false(is.na(marker_value("test_files_dir")))
  testthat::expect_equal(
    normalizePath(marker_value("test_files_dir"), winslash = "/", mustWork = TRUE),
    normalizePath(test_files_dir, winslash = "/", mustWork = TRUE)
  )

  testthat::expect_identical(
    marker_value("required_fits"),
    .test_cache_name_line(catalog$model_name)
  )
  testthat::expect_identical(
    marker_value("required_margliks"),
    .test_cache_name_line(catalog$model_name[catalog$has_marglik])
  )

  registry_file <- file.path(test_files_dir, "model_registry.RDS")
  testthat::expect_true(file.exists(registry_file))
  testthat::expect_identical(
    marker_value("registry_md5"),
    .test_cache_file_md5(registry_file)
  )

  source_hashes <- .test_cache_source_hashes(name)
  testthat::expect_true(length(source_hashes) > 0L)
  for (source_name in names(source_hashes)) {
    testthat::expect_identical(
      marker_value(paste0("source_md5_", source_name)),
      unname(source_hashes[[source_name]]),
      info = paste("cache source hash:", source_name)
    )
  }

  testthat::expect_true(.test_cache_metadata_current(name, registry_file = registry_file))

  invisible(marker_file)
}

expect_fit_file_present <- function(model_name, catalog = bayestools_expected_fit_catalog()) {
  row <- .bayestools_catalog_row(catalog, model_name)
  path <- file.path(temp_fits_dir, row$fit_file)
  testthat::expect_true(file.exists(path))
  invisible(path)
}

expect_marglik_file_present_or_absent <- function(model_name, catalog = bayestools_expected_fit_catalog()) {
  row <- .bayestools_catalog_row(catalog, model_name)

  if (isTRUE(row$has_marglik)) {
    path <- file.path(temp_marglik_dir, row$marglik_file)
    testthat::expect_true(file.exists(path))
  } else {
    path <- file.path(temp_marglik_dir, paste0(model_name, ".RDS"))
    testthat::expect_false(file.exists(path))
  }

  invisible(path)
}

expect_marglik_object <- function(marglik) {
  testthat::expect_s3_class(marglik, "BayesTools_marglik")
  testthat::expect_identical(marglik$scale, "natural_log")
  testthat::expect_true("logml" %in% names(marglik))
  testthat::expect_type(marglik$logml, "double")
  testthat::expect_length(marglik$logml, 1L)
  testthat::expect_true(is.finite(marglik$logml))
  invisible(marglik)
}

.bayestools_fit_mcmc_list <- function(fit) {
  execution <- BayesTools::bt_execution(fit)
  samples <- coda::as.mcmc.list(fit)
  testthat::expect_identical(samples, execution$mcmc)
  testthat::expect_length(execution$end_state, length(samples))
  testthat::expect_true(all(vapply(execution$end_state, is.list, logical(1))))
  samples
}

expect_fit_monitors <- function(fit, expected_monitor) {
  testthat::expect_s3_class(fit, "bt_fit")
  testthat::expect_s3_class(fit, "BayesTools_fit")

  samples <- .bayestools_fit_mcmc_list(fit)
  monitored_columns <- lapply(samples, function(chain) colnames(as.matrix(chain)))

  for (chain_columns in monitored_columns) {
    testthat::expect_equal(chain_columns, expected_monitor)
  }

  invisible(monitored_columns[[1L]])
}

.bayestools_expected_formula_scale_by_parameter <- function(expected_formula_scale,
                                                            default_parameter = "mu") {
  if (length(expected_formula_scale) == 0L) {
    return(list())
  }

  scale_names <- names(expected_formula_scale)
  if (is.null(scale_names) || all(!nzchar(scale_names))) {
    out <- list(unname(expected_formula_scale))
    names(out) <- default_parameter
    return(out)
  }

  if (any(is.na(scale_names) | !nzchar(scale_names))) {
    stop("Named expected_formula_scale entries must all declare a formula parameter.", call. = FALSE)
  }

  split(unname(expected_formula_scale), scale_names)
}

.bayestools_catalog_formula_map <- function(formula_text, expected_parameters) {
  if (length(expected_parameters) == 0L || is.na(formula_text) || !nzchar(formula_text)) {
    return(list())
  }

  parse_formula <- function(text) {
    formula <- stats::as.formula(trimws(text), env = emptyenv())
    formula <- BayesTools:::.remove_response(formula)
    formula <- BayesTools:::.remove_expressions(formula)
    formula <- BayesTools:::.remove_random_effects(formula)
    if (attr(stats::terms(formula), "intercept") == 0) {
      formula <- formula_add_intercept(formula)
    }
    environment(formula) <- emptyenv()
    formula
  }

  parts <- strsplit(formula_text, "\\s*;\\s*")[[1]]
  parts <- parts[nzchar(parts)]
  if (length(parts) == 1L && !grepl("^[[:alnum:]_.]+\\s*:", parts)) {
    out <- list(parse_formula(parts))
    names(out) <- expected_parameters[[1]]
    return(out)
  }

  out <- list()
  for (part in parts) {
    match <- regexec("^([[:alnum:]_.]+)\\s*:\\s*(.+)$", part)
    pieces <- regmatches(part, match)[[1]]
    if (length(pieces) != 3L) {
      stop("Could not parse catalog formula declaration: ", part, call. = FALSE)
    }
    out[[pieces[[2]]]] <- parse_formula(pieces[[3]])
  }
  out[names(out) %in% expected_parameters]
}

expect_fit_formula_metadata <- function(fit, expected_formula_parameters = character(),
                                        expected_formula_scale = character()) {
  formula_design <- attr(fit, "formula_design")

  if (length(expected_formula_parameters) > 0L) {
    testthat::expect_false(is.null(formula_design))
    testthat::expect_setequal(names(formula_design), expected_formula_parameters)
  } else {
    testthat::expect_null(formula_design)
  }

  formula_scale <- attr(fit, "formula_scale")
  if (length(expected_formula_scale) > 0L) {
    expected_scale <- .bayestools_expected_formula_scale_by_parameter(expected_formula_scale)
    testthat::expect_false(is.null(formula_scale))
    for (parameter in names(expected_scale)) {
      testthat::expect_true(parameter %in% names(formula_scale))
      testthat::expect_setequal(names(formula_scale[[parameter]]), expected_scale[[parameter]])
      for (term in expected_scale[[parameter]]) {
        testthat::expect_equal(names(formula_scale[[parameter]][[term]]), c("mean", "sd"))
        testthat::expect_true(is.finite(formula_scale[[parameter]][[term]]$mean))
        testthat::expect_true(is.finite(formula_scale[[parameter]][[term]]$sd))
        testthat::expect_gt(formula_scale[[parameter]][[term]]$sd, 0)
      }
    }
  } else if(length(expected_formula_parameters) == 0L) {
    testthat::expect_null(formula_scale)
  }else{
    testthat::expect_setequal(names(formula_scale), expected_formula_parameters)
    testthat::expect_true(all(vapply(formula_scale, length, integer(1)) == 0L))
  }
  for(parameter in expected_formula_parameters){
    owner <- attr(formula_scale[[parameter]], "unscale_design", exact = TRUE)
    testthat::expect_identical(owner$schema_version, 2L)
    testthat::expect_identical(owner$owner_scope, "fit")
    testthat::expect_true(owner$complete)
    testthat::expect_identical(owner,
      attr(formula_design[[parameter]]$formula_scale, "unscale_design", exact = TRUE))
  }

  invisible(TRUE)
}

expect_fit_declared_metadata <- function(fit, row) {
  testthat::expect_s3_class(fit, "bt_fit")
  testthat::expect_s3_class(fit, "BayesTools_fit")

  fixture_metadata <- attr(fit, "fixture_metadata")
  testthat::expect_type(fixture_metadata, "list")
  testthat::expect_identical(fixture_metadata$schema_version, 1L)
  testthat::expect_identical(fixture_metadata$generated_by, "save_fit")
  testthat::expect_identical(fixture_metadata$cache_scope, "model-fit")
  testthat::expect_identical(fixture_metadata$model_name, unname(row$model_name))
  testthat::expect_identical(fixture_metadata$has_marglik, isTRUE(row$has_marglik))
  testthat::expect_identical(fixture_metadata$note, unname(row$note))

  testthat::expect_type(fixture_metadata$flags, "list")
  for (flag in bayestools_registry_flag_columns()) {
    testthat::expect_true(flag %in% names(fixture_metadata$flags))
    testthat::expect_identical(
      fixture_metadata$flags[[flag]],
      isTRUE(row[[flag]]),
      info = paste("fixture metadata flag:", row$model_name, flag)
    )
  }

  catalog_metadata <- fixture_metadata$catalog
  testthat::expect_type(catalog_metadata, "list")
  for (field in c("profile", "model_family", "formula", "scale_policy", "prior_features", "oracle_type")) {
    testthat::expect_identical(
      catalog_metadata[[field]],
      unname(row[[field]]),
      info = paste("fixture metadata catalog field:", row$model_name, field)
    )
  }
  testthat::expect_identical(as.integer(catalog_metadata$expected_chains), as.integer(row$expected_chains))
  testthat::expect_identical(as.integer(catalog_metadata$expected_iterations), as.integer(row$expected_iterations))
  testthat::expect_identical(
    as.integer(catalog_metadata$expected_parameter_count),
    as.integer(row$expected_parameter_count)
  )
  testthat::expect_equal(catalog_metadata$expected_monitor, row$expected_monitor[[1]])
  testthat::expect_equal(
    catalog_metadata$expected_formula_parameters,
    row$expected_formula_parameters[[1]]
  )
  testthat::expect_equal(catalog_metadata$expected_formula_scale, row$expected_formula_scale[[1]])

  prior_list <- attr(fit, "prior_list")
  testthat::expect_type(prior_list, "list")
  testthat::expect_false(anyDuplicated(names(prior_list)) > 0L)
  testthat::expect_true(all(nzchar(names(prior_list))))
  if (length(prior_list) > 0L && exists("is.prior", mode = "function")) {
    testthat::expect_true(all(vapply(prior_list, is.prior, logical(1))))
  }

  formula_design <- attr(fit, "formula_design")
  formula_expected <- isTRUE(row$formulas) ||
    isTRUE(row$multi_formula) ||
    isTRUE(row$random_effects)

  if (formula_expected) {
    testthat::expect_type(formula_design, "list")
    testthat::expect_true(all(nzchar(names(formula_design))))
    testthat::expect_true(
      all(vapply(formula_design, inherits, logical(1), "BayesTools_formula_design"))
    )

    formula_parameters <- unique(unlist(lapply(prior_list, attr, which = "parameter")))
    formula_parameters <- formula_parameters[!is.na(formula_parameters)]
    testthat::expect_true(all(formula_parameters %in% names(formula_design)))
  } else {
    testthat::expect_null(formula_design)
  }

  formula_scale <- attr(fit, "formula_scale")
  if (!is.null(formula_scale)) {
    testthat::expect_type(formula_scale, "list")
    testthat::expect_true(all(names(formula_scale) %in% names(formula_design)))
    for (parameter in names(formula_scale)) {
      testthat::expect_type(formula_scale[[parameter]], "list")
      for (term in names(formula_scale[[parameter]])) {
        scale_term <- formula_scale[[parameter]][[term]]
        testthat::expect_equal(names(scale_term), c("mean", "sd"))
        testthat::expect_true(is.finite(scale_term$mean))
        testthat::expect_true(is.finite(scale_term$sd))
        testthat::expect_gt(scale_term$sd, 0)
      }
    }
  }

  expected_formula_parameters <- row$expected_formula_parameters[[1]]
  if (length(expected_formula_parameters) > 0L) {
    testthat::expect_setequal(names(formula_design), expected_formula_parameters)

    expected_formula_map <- .bayestools_catalog_formula_map(row$formula, expected_formula_parameters)
    testthat::expect_setequal(names(expected_formula_map), expected_formula_parameters)
    for (parameter in names(expected_formula_map)) {
      testthat::expect_true(parameter %in% names(formula_design))
      testthat::expect_equal(
        as.character(formula_design[[parameter]]$formula),
        as.character(expected_formula_map[[parameter]]),
        info = paste("catalog formula:", row$model_name, parameter)
      )
    }
  }

  expected_formula_scale <- row$expected_formula_scale[[1]]
  if (length(expected_formula_scale) > 0L) {
    expected_scale <- .bayestools_expected_formula_scale_by_parameter(expected_formula_scale)
    testthat::expect_false(is.null(formula_scale))
    for (parameter in names(expected_scale)) {
      testthat::expect_true(parameter %in% names(formula_scale))
      testthat::expect_setequal(names(formula_scale[[parameter]]), expected_scale[[parameter]])
    }
  }

  invisible(TRUE)
}

expect_fit_sample_dimensions <- function(fit, expected_chains = NULL, expected_iterations = NULL) {
  samples <- .bayestools_fit_mcmc_list(fit)

  if (!is.null(expected_chains) && !is.na(expected_chains)) {
    testthat::expect_equal(length(samples), expected_chains)
  }
  if (!is.null(expected_iterations) && !is.na(expected_iterations)) {
    iterations <- vapply(samples, nrow, integer(1))
    testthat::expect_equal(iterations, rep(expected_iterations, length(samples)))
  }

  invisible(samples)
}
