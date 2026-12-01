skip_if_not_test_profile("unit")

# Declared and R coding of fixed-effect formula terms (attr(formula, "coding")).
# Declared designs are checked against row-wise products of hand-built
# contrast columns, complete formulas against stats::model.matrix(), and the
# derived quantities (prediction, marginal means, unscaling) against direct
# computations from the coefficients.

.tc_data <- function(){

  data <- expand.grid(
    g = factor(c("a", "b", "c"), levels = c("a", "b", "c")),
    h = factor(c("u", "v", "w"), levels = c("u", "v", "w")),
    KEEP.OUT.ATTRS = FALSE
  )
  data$x <- seq(-1.2, 1.4, length.out = nrow(data))
  data$z <- cos(seq_len(nrow(data)))
  data$flag <- rep(c(TRUE, FALSE, FALSE), length.out = nrow(data))
  data
}

.tc_contrasts <- c("treatment", "meandif", "orthonormal", "independent")

.tc_prior <- function(contrast){

  if(contrast %in% c("meandif", "orthonormal")){
    prior_factor("mnormal", list(0, 1), contrast = contrast)
  }else{
    prior_factor("normal", list(0, 1), contrast = contrast)
  }
}

.tc_contrast_matrix <- function(levels, contrast){

  switch(contrast,
    treatment   = stats::contr.treatment(levels),
    meandif     = contr.meandif(levels),
    orthonormal = contr.orthonormal(levels),
    independent = contr.independent(levels)
  )
}

# The columns of a term: row-wise products of the columns of its components,
# the first component varying fastest ('codings' maps factors to contrasts).
.tc_term_columns <- function(data, components, codings){

  columns <- matrix(1, nrow(data), 1L)
  for(component in components){
    block <- if(component %in% names(codings)){
      .tc_contrast_matrix(levels(data[[component]]), codings[[component]])[
        as.integer(data[[component]]), , drop = FALSE]
    }else{
      matrix(as.numeric(data[[component]]), ncol = 1L)
    }
    columns <- do.call(cbind, lapply(seq_len(ncol(block)), function(j) columns * block[, j]))
  }
  unname(columns)
}

.tc_term <- function(design, label){

  term_i <- match(label, attr(design$terms, "term.labels"))
  design$model_matrix[, design$assign == term_i, drop = FALSE]
}

.tc_values <- function(x){

  matrix(as.numeric(x), nrow(x))
}

.tc_compile <- function(formula, prior_list, data = .tc_data(), ...){

  suppressMessages(JAGS_formula(formula, "mu", data, prior_list, ...),
    classes = "BayesTools_formula_reference_zero")
}

.tc_metadata <- function(prior){

  attributes(prior)[c("levels", "level_names", "interaction", "interaction_terms",
    "term_components", "factor_terms", "factor_contrasts", "factor_design",
    "factor_cell_names")]
}

# A prior-draw fit of a compiled formula (coefficients drawn from the priors).
.tc_prior_fit <- function(compiled, n = 24L){

  values <- .generate_prior_sample_matrix(compiled$prior_list, n, seed = 91)
  fit <- structure(list(mcmc = coda::mcmc.list(coda::mcmc(values)), sample = n,
    monitor = colnames(values)), class = "BayesTools_fit")
  attr(fit, "prior_list") <- compiled$prior_list
  attr(fit, "formula_design") <- list(mu = compiled$formula_design)
  attr(fit, "formula_scale") <- list(mu = compiled$formula_scale)
  list(fit = attach_test_parameter_map(fit), values = values)
}

.tc_reference_zero_message <- function(cases, terms){

  paste0(
    "Formula for 'mu': ", paste0(cases, collapse = "; "),
    ". Use prior_factor(contrast = \"independent\") for ",
    paste0("'", terms, "'", collapse = " and "),
    " to obtain one coefficient per level, or R's coding via ",
    "attr(formula, \"coding\") <- \"R\".\n"
  )
}

test_that("declared coding builds each term from its own factor codings", {

  data <- .tc_data()
  normal <- prior("normal", list(0, 1))
  problems <- expectation_problems({
    for(contrast in .tc_contrasts){
      K <- if(contrast == "independent") 3L else 2L
      p <- .tc_prior(contrast)
      cases <- list(
        list(formula = ~ g + g:x, priors = list(intercept = normal, g = p, "g:x" = p),
             terms = list(g = "g", "g:x" = c("g", "x")), ncol = c(g = K, "g:x" = K)),
        list(formula = ~ 0 + g, priors = list(g = p),
             terms = list(g = "g"), ncol = c(g = K)),
        list(formula = ~ g:h, priors = list(intercept = normal, "g:h" = p),
             terms = list("g:h" = c("g", "h")), ncol = c("g:h" = K^2)),
        list(formula = ~ g + g:h, priors = list(intercept = normal, g = p, "g:h" = p),
             terms = list(g = "g", "g:h" = c("g", "h")), ncol = c(g = K, "g:h" = K^2)),
        list(formula = ~ g:x + g:z, priors = list(intercept = normal, "g:x" = p, "g:z" = p),
             terms = list("g:x" = c("g", "x"), "g:z" = c("g", "z")), ncol = c("g:x" = K, "g:z" = K))
      )
      for(case in cases){
        info <- paste(contrast, deparse(case$formula))
        compiled <- .tc_compile(case$formula, case$priors, data)
        design <- compiled$formula_design
        expect_identical(design$coding, "declared", info = info)
        expect_identical(design$model_matrix[, 1L], rep(1, nrow(data)), ignore_attr = TRUE, info = info)
        for(label in names(case$terms)){
          components <- case$terms[[label]]
          codings <- stats::setNames(rep(contrast, sum(components %in% c("g", "h"))),
            components[components %in% c("g", "h")])
          columns <- .tc_term(design, label)
          expect_identical(ncol(columns), as.integer(case$ncol[[label]]), info = paste(info, label))
          expect_equal(unname(columns), .tc_term_columns(data, components, codings),
            tolerance = 1e-14, info = paste(info, label))
          # the names are those of the term in its saturated formula; an
          # independent factor, whose columns are the same with R's indicator
          # coding, keeps R's names (those of BayesTools 0.5.0)
          naming_formula <- if(contrast == "independent"){
            formula_add_intercept(case$formula)
          }else{
            stats::reformulate(paste(components, collapse = "*"))
          }
          named <- stats::model.matrix(naming_formula, data,
            contrasts.arg = stats::setNames(lapply(names(codings), function(factor_name){
              .tc_contrast_matrix(levels(data[[factor_name]]), codings[[factor_name]])
            }), names(codings))
          )
          named_term <- match(label, attr(stats::terms(naming_formula), "term.labels"))
          expect_identical(
            design$raw_column_names[design$assign == match(label, attr(design$terms, "term.labels"))],
            colnames(named)[attr(named, "assign") == named_term],
            info = paste(info, label)
          )
          prior <- compiled$prior_list[[paste0("mu_", gsub(":", "__xXx__", label, fixed = TRUE))]]
          expect_identical(unname(attr(prior, "factor_contrasts")),
            rep(paste0("contr.", contrast), length(codings)), info = paste(info, label))
        }
      }
      # an omitted intercept is a structural zero intercept
      no_intercept <- .tc_compile(~ 0 + g, list(g = p), data)
      expect_true(is.prior.point(no_intercept$prior_list$mu_intercept), info = contrast)
      expect_identical(no_intercept$prior_list$mu_intercept$parameters$location, 0, info = contrast)
    }
  })
  expect_identical(problems, character())

  # independent is the only per-term exception: one slope per level next to
  # a mean-difference main effect, with or without the lower-order term
  meandif <- .tc_prior("meandif")
  independent <- .tc_prior("independent")
  for(formula in list(~ g + g:x, ~ g * x)){
    priors <- list(intercept = normal, g = meandif, "g:x" = independent)
    if(identical(formula, ~ g * x)) priors$x <- normal
    compiled <- .tc_compile(formula, priors, data)
    design <- compiled$formula_design
    expect_equal(unname(.tc_term(design, "g")), .tc_term_columns(data, "g", c(g = "meandif")),
      tolerance = 1e-14)
    expect_equal(unname(.tc_term(design, "g:x")),
      .tc_term_columns(data, c("g", "x"), c(g = "independent")), tolerance = 0)
    expect_identical(design$raw_column_names[design$assign == match("g:x", attr(design$terms, "term.labels"))],
      c("ga:x", "gb:x", "gc:x"))
    expect_identical(attr(compiled$prior_list$mu_g__xXx__x, "factor_contrasts"), c(g = "contr.independent"))
    expect_identical(attr(compiled$prior_list$mu_g, "factor_contrasts"), c(g = "contr.meandif"))
    expect_identical(design$factor_codes["g", "g:x"], 2L)
  }

  # other contrasts of one factor conflict; the error names the remedies
  expect_error(
    JAGS_formula(~ g + g:x, "mu", data, list(intercept = normal, g = meandif,
      "g:x" = .tc_prior("treatment"))),
    paste0(
      "Factor predictor 'g' has conflicting contrast priors across formula terms. ",
      "Use one contrast for the terms of 'g', prior_factor(contrast = \"independent\") ",
      "for a term that should have one coefficient per level of 'g', or R's coding via ",
      "attr(formula, \"coding\") <- \"R\"."
    ),
    fixed = TRUE
  )
  # R coding accepts it (the treatment slopes are level coefficients) and
  # names the other two remedies when it conflicts
  R_slopes <- JAGS_formula(R_coded(~ g + g:x), "mu", data, list(intercept = normal, g = meandif,
    "g:x" = .tc_prior("treatment")))
  expect_identical(ncol(.tc_term(R_slopes$formula_design, "g:x")), 3L)
  expect_error(
    JAGS_formula(R_coded(~ g * x), "mu", data, list(intercept = normal, x = normal,
      g = meandif, "g:x" = .tc_prior("treatment"))),
    paste0(
      "Factor predictor 'g' has conflicting contrast priors across formula terms. ",
      "Use one contrast for the terms of 'g', prior_factor(contrast = \"independent\") ",
      "for a term that should have one coefficient per level of 'g'."
    ),
    fixed = TRUE
  )
})

test_that("an omitted term is the zero of the same term in the complete formula", {

  data <- .tc_data()
  normal <- prior("normal", list(0, 1))
  for(contrast in .tc_contrasts){
    p <- .tc_prior(contrast)
    omitted <- .tc_compile(~ g + g:x, list(intercept = normal, g = p, "g:x" = p), data)
    complete <- .tc_compile(~ g * x, list(intercept = normal, g = p,
      x = prior("point", list(0)), "g:x" = p), data)
    shared <- setdiff(colnames(complete$formula_design$model_matrix), "x")
    # an independent factor keeps R's column names: the level names in the
    # term whose lower-order term is omitted
    expect_identical(colnames(omitted$formula_design$model_matrix),
      if(contrast == "independent") c(shared[1:4], paste0("g", c("a", "b", "c"), "__xXx__x")) else shared,
      info = contrast)
    expect_identical(.tc_values(omitted$formula_design$model_matrix),
      .tc_values(complete$formula_design$model_matrix[, shared]), info = contrast)
    for(owner in c("mu_g", "mu_g__xXx__x")){
      expect_identical(.tc_metadata(omitted$prior_list[[owner]]),
        .tc_metadata(complete$prior_list[[owner]]), info = paste(contrast, owner))
      expect_identical(.JAGS_prior_factor_names(owner, omitted$prior_list[[owner]]),
        .JAGS_prior_factor_names(owner, complete$prior_list[[owner]]), info = paste(contrast, owner))
    }

    # likewise a suppressed intercept and a zero intercept
    zero_intercept <- .tc_compile(~ 0 + g, list(g = p), data)
    with_intercept <- .tc_compile(~ g, list(intercept = prior("spike", list(0)), g = p), data)
    expect_identical(zero_intercept$formula_design$model_matrix,
      with_intercept$formula_design$model_matrix, info = contrast)
    expect_identical(.tc_metadata(zero_intercept$prior_list$mu_g),
      .tc_metadata(with_intercept$prior_list$mu_g), info = contrast)
    expect_identical(zero_intercept$formula_syntax, with_intercept$formula_syntax, info = contrast)
  }
})

test_that("complete formulas are coded as stats::model.matrix() codes them", {

  data <- .tc_data()
  normal <- prior("normal", list(0, 1))
  formulas <- list(~ g * h, ~ g * x, ~ x + g + x:g, ~ (g + h + x)^2, ~ g * h * x,
                   ~ g * x * z, ~ flag * g, ~ flag * x, ~ h + g * x)
  problems <- expectation_problems({
    for(contrast in c("treatment", "meandif", "orthonormal", "independent")){
      for(formula in formulas){
        labels <- attr(stats::terms(formula), "term.labels")
        priors <- c(list(intercept = normal), stats::setNames(lapply(labels, function(label){
          if(any(strsplit(label, ":", fixed = TRUE)[[1L]] %in% c("g", "h"))) .tc_prior(contrast) else normal
        }), labels))
        design <- .tc_compile(formula, priors, data)$formula_design
        expected_data <- data
        for(factor_name in c("g", "h")){
          stats::contrasts(expected_data[[factor_name]]) <- paste0("contr.", contrast)
        }
        expected <- stats::model.matrix(formula, expected_data)
        info <- paste(contrast, deparse(formula))
        expect_identical(design$raw_column_names, colnames(expected), info = info)
        expect_equal(unname(design$model_matrix), unname(expected), tolerance = 0,
          ignore_attr = TRUE, info = info)
        expect_identical(design$assign, attr(expected, "assign"), info = info)
        expect_identical(design$contrasts, attr(expected, "contrasts"), info = info)
        # and as R coding codes them
        R_design <- .tc_compile(R_coded(formula), priors, data)$formula_design
        expect_identical(R_design$model_matrix, design$model_matrix, info = info)
        expect_identical(R_design$coding, "R", info = info)
      }
    }
  })
  expect_identical(problems, character())
})

test_that("R coding follows stats::model.matrix() for omitted terms and no intercept", {

  data <- .tc_data()
  normal <- prior("normal", list(0, 1))
  treatment <- .tc_prior("treatment")
  meandif <- .tc_prior("meandif")

  # an omitted lower-order term: one slope per level, recorded as independent
  R_slopes <- JAGS_formula(R_coded(~ g + g:x), "mu", data,
    list(intercept = normal, g = treatment, "g:x" = treatment))
  design <- R_slopes$formula_design
  expected <- stats::model.matrix(~ g + g:x, data)
  expect_identical(design$raw_column_names, colnames(expected))
  expect_identical(unname(design$model_matrix), unname(expected), ignore_attr = TRUE)
  expect_identical(design$coding, "R")
  expect_identical(attr(R_slopes$prior_list$mu_g__xXx__x, "factor_contrasts"), c(g = "contr.independent"))
  expect_identical(R_slopes$prior_list$mu_g__xXx__x$distribution, "normal")
  expect_identical(.JAGS_prior_factor_names("mu_g__xXx__x", R_slopes$prior_list$mu_g__xXx__x),
    paste0("mu_g__xXx__x[", 1:3, "]"))

  # no intercept: the first factor has one coefficient per level; the
  # structural zero intercept is kept
  cell_means <- JAGS_formula(R_coded(~ 0 + g), "mu", data, list(g = treatment))
  expect_identical(cell_means$formula_design$raw_column_names, c("(Intercept)", "ga", "gb", "gc"))
  expect_identical(unname(cell_means$formula_design$model_matrix[, -1L]),
    unname(stats::model.matrix(~ 0 + g, data)), ignore_attr = TRUE)
  expect_true(is.prior.point(cell_means$prior_list$mu_intercept))
  expect_identical(attr(cell_means$prior_list$mu_g, "factor_contrasts"), c(g = "contr.independent"))
  expect_identical(cell_means$prior_list$mu_g$distribution, "normal")
  expect_identical(.JAGS_prior_factor_names("mu_g", cell_means$prior_list$mu_g), paste0("mu_g[", 1:3, "]"))
  # R's order dependence: the first factor of the formula
  two_factors <- JAGS_formula(R_coded(~ 0 + h + g), "mu", data, list(h = treatment, g = treatment))
  expect_identical(two_factors$formula_design$raw_column_names[-1L],
    colnames(stats::model.matrix(~ 0 + h + g, data)))

  # contrast priors on level indicators are unavailable
  condition <- expect_error(
    JAGS_formula(R_coded(~ 0 + g), "mu", data, list(g = meandif)),
    class = "BayesTools_formula_transform_unavailable"
  )
  expect_identical(conditionMessage(condition), paste0(
    "The 'meandif' prior of the factor term 'g' is unavailable: the formula has no intercept, ",
    "so R's coding codes 'g' by level indicators and gives one coefficient per level instead of ",
    "'meandif' contrast coefficients. Add an intercept to the formula or use declared coding (the ",
    "default without attr(formula, \"coding\") <- \"R\") to keep the 'meandif' contrast, or use ",
    "prior_factor(contrast = \"independent\") for one independent coefficient per level."
  ))
  expect_identical(condition$reason, "indicator_coded_factor_prior")
  expect_identical(condition$terms, "g")
  expect_identical(condition$predictors, "g")
  # the refusal keeps the simpleError class of BayesTools 0.5.0
  expect_s3_class(condition, c("BayesTools_formula_transform_unavailable", "simpleError",
    "error", "condition"), exact = TRUE)
  condition <- expect_error(
    JAGS_formula(R_coded(~ g + g:x), "mu", data, list(intercept = normal, g = meandif, "g:x" = meandif)),
    class = "BayesTools_formula_transform_unavailable"
  )
  expect_s3_class(condition, c("BayesTools_formula_transform_unavailable", "simpleError",
    "error", "condition"), exact = TRUE)
  expect_identical(condition$reason, "indicator_coded_factor_prior")
  expect_identical(conditionMessage(condition), paste0(
    "The 'meandif' prior of the factor term 'g:x' is unavailable: the formula has no term 'x', so ",
    "'g:x' codes 'g' by level indicators and has one coefficient per level instead of 'meandif' ",
    "contrast coefficients. Add 'x' to the formula to keep the 'meandif' contrast, or use ",
    "prior_factor(contrast = \"independent\") for one independent coefficient per level. Declared ",
    "coding, the default without attr(formula, \"coding\") <- \"R\", also keeps the 'meandif' contrast."
  ))
  # a mean-difference point mass at zero is accepted
  expect_no_error(JAGS_formula(R_coded(~ 0 + g), "mu", data,
    list(g = prior_factor("point", list(0), contrast = "meandif"))))

  # the coding attribute takes only the two modes
  expect_error(
    JAGS_formula(structure(~ g, coding = "sum"), "mu", data, list(intercept = normal, g = treatment)),
    "The 'coding' attribute of the formula must be \"declared\" or \"R\".", fixed = TRUE
  )
  expect_error(
    JAGS_formula(structure(~ g, coding = c("R", "declared")), "mu", data, list(intercept = normal, g = treatment)),
    "The 'coding' attribute of the formula must be \"declared\" or \"R\".", fixed = TRUE
  )
  explicit <- .tc_compile(structure(~ g + g:x, coding = "declared"), list(intercept = normal,
    g = treatment, "g:x" = treatment), data)
  expect_identical(explicit$formula_design$coding, "declared")
  expect_identical(ncol(.tc_term(explicit$formula_design, "g:x")), 2L)
})

test_that("declared treatment coding of an omitted term signals one classed message", {

  data <- .tc_data()
  normal <- prior("normal", list(0, 1))
  treatment <- .tc_prior("treatment")
  messages <- list()
  capture <- function(expr){
    messages <<- list()
    withCallingHandlers(expr, message = function(condition){
      messages[[length(messages) + 1L]] <<- condition
      invokeRestart("muffleMessage")
    })
  }

  capture(JAGS_formula(~ g + g:x, "mu", data, list(intercept = normal, g = treatment, "g:x" = treatment)))
  expect_length(messages, 1L)
  expect_s3_class(messages[[1L]], c("BayesTools_formula_reference_zero", "BayesTools_formula_message",
    "message", "condition"), exact = TRUE)
  expect_identical(conditionMessage(messages[[1L]]), .tc_reference_zero_message(
    "'g:x' codes 'g' by treatment contrasts and the formula has no term 'x', so the 'x' coefficient of the reference level 'a' is fixed at zero",
    "g:x"))
  expect_identical(messages[[1L]]$parameter, "mu")
  expect_identical(messages[[1L]]$terms, "g:x")
  expect_identical(messages[[1L]]$predictors, "g")

  capture(JAGS_formula(~ 0 + g, "mu", data, list(g = treatment)))
  expect_length(messages, 1L)
  expect_identical(conditionMessage(messages[[1L]]), .tc_reference_zero_message(
    "'g' is coded by treatment contrasts and the formula has no intercept, so the reference level 'a' is fixed at zero",
    "g"))

  # one message per formula lists every case
  capture(JAGS_formula(~ g:h + g:x, "mu", data, list(intercept = normal, "g:h" = treatment, "g:x" = treatment)))
  expect_length(messages, 1L)
  expect_identical(conditionMessage(messages[[1L]]), .tc_reference_zero_message(c(
    "'g:h' codes 'g' by treatment contrasts and the formula has no term 'h', so the 'h' coefficients of the reference level 'a' are fixed at zero",
    "'g:h' codes 'h' by treatment contrasts and the formula has no term 'g', so the 'g' coefficients of the reference level 'u' are fixed at zero",
    "'g:x' codes 'g' by treatment contrasts and the formula has no term 'x', so the 'x' coefficient of the reference level 'a' is fixed at zero"),
    c("g:h", "g:x")))
  expect_identical(messages[[1L]]$predictors, c("g", "h"))

  # no message for zero point priors, an explicit intercept prior, R coding,
  # independent terms, other contrasts, or complete formulas
  quiet <- list(
    list(~ g + g:x, list(intercept = normal, g = treatment,
      "g:x" = prior_mixture(list(prior_factor("spike", list(0), contrast = "treatment"),
        prior_factor("point", list(0), contrast = "treatment"))))),
    list(~ 0 + g, list(intercept = normal, g = treatment)),
    # an intercept point prior other than the structural zero (exactly 0)
    list(~ 0 + g, list(intercept = prior("point", list(1e-10)), g = treatment)),
    list(R_coded(~ g + g:x), list(intercept = normal, g = treatment, "g:x" = treatment)),
    list(R_coded(~ 0 + g), list(g = treatment)),
    list(~ g + g:x, list(intercept = normal, g = treatment, "g:x" = .tc_prior("independent"))),
    list(~ g + g:x, list(intercept = normal, g = .tc_prior("meandif"), "g:x" = .tc_prior("meandif"))),
    list(~ g * x, list(intercept = normal, g = treatment, x = prior("point", list(0)), "g:x" = treatment))
  )
  for(case in quiet){
    capture(JAGS_formula(case[[1L]], "mu", data, case[[2L]]))
    expect_length(messages, 0L)
  }

  # recompilation for an existing fit does not repeat it
  capture(.bt_without_formula_notice(JAGS_formula(~ g + g:x, "mu", data,
    list(intercept = normal, g = treatment, "g:x" = treatment))))
  expect_length(messages, 0L)

  # the structural zero intercept is exactly 0, or 1 for a log(intercept)
  # formula
  capture(JAGS_formula(~ 0 + g, "mu", data, list(intercept = prior("point", list(0)), g = treatment)))
  expect_length(messages, 1L)
  log_formula <- ~ 0 + g
  attr(log_formula, "log(intercept)") <- TRUE
  capture(JAGS_formula(log_formula, "mu", data, list(intercept = prior("point", list(1)), g = treatment)))
  expect_length(messages, 1L)
  capture(JAGS_formula(log_formula, "mu", data, list(intercept = prior("point", list(1 + 1e-10)), g = treatment)))
  expect_length(messages, 0L)
})

test_that("an independent prior codes every factor of its term by level, in every formula", {

  data <- .tc_data()
  normal <- prior("normal", list(0, 1))
  independent <- .tc_prior("independent")
  meandif <- .tc_prior("meandif")
  formulas <- list(~ g:h, ~ g + g:h, ~ g * h)
  priors_for <- function(formula, main, interaction = independent){
    labels <- attr(stats::terms(formula), "term.labels")
    c(list(intercept = normal, "g:h" = interaction), list(g = main, h = main)[intersect(c("g", "h"), labels)])
  }
  for(contrast in c("treatment", "meandif")){
    main <- .tc_prior(contrast)
    columns <- list()
    for(formula in formulas){
      info <- paste(contrast, deparse(formula))
      messages <- 0L
      compiled <- withCallingHandlers(
        JAGS_formula(formula, "mu", data, priors_for(formula, main)),
        BayesTools_formula_reference_zero = function(condition){
          messages <<- messages + 1L
          invokeRestart("muffleMessage")
        }
      )
      # the notice does not recommend the independent prior already supplied
      expect_identical(messages, 0L, info = info)
      columns[[info]] <- .tc_term(compiled$formula_design, "g:h")
      expect_identical(ncol(columns[[info]]), 9L, info = info)
      expect_equal(unname(columns[[info]]), .tc_term_columns(data, c("g", "h"),
        c(g = "independent", h = "independent")), tolerance = 0, info = info)
      expect_identical(unname(attr(compiled$prior_list$mu_g__xXx__h, "factor_contrasts")),
        rep("contr.independent", 2L), info = info)
    }
    # the same columns whatever the other terms (a factor all of whose terms
    # are independent, here `h` of ~ g + g:h, keeps the column names of
    # BayesTools 0.5.0)
    expect_identical(unname(columns[[2L]]), unname(columns[[1L]]), info = contrast)
    expect_identical(unname(columns[[3L]]), unname(columns[[1L]]), info = contrast)

    # R coding keeps the meaning of BayesTools 0.5.0: 9, 9, and 4 columns
    for(i in seq_along(formulas)){
      R_design <- JAGS_formula(R_coded(formulas[[i]]), "mu", data,
        priors_for(formulas[[i]], main))$formula_design
      expect_identical(ncol(.tc_term(R_design, "g:h")), c(9L, 9L, 4L)[[i]],
        info = paste(contrast, deparse(formulas[[i]])))
    }
  }

  # a term coded by level through an independent prior has no
  # mean-difference factor, so its prior need not be invariant to that basis;
  # R coding codes it by the contrasts and refuses it, as BayesTools 0.5.0
  t_priors <- list(intercept = normal, g = meandif, h = meandif,
    "g:h" = prior_factor("t", list(location = 0, scale = 1, df = 3), contrast = "independent"))
  accepted <- .tc_compile(~ g * h, t_priors, data)
  expect_identical(ncol(.tc_term(accepted$formula_design, "g:h")), 9L)
  expect_identical(accepted$prior_list$mu_g__xXx__h$distribution, "t")
  refusal <- expect_error(JAGS_formula(R_coded(~ g * h), "mu", data, t_priors),
    class = "BayesTools_formula_transform_unavailable")
  expect_identical(refusal$reason, "basis_dependent_factor_prior")

  # other priors on an interaction of factors with their own declarations
  # take the factors' contrasts (the rule of BayesTools 0.5.0)
  for(coding in c("declared", "R")){
    formula <- ~ g * h
    attr(formula, "coding") <- coding
    compiled <- .tc_compile(formula, priors_for(~ g * h, meandif, .tc_prior("treatment")), data)
    expect_identical(ncol(.tc_term(compiled$formula_design, "g:h")), 4L, info = coding)
    expect_identical(unname(attr(compiled$prior_list$mu_g__xXx__h, "factor_contrasts")),
      rep("contr.meandif", 2L), info = coding)
  }
})

test_that("logical predictors are coded FALSE = 0 and TRUE = 1 whatever options(contrasts)", {

  data <- .tc_data()
  data$id <- factor(rep(1:3, length.out = nrow(data)))
  normal <- prior("normal", list(0, 1))
  treatment <- .tc_prior("treatment")
  random <- prior_random(sd = prior("normal", list(0, 1), truncation = list(0, Inf)))
  cases <- list(
    list(formula = ~ flag + (flag | id), priors = list(intercept = normal, flag = normal),
         random = random),
    list(formula = ~ flag * g, priors = list(intercept = normal, flag = normal, g = treatment,
         "flag:g" = treatment)),
    list(formula = ~ flag * x, priors = list(intercept = normal, flag = normal, x = normal,
         "flag:x" = normal))
  )
  newdata <- data[c(2L, 1L, 5L, 9L), ]
  for(coding in c("declared", "R")) for(case in cases){
    formula <- case$formula
    attr(formula, "coding") <- coding
    info <- paste(coding, deparse(case$formula))
    compile <- function() .tc_compile(formula, case$priors, data, prior_random = case$random)
    default <- compile()
    session <- withr::with_options(list(contrasts = c("contr.sum", "contr.poly")), compile())
    expect_identical(session$formula_design$raw_column_names, default$formula_design$raw_column_names, info = info)
    expect_identical(session$formula_design$model_matrix, default$formula_design$model_matrix, info = info)
    expect_identical(session$data, default$data, info = info)
    flag_column <- default$formula_design$model_matrix[, "flagTRUE"]
    expect_identical(unname(flag_column), as.numeric(data$flag), info = info)
    if(is.null(case$random)){
      # prediction replays the fitted design under either option
      fit <- .tc_prior_fit(session)$fit
      replay <- JAGS_evaluate_formula(fit, parameter = "mu")
      predicted <- withr::with_options(list(contrasts = c("contr.sum", "contr.poly")),
        JAGS_evaluate_formula(fit, parameter = "mu", data = newdata))
      expect_identical(JAGS_evaluate_formula(fit, parameter = "mu", data = newdata), predicted, info = info)
      expect_equal(unclass(predicted), unclass(replay)[c(2L, 1L, 5L, 9L), , drop = FALSE],
        tolerance = 1e-14, ignore_attr = TRUE, info = info)
    }
  }
})

test_that("logical predictors keep the outcome of BayesTools 0.5.0 in both codings", {

  data <- .tc_data()
  data$flag2 <- rep(c(TRUE, FALSE), length.out = nrow(data))
  normal <- prior("normal", list(0, 1))
  treatment <- .tc_prior("treatment")
  priors_for <- function(formula){
    out <- list(intercept = normal)
    for(label in attr(stats::terms(formula), "term.labels")){
      out[[label]] <- if("g" %in% strsplit(label, ":", fixed = TRUE)[[1L]]) treatment else normal
    }
    out
  }
  compile <- function(formula, coding){
    attr(formula, "coding") <- coding
    .tc_compile(formula, priors_for(formula), data)
  }

  # formulas BayesTools 0.5.0 accepted: the design of stats::model.matrix()
  # (with the intercept) in both codings
  for(formula in list(~ flag, ~ flag * x, ~ x + flag:x, ~ flag * g, ~ flag + flag2 + flag:flag2)){
    expected <- stats::model.matrix(formula, data)
    for(coding in c("declared", "R")){
      design <- compile(formula, coding)$formula_design
      info <- paste(coding, deparse(formula))
      expect_identical(design$raw_column_names, colnames(expected), info = info)
      expect_identical(unname(design$model_matrix), unname(expected), ignore_attr = TRUE, info = info)
    }
  }
  declared <- compile(~ 0 + flag, "declared")$formula_design
  expect_identical(declared$raw_column_names, c("(Intercept)", "flagTRUE"))

  # formulas BayesTools 0.5.0 refused: with its class and reason where it
  # had them, otherwise 'logical_indicator_coding'
  for(coding in c("declared", "R")){
    refusal <- expect_error(compile(~ flag:g, coding), class = "BayesTools_formula_transform_unavailable")
    expect_identical(refusal$reason, "logical_factor_interaction", info = coding)
    for(formula in list(~ flag:x, ~ flag + flag:x, ~ flag:flag2, ~ 0 + flag:x)){
      refusal <- expect_error(compile(formula, coding), class = "BayesTools_formula_transform_unavailable")
      expect_identical(refusal$reason, "logical_indicator_coding", info = paste(coding, deparse(formula)))
      # a plain error in BayesTools 0.5.0
      expect_s3_class(refusal, "simpleError")
    }
  }
  refusal <- expect_error(compile(~ flag + flag:x, "declared"), class = "BayesTools_formula_transform_unavailable")
  expect_identical(conditionMessage(refusal), paste0(
    "The logical predictor 'flag' is unavailable where model.matrix() would code it by one ",
    "indicator per level (FALSE and TRUE): 'flag' in 'flag:x' (the formula has no term 'x'). ",
    "Add 'x' to the formula, convert it to a factor with a factor prior for the term, or convert ",
    "it to numeric 0/1 in the data."
  ))
  expect_identical(refusal$predictors, "flag")
  expect_identical(refusal$terms, "flag:x")
  refusal <- expect_error(compile(~ flag:flag2, "R"), class = "BayesTools_formula_transform_unavailable")
  expect_identical(refusal$predictors, c("flag", "flag2"))
  # R coding of a no-intercept formula codes its first logical by indicators
  refusal <- expect_error(compile(~ 0 + flag, "R"), class = "BayesTools_formula_transform_unavailable")
  expect_identical(refusal$reason, "logical_indicator_coding")
  expect_identical(conditionMessage(refusal), paste0(
    "The logical predictor 'flag' is unavailable where model.matrix() would code it by one ",
    "indicator per level (FALSE and TRUE): 'flag' in 'flag' (the formula has no intercept). ",
    "Add the intercept to the formula (or use declared coding, the default without ",
    "attr(formula, \"coding\") <- \"R\"), convert it to a factor with a factor prior for the term, ",
    "or convert it to numeric 0/1 in the data."
  ))
})

test_that("the coding attribute reaches the design through every formula rewrite", {

  data <- .tc_data()
  data$id <- factor(rep(1:3, length.out = nrow(data)))
  normal <- prior("normal", list(0, 1))
  treatment <- .tc_prior("treatment")
  priors <- list(intercept = normal, g = treatment, "g:x" = treatment)
  random <- prior_random(sd = prior("normal", list(0, 1), truncation = list(0, Inf)))
  for(coding in c("declared", "R")){
    formula <- y ~ g + g:x + expression(0.5 * z[i]) + (1 | id)
    attr(formula, "coding") <- coding
    compiled <- .tc_compile(formula, priors, data, prior_random = random)
    design <- compiled$formula_design
    expect_identical(design$coding, coding)
    expect_identical(ncol(.tc_term(design, "g:x")), if(coding == "R") 3L else 2L)
    expect_identical(design$factor_codes["g", "g:x"], if(coding == "R") 2L else 1L)
    expect_identical(attr(compiled$formula, "coding"), if(coding == "R") "R")
    expect_null(attr(design$formula, "coding"))
    expect_identical(attr(compiled$formula_scale, "unscale_design")$factor_codes, design$factor_codes)
  }

  # JAGS_formula_draws() builds the design as JAGS_fit() does
  compiled <- .tc_compile(R_coded(~ g + g:x), priors, data)
  draws <- .generate_prior_sample_matrix(compiled$prior_list, 4L, seed = 1)
  carried <- JAGS_formula_draws(draws, R_coded(~ g + g:x), "mu", data, priors)
  expect_identical(attr(carried, "formula_design")$mu$coding, "R")
  expect_identical(attr(carried, "formula_design")$mu$factor_codes, compiled$formula_design$factor_codes)
})

test_that("prediction and marginal means of a declared omitted term follow its coefficients", {

  data <- .tc_data()
  normal <- prior("normal", list(0, 1))
  newdata <- data.frame(g = factor(c("a", "b", "c", "b"), levels = c("a", "b", "c")),
    x = c(1, 2, -1, 0.5))
  for(contrast in c("treatment", "meandif")){
    p <- .tc_prior(contrast)
    compiled <- .tc_compile(~ g + g:x, list(intercept = normal, g = p, "g:x" = p), data)
    setup <- .tc_prior_fit(compiled)
    B <- setup$values
    C <- .tc_contrast_matrix(levels(data$g), contrast)
    G <- C[as.integer(newdata$g), , drop = FALSE]
    manual <- t(B[, "mu_intercept"] + B[, c("mu_g[1]", "mu_g[2]")] %*% t(G) +
      (B[, c("mu_g__xXx__x[1]", "mu_g__xXx__x[2]")] %*% t(G * newdata$x)))
    prediction <- suppressMessages(JAGS_evaluate_formula(setup$fit, ~ g + g:x, "mu", newdata))
    expect_equal(unclass(prediction), manual, tolerance = 1e-12, ignore_attr = TRUE, info = contrast)
    # a selected term is replayed with its stored codes
    selected <- .bt_formula_selected_terms(~ g:x, compiled$formula_design)
    expect_identical(selected$codes, compiled$formula_design$factor_codes[c("g", "x"), "g:x", drop = FALSE])

    # the marginal mean of g:x at level l and x = 1 is intercept + g[l] + slope[l]
    samples <- as_mixed_posteriors(setup$fit, names(compiled$prior_list))
    marginal <- marginal_posterior(samples, "mu_g__xXx__x", formula = ~ g + g:x)
    for(level in levels(data$g)){
      row <- C[match(level, levels(data$g)), ]
      expected <- B[, "mu_intercept"] + drop(B[, c("mu_g[1]", "mu_g[2]")] %*% row) +
        drop(B[, c("mu_g__xXx__x[1]", "mu_g__xXx__x[2]")] %*% row)
      expect_equal(as.numeric(marginal[[paste0(level, ", 1SD")]]), expected, tolerance = 1e-12,
        info = paste(contrast, level))
    }
  }
})

test_that("standardized omitted terms unscale exactly or refuse missing lower-order terms", {

  data <- .tc_data()
  normal <- prior("normal", list(0, 1))
  m <- mean(data$x)
  s <- stats::sd(data$x)
  for(contrast in c("treatment", "meandif")){
    p <- .tc_prior(contrast)
    compiled <- .tc_compile(~ g + g:x, list(intercept = normal, g = p, "g:x" = p), data,
      formula_scale = list(x = TRUE))
    transform <- .bt_formula_unscale_design_transform(
      attr(compiled$formula_scale, "unscale_design"), compiled$formula_scale, "mu")
    coefficients <- c(0.4, -0.3, 0.7, 1.1, -0.6)
    names(coefficients) <- transform$coefficient_names
    original <- drop(transform$matrix %*% coefficients[colnames(transform$matrix)])
    # the original-scale linear predictor equals the standardized one on every row
    C <- .tc_contrast_matrix(levels(data$g), contrast)[as.integer(data$g), , drop = FALSE]
    standardized <- coefficients[[1L]] + drop(C %*% coefficients[2:3]) +
      drop((C * (data$x - m) / s) %*% coefficients[4:5])
    rebuilt <- original[[1L]] + drop(C %*% original[2:3]) + drop((C * data$x) %*% original[4:5])
    expect_equal(rebuilt, standardized, tolerance = 1e-12, info = contrast)
    expect_equal(unname(original[4:5]), unname(coefficients[4:5]) / s, tolerance = 1e-14, info = contrast)
  }

  # without the main effect, centering needs coefficients the formula lacks
  compiled <- .tc_compile(~ g:x, list(intercept = normal, "g:x" = .tc_prior("treatment")), data,
    formula_scale = list(x = TRUE))
  refusal <- expect_error(.bt_formula_unscale_design_transform(
    attr(compiled$formula_scale, "unscale_design"), compiled$formula_scale, "mu"),
    class = "BayesTools_formula_transform_unavailable")
  expect_identical(refusal$reason, "original_scale_not_representable")
  compiled <- .tc_compile(~ x + x:g:h, list(intercept = normal, x = normal,
    "x:g:h" = .tc_prior("treatment")), data, formula_scale = list(x = TRUE))
  refusal <- expect_error(.bt_formula_unscale_design_transform(
    attr(compiled$formula_scale, "unscale_design"), compiled$formula_scale, "mu"),
    class = "BayesTools_formula_transform_unavailable")
  expect_identical(refusal$reason, "original_scale_not_representable")
})

test_that("hypothesis Bayes factors of an omitted term equal those of its zero term", {

  # the same draws of the shared coordinates (the zero coefficient of `x` is
  # a point prior) give the same prior ordinates, regions, and Bayes factors
  data <- .tc_data()
  normal <- prior("normal", list(0, 1))
  for(contrast in c("treatment", "meandif")){
    p <- .tc_prior(contrast)
    omitted <- .tc_prior_fit(.tc_compile(~ g + g:x, list(intercept = normal, g = p, "g:x" = p), data), 200L)$fit
    complete <- .tc_prior_fit(.tc_compile(~ g * x, list(intercept = normal, g = p,
      x = prior("point", list(0)), "g:x" = p), data), 200L)$fit
    hypotheses <- c("`g:x[b]` = 0", "`g:x[b]` > `g:x[c]`")
    expect_identical(
      as.data.frame(hypothesis_BF(omitted, hypotheses, seed = 1)),
      as.data.frame(hypothesis_BF(complete, hypotheses, seed = 1)),
      info = contrast
    )
  }
})

test_that("declared omitted-term coefficients are labelled like those of the complete formula", {

  data <- .tc_data()
  normal <- prior("normal", list(0, 1))
  treatment <- .tc_prior("treatment")
  omitted <- .tc_prior_fit(.tc_compile(~ g + g:h, list(intercept = normal, g = treatment,
    "g:h" = treatment), data))$fit
  complete <- .tc_prior_fit(.tc_compile(~ g * h, list(intercept = normal, g = treatment,
    h = prior_factor("point", list(0), contrast = "treatment"), "g:h" = treatment), data))$fit
  omitted_rows <- rownames(runjags_estimates_table(omitted))
  expect_identical(omitted_rows, c("(mu) intercept", "(mu) g[b]", "(mu) g[c]",
    "(mu) g[b]:h[v]", "(mu) g[c]:h[v]", "(mu) g[b]:h[w]", "(mu) g[c]:h[w]"))
  expect_true(all(omitted_rows %in% rownames(runjags_estimates_table(complete))))
})

# Removes the coding fields of this version from every copy of the formula
# metadata of a fit or draws (the designs, and the unscaling specifications of
# the designs' and the object's formula scales): the state BayesTools 0.5.0
# saved.
.tc_legacy_state <- function(x){

  strip_scale <- function(scale){
    spec <- attr(scale, "unscale_design", exact = TRUE)
    if(is.list(spec)){
      spec$factor_codes <- NULL
      attr(scale, "unscale_design") <- spec
    }
    scale
  }
  designs <- attr(x, "formula_design", exact = TRUE)
  for(parameter in names(designs)){
    designs[[parameter]]$coding <- NULL
    designs[[parameter]]$factor_codes <- NULL
    if(!is.null(designs[[parameter]]$formula_scale)){
      designs[[parameter]]$formula_scale <- strip_scale(designs[[parameter]]$formula_scale)
    }
  }
  attr(x, "formula_design") <- designs
  scales <- attr(x, "formula_scale", exact = TRUE)
  for(parameter in names(scales)){
    if(!is.null(scales[[parameter]])){
      scales[[parameter]] <- strip_scale(scales[[parameter]])
    }
  }
  if(!is.null(scales)){
    attr(x, "formula_scale") <- scales
  }
  x
}

# Prior draws carrying the finalized design of 'formula' (as a fit does).
.tc_draws_fit <- function(formula, priors, data, formula_scale = NULL){

  compiled <- .tc_compile(formula, priors, data, formula_scale = formula_scale)
  draws <- .generate_prior_sample_matrix(compiled$prior_list, 4L, seed = 1)
  suppressMessages(JAGS_formula_draws(draws, formula, "mu", data, priors, formula_scale = formula_scale),
    classes = "BayesTools_formula_reference_zero")
}

# The internal coding of designs saved by BayesTools 0.5.0 or earlier.
.tc_legacy_coded <- function(formula){

  .bt_formula_set_coding(formula, .bt_formula_legacy_coding())
}

test_that("designs saved without a coding mode are read by their stored coding", {

  data <- .tc_data()
  normal <- prior("normal", list(0, 1))
  treatment <- .tc_prior("treatment")
  priors <- list(intercept = normal, g = treatment, "g:x" = treatment)
  newdata <- data.frame(g = factor(c("c", "a"), levels = c("a", "b", "c")), x = c(2, -1))
  legacy <- function(design){
    design$coding <- NULL
    design$factor_codes <- NULL
    design
  }

  # prediction reads R's codes of the formula with the intercept added
  for(formula in list(R_coded(~ g + g:x), ~ g * x)){
    compiled <- .tc_compile(formula, if(identical(formula, ~ g * x)) c(priors, list(x = normal)) else priors, data)
    stored <- legacy(compiled$formula_design)
    expect_identical(.bt_formula_design_coding(stored), "legacy")
    expect_identical(.bt_formula_design_factor_codes(stored), compiled$formula_design$factor_codes)
    setup <- .tc_prior_fit(compiled)
    fit_legacy <- setup$fit
    attr(fit_legacy, "formula_design") <- list(mu = stored)
    expect_identical(
      suppressMessages(JAGS_evaluate_formula(fit_legacy, formula, "mu", newdata)),
      suppressMessages(JAGS_evaluate_formula(setup$fit, formula, "mu", newdata))
    )
  }

  # the bridge comparison compares the codes of factors only (R's codes mark
  # the numeric `x` of `x:g` in `~ x + g:x` with 2), and the modes only when
  # both designs record one
  slopes <- list(intercept = normal, x = normal, "x:g" = treatment)
  stored_numeric <- legacy(.tc_compile(~ x + g:x, slopes, data)$formula_design)
  expect_identical(unname(attr(stored_numeric$terms, "factors")["x", "x:g"]), 2L)
  expect_identical(.bt_JAGS_bridge_formula_design_mismatches(
    list(mu = stored_numeric), list(mu = .tc_compile(~ x + g:x, slopes, data)$formula_design)), character())
  stored <- legacy(.tc_compile(R_coded(~ g + g:x), priors, data)$formula_design)
  expect_identical(.bt_JAGS_bridge_formula_design_mismatches(
    list(mu = stored), list(mu = .tc_compile(R_coded(~ g + g:x), priors, data)$formula_design)), character())
  expect_true("coding of the fixed-effect terms differs for parameter 'mu'" %in%
    .bt_JAGS_bridge_formula_design_mismatches(
      list(mu = stored), list(mu = .tc_compile(~ g + g:x, priors, data)$formula_design)))
  declared <- .tc_compile(~ g * x, c(priors, list(x = normal)), data)$formula_design
  R_design <- .tc_compile(R_coded(~ g * x), c(priors, list(x = normal)), data)$formula_design
  expect_true("coding of the fixed-effect terms differs for parameter 'mu'" %in%
    .bt_JAGS_bridge_formula_design_mismatches(list(mu = declared), list(mu = R_design)))

  # a recompiled formula takes the internal legacy coding, which rebuilds the
  # stored design and stores no mode; an explicit attribute must give the
  # stored codes
  recompiled <- .bt_formula_with_fitted_coding(~ g + g:x, stored, "test")
  expect_identical(.bt_formula_coding_mode(recompiled), "legacy")
  rebuilt <- JAGS_formula(recompiled, "mu", data, priors)$formula_design
  expect_false(any(c("coding", "factor_codes") %in% names(rebuilt)))
  expect_identical(rebuilt$model_matrix, stored$model_matrix)
  expect_identical(JAGS_formula(.bt_formula_with_fitted_coding(R_coded(~ g + g:x), stored, "test"),
    "mu", data, priors)$formula_design$model_matrix, stored$model_matrix)
  refusal <- expect_error(JAGS_formula(.bt_formula_with_fitted_coding(
    structure(~ g + g:x, coding = "declared"), stored, "test"), "mu", data, priors),
    class = "BayesTools_formula_transform_unavailable")
  expect_identical(refusal$reason, "coding_mismatch")
  expect_identical(conditionMessage(refusal), paste0(
    "test: the formula has attr(formula, \"coding\") = \"declared\", which codes the fixed-effect ",
    "terms differently from the fitted formula for 'mu' (saved by BayesTools 0.5.0 or earlier). ",
    "Remove the attribute to rebuild the fitted coding."
  ))
  # users cannot set the legacy coding
  expect_error(JAGS_formula(structure(~ g, coding = "legacy"), "mu", data,
    list(intercept = normal, g = treatment)), "must be \"declared\" or \"R\"", fixed = TRUE)
})

test_that("fits saved by BayesTools 0.5.0 rebuild their design for bridge sampling", {

  data <- .tc_data()
  normal <- prior("normal", list(0, 1))
  treatment <- .tc_prior("treatment")
  slopes <- list(intercept = normal, g = treatment, "g:x" = treatment)
  # the written formula, the coding of the design BayesTools 0.5.0 stored for
  # it (R's codes with the intercept added), and the codings whose explicit
  # attribute gives those codes
  cases <- list(
    list(formula = ~ g * x, build = identity, priors = c(slopes, list(x = normal)),
         scale = list(x = TRUE), accepted = c("declared", "R")),
    list(formula = ~ g + g:x, build = R_coded, priors = slopes, scale = list(x = TRUE),
         accepted = "R"),
    list(formula = ~ 0 + g, build = identity, priors = slopes["g"], accepted = "declared"),
    list(formula = ~ 0 + g + g:x, build = .tc_legacy_coded, priors = slopes[-1L],
         accepted = character())
  )
  for(case in cases){
    info <- deparse(case$formula)
    current <- .tc_draws_fit(case$build(case$formula), case$priors, data, case$scale)
    saved <- .tc_legacy_state(current)
    design <- attr(saved, "formula_design")$mu
    expect_false(any(c("coding", "factor_codes") %in% names(design)), info = info)
    expect_null(attr(design$formula_scale, "unscale_design")$factor_codes, info = info)
    if(!is.null(case$scale)){
      expect_null(attr(attr(saved, "formula_scale")$mu, "unscale_design")$factor_codes, info = info)
    }
    # the stored design keeps its codes when read without the fields
    expect_identical(.bt_formula_design_coded_codes(design),
      .bt_formula_design_coded_codes(attr(current, "formula_design")$mu), info = info)

    context <- function(formula){
      .bt_JAGS_bridge_formula_context(
        fit                       = saved,
        formula_list              = list(mu = formula),
        formula_data_list         = list(mu = data),
        formula_prior_list        = list(mu = case$priors),
        formula_scale_list        = if(!is.null(case$scale)) list(mu = case$scale),
        formula_random_prior_list = NULL
      )
    }
    expect_identical(context(case$formula),
      .bt_JAGS_bridge_formula_context(saved, NULL, NULL, NULL, NULL, NULL), info = info)
    for(coding in c("declared", "R")){
      formula <- case$formula
      attr(formula, "coding") <- coding
      if(coding %in% case$accepted){
        expect_no_error(context(formula), message = paste(info, coding))
      }else{
        refusal <- expect_error(context(formula), class = "BayesTools_formula_transform_unavailable")
        expect_identical(refusal$reason, "coding_mismatch", info = paste(info, coding))
      }
    }
  }

  # the classed mismatch reaches the caller of JAGS_bridgesampling()
  saved <- .tc_legacy_state(.tc_draws_fit(.tc_legacy_coded(~ 0 + g + g:x), slopes[-1L], data))
  current <- .tc_draws_fit(~ g + g:x, slopes, data)
  bridge <- function(fit, formula, priors){
    JAGS_bridgesampling(fit, log_posterior = function(parameters, data) 0, data = list(),
      formula_list = list(mu = formula), formula_data_list = list(mu = data),
      formula_prior_list = list(mu = priors))
  }
  for(refusal in list(
    expect_error(bridge(saved, R_coded(~ 0 + g + g:x), slopes[-1L]), class = "BayesTools_formula_transform_unavailable"),
    expect_error(bridge(current, R_coded(~ g + g:x), slopes), class = "BayesTools_formula_transform_unavailable")
  )){
    expect_identical(refusal$reason, "coding_mismatch")
    expect_identical(refusal$parameter, "mu")
  }

  # JAGS_formula_draws() on stored draws rebuilds the carried design
  rebuilt <- JAGS_formula_draws(saved, ~ 0 + g + g:x, "mu", data, slopes[-1L])
  expect_false(any(c("coding", "factor_codes") %in% names(attr(rebuilt, "formula_design")$mu)))
  expect_identical(attr(rebuilt, "formula_design")$mu$model_matrix,
    attr(saved, "formula_design")$mu$model_matrix)
  expect_identical(attr(rebuilt, "formula_design")$mu$raw_column_names,
    c("(Intercept)", "gb", "gc", "ga:x", "gb:x", "gc:x"))
})

test_that("random_effects_formula() objects keep and resolve the coding attribute", {

  data <- .tc_data()
  data$id <- factor(rep(1:3, length.out = nrow(data)))
  normal <- prior("normal", list(0, 1))
  random <- prior_random(sd = prior("normal", list(0, 1), truncation = list(0, Inf)))
  wrapper <- random_effects_formula(R_coded(~ (1 | id)))
  expect_identical(attr(wrapper$formula, "coding"), "R")
  expect_identical(.bt_formula_coding_mode(wrapper), "R")
  R_design <- JAGS_formula(wrapper, "mu", data, list(intercept = normal), prior_random = random)$formula_design
  expect_identical(R_design$coding, "R")

  # a recompiled wrapper takes the fitted coding; a disagreeing attribute,
  # outer or nested, is refused
  plain <- random_effects_formula(~ (1 | id))
  expect_null(attr(plain$formula, "coding"))
  recompiled <- .bt_formula_with_fitted_coding(plain, R_design, "test")
  expect_identical(.bt_formula_coding_mode(recompiled), "R")
  expect_identical(attr(recompiled$formula, "coding"), "R")
  for(mismatched in list(random_effects_formula(structure(~ (1 | id), coding = "declared")),
                         structure(plain, coding = "declared"))){
    refusal <- expect_error(.bt_formula_with_fitted_coding(mismatched, R_design, "test"),
      class = "BayesTools_formula_transform_unavailable")
    expect_identical(refusal$reason, "coding_mismatch")
  }
  conflicting <- wrapper
  attr(conflicting, "coding") <- "declared"
  expect_error(.bt_formula_coding_mode(conflicting), "differs from that of its formula", fixed = TRUE)
  expect_error(random_effects_formula(list(a = R_coded(~ (1 | id)), b = structure(~ (1 | g), coding = "declared"))),
    "different 'coding' attributes", fixed = TRUE)
})

test_that("marginal means without formula state rebuild mixed per-term coding from the stored cell designs", {

  data <- .tc_data()
  normal <- prior("normal", list(0, 1))
  newdata <- data.frame(g = factor(c("a", "b", "c"), levels = c("a", "b", "c")), x = 1)
  without_state <- function(samples){
    samples <- .bt_meta_set(samples, "formula_state", NULL)
    for(name in names(samples)){
      samples[[name]] <- .bt_meta_set(samples[[name]], "formula_state", NULL)
    }
    samples
  }
  cases <- list(c("independent", "treatment"), c("independent", "meandif"),
    c("independent", "orthonormal"), c("treatment", "independent"), c("meandif", "independent"))
  for(case in cases){
    info <- paste(case, collapse = " / ")
    compiled <- .tc_compile(~ g + g:x, list(intercept = normal, g = .tc_prior(case[[1L]]),
      "g:x" = .tc_prior(case[[2L]])), data)
    setup <- .tc_prior_fit(compiled)
    expected <- unclass(JAGS_evaluate_formula(setup$fit, ~ g + g:x, "mu", newdata))
    samples <- without_state(as_mixed_posteriors(setup$fit, names(compiled$prior_list)))
    marginal <- marginal_posterior(samples, "mu_g__xXx__x", formula = ~ g + g:x)
    for(i in seq_len(nrow(newdata))){
      expect_equal(as.numeric(marginal[[paste0(letters[i], ", 1SD")]]), as.numeric(expected[i, ]),
        tolerance = 1e-12, info = paste(info, letters[i]))
    }
    # without the stored cell design of the slopes their coding is unknown
    if(case[[1L]] == "independent"){
      attr(samples$mu_g__xXx__x, "factor_design") <- NULL
      expect_error(marginal_posterior(samples, "mu_g__xXx__x", formula = ~ g + g:x),
        class = "BayesTools_refit_required")
    }
  }
})

test_that("regularized, ordered, and R-squared priors on declared omitted terms", {

  data <- .tc_data()
  normal <- prior("normal", list(0, 1))

  # regularized: the group binds the declared mean-difference coordinates of
  # the omitted-term interaction (2 slopes, one exchangeable unit)
  regularized <- .tc_compile(~ g + g:x, list(intercept = normal,
    g = .tc_prior("meandif"),
    shrink = prior_regularized("horseshoe", scale = 1, terms = "g:x", contrast = "meandif")), data)
  slopes <- regularized$prior_list$mu_g__xXx__x
  expect_true(is.prior.regularized_term(slopes))
  expect_identical(attr(slopes, "factor_contrasts"), c(g = "contr.meandif"))
  expect_identical(ncol(.tc_term(regularized$formula_design, "g:x")), 2L)

  # ordered: the outcome of BayesTools 0.5.0 in both codings; an ordered
  # prior is not extended to a term with an omitted lower-order term
  data$o <- factor(rep(c("lo", "mid", "hi"), length.out = nrow(data)), levels = c("lo", "mid", "hi"))
  ordered_prior <- prior_ordered(prior("normal", list(0, 1)), allocation = c(0.3, 0.7))
  for(formula in list(~ o + o:x, R_coded(~ o + o:x))){
    expect_error(JAGS_formula(formula, "mu", data, list(intercept = normal, o = ordered_prior,
      "o:x" = ordered_prior)), class = "BayesTools_ordered_unavailable")
  }
  accepted <- .tc_compile(~ 0 + o, list(o = ordered_prior), data)
  expect_identical(ncol(.tc_term(accepted$formula_design, "o")), 2L)
  # R coding codes the ordered factor of a no-intercept formula by indicators
  expect_error(JAGS_formula(R_coded(~ 0 + o), "mu", data, list(o = ordered_prior)),
    class = "BayesTools_ordered_unavailable")

  # R-squared: the budget's term units follow the declared columns
  budget <- prior_R2(terms = c("g", "g:x"), model = R2_model(law = "normal", contrast = "treatment"))
  R2 <- .tc_compile(~ g + g:x, list(intercept = normal, R2 = budget), data)
  expect_identical(R2$prior_list$mu_g__xXx__x$d, 2L)
  expect_identical(attr(R2$prior_list$mu_g__xXx__x, "factor_contrasts"), c(g = "contr.treatment"))
  expect_equal(R2$prior_list$mu_R2_allocation$parameters$alpha, c(1, 1, 1, 1))
  R2_R <- .tc_compile(R_coded(~ g + g:x), list(intercept = normal, R2 = budget), data)
  expect_identical(R2_R$prior_list$mu_g__xXx__x$d, 3L)

  # R coding without an intercept codes the factor by level cells, which
  # absorb the intercept: the budget's explained variance is not defined.
  # Declared coding keeps the budget of BayesTools 0.5.0 (2 columns of 'g',
  # the requested Beta(4, 5) total)
  conditioning <- prior_R2(terms = "g", total = prior("beta", list(4, 5)),
    model = R2_model(law = "normal", convention = "conditioning", contrast = "treatment", sigma = 1))
  refusal <- expect_error(JAGS_formula(R_coded(~ 0 + g), "mu", data, list(B = conditioning)),
    class = "BayesTools_R2_unavailable")
  expect_match(conditionMessage(refusal), "Use declared coding", fixed = TRUE)
  declared <- .tc_compile(~ 0 + g, list(B = conditioning), data)
  expect_identical(declared$prior_list$mu_g$d, 2L)
  expect_identical(unname(unlist(declared$prior_list$mu_B$parameters)), c(4, 5))
})
