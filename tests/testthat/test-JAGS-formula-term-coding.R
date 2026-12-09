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

test_that("a term in which a factor is the only one declares its contrast, with or without the main effect", {

  data <- .tc_data()
  normal <- prior("normal", list(0, 1))
  priors <- list(intercept = normal, x = normal, h = .tc_prior("treatment"),
    "x:g" = .tc_prior("meandif"), "h:g" = .tc_prior("treatment"))
  with_main <- c(priors, list(g = .tc_prior("meandif")))

  # declared coding: `g:x` declares the mean-difference contrast of `g`, which
  # the interaction `g:h` takes, as it does when the formula has the main
  # effect `g`
  declared <- .tc_compile(~ x + h + g:x + g:h, priors, data)
  main <- .tc_compile(~ x + h + g + g:x + g:h, with_main, data)
  for(compiled in list(declared, main)){
    design <- compiled$formula_design
    expect_identical(attr(compiled$prior_list$mu_x__xXx__g, "factor_contrasts"), c(g = "contr.meandif"))
    expect_identical(attr(compiled$prior_list$mu_h__xXx__g, "factor_contrasts"),
      c(h = "contr.treatment", g = "contr.meandif"))
    expect_equal(unname(.tc_term(design, "x:g")), .tc_term_columns(data, c("x", "g"),
      c(g = "meandif")), tolerance = 0)
    expect_equal(unname(.tc_term(design, "h:g")), .tc_term_columns(data, c("h", "g"),
      c(h = "treatment", g = "meandif")), tolerance = 0)
  }
  # an independent prior keeps its per-term coding
  independent_priors <- priors
  independent_priors[["h:g"]] <- .tc_prior("independent")
  independent <- .tc_compile(~ x + h + g:x + g:h, independent_priors, data)
  expect_identical(ncol(.tc_term(independent$formula_design, "h:g")), 9L)

  # the converse: an independent `g:x` declares level coding for `g`, which
  # the treatment `g:h` takes, as with an independent main effect `g`
  independent_x <- priors
  independent_x[["x:g"]] <- .tc_prior("independent")
  declared <- .tc_compile(~ x + h + g:x + g:h, independent_x, data)
  main <- .tc_compile(~ x + h + g + g:x + g:h, c(independent_x, list(g = .tc_prior("independent"))), data)
  for(compiled in list(declared, main)){
    design <- compiled$formula_design
    expect_identical(attr(compiled$prior_list$mu_x__xXx__g, "factor_contrasts"), c(g = "contr.independent"))
    expect_identical(attr(compiled$prior_list$mu_h__xXx__g, "factor_contrasts"),
      c(h = "contr.treatment", g = "contr.independent"))
    expect_equal(unname(.tc_term(design, "x:g")), .tc_term_columns(data, c("x", "g"),
      c(g = "independent")), tolerance = 0)
    expect_equal(unname(.tc_term(design, "h:g")), .tc_term_columns(data, c("h", "g"),
      c(h = "treatment", g = "independent")), tolerance = 0)
  }
  # a mean-difference `g:z` gives `g` a shared contrast, which `g:h` takes,
  # while the independent `g:x` keeps one slope per level
  shared <- .tc_compile(~ x + z + h + g:x + g:z + g:h,
    c(independent_x, list(z = normal, "z:g" = .tc_prior("meandif"))), data)
  expect_identical(attr(shared$prior_list$mu_x__xXx__g, "factor_contrasts"), c(g = "contr.independent"))
  expect_equal(unname(.tc_term(shared$formula_design, "x:g")), .tc_term_columns(data, c("x", "g"),
    c(g = "independent")), tolerance = 0)
  expect_identical(attr(shared$prior_list$mu_h__xXx__g, "factor_contrasts"),
    c(h = "contr.treatment", g = "contr.meandif"))
  expect_equal(unname(.tc_term(shared$formula_design, "h:g")), .tc_term_columns(data, c("h", "g"),
    c(h = "treatment", g = "meandif")), tolerance = 0)

  # R coding keeps the outcome of BayesTools 0.5.0: without the main effect,
  # every term of `g` takes part in its contrast agreement
  refusal <- expect_error(JAGS_formula(R_coded(~ x + h + g:x + g:h), "mu", data, priors),
    "Factor predictor 'g' has conflicting contrast priors across formula terms.", fixed = TRUE)
  expect_s3_class(refusal, "simpleError")
  R_main <- JAGS_formula(R_coded(~ x + h + g + g:x + g:h), "mu", data, with_main)
  expect_identical(attr(R_main$prior_list$mu_h__xXx__g, "factor_contrasts"),
    c(h = "contr.treatment", g = "contr.meandif"))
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

  # `~ g + flag:g`, accepted by BayesTools 0.5.0 and in both codings: the
  # logical is coded by its TRUE indicator in both, while the factor follows
  # the coding (R: one column per level, the design of 0.5.0; declared:
  # treatment contrasts, with the notice)
  formula <- ~ g + flag:g
  expected <- stats::model.matrix(formula, data)
  R_design <- compile(formula, "R")$formula_design
  expect_identical(R_design$raw_column_names, colnames(expected))
  expect_identical(unname(R_design$model_matrix), unname(expected), ignore_attr = TRUE)
  notices <- 0L
  declared <- withCallingHandlers(JAGS_formula(formula, "mu", data, priors_for(formula)),
    BayesTools_formula_reference_zero = function(condition){
      notices <<- notices + 1L
      invokeRestart("muffleMessage")
    })$formula_design
  expect_identical(notices, 1L)
  R_cells <- unname(.tc_term(R_design, "g:flag"))
  declared_cells <- unname(.tc_term(declared, "g:flag"))
  expect_identical(c(ncol(R_cells), ncol(declared_cells)), c(3L, 2L))
  expect_identical(declared$raw_column_names, c("(Intercept)", "gb", "gc", "gb:flagTRUE", "gc:flagTRUE"))
  expect_equal(R_cells, .tc_term_columns(data, c("g", "flag"), c(g = "independent")), tolerance = 0)
  expect_equal(declared_cells, .tc_term_columns(data, c("g", "flag"), c(g = "treatment")), tolerance = 0)
  # the logical column of each cell is the same in both codings
  expect_identical(declared_cells, R_cells[, 2:3])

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

test_that("errors of JAGS_formula() report its call", {

  data <- .tc_data()
  normal <- prior("normal", list(0, 1))
  priors <- list(intercept = normal, x = normal)
  invalid_data <- expect_error(JAGS_formula(~ x, "mu", list(x = 1), priors),
    "'data' must be a data.frame", fixed = TRUE)
  expect_s3_class(invalid_data, "simpleError")
  expect_identical(conditionCall(invalid_data), quote(JAGS_formula(~x, "mu", list(x = 1), priors)))
  missing_predictor <- expect_error(JAGS_formula(~ y, "mu", data, priors),
    "The 'y' predictor variable is missing in the data set.", fixed = TRUE)
  expect_s3_class(missing_predictor, "simpleError")
  expect_identical(conditionCall(missing_predictor), quote(JAGS_formula(~y, "mu", data, priors)))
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

# Removes the coding fields and the no-intercept record of this version from
# every copy of the formula metadata of a fit or draws (the designs, and the
# unscaling specifications of the designs' and the object's formula scales):
# the state BayesTools 0.5.0 saved.
.tc_legacy_state <- function(x){

  strip_scale <- function(scale){
    spec <- attr(scale, "unscale_design", exact = TRUE)
    if(is.list(spec)){
      spec$factor_codes <- NULL
      spec$no_intercept <- NULL
      attr(scale, "unscale_design") <- spec
    }
    scale
  }
  designs <- attr(x, "formula_design", exact = TRUE)
  for(parameter in names(designs)){
    designs[[parameter]]$coding <- NULL
    designs[[parameter]]$factor_codes <- NULL
    designs[[parameter]]$no_intercept <- NULL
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

# The rebuild state of a design saved by BayesTools 0.5.0 or earlier (the
# internal compiler argument that only rebuilds of stored designs set).
.tc_legacy_rebuild <- function(){

  list(coding = "legacy", supplied = NULL, context = "test", parameter = "mu")
}

# Prior draws carrying the finalized design of 'formula' (as a fit does);
# 'legacy' compiles it with the coding of BayesTools 0.5.0 (R's codes of the
# formula with the intercept added), which JAGS_formula_draws() then rebuilds.
.tc_draws_fit <- function(formula, priors, data, formula_scale = NULL, legacy = FALSE,
                          prior_random = NULL){

  compiled <- if(legacy){
    .bt_JAGS_formula_compile(formula, "mu", data, priors, formula_scale = formula_scale,
      prior_random = prior_random, rebuild = .tc_legacy_rebuild())
  }else{
    .tc_compile(formula, priors, data, formula_scale = formula_scale, prior_random = prior_random)
  }
  draws <- .generate_prior_sample_matrix(compiled$prior_list, 4L, seed = 1)
  if(legacy){
    attr(draws, "formula_design") <- list(mu = compiled$formula_design)
  }
  suppressMessages(JAGS_formula_draws(draws, formula, "mu", data, priors, formula_scale = formula_scale,
    prior_random = prior_random), classes = "BayesTools_formula_reference_zero")
}

# The state BayesTools 0.5.0 saved for a logical predictor 'flag' of a design
# compiled under options(contrasts = c("contr.sum", "contr.poly")): the column
# 'flag1' (FALSE = 1, TRUE = -1) and the recorded contrast "contr.sum", in the
# fixed design (and its unscaling specifications) and in its random blocks,
# without the coding fields of this version (.tc_legacy_state()). These are
# the fields in which BayesTools 0.5.0 designs compiled under the sum and the
# treatment options differ.
.tc_sum_logical_state <- function(x){

  rename <- function(names) replace(names, names == "flagTRUE", "flag1")
  recode <- function(matrix){
    column <- colnames(matrix) == "flagTRUE"
    if(any(column)){
      matrix[, column] <- 1 - 2 * matrix[, column]
      colnames(matrix) <- rename(colnames(matrix))
      contrasts <- attr(matrix, "contrasts", exact = TRUE)
      contrasts[["flag"]] <- "contr.sum"
      attr(matrix, "contrasts") <- contrasts
    }
    matrix
  }
  rename_scale <- function(scale){
    spec <- attr(scale, "unscale_design", exact = TRUE)
    if(is.list(spec)){
      spec$raw_column_names <- rename(spec$raw_column_names)
      attr(scale, "unscale_design") <- spec
    }
    scale
  }
  x <- .tc_legacy_state(x)
  designs <- attr(x, "formula_design", exact = TRUE)
  design <- designs$mu
  if("flagTRUE" %in% design$raw_column_names){
    design$model_matrix <- recode(design$model_matrix)
    design$raw_column_names <- rename(design$raw_column_names)
    design$column_names <- rename(design$column_names)
    design$contrasts[["flag"]] <- "contr.sum"
    names(design$aliased) <- rename(names(design$aliased))
    design$formula_scale <- rename_scale(design$formula_scale)
  }
  for(i in seq_along(design$random_effects)){
    term <- design$random_effects[[i]]
    if("flagTRUE" %in% term$raw_column_names){
      term$model_matrix <- recode(term$model_matrix)
      term$raw_column_names <- rename(term$raw_column_names)
      term$column_names <- rename(term$column_names)
      term$contrasts[["flag"]] <- "contr.sum"
      term$sd_leaves$column_names <- rename(term$sd_leaves$column_names)
      design$random_effects[[i]] <- term
    }
  }
  designs$mu <- design
  attr(x, "formula_design") <- designs
  scales <- attr(x, "formula_scale", exact = TRUE)
  if(!is.null(scales$mu)){
    scales$mu <- rename_scale(scales$mu)
    attr(x, "formula_scale") <- scales
  }
  x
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

  # a formula recompiled for the stored design is rebuilt with its internal
  # legacy coding, which gives the stored design and stores no mode; an
  # explicit attribute must give the stored codes
  rebuild <- function(formula){
    .bt_JAGS_formula_compile(formula, "mu", data, priors,
      rebuild = .bt_formula_rebuild_state(formula, stored, "test"))$formula_design
  }
  expect_identical(.bt_formula_rebuild_state(~ g + g:x, stored, "test")$coding, "legacy")
  rebuilt <- rebuild(~ g + g:x)
  expect_false(any(c("coding", "factor_codes") %in% names(rebuilt)))
  expect_identical(rebuilt$model_matrix, stored$model_matrix)
  expect_identical(rebuild(R_coded(~ g + g:x))$model_matrix, stored$model_matrix)
  refusal <- expect_error(rebuild(structure(~ g + g:x, coding = "declared")),
    class = "BayesTools_formula_transform_unavailable")
  expect_identical(refusal$reason, "coding_mismatch")
  expect_identical(conditionMessage(refusal), paste0(
    "test: the formula has attr(formula, \"coding\") = \"declared\", which codes the fixed-effect ",
    "terms differently from the fitted formula for 'mu' (saved by BayesTools 0.5.0 or earlier). ",
    "Remove the attribute to rebuild the fitted coding."
  ))
})

test_that("the legacy coding cannot be requested through the coding attribute", {

  data <- .tc_data()
  normal <- prior("normal", list(0, 1))
  treatment <- .tc_prior("treatment")
  priors <- list(intercept = normal, g = treatment, "g:x" = treatment)
  invalid <- "The 'coding' attribute of the formula must be \"declared\" or \"R\"."
  stored <- .tc_compile(~ g + g:x, priors, data)$formula_design
  # the public attribute accepts only the strings "declared" and "R"
  for(coding in list("legacy", structure("arbitrary", class = "BayesTools_legacy_coding"),
                     structure("declared", class = "BayesTools_legacy_coding"))){
    formula <- structure(~ g + g:x, coding = coding)
    expect_error(JAGS_formula(formula, "mu", data, priors), invalid, fixed = TRUE)
    expect_error(JAGS_fit("model{ for(i in 1:N){ y[i] ~ dnorm(mu[i], 1) } }",
      data = list(N = nrow(data), y = data$x), prior_list = list(),
      formula_list = list(mu = formula), formula_data_list = list(mu = data),
      formula_prior_list = list(mu = priors), chains = 1, adapt = 100, burnin = 100, sample = 100,
      silent = TRUE), invalid, fixed = TRUE)
    # nor through the rebuild of a stored design
    expect_error(.bt_formula_rebuild_state(formula, stored, "test"), invalid, fixed = TRUE)
  }
  # new designs store their mode and codes, never the legacy state
  for(formula in list(~ g + g:x, structure(~ g + g:x, coding = "declared"), R_coded(~ g + g:x))){
    design <- .tc_compile(formula, priors, data)$formula_design
    expect_true(design$coding %in% c("declared", "R"))
    expect_true(is.matrix(design$factor_codes))
    expect_identical(.bt_formula_design_coding(design), design$coding)
  }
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
    list(formula = ~ 0 + g + g:x, build = identity, priors = slopes[-1L], legacy = TRUE,
         accepted = character())
  )
  for(case in cases){
    info <- deparse(case$formula)
    current <- .tc_draws_fit(case$build(case$formula), case$priors, data, case$scale,
      legacy = isTRUE(case$legacy))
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
  saved <- .tc_legacy_state(.tc_draws_fit(~ 0 + g + g:x, slopes[-1L], data, legacy = TRUE))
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

  # the bridge rebuild of a wrapper for an existing fit takes the fitted
  # coding; a disagreeing attribute, outer or nested, is refused
  fit <- .tc_draws_fit(wrapper, list(intercept = normal), data, prior_random = random)
  expect_identical(attr(fit, "formula_design")$mu$coding, "R")
  bridge <- function(entry, formula){
    entry(fit, formula_list = list(mu = formula), formula_data_list = list(mu = data),
      formula_prior_list = list(mu = list(intercept = normal)), formula_scale_list = NULL,
      formula_random_prior_list = list(mu = random))
  }
  plain <- random_effects_formula(~ (1 | id))
  expect_null(attr(plain$formula, "coding"))
  rebuilt <- bridge(.bt_JAGS_bridge_rebuild_formula_context, plain)$formula_design_list$mu
  expect_identical(rebuilt$coding, "R")
  expect_identical(rebuilt$factor_codes, R_design$factor_codes)
  expect_identical(bridge(.bt_JAGS_bridge_formula_context, plain),
    .bt_JAGS_bridge_formula_context(fit, NULL, NULL, NULL, NULL, NULL))
  for(mismatched in list(random_effects_formula(structure(~ (1 | id), coding = "declared")),
                         structure(plain, coding = "declared"))){
    for(entry in list(.bt_JAGS_bridge_rebuild_formula_context, .bt_JAGS_bridge_formula_context)){
      refusal <- expect_error(bridge(entry, mismatched), class = "BayesTools_formula_transform_unavailable")
      expect_identical(refusal$reason, "coding_mismatch")
      expect_identical(refusal$parameter, "mu")
    }
  }
  conflicting <- wrapper
  attr(conflicting, "coding") <- "declared"
  expect_error(.bt_formula_coding_mode(conflicting), "differs from that of its formula", fixed = TRUE)
  expect_error(random_effects_formula(list(a = R_coded(~ (1 | id)), b = structure(~ (1 | g), coding = "declared"))),
    "different 'coding' attributes", fixed = TRUE)
})

test_that("the bridge comparison reads absent stored codes as the codes they imply", {

  data <- .tc_data()
  normal <- prior("normal", list(0, 1))
  treatment <- .tc_prior("treatment")
  priors <- list(intercept = normal, g = treatment, "g:x" = treatment)
  # a design saved without codes (as BayesTools 0.5.0 saved it) against a
  # rebuilt one carrying the equivalent explicit codes, in the design and in
  # its unscaling specification
  current <- .tc_draws_fit(R_coded(~ g + g:x), priors, data, list(x = TRUE))
  stored <- attr(.tc_legacy_state(current), "formula_design")$mu
  rebuilt <- attr(current, "formula_design")$mu
  expect_null(stored$factor_codes)
  expect_null(attr(stored$formula_scale, "unscale_design")$factor_codes)
  expect_identical(attr(rebuilt$formula_scale, "unscale_design")$factor_codes, rebuilt$factor_codes)
  expect_identical(rebuilt$factor_codes["g", "g:x"], 2L)
  expect_identical(.bt_JAGS_bridge_formula_design_mismatches(list(mu = stored), list(mu = rebuilt)),
    character())
  expect_true(.bt_JAGS_bridge_formula_scale_equal(stored$formula_scale, rebuilt$formula_scale))

  # a changed code is rejected: in the design, and in the unscaling
  # specification alone
  changed <- rebuilt
  changed$factor_codes["g", "g:x"] <- 1L
  expect_true("coding of the fixed-effect terms differs for parameter 'mu'" %in%
    .bt_JAGS_bridge_formula_design_mismatches(list(mu = stored), list(mu = changed)))
  spec <- attr(rebuilt$formula_scale, "unscale_design")
  spec$factor_codes["g", "g:x"] <- 1L
  changed <- rebuilt
  attr(changed$formula_scale, "unscale_design") <- spec
  expect_false(.bt_JAGS_bridge_formula_scale_equal(stored$formula_scale, changed$formula_scale))
  expect_identical(.bt_JAGS_bridge_formula_design_mismatches(list(mu = stored), list(mu = changed)),
    "formula scaling metadata differ for parameter 'mu'")
})

test_that("designs saved with a non-treatment logical contrast are rebuilt with it", {

  data <- .tc_data()
  data$id <- factor(rep(1:3, length.out = nrow(data)))
  normal <- prior("normal", list(0, 1))
  random <- prior_random(sd = prior("normal", list(0, 1), truncation = list(0, Inf)))
  sum_coded <- function(flag) ifelse(flag, -1, 1)
  rows <- c(3L, 1L, 2L, 7L)
  sessions <- list(c("contr.treatment", "contr.poly"), c("contr.sum", "contr.poly"),
    c("contr.helmert", "contr.poly"))
  stored_context <- function(saved) .bt_JAGS_bridge_formula_context(saved, NULL, NULL, NULL, NULL, NULL)

  # fixed `~ flag`: replay, prediction, the bridge rebuild, and
  # JAGS_formula_draws() use the stored basis (FALSE = 1, TRUE = -1) under
  # any session contrasts
  priors <- list(intercept = normal, flag = normal)
  saved <- .tc_sum_logical_state(.tc_draws_fit(~ flag, priors, data))
  design <- attr(saved, "formula_design")$mu
  expect_identical(design$raw_column_names, c("(Intercept)", "flag1"))
  expect_identical(unname(design$model_matrix[, "flag1"]), sum_coded(data$flag))
  B <- as.matrix(saved)
  manual <- t(B[, "mu_intercept"] + outer(B[, "mu_flag"], sum_coded(data$flag)))
  for(session in sessions) withr::with_options(list(contrasts = session), {
    info <- session[[1L]]
    expect_equal(unclass(JAGS_evaluate_formula(saved, parameter = "mu")), manual,
      tolerance = 1e-14, ignore_attr = TRUE, info = info)
    expect_equal(unclass(JAGS_evaluate_formula(saved, parameter = "mu", data = data[rows, ])),
      manual[rows, , drop = FALSE], tolerance = 1e-14, ignore_attr = TRUE, info = info)
    expect_identical(.bt_JAGS_bridge_formula_context(saved, list(mu = ~ flag), list(mu = data),
      list(mu = priors), NULL, NULL), stored_context(saved), info = info)
    rebuilt <- JAGS_formula_draws(saved, ~ flag, "mu", data, priors)
    expect_identical(attr(rebuilt, "formula_design")$mu$model_matrix, design$model_matrix, info = info)
    expect_equal(unclass(JAGS_evaluate_formula(rebuilt, parameter = "mu")), manual,
      tolerance = 1e-14, ignore_attr = TRUE, info = info)
  })

  # a rebuilt design without the stored columns never replaces the carried
  # one: the treatment basis in place of the stored sum basis (the rebuild of
  # a design recording the treatment contrast for 'flag1'), or another formula
  current <- attr(.tc_draws_fit(~ flag, priors, data), "formula_design")$mu
  expect_error(.bt_formula_rebuilt_design_check(design, current, "test"),
    class = "BayesTools_refit_required")
  unrecorded <- saved
  designs <- attr(unrecorded, "formula_design")
  designs$mu$contrasts$flag <- "contr.treatment"
  attr(unrecorded, "formula_design") <- designs
  expect_error(JAGS_formula_draws(unrecorded, ~ flag, "mu", data, priors),
    class = "BayesTools_refit_required")
  refusal <- expect_error(JAGS_formula_draws(saved, ~ flag + x, "mu", data, c(priors, list(x = normal))),
    class = "BayesTools_refit_required")
  expect_match(conditionMessage(refusal), "JAGS_formula_draws(): the formula inputs give the design of 'mu'",
    fixed = TRUE)
  # the unscaling specification records no logical contrast, so without its
  # design it is rebuilt with the treatment coding: a saved specification
  # with another coding refuses instead of reinterpreting the coefficients
  # (with its design, see "unscaling rebuilds a stored design ...")
  scaled_priors <- c(priors, list(x = normal))
  for(state in list(identity, .tc_sum_logical_state)){
    scale <- attr(state(.tc_draws_fit(~ flag + x, scaled_priors, data, list(x = TRUE))), "formula_scale")$mu
    transform <- function() .bt_formula_unscale_design_transform(attr(scale, "unscale_design"), scale, "mu")
    if(identical(state, identity)){
      expect_no_error(transform())
    }else{
      expect_error(transform(), class = "BayesTools_refit_required")
    }
  }

  # random `(1 + flag | id)`: the block is rebuilt with its stored basis
  formula <- ~ 1 + (1 + flag | id)
  random_priors <- list(intercept = normal)
  saved <- .tc_sum_logical_state(.tc_draws_fit(formula, random_priors, data, prior_random = random))
  block <- attr(saved, "formula_design")$mu$random_effects[[1L]]
  expect_identical(block$raw_column_names, c("(Intercept)", "flag1"))
  expect_identical(unname(block$model_matrix[, "flag1"]), sum_coded(data$flag))
  for(session in sessions) withr::with_options(list(contrasts = session), {
    info <- session[[1L]]
    replay <- .bt_random_effect_prediction_data(block, data)$model_matrix
    expect_identical(colnames(replay), block$column_names, info = info)
    expect_identical(as.vector(replay), as.vector(block$model_matrix), info = info)
    predicted <- .bt_random_effect_prediction_data(block, data[rows, ])$model_matrix
    expect_identical(unname(predicted[, "flag1"]), sum_coded(data$flag[rows]), info = info)
    expect_identical(.bt_JAGS_bridge_formula_context(saved, list(mu = formula), list(mu = data),
      list(mu = random_priors), NULL, list(mu = random)), stored_context(saved), info = info)
    rebuilt <- JAGS_formula_draws(saved, formula, "mu", data, random_priors, prior_random = random)
    expect_identical(attr(rebuilt, "formula_design")$mu$random_effects[[1L]]$model_matrix,
      block$model_matrix, info = info)
  })
})

test_that("JAGS_formula_draws() keeps a carried design for a reordering of its terms", {

  data <- .tc_data()
  normal <- prior("normal", list(0, 1))
  treatment <- .tc_prior("treatment")
  priors <- list(intercept = normal, g = treatment, x = normal, z = normal, "g:x" = treatment)
  # the terms of the carried formula, with the factor term `g` moved
  reordered <- ~ z + g + x + g:x
  for(legacy in c(FALSE, TRUE)){
    info <- if(legacy) "0.5.0" else "current"
    carried <- .tc_draws_fit(~ g + x + z + g:x, priors, data)
    if(legacy){
      carried <- .tc_legacy_state(carried)
    }
    expect_identical(attr(carried, "formula_design")$mu$raw_column_names,
      c("(Intercept)", "gb", "gc", "x", "z", "gb:x", "gc:x"), info = info)
    rebuilt <- JAGS_formula_draws(carried, reordered, "mu", data, priors)
    expect_identical(attr(rebuilt, "formula_design")$mu$raw_column_names,
      c("(Intercept)", "z", "gb", "gc", "x", "gb:x", "gc:x"), info = info)
    expect_equal(unclass(JAGS_evaluate_formula(rebuilt, parameter = "mu")),
      unclass(JAGS_evaluate_formula(carried, parameter = "mu")), tolerance = 1e-14,
      ignore_attr = TRUE, info = info)
  }

  # a reordering that recodes a factor is refused: without an intercept, R
  # coding codes the first factor by level
  factors <- list(g = treatment, h = treatment)
  carried <- .tc_draws_fit(R_coded(~ 0 + g + h), factors, data)
  expect_error(JAGS_formula_draws(carried, R_coded(~ 0 + h + g), "mu", data, factors),
    class = "BayesTools_refit_required")
})

test_that("JAGS_formula_draws() keeps the multipliers the draws were fitted with", {

  data <- .tc_data()
  conditional <- function(draws) JAGS_evaluate_formula(draws, parameter = "mu", data = data)
  normal <- prior("normal", list(0, 1))
  # the coefficient of a prior with 'multiply_by' is in the units of its
  # multiplier
  multiplied <- function(multiply_by){
    x <- normal
    attr(x, "multiply_by") <- multiply_by
    list(intercept = normal, x = x, z = normal)
  }
  carried <- .tc_draws_fit(~ x + z, multiplied(2), data)
  kept <- JAGS_formula_draws(carried, ~ x + z, "mu", data[rev(seq_len(nrow(data))), ], multiplied(2))
  expect_lt(max(abs(conditional(kept) - conditional(carried))), 1e-10)
  refusal <- expect_error(JAGS_formula_draws(carried, ~ x + z, "mu", data, multiplied(3)),
                          class = "BayesTools_refit_required")
  expect_identical(conditionMessage(refusal), paste0("JAGS_formula_draws(): the supplied priors give 'mu_x' of ",
    "'mu' the 'multiply_by' 3 instead of the fitted 2, so its coefficients would be rescaled. Supply the priors ",
    "the draws were fitted with."))

  # a multiplier is compared by its value: 2L, the text "2.0" (also as a
  # design saved by BayesTools 0.5.0 stores it) and a named 2 are 2, an
  # omitted multiplier is 1
  for(same in list(2L, "2.0", c(x = 2))){
    rebuilt <- JAGS_formula_draws(carried, ~ x + z, "mu", data, multiplied(same))
    expect_lt(max(abs(conditional(rebuilt) - conditional(carried))), 1e-10)
  }
  saved <- carried
  design <- attr(saved, "formula_design")
  attr(design$mu$prior_list$mu_x, "multiply_by") <- "2.0"
  attr(saved, "formula_design") <- design
  rebuilt <- JAGS_formula_draws(saved, ~ x + z, "mu", data, multiplied("2.0"))
  expect_lt(max(abs(conditional(rebuilt) - conditional(carried))), 1e-10)
  plain <- .tc_draws_fit(~ x + z, list(intercept = normal, x = normal, z = normal), data)
  rebuilt <- JAGS_formula_draws(plain, ~ x + z, "mu", data, multiplied(1))
  expect_lt(max(abs(conditional(rebuilt) - conditional(plain))), 1e-10)

  # a multiplier that names a scalar of 'model_data' is compared by the value
  # the fit resolved; a rebuild without the scalar keeps the fitted one
  draws <- .generate_prior_sample_matrix(.tc_compile(~ x + z, multiplied("sx"), data)$prior_list, 4L, seed = 1)
  named <- JAGS_formula_draws(draws, ~ x + z, "mu", data, multiplied("sx"), model_data = list(sx = 2))
  omitted <- JAGS_formula_draws(named, ~ x + z, "mu", data, multiplied("sx"))
  expect_lt(max(abs(conditional(omitted) - conditional(named))), 1e-10)
  refusal <- expect_error(JAGS_formula_draws(named, ~ x + z, "mu", data, multiplied("sx"), model_data = list(sx = 4)),
                          class = "BayesTools_refit_required")
  expect_identical(conditionMessage(refusal), paste0("JAGS_formula_draws(): the supplied model_data or priors give ",
    "the scalar 'sx' that multiplies terms of 'mu' the value 4 instead of the fitted 2, so the draws would be ",
    "rescaled. Supply the model_data and priors the draws were fitted with."))
  # the multiplier as resolved, not as written: the fitted scalar written as
  # its number or as another scalar of its value; values within a relative
  # 1e-8 are one value, and 2.001 is another
  for(rebuilt in list(JAGS_formula_draws(named, ~ x + z, "mu", data, multiplied(2)),
                      JAGS_formula_draws(named, ~ x + z, "mu", data, multiplied("tx"), model_data = list(tx = 2)),
                      JAGS_formula_draws(named, ~ x + z, "mu", data, multiplied("sx"),
                                         model_data = list(sx = 2 * (1 + 1e-12))))){
    expect_lt(max(abs(conditional(rebuilt) - conditional(named))), 1e-10)
  }
  rebuilt <- JAGS_formula_draws(carried, ~ x + z, "mu", data, multiplied(2 * (1 + 1e-12)))
  expect_lt(max(abs(conditional(rebuilt) - conditional(carried))), 1e-10)
  expect_error(JAGS_formula_draws(carried, ~ x + z, "mu", data, multiplied(2.001)), class = "BayesTools_refit_required")
  expect_error(JAGS_formula_draws(named, ~ x + z, "mu", data, multiplied("sx"), model_data = list(sx = 2.002)),
               class = "BayesTools_refit_required")
  # a scalar of model_data in place of a sampled multiplier, also one named
  # as a column of the draws
  sampled <- function(draws) cbind(draws, sigma = c(0.5, 1, 1.5, 2))
  by_sigma <- JAGS_formula_draws(sampled(draws), ~ x + z, "mu", data, multiplied("sigma"))
  refusal <- expect_error(JAGS_formula_draws(by_sigma, ~ x + z, "mu", data, multiplied("sigma"), model_data = list(sigma = 1)),
                          class = "BayesTools_refit_required")
  expect_identical(conditionMessage(refusal), paste0("JAGS_formula_draws(): the supplied model_data give 'mu_x' of 'mu' ",
    "the 'multiply_by' 1 instead of the fitted parameter 'sigma', so its coefficients would be rescaled. Supply the ",
    "model_data and priors the draws were fitted with."))
  expect_error(JAGS_formula_draws(by_sigma, ~ x + z, "mu", data, multiplied(1)), class = "BayesTools_refit_required")
  # an expression by its parsed form, not its spacing (only JAGS evaluates
  # an expression multiplier, so the rebuild is accepted or refused)
  by_expression <- JAGS_formula_draws(sampled(draws), ~ x + z, "mu", data, multiplied("2 * sigma"))
  expect_no_error(JAGS_formula_draws(by_expression, ~ x + z, "mu", data, multiplied("2*sigma")))
  refusal <- expect_error(JAGS_formula_draws(by_expression, ~ x + z, "mu", data, multiplied("3*sigma")),
                          class = "BayesTools_refit_required")
  expect_match(conditionMessage(refusal), "expression '3 * sigma' instead of the fitted expression '2 * sigma'", fixed = TRUE)
})

test_that("JAGS_formula_draws() keeps the point values and the log(intercept) the draws were fitted with", {

  data <- .tc_data()
  conditional <- function(draws) JAGS_evaluate_formula(draws, parameter = "mu", data = data)
  normal <- prior("normal", list(0, 1))
  # a coefficient fixed by a point prior is evaluated at its value
  fixed <- function(value) list(intercept = normal, x = prior("spike", list(value)), z = normal)
  carried <- .tc_draws_fit(~ x + z, fixed(1), data)
  kept <- JAGS_formula_draws(carried, ~ x + z, "mu", data, fixed(1))
  expect_lt(max(abs(conditional(kept) - conditional(carried))), 1e-10)
  refusal <- expect_error(JAGS_formula_draws(carried, ~ x + z, "mu", data, fixed(2)),
                          class = "BayesTools_refit_required")
  expect_identical(conditionMessage(refusal), paste0("JAGS_formula_draws(): the supplied priors give 'mu_x' of ",
    "'mu' the point value 2 instead of the fitted 1, so its coefficients would be reinterpreted. Supply the ",
    "priors the draws were fitted with."))
  # a point by its value: an integer, a value within a relative 1e-8, and an
  # expression of numbers; another value also as an expression
  for(same in list(1L, 1 + 1e-12, expression(1))){
    rebuilt <- JAGS_formula_draws(carried, ~ x + z, "mu", data, fixed(same))
    expect_lt(max(abs(conditional(rebuilt) - conditional(carried))), 1e-10)
  }
  for(other in list(1.01, expression(2), expression(1 + 1))){
    expect_error(JAGS_formula_draws(carried, ~ x + z, "mu", data, fixed(other)), class = "BayesTools_refit_required")
  }
  refusal <- expect_error(JAGS_formula_draws(carried, ~ x + z, "mu", data, list(intercept = normal, x = normal, z = normal)),
                          class = "BayesTools_refit_required")
  expect_match(conditionMessage(refusal), "the point value none (a sampled prior) instead of the fitted 1", fixed = TRUE)
  # an expression of model data by its value, on either side
  by_data <- function(draws, slope) JAGS_formula_draws(draws, ~ x + z, "mu", data, fixed(expression(2 * slope)),
                                                       model_data = list(slope = slope))
  expect_lt(max(abs(conditional(by_data(carried, 0.5)) - conditional(carried))), 1e-10)
  expect_error(by_data(carried, 1), class = "BayesTools_refit_required")
  fitted_data <- by_data(carried, 0.5)
  expect_lt(max(abs(conditional(JAGS_formula_draws(fitted_data, ~ x + z, "mu", data, fixed(1))) -
                    conditional(carried))), 1e-10)
  refusal <- expect_error(by_data(fitted_data, 1), class = "BayesTools_refit_required")
  expect_match(conditionMessage(refusal), "the point value 2 instead of the fitted 1", fixed = TRUE)
  # (a point given by an expression of other parameters is the caller's,
  # test-JAGS-formula-point-replay.R)

  # an SD fixed by a point prior: another value, or a sampled SD
  sd_of <- function(value){
    prior_random(sd = if(is.null(value)) prior("normal", list(0, 1), list(0, Inf)) else prior("spike", list(value)))
  }
  plain <- list(intercept = normal, x = normal, z = normal)
  sd_fixed <- .tc_draws_fit(~ x + z + (1 | g), plain, data, prior_random = sd_of(0.5))
  rebuilt <- JAGS_formula_draws(sd_fixed, ~ x + z + (1 | g), "mu", data, plain, prior_random = sd_of(0.5 * (1 + 1e-12)))
  expect_identical(attr(rebuilt, "formula_design")$mu$random_effects[[1L]]$sd_parameter_names, "mu__xREx__g_intercept")
  refusal <- expect_error(JAGS_formula_draws(sd_fixed, ~ x + z + (1 | g), "mu", data, plain, prior_random = sd_of(0.8)),
                          class = "BayesTools_refit_required")
  expect_identical(conditionMessage(refusal), paste0("JAGS_formula_draws(): the supplied priors give the SD ",
    "'mu__xREx__g_intercept' of random-effect block 'g' of 'mu' the point value 0.8 instead of the fitted 0.5, so its ",
    "random effects would be reinterpreted. Supply the priors the draws were fitted with."))
  expect_error(JAGS_formula_draws(sd_fixed, ~ x + z + (1 | g), "mu", data, plain, prior_random = sd_of(NULL)),
               class = "BayesTools_refit_required")
  sd_sampled <- .tc_draws_fit(~ x + z + (1 | g), plain, data, prior_random = sd_of(NULL))
  expect_error(JAGS_formula_draws(sd_sampled, ~ x + z + (1 | g), "mu", data, plain, prior_random = sd_of(0.5)),
               class = "BayesTools_refit_required")
  # model data named as the sampled SD (a column of the draws) do not replace
  # it in the group effects
  compiled <- .tc_compile(~ x + z + (1 | g), plain, data, prior_random = sd_of(NULL))
  block <- compiled$formula_design$random_effects[[1L]]
  latent <- as.vector(.bt_random_effect_latent_names(block, block$n_groups, block$n_columns))
  set.seed(1)
  draws <- cbind(.generate_prior_sample_matrix(compiled$prior_list, 4L, seed = 1),
                 matrix(stats::rnorm(4L * length(latent)), 4L, length(latent), dimnames = list(NULL, latent)))
  sampled <- JAGS_formula_draws(draws, ~ x + z + (1 | g), "mu", data, plain, prior_random = sd_of(NULL))
  shadowed <- JAGS_formula_draws(sampled, ~ x + z + (1 | g), "mu", data, plain, prior_random = sd_of(NULL),
                                 model_data = list(mu__xREx__g_intercept = 1))
  expect_identical(.bt_formula_state_constants(attr(shadowed, "formula_design")$mu$formula_scale), numeric())
  group_effects <- function(draws) JAGS_evaluate_formula(draws, parameter = "mu", data = data, formula_target = "conditional")
  expect_lt(max(abs(group_effects(shadowed) - group_effects(sampled))), 1e-10)

  # a formula without the attribute takes the fitted log(intercept); another
  # flag is refused
  logged <- ~ x + z
  attr(logged, "log(intercept)") <- TRUE
  positive <- list(intercept = prior("lognormal", list(0, 1)), x = normal, z = normal)
  carried <- .tc_draws_fit(logged, positive, data)
  kept <- JAGS_formula_draws(carried, ~ x + z, "mu", data, positive)
  expect_lt(max(abs(conditional(kept) - conditional(carried))), 1e-10)
  unlogged <- ~ x + z
  attr(unlogged, "log(intercept)") <- FALSE
  refusal <- expect_error(JAGS_formula_draws(carried, unlogged, "mu", data, positive),
                          class = "BayesTools_refit_required")
  expect_identical(conditionMessage(refusal), paste0("JAGS_formula_draws(): the 'log(intercept)' attribute of ",
    "'formula' (FALSE) is not the fitted one (TRUE) for parameter 'mu', so the draws would be reinterpreted. ",
    "Supply the formula the draws were fitted with."))
  # also of the formula inside random_effects_formula(), which the compiler
  # reads
  fixed_part <- function(draws) JAGS_evaluate_formula(draws, parameter = "mu", data = data, formula_target = "fixed")
  random <- prior_random(sd = prior("normal", list(0, 1), list(0, Inf)))
  logged_random <- ~ (1 | g)
  attr(logged_random, "log(intercept)") <- TRUE
  positive <- positive["intercept"]
  carried <- .tc_draws_fit(logged_random, positive, data, prior_random = random)
  kept <- JAGS_formula_draws(carried, random_effects_formula(~ (1 | g)), "mu", data, positive, prior_random = random)
  expect_true(attr(kept, "formula_design")$mu$log_intercept)
  expect_lt(max(abs(fixed_part(kept) - fixed_part(carried))), 1e-10)
  wrapped <- random_effects_formula(~ (1 | g))
  attr(wrapped$formula, "log(intercept)") <- FALSE
  expect_error(JAGS_formula_draws(carried, wrapped, "mu", data, positive, prior_random = random),
               class = "BayesTools_refit_required")
})

test_that("JAGS_formula_draws() keeps the standardization the draws were fitted with", {

  data <- .tc_data()
  conditional <- function(draws) JAGS_evaluate_formula(draws, parameter = "mu", data = data)
  normal <- prior("normal", list(0, 1))
  # a standardized predictor keeps the centre and scale of the fitted rows
  # (also in another order); shifting it, or standardizing a predictor of SD
  # 1 that the fit did not standardize, keeps its scale but not its centre
  priors <- list(intercept = normal, x = normal, z = normal)
  standardized <- .tc_draws_fit(~ x + z, priors, data, formula_scale = list(x = TRUE))
  kept <- JAGS_formula_draws(standardized, ~ x + z, "mu", data[rev(seq_len(nrow(data))), ], priors,
                             formula_scale = list(x = TRUE))
  expect_lt(max(abs(conditional(kept) - conditional(standardized))), 1e-10)
  refused <- function(rebuild){
    refusal <- expect_error(rebuild, class = "BayesTools_refit_required")
    expect_identical(conditionMessage(refusal), paste0("JAGS_formula_draws(): the supplied 'formula_scale' and ",
      "data standardize the predictors of 'mu' otherwise than the fit (other predictors, centres, or scales), so ",
      "the coefficients of the draws would be reinterpreted. Supply the 'formula_scale' and data the draws were ",
      "fitted with."))
  }
  refused(JAGS_formula_draws(standardized, ~ x + z, "mu", transform(data, x = x + 2), priors,
                             formula_scale = list(x = TRUE)))
  unit <- transform(data, x = (x - mean(x)) / stats::sd(x) + 2)
  unscaled <- .tc_draws_fit(~ x + z, priors, unit)
  refused(JAGS_formula_draws(unscaled, ~ x + z, "mu", unit, priors, formula_scale = list(x = TRUE)))

  # a centre is compared in units of the predictor's SD: the centre of a
  # centred predictor is rounding noise that another order of the rows
  # changes, and timestamps in seconds shifted by one second are another
  # centre; the SD alone tells x from 2 x for a centred x
  plain <- list(intercept = normal, x = normal)
  set.seed(41)
  for(n in c(20, 5000)){
    centred <- data.frame(x = as.numeric(scale(stats::rnorm(n))))
    carried <- .tc_draws_fit(~ x, plain, centred, formula_scale = list(x = TRUE))
    kept <- JAGS_formula_draws(carried, ~ x, "mu", centred[sample(n), , drop = FALSE], plain,
                               formula_scale = list(x = TRUE))
    expect_lt(max(abs(JAGS_evaluate_formula(kept, parameter = "mu", data = centred[1:4, , drop = FALSE]) -
                        JAGS_evaluate_formula(carried, parameter = "mu", data = centred[1:4, , drop = FALSE]))), 1e-10)
  }
  seconds <- data.frame(x = as.numeric(as.POSIXct("2025-01-01", tz = "UTC")) + 0:19)
  carried <- .tc_draws_fit(~ x, plain, seconds, formula_scale = list(x = TRUE))
  refused(JAGS_formula_draws(carried, ~ x, "mu", transform(seconds, x = x + 1), plain, formula_scale = list(x = TRUE)))
  centred <- data.frame(x = -10:10)
  carried <- .tc_draws_fit(~ x, plain, centred, formula_scale = list(x = TRUE))
  refused(JAGS_formula_draws(carried, ~ x, "mu", transform(centred, x = 2 * x), plain, formula_scale = list(x = TRUE)))
})

test_that("unscaling rebuilds a stored design with the logical contrasts it recorded", {

  data <- .tc_data()
  data$id <- factor(rep(1:3, length.out = nrow(data)))
  normal <- prior("normal", list(0, 1))
  random <- prior_random(sd = prior("normal", list(0, 1), truncation = list(0, Inf)))
  priors <- list(intercept = normal, flag = normal, x = normal, "flag:x" = normal)
  columns <- c("mu_intercept", "mu_flag", "mu_x", "mu_flag__xXx__x")
  # contrasts BayesTools 0.5.0 recorded from options(contrasts): contr.sum
  # (column 'flag1') and a custom contrast with the name of the treatment
  # column ('flagTRUE'), both with FALSE = 1 and TRUE = -1
  same_name <- matrix(c(1, -1), 2L, 1L, dimnames = list(c("FALSE", "TRUE"), "TRUE"))
  cases <- list(same_name = list(contrast = same_name, column = "flagTRUE"),
                sum = list(contrast = "contr.sum", column = "flag1"))
  # a design compiled with a recorded contrast of 'flag', as 0.5.0 saved it
  saved_design <- function(formula, contrast, scaled, prior_random = NULL){
    rebuild <- c(.tc_legacy_rebuild(), list(logical_contrasts = list(flag = contrast),
      random_logical_contrasts = list(id = list(flag = contrast))))
    .bt_JAGS_formula_compile(formula, "mu", data, if(is.null(prior_random)) priors else priors["intercept"],
      formula_scale = stats::setNames(list(TRUE), scaled), prior_random = prior_random, rebuild = rebuild)
  }

  for(case in names(cases)){
    contrast <- cases[[case]]$contrast
    # fixed `~ flag * x` with `x` standardized (a fixed term codes a logical
    # by its contrast, so only the column names depend on it): the
    # original-scale coefficients of the stored basis c(flag) are
    # b0 - b2 m / s, b1 - b3 m / s, b2 / s, and b3 / s, in the transformation
    # of the draws, the coefficient transform, the mixed posteriors, and the
    # estimates table
    compiled <- saved_design(~ flag * x, contrast, "x")
    expect_identical(compiled$formula_design$raw_column_names,
      c("(Intercept)", cases[[case]]$column, "x", paste0(cases[[case]]$column, ":x")), info = case)
    B <- .generate_prior_sample_matrix(compiled$prior_list, 6L, seed = 3)
    fit <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(B)), compiled$prior_list,
      list(mu = compiled$formula_design), list(mu = compiled$formula_scale))
    m <- mean(data$x)
    s <- stats::sd(data$x)
    expected <- cbind(B[, "mu_intercept"] - B[, "mu_x"] * m / s,
      B[, "mu_flag"] - B[, "mu_flag__xXx__x"] * m / s, B[, "mu_x"] / s, B[, "mu_flag__xXx__x"] / s)
    colnames(expected) <- columns
    expect_equal(transform_scale_samples(fit)[, columns], expected, tolerance = 1e-12,
      ignore_attr = TRUE, info = case)
    transform <- JAGS_formula_coefficient_transform(fit, "mu")
    expect_equal(.bt_apply_formula_coefficient_transform(B, transform, columns)[, columns], expected,
      tolerance = 1e-12, ignore_attr = TRUE, info = case)
    mixed <- as_mixed_posteriors(fit, names(compiled$prior_list), transform_scaled = TRUE)
    expect_equal(sapply(columns, function(column) as.numeric(mixed[[column]])), expected,
      tolerance = 1e-12, ignore_attr = TRUE, info = case)
    estimates <- runjags_estimates_table(fit, transform_scaled = TRUE)
    expect_equal(estimates[c("(mu) intercept", "(mu) flag", "(mu) x", "(mu) flag:x"), "Mean"],
      unname(colMeans(expected)), tolerance = 1e-12, info = case)

    # random `(1 + flag:x + x:z + flag:x:z | id)` with `z` standardized: the
    # block codes `flag` by level indicators in `flag:x` and by its contrast in
    # `flag:x:z`, so centering `z` moves c(flag) x into the `flag:x` columns.
    # The original-scale map A of the block satisfies X_s = X_o A with X_o the
    # block's design on the original scale in its stored basis
    compiled <- saved_design(~ 1 + (1 + flag:x + x:z + flag:x:z | id), contrast, "z", random)
    block <- compiled$formula_design$random_effects[[1L]]
    expect_identical(block$raw_column_names, c("(Intercept)", "flagFALSE:x", "flagTRUE:x", "x:z",
      paste0(cases[[case]]$column, ":x:z")), info = case)
    expect_identical(block$contrasts$flag, contrast, info = case)
    spec <- .bt_random_effect_unscale_design_spec(block, data)
    A <- .bt_formula_unscale_design_transform(spec, compiled$formula_scale, "mu")$matrix
    expect_gt(max(abs(A - diag(nrow(A)))), 0.1)
    original <- stats::model.matrix(~ 1 + flag:x + x:z + flag:x:z, data, contrasts.arg = list(flag = contrast))
    expect_identical(colnames(original), block$raw_column_names, info = case)
    expect_lt(max(abs(block$model_matrix - original %*% A)), 1e-12, label = case)
  }
})

# A prior-draw fit of 'formula' with `x` standardized, with the fitted
# coefficient names of its design columns (in column order, the intercept
# first).
.tc_scaled_prior_fit <- function(formula, priors, data = .tc_data(), n = 6L, edit = identity){

  compiled <- edit(.tc_compile(formula, priors, data, formula_scale = list(x = TRUE)))
  B <- .generate_prior_sample_matrix(compiled$prior_list, n, seed = 5)
  fit <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(B)), compiled$prior_list,
    list(mu = compiled$formula_design), list(mu = compiled$formula_scale))
  list(fit = fit, B = B, design = compiled$formula_design, prior_list = compiled$prior_list,
    coefficients = .bt_formula_unscale_coefficient_names(
      attr(compiled$formula_scale, "unscale_design", exact = TRUE), "mu"))
}

test_that("formulas without an intercept take the centering shifts in their own columns", {

  data <- .tc_data()
  m <- mean(data$x)
  s <- stats::sd(data$x)
  normal <- prior("normal", list(0, 1))
  treatment <- .tc_prior("treatment")
  independent <- .tc_prior("independent")
  # R coding and declared coding with independent priors both give the design
  # stats::model.matrix() builds for the written formula: level indicators of
  # `g` (and of `h` in `h:x`), which span the constant
  cases <- list(
    list(formula = ~ 0 + g + x, R = list(g = treatment, x = normal),
         declared = list(g = independent, x = normal)),
    list(formula = ~ 0 + x + g, R = list(g = treatment, x = normal),
         declared = list(g = independent, x = normal)),
    list(formula = ~ 0 + g * x, R = list(g = treatment, x = normal, "g:x" = treatment),
         declared = list(g = independent, x = normal, "g:x" = treatment)),
    list(formula = ~ 0 + g + h + h:x, R = list(g = treatment, h = treatment, "h:x" = treatment),
         declared = list(g = independent, h = treatment, "h:x" = independent))
  )
  for(case in cases){
    # the formula's own columns on the original scale, built from the raw data
    own_design <- stats::model.matrix(case$formula, data)
    for(coding in c("R", "declared")){
      info <- paste(deparse(case$formula), coding)
      formula <- case$formula
      attr(formula, "coding") <- coding
      setup <- .tc_scaled_prior_fit(formula, case[[coding]], data)
      own <- setup$coefficients[setup$design$assign != 0L]
      expect_true(setup$design$no_intercept, info = info)
      expect_identical(dim(own_design), dim(setup$design$model_matrix[, -1L, drop = FALSE]), info = info)

      # the original-scale coefficients reproduce the linear predictor with
      # the formula's own columns and no intercept, draw by draw
      original <- transform_scale_samples(setup$fit)
      expect_true(all(original[, "mu_intercept"] == 0), info = info)
      predictor <- t(original[, own, drop = FALSE] %*% t(own_design))
      fitted <- t(setup$B[, setup$coefficients, drop = FALSE] %*% t(setup$design$model_matrix))
      expect_lt(max(abs(predictor - fitted)), 1e-12, label = info)
      expect_lt(max(abs(predictor - unclass(JAGS_evaluate_formula(setup$fit, parameter = "mu")))), 1e-12,
        label = info)

      # every consumer reads the same map: the coefficient transform keeps the
      # structural zero intercept on its own coordinate, the mixed posteriors
      # and the estimates table are the transformed draws
      transform <- JAGS_formula_coefficient_transform(setup$fit, "mu")
      basis <- transform$basis_matrix
      expect_true(all(basis["mu_intercept", ] == (colnames(basis) == "mu_intercept")), info = info)
      expect_true(all(basis[, "mu_intercept"] == (rownames(basis) == "mu_intercept")), info = info)
      intercept_target <- transform$targets[transform$targets$target == "mu_intercept", ]
      expect_identical(intercept_target$structural_status, "structural", info = info)
      expect_identical(intercept_target$fixed_value, 0, info = info)
      expect_equal(.bt_apply_formula_coefficient_transform(setup$B, transform, own)[, own],
        original[, own], tolerance = 1e-14, ignore_attr = TRUE, info = info)
      mixed <- as_mixed_posteriors(setup$fit, names(setup$prior_list), transform_scaled = TRUE)
      expect_true(all(as.numeric(mixed$mu_intercept) == 0), info = info)
      expect_equal(unname(as.matrix(mixed$mu_g)), unname(original[, paste0("mu_g[", 1:3, "]")]), ignore_attr = TRUE,
        tolerance = 1e-14, info = info)
      estimates <- runjags_estimates_table(setup$fit, transform_scaled = TRUE)
      expect_identical(rownames(estimates), rownames(runjags_estimates_table(setup$fit)), info = info)
      expect_equal(estimates[paste0("(mu) g[", c("a", "b", "c"), "]"), "Mean"],
        unname(colMeans(original[, paste0("mu_g[", 1:3, "]")])), tolerance = 1e-12, info = info)
    }
  }

  # `~ 0 + g + x`: a_k - b m / s and b / s (BayesTools issue #143); the prior
  # law of a level coefficient, N(0, 1 + (m / s)^2), in the prior density
  # and in a hypothesis test on the original scale
  for(coding in c("R", "declared")){
    priors <- list(g = if(coding == "R") treatment else independent, x = normal)
    setup <- .tc_scaled_prior_fit(structure(~ 0 + g + x, coding = coding), priors, data)
    B <- setup$B
    original <- transform_scale_samples(setup$fit)
    expected <- cbind(B[, paste0("mu_g[", 1:3, "]")] - B[, "mu_x"] * m / s, B[, "mu_x"] / s)
    expect_equal(original[, c(paste0("mu_g[", 1:3, "]"), "mu_x")], expected, tolerance = 1e-12,
      ignore_attr = TRUE, info = coding)
    prior_sd <- sqrt(1 + (m / s)^2)
    density <- JAGS_formula_prior_density(setup$fit, "mu", target = "mu_g[1]")
    expect_equal(prior_density_ordinate(density, 0.1)$log_density,
      stats::dnorm(0.1, sd = prior_sd, log = TRUE), tolerance = 1e-12, info = coding)
    test <- as.data.frame(hypothesis_BF(setup$fit, "g[a] = 0.1", transform_scaled = TRUE, seed = 1,
      include_densities = TRUE, density_method = "normal"))
    expect_equal(test$prior_density, stats::dnorm(0.1, sd = prior_sd), tolerance = 1e-12, info = coding)
  }

  # `~ 0 + g * x`: each level coefficient takes the shift of its slope,
  # a_k - (b + d_k) m / s with the treatment slope differences d_k (d_a = 0)
  setup <- .tc_scaled_prior_fit(R_coded(~ 0 + g * x),
    list(g = treatment, x = normal, "g:x" = treatment), data)
  B <- setup$B
  original <- transform_scale_samples(setup$fit)
  slopes <- cbind(0, B[, c("mu_g__xXx__x[1]", "mu_g__xXx__x[2]")])
  expect_equal(original[, paste0("mu_g[", 1:3, "]")],
    B[, paste0("mu_g[", 1:3, "]")] - (B[, "mu_x"] + slopes) * m / s, tolerance = 1e-12, ignore_attr = TRUE)
  expect_equal(original[, c("mu_x", "mu_g__xXx__x[1]", "mu_g__xXx__x[2]")],
    B[, c("mu_x", "mu_g__xXx__x[1]", "mu_g__xXx__x[2]")] / s, tolerance = 1e-12, ignore_attr = TRUE)
  # the prior law of the non-reference level coefficient a_b - (b + d_b) m / s,
  # N(0, 1 + 2 (m / s)^2), in the prior density and in a hypothesis test on
  # the original scale
  for(coding in c("R", "declared")){
    priors <- list(g = if(coding == "R") treatment else independent, x = normal, "g:x" = treatment)
    setup <- .tc_scaled_prior_fit(structure(~ 0 + g * x, coding = coding), priors, data)
    prior_sd <- sqrt(1 + 2 * (m / s)^2)
    density <- JAGS_formula_prior_density(setup$fit, "mu", target = "mu_g[2]")
    expect_equal(prior_density_ordinate(density, 0.1)$log_density,
      stats::dnorm(0.1, sd = prior_sd, log = TRUE), tolerance = 1e-12, info = coding)
    test <- as.data.frame(hypothesis_BF(setup$fit, "g[b] = 0.1", transform_scaled = TRUE, seed = 1,
      include_densities = TRUE, density_method = "normal"))
    expect_equal(test$prior_density, stats::dnorm(0.1, sd = prior_sd), tolerance = 1e-12, info = coding)
  }
})

test_that("the intercept of a formula without one is absent for every structural zero prior", {

  data <- .tc_data()
  m <- mean(data$x)
  s <- stats::sd(data$x)
  normal <- prior("normal", list(0, 1))
  levels <- paste0("mu_g[", 1:3, "]")
  for(coding in c("R", "declared")){
    g <- .tc_prior(if(coding == "R") "treatment" else "independent")
    formula <- structure(~ 0 + g + x, coding = coding)
    # no intercept prior, spike(0) and prior_none() (compiled as a point at
    # zero) declare the structural zero: the levels take the shift
    for(intercept in list(NULL, prior("spike", list(0)), prior_none())){
      info <- paste(coding, if(is.null(intercept)) "no intercept prior" else class(intercept)[[2L]])
      priors <- list(g = g, x = normal)
      if(!is.null(intercept)) priors$intercept <- intercept
      setup <- .tc_scaled_prior_fit(formula, priors, data)
      expect_true(setup$design$no_intercept, info = info)
      original <- transform_scale_samples(setup$fit)
      expect_true(all(original[, "mu_intercept"] == 0), info = info)
      expect_equal(original[, levels], setup$B[, levels] - setup$B[, "mu_x"] * m / s, tolerance = 1e-12,
        ignore_attr = TRUE, info = info)
    }
    # an expression-valued point is not the structural zero, also when it
    # evaluates to zero: the formula compiles as before and keeps the induced
    # intercept, here added to the intercept's value
    for(case in list(list(location = expression(0), value = 0), list(location = expression(N / N), value = 1))){
      info <- paste(coding, deparse(case$location))
      compiled <- .tc_compile(formula, list(intercept = prior("point", list(case$location)), g = g, x = normal),
        data, formula_scale = list(x = TRUE))
      expect_null(compiled$formula_design$no_intercept, info = info)
      expect_identical(compiled$prior_list$mu_intercept$parameters$location, case$location, info = info)
      sampled <- compiled$prior_list[names(compiled$prior_list) != "mu_intercept"]
      B <- cbind(mu_intercept = case$value, .generate_prior_sample_matrix(sampled, 6L, seed = 5))
      fit <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(B)), compiled$prior_list,
        list(mu = compiled$formula_design), list(mu = compiled$formula_scale))
      original <- transform_scale_samples(fit)
      expect_equal(original[, "mu_intercept"], case$value - B[, "mu_x"] * m / s, tolerance = 1e-12,
        ignore_attr = TRUE, info = info)
      expect_identical(original[, levels], B[, levels], info = info)
      expect_equal(original[, "mu_x"], B[, "mu_x"] / s, tolerance = 1e-12, ignore_attr = TRUE, info = info)
    }
  }
})

test_that("models with and without the level coefficients align on the original scale", {

  data <- .tc_data()
  m <- mean(data$x)
  s <- stats::sd(data$x)
  normal <- prior("normal", list(0, 1))
  # `~ 0 + g + x` puts the shift of `x` into the levels, `~ 0 + x` into the
  # induced intercept; each reproduces its model's predictions at a raw x
  with_factor <- .tc_scaled_prior_fit(R_coded(~ 0 + g + x), list(g = .tc_prior("treatment"), x = normal),
    data, n = 20L)
  without_factor <- .tc_scaled_prior_fit(R_coded(~ 0 + x), list(x = normal), data, n = 20L)
  models <- list(with_factor, without_factor)
  mixed <- mix_posteriors(lapply(models, function(setup){
    list(fit = setup$fit, marglik = bridgesampling_object(0), prior_weights = 1)
  }), c("mu_intercept", "mu_g", "mu_x"),
  list(mu_intercept = c(TRUE, TRUE), mu_g = c(FALSE, TRUE), mu_x = c(FALSE, FALSE)), seed = 12, n_samples = 60)
  state <- .bt_meta_get(mixed, "formula_state")
  expect_setequal(state$model, 1:2)
  x0 <- 0.37
  marginal <- marginal_posterior(mixed, "mu_g", formula = ~ 0 + g + x, at = list(x = (x0 - m) / s),
    prior_samples = TRUE)
  levels <- paste0("mu_g[", 1:3, "]")
  expected <- matrix(NA_real_, length(state$model), 3L)
  for(model in 1:2){
    rows <- which(state$model == model)
    original <- transform_scale_samples(models[[model]]$fit)[state$draw_index[rows], , drop = FALSE]
    expected[rows, ] <- if(model == 1L){
      expect_true(all(original[, "mu_intercept"] == 0))
      original[, levels] + original[, "mu_x"] * x0
    }else{
      expect_gt(max(abs(original[, "mu_intercept"])), 0)
      matrix(original[, "mu_intercept"] + original[, "mu_x"] * x0, length(rows), 3L)
    }
  }
  expect_equal(unname(vapply(marginal, as.numeric, numeric(length(state$model)))), expected,
    tolerance = 1e-12)
})

test_that("formulas without an intercept keep the induced intercept where their own columns cannot hold it", {

  data <- .tc_data()
  m <- mean(data$x)
  s <- stats::sd(data$x)
  normal <- prior("normal", list(0, 1))
  treatment <- .tc_prior("treatment")
  independent <- .tc_prior("independent")
  levels <- paste0("mu_g[", 1:3, "]")
  # the shift of `x` is reported as the induced intercept -b m / s, and the
  # other coefficients keep their fitted values
  induced <- function(setup, kept, info){
    original <- transform_scale_samples(setup$fit)
    expect_equal(original[, "mu_intercept"], setup$B[, "mu_intercept"] - setup$B[, "mu_x"] * m / s,
      tolerance = 1e-12, ignore_attr = TRUE, info = info)
    expect_gt(max(abs(original[, "mu_intercept"])), 0)
    expect_equal(original[, "mu_x"], setup$B[, "mu_x"] / s, tolerance = 1e-12, ignore_attr = TRUE,
      info = info)
    expect_identical(original[, kept], setup$B[, kept], info = info)
  }
  # no own column spans the constant: `~ 0 + x`, and treatment coding of `g`
  # in declared `~ 0 + g + x`
  for(coding in c("R", "declared")){
    induced(.tc_scaled_prior_fit(structure(~ 0 + x, coding = coding), list(x = normal), data),
      character(), paste("~ 0 + x", coding))
  }
  induced(.tc_scaled_prior_fit(~ 0 + g + x, list(g = treatment, x = normal), data), levels[1:2],
    "declared treatment ~ 0 + g + x")
  # the own columns span the constant twice (independent `g` and `h`): the
  # shift has no unique place in them
  setup <- .tc_scaled_prior_fit(~ 0 + g + h + x, list(g = independent, h = independent, x = normal), data)
  expect_true(setup$design$no_intercept)
  induced(setup, c(levels, paste0("mu_h[", 1:3, "]")), "independent ~ 0 + g + h + x")
  # formulas with an intercept: a written intercept with a zero point prior,
  # and a no-intercept formula given a free intercept prior
  setup <- .tc_scaled_prior_fit(~ 1 + g + x,
    list(intercept = prior("spike", list(0)), g = independent, x = normal), data)
  expect_null(setup$design$no_intercept)
  induced(setup, levels, "~ 1 + g + x with a zero intercept")
  setup <- .tc_scaled_prior_fit(R_coded(~ 0 + g + x), list(intercept = normal, g = treatment, x = normal), data)
  expect_null(setup$design$no_intercept)
  induced(setup, levels, "~ 0 + g + x with a free intercept")
  # a design saved without the record (before BayesTools recorded it) keeps
  # the map it was fitted with; a rebuild for an existing fit (bridge
  # sampling, JAGS_formula_draws()) keeps the stored record
  formula <- R_coded(~ 0 + g + x)
  priors <- list(g = treatment, x = normal)
  without_record <- function(compiled){
    scale <- compiled$formula_scale
    spec <- attr(scale, "unscale_design", exact = TRUE)
    spec$no_intercept <- NULL
    attr(scale, "unscale_design") <- spec
    compiled$formula_scale <- scale
    compiled$formula_design$formula_scale <- scale
    compiled$formula_design$no_intercept <- NULL
    compiled
  }
  saved <- .tc_scaled_prior_fit(formula, priors, data, edit = without_record)
  expect_null(saved$design$no_intercept)
  induced(saved, levels, "saved without the record")
  expect_false(.bt_formula_rebuild_state(formula, saved$design, "test")$no_intercept)
  current <- .tc_scaled_prior_fit(formula, priors, data)
  expect_true(.bt_formula_rebuild_state(formula, current$design, "test")$no_intercept)
  declared <- list(g = independent, x = normal)
  for(case in list(
    list(formula = formula, priors = priors, legacy = FALSE, record = TRUE),
    list(formula = ~ 0 + g + x, priors = declared, legacy = FALSE, record = TRUE),
    # as BayesTools 0.5.0 saved independent `g` (its codes are those of the
    # formula with the intercept added, and the same level columns)
    list(formula = ~ 0 + g + x, priors = declared, legacy = TRUE, record = NULL)
  )){
    info <- paste(deparse(case$formula), if(case$legacy) "saved by 0.5.0")
    draws <- .tc_draws_fit(case$formula, case$priors, data, list(x = TRUE))
    if(case$legacy) draws <- .tc_legacy_state(draws)
    expect_identical(attr(draws, "formula_design")$mu$no_intercept, case$record, info = info)
    expect_identical(
      .bt_JAGS_bridge_formula_context(draws, list(mu = case$formula), list(mu = data),
        list(mu = case$priors), list(mu = list(x = TRUE)), NULL),
      .bt_JAGS_bridge_formula_context(draws, NULL, NULL, NULL, NULL, NULL), info = info)
    rebuilt <- JAGS_formula_draws(draws, case$formula, "mu", data, case$priors,
      formula_scale = list(x = TRUE))
    expect_identical(attr(rebuilt, "formula_design")$mu$no_intercept, case$record, info = info)
    expect_identical(attr(attr(rebuilt, "formula_scale")$mu, "unscale_design")$no_intercept, case$record,
      info = info)
  }

  # `~ 0 + g + g:x` codes `g` by level indicators in both terms: each slope's
  # shift goes to its level coefficient, as before
  for(coding in c("R", "declared")){
    priors <- if(coding == "R") list(g = treatment, "g:x" = treatment) else
      list(g = independent, "g:x" = independent)
    setup <- .tc_scaled_prior_fit(structure(~ 0 + g + g:x, coding = coding), priors, data)
    slopes <- paste0("mu_g__xXx__x[", 1:3, "]")
    original <- transform_scale_samples(setup$fit)
    expect_true(all(original[, "mu_intercept"] == 0), info = coding)
    expect_equal(original[, c(levels, slopes)],
      cbind(setup$B[, levels] - setup$B[, slopes] * m / s, setup$B[, slopes] / s),
      tolerance = 1e-12, ignore_attr = TRUE, info = coding)
  }

  # no unique answer: missing lower-order terms and over-parameterized designs
  for(case in list(
    list(formula = ~ g:x, reason = "original_scale_not_representable"),
    list(formula = ~ 0 + g:x, reason = "original_scale_not_representable"),
    list(formula = R_coded(~ g:h + g:x), reason = "original_scale_not_identified")
  )){
    setup <- .tc_scaled_prior_fit(case$formula,
      list("__default_continuous" = normal, "__default_factor" = treatment), data)
    refusal <- expect_error(transform_scale_samples(setup$fit), class = "BayesTools_formula_transform_unavailable")
    expect_identical(refusal$reason, case$reason, info = deparse(case$formula))
  }
})

test_that("multipliers of a formula without an intercept rescale the shifts of its own columns", {

  data <- .tc_data()
  m <- mean(data$x)
  s <- stats::sd(data$x)
  normal <- prior("normal", list(0, 1))
  multiplied <- function(prior, by){
    attr(prior, "multiply_by") <- by
    prior
  }
  levels <- paste0("mu_g[", 1:3, "]")
  # a prior-draw fit whose prior list adds the priors of the multipliers
  multiplier_fit <- function(formula, priors, multiplier_priors = list(), n = 6L, fit_data = data){
    compiled <- .tc_compile(formula, priors, fit_data, formula_scale = list(x = TRUE))
    prior_list <- c(compiled$prior_list, multiplier_priors)
    B <- .generate_prior_sample_matrix(prior_list, n, seed = 5)
    fit <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(B)), prior_list,
      list(mu = compiled$formula_design), list(mu = compiled$formula_scale))
    list(fit = fit, B = B, compiled = compiled, prior_list = prior_list)
  }
  # level contributions 2 g'_k and slope contribution 0.5 x': the raw level
  # coefficient absorbs the shift of the slope in its own units
  setup <- .tc_scaled_prior_fit(R_coded(~ 0 + g + x),
    list(g = multiplied(.tc_prior("treatment"), 2), x = multiplied(normal, 0.5)), data)
  B <- setup$B
  original <- transform_scale_samples(setup$fit)
  expect_true(all(original[, "mu_intercept"] == 0))
  expect_equal(original[, levels], B[, levels] - B[, "mu_x"] * m / s * 0.5 / 2, tolerance = 1e-12,
    ignore_attr = TRUE)
  predictor <- t(2 * original[, levels] %*% t(stats::model.matrix(~ 0 + g, data)) +
    0.5 * outer(original[, "mu_x"], data$x))
  expect_lt(max(abs(predictor - unclass(JAGS_evaluate_formula(setup$fit, parameter = "mu")))), 1e-12)
  # a multiplier parameter shared by the levels and the slope cancels, also
  # where it is zero on some draws: the levels hold the shift on every draw
  setup <- multiplier_fit(R_coded(~ 0 + g + x), list(g = multiplied(.tc_prior("treatment"), "k"),
    x = multiplied(normal, "k")), list(k = prior("bernoulli", list(0.5))), n = 20L)
  B <- setup$B
  expect_setequal(B[, "k"], 0:1)
  original <- transform_scale_samples(setup$fit)
  expect_true(all(original[, "mu_intercept"] == 0))
  expect_equal(original[, levels], B[, levels] - B[, "mu_x"] * m / s, tolerance = 1e-12,
    ignore_attr = TRUE)
  predictor <- t(B[, "k"] * (original[, levels] %*% t(stats::model.matrix(~ 0 + g, data)) +
    outer(original[, "mu_x"], data$x)))
  expect_lt(max(abs(predictor - unclass(JAGS_evaluate_formula(setup$fit, parameter = "mu")))), 1e-12)

  # A level coefficient whose multiplier is zero, or a parameter that can be
  # zero on some draws, cannot hold the shift: every draw reports the induced
  # intercept, as for a formula with an intercept, and the fitted predictor is
  # reproduced with it (the levels enter with their multiplier)
  cases <- list(
    zero         = list(by = 0),
    fixed_zero   = list(by = "k", k = prior("point", list(0))),
    switch       = list(by = "k", k = prior("bernoulli", list(0.5))),
    positive     = list(by = "k", k = prior("normal", list(1, 0.1), list(0, Inf)))
  )
  for(name in names(cases)){
    case <- cases[[name]]
    setup <- multiplier_fit(R_coded(~ 0 + g + x), list(g = multiplied(.tc_prior("treatment"), case$by), x = normal),
      if(!is.null(case$k)) list(k = case$k), n = 20L)
    B <- setup$B
    level_multiplier <- if(is.character(case$by)) B[, case$by] else rep(case$by, nrow(B))
    if(name == "switch") expect_setequal(level_multiplier, 0:1)
    original <- transform_scale_samples(setup$fit)
    expect_equal(original[, "mu_intercept"], -B[, "mu_x"] * m / s, tolerance = 1e-12, ignore_attr = TRUE,
      info = name)
    expect_identical(original[, levels], B[, levels], info = name)
    expect_equal(original[, "mu_x"], B[, "mu_x"] / s, tolerance = 1e-12, ignore_attr = TRUE, info = name)
    predictor <- t(level_multiplier * original[, levels] %*% t(stats::model.matrix(~ 0 + g, data)) +
      original[, "mu_intercept"] + outer(original[, "mu_x"], data$x))
    expect_lt(max(abs(predictor - unclass(JAGS_evaluate_formula(setup$fit, parameter = "mu")))), 1e-12,
      label = name)
    # the tables, the mixed posteriors and the prior laws read the same map:
    # the induced intercept -b m / s ~ N(0, (m / s)^2), and the levels keep
    # their fitted prior
    transform <- JAGS_formula_coefficient_transform(setup$fit, "mu")
    expect_identical(transform$targets$structural_status[transform$targets$target == "mu_intercept"],
      "dependent", info = name)
    density <- JAGS_formula_prior_density(setup$fit, "mu", target = "mu_intercept")
    expect_equal(prior_density_ordinate(density, 0.1)$log_density,
      stats::dnorm(0.1, sd = abs(m) / s, log = TRUE), tolerance = 1e-12, info = name)
    test <- as.data.frame(hypothesis_BF(setup$fit, "intercept = 0.1", transform_scaled = TRUE, seed = 1,
      include_densities = TRUE, density_method = "normal"))
    expect_equal(test$prior_density, stats::dnorm(0.1, sd = abs(m) / s), tolerance = 1e-12, info = name)
    density <- JAGS_formula_prior_density(setup$fit, "mu", target = "mu_g[2]")
    expect_equal(prior_density_ordinate(density, 0.1)$log_density, stats::dnorm(0.1, log = TRUE),
      tolerance = 1e-12, info = name)
    mixed <- as_mixed_posteriors(setup$fit, c("mu_intercept", "mu_g", "mu_x"), transform_scaled = TRUE)
    expect_equal(as.numeric(mixed$mu_intercept), unname(original[, "mu_intercept"]), tolerance = 1e-14,
      info = name)
    estimates <- runjags_estimates_table(setup$fit, transform_scaled = TRUE)
    expect_equal(estimates["(mu) intercept", "Mean"], mean(original[, "mu_intercept"]), tolerance = 1e-12,
      info = name)
  }
  # a prior-density context built from the compiled formula and the prior of
  # the multiplier picks the map of the fit
  setup <- multiplier_fit(R_coded(~ 0 + g + x), list(g = multiplied(.tc_prior("treatment"), "k"), x = normal),
    list(k = prior("point", list(2))))
  context <- .prior_density_context(setup$prior_list, names(setup$compiled$prior_list),
    list(mu = setup$compiled$formula_scale))
  fitted_basis <- JAGS_formula_coefficient_transform(setup$fit, "mu")$basis_matrix
  expect_identical(context$transforms$mu$descriptor$basis_matrix[rownames(fitted_basis), colnames(fitted_basis)],
    fitted_basis)
  expect_identical(transform_scale_samples(setup$fit)[, "mu_intercept"], rep(0, nrow(setup$B)))

  # The map is chosen from the declarations before any ratio is evaluated. In
  # `~ 0 + g + h + x + h:x`, `h` cannot hold the shift of `h:x` (its
  # multiplier is a parameter), so the induced intercept applies to every
  # draw, as without the record, although the shift of `x` would overflow in
  # the levels of `g` with the tiny multiplier (m / s > 200) in the own map.
  # The fitted predictor is reproduced, for either order of the terms
  shifted <- data
  shifted$x <- shifted$x + 200
  r <- mean(shifted$x) / stats::sd(shifted$x)
  expect_gt(r * 1e307, .Machine$double.xmax)
  own <- c(levels, "mu_h[1]", "mu_h[2]", "mu_x", "mu_h__xXx__x[1]", "mu_h__xXx__x[2]")
  raw_design <- stats::model.matrix(~ 0 + g + h + x + h:x, shifted)
  tiny <- list(g = multiplied(.tc_prior("independent"), 1e-307), x = normal, "h:x" = .tc_prior("treatment"))
  for(formula in list(~ 0 + g + h + x + h:x, ~ 0 + h + g + x + h:x)){
    info <- deparse(formula)
    setup <- multiplier_fit(formula, c(tiny, list(h = multiplied(.tc_prior("treatment"), "k"))),
      list(k = prior("normal", list(1, 0.1), list(0, Inf))), n = 20L, fit_data = shifted)
    B <- setup$B
    scale <- setup$compiled$formula_scale
    spec <- attr(scale, "unscale_design", exact = TRUE)
    coefficients <- .bt_formula_unscale_coefficient_names(spec, "mu")
    expect_true(spec$no_intercept, info = info)
    expect_setequal(coefficients, c("mu_intercept", own))
    original <- transform_scale_samples(setup$fit)
    spec$no_intercept <- NULL
    attr(scale, "unscale_design") <- spec
    earlier <- .bt_apply_formula_coefficient_transform(B, .bt_formula_coefficient_transform(coefficients, scale, "mu"))
    expect_identical(original[, coefficients], earlier[, coefficients], info = info)
    expect_gt(max(abs(original[, "mu_intercept"])), 1)
    by <- matrix(1, nrow(B), length(own), dimnames = list(NULL, own))
    by[, levels] <- 1e-307
    by[, c("mu_h[1]", "mu_h[2]")] <- B[, "k"]
    predictor <- t(original[, "mu_intercept"] + (by * original[, own]) %*% t(raw_design))
    expect_lt(max(abs(predictor - unclass(JAGS_evaluate_formula(setup$fit, parameter = "mu")))), 1e-10,
      label = info)
  }
  # with `h` unmultiplied, the own map is chosen and its overflowing ratio
  # keeps the typed refusal
  setup <- multiplier_fit(~ 0 + g + h + x + h:x, c(tiny, list(h = .tc_prior("treatment"))), fit_data = shifted)
  refusal <- expect_error(transform_scale_samples(setup$fit), class = "BayesTools_formula_transform_unavailable")
  expect_identical(refusal$reason, "nonfinite_transform")

  # where the formula with an intercept has no map (`~ 0 + g * x` is not
  # identified with it), the levels keep the shifts and a zero level
  # multiplier refuses
  setup <- multiplier_fit(R_coded(~ 0 + g * x), list(g = multiplied(.tc_prior("treatment"), 0), x = normal,
    "g:x" = .tc_prior("treatment")))
  refusal <- expect_error(transform_scale_samples(setup$fit), class = "BayesTools_formula_transform_unavailable")
  expect_identical(refusal$reason, "zero_multiplier_denominator")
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

# JAGS_formula() with the notices it signalled (field 'notices').
.tc_compile_notices <- function(formula, prior_list, data = .tc_data()){

  notices <- list()
  compiled <- withCallingHandlers(
    JAGS_formula(formula, "mu", data, prior_list),
    BayesTools_formula_reference_zero = function(condition){
      notices[[length(notices) + 1L]] <<- condition
      invokeRestart("muffleMessage")
    }
  )
  list(compiled = compiled, notices = notices)
}

test_that("a point prior at zero on a factor term is the prior_factor() zero spike in the term's coding", {

  data <- .tc_data()
  normal <- prior("normal", list(0, 1))
  zeros <- list(spike = prior("spike", list(0)), point = prior("point", list(0)), none = prior_none())
  # each case: the formula, its zero term, the priors of the other terms for
  # the contrast of the factor's other terms, and the contrast of the
  # equivalent spike (the one explicit spike that leaves the contrasts and
  # codes unchanged, or the one that describes the term's codes among
  # several): that of the factors without a declaration of their own
  # (treatment when nothing declares one; 'h' in `~ g + g:h`), the centered
  # contrast of a term whose factors differ, and independent for `g:x` of
  # R-coded `~ g + g:x`, which codes 'g' by level indicators
  cases <- list(
    main_alone   = list(~ g + x, "g", function(contrast) list(x = normal), function(contrast, coding) "treatment"),
    main         = list(~ g + x + g:x, "g", function(contrast) list(x = normal, "g:x" = .tc_prior(contrast)),
                        function(contrast, coding) contrast),
    slope        = list(~ g + x + g:x, "g:x", function(contrast) list(x = normal, g = .tc_prior(contrast)),
                        function(contrast, coding) contrast),
    slope_only   = list(~ g + g:x, "g:x", function(contrast) list(g = .tc_prior(contrast)),
                        function(contrast, coding) if(coding == "R") "independent" else contrast),
    slope_alone  = list(~ g:x, "g:x", function(contrast) list(), function(contrast, coding) "treatment"),
    interaction  = list(~ g + h + g:h, "g:h", function(contrast) list(g = .tc_prior(contrast), h = .tc_prior(contrast)),
                        function(contrast, coding) contrast),
    partial      = list(~ g + g:h, "g:h", function(contrast) list(g = .tc_prior(contrast)),
                        function(contrast, coding) "treatment"),
    mixed        = list(~ g + h + g:h, "g:h", function(contrast) list(g = .tc_prior("treatment"), h = .tc_prior(contrast)),
                        function(contrast, coding) if(contrast == "independent") "treatment" else contrast)
  )

  problems <- expectation_problems(for(coding in c("declared", "R")){
    for(case_name in names(cases)){
      case <- cases[[case_name]]
      formula <- if(coding == "R") R_coded(case[[1L]]) else case[[1L]]
      for(contrast in .tc_contrasts){
        expected <- case[[4L]](contrast, coding)
        priors <- c(list(intercept = normal), case[[3L]](contrast))
        reference <- .tc_compile_notices(formula, c(priors, stats::setNames(
          list(prior_factor("spike", list(0), contrast = expected)), case[[2L]])), data)
        for(spelling in names(zeros)){
          info <- paste(coding, case_name, contrast, spelling)
          plain <- .tc_compile_notices(formula, c(priors, stats::setNames(list(zeros[[spelling]]), case[[2L]])), data)
          # design columns, prior metadata, and syntax: the whole compiled formula
          expect_identical(plain$compiled, reference$compiled, info = info)
          expect_identical(plain$notices, reference$notices, info = info)
          notice_terms <- unlist(lapply(plain$notices, `[[`, "terms"))
          expect_false(case[[2L]] %in% notice_terms, info = info)
          zero_prior <- plain$compiled$prior_list[[paste0("mu_", gsub(":", "__xXx__", case[[2L]], fixed = TRUE))]]
          expect_true(inherits(zero_prior, paste0("prior.", expected)) && is.prior.point(zero_prior), info = info)
        }
      }
    }
  })
  expect_identical(problems, character())

  # the other terms keep their contrast: the zero main effect of a factor
  # whose slope is mean-difference coded leaves the slope's columns
  slope <- .tc_compile(~ g + x + g:x, list(intercept = normal, x = normal, g = prior_none(),
                                          "g:x" = .tc_prior("meandif")), data)
  expect_equal(.tc_values(.tc_term(slope$formula_design, "g:x")),
               .tc_term_columns(data, c("g", "x"), c(g = "meandif")), tolerance = 0)
  expect_identical(attr(slope$prior_list$mu_g, "factor_contrasts"), c(g = "contr.meandif"))

  # data that carry another contrast: nothing declares one, so treatment
  carried <- data
  stats::contrasts(carried$g) <- "contr.sum"
  zero_only <- .tc_compile(~ g + x, list(intercept = normal, x = normal, g = prior_none()), carried)
  expect_identical(zero_only, .tc_compile(~ g + x, list(intercept = normal, x = normal,
    g = prior_factor("spike", list(0), contrast = "treatment")), carried))
})

test_that("a zero factor point keeps its model weight; other scalar priors on factor terms stay refused", {

  data <- .tc_data()
  normal <- prior("normal", list(0, 1))
  base <- list(intercept = normal, x = normal)

  # the model weight of prior_none() (as on continuous terms)
  weighted <- .tc_compile(~ g + x, c(base, list(g = prior_none(prior_weights = 2))), data)
  expect_identical(weighted, .tc_compile(~ g + x, c(base, list(
    g = prior_factor("spike", list(0), contrast = "treatment", prior_weights = 2))), data))
  expect_identical(BayesTools:::.prior_model_weight(weighted$prior_list$mu_g), 2)
  # next to a factor prior in a model-averaged (mixture) prior, as before
  slab <- prior_factor("normal", list(0, 1), contrast = "treatment")
  expect_identical(
    .tc_compile(~ g + x, c(base, list(g = prior_mixture(list(prior_none(prior_weights = 2), slab)))), data),
    .tc_compile(~ g + x, c(base, list(g = prior_mixture(list(
      prior_factor("spike", list(0), contrast = "treatment", prior_weights = 2), slab)))), data)
  )

  released <- "Unsupported prior distribution defined for 'g:x' factor variable. See '?prior_factor' for details."
  expect_error(
    .tc_compile(~ g + x + g:x, c(base, list(g = .tc_prior("meandif"), "g:x" = prior("spike", list(1)))), data),
    paste0(released, " A point prior on a factor term is accepted at zero (or as prior_none()), ",
      "which fixes every coefficient of the term at zero in any coding, or as a ",
      "prior_factor() point prior, whose value is defined in its contrast."),
    fixed = TRUE
  )
  # other scalar priors, also mixtures of scalar priors, keep the released refusal
  scalar_priors <- list(
    normal = normal,
    spike_and_slab = prior_spike_and_slab(normal),
    zero_mixture = prior_mixture(list(prior("spike", list(0)), prior_none()), is_null = c(TRUE, FALSE))
  )
  for(name in names(scalar_priors)){
    refusal <- expect_error(.tc_compile(~ g + x + g:x, c(base, list(g = .tc_prior("meandif"),
      "g:x" = scalar_priors[[name]])), data))
    expect_identical(conditionMessage(refusal), released, info = name)
  }

  # no prior_factor() point has an ordered coding
  ordered <- prior_ordered(prior("normal", list(0, 1), list(0, Inf)))
  refusal <- expect_error(.tc_compile(~ g + x + g:x, c(base, list(g = ordered, "g:x" = prior_none())), data),
    class = "BayesTools_ordered_unavailable")
  expect_identical(conditionMessage(refusal), paste0(
    "A point prior at zero on the factor term 'g:x' is unavailable: its factor 'g' has the ordered ",
    "contrast of its other terms, which no prior_factor() point prior expresses. Use ",
    "prior_ordered(prior(\"spike\", list(0)), contrast = \"cumulative\") for the term instead."
  ))
  remedy <- .tc_compile(~ g + x + g:x, c(base, list(g = ordered,
    "g:x" = prior_ordered(prior("spike", list(0)), contrast = "cumulative"))), data)
  expect_true(is.prior.ordered(remedy$prior_list$mu_g__xXx__x))
})

test_that("a zero factor point takes no part in the coding: its columns are the products of its term's codes", {

  data <- expand.grid(g = factor(c("a", "b", "c")), h = factor(c("u", "v", "w")),
                      k = factor(c("p", "q", "r")), l = factor(c("s", "t", "y")), KEEP.OUT.ATTRS = FALSE)
  data$x <- seq(-1.2, 1.4, length.out = nrow(data))
  normal <- prior("normal", list(0, 1))
  zeros <- list(spike = prior("spike", list(0)), point = prior("point", list(0)), none = prior_none())
  compile <- function(formula, priors) .tc_compile(formula, c(list(intercept = normal), priors), data)
  # the other terms compile as without the zero term (declared coding: their
  # codes do not depend on the formula's other terms)
  same_other_terms <- function(with_zero, without_zero, labels, info){
    for(label in labels){
      expect_identical(.tc_term(with_zero$formula_design, label), .tc_term(without_zero$formula_design, label),
                       info = paste(info, label))
      key <- paste0("mu_", gsub(":", "__xXx__", label, fixed = TRUE))
      expect_identical(attr(with_zero$prior_list[[key]], "factor_contrasts"),
                       attr(without_zero$prior_list[[key]], "factor_contrasts"), info = paste(info, label))
    }
  }

  # `g:h` inherits independent coding of 'h' from `h:k` and the mean-difference
  # coding of 'g': 2 x 3 columns (an independent spike would code 'g' by
  # level indicators too)
  priors <- list(g = .tc_prior("meandif"), "h:k" = .tc_prior("independent"))
  without_zero <- compile(~ g + h:k, priors)
  for(spelling in names(zeros)){
    inherited <- compile(~ g + h:k + g:h, c(priors, list("g:h" = zeros[[spelling]])))
    expect_equal(.tc_values(.tc_term(inherited$formula_design, "g:h")),
                 .tc_term_columns(data, c("g", "h"), c(g = "meandif", h = "independent")),
                 tolerance = 0, info = spelling)
    expect_identical(attr(inherited$prior_list$mu_g__xXx__h, "factor_contrasts"),
                     c(g = "contr.meandif", h = "contr.independent"), info = spelling)
    expect_true(is.prior.point(inherited$prior_list$mu_g__xXx__h), info = spelling)
    same_other_terms(inherited, without_zero, c("g", "h:k"), spelling)
  }

  # a zero main effect leaves an active regularized interaction as it was
  ridge <- list("g:k" = prior_factor("mnormal", list(0, 1), contrast = "meandif"),
    shrink = prior_regularized("ridge", scale = 1, terms = "g:h", contrast = "independent"))
  without_zero <- compile(~ g:k + g:h, ridge)
  for(spelling in names(zeros)){
    regularized <- compile(~ g + g:k + g:h, c(ridge, list(g = zeros[[spelling]])))
    same_other_terms(regularized, without_zero, c("g:k", "g:h"), spelling)
    expect_identical(attr(regularized$prior_list$mu_g__xXx__h, "factor_contrasts"),
                     c(g = "contr.independent", h = "contr.independent"), info = spelling)
  }

  # factors of other contrasts: orthonormal 'g' (from `g:k`) and
  # mean-difference 'h' (from `h:l`) give `g:h` 2 x 2 columns, which no
  # explicit prior_factor() spike reproduces
  priors <- list("g:k" = .tc_prior("orthonormal"), "h:l" = .tc_prior("meandif"))
  without_zero <- compile(~ g:k + h:l, priors)
  for(spelling in names(zeros)){
    mixed <- compile(~ g:k + h:l + g:h, c(priors, list("g:h" = zeros[[spelling]])))
    expect_equal(.tc_values(.tc_term(mixed$formula_design, "g:h")),
                 .tc_term_columns(data, c("g", "h"), c(g = "orthonormal", h = "meandif")),
                 tolerance = 0, info = spelling)
    expect_identical(attr(mixed$prior_list$mu_g__xXx__h, "factor_contrasts"),
                     c(g = "contr.orthonormal", h = "contr.meandif"), info = spelling)
    same_other_terms(mixed, without_zero, c("g:k", "h:l"), spelling)
  }
  # the treatment, mean-difference, and orthonormal spikes conflict with the
  # contrast of 'g' or 'h'; the independent spike has 3 x 3 columns
  explicit <- function(contrast){
    compile(~ g:k + h:l + g:h, c(priors, list("g:h" = prior_factor("spike", list(0), contrast = contrast))))
  }
  conflict <- function(factor_name){
    paste0(
      "Factor predictor '", factor_name, "' has conflicting contrast priors across formula terms. ",
      "Use one contrast for the terms of '", factor_name, "', prior_factor(contrast = \"independent\") ",
      "for a term that should have one coefficient per level of '", factor_name, "', or R's coding via ",
      "attr(formula, \"coding\") <- \"R\"."
    )
  }
  conflicting_factor <- c(treatment = "g", meandif = "g", orthonormal = "h")
  for(contrast in names(conflicting_factor)){
    expect_error(explicit(contrast), conflict(conflicting_factor[[contrast]]), fixed = TRUE, info = contrast)
  }
  independent <- explicit("independent")
  expect_equal(.tc_values(.tc_term(independent$formula_design, "g:h")),
               .tc_term_columns(data, c("g", "h"), c(g = "independent", h = "independent")), tolerance = 0)
  expect_identical(ncol(.tc_term(independent$formula_design, "g:h")), 9L)

  # an ordered main effect: R-coded `g:x` without `x` codes 'g' by level
  # indicators, which the independent spike describes
  ordered <- prior_ordered(prior("normal", list(0, 1), list(0, Inf)))
  reference <- compile(R_coded(~ g + g:x), list(g = ordered, "g:x" = prior_factor("spike", list(0), contrast = "independent")))
  expect_identical(ncol(.tc_term(reference$formula_design, "g:x")), 3L)
  for(spelling in names(zeros)){
    expect_identical(compile(R_coded(~ g + g:x), list(g = ordered, "g:x" = zeros[[spelling]])), reference,
                     info = spelling)
  }
  # declared coding codes 'g' of `g:x` by its ordered contrast: refused with a
  # remedy that compiles (the ordered spike is refused on `g:x` without `x`,
  # as in BayesTools 0.5.0)
  refusal <- expect_error(compile(~ g + g:x, list(g = ordered, "g:x" = prior_none())),
                          class = "BayesTools_ordered_unavailable")
  expect_identical(conditionMessage(refusal), paste0(
    "A point prior at zero on the factor term 'g:x' is unavailable: its factor 'g' has the ordered ",
    "contrast of its other terms, which no prior_factor() point prior expresses. Use ",
    "prior_factor(\"spike\", list(0), contrast = \"independent\"), which has one coefficient per level, ",
    "each fixed at zero, for the term instead."
  ))
  expect_error(compile(~ g + g:x, list(g = ordered, "g:x" = prior_ordered(prior("spike", list(0)), contrast = "cumulative"))),
               class = "BayesTools_ordered_unavailable")
  remedy <- compile(~ g + g:x, list(g = ordered, "g:x" = prior_factor("spike", list(0), contrast = "independent")))
  expect_identical(ncol(.tc_term(remedy$formula_design, "g:x")), 3L)
})

test_that("zero factor points on every fixed term of a factor leave its random-block coding as without them", {

  data <- expand.grid(g = factor(c("a", "b", "c")), h = factor(c("d", "e", "f")), x = seq_len(4L),
                      KEEP.OUT.ATTRS = FALSE)
  stats::contrasts(data$g) <- "contr.orthonormal"
  normal <- prior("normal", list(0, 1))
  rnd <- prior_random(sd = prior("normal", list(0, 1), list(0, Inf)))
  zeros <- list(spike = prior("spike", list(0)), point = prior("point", list(0)), none = prior_none())
  block <- function(formula, priors){
    compiled <- .tc_compile(formula, c(list(intercept = normal), priors), data, prior_random = rnd)
    compiled$formula_design$random_effects[[1L]]
  }
  slopes <- function(contrast) .tc_values(cbind(1, .tc_term_columns(data, "g", c(g = contrast))))

  for(coding in c("declared", "R")){
    code <- function(formula) if(identical(coding, "R")) R_coded(formula) else formula
    # without fixed terms, the block codes 'g' by the contrast it was supplied with
    random_only <- block(code(~ (1 + g || h)), list())
    expect_identical(random_only$raw_column_names, c("(Intercept)", "g1", "g2"), info = coding)
    expect_equal(.tc_values(random_only$model_matrix), slopes("orthonormal"), tolerance = 0, info = coding)
    # zero fixed terms (treatment-coded in the fixed design) do not change it
    for(spelling in names(zeros)){
      info <- paste(coding, spelling)
      for(priors in list(list(g = zeros[[spelling]]), list(g = zeros[[spelling]], "g:x" = zeros[[spelling]]))){
        formula <- if(length(priors) == 1L) ~ g + (1 + g || h) else ~ g + g:x + (1 + g || h)
        with_zero <- block(code(formula), priors)
        expect_identical(with_zero$raw_column_names, random_only$raw_column_names, info = info)
        expect_identical(with_zero$model_matrix, random_only$model_matrix, info = info)
        expect_identical(with_zero$contrasts, random_only$contrasts, info = info)
      }
    }
    # an explicit prior_factor() zero spike declares its contrast, which the
    # block takes, as in BayesTools 0.5.0
    for(contrast in c("treatment", "meandif")){
      explicit <- block(code(~ g + (1 + g || h)), list(g = prior_factor("spike", list(0), contrast = contrast)))
      expect_identical(explicit$raw_column_names,
                       if(contrast == "treatment") c("(Intercept)", "gb", "gc") else c("(Intercept)", "g1", "g2"),
                       info = paste(coding, contrast))
      expect_equal(.tc_values(explicit$model_matrix), slopes(contrast), tolerance = 0, info = paste(coding, contrast))
    }
  }

  # a factor supplied without contrasts is treatment coded in the blocks either
  # way: a plain zero compiles as the treatment spike
  uncoded <- data
  attr(uncoded$g, "contrasts") <- NULL
  treatment_spike <- .tc_compile(~ g + (1 + g || h), list(intercept = normal,
    g = prior_factor("spike", list(0), contrast = "treatment")), uncoded, prior_random = rnd)
  expect_identical(treatment_spike$formula_design$random_effects[[1L]]$raw_column_names, c("(Intercept)", "gb", "gc"))
  for(spelling in names(zeros)){
    expect_identical(.tc_compile(~ g + (1 + g || h), list(intercept = normal, g = zeros[[spelling]]), uncoded,
                                 prior_random = rnd), treatment_spike, info = spelling)
  }
})

test_that("summaries and labels of a zero factor point match its prior_factor() spike", {

  data <- .tc_data()
  normal <- prior("normal", list(0, 1))
  priors <- list(intercept = normal, x = normal, "g:x" = .tc_prior("meandif"))
  plain <- .tc_prior_fit(.tc_compile(~ g + x + g:x, c(priors, list(g = prior_none())), data), 200L)$fit
  spike <- .tc_prior_fit(.tc_compile(~ g + x + g:x, c(priors,
    list(g = prior_factor("spike", list(0), contrast = "meandif"))), data), 200L)$fit
  for(transform_factors in c(FALSE, TRUE)){
    for(remove_spike_0 in c(FALSE, TRUE)){
      expect_identical(
        runjags_estimates_table(plain, transform_factors = transform_factors, remove_spike_0 = remove_spike_0),
        runjags_estimates_table(spike, transform_factors = transform_factors, remove_spike_0 = remove_spike_0)
      )
    }
  }
  expect_identical(parameter_catalog(plain), parameter_catalog(spike))
})

test_that("a plain zero prior is accepted as a component of a factor mixture and takes the term's coding", {

  # RoBMA passes plain zero nulls (prior("point", list(0)), prior_none()) next
  # to a factor alternative; the zero component takes the coding of its term
  # and leaves the coding of the other terms unchanged.
  data <- .tc_data()
  normal <- prior("normal", list(0, 1))
  nulls <- list(point = prior("point", list(0)), none = prior_none())

  for(contrast in .tc_contrasts){
    alternative <- .tc_prior(contrast)
    explicit <- prior_mixture(list(prior_factor("spike", list(0), contrast = contrast), alternative))

    for(null in names(nulls)){
      mixture <- prior_mixture(list(nulls[[null]], alternative))
      expect_true(is.prior.mixture(mixture), info = paste(contrast, null))
      expect_length(mixture, 2L)

      cases <- list(
        list(formula = ~ g,       term = "g",   others = character(),
             priors = list(intercept = normal, g = mixture)),
        list(formula = ~ g + g:x, term = "g:x", others = "g",
             priors = list(intercept = normal, g = alternative, "g:x" = mixture)),
        list(formula = ~ g * x,   term = "g:x", others = c("g", "x"),
             priors = list(intercept = normal, g = alternative, x = normal, "g:x" = mixture))
      )
      for(case in cases){
        info <- paste(contrast, null, deparse(case$formula))
        compiled <- .tc_compile(case$formula, case$priors, data)
        design <- compiled$formula_design

        # the term has the columns of its declared coding
        expect_equal(
          .tc_values(.tc_term(design, case$term)),
          .tc_term_columns(data, strsplit(case$term, ":", fixed = TRUE)[[1L]], c(g = contrast)),
          tolerance = 1e-14, info = info
        )

        # the whole design, and the priors of the other terms, are those of the
        # alternative alone on the term
        reference_priors <- case$priors
        reference_priors[[case$term]] <- alternative
        reference <- .tc_compile(case$formula, reference_priors, data)
        expect_identical(design$model_matrix, reference$formula_design$model_matrix, info = info)
        expect_identical(compiled$data, reference$data, info = info)
        for(other in case$others){
          expect_identical(
            compiled$prior_list[[paste0("mu_", other)]],
            reference$prior_list[[paste0("mu_", other)]],
            info = paste(info, other)
          )
        }

        # both components are bound as factor priors with the term's coding;
        # the zero component is a point at zero
        bound <- compiled$prior_list[[paste0("mu_", gsub(":", "__xXx__", case$term, fixed = TRUE))]]
        expect_true(is.prior.mixture(bound), info = info)
        zero <- which(vapply(bound, is.prior.point, logical(1)))
        expect_length(zero, 1L)
        expect_true(is.prior.factor(bound[[zero]]), info = info)
        expect_identical(bound[[zero]]$parameters$location, 0, info = info)
        expect_identical(.tc_metadata(bound[[zero]]), .tc_metadata(bound[[-zero]]), info = info)
        expect_identical(
          .tc_metadata(bound[[-zero]]),
          .tc_metadata(reference$prior_list[[paste0("mu_", gsub(":", "__xXx__", case$term, fixed = TRUE))]]),
          info = info
        )

        # and the compile is that of the explicit prior_factor() zero spike
        explicit_priors <- case$priors
        explicit_priors[[case$term]] <- explicit
        expect_identical(compiled, .tc_compile(case$formula, explicit_priors, data), info = info)
      }
    }
  }
})

test_that("JAGS_formula_draws() compares the standardization of a date by its numbers", {

  # a Date or POSIXct predictor rebuilt from its numeric values is the same
  # standardized predictor; other values are refused
  priors <- list(intercept = prior("normal", list(0, 1)), x = prior("normal", list(0, 1)))
  for(x in list(as.Date("2020-01-01") + 0:5, as.POSIXct("2020-01-01", tz = "UTC") + 0:5)){
    numeric_rows <- data.frame(x = as.numeric(x))
    draws <- .generate_prior_sample_matrix(.tc_compile(~ x, priors, numeric_rows)$prior_list, 4L, seed = 1)
    dated <- JAGS_formula_draws(draws, ~ x, "mu", data.frame(x = x), priors, formula_scale = TRUE)
    rebuilt <- JAGS_formula_draws(dated, ~ x, "mu", numeric_rows, priors, formula_scale = TRUE)
    direct <- JAGS_formula_draws(draws, ~ x, "mu", numeric_rows, priors, formula_scale = TRUE)
    evaluate <- function(draws) JAGS_evaluate_formula(draws, parameter = "mu", data = numeric_rows)
    expect_lt(max(abs(evaluate(rebuilt) - evaluate(direct))), 1e-10)
    expect_error(JAGS_formula_draws(dated, ~ x, "mu", transform(numeric_rows, x = x + 1), priors, formula_scale = TRUE),
                 class = "BayesTools_refit_required")
  }
})
