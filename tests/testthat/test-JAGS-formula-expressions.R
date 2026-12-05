skip_if_not_test_profile("unit")

# ============================================================================ #
# TEST FILE: JAGS Formula - Formula expressions
# ============================================================================ #
#
# PURPOSE:
#   Expression terms in formulas: structural parsing, array and paired expressions,
#   offsets, and replay of sampled indexed parameters.
# ============================================================================ #

test_that("formula expression terms are parsed structurally", {
  expect_equal(.extract_expressions(~ expression(log(x))), list("log(x)"))
  expect_equal(.extract_expressions(y ~ z + expression(log(x)) + expression(exp(b))), list("log(x)", "exp(b)"))
  expect_equal(.remove_expressions(y ~ expression(log(x))), formula(y ~ 1), ignore_formula_env = TRUE)
  expect_equal(.remove_expressions(~ z + expression(log(x))), formula(~ z), ignore_formula_env = TRUE)

  expression_result <- JAGS_formula(
    y ~ expression(sqrt(abs(log(x[i]))) + exp(0)),
    "mu",
    data.frame(x = c(1, 2, 3)),
    list(intercept = prior("normal", list(0, 1)))
  )
  expect_equal(
    expression_result$formula_design$transformed_terms,
    list("sqrt(abs(log(x[i]))) + exp(0)")
  )

  expect_error(
    JAGS_formula(
      ~ expression(step(x[i])),
      "mu",
      data.frame(x = c(-1, 1)),
      list(intercept = prior("normal", list(0, 1)))
    ),
    "is not replayable: unsupported call 'step'",
    fixed = TRUE
  )
  parameter_expression <- JAGS_formula(
    ~ expression(theta),
    "mu",
    data.frame(x = c(-1, 1)),
    list(intercept = prior("normal", list(0, 1)))
  )
  expect_identical(
    parameter_expression$formula_design$expression_specs[[1L]]$unresolved_dependencies,
    "theta"
  )
  expect_error(
    BayesTools:::.bt_formula_expression_finalize_design(
      design = parameter_expression$formula_design,
      formula_data = data.frame(x = c(-1, 1)),
      model_data = list(),
      parameter_names = character(),
      forbidden_parameters = "mu",
      context = "Test expression"
    ),
    "unknown replay dependency 'theta'",
    fixed = TRUE
  )
  expect_error(
    BayesTools:::.bt_formula_expression_specs(
      "theta[i, 1]",
      parameter_names = "theta"
    ),
    "sampled parameter 'theta' must use exactly one index",
    fixed = TRUE
  )
  expect_error(
    JAGS_formula(
      ~ expression(log(i)),
      "mu",
      data.frame(i = c(1, 2)),
      list(intercept = prior("normal", list(0, 1)))
    ),
    "cannot contain a column named 'i'",
    fixed = TRUE
  )

  expect_error(
    JAGS_formula(
      ~ x - expression(z[i]),
      "mu",
      data.frame(x = c(1, 2, 3), z = c(3, 2, 1)),
      list(
        intercept = prior("normal", list(0, 1)),
        x = prior("normal", list(0, 1))
      )
    ),
    "expression() terms must be additive formula terms",
    fixed = TRUE
  )
  expect_error(
    JAGS_formula(
      ~ expression(a[i]) - expression(b[i]),
      "mu",
      data.frame(a = c(1, 2, 3), b = c(3, 2, 1)),
      list(intercept = prior("normal", list(0, 1)))
    ),
    "expression() terms must be additive formula terms",
    fixed = TRUE
  )
})

test_that("integer literals of formula expressions and expression priors fit as JAGS numbers", {

  skip_if_not_installed("rjags")
  data <- data.frame(z = c(1, 2, 3))
  fit <- JAGS_fit(
    "model{ for(i in 1:N_mu){ y[i] ~ dnorm(mu[i], 1) }\n y0 ~ dnorm(beta, 1) }",
    data = list(y = c(0.1, 0.4, 0.2), y0 = 0.3),
    prior_list = list(tau = prior("normal", list(0, 1), list(0, Inf)),
                      beta = prior("normal", list(mean = 0, sd = expression(2L * tau)))),
    formula_list = list(mu = ~ 1 + expression(2L * z[i])), formula_data_list = list(mu = data),
    formula_prior_list = list(mu = list(intercept = prior("normal", list(0, 1)))),
    chains = 1, adapt = 100, burnin = 100, sample = 100, seed = 1, silent = TRUE)
  expect_false(inherits(fit, "error"))
  expect_match(attr(fit, "model_syntax"), "mu_intercept + 2 * z[i]", fixed = TRUE)
  intercept <- as.matrix(coda::as.mcmc.list(fit))[, "mu_intercept"]
  mu <- unname(JAGS_evaluate_formula(fit, parameter = "mu"))
  expect_equal(mu, outer(2 * data$z, rep(1, length(intercept))) + rep(intercept, each = nrow(data)))
})

# A fit saved before the constants of expression() terms were written exactly
# was fitted with the constants that deparse() wrote (15 significant digits),
# and stores that text without a record of the rendering: supplying its
# original formula again matches it and evaluates the stored term, as the fit
# did. A fit of this version records the exact rendering, and only its exact
# text matches.
test_that("the original formula of a fit whose expression constants deparse() rounded evaluates the stored terms", {

  skip_if_not_installed("rjags")
  x <- seq(0.1, 0.9, length.out = 12L)
  data <- data.frame(x = x)
  y <- 0.8 - x + cos(seq_along(x))
  # the term as deparse() wrote it, and the original (the difference of the
  # two constants is one unit in the 16th digit, amplified by 1e16)
  rounded  <- ~ 1 + expression(1e+16 * (0.123456789012346 - 0.123456789012346) * x[i])
  original <- ~ 1 + expression(1e16 * (0.12345678901234566 - 0.123456789012346) * x[i])
  changed  <- ~ 1 + expression(0.5 * x[i])
  priors <- list(intercept = prior("normal", list(0, 1)))
  fresh <- JAGS_fit("model{ for(i in 1:N_mu){ y[i] ~ dnorm(mu[i], 1) } }", data = list(y = y),
    formula_list = list(mu = rounded), formula_data_list = list(mu = data),
    formula_prior_list = list(mu = priors),
    chains = 1, adapt = 100, burnin = 100, sample = 200, seed = 1, silent = TRUE)
  expect_identical(attr(fresh, "formula_design")$mu$transformed_terms,
                   list("1e+16 * (0.123456789012346 - 0.123456789012346) * x[i]"))
  expect_identical(attr(fresh, "formula_design")$mu$expression_rendering, "exact")
  # the fit as a fit of that time was: fitted with the rounded constants and
  # storing their text, without the record
  legacy <- fresh
  designs <- attr(legacy, "formula_design")
  designs$mu$expression_rendering <- NULL
  attr(legacy, "formula_design") <- designs

  evaluate <- function(formula = NULL, fit = legacy){
    JAGS_evaluate_formula(fit, formula = formula, data = data, parameter = "mu")
  }
  bridge <- function(formula = NULL, fit = legacy){
    suppressWarnings(do.call(JAGS_bridgesampling, c(list(fit,
      log_posterior = function(parameters, data) sum(stats::dnorm(data$y, parameters[["mu"]], 1, log = TRUE)),
      data = list(y = y), prior_list = list(), maxiter = 200, seed = 1),
      if(!is.null(formula)) list(formula_list = list(mu = formula), formula_data_list = list(mu = data),
                                 formula_prior_list = list(mu = priors)))))$logml
  }
  stored_prediction <- evaluate()
  stored_logml <- bridge()
  expect_true(is.finite(stored_logml))
  # the original formula is the fitted one: its term is evaluated as stored
  # (the exact constants would shift the predictions by up to 3)
  expect_identical(evaluate(original), stored_prediction)
  expect_identical(bridge(original), stored_logml)
  expect_identical(evaluate(rounded), stored_prediction)
  expect_identical(bridge(rounded), stored_logml)

  # another expression is evaluated as supplied and refused by bridge sampling
  expect_equal(evaluate(changed) - stored_prediction, outer(0.5 * x, rep(1, ncol(stored_prediction))),
               ignore_attr = TRUE)
  expect_error(bridge(changed), "literal expression() terms differ for parameter 'mu'", fixed = TRUE)
  # deparse() wrote the original term as the stored text; the formatter does not
  expect_identical(.extract_expressions(original, legacy = TRUE), .extract_expressions(rounded))
  expect_false(identical(.extract_expressions(original), .extract_expressions(rounded)))

  # the fit of this version used the exact constants of its formula: the
  # original formula is another expression, which the evaluator applies (a
  # shift of up to 3) and bridge sampling refuses
  expect_identical(evaluate(fit = fresh), stored_prediction)
  expect_identical(bridge(fit = fresh), stored_logml)
  shift <- 1e16 * (0.12345678901234566 - 0.123456789012346) * x
  expect_gt(max(abs(shift)), 2.9)
  expect_equal(evaluate(original, fit = fresh) - stored_prediction, outer(shift, rep(1, ncol(stored_prediction))),
               ignore_attr = TRUE)
  expect_error(bridge(original, fit = fresh), "literal expression() terms differ for parameter 'mu'", fixed = TRUE)
  expect_identical(evaluate(rounded, fit = fresh), stored_prediction)
  expect_identical(bridge(rounded, fit = fresh), stored_logml)

  # draws that carry the design of either fit match the supplied terms by the
  # same rule and keep the fitted term
  carrier <- function(fit, formula){
    draws <- as.matrix(coda::as.mcmc.list(fit))
    attr(draws, "formula_design") <- attr(fit, "formula_design")
    JAGS_formula_draws(draws, formula, "mu", data, priors)
  }
  from_carrier <- function(carrier) JAGS_evaluate_formula(carrier, data = data, parameter = "mu")
  legacy_carrier <- carrier(legacy, original)
  expect_identical(attr(legacy_carrier, "formula_design")$mu$transformed_terms,
                   attr(legacy, "formula_design")$mu$transformed_terms)
  expect_null(attr(legacy_carrier, "formula_design")$mu$expression_rendering)
  expect_identical(max(abs(from_carrier(legacy_carrier) - stored_prediction)), 0)
  expect_identical(max(abs(from_carrier(carrier(fresh, rounded)) - stored_prediction)), 0)
  # another formula than the fitted one is an input mismatch, refused with the
  # condition and wording of bridge sampling, not a fit to refit
  refusal <- function(fit, formula) tryCatch(carrier(fit, formula), error = identity)
  bridge_refusal <- tryCatch(bridge(original, fit = fresh), error = identity)
  for(refused in list(refusal(legacy, changed), refusal(fresh, original), refusal(fresh, changed))){
    expect_identical(class(refused), class(bridge_refusal))
    expect_false(inherits(refused, "BayesTools_refit_required"))
    expect_identical(
      conditionMessage(refused),
      sub("JAGS_bridgesampling()", "JAGS_formula_draws()", conditionMessage(bridge_refusal), fixed = TRUE)
    )
    expect_identical(
      conditionMessage(refused),
      paste0("JAGS_formula_draws() supplied formula-related inputs do not fully match the fitted ",
             "formula design. First mismatch: literal expression() terms differ for parameter 'mu'")
    )
  }
  expect_identical(class(bridge_refusal), c("simpleError", "error", "condition"))
})

# options(scipen) writes a constant as '1e-08' or '0.00000001', and deparse()
# as '0.123456789012346' or '1.23456789012346e-01': a supplied term is the
# fitted one when it has the same tokens with the same doubles as JAGS reads
# them, whatever options(scipen) and options(OutDec) at fitting and at replay,
# and the fitted text is evaluated; another double is another term.
test_that("expression terms match by the doubles of their constants whatever options(scipen) and options(OutDec)", {

  skip_if_not_installed("rjags")
  x <- seq(0.1, 0.9, length.out = 12L)
  data <- data.frame(x = x)
  y <- 0.8 - x + cos(seq_along(x))
  priors <- list(intercept = prior("normal", list(0, 1)))
  formula <- ~ 1 + expression(1e-8 * x[i]) + expression(0.12345678901234566 * x[i])
  # the second constant as deparse() wrote it (15 significant digits)
  rounded <- ~ 1 + expression(1e-8 * x[i]) + expression(0.123456789012346 * x[i])
  # a changed constant, and the next double after 1e-8
  changed <- ~ 1 + expression(2e-8 * x[i]) + expression(0.12345678901234566 * x[i])
  next_double <- ~ 1 + expression(1.0000000000000002e-8 * x[i]) + expression(0.12345678901234566 * x[i])
  expect_false(identical(1e-8, 1.0000000000000002e-8))
  fit_formula <- function(formula) JAGS_fit("model{ for(i in 1:N_mu){ y[i] ~ dnorm(mu[i], 1) } }",
    data = list(y = y), formula_list = list(mu = formula), formula_data_list = list(mu = data),
    formula_prior_list = list(mu = priors),
    chains = 1, adapt = 100, burnin = 100, sample = 200, seed = 1, silent = TRUE)
  fresh <- fit_formula(formula)
  # the saved fit of a version without the record of the rendering: fitted
  # with the deparse() constants and storing their text
  legacy <- fit_formula(rounded)
  designs <- attr(legacy, "formula_design")
  designs$mu$expression_rendering <- NULL
  attr(legacy, "formula_design") <- designs
  # a fit under options(scipen = 100) stores the other notation
  wide <- withr::with_options(list(scipen = 100), fit_formula(formula))
  expect_identical(attr(wide, "formula_design")$mu$transformed_terms[[1L]], "0.00000001 * x[i]")
  expect_identical(attr(fresh, "formula_design")$mu$transformed_terms[[1L]], "1e-08 * x[i]")
  expect_identical(attr(legacy, "formula_design")$mu$transformed_terms,
                   list("1e-08 * x[i]", "0.123456789012346 * x[i]"))

  evaluate <- function(fit, formula = NULL){
    JAGS_evaluate_formula(fit, formula = formula, data = data, parameter = "mu")
  }
  bridge <- function(fit, formula = NULL){
    suppressWarnings(do.call(JAGS_bridgesampling, c(list(fit,
      log_posterior = function(parameters, data) sum(stats::dnorm(data$y, parameters[["mu"]], 1, log = TRUE)),
      data = list(y = y), prior_list = list(), maxiter = 200, seed = 1),
      if(!is.null(formula)) list(formula_list = list(mu = formula), formula_data_list = list(mu = data),
                                 formula_prior_list = list(mu = priors)))))$logml
  }
  carrier <- function(fit, formula){
    draws <- as.matrix(coda::as.mcmc.list(fit))
    attr(draws, "formula_design") <- attr(fit, "formula_design")
    tryCatch(JAGS_formula_draws(draws, formula, "mu", data, priors), error = identity)
  }
  stored <- list(fresh = fresh, legacy = legacy, wide = wide)
  stored_prediction <- lapply(stored, evaluate)
  stored_logml <- lapply(stored, bridge)
  expect_true(all(is.finite(unlist(stored_logml))))

  settings <- list(list(scipen = 100, OutDec = "."), list(scipen = -9, OutDec = "."),
                   list(scipen = 100, OutDec = ","), list(scipen = -9, OutDec = ","),
                   list(scipen = 0, OutDec = "."))
  for(setting in settings){
    withr::local_options(setting)
    label <- paste(names(setting), unlist(setting), collapse = ", ")
    for(fit_name in names(stored)){
      fit <- stored[[fit_name]]
      fitted_terms <- attr(fit, "formula_design")$mu$transformed_terms
      # the formula the fit was fitted with
      expect_identical(
        .bt_formula_expression_fitted_terms(formula, attr(fit, "formula_design")$mu),
        fitted_terms, info = paste(fit_name, label))
      expect_identical(evaluate(fit, formula), stored_prediction[[fit_name]], info = paste(fit_name, label))
      expect_identical(bridge(fit, formula), stored_logml[[fit_name]], info = paste(fit_name, label))
      kept <- carrier(fit, formula)
      expect_s3_class(kept, "mcmc")
      expect_identical(attr(kept, "formula_design")$mu$transformed_terms, fitted_terms, info = paste(fit_name, label))
      expect_identical(evaluate(kept), stored_prediction[[fit_name]], info = paste(fit_name, label))
      # another constant
      refused <- list(carrier = carrier(fit, changed), bridge = tryCatch(bridge(fit, changed), error = identity))
      if(!identical(fit_name, "legacy")){
        # (deparse() writes the next double as the fitted text '1e-08')
        refused <- c(refused, list(next_carrier = carrier(fit, next_double),
                                   next_bridge = tryCatch(bridge(fit, next_double), error = identity)))
      }
      for(route in names(refused)){
        expect_s3_class(refused[[route]], "error")
        expect_false(inherits(refused[[route]], "BayesTools_refit_required"))
        expect_match(conditionMessage(refused[[route]]), "literal expression() terms differ for parameter 'mu'",
                     fixed = TRUE, info = paste(fit_name, route, label))
      }
    }
  }
})

# JAGS reads the numeric constants of a model with the C library's strtod(),
# which rounds correctly; R's parser does not round long digit strings
# correctly. Expression terms compare, and R evaluates, their constants as
# JAGS reads them (.JAGS_read_number()). The two tests below fit, replay
# (JAGS_formula_draws() on carried draws, and bridge sampling) and evaluate
# one-formula models of 'mu' with these tools.
jags_reading_replay_tools <- function(){
  x <- seq(0.1, 0.9, length.out = 12L)
  data <- data.frame(x = x)
  y <- 0.8 - x + cos(seq_along(x))
  priors <- list(intercept = prior("normal", list(0, 1)))
  list(
    x = x,
    fit = function(formula, syntax = "model{ for(i in 1:N_mu){ y[i] ~ dnorm(mu[i], 1) } }", ...){
      JAGS_fit(syntax, data = list(y = y), formula_list = list(mu = formula), formula_data_list = list(mu = data),
        formula_prior_list = list(mu = priors),
        chains = 1, adapt = 100, burnin = 100, sample = 200, seed = 1, silent = TRUE, ...)
    },
    evaluate = function(fit) JAGS_evaluate_formula(fit, data = data, parameter = "mu"),
    bridge = function(fit, formula){
      tryCatch(suppressWarnings(JAGS_bridgesampling(fit,
        log_posterior = function(parameters, data) sum(stats::dnorm(data$y, parameters[["mu"]], 1, log = TRUE)),
        data = list(y = y), prior_list = list(), maxiter = 200, seed = 1,
        formula_list = list(mu = formula), formula_data_list = list(mu = data),
        formula_prior_list = list(mu = priors)))$logml, error = identity)
    },
    carrier = function(fit, formula){
      draws <- as.matrix(coda::as.mcmc.list(fit))
      attr(draws, "formula_design") <- attr(fit, "formula_design")
      tryCatch(JAGS_formula_draws(draws, formula, "mu", data, priors), error = identity)
    }
  )
}

# Two texts JAGS reads as adjacent doubles are two terms: the amplified
# difference moves the term by about 1.
test_that("expression constants JAGS reads as adjacent doubles are different terms", {

  skip_if_not_installed("rjags")
  tools <- jags_reading_replay_tools()
  x <- tools$x
  evaluate <- tools$evaluate
  bridge <- tools$bridge
  carrier <- tools$carrier

  # two adjacent doubles, written with 15 and 16 significant digits
  x0 <- 0x1.1144f0697fffbp-1
  x1 <- 0x1.1144f0697fffcp-1
  expect_identical(.JAGS_prior_number(c(x0, x1)), c("0.533729088667314", "0.5337290886673141"))
  expect_identical(.JAGS_read_number(c("0.533729088667314", "0.5337290886673141")), c(x0, x1))
  expect_false(.bt_formula_expression_terms_equal("0.533729088667314 * x[i]", "0.5337290886673141 * x[i]"))
  original <- eval(bquote(~ 1 + expression(1e16 * (.(x0) - .(x0)) * x[i])))
  changed  <- eval(bquote(~ 1 + expression(1e16 * (.(x1) - .(x0)) * x[i])))
  monitored <- "model{ for(i in 1:N_mu){ y[i] ~ dnorm(mu[i], 1) } gap <- mu[N_mu] - mu_intercept }"
  original_fit <- tools$fit(original, monitored, add_parameters = "gap")
  changed_fit  <- tools$fit(changed, monitored, add_parameters = "gap")
  expect_identical(attr(changed_fit, "formula_design")$mu$transformed_terms,
                   list("1e+16 * (0.5337290886673141 - 0.533729088667314) * x[i]"))
  # JAGS evaluates the changed term to about 1 at the last row, and R evaluates
  # each fitted term as JAGS did
  expect_gt(min(as.matrix(coda::as.mcmc.list(changed_fit))[, "gap"]), 0.99)
  for(fit in list(original_fit, changed_fit)){
    draws <- as.matrix(coda::as.mcmc.list(fit))
    expect_equal(unname(evaluate(fit)[length(x), ] - draws[, "mu_intercept"]), unname(draws[, "gap"]),
                 tolerance = 1e-12)
  }
  expect_s3_class(carrier(original_fit, original), "mcmc")
  expect_true(is.finite(bridge(original_fit, original)))
  refused <- list(carrier(original_fit, changed), bridge(original_fit, changed),
                  carrier(changed_fit, original), bridge(changed_fit, original))
  for(refusal in refused){
    expect_s3_class(refusal, "error")
    expect_false(inherits(refusal, "BayesTools_refit_required"))
    expect_match(if(inherits(refusal, "error")) conditionMessage(refusal) else class(refusal)[[1L]],
                 "literal expression() terms differ for parameter 'mu'", fixed = TRUE)
  }
})

# The texts of one double under options(scipen = -9) and options(scipen = 100)
# are one term, which R evaluates with the double JAGS read.
test_that("expression constants JAGS reads as one double are one term whatever their notation", {

  skip_if_not_installed("rjags")
  tools <- jags_reading_replay_tools()
  evaluate <- tools$evaluate
  bridge <- tools$bridge
  carrier <- tools$carrier

  # one double, which R's parser reads from its 15-digit text as the double below
  value <- 0x1.7fb6fb043512fp+77
  expect_identical(.JAGS_read_number(c("2.26505219750106e+23", "226505219750106016784802")), c(value, value))
  expect_true(.bt_formula_expression_terms_equal("1e-23 * 2.26505219750106e+23 * x[i]",
                                                 "0.00000000000000000000001 * 226505219750106016784802 * x[i]"))
  # the double of the text '1e-23', which R's parser reads as a neighbouring
  # double where its long double is double (Apple silicon)
  small <- .JAGS_read_number("1e-23")
  # the digits of the fixed notation beyond the 17th differ between R's
  # Windows build and the C libraries that print the exact expansion
  fixed_texts <- paste0("0.00000000000000000000001 * ", c("226505219750106016784802", "226505219750106016776192"),
                        " * x[i]")
  formula <- eval(bquote(~ 1 + expression(.(small) * .(value) * x[i])))
  fit <- withr::with_options(list(scipen = -9), tools$fit(formula))
  expect_identical(attr(fit, "formula_design")$mu$transformed_terms, list("1e-23 * 2.26505219750106e+23 * x[i]"))
  expect_identical(attr(fit, "formula_design")$mu$expression_specs[[1L]]$parsed, bquote(.(small) * .(value) * x[i]))
  stored_prediction <- evaluate(fit)
  stored_logml <- bridge(fit, formula)
  expect_true(is.finite(stored_logml))
  for(scipen in c(-9, 100)){
    withr::with_options(list(scipen = scipen), {
      if(scipen < 0){
        expect_identical(.extract_expressions(formula)[[1L]], "1e-23 * 2.26505219750106e+23 * x[i]")
      }else{
        expect_true(.extract_expressions(formula)[[1L]] %in% fixed_texts, info = .extract_expressions(formula)[[1L]])
      }
      kept <- carrier(fit, formula)
      expect_s3_class(kept, "mcmc")
      if(inherits(kept, "mcmc")) expect_identical(evaluate(kept), stored_prediction)
      expect_identical(bridge(fit, formula), stored_logml)
    })
  }
  # a design saved before its specs carried the doubles JAGS read holds R's
  # parse of the fitted text, and is evaluated with JAGS's doubles as well
  saved <- fit
  designs <- attr(saved, "formula_design")
  designs$mu$expression_specs[[1L]]$parsed <- str2lang(designs$mu$expression_specs[[1L]]$label)
  attr(saved, "formula_design") <- designs
  expect_identical(evaluate(saved), stored_prediction)
  expect_identical(bridge(saved, formula), stored_logml)

  # a text that does not parse is only the same as an identical text
  expect_true(.bt_formula_expression_terms_equal("1 * (x[i]", "1 * (x[i]"))
  expect_false(.bt_formula_expression_terms_equal("1 * (x[i]", "1 * ( x[i]"))
})

test_that("JAGS_evaluate_formula includes literal expression contributions", {
  formula_result <- JAGS_formula(
    ~ x + expression(z[i]),
    "mu",
    data.frame(x = c(1, 2), z = c(10, 20)),
    list(
      intercept = prior("normal", list(0, 1)),
      x = prior("normal", list(0, 1))
    )
  )
  posterior <- coda::mcmc(matrix(
    c(1, 2),
    nrow = 1,
    dimnames = list(NULL, c("mu_intercept", "mu_x"))
  ))
  attr(posterior, "formula_design") <- list(mu = formula_result$formula_design)

  expect_equal(
    unname(drop(JAGS_evaluate_formula(posterior, formula = NULL, parameter = "mu"))),
    c(1 + 2 * 1 + 10, 1 + 2 * 2 + 20)
  )
  expect_equal(
    unname(drop(JAGS_evaluate_formula(
      posterior,
      ~ x + expression(z[i]),
      "mu",
      data.frame(x = 3, z = 30),
      formula_result$prior_list
    ))),
    1 + 2 * 3 + 30
  )
  expect_equal(
    unname(JAGS_evaluate_formula(
      posterior,
      ~ x,
      "mu",
      data.frame(x = 3),
      formula_result$prior_list
    )),
    matrix(7, nrow = 1)
  )
})

test_that("formula array expressions pair coordinates pointwise", {
  X <- matrix(1:6, nrow = 3L)
  column <- c(1, 2, 1)
  evaluate <- function(formula, model_data){
    draws <- JAGS_formula_draws(
      matrix(0, 2, 1, dimnames = list(NULL, "mu_intercept")),
      formula, "mu", data.frame(dummy = 1:3),
      list(intercept = prior("point", list(0))),
      model_data = model_data
    )
    unname(JAGS_evaluate_formula(draws, parameter = "mu"))
  }
  expect_equal(
    evaluate(~ 1 + expression(X[i, column[i]]), list(X = X, column = column)),
    matrix(c(1, 5, 3), 3, 2)
  )
  expect_equal(evaluate(~ 1 + expression(X[i, 2]), list(X = X)),
               matrix(c(4, 5, 6), 3, 2))
  expect_equal(
    evaluate(~ 1 + expression(X[2, column[i]]), list(X = X, column = column)),
    matrix(c(2, 5, 2), 3, 2)
  )
  expect_equal(evaluate(~ 1 + expression(X[2, 2]), list(X = X)),
               matrix(5, 3, 2))
  expect_equal(
    evaluate(~ 1 + expression(2 * X[i, column[i]] + column[i] - 1),
             list(X = X, column = column)),
    matrix(c(2, 11, 6), 3, 2)
  )
  expect_equal(
    evaluate(~ 1 + expression(X[i, column[i]]),
             list(X = X, column = rep(TRUE, 3))),
    matrix(c(1, 2, 3), 3, 2)
  )
  expect_equal(evaluate(~ 1 + expression(column[i]), list(column = column)),
               matrix(column, 3, 2))

  A <- array(seq_len(12), dim = c(3L, 2L, 2L))
  layer <- c(2L, 1L, 2L)
  expected <- vapply(seq_len(3L), function(row){
    A[row, column[row], layer[row]]
  }, numeric(1))
  expect_equal(
    evaluate(~ 1 + expression(A[i, column[i], layer[i]]),
             list(A = A, column = column, layer = layer)),
    matrix(expected, 3, 2)
  )
})

test_that("paired array expressions use explicit prediction and model row order", {
  formula <- ~ 1 + expression(X[i, column[i]])
  X <- matrix(1:6, nrow = 3L)
  column <- c(1L, 2L, 1L)
  samples <- matrix(0, 2, 1, dimnames = list(NULL, "mu_intercept"))
  priors <- list(intercept = prior("point", list(0)))
  draws <- JAGS_formula_draws(samples, formula, "mu", data.frame(dummy = 1:3),
    priors, model_data = list(X = X, column = column))
  rows <- c(3L, 1L, 3L, 2L)
  prediction_data <- data.frame(dummy = seq_along(rows),
    X = I(X[rows, , drop = FALSE]), column = column[rows])
  expected <- matrix(c(3, 1, 3, 5), 4, 2)
  expect_equal(
    unname(JAGS_evaluate_formula(draws, parameter = "mu", data = prediction_data)),
    expected
  )
  reordered <- JAGS_formula_draws(
    samples, formula, "mu", data.frame(dummy = seq_along(rows)), priors,
    model_data = list(X = X[rows, , drop = FALSE], column = column[rows])
  )
  expect_equal(unname(JAGS_evaluate_formula(reordered, parameter = "mu")), expected)
})

test_that("paired array expressions refuse invalid coordinates and geometry", {
  X <- matrix(1:6, nrow = 3L)
  invalid <- c("X[i, 0]", "X[i, -1]", "X[i, 1.5]", "X[i, 1 / 0]",
               "X[i, 0 / 0]", "X[i, 3]", "X[4, 1]")
  for(expression in invalid){
    expect_error(
      BayesTools:::.bt_formula_expression_row_values(
        expressions = list(expression), data = list(X = X), n_rows = 3L,
        context = "Test formula expression"),
      paste0("Test formula expression '", expression,
             "' could not be evaluated: Indexed expression coordinates must be finite positive integers within their array dimensions."),
      fixed = TRUE
    )
  }
  expect_error(
    BayesTools:::.bt_formula_expression_row_values(
      expressions = list("X[i, column[i - 1]]"),
      data = list(X = X, column = c(1L, 2L, 1L)), n_rows = 3L),
    "indices must have length 1 or a common nonzero length.", fixed = TRUE
  )
  expect_error(
    BayesTools:::.bt_formula_expression_row_values(
      expressions = list("X[i, 1]"), data = list(X = 1:3), n_rows = 3L),
    "must supply one index for every array dimension.", fixed = TRUE
  )
  expect_error(
    BayesTools:::.bt_formula_expression_row_values(
      expressions = list("X[i, 1]"),
      data = list(X = array(1:12, c(3L, 2L, 2L))), n_rows = 3L),
    "must supply one index for every array dimension.", fixed = TRUE
  )
  expect_error(
    BayesTools:::.bt_formula_expression_row_values(
      expressions = list("X[i, i[0]]"), data = list(X = X), n_rows = 3L),
    "indices must have length 1 or a common nonzero length.", fixed = TRUE
  )
  expect_error(
    BayesTools:::.bt_formula_expression_eval(
      list(label = "X[i, ]", parsed = quote(X[i, ])), data = list(X = X),
      n_rows = 3L, context = "Test formula expression"),
    "Test formula expression 'X[i, ]' could not be evaluated:", fixed = TRUE
  )
})

test_that("formula design reconstruction includes expression offsets for marglik", {
  formula_result <- JAGS_formula(
    ~ x + expression(z[i]),
    "mu",
    data.frame(x = c(1, 2), z = c(10, 20)),
    list(
      intercept = prior("normal", list(0, 1)),
      x = prior("normal", list(0, 1))
    )
  )
  samples <- list(
    mu_intercept = 1,
    mu_x = 2
  )
  reconstructed <- bayestools_marglik_parameters_formula_design(
    samples = samples,
    design = formula_result$formula_design,
    formula_prior_list = formula_result$prior_list,
    prior_list_parameters = list(),
    log_intercept = FALSE
  )
  expect_equal(unname(reconstructed), c(1 + 2 * 1 + 10, 1 + 2 * 2 + 20))

  bridge_plan <- BayesTools:::.bt_dnode_linear_predictor_fixed_plan(
    design = formula_result$formula_design,
    formula_prior_list = formula_result$prior_list,
    log_intercept = FALSE
  )
  expect_equal(
    unname(bridge_plan$value(samples = samples, prior_list_parameters = list())),
    c(1 + 2 * 1 + 10, 1 + 2 * 2 + 20)
  )
})

test_that("formula expression helpers reject non-finite or wrong-length results", {
  expect_error(
    suppressWarnings(BayesTools:::.bt_formula_expression_row_values(
      expressions = list("log(-1)"),
      data = data.frame(x = 1),
      n_rows = 1L
    )),
    "non-finite"
  )
  expect_error(
    BayesTools:::.bt_formula_expression_row_values(
      expressions = list("x"),
      data = data.frame(x = c(1, 2)),
      n_rows = 1L
    ),
    "must be scalar or have 1 rows"
  )
  expect_error(
    BayesTools:::.bt_formula_expression_row_values(
      expressions = list("system('echo unsafe')"),
      data = data.frame(x = 1),
      n_rows = 1L
    ),
    "is not replayable: unsupported call 'system'",
    fixed = TRUE
  )
})

test_that("formula expressions replay sampled indexed parameters", {
  data <- data.frame(
    x = c(1, 2, 3),
    mapping = c(1L, 2L, 1L)
  )
  formula_result <- JAGS_formula(
    ~ x + expression(theta[mapping[i]]),
    "mu",
    data,
    list(
      intercept = prior("normal", list(0, 1)),
      x = prior("normal", list(0, 1))
    )
  )
  formula_result$formula_design <-
    BayesTools:::.bt_formula_expression_finalize_design(
      design = formula_result$formula_design,
      formula_data = data,
      model_data = list(),
      parameter_names = "theta",
      forbidden_parameters = "mu",
      context = "Test expression"
    )
  expect_identical(
    formula_result$formula_design$expression_specs[[1L]]$data_dependencies,
    "mapping"
  )
  expect_identical(
    formula_result$formula_design$expression_specs[[1L]]$parameter_dependencies,
    "theta"
  )
  expect_equal(formula_result$data$mapping, data$mapping)

  posterior <- coda::mcmc(matrix(
    c(
      1, 2, 10, 20,
      -1, 0.5, 30, 40
    ),
    nrow = 2,
    byrow = TRUE,
    dimnames = list(
      NULL,
      c("mu_intercept", "mu_x", "theta[1]", "theta[2]")
    )
  ))
  attr(posterior, "formula_design") <- list(
    mu = formula_result$formula_design
  )
  prediction <- JAGS_evaluate_formula(
    posterior,
    formula = NULL,
    parameter = "mu"
  )
  expect_equal(
    unname(prediction),
    matrix(
      c(13, 25, 17, 29.5, 40, 30.5),
      nrow = 3,
      ncol = 2
    )
  )
  new_prediction <- JAGS_evaluate_formula(
    posterior,
    formula = ~ x + expression(theta[mapping[i]]),
    parameter = "mu",
    data = data.frame(x = c(4, 5), mapping = c(2L, 1L)),
    prior_list = formula_result$prior_list
  )
  expect_equal(
    unname(new_prediction),
    matrix(c(29, 21, 41, 31.5), nrow = 2, ncol = 2)
  )
  expect_error(
    JAGS_evaluate_formula(
      posterior,
      formula = ~ x + expression(theta[mapping[i]]),
      parameter = "mu",
      data = data.frame(x = c(4, 5)),
      prior_list = formula_result$prior_list
    ),
    "unknown replay dependency 'mapping'",
    fixed = TRUE
  )

  reconstructed <- bayestools_marglik_parameters_formula_design(
    samples = list(
      mu_intercept = 1,
      mu_x = 2,
      `theta[1]` = 10,
      `theta[2]` = 20
    ),
    design = formula_result$formula_design,
    formula_prior_list = formula_result$prior_list,
    prior_list_parameters = list(theta = c(10, 20)),
    log_intercept = FALSE
  )
  expect_equal(unname(reconstructed), c(13, 25, 17))

  bridge_plan <- BayesTools:::.bt_dnode_linear_predictor_fixed_plan(
    design = formula_result$formula_design,
    formula_prior_list = formula_result$prior_list,
    log_intercept = FALSE
  )
  expect_equal(
    unname(bridge_plan$value(
      samples = list(
        mu_intercept = 1,
        mu_x = 2,
        `theta[1]` = 10,
        `theta[2]` = 20
      ),
      prior_list_parameters = list(theta = c(10, 20))
    )),
    c(13, 25, 17)
  )
  expect_error(
    bridge_plan$value(
      samples = list(mu_intercept = 1, mu_x = 2),
      prior_list_parameters = list()
    ),
    "cannot reconstruct expression parameter 'theta'",
    fixed = TRUE
  )

  sparse_specs <- BayesTools:::.bt_formula_expression_specs(
    "theta[2]",
    parameter_names = "theta"
  )
  expect_equal(
    BayesTools:::.bt_formula_expression_contribution_matrix(
      expressions = sparse_specs,
      data = list(),
      n_rows = 3L,
      n_draws = 2L,
      samples = matrix(
        c(10, 20),
        ncol = 1L,
        dimnames = list(NULL, "theta[2]")
      )
    ),
    matrix(c(10, 10, 10, 20, 20, 20), nrow = 3L)
  )
  expect_error(
    BayesTools:::.bt_formula_expression_contribution_matrix(
      expressions = BayesTools:::.bt_formula_expression_specs(
        "theta[1]",
        parameter_names = "theta"
      ),
      data = list(),
      n_rows = 1L,
      n_draws = 1L,
      samples = matrix(
        20,
        ncol = 1L,
        dimnames = list(NULL, "theta[2]")
      )
    ),
    "produced non-finite values",
    fixed = TRUE
  )
})

test_that("sampled parameter expressions coexist with random-effect syntax", {
  sd_prior <- prior(
    "normal",
    list(0, 1),
    truncation = list(lower = 0, upper = Inf)
  )
  formula_result <- JAGS_formula(
    ~ expression(theta[mapping[i]]) + diag(1 | id),
    "mu",
    data.frame(
      mapping = c(1L, 2L, 1L),
      id = factor(c("a", "a", "b"))
    ),
    list(intercept = prior("normal", list(0, 1))),
    prior_random = prior_random(
      id = random_block(sd = sd_prior)
    )
  )
  expect_length(formula_result$formula_design$random_effects, 1L)
  expect_identical(
    formula_result$formula_design$expression_specs[[1L]]$unresolved_dependencies,
    "theta"
  )
  expect_match(
    formula_result$formula_syntax,
    "theta[mapping[i]]",
    fixed = TRUE
  )
})
