skip_if_not_test_profile("unit")

# Design-based dilution of the inclusion gates of R-squared budgets
# (R/priors-R2-dilution.R): the configuration table against the independent
# reference of helper-R2-dilution.R (residual Gram determinant ratios via
# lm.fit and pivoted QR, not the package's tree reduction and SVD route) and
# against frozen exact rational references at large n, the sampler
# constants and the law of the generated model, the starting configurations
# of the chains, the reserved names of the constants, the prior laws and
# draws, the diagnostics, and the unchanged undiluted path.

.dil_bind <- function(formula, data, budget, priors = list(intercept = prior("normal", list(0, 1))),
                      formula_scale = NULL){
  JAGS_formula(formula, "mu", data, c(priors, list(R2 = budget)), formula_scale = formula_scale)
}
.dil_budget <- function(inclusion = prior("spike", list(0.5)), dilution = 1, total = prior("beta", list(1.5, 2)),
                        terms = NULL, allocation = R2_dirichlet(), ...){
  prior_R2(terms = terms, total = total, allocation = allocation, inclusion = inclusion,
           model = R2_model(sigma = 1, ...), dilution = dilution)
}
.dil_spike <- function(p = 0.5, slab = prior("beta", list(1.5, 2))){
  prior_spike_and_slab(slab, prior_inclusion = prior("spike", list(p)))
}
.dil_table <- function(output) output$prior_list$mu_R2$gates$dilution
# the model matrix and the column blocks of the formula terms, coded by the
# default contrasts of stats::model.matrix() (D does not depend on the coding)
.dil_design <- function(formula, data){
  X <- stats::model.matrix(formula, data)
  assign <- attr(X, "assign")
  labels <- attr(stats::terms(formula), "term.labels")
  list(X = X, intercept = which(assign == 0L),
       columns = lapply(stats::setNames(seq_along(labels), labels), function(i) which(assign == i)))
}
.dil_max_abs <- function(a, b) max(abs(a - b))
# the components and normalized weights of a mixture law
.dil_components <- function(law){
  components <- if(is.prior.mixture(law)) lapply(seq_along(law), function(i) law[[i]]) else list(law)
  weights <- vapply(components, function(component) component$prior_weights, numeric(1))
  list(components = components, weights = weights / sum(weights))
}
.dil_mixture_cdf <- function(law, q){
  parts <- .dil_components(law)
  sum(parts$weights * vapply(parts$components, mcdf, numeric(1), q = q))
}
.dil_beta_mixture_mean <- function(law){
  parts <- .dil_components(law)
  sum(parts$weights * vapply(parts$components, function(component){
    component$parameters$alpha / (component$parameters$alpha + component$parameters$beta)
  }, numeric(1)))
}

test_that("D is the determinant of the selected residual blocks: correlated predictors, factors, interactions", {

  # two scalar predictors and a free intercept: D = 1 - r^2
  d <- R2_oracle_pair(60, 0.6, seed = 11)
  table <- .dil_table(.dil_bind(~ x1 + x2, d, .dil_budget()))
  expect_identical(table$log_D[1:3], c(0, 0, 0))
  expect_lt(abs(exp(table$log_D[[4L]]) - (1 - 0.6^2)), 1e-12)
  design <- .dil_design(~ x1 + x2, d)
  reference <- R2_oracle_law(design$X, design$columns, design$intercept, omega = 1, pi = c(0.5, 0.5))
  expect_lt(.dil_max_abs(exp(table$log_slab), reference$slab), 1e-12)
  expect_identical(table$gated, c("x1", "x2"))

  # three predictors with per-term probabilities (a Beta prior is its mean)
  set.seed(12)
  d$x3 <- 0.5 * d$x1 - 0.3 * d$x2 + stats::rnorm(60)
  output <- .dil_bind(~ x1 + x2 + x3, d, .dil_budget(dilution = 2,
    inclusion = list(x1 = prior("spike", list(0.3)), x2 = prior("beta", list(2, 2)), x3 = prior("spike", list(0.7)))))
  design <- .dil_design(~ x1 + x2 + x3, d)
  reference <- R2_oracle_law(design$X, design$columns, design$intercept, omega = 2, pi = c(0.3, 0.5, 0.7))
  table <- .dil_table(output)
  expect_lt(.dil_max_abs(table$log_D, log(reference$D)), 1e-10)
  expect_lt(.dil_max_abs(exp(table$log_slab), reference$slab), 1e-12)

  # a four-level factor and a covariate: the same law under every contrast
  set.seed(13)
  f <- factor(sample(c("a", "b", "c", "d"), 80, replace = TRUE))
  d <- data.frame(f = f, x = as.numeric(f) + stats::rnorm(80))
  design <- .dil_design(~ f + x, d)
  reference <- R2_oracle_law(design$X, design$columns, design$intercept, omega = 2, pi = c(0.3, 0.3))
  slabs <- lapply(c("orthonormal", "meandif", "treatment"), function(contrast){
    exp(.dil_table(.dil_bind(~ f + x, d, .dil_budget(prior("spike", list(0.3)), dilution = 2,
                                                     contrast = contrast)))$log_slab)
  })
  expect_lt(max(vapply(slabs, .dil_max_abs, numeric(1), b = reference$slab)), 1e-12)
  table <- .dil_table(.dil_bind(~ f + x, d, .dil_budget(prior("spike", list(0.3)), dilution = 2)))
  expect_identical(table$geometry$blocks$rank, c(3, 1))

  # an interaction: the compiled model-matrix column of x:z is its own block
  set.seed(14)
  d <- data.frame(x = stats::rnorm(50, 1), z = stats::rnorm(50, -0.5))
  d$z <- d$z + 0.4 * d$x
  table <- .dil_table(.dil_bind(~ x + z + x:z, d, .dil_budget()))
  design <- .dil_design(~ x + z + x:z, d)
  expect_identical(table$geometry$blocks$term, c("x", "z", "x:z"))
  expect_lt(.dil_max_abs(design$X[, design$columns[["x:z"]]], d$x * d$z), 1e-12)
  reference <- R2_oracle_law(design$X, design$columns, design$intercept, omega = 1, pi = rep(0.5, 3))
  expect_lt(.dil_max_abs(exp(table$log_slab), reference$slab), 1e-12)

  # a factor-by-covariate interaction: its block is the span of its fitted
  # columns, which follow the factor contrast of R2_model() (treatment here,
  # as the default coding of stats::model.matrix())
  set.seed(15)
  f <- factor(sample(c("a", "b", "c"), 70, replace = TRUE))
  d <- data.frame(f = f, x = stats::rnorm(70) + (f == "b"))
  table <- .dil_table(.dil_bind(~ f * x, d, .dil_budget(contrast = "treatment")))
  design <- .dil_design(~ f * x, d)
  expect_identical(table$geometry$blocks$term, c("f", "x", "f:x"))
  expect_identical(table$geometry$blocks$rank, c(2, 1, 2))
  reference <- R2_oracle_law(design$X, design$columns, design$intercept, omega = 1, pi = rep(0.5, 3))
  expect_lt(.dil_max_abs(table$log_D, log(reference$D)), 1e-10)
  expect_lt(.dil_max_abs(exp(table$log_slab), reference$slab), 1e-12)
})

test_that("mutually orthogonal blocks keep the undiluted law", {

  d <- R2_oracle_pair(60, 0, seed = 21)
  for(inclusion in list(prior("spike", list(0.3)), prior("beta", list(2, 3)))){
    diluted <- .dil_bind(~ x1 + x2, d, .dil_budget(inclusion, dilution = 3, total = .dil_spike(0.4)))$prior_list$mu_R2
    plain <- .dil_bind(~ x1 + x2, d, .dil_budget(inclusion, dilution = 0, total = .dil_spike(0.4)))$prior_list$mu_R2
    grid <- as.matrix(expand.grid(c(FALSE, TRUE), c(FALSE, TRUE)))
    expect_lt(.dil_max_abs(.bt_R2_gate_configuration_probability(diluted$gates, grid),
                           .bt_R2_gate_configuration_probability(plain$gates, grid)), 1e-14)
    expect_lt(.dil_max_abs(.bt_R2_gate_marginals(diluted$gates, diluted$terms)$open,
                           .bt_R2_gate_marginals(plain$gates, plain$terms)$open), 1e-14)
  }
})

test_that("the compulsory design: covariates, ungated terms, intercepts and point priors", {

  set.seed(31)
  d <- R2_oracle_pair(70, 0.5, seed = 31, means = c(1, 2))
  d$c <- 0.6 * d$x1 + stats::rnorm(70)
  d$w <- 0.7 * d$x2 + stats::rnorm(70)

  # a covariate with its own prior is projected out
  table <- .dil_table(.dil_bind(~ x1 + x2 + c, d, .dil_budget(terms = c("x1", "x2")),
                                priors = list(intercept = prior("normal", list(0, 1)), c = prior("normal", list(0, 1)))))
  design <- .dil_design(~ x1 + x2 + c, d)
  reference <- R2_oracle_law(design$X, design$columns[1:2], c(design$intercept, design$columns$c), omega = 1, pi = c(0.5, 0.5))
  expect_lt(.dil_max_abs(exp(table$log_slab), reference$slab), 1e-12)
  expect_identical(table$geometry$compulsory_terms, "c")
  expect_true(table$geometry$intercept)

  # an ungated term of a budget without a spike is projected out
  table <- .dil_table(.dil_bind(~ x1 + x2 + c, d, .dil_budget(list(x1 = prior("spike", list(0.5)), x2 = prior("spike", list(0.5))))))
  expect_lt(.dil_max_abs(exp(table$log_slab), reference$slab), 1e-12)
  expect_identical(table$geometry$compulsory_terms, "c")

  # a known nonzero point coefficient contributes no direction (an offset)
  table <- .dil_table(.dil_bind(~ x1 + x2 + w, d, .dil_budget(terms = c("x1", "x2")),
                                priors = list(intercept = prior("normal", list(0, 1)), w = prior("spike", list(0.3)))))
  design <- .dil_design(~ x1 + x2 + w, d)
  reference <- R2_oracle_law(design$X, design$columns[1:2], design$intercept, omega = 1, pi = c(0.5, 0.5))
  projected <- R2_oracle_law(design$X, design$columns[1:2], c(design$intercept, design$columns$w), omega = 1, pi = c(0.5, 0.5))
  expect_lt(.dil_max_abs(exp(table$log_slab), reference$slab), 1e-12)
  expect_gt(.dil_max_abs(reference$slab, projected$slab), 1e-3)

  # without a free intercept the geometry is uncentered: '0 +' and a point intercept
  design <- .dil_design(~ x1 + x2, d)
  uncentered <- R2_oracle_law(design$X, design$columns, integer(), omega = 1, pi = c(0.5, 0.5))
  centered <- R2_oracle_law(design$X, design$columns, design$intercept, omega = 1, pi = c(0.5, 0.5))
  expect_gt(.dil_max_abs(uncentered$slab, centered$slab), 1e-3)
  no_intercept <- .dil_table(.dil_bind(~ 0 + x1 + x2, d, .dil_budget(), priors = list()))
  point <- .dil_table(.dil_bind(~ x1 + x2, d, .dil_budget(), priors = list(intercept = prior("spike", list(0.5)))))
  expect_lt(.dil_max_abs(exp(no_intercept$log_slab), uncentered$slab), 1e-12)
  expect_lt(.dil_max_abs(exp(point$log_slab), uncentered$slab), 1e-12)
  expect_false(point$geometry$intercept)
  # a spike-and-slab intercept is uncertain in every configuration
  spiked <- .dil_table(.dil_bind(~ x1 + x2, d, .dil_budget(),
    priors = list(intercept = prior_spike_and_slab(prior("normal", list(0, 1))))))
  expect_lt(.dil_max_abs(exp(spiked$log_slab), centered$slab), 1e-12)

  # formula_scale changes nothing with a free intercept
  scaled <- .dil_table(.dil_bind(~ x1 + x2, d, .dil_budget(), formula_scale = TRUE))
  expect_lt(.dil_max_abs(exp(scaled$log_slab), centered$slab), 1e-12)
})

test_that("a point coefficient's multiplier written as a number is that number, and a constant expression its constant", {

  d <- R2_oracle_pair(70, 0.5, seed = 31, means = c(1, 2))
  d$w <- 0.7 * d$x2 + stats::rnorm(70)
  bind <- function(multiplier){
    coefficient <- prior("spike", list(1))
    attr(coefficient, "multiply_by") <- multiplier
    .dil_bind(~ x1 + x2 + w, d, .dil_budget(terms = c("x1", "x2")),
              priors = list(intercept = prior("normal", list(0, 1)), w = coefficient))
  }
  # the text of a number gives the dilution probabilities of the number (a
  # known offset, or a closed term), and the compiled prior holds the number
  for(case in list(list(2, "2"), list(0, " 0 "), list(-1.5, "-1.5e0"))){
    number <- bind(case[[1L]])
    text <- bind(case[[2L]])
    expect_identical(.dil_table(text), .dil_table(number), info = case[[2L]])
    expect_identical(.dil_table(text)$geometry$compulsory_terms, character(), info = case[[2L]])
    expect_identical(attr(text$prior_list$mu_w, "multiply_by"), case[[1L]], info = case[[2L]])
    expect_identical(text$formula_syntax, number$formula_syntax, info = case[[2L]])
  }
  # JAGS_formula() alone does not know the law of a node its formula does not
  # declare (the role of a term with such a multiplier is decided by
  # JAGS_fit(): the next blocks)
  expect_error(bind("2 * sigma"), paste0(
    "Dilution of the R-squared budget 'R2' needs to know whether the term 'w' can be exactly zero, but its ",
    "multiplier '2 * sigma' ('multiply_by') is an expression of 'sigma', which is not declared by this formula, ",
    "and JAGS_formula() alone does not know the model data and priors of the fit. Give the multiplier as one ",
    "number, as a parameter with a declared prior, or as model data of JAGS_fit(); or set 'dilution' = 0."),
    fixed = TRUE, class = "BayesTools_R2_unavailable")
  # an expression of numbers is the constant the model computes: a known
  # offset, or a closed term when it is exactly zero (be444773 refused them as
  # expressions without a model parameter)
  without_record <- function(table) table[setdiff(names(table), "multipliers")]
  for(case in list(list("1 + 1", 2, "constant"), list("1 - 1", 0, "zero"), list("exp(0)", 1, "constant"))){
    expression <- .dil_table(bind(case[[1L]]))
    expect_identical(without_record(expression), without_record(.dil_table(bind(case[[2L]]))), info = case[[1L]])
    expect_identical(expression$multipliers, stats::setNames(list(list(law = case[[3L]], value = case[[2L]])), case[[1L]]),
                     info = case[[1L]])
  }
})

test_that("the numbers of a multiplier expression are the doubles JAGS reads", {

  d <- R2_oracle_pair(70, 0.5, seed = 31, means = c(1, 2))
  d$w <- 0.7 * d$x2 + stats::rnorm(70)
  law <- function(multiplier){
    coefficient <- prior("spike", list(1))
    attr(coefficient, "multiply_by") <- multiplier
    output <- .dil_bind(~ x1 + x2 + w, d, .dil_budget(terms = c("x1", "x2")),
                        priors = list(intercept = prior("normal", list(0, 1)), w = coefficient))
    .dil_table(output)$multipliers[[multiplier]]
  }
  expect_identical(law("0.25 * 4"), list(law = "constant", value = 1))
  # the classifier reads each number token with the JAGS reader, here one that
  # reads "0.25" as 0 (R's parser and JAGS's strtod may round a long decimal
  # differently; be444773 read the tokens with R's parser)
  read_number <- .JAGS_read_number
  local_mocked_bindings(.JAGS_read_number = function(text){
    ifelse(text == "0.25", 0, read_number(text))
  })
  expect_identical(law("0.25 * 4"), list(law = "zero", value = 0))
})

# JAGS_fit() of a formula 'mu' with a budget over x and z (fixed inclusion
# 0.5, dilution 2) and the coefficient 'coefficient' of q (the point 1)
# multiplied by 'multiplier', with the model data 'data', the priors
# 'prior_list' of the fit and the model text 'model_syntax' (which declares
# the unobserved element k[1] of a partly observed datum k when 'partly'),
# and further arguments '...' of JAGS_fit(); returns the condition when it
# fails
.dil_multiplier_fit <- function(multiplier, data = list(), prior_list = NULL, coefficient = prior("spike", list(1)),
                                partly = FALSE, ...){
  model_syntax <- paste0("model{ ", if(partly) "k[1] ~ dnorm(0, 1); ", "for(i in 1:N_mu){ y[i] ~ dnorm(mu[i], 1) } }")
  set.seed(28)
  d <- data.frame(x = stats::rnorm(80))
  d$z <- d$x + stats::rnorm(80, sd = 0.6)
  d$q <- d$x - d$z + stats::rnorm(80, sd = 0.35)
  attr(coefficient, "multiply_by") <- multiplier
  budget <- prior_R2(terms = c("x", "z"), inclusion = prior("spike", list(0.5)), model = R2_model(sigma = 1),
                     dilution = 2)
  tryCatch(JAGS_fit(
    model_syntax, data = c(list(y = rep(0, 80)), data),
    prior_list = prior_list, formula_list = list(mu = ~ x + z + q), formula_data_list = list(mu = d),
    formula_prior_list = list(mu = list(intercept = prior("normal", list(0, 1)), R2 = budget, q = coefficient)),
    chains = 1, adapt = 100, burnin = 100, sample = 100, seed = 854, silent = TRUE, ...), error = identity)
}
# the dilution table of a fit without its record of the multiplier laws
.dil_fit_table <- function(fit){
  expect_s3_class(fit, "BayesTools_fit")
  table <- attr(fit, "prior_list")$mu_R2$gates$dilution
  table[setdiff(names(table), "multipliers")]
}
.dil_multiplier_message <- function(multiplier, reason){
  paste0("Dilution of the R-squared budget 'R2' needs to know whether the term 'q' can be exactly zero, but its ",
         "multiplier '", multiplier, "' ('multiply_by') is ", reason, ". Give the multiplier as one number, as a ",
         "parameter with a declared prior, or as model data of JAGS_fit(); or set 'dilution' = 0.")
}

test_that("a multiplier that is model data of JAGS_fit() is its observed number, and an expression of data a constant", {

  # (at 4c80dce2 the datum k = 2 was a parameter of uncertain direction: the
  # both-open probability was 0.002739035 instead of 0.02553253)
  number <- .dil_multiplier_fit(2)
  expect_s3_class(number, "BayesTools_fit")
  expect_identical(.dil_fit_table(number)$geometry$compulsory_terms, character())
  expect_lt(abs(exp(.dil_fit_table(number)$log_slab[[4L]]) - 0.02553253), 1e-8)
  for(case in list(list(multiplier = "2", data = list()),
                   list(multiplier = "k", data = list(k = 2)),
                   list(multiplier = "k", data = list(k = 2L)),
                   list(multiplier = "k[2]", data = list(k = c(5, 2))),
                   list(multiplier = "k[2]", data = list(k = c(NA, 1)), partly = TRUE),
                   list(multiplier = "k[1,2]", data = list(k = matrix(c(5, 7, 2, 3), 2L))))){
    fit <- .dil_multiplier_fit(case$multiplier, case$data, partly = isTRUE(case$partly))
    expect_s3_class(fit, "BayesTools_fit")
    expect_identical(.dil_fit_table(fit), .dil_fit_table(number), info = case$multiplier)
  }
  # the fit records the law of a node, which a rebuild of its design replays
  data_fit <- .dil_multiplier_fit("k", list(k = 2))
  expect_identical(attr(data_fit, "prior_list")$mu_R2$gates$dilution$multipliers, list(k = list(law = "constant", value = 2)))
  # a zero datum closes the term, as the number 0 does
  expect_identical(.dil_fit_table(.dil_multiplier_fit("k", list(k = 0))), .dil_fit_table(.dil_multiplier_fit(0)))

  # an expression of data and numbers is the constant the model computes (be444773
  # refused it as an expression without a model parameter)
  for(case in list(list(multiplier = "k + 1", data = list(k = 1)), list(multiplier = "exp(k)", data = list(k = log(2))),
                   list(multiplier = "exp(k[2]) * 2", data = list(k = c(NA, 0)), partly = TRUE))){
    fit <- .dil_multiplier_fit(case$multiplier, case$data, partly = isTRUE(case$partly))
    expect_s3_class(fit, "BayesTools_fit")
    expect_identical(.dil_fit_table(fit), .dil_fit_table(number), info = case$multiplier)
    expect_identical(attr(fit, "prior_list")$mu_R2$gates$dilution$multipliers[[case$multiplier]],
                     list(law = "constant", value = 2), info = case$multiplier)
  }
  # a constant that may be zero in the arithmetic of the model (exp(1e-17) is
  # 1 in R, and within a unit in the last place of 1 in another library)
  condition <- .dil_multiplier_fit("exp(k) - 1", list(k = 1e-17))
  expect_s3_class(condition, "BayesTools_R2_unavailable")
  expect_identical(conditionMessage(condition), .dil_multiplier_message("exp(k) - 1", paste0(
    "a constant whose value in the double-precision arithmetic of the model is not established to be nonzero or ",
    "to be zero")))
  # a datum that is not one observed number (a missing value is a parameter,
  # also an unobserved element of a partly observed datum)
  for(case in list(list(multiplier = "k", data = list(k = NA_real_)), list(multiplier = "k", data = list(k = c(1, 2))),
                   list(multiplier = "k[3]", data = list(k = c(1, 2))),
                   list(multiplier = "k[1]", data = list(k = c(NA, 1)), partly = TRUE))){
    condition <- .dil_multiplier_fit(case$multiplier, case$data, partly = isTRUE(case$partly))
    expect_s3_class(condition, "BayesTools_R2_unavailable")
    expect_identical(conditionMessage(condition),
                     .dil_multiplier_message(case$multiplier, "model data that is not one observed number"),
                     info = case$multiplier)
  }
})

test_that("a multiplier node has the law of its declared prior, and one neither declared nor data refuses dilution", {

  number <- .dil_fit_table(.dil_multiplier_fit(2))
  half <- prior("normal", list(0, 1), list(0, Inf))
  # a node that is neither a declared parameter nor model data (at 4c80dce2 a
  # parameter of uncertain direction)
  condition <- .dil_multiplier_fit("m")
  expect_s3_class(condition, "BayesTools_R2_unavailable")
  expect_identical(conditionMessage(condition),
                   .dil_multiplier_message("m", "neither a parameter with a declared prior nor model data"))
  # a point is its constant
  expect_identical(.dil_fit_table(.dil_multiplier_fit("s", prior_list = list(s = prior("point", list(2))))), number)
  # a parameter, and an expression, that is zero with probability zero keeps
  # the point coefficient uncertain: the term is compulsory
  for(multiplier in c("s", "2 * s", "s^2", "exp(s - 3)", "1 / s", "s - 1", "sqrt(s) + 0.5", "pow(s, 3)")){
    fit <- .dil_multiplier_fit(multiplier, prior_list = list(s = half))
    expect_s3_class(fit, "BayesTools_fit")
    expect_identical(.dil_fit_table(fit)$geometry$compulsory_terms, "q", info = multiplier)
    expect_identical(attr(fit, "prior_list")$mu_R2$gates$dilution$multipliers[[multiplier]],
                     list(law = "uncertain", deps = "s"), info = multiplier)
  }
  # an expression whose value can be zero, or whose law is not established
  # (the operands of 's - 2 * s' share the node s; max() is not an operation
  # whose law the dilution establishes)
  for(multiplier in c("max(0, s - 1)", "s - 2 * s", "s * k")){
    condition <- .dil_multiplier_fit(multiplier, prior_list = list(s = half))
    expect_s3_class(condition, "BayesTools_R2_unavailable")
    expect_identical(conditionMessage(condition), .dil_multiplier_message(multiplier, switch(
      multiplier,
      "s * k"         = "an expression of 'k', which is neither a parameter with a declared prior nor model data",
      "max(0, s - 1)" = "an expression of 'max', which is an operation that the dilution does not establish",
      "an expression whose value the laws of its nodes do not establish to be nonzero or to be zero")),
    info = multiplier)
  }
  # a multiplier that is zero with positive probability is another inclusion owner
  spike <- prior_spike_and_slab(half, prior_inclusion = prior("spike", list(0.5)))
  for(multiplier in c("s", "2 * s")){
    condition <- .dil_multiplier_fit(multiplier, prior_list = list(s = spike))
    expect_s3_class(condition, "BayesTools_R2_unavailable")
    expect_identical(conditionMessage(condition), paste0(
      "Dilution of the R-squared budget 'R2' is not yet available in a formula with another inclusion owner: the ",
      "multiplier '", multiplier, "' of the term 'q', which can be zero, can also exclude terms. Set 'dilution' = 0, ",
      "or remove the other inclusion."), info = multiplier)
  }
})

test_that("whether a multiplier is constant is decided apart from whether it can be zero", {

  # (at be444773 '1 ^ s' was an uncertain multiplier of the point
  # coefficient, which made q compulsory: a both-open probability of
  # 0.002739035 instead of the 0.02553253 of the number 1, which JAGS computes)
  number <- .dil_fit_table(.dil_multiplier_fit(1))
  expect_lt(abs(exp(number$log_slab[[4L]]) - 0.02553253), 1e-8)
  gamma <- list(s = prior("gamma", list(2, 2)))
  # (at 24b7cc67 '0 * s + 1' was refused: the exact zero 0 * s was taken for
  # an underflowed intermediate)
  for(multiplier in c("1 ^ s", "s ^ 0", "pow(1, s)", "0 * s + 1")){
    fit <- .dil_multiplier_fit(multiplier, prior_list = gamma)
    expect_s3_class(fit, "BayesTools_fit")
    expect_identical(.dil_fit_table(fit), number, info = multiplier)
    expect_identical(attr(fit, "prior_list")$mu_R2$gates$dilution$multipliers[[multiplier]],
                     list(law = "constant", value = 1), info = multiplier)
  }
  # a nonzero multiplier whose constancy is not established (its operands
  # share the node s, also for 's / s': operands that share a node are not
  # folded) leaves a point coefficient between an offset and a varying
  # coefficient, which change the design (at 24b7cc67 's / s' was the
  # constant 1)
  for(multiplier in c("s / (2 * s)", "s / s")){
    condition <- .dil_multiplier_fit(multiplier, prior_list = gamma)
    expect_s3_class(condition, "BayesTools_R2_unavailable")
    expect_identical(conditionMessage(condition), paste0(
      "Dilution of the R-squared budget 'R2' needs to know whether the term 'q' is a constant offset, but its ",
      "multiplier '", multiplier, "' ('multiply_by') is an expression whose value the laws of its nodes establish ",
      "to be nonzero but not to be constant or to vary. Give the multiplier as one number, as a parameter with a ",
      "declared prior, or as model data of JAGS_fit(); or set 'dilution' = 0."), info = multiplier)
  }
  # nor whether a difference of the node with itself is zero (at 24b7cc67
  # 's - s' was the constant 0 and '(s - s) + 1' the constant 1)
  for(multiplier in c("s - s", "(s - s) + 1")){
    condition <- .dil_multiplier_fit(multiplier, prior_list = gamma)
    expect_s3_class(condition, "BayesTools_R2_unavailable")
    expect_identical(conditionMessage(condition), .dil_multiplier_message(multiplier, paste0(
      "an expression whose value the laws of its nodes do not establish to be nonzero or to be zero")),
      info = multiplier)
  }
  # times an independent atom-free coefficient it is compulsory
  normal <- prior("normal", list(0, 1))
  for(multiplier in c("s / (2 * s)", "s / s")){
    fit <- .dil_multiplier_fit(multiplier, prior_list = gamma, coefficient = normal)
    expect_identical(.dil_fit_table(fit)$geometry$compulsory_terms, "q", info = multiplier)
    expect_identical(attr(fit, "prior_list")$mu_R2$gates$dilution$multipliers[[multiplier]],
                     list(law = "nonzero", deps = "s"), info = multiplier)
  }
  # a multiplier of the coefficient's own node: with '1 / mu_q' the
  # coefficient of q is the constant 1
  condition <- .dil_multiplier_fit("1 / mu_q", coefficient = normal)
  expect_s3_class(condition, "BayesTools_R2_unavailable")
  expect_identical(conditionMessage(condition), paste0(
    "Dilution of the R-squared budget 'R2' needs to know whether the term 'q' has a coefficient that varies, but ",
    "its multiplier '1 / mu_q' ('multiply_by') is an expression that shares a node with the prior of the term's ",
    "coefficient, or whose dependence on that prior is not established. Give the multiplier as one number, as a ",
    "parameter with a declared prior, or as model data of JAGS_fit(); or set 'dilution' = 0."))
  # products of independent priors, and powers of an atom-free node, vary
  for(multiplier in c("2 * s", "s * t", "s * s", "s^2", "abs(s)")){
    fit <- .dil_multiplier_fit(multiplier, prior_list = list(s = normal, t = normal))
    expect_s3_class(fit, "BayesTools_fit")
    expect_identical(.dil_fit_table(fit)$geometry$compulsory_terms, "q", info = multiplier)
    expect_identical(attr(fit, "prior_list")$mu_R2$gates$dilution$multipliers[[multiplier]]$law, "uncertain",
                     info = multiplier)
  }
})

# a refusal of the representability guard of the coefficient of q with the
# multiplier 'multiplier' (the role "compulsory" or "constant"), naming the
# factor 'factor' and stating the cause 'cause' ("zero" or "absorbed")
.dil_expect_guard <- function(condition, multiplier, factor = NULL, cause = "zero", role = "compulsory",
                              probability = NULL){
  expect_s3_class(condition, "BayesTools_R2_unavailable")
  message <- conditionMessage(condition)
  quantity <- paste0(
    "Dilution of the R-squared budget 'R2' needs the term 'q' to be ", if(identical(role, "constant")){
      "a constant offset"
    }else "present on every draw with a coefficient that varies", " in the double-precision arithmetic of the model, ",
    "but the coefficient of the term (its prior's draw times its multiplier '", multiplier, "')")
  expect_true(startsWith(message, quantity), info = message)
  expect_true(endsWith(message, paste0(
    ". Rescale the term or its multiplier, choose priors that keep its coefficient within the range of double ",
    "precision, or set 'dilution' = 0.")), info = message)
  if(identical(cause, "zero")){
    expect_match(message, paste0(quantity, ", with the factor '", factor, "' taking values in ["), fixed = TRUE)
    expect_match(message, paste0(
      "], can be exactly zero, subnormal (below 2.2e-308 in magnitude) or not finite in the double-precision ",
      "arithmetic of the model with prior probability up to ", if(!is.null(probability)) probability), fixed = TRUE)
  }else{
    expect_identical(message, paste0(
      quantity, " varies in the model, but its double-precision value is not established to take more than one ",
      "value: rounding can absorb its variation over the support of its priors. Rescale the term or its ",
      "multiplier, choose priors that keep its coefficient within the range of double precision, or set ",
      "'dilution' = 0."))
  }
}

test_that("a role that counts holds for the coefficient in the doubles that the model computes, or is refused", {

  # (roles are properties of the real-valued model; at 24b7cc67 the first two
  # were absent multipliers, which closed q, while their real values are
  # positive and JAGS computes exactly 0: exp() underflows below -746, and
  # 1e16 + s rounds to 1e16 for s in (0.1, 0.5))
  normal <- prior("normal", list(0, 1))
  uniform <- function(a, b) list(s = prior("uniform", list(a, b)))
  .dil_expect_guard(.dil_multiplier_fit("exp(s)", prior_list = uniform(-1000, -900), coefficient = normal),
                    "exp(s)", "exp(s)", probability = "1 (above 1e-12)")
  .dil_expect_guard(.dil_multiplier_fit("(1e16 + s) - 1e16", prior_list = uniform(0.1, 0.5), coefficient = normal),
                    "(1e16 + s) - 1e16", "(1e+16 + s) - 1e+16", probability = "1 (above 1e-12)")
  # a multiplier that varies in the reals but is one double over the support
  # of s leaves a point coefficient constant in the model (at 24b7cc67 an
  # uncertain multiplier: q compulsory); times an atom-free coefficient the
  # emitted coefficient varies, and q is compulsory
  .dil_expect_guard(.dil_multiplier_fit("1e16 + s", prior_list = uniform(0.1, 0.5)), "1e16 + s", cause = "absorbed")
  fit <- .dil_multiplier_fit("1e16 + s", prior_list = uniform(0.1, 0.5), coefficient = normal)
  expect_identical(.dil_fit_table(fit)$geometry$compulsory_terms, "q")
  # a difference of a node with itself has no established zero
  condition <- .dil_multiplier_fit("abs(s - s)", prior_list = list(s = normal), coefficient = normal)
  expect_s3_class(condition, "BayesTools_R2_unavailable")
  expect_identical(conditionMessage(condition), .dil_multiplier_message(
    "abs(s - s)", "an expression whose value the laws of its nodes do not establish to be nonzero or to be zero"))

  # the rounded point masses and underflows of review round 4 (at 24b7cc67
  # each was an uncertain multiplier of a compulsory q; JAGS computes an exact
  # zero coefficient on some draws, or on all of them for the coefficient 1e-300)
  gamma_small <- prior("gamma", list(0.01, 1))
  for(case in list(
    list(multiplier = "exp(s) - exp(-744)", s = prior("uniform", list(-750, -700)), factor = "exp(s) - exp(-744)",
         probability = "1 (above 1e-12)"),
    list(multiplier = "(s + 1) - 2", s = prior("beta", list(2, 0.05)), factor = "(s + 1) - 2"),
    list(multiplier = "s - 1", s = prior("beta", list(0.1, 0.1)), factor = "s - 1"),
    list(multiplier = "s", s = gamma_small, factor = "s"),
    list(multiplier = "s", s = prior_mixture(list(gamma_small, prior("gamma", list(2, 2)))), factor = "s"),
    list(multiplier = "s", s = prior("uniform", list(1e-100, 2e-100)), coefficient = prior("spike", list(1e-300)),
         factor = "s", probability = "1 (above 1e-12)"),
    list(multiplier = "exp(s)", s = prior("uniform", list(-750, -700)), factor = "exp(s)"),
    # (the difference is exactly 0 with probability about 6e-12 per draw)
    list(multiplier = "s - 1e5", s = prior("normal", list(1e5, 1)), factor = "s - 1e+05"),
    # (s * s underflows on every draw)
    list(multiplier = "s * s", s = prior("uniform", list(1e-200, 2e-200)), coefficient = normal, factor = "s"))){
    coefficient <- if(is.null(case$coefficient)) prior("spike", list(1)) else case$coefficient
    condition <- .dil_multiplier_fit(case$multiplier, prior_list = list(s = case$s), coefficient = coefficient)
    .dil_expect_guard(condition, case$multiplier, case$factor, probability = case$probability)
  }
  # the controls: exp(s) on [-3, -2], and the same priors times an atom-free
  # coefficient where the guard bounds the probability of a bad double
  fit <- .dil_multiplier_fit("exp(s)", prior_list = uniform(-3, -2))
  expect_identical(.dil_fit_table(fit)$geometry$compulsory_terms, "q")
  fit <- .dil_multiplier_fit("s * s", prior_list = list(s = normal), coefficient = normal)
  expect_identical(.dil_fit_table(fit)$geometry$compulsory_terms, "q")
  # a constant offset is guarded as well: the point coefficient 1e-300 times
  # the constant 1e-10 underflows (at 24b7cc67 an offset)
  .dil_expect_guard(.dil_multiplier_fit(1e-10, coefficient = prior("spike", list(1e-300))), "1e-10",
                    "1e-10 * 1e-300", role = "constant", probability = "1 (above 1e-12)")
  # a term without a multiplier: its prior's draw alone
  condition <- .dil_multiplier_fit(NULL, coefficient = gamma_small)
  expect_s3_class(condition, "BayesTools_R2_unavailable")
  expect_match(conditionMessage(condition), paste0(
    "needs the term 'q' to be present on every draw with a coefficient that varies in the double-precision ",
    "arithmetic of the model, but the coefficient of the term (its prior's draw), with the factor 'mu_q' taking ",
    "values in ["), fixed = TRUE)
  expect_identical(.dil_fit_table(.dil_multiplier_fit(NULL, coefficient = normal))$geometry$compulsory_terms, "q")
})

test_that("a sum or difference of independent operands is certified by the small-ball bound of its operands", {

  # (at 8193b36e both were refused: a sum of two nodes that can have
  # opposite signs had no certification; 14e9cbfb fitted them)
  normal <- prior("normal", list(0, 1))
  for(multiplier in c("s + t", "s - t")){
    fit <- .dil_multiplier_fit(multiplier, prior_list = list(s = normal, t = normal))
    expect_identical(.dil_fit_table(fit)$geometry$compulsory_terms, "q", info = multiplier)
    expect_identical(attr(fit, "prior_list")$mu_R2$gates$dilution$multipliers[[multiplier]],
                     list(law = "uncertain", deps = c("s", "t")), info = multiplier)
  }
  # the bound against the exact small-ball probability of the sum of two
  # independent standard normals, 2 pnorm(m / sqrt(2)) - 1 (about 2 m
  # dnorm(0) / sqrt(2)): the bound is 2 (m + e) dnorm(0) plus the
  # exclusion mass of the boxes, sqrt(2) times the exact value
  leaf <- function(law, dep) .bt_R2_leaf(prior = law, dep = dep, name = dep)
  leaves <- list(s = leaf(normal, "s"), t = leaf(normal, "t"))
  for(m in c(1e-3, 1e-6)){
    exact <- 2 * stats::pnorm(m / sqrt(2)) - 1
    for(expr in list(quote(s + t), quote(s - t))){
      bound <- .bt_R2_gate(expr, leaves, list(lo = m, hi = .Machine$double.xmax, zero = FALSE))$mass
      expect_gte(bound, exact)
      expect_lt(abs(bound / exact - sqrt(2)), 1e-6)
    }
  }
  # at the normal threshold the bound is the exclusion mass and the rounding
  # term, about 1e-14, also within other operations and as a denominator
  for(expr in list(quote(s + t), quote(2 * (s - t)), quote(exp(s + t)), quote(1 / (s + t)), quote(abs(s - t)),
                   quote((s + t)^2), quote((s + t) + 1))){
    expect_lt(.bt_R2_gate(expr, leaves)$mass, 1e-13, label = deparse(expr))
  }
  # the error of the doubles: the widening of the draws (4 units) and of the
  # rounded sum (1 unit) at the magnitudes of the box
  error <- .bt_R2_abs_error(quote(s + t), list(s = c(-1, 1), t = c(-2, 2)), leaves)
  ulp <- function(M) 2^-52 * M
  expect_lt(abs(error$E - (4 * ulp(1 + 2^-50) + 4 * ulp(2 + 2^-49) + ulp(error$iv$hi))), 1e-25)
  # operands that are not independent, or whose draws are known only to
  # about 6e-11 near 1e5 (exact zero with probability about 1e-10), stay
  # refused (the multiplier s - 1e5 above as well)
  expect_identical(.bt_R2_gate(quote(s * t + s), leaves)$mass, 1)
  far <- prior("normal", list(1e5, 1))
  far_leaves <- list(s = leaf(far, "s"), t = leaf(far, "t"))
  expect_gt(.bt_R2_gate(quote(s - t), far_leaves)$mass, 1e-11)
  .dil_expect_guard(.dil_multiplier_fit("s - t", prior_list = list(s = far, t = far)), "s - t", "s - t")
})

test_that("every acceptance passes the common gate of the emitted expression", {

  # (review round 5: each refusal below was fitted at 654172a3, and each
  # acceptance refused there, unless said otherwise)
  u <- function(a, b) prior("uniform", list(a, b))
  refused <- function(fit, label){
    expect_s3_class(fit, "BayesTools_R2_unavailable")
    expect_match(conditionMessage(fit), paste0(
      "can be exactly zero, subnormal (below 2.2e-308 in magnitude) or not finite in the double-precision ",
      "arithmetic of the model"), fixed = TRUE, info = label)
  }
  compulsory <- function(fit, label){
    expect_s3_class(fit, "BayesTools_fit")
    expect_identical(.dil_fit_table(fit)$geometry$compulsory_terms, "q", info = label)
  }
  # the nodes of the emitted tree: the expression, each operation, leaf and
  # number (parentheses and a sign are none)
  nodes <- .bt_R2_gate_nodes(quote(-((1e200 * s) * 1e-200)))
  expect_identical(lapply(nodes, `[[`, "expr"), list(quote((1e200 * s) * 1e-200), quote(1e200 * s), 1e200,
                                                     quote(s), 1e-200))
  expect_identical(vapply(nodes, `[[`, logical(1), "root"), c(TRUE, FALSE, FALSE, FALSE, FALSE))

  # an intermediate as emitted: 1e200 * s overflows for s above 1.8e108,
  # although (1e200 * s) * 1e-200 is s in the reals (JAGS: 8,328 of 20,000
  # draws infinite)
  refused(.dil_multiplier_fit("(1e200 * s) * 1e-200", prior_list = list(s = u(1e107, 3e108))), "nested")
  # a parameter of a conditional law as emitted: (s * 1e-200) * 1e-125 is 0,
  # so JAGS draws the coefficient from normal(0, 0.01), not the declared law
  refused(.dil_multiplier_fit(NULL, prior_list = list(s = u(1, 2)), coefficient = prior(
    "normal", list(parse(text = "((s * 1e-200) * 1e-125) * 1e300 * 1e25"), 0.01))), "location")

  # an infinite coefficient: lognormal(708, 2) is above the largest double
  # on 19% of its draws (3,778 of 20,000 in JAGS), numeric or with an
  # observed location; ordinary heavy tails stay
  refused(.dil_multiplier_fit(NULL, coefficient = prior("lognormal", list(708, 2))), "lognormal")
  refused(.dil_multiplier_fit(NULL, data = list(k = 708), coefficient = prior("lognormal", list(expression(k), 2))),
          "lognormal(k)")
  for(coefficient in list(prior("cauchy", list(0, 1)), prior("t", list(0, 1, 1)), prior("lognormal", list(0, 1)))){
    compulsory(.dil_multiplier_fit(NULL, coefficient = coefficient), coefficient$distribution)
  }

  # a small gamma shape: P(X < 2^-1021) is 8.5e-5 for Gamma(0.01, rate
  # 1e-100) (pgamma() underflows to 0 after scaling by the rate), and JAGS
  # rescales a unit-rate draw that is subnormal with probability about
  # 2^(-1021 k) / Gamma(k + 1) whatever the rate (7e-7 for k = 0.02, while
  # the law of Gamma(0.02, rate 1e-300) puts 7e-13 below 2^-1021); the
  # numeric prior was refused at 654172a3 as well, the observed rate 1e-100
  # fitted with 9 exact zeros in 20,000 JAGS draws
  expect_lt(abs(.bt_R2_gamma_lower(2^-1021, 0.01, 1e-100) / exp(0.01 * (log(2^-1021) + log(1e-100)) - lgamma(1.01)) - 1),
            1e-10)
  expect_identical(stats::pgamma(2^-1021, 0.01, rate = 1e-100), 0)
  expect_lt(abs(.bt_R2_gamma_sampler_underflow(0.02) / (4 * 2^(-1021 * 0.02) / gamma(1.02)) - 1), 1e-12)
  refused(.dil_multiplier_fit(NULL, coefficient = prior("gamma", list(0.01, 1e-100))), "gamma")
  refused(.dil_multiplier_fit(NULL, data = list(k = 1e-100), coefficient = prior("gamma", list(0.01, expression(k)))),
          "gamma(k)")
  refused(.dil_multiplier_fit(NULL, data = list(k = 1e-300), coefficient = prior("gamma", list(0.02, expression(k)))),
          "gamma(0.02, k)")

  # JAGS draws a location-scale node as location + scale * z, exactly 0 on
  # 13 of 2e7 draws of normal(-1e5, 1) T(0,) (y >= 1e5 on the grid of the
  # doubles near 1e5), which its law puts below 2^-1021 with probability
  # about 4e-303 (at 654172a3 the guard's bound was 0)
  refused(.dil_multiplier_fit(NULL, coefficient = prior("normal", list(-1e5, 1), list(0, Inf))), "far truncation")
  compulsory(.dil_multiplier_fit(NULL, coefficient = prior("normal", list(1, 1), list(0, Inf))), "truncation")
  # the same band [0, 2^-52 1e4] of normal(-1e4, 1) T(0,) has probability
  # 2.2e-8 (JAGS's draw -1e4 + y is 0 where y is within half a unit of 1e4),
  # also mirrored; fb148a5f bounded it by 4.7e-13 and fitted both, its
  # difference of logarithms of magnitude 5e7 having cancelled
  refused(.dil_multiplier_fit(NULL, coefficient = prior("normal", list(-1e4, 1), list(0, Inf))), "far truncation 1e4")
  refused(.dil_multiplier_fit(NULL, coefficient = prior("normal", list(1e4, 1), list(-Inf, 0))), "mirrored")
  # near truncations stay: half-normal, half-t, half-Cauchy, a normal
  # truncated three scales beyond its location
  for(coefficient in list(prior("normal", list(0, 1), list(0, Inf)), prior("t", list(0, 1, 3), list(0, Inf)),
                          prior("cauchy", list(0, 1), list(0, Inf)), prior("normal", list(-3, 1), list(0, Inf)))){
    compulsory(.dil_multiplier_fit(NULL, coefficient = coefficient), paste(format(coefficient), collapse = " "))
  }

  # the branches of a mixture parameter, each certified ("has several
  # branches" at 654172a3)
  compulsory(.dil_multiplier_fit(NULL, prior_list = list(s = prior_mixture(list(u(1, 2), u(2, 3)))),
                                 coefficient = prior("normal", list(0, expression(s)))), "mixture scale")
  # a sum monotone in each of seven leaves varies: its enclosures with all
  # leaves near their lower ends and near their upper ends are separated
  # (at 654172a3 more than six leaves were not searched)
  compulsory(.dil_multiplier_fit("s1 + s2 + s3 + s4 + s5 + s6 + s7",
                                 prior_list = stats::setNames(rep(list(u(1, 2)), 7L), paste0("s", 1:7))), "sum")
  expect_true(.bt_R2_guard_varies(quote(s1 + s2 + s3 + s4 + s5 + s6 + s7), stats::setNames(
    lapply(paste0("s", 1:7), function(name) .bt_R2_leaf(u(1, 2), dep = name, name = name)), paste0("s", 1:7))))

  # a point coefficient at an expression location has the role of its
  # resolved location: point(k) with the observed k = 2 is the offset 2 (as
  # a multiplier 2), point(s) with s ~ Uniform(1, 2) a compulsory direction
  offset <- .dil_multiplier_fit(NULL, data = list(k = 2), coefficient = prior("point", list(expression(k))))
  expect_identical(.dil_fit_table(offset)$geometry$compulsory_terms, character())
  expect_lt(abs(exp(.dil_fit_table(offset)$log_slab[[4L]]) - 0.02553253), 1e-8)
  compulsory(.dil_multiplier_fit(NULL, prior_list = list(s = u(1, 2)), coefficient = prior("point", list(expression(s)))),
             "point(s)")
})

test_that("the guard's interval probabilities bound those of far truncations from above", {

  # (fb148a5f took them as differences of logarithms of tails, which cancel
  # where a truncation retains little mass: 1.4e-14 for the probability 1e-9
  # of [1e-13, 2e-13] under normal(-1e4, 1) T(0,).) Rigorous lower bounds of
  # the true probabilities: for X ~ normal(mu, s) T(0,) with mu < 0 and 0 <=
  # x1 < x2, the density decreases and the retained mass is at most s
  # phi(z0) / -mu (Mills' ratio, z0 = -mu / s), so log P(x1 <= X <= x2) >=
  # log(x2 - x1) + log(z0 / s) - x2 (x2 - 2 mu) / (2 s^2); the same law
  # given its location and scale as a conditional law; Laplace(mu, s) T(0,)
  # is exponential with rate 1 / s on [0, Inf), P = exp(-x1 / s) (1 -
  # exp(-(x2 - x1) / s)). Boxes at the end of the support and inside it.
  widths <- 10^-c(15, 13, 11, 9, 7, 5, 3, 1, 0)
  for(location in c(-10, -100, -1e3, -1e4, -1e5)){
    for(scale in c(0.1, 1, 10)){
      z0 <- -location / scale
      normal <- .bt_R2_leaf(prior("normal", list(location, scale), list(0, Inf)), dep = "x")
      laplace <- .bt_R2_leaf(prior("laplace", list(location, scale), list(0, Inf)), dep = "x")
      law <- list(family = "location_scale", standard = "normal", df = Inf, truncation = c(0, Inf))
      row <- list(level = 0, tail = 0, ranges = list(location = c(location, location), precision = rep(1 / scale^2, 2)))
      ratios <- NULL
      for(x1 in c(0, 1e-10, scale / z0)){
        for(width in widths){
          # (the width of the box of doubles, x1 + width rounded)
          x2 <- x1 + width
          width <- x2 - x1
          normal_lower <- exp(log(width) + log(z0 / scale) - x2 * (x2 - 2 * location) / (2 * scale^2)) * (1 - 1e-9)
          laplace_lower <- exp(-x1 / scale) * -expm1(-width / scale) * (1 - 1e-9)
          ratios <- rbind(ratios, c(normal = .bt_R2_law_mass(normal, x1, x2) / normal_lower,
                                    conditional = .bt_R2_conditional_mass(law, row, x1, x2) / normal_lower,
                                    laplace = .bt_R2_law_mass(laplace, x1, x2) / laplace_lower))
        }
      }
      for(name in colnames(ratios)){
        expect_gte(min(ratios[, name]), 1, label = paste(name, location, scale, "smallest ratio to the lower bound"))
      }
    }
  }
})

test_that("the conditional bound of a truncated location-scale law holds at sampled parameters of its box", {

  # (e0b1347b bounded the numerator and the retained mass at different
  # corners of a box: 0.0086 for the end [0, 2^-1021] of normal(m, 1) T(0,)
  # with m ~ normal(0, 1).) References: the largest true P(x1 <= x <= x2 |
  # truncation) over 5 equally spaced locations of the box and its scales
  # s1, sqrt(s1 s2) and s2, in 80-digit mpmath 1.3.0 (Python 3.14.3,
  # `py -3.14`): normal tails by ncdf, t tails by the regularized incomplete
  # beta function (checked against the closed forms of t1 and t3 to 60
  # digits), Laplace tails exact; rounded up to 15 significant digits. Per
  # box, for T(0, ), T(0, 1) and T(-1, 1), the intervals of 'intervals'.
  truncations <- list(c(0, Inf), c(0, 1), c(-1, 1))
  intervals <- list(list(c(0, 1e-12), c(1e-10, 2e-10), c(0.5, 1)), list(c(0, 1e-12), c(1e-10, 2e-10), c(0.5, 1)),
                    list(c(-1e-12, 1e-12), c(-1, -0.999), c(0.5, 1)))
  boxes <- list(
    list("normal", c(-4, 4), c(1, 1), c(
      4.22560714448102e-12, 4.22560714195411e-10, 0.299764569589060,
      4.26420178344323e-12, 4.26420178089324e-10, 0.847554427843668,
      1.16873713451364e-12, 0.00327887465274461, 0.827844940479367)),
    list("normal", c(-5, -3), c(1, 2), c(
      5.18650396711288e-12, 5.18650396323597e-10, 0.264385601937134,
      5.20441635055956e-12, 5.20441634666926e-10, 0.392877356177517,
      9.53000106072735e-13, 0.00421729785768684, 0.127361093261575)),
    list("normal", c(-60, -50), c(1, 1), c(
      6.00166574184407e-11, 6.00166568800913e-9, 1.21348156938706e-11,
      6.00166574184407e-11, 6.00166568800913e-9, 1.21348156938706e-11,
      3.11766835057233e-32, 0.0573096708315848, 3.78172160197783e-33)),
    list("normal", c(-2, 2), c(0.5, 2), c(
      8.45121428894514e-12, 8.45121427883749e-10, 0.349291166187646,
      8.45147756006621e-12, 8.45147754995825e-10, 0.941975523481275,
      1.67183820094054e-12, 0.00473694789863269, 0.940664207721642)),
    list("t3", c(-4, 4), c(1, 1), c(
      9.69089414732361e-13, 9.69089414566786e-11, 0.260445745892381,
      1.65349185241973e-12, 1.65349185213722e-10, 0.637399649184006,
      1.20707368200138e-12, 0.00123986987314333, 0.481255061132843)),
    list("t3", c(-5, -3), c(1, 2), c(
      7.96687401231561e-13, 7.96687401112457e-11, 0.198938846924294,
      1.54900233135601e-12, 1.54900233112444e-10, 0.435230924693959,
      9.53742550791377e-13, 0.00121222793755073, 0.160100779913789)),
    list("t3", c(-10000, -1000), c(1, 1), c(
      2.99999280002036e-15, 2.99999280001857e-13, 0.00149550516018934,
      1.00200066033147e-12, 1.00200066033087e-10, 0.499950002501479,
      9.99999966666670e-13, 0.000502002325640558, 0.249925006252406)),
    list("cauchy", c(-4, 4), c(1, 1), c(
      6.36619772367582e-13, 6.36619772367582e-11, 0.204832764699134,
      1.40947252610592e-12, 1.40947252593735e-10, 0.613504956409613,
      1.27323954473517e-12, 0.00107786619327189, 0.425744802772266)),
    list("cauchy", c(-5, -3), c(1, 2), c(
      3.10799775271541e-13, 3.10799775243662e-11, 0.103561580307863,
      1.30256006913479e-12, 1.30256006901795e-10, 0.459876960926875,
      9.72050018004469e-13, 0.000914258897278381, 0.190422903862530)),
    list("cauchy", c(-10000, -1000), c(1, 1), c(
      9.99999333333911e-16, 9.99999333333612e-14, 0.000499250541977802,
      1.00099999900034e-12, 1.00099999900004e-10, 0.499975001250188,
      9.99999990000001e-13, 0.000501000498497167, 0.249962501875282)),
    list("laplace", c(-4, 4), c(1, 1), c(
      9.99999999999500e-13, 9.99999999850001e-11, 0.238651218541192,
      1.58197670686854e-12, 1.58197670663203e-10, 0.622459331201855,
      1.58197670686854e-12, 0.00115593957663306, 0.455054233923412)),
    list("laplace", c(-5, -3), c(1, 2), c(
      9.99999999999500e-13, 9.99999999850001e-11, 0.238651218541192,
      1.58197670686854e-12, 1.58197670663203e-10, 0.437823499114202,
      9.59517375667472e-13, 0.00115593957663306, 0.165296176671121)),
    list("laplace", c(-4000, -3000), c(1, 1), c(
      9.99999999999500e-13, 9.99999999850001e-11, 0.238651218541192,
      1.58197670686854e-12, 1.58197670663203e-10, 0.377540668798146,
      8.50918128239322e-13, 0.00115593957663306, 0.101536324091552))
  )
  for(box in boxes){
    family <- box[[1L]]
    ranges <- list(location = box[[2L]])
    if(family == "laplace") ranges$rate <- 1 / rev(box[[3L]]) else ranges$precision <- 1 / rev(box[[3L]])^2
    row <- list(level = 0, tail = 0, ranges = ranges)
    k <- 0L
    for(i in seq_along(truncations)){
      law <- list(family = "location_scale", standard = switch(family, t3 = , cauchy = "t", family),
                  df = switch(family, t3 = 3, cauchy = 1, Inf), truncation = truncations[[i]])
      for(interval in intervals[[i]]){
        k <- k + 1L
        exact <- box[[4L]][[k]]
        bound <- .bt_R2_conditional_mass(law, row, interval[[1L]], interval[[2L]])
        label <- paste(family, paste(box[[2L]], collapse = " "), paste(box[[3L]], collapse = " "),
                       paste(truncations[[i]], collapse = " "), paste(interval, collapse = " "))
        expect_gte(bound, exact, label = label)
        # (sharp where the probability is well below .bt_R2_tau)
        if(exact < .bt_R2_tau / 2){
          expect_lte(bound, max(4 * exact, .bt_R2_tau / 64), label = label)
        }
      }
    }
  }

  # the hazard of a t law increases on (-Inf, 0] and decreases on [sqrt(df),
  # Inf), where the bound takes the ratio jointly
  for(df in c(1, 3, 30)){
    hazard <- function(z) exp(stats::dt(z, df, log = TRUE) - stats::pt(z, df, lower.tail = FALSE, log.p = TRUE))
    expect_true(all(diff(hazard(-10^seq(3, -3, length.out = 61))) > 0), label = paste("df", df, "left"))
    expect_true(all(diff(hazard(sqrt(df) * 10^seq(0, 3, length.out = 61))) < 0), label = paste("df", df, "right"))
  }
})

test_that("a conditional truncation fits where every parameter of its box would, and is refused beyond", {

  # (e0b1347b refused all of them, 14e9cbfb fitted them: the bound of an
  # interval at the truncation took the numerator and the
  # retained mass at different corners of the box; every location of these
  # boxes is within the limit |location| / scale = 67 of the numeric
  # normal(m, 1) T(0,), and within 715 of the numeric laplace(m, 1) T(, 0),
  # which JAGS draws accurately below its location to about 744 scales)
  u <- function(a, b) prior("uniform", list(a, b))
  n <- function(a, b) prior("normal", list(a, b))
  truncated <- function(location, scale, lower = 0, upper = Inf, distribution = "normal"){
    prior(distribution, list(location, scale), list(lower, upper))
  }
  m <- expression(m)
  for(case in list(
    list("normal(m, 1) T(0,), m ~ normal(0, 1)", list(m = n(0, 1)), truncated(m, 1)),
    list("normal(m, s) T(0,), m ~ normal(0, 1), s ~ U(1, 2)", list(m = n(0, 1), s = u(1, 2)),
         truncated(m, expression(s))),
    list("normal(m, 1) T(0,), m ~ U(-4, 4)", list(m = u(-4, 4)), truncated(m, 1)),
    list("normal(m, 1) T(0,), m ~ U(-4, -3)", list(m = u(-4, -3)), truncated(m, 1)),
    list("normal(m, 1) T(0,), m ~ U(-5, -3)", list(m = u(-5, -3)), truncated(m, 1)),
    list("normal(m, 1) T(-1, 1), m ~ normal(0, 1)", list(m = n(0, 1)), truncated(m, 1, -1, 1)),
    list("normal(m, 1) T(0,), m ~ U(-60, -50)", list(m = u(-60, -50)), truncated(m, 1)),
    list("laplace(m, 1) T(, 0), m ~ U(600, 700)", list(m = u(600, 700)),
         truncated(m, 1, -Inf, 0, distribution = "laplace")))){
    fit <- .dil_multiplier_fit(NULL, prior_list = case[[2L]], coefficient = case[[3L]])
    expect_s3_class(fit, "BayesTools_fit")
    expect_identical(.dil_fit_table(fit)$geometry$compulsory_terms, "q", info = case[[1L]])
  }

  # beyond the numeric limits, refused: JAGS's double of the draw m + y is 0
  # where y is within half a unit of -m, with probability about 2^-52 |m|
  # h(|m|) (h the hazard: |m| for the normal, 1 for the Laplace law), and
  # the support [1e-300, Inf) does not exclude it (14e9cbfb fitted the first
  # and the last, e0b1347b the last, while normal(m, 1) T(1e-300,) was
  # refused for each m in its box); JAGS draws laplace(m, 1) T(0,) through
  # the quantile of an upper-tail probability rounded to 2^-53, on about 420
  # doubles, 1e-3 of them infinite, at m = -30 and only as infinity from m =
  # -37 (14e9cbfb fitted m ~ U(-30, -20))
  for(case in list(
    list("normal(m, 1) T(0,), m ~ U(-5000, -4000)", list(m = u(-5000, -4000)), truncated(m, 1)),
    list("laplace(m, 1) T(0,), m ~ U(-5000, -4600)", list(m = u(-5000, -4600)), truncated(m, 1, distribution = "laplace")),
    list("laplace(m, 1) T(0,), m ~ U(-30, -20)", list(m = u(-30, -20)), truncated(m, 1, distribution = "laplace")),
    list("normal(m, 1) T(1e-300,), m ~ U(-1e4, -9e3)", list(m = u(-1e4, -9e3)), truncated(m, 1, 1e-300)))){
    condition <- .dil_multiplier_fit(NULL, prior_list = case[[2L]], coefficient = case[[3L]])
    expect_s3_class(condition, "BayesTools_R2_unavailable")
    expect_match(conditionMessage(condition), "can be exactly zero", fixed = TRUE, info = case[[1L]])
  }
  refused <- .dil_multiplier_fit(NULL, coefficient = truncated(-1e4, 1, 1e-300))
  expect_s3_class(refused, "BayesTools_R2_unavailable")

  # a far truncation is bounded at its farthest location: P(0 <= x <= 1e-300)
  # of normal(m, 1) T(0,) with m in [-1e5, -1e4] is at m = -1e5 at least
  # 1e-300 1e5 exp(-1e-300 (1e-300 + 2e5) / 2) (Mills' ratio, as above)
  law <- list(family = "location_scale", standard = "normal", df = Inf, truncation = c(0, Inf))
  far <- list(level = 0, tail = 0, ranges = list(location = c(-1e5, -1e4), precision = c(1, 1)))
  lower <- 1e-300 * 1e5 * (1 - 1e-9)
  expect_gte(.bt_R2_conditional_mass(law, far, 0, 1e-300), lower)
  expect_lt(.bt_R2_conditional_mass(law, far, 0, 1e-300), 1.01 * lower)
  # a truncation whose retained mass is not established (its standardized
  # ends within a unit of each other at 1e10) has no bound
  narrow <- list(family = "location_scale", standard = "normal", df = Inf, truncation = c(1e10, 1e10 + 4e-6))
  expect_identical(.bt_R2_conditional_mass(narrow, list(level = 0, tail = 0, ranges = list(
    location = c(0, 1), precision = c(1, 1))), 1e10, 1e10 + 2e-6), 1)
})

test_that("a far truncated Laplace law is bounded where JAGS's quantile function draws it", {

  # JAGS 5.0.2 draws a truncated ddexp() by inversion
  # (src/lib/distribution/RScalarDist.cc:101-161), through DDexp::q()
  # (src/modules/bugs/distributions/DDexp.cc:71-87), here in R: in its
  # upper-tail branch (P(X < lower) > 3/4) an upper-tail log probability
  # through exp() and 1 - p, in its lower-tail branch a log probability
  # through exp(); its central branch rounds plower + u (pupper - plower),
  # within 4 2^-54 of the probability
  ddexp_q <- function(p, mu, s, lower, log_p){
    if(log_p) p <- exp(p)
    if(!lower) p <- 1 - p
    if(p < 0.5) mu - stats::qexp(2 * p, 1 / s, lower.tail = FALSE) else mu + stats::qexp(2 * (p - 0.5), 1 / s)
  }
  for(mu in c(-40, -2, 3e4)){
    for(s in c(0.5, 1, 3)){
      law <- list(family = "location_scale", standard = "laplace", df = Inf, truncation = c(0, Inf))
      ranges <- list(location = c(mu, mu), rate = c(1 / s, 1 / s))
      tail <- -mu > s * log(2)
      for(side in c("above", "below")){
        distances <- if(side == "above") c(0.25, 1, 5, 15, 25, 30, 33, 35, 35.5, 36, 36.7, 37, 40, 100) else
          c(0.25, 30, 700, 740, 743, 744, 744.4, 745, 746, 800)
        for(d in distances){
          x <- if(side == "above") mu + d * s else mu - d * s
          log_p <- -abs(x - mu) / s - log(2)
          draws <- if(side == "above"){
            r <- exp(log_p) + c(-4, 4) * 2^-54
            c(ddexp_q(log_p, mu, s, FALSE, TRUE), if(!tail) ifelse(r > 0, mu - s * log(2 * pmax(r, 0)), Inf))
          }else ddexp_q(log_p, mu, s, TRUE, TRUE)
          lo <- .bt_R2_draw_reach(law, ranges, x, FALSE)
          hi <- .bt_R2_draw_reach(law, ranges, x, TRUE)
          label <- paste(side, "mu", mu, "s", s, "d", d)
          expect_true(all(lo <= draws & draws <= hi), label = label)
          # (and sharp where JAGS's draws are accurate)
          if((side == "above" && d <= 15) || (side == "below" && d <= 700)){
            expect_lt(hi - lo, 1e-6 * s + 1e-10 * abs(mu), label = label)
          }
        }
      }
    }
  }

  # JAGS's draw of laplace(-M, 1) T(0,) is infinite with probability about
  # 2^-53 exp(M), and within about that distance of the truncation, where it
  # can be 0, with about that probability: refused from M = 8.41 (8.64 for
  # T(0, 1)), where 2^-53 exp(M) = 5e-13; below the location from 715.25
  # scales (e0b1347b fitted all of these)
  laplace <- function(location, scale, lower, upper) prior("laplace", list(location, scale), list(lower, upper))
  for(case in list(
    list("laplace(-8, 1) T(0,)", TRUE, laplace(-8, 1, 0, Inf)),
    list("laplace(-9, 1) T(0,)", FALSE, laplace(-9, 1, 0, Inf)),
    list("laplace(-9, 1) T(0, 1)", FALSE, laplace(-9, 1, 0, 1)),
    list("laplace(-4000, 1) T(0,)", FALSE, laplace(-4000, 1, 0, Inf)),
    list("laplace(715, 1) T(, 0)", TRUE, laplace(715, 1, -Inf, 0)),
    list("laplace(720, 1) T(, 0)", FALSE, laplace(720, 1, -Inf, 0)),
    list("laplace(0, 1) T(1,)", TRUE, laplace(0, 1, 1, Inf)),
    list("laplace(0, s) T(0,), s ~ U(1, 2)", TRUE, laplace(0, expression(s), 0, Inf),
         list(s = prior("uniform", list(1, 2)))))){
    fit <- .dil_multiplier_fit(NULL, prior_list = if(length(case) > 3L) case[[4L]], coefficient = case[[3L]])
    if(case[[2L]]){
      expect_identical(.dil_fit_table(fit)$geometry$compulsory_terms, "q", info = case[[1L]])
    }else{
      expect_s3_class(fit, "BayesTools_R2_unavailable")
      expect_match(conditionMessage(fit), "can be exactly zero", fixed = TRUE, info = case[[1L]])
    }
  }
})

test_that("a standard tail that the library computes with a warning establishes no bound", {

  # (fe4ddac8 used such a value in a conditional law: with a warning and log
  # P = -50 at every argument it bounded P(1 <= x <= 1e6) = 0.16 of normal(0,
  # 1) by 2e-22)
  untruncated <- stats::pnorm(-1)
  local_mocked_bindings(.bt_R2_standard_log_p = function(z, standard, df, lower){
    warning("full precision may not have been achieved")
    -50
  })
  expect_identical(.bt_R2_standard_log_tail(c(1, 2), "normal", Inf, TRUE), c(-Inf, 0))
  row <- list(level = 0, tail = 0, ranges = list(location = c(0, 0), precision = c(1, 1)))
  for(truncation in list(c(-Inf, Inf), c(0, Inf))){
    law <- list(family = "location_scale", standard = "normal", df = Inf, truncation = truncation)
    expect_gte(.bt_R2_conditional_mass(law, row, 1, 1e6), untruncated / if(truncation[[1L]] == 0) 0.5 else 1,
               label = paste("truncation", paste(truncation, collapse = " ")))
  }
  expect_gte(.bt_R2_law_mass(.bt_R2_leaf(prior("normal", list(0, 1)), dep = "x"), 1, 1e6), untruncated)
})

test_that("a Gamma tail that the library computes with a warning establishes no bound", {

  # (as for the standard tails: P(1 <= x <= 1e6) = 0.74 of Gamma(2, 1),
  # bounded by 2e-22 at fe4ddac8)
  exact <- stats::pgamma(1, 2, lower.tail = FALSE)
  local_mocked_bindings(pgamma = function(q, shape, rate = 1, scale = 1 / rate, lower.tail = TRUE, log.p = FALSE){
    warning("full precision may not have been achieved")
    -50
  }, .package = "stats")
  expect_identical(.bt_R2_gamma_log_tail(c(0, 0), 2, TRUE), c(-Inf, 0))
  expect_gte(.bt_R2_conditional_mass(list(family = "gamma", truncation = c(0, Inf)),
                                     list(level = 0, tail = 0, ranges = list(shape = c(2, 2), rate = c(1, 1))), 1, 1e6),
             exact)
})

test_that("the conditional bounds hold over grids of their parameter boxes", {

  # (the bounds take the worst corner of a parameter box, from the
  # monotonicity of each family's probabilities in its parameters; the
  # grids check them against exact probabilities inside the box)
  grid <- function(range, n = 7L) seq(range[[1L]], range[[2L]], length.out = n)
  intervals <- list(c(-Inf, -0.5), c(-0.5, 0.5), c(0, 0.1), c(0.5, 1), c(1, 1 + 1e-8), c(1.5, Inf), c(0.2, 3))
  check <- function(law, row, exact, label){
    for(interval in intervals){
      bound <- .bt_R2_conditional_mass(law, row, interval[[1L]], interval[[2L]])
      expect_lte(max(exact(interval[[1L]], interval[[2L]])), bound * (1 + 1e-9) + 1e-12,
                 label = paste(label, paste(interval, collapse = " ")))
    }
  }
  # location-scale laws by location and precision (a Laplace law by its
  # rate), untruncated and truncated, the truncated mass divided by the
  # retained one
  standards <- list(normal = list(p = stats::pnorm, df = Inf), t = list(p = function(z) stats::pt(z, 3), df = 3),
                    cauchy = list(p = function(z) stats::pt(z, 1), df = 1),
                    laplace = list(p = function(z) ifelse(z < 0, exp(z) / 2, 1 - exp(-z) / 2), df = Inf))
  location <- c(-1, 2)
  for(name in names(standards)){
    standard <- standards[[name]]
    laplace <- identical(name, "laplace")
    ranges <- if(laplace) list(location = location, rate = c(1 / 3, 2)) else list(location = location, precision = c(1 / 9, 4))
    scales <- if(laplace) 1 / grid(ranges$rate) else 1 / sqrt(grid(ranges$precision))
    parameters <- expand.grid(mu = grid(location), s = scales)
    for(truncation in list(c(-Inf, Inf), c(0, Inf), c(1, Inf), c(-2, 0.5))){
      law <- list(family = "location_scale", standard = if(laplace) "laplace" else if(name == "normal") "normal" else "t",
                  df = standard$df, truncation = truncation)
      # (P(a <= x <= b) from the upper tails where a is above the location:
      # a difference of distribution functions near 1 loses digits, 1.2e-5
      # of P(1 <= x <= 1 + 1e-8 | x >= 1) = 8.4512139e-8 at location -1 and
      # scale 1/2 by mpmath)
      M <- function(a, b, mu, s){
        ifelse(a > mu, standard$p((mu - a) / s) - standard$p((mu - b) / s),
               standard$p((b - mu) / s) - standard$p((a - mu) / s))
      }
      retained <- M(truncation[[1L]], truncation[[2L]], parameters$mu, parameters$s)
      # (the retained mass is smallest at a corner of the box)
      expect_gte(min(retained), exp(.bt_R2_retained_log_mass(truncation[[1L]], truncation[[2L]], location,
                                                             .bt_R2_conditional_scales(ranges), law$standard, law$df)))
      check(law, list(level = 0, tail = 0, ranges = ranges), function(a, b){
        a <- max(a, truncation[[1L]])
        b <- min(b, truncation[[2L]])
        if(!(a < b)) return(0)
        M(a, b, parameters$mu, parameters$s) / retained
      }, paste(name, paste(truncation, collapse = ",")))
    }
  }
  # lognormal, gamma (shape and rate), inverse gamma (shape and scale) and
  # beta (both shapes)
  ranges <- list(location = c(-1, 0.5), precision = c(1, 4))
  parameters <- expand.grid(m = grid(ranges$location), s = 1 / sqrt(grid(ranges$precision)))
  check(list(family = "lognormal", standard = "normal", df = Inf, truncation = c(0, Inf)),
        list(level = 0, tail = 0, ranges = ranges), function(a, b){
          a <- max(a, 0)
          if(!(a < b)) 0 else stats::plnorm(b, parameters$m, parameters$s) - stats::plnorm(a, parameters$m, parameters$s)
        }, "lognormal")
  ranges <- list(shape = c(1.5, 4), rate = c(0.5, 3))
  parameters <- expand.grid(k = grid(ranges$shape), r = grid(ranges$rate))
  check(list(family = "gamma", truncation = c(0, Inf)), list(level = 0, tail = 0, ranges = ranges), function(a, b){
    a <- max(a, 0)
    if(!(a < b)) 0 else stats::pgamma(b, parameters$k, parameters$r) - stats::pgamma(a, parameters$k, parameters$r)
  }, "gamma")
  ranges <- list(shape = c(1.5, 4), scale = c(0.5, 3))
  parameters <- expand.grid(k = grid(ranges$shape), b = grid(ranges$scale))
  P <- function(x) if(x <= 0) 0 else if(x == Inf) 1 else stats::pgamma(parameters$b / x, parameters$k, lower.tail = FALSE)
  check(list(family = "invgamma", truncation = c(0, Inf)), list(level = 0, tail = 0, ranges = ranges), function(a, b){
    a <- max(a, 0)
    if(!(a < b)) 0 else P(b) - P(a)
  }, "invgamma")
  ranges <- list(alpha = c(0.5, 3), beta = c(1, 4))
  parameters <- expand.grid(a = grid(ranges$alpha), b = grid(ranges$beta))
  check(list(family = "beta", truncation = c(0, 1)), list(level = 0, tail = 0, ranges = ranges), function(a, b){
    a <- max(a, 0)
    b <- min(b, 1)
    if(!(a < b)) 0 else stats::pbeta(b, parameters$a, parameters$b) - stats::pbeta(a, parameters$a, parameters$b)
  }, "beta")
})

test_that("outside a diluted budget an expression of model data or numbers multiplies the term", {

  # (as in development 14e9cbfb; be444773 refused 'exp(k)', 'k + 1' and
  # 'exp(0)' as expressions without a model parameter, and 'exp(k[1])' of a
  # partly observed k as an expression of data)
  d <- data.frame(x = c(-1.5, -0.5, 0.25, 1, 2))
  fit <- function(multiplier, data, model_syntax = "model{ for(i in 1:N_mu){ y[i] ~ dnorm(mu[i], 1) } }",
                  monitor = NULL){
    coefficient <- prior("spike", list(1))
    attr(coefficient, "multiply_by") <- multiplier
    JAGS_fit(model_syntax, data = c(list(y = rep(0, 5)), data), formula_list = list(mu = ~ x),
             formula_data_list = list(mu = d),
             formula_prior_list = list(mu = list(intercept = prior("spike", list(0)), x = coefficient)),
             add_parameters = c("mu", monitor), chains = 1, adapt = 100, burnin = 100, sample = 100,
             seed = 1, silent = TRUE)
  }
  for(case in list(list(multiplier = "exp(k)", value = 2, data = list(k = log(2))),
                   list(multiplier = "k + 1", value = log(2) + 1, data = list(k = log(2))),
                   list(multiplier = "exp(0)", value = 1, data = list()))){
    draws <- as.matrix(coda::as.mcmc.list(fit(case$multiplier, case$data)))
    ratio <- draws[, paste0("mu[", 1:5, "]")] / matrix(d$x, nrow(draws), 5L, byrow = TRUE)
    expect_lt(max(abs(ratio - case$value)), 1e-12, label = case$multiplier)
  }
  draws <- as.matrix(coda::as.mcmc.list(fit("exp(k[1])", list(k = c(NA, 1)),
    "model{ k[1] ~ dnorm(0, 1)\n for(i in 1:N_mu){ y[i] ~ dnorm(mu[i], 1) } }", monitor = "k")))
  ratio <- draws[, paste0("mu[", 1:5, "]")] / matrix(d$x, nrow(draws), 5L, byrow = TRUE)
  expect_lt(max(abs(ratio - exp(draws[, "k[1]"]))), 1e-12 * max(exp(draws[, "k[1]"])))
  expect_gt(stats::sd(draws[, "k[1]"]), 0)
})

test_that("generated nodes keep the law and the bounds that their emitter gives them", {

  # the Gamma(df/2, df/2) scale of a multivariate t prior is atom-free
  # (be444773 refused 'prior_par_s_tau - 1')
  tau <- list(tau = prior("mt", list(0, 1, 5, 3)))
  for(multiplier in c("prior_par_s_tau", "prior_par_s_tau - 1")){
    fit <- .dil_multiplier_fit(multiplier, prior_list = tau)
    expect_s3_class(fit, "BayesTools_fit")
    expect_identical(.dil_fit_table(fit)$geometry$compulsory_terms, "q", info = multiplier)
  }
  # the weight exp(X) of a log-scale weight X ~ Uniform(-3, -2) lies in
  # [exp(-3), exp(-2)], so log(omega[2] - 0.04) is defined and negative
  # (be444773 gave the weight the support (0, Inf))
  weights <- list(bias = prior_weightfunction("one-sided", 0.05,
                                               wf_independent(prior("uniform", list(-3, -2)), "log_omega")))
  fit <- .dil_multiplier_fit("log(omega[2] - 0.04)", prior_list = weights)
  expect_s3_class(fit, "BayesTools_fit")
  expect_identical(.dil_fit_table(fit)$geometry$compulsory_terms, "q")
  # the zero flag of exp(log_omega[2]) comes from the law of log_omega[2]: on
  # [-1000, -900] exp() underflows to 0 on every draw, which the law does not
  # rule out, and the guard refuses the positive weight as a multiplier (at
  # 24b7cc67 the weight was zero-free and q compulsory)
  far <- list(bias = prior_weightfunction("one-sided", 0.05,
                                          wf_independent(prior("uniform", list(-1000, -900)), "log_omega")))
  expect_false(.bt_prior_node_owner("omega[2]", weights)$law$zero)
  expect_identical(.bt_prior_node_owner("omega[2]", far)$law$zero, NA)
  .dil_expect_guard(.dil_multiplier_fit("omega[2]", prior_list = far), "omega[2]", "exp(log_omega[2])",
                    probability = "1 (above 1e-12)")
})

test_that("the allocations of a budget carry the laws of their Gamma draws and ratios", {

  # one gated unit x and an always-open unit z: the allocation of z is 1 when
  # x is closed and Beta(alpha, alpha) when both are open, where the ratio of
  # Gamma(0.01, 1) draws reaches exactly 0 and 1 in double precision (at
  # 24b7cc67 the laws of shape 0.01 were zero-free with the points 0 and 1
  # only, while JAGS draws exact zeros and ones)
  set.seed(28)
  d <- data.frame(x = stats::rnorm(80))
  d$z <- d$x + stats::rnorm(80, sd = 0.6)
  laws <- function(shape){
    budget <- prior_R2(terms = c("x", "z"), inclusion = list(x = prior("spike", list(0.5))),
                       allocation = R2_dirichlet(shape), model = R2_model(sigma = 1), dilution = 2)
    output <- JAGS_formula(~ x + z, "mu", d, list(intercept = prior("normal", list(0, 1)), R2 = budget))
    lapply(1:2, function(i){
      owner <- .bt_prior_node_owner(paste0("mu_R2_allocation[", i, "]"), output$prior_list)
      list(zero = .bt_random_effect_node_zero_mass(owner), points = owner$law$support$points)
    })
  }
  small <- laws(0.01)
  expect_identical(lapply(small, `[[`, "zero"), list(TRUE, NA))
  expect_identical(lapply(small, `[[`, "points"), list(c(0, 1), c(0, 1)))
  one <- laws(1)
  expect_identical(lapply(one, `[[`, "zero"), list(TRUE, FALSE))
  expect_identical(lapply(one, `[[`, "points"), list(0, 1))

  # as multipliers of a term of another formula's diluted budget: the
  # allocations of R2_dirichlet(1) are positive and vary, those of
  # R2_dirichlet(0.01) can be exactly zero, while that budget itself fits
  d$q <- d$x - d$z + stats::rnorm(80, sd = 0.35)
  d$w1 <- stats::rnorm(80)
  d$w2 <- stats::rnorm(80)
  fit <- function(shape){
    coefficient <- prior("spike", list(1))
    attr(coefficient, "multiply_by") <- "eta_R2_allocation[1]"
    budget <- prior_R2(terms = c("x", "z"), inclusion = prior("spike", list(0.5)), model = R2_model(sigma = 1),
                       dilution = 2)
    other <- prior_R2(terms = c("w1", "w2"), allocation = R2_dirichlet(shape), model = R2_model(sigma = 1))
    tryCatch(JAGS_fit(
      "model{ for(i in 1:N_mu){ y[i] ~ dnorm(mu[i] + eta[i], 1) } }", data = list(y = rep(0, 80)),
      formula_list = list(mu = ~ x + z + q, eta = ~ w1 + w2), formula_data_list = list(mu = d, eta = d),
      formula_prior_list = list(mu = list(intercept = prior("normal", list(0, 1)), R2 = budget, q = coefficient),
                                eta = list(intercept = prior("normal", list(0, 1)), R2 = other)),
      chains = 1, adapt = 100, burnin = 100, sample = 100, seed = 854, silent = TRUE), error = identity)
  }
  positive <- fit(1)
  expect_identical(.dil_fit_table(positive)$geometry$compulsory_terms, "q")
  expect_identical(attr(positive, "prior_list")$mu_R2$gates$dilution$multipliers[["eta_R2_allocation[1]"]]$law,
                   "uncertain")
  .dil_expect_guard(fit(0.01), "eta_R2_allocation[1]", "eta_R2_allocation[1]")
  unscaled <- JAGS_formula(~ w1 + w2, "eta", d, list(intercept = prior("normal", list(0, 1)), R2 = prior_R2(
    terms = c("w1", "w2"), allocation = R2_dirichlet(0.01), model = R2_model(sigma = 1))))
  expect_true(is.list(unscaled$prior_list$eta_R2))
})

test_that("generated precisions, selection weights and inverse logits keep their established variation", {

  # (at 24b7cc67 each varying case was refused as a multiplier whose constancy
  # was not established, and ilogit() was not an operation of the table)
  uncertain <- function(fit){
    expect_identical(.dil_fit_table(fit)$geometry$compulsory_terms, "q")
    expect_identical(attr(fit, "prior_list")$mu_R2$gates$dilution$multipliers[[1L]]$law, "uncertain")
  }
  constant <- function(fit, value){
    expect_identical(.dil_fit_table(fit)$geometry$compulsory_terms, character())
    expect_identical(attr(fit, "prior_list")$mu_R2$gates$dilution$multipliers[[1L]], list(law = "constant", value = value))
  }
  uncertain(.dil_multiplier_fit("ilogit(s)", prior_list = list(s = prior("uniform", list(-2, 2)))))
  # the diagonal of the precision of a multivariate normal prior with the
  # scale s is 1 / s^2: varying on [0.25, 1] for s ~ Uniform(1, 2), 0.25 for
  # s = 2; off the diagonal it is 0
  mnormal <- function(scale) list(beta = prior("mnormal", list(0, expression(s), 3)), s = scale)
  uncertain(.dil_multiplier_fit("prior_par2_beta[1,1]", prior_list = mnormal(prior("uniform", list(1, 2)))))
  constant(.dil_multiplier_fit("prior_par2_beta[1,1]", prior_list = mnormal(prior("point", list(2)))), 0.25)
  zero <- .dil_multiplier_fit("prior_par2_beta[1,2]", prior_list = mnormal(prior("gamma", list(2, 2))))
  expect_identical(attr(zero, "prior_list")$mu_R2$gates$dilution$multipliers[[1L]], list(law = "zero", value = 0))
  # the weights of a mixture of cumulative weight functions: the reference
  # weight is 1 in every branch, the next varies, with and without nested
  # weights
  coarse <- prior_weightfunction("one-sided", c(0.05, 0.2))
  fine <- prior_weightfunction("one-sided", c(0.01, 0.05, 0.2))
  mixture <- list(bias = prior_mixture(list(coarse, fine)))
  constant(.dil_multiplier_fit("omega[1]", prior_list = mixture), 1)
  for(nested in c(FALSE, TRUE)){
    uncertain(.dil_multiplier_fit("omega[2]", prior_list = mixture, sampler_nested_weights = nested))
  }
  # the canonical node of a PEESE prior written under another key
  uncertain(.dil_multiplier_fit("PEESE", prior_list = list(aux = prior_PEESE("normal", list(0, 1)))))
})

test_that("the coefficient of a compulsory intercept is guarded", {

  # an intercept prior has no multiplier: its role is that of its prior, and
  # a compulsory intercept whose double can be exactly zero is refused (at
  # 24b7cc67 a Gamma(0.01, 1) intercept was compulsory, while JAGS draws exact
  # zeros from it)
  set.seed(28)
  d <- data.frame(x = stats::rnorm(80))
  d$z <- d$x + stats::rnorm(80, sd = 0.6)
  budget <- prior_R2(terms = c("x", "z"), inclusion = prior("spike", list(0.5)), model = R2_model(sigma = 1),
                     dilution = 2)
  fit <- function(intercept){
    tryCatch(JAGS_fit(
      "model{ for(i in 1:N_mu){ y[i] ~ dnorm(mu[i], 1) } }", data = list(y = rep(0, 80)),
      formula_list = list(mu = ~ x + z), formula_data_list = list(mu = d),
      formula_prior_list = list(mu = list(intercept = intercept, R2 = budget)),
      chains = 1, adapt = 100, burnin = 100, sample = 100, seed = 854, silent = TRUE), error = identity)
  }
  condition <- fit(prior("gamma", list(0.01, 1)))
  expect_s3_class(condition, "BayesTools_R2_unavailable")
  expect_match(conditionMessage(condition), paste0(
    "Dilution of the R-squared budget 'R2' needs the term 'intercept' to be present on every draw with a ",
    "coefficient that varies in the double-precision arithmetic of the model, but the coefficient of the term ",
    "(its prior's draw), with the factor 'mu_intercept' taking values in [0, Inf], can be exactly zero"), fixed = TRUE)
  expect_s3_class(fit(prior("gamma", list(2, 2))), "BayesTools_fit")
  # a point intercept adds no direction and is not guarded
  expect_s3_class(fit(prior("spike", list(1e-320))), "BayesTools_fit")
})

test_that("a coefficient or multiplier whose prior has expression parameters has its family's law given them", {

  # (the guard bounds the law of such a node given a box of its parameters:
  # at 8193b36e only a normal or t prior centred at zero had a law, so
  # another location and a gamma rate were refused; 14e9cbfb fitted them)
  half <- prior("normal", list(0, 1), list(0, Inf))
  normal <- prior("normal", list(0, 1))
  for(coefficient in list(prior("normal", list(0, expression(tau))), prior("normal", list(0, expression(2 * tau))),
                          prior("t", list(0, expression(tau), 3)),
                          prior("normal", list(0, expression(tau)), list(0, Inf)),
                          prior("normal", list(1, expression(tau))),
                          prior("normal", list(expression(m), expression(tau))),
                          prior("cauchy", list(expression(m), expression(tau))))){
    fit <- .dil_multiplier_fit(NULL, prior_list = list(tau = half, m = normal), coefficient = coefficient)
    expect_identical(.dil_fit_table(fit)$geometry$compulsory_terms, "q", info = print(coefficient, silent = TRUE))
  }
  fit <- .dil_multiplier_fit("2", prior_list = list(tau = half), coefficient = prior("normal", list(0, expression(tau))))
  expect_identical(.dil_fit_table(fit)$geometry$compulsory_terms, "q")
  rate <- prior("gamma", list(2, 2))
  for(case in list(list(multiplier = "s", s = prior("normal", list(0, expression(tau))), deps = c("s", "tau")),
                   list(multiplier = "s", s = prior("gamma", list(2, expression(r))), deps = c("s", "r")),
                   list(multiplier = "s", s = prior("exp", list(expression(r))), deps = c("s", "r")),
                   list(multiplier = "s", s = prior("lognormal", list(expression(m), expression(tau))),
                        deps = c("s", "m", "tau")))){
    fit <- .dil_multiplier_fit(case$multiplier, prior_list = list(tau = half, m = normal, r = rate, s = case$s))
    expect_identical(.dil_fit_table(fit)$geometry$compulsory_terms, "q", info = case$s$distribution)
    expect_identical(attr(fit, "prior_list")$mu_R2$gates$dilution$multipliers[["s"]],
                     list(law = "uncertain", deps = case$deps), info = case$s$distribution)
  }
  # the law: a conditional leaf of the family JAGS draws from, with the
  # location and the precision that the prior syntax writes
  law <- .bt_R2_prior_node_law(prior("normal", list(1, expression(tau))), NA_character_, node = "b")
  expect_identical(law$kind, "law")
  expect_identical(law$components[[1L]]$expr, quote(x))
  leaf <- law$components[[1L]]$leaves$x
  expect_identical(leaf$dep, "b")
  expect_identical(leaf$conditional[c("family", "standard", "truncation")],
                   list(family = "location_scale", standard = "normal", truncation = c(-Inf, Inf)))
  expect_identical(leaf$conditional$parameters, list(location = 1, precision = quote(1/pow(tau, 2))))
  # the other families and truncations have their laws given the parameters
  # (at 654172a3 each was undecided and refused; 14e9cbfb fitted them): a
  # Laplace prior by its rate, an inverse gamma prior by its scale, gamma
  # and beta priors by expression shapes, and a truncated normal divided by a
  # lower bound on the mass that its truncation retains
  for(declared in list(prior("normal", list(0, expression(tau)), list(1, Inf)),
                       prior("normal", list(1, expression(tau)), list(0, Inf)),
                       prior("beta", list(expression(a), 2)), prior("gamma", list(expression(a), 2)),
                       prior("invgamma", list(2, expression(b))), prior("laplace", list(0, expression(b))))){
    expect_identical(.bt_R2_prior_node_law(declared, NA_character_, node = "b")$kind, "law",
                     info = declared$distribution)
  }
  shape <- prior("uniform", list(1, 2))
  for(coefficient in list(prior("laplace", list(0, expression(b))), prior("invgamma", list(2, expression(b))),
                          prior("gamma", list(expression(a), 2)), prior("beta", list(expression(a), 2)),
                          prior("normal", list(1, expression(tau)), list(0, Inf)),
                          prior("normal", list(0, expression(tau)), list(1, Inf)))){
    fit <- .dil_multiplier_fit(NULL, prior_list = list(tau = half, a = shape, b = rate), coefficient = coefficient)
    expect_identical(.dil_fit_table(fit)$geometry$compulsory_terms, "q", info = print(coefficient, silent = TRUE))
  }
  # refused where the doubles can be zero: a beta coefficient whose shape can
  # be small (with a ~ Gamma(2, 2), P(draw < 2^-1021) is about 4 / 709.7^2 =
  # 8e-6), and a truncated normal whose location is 1e4 to 1e5 standard
  # deviations below the truncation (JAGS draws m + y
  # with y >= -m on the grid of the doubles near -m: exactly 0 with
  # probability up to about 7e-7); at 654172a3 both were refused as
  # undecided, 14e9cbfb fitted them
  for(case in list(list(a = rate, coefficient = prior("beta", list(expression(a), 2)), values = "[0, 1]"),
                   list(m = prior("uniform", list(-1e5, -1e4)),
                        coefficient = prior("normal", list(expression(m), 1), list(0, Inf)), values = "[0, Inf]"))){
    condition <- .dil_multiplier_fit(NULL, prior_list = case[setdiff(names(case), c("coefficient", "values"))],
                                     coefficient = case$coefficient)
    expect_s3_class(condition, "BayesTools_R2_unavailable")
    expect_match(conditionMessage(condition), paste0(
      "but the coefficient of the term (its prior's draw), with the factor 'mu_q' taking values in ", case$values,
      ", can be exactly zero"), fixed = TRUE)
  }
  # a scale whose precision overflows on its whole support (at 24b7cc67 q was
  # compulsory; at 14e9cbfb the fit failed in JAGS)
  condition <- .dil_multiplier_fit(NULL, prior_list = list(tau = prior("uniform", list(1e-200, 2e-200))),
                                   coefficient = prior("normal", list(0, expression(tau))))
  expect_s3_class(condition, "BayesTools_R2_unavailable")
  expect_match(conditionMessage(condition), paste0(
    "but the law of its coefficient's prior is not established in double precision (prior's parameters ",
    "('1/pow(tau, 2)') are not finite positive doubles on any box of their nodes)"), fixed = TRUE)

  # the conditional bounds against exact probabilities at the worst corner
  # of a parameter box: a normal ball |x| < m is at most 2 m dnorm(0) / s1
  # whatever the location, a lower tail is largest at the smallest location,
  # and a gamma lower tail at the largest rate
  location_scale <- list(family = "location_scale", standard = "normal", df = Inf, truncation = c(-Inf, Inf))
  row <- list(level = 0, tail = 0, ranges = list(location = c(-1, 2), precision = c(1 / 9, 4)))
  m <- 1e-6
  expect_lt(abs(.bt_R2_conditional_mass(location_scale, row, -m, m) / (2 * stats::pnorm(m / 0.5) - 1) - 1), 1e-8)
  expect_lt(abs(.bt_R2_conditional_mass(location_scale, row, -Inf, -40) / stats::pnorm((-40 + 1) / 3) - 1), 1e-8)
  gamma_law <- list(family = "gamma", truncation = c(0, Inf))
  row <- list(level = 0, tail = 0, ranges = list(shape = c(2, 2), rate = c(0.5, 4)))
  expect_lt(abs(.bt_R2_conditional_mass(gamma_law, row, 0, 1e-3) / stats::pgamma(1e-3, 2, rate = 4) - 1), 1e-8)
  expect_lt(abs(.bt_R2_conditional_mass(gamma_law, row, 50, Inf) /
                  stats::pgamma(50, 2, rate = 0.5, lower.tail = FALSE) - 1), 1e-8)
  # a lognormal law on the logarithms of the ends, rounded outwards
  lognormal <- list(family = "lognormal", standard = "normal", df = Inf, truncation = c(0, Inf))
  row <- list(level = 0, tail = 0, ranges = list(location = c(-1, 0), precision = c(1, 4)))
  for(ends in list(c(0, 0.1), c(5, Inf))){
    exact <- max(stats::plnorm(ends[[2L]], -1, c(0.5, 1)) - stats::plnorm(ends[[1L]], -1, c(0.5, 1)),
                 stats::plnorm(ends[[2L]], 0, c(0.5, 1)) - stats::plnorm(ends[[1L]], 0, c(0.5, 1)))
    mass <- .bt_R2_conditional_mass(lognormal, row, ends[[1L]], ends[[2L]])
    expect_gte(mass, exact)
    expect_lt(mass / exact - 1, 1e-8)
  }

  # the real quotient by a nonzero denominator of one sign whose support
  # reaches zero has the sign of the numerator (unbounded otherwise, so that
  # its square root is undefined)
  leaves <- list(t = .bt_R2_leaf(prior = half, dep = "t", name = "t"))
  state <- .bt_R2_real_state(quote(1 / sqrt(1 / pow(t, 2))), leaves)
  expect_false(state$zero)
  expect_identical(state$iv[c("lo", "hi")], list(lo = 0, hi = Inf))
  expect_identical(.bt_R2_real_quotient_signs(.bt_iv(-2, -1), .bt_iv(0, 3))[c("lo", "hi")], list(lo = -Inf, hi = 0))
  expect_identical(.bt_R2_real_quotient_signs(.bt_iv(-2, 1), .bt_iv(-3, 0))[c("lo", "hi")], list(lo = -Inf, hi = Inf))
})

test_that("a coefficient continuous given its prior's parameters varies under a multiplier that shares them", {

  # (given tau, a normal(0, tau) coefficient is continuous, so its product
  # with tau varies; at 8193b36e the shared node tau left that undecided and
  # refused it, 14e9cbfb fitted it)
  half <- prior("normal", list(0, 1), list(0, Inf))
  for(multiplier in c("tau", "1 / tau", "2 * tau")){
    fit <- .dil_multiplier_fit(multiplier, prior_list = list(tau = half),
                               coefficient = prior("normal", list(0, expression(tau))))
    expect_identical(.dil_fit_table(fit)$geometry$compulsory_terms, "q", info = multiplier)
    expect_identical(attr(fit, "prior_list")$mu_R2$gates$dilution$multipliers[[multiplier]],
                     list(law = "uncertain", deps = "tau"), info = multiplier)
  }
  # the multiplier of the coefficient's own node stays refused, also with
  # an expression prior; a point coefficient at 'tau' times '1 / tau' is the
  # coefficient (1 / tau) * tau, 1 in the reals, which its doubles are not
  # established to be (at 654172a3 refused as sharing the coefficient's node)
  reason <- c(rep(paste0(
    "has a coefficient that varies, but its multiplier '1 / mu_q' ('multiply_by') is an expression that shares a ",
    "node with the prior of the term's coefficient, or whose dependence on that prior is not established"), 2L),
    paste0("is a constant offset, but its multiplier '1 / tau' ('multiply_by') times its point prior's location ",
           "'tau' is an expression whose value the laws of its nodes establish to be nonzero but not to be constant ",
           "or to vary"))
  message <- paste0(
    "Dilution of the R-squared budget 'R2' needs to know whether the term 'q' ", reason, ". Give the multiplier as ",
    "one number, as a parameter with a declared prior, or as model data of JAGS_fit(); or set 'dilution' = 0.")
  cases <- list(list("1 / mu_q", prior("normal", list(0, expression(tau)))),
                list("1 / mu_q", prior("gamma", list(2, expression(tau)))),
                list("1 / tau", prior("point", list(expression(tau)))))
  for(i in seq_along(cases)){
    condition <- .dil_multiplier_fit(cases[[i]][[1L]], prior_list = list(tau = half), coefficient = cases[[i]][[2L]])
    expect_s3_class(condition, "BayesTools_R2_unavailable")
    expect_identical(conditionMessage(condition), message[[i]])
  }
  # the role alone: the coefficient's prior continuous given its parameters
  # and the multiplier's dependence established without the coefficient
  law <- list(law = "uncertain", deps = "tau")
  context <- list(stored = list(tau = law, "(tau) * (tau)" = law))
  scaled <- function(prior, multiplier){
    attr(prior, "multiply_by") <- multiplier
    prior
  }
  expect_identical(.bt_R2_dilution_prior_role(scaled(prior("normal", list(0, expression(tau))), "tau"), context,
                                              "mu_q"), "compulsory")
  # (a point coefficient at 'tau' times 'tau' is the point 1 times the
  # multiplier '(tau) * (tau)', whose law the fit records)
  expect_identical(.bt_R2_dilution_prior_role(scaled(prior("point", list(expression(tau))), "tau"), context,
                                              "mu_q"), "compulsory")
  context$stored$tau <- list(law = "uncertain", deps = NA_character_)
  expect_identical(attr(.bt_R2_dilution_prior_role(scaled(prior("normal", list(0, expression(tau))), "tau"), context,
                                                   "mu_q"), "question"), "varies")
})

test_that("the interval arithmetic of the guard: double steps, undefined corners, abs() and powers", {

  # the double next to the smallest normal, in both directions (at 24b7cc67
  # the downward step returned the smallest normal itself)
  expect_identical(.bt_double_step(2^-1022, FALSE), 2^-1022 - 2^-1074)
  expect_identical(.bt_double_step(2^-1022 - 2^-1074, TRUE), 2^-1022)
  expect_identical(.bt_double_step(2^-1022, TRUE), 2^-1022 + 2^-1074)
  expect_identical(.bt_double_step(1, FALSE), 1 - 2^-53)
  expect_identical(.bt_double_step(0, FALSE), -2^-1074)
  # an undefined corner (0 * Inf) is not taken for 0: the infinite operand
  # is a bad intermediate
  leaves <- list(s = .bt_R2_leaf(prior = prior("gamma", list(2, 2)), dep = "s", name = "s"),
                 t = .bt_R2_leaf(prior = prior("beta", list(2, 2)), dep = "t", name = "t"))
  evaluated <- .bt_R2_evaluate(quote(t * s + 1), list(s = c(1, Inf), t = c(0, 1)), leaves)
  expect_true(evaluated$bad)
  expect_false(.bt_R2_evaluate(quote(t * s + 1), list(s = c(1, 2), t = c(0.5, 1)), leaves)$bad)
  # 0 * s is exactly 0 for every finite s, which is no underflow
  evaluated <- .bt_R2_evaluate(quote(0 * s + 1), list(s = c(1, 2)), leaves)
  expect_false(evaluated$bad)
  expect_identical(evaluated$iv[c("lo", "hi")], list(lo = 1, hi = 1))
  # abs() of an interval across zero reaches 0
  expect_identical(.bt_iv_abs(.bt_iv(-1, 2))[c("lo", "hi")], list(lo = 0, hi = 2))
  # x ^ 0 of a node whose law is not established is not folded to 1
  condition <- .dil_multiplier_fit("m ^ 0")
  expect_s3_class(condition, "BayesTools_R2_unavailable")
  expect_identical(conditionMessage(condition), .dil_multiplier_message(
    "m ^ 0", "an expression of 'm', which is neither a parameter with a declared prior nor model data"))
})

test_that("a prior written under its canonical name owns that name, not its list key", {

  # list(aux = prior_PET(...)) writes the node 'PET'; the node 'aux' is the
  # model's (here the constant 0), whose law no declared prior gives (at
  # be444773 'aux' had the law of the PET prior, which made q compulsory)
  pet <- list(aux = prior_PET("normal", list(0, 1)))
  set.seed(28)
  d <- data.frame(x = stats::rnorm(80))
  d$z <- d$x + stats::rnorm(80, sd = 0.6)
  d$q <- d$x - d$z + stats::rnorm(80, sd = 0.35)
  budget <- prior_R2(terms = c("x", "z"), inclusion = prior("spike", list(0.5)), model = R2_model(sigma = 1),
                     dilution = 2)
  fit <- function(multiplier){
    coefficient <- prior("spike", list(1))
    attr(coefficient, "multiply_by") <- multiplier
    tryCatch(JAGS_fit(
      "model{ aux <- 0\n for(i in 1:N_mu){ y[i] ~ dnorm(mu[i], 1) } }", data = list(y = rep(0, 80)),
      prior_list = pet, formula_list = list(mu = ~ x + z + q), formula_data_list = list(mu = d),
      formula_prior_list = list(mu = list(intercept = prior("normal", list(0, 1)), R2 = budget, q = coefficient)),
      chains = 1, adapt = 100, burnin = 100, sample = 100, seed = 854, silent = TRUE), error = identity)
  }
  condition <- fit("aux")
  expect_s3_class(condition, "BayesTools_R2_unavailable")
  expect_identical(conditionMessage(condition), .dil_multiplier_message("aux",
                                                                        "neither a parameter with a declared prior nor model data"))
  # the node 'PET' keeps the law of the prior (a half-normal: positive)
  pet_fit <- fit("PET")
  expect_s3_class(pet_fit, "BayesTools_fit")
  expect_identical(.dil_fit_table(pet_fit)$geometry$compulsory_terms, "q")
  expect_identical(attr(pet_fit, "prior_list")$mu_R2$gates$dilution$multipliers$PET$law, "uncertain")
  # the owner of a node, also for weight functions and bias mixtures
  owner <- function(node, prior_list) .bt_prior_node_owner(node, prior_list)$owner
  expect_null(owner("aux", pet))
  expect_identical(owner("PET", pet), "aux")
  expect_null(owner("PEESE", pet))
  peese <- list(PEESE = prior_PEESE("normal", list(0, 1)))
  expect_identical(owner("PEESE", peese), "PEESE")
  weights <- list(bias = prior_weightfunction("one-sided", 0.05))
  expect_null(owner("bias", weights))
  expect_identical(owner("omega[2]", weights), "bias")
  mixture <- list(bias = prior_mixture(list(prior_weightfunction("one-sided", 0.05), prior_PET("normal", list(0, 1)))))
  expect_null(owner("bias", mixture))
  expect_identical(owner("PET", mixture), "bias")
  expect_identical(owner("bias_indicator", mixture), "bias")
})

test_that("a formula whose multiplier names a node another formula generates binds in either order", {

  # (at be444773 the order mu, eta stopped with the unclassed error 'argument
  # must be coercible to non-negative integer': the factor levels of eta were
  # not bound when mu read the law of its Gamma scale)
  set.seed(28)
  d <- data.frame(x = stats::rnorm(80))
  d$z <- d$x + stats::rnorm(80, sd = 0.6)
  d$q <- d$x - d$z + stats::rnorm(80, sd = 0.35)
  d$f <- factor(rep(letters[1:4], length.out = 80))
  coefficient <- prior("spike", list(1))
  attr(coefficient, "multiply_by") <- "prior_par_s_eta_f"
  budget <- prior_R2(terms = c("x", "z"), inclusion = prior("spike", list(0.5)), model = R2_model(sigma = 1),
                     dilution = 2)
  formulas <- list(mu = ~ x + z + q, eta = ~ f)
  priors <- list(mu = list(intercept = prior("normal", list(0, 1)), R2 = budget, q = coefficient),
                 eta = list(intercept = prior("normal", list(0, 1)),
                            f = prior_factor("mt", list(0, 1, 5), contrast = "meandif")))
  tables <- function(priors) lapply(list(c("mu", "eta"), c("eta", "mu")), function(order){
    fit <- JAGS_fit("model{ for(i in 1:N_mu){ y[i] ~ dnorm(mu[i] + eta[i], 1) } }", data = list(y = rep(0, 80)),
                    formula_list = formulas[order], formula_data_list = list(mu = d, eta = d)[order],
                    formula_prior_list = priors[order], chains = 1, adapt = 100, burnin = 100, sample = 100,
                    seed = 854, silent = TRUE)
    expect_s3_class(fit, "BayesTools_fit")
    attr(fit, "prior_list")$mu_R2$gates$dilution
  })
  explicit <- tables(priors)
  expect_identical(explicit[[1L]], explicit[[2L]])
  expect_identical(explicit[[1L]]$geometry$compulsory_terms, "q")
  expect_identical(.bt_formula_fixed_references(c("mu", "eta"), priors), list(mu = "eta", eta = character()))
  # the factor prior given as the default of factor terms (at 24b7cc67 the
  # order mu, eta was refused: the reference was found from the prior keys
  # before the defaults resolved)
  defaults <- priors
  names(defaults$eta)[names(defaults$eta) == "f"] <- "__default_factor"
  implicit <- tables(defaults)
  expect_identical(implicit[[1L]], explicit[[1L]])
  expect_identical(implicit[[2L]], explicit[[1L]])
  expect_identical(.bt_formula_fixed_references(c("mu", "eta"), defaults, formulas, list(mu = d, eta = d)),
                   list(mu = "eta", eta = character()))
})

test_that("JAGS_formula_draws() decides the multiplier laws of a first compilation from the model data", {

  # (be444773 compiled fresh draws without the supplied model data and refused
  # the datum 'k')
  set.seed(28)
  d <- data.frame(x = stats::rnorm(80))
  d$z <- d$x + stats::rnorm(80, sd = 0.6)
  d$q <- d$x - d$z + stats::rnorm(80, sd = 0.35)
  coefficient <- prior("spike", list(1))
  attr(coefficient, "multiply_by") <- "k"
  budget <- prior_R2(terms = c("x", "z"), inclusion = prior("spike", list(0.5)), model = R2_model(sigma = 1),
                     dilution = 2)
  priors <- list(intercept = prior("normal", list(0, 1)), R2 = budget, q = coefficient)
  fit <- JAGS_fit("model{ for(i in 1:N_mu){ y[i] ~ dnorm(mu[i], 1) } }", data = list(y = rep(0, 80), k = 2),
                  formula_list = list(mu = ~ x + z + q), formula_data_list = list(mu = d),
                  formula_prior_list = list(mu = priors), chains = 1, adapt = 100, burnin = 100, sample = 100,
                  seed = 854, silent = TRUE)
  expect_s3_class(fit, "BayesTools_fit")
  draws <- as.matrix(coda::as.mcmc.list(fit))
  fresh <- JAGS_formula_draws(draws, ~ x + z + q, "mu", d, priors, model_data = list(k = 2))
  fitted_table <- attr(fit, "prior_list")$mu_R2$gates$dilution
  expect_identical(attr(fresh, "formula_design")$mu$prior_list$mu_R2$gates$dilution$multipliers,
                   list(k = list(law = "constant", value = 2)))
  expect_identical(attr(fresh, "formula_design")$mu$prior_list$mu_R2$gates$dilution$log_slab, fitted_table$log_slab)
  # the replay of the design that the draws carry
  attr(draws, "formula_design") <- attr(fit, "formula_design")
  carried <- JAGS_formula_draws(draws, ~ x + z + q, "mu", d, priors, model_data = list(k = 2))
  expect_identical(attr(carried, "formula_design")$mu$prior_list$mu_R2$gates$dilution$log_slab, fitted_table$log_slab)
  # without the model data the law of 'k' is not known
  attr(draws, "formula_design") <- NULL
  expect_error(JAGS_formula_draws(draws, ~ x + z + q, "mu", d, priors), class = "BayesTools_R2_unavailable")
})

test_that("an ungated term of a spiked budget is selected in every slab configuration", {

  # one fair gate x1 and an ungated u with residual correlation 0.9:
  # P(x1 open | slab) = 0.19 / 1.19, not 1/2
  d <- R2_oracle_pair(60, 0.9, seed = 41)
  names(d) <- c("x1", "u")
  output <- .dil_bind(~ x1 + u, d, .dil_budget(list(x1 = prior("spike", list(0.5))), total = .dil_spike(0.5)))
  table <- .dil_table(output)
  expect_identical(table$always_open, "u")
  expect_lt(abs(exp(table$log_slab[[2L]]) - 0.19 / 1.19), 1e-12)
  design <- .dil_design(~ x1 + u, d)
  reference <- R2_oracle_law(design$X, design$columns["x1"], design$intercept, always = design$columns["u"],
                             omega = 1, pi = 0.5)
  expect_lt(.dil_max_abs(exp(table$log_slab), reference$slab), 1e-12)
  core <- output$prior_list$mu_R2
  expect_lt(.dil_max_abs(unname(.bt_R2_gate_marginals(core$gates, core$terms)$open), c(0.5 * 0.19 / 1.19, 0.5)), 1e-12)

  # a partly absorbed factor keeps its reduced residual subspace
  set.seed(42)
  f <- factor(sample(c("a", "b", "c", "d"), 80, replace = TRUE))
  d <- data.frame(f = f, x = stats::rnorm(80) + (f == "b"), fa = as.numeric(f == "a"))
  table <- .dil_table(.dil_bind(~ f + x + fa, d, .dil_budget(terms = c("f", "x")),
                                priors = list(intercept = prior("normal", list(0, 1)), fa = prior("normal", list(0, 1)))))
  expect_identical(table$geometry$blocks$rank, c(2, 1))
  expect_identical(table$geometry$blocks$columns, c(3L, 1L))
  design <- .dil_design(~ f + x + fa, d)
  reference <- R2_oracle_law(design$X, design$columns[c("f", "x")], c(design$intercept, design$columns$fa),
                             omega = 1, pi = c(0.5, 0.5))
  expect_lt(.dil_max_abs(exp(table$log_slab), reference$slab), 1e-12)
})

test_that("base laws: fixed, per-term and shared-rate configuration masses, sizes and marginals", {

  set.seed(51)
  d <- R2_oracle_pair(60, 0.7, seed = 51)
  d$x3 <- stats::rnorm(60) + 0.4 * d$x2
  design <- .dil_design(~ x1 + x2 + x3, d)
  grid <- as.matrix(expand.grid(rep(list(c(FALSE, TRUE)), 3)))
  cases <- list(
    list(inclusion = prior("spike", list(0.4)), reference = list(pi = rep(0.4, 3))),
    list(inclusion = list(x1 = prior("spike", list(0.2)), x2 = prior("spike", list(0.6)), x3 = prior("spike", list(0.9))),
         reference = list(pi = c(0.2, 0.6, 0.9))),
    list(inclusion = prior("beta", list(2, 3)), reference = list(a = 2, b = 3))
  )
  for(case in cases){
    core <- .dil_bind(~ x1 + x2 + x3, d, .dil_budget(case$inclusion, dilution = 1.5))$prior_list$mu_R2
    reference <- do.call(R2_oracle_law, c(list(design$X, design$columns, design$intercept, omega = 1.5), case$reference))
    # configuration mass B(a + k, b + K - k) / B(a, b) D^omega (or the
    # Bernoulli product), normalized
    expect_lt(.dil_max_abs(.bt_R2_gate_configuration_probability(core$gates, grid), reference$slab), 1e-12)
    expect_lt(.dil_max_abs(.bt_R2_gate_marginals(core$gates, core$terms)$open, colSums(grid * reference$slab)), 1e-12)
    # no spike and every term gated: the budget is on in a nonempty configuration
    expect_lt(abs(.bt_R2_gate_marginals(core$gates, core$terms)$budget - (1 - reference$slab[[1L]])), 1e-12)
    states <- .bt_R2_core_states(core, concentrations = FALSE)
    expect_lt(abs(states$empty - reference$slab[[1L]]), 1e-12)
  }
  # the model-size law of the shared rate: the weights of its Beta mixture
  rate <- .bt_R2_core_rate_law(core)
  size <- tapply(reference$slab, rowSums(grid), sum)
  expect_lt(abs(.dil_beta_mixture_mean(rate) - sum(size * (2 + 0:3) / (2 + 3 + 3))), 1e-12)
})

test_that("the protected spike: normalizer 0.73, budget odds and the laws of the total, shares, coefficients and rate", {

  d <- R2_oracle_pair(60, 0.9, seed = 61)
  output <- .dil_bind(~ x1 + x2, d, .dil_budget(total = .dil_spike(0.5)))
  priors <- output$prior_list
  core <- priors$mu_R2
  table <- core$gates$dilution
  expect_true(core$gates$truncated)
  # nonempty-slab normalizer (1 + 1 + 0.19) / 3
  expect_lt(abs(sum(exp(table$log_base + table$log_D)) - 0.73), 1e-12)
  expect_identical(.bt_R2_gate_marginals(core$gates, core$terms)$budget, 0.5)
  slab <- c(0, 1, 1, 0.19) / 3 / 0.73

  # the total: an atom at zero with the spike weight and Beta(1.5, 2) in every model
  expect_lt(abs(mcdf(core, 0.3) - (0.5 + 0.5 * stats::pbeta(0.3, 1.5, 2))), 1e-12)
  expect_lt(abs(mcdf(core, 0) - 0.5), 1e-12)

  # the share of x1 given that it is open: 1 alone, Beta(1, 1) with x2
  share <- .bt_R2_core_share_law(core, "x1")
  alone <- slab[[2L]] / (slab[[2L]] + slab[[4L]])
  expect_lt(abs(.dil_mixture_cdf(share, 0.25) - (1 - alone) * 0.25), 1e-12)
  expect_lt(abs(.dil_mixture_cdf(share, 1) - .dil_mixture_cdf(share, 1 - 1e-12) - alone), 1e-9)

  # the coefficient: closed with probability 0.5 + 0.5 P(x2 alone | slab), and
  # given each configuration the law of that model as a separate fit
  x1 <- priors$mu_x1
  closed <- 0.5 + 0.5 * slab[[3L]]
  expect_lt(abs(.bt_R2_term_states(x1)$atom - closed), 1e-14)
  submodel <- function(formula){
    .dil_bind(formula, d, .dil_budget(terms = c("x1", "x2"), inclusion = NULL, dilution = 0))$prior_list$mu_x1
  }
  q <- c(-0.8, -0.1, 0.2, 0.9)
  expected <- closed * (q >= 0) + 0.5 * slab[[2L]] * mcdf(submodel(~ x1), q) + 0.5 * slab[[4L]] * mcdf(submodel(~ x1 + x2), q)
  expect_lt(.dil_max_abs(mcdf(x1, q), expected), 1e-8)
})

test_that("the shared rate mixes the base size law under the spike and the tilted one under the slab", {

  set.seed(62)
  d <- data.frame(x = stats::rnorm(60))
  d$xd <- d$x
  core <- .dil_bind(~ x + xd, d, .dil_budget(prior("beta", list(1, 1)), total = .dil_spike(0.5)))$prior_list$mu_R2
  table <- core$gates$dilution
  # duplicates: no mass on both under the slab
  expect_identical(exp(table$log_slab), c(0, 0.5, 0.5, 0))
  # rate means: 0.625 under the spike (base masks 10, 01, 11: 1/4, 1/4, 1/2),
  # 0.5 under the slab
  rate <- .bt_R2_core_rate_law(core)
  expect_lt(abs(.dil_beta_mixture_mean(rate) - (0.5 * 0.625 + 0.5 * 0.5)), 1e-12)
  draws <- .bt_R2_core_draws(core, 40000)
  off <- draws[, "mu_R2_indicator"] == 0
  standard_error <- sqrt(stats::var(draws[off, "mu_R2_rate"]) / sum(off))
  expect_lt(abs(mean(draws[off, "mu_R2_rate"]) - 0.625), 5 * standard_error)
})

test_that("states, condition events, draws and pattern draws follow the table", {

  set.seed(71)
  d <- R2_oracle_pair(60, 0.8, seed = 71)
  d$x3 <- stats::rnorm(60) - 0.5 * d$x1
  budget <- .dil_budget(prior("beta", list(1.5, 1)), total = .dil_spike(0.6), dilution = 1,
                        terms = c("x1", "x2", "x3"), allocation = R2_dirichlet(c(x1 = 1, x2 = 0.5, x3 = 2)))
  output <- .dil_bind(~ x1 + x2 + x3, d, budget)
  core <- output$prior_list$mu_R2
  design <- .dil_design(~ x1 + x2 + x3, d)
  reference <- R2_oracle_law(design$X, design$columns, design$intercept, omega = 1, a = 1.5, b = 1,
                             nonempty = TRUE, on = 0.6)
  alpha <- c(x1 = 1, x2 = 0.5, x3 = 2)
  open <- as.matrix(reference[, c("x1", "x2", "x3")])

  # brute force: the states of the slab configurations with fixed gates and
  # a target term, aggregated by (open concentration, units, terms)
  brute <- function(fixed = NULL, target = NULL, rows = rep(TRUE, nrow(open)), mass = 1){
    keep <- rows
    for(term in names(fixed)) keep <- keep & open[, term] == fixed[[term]]
    A <- as.vector(open %*% replace(alpha, names(alpha) %in% target, 0))
    terms <- pmin(2, rowSums(open))
    prob <- reference$on / mass
    key <- paste(format(A, digits = 15), terms)
    nonempty <- keep & terms > 0 & prob > 0
    list(states = tapply(prob[nonempty], key[nonempty], sum), empty = sum(prob[keep & terms == 0]))
  }
  package <- function(states){
    key <- paste(format(states$A, digits = 15), states$terms)
    tapply(states$prob, key, sum)
  }
  for(spec in list(list(), list(fixed = c(x2 = TRUE), target = "x2"), list(fixed = c(x1 = FALSE, x3 = TRUE)))){
    states <- .bt_R2_core_states(core, fixed = spec$fixed, target = spec$target)
    expected <- brute(spec$fixed, spec$target)
    expect_identical(names(package(states)), names(expected$states))
    expect_lt(.dil_max_abs(package(states), expected$states), 1e-12)
    expect_lt(abs(states$off - 0.4), 1e-15)
  }

  # condition events: the probability of a pattern and the states given it
  mass <- .bt_R2_pattern_mass(core, c(x1 = TRUE, x2 = FALSE))
  expect_lt(abs(mass - sum(reference$on[open[, 1] & !open[, 2]])), 1e-12)
  conditioned <- .bt_R2_core_states(.bt_R2_condition_core(core, c(x1 = TRUE, x2 = FALSE)))
  expected <- brute(rows = open[, 1] & !open[, 2], mass = mass)
  expect_lt(.dil_max_abs(package(conditioned), expected$states), 1e-12)
  expect_identical(conditioned$off, 0)
  null <- .bt_R2_pattern_mass(core, c(x1 = FALSE), total = FALSE)
  expect_lt(abs(null - 0.4), 1e-15)

  # draws: joint (B, G) frequencies within five binomial standard errors
  n <- 40000
  set.seed(72)
  draws <- .bt_R2_core_draws(core, n)
  code <- draws[, c("mu_R2_gate[1]", "mu_R2_gate[2]", "mu_R2_gate[3]")] %*% c(1, 2, 4)
  joint <- c(reference$off, reference$on)
  cell <- 1 + code + 8 * draws[, "mu_R2_indicator"]
  frequency <- tabulate(cell, 16) / n
  expect_true(all(abs(frequency - joint) <= 5 * sqrt(joint * (1 - joint) / n)))
  expect_identical(unname(draws[, "mu_R2_open[2]"]), unname(draws[, "mu_R2_gate[2]"] * draws[, "mu_R2_indicator"]))

  # pattern draws: the rows of the pattern, sampled directly
  set.seed(73)
  pattern <- .bt_R2_condition_core(core, c(x1 = TRUE, x2 = FALSE))
  draws <- .bt_R2_core_draws(pattern, n)
  expect_true(all(draws[, "mu_R2_indicator"] == 1 & draws[, "mu_R2_gate[1]"] == 1 & draws[, "mu_R2_gate[2]"] == 0))
  p3 <- reference$on[[6L]] / mass
  expect_lt(abs(mean(draws[, "mu_R2_gate[3]"]) - p3), 5 * sqrt(p3 * (1 - p3) / n))
})

# The joint law of (B, G) that the bound syntax of the core 'mu_R2' implies
# with the formula data, computed in R without JAGS: the spike line and the
# gate lines (with the lookup vectors '<parameter>_<budget>_gate_slab<t>' of
# the formula data) are evaluated as R expressions in every state (sum(),
# ifelse() and indexing read the same in R) and their Bernoulli
# probabilities multiplied, without normalization. A Beta spike inclusion
# enters through its mean, since the joint law is linear in it. Rows as
# .bt_R2_dilution_joint_rows(): the spike-off block first, gate 1 the lowest
# bit.
.dil_syntax_law <- function(output){

  core <- output$prior_list$mu_R2
  K <- core$gates$K
  spike <- core$gates$spike
  lines <- strsplit(.bt_R2_core_syntax(core), "\n", fixed = TRUE)[[1L]]
  pieces <- regmatches(lines, regexec("^(\\S+) (~|<-) (.*)$", lines))
  node <- vapply(pieces, `[[`, character(1), 2L)
  rhs <- vapply(pieces, `[[`, character(1), 4L)
  arguments <- function(name, distribution){
    parse(text = paste0("c(", sub(paste0("^", distribution, "\\((.*)\\)$"), "\\1", rhs[[match(name, node)]]), ")"))[[1L]]
  }
  gate_lines <- lapply(if(K == 1L) "mu_R2_gate" else paste0("mu_R2_gate[", seq_len(K), "]"), arguments, "dbern")
  # (gate 1 varies fastest, the spike state slowest)
  states <- as.matrix(expand.grid(c(rep(list(0:1), K), list(B = if(is.null(spike)) 1 else 0:1))))
  apply(states, 1L, function(state){
    env <- list2env(output$data[grepl("^mu_R2_gate_slab", names(output$data))])
    env$mu_R2_gate <- unname(state[seq_len(K)])
    env$mu_R2_indicator <- state[[K + 1L]]
    prob <- 1
    if(!is.null(spike)){
      if(identical(spike$type, "beta")){
        shapes <- eval(arguments("mu_R2_inclusion", "dbeta"), env)
        env$mu_R2_inclusion <- shapes[[1L]] / sum(shapes)
      }
      p <- eval(arguments("mu_R2_indicator", "dbern"), env)
      prob <- prob * if(state[[K + 1L]] == 1) p else 1 - p
    }
    for(t in seq_len(K)){
      p <- eval(gate_lines[[t]], env)
      prob <- prob * if(state[[t]] == 1) p else 1 - p
    }
    prob
  })
}

test_that("the sampler constants reproduce the table and the spike keeps the base expression", {

  set.seed(81)
  d <- R2_oracle_pair(60, 0.5, seed = 81)
  d$x3 <- d$x1
  check <- function(output){
    core <- output$prior_list$mu_R2
    table <- core$gates$dilution
    syntax <- .JAGS_add_priors.fun(output$prior_list)
    first <- regmatches(syntax, regexec("mu_R2_gate(\\[1\\])? ~ dbern\\((mu_R2_indicator \\* )?([^ ()+]+)", syntax))[[1L]][[4L]]
    conditional <- c(list(.JAGS_read_number(first)), lapply(table$data_names[-1L], function(name) output$data[[name]]))
    expect_identical(conditional[-1L], table$conditional[-1L])
    expect_identical(conditional[[1L]], table$conditional[[1L]])
    G <- table$gates
    product <- vapply(seq_len(nrow(G)), function(r){
      prefix <- 0
      prob <- 1
      for(t in seq_len(ncol(G))){
        p <- conditional[[t]][[1L + prefix]]
        prob <- prob * if(G[r, t]) p else 1 - p
        prefix <- prefix + G[r, t] * 2^(t - 1)
      }
      prob
    }, numeric(1))
    slab <- exp(table$log_slab)
    # every configuration keeps its mass, and the zero-mass ones stay zero
    # (absolutely within a few ulps of one: K factors and the exp/log of the
    # table; relatively within the rounding of a complement 1 - p near 1e-12)
    expect_identical(product > 0, slab > 0)
    expect_lt(.dil_max_abs(product, slab), 1e-14)
    expect_lt(max(abs(log(product[slab > 0]) - log(slab[slab > 0]))), 1e-3)
    # the law of the generated model, spike state included, is the table's
    # joint law (also at the extreme base probabilities below)
    expect_lt(.dil_max_abs(.dil_syntax_law(output), .bt_R2_dilution_joint_rows(core)$prob), 1e-12)
    list(table = table, syntax = syntax)
  }

  # duplicates x1 and x3: the prefix (1, *, 1) has no mass under the slab,
  # and the prefix (x1, x2) = (1, 1) of the last gate is reachable
  result <- check(.dil_bind(~ x1 + x2 + x3, d, .dil_budget()))
  expect_identical(result$table$conditional[[3L]][c(2L, 4L)], c(0, 0))
  unreachable <- .dil_bind(~ x1 + x3 + x2, d, .dil_budget())
  expect_identical(.dil_table(unreachable)$conditional[[3L]][[4L]], 0)
  expect_match(result$syntax, "mu_R2_gate[3] ~ dbern(mu_R2_gate_slab3[1 + mu_R2_gate[1] + 2 * mu_R2_gate[2]])", fixed = TRUE)

  # extreme base probabilities
  check(.dil_bind(~ x1 + x2 + x3, d, .dil_budget(list(x1 = prior("spike", list(1e-12)),
    x2 = prior("spike", list(1 - 1e-12)), x3 = prior("spike", list(0.5))))))
  check(.dil_bind(~ x1 + x2, d, .dil_budget(list(x1 = prior("spike", list(1 - 1e-12)),
    x2 = prior("spike", list(1e-12))), dilution = 3)))
  # with a spike and an ungated term; all gated with a spike, the nonempty
  # truncation leaves x2 excluded under the slab with probability 1e-24,
  # which the inclusion rule refuses
  for(p in c(1e-12, 1 - 1e-12)){
    check(.dil_bind(~ x1 + x2, d, .dil_budget(list(x1 = prior("spike", list(p))), total = .dil_spike(0.5), dilution = 3)))
  }
  expect_error(.dil_bind(~ x1 + x2, d, .dil_budget(list(x1 = prior("spike", list(1e-12)),
    x2 = prior("spike", list(1 - 1e-12))), total = .dil_spike(0.5), dilution = 3)),
    "the term 'x2' is excluded under the slab with probability 10^-24", fixed = TRUE, class = "BayesTools_R2_unavailable")

  # under the spike: the expression of the undiluted law
  spiked <- .dil_bind(~ x1 + x2, d, .dil_budget(prior("beta", list(1, 1)), total = .dil_spike(0.5)))
  plain <- .dil_bind(~ x1 + x2, d, .dil_budget(prior("beta", list(1, 1)), total = .dil_spike(0.5), dilution = 0))
  result <- check(spiked)
  plain_syntax <- .JAGS_add_priors.fun(plain$prior_list)
  base <- regmatches(plain_syntax, regexec("mu_R2_gate\\[2\\] ~ dbern\\(([^\n]*)\\)\n", plain_syntax))[[1L]][[2L]]
  expect_match(result$syntax, paste0("mu_R2_gate[2] ~ dbern(mu_R2_indicator * mu_R2_gate_slab2[1 + mu_R2_gate[1]] + ",
                                     "(1 - mu_R2_indicator) * (", base, "))"), fixed = TRUE)
  expect_identical(spiked$data$mu_R2_gate_slab2, .dil_table(spiked)$conditional[[2L]])
  expect_identical(.bt_R2_core_inits(spiked$prior_list$mu_R2)[["mu_R2_gate"]], c(1, 1))
  expect_identical(setdiff(names(spiked$data), names(plain$data)), "mu_R2_gate_slab2")
})

test_that("the law of the generated model is the table's joint law and the independent oracle's", {

  d <- R2_oracle_pair(60, 0.5, seed = 81)
  set.seed(82)
  d$x3 <- 0.4 * d$x1 - 0.6 * d$x2 + stats::rnorm(60)
  d$x4 <- 0.3 * d$x3 + stats::rnorm(60)
  d$xd <- d$x1
  fair <- prior("spike", list(0.5))
  fixed <- list(x1 = prior("spike", list(0.3)), x2 = prior("spike", list(0.6)), x3 = fair)
  shared <- prior("beta", list(2, 3))
  beta_spike <- function(a, b) prior_spike_and_slab(prior("beta", list(1.5, 2)), prior_inclusion = prior("beta", list(a, b)))
  # the terms of the formula that 'inclusion' does not name are ungated; 'on'
  # is the probability that the spike is on (the mean of a Beta inclusion),
  # absent without a spike; 'reference' gives the oracle's base law
  cases <- list(
    fixed             = list(formula = ~ x1 + x2 + x3, inclusion = fixed, omega = 1.5,
                             reference = list(pi = c(0.3, 0.6, 0.5))),
    shared            = list(formula = ~ x1 + x2 + x3, inclusion = shared, omega = 0.8, reference = list(a = 2, b = 3)),
    fixed_spike       = list(formula = ~ x1 + x2 + x3, inclusion = fixed, omega = 1.5, total = .dil_spike(0.4), on = 0.4,
                             reference = list(pi = c(0.3, 0.6, 0.5))),
    shared_spike      = list(formula = ~ x1 + x2 + x3, inclusion = shared, omega = 2, total = .dil_spike(0.6), on = 0.6,
                             reference = list(a = 2, b = 3)),
    fixed_beta_spike  = list(formula = ~ x1 + x2 + x3, inclusion = fixed, omega = 1.5, total = beta_spike(2, 3), on = 0.4,
                             reference = list(pi = c(0.3, 0.6, 0.5))),
    shared_beta_spike = list(formula = ~ x1 + x2 + x3, inclusion = shared, omega = 2, total = beta_spike(3, 1), on = 0.75,
                             reference = list(a = 2, b = 3)),
    ungated_spike     = list(formula = ~ x1 + x2 + x3, inclusion = list(x1 = fair, x2 = fair), omega = 1,
                             total = .dil_spike(0.4), on = 0.4, reference = list(pi = c(0.5, 0.5))),
    alias             = list(formula = ~ x1 + x2 + xd, inclusion = fair, omega = 1, reference = list(pi = rep(0.5, 3))),
    alias_spike       = list(formula = ~ x1 + xd, inclusion = fair, omega = 1, total = .dil_spike(0.5), on = 0.5,
                             reference = list(pi = c(0.5, 0.5))),
    single            = list(formula = ~ x1 + x2, inclusion = list(x1 = prior("spike", list(0.3))), omega = 2,
                             reference = list(pi = 0.3)),
    single_spike      = list(formula = ~ x1 + x2, inclusion = list(x1 = prior("spike", list(0.3))), omega = 2,
                             total = beta_spike(2, 2), on = 0.5, reference = list(pi = 0.3)),
    single_term       = list(formula = ~ x1, inclusion = prior("spike", list(0.3)), omega = 2, total = .dil_spike(0.4),
                             on = 0.4, reference = list(pi = 0.3)),
    # two correlated ungated terms in every slab configuration: no
    # configuration has D = 1, so the table shifts log D
    shifted           = list(formula = ~ x1 + x2 + x3 + x4, inclusion = list(x3 = fair, x4 = prior("spike", list(0.7))),
                             omega = 1.5, total = .dil_spike(0.3), on = 0.3, reference = list(pi = c(0.5, 0.7)))
  )
  for(name in names(cases)){
    case <- cases[[name]]
    total <- if(is.null(case$total)) prior("beta", list(1.5, 2)) else case$total
    output <- .dil_bind(case$formula, d, .dil_budget(case$inclusion, dilution = case$omega, total = total))
    core <- output$prior_list$mu_R2
    table <- core$gates$dilution
    rows <- .bt_R2_dilution_joint_rows(core)
    law <- .dil_syntax_law(output)
    expect_lt(.dil_max_abs(law, rows$prob), 1e-12, label = paste(name, "syntax law vs table"))

    # the independent oracle: ungated terms are compulsory without a spike and
    # open in every slab configuration with one (all gated with a spike: the
    # nonempty base law)
    design <- .dil_design(case$formula, d)
    ungated <- setdiff(names(design$columns), table$gated)
    spiked <- !is.null(case$on)
    reference <- do.call(R2_oracle_law, c(list(design$X, design$columns[table$gated],
      compulsory = c(design$intercept, if(!spiked) unlist(design$columns[ungated], use.names = FALSE)),
      always = if(spiked) design$columns[ungated] else list(), omega = case$omega,
      nonempty = spiked && length(ungated) == 0L, on = if(spiked) case$on else 1), case$reference))
    expected <- if(spiked) c(reference$off, reference$on) else reference$on
    expect_lt(.dil_max_abs(rows$prob, expected), 1e-12, label = paste(name, "table vs oracle"))
    expect_lt(.dil_max_abs(law, expected), 1e-12, label = paste(name, "syntax law vs oracle"))
  }
  # (the shifted case has no supported configuration with D = 1)
  shifted <- .dil_table(.dil_bind(~ x1 + x2 + x3 + x4, d, .dil_budget(cases$shifted$inclusion, dilution = 1.5,
                                                                       total = .dil_spike(0.3))))
  expect_lt(max(shifted$log_D[is.finite(shifted$log_slab)]), log(0.9))

  # a sequential conditional is formed in log space from the table, not
  # from rounded weights: three fair gates with [D(111) / D(110)]^1074 = 0.6
  # at dilution 1074, where both slab weights lie near the smallest
  # subnormal, give P(x3 open | x1, x2 open) = 0.6 / 1.6 = 0.375; the
  # emitted constant (index 1 + the code 3 of the earlier gates) carries it
  lattice <- expand.grid(a = c(-1, 1), b = c(-1, 1), c = c(-1, 1), r = 1:4)
  rho2 <- -expm1(log(0.6) / 1074)
  lattice <- transform(lattice, x1 = a, x2 = a + b, x3 = sqrt(rho2) * a + sqrt(1 - rho2) * c)
  rare <- .dil_bind(~ x1 + x2 + x3, lattice, .dil_budget(fair, dilution = 1074))
  expect_lt(abs(.dil_table(rare)$conditional[[3L]][[4L]] - 0.375), 1e-9)
  emitted <- rare$data$mu_R2_gate_slab3[[4L]]
  expect_gt(emitted, 0)
  expect_lt(abs(emitted - 0.375), 1e-9)
  expect_lt(.dil_max_abs(.dil_syntax_law(rare), .bt_R2_dilution_joint_rows(rare$prior_list$mu_R2)$prob), 1e-12)

  # a subnormal conditional binds and keeps its mass; one below the double
  # range is refused (x and y = x + b over the four sign pairs, twice: D(11)
  # = 1/2 exactly, so P(y open | x open) is about 2^-dilution); the emitted
  # constant (index 1 + the code 1 of gate 1) carries it
  lattice <- transform(expand.grid(a = c(-1, 1), b = c(-1, 1), r = 1:2), x = a, y = a + b)
  subnormal <- .dil_bind(~ x + y, lattice, .dil_budget(dilution = 1030))
  conditional <- .dil_table(subnormal)$conditional[[2L]][[2L]]
  expect_true(conditional > 0 && conditional < .Machine$double.xmin)
  expect_lt(abs(log2(conditional) + 1030), 1e-9)
  emitted <- subnormal$data$mu_R2_gate_slab2[[2L]]
  expect_gt(emitted, 0)
  expect_lt(abs(log(emitted) + 1030 * log(2)), 1e-9)
  expect_lt(.dil_max_abs(.dil_syntax_law(subnormal), .bt_R2_dilution_joint_rows(subnormal$prior_list$mu_R2)$prob), 1e-12)
  expect_error(.dil_bind(~ x + y, lattice, .dil_budget(dilution = 1080)),
               "the gate of the term 'y' is open under the slab with the conditional probability 10^-325.1", fixed = TRUE,
               class = "BayesTools_R2_unavailable")
})

test_that("chains start in the maximal supported configurations, spread over the chains", {

  d <- R2_oracle_pair(60, 0.5, seed = 81)
  set.seed(82)
  d$x3 <- 0.4 * d$x1 - 0.6 * d$x2 + stats::rnorm(60)
  d$xd <- d$x1
  d$xs <- d$x1 + d$x2

  # duplicates: the singletons {x1} and {xd}, not their union; the exact sum
  # alias xs = x1 + x2: the three pairs; an ordinary design: the full row
  spiked <- .dil_bind(~ x1 + xd, d, .dil_budget(total = .dil_spike(0.5)))
  expect_identical(.dil_table(spiked)$starts, c(2L, 3L))
  expect_identical(.dil_table(.dil_bind(~ x1 + xd, d, .dil_budget()))$starts, c(2L, 3L))
  expect_identical(.dil_table(.dil_bind(~ x1 + x2 + xs, d, .dil_budget()))$starts, c(4L, 6L, 7L))
  expect_identical(.dil_table(.dil_bind(~ x1 + x2 + x3, d, .dil_budget()))$starts, 8L)
  # (the helper on a constructed support: row 6 = {1, 3} contains rows 2 =
  # {1} and 5 = {3}, and row 3 = {2} is maximal although smaller)
  expect_identical(.bt_R2_dilution_maximal_rows(.bt_R2_dilution_gate_matrix(3), c(1L, 2L, 3L, 5L, 6L)), c(6L, 3L))

  # chain c starts in row ((c - 1) mod M) + 1 with the budget open, so a
  # multi-chain model starts in both singletons; the first attempt of
  # JAGS_fit() (.JAGS_fit_inits()) takes the same values; no random numbers
  # are drawn beyond those of the undiluted budget
  inits <- JAGS_get_inits(spiked$prior_list, chains = 3, seed = 11)
  expect_identical(lapply(inits, `[[`, "mu_R2_gate"), list(c(1, 0), c(0, 1), c(1, 0)))
  expect_identical(vapply(inits, `[[`, numeric(1), "mu_R2_indicator"), c(1, 1, 1))
  expect_identical(.JAGS_fit_inits(spiked$prior_list, chains = 3, seed = 11), inits)
  plain <- JAGS_get_inits(.dil_bind(~ x1 + xd, d, .dil_budget(total = .dil_spike(0.5), dilution = 0))$prior_list,
                          chains = 3, seed = 11)
  drop_gates <- function(chains) lapply(chains, function(chain) chain[names(chain) != "mu_R2_gate"])
  expect_identical(drop_gates(inits), drop_gates(plain))

  # a restart of JAGS_fit() starts every chain in the first maximal row
  # ({x1}) and keeps every other starting value, seeded or not (the unseeded
  # call draws its seed from the caller's stream as JAGS_get_inits() does)
  restart <- .JAGS_fit_inits(spiked$prior_list, chains = 3, seed = 11, spread_starts = FALSE)
  expect_identical(lapply(restart, `[[`, "mu_R2_gate"), rep(list(c(1, 0)), 3))
  expect_identical(drop_gates(restart), drop_gates(inits))
  set.seed(5)
  spread <- JAGS_get_inits(spiked$prior_list, chains = 3, seed = NULL)
  state <- .Random.seed
  set.seed(5)
  expect_identical(.JAGS_fit_inits(spiked$prior_list, chains = 3, seed = NULL), spread)
  expect_identical(.Random.seed, state)
  set.seed(5)
  restart <- .JAGS_fit_inits(spiked$prior_list, chains = 3, seed = NULL, spread_starts = FALSE)
  expect_identical(.Random.seed, state)
  expect_identical(lapply(restart, `[[`, "mu_R2_gate"), rep(list(c(1, 0)), 3))
  expect_identical(drop_gates(restart), drop_gates(spread))

  # an ordinary design starts as at stage 1 (8d2adfbc, frozen values for the
  # same seed): every chain in the full configuration, with the starting
  # values of the undiluted budget
  ordinary <- function(dilution){
    budget <- if(is.null(dilution)){
      prior_R2(total = prior_spike_and_slab(prior("beta", list(1.5, 2)), prior_inclusion = prior("beta", list(2, 2))),
               inclusion = prior("beta", list(2, 3)), model = R2_model(sigma = 1))
    }else{
      prior_R2(total = prior_spike_and_slab(prior("beta", list(1.5, 2)), prior_inclusion = prior("beta", list(2, 2))),
               inclusion = prior("beta", list(2, 3)), model = R2_model(sigma = 1), dilution = dilution)
    }
    output <- JAGS_formula(~ x1 + x2 + x3, "mu", d, list(intercept = prior("normal", list(0, 1)), R2 = budget))
    JAGS_get_inits(output$prior_list, chains = 3, seed = 2026)
  }
  inits <- ordinary(1.5)
  expect_identical(inits, ordinary(NULL))
  expect_identical(lapply(inits, `[[`, "mu_R2_gate"), rep(list(c(1, 1, 1)), 3))
  expect_identical(vapply(inits, `[[`, integer(1), ".RNG.seed"), c(853315193L, 601901350L, 237766255L))
  current <- rbind(vapply(inits, `[[`, numeric(1), "mu_R2_rate_u"), vapply(inits, `[[`, numeric(1), "mu_R2_inclusion"),
                   vapply(inits, `[[`, numeric(1), "mu_R2_variable"), vapply(inits, `[[`, numeric(1), "mu_intercept"))
  frozen <- rbind(c(0.25250117876566947, 0.0054345168173313141, 0.95826916582882404),
                  c(0.55739007610990043, 0.57244504239103045, 0.8103701378838416),
                  c(0.2933208984418717, 0.37954199849133718, 0.40227195953529887),
                  c(0.52058907291852308, -0.40821470433792822, -1.3920288797713041))
  expect_lt(.dil_max_abs(current, frozen), 1e-14)
})

test_that("exact duplicates get zero mass, a zero mean and a share of one; near aliases are refused", {

  set.seed(91)
  d <- data.frame(x = stats::rnorm(60))
  d$xd <- d$x
  for(omega in c(1, 0.5)){
    table <- .dil_table(.dil_bind(~ x + xd, d, .dil_budget(dilution = omega)))
    expect_identical(table$status[[4L]], "singular")
    expect_identical(exp(table$log_slab[[4L]]), 0)
  }
  # the conditioning convention: the impossible full model has the second shape
  # 0.25, every supported singleton 1.25
  output <- .dil_bind(~ x + xd, d, .dil_budget(total = prior("beta", list(2, 0.25)), convention = "conditioning"))
  priors <- output$prior_list
  expect_identical(mean(priors$mu_x), 0)
  share <- .bt_R2_core_share_law(priors$mu_R2, "x")
  expect_true(is.prior.point(share) && identical(share$parameters$location, 1))
  support <- .bt_R2_quantity_support(structure(list(), prior_list = priors), list(type = "R2_share", total = "mu_R2", term = "mu_x"))
  expect_identical(support$points, 1)
  expect_identical(support$bounds, c(1, 1))
  expect_identical(.bt_R2_core_inits(priors$mu_R2)[["mu_R2_gate"]], c(1, 0))

  # at a small exponent the weight of the alias is not determined
  error <- expect_error(.dil_bind(~ x + xd, d, .dil_budget(dilution = 0.01)), class = "BayesTools_R2_dilution_ambiguous_rank")
  expect_s3_class(error, "BayesTools_R2_condition")
  expect_match(conditionMessage(error), "was rejected by diagnostics: the design of the terms 'x', 'xd' has the smallest singular value", fixed = TRUE)
  expect_match(conditionMessage(error), "under 'dilution' = 0.01 is not determined", fixed = TRUE)

  # a nearly parallel pair is never silently given zero mass at a small
  # exponent: at the distance 1e-13 (sigma_min about 7e-14, D about 1e-26)
  # its singular value is resolved but its log D error is wide, at 1e-15 it
  # is within the error e_S = u = 4 eps L p = 8 eps (one node, two columns;
  # D := 0, with the upper bound of D judged)
  set.seed(92)
  z <- matrix(stats::rnorm(2 * 60), 60)
  z <- scale(z, scale = FALSE)
  z <- z %*% solve(chol(crossprod(z) / 60))
  for(distance in c(1e-13, 1e-15)){
    near <- data.frame(x = z[, 1], xn = z[, 1] + distance * z[, 2])
    error <- expect_error(.dil_bind(~ x + xn, near, .dil_budget(dilution = 0.01)),
                          class = "BayesTools_R2_dilution_ambiguous_rank")
    expect_match(conditionMessage(error), "the design of the terms 'x', 'xn' has the smallest singular value", fixed = TRUE)
    if(distance == 1e-13){
      expect_match(conditionMessage(error), "has the smallest singular value 7.0[78]e-14", perl = TRUE)
    }
    table <- .dil_table(.dil_bind(~ x + xn, near, .dil_budget(dilution = 1)))
    expect_identical(table$status[[4L]], if(distance == 1e-13) "resolved" else "singular")
    expect_lt(exp(table$log_slab[[4L]]), 1e-20)
  }
})

test_that("an allocation has the points and the interval of the configurations that can occur", {

  # identical columns: the diluted slab never opens both, so each allocation
  # is exactly 0 (its term closed) or 1 (its term the only open one); at
  # be444773 both had the support [0, 1] without points
  set.seed(91)
  d <- data.frame(x = stats::rnorm(60))
  d$xd <- d$x
  support <- function(node, priors){
    support <- .bt_prior_node_support(.bt_prior_node_owner(node, priors))
    support[c("bounds", "points", "type")]
  }
  bind <- function(inclusion, dilution){
    JAGS_formula(~ x + xd, "mu", d, list(intercept = prior("normal", list(0, 1)), R2 = prior_R2(
      terms = c("x", "xd"), inclusion = inclusion, model = R2_model(sigma = 1), dilution = dilution)))$prior_list
  }
  diluted <- bind(prior("spike", list(0.5)), 1)
  for(node in c("mu_R2_allocation[1]", "mu_R2_allocation[2]")){
    expect_identical(support(node, diluted), list(bounds = c(0, 1), points = c(0, 1), type = "points"), info = node)
  }
  # without dilution every configuration occurs: 0, 1 and the open interval
  # with the other term
  undiluted <- bind(prior("spike", list(0.5)), 0)
  expect_identical(support("mu_R2_allocation[1]", undiluted), list(bounds = c(0, 1), points = c(0, 1), type = "mixed"))
  # an ungated term is never closed, and alone when the gated one is closed;
  # the gated one is never alone
  partly <- bind(list(x = prior("spike", list(0.5))), 0)
  expect_identical(support("mu_R2_allocation[1]", partly), list(bounds = c(0, 1), points = 0, type = "mixed"))
  expect_identical(support("mu_R2_allocation[2]", partly), list(bounds = c(0, 1), points = 1, type = "mixed"))
})

test_that("the geometry is scale-safe and centers to working precision", {

  normal <- prior("normal", list(0, 1))
  lattice <- expand.grid(a = c(-1, 1), b = c(-1, 1), c = c(-1, 1), d = c(-1, 1))
  pair <- .dil_budget(terms = c("x", "y"))

  # a compulsory u = (x + y) / 2 makes the residual pair singular (D = 0) at
  # every column scale; the column norm neither overflows nor underflows
  d <- transform(lattice, x = a, y = b, u = (a + b) / 2)
  tables <- lapply(c(1, 1e160, 1e-170), function(scale){
    .dil_table(.dil_bind(~ x + y + u, transform(d, u = scale * u), pair, priors = list(intercept = normal, u = normal)))
  })
  for(table in tables){
    expect_identical(exp(table$log_slab[[4L]]), 0)
    expect_identical(table$status, tables[[1L]]$status)
    expect_lt(.dil_max_abs(exp(table$log_slab), exp(tables[[1L]]$log_slab)), 1e-15)
    expect_identical(table$geometry$rank_compulsory, 2L)
  }

  # an uncentered predictor: the free intercept is projected out by two-pass
  # centering, so its mean does not enter the error
  set.seed(141)
  z <- matrix(stats::rnorm(2 * 60), 60)
  shifted <- data.frame(x1 = 1e6 + z[, 1], x2 = 0.5 * z[, 1] + z[, 2])
  set.seed(142)
  z <- matrix(stats::rnorm(4 * 20000), 20000)
  large <- data.frame(x1 = 2000 + z[, 1], x2 = 0.7 * z[, 1] + z[, 2], x3 = z[, 3] - 0.5 * z[, 2], x4 = z[, 4] + 0.3 * z[, 1])
  for(data in list(shifted, large)){
    formula <- stats::reformulate(names(data))
    table <- .dil_table(.dil_bind(formula, data, .dil_budget()))
    centered <- .dil_table(.dil_bind(formula, as.data.frame(scale(data, scale = FALSE)), .dil_budget()))
    expect_lt(.dil_max_abs(exp(table$log_slab), exp(centered$log_slab)), 1e-10)
    expect_lt(table$ambiguity, 1e-9)
    expect_identical(table$geometry$kappa_compulsory, 1)
  }

  # many rows: six moderately correlated terms at n = 2e5 bind at dilution 3
  set.seed(143)
  n <- 2e5
  common <- stats::rnorm(n)
  wide <- as.data.frame(sqrt(0.5) * common + sqrt(0.5) * matrix(stats::rnorm(6 * n), n))
  table <- .dil_table(.dil_bind(stats::reformulate(names(wide)), wide, .dil_budget(dilution = 3)))
  expect_lt(table$ambiguity, 1e-8)
  expect_identical(table$status, rep("resolved", 64))
})

test_that("loadings on nearly collinear compulsory terms widen the bound; refusals name the cause", {

  normal <- prior("normal", list(0, 1))
  lattice <- expand.grid(a = c(-1, 1), b = c(-1, 1), c = c(-1, 1), d = c(-1, 1))
  d <- transform(lattice, x = a, y = b, u = (a + b) / 2, z = c)
  compulsory <- list(intercept = normal, c1 = normal, c2 = normal)
  # c2 - c1 = 2^-power (x + y) / 2 exactly, so the compulsory span holds
  # (x + y) / 2 and D(x, y) = 0; x and y load on the weak compulsory
  # direction (A_t about kappa_C): a moderate loading binds with P(11) = 0, a
  # large one cannot resolve the residual pair
  aliased <- function(power) transform(d, c1 = z, c2 = z + 2^-power * u)
  table <- .dil_table(.dil_bind(~ x + y + c1 + c2, aliased(20), .dil_budget(terms = c("x", "y")), priors = compulsory))
  expect_identical(exp(table$log_slab[[4L]]), 0)
  expect_identical(table$geometry$rank_compulsory, 3L)
  expect_gt(table$geometry$kappa_compulsory, 1e6)
  expect_true(all(table$geometry$blocks$loading > 1e6))
  for(power in c(38, 42, 44)){
    error <- expect_error(.dil_bind(~ x + y + c1 + c2, aliased(power), .dil_budget(terms = c("x", "y")), priors = compulsory),
                          class = "BayesTools_R2_dilution_ambiguous_rank")
    expect_match(conditionMessage(error), paste0(
      "^The diluted inclusion prior of the R-squared budget 'R2' was rejected by diagnostics: the term '[xy]' loads on ",
      "nearly collinear directions of the terms present in every model \\('c1', 'c2'\\) \\(amplification ",
      "[0-9.]+e\\+1[1-3]\\), so the weight of the terms 'x', 'y' under 'dilution' = 1 is not determined \\(a relative ",
      "error up to [0-9.e+-]+ of the model prior\\)\\. Remove or combine the nearly collinear terms that are always ",
      "included, or center a variable before forming its powers or products\\.$"))
  }

  # a residual direction between the cuts u(k) and u(k) A_t is unresolved:
  # c2 - c1 = 2^-30 a (weak direction a, A_x about 2e9) and x = a + 2^-40 b
  # (exact residual singular value 2^-40; the computed one carries the tilt
  # of the weak direction, about eps A_x, and lies between u = 4 eps p and
  # u A_x)
  weak <- transform(lattice, c1 = c, c2 = c + 2^-30 * a, x = a + 2^-40 * b, y = d)
  error <- expect_error(.dil_bind(~ x + y + c1 + c2, weak, .dil_budget(terms = c("x", "y")), priors = compulsory),
                        class = "BayesTools_R2_dilution_ambiguous_rank")
  expect_match(conditionMessage(error), paste0(
    "^The diluted inclusion prior of the R-squared budget 'R2' was rejected by diagnostics: the direction of the term ",
    "'x' outside the terms present in every model \\('c1', 'c2'\\) is not determined at working precision \\(singular ",
    "value [0-9.]+e-(0[7-9]|1[0-4]), below the cut [0-9.]+e-06 that resolves it\\), so the weight of the terms 'x', 'y' under ",
    "'dilution' = 1 is not determined \\(a relative error up to [0-9.e+-]+ of the model prior\\)\\. Remove the term or ",
    "the always-included term it nearly duplicates, or center a variable before forming its powers or products\\.$"))
  # with a base weight of the unresolved configuration below the tolerance it
  # binds: the configuration is unresolved (D := 0) and x alone keeps D = 1
  rare <- .dil_budget(list(x = prior("spike", list(1e-10)), y = prior("spike", list(0.5))))
  table <- .dil_table(.dil_bind(~ x + y + c1 + c2, weak, rare, priors = compulsory))
  expect_identical(table$status, c("resolved", "resolved", "resolved", "unresolved"))
  expect_identical(table$geometry$blocks$unresolved, c(1L, 0L))
  expect_identical(table$geometry$blocks$rank, c(0, 1))
  expect_identical(exp(table$log_slab[[4L]]), 0)
  expect_lt(table$ambiguity, 1e-8)
  # with x and y always open in a spiked budget and z gated, every supported
  # slab configuration is unresolved: the law is undetermined (ambiguity 1),
  # not linearly dependent (both exact configurations are independent, with
  # residual directions among b, d and e)
  weak5 <- transform(expand.grid(a = c(-1, 1), b = c(-1, 1), c = c(-1, 1), d = c(-1, 1), e = c(-1, 1)),
                     c1 = c, c2 = c + 2^-30 * a, x = a + 2^-40 * b, y = d, z = e)
  open <- .dil_budget(list(z = prior("spike", list(0.5))), terms = c("z", "x", "y"), total = .dil_spike())
  error <- expect_error(.dil_bind(~ x + y + z + c1 + c2, weak5, open, priors = compulsory),
                        class = "BayesTools_R2_dilution_ambiguous_rank")
  expect_match(conditionMessage(error), paste0("the direction of the term 'x' outside the terms present in every model ",
    "('c1', 'c2') is not determined at working precision"), fixed = TRUE)
  expect_match(conditionMessage(error), "is not determined (a relative error up to 1 of the model prior)", fixed = TRUE)

  # the terms present in every model nearly collinear, with the second-order
  # term dominating: u = c and v = c + 2^-38 a (condition number about 5.5e11)
  second <- transform(lattice, u = c, v = c + 2^-38 * a, x = b, z = d)
  error <- expect_error(.dil_bind(~ x + z + u + v, second, .dil_budget(terms = c("x", "z")),
                                  priors = list(intercept = normal, u = normal, v = normal)),
                        class = "BayesTools_R2_dilution_ambiguous_rank")
  expect_match(conditionMessage(error), paste0(
    "^The diluted inclusion prior of the R-squared budget 'R2' was rejected by diagnostics: the terms present in every ",
    "model \\('u', 'v'\\) are nearly collinear \\(condition number 5\\.[0-9]+e\\+11\\), so the weight of the terms ",
    "('x', )?'z' under 'dilution' = 1 is not determined \\(a relative error up to [0-9.e+-]+ of the model prior\\)\\. ",
    "Remove or combine the nearly collinear terms that are always included, or center a variable before forming its ",
    "powers or products\\.$"))

  # a term whose own columns are nearly dependent: a balanced f:x interaction
  # whose predictor varies by 1e-7 in two of three levels (mean-difference
  # coding; the intercept is the only compulsory direction), not an
  # always-included duplicate
  inter <- transform(expand.grid(f = factor(c("A", "B", "C")), a = c(-1, 1), b = c(-1, 1), r = 1:6),
                     x = ifelse(f == "A", a, 1e-7 * a), z = b)
  zero <- prior("spike", list(0))
  error <- expect_error(.dil_bind(~ f * x + z, inter, .dil_budget(terms = c("f:x", "z"), contrast = "meandif"),
                                  priors = list(intercept = normal, x = zero,
                                                f = prior_factor("spike", list(0), contrast = "meandif"))),
                        class = "BayesTools_R2_dilution_ambiguous_rank")
  expect_match(conditionMessage(error), paste0(
    "^The diluted inclusion prior of the R-squared budget 'R2' was rejected by diagnostics: the columns of the term 'f:x' ",
    "are nearly linearly dependent among themselves \\(condition number 70[0-9]{5}\\), so the weight of the terms ",
    "'z', 'f:x' under 'dilution' = 1 is not determined \\(a relative error up to [0-9.e+-]+ of the model prior\\)\\. ",
    "Recode or remove the term \\(for an interaction, center its predictor\\)\\.$"))

  # a gated term nearly absorbed by a compulsory term
  set.seed(151)
  near <- data.frame(c = stats::rnorm(60), z = stats::rnorm(60), w = stats::rnorm(60))
  near$x <- near$c + 1e-8 * near$z
  error <- expect_error(.dil_bind(~ x + w + c, near, .dil_budget(terms = c("x", "w")), priors = list(intercept = normal, c = normal)),
                        class = "BayesTools_R2_dilution_ambiguous_rank")
  expect_match(conditionMessage(error), paste0(
    "^The diluted inclusion prior of the R-squared budget 'R2' was rejected by diagnostics: the term 'x' is nearly a ",
    "combination of the terms present in every model \\(condition number [0-9.]+e\\+0[78]\\), so the weight of the ",
    "terms 'x', 'w' under 'dilution' = 1 is not determined \\(a relative error up to [0-9.e+-]+ of the model prior\\)\\. ",
    "Remove the term, or the always-included term that nearly duplicates it\\.$"))

  # aliased selected terms: the stacked singular value
  set.seed(152)
  duplicates <- data.frame(x = stats::rnorm(60))
  duplicates$xd <- duplicates$x
  error <- expect_error(.dil_bind(~ x + xd, duplicates, .dil_budget(dilution = 0.01)),
                        class = "BayesTools_R2_dilution_ambiguous_rank")
  expect_match(conditionMessage(error), paste0(
    "^The diluted inclusion prior of the R-squared budget 'R2' was rejected by diagnostics: the design of the terms ",
    "'x', 'xd' has the smallest singular value [0-9.e+-]+ at working precision, so its weight under 'dilution' = 0.01 ",
    "is not determined \\(a relative error up to [0-9.e+-]+ of the model prior\\)\\. Remove or combine the aliased terms\\.$"))

  # a finite ambiguity at a large exponent: classed, never an unclassed error
  y_near <- transform(lattice, x = a, y = a + 1e-8 * b)
  expect_error(.dil_bind(~ x + y, y_near, .dil_budget(dilution = 1e10)), class = "BayesTools_R2_condition")
})

test_that("repeated values at large n: two multilevel factors and an integer covariate match the exact law in any row order", {

  # the advisor's fixture (consult2/probes-astra/checks.py): 30 distinct rows
  # with unequal multiplicities (296,925 rows), a free intercept, treatment
  # coded 5- and 3-level factors and an integer covariate, fair gates at
  # dilution 1; the cell probabilities are exact rational determinants
  grid <- expand.grid(r = 0:1, b = 0:2, a = 0:4)
  multiplicity <- 9001 + 331 * grid$a + 113 * grid$b + 71 * grid$r + 43 * grid$a * grid$b
  grid$x <- 2 * grid$a - grid$b + 3 * grid$r + (grid$a == grid$b)
  rows <- grid[rep(seq_len(nrow(grid)), multiplicity), ]
  d <- data.frame(fa = factor(rows$a), fb = factor(rows$b), x = rows$x)
  expect_identical(nrow(d), 296925L)
  reference <- c(0.15462477804092412, 0.15462477804092412, 0.15462477804092412, 0.15462211466558665,
                 0.15462477804092412, 0.045928090011117827, 0.14495942238149465, 0.035991260778104404)
  budget <- .dil_budget(contrast = "treatment")
  grouped <- .dil_table(.dil_bind(~ fa + fb + x, d, budget))
  set.seed(181)
  permuted <- .dil_table(.dil_bind(~ fa + fb + x, d[sample(nrow(d)), ], budget))
  for(table in list(grouped, permuted)){
    expect_identical(table$status, rep("resolved", 8))
    expect_lt(.dil_max_abs(exp(table$log_slab), reference), 1e-10)
    expect_lt(table$ambiguity, 1e-8)
  }
  expect_lt(.dil_max_abs(exp(grouped$log_slab), exp(permuted$log_slab)), 1e-12)
  expect_identical(grouped$geometry$depth, 15L)
})

test_that("an exact integer alias at n = 3e5 has zero mass in every row order; always open it makes the term invalid", {

  n <- 300000L
  set.seed(191)
  x1 <- sample(0:9, n, TRUE)
  x2 <- sample(0:4, n, TRUE) + x1 %/% 3
  d <- data.frame(x1 = x1, x2 = x2, x3 = x1 + x2)
  orders <- list(seq_len(n), rev(seq_len(n)), sample(n))
  for(omega in c(1, 0.3)){
    laws <- lapply(orders, function(order){
      table <- .dil_table(.dil_bind(~ x1 + x2 + x3, d[order, ], .dil_budget(dilution = omega)))
      expect_identical(table$status[[8L]], "singular")
      expect_identical(exp(table$log_slab[[8L]]), 0)
      exp(table$log_slab)
    })
    expect_lt(max(vapply(laws[-1L], .dil_max_abs, numeric(1), b = laws[[1L]])), 1e-12)
  }
  # x3 gated with x1, x2 always open under a spiked budget: never includable
  d$w <- stats::rnorm(n)
  spiked <- .dil_budget(list(x3 = prior("spike", list(0.5)), w = prior("spike", list(0.5))), terms = c("x3", "w", "x1", "x2"),
                        total = .dil_spike())
  error <- expect_error(.dil_bind(~ x3 + w + x1 + x2, d, spiked), class = "BayesTools_R2_invalid")
  expect_match(conditionMessage(error), paste0("The term 'x3' of the diluted R-squared budget 'R2' cannot be included under ",
    "the slab: every configuration that includes it is linearly dependent with the terms included in every slab ",
    "configuration ('x1', 'x2')."), fixed = TRUE)
})

test_that("a dyadic near-alias at n = 1e5 keeps log D within its error and the law within 1e-8, or is refused", {

  # x, z orthogonal +-1 patterns, y = x + delta z: D(x, y) = delta^2 / (1 + delta^2)
  n <- 100000L
  delta <- 2^-43
  x <- rep(c(-1, 1, -1, 1), n / 4)
  d <- data.frame(x = x, y = x + delta * rep(c(-1, -1, 1, 1), n / 4))
  log_D <- 2 * log(delta) - log1p(delta^2)
  table <- .dil_table(.dil_bind(~ x + y, d, .dil_budget()))
  expect_identical(table$status[[4L]], "resolved")
  expect_lt(abs(table$log_D[[4L]] - log_D), table$error[[4L]])
  result <- tryCatch(.dil_table(.dil_bind(~ x + y, d, .dil_budget(dilution = 1e-7))),
                     BayesTools_R2_dilution_ambiguous_rank = identity)
  if(inherits(result, "condition")){
    expect_match(conditionMessage(result), "the design of the terms 'x', 'y' has the smallest singular value", fixed = TRUE)
  }else{
    weight <- exp(1e-7 * log_D)
    expect_lt(.dil_max_abs(exp(result$log_slab), c(1, 1, 1, weight) / (3 + weight)), 1e-8)
  }
})

test_that("a factor direction near the compulsory span: kept, refused, or treated as part of it at working precision", {

  # u - 1[f = B] = 2^-k x exactly, so the residual span of the factor holds
  # that of x and D(f, x) = 0 (exact rank increments 2, 1 and 2 for the union)
  normal <- prior("normal", list(0, 1))
  hidden <- function(k){
    g <- expand.grid(f = factor(c("A", "B", "C")), z = c(-1, 1), w = c(-1, 1), rep = 1:8)
    g$x <- g$z
    g$u <- as.numeric(g$f == "B") + 2^-k * g$x
    g$v <- g$u + 2^-22 * g$w
    expect_identical(g$u - as.numeric(g$f == "B"), 2^-k * g$x)
    g
  }
  priors <- list(intercept = normal, u = normal, v = normal)
  budget <- function(dilution) .dil_budget(terms = c("f", "x"), dilution = dilution, contrast = "treatment")
  # k = 26: the factor keeps the direction (residual about 2^-26), so the
  # alias is singular with zero mass
  table <- .dil_table(.dil_bind(~ f + x + u + v, hidden(26), budget(1), priors = priors))
  expect_identical(table$geometry$blocks$rank, c(2, 1))
  expect_identical(table$status[[4L]], "singular")
  expect_lt(.dil_max_abs(exp(table$log_slab), c(1, 1, 1, 0) / 3), 1e-12)
  # at dilution 1e-4 the upper bound of the singular configuration is not
  # small: refused (the factor's small residual direction, condition 3e7)
  error <- expect_error(.dil_bind(~ f + x + u + v, hidden(26), budget(1e-4), priors = priors),
                        class = "BayesTools_R2_dilution_ambiguous_rank")
  expect_match(conditionMessage(error), "the term 'f' is nearly a combination of the terms present in every model", fixed = TRUE)
  # k = 40: the kept direction is too weak to resolve the alias
  expect_error(.dil_bind(~ f + x + u + v, hidden(40), budget(1), priors = priors),
               class = "BayesTools_R2_dilution_ambiguous_rank")
  # k = 50, the documented convention: the direction (residual about 2^-50)
  # agrees with the compulsory terms to working precision and is treated as
  # part of them, so the factor keeps rank 1 of its 2 columns and the alias
  # through it is not detected (?prior_R2, Details)
  table <- .dil_table(.dil_bind(~ f + x + u + v, hidden(50), budget(1), priors = priors))
  expect_identical(table$geometry$blocks$columns, c(2L, 1L))
  expect_identical(table$geometry$blocks$rank, c(1, 1))
  expect_lt(.dil_max_abs(exp(table$log_slab), rep(1 / 4, 4)), 1e-12)
})

test_that("a raw calendar-year cubic among the always-included terms binds with the law of centered powers", {

  normal <- prior("normal", list(0, 1))
  compulsory <- function(terms) c(list(intercept = normal), stats::setNames(rep(list(normal), 3), terms))
  for(n in c(100L, 1000L, 100000L)){
    set.seed(n)
    year <- sample(1990:2020, n, TRUE)
    y1 <- stats::rnorm(n)
    d <- data.frame(year = year, year2 = year^2, year3 = year^3, yc = year - 2005, yc2 = (year - 2005)^2,
                    yc3 = (year - 2005)^3, y1 = y1, y2 = 0.5 * y1 + stats::rnorm(n))
    raw <- .dil_table(.dil_bind(~ year + year2 + year3 + y1 + y2, d, .dil_budget(terms = c("y1", "y2")),
                                priors = compulsory(c("year", "year2", "year3"))))
    centered <- .dil_table(.dil_bind(~ yc + yc2 + yc3 + y1 + y2, d, .dil_budget(terms = c("y1", "y2")),
                                     priors = compulsory(c("yc", "yc2", "yc3"))))
    expect_gt(raw$geometry$kappa_compulsory, 1e5)
    expect_lt(raw$ambiguity, 1e-8)
    expect_lt(.dil_max_abs(exp(raw$log_slab), exp(centered$log_slab)), 1e-8)
  }
})

test_that("the law does not depend on the row order or on power-of-two column scales", {

  set.seed(201)
  n <- 50000L
  common <- stats::rnorm(n)
  d <- as.data.frame(sqrt(0.6) * common + sqrt(0.4) * matrix(stats::rnorm(4 * n), n))
  formula <- stats::reformulate(names(d))
  table <- .dil_table(.dil_bind(formula, d, .dil_budget(dilution = 2)))
  set.seed(202)
  permuted <- .dil_table(.dil_bind(formula, d[sample(n), ], .dil_budget(dilution = 2)))
  expect_lt(.dil_max_abs(exp(table$log_slab), exp(permuted$log_slab)), 1e-12)

  # exact power-of-two column scales leave the computation unchanged, with and
  # without the free intercept
  scaled <- transform(d, V1 = 2^40 * V1, V2 = 2^-30 * V2)
  expect_identical(.dil_table(.dil_bind(formula, scaled, .dil_budget(dilution = 2)))$log_slab, table$log_slab)
  formula <- ~ 0 + V1 + V2 + V3
  expect_identical(.dil_table(.dil_bind(formula, scaled, .dil_budget(dilution = 2), priors = list()))$log_slab,
                   .dil_table(.dil_bind(formula, d, .dil_budget(dilution = 2), priors = list()))$log_slab)
})

test_that("the reduction handles fewer rows than columns, rank-deficient and all-zero leaves", {

  # n < p: six rows, seven gated terms and a free intercept; more than five
  # open terms are structurally singular
  set.seed(211)
  d <- as.data.frame(matrix(stats::rnorm(6 * 7), 6))
  table <- .dil_table(.dil_bind(stats::reformulate(names(d)), d, .dil_budget(dilution = 0.5)))
  design <- .dil_design(stats::reformulate(names(d)), d)
  reference <- R2_oracle_law(design$X, design$columns, design$intercept, omega = 0.5, pi = rep(0.5, 7))
  open <- rowSums(table$gates)
  expect_identical(table$status[open > 5], rep("structural", sum(open > 5)))
  # (the oracle's determinants of the structural rows are rounding residues)
  weight <- ifelse(open > 5, 0, reference$base * reference$D^0.5)
  expect_lt(.dil_max_abs(exp(table$log_slab), weight / sum(weight)), 1e-12)

  # a factor with two levels absent from the first 300 rows: two constant
  # centered columns in the first leaves, rank-deficient leaves
  set.seed(212)
  n <- 2000L
  f <- c(sample(c("a", "b"), 300, TRUE), sample(c("a", "b", "c", "d"), n - 300, TRUE))
  d <- data.frame(f = factor(f), x = stats::rnorm(n) + (f == "c"))
  table <- .dil_table(.dil_bind(~ f + x, d, .dil_budget(contrast = "treatment")))
  design <- .dil_design(~ f + x, d)
  reference <- R2_oracle_law(design$X, design$columns, design$intercept, omega = 1, pi = c(0.5, 0.5))
  expect_identical(table$geometry$blocks$rank, c(3, 1))
  expect_lt(.dil_max_abs(exp(table$log_slab), reference$slab), 1e-12)

  # '0 +' with uncentered predictors that are zero in the first 300 rows: an
  # all-zero leaf, and the target is the uncentered geometry
  set.seed(213)
  z <- matrix(3 + stats::rnorm(2 * n), n)
  z[1:300, ] <- 0
  d <- data.frame(x1 = z[, 1], x2 = 0.5 * z[, 1] + z[, 2])
  table <- .dil_table(.dil_bind(~ 0 + x1 + x2, d, .dil_budget(), priors = list()))
  design <- .dil_design(~ 0 + x1 + x2, d)
  reference <- R2_oracle_law(design$X, design$columns, integer(), omega = 1, pi = c(0.5, 0.5))
  expect_false(table$geometry$intercept)
  expect_lt(.dil_max_abs(exp(table$log_slab), reference$slab), 1e-12)
})

test_that("small leaves: an exact sparse-count alias at n = 255 is singular in any row order; the depth follows the leaves", {

  # the design of review3/probes-opus/alias-public.R (n = 255, seed 23)
  # written out: x1 counts in four rows, x2 binary plus counts in four rows,
  # x3 = x1 + x2 exactly, a free intercept and three fair gates. One leaf of
  # 256 rows rounds these nearly constant centered columns systematically
  # (about 42 eps) beyond the unit of one node, and classified the alias as
  # resolved (P(111) = 0.125 at dilution 1e-8)
  n <- 255L
  x1 <- numeric(n)
  x1[c(137L, 152L, 205L, 236L)] <- c(3, 4, 2, 1)
  x2 <- as.numeric(strsplit(paste0(
    "1011011001111000011100011101011111110000111011100100111010001001",
    "0110110010110111000001001100101010100111000111101100010111010001",
    "1111010111110000101101101100011011001100000000011000111110110110",
    "000010011011000100110111011000100100111111110010100011001100011"), "")[[1L]])
  x2[c(19L, 41L, 67L, 229L)] <- x2[c(19L, 41L, 67L, 229L)] + c(1, 9, 7, 5)
  d <- data.frame(x1 = x1, x2 = x2, x3 = x1 + x2)
  expect_identical(d$x3 - d$x1, d$x2)
  # the reference law at dilution 1e-8: the oracle's log D of the pairs (one
  # block has D = 1) and zero weight for the exact alias
  design <- .dil_design(~ x1 + x2 + x3, d)
  reference <- R2_oracle_log_D(design$X, design$columns, design$intercept)$log_D
  weight <- c(exp(1e-8 * reference[-8L]), 0)
  for(rows in list(seq_len(n), rev(seq_len(n)))){
    table <- .dil_table(.dil_bind(~ x1 + x2 + x3, d[rows, ], .dil_budget(dilution = 1)))
    expect_identical(table$status[[8L]], "singular")
    expect_identical(exp(table$log_slab[[8L]]), 0)
    result <- tryCatch(.dil_table(.dil_bind(~ x1 + x2 + x3, d[rows, ], .dil_budget(dilution = 1e-8))),
                       BayesTools_R2_dilution_ambiguous_rank = identity)
    if(!inherits(result, "condition")){
      expect_lt(.dil_max_abs(exp(result$log_slab), weight / sum(weight)), 1e-8)
    }
  }
  # x1 and x2 always open in a spiked budget: x3 can never be included
  d$w <- cos(seq_len(n))
  spiked <- .dil_budget(list(x3 = prior("spike", list(0.5)), w = prior("spike", list(0.5))), terms = c("x3", "w", "x1", "x2"),
                        total = .dil_spike())
  error <- expect_error(.dil_bind(~ x3 + w + x1 + x2, d, spiked), class = "BayesTools_R2_invalid")
  expect_match(conditionMessage(error), "The term 'x3' of the diluted R-squared budget 'R2' cannot be included under the slab",
               fixed = TRUE)

  # the depth at the leaf boundary: one node for h0 rows of a narrow design
  # and for 2 p > h0 rows of a wide one, two levels for one more row; the
  # factor keeps the cross-products of the unit columns
  h0 <- .bt_R2_dilution_leaf_height
  wide <- h0 %/% 2L + 4L
  unit_columns <- function(rows, p){
    M <- outer(seq_len(rows), seq_len(p), function(i, j) cos(0.7 * i * j + j))
    sweep(M, 2L, sqrt(colSums(M^2)), "/")
  }
  for(shape in list(c(h0, 3L, 1L), c(h0 + 1L, 3L, 2L), c(2L * wide, wide, 1L), c(2L * wide + 1L, wide, 2L))){
    M <- unit_columns(shape[[1L]], shape[[2L]])
    reduced <- .bt_R2_dilution_reduce(M)
    expect_identical(reduced$depth, shape[[3L]])
    expect_lt(.dil_max_abs(crossprod(reduced$factor), crossprod(M)), 1e-12)
  }
})

test_that("with a fixed intercept a main-effect factor block follows its fitted columns", {

  # the constant is not projected out, so the coding changes the span of the
  # factor block: D = 1/2 under treatment coding and 8/9 under +-1 codings
  d <- expand.grid(f = factor(c("A", "B")), b = c(-1, 1), rep = 1:4)
  d$x <- 1 + 0.5 * ifelse(d$f == "B", 1, -1) + d$b
  expected <- c(treatment = 1 / 2, meandif = 8 / 9, orthonormal = 8 / 9)
  for(contrast in names(expected)){
    table <- .dil_table(.dil_bind(~ f + x, d, .dil_budget(contrast = contrast), priors = list(intercept = prior("spike", list(0)))))
    expect_false(table$geometry$intercept)
    expect_lt(abs(exp(table$log_D[[4L]]) - expected[[contrast]]), 1e-14)
    expect_lt(abs(exp(table$log_slab[[4L]]) - expected[[contrast]] / (3 + expected[[contrast]])), 1e-14)
  }
})

test_that("guards: overflowing weights, exponent-driven ambiguity, realized inclusion and a tiny spike-on probability", {

  lattice <- expand.grid(a = c(-1, 1), b = c(-1, 1), c = c(-1, 1), d = c(-1, 1))
  # D = 1 - 0.99^2 at dilution 1e308: omega log D overflows, the positive row
  # is refused (not given zero mass)
  pair <- transform(lattice, x = a, y = 0.99 * a + sqrt(1 - 0.99^2) * b)
  error <- expect_error(.dil_bind(~ x + y, pair, .dil_budget(dilution = 1e308)), class = "BayesTools_R2_unavailable")
  expect_identical(conditionMessage(error), paste0(
    "The diluted inclusion prior of the R-squared budget 'R2' is unavailable: the configuration with the terms 'x', 'y' ",
    "has the positive weight D^dilution with log D = -3.917 (relative to the largest configuration) and 'dilution' = ",
    "1e+308, which overflows the range of double-precision numbers. Reduce 'dilution'."))

  # exactly orthogonal predictors at dilution 1e8: the exponent, not the design
  error <- expect_error(.dil_bind(~ x + y, transform(lattice, x = a, y = b), .dil_budget(dilution = 1e8)),
                        class = "BayesTools_R2_dilution_ambiguous_rank")
  expect_match(conditionMessage(error), paste0(
    "^The diluted inclusion prior of the R-squared budget 'R2' was rejected by diagnostics: the design of the terms 'x', ",
    "'y' is well conditioned \\(no amplification of working-precision error above 1000\\), but the exponent amplifies ",
    "that error in the weight D\\^dilution, so the weight under 'dilution' = 1e\\+08 is not determined \\(a relative ",
    "error up to [0-9.e+-]+ of the model prior\\)\\. Reduce 'dilution'\\.$"))

  # the shift: x and y always open with D = 1/65 exactly (y = a + b / 8) in
  # both configurations of the orthogonal gated z, so no row has log D = 0;
  # at dilution 1e308 omega log D overflows unless the largest supported log
  # D is subtracted first, and with the shift the exponent amplifies the
  # error of log D
  shifted <- transform(expand.grid(a = c(-1, 1), b = c(-1, 1), z = c(-1, 1), r = 1:4), x = a, y = a + 2^-3 * b)
  open_pair <- .dil_budget(list(z = prior("spike", list(0.5))), terms = c("x", "y", "z"), total = .dil_spike(),
                           dilution = 1e308)
  error <- expect_error(.dil_bind(~ z + x + y, shifted, open_pair), class = "BayesTools_R2_dilution_ambiguous_rank")
  expect_match(conditionMessage(error), paste0("the design of the terms ('z', )?'x', 'y' is well conditioned \\(no ",
    "amplification of working-precision error above 1000\\), but the exponent amplifies"))

  # realized inclusion: residual correlation 0.9 with an always-open term at
  # dilution 21.5 gives slab inclusion 0.19^21.5 / (1 + 0.19^21.5) = 3.1e-16
  # (above eps), realized under a spike-on probability 0.1 at 3.1e-17
  d <- transform(lattice, y = 0.9 * a + sqrt(0.19) * b, u = a)
  rare <- function(on, dilution) .dil_budget(list(y = prior("spike", list(0.5))), terms = c("y", "u"), dilution = dilution,
                                             total = .dil_spike(on))
  error <- expect_error(.dil_bind(~ y + u, d, rare(0.1, 21.5)), class = "BayesTools_R2_unavailable")
  expect_identical(conditionMessage(error), paste0(
    "The diluted inclusion prior of the R-squared budget 'R2' is unavailable: the term 'y' is included with probability ",
    "10^-16.51, below the resolution of double-precision probabilities, so its inclusion summaries (which use ",
    "complements) cannot represent it. Reduce 'dilution', remove the nearly aliased term, use a less extreme inclusion ",
    "probability, or raise the prior probability of the budget."))
  # a spike-on probability of 1e-300 with slab inclusion 0.19 / 1.19 is refused
  # at binding for the same reason
  expect_error(.dil_bind(~ y + u, d, rare(1e-300, 1)), "is included with probability 10^-300.8", fixed = TRUE,
               class = "BayesTools_R2_unavailable")
  # the conditionals over joint rows are normalized in log space: given a
  # core with a tiny (or subnormal) spike-on probability, the draws given y
  # open and the share law of y are those of the slab
  priors <- .dil_bind(~ y + u, d, rare(0.5, 1))$prior_list
  share <- .bt_R2_core_share_law(priors$mu_R2, "y")
  for(on in c(1e-300, .Machine$double.xmin * .Machine$double.eps)){
    slab <- priors$mu_y
    slab$core$gates$spike$p <- on
    slab$gated_slab <- TRUE
    set.seed(221)
    draws <- rng(slab, 200)
    expect_length(draws, 200)
    expect_true(all(draws != 0))
    if(on == 1e-300){
      tiny <- .bt_R2_core_share_law(slab$core, "y")
      q <- c(0.1, 0.5, 0.9)
      expect_lt(.dil_max_abs(vapply(q, .dil_mixture_cdf, numeric(1), law = tiny), vapply(q, .dil_mixture_cdf, numeric(1), law = share)),
                1e-12)
    }
  }
})

test_that("states given a pattern with a subnormal probability are normalized in log space", {

  # x = a and y = a + b over the four sign pairs, twice: D(11) = 1/2 exactly,
  # so at dilution 1030 P(11) = 2^-1030 / (3 + 2^-1030), a subnormal double;
  # given both gates open the law is the same at every exponent
  d <- transform(expand.grid(a = c(-1, 1), b = c(-1, 1), r = 1:2), x = a, y = a + b)
  conditioned <- function(dilution){
    priors <- .dil_bind(~ x + y, d, .dil_budget(dilution = dilution))$prior_list
    event <- .condition_event(priors, c("mu_x", "mu_y"), conditional_rule = "AND")
    options <- .condition_event_model_options(priors, event)
    expect_length(options$prior_lists, 1L)
    list(table = priors$mu_R2$gates$dilution, law = options$prior_lists[[1L]])
  }
  tiny <- conditioned(1030)
  p11 <- exp(tiny$table$log_slab[[4L]])
  expect_true(p11 > 0 && p11 < .Machine$double.xmin)
  states <- .bt_R2_core_states(tiny$law$mu_x$core)
  expect_identical(states$empty, 0)
  expect_identical(states$off, 0)
  expect_lt(abs(sum(states$prob) - 1), 1e-15)
  unit <- conditioned(1)
  expect_lt(abs(BayesTools::var(unit$law$mu_x) - 0.75), 1e-12)
  expect_lt(abs(mean(unit$law$mu_R2) - 3 / 7), 1e-12)
  expect_lt(abs(BayesTools::var(tiny$law$mu_x) - BayesTools::var(unit$law$mu_x)), 1e-12)
  expect_lt(abs(mean(tiny$law$mu_R2) - mean(unit$law$mu_R2)), 1e-12)
})

test_that("every gated term has representable slab inclusion, and structural gates are exact", {

  normal <- prior("normal", list(0, 1))
  lattice <- expand.grid(a = c(-1, 1), b = c(-1, 1), c = c(-1, 1), d = c(-1, 1))
  fair <- prior("spike", list(0.5))

  # a gated term aliased with an always-open term of a spiked budget is never
  # included under the slab
  d <- transform(lattice, x = a, u = a)
  error <- expect_error(.dil_bind(~ x + u, d, .dil_budget(list(x = fair), terms = c("x", "u"), total = .dil_spike())),
                        class = "BayesTools_R2_invalid")
  expect_identical(conditionMessage(error), paste0(
    "The term 'x' of the diluted R-squared budget 'R2' cannot be included under the slab: every configuration that ",
    "includes it is linearly dependent with the terms included in every slab configuration ('u'). Remove the term, ",
    "or the term that duplicates it."))

  # residual correlation 0.9 with an always-open term at dilution 30: the
  # slab inclusion 0.19^30 / (1 + 0.19^30) = 2.3e-22 is below eps
  d <- transform(lattice, y = 0.9 * a + sqrt(0.19) * b, u = a)
  error <- expect_error(.dil_bind(~ y + u, d, .dil_budget(list(y = fair), terms = c("y", "u"), total = .dil_spike(), dilution = 30)),
                        class = "BayesTools_R2_unavailable")
  expect_identical(conditionMessage(error), paste0(
    "The diluted inclusion prior of the R-squared budget 'R2' is unavailable: the term 'y' is included under the slab ",
    "with probability 10^-21.64, below the resolution of double-precision probabilities, so its inclusion summaries ",
    "(which use complements) cannot represent it. Reduce 'dilution', remove the nearly aliased term, or use a less extreme inclusion probability."))

  # the excluded side: a base probability 1 - 2^-53 leaves a closed mass of
  # about 1e-16, refused before any structural classification
  d <- transform(lattice, x = a, y = 0.5 * a + sqrt(0.75) * b)
  error <- expect_error(.dil_bind(~ x + y, d, .dil_budget(list(x = prior("spike", list(1 - 2^-53)), y = fair))),
                        class = "BayesTools_R2_unavailable")
  expect_match(conditionMessage(error), "the term 'x' is excluded under the slab with probability 10^-15.9", fixed = TRUE)
  expect_match(conditionMessage(error), "Use less extreme inclusion probabilities, or declare the term without a gate.", fixed = TRUE)

  # a spiked budget with one term, gated: its gate is open in every row
  core <- .dil_bind(~ x, transform(lattice, x = a), .dil_budget(terms = "x", total = .dil_spike()))$prior_list$mu_R2
  expect_identical(exp(core$gates$dilution$log_slab), c(0, 1))
  expect_identical(unname(.bt_R2_dilution_structural_gates(core)), TRUE)
  # with two gates both are random under the slab
  core <- .dil_bind(~ x + y, d, .dil_budget(total = .dil_spike()))$prior_list$mu_R2
  expect_identical(unname(.bt_R2_dilution_structural_gates(core)), c(FALSE, FALSE))
})

test_that("conditionals below the resolution of the sampler name the gate and the earlier configuration", {

  # D = 1 - 0.999^2 at dilution 200: P(x2 open | x1 open) = 10^-539.8,
  # while both slab marginals are about 1/2
  d <- R2_oracle_pair(60, 0.999, seed = 161)
  error <- expect_error(.dil_bind(~ x1 + x2, d, .dil_budget(dilution = 200)), class = "BayesTools_R2_unavailable")
  expect_identical(conditionMessage(error), paste0(
    "The diluted inclusion prior of the R-squared budget 'R2' is unavailable: the gate of the term 'x2' is open under ",
    "the slab with the conditional probability 10^-539.8 given the earlier gates ('x1' open), which a double ",
    "probability of the sampler cannot represent. Reduce 'dilution' or use less extreme inclusion probabilities."))
  # the helper on a constructed table (gate 1 the lowest bit of the row
  # code): the closed branch of gate 3 after (a open, b closed), row code 1,
  # has 1e-40 of the mass of its open branch, row code 5
  log_mass <- rep(0, 8)
  log_mass[[1L + 1L]] <- -40 * log(10)
  error <- expect_error(.bt_R2_dilution_conditionals(log_mass - .bt_R2_log_sum(log_mass), 3, "B", c("a", "b", "c")),
                        class = "BayesTools_R2_unavailable")
  expect_match(conditionMessage(error), "the gate of the term 'c' is closed under the slab with the conditional probability 10^-40 given the earlier gates ('a' open, 'b' closed)", fixed = TRUE)
})

test_that("structurally zero term priors are neither inclusion owners nor compulsory directions", {

  normal <- prior("normal", list(0, 1))
  lattice <- expand.grid(a = c(-1, 1), b = c(-1, 1), c = c(-1, 1), d = c(-1, 1))
  d <- transform(lattice, x = a, y = 0.6 * a + 0.8 * b, u = a)
  budget <- .dil_budget(terms = c("x", "y"))
  reference <- .dil_table(.dil_bind(~ x + y, d, budget))
  # a spike-and-slab prior whose slab is zero, and a literal zero multiplier
  # on a term equal to the gated x
  zero_slab <- prior_spike_and_slab(prior("spike", list(0)), prior_inclusion = prior("spike", list(0.5)))
  zero_multiplier <- normal
  attr(zero_multiplier, "multiply_by") <- 0
  expect_identical(.bt_R2_dilution_prior_role(zero_slab), "zero")
  expect_identical(.bt_R2_dilution_prior_role(zero_multiplier), "zero")
  for(u in list(zero_slab, zero_multiplier)){
    table <- .dil_table(.dil_bind(~ x + y + u, d, budget, priors = list(intercept = normal, u = u)))
    expect_identical(table$geometry$compulsory_terms, character())
    expect_identical(table$geometry$blocks$rank, c(1, 1))
    expect_lt(.dil_max_abs(exp(table$log_slab), exp(reference$log_slab)), 1e-15)
  }
  # a nonzero slab with an interior inclusion probability owns inclusion
  expect_identical(.bt_R2_dilution_prior_role(prior_spike_and_slab(normal, prior_inclusion = prior("spike", list(0.5)))), "owner")
  # an inclusion prior that allows one state, a point or a Bernoulli at 0 or 1
  for(state in c(0, 1)){
    for(inclusion in list(prior("spike", list(state)), prior("bernoulli", list(state)))){
      expect_identical(.bt_R2_dilution_prior_role(prior_spike_and_slab(normal, prior_inclusion = inclusion)),
                       if(state == 0) "zero" else .bt_R2_dilution_prior_role(normal))
    }
  }
  expect_identical(.bt_R2_dilution_prior_role(prior_spike_and_slab(normal, prior_inclusion = prior("bernoulli", list(0.5)))), "owner")
})

test_that("rare slab inclusion is drawn directly, and generated constants join the fit-wide clash check", {

  normal <- prior("normal", list(0, 1))
  lattice <- expand.grid(a = c(-1, 1), b = c(-1, 1), c = c(-1, 1), d = c(-1, 1))
  d <- transform(lattice, y = 0.9 * a + sqrt(0.19) * b, u = a)
  # slab inclusion 0.19^12 / (1 + 0.19^12), about 1e-9
  priors <- .dil_bind(~ y + u, d, .dil_budget(list(y = prior("spike", list(0.5))), terms = c("y", "u"),
                                              total = .dil_spike(), dilution = 12))$prior_list
  open <- .bt_R2_gate_marginals(priors$mu_R2$gates, priors$mu_R2$terms)$open[["y"]]
  expect_lt(abs(open / (0.5 * 0.19^12 / (1 + 0.19^12)) - 1), 1e-10)
  slab <- priors$mu_y
  slab$gated_slab <- TRUE
  set.seed(171)
  draws <- rng(slab, 200)
  expect_length(draws, 200)
  expect_true(all(draws != 0))

  # a generated constant named like a node of its own formula, and a global
  # prior named like it
  d <- R2_oracle_pair(60, 0.5, seed = 172)
  d$R2_gate_slab2 <- stats::rnorm(60)
  expect_error(.dil_bind(~ x1 + x2 + R2_gate_slab2, d, .dil_budget(terms = c("x1", "x2")),
                         priors = list(intercept = normal, R2_gate_slab2 = normal)),
               paste0("The constants of the diluted R-squared budget 'R2' would be named 'mu_R2_gate_slab2', which the ",
                      "formula already uses; rename the budget."), fixed = TRUE, class = "BayesTools_R2_invalid")
  expect_error(
    JAGS_fit("model{ }", data = list(), prior_list = list(mu_R2_gate_slab2 = normal),
             formula_list = list(mu = ~ x1 + x2), formula_data_list = list(mu = d),
             formula_prior_list = list(mu = list(intercept = normal, R2 = .dil_budget())),
             chains = 1, adapt = 100, burnin = 100, sample = 100, silent = TRUE),
    paste0("formula parameter 'mu' (the constants of the diluted R-squared budget 'R2') and 'prior_list' define the ",
           "same JAGS node 'mu_R2_gate_slab2'. Rename a formula parameter or predictor so that the node names differ."),
    fixed = TRUE)

  # the constants are formula data, not parameters: a bound model does not
  # monitor them, and its parameter map and catalog do not contain them
  output <- .dil_bind(~ x1 + x2, d, .dil_budget(terms = c("x1", "x2"), total = .dil_spike()))
  expect_identical(output$data$mu_R2_gate_slab2, .dil_table(output)$conditional[[2L]])
  monitor <- JAGS_to_monitor(output$prior_list)
  expect_false(any(grepl("slab", monitor, fixed = TRUE)))
  columns <- c("mu_intercept", "mu_x1", "prior_par_z_mu_x1", "mu_x2", "prior_par_z_mu_x2", "mu_R2", "mu_R2_indicator",
               "mu_R2_gate[1]", "mu_R2_gate[2]", "mu_R2_open[1]", "mu_R2_open[2]", "mu_R2_allocation[1]",
               "mu_R2_allocation[2]", "prior_par_eta_mu_R2_allocation[1]", "prior_par_eta_mu_R2_allocation[2]",
               "mu_R2_variable")
  expect_setequal(unique(.bt_jags_parameter_base(columns)), monitor)
  fit <- .prior_monitor_test_fit(output, columns)
  expect_false(any(grepl("gate_slab", unlist(parameter_map(fit)), fixed = TRUE)))
  expect_false(any(grepl("gate_slab", unlist(parameter_catalog(fit)$quantities), fixed = TRUE)))
})

# JAGS_fit() with the diluted budget 'budget' (constant
# 'mu_<budget>_gate_slab2') in the formula 'mu' and an optional second
# formula; the generated names are checked before the model is compiled.
.dil_names_fit <- function(syntax = "model{ }", data = list(), second = NULL, budget = "R2", prior_list = NULL){
  d <- R2_oracle_pair(40, 0.5, seed = 173)
  d$z_gate_slab2 <- stats::rnorm(40)
  normal <- prior("normal", list(0, 1))
  formula_list <- list(mu = ~ x1 + x2)
  formula_prior_list <- list(mu = stats::setNames(list(normal, .dil_budget()), c("intercept", budget)))
  if(!is.null(second)){
    formula_list[[second$name]] <- second$formula
    formula_prior_list[[second$name]] <- c(list(intercept = normal), second$priors)
  }
  JAGS_fit(syntax, data = data, prior_list = prior_list, formula_list = formula_list,
           formula_data_list = stats::setNames(rep(list(d), length(formula_list)), names(formula_list)),
           formula_prior_list = formula_prior_list, chains = 1, adapt = 100, burnin = 100, sample = 100, silent = TRUE)
}
.dil_names_message <- function(collision, budget = "R2"){
  paste0("The constants of the diluted R-squared budget '", budget, "' of the formula 'mu' would be named 'mu_", budget,
         "_gate_slab2', which ", collision, "; rename the budget.")
}

test_that("a generated constant named like the output or the data of another formula is refused", {

  # a second formula whose linear predictor has the constant's name (at stage
  # 1 JAGS failed to compile with a dimension mismatch)
  expect_error(.dil_names_fit(second = list(name = "mu_R2_gate_slab2", formula = ~ 1)),
               .dil_names_message("is the output of the formula 'mu_R2_gate_slab2'"), fixed = TRUE,
               class = "BayesTools_R2_invalid")
  # the budget 'b_data_z' of 'mu' generates 'mu_b_data_z_gate_slab2', the
  # data of the term 'z_gate_slab2' of a formula 'mu_b'
  expect_error(.dil_names_fit(second = list(name = "mu_b", formula = ~ z_gate_slab2,
                                            priors = list(z_gate_slab2 = prior("normal", list(0, 1)))), budget = "b_data_z"),
               .dil_names_message("the data of the formula 'mu_b' already use", budget = "b_data_z"), fixed = TRUE,
               class = "BayesTools_R2_invalid")
})

test_that("a generated constant named like model data is refused, also with an identical value", {

  # (at stage 1 an identical value merged silently and another value stopped
  # the data merge)
  d <- R2_oracle_pair(40, 0.5, seed = 173)
  bound <- .dil_bind(~ x1 + x2, d, .dil_budget())
  for(value in list(bound$data$mu_R2_gate_slab2, c(0.1, 0.9))){
    expect_error(.dil_names_fit(data = list(mu_R2_gate_slab2 = value)), .dil_names_message("the model 'data' already use"),
                 fixed = TRUE, class = "BayesTools_R2_invalid")
  }
})

test_that("a generated constant that the model syntax defines or reads is refused", {

  # (at stage 1 a stochastic definition was silently observed at the
  # constants, a deterministic one or a data block failed to compile, and a
  # read silently used the constants)
  for(syntax in c("model{ for(i in 1:2){ mu_R2_gate_slab2[i] ~ dbeta(1, 1) } }",
                  "model{ mu_R2_gate_slab2 <- c(0.3, 0.7) }",
                  "data{ mu_R2_gate_slab2 <- c(0.3, 0.7) } model{ }",
                  "model{ z ~ dnorm(mu_R2_gate_slab2[1], 1) }")){
    expect_error(.dil_names_fit(syntax = syntax, data = list(z = 0.2)),
                 .dil_names_message("the model syntax already defines or reads"), fixed = TRUE,
                 class = "BayesTools_R2_invalid")
  }
  # a comment that mentions the name is not a node
  bound <- .dil_bind(~ x1 + x2, R2_oracle_pair(40, 0.5, seed = 173), .dil_budget())
  expect_invisible(.bt_R2_dilution_check_fit_names(list(mu = bound), list(z = 1),
                                                   "model{ # mu_R2_gate_slab2\n z ~ dnorm(0, 1) }"))
})

test_that("a generated constant named like a name of the user carries the class of the generated-node check", {

  cases <- list(
    list(args = list(data = list(mu_R2_gate_slab2 = c(0.1, 0.9))), name = "mu_R2_gate_slab2", source = "data"),
    list(args = list(prior_list = list(`mu_R2_gate_slab2[1]` = prior("beta", list(2, 2)))),
         name = "mu_R2_gate_slab2[1]", source = "prior_list"),
    list(args = list(syntax = "model{ mu_R2_gate_slab2 <- c(0.3, 0.7) }"), name = "mu_R2_gate_slab2", source = "syntax")
  )
  for(case in cases){
    condition <- tryCatch(do.call(.dil_names_fit, case$args), error = identity)
    expect_s3_class(condition, "BayesTools_R2_invalid")
    expect_s3_class(condition, "BayesTools_generated_node_name")
    expect_identical(condition[c("name", "source", "owner")], list(name = case$name, source = case$source,
      owner = "the diluted R-squared budget 'R2' of the formula 'mu' (its constants)"))
  }
  # the output of another formula is no name of the user
  condition <- tryCatch(.dil_names_fit(second = list(name = "mu_R2_gate_slab2", formula = ~ 1)), error = identity)
  expect_s3_class(condition, "BayesTools_R2_invalid")
  expect_false(inherits(condition, "BayesTools_generated_node_name"))
})

test_that("a generated constant that an indexed 'prior_list' entry names is refused", {

  # (an entry 'mu_R2_gate_slab2[1]' is emitted as an element of the node
  # 'mu_R2_gate_slab2'; without the check JAGS observed it at the first
  # constant, every draw 0.5)
  beta <- prior("beta", list(2, 2))
  expect_error(.dil_names_fit(prior_list = list(`mu_R2_gate_slab2[1]` = beta)),
               .dil_names_message("the 'prior_list' entry 'mu_R2_gate_slab2[1]' already defines"), fixed = TRUE,
               class = "BayesTools_R2_invalid")
  # an unrelated indexed entry, and one whose root only starts like the
  # constant, fit and are sampled (rjags does not match the initial value of
  # an indexed entry to its node and warns)
  fit <- withCallingHandlers(
    .dil_names_fit(prior_list = list(`w[1]` = beta, `mu_R2_gate_slab20[1]` = beta)),
    warning = function(w) if(startsWith(conditionMessage(w), "Unused initial value")) invokeRestart("muffleWarning"))
  draws <- as.matrix(fit$mcmc[[1L]])
  expect_gt(length(unique(draws[, "w[1]"])), 1L)
  expect_gt(length(unique(draws[, "mu_R2_gate_slab20[1]"])), 1L)
})

test_that("diluted budgets refuse invalid and unavailable specifications with classed conditions", {

  set.seed(101)
  d <- R2_oracle_pair(60, 0.4, seed = 101)
  d$u <- d$x1
  d$x3 <- stats::rnorm(60)
  d$f <- ordered(rep(c("lo", "mid", "hi"), 20), levels = c("lo", "mid", "hi"))
  normal <- prior("normal", list(0, 1))

  # invalid exponents
  for(value in list(-1, NA_real_, Inf, "a", c(1, 2), NULL)){
    expect_error(.dil_budget(dilution = value), class = "BayesTools_R2_invalid")
  }
  # nothing to dilute: no gates, or no gated term in this formula
  expect_error(.dil_bind(~ x1 + x2, d, .dil_budget(inclusion = NULL)), "there is nothing to dilute",
               class = "BayesTools_R2_invalid")
  expect_error(.dil_bind(~ x1 + x2, d, .dil_budget(list(x3 = prior("spike", list(0.5))), terms = c("x1", "x2", "x3"))),
               "no gated term in this formula", class = "BayesTools_R2_invalid")
  # a gated term absorbed by a compulsory term
  expect_error(.dil_bind(~ x1 + x2 + u, d, .dil_budget(terms = c("x1", "x2")), priors = list(intercept = normal, u = normal)),
               "The term 'x1' of the R-squared budget 'R2' has no design direction outside the compulsory terms",
               class = "BayesTools_R2_invalid")
  # every slab configuration singular: aliased ungated terms of a spiked budget
  expect_error(.dil_bind(~ x2 + x1 + u, d, .dil_budget(list(x2 = prior("spike", list(0.5))), total = .dil_spike())),
               "has no configuration whose design blocks are linearly independent", class = "BayesTools_R2_invalid")
  # more gated terms than the table supports
  wide <- as.data.frame(matrix(stats::rnorm(60 * 13), 60, dimnames = list(NULL, paste0("v", 1:13))))
  error <- expect_error(.dil_bind(stats::reformulate(names(wide)), wide, .dil_budget()), class = "BayesTools_R2_unavailable")
  expect_match(conditionMessage(error), "unavailable for 13 gated terms: its exact configuration table supports at most 12", fixed = TRUE)

  # another inclusion owner of the formula
  owners <- list(
    gated_budget = list(Other = prior_R2(terms = "x3", inclusion = prior("spike", list(0.5)))),
    spiked_budget = list(Other = prior_R2(terms = "x3", total = .dil_spike())),
    spike_and_slab = list(x3 = prior_spike_and_slab(normal)),
    zero_mixture = list(x3 = prior_mixture(list(normal, prior("spike", list(0))), is_null = c(FALSE, TRUE))),
    ordered = list(f = prior_ordered(prior_spike_and_slab(prior("normal", list(0, 1)), prior("spike", list(0.5)))))
  )
  for(name in names(owners)){
    formula <- if(identical(name, "ordered")) ~ x1 + x2 + f else ~ x1 + x2 + x3
    error <- expect_error(.dil_bind(formula, d, .dil_budget(terms = c("x1", "x2")),
                                    priors = c(list(intercept = normal), owners[[name]])), class = "BayesTools_R2_unavailable")
    expect_match(conditionMessage(error), "is not yet available in a formula with another inclusion owner", fixed = TRUE)
  }
  # always-present terms are compulsory: a plain budget, a mixture of
  # nonzero slabs, a spike-and-slab intercept
  compulsory <- list(
    list(Other = prior_R2(terms = "x3")),
    list(x3 = prior_mixture(list(normal, prior("normal", list(1, 1))), is_null = c(FALSE, FALSE)))
  )
  for(priors in compulsory){
    table <- .dil_table(.dil_bind(~ x1 + x2 + x3, d, .dil_budget(terms = c("x1", "x2")), priors = c(list(intercept = normal), priors)))
    expect_identical(table$geometry$compulsory_terms, "x3")
  }
})

test_that("dilution = 0, explicit or omitted, leaves objects, syntax and laws unchanged", {

  set.seed(111)
  d <- R2_oracle_pair(60, 0.6, seed = 111)
  build <- function(...) prior_R2(total = .dil_spike(0.6), inclusion = prior("beta", list(1, 1)), model = R2_model(sigma = 1), ...)
  omitted <- build()
  explicit <- build(dilution = 0)
  expect_false("dilution" %in% names(omitted))
  expect_identical(explicit$dilution, 0)
  plain <- .dil_bind(~ x1 + x2, d, omitted)
  zero <- .dil_bind(~ x1 + x2, d, explicit)
  expect_identical(.JAGS_add_priors.fun(zero$prior_list), .JAGS_add_priors.fun(plain$prior_list))
  expect_identical(zero$data, plain$data)
  expect_identical(zero$prior_list$mu_R2, plain$prior_list$mu_R2)
  expect_null(plain$prior_list$mu_R2$gates$dilution)
  strip <- function(prior){
    prior$budget$dilution <- NULL
    prior
  }
  expect_identical(strip(zero$prior_list$mu_x1), plain$prior_list$mu_x1)
  set.seed(1)
  a <- .bt_R2_core_draws(zero$prior_list$mu_R2, 100)
  set.seed(1)
  b <- .bt_R2_core_draws(plain$prior_list$mu_R2, 100)
  expect_identical(a, b)
  expect_identical(mcdf(zero$prior_list$mu_x1, 0.2), mcdf(plain$prior_list$mu_x1, 0.2))
})

test_that("prints name the base law and the exponent", {

  budget <- .dil_budget(prior("beta", list(1, 1)), dilution = 0.5, total = .dil_spike(0.5))
  expect_output(print(budget), "inclusion:  base law: every term with a shared rate ~ Beta(1, 1)", fixed = TRUE)
  expect_output(print(budget), "dilution:   0.5 (the base law is tilted", fixed = TRUE)
  expect_false(any(grepl("dilution", capture.output(print(.dil_budget(dilution = 0))), fixed = TRUE)))
  d <- R2_oracle_pair(60, 0.9, seed = 121)
  core <- .dil_bind(~ x1 + x2, d, budget)$prior_list$mu_R2
  expect_identical(print(core, silent = TRUE), "R2 gated budget 'R2': R2 = 0 with probability 0.5, R2 ~ Beta(1.5, 2) in the full model, dilution 0.5")
})

# the data of the coefficient guard checks: a budget over x and z, and the
# terms q, ordered factors f (three levels) and h (two) and a factor g
# outside it
.dil_guard_data <- function(){
  set.seed(28)
  d <- data.frame(x = stats::rnorm(80))
  d$z <- d$x + stats::rnorm(80, sd = 0.6)
  d$q <- d$x - d$z + stats::rnorm(80, sd = 0.35)
  d$f <- ordered(rep(c("lo", "mid", "hi"), length.out = 80), levels = c("lo", "mid", "hi"))
  d$g <- factor(rep(c("a", "b", "c"), length.out = 80))
  d$h <- ordered(rep(c("a", "b"), length.out = 80), levels = c("a", "b"))
  d
}
# the formula binding with the prior 'coefficient' of the term 'term' (none
# when NULL), the intercept prior 'intercept' and the further formula priors
# 'priors'; the condition of a refusal
.dil_guard_bind <- function(coefficient, term = "q", intercept = prior("normal", list(0, 1)), priors = list()){
  budget <- prior_R2(terms = c("x", "z"), inclusion = prior("spike", list(0.5)), model = R2_model(sigma = 1),
                     dilution = 2)
  priors <- c(list(intercept = intercept, R2 = budget), priors)
  if(!is.null(coefficient)) priors[[term]] <- coefficient
  formula <- stats::as.formula(paste("~ x + z +", term))
  tryCatch(JAGS_formula(formula, "mu", .dil_guard_data(), priors), error = identity)
}

test_that("the underflow of JAGS's t sampler is charged wherever a t law is drawn with dt()", {

  # (JAGS draws a t variable as z / sqrt(rchisq(df) / df), rchisq() through
  # rgamma(df / 2), which underflows to 0 at few degrees of freedom so that
  # the draw is infinite; at a48f1ca6 the guard did not count it and
  # accepted t(0, 1, 0.04), whose draws were infinite at a rate of about
  # 3e-7 in a JAGS simulation)
  paths <- function(df) list(
    q           = list(coefficient = prior("t", list(0, 1, df))),
    truncated   = list(coefficient = prior("t", list(0, 1, df), list(0, Inf))),
    intercept   = list(coefficient = prior("normal", list(0, 1)), intercept = prior("t", list(0, 1, df))),
    treatment   = list(coefficient = prior_factor("t", list(0, 1, df), contrast = "treatment"), term = "g"),
    independent = list(coefficient = prior_factor("t", list(0, 1, df), contrast = "independent"), term = "g"),
    orthonormal = list(coefficient = prior_factor("mt", list(0, 1, df), contrast = "orthonormal"), term = "g")
  )
  for(df in c(0.04, 0.07)){
    for(path in names(paths(df))){
      condition <- do.call(.dil_guard_bind, paths(df)[[path]])
      expect_s3_class(condition, "BayesTools_R2_unavailable")
      expect_match(conditionMessage(condition), paste0(
        "(most of it from JAGS's sampler of the t law, whose Gamma variable underflows to zero at few degrees of ",
        "freedom: its t prior has ", df, " degrees of freedom). Give the t prior at least 0.1 degrees of freedom, ",
        "or set 'dilution' = 0."), fixed = TRUE, info = paste(path, df))
    }
  }
  for(path in names(paths(0.1))){
    output <- do.call(.dil_guard_bind, paths(0.1)[[path]])
    expect_false(inherits(output, "error"), info = path)
    expect_identical(.dil_table(output)$geometry$compulsory_terms,
                     if(path %in% c("treatment", "independent", "orthonormal")) "g" else "q", info = path)
    if(path == "intercept") expect_true(.dil_table(output)$geometry$intercept)
  }
  # a t prior with an expression scale (a conditional law)
  for(df in c(0.04, 0.07)){
    condition <- .dil_multiplier_fit(NULL, prior_list = list(s = prior("uniform", list(1, 2))),
                                     coefficient = prior("t", list(0, expression(s), df)))
    expect_s3_class(condition, "BayesTools_R2_unavailable")
    expect_match(conditionMessage(condition), paste0("its t prior has ", df, " degrees of freedom"), fixed = TRUE)
  }
  fit <- .dil_multiplier_fit(NULL, prior_list = list(s = prior("uniform", list(1, 2))),
                             coefficient = prior("t", list(0, expression(s), 0.1)))
  expect_identical(.dil_fit_table(fit)$geometry$compulsory_terms, "q")

  # the charge: the Gamma underflow at df / 2 (a Cauchy law has df = 1),
  # divided by the mass that a truncation's rejection keeps
  u <- .bt_R2_gamma_sampler_underflow
  for(df in c(0.02, 0.04, 0.07, 0.1)){
    expect_identical(.bt_R2_leaf(prior("t", list(0, 1, df)), dep = "q")$extra, u(df / 2))
    expect_identical(.bt_R2_leaf(prior("t", list(0, 1, df), list(0, Inf)), dep = "q")$extra,
                     u(df / 2) / (0.25 * (1 - 2^-20) - u(df / 2)))
  }
  expect_identical(.bt_R2_leaf(prior("cauchy", list(0, 1)), dep = "q")$extra, u(0.5))
  expect_identical(.bt_R2_leaf(prior("normal", list(0, 1)), dep = "q")$extra, 0)
})

test_that("the charge of the t sampler bounds the infinite draws of JAGS", {

  # 5e5 draws of dt(0, 1, 0.02); the law itself is infinite with probability
  # 2 pt(DBL_MAX, 0.02, lower = FALSE), about 1e-6, and JAGS's sampler adds
  # its Gamma underflow (about 6e-4); the charge of the leaf (u(0.01), about
  # 3.4e-3) must cover the upper end of the exact Poisson interval of the
  # count at level 1 - 1e-9 (0 at a48f1ca6)
  syntax <- "model{ for(i in 1:N){ x[i] ~ dt(0, 1, 0.02); bad[i] <- step(abs(x[i]) - 1.0E308) }
                    n_inf <- sum(bad[]) }"
  model <- rjags::jags.model(textConnection(syntax), data = list(N = 1e4), n.chains = 1, n.adapt = 0, quiet = TRUE,
                             inits = list(.RNG.name = "base::Mersenne-Twister", .RNG.seed = 7))
  count <- sum(as.matrix(rjags::coda.samples(model, "n_inf", n.iter = 50, progress.bar = "none")))
  interval <- stats::poisson.test(count, 5e5, conf.level = 1 - 1e-9)$conf.int
  law <- 2 * stats::pt(.Machine$double.xmax, 0.02, lower.tail = FALSE)
  expect_gt(interval[[1L]], law)
  expect_lte(interval[[2L]], .bt_R2_leaf(prior("t", list(0, 1, 0.02)), dep = "q")$extra)
})

test_that("a mixture node charges the other components that JAGS draws on every iteration", {

  # (the emitter writes c_1 * (indicator == 1) + c_2 * (indicator == 2) and
  # a spike-and-slab node as its slab times its indicator, every component
  # drawn on every iteration, so an unselected component that is not finite
  # makes the coefficient NaN; at a48f1ca6 the guard bounded the selected
  # component only and accepted the pair below, whose coefficient is NaN
  # with probability 1.33e-12)
  pair <- function(m) prior_mixture(list(prior("lognormal", list(m, 2)), prior("lognormal", list(m, 2.0000001))),
                                    is_null = c(FALSE, FALSE))
  overflow <- function(m, s) stats::pnorm(log(.Machine$double.xmax), m, s, lower.tail = FALSE)
  condition <- .dil_guard_bind(pair(695.6))
  expect_s3_class(condition, "BayesTools_R2_unavailable")
  bound <- as.numeric(sub(".*with prior probability up to ([0-9.e+-]+) \\(above 1e-12\\).*", "\\1",
                          conditionMessage(condition)))
  expect_gte(bound, 1 - (1 - overflow(695.6, 2)) * (1 - overflow(695.6, 2.0000001)))
  expect_identical(.dil_table(.dil_guard_bind(pair(695)))$geometry$compulsory_terms, "q")
  # the coordinates of a factor mixture, emitted as the same sum
  factor_pair <- function(m) prior_mixture(list(prior_factor("lognormal", list(m, 2), contrast = "treatment"),
                                                prior_factor("lognormal", list(m, 2.0000001), contrast = "treatment")),
                                           is_null = c(FALSE, FALSE))
  expect_s3_class(.dil_guard_bind(factor_pair(695.6), term = "g"), "BayesTools_R2_unavailable")
  expect_identical(.dil_table(.dil_guard_bind(factor_pair(695), term = "g"))$geometry$compulsory_terms, "g")
  # without the compilation context (.bt_law_prior(), .bt_R2_components_zero())
  expect_identical(.bt_R2_components_zero(.bt_law_prior(pair(695.6), "w", "w")$components), NA)
  expect_false(.bt_R2_components_zero(.bt_law_prior(pair(695), "w", "w")$components))

  # the charge of each branch: the non-finite probability of the other
  # drawn components (a node of the model, resolved in its context)
  extras <- function(prior){
    resolved <- .bt_R2_resolve(quote(m), list(prior_list = list(m = prior), data = list()))
    vapply(resolved$assignments, function(a) sum(vapply(a$leaves, `[[`, numeric(1), "extra")), numeric(1))
  }
  mixture <- extras(prior_mixture(list(prior("normal", list(0, 1)), prior("lognormal", list(695.6, 2))),
                                  is_null = c(FALSE, FALSE)))
  expect_gte(mixture[[1L]], overflow(695.6, 2))
  expect_lt(mixture[[1L]], 1.1 * overflow(695.6, 2))
  expect_lt(mixture[[2L]], 1e-300)
  # the spike of a spike-and-slab node is its slab times zero
  spike <- extras(prior_spike_and_slab(prior("lognormal", list(700, 2))))
  expect_gte(spike[[1L]], overflow(700, 2))
  expect_lt(spike[[1L]], 1.1 * overflow(700, 2))
  expect_identical(spike[[2L]], 0)
  # the PET term of a publication-bias mixture is its source times
  # equals(bias_indicator, k), the source drawn in every branch
  bias <- prior_mixture(list(prior_none(), prior_PET("lognormal", list(700, 2))), components = c("null", "alternative"))
  resolved <- .bt_R2_resolve(quote(PET), list(prior_list = list(bias = bias), data = list()))
  pet <- vapply(resolved$assignments, function(a) sum(vapply(a$leaves, `[[`, numeric(1), "extra")), numeric(1))
  expect_gte(pet[[1L]], overflow(700, 2))
  expect_lt(pet[[1L]], 1.1 * overflow(700, 2))
  expect_identical(pet[[2L]], 0)
  # an ordinary hierarchical mixture keeps its decision
  fit <- .dil_multiplier_fit(NULL, prior_list = list(tau = prior_mixture(list(prior("uniform", list(1, 2)),
                                                                              prior("uniform", list(2, 3))))),
                             coefficient = prior("normal", list(0, expression(tau))))
  expect_identical(.dil_fit_table(fit)$geometry$compulsory_terms, "q")
})

# the fit of the formula of .dil_guard_bind() with the declared priors
# 'prior_list' and the further data 'data' of the model; the condition of a
# refusal
.dil_guard_fit <- function(coefficient, term = "q", prior_list = NULL, intercept = prior("normal", list(0, 1)),
                           data = list()){
  budget <- prior_R2(terms = c("x", "z"), inclusion = prior("spike", list(0.5)), model = R2_model(sigma = 1),
                     dilution = 2)
  priors <- list(intercept = intercept, R2 = budget)
  priors[[term]] <- coefficient
  tryCatch(JAGS_fit(
    "model{ for(i in 1:N_mu){ y[i] ~ dnorm(mu[i], 1) } }", data = c(list(y = rep(0, 80)), data), prior_list = prior_list,
    formula_list = list(mu = stats::as.formula(paste("~ x + z +", term))), formula_data_list = list(mu = .dil_guard_data()),
    formula_prior_list = list(mu = priors), chains = 1, adapt = 100, burnin = 100, sample = 100, seed = 854,
    silent = TRUE), error = identity)
}

test_that("the coefficients of an ordered term have the law of their emitted product", {

  # (each level's coefficient is the total times its Dirichlet share, drawn
  # as a ratio of Gamma variables; at a48f1ca6 no ordered prior had a law and
  # every compulsory ordered term was refused, while 180a6e60 fitted them)
  half <- prior("normal", list(0, 1), list(0, Inf))
  normal_table <- .dil_table(.dil_guard_bind(prior_ordered(prior("normal", list(0, 1))), term = "f"))
  expect_identical(normal_table$geometry$compulsory_terms, "f")
  expect_identical(.dil_table(.dil_guard_bind(prior_ordered(half), term = "f"))$geometry$compulsory_terms, "f")
  fit <- .dil_guard_fit(prior_ordered(prior("normal", list(0, expression(tau)))), term = "f",
                        prior_list = list(tau = half))
  expect_identical(.dil_fit_table(fit)$geometry$compulsory_terms, "f")
  # two levels: one share, 1 = eta / eta
  expect_identical(.dil_table(.dil_guard_bind(prior_ordered(prior("normal", list(0, 1))), term = "h"))$geometry$
                     compulsory_terms, "h")

  # a total that would be refused as a scalar prior is refused, naming it
  for(total in list(prior("lognormal", list(705, 2)), prior("gamma", list(0.01, 1)))){
    condition <- .dil_guard_bind(prior_ordered(total), term = "f")
    expect_s3_class(condition, "BayesTools_R2_unavailable")
    expect_match(conditionMessage(condition), paste0(
      "but the coefficient 'mu_f[1]' of the term (its ordered prior's total times its allocation), with the factor ",
      "'mu_f_ordered_total' taking values in [0, Inf], can be exactly zero"), fixed = TRUE)
    expect_s3_class(.dil_guard_bind(total), "BayesTools_R2_unavailable")
  }
  # and an allocation whose Gamma variables underflow, naming its share
  condition <- .dil_guard_bind(prior_ordered(prior("normal", list(0, 1)),
                                             allocation = prior("dirichlet", list(c(0.01, 0.01)))), term = "f")
  expect_s3_class(condition, "BayesTools_R2_unavailable")
  expect_match(conditionMessage(condition), "with the factor 'mu_f_ordered_alloc_f_1[1]' taking values in [0, 1]",
               fixed = TRUE)
  # a total with a structural zero keeps its role
  expect_identical(.dil_table(.dil_guard_bind(prior_ordered(prior("spike", list(0))), term = "f"))$geometry$
                     compulsory_terms, character())
  expect_match(conditionMessage(.dil_guard_bind(prior_ordered(prior_spike_and_slab(prior("normal", list(0, 1)))),
                                                term = "f")),
               "the prior of the term 'f' can also exclude terms", fixed = TRUE)

  # the emitted model, drawn forward: no level coefficient is zero,
  # subnormal or not finite
  output <- .dil_guard_bind(prior_ordered(prior("normal", list(0, 1))), term = "f")
  syntax <- JAGS_add_priors("model{}", output$prior_list["mu_f"])
  model <- rjags::jags.model(textConnection(syntax), n.chains = 1, n.adapt = 0, quiet = TRUE,
                             inits = list(.RNG.name = "base::Mersenne-Twister", .RNG.seed = 3))
  draws <- as.matrix(rjags::coda.samples(model, "mu_f", n.iter = 1e5, progress.bar = "none"))
  expect_identical(dim(draws), c(1e5L, 2L))
  expect_true(all(is.finite(draws) & abs(draws) >= 2^-1022))
})

test_that("the coefficients of a regularized term have the law of their emitted statement", {

  # (a regularized coefficient is drawn by dnorm() or ddexp() with the
  # precision or rate expression of its global, local and slab scales; at
  # a48f1ca6 these had no law and the compulsory terms were refused, while
  # 180a6e60 fitted them)
  regularized <- function(family, scale, terms = "q", ...){
    list(reg = prior_regularized(family, scale, terms = terms, ...))
  }
  twin <- .dil_table(.dil_guard_bind(prior("normal", list(0, 1))))
  for(priors in list(regularized("horseshoe", 1), regularized("ridge", prior("uniform", list(0.2, 0.3))),
                     regularized("lasso", prior("uniform", list(0.2, 0.3))),
                     regularized("horseshoe", 1, slab_scale = 2))){
    table <- .dil_table(.dil_guard_bind(NULL, priors = priors))
    expect_identical(table$geometry$compulsory_terms, "q")
    expect_equal(table$log_slab, twin$log_slab, tolerance = 1e-12)
  }
  expect_equal(twin$log_slab[[4L]], -5.90015, tolerance = 1e-6)
  table <- .dil_table(.dil_guard_bind(NULL, term = "g", priors = regularized("horseshoe", 1, terms = "g")))
  expect_identical(table$geometry$compulsory_terms, "g")

  # a scale whose precision overflows is refused
  condition <- .dil_guard_bind(NULL, priors = regularized("horseshoe", 1e-300))
  expect_s3_class(condition, "BayesTools_R2_unavailable")
  expect_match(conditionMessage(condition), "exp(-2 * (log(1e-300) + log(mu_q_local_1)))", fixed = TRUE)
})

test_that("an intercept point prior at an observed location is a known constant", {

  # (at a48f1ca6 the intercept's role ignored the model data and refused
  # point(k) with an observed k; 180a6e60 made it a compulsory direction)
  twin <- .dil_fit_table(.dil_guard_fit(prior("normal", list(0, 1)), intercept = prior("point", list(2))))
  fit <- .dil_guard_fit(prior("normal", list(0, 1)), intercept = prior("point", list(expression(k))),
                        data = list(k = 2))
  expect_identical(.dil_fit_table(fit), twin)
  expect_false(twin$geometry$intercept)
  expect_equal(twin$log_slab[[4L]], -5.92067, tolerance = 1e-6)
  # the fit records the law of the location, which a rebuild replays
  expect_identical(attr(fit, "prior_list")$mu_R2$gates$dilution$multipliers, list(k = list(law = "constant", value = 2)))

  # a location that varies is a compulsory direction, guarded
  twin <- .dil_fit_table(.dil_guard_fit(prior("normal", list(0, 1))))
  fit <- .dil_guard_fit(prior("normal", list(0, 1)), intercept = prior("point", list(expression(s))),
                        prior_list = list(s = prior("uniform", list(1, 2))))
  expect_identical(.dil_fit_table(fit)[c("geometry", "log_slab")], twin[c("geometry", "log_slab")])
  expect_true(twin$geometry$intercept)
  expect_equal(twin$log_slab[[4L]], -5.90015, tolerance = 1e-6)
  condition <- .dil_guard_fit(prior("normal", list(0, 1)), intercept = prior("point", list(expression(s))),
                              prior_list = list(s = prior("uniform", list(1e-320, 2e-320))))
  expect_s3_class(condition, "BayesTools_R2_unavailable")
  expect_match(conditionMessage(condition), "needs the term 'intercept' to be present on every draw", fixed = TRUE)
})

test_that("a prior whose law the guard does not establish is named as not supported", {

  # (at a48f1ca6 the message said that the law was not established and
  # advised rescaling, which does not apply to the family or structure)
  message <- function(subject, printed, term = "q") paste0(
    "Dilution of the R-squared budget 'R2' needs the term '", term, "' to be present on every draw with a coefficient ",
    "that varies in the double-precision arithmetic of the model, but ", subject, ", ", printed, ", is not supported ",
    "for a term outside a diluted budget (its prior has expression parameters, so its law is not established). ",
    "Choose another prior for the term, or set 'dilution' = 0.")
  truncated_t <- prior("t", list(0, 1, expression(nu)), list(0, Inf))
  nu <- list(nu = prior("uniform", list(2, 10)))
  condition <- .dil_guard_fit(truncated_t, prior_list = nu)
  expect_s3_class(condition, "BayesTools_R2_unavailable")
  expect_identical(conditionMessage(condition), message("its prior", "Student-t(0, 1, nu)[0, Inf]"))
  condition <- .dil_guard_fit(prior("gamma", list(expression(a), 1), list(1, Inf)),
                              prior_list = list(a = prior("uniform", list(1, 2))))
  expect_s3_class(condition, "BayesTools_R2_unavailable")
  expect_identical(conditionMessage(condition), message("its prior", "Gamma(a, 1)[1, Inf]"))
  condition <- .dil_guard_fit(prior_ordered(truncated_t), term = "f", prior_list = nu)
  expect_s3_class(condition, "BayesTools_R2_unavailable")
  expect_identical(conditionMessage(condition), message("its ordered prior's total", "Student-t(0, 1, nu)[0, Inf]",
                                                        term = "f"))
})

test_that("a t prior with expression degrees of freedom integrates its bounds over their law", {

  # (the monotonicity in nu that the integrated bounds use: the density at
  # the location and at one scale from it increases to the normal one, the
  # tail beyond the location and the underflow of the sampler decrease)
  nu <- 10^seq(-3, 4, by = 0.01)
  for(z in c(0, 1)){
    density <- stats::dt(z, nu)
    expect_true(all(diff(density) > 0) && all(density < stats::dnorm(z)), info = z)
  }
  for(z in c(1e-8, 0.5, 1, 3, 30, 1e10, 1e300)){
    log_tail <- stats::pt(z, nu, lower.tail = FALSE, log.p = TRUE)
    expect_true(all(diff(log_tail) <= 1e-13 * abs(log_tail[-1L])), info = z)
  }
  underflow <- vapply(nu, .bt_R2_t_sampler_underflow, numeric(1))
  expect_true(all(diff(underflow) <= 0))
  # the bound of an expectation dominates it: the underflow of the sampler
  # at nu ~ gamma(2, 0.1), exactly about 2.7e-7 (the bound is about 7.2e-7)
  pieces <- .bt_R2_integrated_pieces(list(expr = quote(nu), leaves = list(
    nu = .bt_R2_leaf(prior("gamma", list(2, 0.1)), dep = "nu", name = "nu"))))
  exact <- stats::integrate(function(v) stats::dgamma(v, 2, 0.1) * vapply(v, .bt_R2_t_sampler_underflow, numeric(1)),
                            0, 1, rel.tol = 1e-10)$value
  bound <- .bt_R2_integrated_bound(pieces, .bt_R2_t_sampler_underflow)
  expect_gt(bound, exact)
  expect_lt(bound, 20 * exact)
  # and the overflow of the draw of t(0, 1, nu)
  row <- list(ranges = list(location = c(0, 0), precision = c(1, 1)), integrated = pieces)
  overflow <- stats::integrate(function(v) stats::dgamma(v, 2, 0.1) * stats::pt(.Machine$double.xmax, v, lower.tail = FALSE),
                               0, 1, rel.tol = 1e-10)$value
  expect_gt(.bt_R2_integrated_t_mass(row, .Machine$double.xmax, Inf, FALSE), overflow)

  # accepted with the table of a compulsory term; location and scale may be
  # expressions too (at a48f1ca6 the law of a t prior needed a number of
  # degrees of freedom, and the term was refused, while 180a6e60 fitted it)
  twin <- .dil_fit_table(.dil_guard_fit(prior("normal", list(0, 1))))
  t_nu <- prior("t", list(0, 1, expression(nu)))
  for(case in list(list(prior = t_nu, prior_list = list(nu = prior("uniform", list(2, 10)))),
                   list(prior = t_nu, prior_list = list(nu = prior("gamma", list(2, 0.1), list(0.1, Inf)))),
                   list(prior = prior("t", list(expression(m), expression(s), expression(nu))),
                        prior_list = list(m = prior("normal", list(0, 1)), s = prior("uniform", list(1, 2)),
                                          nu = prior("uniform", list(2, 10)))))){
    fit <- .dil_guard_fit(case$prior, prior_list = case$prior_list)
    expect_identical(.dil_fit_table(fit)[c("geometry", "log_slab")], twin[c("geometry", "log_slab")])
  }

  # degrees of freedom with mass near zero, where JAGS draws infinite
  # coefficients, are refused naming them, with the remedy on their scale
  condition <- .dil_guard_fit(t_nu, prior_list = list(nu = prior("gamma", list(2, 0.1))))
  expect_s3_class(condition, "BayesTools_R2_unavailable")
  expect_match(conditionMessage(condition), paste0(
    "(most of it from JAGS's sampler of the t law, whose Gamma variable underflows to zero at few degrees of ",
    "freedom: the degrees of freedom 'nu' of its t prior have prior probability up to "), fixed = TRUE)
  expect_match(conditionMessage(condition), paste0(
    "below 0.1). Truncate the prior of the degrees of freedom from below (e.g. at 0.1), give the t prior at least ",
    "0.1 degrees of freedom, or set 'dilution' = 0."), fixed = TRUE)
  reported <- as.numeric(sub(".*prior probability up to ([0-9.e+-]+) [(]above.*", "\\1", conditionMessage(condition)))
  expect_gt(reported, exact + overflow)

  # a truncated t prior or a multivariate t prior with expression degrees
  # of freedom keeps the refusal of a prior the guard does not serve
  condition <- .dil_guard_fit(prior("t", list(0, 1, expression(nu)), list(0, Inf)),
                              prior_list = list(nu = prior("uniform", list(2, 10))))
  expect_match(conditionMessage(condition), "is not supported for a term outside a diluted budget", fixed = TRUE)
  condition <- .dil_guard_fit(prior_factor("mt", list(0, 1, expression(nu)), contrast = "orthonormal"), term = "g",
                              prior_list = list(nu = prior("uniform", list(2, 10))))
  expect_match(conditionMessage(condition), "is not supported for a term outside a diluted budget", fixed = TRUE)
  # a scale whose precision overflows is out of range, not unsupported
  condition <- .dil_guard_fit(prior("t", list(0, 1e-300, expression(nu))),
                              prior_list = list(nu = prior("uniform", list(2, 10))))
  expect_s3_class(condition, "BayesTools_R2_unavailable")
  expect_match(conditionMessage(condition), paste0(
    "the law of its coefficient's prior is not established in double precision (prior's parameters are not finite ",
    "doubles). Rescale the term"), fixed = TRUE)
})
