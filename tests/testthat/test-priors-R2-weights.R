skip_if_not_test_profile("unit")

# Row weights of R-squared budgets (R2_model(weights = )): a row of weight w
# is w observations with the same predictors, so every row average of a
# budget is weighted: the metric, the second moments of the random effects it
# owns and the geometry of dilution. Integer weights against the rows
# repeated as often (binomial trials against 0/1 rows), equal weights against
# none (bit for bit), rescaled weights, the realized weighted R-squared of
# prior draws, the variance identity of owned SDs, diluted gates against the
# weighted determinants of the independent oracle (helper-R2-dilution.R), the
# refusals, and the refusal of a rebuild whose inputs change a budget.

# A design with a continuous predictor, a three-level factor, a shifted
# predictor, four groups, binomial trials and real weights.
.wgt_data <- function(n = 24, seed = 41){

  set.seed(seed)
  data.frame(
    x      = stats::rnorm(n),
    z      = stats::rnorm(n, 1),
    f      = factor(rep(c("a", "b", "c"), length.out = n)),
    g      = factor(rep(1:4, length.out = n)),
    trials = sample(1:6, n, replace = TRUE),
    w      = stats::rexp(n) + 0.2
  )
}

# The data with every row repeated as often as its weight in 'column'.
.wgt_repeat <- function(data, column) data[rep(seq_len(nrow(data)), data[[column]]), , drop = FALSE]

.wgt_priors <- function(weights = NULL, random = NULL, ...){
  list(intercept = prior("normal", list(0, 1)),
       R2 = prior_R2(model = R2_model(weights = weights, ...), random = random))
}

# Prior draws of a compiled formula with a residual SD, and the owned SD
# parameters evaluated from them by their nodes.
.wgt_prior_draws <- function(result, n = 100L, seed = 5){

  draws <- .generate_prior_sample_matrix(result$prior_list, n, seed = seed)
  draws <- cbind(draws, sigma = stats::runif(n, 0.5, 2))
  nodes <- Filter(function(node) identical(node$family, "R2_random_sd"),
                  .bt_deterministic_nodes(result$prior_list, result$formula_design))
  if(length(nodes) == 0L){
    return(draws)
  }
  lookup <- .bt_deterministic_lookup(draws, result$prior_list)
  cbind(draws, do.call(cbind, lapply(nodes, .bt_deterministic_node_evaluate, lookup = lookup)))
}

# Draws that carry the design of 'formula' (as JAGS_formula_draws() returns
# them): prior draws of its priors and of the 'extra' priors (an external
# total), a residual SD, and standard-normal latent effects of its blocks.
.wgt_carrier <- function(formula, data, priors, random = NULL, extra = list(), n = 20L){

  compiled <- JAGS_formula(formula, "mu", data, priors, prior_random = random)
  draws <- .generate_prior_sample_matrix(c(compiled$prior_list, extra), n, seed = 3)
  set.seed(3)
  draws <- cbind(draws, sigma = stats::runif(n, 0.5, 2))
  for(term in compiled$formula_design$random_effects){
    latent <- as.vector(.bt_random_effect_latent_names(term, term$n_groups, term$n_columns))
    draws <- cbind(draws, matrix(stats::rnorm(n * length(latent)), n, length(latent), dimnames = list(NULL, latent)))
  }
  JAGS_formula_draws(draws, formula, "mu", data, priors, prior_random = random)
}

# A generated text as its skeleton (the numbers outside names replaced by
# '#') and its numbers.
.wgt_text <- function(text){

  pattern <- "(?<![A-Za-z0-9_.])-?[0-9]+([.][0-9]+)?(e[-+]?[0-9]+)?"
  list(skeleton = gsub(pattern, "#", text, perl = TRUE),
       numbers  = as.numeric(unlist(regmatches(text, gregexpr(pattern, text, perl = TRUE)))))
}

# Two generated texts agree up to the rounding of their numbers.
.wgt_expect_same_text <- function(actual, expected){

  actual <- .wgt_text(actual)
  expected <- .wgt_text(expected)
  expect_identical(actual$skeleton, expected$skeleton)
  expect_lt(max(abs(actual$numbers - expected$numbers) / pmax(1, abs(expected$numbers))), 1e-13)
}

# The weighted covariance of the columns of X.
.wgt_covariance <- function(X, w){

  X <- as.matrix(X)
  centered <- sweep(X, 2, colSums(X * w) / sum(w))
  crossprod(centered * sqrt(w)) / sum(w)
}

test_that("R2_model() records, prints and checks its weights; without them it is the object of earlier versions", {

  model <- R2_model(sigma = 2, weights = "trials", contrast = "meandif")
  expect_identical(names(model), c("law", "convention", "concentration", "sigma", "weights", "contrast"))
  expect_identical(check_R2_model(model), model)
  expect_output(print(model), "weights:       'trials' (a row of weight w counts as w observations)", fixed = TRUE)
  expect_output(print(prior_R2(model = model)),
    "row weights: column 'trials' of the formula data (a row of weight w counts as w observations)", fixed = TRUE)
  expect_identical(.bt_R2_weights_name(prior_R2(model = model)), "trials")
  # a specification without weights (also one saved by BayesTools 0.5.0)
  # has the five fields and reads as unweighted
  legacy <- structure(list(law = "exact", convention = "common", concentration = "inherited", sigma = "sigma",
                           contrast = "orthonormal"), class = "R2_model")
  expect_identical(R2_model(), legacy)
  expect_identical(R2_model(weights = NULL), legacy)
  expect_identical(check_R2_model(legacy), legacy)
  expect_null(.bt_R2_weights_name(legacy))
  expect_null(.bt_R2_weights_name(prior_R2(model = legacy)))
  expect_false(any(grepl("weights", utils::capture.output(print(legacy)), fixed = TRUE)))
  # a positional call of the signature of BayesTools 0.5.0 passes its
  # contrast as the unnamed fifth argument; passed by name (also a partial
  # one), 'weights' may name a column like a contrast, with the default
  # contrast
  expect_error(R2_model("exact", "common", "inherited", "sigma", "meandif"), paste0(
    "The contrast 'meandif' was passed to 'weights': R2_model() takes 'weights' before 'contrast'. Pass ",
    "'contrast =' by name, or 'weights =' by name for a weights column named 'meandif'."), fixed = TRUE,
    class = "BayesTools_R2_invalid")
  expect_error(R2_model(law = "exact", "common", "inherited", "sigma", "treatment"), "was passed to 'weights'",
               fixed = TRUE, class = "BayesTools_R2_invalid")
  for(column in c("treatment", "meandif", "orthonormal", "independent")){
    named <- R2_model(weights = column)
    expect_identical(named$weights, column)
    expect_identical(named$contrast, "orthonormal")
  }
  expect_identical(R2_model("exact", "common", "inherited", "sigma", weigh = "meandif")$weights, "meandif")
  expect_identical(.bt_R2_weights_name(R2_model(weights = "treatment", contrast = "orthonormal")), "treatment")
  # the column name is stored without names
  columns <- c(first = "trials", second = "trials")
  expect_identical(R2_model(weights = columns[1])$weights, "trials")
  expect_error(R2_model(weights = 1:3), "'weights' argument must be a character vector", fixed = TRUE,
               class = "BayesTools_R2_invalid")
  expect_error(R2_model(weights = c("a", "b")), "'weights' argument must have length '1'", fixed = TRUE,
               class = "BayesTools_R2_invalid")
  expect_error(R2_model(weights = " "), "The 'weights' argument must name a column of the formula data.", fixed = TRUE,
               class = "BayesTools_R2_invalid")
})

test_that("the weighted metric is that of the repeated rows, does not depend on the scale of the weights, and equal weights are no weights", {

  data <- .wgt_data()
  X <- stats::model.matrix(~ x + z + f, data)[, -1]
  expect_lt(max(abs(.bt_R2_metric(X, data$trials) - .bt_R2_metric(X[rep(seq_len(nrow(X)), data$trials), ]))), 1e-14)
  expect_lt(max(abs(.bt_R2_metric(X, 7.3 * data$w) - .bt_R2_metric(X, data$w))), 1e-14)

  # a compiled budget: the weights scaled by any constant give the same budget
  data$scaled <- 7.3 * data$w
  weighted <- JAGS_formula(~ x + z + f, "mu", data, .wgt_priors("w"))
  scaled <- JAGS_formula(~ x + z + f, "mu", data, .wgt_priors("scaled"))
  for(term in c("mu_x", "mu_z", "mu_f")){
    expect_lt(max(abs(weighted$prior_list[[term]]$metric - .wgt_covariance(weighted$data[[sub("mu_", "mu_data_", term)]],
                                                                           data$w))), 1e-14)
    expect_lt(max(abs(scaled$prior_list[[term]]$map - weighted$prior_list[[term]]$map)), 1e-12)
  }

  # equal weights: the unweighted budget, bit for bit
  data$equal <- 2.5
  expect_null(.bt_R2_formula_weights(list(R2 = prior_R2(model = R2_model(weights = "equal"))), data))
  equal <- JAGS_formula(~ x + z + f, "mu", data, .wgt_priors("equal"))
  plain <- JAGS_formula(~ x + z + f, "mu", data, .wgt_priors())
  for(term in c("mu_x", "mu_z", "mu_f")){
    expect_identical(equal$prior_list[[term]]$metric, plain$prior_list[[term]]$metric)
  }
  expect_identical(equal$formula_syntax, plain$formula_syntax)
  expect_identical(.JAGS_add_priors.fun(equal$prior_list), .JAGS_add_priors.fun(plain$prior_list))
  expect_false(identical(.JAGS_add_priors.fun(weighted$prior_list), .JAGS_add_priors.fun(plain$prior_list)))

  # Standardization uses frequency weights. The budget still measures
  # population variance over the standardized rows.
  standardized <- JAGS_formula(~ x + z + f, "mu", data, .wgt_priors("w"), formula_scale = list(x = TRUE))
  center <- sum(data$x * data$w) / sum(data$w)
  spread <- sqrt(sum(data$w * (data$x - center)^2) / (sum(data$w) - 1))
  expect_equal(unname(standardized$data$mu_data_x), (data$x - center) / spread, tolerance = 1e-14)
  expect_lt(max(abs(standardized$prior_list$mu_x$metric - .wgt_covariance(standardized$data$mu_data_x, data$w))), 1e-14)
  expect_equal(as.numeric(standardized$prior_list$mu_x$metric), 1 - 1 / sum(data$w))
})

test_that("frequency standardization matches expanded rows and uses the absolute counts", {

  four <- data.frame(x = c(0, 1, 2, 5), w = c(1, 1, 2, 8))
  bind <- function(d, column = "w", scale = TRUE){
    JAGS_formula(~ x, "mu", d, .wgt_priors(column), formula_scale = scale)
  }
  for(d in list(four, transform(four, w = 3 * w), transform(four, w = 2), transform(four, w = 1))){
    counts <- bind(d)
    rows <- bind(.wgt_repeat(d, "w"), NULL)
    expect_equal(counts$formula_scale$mu_x, rows$formula_scale$mu_x, tolerance = 1e-13)
    expect_equal(counts$prior_list$mu_x$map, rows$prior_list$mu_x$map, tolerance = 1e-13)
  }
  expect_equal(bind(four)$formula_scale$mu_x$mean, 3.75)
  expect_false(isTRUE(all.equal(bind(four)$formula_scale$mu_x$sd, bind(transform(four, w = 3 * w))$formula_scale$mu_x$sd)))
  for(weight in c(0.125, 0.25)){
    d <- transform(four, w = rep(weight, 4))
    expect_error(bind(d), "greater than one", class = "BayesTools_R2_weights_invalid")
    expect_no_error(bind(d, scale = FALSE))
  }
  expect_error(bind(transform(four, x = 0.1)), class = "BayesTools_R2_invalid")
})

test_that("a weighted design replays its standardization when rebuilding supplied draws", {

  data <- data.frame(x = c(0, 1, 2, 5), w = c(1, 1, 2, 8))
  priors <- .wgt_priors("w")
  compiled <- JAGS_formula(~ x, "mu", data, priors, formula_scale = TRUE)
  raw <- cbind(.generate_prior_sample_matrix(compiled$prior_list, 20, seed = 43), sigma = 1)
  carry <- function(draws, d) JAGS_formula_draws(draws, ~ x, "mu", d, priors, formula_scale = TRUE)
  first <- carry(raw, data)
  rebuilt <- carry(first, data)
  expect_equal(attr(rebuilt, "formula_scale")$mu$mu_x$mean, 3.75)
  expect_equal(JAGS_evaluate_formula(rebuilt, parameter = "mu", data = data),
               JAGS_evaluate_formula(first, parameter = "mu", data = data))
  expect_error(carry(first, transform(data, w = 3 * w)), class = "BayesTools_refit_required")
})

test_that("a rebuild checks frequency scaling outside the budget and replays earlier designs", {

  data <- data.frame(x = -1:1, z = c(1, 0, 1), w = 1)
  priors <- list(intercept = prior("normal", list(0, 1)), x = prior("normal", list(0, 1)),
                 R2 = prior_R2(terms = "z", model = R2_model(weights = "w")))
  scale <- list(x = TRUE, z = FALSE)
  compiled <- JAGS_formula(~ x + z, "mu", data, priors, formula_scale = scale)
  raw <- cbind(.generate_prior_sample_matrix(compiled$prior_list, 20, seed = 43), sigma = 1)
  carry <- function(draws, d) JAGS_formula_draws(draws, ~ x + z, "mu", d, priors, formula_scale = scale)
  first <- carry(raw, data)
  expect_error(carry(first, transform(data, w = 2)), "standardization of 'mu_x'", class = "BayesTools_refit_required")
  expect_no_error(carry(first, data[3:1, ]))

  # With unit counts the earlier unweighted scale is identical. Remove
  # the new field to represent that design. Weights 1:3 keep the budget
  # metric of z but would change the mean and SD of x under the new rule.
  legacy <- first
  attr(legacy, "formula_design")$mu$R2_frequency_scaling <- NULL
  unequal <- transform(data, w = 1:3)
  replay <- carry(legacy, unequal)
  expect_null(attr(replay, "formula_design")$mu$R2_frequency_scaling)
  expect_equal(attr(carry(replay, unequal), "formula_scale")$mu$mu_x, list(mean = 0, sd = 1))
  expect_equal(attr(replay, "formula_scale")$mu$mu_x, list(mean = 0, sd = 1))
  expect_equal(JAGS_evaluate_formula(replay, parameter = "mu", data = data),
               JAGS_evaluate_formula(first, parameter = "mu", data = data))
  expect_equal(attr(carry(raw, unequal), "formula_scale")$mu$mu_x$mean, 1 / 3)
})

test_that("standardized interactions and random slopes use the same frequencies as the fixed design", {

  data <- .wgt_data()
  formula <- ~ x * z + (1 + x | g)
  compile <- function(d, column){
    JAGS_formula(formula, "mu", d, .wgt_priors(column, random = R2_random()),
                 formula_scale = TRUE, prior_random = prior_random())
  }
  counts <- compile(data, "trials")
  rows <- compile(.wgt_repeat(data, "trials"), NULL)
  for(term in c("mu_x", "mu_z")){
    expect_equal(counts$formula_scale[[term]], rows$formula_scale[[term]], tolerance = 1e-13)
  }
  moments <- function(x) x$formula_design$random_effects[[1L]]$sd_binding$R2$second_moments
  expect_equal(moments(counts), moments(rows), tolerance = 1e-13)
  expect_equal(moments(counts)[["x"]], 1 - 1 / sum(data$trials), tolerance = 1e-13)
  .wgt_expect_same_text(.JAGS_add_priors.fun(counts$prior_list), .JAGS_add_priors.fun(rows$prior_list))
  expect_lt(max(abs(.wgt_prior_draws(counts) - .wgt_prior_draws(rows))), 1e-12)
})

test_that("integer weights give the designs, maps, model text and prior draws of the rows repeated as often", {

  # a row with n trials against n rows with the same predictors (the
  # successes and failures of cbind() data as 0/1 rows; the prior does not
  # involve the outcome); a random intercept and slope owned by the budget,
  # whose second moments are row averages too
  data <- .wgt_data()
  formula <- ~ x + f + (1 + x | g)
  priors <- function(weights) .wgt_priors(weights, random = R2_random(fixed_share = prior("beta", list(2, 2))))
  trials <- JAGS_formula(formula, "mu", data, priors("trials"), prior_random = prior_random())
  rows <- JAGS_formula(formula, "mu", .wgt_repeat(data, "trials"), priors(NULL), prior_random = prior_random())

  for(term in c("mu_x", "mu_f")){
    expect_lt(max(abs(trials$prior_list[[term]]$metric - rows$prior_list[[term]]$metric)), 1e-14)
    expect_lt(max(abs(trials$prior_list[[term]]$map - rows$prior_list[[term]]$map)), 1e-12)
  }
  moments <- function(result) result$formula_design$random_effects[[1L]]$sd_binding$R2$second_moments
  expect_lt(max(abs(moments(trials) - moments(rows))), 1e-14)
  expect_equal(unname(moments(trials)[["x"]]), sum(data$trials * data$x^2) / sum(data$trials), tolerance = 1e-14)
  # the weights are not stored with the block
  expect_null(trials$formula_design$random_effects[[1L]]$sd_binding$R2$weights)

  # the generated text up to the rounding of its constants (the formula
  # syntax also loops over the rows: its SD nodes), and the prior draws under
  # one seed
  .wgt_expect_same_text(.JAGS_add_priors.fun(trials$prior_list), .JAGS_add_priors.fun(rows$prior_list))
  sd_nodes <- function(result) grep("<- sqrt(", strsplit(result$formula_syntax, "\n")[[1L]], fixed = TRUE, value = TRUE)
  expect_length(sd_nodes(trials), 2L)
  .wgt_expect_same_text(sd_nodes(trials), sd_nodes(rows))
  draws_trials <- .wgt_prior_draws(trials)
  draws_rows <- .wgt_prior_draws(rows)
  expect_identical(colnames(draws_trials), colnames(draws_rows))
  expect_lt(max(abs(draws_trials - draws_rows)), 1e-12)
})

test_that("a budget with an external total and an owned random slope has the maps and second moments of the repeated rows", {

  # total = parameter_source("tau"): coefficients and SDs in units of tau,
  # with the same weighted averages
  data <- .wgt_data()
  priors <- function(weights){
    list(intercept = prior("normal", list(0, 1)),
         R2 = prior_R2(total = parameter_source("tau"), random = R2_random(), model = R2_model(weights = weights)))
  }
  formula <- ~ x + f + (1 + x | g)
  trials <- JAGS_formula(formula, "mu", data, priors("trials"), prior_random = prior_random())
  rows <- JAGS_formula(formula, "mu", .wgt_repeat(data, "trials"), priors(NULL), prior_random = prior_random())
  expect_null(trials$prior_list$mu_R2)
  for(term in c("mu_x", "mu_f")){
    expect_lt(max(abs(trials$prior_list[[term]]$metric - rows$prior_list[[term]]$metric)), 1e-14)
    expect_lt(max(abs(trials$prior_list[[term]]$map - rows$prior_list[[term]]$map)), 1e-12)
  }
  moments <- function(result) result$formula_design$random_effects[[1L]]$sd_binding$R2$second_moments
  expect_identical(names(moments(trials)), c("intercept", "x"))
  expect_lt(max(abs(moments(trials) - moments(rows))), 1e-14)
  # (the unweighted second moment of the slope differs)
  expect_gt(abs(moments(trials)[["x"]] - mean(data$x^2)), 0.05)
  sd_nodes <- function(result) grep("<- sqrt(", strsplit(result$formula_syntax, "\n")[[1L]], fixed = TRUE, value = TRUE)
  expect_match(sd_nodes(trials), "pow(tau, 2)", fixed = TRUE)
  .wgt_expect_same_text(sd_nodes(trials), sd_nodes(rows))
})

test_that("a column whose values are all equal is refused with weights as in the expanded rows", {

  priors <- function(weights){
    list(intercept = prior("normal", list(0, 1)), R2 = prior_R2(model = R2_model(sigma = 1, weights = weights)))
  }
  refusal <- function(data, weights) tryCatch(JAGS_formula(~ x, "mu", data, priors(weights)), error = identity)
  # the weighted means of these constants round away from them
  for(case in list(list(x = 0.1, w = c(1, 2), rows = c(1, 2)), list(x = 0.7, w = c(0.2, 0.3, 0.4), rows = c(2, 3, 4)))){
    data <- data.frame(x = case$x, w = case$w)
    expect_false(sum(data$x * data$w) / sum(data$w) == case$x)
    weighted <- refusal(data, "w")
    expanded <- refusal(data[rep(seq_len(nrow(data)), case$rows), ], NULL)
    expect_s3_class(weighted, "BayesTools_R2_invalid")
    expect_identical(class(weighted), class(expanded))
    expect_identical(conditionMessage(weighted), conditionMessage(expanded))
    expect_match(conditionMessage(weighted), "is constant after centering", fixed = TRUE)
  }
  # without weights the mean of a constant column rounds away as well, over
  # many rows or where sums do not run in extended precision
  expect_s3_class(refusal(data.frame(x = rep(0.1, 10000)), NULL), "BayesTools_R2_invalid")
  expect_identical(.bt_R2_metric(cbind(seq_len(10000), 0.1))[2L, ], c(0, 0))
  expect_identical(.bt_R2_metric(cbind(c(1, 2, 4), 0.1))[2L, ], c(0, 0))
  # data without rows are refused by class, with and without declared weights
  for(weights in list(NULL, "w")){
    expect_s3_class(refusal(data.frame(x = numeric(), w = numeric()), weights), "BayesTools_R2_invalid")
  }
  # a constant column inside a block of several columns: a factor with two of
  # its three levels observed, whose second orthonormal column is constant
  data <- data.frame(x = c(0.3, 1.2, -0.4, 2), f = factor(c("a", "b", "a", "b"), levels = c("a", "b", "c")),
                     w = c(0.2, 0.3, 0.4, 0.7))
  refusal <- function(data, weights) tryCatch(JAGS_formula(~ x + f, "mu", data, priors(weights)), error = identity)
  weighted <- refusal(data, "w")
  expanded <- refusal(data[rep(1:4, c(2, 3, 4, 7)), ], NULL)
  expect_s3_class(weighted, "BayesTools_R2_invalid")
  expect_identical(class(weighted), class(expanded))
  expect_identical(conditionMessage(weighted), conditionMessage(expanded))
  expect_match(conditionMessage(weighted), "term 'f' is constant after centering", fixed = TRUE)
  X <- cbind(c(1, 2, 4), 0.1)
  metric <- .bt_R2_metric(X, c(1, 2, 3))
  expect_identical(metric[, 2L], c(0, 0))
  expect_identical(metric[2L, ], c(0, 0))
  expect_lt(abs(metric[1L, 1L] - .wgt_covariance(X[, 1L], c(1, 2, 3))[1L, 1L]), 1e-14)
})

test_that("the weighted R-squared of every prior draw is the total for weighted-orthogonal blocks under the exact law", {

  # x and z are weighted-centred and weighted-orthogonal to the factor and
  # to each other
  data <- .wgt_data(n = 30, seed = 43)
  w <- data$w
  F <- stats::model.matrix(~ f, data)[, -1]
  data$x <- stats::lm.wfit(cbind(1, F), data$x, w)$residuals
  data$z <- stats::lm.wfit(cbind(1, F, data$x), data$z, w)$residuals
  result <- JAGS_formula(~ x + z + f, "mu", data, .wgt_priors("w", contrast = "meandif"))
  draws <- .generate_prior_sample_matrix(result$prior_list, 200L, seed = 7)
  W <- draws[, "mu_R2"] / (1 - draws[, "mu_R2"])
  fitted <- matrix(0, nrow(draws), nrow(data))
  for(term in c("x", "z", "f")){
    prior <- result$prior_list[[paste0("mu_", term)]]
    X <- as.matrix(result$data[[paste0("mu_data_", term)]])
    beta <- draws[, .bt_R2_coefficient_names(prior, paste0("mu_", term)), drop = FALSE]
    # the signal of the term in the independently computed weighted metric
    phi <- draws[, paste0("mu_R2_allocation[", prior$units, "]")]
    expect_equal(rowSums((beta %*% .wgt_covariance(X, w)) * beta), W * phi, tolerance = 1e-10)
    fitted <- fitted + beta %*% t(X)
  }
  # V / (V + sigma^2) in residual-SD units, V the weighted variance of the
  # fitted contributions
  V <- apply(fitted, 1, function(row) sum(w * (row - sum(w * row) / sum(w))^2) / sum(w))
  expect_equal(V / (V + 1), unname(draws[, "mu_R2"]), tolerance = 1e-10)
})

test_that("owned random-effect SDs carry their shares with the weighted second moments on every draw", {

  data <- .wgt_data()
  result <- JAGS_formula(~ x + (1 + z | g), "mu", data,
    .wgt_priors("w", random = R2_random(fixed_share = prior("beta", list(2, 2)))), prior_random = prior_random())
  draws <- .wgt_prior_draws(result)
  B <- draws[, "sigma"]^2 * draws[, "mu_R2"] / (1 - draws[, "mu_R2"])
  eta <- draws[, grep("^prior_par_eta_mu_R2_allocation\\[", colnames(draws)), drop = FALSE]
  phi <- eta / rowSums(eta)
  units <- attr(result$prior_list$mu_R2_allocation, "R2_budget")$units
  expect_identical(units, c("x", "random_intercept", "z"))
  Z <- result$data[["mu__xREx__g_xRE_DATAx"]]
  m <- colSums(Z^2 * data$w) / sum(data$w)
  expect_equal(unname(result$formula_design$random_effects[[1L]]$sd_binding$R2$second_moments[c("intercept", "z")]),
               unname(m), tolerance = 1e-14)
  expect_gt(abs(m[[2L]] - mean(Z[, 2L]^2)), 0.01)
  # the variance of each child: tau^2 m = B phi_t
  tau <- draws[, "sigma"] * draws[, c("mu__xREx__g_intercept", "mu__xREx__g_z")]
  expect_equal(tau[, 1L]^2 * m[[1L]], B * phi[, match("random_intercept", units)], tolerance = 1e-12)
  expect_equal(tau[, 2L]^2 * m[[2L]], B * phi[, match("z", units)], tolerance = 1e-12)
  # the fixed term in the weighted metric
  X <- result$data$mu_data_x
  signal <- draws[, "mu_x"]^2 * .wgt_covariance(X, data$w)[1L, 1L]
  expect_equal(signal, B / draws[, "sigma"]^2 * phi[, match("x", units)], tolerance = 1e-12)
})

test_that("diluted gates follow the weighted determinants of their design blocks", {

  d <- R2_oracle_pair(60, 0.6, seed = 11)
  set.seed(12)
  d$x3 <- 0.5 * d$x1 - 0.3 * d$x2 + stats::rnorm(60)
  d$w <- stats::rexp(60) + 0.2
  d$trials <- sample(1:5, 60, replace = TRUE)
  inclusion <- list(x1 = prior("spike", list(0.3)), x2 = prior("spike", list(0.5)), x3 = prior("spike", list(0.7)))
  budget <- function(weights){
    list(intercept = prior("normal", list(0, 1)),
         R2 = prior_R2(inclusion = inclusion, gate_action = "redistribute", dilution = 2,
                       model = R2_model(sigma = 1, weights = weights)))
  }
  table <- function(data, weights) JAGS_formula(~ x1 + x2 + x3, "mu", data, budget(weights))$prior_list$mu_R2$gates$dilution
  weighted <- table(d, "w")
  # the oracle on the rows scaled by sqrt(w): its projection on the scaled
  # constant is the weighted projection on the constant
  X <- stats::model.matrix(~ x1 + x2 + x3, d) * sqrt(d$w)
  reference <- R2_oracle_law(X, list(x1 = 2L, x2 = 3L, x3 = 4L), 1L, omega = 2, pi = c(0.3, 0.5, 0.7))
  expect_lt(max(abs(weighted$log_D - log(reference$D))), 1e-10)
  expect_lt(max(abs(exp(weighted$log_slab) - reference$slab)), 1e-12)
  unweighted <- R2_oracle_law(stats::model.matrix(~ x1 + x2 + x3, d), list(x1 = 2L, x2 = 3L, x3 = 4L), 1L, omega = 2,
                              pi = c(0.3, 0.5, 0.7))
  expect_gt(max(abs(reference$slab - unweighted$slab)), 1e-3)
  # integer weights: the table of the repeated rows
  trials <- table(d, "trials")
  rows <- table(.wgt_repeat(d, "trials"), NULL)
  expect_lt(max(abs(trials$log_D - rows$log_D)), 1e-12)
  expect_lt(max(abs(exp(trials$log_slab) - exp(rows$log_slab))), 1e-12)
  expect_lt(max(abs(unlist(trials$conditional) - unlist(rows$conditional))), 1e-12)
})

test_that("invalid weights and budgets with different weights stop with BayesTools_R2_weights_invalid", {

  data <- .wgt_data()
  bind <- function(weights, data){
    JAGS_formula(~ x + z, "mu", data, .wgt_priors(weights))
  }
  expect_error(bind("v", data), paste0("The weights column 'v' of the R-squared budget 'R2' is missing in the formula ",
    "data. Add the column to the data, or remove 'weights' from R2_model()."), fixed = TRUE,
    class = "BayesTools_R2_weights_invalid")
  expect_error(bind("f", data), paste0("The weights column 'f' of the R-squared budget 'R2' must be a numeric vector; ",
    "it is a factor. Supply the weights as numbers."), fixed = TRUE, class = "BayesTools_R2_weights_invalid")
  zero <- data
  zero$w[c(3, 9)] <- 0
  expect_error(bind("w", zero), paste0("The weights column 'w' of the R-squared budget 'R2' must be positive and ",
    "finite in every row; 2 rows are not (row 3: 0, row 9: 0). A row with weight w counts as w observations: ",
    "remove the rows that should not count from the data of the model, or give them positive weights."),
    fixed = TRUE, class = c("BayesTools_R2_weights_invalid"))
  expect_error(bind("w", zero), class = "BayesTools_R2_invalid")
  # a small positive weight is valid
  small <- data
  small$w[3] <- 1e-6
  expect_silent(bind("w", small))
  # a ratio to the largest weight that underflows
  wide <- data
  wide$w[1:2] <- c(1e300, 1e-300)
  expect_error(bind("w", wide), paste0("The weights column 'w' of the R-squared budget 'R2' has weights from 1e-300 ",
    "to 1e+300, a ratio that double-precision numbers cannot carry. Remove the rows with negligible weights."),
    fixed = TRUE, class = "BayesTools_R2_weights_invalid")
  # data without rows: the refusal of the budget without weights
  empty <- tryCatch(bind("w", data[0L, ]), error = identity)
  expect_s3_class(empty, "BayesTools_R2_invalid")
  unweighted <- tryCatch(bind(NULL, data[0L, ]), error = identity)
  expect_identical(class(empty), class(unweighted))
  expect_identical(conditionMessage(empty), conditionMessage(unweighted))
  missing <- data
  missing$w[5] <- NA
  expect_error(bind("w", missing), "1 row is not (row 5: NA)", fixed = TRUE, class = "BayesTools_R2_weights_invalid")
  infinite <- data
  infinite$w[c(1, 2, 4, 6, 7, 8)] <- c(Inf, -1, Inf, -2, Inf, Inf)
  expect_error(bind("w", infinite), "6 rows are not (row 1: Inf, row 2: -1, row 4: Inf, row 6: -2, row 7: Inf, ...)",
               fixed = TRUE, class = "BayesTools_R2_weights_invalid")

  # the budgets of one formula measure the signal over the same observations
  two <- function(first, second){
    list(intercept = prior("normal", list(0, 1)),
         A = prior_R2(terms = "x", model = R2_model(weights = first)),
         B = prior_R2(terms = "z", model = R2_model(weights = second)))
  }
  expect_error(JAGS_formula(~ x + z, "mu", data, two("w", NULL)), paste0("The R-squared budgets of one formula must ",
    "declare the same 'weights' in R2_model(), as they measure the signal over the same observations; the budgets ",
    "are 'A' with the weights 'w', 'B' without weights. Declare the same 'weights' in the R2_model() of every budget ",
    "of the formula."), fixed = TRUE, class = "BayesTools_R2_weights_invalid")
  expect_error(JAGS_formula(~ x + z, "mu", data, two("w", "trials")), class = "BayesTools_R2_weights_invalid")
  both <- JAGS_formula(~ x + z, "mu", data, two("w", "w"))
  expect_lt(abs(both$prior_list$mu_z$metric[1L, 1L] - .wgt_covariance(data$z, data$w)[1L, 1L]), 1e-14)
  # the same column given with different names
  columns <- c(first = "w", second = "w")
  named <- JAGS_formula(~ x + z, "mu", data, two(columns[1], columns[2]))
  expect_identical(named$prior_list$mu_z$metric, both$prior_list$mu_z$metric)
})

# The refusal of a rebuild ('rebuild') that changes the fitted budget 'R2'
# of 'mu' in 'what'.
.wgt_refused <- function(rebuild, what){

  condition <- expect_error(rebuild, class = "BayesTools_refit_required")
  expect_identical(conditionMessage(condition), paste0("JAGS_formula_draws(): the supplied formula, data, weights, ",
    "or priors change the R-squared budget 'R2' of 'mu' that the draws were fitted with (", what, "), so the draws ",
    "would be reinterpreted. Supply the formula, data, weights and priors the draws were fitted with."))
}

# A rebuild ('rebuilt') of 'carrier' that evaluates as the carrier on 'data'.
.wgt_kept <- function(rebuilt, carrier, data){

  conditional <- function(draws) JAGS_evaluate_formula(draws, parameter = "mu", data = data, formula_target = "conditional")
  expect_lt(max(abs(conditional(rebuilt) - conditional(carrier))), 1e-10)
}

test_that("a rebuild keeps the draws when the inputs give the fitted budget", {

  # an external total with an owned random slope: the conditional evaluation
  # reads the owned SDs through the second moments; the fitted rows in another
  # order, proportionally rescaled weights, a respelled formula in the fitted
  # order and another parameterization of the owned block give the same model
  data <- .wgt_data()
  priors <- list(intercept = prior("normal", list(0, 1)),
                 R2 = prior_R2(total = parameter_source("tau"), random = R2_random(), model = R2_model(weights = "w")))
  formula <- ~ x + f + (0 + x | g)
  carrier <- .wgt_carrier(formula, data, priors, random = prior_random(),
                          extra = list(tau = prior("lognormal", list(-0.5, 0.4))))
  conditional <- function(draws){
    JAGS_evaluate_formula(draws, parameter = "mu", data = data, formula_target = "conditional")
  }
  fitted <- conditional(carrier)
  kept <- function(formula, rows, random = prior_random()){
    rebuilt <- JAGS_formula_draws(carrier, formula, "mu", rows, priors, prior_random = random)
    expect_lt(max(abs(conditional(rebuilt) - fitted)), 1e-10)
  }
  kept(formula, data)
  kept(formula, data[rev(seq_len(nrow(data))), ])
  kept(formula, transform(data, w = 3.7 * w))
  kept(~ 1 + x + f + (0 + x | g), data)
  kept(formula, data, prior_random(parameterization = "mean_centered"))
  # the same weights under another column name (the weights are compared by
  # their effect on the constants, not by their declaration)
  renamed <- list(intercept = prior("normal", list(0, 1)),
                  R2 = prior_R2(total = parameter_source("tau"), random = R2_random(), model = R2_model(weights = "v")))
  rebuilt <- JAGS_formula_draws(carrier, formula, "mu", transform(data, v = w), renamed, prior_random = prior_random())
  expect_lt(max(abs(conditional(rebuilt) - fitted)), 1e-10)

  # the budget as resolved, not as written: terms resolved from the formula or
  # declared (also in another order), a default concentration or dilution
  # exponent written out, positional concentrations reordered with their
  # terms, children weights of one, and a range of the chain starts
  same <- function(carrier, formula, rows, written, random = NULL){
    rebuilt <- JAGS_formula_draws(carrier, formula, "mu", rows, written, prior_random = random)
    evaluate <- function(draws) JAGS_evaluate_formula(draws, parameter = "mu", data = rows, formula_target = "conditional")
    expect_lt(max(abs(evaluate(rebuilt) - evaluate(carrier))), 1e-10)
  }
  budget <- function(...) list(intercept = prior("normal", list(0, 1)), R2 = prior_R2(..., model = R2_model(sigma = 1, weights = "w")))
  ranged <- prior("beta", list(1, 1))
  attr(ranged, "init_range") <- c(0.1, 0.5)
  implicit <- .wgt_carrier(~ x + f + z, data, budget())
  for(written in list(budget(terms = c("x", "f", "z")), budget(terms = c("z", "x", "f")),
                      budget(allocation = R2_dirichlet(alpha = 1)), budget(allocation = R2_dirichlet(c(x = 1, f = 1, z = 1))),
                      budget(dilution = 0), budget(total = ranged))){
    same(implicit, ~ x + f + z, data, written)
  }
  positional <- .wgt_carrier(~ x + f + z, data, budget(terms = c("x", "f", "z"), allocation = R2_dirichlet(c(2, 3, 4))))
  same(positional, ~ x + f + z, data, budget(terms = c("z", "f", "x"), allocation = R2_dirichlet(c(4, 3, 2))))
  data$h <- factor(rep(1:3, length.out = nrow(data)))
  children <- .wgt_carrier(~ x + (1 | g) + (1 | h), data, budget(random = R2_random()), random = prior_random())
  same(children, ~ x + (1 | g) + (1 | h), data, budget(random = R2_random(weights = 1)), prior_random())

  # unweighted rows of a balanced design in another order: the zero entries
  # of its metric are rounding noise (x2 in tenths, which binary sums round),
  # compared as correlations
  set.seed(2)
  balanced <- expand.grid(f = factor(c("a", "b", "c")), x2 = c(-0.3, -0.1, 0.1, 0.3), replicate = 1:2)
  balanced$x <- stats::rnorm(nrow(balanced))
  unweighted <- list(intercept = prior("normal", list(0, 1)), R2 = prior_R2(model = R2_model(sigma = 1)))
  for(balanced_formula in list(~ x + f, ~ f * x2)){
    same(.wgt_carrier(balanced_formula, balanced, unweighted), balanced_formula, balanced[sample(nrow(balanced)), ],
         unweighted)
  }

  # another prior of an independently sampled SD (outside any budget)
  plain <- list(intercept = prior("normal", list(0, 1)), x = prior("normal", list(0, 1)))
  sampled <- function(scale) prior_random(sd = prior("normal", list(0, scale), list(0, Inf)))
  independent <- .wgt_carrier(~ x + (1 | g), data, plain, random = sampled(1))
  rebuilt <- JAGS_formula_draws(independent, ~ x + (1 | g), "mu", data, plain, prior_random = sampled(3))
  expect_lt(max(abs(conditional(rebuilt) - conditional(independent))), 1e-10)
})

test_that("a rebuild keeps a design saved by BayesTools 0.5.0 with its budget", {

  # 0.5.0 recorded no gate action (its gated budgets redistribute) and no
  # closed probabilities of the gates: its fitted inputs keep the draws
  unrecorded <- function(x){
    if(is.list(x)){
      x[intersect(names(x), c("gate_action", "q", "pi_closed"))] <- NULL
      for(i in seq_along(x)) if(is.list(x[[i]])) x[[i]] <- unrecorded(x[[i]])
    }
    if(!is.null(attr(x, "R2_budget", exact = TRUE))) attr(x, "R2_budget") <- unrecorded(attr(x, "R2_budget"))
    x
  }
  saved <- function(carrier){
    design <- attr(carrier, "formula_design")
    design$mu$prior_list <- lapply(design$mu$prior_list, unrecorded)
    attr(carrier, "formula_design") <- design
    carrier
  }
  data <- .wgt_data()
  conditional <- function(draws){
    JAGS_evaluate_formula(draws, parameter = "mu", data = data, formula_target = "conditional")
  }
  kept <- function(carrier, formula, priors){
    rebuilt <- JAGS_formula_draws(carrier, formula, "mu", data, priors)
    expect_lt(max(abs(conditional(rebuilt) - conditional(carrier))), 1e-10)
  }
  plain <- list(intercept = prior("normal", list(0, 1)), R2 = prior_R2())
  ungated <- saved(.wgt_carrier(~ x + f, data, plain))
  expect_null(attr(ungated, "formula_design")$mu$prior_list$mu_x$budget$gate_action)
  kept(ungated, ~ x + f, plain)
  gated <- function(action){
    list(intercept = prior("normal", list(0, 1)),
         R2 = prior_R2(inclusion = prior("spike", list(0.5)), gate_action = action))
  }
  redistributed <- saved(.wgt_carrier(~ x + f + z, data, gated("redistribute")))
  expect_null(attr(redistributed, "formula_design")$mu$prior_list$mu_R2$gates$law$pi_closed)
  kept(redistributed, ~ x + f + z, gated("redistribute"))
})

test_that("a rebuild whose inputs give another budget is refused, naming what changed", {

  data <- .wgt_data()
  constants <- "the constants from the data rows and their weights"
  # other weights, the weights dropped from R2_model(), and (without weights)
  # other values of a predictor of the budget change the metric of its terms
  weighted <- .wgt_carrier(~ x + f, data, .wgt_priors("w"))
  .wgt_refused(JAGS_formula_draws(weighted, ~ x + f, "mu", transform(data, w = rev(w)), .wgt_priors("w")), constants)
  .wgt_refused(JAGS_formula_draws(weighted, ~ x + f, "mu", data, .wgt_priors()), constants)
  plain <- .wgt_carrier(~ x + f, data, .wgt_priors())
  .wgt_refused(JAGS_formula_draws(plain, ~ x + f, "mu", transform(data, x = 1.5 * x), .wgt_priors()), constants)

  # balanced -1/1 columns keep their weighted metric under the weights v, which
  # change only the second moment of an owned slope (by 26%, also with the
  # predictor in units of 1e-4, where the moments are below 1e-8), or the
  # dilution table
  balanced <- data.frame(x1 = rep(c(-1, -1, 1, 1), 3), x2 = rep(c(-1, 1, -1, 1), 3),
                         s = rep(c(0.25, 0.25, 0.25, 1), 3), g = factor(rep(1:3, each = 4)), w = 1,
                         v = rep(c(2, 1, 1, 2), 3))
  owned <- .wgt_priors("w", random = R2_random())
  for(unit in c(1, 1e-4)){
    scaled <- transform(balanced, s = unit * s)
    slope <- .wgt_carrier(~ x1 + (0 + s | g), scaled, owned, random = prior_random())
    .wgt_refused(JAGS_formula_draws(slope, ~ x1 + (0 + s | g), "mu", transform(scaled, w = v), owned,
                                    prior_random = prior_random()), constants)
  }
  diluted <- function(inclusion = 0.5, action = "redistribute"){
    list(intercept = prior("normal", list(0, 1)),
         R2 = prior_R2(inclusion = prior("spike", list(inclusion)), gate_action = action, dilution = 1,
                       model = R2_model(sigma = 1, weights = "w")))
  }
  gated <- .wgt_carrier(~ x1 + x2, balanced, diluted())
  .wgt_refused(JAGS_formula_draws(gated, ~ x1 + x2, "mu", transform(balanced, w = v), diluted()), constants)

  # predictors in units of 1e-4 and 1e4 within one term: reversing the small
  # one flips the correlation of the coefficients (+0.149 to -0.149), which a
  # tolerance on the whole metric would not see (under the normal law the map
  # holds only the scales, so the metric's correlations alone tell it)
  units <- data.frame(f = factor(rep(c("base", "large", "small"), each = 10L)),
                      x = rep(rep(-2:2, 2) + 1, 3) * rep(c(1, 1e4, 1e-4), each = 10L), w = rep(c(1, 1.5, 2, 1.5, 1), 6))
  for(law in c("exact", "normal")){
    contrasted <- list(intercept = prior("normal", list(0, 1)),
                       R2 = prior_R2(model = R2_model(law = law, weights = "w", sigma = 1, contrast = "treatment")))
    interaction <- suppressMessages(.wgt_carrier(~ x:f, units, contrasted), classes = "BayesTools_formula_reference_zero")
    .wgt_refused(suppressMessages(JAGS_formula_draws(interaction, ~ x:f, "mu",
      transform(units, x = ifelse(f == "small", -x, x)), contrasted), classes = "BayesTools_formula_reference_zero"),
      constants)
  }

  # standardizing a predictor of a budget changes its constants too
  .wgt_refused(JAGS_formula_draws(weighted, ~ x + f, "mu", data, .wgt_priors("w"), formula_scale = TRUE), constants)

  # a fixed share fixed to a point: another point, or a sampled share
  shared <- function(share){
    list(intercept = prior("normal", list(0, 1)),
         R2 = prior_R2(random = R2_random(fixed_share = share), model = R2_model(sigma = 1, weights = "w")))
  }
  pointed <- .wgt_carrier(~ x + (0 + x | g), data, shared(prior("spike", list(0.5))), random = prior_random())
  for(share in list(prior("spike", list(0.3)), prior("beta", list(2, 3)))){
    .wgt_refused(JAGS_formula_draws(pointed, ~ x + (0 + x | g), "mu", data, shared(share), prior_random = prior_random()),
                 "its fixed share")
  }
  .wgt_kept(JAGS_formula_draws(pointed, ~ x + (0 + x | g), "mu", data, shared(prior("spike", list(0.5 * (1 + 1e-12)))),
                               prior_random = prior_random()), pointed, data)
  sampled_share <- .wgt_carrier(~ x + (0 + x | g), data, shared(prior("beta", list(2, 3))), random = prior_random())
  .wgt_refused(JAGS_formula_draws(sampled_share, ~ x + (0 + x | g), "mu", data, shared(prior("spike", list(0.5))),
                                  prior_random = prior_random()), "its fixed share")

  # another source of an external total, with an owned slope
  external <- function(source){
    list(intercept = prior("normal", list(0, 1)),
         R2 = prior_R2(total = parameter_source(source), random = R2_random(), model = R2_model(weights = "w")))
  }
  sourced <- .wgt_carrier(~ x + (0 + x | g), data, external("tau"), random = prior_random(),
                          extra = list(tau = prior("lognormal", list(-0.5, 0.4))))
  .wgt_refused(JAGS_formula_draws(sourced, ~ x + (0 + x | g), "mu", data, external("omega"),
                                  prior_random = prior_random()), "its total")

  # the gate moved from x to z, and an absent term dropped, with the formula
  # unchanged
  declared <- function(terms = c("x", "f", "z"), gated = NULL){
    inclusion <- if(!is.null(gated)) stats::setNames(list(prior("spike", list(0.5))), gated)
    list(intercept = prior("normal", list(0, 1)),
         R2 = prior_R2(terms = terms, inclusion = inclusion, model = R2_model(sigma = 1)))
  }
  three <- .wgt_carrier(~ x + f + z, data, declared(gated = "x"))
  .wgt_refused(JAGS_formula_draws(three, ~ x + f + z, "mu", data, declared(gated = "z")), "its gates")
  # a spike on the total added or dropped (its indicator is a column of the
  # draws), also with the same gate on x
  spiked <- function(spike, gated){
    inclusion <- if(gated) list(x = prior("spike", list(0.5)))
    total <- prior_spike_and_slab(prior("beta", list(1, 1)), prior_inclusion = prior("spike", list(0.5)))
    list(intercept = prior("normal", list(0, 1)),
         R2 = if(spike) prior_R2(total = total, inclusion = inclusion, model = R2_model(sigma = 1)) else
           prior_R2(inclusion = inclusion, model = R2_model(sigma = 1)))
  }
  for(gated in c(FALSE, TRUE)) for(spike in c(TRUE, FALSE)){
    .wgt_refused(JAGS_formula_draws(.wgt_carrier(~ x + f, data, spiked(spike, gated)), ~ x + f, "mu", data,
                                    spiked(!spike, gated)), "its gates")
  }
  absent <- .wgt_carrier(~ x + f, data, declared())
  .wgt_refused(JAGS_formula_draws(absent, ~ x + f, "mu", data, declared(c("x", "f"))), "its terms or their order")
})

test_that("a rebuild that lists the terms of a budget in another order is refused", {

  # the draws hold the allocation, children-weight and gate coordinates of a
  # budget by position, so another order of its terms, of the blocks of a
  # term's random children, or of its gates would read them as other shares;
  # the fitted order is kept (a formula without a budget keeps accepting
  # reordered terms: test-JAGS-formula-term-coding.R)
  check <- function(carrier, fitted, reordered, data, priors, random = NULL){
    conditional <- function(draws){
      JAGS_evaluate_formula(draws, parameter = "mu", data = data, formula_target = "conditional")
    }
    kept <- JAGS_formula_draws(carrier, fitted, "mu", data, priors, prior_random = random)
    expect_lt(max(abs(conditional(kept) - conditional(carrier))), 1e-10)
    .wgt_refused(JAGS_formula_draws(carrier, reordered, "mu", data, priors, prior_random = random),
                 "its terms or their order")
  }
  data <- .wgt_data()
  data$h <- factor(rep(1:3, length.out = nrow(data)))
  plain <- .wgt_priors("w")
  check(.wgt_carrier(~ x + f, data, plain), ~ x + f, ~ f + x, data, plain)
  owned <- .wgt_priors("w", random = R2_random())
  check(.wgt_carrier(~ x + f + (0 + x | g), data, owned, random = prior_random()),
        ~ x + f + (0 + x | g), ~ f + x + (0 + x | g), data, owned, prior_random())
  check(.wgt_carrier(~ x + (0 + x | g) + (0 + x | h), data, owned, random = prior_random()),
        ~ x + (0 + x | g) + (0 + x | h), ~ x + (0 + x | h) + (0 + x | g), data, owned, prior_random())
  # owned blocks under different terms may be listed in another order; two
  # random-only slopes may not (their allocation units are positional)
  data$u <- stats::rnorm(nrow(data))
  under_terms <- .wgt_carrier(~ x + z + (0 + x | g) + (0 + z | h), data, owned, random = prior_random())
  .wgt_kept(JAGS_formula_draws(under_terms, ~ x + z + (0 + z | h) + (0 + x | g), "mu", data, owned,
                               prior_random = prior_random()), under_terms, data)
  check(.wgt_carrier(~ x + (0 + z | g) + (0 + u | h), data, owned, random = prior_random()),
        ~ x + (0 + z | g) + (0 + u | h), ~ x + (0 + u | h) + (0 + z | g), data, owned, prior_random())
  balanced <- data.frame(x1 = rep(c(-1, -1, 1, 1), 3), x2 = rep(c(-1, 1, -1, 1), 3), w = 1)
  diluted <- list(intercept = prior("normal", list(0, 1)),
                  R2 = prior_R2(inclusion = prior("spike", list(0.5)), gate_action = "redistribute", dilution = 1,
                                model = R2_model(sigma = 1, weights = "w")))
  check(.wgt_carrier(~ x1 + x2, balanced, diluted), ~ x1 + x2, ~ x2 + x1, balanced, diluted)
})

test_that("a rebuild checks a budget that lives only in the block it owns", {

  # a budget of one random slope with an external total has no entry in the
  # prior list: the check reads it from its block
  data <- .wgt_data()
  external <- function(source = "tau"){
    list(intercept = prior("normal", list(0, 1)),
         R2 = prior_R2(total = parameter_source(source), random = R2_random(), model = R2_model(weights = "w")))
  }
  plain <- list(intercept = prior("normal", list(0, 1)))
  own_sd <- prior_random(sd = prior("exponential", list(1)))
  extra <- list(tau = prior("lognormal", list(-0.5, 0.4)), omega = prior("lognormal", list(0, 0.4)))
  formula <- ~ 1 + (0 + x | g)
  rebuild <- function(carrier, priors, random = prior_random(), rows = data){
    JAGS_formula_draws(carrier, formula, "mu", rows, priors, prior_random = random)
  }
  owned <- .wgt_carrier(formula, data, external(), random = prior_random(), extra = extra)
  expect_length(.bt_R2_budget_records(attr(owned, "formula_design")$mu$prior_list), 0L)
  .wgt_kept(rebuild(owned, external()), owned, data)
  # another external total, other weights, other rows, and the slope given
  # its own SD (or the reverse)
  constants <- "the constants from the data rows and their weights"
  .wgt_refused(rebuild(owned, external("omega")), "its total")
  .wgt_refused(rebuild(owned, external(), rows = transform(data, w = rev(w))), constants)
  .wgt_refused(rebuild(owned, external(), rows = transform(data, x = 2 * x)), constants)
  .wgt_refused(rebuild(owned, plain, own_sd), "its terms or their order")
  independent <- .wgt_carrier(formula, data, plain, random = own_sd, extra = extra)
  .wgt_refused(rebuild(independent, external()), "its terms or their order")
})

test_that("a rebuild with other hyperparameters of a budget keeps the draws and carries the supplied priors", {

  # the draws do not depend on the laws of the total and the gates, which
  # the returned draws take from the supplied priors (as a first compilation
  # of the draws; a rebuild replays the multiplier laws of the fitted
  # dilution, which this fit has none of)
  data <- .wgt_data()
  budget <- function(total = list(1, 1), concentration = "inherited", dilution = 0){
    list(intercept = prior("normal", list(0, 1)),
         R2 = prior_R2(total = prior("beta", total), inclusion = prior("spike", list(0.5)), gate_action = "redistribute",
                       dilution = dilution,
                       model = R2_model(sigma = 1, weights = "w", concentration = concentration)))
  }
  carrier <- .wgt_carrier(~ x + f + z, data, budget())
  draws <- as.matrix(carrier)
  attributes(draws) <- attributes(draws)[c("dim", "dimnames")]
  for(supplied in list(budget(total = list(3, 2)), budget(concentration = "fixed_total"))){
    rebuilt <- JAGS_formula_draws(carrier, ~ x + f + z, "mu", data, supplied)
    .wgt_kept(rebuilt, carrier, data)
    expect_identical(attr(rebuilt, "prior_list"), attr(JAGS_formula_draws(draws, ~ x + f + z, "mu", data, supplied), "prior_list"))
  }
  diluted <- JAGS_formula_draws(carrier, ~ x + f + z, "mu", data, budget(dilution = 1))
  .wgt_kept(diluted, carrier, data)
  expect_null(attr(carrier, "prior_list")$mu_R2$gates$dilution)
  expect_identical(attr(diluted, "prior_list")$mu_R2$gates$dilution$omega, 1)
})
