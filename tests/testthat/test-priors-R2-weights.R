skip_if_not_test_profile("unit")

# Row weights of R-squared budgets (R2_model(weights = )): a row of weight w
# is w observations with the same predictors, so every row average of a
# budget is weighted: the metric, the second moments of the random effects it
# owns and the geometry of dilution. Integer weights against the rows
# repeated as often (binomial trials against 0/1 rows), equal weights against
# none (bit for bit), rescaled weights, the realized weighted R-squared of
# prior draws, the variance identity of owned SDs, diluted gates against the
# weighted determinants of the independent oracle (helper-R2-dilution.R), and
# the refusals.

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
  # contrast to 'weights'; named, such a column is a valid weights column
  expect_error(R2_model("exact", "common", "inherited", "sigma", "meandif"), paste0(
    "The contrast 'meandif' was passed to 'weights': R2_model() takes 'weights' before 'contrast'. Pass ",
    "'contrast =' by name (also to use a weights column named 'meandif')."), fixed = TRUE, class = "BayesTools_R2_invalid")
  expect_identical(.bt_R2_weights_name(R2_model(weights = "treatment", contrast = "orthonormal")), "treatment")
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

  # the standardization of formula_scale stays unweighted
  standardized <- JAGS_formula(~ x + z + f, "mu", data, .wgt_priors("w"), formula_scale = list(x = TRUE))
  expect_equal(unname(standardized$data$mu_data_x), (data$x - mean(data$x)) / stats::sd(data$x), tolerance = 1e-14)
  expect_lt(max(abs(standardized$prior_list$mu_x$metric - .wgt_covariance(standardized$data$mu_data_x, data$w))), 1e-14)
})

test_that("binomial trials as weights give the budget of the same data as 0/1 rows", {

  # a row with n trials against n rows with the same predictors (the
  # successes and failures of cbind() data as 0/1 rows); a random intercept
  # and slope owned by the budget, whose second moments are row averages too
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
  sd_nodes <- function(result) grep("<- sqrt(", strsplit(result$formula_syntax, "
")[[1L]], fixed = TRUE, value = TRUE)
  expect_length(sd_nodes(trials), 2L)
  .wgt_expect_same_text(sd_nodes(trials), sd_nodes(rows))
  draws_trials <- .wgt_prior_draws(trials)
  draws_rows <- .wgt_prior_draws(rows)
  expect_identical(colnames(draws_trials), colnames(draws_rows))
  expect_lt(max(abs(draws_trials - draws_rows)), 1e-12)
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
  # weights whose range exceeds that of doubles: the smallest scaled weight
  # underflows
  wide <- data
  wide$w[1:2] <- c(1e300, 1e-300)
  expect_error(bind("w", wide), paste0("The weights column 'w' of the R-squared budget 'R2' has weights from 1e-300 ",
    "to 1e+300, a range wider than double-precision numbers carry. Remove the rows with negligible weights."),
    fixed = TRUE, class = "BayesTools_R2_weights_invalid")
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
    "are 'A' with the weights 'w', 'B' without weights."), fixed = TRUE, class = "BayesTools_R2_weights_invalid")
  expect_error(JAGS_formula(~ x + z, "mu", data, two("w", "trials")), class = "BayesTools_R2_weights_invalid")
  both <- JAGS_formula(~ x + z, "mu", data, two("w", "w"))
  expect_lt(abs(both$prior_list$mu_z$metric[1L, 1L] - .wgt_covariance(data$z, data$w)[1L, 1L]), 1e-14)
})
