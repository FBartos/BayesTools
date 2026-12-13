skip_if_not_test_profile("unit")

# These reference laws describe the coefficients in residual SD units.

# Statements on several levels of a factor term that an R-squared budget owns
# are statements on one factor (R/hypothesis-model-R2.R): one linear
# combination of the levels is tested on its own law, other regions on the
# joint draws of the levels. The fits here are synthetic (no JAGS): the
# budget and the design define the laws of the levels, and normal draws of
# the coefficients stand for the posterior. The law of a level or contrast of
# a budget with one term takes about a second, with several terms tens of
# seconds, so the tests of laws use '~ f'. Fitted models, inclusion gates, and
# the independent references are in test-hypothesis-BF-R2-levels-fixture.R.

.R2_levels_data <- function(){
  set.seed(11)
  data.frame(x = stats::rnorm(60), f = factor(rep(c("a", "b", "c"), 20)),
             g = factor(rep(c("u", "v", "w"), each = 20)))
}
# A fit of 'formula' with the R-squared budget 'budget' on the data above:
# 'n' normal draws of each coefficient (the draws of the total, the shares,
# and sigma are placeholders).
.R2_levels_synthetic_fit <- function(formula, budget, formula_scale = NULL, n = 2000L, seed = 1L,
                                     data = .R2_levels_data()){
  compiled <- JAGS_formula(formula, "mu", data,
                           list(intercept = prior("normal", list(0, 5)), R2 = budget),
                           formula_scale = formula_scale)
  terms <- setdiff(names(compiled$prior_list), c("mu_intercept", "mu_R2", "mu_R2_allocation"))
  set.seed(seed)
  columns <- list(mu_intercept = stats::rnorm(n))
  for(term in terms){
    k     <- NCOL(compiled$data[[paste0("mu_data_", sub("^mu_", "", term))]])
    index <- if(k > 1L) paste0("[", seq_len(k), "]") else ""
    for(i in seq_len(k)){
      columns[[paste0(term, index[[i]])]] <- stats::rnorm(n, 0.4 - 0.5 * (i - 1), 0.3)
      columns[[paste0("prior_par_z_", term, index[[i]])]] <- stats::rnorm(n)
    }
  }
  columns$mu_R2 <- stats::rbeta(n, 2, 5)
  shares <- matrix(stats::rgamma(n * length(terms), 1), n)
  shares <- shares / rowSums(shares)
  for(i in seq_along(terms)){
    columns[[paste0("mu_R2_allocation[", i, "]")]] <- shares[, i]
    columns[[paste0("prior_par_eta_mu_R2_allocation[", i, "]")]] <- shares[, i]
  }
  columns$sigma <- stats::rgamma(n, 50, 50)
  .parameter_catalog_test_fit(
    coda::mcmc.list(coda::mcmc(do.call(cbind, columns))),
    c(compiled$prior_list, list(sigma = prior("invgamma", list(1, 1)))),
    list(mu = compiled$formula_design), list(mu = compiled$formula_scale)
  )
}
# the draws of the levels of 'term' (catalog aliases '<term>[<level>]')
.R2_levels_draws <- function(fit, levels, term = "f"){
  catalog <- parameter_catalog(fit, apply_modifiers = FALSE)
  vapply(levels, function(level){
    selection <- parameter_catalog_resolve(catalog, alias = paste0(term, "[", level, "]"))
    as.numeric(as.matrix(parameter_draws(fit, selection)))
  }, numeric(nrow(as.matrix(.fit_to_posterior(fit)))))
}
.R2_levels_odds <- function(p) p / (1 - p)
# The prior probability of a region of a level contrast comes from the exact
# law of the budget term restricted to the contrast (its cdf), not from
# draws: an exchangeable pair has a prior probability of 1/2 up to the
# numerical error of that cdf (< 1e-6), and the Bayes factor equals the
# posterior odds of the same draws within that error.
.R2_levels_tolerance <- 1e-6


test_that("a contrast of two exchangeable levels of a budget factor has prior probability 1/2", {

  # treatment: the levels other than the reference are exchangeable; mean
  # difference and orthonormal: all levels are
  cases <- list(
    treatment   = list(c("b", "c")),
    meandif     = list(c("b", "c"), c("c", "a")),
    orthonormal = list(c("b", "c"), c("c", "a"))
  )
  for(contrast in names(cases)){
    fit   <- .R2_levels_synthetic_fit(~ f, prior_R2(model = R2_model(contrast = contrast)))
    draws <- .R2_levels_draws(fit, c("a", "b", "c"))
    for(pair in cases[[contrast]]){
      statement <- paste0("f[", pair[1L], "] > f[", pair[2L], "]")
      info      <- paste(contrast, statement)
      result <- hypothesis_BF(fit, apply_modifiers = FALSE, statement, include_probabilities = TRUE)
      expect_equal(result$prior_prob_alt, 0.5, tolerance = .R2_levels_tolerance, info = info)
      expect_equal(attr(result, "raw_BF"),
                   .R2_levels_odds(mean(draws[, pair[1L]] > draws[, pair[2L]])),
                   tolerance = .R2_levels_tolerance, info = info)
      # an ungated budget has no inclusion event: both values of 'conditional' agree
      expect_identical(attr(hypothesis_BF(fit, apply_modifiers = FALSE, statement, conditional = FALSE), "raw_log_BF"),
                       attr(result, "raw_log_BF"), info = info)
      expect_null(attr(result, "footnotes"))
      # the opposite contrast (its complement on the same law, up to rounding)
      expect_equal(attr(hypothesis_BF(fit, apply_modifiers = FALSE, paste0("f[", pair[2L], "] > f[", pair[1L], "]")), "raw_log_BF"),
                   -attr(result, "raw_log_BF"), tolerance = .R2_levels_tolerance, info = info)
    }
    # For a uniform total with two coded columns, one projection squared
    # is BetaPrime(1/2, 1) times its squared scale. With balanced groups the
    # scale is sqrt(6) for the treatment contrast and sqrt(2) for the
    # deviation from the grand mean.
    level <- parameter_catalog_resolve(parameter_catalog(fit, apply_modifiers = FALSE), "f[b]")
    d <- parameter_prior_density(fit, level)
    scale <- if(contrast == "treatment") sqrt(6) else sqrt(2)
    ordinate <- prior_density_ordinate(d, 0)
    expect_true(ordinate$exact)
    expect_equal(exp(ordinate$log_density), 1 / (2 * scale), tolerance = 1e-8)
    expect_true(is.finite(hypothesis_BF(fit, apply_modifiers = FALSE, "f[b] = 0")$BF))
    between <- hypothesis_BF(fit, apply_modifiers = FALSE, "f[b] = f[c]")
    expect_true(is.finite(between$BF))
    expect_equal(between$BF, hypothesis_BF(fit, apply_modifiers = FALSE, "f[b] - f[c] = 0")$BF)
  }
})

test_that("equivalent writings of one combination of budget levels are tested on its law", {

  fit  <- .R2_levels_synthetic_fit(~ f, prior_R2(model = R2_model(contrast = "treatment")), seed = 2L)
  laws <- 0L
  law  <- BayesTools:::.bt_parameter_prior_density_quantity
  local_mocked_bindings(.bt_parameter_prior_density_quantity = function(...){
    laws <<- laws + 1L
    law(...)
  }, .package = "BayesTools")
  log_BF <- function(statement){
    attr(hypothesis_BF(fit, apply_modifiers = FALSE, statement, n_samples = 80, seed = 1), "raw_log_BF")
  }

  # multiples of a combination (the sign turning the inequality), bounds,
  # intervals, and complements; the reference level of a treatment contrast
  # is fixed at zero, so that a contrast with it is the other level
  equivalent <- list(
    c("f[b] - f[c] > .35", "f[b] - f[c] > .35 vs f[b] - f[c] <= .35",
      "f[b] - f[c] > .35 vs 2 * f[b] - 2 * f[c] <= .7", "2*f[b] - 2*f[c] > .7", "f[c] - f[b] < -.35"),
    c("f[b] > f[c]", "f[b] > f[c] vs f[c] >= f[b]", "f[c] < f[b]", "-f[c] + f[b] > 0"),
    c("0 < f[b] - f[c] < .35", "f[b] - f[c] > 0 & f[b] - f[c] < .35",
      "2*f[b] - 2*f[c] > 0 & f[c] - f[b] > -.35"),
    c("f[b] > 0", "f[b] > f[a]", "f[b] > f[a] vs f[b] <= 0", "-f[a] + f[b] > 0"),
    c("f[b] > 0.35", "f[b] - f[a] > 0.35", "-.35 > f[a] - f[b]")
  )
  # Independent calls must establish each law afresh. Keep their results
  # as numerical references for the batched evaluation of the same statements.
  separate <- lapply(equivalent, function(statements){
    values <- vapply(statements, log_BF, numeric(1))
    expect_identical(unname(values), rep(values[[1L]], length(values)), info = statements[[1L]])
    unname(values)
  })
  statements <- unlist(equivalent, use.names = FALSE)
  expect_identical(laws, length(statements))
  complements <- c("f[b] - f[c] < 0 | f[b] - f[c] > .35", "!(0 < f[b] - f[c] & f[b] - f[c] < .35)")
  opposite <- vapply(complements, function(complement){
    value <- log_BF(complement)
    expect_identical(value, -log_BF("0 < f[b] - f[c] < .35"), info = complement)
    value
  }, numeric(1), USE.NAMES = FALSE)
  # Each batch builds one law for the contrast and one for the level.
  laws <- 0L
  reference <- c(unlist(separate, use.names = FALSE), opposite)
  for(batch in 1:2){
    expect_identical(log_BF(c(statements, complements)), reference)
    expect_identical(laws, 2L * batch)
  }
  result <- hypothesis_BF(fit, apply_modifiers = FALSE, "f[b] > f[c] vs f[c] >= f[b]", n_samples = 2, include_probabilities = TRUE)
  expect_equal(result$prior_prob_alt, 0.5, tolerance = .R2_levels_tolerance)
  expect_identical(laws, 5L)

  # Statements on two combinations use joint draws without a new marginal law.
  draws <- .R2_levels_draws(fit, c("b", "c"))
  joint <- hypothesis_BF(fit, apply_modifiers = FALSE, "f[b] > f[c] & f[c] > 0", n_samples = 80, seed = 1, include_probabilities = TRUE)
  expect_identical(joint$posterior_prob_alt, mean(draws[, "b"] > draws[, "c"] & draws[, "c"] > 0))
  expect_identical(laws, 5L)
})

test_that("the eligibility of the contrasts of budget levels is decided without their laws", {

  fit  <- .R2_levels_synthetic_fit(~ f, prior_R2(model = R2_model(contrast = "treatment")), seed = 3L)
  laws <- character()
  law  <- BayesTools:::.bt_parameter_prior_density_quantity
  local_mocked_bindings(.bt_parameter_prior_density_quantity = function(object, selection, ...){
    laws <<- c(laws, selection$quantities$canonical_name)
    law(object, selection, ...)
  }, .package = "BayesTools")

  # the laws of the total, of {full} (under the default "remove", the total
  # of this complete ungated budget), the allocated term and the two levels, as without the
  # contrasts
  quantities <- hypothesis_quantities(fit, apply_modifiers = FALSE)
  expect_setequal(laws, c("mu_R2", "mu_R2{full}", "mu_R2_r2{1_1}", "mu_f[b]", "mu_f[c]"))
  expect_length(laws, 5L)
  levels <- quantities[quantities$parameter %in% c("mu_f[b]", "mu_f[c]"), , drop = FALSE]
  expect_identical(nrow(levels), 2L)
  # A point on a contrast uses the same marginal law as a point on a level.
  expect_identical(levels$contrast_test, levels$point_test)
  expect_identical(levels$contrast_test_methods, levels$point_test_methods)
  expect_identical(levels$point_test, c(TRUE, TRUE))
  expect_identical(levels$direction_test, c(TRUE, TRUE))
  # A separate discovery request rebuilds exactly the same five laws.
  first <- laws
  laws <- character()
  expect_identical(hypothesis_quantities(fit, apply_modifiers = FALSE), quantities)
  expect_identical(laws, first)
  expect_true(is.finite(hypothesis_BF(fit, apply_modifiers = FALSE, "f[b] = f[c]")$BF))
})

test_that("a kernel level can have a point law without a contrast law", {

  for(law in c("normal", "laplace")){
    fit <- .R2_levels_synthetic_fit(~ f, prior_R2(model = R2_model(law = law, contrast = "treatment")))
    quantities <- hypothesis_quantities(fit, apply_modifiers = FALSE)
    levels <- quantities[quantities$parameter %in% c("mu_f[b]", "mu_f[c]"), , drop = FALSE]
    expect_identical(levels$point_test, c(TRUE, TRUE))
    expect_identical(levels$contrast_test, c(FALSE, FALSE))
    expect_error(hypothesis_BF(fit, apply_modifiers = FALSE, "f[b] = f[c]"), class = "BayesTools_R2_density_unavailable")
  }
})

test_that("a treatment level and its contrast with the reference have the same ordinate methods", {
  data <- data.frame(f = factor(rep(c("a", "b"), 30)))
  fit <- .R2_levels_synthetic_fit(~ f, prior_R2(model = R2_model(contrast = "treatment")), data = data)
  for(statement in c("f[b] = 0.1", "f[b] - f[a] = 0.1")){
    plan <- .hypothesis_model_plan(hypothesis_provider(fit), statement, conditional = FALSE)
    expect_match(plan$method_refusals$ordinate$reason, "joint R-squared budget")
  }
})

test_that("a joint region of several levels of a budget factor takes its prior probability from prior draws", {

  # the levels of a mean-difference factor are exchangeable: the prior
  # probability of one of their six orders is 1/6
  fit   <- .R2_levels_synthetic_fit(~ x + f, prior_R2(model = R2_model(contrast = "meandif")))
  draws <- .R2_levels_draws(fit, c("a", "b", "c"))
  n     <- 60000
  state <- .Random.seed
  result <- hypothesis_BF(fit, apply_modifiers = FALSE, "f[b] > f[c] & f[c] > f[a]", n_samples = n, seed = 1,
                          include_probabilities = TRUE)
  expect_identical(.Random.seed, state)
  expect_identical(result$posterior_prob_alt, mean(draws[, "b"] > draws[, "c"] & draws[, "c"] > draws[, "a"]))
  # within 4 standard errors of the n prior draws
  expect_lt(abs(result$prior_prob_alt - 1 / 6), 4 * sqrt((1 / 6) * (5 / 6) / n))
  expect_equal(attr(result, "raw_BF"),
               .R2_levels_odds(result$posterior_prob_alt) / .R2_levels_odds(result$prior_prob_alt),
               tolerance = 1e-12)
  # a seeded call is reproducible
  expect_identical(attr(hypothesis_BF(fit, apply_modifiers = FALSE, "f[b] > f[c] & f[c] > f[a]", n_samples = n, seed = 1), "raw_log_BF"),
                   attr(result, "raw_log_BF"))

  # the prior draws are in the units of the coefficients, without the
  # multiplier of the budget: a numeric multiplier leaves them unchanged (a
  # region with a nonzero threshold, which levels multiplied by two would move)
  multiplied <- .R2_levels_synthetic_fit(~ x + f, prior_R2(model = R2_model(contrast = "meandif", sigma = 2)))
  threshold  <- function(fit){
    hypothesis_BF(fit, apply_modifiers = FALSE, "f[b] > f[c] & f[c] > 0.1", n_samples = 4000, seed = 1,
                  include_probabilities = TRUE)$prior_prob_alt
  }
  expect_identical(threshold(multiplied), threshold(fit))

  # a point side on another combination is refused, as for prior_factor() levels
  expect_error(hypothesis_BF(fit, apply_modifiers = FALSE, "f[b] = f[c] vs f[c] > 0"),
               "must all use the same linear combination", class = "BayesTools_hypothesis_statement")
})

test_that("the identities of the coding of a budget factor are substituted before a statement is routed", {

  # the levels of a mean-difference or orthonormal factor sum to zero
  for(contrast in c("meandif", "orthonormal")){
    fit <- .R2_levels_synthetic_fit(~ f, prior_R2(model = R2_model(contrast = contrast)), seed = 2L)
    # a comparison of their sum is a constant, alone and within a region
    for(statement in c("f[a] + f[b] + f[c] > 0", "f[a] + f[b] + f[c] > 0 & f[c] > 0",
                       "!(f[a] + f[b] + f[c] > 0) | f[b] > 0", "f[b] > 0 vs f[a] + f[b] + f[c] <= 0",
                       "2*f[c] + 2*f[a] + 2*f[b] = 1")){
      expect_error(hypothesis_BF(fit, apply_modifiers = FALSE, statement, n_samples = 80, seed = 1), class = "BayesTools_hypothesis_fixed",
                   info = paste(contrast, statement))
    }
    # f[a] + f[b] is -f[c]: one law, without prior draws, as a statement on f[c]
    level <- hypothesis_BF(fit, apply_modifiers = FALSE, "f[c] < -.35", include_probabilities = TRUE)
    for(statement in c("-f[c] > .35 vs f[a] + f[b] <= .35", "f[a] + f[b] > .35")){
      info   <- paste(contrast, statement)
      result <- hypothesis_BF(fit, apply_modifiers = FALSE, statement, n_samples = 80, seed = 1, include_probabilities = TRUE)
      expect_identical(attr(hypothesis_BF(fit, apply_modifiers = FALSE, statement, n_samples = 2, seed = 2), "raw_log_BF"),
                       attr(result, "raw_log_BF"), info = info)
      expect_equal(attr(result, "raw_log_BF"), attr(level, "raw_log_BF"), tolerance = .R2_levels_tolerance, info = info)
      expect_identical(result$posterior_prob_alt, level$posterior_prob_alt, info = info)
    }
    # a region on several combinations is evaluated on the draws of the levels
    draws <- .R2_levels_draws(fit, c("a", "b", "c"))
    joint <- hypothesis_BF(fit, apply_modifiers = FALSE, "f[b] > f[c] & f[c] > 0", n_samples = 80, seed = 1, include_probabilities = TRUE)
    expect_identical(joint$posterior_prob_alt, mean(draws[, "b"] > draws[, "c"] & draws[, "c"] > 0), info = contrast)
  }

  # the reference level of a treatment factor is zero; there is no other identity
  treatment <- .R2_levels_synthetic_fit(~ f, prior_R2(model = R2_model(contrast = "treatment")), seed = 2L)
  expect_error(hypothesis_BF(treatment, apply_modifiers = FALSE, "f[a] > 0 & f[b] > 0", n_samples = 80, seed = 1),
               class = "BayesTools_hypothesis_fixed")
  expect_identical(attr(hypothesis_BF(treatment, apply_modifiers = FALSE, "f[b] > f[a] & f[c] > 0", n_samples = 80, seed = 1), "raw_log_BF"),
                   attr(hypothesis_BF(treatment, apply_modifiers = FALSE, "f[b] > 0 & f[c] > 0", n_samples = 80, seed = 1), "raw_log_BF"))

  # an interaction of two mean-difference factors sums to zero along each factor
  fit   <- .R2_levels_synthetic_fit(~ f * g, prior_R2(model = R2_model(contrast = "meandif")), seed = 2L)
  along <- c(f = "f:g[f=a, g=u] + f:g[f=b, g=u] + f:g[f=c, g=u]", g = "f:g[f=a, g=u] + f:g[f=a, g=v] + f:g[f=a, g=w]")
  for(statement in c(paste(along[["f"]], "> 0 & f:g[f=c, g=w] > 0"), paste(along[["g"]], "< 0 | f:g[f=b, g=v] > 0"))){
    expect_error(hypothesis_BF(fit, apply_modifiers = FALSE, statement, n_samples = 80, seed = 1), class = "BayesTools_hypothesis_fixed",
                 info = statement)
  }
  draws <- .R2_levels_draws(fit, c("f=b, g=v", "f=c, g=w"), term = "f:g")
  joint <- hypothesis_BF(fit, apply_modifiers = FALSE, "f:g[f=c, g=w] > f:g[f=b, g=v] & f:g[f=b, g=v] > 0", n_samples = 80, seed = 1,
                         include_probabilities = TRUE)
  expect_identical(joint$posterior_prob_alt, mean(draws[, 2L] > draws[, 1L] & draws[, 1L] > 0))
})

test_that("the identities are substituted in each comparison that has a linear form in the levels", {

  # a comparison without a linear form ('abs(f[c]) > 0.05') leaves the
  # identities of the other comparisons of its region substituted: one that
  # they cancel refuses the region
  for(contrast in c("meandif", "orthonormal")){
    fit <- .R2_levels_synthetic_fit(~ f, prior_R2(model = R2_model(contrast = contrast)), seed = 2L)
    for(statement in c("f[a] + f[b] + f[c] > 0 & abs(f[c]) > 0.05", "abs(f[c]) > 0.05 | !(f[a] + f[b] + f[c] < 0)",
                       "abs(f[c]) > 0.05 vs f[c] + f[b] + f[a] <= 0")){
      expect_error(hypothesis_BF(fit, apply_modifiers = FALSE, statement, n_samples = 80, seed = 1), class = "BayesTools_hypothesis_fixed",
                   info = paste(contrast, statement))
    }
  }
  treatment <- .R2_levels_synthetic_fit(~ f, prior_R2(model = R2_model(contrast = "treatment")), seed = 2L)
  expect_error(hypothesis_BF(treatment, apply_modifiers = FALSE, "f[a] > 0 & abs(f[c]) > 0.05", n_samples = 80, seed = 1),
               class = "BayesTools_hypothesis_fixed")

  # the other regions are evaluated on the joint draws of the levels, with the
  # comparisons without a linear form as written: beside a comparison that no
  # identity changes, beside one that an identity changes ('f[a] + f[b]' is
  # '-f[c]'), and alone
  fit   <- .R2_levels_synthetic_fit(~ f, prior_R2(model = R2_model(contrast = "meandif")), seed = 2L)
  draws <- .R2_levels_draws(fit, c("a", "b", "c"))
  n     <- 4000
  posterior <- list(
    "f[b] > f[a] & abs(f[c]) > 0.05"         = draws[, "b"] > draws[, "a"] & abs(draws[, "c"]) > 0.05,
    "f[a] + f[b] > 0.12 & abs(f[c]) >= 0.12" = -draws[, "c"] > 0.12 & abs(draws[, "c"]) >= 0.12,
    "abs(f[b] - f[c]) > 0.05"                = abs(draws[, "b"] - draws[, "c"]) > 0.05
  )
  for(statement in names(posterior)){
    result <- hypothesis_BF(fit, apply_modifiers = FALSE, statement, n_samples = n, seed = 1, include_probabilities = TRUE)
    expect_identical(result$posterior_prob_alt, mean(posterior[[statement]]), info = statement)
    expect_equal(attr(result, "raw_BF"),
                 .R2_levels_odds(result$posterior_prob_alt) / .R2_levels_odds(result$prior_prob_alt),
                 tolerance = 1e-12, info = statement)
    expect_identical(attr(hypothesis_BF(fit, apply_modifiers = FALSE, statement, n_samples = n, seed = 1), "raw_log_BF"),
                     attr(result, "raw_log_BF"), info = statement)
  }
  # the substituted region has the prior probability of its combination, from
  # n prior draws (within 4 of their standard errors of the law of the level)
  level  <- hypothesis_BF(fit, apply_modifiers = FALSE, "-f[c] > 0.12 & abs(f[c]) >= 0.12", include_probabilities = TRUE)$prior_prob_alt
  joint  <- hypothesis_BF(fit, apply_modifiers = FALSE, "f[a] + f[b] > 0.12 & abs(f[c]) >= 0.12", n_samples = n, seed = 1,
                          include_probabilities = TRUE)$prior_prob_alt
  expect_lt(abs(joint - level), 4 * sqrt(level * (1 - level) / n))
})

test_that("the substitution changes only the levels that an identity of the coding fixes", {

  substitute <- BayesTools:::.hypothesis_model_R2_substitute
  coding <- function(factor_levels, sum_to_zero){
    cells <- as.matrix(expand.grid(factor_levels, KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE))
    rownames(cells) <- if(ncol(cells) == 1L) cells[, 1L] else apply(cells, 1L, function(cell){
      paste0(names(cell), "=", cell, collapse = ", ")
    })
    list(sum_to_zero = sum_to_zero, levels = factor_levels, cells = cells)
  }
  term_levels <- function(coding, fixed = character()){
    data.frame(level = rownames(coding$cells), fixed = rownames(coding$cells) %in% fixed)
  }
  form <- list(operator = ">", coefficients = c(a = 1, c = -2), value = 0.3)

  # an independent factor has no identity; a treatment reference level is zero
  independent <- coding(list(f = c("a", "b", "c")), character())
  out <- substitute(form, term_levels(independent), c(a = NA, b = NA, c = NA), independent)
  expect_identical(out[c("operator", "coefficients", "value")], form)
  expect_false(out$substituted)
  out <- substitute(form, term_levels(independent, "a"), c(a = 0, b = NA, c = NA), independent)
  expect_identical(out$coefficients, c(c = -2))
  expect_identical(out$value, 0.3)
  expect_true(out$substituted)

  # a factor that sums to zero: the last level is minus the sum of the others
  meandif <- coding(list(f = c("a", "b", "c")), "f")
  out <- substitute(form, term_levels(meandif), c(a = NA, b = NA, c = NA), meandif)
  expect_identical(out$coefficients, c(a = 3, b = 2))
  # an interaction: along each factor
  interaction <- coding(list(f = c("a", "b"), g = c("u", "v")), c("f", "g"))
  cell <- list(operator = ">", coefficients = c(`f=b, g=v` = 1), value = 0)
  out  <- substitute(cell, term_levels(interaction), stats::setNames(rep(NA, 4L), rownames(interaction$cells)), interaction)
  expect_identical(out$coefficients, c(`f=a, g=u` = 1))
})

test_that("writings of budget levels share a law only with identical canonical coefficients", {

  # 800 of the 2,000 posterior draws on the boundary f[b] = f[c] of the first
  # comparison, which the second, almost parallel, classifies differently
  fit <- .R2_levels_synthetic_fit(~ f, prior_R2(model = R2_model(contrast = "treatment")), seed = 4L)
  draws <- as.matrix(coda::as.mcmc.list(fit)[[1L]])
  draws[1:800, c("mu_f[1]", "mu_f[2]")] <- 0.4
  fit <- replace_test_projection_draws(fit, coda::mcmc.list(coda::mcmc(draws)))
  levels <- .R2_levels_draws(fit, c("b", "c"))
  result <- hypothesis_BF(fit, apply_modifiers = FALSE, "f[b] > f[c] vs f[b] <= 0.9999999999999998*f[c]", n_samples = 80, seed = 1,
                          include_probabilities = TRUE)
  expect_identical(result$posterior_prob_alt, mean(levels[, "b"] > levels[, "c"]))
  expect_identical(result$posterior_prob_null, mean(levels[, "b"] <= 0.9999999999999998 * levels[, "c"]))

  # a combination whose canonical coefficients are not representable keeps its
  # own coefficients: the Bayes factor of its dominant level
  fit <- .R2_levels_synthetic_fit(~ f, prior_R2(model = R2_model(contrast = "treatment")), seed = 2L)
  log_BF <- function(statement) attr(hypothesis_BF(fit, apply_modifiers = FALSE, statement), "raw_log_BF")
  for(statement in c("2e-160*f[b] + 4e149*f[c] > 0", "1e-150*f[b] + 1e150*f[c] > 0")){
    expect_equal(log_BF(statement), log_BF("f[c] > 0"), tolerance = .R2_levels_tolerance, info = statement)
  }
  # subnormal coefficients: a platform whose R reads such a literal as a double
  # that no text reproduces (no extended precision, arm64 macOS) refuses the
  # statement (.hypothesis_exact_number_label())
  for(statement in c("1e-308*f[b] + f[c] > .35", "1e-309*f[b] + f[c] > .35")){
    value <- tryCatch(log_BF(statement), BayesTools_hypothesis_statement = function(e) e)
    if(inherits(value, "condition")){
      expect_match(conditionMessage(value), "is subnormal, and no text of it reads back", fixed = TRUE, info = statement)
    }else{
      expect_equal(value, log_BF("f[c] > .35"), tolerance = .R2_levels_tolerance, info = statement)
    }
  }
})

test_that("the original-scale levels of an interaction with a scaled predictor are its fitted levels rescaled", {

  fit   <- .R2_levels_synthetic_fit(~ x * f, prior_R2(model = R2_model(contrast = "meandif")),
                                    formula_scale = list(x = TRUE))
  sd_x  <- stats::sd(.R2_levels_data()$x)
  draws <- .R2_levels_draws(fit, c("b", "c"), term = "x:f")
  # an original-scale level is its fitted level divided by sd(x): a region at
  # the threshold t on the original scale is the fitted region at t * sd(x),
  # in the posterior draws and in the prior draws of the same seed
  original <- hypothesis_BF(fit, apply_modifiers = FALSE, "x:f[b] > x:f[c] & x:f[c] < -0.05", transform_scaled = TRUE,
                            n_samples = 4000, seed = 1, include_probabilities = TRUE)
  fitted   <- hypothesis_BF(fit, apply_modifiers = FALSE, sprintf("x:f[b] > x:f[c] & x:f[c] < %.17g", -0.05 * sd_x),
                            n_samples = 4000, seed = 1, include_probabilities = TRUE)
  expect_identical(original$prior_prob_alt, fitted$prior_prob_alt)
  expect_identical(original$posterior_prob_alt, fitted$posterior_prob_alt)
  expect_identical(fitted$posterior_prob_alt, mean(draws[, "b"] > draws[, "c"] & draws[, "c"] < -0.05 * sd_x))
  expect_false(isTRUE(all.equal(original$prior_prob_alt,
    hypothesis_BF(fit, apply_modifiers = FALSE, "x:f[b] > x:f[c] & x:f[c] < -0.05", n_samples = 4000, seed = 1,
                  include_probabilities = TRUE)$prior_prob_alt)))

  # the original-scale levels of 'f' combine its fitted coefficients with
  # those of 'x:f' (x is centered): they have no joint law
  expect_error(hypothesis_BF(fit, apply_modifiers = FALSE, "f[b] > f[c] & f[c] > 0", transform_scaled = TRUE),
               "combine several fitted coefficients", class = "BayesTools_hypothesis_target")
  expect_true(is.finite(attr(hypothesis_BF(fit, apply_modifiers = FALSE, "f[b] > f[c] & f[c] > 0", seed = 1), "raw_log_BF")))
})

test_that("levels of an interaction term are one factor; other combinations stay ambiguous", {

  fit    <- .R2_levels_synthetic_fit(~ x + f * g, prior_R2(model = R2_model(contrast = "treatment")))
  draws  <- .R2_levels_draws(fit, c("f=b, g=v", "f=c, g=v"), term = "f:g")
  result <- hypothesis_BF(fit, apply_modifiers = FALSE, "f:g[f=b, g=v] > f:g[f=c, g=v] & f:g[f=c, g=v] > 0", n_samples = 2000, seed = 1,
                          include_probabilities = TRUE)
  expect_identical(result$posterior_prob_alt, mean(draws[, 1L] > draws[, 2L] & draws[, 2L] > 0))

  # levels of two terms, a level and another coefficient
  for(statement in c("f[b] > g[v]", "f[b] > x", "f:g[f=b, g=v] > f[b]")){
    expect_error(hypothesis_BF(fit, apply_modifiers = FALSE, statement), "references several parameters of 'mu'",
                 class = "BayesTools_hypothesis_ambiguous", info = statement)
  }
  # a level and a contrast coefficient of the same term
  meandif <- .R2_levels_synthetic_fit(~ x + f, prior_R2(model = R2_model(contrast = "meandif")))
  expect_error(hypothesis_BF(meandif, apply_modifiers = FALSE, "f[b] > f{1}"), "references several parameters of 'mu'",
               class = "BayesTools_hypothesis_ambiguous")
})
