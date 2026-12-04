skip_if_not_test_profile("unit")

# Statements on several levels of a factor term that an R-squared budget owns
# are statements on one factor (R/hypothesis-model-R2.R): one linear
# combination of the levels is tested on its own law, other regions on the
# joint draws of the levels. Small live fits, as the other tests of budgets;
# each new combination computes its law once per fit (the plan cache).

.R2_levels_data <- function(){
  set.seed(11)
  data <- data.frame(x = stats::rnorm(60), f = factor(rep(c("a", "b", "c"), 20)),
                     g = factor(rep(c("u", "v", "w"), each = 20)), grp = factor(rep(1:6, 10)))
  data$y <- 0.3 * data$x + 0.6 * (data$f == "b") + stats::rnorm(60)
  data
}
.R2_levels_fit <- function(budget, formula = ~ x + f, random = NULL, sample = 1000){
  data <- .R2_levels_data()
  JAGS_fit(
    model_syntax = "model{ for(i in 1:N){ y[i] ~ dnorm(mu[i], 1 / pow(sigma, 2)) } }",
    data = list(y = data$y, N = nrow(data)), prior_list = list(sigma = prior("invgamma", list(1, 1))),
    formula_list = list(mu = formula), formula_data_list = list(mu = data),
    formula_prior_list = list(mu = list(intercept = prior("normal", list(0, 5)), R2 = budget)),
    formula_random_prior_list = if(!is.null(random)) list(mu = random),
    chains = 1, adapt = 100, burnin = 200, sample = sample, seed = 3, silent = TRUE)
}
# the draws of the levels of 'term' (catalog aliases '<term>[<level>]')
.R2_levels_draws <- function(fit, levels, term = "f"){
  catalog <- parameter_catalog(fit)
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
# A fit of 'formula' with the R-squared budget 'budget' on the data above:
# 'n' normal draws of each coefficient (the draws of the total, the shares,
# and sigma are placeholders).
.R2_levels_synthetic_fit <- function(formula, budget, formula_scale = NULL, n = 2000L, seed = 1L){
  compiled <- JAGS_formula(formula, "mu", .R2_levels_data(),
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


test_that("a contrast of two exchangeable levels of a budget factor has prior probability 1/2", {

  skip_if_not_installed("rjags")
  # treatment: the levels other than the reference are exchangeable; mean
  # difference: all levels are
  cases <- list(
    treatment = list(contrast = "treatment", pairs = list(c("b", "c"))),
    meandif   = list(contrast = "meandif", pairs = list(c("b", "c"), c("c", "a")))
  )
  fits <- list()
  for(case in cases){
    fit   <- .R2_levels_fit(prior_R2(model = R2_model(contrast = case$contrast)))
    fits[[case$contrast]] <- fit
    draws <- .R2_levels_draws(fit, c("a", "b", "c"))
    for(pair in case$pairs){
      statement <- paste0("f[", pair[1L], "] > f[", pair[2L], "]")
      result <- hypothesis_BF(fit, statement, include_probabilities = TRUE)
      expect_equal(result$prior_prob_alt, 0.5, tolerance = .R2_levels_tolerance, info = statement)
      expect_equal(attr(result, "raw_BF"),
                   .R2_levels_odds(mean(draws[, pair[1L]] > draws[, pair[2L]])),
                   tolerance = .R2_levels_tolerance, info = statement)
      # an ungated budget has no inclusion event: both values of 'conditional' agree
      expect_identical(attr(hypothesis_BF(fit, statement, conditional = FALSE), "raw_log_BF"),
                       attr(result, "raw_log_BF"))
      expect_null(attr(result, "footnotes"))
      # the same combination written as a difference
      expect_identical(attr(hypothesis_BF(fit, paste0("f[", pair[1L], "] - f[", pair[2L], "] > 0")), "raw_log_BF"),
                       attr(result, "raw_log_BF"))
    }
    # a point on a contrast has no exact prior ordinate under the budget, as a
    # point on one level: the same classed refusal
    level    <- tryCatch(hypothesis_BF(fit, "f[b] = 0"), error = identity)
    contrast <- tryCatch(hypothesis_BF(fit, "f[b] = f[c]"), error = identity)
    expect_s3_class(level, "BayesTools_hypothesis_ordinate")
    expect_identical(class(contrast), class(level))
  }

  fit <- fits[["treatment"]]
  # the opposite contrast
  expect_equal(attr(hypothesis_BF(fit, "f[c] > f[b]"), "raw_log_BF"),
               -attr(hypothesis_BF(fit, "f[b] > f[c]"), "raw_log_BF"), tolerance = .R2_levels_tolerance)
  # the reference level of a treatment contrast is fixed at zero: a contrast
  # with it is the other level
  expect_equal(attr(hypothesis_BF(fit, "f[b] > f[a]"), "raw_log_BF"),
               attr(hypothesis_BF(fit, "f[b] > 0"), "raw_log_BF"), tolerance = .R2_levels_tolerance)

  # the eligibility table lists the contrasts of a level with the other levels
  # of its factor (the plans of hypothesis_quantities() for one entry)
  provider <- hypothesis_provider(fit)
  metadata <- provider$metadata()
  entries  <- metadata$entries
  entry    <- as.list(entries[entries$parameter == "mu_f[b]", setdiff(names(entries), "aliases"), drop = FALSE])
  row <- BayesTools:::.hypothesis_model_quantities_render(
    provider, entry, metadata, BayesTools:::.hypothesis_model_plan_cache(provider), transform_scaled = FALSE
  )
  expect_false(is.na(row$contrast_test))
  expect_identical(row$contrast_test, row$point_test)
})

test_that("a joint region of several levels of a budget factor takes its prior probability from prior draws", {

  skip_if_not_installed("rjags")
  fit   <- .R2_levels_fit(prior_R2(model = R2_model(contrast = "treatment")))
  draws <- .R2_levels_draws(fit, c("b", "c"))
  n     <- 100000
  result <- hypothesis_BF(fit, "f[b] > f[c] & f[c] > 0", n_samples = n, seed = 1,
                          include_probabilities = TRUE)
  # independent draws of the term's coefficients (treatment: the levels b and
  # c are its two coefficients), in residual-SD units
  set.seed(2)
  prior <- BayesTools:::.bt_prior_without_multiply_by(attr(fit, "prior_list")$mu_f)
  prior_draws <- matrix(rng(prior, n, transform_factor_samples = FALSE), nrow = n)
  prior_p     <- mean(prior_draws[, 1L] > prior_draws[, 2L] & prior_draws[, 2L] > 0)
  posterior_p <- mean(draws[, "b"] > draws[, "c"] & draws[, "c"] > 0)
  expect_identical(result$posterior_prob_alt, posterior_p)
  # two independent prior samples of n draws: the standard error of the
  # difference of their log odds is sqrt(2 / (n p (1 - p))); within 4 of them
  bound <- 4 * sqrt(2 / (n * prior_p * (1 - prior_p)))
  expect_lt(abs(log(.R2_levels_odds(result$prior_prob_alt)) - log(.R2_levels_odds(prior_p))), bound)
  expect_lt(abs(attr(result, "raw_log_BF") - log(.R2_levels_odds(posterior_p) / .R2_levels_odds(prior_p))), bound)
  # a seeded call is reproducible
  expect_identical(attr(hypothesis_BF(fit, "f[b] > f[c] & f[c] > 0", n_samples = n, seed = 1), "raw_log_BF"),
                   attr(result, "raw_log_BF"))
  # a point side on another combination is refused, as for prior_factor() levels
  expect_error(hypothesis_BF(fit, "f[b] = f[c] vs f[c] > 0"),
               "must all use the same linear combination", class = "BayesTools_hypothesis_statement")
})

test_that("contrasts of levels of a gated budget factor are tested within the inclusion of the factor", {

  skip_if_not_installed("rjags")
  budget <- prior_R2(
    total     = prior_spike_and_slab(prior("beta", list(1, 1)), prior_inclusion = prior("spike", list(0.5))),
    inclusion = prior("beta", list(1, 1)),
    model     = R2_model(contrast = "meandif")
  )
  fit    <- .R2_levels_fit(budget, sample = 2000)
  draws  <- .R2_levels_draws(fit, c("b", "c"))
  states <- parameter_gate_states(fit, parameter_catalog_resolve(parameter_catalog(fit), alias = "f[b]"))
  open   <- states$event
  expect_true(any(open) && !all(open))

  # within the inclusion event: the continuous part of the law is exchangeable
  conditional <- hypothesis_BF(fit, "f[b] > f[c]", include_probabilities = TRUE)
  expect_equal(conditional$prior_prob_alt, 0.5, tolerance = .R2_levels_tolerance)
  expect_equal(attr(conditional, "raw_BF"),
               .R2_levels_odds(mean(draws[open, "b"] > draws[open, "c"])), tolerance = .R2_levels_tolerance)
  expect_identical(attr(conditional, "footnotes"), paste0(
    "f: conditional on its inclusion (posterior probability ", format(round(mean(open), 3), nsmall = 3), ")."
  ))

  # the model-averaged statement: the closed term (both levels zero) is in
  # the complement, with its prior mass
  closed <- states$prior_atoms$mass
  expect_length(closed, 1L)
  averaged <- hypothesis_BF(fit, "f[b] > f[c]", conditional = FALSE, include_probabilities = TRUE)
  expect_equal(averaged$prior_prob_alt, (1 - closed) / 2, tolerance = .R2_levels_tolerance)
  expect_equal(attr(averaged, "raw_BF"),
               .R2_levels_odds(mean(draws[, "b"] > draws[, "c"])) / .R2_levels_odds((1 - closed) / 2),
               tolerance = .R2_levels_tolerance)
  expect_null(attr(averaged, "footnotes"))

  # a joint region within the event uses the open draws
  joint <- hypothesis_BF(fit, "f[b] > f[c] & f[c] > 0", seed = 1, include_probabilities = TRUE)
  expect_identical(joint$posterior_prob_alt, mean(draws[open, "b"] > draws[open, "c"] & draws[open, "c"] > 0))
  expect_identical(attr(joint, "footnotes"), attr(conditional, "footnotes"))

  # the lines under the table name the quantity as the statement writes it
  lines <- attr(hypothesis_BF(fit, c("x > 0", "(mu) x > 0.1", "f[b] > 0")), "footnotes")
  expect_identical(sub(" \\(posterior probability [01]\\.[0-9]{3}\\)\\.$", "", lines), c(
    "x: conditional on its inclusion", "(mu) x: conditional on its inclusion",
    "f[b]: conditional on its inclusion"
  ))
})

test_that("levels of an interaction term and of a budget with a random split are one factor; other combinations stay ambiguous", {

  skip_if_not_installed("rjags")
  fit   <- .R2_levels_fit(prior_R2(model = R2_model(contrast = "treatment")), formula = ~ x + f * g)
  draws <- .R2_levels_draws(fit, c("f=b, g=v", "f=c, g=v"), term = "f:g")
  result <- hypothesis_BF(fit, "f:g[f=b, g=v] > f:g[f=c, g=v]")
  expect_equal(attr(result, "raw_BF"), .R2_levels_odds(mean(draws[, 1L] > draws[, 2L])),
               tolerance = .R2_levels_tolerance)

  # levels of two terms, a level and another coefficient
  for(statement in c("f[b] > g[v]", "f[b] > x", "f:g[f=b, g=v] > f[b]")){
    expect_error(hypothesis_BF(fit, statement), "references several parameters of 'mu'",
                 class = "BayesTools_hypothesis_ambiguous", info = statement)
  }
  # a level and a contrast coefficient of the same term
  meandif <- .R2_levels_fit(prior_R2(model = R2_model(contrast = "meandif")))
  expect_error(hypothesis_BF(meandif, "f[b] > f{1}"), "references several parameters of 'mu'",
               class = "BayesTools_hypothesis_ambiguous")

  # a budget that also owns the random intercept
  split <- .R2_levels_fit(prior_R2(random = R2_random(), model = R2_model(contrast = "meandif")),
                          formula = ~ x + f + (1 | grp), random = prior_random())
  draws  <- .R2_levels_draws(split, c("b", "c"))
  result <- hypothesis_BF(split, "f[b] > f[c]", include_probabilities = TRUE)
  expect_equal(result$prior_prob_alt, 0.5, tolerance = .R2_levels_tolerance)
  expect_equal(attr(result, "raw_BF"), .R2_levels_odds(mean(draws[, "b"] > draws[, "c"])),
               tolerance = .R2_levels_tolerance)
})

test_that("the original-scale levels of an interaction with a scaled predictor are its fitted levels rescaled", {

  fit   <- .R2_levels_synthetic_fit(~ x * f, prior_R2(model = R2_model(contrast = "meandif")),
                                    formula_scale = list(x = TRUE))
  sd_x  <- stats::sd(.R2_levels_data()$x)
  draws <- .R2_levels_draws(fit, c("b", "c"), term = "x:f")
  # an original-scale level is its fitted level divided by sd(x): a region at
  # the threshold t on the original scale is the fitted region at t * sd(x),
  # in the posterior draws and in the prior draws of the same seed
  original <- hypothesis_BF(fit, "x:f[b] > x:f[c] & x:f[c] < -0.05", transform_scaled = TRUE,
                            n_samples = 4000, seed = 1, include_probabilities = TRUE)
  fitted   <- hypothesis_BF(fit, sprintf("x:f[b] > x:f[c] & x:f[c] < %.17g", -0.05 * sd_x),
                            n_samples = 4000, seed = 1, include_probabilities = TRUE)
  expect_identical(original$prior_prob_alt, fitted$prior_prob_alt)
  expect_identical(original$posterior_prob_alt, fitted$posterior_prob_alt)
  expect_identical(fitted$posterior_prob_alt, mean(draws[, "b"] > draws[, "c"] & draws[, "c"] < -0.05 * sd_x))
  expect_false(isTRUE(all.equal(original$prior_prob_alt,
    hypothesis_BF(fit, "x:f[b] > x:f[c] & x:f[c] < -0.05", n_samples = 4000, seed = 1,
                  include_probabilities = TRUE)$prior_prob_alt)))

  # the original-scale levels of 'f' combine its fitted coefficients with
  # those of 'x:f' (x is centered): they have no joint law
  expect_error(hypothesis_BF(fit, "f[b] > f[c] & f[c] > 0", transform_scaled = TRUE),
               "combine several fitted coefficients", class = "BayesTools_hypothesis_target")
  expect_true(is.finite(attr(hypothesis_BF(fit, "f[b] > f[c] & f[c] > 0", seed = 1), "raw_log_BF")))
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
    attr(hypothesis_BF(fit, statement, n_samples = 80, seed = 1), "raw_log_BF")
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
  for(statements in equivalent){
    values <- vapply(statements, log_BF, numeric(1))
    expect_identical(unname(values), rep(values[[1L]], length(values)), info = statements[[1L]])
  }
  for(complement in c("f[b] - f[c] < 0 | f[b] - f[c] > .35", "!(0 < f[b] - f[c] & f[b] - f[c] < .35)")){
    expect_identical(log_BF(complement), -log_BF("0 < f[b] - f[c] < .35"), info = complement)
  }
  # one law for the contrast and one for the level, also without prior draws
  expect_identical(laws, 2L)
  result <- hypothesis_BF(fit, "f[b] > f[c] vs f[c] >= f[b]", n_samples = 2, include_probabilities = TRUE)
  expect_equal(result$prior_prob_alt, 0.5, tolerance = .R2_levels_tolerance)

  # statements on two combinations remain regions of the joint draws
  draws <- .R2_levels_draws(fit, c("b", "c"))
  joint <- hypothesis_BF(fit, "f[b] > f[c] & f[c] > 0", n_samples = 80, seed = 1, include_probabilities = TRUE)
  expect_identical(joint$posterior_prob_alt, mean(draws[, "b"] > draws[, "c"] & draws[, "c"] > 0))
  expect_identical(laws, 2L)
})


test_that("the eligibility of the contrasts of budget levels is decided without their laws", {

  fit  <- .R2_levels_synthetic_fit(~ f, prior_R2(model = R2_model(contrast = "treatment")), seed = 3L)
  laws <- character()
  law  <- BayesTools:::.bt_parameter_prior_density_quantity
  local_mocked_bindings(.bt_parameter_prior_density_quantity = function(object, selection, ...){
    laws <<- c(laws, selection$quantities$canonical_name)
    law(object, selection, ...)
  }, .package = "BayesTools")

  # the laws of the total and of the two levels, as without the contrasts
  quantities <- hypothesis_quantities(fit)
  expect_setequal(laws, c("mu_R2", "mu_f[b]", "mu_f[c]"))
  expect_length(laws, 3L)
  levels <- quantities[quantities$parameter %in% c("mu_f[b]", "mu_f[c]"), , drop = FALSE]
  expect_identical(nrow(levels), 2L)
  # a point on a contrast has no exact prior ordinate, as a point on a level
  expect_identical(levels$contrast_test, levels$point_test)
  expect_identical(levels$contrast_test_methods, levels$point_test_methods)
  expect_identical(levels$point_test, c(FALSE, FALSE))
  expect_identical(levels$direction_test, c(TRUE, TRUE))
  # a warm call constructs none
  hypothesis_quantities(fit)
  expect_length(laws, 3L)
  expect_error(hypothesis_BF(fit, "f[b] = f[c]"), class = "BayesTools_hypothesis_ordinate")
})
