test_that("a multivariate t uses one radial scale in each independent regression", {
  d <- data.frame(g = factor(rep(letters[1:4], 4L)), x = 1:16)
  design <- bt_design(~ g, d, contrast = "orthonormal")
  law <- prior_factor("mt", list(0, .7, 4), contrast = "orthonormal", prior_weights = 3)
  set.seed(917)
  sample <- as.matrix(bt_structured_rng(design, list(g = law), 24000L,
                                        nulls = list(g = prior("point", list(0)))))
  ids <- design$ids[-1L]
  active <- sample[, ids[1L]] != 0
  expect_lt(abs(mean(active) - .75), .02)
  z <- sample[active, ids] / sample[active, "regularization_scale[1]"]
  expect_lt(max(abs(stats::cov(z) - diag(3L))), .05)
  # A non-axis projection distinguishes joint and independent t laws.
  combination <- c(1, -2, 1)
  t <- drop(sample[active, ids] %*% combination) / (.7 * sqrt(sum(combination^2)))
  expect_lt(abs(mean(t < 1.5) - stats::pt(1.5, 4)), .015)
  mc <- prior_factor("mcauchy", list(0, .4), contrast = "orthonormal")
  expect_equal(mc$factor_law$parameters$df, 1)
  expect_error(prior_factor("mt", list(0, 1, 3), contrast = "treatment"), "contrasts")

  scale <- bt_design(~g, d, prefix = "log_tau", contrast = "orthonormal")
  off <- prior("point", list(0))
  priors <- list(intercept = off, g = law, tau = prior("point", list(.3)))
  priors[scale$ids[-1L]] <- list(mc)
  nulls <- list(g = off)
  nulls[scale$ids[-1L]] <- list(off)
  model <- bt_regression(design, "for(i in 1:N){ y[i] ~ dnorm(eta[i],pow(spread[i],-2)) }",
                         list(y = rep(c(.1, -.1, .2, -.2), 4)), priors, nulls, scale = scale)
  expect_equal(unname(model$inclusion[c("g", "scale:g")]), c(.75, .5))
  expect_length(model$structured$globals, 2L)
  fit <- bt_fit(model, chains = 2L, sample = 350L, adapt = 2000L, burnin = 200L, seed = 124L)
  levels <- bt_structured_draws(fit, "scale:g", "levels")
  expect_lt(max(abs(rowSums(levels))), 1e-10)
  expect_true(all(levels[!fit$events[, "scale:g"], ] == 0))
})

test_that("rescaled regularization leaves scale and slab declarations intact", {
  d <- bt_design(~x, data.frame(x = 1:4))
  law <- prior_regularized("horseshoe", .2, slab_scale = .5)
  set.seed(1)
  base <- as.matrix(bt_structured_rng(d, list(x = law), 100L))
  law$multiplier <- 2
  set.seed(1)
  scaled <- as.matrix(bt_structured_rng(d, list(x = law), 100L))
  expect_equal(scaled[, "mu_x"], 2 * base[, "mu_x"])
  expect_identical(scaled[, -1L], base[, -1L])
})

test_that("simplex declarations keep dimensions, support and names", {
  alpha <- c(middle = 1, high = 2)
  law <- prior("dirichlet", list(alpha = alpha))
  expect_identical(law$parameters$alpha, alpha)
  expect_identical(prior_ordered(prior("point", list(2)), law)$allocation, list(alpha = alpha))
  expect_error(prior("dirichlet", list(c(0, 1))), class = "BayesTools_invalid_law")
  expect_error(prior("dirichlet", list(1), list(0,1)), class = "BayesTools_invalid_law")
  expect_error(bt_log_density(law, 1), "simplex")
})

test_that("formula contributions and coefficient summaries keep their distinct units", {
  d <- bt_design(~x, data.frame(x = c(10, 20, 30)))
  for (multiplier in list(-3, "tau")) {
    slope <- prior("point", list(2))
    attr(slope, "multiply_by") <- multiplier
    model <- bt_regression(d, "for(i in 1:N){ y[i] ~ dnorm(eta[i],1) }", list(y = c(5,5,5)),
      priors = list(intercept = prior("point", list(5)), x = slope,
                    tau = prior("normal", list(0,1), list(0, Inf))))
    fit <- bt_fit(model, chains = 2L, sample = 100L, adapt = 500L, burnin = 100L, seed = 81L)
    raw <- as.matrix(fit$population)
    m <- if (is.character(multiplier)) raw[, "tau"] else rep(-3, nrow(raw))
    out <- bt_basis_inputs(model, raw)
    expect_equal(out[, "mu_intercept"], 5 - 4*m)
    expect_equal(out[, "mu_x"], rep(.2, nrow(raw)))
    expect_equal(as.numeric(bt_formula_at(fit)), as.numeric(5 + outer(2*m, c(-1,0,1))))
    expect_equal(bt_contributions(model, raw)[, "mu_x"], 2*m)
  }
  attr(slope, "multiply_by") <- "unknown"
  expect_error(bt_regression(d, "y ~ dnorm(eta[1],1)", list(y = 0),
    list(intercept = prior("point", list(0)), x = slope)), "scalar parameter")
})

test_that("competing shrinkage groups have independent scales and one gate per term", {
  d <- bt_design(~x+z, data.frame(x = 1:8, z = rep(1:4, 2)))
  wide <- prior_regularized("ridge", .8)
  narrow <- prior_regularized("ridge", .1)
  laws <- list(intercept = prior("point", list(0)), slab = wide)
  nulls <- list(narrow = narrow)
  set.seed(82)
  population <- bt_structured_rng(d, laws, 8000L, nulls)
  rows <- bt_sample_masks(bt_samples(population))
  x <- as.matrix(population)
  expect_false(any(rows$atom[, "mu_x"]))
  expect_true(all(x[, "regularization_scale[1]"] == .8))
  expect_true(all(x[, "regularization_scale[3]"] == .1))
  model <- bt_regression(d, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 1) }",
                         list(y = 1:8/10), laws, nulls)
  expect_setequal(names(model$gates), c("x", "z"))
  expect_setequal(model$structured$dual, c("mu_x", "mu_z"))
  fit <- bt_fit(model, chains = 2L, sample = 1000L, adapt = 1500L, burnin = 200L, seed = 49L)
  conditional <- bt_structured_draws(fit, "x", conditional = TRUE)
  off <- !fit$events[, "x"]
  expect_true(any(off) && any(!off))
  expect_lt(stats::sd(as.matrix(fit$population)[off, "mu_x"]), .15)
  expect_gt(stats::sd(conditional[, 1L]), .2)
})

test_that("gated scalar laws remain in their declared side of a regularized mixture", {
  d <- bt_design(~x, data.frame(x = 1:6))
  spike <- prior("point", list(.25))
  ridge <- prior_regularized("ridge", .2)
  for (left in c(FALSE, TRUE)) {
    set.seed(61)
    pop <- bt_structured_rng(d, list(x = if (left) spike else ridge), 100L,
                             list(x = if (left) ridge else spike))
    mask <- bt_sample_masks(bt_samples(pop))$atom[, "mu_x"]
    draws <- as.matrix(pop)
    expect_true(any(mask) && any(!mask))
    expect_equal(draws[mask, "mu_x"], rep(.25, sum(mask)))
    model <- bt_regression(d, "y ~ dnorm(eta[1],1)", list(y = 0),
      list(intercept = prior("point", list(0)), x = if (left) spike else ridge),
      list(x = if (left) ridge else spike))
    fit <- bt_fit(model, chains = 1L, sample = 100L, adapt = 1000L, burnin = 100L, seed = 23L)
    on <- fit$events[, "x"] == left
    expect_true(all(as.matrix(fit$population)[on, "mu_x"] == .25))
    expect_equal(bt_sample_masks(bt_samples(fit$population))$atom[, "mu_x"], on)
  }
})

test_that("a Laplace law keeps its absolute-deviation scale in JAGS", {
  law <- prior("laplace", list(1, .3))
  x <- c(-1, .8, 1, 1.2, 3)
  expect_equal(bt_log_density(law, x), -log(.6) - abs(x - 1) / .3)
  expect_equal(bt_quantile(law, bt_cdf(law, x)), x)
  fit <- bt_fit(bt_model("model { y ~ dnorm(0,1) }", list(y = 0), list(b = law)),
                chains = 2L, sample = 5000L, burnin = 0L, adapt = 0L, seed = 12L)
  b <- as.matrix(fit$population)[, "b"]
  expect_lt(abs(mean(abs(b - 1)) - .3), .015)
  upper <- prior("laplace", list(1, .3), list(1, Inf))
  expect_equal(bt_cdf(upper, x), stats::pexp(x - 1, 1/.3))
})

test_that("component SD coordinates control independent row-wise predictors", {
  d <- data.frame(x = c(-1, 0, 1, 2), z = c(.2, .4, .1, .2))
  root <- function(name, terms) {
    design <- bt_design(terms, d, prefix = paste0("log_", name), scale = FALSE)
    ids <- design$ids[-1L]
    prefix <- paste0("scale:", name, ":")
    list(id = name, node = paste0(name, "Scale"), design = design, ids = ids,
         prefix = prefix, groups = if (length(ids)) paste0(prefix, design$terms[-1L]) else character())
  }
  roots <- list(study = root("study", ~x), unit = root("unit", ~1))
  laws <- list(intercept = prior("point", list(0)), study = prior("point", list(.3)),
               unit = prior("point", list(.2)), log_study_x = prior_regularized("ridge", .1))
  model <- bt_regression(bt_design(~1, d),
    "for(i in 1:N){ y[i] ~ dnorm(eta[i],1/(studyScale[i]^2+unitScale[i]^2)) }",
    list(y = d$z), laws, component_scales = roots)
  fit <- bt_fit(model, chains = 2L, sample = 200L, burnin = 100L, adapt = 1000L, seed = 41L)
  x <- as.matrix(fit$population)
  values <- bt_component_scales(model, x)
  expect_identical(names(values), names(roots))
  expect_lt(max(abs(values$study - .3*exp(outer(x[,"log_study_x"], d$x)))), 1e-8)
  expect_true(all(values$unit == .2))
  x[1L, "study"] <- 0
  prediction <- bt_component_scales(model, x, data.frame(x = c(1, 2)))
  expect_identical(dim(prediction$study), c(400L, 2L))
  expect_true(all(prediction$study[1L, ] == 0))
  expect_error(bt_component_scales(model, x[, colnames(x) != "study"]), "Missing SD")
})

test_that("levels of an ordered factor in the slope of a second predictor are effects", {
  skip_if_not_installed("rjags")
  d <- expand.grid(g = ordered(1:3), x = c(-1, 1))
  sigma <- bt_design(~ 0 + x:g, d, prefix = "sigma", contrast = "cumulative", scale = FALSE)
  joint <- bt_rows(rep(0, 6), "gaussian", list(mu = list(design = bt_design(~ 1, d)), sigma = list(design = sigma)))$design
  term <- grep("g", joint$terms, value = TRUE)[1L]
  law <- prior_ordered(prior("point", list(.4)), allocation = c(.25, .75))
  priors <- stats::setNames(list(prior("normal", list(0, 1)), law), unique(joint$terms))
  model <- bt_regression(joint, "y ~ dnorm(eta[1], 1)", list(y = 0), priors)
  fit <- bt_fit(model, chains = 1L, sample = 20L, burnin = 10L, adapt = 1000L, seed = 1L)
  expect_equal(unname(bt_structured_draws(fit, term, "levels")[1L, ]), c(0, .1, .4))
})
