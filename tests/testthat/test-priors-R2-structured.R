skip_if_not_test_profile("unit")

.structured_data <- function(){

  set.seed(12)
  d <- data.frame(x = stats::rnorm(30), f = factor(rep(c("a", "b", "c"), 10)),
                  g = factor(rep(1:10, each = 3)), k = factor(rep(1:5, each = 6)),
                  time = rep(c(.1, 2, 6), 10), w = rep(c(.2, .6, .4), 10))
  d$y <- d$x / 3 + stats::rnorm(30)
  d
}

.structured_prior <- function(inclusion = NULL, action = "remove", ...){
  list(intercept = prior("normal", list(0, 1)),
       R2 = prior_R2(random = R2_random(), model = R2_model(sigma = 1, weights = "w"),
                     inclusion = inclusion, gate_action = action, ...))
}

.structured_formulas <- list(cs = ~ x + cs(f | g), hcs = ~ x + hcs(f | g),
                             ar1 = ~ x + ar1(f | g), har = ~ x + har(f | g),
                             car = ~ x + car(time | g))

.structured_columns <- function(draws, node, n){
  draws[, paste0("prior_par_eta_", node, "[", seq_len(n), "]"), drop = FALSE]
}

.structured_fit <- function(formula, data, priors, ...){
  fit <- JAGS_fit(
    "model{for(i in 1:N){ y[i] ~ dnorm(mu[i],1) }}",
    data = list(y = data$y, N = nrow(data)),
    formula_list = list(mu = formula), formula_data_list = list(mu = data),
    formula_prior_list = list(mu = priors), formula_random_prior_list = list(mu = prior_random()),
    chains = 1, sample = 150, adapt = 100, burnin = 100, seed = 1, ...)
  expect_s3_class(fit, "BayesTools_fit")
  fit
}

test_that("a structured child has the allocated row variance under both gate actions", {

  data <- .structured_data()
  frequency <- as.numeric(tapply(data$w, data$f, sum)) / sum(data$w)
  for(structure in names(.structured_formulas)) for(action in c("plain", "remove", "redistribute")){
    priors <- if(action == "plain") .structured_prior() else .structured_prior(prior("point", list(.5)), action)
    result <- JAGS_formula(.structured_formulas[[structure]], "mu", data, priors, prior_random = prior_random())
    term <- result$formula_design$random_effects[[1L]]
    binding <- term$sd_binding$R2
    draws <- .generate_prior_sample_matrix(result$prior_list, 200L, seed = 12L)
    eta <- .structured_columns(draws, "mu_R2_allocation", 2)
    open <- if(action == "plain") matrix(1, nrow(draws), 2) else draws[, c("mu_R2_gate[1]", "mu_R2_gate[2]")]
    r <- draws[, if(action == "plain") "mu_R2" else "mu_R2_variable"]
    denominator <- if(action == "redistribute") rowSums(eta * open) else rowSums(eta)
    fraction <- eta[, 2] * open[, 2] / (denominator + (denominator == 0))
    target <- r / (1 - r) * fraction
    scales <- .bt_R2_random_sd_draws(term, draws, result$prior_list)
    expect_false(is.null(scales))
    expect_equal(ncol(scales), 3L)
    expect_equal(rowSums(sweep(scales^2, 2, frequency, "*")), target,
                 tolerance = 1e-12, ignore_attr = TRUE)
    if(structure %in% c("hcs", "har")){
      # Level weights are independent of both the gate and the outer simplex.
      expect_equal(unname(binding$second_moments), frequency)
      raw <- .structured_columns(draws, "mu_R2_levels_g", 3)
      shares <- raw / rowSums(raw)
      expect_equal(unname(sweep(scales^2, 2, frequency, "*")), unname(shares * target), tolerance = 1e-12)
      expect_equal(unname(result$prior_list$mu_R2_levels_g$parameters$alpha), rep(1, 3))
      # Replaying supplied draws reads the primitive Gammas, even if the
      # caller supplied stale normalized values too.
      draws[, paste0("mu_R2_levels_g[", 1:3, "]")] <- 0
      expect_identical(.bt_R2_random_sd_draws(term, draws, result$prior_list), scales)
      if(action == "plain"){
        bridge <- .bt_R2_random_compile_sd_evaluator(term, result$prior_list, colnames(draws))$evaluate
        expect_equal(bridge(draws), unname(scales))
        expect_equal(bridge(draws[1, , drop = FALSE]), unname(scales[1, , drop = FALSE]))
        eta_name <- "prior_par_eta_mu_R2_levels_g[2]"
        incomplete <- draws[, colnames(draws) != eta_name, drop = FALSE]
        expect_null(bridge(incomplete))
        expect_null(.bt_R2_random_sd_draws(term, incomplete, result$prior_list))
        draws[1, eta_name] <- -1
        expect_error(bridge(draws), class = "BayesTools_R2_invalid_state")
      }
    }else{
      expect_equal(unname(binding$second_moments), 1)
      expect_equal(unname(scales[, 1]^2), unname(target), tolerance = 1e-12)
    }
    if(action != "plain"){
      expect_true(any(open[, 2] == 0))
      expect_true(all(scales[open[, 2] == 0, ] == 0))
    }
  }
})

test_that("indexed blocks share the term split, with one gate per child", {

  data <- .structured_data()
  result <- JAGS_formula(~ f + hcs(f | g) + har(f | k), "mu", data,
    .structured_prior(list("f | g" = prior("point", list(.5)))), prior_random = prior_random())
  draws <- .generate_prior_sample_matrix(result$prior_list, 100L, seed = 3)
  r <- draws[, "mu_R2_variable"]
  random <- r / (1 - r) * (1 - draws[, "mu_R2_fixed_share_f"])
  eta <- .structured_columns(draws, "mu_R2_children_f", 2)
  frequency <- as.numeric(tapply(data$w, data$f, sum)) / sum(data$w)
  for(j in 1:2){
    term <- result$formula_design$random_effects[[j]]
    scales <- .bt_R2_random_sd_draws(term, draws, result$prior_list)
    expected <- random * eta[, j] / rowSums(eta)
    if(j == 1) expected <- expected * draws[, "mu_R2_gate"]
    expect_equal(unname(scales^2 %*% frequency), matrix(unname(expected)), tolerance = 1e-12)
  }
  expect_identical(result$prior_list$mu_R2$gates$gated, "f | g")
  # A combined CS index is one interaction unit and CAR is separate
  # even when the fixed time trend is part of the formula.
  cell <- JAGS_formula(~ x + hcs(f + k | g), "mu", data, .structured_prior(), prior_random = prior_random())
  split <- attr(cell$prior_list$mu_R2, "R2_budget")$random
  expect_identical(split$records[["f:k"]]$label, "f:k")
  expect_equal(length(cell$formula_design$random_effects[[1]]$sd_binding$R2$second_moments), 15L)
  car <- JAGS_formula(~ time + car(time | g), "mu", data,
    .structured_prior(list("time | g" = prior("point", list(.5)))), prior_random = prior_random())
  expect_identical(car$prior_list$mu_R2$unit_term, c("time", "car(time)"))
  expect_identical(car$prior_list$mu_R2$gates$gated, "time | g")
})

test_that("a heterogeneous index uses observed levels, even with an empty label", {

  data <- .structured_data()
  levels(data$f) <- c("", "b", "c")
  build <- function(d) JAGS_formula(~ x + hcs(f | g), "mu", d, .structured_prior(), prior_random = prior_random())
  result <- build(data)
  expect_equal(unname(result$formula_design$random_effects[[1L]]$sd_binding$R2$second_moments), c(1, 3, 2) / 6)
  levels(data$f) <- c("", "b", "c", "absent")
  expect_error(build(data), "Index level 'absent'", class = "BayesTools_R2_invalid")
})

test_that("a level simplex alone can anchor an external variance budget", {

  skip_if_not_installed("rjags")
  data <- .structured_data()
  p <- list(intercept = prior("normal", list(0, 1)),
            R2 = prior_R2(total = parameter_source("tau"), random = R2_random(), model = R2_model(weights = "w")))
  fit <- JAGS_fit(
    "model{for(i in 1:N){ y[i] ~ dnorm(mu[i],1) }}",
    data = list(y = data$y, N = nrow(data)), prior_list = list(tau = prior("normal", list(0, 1), list(0, Inf))),
    formula_list = list(mu = ~ har(f | g)), formula_data_list = list(mu = data),
    formula_prior_list = list(mu = p), formula_random_prior_list = list(mu = prior_random()),
    chains = 1, sample = 100, adapt = 100, burnin = 100, seed = 12)
  expect_s3_class(fit, "BayesTools_fit")
  term <- attr(fit, "formula_design")$mu$random_effects[[1L]]
  priors <- attr(fit, "prior_list")
  draws <- .generate_prior_sample_matrix(priors, 100, seed = 12)
  frequency <- as.numeric(tapply(data$w, data$f, sum)) / sum(data$w)
  for(samples in list(draws, as.matrix(coda::as.mcmc.list(fit)))){
    values <- .bt_R2_random_sd_draws(term, samples, priors)
    expect_equal(drop(values^2 %*% frequency), samples[, "tau"]^2, tolerance = 1e-12)
  }
})

test_that("a known group kernel enters weighted second moments by its fitted diagonal", {

  data <- .structured_data()
  data$w <- data$w * as.integer(data$g)
  K <- diag(seq_len(10)) + .4
  dimnames(K) <- list(levels(data$g), levels(data$g))
  # Reorder the matrix independently of the fitted rows.
  for(scale in c("cov0", "none", "cor", "cor0")){
    formula <- random_effects_formula(~ (1 + x | g),
      group_covariance = random_group_covariance(K[10:1, 10:1], scale = scale))
    result <- JAGS_formula(formula, "mu", data, .structured_prior(), prior_random = prior_random())
    term <- result$formula_design$random_effects[[1L]]
    diagonal <- switch(scale, cov0 = diag(K) - min(K), none = diag(K), rep(1, 10))
    variance <- stats::setNames(diagonal, levels(data$g))[as.character(data$g)]
    m <- c(intercept = stats::weighted.mean(variance, data$w), x = stats::weighted.mean(data$x^2 * variance, data$w))
    expect_equal(term$sd_binding$R2$second_moments, m)
    s <- .generate_prior_sample_matrix(result$prior_list, 100, seed = 7)
    sd <- .bt_R2_random_sd_draws(term, s, result$prior_list)
    expect_equal(drop(sd^2 %*% m), s[, "mu_R2"] / (1 - s[, "mu_R2"]), tolerance = 1e-12)
  }
  expect_error(JAGS_formula(~ x + id(1 + x | g), "mu", data, .structured_prior(), prior_random = prior_random()),
               "single shared SD", class = "BayesTools_R2_random_unavailable")
})

test_that("structured SD draws and gated correlations replay the fitted values", {

  skip_if_not_installed("rjags")
  data <- .structured_data()
  for(formula in .structured_formulas){
    fit <- .structured_fit(formula, data, .structured_prior(prior("point", list(.5))))
    term <- attr(fit, "formula_design")$mu$random_effects[[1L]]
    post <- as.matrix(coda::as.mcmc.list(fit))
    sd <- .bt_R2_random_sd_draws(term, post, attr(fit, "prior_list"))
    expect_equal(unname(sd), unname(post[, term$sd_parameter_names, drop = FALSE]), tolerance = 1e-12)
    closed <- post[, "mu_R2_gate[2]"] == 0
    expect_true(any(closed) && any(!closed))
    for(scale in c(FALSE, TRUE)){
      catalog <- parameter_catalog(fit, transform_scaled = scale)
      selection <- parameter_catalog_resolve(catalog, "(mu) cor")
      rho <- as.numeric(as.matrix(parameter_draws(fit, selection)))
      expect_identical(is.na(rho), unname(closed))
      expect_equal(selection$quantities$definedness, "correlation")
    }
    expect_equal(JAGS_estimates_table(fit, remove_diagnostics = TRUE)["(mu) cor", "Mean"], mean(rho[!closed]))
    sd_names <- if(term$structure %in% c("hcs", "har")) paste0("(mu) sd(f[", levels(data$f), "])") else "(mu) sd"
    for(name in sd_names){
      states <- parameter_gate_states(fit, parameter_catalog_resolve(catalog, name))
      expect_identical(unname(states$event), unname(!closed))
      expect_equal(states$prior_atoms$mass, .5)
    }
    if(term$structure %in% c("hcs", "har")){
      share <- parameter_catalog_resolve(catalog, "mu_R2_levels_g[b]")
      expected <- post[, "mu_R2_levels_g[2]"]
      expect_equal(as.numeric(as.matrix(parameter_draws(fit, share))), unname(expected))
      expect_equal(prior_density_ordinate(parameter_prior_density(fit, share), .25)$log_density,
                   stats::dbeta(.25, 1, 2, log = TRUE))
    }
  }
})

test_that("a budget spike or a permanently closed child makes its correlation undefined", {

  skip_if_not_installed("rjags")
  data <- .structured_data()
  for(permanent in c(FALSE, TRUE)){
    priors <- if(permanent){
      .structured_prior(list("f | g" = prior("point", list(0))))
    }else{
      .structured_prior(total = prior_spike_and_slab(prior("beta", list(1, 1))))
    }
    fit <- .structured_fit(~ x + har(f | g), data, priors)
    post <- as.matrix(coda::as.mcmc.list(fit))
    closed <- if(permanent) rep(TRUE, nrow(post)) else unname(post[, "mu_R2_indicator"] == 0)
    if(!permanent) expect_true(any(closed) && any(!closed))
    catalog <- parameter_catalog(fit)
    draw <- function(name) as.numeric(as.matrix(parameter_draws(fit, parameter_catalog_resolve(catalog, name))))
    for(name in paste0("(mu) sd(f[", levels(data$f), "])")){
      expect_identical(draw(name) == 0, closed)
    }
    rho <- draw("(mu) cor")
    expect_identical(is.na(rho), closed)
    reported <- JAGS_estimates_table(fit, remove_diagnostics = TRUE)["(mu) cor", "Mean"]
    if(permanent){
      expect_true(is.na(reported))
    }else{
      expect_equal(reported, mean(rho[!closed]))
    }
  }
})

test_that("public replay preserves weighted structured predictions and rejects changed moments or kernels", {

  skip_if_not_installed("rjags")
  data <- .structured_data()
  priors <- .structured_prior()
  K <- diag(seq_len(10)) + .4
  dimnames(K) <- list(levels(data$g), levels(data$g))
  known <- function(kernel) random_effects_formula(~ (1 | g),
    group_covariance = random_group_covariance(kernel, scale = "cov0"))
  replay <- function(draws, formula, rows){
    JAGS_formula_draws(draws, formula, "mu", rows, priors, prior_random = prior_random())
  }
  predict <- function(draws) JAGS_evaluate_formula(draws, parameter = "mu", data = data, formula_target = "conditional")
  for(indexed in c(TRUE, FALSE)){
    formula <- if(indexed) ~ har(f | g) else known(K)
    fit <- .structured_fit(formula, data, priors, add_parameters = "mu")
    post <- as.matrix(coda::as.mcmc.list(fit))
    # Retain primitive coordinates, forcing the public replay to recover
    # the deterministic SDs and the conditional predictor from scratch.
    term <- attr(fit, "formula_design")$mu$random_effects[[1L]]
    mu <- paste0("mu[", seq_len(nrow(data)), "]")
    expected <- t(post[, mu])
    raw <- post[, setdiff(colnames(post), c(mu, term$sd_parameter_names)), drop = FALSE]
    fitted <- replay(raw, formula, data)
    equivalent <- replay(fitted, formula, transform(data, w = 3.7 * w))
    expect_equal(predict(fitted), expected, ignore_attr = TRUE, tolerance = 1e-10)
    expect_equal(predict(equivalent), expected, ignore_attr = TRUE, tolerance = 1e-10)
    # Isolate a change of the level frequencies or the group weights.
    changed <- if(indexed) as.integer(data$f) else as.integer(data$g)
    expect_error(replay(fitted, formula, transform(data, w = w * changed)), "constants from the data rows",
                 class = "BayesTools_refit_required")
    if(!indexed){
      # Changing only an off-diagonal leaves the cov0 diagonal and the
      # second moment intact, but reinterprets the sampled effects.
      other <- K
      other[2, 3] <- other[3, 2] <- K[2, 3] + .25
      expect_error(replay(fitted, known(other), data), "another known covariance",
                   class = "BayesTools_refit_required")
    }
  }
})
