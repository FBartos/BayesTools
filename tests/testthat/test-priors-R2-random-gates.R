skip_if_not_test_profile("unit")

.R2_leaf_data <- function(){

  set.seed(17)
  data <- data.frame(x = stats::rnorm(60), z = stats::rnorm(60),
                     f = factor(rep(1:3, 20)), g = factor(rep(1:6, each = 10)),
                     h = factor(rep(1:5, 12)))
  data$y <- 0.2 * data$x + 0.1 * data$z + stats::rnorm(60)
  data
}

.R2_leaf_priors <- function(inclusion = prior("spike", list(0.35)), action = "remove",
                            total = prior("beta", list(1, 1)), random = R2_random(), ...){

  list(intercept = prior("normal", list(0, 1)),
       R2 = prior_R2(total = total, inclusion = inclusion, gate_action = action, random = random,
                     model = R2_model(sigma = 1), ...))
}

.R2_leaf_compile <- function(formula, priors = .R2_leaf_priors(), random = prior_random()){

  JAGS_formula(formula, "mu", .R2_leaf_data(), priors, prior_random = random)
}

.R2_leaf_fit <- function(formula, priors, scale = NULL){

  data <- .R2_leaf_data()
  fit <- JAGS_fit(
    "model{ for(i in 1:N){ y[i] ~ dnorm(mu[i], 1) } }",
    data = list(y = data$y, N = nrow(data)),
    formula_list = list(mu = formula), formula_data_list = list(mu = data),
    formula_prior_list = list(mu = priors), formula_random_prior_list = list(mu = prior_random()),
    formula_scale_list = list(mu = scale), chains = 1, adapt = 500, burnin = 200, sample = 400,
    seed = 3, sampler_policy = "default")
  if(inherits(fit, "error")) stop(fit)
  fit
}

test_that("a split matches gates to fixed terms and to individual children by block", {

  inc <- prior("spike", list(0.3))
  compile <- function(inclusion, ...) .R2_leaf_compile(~ x * z + (1 + x:z | g),
    .R2_leaf_priors(inclusion, terms = c("x", "z", "x:z"), ...))
  fit <- compile(list("1|g" = inc, "z:x | g" = inc, z = inc))
  expect_identical(fit$prior_list$mu_R2$gates$gated, c("z", "1 | g", "x:z | g"))
  expect_error(compile(list("x | g" = inc)), "no active leaf", class = "BayesTools_R2_invalid")
  expect_error(compile(list("x:z | g" = inc, "z:x|g" = inc)), "more than once", class = "BayesTools_R2_invalid")
  expect_error(compile(list("1 | h" = inc)), "no active leaf", class = "BayesTools_R2_invalid")
  expect_error(compile(list("z:x | g" = inc), random = R2_random(fixed_share = prior("point", list(1)))),
               "no active leaf", class = "BayesTools_R2_invalid")
  expect_error(.R2_leaf_compile(~ x + (1 + x | g), random = prior_random(
    g = random_block(parameterization = "mean_centered"))), "leaf gates", class = "BayesTools_R2_random_unavailable")
  auto <- .R2_leaf_compile(~ x + (1 + x | g), random = prior_random(parameterization = "mean_centered"))
  expect_identical(auto$formula_design$random_effects[[1L]]$parameterization_resolved, "noncentered")
})

test_that("a repeated grouping factor uses its resolved block names for gates", {

  gate <- prior("spike", list(0.35))
  for(named in c(FALSE, TRUE)){
    formula <- if(named){
      ~ x + (1 | g) + random(0 + x | g, name = "slope")
    }else ~ x + (1 | g) + (0 + x | g)
    name <- if(named) "x | slope" else "x | g_1"
    priors <- .R2_leaf_priors(stats::setNames(list(gate), name))
    fit <- .R2_leaf_compile(formula, priors)
    core <- fit$prior_list$mu_R2
    expect_identical(core$gates$gated, name)
    expect_identical(core$term_gate[["1 | g"]], 0L)
    expect_identical(core$term_gate[[name]], 1L)
    expect_error(.R2_leaf_compile(formula, .R2_leaf_priors(list("x | g" = gate))),
                 "no active leaf", class = "BayesTools_R2_invalid")
  }
})

test_that("permanently closed leaves print, have zero variance, and permit conditioning on a peer", {

  skip_if_not_installed("rjags")
  closed <- prior("spike", list(0))
  expect_output(print(.R2_leaf_priors(list("x | g" = closed))$R2), "x | g: 0", fixed = TRUE)
  priors <- .R2_leaf_priors(list(x = closed, z = prior("spike", list(0.5))))
  result <- .R2_leaf_compile(~ x + z + (1 | g), priors)
  expect_equal(var(result$prior_list$mu_x), 0)
  heavy <- .R2_leaf_priors(list(x = closed, z = prior("spike", list(0.5))),
                           total = prior("beta", list(1, .4)))
  heavy_fit <- .R2_leaf_compile(~ x + z + (1 | g), heavy)
  expect_equal(mean(heavy_fit$prior_list$mu_x), 0)
  expect_true(is.nan(mean(heavy_fit$prior_list$mu_z)))
  fit <- .R2_leaf_fit(~ x + z + (1 | g), priors)
  samples <- as_mixed_posteriors(fit, parameters = c("mu_x", "mu_z"), conditional = "mu_z")
  s <- as.matrix(.fit_to_posterior(fit))
  expect_true(all(samples$mu_x == 0))
  expect_equal(as.numeric(samples$mu_z), s[s[, "mu_R2_open"] == 1, "mu_z"])
})

test_that("a saved mixed draw cannot switch the allocation action", {

  skip_if_not_installed("rjags")
  data <- .R2_leaf_data()
  formula <- ~ x + (1 + x | g)
  rebuild <- function(draws, action){
    JAGS_formula_draws(draws, formula, "mu", data, .R2_leaf_priors(action = action),
                       prior_random = prior_random())
  }
  for(action in c("remove", "redistribute")){
    fit <- .R2_leaf_fit(formula, .R2_leaf_priors(action = action))
    first <- rebuild(as.matrix(.fit_to_posterior(fit)), action)
    expect_no_error(rebuild(first, action))
    expect_error(rebuild(first, if(action == "remove") "redistribute" else "remove"),
                 "its gates", class = "BayesTools_refit_required")
  }
})

test_that("the split draws all leaves jointly, including one-unit and structural-zero models", {

  # In a one-unit model p_fixed = 0.4, p_random = 0.6. A closed
  # partner leaves the other fraction unchanged only under remove.
  data <- .R2_leaf_data()
  for(action in c("remove", "redistribute")) for(lambda in c(0, 0.4, 1)){
    priors <- .R2_leaf_priors(action = action, random = R2_random(fixed_share = prior("point", list(lambda))))
    fit <- .R2_leaf_compile(~ x + (0 + x | g), priors)
    core <- fit$prior_list$mu_R2
    draws <- .generate_prior_sample_matrix(fit$prior_list, 1000, seed = 11)
    expect_false(anyDuplicated(colnames(draws)) > 0)
    expect_equal(core$gates$K, if(lambda %in% c(0, 1)) 1L else 2L)
    gates <- draws[, .bt_R2_core_nodes(core)$open, drop = FALSE]
    fixed <- if(lambda == 0) 0 else lambda * gates[, 1L]
    random <- if(lambda == 1) 0 else (1 - lambda) * gates[, ncol(gates)]
    S <- fixed + random
    r <- draws[, "mu_R2_variable"]
    expect_equal(draws[, "mu_R2"], if(action == "remove") r * S / (1 - r + r * S) else r * (S > 0))
    scale <- r / (1 - r) / if(action == "remove") 1 else S + (S == 0)
    expect_equal(draws[, "mu_x"]^2 * mean((data$x - mean(data$x))^2), scale * fixed)
    term <- fit$formula_design$random_effects[[1L]]
    sd <- .bt_R2_random_sd_draws(term, draws, fit$prior_list)
    expect_equal(as.numeric(sd)^2 * mean(data$x^2), scale * random)
    expect_length(rng(fit$prior_list$mu_x, 20), 20)
    if(lambda == 0.4 && action == "remove"){
      expect_error(.bt_R2_core_total_law(core), class = "BayesTools_R2_density_unavailable")
    }
  }
})

test_that("a spike on the total truncates the slab over fixed and random leaves together", {

  total <- prior_spike_and_slab(prior("beta", list(2, 4)), prior_inclusion = prior("point", list(0.6)))
  result <- .R2_leaf_compile(~ x + (1 + x | g), .R2_leaf_priors(prior("beta", list(1, 1)), total = total))
  core <- result$prior_list$mu_R2
  expect_true(core$gates$truncated)
  # Beta(1, 1) shared rate gives probability 1/4 to each number open.
  # Each leaf has probability .6 * .5 / .75 = .4 of effective inclusion.
  marginal <- .bt_R2_gate_marginals(core$gates, core$terms)
  expect_equal(marginal$budget, 0.6)
  expect_equal(unname(marginal$open), rep(0.4, 3))
  set.seed(71)
  draws <- .bt_R2_core_draws(core, 10000)
  open <- draws[, paste0("mu_R2_open[", 1:3, "]")]
  expect_true(all((rowSums(open) > 0) == (draws[, "mu_R2_indicator"] == 1)))
  expect_true(all((rowSums(open) > 0) == (draws[, "mu_R2"] > 0)))
  expect_true(all((rowSums(open) > 0) == (draws[, "mu_R2_full"] > 0)))
  expect_lt(max(abs(colMeans(open) - 0.4)), 0.025)
  expect_error(.JAGS_bridgesampling_posterior_info(result$prior_list), class = "BayesTools_R2_gated_unavailable")
})

test_that("a child's declared weight uses the full child simplex even when its gate closes", {

  skip_if_not_installed("rjags")
  fit <- .R2_leaf_fit(~ x + z + (1 + x | g) + (1 + x | h),
                      .R2_leaf_priors(random = R2_random(weights = c(g = 2, h = 3))))
  catalog <- parameter_catalog(fit)
  selected <- parameter_catalog_resolve(catalog, "mu_R2_children_x[g]")
  expect_null(parameter_gate_states(fit, selected))
  law <- parameter_prior_density(fit, selected)
  expect_equal(prior_density_ordinate(law, 0.4)$log_density, stats::dbeta(0.4, 2, 3, log = TRUE))
  expect_error(parameter_prior_density(fit, parameter_catalog_resolve(catalog, "mu_R2")),
               class = "BayesTools_R2_density_unavailable")
  expect_no_error(parameter_prior_density(fit, parameter_catalog_resolve(catalog, "mu_R2_full")))
  expect_no_error(parameter_prior_density(fit, parameter_catalog_resolve(catalog, "mu_z")))
})

test_that("fitted leaves give the declared variance, realized shares and marginal R-squared on every draw", {

  skip_if_not_installed("rjags")
  data <- .R2_leaf_data()
  for(action in c("remove", "redistribute")){
    fit <- .R2_leaf_fit(~ x + z + (1 + x | g) + (1 + x | h), .R2_leaf_priors(action = action))
    s <- as.matrix(.fit_to_posterior(fit))
    catalog <- parameter_catalog(fit, transform_scaled = FALSE)
    select <- function(name) parameter_catalog_resolve(catalog, name)
    draw <- function(name) as.numeric(as.matrix(parameter_draws(fit, select(name))))
    simplex <- function(node, k){
      eta <- s[, paste0("prior_par_eta_mu_R2_", node, "[", seq_len(k), "]")]
      eta / rowSums(eta)
    }
    phi <- simplex("allocation", 3)
    lambda <- s[, "mu_R2_fixed_share_x"]
    masses <- cbind(phi[, 1] * lambda, phi[, 2], phi[, 3] * simplex("children_random_intercept", 2),
                    phi[, 1] * (1 - lambda) * simplex("children_x", 2))
    labels <- c("x", "z", "1 | g", "1 | h", "x | g", "x | h")
    open <- vapply(labels, function(key) draw(paste0(key, " (inclusion)")), numeric(nrow(s)))
    masses <- masses * open
    S <- rowSums(masses)
    r <- s[, "mu_R2_variable"]
    frac <- if(action == "remove") masses else masses / (S + (S == 0))
    variance <- frac * r / (1 - r)
    fitted <- cbind(s[, "mu_x"]^2 * mean((data$x - mean(data$x))^2),
                    s[, "mu_z"]^2 * mean((data$z - mean(data$z))^2),
                    s[, c("mu__xREx__g_intercept", "mu__xREx__h_intercept")]^2,
                    s[, c("mu__xREx__g_x", "mu__xREx__h_x")]^2 * mean(data$x^2))
    expect_lt(max(abs(variance - fitted)), 1e-10)
    expect_lt(max(abs(rowSums(variance) / (1 + rowSums(variance)) - s[, "mu_R2"])), 1e-10)
    expect_lt(max(abs(rowSums(variance[, 1:2]) / (1 + rowSums(variance)) - draw("mu_R2_marginal"))), 1e-10)
    expected <- rowSums(masses[, c(1, 5, 6)]) / S
    expected[is.nan(expected) | expected == 0] <- NA_real_
    expect_equal(draw("mu_R2_allocation[x]"), expected)
    expect_true(any(open[, "x"] == 0 & !is.na(expected)))
    states <- parameter_gate_states(fit, select("mu_R2_allocation[x]"))
    expect_identical(unname(states$defined), !is.na(expected))
    alone <- !is.na(expected) & rowSums(open[, c(2, 3, 4)]) == 0
    expect_identical(unname(states$atom), ifelse(alone, 1, NA_real_))
    for(gr in c("g", "h")){
      name <- paste0("(mu) ", gr, ": sd(x)")
      event <- open[, paste0("x | ", gr)] == 1
      state <- parameter_gate_states(fit, select(name))
      expect_identical(unname(state$event), event)
      expect_equal(state$prior_atoms$mass, 0.65)
      expect_true(all(state$atom[!event] == 0))
      expect_true(all(draw(name)[!event] == 0))
      expect_identical(is.na(draw(paste0("(mu) ", gr, ": cor(intercept,x)"))), !event | open[, paste0("1 | ", gr)] == 0)
    }
    estimates <- JAGS_estimates_table(fit, conditional = TRUE)
    inference <- JAGS_inference_table(fit)
    fixed <- open[, "x"] + open[, "z"] > 0
    expect_equal(estimates["(mu) R2{marginal}", "Mean"], mean(draw("mu_R2_marginal")[fixed]))
    expect_equal(estimates["(mu) g: sd(x)", "Mean"], mean(draw("(mu) g: sd(x)")[open[, "x | g"] == 1]))
    expect_equal(inference["(mu) x | g", "post_prob"], mean(open[, "x | g"]))
    expect_equal(inference["(mu) x | g", "prior_prob"], 0.35)
    expect_equal(inference["(mu) R2{total}", "prior_prob"], 1 - 0.65^6)
    expect_error(parameter_prior_density(fit, select("mu_R2_allocation[x]")), class = "BayesTools_R2_density_unavailable")
  }
})

test_that("a re-centred intercept SD is open if either contributing leaf is open", {

  skip_if_not_installed("rjags")
  fit <- .R2_leaf_fit(~ x + (1 + x | g), .R2_leaf_priors(), scale = list(x = TRUE))
  s <- as.matrix(.fit_to_posterior(fit))
  open <- s[, "mu_R2_open[2]"] == 1 | s[, "mu_R2_open[3]"] == 1
  for(scale in c(FALSE, TRUE)){
    select <- parameter_catalog_resolve(parameter_catalog(fit, transform_scaled = scale), "(mu) sd(intercept)")
    states <- parameter_gate_states(fit, select)
    event <- if(scale) open else s[, "mu_R2_open[2]"] == 1
    values <- as.numeric(as.matrix(parameter_draws(fit, select)))
    expect_identical(unname(states$event), event)
    expect_equal(states$prior_atoms$mass, if(scale) 0.65^2 else 0.65)
    expect_identical(values > 0, event)
    table <- JAGS_estimates_table(fit, conditional = TRUE, transform_scaled = scale)
    expect_equal(table["(mu) sd(intercept)", "Mean"], mean(values[event]))
  }
})

test_that("fixed-off children retain the full LKJ matrix and the single-model bridge coordinates", {

  skip_if_not_installed("rjags")
  closed <- list("x | g" = prior("point", list(0)))
  for(action in c("remove", "redistribute")){
    priors <- .R2_leaf_priors(closed, action)
    fit <- .R2_leaf_fit(~ x + z + (1 + x + z | g), priors)
    s <- as.matrix(.fit_to_posterior(fit))
    expect_true(all(s[, "mu__xREx__g_x"] == 0))
    expect_length(grep("lkj_u", colnames(s)), 3L)
    expect_true(all(is.finite(s[, "mu__xREx__g_xRE_CORx_R[1,3]"])))
    core <- attr(fit, "prior_list")$mu_R2
    coordinates <- .JAGS_bridgesampling_posterior_info.R2_budget(core)
    expect_true(all(coordinates %in% colnames(s)))
    expect_equal(.bt_R2_core_bridge_values(core)(s)$mu_R2, s[, "mu_R2"])
    expect_true(all(is.finite(.bt_R2_core_log_prior_rows(core)(s))))
    expect_error(JAGS_formula_draws(
      JAGS_formula_draws(s, ~ x + z + (1 + x + z | g), "mu", .R2_leaf_data(), priors, prior_random = prior_random()),
      ~ x + z + (1 + x + z | g), "mu", .R2_leaf_data(),
      .R2_leaf_priors(list("z | g" = prior("point", list(0))), action), prior_random = prior_random()),
      class = "BayesTools_refit_required")
  }
})
