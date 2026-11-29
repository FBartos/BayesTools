skip_if_not_test_profile("unit")

.variance_share_fit <- function(source, include_source = TRUE){

  data <- data.frame(x = c(2, 4, 6, 8), id = factor(c("a", "a", "b", "b")))
  allocation <- if(is.prior(source)){
    random_variance_allocation("split", "id", target = "sd_component", scale = "mean_variance", sd = source)
  }else{
    random_variance_allocation("split", "id", target = "sd_component", scale = "mean_variance", sd_source = source)
  }
  compiled <- JAGS_formula(~1 + x + diag(1 + x | id), "mu", data,
    list(intercept = prior("normal", list(0, 1)), x = prior("normal", list(0, 1))),
    formula_scale = TRUE, prior_random = prior_random(allocation = allocation))
  bound <- compiled$formula_design$random_effects[[1L]]$sd_binding$allocations[[1L]]
  weights <- rbind(c(.25, .75), c(0, 1), c(1, 0))
  columns <- paste0(bound$weight_name, "[", 1:2, "]")
  draws <- cbind(mu_intercept = 0, mu_x = 0, weights)
  colnames(draws)[3:4] <- columns
  if(include_source && identical(bound$source$shape, "scalar")){
    values <- if(is.prior.point(source)) rep(source$parameters$location, 3L) else c(0, 1e-300, 1)
    draws <- cbind(draws, values)
    colnames(draws)[5L] <- bound$source$name
  }
  fit <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(draws)), compiled$prior_list,
                                      list(mu = compiled$formula_design), list(mu = compiled$formula_scale))
  list(fit = fit, bound = bound, draws = draws, weights = weights, priors = compiled$prior_list)
}

test_that("within-block catalog shares use the declared common variance population", {

  case <- .variance_share_fit(prior_spike_and_slab(prior("gamma", list(2, 1))))
  selection <- function(fit, name, original = TRUE){
    parameter_catalog_resolve(parameter_catalog(fit, transform_scaled = original), paste0("split: ", name), namespace = "mu")
  }
  expected <- case$weights
  expected[1L, ] <- NA_real_
  expect_equal(unname(random_allocation_variance_shares(case$bound, case$draws, case$priors)), expected)
  for(i in 1:2){
    leaf <- c("intercept", "x")[i]
    var <- selection(case$fit, paste0("var_mult(", leaf, ")"))
    sd <- selection(case$fit, paste0("sd_mult(", leaf, ")"))
    expect_identical(var$quantities$extraction_key[[1L]]$index, i)
    expect_identical(sd$quantities$extraction_key[[1L]]$index, 2L + i)
    expect_equal(as.numeric(as.matrix(parameter_draws(case$fit, var))), 2 * case$weights[, i])
    for(original in c(FALSE, TRUE)){
      selected <- selection(case$fit, paste0("var_prop(", leaf, ")"), original)
      expect_identical(selected$quantities$extraction_key[[1L]]$index, i)
      expect_identical(selected$quantities$definedness, "positive_block_variance")
      expect_equal(selected$quantities$support[[1L]]$bounds, c(0, 1))
      expect_equal(as.numeric(as.matrix(parameter_draws(case$fit, selected))), expected[, i])
    }
  }
  zero <- .variance_share_fit(prior("point", list(0)))
  selected <- selection(zero$fit, "var_prop(x)")
  expect_true(all(is.na(as.matrix(parameter_draws(zero$fit, selected)))))
})

test_that("row-shaped external block shares require a positivity declaration", {

  for(positive in c(FALSE, TRUE)){
    case <- .variance_share_fit(random_sd_source("sigma", shape = "row", positive = positive))
    selected <- parameter_catalog_resolve(parameter_catalog(case$fit), "split: var_prop(x)")
    if(positive){
      expect_equal(as.numeric(as.matrix(parameter_draws(case$fit, selected))), case$weights[, 2L])
      invalid <- cbind(case$draws, "sigma[1]" = c(1, 0, 2))
      expect_error(random_allocation_variance_shares(case$bound, invalid, case$priors),
                   class = "BayesTools_random_effect_allocation_out_of_support")
    }else{
      expect_identical(selected$quantities$status, "unavailable")
      expect_error(parameter_draws(case$fit, selected), "strict positivity at every row",
                   class = "BayesTools_variance_share_unavailable")
    }
  }
})

test_that("strictly positive external sources validate available fit and replay coordinates", {

  for(shape in c("scalar", "row")){
    source <- random_sd_source("sigma", shape = shape, positive = TRUE)
    case <- .variance_share_fit(source, include_source = FALSE)
    column <- if(shape == "row") "sigma[2]" else "sigma"
    supplied <- cbind(case$draws, matrix(1, nrow(case$draws), 1L, dimnames = list(NULL, column)))
    fit <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(supplied)), case$priors,
      attr(case$fit, "formula_design"), attr(case$fit, "formula_scale"))
    selected <- parameter_catalog_resolve(parameter_catalog(fit), "split: var_prop(x)")
    expect_true(column %in% selected$quantities$extraction_key[[1L]]$dependencies)
    supplied[1L, column] <- 0
    for(original in list(fit, case$fit)){
      selected <- parameter_catalog_resolve(parameter_catalog(original), "split: var_prop(x)")
      view <- JAGS_with_draws(original, coda::mcmc(supplied))
      expect_error(parameter_draws(view, selected), class = "BayesTools_random_effect_allocation_out_of_support")
      expect_error(parameter_gate_states(view, selected), class = "BayesTools_random_effect_allocation_out_of_support")
      expect_error(parameter_mixed_posterior(view, selected), class = "BayesTools_random_effect_allocation_out_of_support")
      expect_error(parameter_draws(original, selected, model_samples = supplied),
                   class = "BayesTools_random_effect_allocation_out_of_support")
      expect_error(parameter_gate_states(original, selected, draws = supplied),
                   class = "BayesTools_random_effect_allocation_out_of_support")
      # The structural positivity certificate suffices on a replay without a monitor.
      view <- JAGS_with_draws(original, coda::mcmc(case$draws))
      expect_equal(as.numeric(as.matrix(parameter_draws(view, selected))), case$weights[, 2L])
      expect_true(all(parameter_gate_states(view, selected)$defined))
    }
  }
})

test_that("mean-variance shares honor all ancestor factors without underflowing a positive product", {

  data <- data.frame(x = 1:6, study = factor(rep(1:3, each = 2)), other = factor(1:6))
  compiled <- JAGS_formula(~1 + diag(1 + x | study) + id(1 | other), "mu", data,
    list(intercept = prior("normal", list(0, 1))),
    prior_random = prior_random(
      root = random_variance_allocation("root", c(study = "study", other = "other"),
        sd = prior("gamma", list(2, 1)), inclusion = list(study = prior("point", list(.5)))),
      split = random_variance_allocation("split", "study", target = "sd_component",
        scale = "mean_variance", parent = allocation_ref("root", "study"))
    ))
  bound <- compiled$formula_design$random_effects[[1L]]$sd_binding$allocations[[1L]]
  factor <- bound$parent_factors[[1L]]
  draws <- .generate_prior_sample_matrix(compiled$prior_list, 4L, seed = 6)
  draws[, bound$source$name] <- c(1, 1, 1e-300, 0)
  gate <- factor$inclusion_name
  if(!gate %in% colnames(draws)){
    extra <- matrix(0, 4L, 1L, dimnames = list(NULL, gate))
    draws <- cbind(draws, extra)
  }
  draws[, gate] <- c(0, 1, 1, 1)
  parent <- paste0(factor$weight_name, "[", 1:2, "]")
  draws[, parent] <- rbind(c(.6, .4), c(0, 1), c(1e-120, 1), c(.3, .7))
  children <- paste0(bound$weight_name, "[", 1:2, "]")
  draws[, children] <- rep(c(.25, .75), each = 4)
  expected <- c(NA, NA, .25, NA)
  fit <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(draws)), compiled$prior_list,
                                      list(mu = compiled$formula_design))
  selected <- parameter_catalog_resolve(parameter_catalog(fit), "split: var_prop(intercept)")
  expect_true(all(c(bound$source$name, gate, parent, children) %in% selected$quantities$extraction_key[[1L]]$dependencies))
  expect_equal(as.numeric(as.matrix(parameter_draws(fit, selected))), expected)
  expect_equal(random_allocation_variance_shares(bound, draws, compiled$prior_list)[, 1L], expected)
  expect_equal(random_allocation_weights(bound, draws, compiled$prior_list)[, 1L], rep(.25, 4))
  # A fit that retained only the registered Gamma auxiliaries can extract
  # the same local simplex for the share.
  eta <- paste0(.JAGS_prior_dirichlet_eta_name(bound$weight_name), "[", 1:2, "]")
  draws <- cbind(draws, matrix(rep(c(.25, .75), each = 4), ncol = 2L, dimnames = list(NULL, eta)))
  draws <- draws[, !colnames(draws) %in% children, drop = FALSE]
  fit <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(draws)), compiled$prior_list,
                                      list(mu = compiled$formula_design))
  selected <- parameter_catalog_resolve(parameter_catalog(fit), "split: var_prop(intercept)")
  expect_true(all(eta %in% selected$quantities$extraction_key[[1L]]$dependencies))
  expect_equal(as.numeric(as.matrix(parameter_draws(fit, selected))), expected)
  expect_equal(random_allocation_weights(bound, draws, compiled$prior_list)[, 1L], rep(.25, 4))
  for(quantity in c("var_mult", "sd_mult")){
    selected <- parameter_catalog_resolve(parameter_catalog(fit), paste0("split: ", quantity, "(intercept)"))
    expect_true(all(eta %in% selected$quantities$extraction_key[[1L]]$dependencies))
    expected <- if(quantity == "var_mult") .5 else sqrt(.5)
    expect_equal(as.numeric(as.matrix(parameter_draws(fit, selected))), rep(expected, 4))
  }
  # A legacy map could retain a single primary coordinate plus the gate,
  # even though the full recorded Gamma basis supplies the usable weights.
  partial <- cbind(draws, matrix(.25, nrow(draws), 1L, dimnames = list(NULL, children[1L])))
  fit <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(partial)), compiled$prior_list,
                                      list(mu = compiled$formula_design))
  current <- parameter_map(fit)
  saved <- current
  saved$schema_version <- 24L
  common <- which(saved$quantities$scale_role == "common" &
                    saved$quantities$quantity %in% c("var_mult", "sd_mult", "var_prop"))
  for(i in common){
    saved$quantities$extraction_key[[i]]$standard_quantity <- NULL
    if(saved$quantities$quantity[[i]] %in% c("var_mult", "sd_mult")){
      coords <- current$coordinates$coordinate_name
      saved$quantities$extraction_key[[i]]$dependencies <- coords[coords %in% c(children[1L], gate)]
    }
  }
  attr(fit, "parameter_map") <- saved
  attr(fit, "fit_contract")$parameter_map_version <- 24L
  expect_identical(parameter_map(fit)$quantities, current$quantities)
  changed <- common[saved$quantities$quantity[common] == "var_mult"][[1L]]
  attr(fit, "parameter_map")$quantities$extraction_key[[changed]]$dependencies <- gate
  expect_error(parameter_map(fit), class = "BayesTools_refit_required")
})

test_that("shares and multipliers require one complete local simplex basis", {

  case <- .variance_share_fit(prior("gamma", list(2, 1)))
  weight <- case$bound$weight_name
  gamma <- .JAGS_prior_dirichlet_eta_name(weight)
  primary <- paste0(weight, "[", 1:2, "]")
  auxiliary <- paste0(gamma, "[", 1:2, "]")
  weights <- rbind(c(.25, .75), c(.4, .6), c(.9, .1))
  draws <- case$draws
  draws[, primary] <- weights
  draws <- cbind(draws, matrix(weights, ncol = 2L, dimnames = list(NULL, auxiliary)))
  required <- setdiff(colnames(case$draws), primary)
  for(basis in list(primary, auxiliary, primary[1L], auxiliary[2L], c(primary[1L], auxiliary[2L]), character())){
    samples <- draws[, c(required, basis), drop = FALSE]
    fit <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(samples)), case$priors,
      attr(case$fit, "formula_design"), attr(case$fit, "formula_scale"))
    map <- parameter_map(fit)
    catalog <- parameter_catalog(fit)
    available <- all(primary %in% basis) || all(auxiliary %in% basis)
    for(quantity in c("var_prop", "var_mult", "sd_mult")){
      sel <- parameter_catalog_resolve(catalog, paste0("split: ", quantity, "(x)"))
      expect_identical(sel$quantities$status, if(available) "sampled" else "unavailable")
      if(available){
        expected <- switch(quantity, var_prop = c(NA, weights[2:3, 2L]), var_mult = 2 * weights[, 2L],
                           sd_mult = sqrt(2 * weights[, 2L]))
        expect_equal(as.numeric(as.matrix(parameter_draws(fit, sel))), expected)
      }else{
        expect_null(sel$quantities$support[[1L]])
        expect_error(parameter_draws(fit, sel),
          class = if(quantity == "var_prop") "BayesTools_variance_share_unavailable" else "BayesTools_refit_monitoring")
      }
    }
    if(!identical(basis, primary[1L])) next
    # Version 24 stored its partial primary-coordinate rows as sampled.
    # Reconstruct that exact historical declaration from the complete fit.
    saved <- map
    saved$schema_version <- 24L
    complete <- parameter_map(case$fit)
    for(i in which(saved$quantities$scale_role == "common")){
      saved$quantities$extraction_key[[i]]$standard_quantity <- NULL
      if(saved$quantities$quantity[i] %in% c("var_mult", "sd_mult")){
        saved$quantities$extraction_key[[i]]$dependencies <- primary[1L]
        saved$quantities$status[i] <- "sampled"
        src <- match(saved$quantities$quantity_id[i], complete$quantities$quantity_id)
        saved$quantities$support[i] <- complete$quantities$support[src]
      }
    }
    attr(fit, "parameter_map") <- saved
    attr(fit, "fit_contract")$parameter_map_version <- 24L
    expect_identical(parameter_map(fit)$quantities, map$quantities)
  }
})

test_that("allocated SDs require a complete basis or their own monitored leaf", {

  data <- expand.grid(level = factor(c("a", "b")), id = factor(1:3))
  compiled <- JAGS_formula(~1 + diag(0 + level | id), "mu", data,
    list(intercept = prior("normal", list(0, 1))),
    prior_random = prior_random(id = random_block(contrasts = c(level = "independent")),
      split = random_variance_allocation("split", "id", target = "sd_component",
        scale = "mean_variance", sd = prior("gamma", list(2, 1)))))
  term <- compiled$formula_design$random_effects[[1L]]
  alloc <- term$sd_binding$allocations[[1L]]
  sd_names <- term$sd_parameter_names
  primary <- paste0(alloc$weight_name, "[", 1:2, "]")
  gamma <- paste0(.JAGS_prior_dirichlet_eta_name(alloc$weight_name), "[", 1:2, "]")
  weights <- rbind(c(.25, .75), c(.5, .5), c(.9, .1))
  sd <- sqrt(2 * weights) * 1:3
  draws <- cbind(mu_intercept = 0, 1:3, weights, 5 * weights, sd)
  colnames(draws) <- c("mu_intercept", alloc$source$name, primary, gamma, sd_names)
  # Saved coordinates can explicitly mark primary weights unavailable while
  # retaining the complete Gamma basis. Only that basis supplies the SD.
  both <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(draws[, !colnames(draws) %in% sd_names])),
                                      compiled$prior_list, list(mu = compiled$formula_design))
  coords <- parameter_coordinates(both)
  coords$monitor_status[coords$coordinate_name %in% primary] <- "unavailable"
  catalog <- .bt_build_parameter_catalog(coords, compiled$prior_list, list(mu = compiled$formula_design))
  levels <- catalog$quantities[catalog$quantities$quantity %in% c("sd", "var"), ]
  expect_identical(levels$status, rep("sampled", 4L))
  for(i in seq_len(nrow(levels))){
    key <- levels$extraction_key[[i]]
    expect_setequal(key$dependencies, c(alloc$source$name, gamma))
    expected <- sd[, key$index]
    if(levels$quantity[i] == "var") expected <- expected^2
    expect_equal(.bt_parameter_draw_random_summary(both, key, draws[, key$dependencies]), expected)
  }
  for(basis in list(primary, gamma, primary[1L], gamma[2L], c(primary[1L], sd_names[2L]), sd_names)){
    samples <- draws[, c("mu_intercept", alloc$source$name, basis), drop = FALSE]
    fit <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(samples)), compiled$prior_list,
      list(mu = compiled$formula_design))
    quantities <- parameter_catalog(fit)$quantities
    estimates <- JAGS_estimates_table(fit, random_effects_summary = "full", return_samples = TRUE)
    for(i in 1:2) for(quantity in c("sd", "var")){
      name <- paste0(quantity, "(level[", letters[i], "])")
      sel <- parameter_catalog_resolve(parameter_catalog(fit), name, "mu")
      available <- all(primary %in% basis) || all(gamma %in% basis) || sd_names[i] %in% basis
      expect_identical(sel$quantities$status, if(available) "sampled" else "unavailable")
      column <- endsWith(colnames(estimates), name)
      expect_equal(sum(column), as.integer(available))
      if(available){
        expected <- if(quantity == "sd") sd[, i] else sd[, i]^2
        expect_equal(as.numeric(as.matrix(parameter_draws(fit, sel))), expected)
        expect_equal(as.numeric(estimates[, column]), expected)
      }else{
        expect_error(parameter_draws(fit, sel), class = "BayesTools_refit_monitoring")
      }
    }
    if(identical(basis, primary[1L])){
      current <- parameter_map(fit)
      saved <- current
      saved$schema_version <- 24L
      rows <- which(quantities$role %in% c("random_sd", "random_var") & quantities$owner_type == "random_block")
      saved$quantities$status[rows] <- "sampled"
      for(i in rows){
        saved$quantities$extraction_key[[i]]$dependencies <- c(alloc$source$name, primary[1L])
        saved$quantities$support[i] <- list(.bt_parameter_catalog_quantity_support(fit, saved$quantities[i, ]))
      }
      attr(fit, "parameter_map") <- saved
      attr(fit, "fit_contract")$parameter_map_version <- 24L
      expect_identical(parameter_map(fit)$quantities, current$quantities)
      attr(fit, "parameter_map")$quantities$extraction_key[[rows[1L]]]$dependencies <- alloc$source$name
      expect_error(parameter_map(fit), class = "BayesTools_refit_required")
    }
  }
})

test_that("a separately monitored allocated slope respects the requested predictor scale", {
  case <- .variance_share_fit(prior("gamma", list(2, 1)))
  design <- attr(case$fit, "formula_design")
  scales <- attr(case$fit, "formula_scale")
  sd_names <- design$mu$random_effects[[1L]]$sd_parameter_names
  primary <- paste0(case$bound$weight_name, "[", 1:2, "]")
  raw <- cbind(case$draws[, !colnames(case$draws) %in% primary, drop = FALSE], 1:3)
  colnames(raw)[ncol(raw)] <- sd_names[2L]
  fit <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(raw)), case$priors, design, scales)
  for(original in c(FALSE, TRUE)){
    cat <- parameter_catalog(fit, transform_scaled = original)
    s <- parameter_catalog_resolve(cat, "sd(x)", "mu")
    expected <- if(original) (1:3) / stats::sd(c(2, 4, 6, 8)) else 1:3
    expect_equal(as.numeric(as.matrix(parameter_draws(fit, s))), expected)
    expect_identical(parameter_catalog_resolve(cat, "sd(intercept)", "mu")$quantities$status, "unavailable")
  }
})

test_that("monitored allocated SDs do not certify an unmonitored LKJ correlation", {
  data <- data.frame(x = c(2, 4, 6, 8), id = factor(c("a", "a", "b", "b")))
  compiled <- JAGS_formula(~1 + x + us(1 + x | id), "mu", data,
    list(intercept = prior("normal", list(0, 1)), x = prior("normal", list(0, 1))),
    formula_scale = TRUE, prior_random = prior_random(split = random_variance_allocation(
      "split", "id", target = "sd_component", scale = "mean_variance", sd = prior("gamma", list(2, 1)))))
  term <- compiled$formula_design$random_effects[[1L]]
  allocation <- term$sd_binding$allocations[[1L]]
  draws <- cbind(mu_intercept = 0, mu_x = 0, 1:3, (1:3) / 2, 1:3)
  colnames(draws)[3:5] <- c(allocation$source$name, term$sd_parameter_names)
  make_fit <- function(samples){
    .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(samples)), compiled$prior_list,
      list(mu = compiled$formula_design), list(mu = compiled$formula_scale))
  }
  fit <- make_fit(draws)
  for(original in c(FALSE, TRUE)){
    catalog <- parameter_catalog(fit, transform_scaled = original)
    cor <- parameter_catalog_resolve(catalog, "cor(intercept,x)", "mu")
    expect_identical(cor$quantities$status, "unavailable")
    expect_error(parameter_draws(fit, cor), class = "BayesTools_refit_monitoring")
    expect_identical(parameter_catalog_resolve(catalog, "sd(x)", "mu")$quantities$status, "sampled")
    table <- JAGS_estimates_table(fit, random_effects_summary = "full", transform_scaled = original, return_samples = TRUE)
    expect_false(any(endsWith(colnames(table), "cor(intercept,x)")))
    expect_true(any(endsWith(colnames(table), "sd(x)")))
    expect_identical(any(endsWith(colnames(table), "sd(intercept)")), !original)
  }
  current <- parameter_map(fit)
  saved <- current
  saved$schema_version <- 24L
  i <- which(saved$quantities$role == "random_correlation")
  saved$quantities$status[i] <- "sampled"
  saved$quantities$support[i] <- list(.bt_parameter_catalog_quantity_support(fit, saved$quantities[i, ]))
  attr(fit, "parameter_map") <- saved
  attr(fit, "fit_contract")$parameter_map_version <- 24L
  expect_identical(parameter_map(fit)$quantities, current$quantities)

  # Either recorded parameterization recovers the fitted correlation.
  rho <- c(-.5, 0, .5)
  u <- matrix((rho + 1) / 2, ncol = 1L, dimnames = list(NULL, term$correlation$primitive_names))
  names_L <- .bt_random_effect_cholesky_names(term, 2L)
  L <- cbind(1, rho, sqrt(1 - rho^2))
  colnames(L) <- names_L[lower.tri(names_L, diag = TRUE)]
  for(basis in list(u, L)){
    recorded <- make_fit(cbind(draws, basis))
    cor <- parameter_catalog_resolve(parameter_catalog(recorded, FALSE), "cor(intercept,x)", "mu")
    expect_identical(cor$quantities$status, "sampled")
    expect_equal(as.numeric(as.matrix(parameter_draws(recorded, cor))), rho)
  }
})

test_that("compact variance reporting follows the bound categorical cell or coefficient design", {

  dat <- expand.grid(level = factor(letters[1:3]), outcome = factor(LETTERS[1:2]),
                     time = 0:1, study = factor(1:3))
  # Numeric time takes only two values. Its type and the fitted contrasts
  # determine whether the block describes levels or regression coefficients.
  cases <- list(
    list(~1 + har(time | study), NULL, "var_mult"),
    list(~1 + hcs(level | study), NULL, "var_mult"),
    list(~1 + us(0 + level | study), c(level = "independent"), "var_mult"),
    list(~1 + us(0 + level + time - time | study), c(level = "independent"), "var_mult"),
    list(~1 + us(0 + level + outcome - outcome | study), c(level = "independent", outcome = "treatment"), "var_mult"),
    list(~1 + diag(0 + level | study), c(level = "independent"), "var_mult"),
    list(~1 + diag(0 + level | study), c(level = "treatment"), "var_prop"),
    list(~1 + us(1 + time | study), NULL, "var_prop"),
    list(~1 + diag(0 + level:time | study), c(level = "independent"), "var_prop"),
    list(~1 + diag(0 + level + outcome | study), c(level = "independent", outcome = "independent"), "var_prop"),
    list(~1 + us(0 + level:outcome | study), c(level = "independent", outcome = "independent"), "var_mult")
  )
  for(case in cases){
    allocation <- random_variance_allocation("coefficient", terms = "study",
      target = "sd_component", scale = "mean_variance", sd = prior("gamma", list(2, 2)))
    fit_args <- list(formula = case[[1L]], parameter = "mu", data = dat,
      prior_list = list(intercept = prior("normal", list(0, 1))),
      prior_random = prior_random(allocation = allocation, study = random_block(contrasts = case[[2L]])))
    compiled <- do.call(JAGS_formula, fit_args)
    term <- compiled$formula_design$random_effects[[1L]]
    bound <- term$sd_binding$allocations[[1L]]
    expect_identical(random_allocation_standard_quantity(bound, term), case[[3L]])
    # Public labels do not determine the interpretation.
    bound$component_names <- rep("slope", bound$n_targets)
    expect_identical(random_allocation_standard_quantity(bound, term), case[[3L]])
    draws <- .generate_prior_sample_matrix(compiled$prior_list, 3L, seed = 65)
    fit <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(draws)),
      compiled$prior_list, list(mu = compiled$formula_design))
    rows <- parameter_catalog(fit)$quantities
    rows <- rows[rows$quantity %in% c("var_mult", "sd_mult", "var_prop"), ]
    expect_equal(nrow(rows), 3L * bound$n_targets)
    expect_true(all(vapply(rows$extraction_key, function(key) identical(key$standard_quantity, case[[3L]]), logical(1))))
    expect_identical(random_effects_standard_quantities(rows), rows$quantity == case[[3L]])
  }
})
