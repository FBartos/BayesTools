skip_if_not_test_profile("unit")

# Direct random factor SDs, using the same compiler and fitted catalog as JAGS.
.declared_factor_sd_fit <- function(sd_prior, contrast){

  data <- data.frame(f = factor(rep(c("a", "b", "c"), 4L)),
                     id = factor(rep(1:4, each = 3L)))
  result <- JAGS_formula(
    ~ 1 + diag(1 + f | id), "mu", data, list(intercept = prior("normal", list(0, 1))),
    prior_random = prior_random(id = random_block(
      sd = prior("gamma", list(2, 1)), terms = list(f = sd_prior),
      contrasts = c(f = contrast)
    ))
  )
  draws <- .generate_prior_sample_matrix(result$prior_list, 300, seed = 34)
  .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(draws)),
    prior_list = result$prior_list, formula_design = list(mu = result$formula_design))
}

# A fit of prior draws of a compiled formula. Without 'record' its design is
# that of a fit saved without the multiplier record (BayesTools 0.5.0, which
# ignored 'multiply_by' on random-effect priors), built as the legacy designs
# of test-JAGS-formula-random-multiplier.R.
.declared_multiplier_fit <- function(result, record = TRUE){

  design <- result$formula_design
  if(!record){
    for(i in seq_along(design$random_effects)){
      design$random_effects[[i]]$sd_multiply_by <- NULL
    }
  }
  draws <- .generate_prior_sample_matrix(result$prior_list, 12, seed = 4)
  .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(draws)), result$prior_list,
    formula_design = list(mu = design))
}

test_that("factor SD diagnostic selections share the term's component indicator", {

  mixture <- prior_mixture(list(prior("point", list(0)), prior("uniform", list(1, 2))),
                           is_null = c(TRUE, FALSE))
  fit <- .declared_factor_sd_fit(mixture, "independent")
  catalog <- parameter_catalog(fit)
  owner <- names(Filter(is.prior.mixture, attr(fit, "prior_list")))
  expect_length(owner, 1L)
  for(label in c("sd(f[a])", "sd(f[b])", "var(f[b])")){
    selected <- parameter_catalog_resolve(catalog, paste("(mu)", label))
    expect_identical(parameter_diagnostic_owner(fit, selected), owner)
  }
  intercept <- parameter_catalog_resolve(catalog, "(mu) sd(intercept)")
  expect_null(parameter_diagnostic_owner(fit, intercept))
})

test_that("individual random factor SDs expose their scalar prior and variance law", {

  for(contrast in c("treatment", "independent")){
    sd_prior <- prior("uniform", list(1, 3))
    fit <- .declared_factor_sd_fit(sd_prior, contrast)
    catalog <- parameter_catalog(fit)
    sd <- parameter_catalog_resolve(catalog, "(mu) sd(f[b])")
    variance <- parameter_catalog_resolve(catalog, "(mu) var(f[b])")

    declared <- parameter_declared_prior(fit, sd)
    expect_false(is.prior.factor(declared))
    expect_equal(declared$parameters, sd_prior$parameters)
    expect_equal(lpdf(declared, 2), log(.5))
    expect_null(parameter_declared_prior(fit, variance))
    expect_identical(parameter_declared_prior(fit, variance, source = TRUE), declared)

    expect_equal(exp(prior_density_ordinate(parameter_prior_density(fit, sd), 2)$log_density), .5)
    expect_equal(exp(prior_density_ordinate(parameter_prior_density(fit, variance), 4)$log_density), .125)
    expect_equal(sd$quantities$support[[1L]]$bounds, c(1, 3))
    expect_equal(variance$quantities$support[[1L]]$bounds, c(1, 9))
  }
})

test_that("a factor SD keeps the declared spike-and-slab probability and conditional law", {

  inclusion <- prior("beta", list(1, 3))
  slab <- prior("uniform", list(1, 3))
  fit <- .declared_factor_sd_fit(prior_spike_and_slab(slab, inclusion), "independent")
  catalog <- parameter_catalog(fit)
  selection <- parameter_catalog_resolve(catalog, "(mu) sd(f[b])")
  scalar <- parameter_declared_prior(fit, selection)
  expect_true(is.prior.spike_and_slab(scalar))
  expect_false(.bt_prior_is_factor_family(scalar))
  expect_identical(.get_spike_and_slab_inclusion(scalar), inclusion)
  expect_identical(attr(scalar, "components"), c("alternative", "null"))
  law <- parameter_prior_density(fit, selection)
  expect_equal(law$points$x, 0)
  expect_equal(law$points$p, .75)
  expect_equal(exp(prior_density_ordinate(law, 2)$log_density), .125)

  conditional <- parameter_mixed_posterior(fit, selection, conditional = TRUE)
  conditional_law <- posterior_metadata(conditional, "prior_density")
  expect_equal(nrow(conditional_law$points), 0L)
  expect_equal(exp(prior_density_ordinate(conditional_law, 2)$log_density), .5)
  expect_equal(posterior_metadata(conditional, "support")$bounds, c(1, 3))
})

test_that("mixture members and labels remain attached to the selected SD marginal", {

  mixture <- prior_mixture(
    list(prior("point", list(.5), prior_weights = 2),
         prior("uniform", list(1, 3), prior_weights = 3)),
    components = c("fixed", "estimated")
  )
  fit <- .declared_factor_sd_fit(mixture, "treatment")
  selection <- parameter_catalog_resolve(parameter_catalog(fit), "(mu) sd(f[c])")
  scalar <- parameter_declared_prior(fit, selection)
  expect_true(is.prior.mixture(scalar))
  expect_false(.bt_prior_is_factor_family(scalar))
  expect_identical(attr(scalar, "components"), c("fixed", "estimated"))
  expect_equal(attr(scalar, "prior_weights"), c(2, 3))
  law <- parameter_prior_density(fit, selection)
  expect_equal(law$points$x, .5)
  expect_equal(law$points$p, .4)
  expect_equal(exp(prior_density_ordinate(law, 2)$log_density), .3)
})

test_that("one-column ordered and point-vector SDs keep their scalar laws", {

  data <- data.frame(f = ordered(rep(c("low", "high"), 4), levels = c("low", "high")),
                     id = factor(rep(1:4, each = 2L)))
  total <- prior("uniform", list(1, 3))
  for(ordered in c(TRUE, FALSE)){
    if(!ordered) data$f <- factor(data$f, ordered = FALSE)
    sd <- if(ordered) prior_ordered(total, allocation = 1) else prior("mpoint", list(.5, 1))
    result <- JAGS_formula(~ 1 + (0 + f || id), "mu", data,
      list(intercept = prior("normal", list(0, 1))),
      prior_random = prior_random(id = random_block(sd = sd)))
    draws <- .generate_prior_sample_matrix(result$prior_list, 12, seed = 4)
    fit <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(draws)), result$prior_list,
      formula_design = list(mu = result$formula_design))
    catalog <- parameter_catalog(fit)
    label <- if(ordered) "f" else "f[high]"
    sd <- parameter_catalog_resolve(catalog, paste0("(mu) sd(", label, ")"))
    variance <- parameter_catalog_resolve(catalog, paste0("(mu) var(", label, ")"))
    prior_sd <- parameter_declared_prior(fit, sd)
    law <- parameter_prior_density(fit, variance)
    if(ordered){
      expect_identical(prior_sd, total)
      expect_equal(exp(prior_density_ordinate(parameter_prior_density(fit, sd), 2)$log_density), .5)
      expect_equal(exp(prior_density_ordinate(law, 4)$log_density), .125)
    }else{
      expect_true(is.prior.point(prior_sd))
      expect_false(is.prior.vector(prior_sd))
      expect_equal(prior_sd$parameters$location, .5)
      expect_equal(law$points, data.frame(x = .25, p = 1))
    }
  }

  # The SD is the total node and has the law of the total in every fit. A
  # 'multiply_by' attribute of the ordered prior multiplies the block's
  # effective SD and the design records it; parameter_declared_prior() then
  # returns the total with it, for the SD and as the source of the variance.
  # A fit without a recorded multiplier (a design saved by BayesTools 0.5.0
  # without the record, which ignored an attribute of the total, or a design
  # recording none) returns the total without it. An attribute of the total,
  # a part of the ordered prior, is refused when the formula is compiled.
  data$f <- ordered(data$f, levels = c("low", "high"))
  compile <- function(sd){
    JAGS_formula(~ 1 + (0 + f || id), "mu", data,
      list(intercept = prior("normal", list(0, 1))),
      prior_random = prior_random(id = random_block(sd = sd)))
  }
  check <- function(fit, multiply_by, info){
    catalog <- parameter_catalog(fit, apply_modifiers = FALSE)
    sd <- parameter_catalog_resolve(catalog, "(mu) sd(f)")
    variance <- parameter_catalog_resolve(catalog, "(mu) var(f)")
    expected <- total
    attr(expected, "multiply_by") <- multiply_by
    expect_identical(parameter_declared_prior(fit, sd), expected, info = info)
    expect_identical(parameter_declared_prior(fit, variance, source = TRUE), expected, info = info)
    expect_lt(abs(exp(prior_density_ordinate(parameter_prior_density(fit, sd), 2)$log_density) - .5), 1e-12,
      label = info)
    expect_lt(abs(exp(prior_density_ordinate(parameter_prior_density(fit, variance), 4)$log_density) - .125), 1e-12,
      label = info)
  }
  for(by in list(3, "k")){
    marked_total <- total
    attr(marked_total, "multiply_by") <- by
    expect_error(compile(prior_ordered(marked_total, allocation = 1)), class = "BayesTools_random_effects_multiply_by")
    # no recorded multiplier, the attribute on the total as 0.5.0 saved it
    plain <- compile(prior_ordered(total, allocation = 1))
    owner <- names(plain$prior_list)[vapply(plain$prior_list, is.prior.ordered, logical(1))]
    expect_length(owner, 1L)
    attr(plain$prior_list[[owner]]$total, "multiply_by") <- by
    for(record in c(FALSE, TRUE)){
      check(.declared_multiplier_fit(plain, record), NULL, paste(by, "unrecorded", record))
    }
    # the recorded multiplier of the ordered prior
    marked <- prior_ordered(total, allocation = 1)
    attr(marked, "multiply_by") <- by
    result <- compile(marked)
    expect_identical(result$formula_design$random_effects[[1L]]$sd_multiply_by, list(by))
    check(.declared_multiplier_fit(result), by, paste(by, "recorded"))
  }
})

test_that("scalar SD marginals match the constructor and the fitted coordinate law", {

  simple <- prior("uniform", list(1, 3))
  spike <- prior_spike_and_slab(simple, prior("beta", list(1, 3)))
  mixture <- prior_mixture(list(prior("point", list(.5), prior_weights = 2), simple),
    components = c("fixed", "estimated"))
  for(contrast in c("treatment", "independent")){
    for(expected in list(simple, spike, mixture)){
      fit <- .declared_factor_sd_fit(expected, contrast)
      selection <- parameter_catalog_resolve(parameter_catalog(fit), "(mu) sd(f[b])")
      key <- selection$quantities$extraction_key[[1L]]
      scalar <- parameter_declared_prior(fit, selection)
      # The fitted prior additionally identifies its formula and random block.
      # The marginal must retain all distribution and mixture attributes.
      for(field in c("parameter", "random_sd", "random_factor", "random_grouping_factor",
                     "random_name", "random_structure")) attr(scalar, field) <- NULL
      expect_identical(scalar, expected)
      coordinate <- .bt_parameter_prior_density_coordinates(fit, selection$quantities,
        list(type = "coordinate", dependencies = key$source_parameter), n_grid = 512L,
        tail_prob = 1e-6)
      marginal <- parameter_prior_density(fit, selection, n_grid = 512L, tail_prob = 1e-6)
      expect_equal(marginal$points, coordinate$points)
      expect_equal(prior_density_ordinate(marginal, 2)$log_density,
        prior_density_ordinate(coordinate, 2)$log_density)
    }
  }
})

test_that("a two-column LKJ correlation exposes the prior of its fitted primitive", {

  data <- data.frame(x = c(1, 3, 4, 5, 1, 2), id = factor(rep(1:3, each = 2)))
  result <- JAGS_formula(~ 1 + x + us(1 + x | id), "mu", data,
    list(intercept = prior("normal", list(0, 1)), x = prior("normal", list(0, 1))),
    prior_random = prior_random(id = random_block(sd = prior("gamma", list(2, 1)),
      cor = prior_lkj(eta = 2))), formula_scale = TRUE)
  term <- result$formula_design$random_effects[[1L]]
  fit <- .prior_monitor_test_fit(result, c(JAGS_to_monitor(result$prior_list),
    term$correlation$primitive_names))
  fitted <- parameter_catalog_resolve(parameter_catalog(fit, transform_scaled = FALSE),
    "(mu) cor(intercept,x)")
  original <- parameter_catalog_resolve(parameter_catalog(fit), "(mu) cor(intercept,x)")
  expect_null(parameter_declared_prior(fit, fitted))
  expect_identical(parameter_declared_prior(fit, fitted, source = TRUE), prior("beta", list(2, 2)))
  expect_null(parameter_declared_prior(fit, original, source = TRUE))
})

test_that("a centered random slope leaves the original intercept SD's declared prior intact", {

  data <- data.frame(x = rep(c(-2, 2), 4), id = factor(rep(1:4, each = 2)))
  result <- JAGS_formula(~ 1 + x + us(1 + x | id), "mu", data,
    list(intercept = prior("normal", list(0, 1)), x = prior("normal", list(0, 1))),
    prior_random = prior_random(sd = prior("gamma", list(2, 3))), formula_scale = TRUE)
  term <- result$formula_design$random_effects[[1L]]
  fit <- .prior_monitor_test_fit(result, c(JAGS_to_monitor(result$prior_list),
    term$correlation$primitive_names))
  catalog <- parameter_catalog(fit)
  intercept <- parameter_catalog_resolve(catalog, "(mu) sd(intercept)")
  slope <- parameter_catalog_resolve(catalog, "(mu) sd(x)")
  expect_identical(intercept$quantities$extraction_key[[1]]$source_scale, 1)
  expect_identical(parameter_declared_prior(fit, intercept), result$prior_list[[term$sd_parameter_names[1]]])
  expect_null(parameter_declared_prior(fit, slope))
})

.declared_ordered_sd_fixture <- function(total, omit_indicator = FALSE, omit_total = FALSE){

  data <- data.frame(f = ordered(rep(c("low", "high"), 4), levels = c("low", "high")),
                     id = factor(rep(1:4, each = 2)))
  result <- JAGS_formula(~ 1 + (0 + f || id), "mu", data,
    list(intercept = prior("normal", list(0, 1))),
    prior_random = prior_random(id = random_block(sd = prior_ordered(total, allocation = 1))))
  draws <- .generate_prior_sample_matrix(result$prior_list, 400, seed = 5)
  owner <- result$formula_design$random_effects[[1L]]$sd_parameter_names
  indicator <- paste0(prior_ordered_total_name(owner), "_indicator")
  if(omit_indicator) draws <- draws[, setdiff(colnames(draws), indicator), drop = FALSE]
  if(omit_total) draws <- draws[, setdiff(colnames(draws), prior_ordered_total_name(owner)), drop = FALSE]
  fit <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(draws)), result$prior_list,
    formula_design = list(mu = result$formula_design))
  list(fit = fit, draws = draws, owner = owner, indicator = indicator)
}

test_that("single-increment ordered SDs and variances use their total's point states", {

  totals <- list(
    spike = prior_spike_and_slab(prior("uniform", list(1, 3)), prior("beta", list(1, 3))),
    mixture = prior_mixture(list(prior("point", list(.5), prior_weights = 2),
      prior("uniform", list(1, 3)), prior("uniform", list(3, 5), prior_weights = 3)),
      is_null = c(TRUE, FALSE, FALSE)),
    fixed = prior("point", list(.5))
  )
  for(kind in names(totals)){
    fixture <- .declared_ordered_sd_fixture(totals[[kind]])
    fit <- fixture$fit
    draws <- fixture$draws
    owner <- fixture$owner
    indicator <- fixture$indicator
    active <- switch(kind, spike = draws[, indicator] == 1, mixture = draws[, indicator] != 1,
      fixed = rep(FALSE, nrow(draws)))
    atom <- if(kind == "spike") 0 else .5
    prior_atom_mass <- switch(kind, spike = .75, mixture = 2/6, fixed = 1)
    for(power in 1:2){
      label <- c("(mu) sd(f)", "(mu) var(f)")[power]
      selection <- parameter_catalog_resolve(parameter_catalog(fit), label)
      states <- parameter_gate_states(fit, selection)
      expect_true(states$known)
      expect_equal(states$atom, ifelse(active, NA_real_, atom^power))
      expect_equal(states$prior_atoms, data.frame(x = atom^power, mass = prior_atom_mass))
      law <- parameter_prior_density(fit, selection)
      expect_equal(law$points, data.frame(x = atom^power, p = prior_atom_mass))
      mixed <- parameter_mixed_posterior(fit, selection)
      atoms <- posterior_metadata(mixed, "atoms")
      expect_equal(as.numeric(atoms$locations), atom^power)
      expect_equal(atoms$mass, mean(!active))
      if(kind == "fixed"){
        expect_error(parameter_mixed_posterior(fit, selection, conditional = TRUE), "fixed")
        next
      }
      conditional <- parameter_mixed_posterior(fit, selection, conditional = TRUE)
      expect_equal(as.numeric(conditional), as.numeric(draws[active, owner])^power)
      expect_equal(posterior_metadata(conditional, "support")$bounds,
        c(1, if(kind == "mixture") 5 else 3)^power)
      conditional_law <- posterior_metadata(conditional, "prior_density")
      expect_equal(nrow(conditional_law$points), 0L)
      value <- 2^power
      height <- (if(kind == "mixture") .25 else 1) / 2
      jacobian <- power * 2^(power - 1L)
      expect_equal(exp(prior_density_ordinate(conditional_law, value)$log_density), height / jacobian)
      # (the prior and posterior mass of the region on the full ensemble)
      region <- hypothesis_BF(fit, paste(label, ">", value), conditional = FALSE, seed = 1)
      prior_prob <- switch(kind, spike = .25/2, mixture = (3 + .5)/6)
      expect_equal(unname(attr(region, "raw_log_BF")),
        stats::qlogis(mean(draws[,owner] > 2)) - stats::qlogis(prior_prob), tolerance = 1e-8)
      point <- hypothesis_BF(fit, paste(label, "=", value), seed = 1)
      expect_true(is.finite(attr(point, "raw_log_BF")))
    }
  }
})

test_that("Bernoulli ordered SD totals declare their observed discrete branch and masses", {

  binary <- prior("bernoulli", list(.3))
  slab <- prior("uniform", list(1, 3))
  mixture <- prior_mixture(list(binary, slab), is_null = c(TRUE, FALSE))
  for(total in list(binary, mixture)){
    fixture <- .declared_ordered_sd_fixture(total)
    fit <- fixture$fit
    discrete <- if(is.prior.mixture(total)) fixture$draws[, fixture$indicator] == 1 else rep(TRUE, nrow(fixture$draws))
    weights <- if(is.prior.mixture(total)) c(.35, .15) else c(.7, .3)
    for(label in c("(mu) sd(f)", "(mu) var(f)")){
      selection <- parameter_catalog_resolve(parameter_catalog(fit), label)
      states <- parameter_gate_states(fit, selection)
      expect_true(states$known)
      expect_equal(states$atom, ifelse(discrete, fixture$draws[, fixture$owner], NA_real_))
      expect_equal(states$prior_atoms, data.frame(x = c(0, 1), mass = weights))
      atoms <- posterior_metadata(parameter_mixed_posterior(fit, selection), "atoms")
      expect_equal(atoms$mass, c(mean(states$atom %in% 0), mean(states$atom %in% 1)))
      if(is.prior.mixture(total)){
        conditional <- parameter_mixed_posterior(fit, selection, conditional = TRUE)
        expect_equal(nrow(posterior_metadata(conditional, "prior_density")$points), 0L)
        expect_equal(length(conditional), sum(!discrete))
      }else{
        expect_error(parameter_mixed_posterior(fit, selection, conditional = TRUE), "no inclusion gate")
      }
    }
  }
  # The declared alternative is now the binary component.
  fit <- .declared_ordered_sd_fixture(prior_mixture(list(binary, slab), is_null = c(FALSE, TRUE)))$fit
  selection <- parameter_catalog_resolve(parameter_catalog(fit), "(mu) sd(f)")
  binary_posterior <- parameter_mixed_posterior(fit, selection, conditional = TRUE)
  expect_true(all(binary_posterior %in% 0:1))
  expect_equal(posterior_metadata(binary_posterior, "prior_density")$points, data.frame(x = 0:1, p = c(.7, .3)))
  fit <- .declared_ordered_sd_fixture(mixture, omit_indicator = TRUE)$fit
  selection <- parameter_catalog_resolve(parameter_catalog(fit), "(mu) sd(f)")
  expect_false(parameter_gate_states(fit, selection)$known)
  expect_error(parameter_mixed_posterior(fit, selection, conditional = TRUE), "not monitored")
  for(total in list(binary, mixture)){
    fit <- .declared_ordered_sd_fixture(total, omit_total = TRUE)$fit
    selection <- parameter_catalog_resolve(parameter_catalog(fit), "(mu) sd(f)")
    states <- parameter_gate_states(fit, selection)
    expect_false(states$known)
    if(is.prior.mixture(total)){
      # The indicator identifies every included row even when the excluded
      # Bernoulli branch's atom locations are unavailable.
      included <- as.matrix(coda::as.mcmc.list(fit))[, "mu__xREx__id_f_ordered_total_indicator"] == 2
      expect_identical(states$event, unname(included))
      expect_identical(states$continuous, unname(ifelse(included, TRUE, NA)))
      conditional <- parameter_mixed_posterior(fit, selection, conditional = TRUE)
      expect_equal(length(conditional), sum(included))
      expect_length(posterior_metadata(conditional, "atoms")$mass, 0)
    }else{
      expect_null(states$event)
      expect_error(parameter_mixed_posterior(fit, selection, conditional = TRUE), "no inclusion gate")
    }
  }
})

test_that("a selected factor SD uses its shared branch and that level's Bernoulli value", {

  mixture <- prior_mixture(list(prior("point", list(0)), prior("bernoulli", list(.3)),
    prior("uniform", list(1, 2))), is_null = c(TRUE, TRUE, FALSE))
  for(contrast in c("treatment", "independent")){
    fit <- .declared_factor_sd_fit(mixture, contrast)
    catalog <- parameter_catalog(fit)
    draws <- as.matrix(coda::as.mcmc.list(fit))
    for(label in c("(mu) sd(f[b])", "(mu) var(f[c])")){
      selection <- parameter_catalog_resolve(catalog, label)
      key <- selection$quantities$extraction_key[[1L]]
      component <- draws[, paste0(key$source_prior, "_indicator")]
      expected <- ifelse(component == 1, 0, ifelse(component == 2, draws[, key$source_parameter], NA_real_))
      states <- parameter_gate_states(fit, selection)
      expect_true(states$known)
      expect_equal(states$prior_atoms, data.frame(x = c(0, 1), mass = c(1.7, .3) / 3))
      expect_equal(states$atom, expected)
      expect_equal(states$continuous, component == 3)
      expect_equal(states$event, component == 3)
      mixed <- parameter_mixed_posterior(fit, selection)
      expect_equal(posterior_metadata(mixed, "atoms")$mass,
        c(mean(expected %in% 0), mean(expected %in% 1)))
      expect_equal(.posterior_components_get(mixed)$index, component)
      conditional <- parameter_mixed_posterior(fit, selection, conditional = TRUE)
      power <- if(selection$quantities$quantity == "var") 2 else 1
      expect_equal(as.numeric(conditional), draws[component == 3, key$source_parameter]^power)
      # The continuous member stays continuous at the shared endpoint.
      supplied <- draws[1:3, , drop = FALSE]
      supplied[, paste0(key$source_prior, "_indicator")] <- 1:3
      supplied[, key$source_parameter] <- c(0, 1, 1)
      expect_equal(parameter_gate_states(fit, selection, draws = supplied)$atom, c(0, 1, NA))
    }
  }
})

test_that("direct and ordered declarations have identical mixture supports and boundary Bayes factors", {

  prior <- prior_mixture(list(prior("point", list(0)), prior("uniform", list(1, 2)),
    prior("uniform", list(3, 4))), is_null = c(TRUE, FALSE, FALSE))
  data <- data.frame(f = ordered(rep(c("low", "high"), 4), levels = c("low", "high")),
                     id = factor(rep(1:4, each = 2)))
  n <- 256L
  q <- (seq_len(n) - .5) / n
  values <- as.numeric(rbind(0*q, 1+q, 3+q))
  component <- rep(1:3, n)
  for(ordered in c(FALSE, TRUE)){
    formula <- if(ordered) ~1 + (0 + f || id) else ~1 + (1 | id)
    spec <- if(ordered) prior_ordered(prior, allocation = 1) else prior
    compiled <- JAGS_formula(formula, "mu", data, list(intercept = prior("normal", list(0, 1))),
      prior_random = prior_random(id = random_block(sd = spec)))
    owner <- compiled$formula_design$random_effects[[1L]]$sd_parameter_names
    source <- if(ordered) prior_ordered_total_name(owner) else owner
    draws <- .generate_prior_sample_matrix(compiled$prior_list, length(values), seed = 13)
    draws[,owner] <- draws[,source] <- values
    draws[,paste0(source, "_indicator")] <- component
    fit <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(draws)), compiled$prior_list,
      formula_design = list(mu = compiled$formula_design))
    label <- if(ordered) "(mu) sd(f)" else "(mu) sd(intercept)"
    selection <- parameter_catalog_resolve(parameter_catalog(fit), label)
    expect_equal(parameter_gate_states(fit, selection)$event, component > 1)
    for(cond in c(FALSE, TRUE)){
      mixed <- parameter_mixed_posterior(fit, selection, conditional = cond)
      branches <- .posterior_components_get(mixed)
      expect_equal(branches$index, if(cond) component[component > 1] else component)
      expect_equal(lapply(branches$supports, `[[`, "bounds"), list(c(0, 0), c(1, 2), c(3, 4)))
      bf <- hypothesis_BF(fit, paste(label, "= 1.001"), conditional = cond, density_method = "KDE", seed = 13)
      expect_equal(exp(unname(attr(bf, "raw_log_BF"))), 1, tolerance = .01)
    }
  }
})

test_that("raw coordinate and factor-cell gates distinguish discrete and continuous branches", {

  for(factor in c(FALSE, TRUE)){
    member <- if(factor) function(distribution, parameters) {
      prior_factor(distribution, parameters, contrast = "independent")
    } else prior
    mix <- prior_mixture(list(member("point", list(0)), member("bernoulli", list(.3)),
      member("uniform", list(1, 2))), is_null = c(TRUE, TRUE, FALSE))
    if(factor) mix <- prior_factor_levels(mix, c("a", "b", "c"))
    draws <- .generate_prior_sample_matrix(list(theta = mix), 100, seed = 5)
    fit <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(draws)), list(theta = mix))
    selected <- parameter_catalog_resolve(parameter_catalog(fit), if(factor) "theta[b]" else "theta")
    coordinate <- if(factor) "theta[2]" else "theta"
    state <- parameter_gate_states(fit, selected)
    branch <- draws[, "theta_indicator"]
    expect_equal(state$atom, ifelse(branch == 1, 0, ifelse(branch == 2, draws[,coordinate], NA_real_)))
    expect_equal(state$event, branch == 3)
    expect_equal(state$prior_atoms, data.frame(x = c(0,1), mass = c(1.7,.3)/3))
    partial <- parameter_gate_states(fit, selected, draws = draws[, "theta_indicator", drop = FALSE])
    expect_false(partial$known)
    expect_equal(partial$continuous, ifelse(branch == 2, NA, branch == 3))
    expect_equal(partial$event, branch == 3)
    conditional <- parameter_mixed_posterior(fit, selected, conditional = TRUE)
    expect_equal(as.numeric(conditional), unname(draws[branch == 3, coordinate]))
  }
})

test_that("conditioning respects Bernoulli, continuous and point alternative labels", {

  members <- list(prior("point", list(.4)), prior("bernoulli", list(.25)),
                  prior("uniform", list(1, 2), prior_weights = 3))
  for(point_alt in c(FALSE, TRUE)){
    flags <- c(!point_alt, point_alt, point_alt)
    prior <- prior_mixture(members, is_null = flags)
    fit <- .declared_factor_sd_fit(prior, "treatment")
    selected <- parameter_catalog_resolve(parameter_catalog(fit), "(mu) var(f[b])")
    key <- selected$quantities$extraction_key[[1L]]
    draws <- as.matrix(coda::as.mcmc.list(fit))
    branch <- draws[, paste0(key$source_prior, "_indicator")]
    included <- !flags[branch]
    expect_equal(parameter_gate_states(fit, selected)$event, included)
    mixed <- parameter_mixed_posterior(fit, selected, conditional = TRUE)
    expect_equal(as.numeric(mixed), draws[included, key$source_parameter]^2)
    density <- posterior_metadata(mixed, "prior_density")
    atoms <- posterior_metadata(mixed, "atoms")
    if(point_alt){
      expect_equal(density$points, data.frame(x = .4^2, p = 1))
      expect_equal(as.numeric(atoms$locations), .4^2)
      expect_equal(atoms$mass, 1)
    }else{
      expect_equal(density$points, data.frame(x = 0:1, p = c(.75, .25)/4))
      expect_equal(as.numeric(atoms$locations), 0:1)
      expect_equal(atoms$mass, vapply(0:1, function(point){
        mean(branch[included] == 2 & draws[included, key$source_parameter] == point)
      }, numeric(1)))
      region <- hypothesis_BF(fit, "(mu) var(f[b]) > .5", conditional = TRUE, seed = 1)
      expected <- stats::qlogis(mean(as.numeric(mixed) > .5)) - stats::qlogis((.25 + 3)/4)
      expect_equal(unname(attr(region, "raw_log_BF")), expected, tolerance = 1e-8)
    }
  }
})

test_that("continuous ordered mixtures retain component metadata independently of gate states", {

  members <- list(prior("uniform", list(1, 2)), prior("uniform", list(3, 4)))
  for(omit in c(FALSE, TRUE)){
    fit <- .declared_ordered_sd_fixture(prior_mixture(members, components = c("a", "b")),
      omit_indicator = omit)$fit
    selected <- parameter_catalog_resolve(parameter_catalog(fit), "(mu) sd(f)")
    expect_null(parameter_gate_states(fit, selected))
    posterior <- parameter_mixed_posterior(fit, selected)
    expect_length(posterior_metadata(posterior, "atoms")$mass, 0)
    if(!omit) expect_length(.posterior_components_get(posterior)$supports, 2)

    fit <- .declared_ordered_sd_fixture(prior_mixture(members, is_null = c(TRUE, FALSE)),
      omit_indicator = omit)$fit
    selected <- parameter_catalog_resolve(parameter_catalog(fit), "(mu) sd(f)")
    states <- parameter_gate_states(fit, selected)
    expect_true(states$known)
    expect_true(all(states$continuous))
    if(omit){
      expect_null(states$event)
      expect_error(parameter_mixed_posterior(fit, selected, conditional = TRUE), "component indicator")
    }else{
      conditional <- parameter_mixed_posterior(fit, selected, conditional = TRUE)
      expect_equal(posterior_metadata(conditional, "support")$bounds, c(3, 4))
    }
  }
})

test_that("supplied draws can provide an ordered SD's unmonitored indicator and total", {

  mix <- prior_mixture(list(prior("bernoulli", list(.3)), prior("uniform", list(1, 3))),
    is_null = c(TRUE, FALSE))
  fixture <- .declared_ordered_sd_fixture(mix, omit_indicator = TRUE, omit_total = TRUE)
  selected <- parameter_catalog_resolve(parameter_catalog(fixture$fit), "(mu) var(f)")
  columns <- c(fixture$indicator, prior_ordered_total_name(fixture$owner))
  supplied <- matrix(c(2, 1, 1, 2, 1, 0, 1, 2), 4, dimnames = list(NULL, columns))
  read_states <- function(draws = NULL) parameter_gate_states(fixture$fit, selected, draws)
  expect_false(read_states()$known)
  full <- read_states(supplied)
  expect_true(full$known)
  expect_equal(full$atom, c(NA, 0, 1, NA))
  expect_identical(full$event, c(TRUE, FALSE, FALSE, TRUE))
  expect_identical(read_states(supplied[3L, ])$atom, 1)
  gate <- read_states(supplied[, 1L, drop = FALSE])
  expect_identical(gate$event, full$event)
  expect_identical(gate$continuous, c(TRUE, NA, NA, TRUE))
  expect_false(gate$known)
  # Supplying values alone cannot identify the branch at the shared endpoint.
  values <- read_states(supplied[, 2L, drop = FALSE])
  expect_false(values$known)
  expect_null(values$event)
  expect_true(all(is.na(values$continuous)))
})

test_that("prior gate atoms require every positive-mass point location", {

  expr <- prior("point", list(expression(a)))
  indicator <- c(1, 2, 3, 3)
  for(last in list(prior("uniform", list(1, 2)), prior("bernoulli", list(.3)))){
    bernoulli <- is.prior.discrete(last)
    values <- if(bernoulli) c(0, .5, 0, 1) else c(0, .5, 1.2, 1.5)
    draws <- cbind(theta = values, theta_indicator = indicator)
    mix <- prior_mixture(list(prior("point", list(0)), expr, last), is_null = c(TRUE, TRUE, FALSE))
    fit <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(draws)), list(theta = mix))
    selection <- parameter_catalog_resolve(parameter_catalog(fit), "theta")
    states <- parameter_gate_states(fit, selection)
    expect_null(states$prior_atoms)
    expect_equal(states$atom, if(bernoulli) c(0, NA, 0, 1) else c(0, NA, NA, NA))
    expect_equal(states$continuous, c(FALSE, NA, !bernoulli, !bernoulli))
    expect_equal(states$event, indicator == 3)
  }

  # A Bernoulli value can be decoded when its probability is JAGS-only.
  mix <- prior_mixture(list(prior("point", list(0)), prior("bernoulli", list(expression(p)))),
    is_null = c(TRUE, FALSE))
  draws <- cbind(theta = c(0, 1), theta_indicator = c(1, 2))
  fit <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(draws)), list(theta = mix))
  selection <- parameter_catalog_resolve(parameter_catalog(fit), "theta")
  states <- parameter_gate_states(fit, selection)
  expect_null(states$prior_atoms)
  expect_equal(states$atom, c(0, 1))

  # A never-included expression-point slab contributes exactly zero mass.
  spike <- prior_spike_and_slab(expr, prior("point", list(0)))
  draws <- cbind(theta = c(0, 0), theta_indicator = c(0, 0))
  fit <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(draws)), list(theta = spike))
  selection <- parameter_catalog_resolve(parameter_catalog(fit), "theta")
  expect_identical(parameter_gate_states(fit, selection)$prior_atoms, data.frame(x = 0, mass = 1))

  # The two numeric branches account for the entire model prior, including
  # the Bernoulli branch's contribution to the point at zero.
  zero <- .set_prior_model_weight(expr, 0)
  mix <- prior_mixture(list(prior("point", list(0)), zero, prior("bernoulli", list(.3))),
    is_null = c(TRUE, TRUE, FALSE))
  draws <- cbind(theta = c(0, 0, 1), theta_indicator = c(1, 3, 3))
  fit <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(draws)), list(theta = mix))
  selection <- parameter_catalog_resolve(parameter_catalog(fit), "theta")
  expect_equal(parameter_gate_states(fit, selection)$prior_atoms, data.frame(x = c(0, 1), mass = c(.85, .15)))
})

test_that("expression-valued inclusion weights leave monitored spike and slab states available", {

  a <- prior("uniform", list(1, 2))
  raw <- cbind(theta = c(0, 1, 0, 0), theta_indicator = c(0, 1, 1, 0),
    theta_variable = c(1, 1, 0, 1), a = c(1.1, 1.4, 1.7, 1.9))
  for(dependent in c(FALSE, TRUE)){
    shape <- if(dependent) expression(exp(theta_variable)) else expression(a)
    mix <- prior_spike_and_slab(prior("bernoulli", list(.3)), prior("beta", list(shape, 1)))
    inits <- JAGS_get_inits(list(theta = mix, a = a), chains = 1, seed = 1)[[1L]]
    expect_false("theta_inclusion" %in% names(inits))
    expect_true(all(c("a", "theta_variable") %in% names(inits)))
    fit <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(raw)), list(theta = mix, a = a))
    selection <- parameter_catalog_resolve(parameter_catalog(fit), "theta")
    gates <- parameter_gate_states(fit, selection)
    expect_null(gates$prior_atoms)
    expect_true(gates$known)
    expect_equal(gates$atom, raw[, "theta"])
    expect_identical(gates$event, raw[, "theta_indicator"] == 1)
    mixed <- parameter_mixed_posterior(fit, selection)
    expect_null(posterior_metadata(mixed, "prior_density"))
    expect_equal(posterior_metadata(mixed, "atoms")$mass, c(.75, .25))
    conditional <- parameter_mixed_posterior(fit, selection, conditional = TRUE)
    expect_equal(as.numeric(conditional), c(1, 0))
    expect_equal(posterior_metadata(conditional, "atoms")$mass, c(.5, .5))
    law <- posterior_metadata(conditional, "prior_density")
    if(dependent){
      expect_null(law)
      expect_null(posterior_metadata(conditional, "support"))
    }else{
      expect_equal(law$points, data.frame(x = 0:1, p = c(.7, .3)))
    }
  }
})

test_that("positive-weight restrictions retain the ordered owner and factor design", {

  for(single in c(FALSE, TRUE)){
    members <- list(.set_prior_model_weight(prior("point", list(.5)), 0),
      prior("bernoulli", list(.3), prior_weights = 3))
    if(!single) members <- c(members, list(prior("point", list(0))))
    mix <- prior_mixture(members, is_null = seq_along(members) != 2L)
    for(ordered in c(FALSE, TRUE)){
      fit <- if(ordered) .declared_ordered_sd_fixture(mix)$fit else .declared_factor_sd_fit(mix, "treatment")
      selection <- parameter_catalog_resolve(parameter_catalog(fit), if(ordered) "(mu) var(f)" else "(mu) var(f[c])")
      q <- selection$quantities
      plan <- .bt_parameter_gate_plan(fit, q)
      original <- attr(fit, "prior_list")[[plan$owner]]
      restricted <- .bt_parameter_point_conditioned_fit(fit, plan, q$canonical_name)
      owner <- attr(restricted, "prior_list")[[plan$owner]]
      if(ordered){
        expect_true(is.prior.ordered(owner))
        expect_equal(.bt_ordered_spec(plan$owner, owner)$coefficient_names,
          .bt_ordered_spec(plan$owner, original)$coefficient_names)
      }else{
        expect_true(is.prior.factor(owner))
        expect_identical(attr(owner, "factor_design"), attr(original, "factor_design"))
      }
      masses <- if(single) c(.7, .3) else c(.775, .225)
      expect_equal(parameter_gate_states(fit, selection)$prior_atoms, data.frame(x = 0:1, mass = masses))
      law <- posterior_metadata(parameter_mixed_posterior(fit, selection, conditional = TRUE), "prior_density")
      expect_equal(law$points, data.frame(x = 0:1, p = c(.7, .3)))
    }
  }
})

test_that("an allocation scaled by a fixed coefficient with multiply_by has the laws of the raw coefficient", {

  # 'multiply_by' scales the coefficient's term of the linear predictor; the
  # allocation reads the raw node mu_x, so its common SD is Gamma(2, 2) and a
  # component SD is that times sqrt(2 w), w ~ Beta(2, 1). The block applies no
  # multiplier of the external source and records none, so the fit has these
  # laws and the declared prior of the common SD has no attribute, also with a
  # design saved without the record (BayesTools 0.5.0).
  set.seed(1)
  data <- data.frame(x = stats::rnorm(12), g = factor(rep(1:4, each = 3L)))
  slope <- prior("gamma", list(2, 2))
  attr(slope, "multiply_by") <- 3
  result <- JAGS_formula(~ 1 + x + diag(1 + x | g), "mu", data,
    list(intercept = prior("normal", list(0, 1)), x = slope),
    prior_random = prior_random(random_variance_allocation(
      name = "gc", terms = "g", target = "sd_component", scale = "mean_variance",
      sd_source = random_sd_source("mu_x"), weights = prior("dirichlet", list(alpha = c(1, 2))))))
  expect_match(result$formula_syntax, "3 * mu_x * mu_data_x[i]", fixed = TRUE)
  expect_match(result$formula_syntax, "mu_x * sqrt(", fixed = TRUE)
  expect_false(grepl("3 * mu_x * sqrt(", result$formula_syntax, fixed = TRUE))
  expect_false(grepl("_xRE_STDx\\[[0-9]+\\] = [^\n]+ \\* ", result$formula_syntax))
  expect_identical(result$formula_design$random_effects[[1L]]$sd_multiply_by, list(NULL, NULL))
  expect_identical(attr(result$prior_list$mu_x, "multiply_by", exact = TRUE), 3)

  reference <- stats::integrate(function(w){
    m <- sqrt(2 * w)
    stats::dbeta(w, 2, 1) * stats::dgamma(.5 / m, 2, 2) / m
  }, 0, 1, rel.tol = 1e-12)$value
  for(record in c(TRUE, FALSE)){
    fit <- .declared_multiplier_fit(result, record)
    catalog <- parameter_catalog(fit, apply_modifiers = FALSE)
    ordinate <- function(name, value){
      law <- parameter_prior_density(fit, parameter_catalog_resolve(catalog, name))
      prior_density_ordinate(law, value)$log_density
    }
    expect_lt(abs(ordinate("(mu) gc: sd_common", .5) - stats::dgamma(.5, 2, 2, log = TRUE)), 1e-12, label = record)
    expect_lt(abs(ordinate("(mu) sd(x)", .5) - log(reference)), 1e-8, label = record)
    declared <- parameter_declared_prior(fit, parameter_catalog_resolve(catalog, "(mu) gc: sd_common"))
    expect_identical(declared, .bt_prior_without_multiply_by(result$prior_list$mu_x), info = record)
  }
})

test_that("a random-intercept SD has the law of its prior with or without an applied multiply_by", {

  # The SD parameter of a random intercept has the law of its prior in every
  # fit, and its variance v = sd^2 the density f(sqrt(v)) / (2 sqrt(v)). A
  # 'multiply_by' attribute of the prior multiplies the block's effective SD
  # and the design records it; parameter_declared_prior() then returns the
  # prior with it. A fit without a recorded multiplier (a design saved by
  # BayesTools 0.5.0 without the record, which ignored the attribute, or a
  # design recording none) returns the prior without it.
  data <- data.frame(d = factor(rep(1:4, each = 3L)))
  scale <- prior("gamma", list(2, 2))
  compile <- function(sd){
    JAGS_formula(~ 1 + (1 | d), "mu", data,
      list(intercept = prior("normal", list(0, 1))), prior_random = prior_random(sd = sd))
  }
  owner_of <- function(result){
    owner <- names(result$prior_list)[vapply(result$prior_list, function(prior){
      is.prior(prior) && identical(prior$distribution, "gamma")
    }, logical(1))]
    expect_length(owner, 1L)
    owner
  }
  check <- function(fit, owner, multiply_by, info){
    catalog <- parameter_catalog(fit, apply_modifiers = FALSE)
    sd <- parameter_catalog_resolve(catalog, "(mu) sd(intercept)")
    variance <- parameter_catalog_resolve(catalog, "(mu) var(intercept)")
    for(selection in list(sd, variance)){
      declared <- parameter_declared_prior(fit, selection, source = TRUE)
      expect_identical(attr(declared, "multiply_by", exact = TRUE), multiply_by, info = info)
      expect_identical(.bt_prior_without_multiply_by(declared),
        .bt_prior_without_multiply_by(attr(fit, "prior_list")[[owner]]), info = info)
    }
    law <- parameter_prior_density(fit, sd)
    for(value in c(.3, .5, 1)){
      expect_lt(abs(prior_density_ordinate(law, value)$log_density - stats::dgamma(value, 2, 2, log = TRUE)), 1e-12,
        label = info)
    }
    law <- parameter_prior_density(fit, variance)
    for(value in c(.09, .25, 1)){
      reference <- stats::dgamma(sqrt(value), 2, 2, log = TRUE) - log(2 * sqrt(value))
      expect_lt(abs(prior_density_ordinate(law, value)$log_density - reference), 1e-12, label = info)
    }
  }
  for(by in list(3, "k")){
    # no recorded multiplier, the attribute on the prior as 0.5.0 saved it
    plain <- compile(scale)
    owner <- owner_of(plain)
    attr(plain$prior_list[[owner]], "multiply_by") <- by
    for(record in c(FALSE, TRUE)){
      check(.declared_multiplier_fit(plain, record), owner, NULL, paste(by, "unrecorded", record))
    }
    # the recorded multiplier of the prior
    marked <- scale
    attr(marked, "multiply_by") <- by
    result <- compile(marked)
    expect_identical(result$formula_design$random_effects[[1L]]$sd_multiply_by, list(by))
    expect_match(result$formula_syntax, paste0("_xRE_STDx[1] = ", by, " * ", owner_of(result)), fixed = TRUE)
    check(.declared_multiplier_fit(result), owner_of(result), by, paste(by, "recorded"))
  }
})
