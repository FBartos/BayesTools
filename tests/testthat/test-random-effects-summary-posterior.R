skip_if_not_test_profile("unit")

test_that("homogeneous diagonal random effects have a shared SD label", {

  compiled <- JAGS_formula(
    ~ 1 + diag(1 + x | study, hom = TRUE), "mu",
    data.frame(study = factor(c("a", "a", "b", "b")), x = 1:4),
    prior_list = list(intercept = prior("normal", list(0, 1))),
    prior_random = prior_random(sd = prior("gamma", list(2, 2)))
  )
  term <- compiled$formula_design$random_effects[[1L]]
  expect_identical(
    BayesTools:::.bt_random_effect_summary_sd_components(
      term, unique(term$sd_parameter_names)
    ),
    "shared"
  )
})

.random_effects_mean_variance_allocation_fit <- function(alpha = c(2, 3),
                                                          scale = "mean_variance",
                                                          sd = prior("gamma", list(2, 2))){

  data <- data.frame(
    study = factor(c("s1", "s1", "s2", "s2")),
    x = c(-1, 0, 1, 2)
  )
  formula_result <- JAGS_formula(
    formula = ~ 1 + random(1 + x | study, name = "study", covariance = "diag"),
    parameter = "mu",
    data = data,
    prior_list = list(intercept = prior("normal", list(0, 1))),
    prior_random = prior_random(
      allocation = random_variance_allocation(name = "allocation",
        terms = "study",
        target = "sd_component",
        scale = scale,
        sd = sd,
        weights = prior("dirichlet", list(alpha = alpha))
      )
    )
  )
  allocation <- formula_result$formula_design$random_effects[[1]]$sd_binding$allocations[[1]]
  samples <- matrix(
    c(
      2, 0.25, 0.75,
      2, 0.75, 0.25
    ),
    nrow = 2,
    byrow = TRUE,
    dimnames = list(
      NULL,
      c(
        allocation$source_node,
        paste0(allocation$weight_name, "[1]"),
        paste0(allocation$weight_name, "[2]")
      )
    )
  )
  fit <- structure(
    list(mcmc = coda::mcmc.list(coda::mcmc(samples)), sample = nrow(samples)),
    class = "BayesTools_fit"
  )
  attr(fit, "prior_list") <- formula_result$prior_list
  attr(fit, "formula_design") <- list(mu = formula_result$formula_design)

  attach_test_parameter_map(fit)
}

.random_effects_total_variance_allocation_fit <- function(alpha = c(2, 3)){

  data <- data.frame(
    study = factor(c("s1", "s1", "s2", "s2")),
    drug = factor(c("a", "b", "a", "b"))
  )
  formula_result <- JAGS_formula(
    formula = ~ 1 +
      random(1 | study, name = "study", covariance = "diag") +
      random(1 | drug, name = "drug", covariance = "diag"),
    parameter = "mu",
    data = data,
    prior_list = list(intercept = prior("normal", list(0, 1))),
    prior_random = prior_random(
      allocation = random_variance_allocation(name = "allocation",
        terms = c("study", "drug"),
        sd = prior("gamma", list(2, 2)),
        weights = prior("dirichlet", list(alpha = alpha))
      )
    )
  )
  allocation <- formula_result$formula_design$random_allocations[[1]]
  samples <- matrix(
    c(
      2, 0.25, 0.75,
      2, 0.75, 0.25
    ),
    nrow = 2,
    byrow = TRUE,
    dimnames = list(
      NULL,
      c(
        allocation$source_node,
        paste0(allocation$weight_name, "[1]"),
        paste0(allocation$weight_name, "[2]")
      )
    )
  )
  fit <- structure(
    list(mcmc = coda::mcmc.list(coda::mcmc(samples)), sample = nrow(samples)),
    class = "BayesTools_fit"
  )
  attr(fit, "prior_list") <- formula_result$prior_list
  attr(fit, "formula_design") <- list(mu = formula_result$formula_design)

  attach_test_parameter_map(fit)
}

test_that("unfiltered share posteriors retain available allocations and record individual refusals", {

  data <- data.frame(x = rep(1:3, 4), z = rep(c(-1, 1), 6),
                     study = factor(rep(1:4, each = 3)), site = factor(rep(1:2, each = 6)))
  for(opaque in c(TRUE, FALSE)){
    result <- JAGS_formula(~ 1 + diag(1 + z | site) + diag(1 + x | study), "mu", data,
      list(intercept = prior("normal", list(0, 1))),
      prior_random = prior_random(allocation = list(
        random_variance_allocation("other", terms = "site", target = "sd_component", scale = "mean_variance",
          sd_source = if(opaque) random_sd_source("sigma_ext", shape = "row"),
          sd = if(!opaque) prior_spike_and_slab(prior("gamma", list(2, 1)))),
        random_variance_allocation("good", terms = "study", target = "sd_component", scale = "mean_variance",
          sd = prior_spike_and_slab(prior("gamma", list(2, 1)))) )))
    draws <- .generate_prior_sample_matrix(result$prior_list, 60, seed = 13)
    allocations <- result$formula_design$random_allocations
    if(opaque){
      draws <- cbind(draws, matrix(.5, nrow(draws), nrow(data),
        dimnames = list(NULL, paste0("sigma_ext[", seq_len(nrow(data)), "]"))))
      refusal <- "BayesTools_variance_share_unavailable"
    }else{
      source <- allocations$other$source$name
      draws[, c(source, paste0(source, "_indicator"))] <- 0
      refusal <- "BayesTools_no_defined_posterior_draws"
    }
    fit <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(draws)), result$prior_list,
      formula_design = list(mu = result$formula_design))
    all <- random_effects_summary_posterior(fit)
    expect_identical(all, random_effects_summary_posterior(fit, summary = "var_prop"))
    good <- random_effects_summary_posterior(fit, allocation = "good")
    omitted <- attr(all, "omitted_quantities", exact = TRUE)
    expect_setequal(names(omitted), paste0("(mu) other: var_prop(", c("intercept", "z"), ")"))
    expect_true(all(vapply(omitted, inherits, logical(1), what = refusal)))
    attr(all, "omitted_quantities") <- NULL
    expect_identical(all, good)
    expect_s3_class(plot_posterior(all, names(all)[1L], prior = TRUE, plot_type = "ggplot"), "ggplot")
    expect_error(random_effects_summary_posterior(fit, allocation = "other"), class = refusal)
    expect_error(random_effects_summary_posterior(fit, component = "z"), class = refusal)
  }
  source <- allocations$good$source$name
  draws[, c(source, paste0(source, "_indicator"))] <- 0
  fit <- JAGS_with_draws(fit, coda::mcmc(draws))
  expect_error(random_effects_summary_posterior(fit), class = "BayesTools_no_defined_posterior_draws")
})

test_that("default posteriors combine coefficient shares and level-specific variance multipliers", {

  data <- expand.grid(x = c(-1, 1), level = factor(c("a", "b")), id = factor(1:3))
  result <- JAGS_formula(~ 1 + diag(1 + x | id, name = "slopes") + diag(0 + level | id, name = "cells"),
    "mu", data, list(intercept = prior("normal", list(0, 1))),
    prior_random = prior_random(cells = random_block(contrasts = c(level = "independent")),
      allocation = list(
        random_variance_allocation("coefficient", "slopes", target = "sd_component",
          scale = "mean_variance", sd = prior_spike_and_slab(prior("gamma", list(2, 1)))),
        random_variance_allocation("levels", "cells", target = "sd_component",
          scale = "mean_variance", sd = prior("gamma", list(2, 1))))))
  allocations <- result$formula_design$random_allocations
  draws <- .generate_prior_sample_matrix(result$prior_list, 8L, seed = 36)
  root <- allocations$coefficient$source$name
  draws[, root] <- draws[, paste0(root, "_indicator")] <- rep(c(0, 1), each = 4)
  build <- function(samples){
    .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(samples)), result$prior_list,
      list(mu = result$formula_design))
  }
  fit <- build(draws)
  extract <- function(fit, ...) random_effects_summary_posterior(fit, ..., n_prior_points = 64)
  split <- function(owner) paste0(allocations[[owner]]$weight_name, "[2]")
  slope <- "(mu) coefficient: var_prop(x)"
  level <- "(mu) levels: var_mult(level[b])"
  selected <- extract(fit)
  expect_length(selected, 4L)
  catalog <- parameter_catalog(fit)$quantities
  stale <- catalog[catalog$canonical_name == level, , drop = FALSE]
  stale$extraction_key[[1L]]$standard_quantity <- NULL
  expect_error(random_effects_standard_quantities(stale), "Rebuild the catalog",
    class = "BayesTools_parameter_resolution_error")
  expect_identical(attr(selected[[slope]], "random_summary"), "var_prop")
  expect_identical(attr(selected[[level]], "random_summary"), "var_mult")
  expect_equal(as.numeric(selected[[slope]]), unname(draws[draws[, root] > 0, split("coefficient")]))
  expect_equal(as.numeric(selected[[level]]), 2 * unname(draws[, split("levels")]))
  standard <- JAGS_estimates_table(fit, return_samples = TRUE)
  expect_setequal(intersect(colnames(standard), names(extract(fit, "var_prop"))), names(extract(fit, allocation = "coefficient")))
  expect_setequal(intersect(colnames(standard), names(extract(fit, "var_mult"))), names(extract(fit, allocation = "levels")))
  full <- JAGS_estimates_table(fit, random_effects_summary = "full", return_samples = TRUE)
  for(type in c("var_prop", "var_mult", "sd_mult")){
    explicit <- extract(fit, type)
    expect_length(explicit, 4L)
    expect_true(all(names(explicit) %in% colnames(full)))
    filtered <- JAGS_estimates_table(fit, keep_parameters = paste0("random_", type), return_samples = TRUE)
    expect_setequal(colnames(filtered), names(explicit))
    expect_equal(as.numeric(filtered), as.numeric(full[, colnames(filtered), drop = FALSE]))
  }
  # When no fitted draw defines the slope shares, the other block's
  # multipliers remain available in the same unfiltered request.
  draws[, root] <- draws[, paste0(root, "_indicator")] <- 0
  closed <- extract(build(draws))
  expect_identical(names(closed), names(extract(fit, allocation = "levels")))
  expect_length(attr(closed, "omitted_quantities"), 2L)
  expect_true(all(vapply(attr(closed, "omitted_quantities"), inherits, logical(1),
    what = "BayesTools_no_defined_posterior_draws")))
  expect_error(extract(build(draws), allocation = "coefficient"), class = "BayesTools_no_defined_posterior_draws")
})

test_that("within-block share priors use the declared positive-variance population", {

  label <- "(mu) allocation: var_prop(x)"
  values <- c(.03, .4, .86)
  for(scale_prior in list(prior("point", list(1e-150)), prior("gamma", list(2, 1)),
                          prior_spike_and_slab(prior("gamma", list(2, 1)),
                                              prior_inclusion = prior("point", list(.2))))){
    fit <- .random_effects_mean_variance_allocation_fit(sd = scale_prior)
    selection <- parameter_catalog_resolve(parameter_catalog(fit), label)
    law <- parameter_prior_density(fit, selection)
    expect_equal(vapply(values, function(x) prior_density_ordinate(law, x)$log_density, numeric(1)),
      stats::dbeta(values, 3, 2, log = TRUE))
    expect_equal(law$points$x, numeric())
    expect_equal(selection$quantities$support[[1]]$bounds, c(0, 1))
    # The mixture on the common scale creates no atom in a defined share.
    mixed <- parameter_mixed_posterior(fit, selection)
    expect_true(posterior_atoms_free(mixed))
  }
  for(scale_prior in list(prior("point", list(0)),
                          prior_spike_and_slab(prior("gamma", list(2, 1)),
                                              prior_inclusion = prior("point", list(0))))){
    fit <- .random_effects_mean_variance_allocation_fit(sd = scale_prior)
    selection <- parameter_catalog_resolve(parameter_catalog(fit), label)
    expect_error(parameter_prior_density(fit, selection), "zero prior probability",
                 class = "BayesTools_formula_measure_unavailable")
  }
})

test_that("an uncertified external SD preserves posterior-only share draws", {

  data <- data.frame(g = factor(rep(1:4, each = 2)), x = rep(c(-1, 2), 4))
  result <- JAGS_formula(~1 + random(1+x | g, name = "g", covariance = "diag"), "mu", data,
    list(intercept = prior("normal", list(0, 1))), prior_random = prior_random(
      random_variance_allocation(name = "split", terms = "g", target = "sd_component", scale = "mean_variance",
        sd_source = random_sd_source("tau"), weights = prior("dirichlet", list(c(2, 3)))) ))
  allocation <- result$formula_design$random_effects[[1L]]$sd_binding$allocations[[1L]]
  w <- c(.25, .4, .7, .2)
  draws <- cbind(mu_intercept = 0, tau = c(0, .5, 2, 0), 1-w, w)
  colnames(draws)[3:4] <- paste0(allocation$weight_name, "[", 1:2, "]")
  fit <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(draws)), result$prior_list,
    formula_design = list(mu = result$formula_design))
  selection <- parameter_catalog_resolve(parameter_catalog(fit), "(mu) split: var_prop(x)")
  expect_error(parameter_prior_density(fit, selection), class = "BayesTools_formula_measure_unavailable")
  states <- parameter_gate_states(fit, selection)
  expect_identical(states$defined, c(FALSE, TRUE, TRUE, FALSE))
  mixed <- parameter_mixed_posterior(fit, selection)
  expect_equal(as.numeric(mixed), w[draws[,"tau"] > 0])
  expect_equal(posterior_metadata(mixed, "omitted_undefined_draws"), 2L)
  expect_true(posterior_atoms_free(mixed))
  expect_null(posterior_metadata(mixed, "prior_density"))
  expect_error(posterior_measure_check(mixed, "prior_density"), class = "BayesTools_formula_measure_unavailable")
  expect_error(hypothesis_BF(fit, "(mu) split: var_prop(x) > 0.5", seed = 1),
    class = "BayesTools_formula_measure_unavailable")
})

test_that("within-block share laws require the local block's parent and common scale", {

  data <- data.frame(study = factor(c("s1", "s1", "s2", "s2")),
    drug = factor(c("a", "b", "a", "b")), x = c(-1, 0, 1, 2))
  for(open_probability in c(.3, 0)){
    result <- JAGS_formula(~ 1 + random(1 + x | study, name = "study", covariance = "diag") +
      random(1 | drug, name = "drug", covariance = "diag"), "mu", data,
      list(intercept = prior("normal", list(0, 1))),
      prior_random = prior_random(
        root = random_variance_allocation(name = "root", terms = c(study = "study", drug = "drug"),
          sd = prior_spike_and_slab(prior("gamma", list(2, 1))),
          inclusion = list(study = prior("point", list(open_probability)))),
        split = random_variance_allocation(name = "split", terms = "study", target = "sd_component",
          scale = "mean_variance", parent = allocation_ref("root", "study"),
          weights = prior("dirichlet", list(c(2, 3)))) ))
    root <- result$formula_design$random_allocations$root
    split <- result$formula_design$random_effects[[1L]]$sd_binding$allocations[[1L]]
    draws <- matrix(c(0, 1, 1, 2, 0, 1, 1, 1, 1, 0, 1, 1, rep(.5, 8),
      .1,.2,.3,.4,.9,.8,.7,.6), nrow = 4L)
    colnames(draws) <- c(root$source$name, paste0(root$source$name, "_indicator"),
      root$inclusion$study$indicator_name, paste0(root$weight_name, "[",1:2,"]"),
      paste0(split$weight_name, "[",1:2,"]"))
    if(open_probability == 0) draws[,root$inclusion$study$indicator_name] <- 0
    fit <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(draws)), result$prior_list,
      formula_design = list(mu = result$formula_design))
    selection <- parameter_catalog_resolve(parameter_catalog(fit), "(mu) split: var_prop(x)")
    if(open_probability == 0){
      expect_error(parameter_prior_density(fit, selection), "parent gate.*zero prior probability",
        class = "BayesTools_formula_measure_unavailable")
      expect_false(any(parameter_gate_states(fit, selection)$defined))
      expect_error(parameter_mixed_posterior(fit, selection), class = "BayesTools_no_defined_posterior_draws")
      next
    }
    gates <- parameter_gate_states(fit, selection)
    expect_identical(gates$event, c(FALSE, FALSE, TRUE, TRUE))
    expect_identical(gates$defined, gates$event)
    for(conditional in c(FALSE, TRUE)){
      post <- parameter_mixed_posterior(fit, selection, conditional = conditional)
      expect_equal(as.numeric(post), c(.7, .6))
      expect_equal(posterior_metadata(post, "omitted_undefined_draws"), if(conditional) 0L else 2L)
      law <- posterior_metadata(post, "prior_density")
      expect_equal(prior_density_ordinate(law, .41)$log_density, stats::dbeta(.41,3,2,log=TRUE))
    }
  }
})

.random_effects_gated_total_variance_allocation_fit <- function(){

  data <- data.frame(
    study = factor(c("s1", "s1", "s2", "s2")),
    drug = factor(c("a", "b", "a", "b"))
  )
  formula_result <- JAGS_formula(
    formula = ~ 1 +
      random(1 | study, name = "study", covariance = "diag") +
      random(1 | drug, name = "drug", covariance = "diag"),
    parameter = "mu",
    data = data,
    prior_list = list(intercept = prior("normal", list(0, 1))),
    prior_random = prior_random(
      allocation = random_variance_allocation(
        name = "allocation",
        terms = c(study = "study", drug = "drug"),
        sd = prior("gamma", list(2, 2)),
        weights = prior("dirichlet", list(alpha = c(2, 3))),
        inclusion = list(
          study = prior("spike", list(location = 0.5)),
          drug = prior("spike", list(location = 0.5))
        )
      )
    )
  )
  allocation <- formula_result$formula_design$random_allocations[[1L]]
  indicators <- vapply(
    allocation$inclusion,
    `[[`,
    character(1),
    "indicator_name"
  )
  samples <- cbind(
    rep(2, 4),
    c(.25, .25, .25, .25),
    c(.75, .75, .75, .75),
    c(0, 1, 0, 1),
    c(0, 0, 1, 1)
  )
  colnames(samples) <- c(
    allocation$source_node,
    paste0(allocation$weight_name, "[1]"),
    paste0(allocation$weight_name, "[2]"),
    indicators
  )
  fit <- structure(
    list(mcmc = coda::mcmc.list(coda::mcmc(samples)), sample = nrow(samples)),
    class = "BayesTools_fit"
  )
  attr(fit, "prior_list") <- formula_result$prior_list
  attr(fit, "formula_design") <- list(mu = formula_result$formula_design)

  attach_test_parameter_map(fit)
}

test_that("random-effect summary posterior extracts mean-variance multipliers", {


  fit <- .random_effects_mean_variance_allocation_fit()
  multipliers <- random_effects_summary_posterior(fit, summary = "var_mult")
  multiplier_name <- "(mu) allocation: var_mult(x)"

  expect_s3_class(multipliers, "mixed_posteriors")
  expect_true(multiplier_name %in% names(multipliers))
  expect_s3_class(multipliers[[multiplier_name]], "marginal_posterior")
  expect_equal(unname(as.numeric(multipliers[[multiplier_name]])), c(1.5, 0.5), tolerance = 1e-12)
  multiplier_selection <- parameter_catalog_resolve(
    parameter_catalog(fit),
    multiplier_name,
    namespace = "mu"
  )
  expect_identical(
    parameter_transform(fit, multiplier_selection),
    list(type = "affine", offset = 0, scale = 2)
  )
  supplied_samples <- as.matrix(coda::as.mcmc.list(fit)[[1L]])
  supplied_samples[, grep("weight\\[1\\]$", colnames(supplied_samples))] <-
    c(.1, .2)
  supplied_samples[, grep("weight\\[2\\]$", colnames(supplied_samples))] <-
    c(.9, .8)
  supplied_draws <- parameter_draws(
    fit,
    multiplier_selection,
    model_samples = supplied_samples
  )
  expect_equal(
    unname(as.numeric(supplied_draws[[1L]][, 1L])),
    c(1.8, 1.6),
    tolerance = 1e-12
  )

  prior_density <- .bt_meta_get(multipliers[[multiplier_name]], "prior_density")
  expect_s3_class(prior_density, "prior_linear_density")
  expect_equal(posterior_metadata(multipliers[[multiplier_name]], "support")$bounds, c(0, 2))
  expect_equal(
    BayesTools:::.prior_linear_density_height(prior_density, 1),
    stats::dbeta(0.5, 3, 2) / 2,
    tolerance = 1e-8
  )

  intercept_multiplier <- random_effects_summary_posterior(
    fit,
    summary = "var_mult",
    component = "intercept"
  )
  expect_equal(names(intercept_multiplier), "(mu) allocation: var_mult(intercept)")

  proportions <- random_effects_summary_posterior(fit)
  expect_equal(as.numeric(proportions[["(mu) allocation: var_prop(x)"]]), c(.75, .25))
  expect_s3_class(
    plot_posterior(multipliers, multiplier_name, prior = TRUE, plot_type = "ggplot"),
    "ggplot"
  )
})

test_that("random-effect summary posterior extracts SD multipliers", {


  fit <- .random_effects_mean_variance_allocation_fit()
  multipliers <- random_effects_summary_posterior(fit, summary = "sd_mult")
  multiplier_name <- "(mu) allocation: sd_mult(x)"

  expect_true(multiplier_name %in% names(multipliers))
  expect_equal(
    unname(as.numeric(multipliers[[multiplier_name]])),
    sqrt(c(1.5, 0.5)),
    tolerance = 1e-12
  )

  prior_density <- .bt_meta_get(multipliers[[multiplier_name]], "prior_density")
  expect_s3_class(prior_density, "prior_linear_density")
  expect_equal(posterior_metadata(multipliers[[multiplier_name]], "support")$bounds, c(0, sqrt(2)))
  expect_equal(
    BayesTools:::.prior_linear_density_height(prior_density, 1),
    stats::dbeta(0.5, 3, 2),
    tolerance = 1e-8
  )
})

test_that("full estimates summaries add SD multipliers to standard quantities", {


  fit <- .random_effects_mean_variance_allocation_fit()
  standard <- JAGS_estimates_table(
    fit,
    random_effects_summary = "standard",
    return_samples = TRUE
  )
  full <- JAGS_estimates_table(
    fit,
    random_effects_summary = "full",
    return_samples = TRUE
  )

  expect_setequal(
    colnames(standard),
    c(
      "(mu) allocation: sd_common",
      "(mu) allocation: var_prop(intercept)",
      "(mu) allocation: var_prop(x)"
    )
  )
  expect_false(any(grepl(": sd_mult\\(", colnames(standard))))
  expect_false(any(grepl("(^|: )sd\\(", colnames(standard))))
  expect_false(any(grepl("var_common", colnames(standard), fixed = TRUE)))
  expect_true("(mu) allocation: var_mult(x)" %in% colnames(full))
  expect_true("(mu) allocation: sd_mult(x)" %in% colnames(full))
  expect_true("(mu) allocation: var_common" %in% colnames(full))
  expect_true("(mu) sd(x)" %in% colnames(full))
  quantities <- parameter_catalog(fit)$quantities
  selected <- random_effects_standard_quantities(quantities)
  expect_setequal(quantities$canonical_name[selected], colnames(standard))
  index <- which(selected)[1L]
  rows <- quantities[rep(index, 5L), , drop = FALSE]
  rows$internal[2L] <- TRUE
  rows$status[3L] <- "unavailable"
  rows$provider[4L] <- "Consumer"
  rows$role[5L] <- "parameter"
  expect_identical(random_effects_standard_quantities(rows), c(TRUE, FALSE, FALSE, FALSE, FALSE))
  expect_identical(random_effects_standard_quantities(rows[integer(), , drop = FALSE]), logical())
  expect_error(random_effects_standard_quantities(list()), "quantities data frame")
  for(selector in c("random_var_mult", "random_sd_mult", "(mu) allocation: var_mult(x)")){
    selected <- JAGS_estimates_table(fit, keep_parameters = selector, return_samples = TRUE)
    expected <- if(startsWith(selector, "random_")){
      grep(sub("random_", "", selector, fixed = TRUE), colnames(full), fixed = TRUE, value = TRUE)
    }else selector
    expect_equal(colnames(selected), expected)
    expect_equal(as.numeric(selected), as.numeric(full[, expected, drop = FALSE]))
  }
})

test_that("within-block share tables retain undefined rows and summarize the positive block", {

  fit <- .random_effects_mean_variance_allocation_fit(
    sd = prior_spike_and_slab(prior("gamma", list(2, 2))))
  name <- "(mu) allocation: var_prop(x)"
  allocation <- attr(fit, "formula_design")$mu$random_allocations[[1L]]
  raw <- as.matrix(coda::as.mcmc.list(fit)[[1L]])[rep(1:2, 2), , drop = FALSE]
  raw[, allocation$source_node] <- c(0, 1, 2, 0)
  raw <- cbind(raw, as.numeric(raw[, allocation$source_node] > 0))
  colnames(raw)[ncol(raw)] <- paste0(allocation$source_node, "_indicator")
  fit <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(raw)),
    attr(fit, "prior_list"), attr(fit, "formula_design"))
  selection <- parameter_catalog_resolve(parameter_catalog(fit), name)
  for(closed in c(FALSE, TRUE)){
    if(closed){
      raw[, allocation$source_node] <- raw[, ncol(raw)] <- 0
      fit <- JAGS_with_draws(fit, coda::mcmc(raw))
    }
    expected <- if(closed) rep(NA_real_, 4) else c(NA, .25, .75, NA)
    values <- parameter_draws(fit, selection)
    expect_equal(as.numeric(as.matrix(values)), expected)
    samples <- JAGS_estimates_table(fit, keep_parameters = name, return_samples = TRUE)
    expect_equal(as.numeric(samples), expected)
    expect_identical(posterior_metadata(samples, "undefined_draws"), setNames("positive_block_variance", name))
    n <- sum(!is.na(expected))
    note <- paste0(name, ": summarized over ", n, " of 4 draws where the block variance is positive.")
    expect_true(note %in% attr(samples, "footnotes"))
    table <- JAGS_estimates_table(fit, keep_parameters = name, diagnostic_columns = c("ESS", "R_hat"))
    expect_true(note %in% attr(table, "footnotes"))
    expect_true(all(is.na(table[name, c("ESS", "R_hat")])))
    if(closed){
      expect_true(all(is.na(table[name, ])))
      expect_false(is.nan(table[name, "Mean"]))
      expect_error(random_effects_summary_posterior(fit, component = "x"),
        class = "BayesTools_no_defined_posterior_draws")
    }else{
      expect_equal(table[name, "Mean"], mean(expected, na.rm = TRUE))
      plot_ready <- random_effects_summary_posterior(fit, component = "x", n_prior_points = 64)
      expect_equal(as.numeric(plot_ready[[name]]), expected[!is.na(expected)])
      ensemble <- ensemble_estimates_table(plot_ready, name)
      expect_true(note %in% attr(ensemble, "footnotes"))
    }
  }
})

test_that("within-block share conditional summaries use the declared source event before definedness", {

  # A positive null is defined but outside the alternative; a zero
  # alternative is eligible but undefined. The two counts differ.
  source <- prior_mixture(list(prior("point", list(1)), prior("point", list(0)),
    prior("gamma", list(2, 2))), is_null = c(TRUE, FALSE, FALSE))
  fit <- .random_effects_mean_variance_allocation_fit(sd = source)
  allocation <- attr(fit, "formula_design")$mu$random_allocations[[1L]]
  raw <- as.matrix(coda::as.mcmc.list(fit)[[1L]])[c(1L, 2L, 2L, 1L), , drop = FALSE]
  raw[, allocation$source_node] <- c(1, 0, 2, 3)
  raw <- cbind(raw, c(1, 2, 3, 3))
  colnames(raw)[ncol(raw)] <- paste0(allocation$source_node, "_indicator")
  fit <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(raw)),
    attr(fit, "prior_list"), attr(fit, "formula_design"))
  name <- "(mu) allocation: var_prop(x)"
  selection <- parameter_catalog_resolve(parameter_catalog(fit), name)
  mixed <- parameter_mixed_posterior(fit, selection, conditional = TRUE)
  expect_equal(as.numeric(mixed), c(.25, .75))
  expect_equal(posterior_metadata(mixed, "omitted_undefined_draws"), 1L)
  samples <- JAGS_estimates_table(fit, keep_parameters = name, conditional = TRUE, return_samples = TRUE)
  expect_equal(as.numeric(samples), c(NA, NA, .25, .75))
  note <- paste0(name, ": summarized over 2 of 3 draws where the block variance is positive.")
  expect_true(note %in% attr(samples, "footnotes"))
  table <- JAGS_estimates_table(fit, keep_parameters = name, conditional = TRUE, remove_diagnostics = TRUE)
  expect_true(note %in% attr(table, "footnotes"))
  expect_equal(table[name, "Mean"], mean(as.numeric(mixed)))

  weights <- raw[, paste0(allocation$weight_name, "[2]")]
  for(type in c("var_mult", "sd_mult")){
    label <- paste0("(mu) allocation: ", type, "(x)")
    expected <- if(type == "var_mult") 2 * weights else sqrt(2 * weights)
    samples <- JAGS_estimates_table(fit, keep_parameters = label, conditional = TRUE, return_samples = TRUE)
    expect_equal(as.numeric(samples), unname(expected))
    selected <- parameter_catalog_resolve(parameter_catalog(fit), label)
    expect_error(parameter_mixed_posterior(fit, selected, conditional = TRUE), "no inclusion gate")
  }
})

test_that("within-block share conditional tables respect both ancestor and root inclusion", {

  data <- data.frame(id = factor(rep(1:2, each = 2)), other = factor(rep(1:2, 2)), x = 1:4)
  source <- prior_mixture(list(prior("point", list(1)), prior("point", list(0)),
    prior("gamma", list(2, 2))), is_null = c(TRUE, FALSE, FALSE))
  formula <- JAGS_formula(~ 1 + diag(1 + x | id) + diag(1 | other), "mu", data,
    list(intercept = prior("normal", list(0, 1))),
    prior_random = prior_random(
      root = random_variance_allocation("root", terms = c(id = "id", other = "other"), sd = source,
        inclusion = list(id = prior("point", list(.5)))),
      split = random_variance_allocation("split", terms = "id", target = "sd_component",
        scale = "mean_variance", parent = allocation_ref("root", "id"))
    ))
  root <- formula$formula_design$random_allocations$root
  split <- formula$formula_design$random_allocations$split
  draws <- .generate_prior_sample_matrix(formula$prior_list, 6L, seed = 6)
  draws[, root$source_node] <- c(1, 0, 1, 2, 1, 0)
  draws[, paste0(root$source_node, "_indicator")] <- c(1, 2, 3, 3, 1, 2)
  draws <- cbind(draws, c(1, 1, 1, 0, 0, 0))
  colnames(draws)[ncol(draws)] <- root$inclusion$id$indicator_name
  fit <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(draws)),
    formula$prior_list, list(mu = formula$formula_design))
  name <- "(mu) split: var_prop(x)"
  selection <- parameter_catalog_resolve(parameter_catalog(fit), name)
  included <- parameter_mixed_posterior(fit, selection, conditional = TRUE)
  expected <- draws[3, paste0(split$weight_name, "[2]")]
  expect_equal(as.numeric(included), unname(expected))
  table <- JAGS_estimates_table(fit, conditional = TRUE, keep_parameters = name, remove_diagnostics = TRUE)
  expect_equal(table[name, "Mean"], unname(expected))
  expect_true(paste0(name, ": summarized over 1 of 2 draws where the block variance is positive.") %in%
    attr(table, "footnotes"))

  # Each multiplier has a value when the parent or common scale is excluded.
  # Use the full weight sample in both table modes and for either multiplier.
  weights <- draws[, paste0(split$weight_name, "[2]")]
  for(type in c("var_mult", "sd_mult")){
    label <- paste0("(mu) split: ", type, "(x)")
    expected <- if(type == "var_mult") 2 * weights else sqrt(2 * weights)
    selected <- parameter_catalog_resolve(parameter_catalog(fit), label)
    expect_error(parameter_mixed_posterior(fit, selected, conditional = TRUE), "no inclusion gate")
    for(mode in c("standard", "full")){
      samples <- JAGS_estimates_table(fit, keep_parameters = label, random_effects_summary = mode,
        conditional = TRUE, return_samples = TRUE)
      expect_equal(as.numeric(samples), unname(expected))
      estimates <- JAGS_estimates_table(fit, keep_parameters = label, random_effects_summary = mode,
        conditional = TRUE, remove_diagnostics = TRUE)
      expect_equal(estimates[label, "Mean"], mean(expected))
      expect_false(label %in% names(attr(estimates, "warnings")))
    }
  }
})

test_that("known group covariance retains its fitted kernel scale", {


  data <- data.frame(study = factor(c("s1", "s1", "s2", "s2")))
  kernel <- matrix(
    c(1, .25, .25, 1),
    nrow = 2,
    dimnames = list(c("s1", "s2"), c("s1", "s2"))
  )
  random_formula <- random_effects_formula(
    ~ 1 | study,
    group_covariance = random_group_covariance(kernel, scale = "none")
  )
  formula_result <- JAGS_formula(
    formula = random_formula,
    parameter = "mu",
    data = data,
    prior_list = list(intercept = prior("normal", list(0, 1))),
    prior_random = prior_random(
      study = random_block(sd = prior("gamma", list(2, 2)))
    )
  )
  random_term <- formula_result$formula_design$random_effects[[1L]]
  samples <- matrix(
    c(1, 2),
    ncol = 1L,
    dimnames = list(NULL, random_term$sd_parameter_names)
  )
  fit <- structure(
    list(mcmc = coda::mcmc.list(coda::mcmc(samples)), sample = nrow(samples)),
    class = "BayesTools_fit"
  )
  attr(fit, "prior_list") <- formula_result$prior_list
  attr(fit, "formula_design") <- list(mu = formula_result$formula_design)
  fit <- attach_test_parameter_map(fit)

  standard <- JAGS_estimates_table(
    fit,
    random_effects_summary = "standard",
    return_samples = TRUE
  )
  full <- JAGS_estimates_table(
    fit,
    random_effects_summary = "full",
    return_samples = TRUE
  )

  expect_identical(colnames(standard), "(mu) sd(intercept)")
  expect_true("(mu) sd(intercept)" %in% colnames(full))
  expect_true("(mu) var(intercept)" %in% colnames(full))

  simplified <- JAGS_estimates_table(
    fit,
    random_effects_summary = "standard",
    simplify_names = TRUE,
    return_samples = TRUE
  )
  expect_identical(colnames(simplified), "(mu) sd")
  expect_equal(simplified[, 1L], samples[, 1L])
})

test_that("random-effect summary posterior extracts total-variance proportions", {


  fit <- .random_effects_total_variance_allocation_fit()
  proportions <- random_effects_summary_posterior(fit, summary = "var_prop")
  proportion_name <- "(mu) allocation: var_prop(drug)"

  expect_true(proportion_name %in% names(proportions))
  expect_equal(
    unname(as.numeric(proportions[[proportion_name]])),
    c(0.75, 0.25),
    tolerance = 1e-12
  )

  prior_density <- .bt_meta_get(proportions[[proportion_name]], "prior_density")
  expect_s3_class(prior_density, "prior_linear_density")
  expect_equal(posterior_metadata(proportions[[proportion_name]], "support")$bounds, c(0, 1))
  expect_equal(
    BayesTools:::.prior_linear_density_height(prior_density, 0.5),
    stats::dbeta(0.5, 3, 2),
    tolerance = 1e-7
  )

  expect_error(
    random_effects_summary_posterior(fit, summary = "var_mult"),
    "Variance-multiplier summaries are created only",
    fixed = TRUE
  )
})

test_that("gated total-variance summaries use realized totals and proportions", {


  fit <- .random_effects_gated_total_variance_allocation_fit()
  catalog <- parameter_catalog(fit)
  total <- parameter_draws(
    fit,
    parameter_catalog_resolve(catalog, "(mu) allocation: sd_total")
  )
  expect_equal(
    unname(as.numeric(total[[1L]][, 1L])),
    c(0, 1, sqrt(3), 2),
    tolerance = 1e-12
  )

  study <- parameter_draws(
    fit,
    parameter_catalog_resolve(
      catalog,
      "(mu) allocation: var_prop(study)"
    )
  )
  drug <- parameter_draws(
    fit,
    parameter_catalog_resolve(
      catalog,
      "(mu) allocation: var_prop(drug)"
    )
  )
  expect_equal(unname(as.numeric(study[[1L]][, 1L])), c(NA, 1, 0, .25))
  expect_equal(unname(as.numeric(drug[[1L]][, 1L])), c(NA, 0, 1, .75))

  proportions <- random_effects_summary_posterior(
    fit,
    summary = "var_prop"
  )
  expect_equal(
    unname(as.numeric(proportions[[
      "(mu) allocation: var_prop(drug)"
    ]])),
    c(0, 1, .75)
  )
  # the gated proportion's prior is the canonical mixed measure: with both
  # gates at 0.5 and weights Dirichlet(2, 3), drug is 0 (study only active),
  # 1 (drug only) or Beta(3, 2) (both), each with probability 1/3 given an
  # active component
  gated_prior <- .bt_meta_get(proportions[["(mu) allocation: var_prop(drug)"]], "prior_density")
  expect_equal(gated_prior$points$x, c(0, 1))
  expect_equal(gated_prior$points$p, c(1, 1) / 3, tolerance = 1e-12)
  expect_equal(
    prior_density_ordinate(gated_prior, .5)$log_density,
    log(stats::dbeta(.5, 3, 2) / 3),
    tolerance = 1e-12
  )

  estimates <- JAGS_estimates_table(
    fit,
    random_effects_summary = "standard",
    remove_diagnostics = TRUE
  )
  expect_equal(
    estimates["(mu) allocation: sd_total", "Mean"],
    mean(c(0, 1, sqrt(3), 2)),
    tolerance = 1e-12
  )
  expect_equal(
    estimates["(mu) allocation: var_prop(drug)", "Mean"],
    mean(c(0, 1, .75)),
    tolerance = 1e-12
  )
  component_names <- c("(mu) study: sd(intercept)", "(mu) drug: sd(intercept)")
  expect_false(any(component_names %in% rownames(estimates)))
  full <- JAGS_estimates_table(
    fit,
    random_effects_summary = "full",
    remove_diagnostics = TRUE
  )
  expect_equal(full[component_names, "Mean"], c(.5, sqrt(3) / 2),
               tolerance = 1e-12)
  conditional <- JAGS_estimates_table(
    fit,
    conditional = TRUE,
    random_effects_summary = "standard",
    remove_diagnostics = TRUE
  )
  expect_false(any(component_names %in% rownames(conditional)))
})


test_that("random-effect summary posteriors declare atoms from structure", {


  # Summaries whose canonical prior density has no point mass declare no atoms.
  multipliers <- random_effects_summary_posterior(
    .random_effects_mean_variance_allocation_fit(),
    summary = "var_mult"
  )
  for(multiplier in multipliers){
    atoms <- BayesTools:::.posterior_atoms_get(multiplier)
    expect_s3_class(atoms, "BayesTools_posterior_atoms")
    expect_identical(nrow(atoms$locations), 0L)
  }

  # Gate atoms take their masses from the inclusion-indicator draws: the
  # fixture's (study, drug) gates are (0, 0), (1, 0), (0, 1), (1, 1).
  fit <- .random_effects_gated_total_variance_allocation_fit()
  proportions <- random_effects_summary_posterior(fit, summary = "var_prop")
  # draw 1 (no active component) is undefined; drug is 0 in draw 2 (only study
  # active) and 1 in draw 3 (only drug active)
  drug_atoms <- BayesTools:::.posterior_atoms_get(
    proportions[["(mu) allocation: var_prop(drug)"]]
  )
  expect_equal(as.numeric(drug_atoms$locations[, 1L]), c(0, 1))
  expect_equal(drug_atoms$mass, c(1, 1) / 3)
  total <- random_effects_summary_posterior(fit, summary = "sd_total")
  total_atoms <- BayesTools:::.posterior_atoms_get(
    total[["(mu) allocation: sd_total"]]
  )
  expect_equal(as.numeric(total_atoms$locations[, 1L]), 0)
  expect_equal(total_atoms$mass, 1 / 4)
  expect_identical(
    unname(as.numeric(total[["(mu) allocation: sd_total"]]))[1L],
    0
  )

  # A scale prior with its own point mass is not a gate atom: the atom status
  # stays undeclared and plots stop instead of inferring point masses.
  spike_fit <- .random_effects_mean_variance_allocation_fit(
    sd = prior_mixture(
      list(prior("spike", list(0)), prior("gamma", list(2, 2))),
      is_null = c(TRUE, FALSE)
    )
  )
  common <- random_effects_summary_posterior(spike_fit, summary = "sd_common")
  expect_null(BayesTools:::.posterior_atoms_get(common[[1L]]))
  expect_error(
    plot_posterior(common, names(common)[1L], plot_type = "ggplot"),
    "Posterior atom status is unknown",
    fixed = TRUE
  )
})

test_that("parameter_mixed_posterior declares gate atoms and conditions on inclusion", {


  # (study, drug) gates are (0, 0), (1, 0), (0, 1), (1, 1) with the total SD 2
  # and weights (1/4, 3/4); both gates have prior probability 1/2
  fit <- .random_effects_gated_total_variance_allocation_fit()
  catalog <- parameter_catalog(fit)
  mixed <- function(name, conditional = FALSE){
    parameter_mixed_posterior(fit, parameter_catalog_resolve(catalog, name),
                              conditional = conditional)
  }
  atoms_of <- function(x){
    atoms <- posterior_metadata(x, "atoms")
    list(x = as.numeric(atoms$locations[, 1L]), mass = atoms$mass)
  }
  study_gate <- "mu__xRE_ALLOCx_allocation__include_study_indicator"
  drug_gate  <- "mu__xRE_ALLOCx_allocation__include_drug_indicator"

  # the component SD of study is 2 * gate * sqrt(1/4): its atom at 0 has the
  # posterior mass of the off gate (draws 1 and 3)
  study <- mixed("(mu) study: sd(intercept)")
  expect_s3_class(study, c("mixed_posteriors", "mixed_posteriors.simple",
                           "marginal_posterior.simple", "marginal_posterior"),
                  exact = TRUE)
  expect_identical(attr(study, "parameter"), "(mu) study: sd(intercept)")
  expect_equal(as.numeric(study), c(0, 1, 0, 1))
  expect_identical(atoms_of(study), list(x = 0, mass = .5))
  expect_equal(posterior_metadata(study, "prior_density")$points$p, .5)
  expect_identical(posterior_metadata(study, "support"), catalog$quantities$support[[
    match("(mu) study: sd(intercept)", catalog$quantities$canonical_name)
  ]])
  expect_true(posterior_metadata(study, "condition")$averaged)
  expect_false(posterior_atoms_free(study))
  study_included <- mixed("(mu) study: sd(intercept)", conditional = TRUE)
  expect_equal(as.numeric(study_included), c(1, 1))
  expect_true(posterior_atoms_free(study_included))
  expect_equal(nrow(posterior_metadata(study_included, "prior_density")$points), 0L)
  expect_equal(posterior_metadata(study_included, "prior_density")$density$mass, 1)
  expect_identical(
    posterior_metadata(study_included, "condition")[c("conditional", "conditional_rule", "averaged")],
    list(conditional = study_gate, conditional_rule = "AND", averaged = FALSE)
  )
  expect_identical(atoms_of(mixed("(mu) study: var(intercept)")), list(x = 0, mass = .5))

  # the total SD is 0 without an active component (draw 1); conditioning on
  # any active component keeps draws 2-4 and removes the atom
  total <- mixed("(mu) allocation: sd_total")
  expect_equal(as.numeric(total), c(0, 1, sqrt(3), 2))
  expect_identical(atoms_of(total), list(x = 0, mass = .25))
  total_included <- mixed("(mu) allocation: sd_total", conditional = TRUE)
  expect_equal(as.numeric(total_included), c(1, sqrt(3), 2))
  expect_true(posterior_atoms_free(total_included))
  expect_equal(posterior_metadata(total_included, "prior_density")$density$mass, 1)
  expect_identical(
    posterior_metadata(total_included, "condition")[c("conditional", "conditional_rule")],
    list(conditional = c(study_gate, drug_gate), conditional_rule = "OR")
  )

  # the proportion of drug is undefined in draw 1, 0 in draw 2 and 1 in draw
  # 3: atoms 1/3 each over the defined draws; conditional on its own gate
  # (draws 3 and 4) the atom at 1 keeps its renormalized mass, prior 1/2 at 1
  # and 1/2 Beta(3, 2)
  proportion <- mixed("(mu) allocation: var_prop(drug)")
  expect_equal(as.numeric(proportion), c(0, 1, .75))
  expect_identical(atoms_of(proportion), list(x = c(0, 1), mass = c(1, 1) / 3))
  expect_identical(
    posterior_metadata(proportion, "undefined_draws"),
    c("(mu) allocation: var_prop(drug)" = "allocation_active")
  )
  proportion_included <- mixed("(mu) allocation: var_prop(drug)", conditional = TRUE)
  expect_equal(as.numeric(proportion_included), c(1, .75))
  expect_identical(atoms_of(proportion_included), list(x = 1, mass = .5))
  prior_included <- posterior_metadata(proportion_included, "prior_density")
  expect_equal(prior_included$points$x, 1)
  expect_equal(prior_included$points$p, .5, tolerance = 1e-12)
  expect_equal(
    prior_density_ordinate(prior_included, .5)$log_density,
    log(.5 * stats::dbeta(.5, 3, 2)),
    tolerance = 1e-12
  )

  # quantities without an inclusion gate cannot be conditioned
  multiplier_fit <- .random_effects_mean_variance_allocation_fit()
  multiplier <- parameter_catalog_resolve(
    parameter_catalog(multiplier_fit), "(mu) allocation: var_mult(x)", namespace = "mu"
  )
  expect_true(posterior_atoms_free(parameter_mixed_posterior(multiplier_fit, multiplier)))
  expect_error(
    parameter_mixed_posterior(multiplier_fit, multiplier, conditional = TRUE),
    paste0(
      "The inclusion event of '(mu) allocation: var_mult(x)' is unavailable: ",
      "the quantity has no inclusion gate. Use 'conditional = FALSE'."
    ),
    fixed = TRUE
  )
  expect_error(parameter_mixed_posterior(multiplier_fit, multiplier, conditional = NA),
               "conditional", fixed = TRUE)
  expect_error(parameter_mixed_posterior(list(), multiplier),
               "'fit' must be a 'BayesTools_fit' object.", fixed = TRUE)
})

test_that("catalog mixed posteriors carry the quantity and label of their catalog quantity", {


  fit <- .random_effects_gated_total_variance_allocation_fit()
  catalog <- parameter_catalog(fit)
  # every alias (with owners, simplified forms, and allocation quantities) is
  # the table label of its label parts, also under a caller vocabulary
  expect_identical(parameter_labels(catalog$aliases, "table"), catalog$aliases$alias)
  sd_row <- catalog$aliases[catalog$aliases$alias == "study: sd(intercept)", , drop = FALSE]
  expect_identical(parameter_labels(sd_row, "table", vocabulary = c(sd = "tau")),
                   "study: tau(intercept)")
  names <- c(
    "(mu) study: sd(intercept)", "(mu) allocation: sd_total",
    "(mu) allocation: var_prop(drug)"
  )
  for(name in names){
    selection <- parameter_catalog_resolve(catalog, name)
    quantities <- posterior_metadata(
      parameter_mixed_posterior(fit, selection),
      "quantities"
    )
    # the draws are the catalog quantity: its id, and labels rendered from its
    # label parts (derived summaries are no fitted-coordinate combination)
    expect_identical(quantities$quantity_id, selection$quantities$quantity_id, info = name)
    expect_identical(parameter_labels(quantities, "selector"), name, info = name)
    expect_identical(
      parameter_labels(quantities, "table"),
      parameter_labels(selection$quantities, "table"),
      info = name
    )
    expect_identical(quantities$dependencies[[1L]], character(), info = name)
  }

  # summary posteriors render their rows through the catalog labels, with or
  # without the formula prefix, and simplified when their names are
  summaries <- random_effects_summary_posterior(fit, "var_prop")
  catalog_labels <- vapply(names(summaries), function(name){
    parameter_labels(parameter_catalog_resolve(catalog, name)$quantities,
                     "table", formula_prefix = FALSE)
  }, character(1), USE.NAMES = FALSE)
  expect_identical(
    rownames(ensemble_estimates_table(summaries, names(summaries), formula_prefix = FALSE)),
    catalog_labels
  )
  expect_false(any(startsWith(catalog_labels, "(mu) ")))
  simplified <- random_effects_summary_posterior(fit, "var_prop", simplify_names = TRUE)
  expect_identical(
    rownames(ensemble_estimates_table(simplified, names(simplified))),
    names(simplified)
  )
  expect_identical(
    parameter_labels(posterior_metadata(simplified[[1L]], "quantities"), "selector"),
    names(summaries)[[1L]]
  )
})

test_that("parameter_mixed_posterior reads source point masses from the mixture indicator", {


  # a mean-variance SD-component allocation whose scale prior is a spike at
  # 0 or gamma(2, 2) with prior probability 1/2 each; the monitored mixture
  # indicator selects the spike in the first draw
  data <- data.frame(study = factor(c("s1", "s1", "s2", "s2")), x = c(-1, 0, 1, 2))
  formula_result <- JAGS_formula(
    formula = ~ 1 + random(1 + x | study, name = "study", covariance = "diag"),
    parameter = "mu",
    data = data,
    prior_list = list(intercept = prior("normal", list(0, 1))),
    prior_random = prior_random(
      allocation = random_variance_allocation(name = "allocation",
        terms = "study",
        target = "sd_component",
        scale = "mean_variance",
        sd = prior_mixture(
          list(prior("spike", list(0)), prior("gamma", list(2, 2))),
          is_null = c(TRUE, FALSE)
        ),
        weights = prior("dirichlet", list(alpha = c(2, 3)))
      )
    )
  )
  allocation <- formula_result$formula_design$random_effects[[1]]$sd_binding$allocations[[1]]
  samples <- matrix(
    c(0, 1, 0.25, 0.75,
      2, 2, 0.75, 0.25),
    nrow = 2,
    byrow = TRUE,
    dimnames = list(NULL, c(
      allocation$source_node,
      paste0(allocation$source_node, "_indicator"),
      paste0(allocation$weight_name, "[1]"),
      paste0(allocation$weight_name, "[2]")
    ))
  )
  fit <- structure(
    list(mcmc = coda::mcmc.list(coda::mcmc(samples)), sample = nrow(samples)),
    class = "BayesTools_fit"
  )
  attr(fit, "prior_list") <- formula_result$prior_list
  attr(fit, "formula_design") <- list(mu = formula_result$formula_design)
  fit <- attach_test_parameter_map(fit)
  catalog <- parameter_catalog(fit)

  for(name in c("(mu) allocation: sd_common", "(mu) sd(x)", "(mu) var(x)")){
    x <- parameter_mixed_posterior(fit, parameter_catalog_resolve(catalog, name, namespace = "mu"))
    atoms <- posterior_metadata(x, "atoms")
    expect_equal(as.numeric(atoms$locations[, 1L]), 0, info = name)
    expect_equal(atoms$mass, .5, info = name)
    expect_equal(posterior_metadata(x, "prior_density")$points$p, .5, info = name)
  }
  common <- random_effects_summary_posterior(fit, summary = "sd_common")
  expect_equal(posterior_metadata(common[[1L]], "atoms")$mass, .5)

  indicator <- paste0(allocation$source_node, "_indicator")
  unmonitored <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(
    samples[, setdiff(colnames(samples), indicator), drop = FALSE])),
    formula_result$prior_list, list(mu = formula_result$formula_design))
  selected <- parameter_catalog_resolve(parameter_catalog(unmonitored), "(mu) sd(x)")
  expect_false(parameter_gate_states(unmonitored, selected)$known)
  expect_identical(parameter_gate_states(unmonitored, selected, draws = samples[2:1, , drop = FALSE])$atom,
    c(NA_real_, 0))
})

test_that("parameter_gate_states() gives the allocation gate states of given draws", {


  # (study, drug) gates are (0, 0), (1, 0), (0, 1), (1, 1)
  fit <- .random_effects_gated_total_variance_allocation_fit()
  catalog <- parameter_catalog(fit)
  resolve <- function(name) parameter_catalog_resolve(catalog, name)
  draws <- as.matrix(BayesTools:::.fit_to_posterior(fit))

  proportion <- parameter_gate_states(fit, resolve("(mu) allocation: var_prop(drug)"))
  expect_identical(proportion$defined, c(FALSE, TRUE, TRUE, TRUE))
  expect_identical(proportion$atom, c(NA, 0, 1, NA))
  expect_identical(proportion$continuous, c(FALSE, FALSE, FALSE, TRUE))
  expect_identical(proportion$event, c(FALSE, FALSE, TRUE, TRUE))
  expect_true(proportion$known)
  total <- parameter_gate_states(fit, resolve("(mu) allocation: sd_total"))
  expect_identical(total$atom, c(0, NA, NA, NA))
  expect_identical(total$continuous, c(FALSE, TRUE, TRUE, TRUE))
  study <- parameter_gate_states(fit, resolve("(mu) study: sd(intercept)"))
  expect_identical(study$atom, c(0, NA, 0, NA))

  # given draws: rows in another order, and one draw as a named vector
  expect_identical(
    parameter_gate_states(fit, resolve("(mu) allocation: var_prop(drug)"), draws = draws[4:1, ])$atom,
    rev(proportion$atom)
  )
  expect_identical(
    parameter_gate_states(fit, resolve("(mu) allocation: var_prop(drug)"), draws = draws[2L, ])$atom,
    0
  )
  # quantities without gates or point components have no states
  multiplier_fit <- .random_effects_mean_variance_allocation_fit()
  expect_null(parameter_gate_states(multiplier_fit, parameter_catalog_resolve(
    parameter_catalog(multiplier_fit), "(mu) allocation: var_mult(x)", namespace = "mu"
  )))
})

test_that("catalog quantities declare their exact support and definedness", {


  support_of <- function(fit, name){
    quantities <- parameter_catalog(fit)$quantities
    quantities$support[[match(name, quantities$canonical_name)]]
  }
  definedness_of <- function(fit, name){
    quantities <- parameter_catalog(fit)$quantities
    quantities$definedness[[match(name, quantities$canonical_name)]]
  }

  # mean-variance multipliers of K = 2 components: var_mult = K w in [0, K]
  # and sd_mult = sqrt(K w) in [0, sqrt(K)]; the gamma scale prior is
  # unbounded above, so composite SDs and variances span [0, Inf)
  fit <- .random_effects_mean_variance_allocation_fit()
  expect_equal(support_of(fit, "(mu) allocation: var_mult(x)")$bounds, c(0, 2))
  expect_equal(support_of(fit, "(mu) allocation: sd_mult(x)")$bounds, c(0, sqrt(2)))
  expect_equal(support_of(fit, "(mu) sd(x)")$bounds, c(0, Inf))
  expect_true(support_of(fit, "(mu) sd(x)")$exact)
  expect_identical(definedness_of(fit, "(mu) sd(x)"), "always")

  # a truncated scale prior bounds the one-to-one quantities exactly and
  # leaves the composite hull inexact (shares reach zero)
  truncated <- .random_effects_mean_variance_allocation_fit(
    sd = prior("normal", list(0, 1), list(.5, 3))
  )
  expect_equal(support_of(truncated, "(mu) allocation: sd_common")$bounds, c(.5, 3))
  expect_equal(support_of(truncated, "(mu) allocation: var_common")$bounds, c(.25, 9))
  expect_true(support_of(truncated, "(mu) allocation: var_common")$exact)
  expect_false(support_of(truncated, "(mu) sd(x)")$exact)

  # original-scale SDs of a scaled random slope: with SD priors on [0.5, Inf)
  # the intercept SD sqrt(sd_0^2 + (m / s)^2 sd_1^2) is at least
  # 0.5 sqrt(1 + (m / s)^2), so the hull [0, Inf) is not its exact support;
  # the slope SD sd_1 / s is a one-to-one rescaling of its own coordinate and
  # has the exact support [0.5 / s, Inf); half-normal SDs reach every value in
  # (0, Inf)
  scaled_slope_fit <- function(sd){
    data <- data.frame(x = c(2, 4, 6, 8, 3, 7), g = factor(rep(c("a", "b", "c"), 2)))
    formula_result <- JAGS_formula(
      ~ x + random(1 + x | g, covariance = "diag"), "mu", data,
      prior_list   = list(intercept = prior("normal", list(0, 1)), x = prior("normal", list(0, 1))),
      prior_random = prior_random(sd = sd),
      formula_scale = list(x = TRUE)
    )
    prior_list <- formula_result$prior_list
    columns <- unlist(lapply(names(prior_list), function(parameter){
      BayesTools:::.prior_linear_prior_columns(parameter, prior_list[[parameter]])
    }))
    .parameter_catalog_test_fit(
      coda::mcmc.list(coda::mcmc(matrix(1, 4, length(columns), dimnames = list(NULL, columns)))),
      prior_list,
      formula_design = list(mu = formula_result$formula_design),
      formula_scale  = list(mu = formula_result$formula_scale)
    )
  }
  bounded_below <- scaled_slope_fit(prior("normal", list(0, 1), list(.5, Inf)))
  half_normal   <- scaled_slope_fit(prior("normal", list(0, 1), list(0, Inf)))
  for(name in c("(mu) sd(intercept)", "(mu) var(intercept)")){
    expect_equal(support_of(bounded_below, name)$bounds, c(0, Inf))
    expect_false(support_of(bounded_below, name)$exact)
  }
  sd_x <- stats::sd(c(2, 4, 6, 8, 3, 7))
  expect_equal(support_of(bounded_below, "(mu) sd(x)")$bounds, c(0.5 / sd_x, Inf))
  expect_true(support_of(bounded_below, "(mu) sd(x)")$exact)
  expect_equal(support_of(bounded_below, "(mu) var(x)")$bounds, c((0.5 / sd_x)^2, Inf))
  expect_true(support_of(bounded_below, "(mu) var(x)")$exact)
  for(name in c("(mu) sd(intercept)", "(mu) sd(x)", "(mu) var(intercept)")){
    expect_true(support_of(half_normal, name)$exact)
  }

  # gated total-variance proportions lie in [0, 1] and are undefined where
  # no component is active; the inclusion indicators take the values 0 and 1
  gated <- .random_effects_gated_total_variance_allocation_fit()
  proportion <- "(mu) allocation: var_prop(drug)"
  expect_equal(support_of(gated, proportion)$bounds, c(0, 1))
  expect_identical(definedness_of(gated, proportion), "allocation_active")
  expect_identical(support_of(gated, "(mu) allocation: inclusion(drug)")$points, c(0, 1))

  # parameter_draws() carries the catalog metadata of the selected quantity
  draws <- parameter_draws(gated, parameter_catalog_resolve(parameter_catalog(gated), proportion))
  expect_identical(
    posterior_metadata(draws, "undefined_draws"),
    stats::setNames("allocation_active", proportion)
  )
  expect_equal(posterior_metadata(draws, "support")[[proportion]]$bounds, c(0, 1))
  values <- as.numeric(as.matrix(draws))
  table <- ensemble_estimates_table(
    list(p = BayesTools:::.bt_meta_set(values, "undefined_draws", "allocation_active")),
    parameters = "p"
  )
  expect_equal(table["p", "Mean"], mean(values, na.rm = TRUE))

  # random-effect summary posteriors use the catalog support
  multipliers <- random_effects_summary_posterior(fit, summary = "sd_mult")
  expect_identical(
    posterior_metadata(multipliers[["(mu) allocation: sd_mult(x)"]], "support"),
    support_of(fit, "(mu) allocation: sd_mult(x)")
  )
})

test_that("inherited gates zero descendant realized allocations", {

  allocation <- list(
    scale          = "total_variance",
    n_targets      = 2L,
    inclusion      = list(),
    parent_factors = list(list(inclusion_name = "parent_gate"))
  )
  weights <- matrix(
    c(0.25, 0.75, 0.4, 0.6),
    nrow = 2L,
    byrow = TRUE
  )
  samples <- cbind(parent_gate = c(0, 1))
  realized <- .bt_random_effect_summary_realized_allocation(
    allocation    = allocation,
    weights       = weights,
    model_samples = samples
  )

  expect_equal(realized[["total_fraction"]], c(0, 1))
  expect_true(all(is.na(realized[["proportions"]][1L, ])))
  expect_equal(realized[["proportions"]][2L, ], weights[2L, ])
})

test_that("random-effect summary posterior handles singular Dirichlet boundaries", {


  fit <- .random_effects_mean_variance_allocation_fit(alpha = c(0.5, 2))
  multipliers <- random_effects_summary_posterior(
    fit,
    summary = "var_mult",
    component = "intercept",
    n_prior_points = 64
  )
  prior_density <- .bt_meta_get(multipliers[[1]], "prior_density")

  expect_equal(posterior_metadata(multipliers[[1]], "support")$bounds, c(0, 2))
  expect_true(all(is.finite(prior_density$density$x)))
  expect_true(all(is.finite(prior_density$density$y)))
  expect_identical(
    BayesTools:::.prior_linear_density_height(prior_density, 0),
    Inf
  )
  expect_equal(
    BayesTools:::.prior_linear_density_height(prior_density, 1),
    stats::dbeta(.5, .5, 2) / 2,
    tolerance = 1e-12
  )
  # the lower bound is a singular boundary (w^(-1/2) at 0)
  expect_identical(prior_density_ordinate(prior_density, 0)$behavior, "infinite")

  prior_plot_data <- BayesTools:::.prior_linear_density_to_plot_data(
    prior_density,
    n_points = 32
  )
  expect_true(all(is.finite(prior_plot_data$density$y)))
})

test_that("unit-scale Dirichlet summaries keep singular upper bounds off the grid", {


  # With scale 1, the unit reference value is the upper support bound. It is
  # singular when the complementary Dirichlet mass sum(alpha) - alpha_i < 1.
  for(alpha in list(c(0.5, 0.5), c(1, 0.6))){
    fit <- .random_effects_total_variance_allocation_fit(alpha = alpha)
    proportions <- random_effects_summary_posterior(
      fit,
      summary = "var_prop",
      n_prior_points = 64
    )
    for(index in 1:2){
      component <- c("study", "drug")[index]
      prior_density <- .bt_meta_get(proportions[[paste0("(mu) allocation: var_prop(", component, ")")]], "prior_density")
      alpha_i <- alpha[index]
      beta_i  <- sum(alpha) - alpha_i
      info <- paste0("alpha = c(", toString(alpha), "), ", component)

      expect_s3_class(prior_density, "prior_linear_density")
      expect_equal(
        posterior_metadata(proportions[[paste0("(mu) allocation: var_prop(", component, ")")]], "support")$bounds,
        c(0, 1),
        info = info
      )
      expect_true(all(is.finite(prior_density$density$y)), info = info)
      # a singular upper bound stays off the plotted values
      plot_data <- BayesTools:::.prior_linear_density_to_plot_data(prior_density, n_points = 32)
      expect_true(all(is.finite(plot_data$density$y)), info = info)
      expect_identical(
        prior_density_ordinate(prior_density, 1)$behavior,
        if(beta_i < 1) "infinite" else "regular",
        info = info
      )
      # Reference: the analytic Beta(alpha_i, sum(alpha) - alpha_i) margin.
      expect_equal(
        BayesTools:::.prior_linear_density_height(prior_density, 0.5),
        stats::dbeta(0.5, alpha_i, beta_i),
        tolerance = 1e-12,
        info = info
      )
      expect_identical(
        BayesTools:::.prior_linear_density_height(prior_density, 1),
        if(beta_i < 1) Inf else alpha_i
      )
    }
  }

  # A total-variance SD-component allocation exposes sqrt(w) with scale 1.
  fit <- .random_effects_mean_variance_allocation_fit(
    alpha = c(0.5, 0.5),
    scale = "total_variance"
  )
  multipliers <- random_effects_summary_posterior(
    fit,
    summary = "sd_mult",
    component = "x",
    n_prior_points = 64
  )
  prior_density <- .bt_meta_get(multipliers[[1L]], "prior_density")
  expect_equal(posterior_metadata(multipliers[[1L]], "support")$bounds, c(0, 1))
  expect_true(all(is.finite(prior_density$density$y)))
  expect_true(all(is.finite(
    BayesTools:::.prior_linear_density_to_plot_data(prior_density, n_points = 32)$density$y
  )))
  expect_identical(prior_density_ordinate(prior_density, 1)$behavior, "infinite")
  # Reference: density of sqrt(w), w ~ Beta(0.5, 0.5), is dbeta(x^2) * 2x.
  expect_equal(
    BayesTools:::.prior_linear_density_height(prior_density, 0.5),
    stats::dbeta(0.25, 0.5, 0.5) * 2 * 0.5,
    tolerance = 1e-12
  )
  proportions <- random_effects_summary_posterior(
    fit,
    summary = "var_prop",
    n_prior_points = 64
  )
  expect_length(proportions, 2L)
  expect_true(all(vapply(proportions, function(x){
    all(is.finite(.bt_meta_get(x, "prior_density")$density$y))
  }, logical(1))))
})

test_that("scaled-Beta prior densities preserve square-root endpoint limits", {

  # sqrt(4 w), w ~ Beta(0.5, 1), the density route of SD multipliers
  prior_density <- BayesTools:::.bt_parameter_prior_density_transformed(
    prior("beta", list(alpha = .5, beta = 1)),
    list(type = "sqrt_scale", scale = 4),
    n_grid = 64,
    tail_prob = BayesTools:::.prior_linear_density_tail_prob()
  )

  expect_equal(
    BayesTools:::.prior_linear_density_height(prior_density, 0),
    1 / sqrt(4),
    tolerance = 1e-12
  )
  expect_equal(
    BayesTools:::.prior_linear_density_height(prior_density, 2),
    2 * .5 / 2,
    tolerance = 1e-12
  )
  expect_equal(
    BayesTools:::.prior_linear_density_height(prior_density, -1),
    0
  )
})

test_that("raw random-slope SD rows keep their own level labels", {

  # Index-like levels: the level-renamed SD column `f[2]` (level 2) has the
  # same name as the backend coordinate `f[2]` (level 3).
  data <- data.frame(
    f = factor(rep(1:3, 4)),
    g = factor(rep(c("A", "B", "C", "D"), each = 3))
  )
  formula_result <- JAGS_formula(
    ~ 1 + diag(0 + f | g), "mu", data,
    prior_list = list(intercept = prior("normal", list(0, 1))),
    prior_random = prior_random(
      g = random_block(
        sd = prior("normal", list(0, 1), list(0, Inf)),
        monitor = random_monitor(
          latent = FALSE,
          coefficients = FALSE,
          correlation = FALSE
        )
      )
    )
  )
  random_term <- formula_result$formula_design$random_effects[[1L]]
  expect_identical(
    unname(random_term$sd_leaves$leaf_terms),
    c("f[2]", "f[3]")
  )
  # Distinct constant draws identify each SD: level 2 = 0.5, level 3 = 1.5.
  posterior <- matrix(
    rep(c(0, 0.5, 1.5), 4),
    nrow = 4,
    byrow = TRUE,
    dimnames = list(NULL, c("mu_intercept", random_term$sd_parameter_names))
  )
  fit <- structure(
    list(
      mcmc = coda::mcmc.list(coda::mcmc(posterior)),
      sample = nrow(posterior),
      monitor = colnames(posterior)
    ),
    class = "BayesTools_fit"
  )
  attr(fit, "prior_list") <- formula_result$prior_list
  attr(fit, "formula_design") <- list(mu = formula_result$formula_design)
  fit <- attach_test_parameter_map(fit)

  standard <- JAGS_estimates_table(
    fit,
    random_effects_summary = "standard",
    remove_diagnostics = TRUE
  )
  raw <- JAGS_estimates_table(
    fit,
    random_effects_summary = "raw",
    remove_diagnostics = TRUE
  )
  # Reference: the standard table of the same fit.
  expect_equal(standard["(mu) sd(f[2])", "Mean"], 0.5)
  expect_equal(standard["(mu) sd(f[3])", "Mean"], 1.5)
  expect_equal(raw["(mu) g: sd(f[2])", "Mean"], standard["(mu) sd(f[2])", "Mean"])
  expect_equal(raw["(mu) g: sd(f[3])", "Mean"], standard["(mu) sd(f[3])", "Mean"])
  expect_identical(sum(grepl("sd(", rownames(raw), fixed = TRUE)), 2L)
})

test_that("raw group rows require their group level labels", {

  raw_names <- c("mu__xREx__g_xRE_Zx[2,1]", "mu__xREx__g_xRE_COEFx[1,1]")
  label <- function(group_levels){
    BayesTools:::.bt_random_effect_summary_raw_effect_matrix_names(
      names = raw_names,
      raw_names = raw_names,
      stem = "mu__xREx__g",
      matrix = "_xRE_Zx",
      label = "z",
      components = "intercept",
      group = "g",
      group_levels = group_levels,
      prefix = "(mu) "
    )
  }

  # Numeric group labels: row 2 is the group labelled "20", never "2".
  expect_identical(
    label(c("10", "20")),
    c("(mu) z(g[20], intercept)", "mu__xREx__g_xRE_COEFx[1,1]")
  )
  expect_error(
    label(NULL),
    paste0(
      "Random-effect summary metadata do not identify group 2 of grouping ",
      "factor 'g'. Refit the model with the current BayesTools version."
    ),
    fixed = TRUE,
    class = "BayesTools_refit_required"
  )
  expect_error(
    label("10"),
    "do not identify group 2 of grouping factor 'g'",
    fixed = TRUE,
    class = "BayesTools_refit_required"
  )
})

# A fit of an allocation over random intercepts of 'study', 'drug' (and
# 'site') with scale prior 'sd', Dirichlet 'alpha' and optional inclusion
# gates; the draws only name the monitored coordinates.
.allocation_prior_fit <- function(sd, alpha, inclusion = NULL){

  terms <- c("study", "drug", "site")[seq_along(alpha)]
  data <- data.frame(
    study = factor(c("s1", "s1", "s2", "s2")),
    drug  = factor(c("a", "b", "a", "b")),
    site  = factor(c("x", "y", "y", "x"))
  )
  formula <- stats::as.formula(paste(
    "~ 1 +",
    paste0("random(1 | ", terms, ", name = '", terms, "', covariance = 'diag')",
           collapse = " + ")
  ))
  formula_result <- JAGS_formula(
    formula = formula,
    parameter = "mu",
    data = data,
    prior_list = list(intercept = prior("normal", list(0, 1))),
    prior_random = prior_random(
      allocation = random_variance_allocation(
        name = "allocation",
        terms = stats::setNames(terms, terms),
        sd = sd,
        weights = prior("dirichlet", list(alpha = alpha)),
        inclusion = inclusion
      )
    )
  )
  allocation <- formula_result$formula_design$random_allocations[[1L]]
  gates <- vapply(allocation$inclusion, `[[`, character(1), "indicator_name")
  columns <- c(
    allocation$source_node,
    if(is.prior.mixture(sd)) paste0(allocation$source_node, "_indicator"),
    paste0(allocation$weight_name, "[", seq_along(alpha), "]"),
    gates
  )
  samples <- matrix(1 / length(alpha), nrow = 4L, ncol = length(columns),
                    dimnames = list(NULL, columns))
  samples[, allocation$source_node] <- 1
  samples[, gates] <- 1
  if(is.prior.mixture(sd)){
    samples[, paste0(allocation$source_node, "_indicator")] <- 1
  }
  fit <- structure(
    list(mcmc = coda::mcmc.list(coda::mcmc(samples)), sample = nrow(samples)),
    class = "BayesTools_fit"
  )
  attr(fit, "prior_list") <- formula_result$prior_list
  attr(fit, "formula_design") <- list(mu = formula_result$formula_design)
  attach_test_parameter_map(fit)
}

# The fitted model's generative process of the allocated SDs (component i:
# T g_i sqrt(w_i); total: T sqrt(sum_j g_j w_j)) with w ~ Dirichlet(alpha)
# over all components.
.allocation_prior_draws <- function(n, draw_sd, alpha, gate_probability){

  eta <- matrix(stats::rgamma(n * length(alpha), shape = rep(alpha, each = n)),
                nrow = n)
  w <- eta / rowSums(eta)
  g <- matrix(stats::rbinom(n * length(alpha), 1, rep(gate_probability, each = n)),
              nrow = n)
  scale <- draw_sd(n)
  list(
    components = scale * g * sqrt(w),
    total      = scale * sqrt(rowSums(g * w)),
    gates      = g
  )
}

# Bin probabilities of a prior density (its region route) against draws of the
# generative process: each within 4 binomial standard errors; the atom at 0
# as well. The standardized deviation does not depend on the number of draws:
# with 1e5 draws the smallest expected bin count of the tests below is about
# 98, the exact Binomial probability of a 4-SE excursion is at most 8.2e-5 per
# bin, and their 119 bins expect 0.008 false alarms (as with 1e6 draws). A
# 4-SE deviation is at most 8.5% of a bin probability of 0.05 or more (2.7%
# with 1e6 draws).
.expect_allocation_bins <- function(density, draws, edges, info){

  n <- length(draws)
  model_zero <- sum(density$points$p[density$points$x == 0])
  zero_se <- sqrt(max(model_zero * (1 - model_zero), 1 / n) / n)
  expect_lte(abs(mean(draws == 0) - model_zero), 4 * zero_se)
  for(k in seq_len(length(edges) - 1L)){
    lower <- edges[k]
    upper <- edges[k + 1L]
    region <- list(
      intervals = matrix(c(lower, upper), 1L),
      indicator = function(x) x > lower & x <= upper
    )
    probability <- as.numeric(BayesTools:::.prior_linear_density_region_probability(density, region))
    se <- sqrt(probability * (1 - probability) / n)
    expect_lte(abs(mean(draws > lower & draws <= upper) - probability), 4 * se)
  }
}

test_that("allocation-derived SDs, variances and totals have exact prior densities", {


  # the structure of RoBMA's BMA.mv_random_components: a two-component
  # allocation with Dirichlet(1, 1) weights, both components gated with
  # probability 1/2, and the scale prior 0.6 HN(0.25) + 0.4 HN(0.75)
  scale_prior <- prior_mixture(list(
    prior("normal", list(0, .25), list(0, Inf), prior_weights = 3),
    prior("normal", list(0, .75), list(0, Inf), prior_weights = 2)
  ))
  fit <- .allocation_prior_fit(
    sd = scale_prior,
    alpha = c(1, 1),
    inclusion = list(study = prior("spike", list(.5)), drug = prior("spike", list(.5)))
  )
  catalog <- parameter_catalog(fit)
  density_of <- function(name, conditional = FALSE){
    BayesTools:::.bt_parameter_prior_density_quantity(
      fit, parameter_catalog_resolve(catalog, name), n_grid = 1024L,
      tail_prob = BayesTools:::.prior_linear_density_tail_prob(),
      conditional = conditional
    )
  }
  # model formulas with an independent quadrature: the component SD is
  # (1/2) h(y) and the total (1/4) f_T(y) + (1/2) h(y), where
  # h(y) = int_0^1 f_T(y / sqrt(s)) / sqrt(s) ds (the Beta(1, 1) share)
  f_T <- function(y) .6 * 2 * stats::dnorm(y, 0, .25) + .4 * 2 * stats::dnorm(y, 0, .75)
  h <- function(y){
    stats::integrate(function(s) f_T(y / sqrt(s)) / sqrt(s), 0, 1, rel.tol = 1e-13)$value
  }
  for(name in c("(mu) study: sd(intercept)", "(mu) drug: sd(intercept)")){
    density <- density_of(name)
    expect_identical(attr(density, "adaptive_evaluation")$kind, "allocation_product")
    expect_equal(density$points$p[density$points$x == 0], .5, tolerance = 1e-12)
    for(y in c(1e-3, .06, .3, 1.5)){
      ordinate <- prior_density_ordinate(density, y)
      expect_true(ordinate$exact)
      expect_equal(exp(ordinate$log_density), h(y) / 2, tolerance = 1e-8)
    }
  }
  # RoBMA's fit gives 1.7780 and 2.3492 at 0.06 (MC 1.7746, se 0.0105)
  expect_equal(exp(prior_density_ordinate(density_of("(mu) study: sd(intercept)"), .06)$log_density),
               1.7780422878, tolerance = 1e-9)
  total <- density_of("(mu) allocation: sd_total")
  expect_equal(total$points$p[total$points$x == 0], .25, tolerance = 1e-12)
  expect_equal(exp(prior_density_ordinate(total, .06)$log_density),
               f_T(.06) / 4 + h(.06) / 2, tolerance = 1e-8)
  expect_equal(exp(prior_density_ordinate(total, .06)$log_density), 2.3492269474, tolerance = 1e-9)
  # variances by the Jacobian: f_V(v) = f(sqrt(v)) / (2 sqrt(v))
  variance <- density_of("(mu) study: var(intercept)")
  expect_equal(exp(prior_density_ordinate(variance, .0036)$log_density),
               h(.06) / 2 / (2 * .06), tolerance = 1e-8)
  expect_true(prior_density_ordinate(variance, .0036)$exact)
  # its plotted curve starts at the infinite density next to zero
  plotted <- BayesTools:::.prior_linear_density_to_plot_data(variance)$density
  expect_lt(min(plotted$x), 1e-3)
  expect_true(all(is.finite(plotted$y)))
  var_total <- density_of("(mu) allocation: var_total")
  expect_equal(exp(prior_density_ordinate(var_total, .0036)$log_density),
               (f_T(.06) / 4 + h(.06) / 2) / (2 * .06), tolerance = 1e-8)
  # the atoms keep their class at 0 with the continuous part's behavior
  at_zero <- prior_density_ordinate(variance, 0)
  expect_identical(at_zero$behavior, "point_mass")
  expect_identical(at_zero$provenance$continuous_behavior, "infinite")
  expect_identical(prior_density_ordinate(total, 0)$provenance$continuous_behavior, "regular")
  # conditional on the inclusion event the gate atoms drop out
  included <- density_of("(mu) study: sd(intercept)", conditional = TRUE)
  expect_identical(nrow(included$points), 0L)
  expect_equal(exp(prior_density_ordinate(included, .06)$log_density), h(.06), tolerance = 1e-8)
  total_included <- density_of("(mu) allocation: sd_total", conditional = TRUE)
  expect_equal(exp(prior_density_ordinate(total_included, .06)$log_density),
               (f_T(.06) / 4 + h(.06) / 2) / .75, tolerance = 1e-8)

  # bin probabilities against 1e5 draws of the generative process
  set.seed(20260925)
  draw_T <- function(n){
    abs(stats::rnorm(n, 0, ifelse(stats::runif(n) < .6, .25, .75)))
  }
  draws <- .allocation_prior_draws(1e5, draw_T, c(1, 1), c(.5, .5))
  edges <- c(0, .01, .03, .06, .12, .25, .5, 1, Inf)
  .expect_allocation_bins(density_of("(mu) study: sd(intercept)"), draws$components[, 1L], edges)
  .expect_allocation_bins(density_of("(mu) drug: sd(intercept)"), draws$components[, 2L], edges)
  .expect_allocation_bins(total, draws$total, edges)
  .expect_allocation_bins(variance, draws$components[, 1L]^2, edges^2)
  .expect_allocation_bins(var_total, draws$total^2, edges^2)
  .expect_allocation_bins(included, draws$components[draws$gates[, 1L] == 1, 1L], edges)
  .expect_allocation_bins(total_included, draws$total[rowSums(draws$gates) > 0], edges)
})

test_that("allocation prior densities cover partial sets, ungated components and mean-variance shares", {


  # three components with Dirichlet(1, 2, 3); study and drug gated (0.3,
  # 0.6), site always active: the total mixes the sets {site}, {study, site},
  # {drug, site} and the full set; T ~ gamma(2, 2)
  fit <- .allocation_prior_fit(
    sd = prior("gamma", list(2, 2)),
    alpha = c(1, 2, 3),
    inclusion = list(study = prior("spike", list(.3)), drug = prior("spike", list(.6)))
  )
  catalog <- parameter_catalog(fit)
  density_of <- function(name, conditional = FALSE){
    BayesTools:::.bt_parameter_prior_density_quantity(
      fit, parameter_catalog_resolve(catalog, name), n_grid = 1024L,
      tail_prob = BayesTools:::.prior_linear_density_tail_prob(),
      conditional = conditional
    )
  }
  names <- c("(mu) study: sd(intercept)", "(mu) drug: sd(intercept)",
             "(mu) site: sd(intercept)", "(mu) allocation: sd_total")
  densities <- lapply(names, density_of)
  expect_equal(densities[[1L]]$points$p, .7, tolerance = 1e-12)
  expect_equal(densities[[2L]]$points$p, .4, tolerance = 1e-12)
  expect_identical(nrow(densities[[3L]]$points), 0L)
  expect_identical(nrow(densities[[4L]]$points), 0L)
  for(density in densities){
    expect_true(prior_density_ordinate(density, .4)$exact)
  }
  # the total of the site-only set is T sqrt(W), W ~ Beta(3, 3) (probability
  # 0.7 * 0.4); with the full set's T and the two other partial sets
  f_T <- function(y) stats::dgamma(y, 2, 2)
  h <- function(y, a, b){
    stats::integrate(function(s) f_T(y / sqrt(s)) * stats::dbeta(s, a, b) / sqrt(s),
                     0, 1, rel.tol = 1e-13)$value
  }
  expect_equal(
    exp(prior_density_ordinate(densities[[4L]], .4)$log_density),
    .3 * .6 * f_T(.4) + .7 * .4 * h(.4, 3, 3) + .3 * .4 * h(.4, 4, 2) +
      .7 * .6 * h(.4, 5, 1),
    tolerance = 1e-8
  )

  set.seed(20260926)
  draws <- .allocation_prior_draws(1e5, function(n) stats::rgamma(n, 2, 2),
                                   c(1, 2, 3), c(.3, .6, 1))
  edges <- c(0, .05, .15, .3, .5, .8, 1.2, 2, Inf)
  for(i in 1:3){
    .expect_allocation_bins(densities[[i]], draws$components[, i], edges)
  }
  .expect_allocation_bins(densities[[4L]], draws$total, edges)
  .expect_allocation_bins(density_of("(mu) allocation: var_total"), draws$total^2, edges^2)
  .expect_allocation_bins(density_of("(mu) study: sd(intercept)", conditional = TRUE),
                          draws$components[draws$gates[, 1L] == 1, 1L], edges)

  # a mean-variance SD-component allocation: sd(x) = T sqrt(2 w_x), w_x ~
  # Beta(3, 2) with k = K = 2
  mean_variance <- .random_effects_mean_variance_allocation_fit()
  selection <- parameter_catalog_resolve(parameter_catalog(mean_variance), "(mu) sd(x)", namespace = "mu")
  density <- parameter_prior_density(mean_variance, selection)
  expect_identical(attr(density, "adaptive_evaluation")$kind, "allocation_product")
  expect_equal(
    exp(prior_density_ordinate(density, .4)$log_density),
    stats::integrate(function(s) f_T(.4 / sqrt(2 * s)) * stats::dbeta(s, 3, 2) / sqrt(2 * s),
                     0, 1, rel.tol = 1e-13)$value,
    tolerance = 1e-8
  )
  eta <- matrix(stats::rgamma(2e5, shape = rep(c(2, 3), each = 1e5)), ncol = 2L)
  sd_x <- stats::rgamma(1e5, 2, 2) * sqrt(2 * eta[, 2L] / rowSums(eta))
  .expect_allocation_bins(density, sd_x, edges)
})

test_that("SD components of nested allocations of two uniform shares have an exact prior", {


  data <- data.frame(
    study = factor(c("s1", "s1", "s2", "s2")),
    drug  = factor(c("a", "b", "a", "b")),
    x     = c(-1, 0, 1, 2)
  )
  formula_result <- JAGS_formula(
    formula = ~ 1 + random(1 + x | study, name = "study", covariance = "diag") +
      random(1 | drug, name = "drug", covariance = "diag"),
    parameter = "mu",
    data = data,
    prior_list = list(intercept = prior("normal", list(0, 1))),
    prior_random = prior_random(
      root = random_variance_allocation(
        name = "root", terms = c(study = "study", drug = "drug"),
        sd = prior("gamma", list(2, 2))
      ),
      split = random_variance_allocation(
        name = "split", terms = "study", target = "sd_component",
        parent = allocation_ref("root", "study")
      )
    )
  )
  prior_list <- formula_result$prior_list
  columns <- unique(unlist(lapply(names(prior_list), function(parameter){
    BayesTools:::.prior_linear_prior_columns(parameter, prior_list[[parameter]])
  })))
  fit <- structure(
    list(mcmc = coda::mcmc.list(coda::mcmc(matrix(.5, 4L, length(columns),
                                                  dimnames = list(NULL, columns)))),
         sample = 4L),
    class = "BayesTools_fit"
  )
  attr(fit, "prior_list") <- prior_list
  attr(fit, "formula_design") <- list(mu = formula_result$formula_design)
  fit <- attach_test_parameter_map(fit)
  catalog <- parameter_catalog(fit)
  nested <- catalog$quantities$canonical_name[grepl("sd(x)", catalog$quantities$canonical_name, fixed = TRUE)]
  expect_length(nested, 1L)
  density <- parameter_prior_density(fit, parameter_catalog_resolve(catalog, nested))
  expect_identical(attr(density, "adaptive_evaluation")$kind, "allocation_product")
  expect_null(attr(density, "provenance_unavailable"))
  # two uniform shares (Dirichlet(1, 1) margins, total-variance scales): their
  # product has the density -log(p), so f(y) = int_0^Inf w e^(-w / 2)
  # f_T(y e^(w / 2)) dw; the ordinate is accepted at a relative error of 1e-4
  reference <- stats::integrate(function(w) w * exp(-w / 2) * stats::dgamma(.4 * exp(w / 2), 2, 2), 0, Inf,
                                rel.tol = 1e-12, abs.tol = 0)$value
  ordinate <- prior_density_ordinate(density, .4)
  expect_identical(ordinate$behavior, "regular")
  expect_true(ordinate$exact)
  expect_lt(abs(ordinate$log_density - log(reference)), 1e-4)
  status <- prior_ordinate_status(density, .4)
  expect_identical(status$condition, NA_character_)
  # the drug block, one Dirichlet share of the root, stays exact
  drug <- parameter_prior_density(
    fit, parameter_catalog_resolve(catalog, "(mu) drug: sd(intercept)")
  )
  expect_true(prior_density_ordinate(drug, .4)$exact)
})

# A fit of nested variance allocations over random intercepts of the 'blocks'
# (study, paper and drug factors of one data set). 'draws' are named vectors
# of the draws of its monitored allocation coordinates (scale sources,
# Dirichlet weights, inclusion gates); the other coordinates are 0.5 in each
# of the 'n' draws. The map and the draws are mock, the structure is the
# fitted formula's.
.nested_allocation_prior_fit <- function(prior_random, blocks, draws = list(), n = 4L){

  data <- data.frame(
    study = factor(c("s1", "s1", "s2", "s2")),
    paper = factor(c("p1", "p2", "p1", "p2")),
    drug  = factor(c("a", "b", "b", "a"))
  )
  formula <- stats::as.formula(paste(
    "~ 1 +",
    paste0("random(1 | ", blocks, ", name = '", blocks, "', covariance = 'diag')",
           collapse = " + ")
  ))
  formula_result <- JAGS_formula(
    formula = formula,
    parameter = "mu",
    data = data,
    prior_list = list(intercept = prior("normal", list(0, 1))),
    prior_random = prior_random
  )
  columns <- unique(unlist(lapply(
    formula_result$formula_design$random_allocations,
    function(allocation){
      c(
        allocation$source_node,
        if(!is.null(allocation$weight_name)){
          paste0(
            allocation$weight_name, "[",
            seq_along(formula_result$prior_list[[allocation$weight_name]]$parameters$alpha),
            "]"
          )
        },
        vapply(allocation$inclusion, `[[`, character(1), "indicator_name")
      )
    }
  ), use.names = FALSE))
  samples <- matrix(.5, nrow = n, ncol = length(columns),
                    dimnames = list(NULL, columns))
  for(column in intersect(names(draws), columns)){
    samples[, column] <- draws[[column]]
  }
  fit <- structure(
    list(mcmc = coda::mcmc.list(coda::mcmc(samples)), sample = n),
    class = "BayesTools_fit"
  )
  attr(fit, "prior_list") <- formula_result$prior_list
  attr(fit, "formula_design") <- list(mu = formula_result$formula_design)
  attach_test_parameter_map(fit)
}

# RoBMA's `random = ~ 1 | study / esid` structure (BMA.mv): the scale prior
# T ~ N(0, 0.35)[0, Inf) with a Bernoulli(0.5) gate of its one component,
# which a Dirichlet(1, 1) split divides into the SDs of the study and paper
# blocks.
.nested_allocation_gate_split_fit <- function(sd = prior("normal", list(0, .35), list(0, Inf)),
                                              inclusion = prior("spike", list(.5)),
                                              split_weights = prior("dirichlet", list(alpha = c(1, 1))),
                                              split_inclusion = NULL, draws = list(), n = 4L){

  .nested_allocation_prior_fit(
    prior_random(
      heterogeneity = random_variance_allocation(
        name = "heterogeneity", terms = c(component_1 = "component_1_gated"),
        component_names = "component_1", sd = sd,
        inclusion = list(component_1 = inclusion)
      ),
      component_1_split = random_variance_allocation(
        name = "component_1_split", terms = c(study = "study", paper = "paper"),
        parent = allocation_ref("heterogeneity", "component_1"),
        weights = split_weights, inclusion = split_inclusion
      )
    ),
    blocks = c("study", "paper"), draws = draws, n = n
  )
}

test_that("the total of a nested allocation under a gate has the exact prior of RoBMA's tau_total", {


  # the total SD is T g: 0.5 delta_0 + 0.5 N(0, 0.35)[0, Inf), whose density
  # is 1.14 next to zero (the study and paper SDs split it, g sqrt(w_i) T)
  fit <- .nested_allocation_gate_split_fit()
  catalog <- parameter_catalog(fit)
  name <- "(mu) component_1_split: sd_total"
  expect_identical(
    catalog$quantities$role[catalog$quantities$canonical_name == name],
    "random_sd_total"
  )
  density_of <- function(name, conditional = FALSE){
    BayesTools:::.bt_parameter_prior_density_quantity(
      fit, parameter_catalog_resolve(catalog, name), n_grid = 1024L,
      tail_prob = BayesTools:::.prior_linear_density_tail_prob(),
      conditional = conditional
    )
  }
  f_T <- function(y) 2 * stats::dnorm(y, 0, .35)

  total <- parameter_prior_density(fit, parameter_catalog_resolve(catalog, name))
  expect_false(is.null(total))
  expect_identical(attr(total, "adaptive_evaluation")$kind, "allocation_product")
  expect_null(attr(total, "provenance_unavailable"))
  expect_identical(total$points$x, 0)
  expect_equal(total$points$p, .5, tolerance = 1e-12)
  for(y in c(1e-3, .06, .3, 1.5)){
    ordinate <- prior_density_ordinate(total, y)
    expect_true(ordinate$exact)
    expect_equal(exp(ordinate$log_density), .5 * f_T(y), tolerance = 1e-10)
  }
  expect_equal(exp(prior_density_ordinate(total, 1e-3)$log_density), 1.1398, tolerance = 1e-4)
  expect_identical(prior_density_ordinate(total, 0)$behavior, "point_mass")

  # the variance total: the density of T^2 times 0.5, the atom at 0 kept
  variance <- density_of("(mu) component_1_split: var_total")
  expect_identical(variance$points$x, 0)
  expect_equal(variance$points$p, .5, tolerance = 1e-12)
  for(y in c(1e-3, .06, .3, 1.5)){
    ordinate <- prior_density_ordinate(variance, y^2)
    expect_true(ordinate$exact)
    expect_equal(exp(ordinate$log_density), .5 * f_T(y) / (2 * y), tolerance = 1e-10)
  }

  # conditional on the gate: the half-normal without an atom
  included <- density_of(name, conditional = TRUE)
  expect_identical(nrow(included$points), 0L)
  for(y in c(1e-3, .06, .3, 1.5)){
    ordinate <- prior_density_ordinate(included, y)
    expect_true(ordinate$exact)
    expect_equal(exp(ordinate$log_density), f_T(y), tolerance = 1e-10)
  }

  # the density reaches the plot of the mixed posterior: the prior curve and
  # the atom at 0, with no omitted-curve warning, and an atom of the draws
  # that matches the prior's
  set.seed(20261001)
  n <- 400L
  weight <- stats::rbeta(n, 1, 1)
  gate <- stats::rbinom(n, 1, .5)
  draws <- list(
    mu__xRE_ALLOCx_heterogeneity__allocation_sd = abs(stats::rnorm(n, 0, .35)),
    mu__xRE_ALLOCx_heterogeneity__include_component_1_indicator = gate,
    `mu__xRE_ALLOCx_component_1_split__weight[1]` = weight,
    `mu__xRE_ALLOCx_component_1_split__weight[2]` = 1 - weight
  )
  drawn <- .nested_allocation_gate_split_fit(draws = draws, n = n)
  mixed <- parameter_mixed_posterior(
    drawn, parameter_catalog_resolve(parameter_catalog(drawn), name)
  )
  expect_identical(
    posterior_metadata(mixed, "prior_density")$points,
    total$points
  )
  expect_equal(posterior_metadata(mixed, "atoms")$mass, mean(gate == 0), tolerance = 1e-12)
  samples <- stats::setNames(list(mixed), name)
  plot_data <- BayesTools:::.plot_data_attached_prior_density(samples, name, n_points = 200L)
  expect_false(is.null(plot_data))
  expect_true(any(vapply(plot_data, inherits, logical(1), what = "density.prior.simple")))
  atom <- plot_data[vapply(plot_data, inherits, logical(1), what = "density.prior.point")]
  expect_length(atom, 1L)
  expect_equal(as.numeric(atom[[1L]]$x), 0)
  expect_equal(as.numeric(atom[[1L]]$y), .5, tolerance = 1e-12)
  with_prior <- NULL
  expect_no_warning(
    with_prior <- plot_posterior(samples, name, prior = TRUE, plot_type = "ggplot"),
    class = "BayesTools_prior_curve_unavailable"
  )
  without_prior <- plot_posterior(samples, name, prior = FALSE, plot_type = "ggplot")
  expect_gt(length(with_prior$layers), length(without_prior$layers))
})

test_that("totals of nested allocations include the parent shares and their own active sets", {


  # scale prior T ~ gamma(2, 2); h(y; a, b) is the density of T sqrt(S), S ~
  # Beta(a, b): the one-dimensional integral over the share margin
  f_T <- function(y) stats::dgamma(y, 2, 2)
  h <- function(y, a, b){
    stats::integrate(function(s) f_T(y / sqrt(s)) * stats::dbeta(s, a, b) / sqrt(s),
                     0, 1, rel.tol = 1e-13)$value
  }
  density_of <- function(fit, name, conditional = FALSE){
    BayesTools:::.bt_parameter_prior_density_quantity(
      fit, parameter_catalog_resolve(parameter_catalog(fit), name), n_grid = 1024L,
      tail_prob = BayesTools:::.prior_linear_density_tail_prob(),
      conditional = conditional
    )
  }
  name <- "(mu) split: sd_total"
  ys <- c(.05, .4, 1.5)

  # a split under one of two gated components of a Dirichlet(2, 3) root (a
  # parent share in the chain): the total is T g sqrt(w_1), w_1 ~ Beta(2, 3),
  # exact: 0.4 delta_0 + 0.6 h(y; 2, 3)
  shared <- .nested_allocation_prior_fit(
    prior_random(
      total_re = random_variance_allocation(
        name = "total_re", terms = c(nested = "nested", drug = "drug"),
        sd = prior("gamma", list(2, 2)),
        weights = prior("dirichlet", list(alpha = c(2, 3))),
        inclusion = list(nested = prior("spike", list(.6)))
      ),
      split = random_variance_allocation(
        name = "split", terms = c(study = "study", paper = "paper"),
        parent = allocation_ref("total_re", "nested")
      )
    ),
    blocks = c("study", "paper", "drug")
  )
  total <- density_of(shared, name)
  expect_identical(attr(total, "adaptive_evaluation")$kind, "allocation_product")
  expect_equal(total$points$p[total$points$x == 0], .4, tolerance = 1e-12)
  included <- density_of(shared, name, conditional = TRUE)
  expect_identical(nrow(included$points), 0L)
  for(y in ys){
    ordinate <- prior_density_ordinate(total, y)
    expect_true(ordinate$exact)
    expect_equal(exp(ordinate$log_density), .6 * h(y, 2, 3), tolerance = 1e-8)
    expect_equal(exp(prior_density_ordinate(included, y)$log_density), h(y, 2, 3),
                 tolerance = 1e-8)
    variance <- prior_density_ordinate(density_of(shared, "(mu) split: var_total"), y^2)
    expect_true(variance$exact)
    expect_equal(exp(variance$log_density), .6 * h(y, 2, 3) / (2 * y), tolerance = 1e-8)
  }
  draws <- function(n){
    eta <- matrix(stats::rgamma(2L * n, shape = rep(c(2, 3), each = n)), ncol = 2L)
    stats::rgamma(n, 2, 2) * stats::rbinom(n, 1, .6) * sqrt(eta[, 1L] / rowSums(eta))
  }
  set.seed(20261002)
  edges <- c(0, .05, .15, .3, .5, .8, 1.2, 2, Inf)
  sampled <- draws(1e5)
  .expect_allocation_bins(total, sampled, edges)
  .expect_allocation_bins(included, sampled[sampled > 0], edges)

  # a split with its own gates under the gate of a gate-only root (no parent
  # share): the empty own set (0.28) and the parent gate (0.5) put the atom
  # 0.5 + 0.5 * 0.28 at 0, the full set (0.18) is T and the partial sets are
  # T sqrt(Beta(2, 3)) (study only, 0.12) and T sqrt(Beta(3, 2)) (paper only,
  # 0.42): one share at most, exact
  gated <- .nested_allocation_gate_split_fit(
    sd = prior("gamma", list(2, 2)),
    split_weights = prior("dirichlet", list(alpha = c(2, 3))),
    split_inclusion = list(study = prior("spike", list(.3)),
                           paper = prior("spike", list(.6)))
  )
  total <- density_of(gated, "(mu) component_1_split: sd_total")
  expect_identical(attr(total, "adaptive_evaluation")$kind, "allocation_product")
  expect_equal(total$points$p[total$points$x == 0], .5 + .5 * .28, tolerance = 1e-12)
  mixture <- function(y){
    .18 * f_T(y) + .12 * h(y, 2, 3) + .42 * h(y, 3, 2)
  }
  included <- density_of(gated, "(mu) component_1_split: sd_total", conditional = TRUE)
  expect_identical(nrow(included$points), 0L)
  for(y in ys){
    ordinate <- prior_density_ordinate(total, y)
    expect_true(ordinate$exact)
    expect_equal(exp(ordinate$log_density), .5 * mixture(y), tolerance = 1e-8)
    expect_equal(exp(prior_density_ordinate(included, y)$log_density), mixture(y) / .72,
                 tolerance = 1e-8)
  }
  gated_draws <- function(n){
    eta <- matrix(stats::rgamma(2L * n, shape = rep(c(2, 3), each = n)), ncol = 2L)
    own <- matrix(stats::rbinom(2L * n, 1, rep(c(.3, .6), each = n)), ncol = 2L)
    stats::rgamma(n, 2, 2) * stats::rbinom(n, 1, .5) *
      sqrt(rowSums(own * eta) / rowSums(eta))
  }
  sampled <- gated_draws(1e5)
  .expect_allocation_bins(total, sampled, edges)
  .expect_allocation_bins(included, sampled[sampled > 0], edges)
  .expect_allocation_bins(density_of(gated, "(mu) component_1_split: var_total"),
                          sampled^2, edges^2)
})

test_that("a nested total with two independent shares has an exact prior with its atom", {


  # a split with its own gates under one of two gated components of a
  # Dirichlet(2, 3) root: T g sqrt(w_1) sqrt(W_A) multiplies two shares when the
  # own set is partial (W_A ~ Beta(2, 3) for {study}, Beta(3, 2) for {paper}),
  # the parent share w_1 ~ Beta(2, 3) alone for the full set: a mixture of
  # exact one- and two-share laws (ordinates within 1e-4 relative of direct
  # integrals, the acceptance of their quadratures)
  fit <- .nested_allocation_prior_fit(
    prior_random(
      total_re = random_variance_allocation(
        name = "total_re", terms = c(nested = "nested", drug = "drug"),
        sd = prior("gamma", list(2, 2)),
        weights = prior("dirichlet", list(alpha = c(2, 3))),
        inclusion = list(nested = prior("spike", list(.6)))
      ),
      split = random_variance_allocation(
        name = "split", terms = c(study = "study", paper = "paper"),
        parent = allocation_ref("total_re", "nested"),
        weights = prior("dirichlet", list(alpha = c(2, 3))),
        inclusion = list(study = prior("spike", list(.3)),
                         paper = prior("spike", list(.6)))
      )
    ),
    blocks = c("study", "paper", "drug")
  )
  catalog <- parameter_catalog(fit)
  total <- parameter_prior_density(
    fit, parameter_catalog_resolve(catalog, "(mu) split: sd_total")
  )
  expect_identical(attr(total, "adaptive_evaluation")$kind, "allocation_product")
  expect_null(attr(total, "provenance_unavailable"))
  # the direct references: T sqrt(W_1) and T sqrt(W_1 W_A), W_i = sin(t_i)^2
  weight <- function(t, a, b) 2 * exp((2 * a - 1) * log(sin(t)) + (2 * b - 1) * log(cos(t)) - lbeta(a, b))
  one_share <- function(y){
    stats::integrate(function(t){
      m <- sin(t)
      weight(t, 2, 3) * stats::dgamma(y / m, 2, 2) / m
    }, 0, pi / 2, rel.tol = 1e-12, abs.tol = 0)$value
  }
  two_shares <- function(y, a, b){
    stats::integrate(function(t1) vapply(t1, function(t){
      weight(t, 2, 3) * stats::integrate(function(t2){
        m <- sin(t) * sin(t2)
        weight(t2, a, b) * stats::dgamma(y / m, 2, 2) / m
      }, 0, pi / 2, rel.tol = 1e-11, abs.tol = 0, subdivisions = 1000L)$value
    }, numeric(1)), 0, pi / 2, rel.tol = 1e-10, abs.tol = 0, subdivisions = 1000L)$value
  }
  for(y in c(.02, .4, 1.5)){
    ordinate <- prior_density_ordinate(total, y)
    expect_true(ordinate$exact, label = y)
    reference <- .6 * (.18 * one_share(y) + .12 * two_shares(y, 2, 3) + .42 * two_shares(y, 3, 2))
    expect_lt(abs(ordinate$log_density - log(reference)), 1e-4, label = y)
  }
  status <- prior_ordinate_status(total, .4)
  expect_identical(status$condition, NA_character_)

  # the atom: the parent gate off (0.4) or the own set empty (0.28)
  zero <- .4 + .6 * .28
  expect_equal(total$points$p[total$points$x == 0], zero, tolerance = 1e-12)
  variance <- parameter_prior_density(
    fit, parameter_catalog_resolve(catalog, "(mu) split: var_total")
  )
  expect_null(attr(variance, "provenance_unavailable"))
  expect_equal(variance$points$p[variance$points$x == 0], zero, tolerance = 1e-12)
  expect_lt(abs(prior_density_ordinate(variance, .16)$log_density -
                  (prior_density_ordinate(total, .4)$log_density - log(2 * .4))), 1e-12)
  # region probabilities against the generative process: the atom and every
  # bin within 4 binomial standard errors
  set.seed(20261003)
  n <- 1e5
  eta_root <- matrix(stats::rgamma(2L * n, shape = rep(c(2, 3), each = n)), ncol = 2L)
  eta <- matrix(stats::rgamma(2L * n, shape = rep(c(2, 3), each = n)), ncol = 2L)
  own <- matrix(stats::rbinom(2L * n, 1, rep(c(.3, .6), each = n)), ncol = 2L)
  sampled <- stats::rgamma(n, 2, 2) * stats::rbinom(n, 1, .6) *
    sqrt(eta_root[, 1L] / rowSums(eta_root)) * sqrt(rowSums(own * eta) / rowSums(eta))
  edges <- c(0, .05, .15, .3, .5, .8, 1.2, 2, Inf)
  bin_probability <- function(lower, upper){
    BayesTools:::.prior_linear_density_region_probability(total, list(
      intervals = matrix(c(lower, upper), 1L), indicator = function(x) x > lower & x <= upper))
  }
  zero_se <- sqrt(zero * (1 - zero) / n)
  expect_lte(abs(mean(sampled == 0) - zero), 4 * zero_se)
  for(k in seq_len(length(edges) - 1L)){
    probability <- as.numeric(bin_probability(edges[k], edges[k + 1L]))
    se <- sqrt(probability * (1 - probability) / n)
    expect_lte(abs(mean(sampled > edges[k] & sampled <= edges[k + 1L]) - probability),
               4 * se)
  }
})

test_that("gate-only allocations and inclusion indicators have exact priors and declared atoms", {


  # a gate-only allocation: the study SD is T g, T ~ gamma(2, 2), g ~
  # Bernoulli(0.4); the gate draws are (0, 1, 0, 1)
  data <- data.frame(study = factor(c("s1", "s1", "s2", "s2")))
  formula_result <- JAGS_formula(
    formula = ~ 1 + random(1 | study, name = "study", covariance = "diag"),
    parameter = "mu",
    data = data,
    prior_list = list(intercept = prior("normal", list(0, 1))),
    prior_random = prior_random(allocation = random_variance_allocation(
      name = "allocation", terms = "study", sd = prior("gamma", list(2, 2)),
      inclusion = list(study = prior("spike", list(location = .4)))
    ))
  )
  allocation <- formula_result$formula_design$random_allocations[[1L]]
  gate <- vapply(allocation$inclusion, `[[`, character(1), "indicator_name")
  samples <- cbind(c(2, 1.5, 3, 1), c(0, 1, 0, 1))
  colnames(samples) <- c(allocation$source_node, gate)
  fit <- structure(
    list(mcmc = coda::mcmc.list(coda::mcmc(samples)), sample = nrow(samples)),
    class = "BayesTools_fit"
  )
  attr(fit, "prior_list") <- formula_result$prior_list
  attr(fit, "formula_design") <- list(mu = formula_result$formula_design)
  fit <- attach_test_parameter_map(fit)
  catalog <- parameter_catalog(fit)
  resolve <- function(name) parameter_catalog_resolve(catalog, name)

  sd <- parameter_prior_density(fit, resolve("(mu) sd(intercept)"))
  expect_identical(attr(sd, "adaptive_evaluation")$kind, "allocation_product")
  expect_equal(sd$points$p[sd$points$x == 0], .6, tolerance = 1e-12)
  ordinate <- prior_density_ordinate(sd, .4)
  expect_true(ordinate$exact)
  expect_equal(exp(ordinate$log_density), .4 * stats::dgamma(.4, 2, 2), tolerance = 1e-12)
  variance <- parameter_prior_density(fit, resolve("(mu) var(intercept)"))
  expect_equal(exp(prior_density_ordinate(variance, .16)$log_density),
               .4 * stats::dgamma(.4, 2, 2) / (2 * .4), tolerance = 1e-12)
  region <- list(intervals = matrix(c(0, 1), 1L), indicator = function(x) x > 0 & x <= 1)
  expect_equal(as.numeric(.prior_linear_density_region_probability(sd, region)),
               .4 * stats::pgamma(1, 2, 2), tolerance = 1e-10)

  mixed <- parameter_mixed_posterior(fit, resolve("(mu) sd(intercept)"))
  expect_equal(as.numeric(mixed), c(0, 1.5, 0, 1))
  atoms <- posterior_metadata(mixed, "atoms")
  expect_equal(as.numeric(atoms$locations[, 1L]), 0)
  expect_equal(atoms$mass, .5)
  included <- parameter_mixed_posterior(fit, resolve("(mu) sd(intercept)"), conditional = TRUE)
  expect_equal(as.numeric(included), c(1.5, 1))
  expect_true(posterior_atoms_free(included))
  expect_equal(
    exp(prior_density_ordinate(posterior_metadata(included, "prior_density"), .4)$log_density),
    stats::dgamma(.4, 2, 2), tolerance = 1e-12
  )

  # the inclusion indicator: Bernoulli(0.4) prior, atoms from the indicator
  inclusion <- parameter_prior_density(fit, resolve("(mu) allocation: inclusion(study)"))
  expect_equal(inclusion$points$x, c(0, 1))
  expect_equal(inclusion$points$p, c(.6, .4), tolerance = 1e-12)
  expect_identical(prior_density_ordinate(inclusion, 1)$behavior, "point_mass")
  indicator <- parameter_mixed_posterior(fit, resolve("(mu) allocation: inclusion(study)"))
  indicator_atoms <- posterior_metadata(indicator, "atoms")
  expect_equal(as.numeric(indicator_atoms$locations[, 1L]), c(0, 1))
  expect_equal(indicator_atoms$mass, c(.5, .5))
})

test_that("totals with an ungated component cannot be conditioned on inclusion", {


  # study and drug gated, site ungated: some component is always active, so
  # the inclusion event of the total is certain; a declared condition on the
  # study and drug gates would not describe the kept draws or the prior
  fit <- .allocation_prior_fit(
    sd = prior("gamma", list(2, 2)),
    alpha = c(1, 2, 3),
    inclusion = list(study = prior("spike", list(.5)), drug = prior("spike", list(.4)))
  )
  catalog <- parameter_catalog(fit)
  for(name in c("(mu) allocation: sd_total", "(mu) allocation: var_total")){
    expect_error(
      parameter_mixed_posterior(fit, parameter_catalog_resolve(catalog, name), conditional = TRUE),
      paste0(
        "The inclusion event of '", name, "' is unavailable: the quantity has ",
        "no inclusion gate. Use 'conditional = FALSE'."
      ),
      fixed = TRUE
    )
    total <- parameter_mixed_posterior(fit, parameter_catalog_resolve(catalog, name))
    expect_true(posterior_metadata(total, "condition")$averaged)
    expect_true(posterior_atoms_free(total))
  }
  # a gated component of the same allocation still conditions on its gate
  study <- parameter_mixed_posterior(
    fit, parameter_catalog_resolve(catalog, "(mu) study: sd(intercept)"), conditional = TRUE
  )
  expect_identical(
    posterior_metadata(study, "condition")$conditional,
    "mu__xRE_ALLOCx_allocation__include_study_indicator"
  )

  # with every component gated the event is the OR of the gates
  gated <- .allocation_prior_fit(
    sd = prior("gamma", list(2, 2)),
    alpha = c(1, 2),
    inclusion = list(study = prior("spike", list(.5)), drug = prior("spike", list(.4)))
  )
  total <- parameter_mixed_posterior(
    gated, parameter_catalog_resolve(parameter_catalog(gated), "(mu) allocation: sd_total"),
    conditional = TRUE
  )
  expect_identical(
    posterior_metadata(total, "condition")[c("conditional", "conditional_rule", "averaged")],
    list(
      conditional = c("mu__xRE_ALLOCx_allocation__include_study_indicator",
                      "mu__xRE_ALLOCx_allocation__include_drug_indicator"),
      conditional_rule = "OR",
      averaged = FALSE
    )
  )
})

test_that("allocation components with equal sanitized labels keep their own draws", {

  # distinct public labels 'a-b' and 'a b' share one sanitized summary key
  allocation_fit <- function(public_names){
    compiled <- JAGS_formula(
      ~ 1 + random(1 | study, name = "study", covariance = "diag") +
        random(1 | drug, name = "drug", covariance = "diag"),
      "mu",
      data.frame(
        study = factor(c("s1", "s1", "s2", "s2")),
        drug = factor(c("a", "b", "a", "b"))
      ),
      prior_list = list(intercept = prior("normal", list(0, 1))),
      prior_random = prior_random(allocation = random_variance_allocation(
        name = "allocation",
        terms = c(study = "study", drug = "drug"),
        component_names = public_names,
        sd = prior("gamma", list(2, 2)),
        weights = prior("dirichlet", list(alpha = c(2, 3)))
      ))
    )
    allocation <- compiled$formula_design$random_allocations[[1L]]
    samples <- rbind(c(2, 0.25, 0.75), c(2, 0.40, 0.60))
    colnames(samples) <- c(
      allocation$source_node,
      paste0(allocation$weight_name, "[", 1:2, "]")
    )
    fit <- structure(
      list(mcmc = coda::mcmc.list(coda::mcmc(samples)), sample = nrow(samples)),
      class = "BayesTools_fit"
    )
    attr(fit, "prior_list") <- compiled$prior_list
    attr(fit, "formula_design") <- list(mu = compiled$formula_design)
    attach_test_parameter_map(fit)
  }
  proportions <- function(fit){
    samples <- JAGS_estimates_table(
      fit, random_effects_summary = "standard", return_samples = TRUE
    )
    as.matrix(samples)[, grepl("var_prop", colnames(samples), fixed = TRUE)]
  }

  for(public_names in list(c("study", "drug"), c("a-b", "a b"))){
    fit <- allocation_fit(public_names)
    quantities <- parameter_catalog(fit)$quantities
    quantities <- quantities[quantities$quantity == "var_prop", ]
    summary_keys <- vapply(quantities$extraction_key, `[[`, character(1L), "summary_name")
    expect_false(anyDuplicated(summary_keys) > 0L, info = paste(public_names, collapse = " "))

    expected <- cbind(c(0.25, 0.40), c(0.75, 0.60))
    colnames(expected) <- paste0("(mu) allocation: var_prop(", public_names, ")")
    table_samples <- proportions(fit)
    expect_identical(colnames(table_samples), colnames(expected))
    expect_equal(unname(table_samples), unname(expected))

    posterior <- random_effects_summary_posterior(fit, "var_prop", n_prior_points = 64)
    expect_identical(names(posterior), colnames(expected))
    expect_equal(as.numeric(posterior[[1L]]), expected[, 1L])
    expect_equal(as.numeric(posterior[[2L]]), expected[, 2L])
  }
})

test_that("the indicator columns of a logical-by-continuous term are labelled by level", {


  # `flag:x` without the margin `x` in the block is coded by two indicator
  # columns (flagFALSE:x, flagTRUE:x) that share the SD of the term; the
  # correlations of a correlated block name each of them by its level cell
  df <- data.frame(
    x = rep(c(-1, 0, 1, 2), 12),
    flag = rep(c(TRUE, FALSE, FALSE), 16),
    id = factor(rep(paste0("s", 1:8), each = 6))
  )
  # the carrier monitors the correlation matrix and its Cholesky factor of the
  # four columns, with distinct correlations
  correlation <- matrix(c(
    1.0, 0.4, 0.2, -0.3,
    0.4, 1.0, 0.1, 0.5,
    0.2, 0.1, 1.0, 0.6,
    -0.3, 0.5, 0.6, 1.0
  ), 4L, 4L)
  # R coding: the logical of flag:x (without x) is coded by its two levels,
  # whose slope columns share the SD of the term
  flag_carrier <- function(formula_scale = NULL){
    result <- JAGS_formula(
      R_coded(~ 1 + x + flag + (1 + flag + flag:x | id)), "mu", df,
      prior_list = list(
        intercept = prior("normal", list(0, 1)),
        x = prior("normal", list(0, 1)),
        flag = prior("normal", list(0, 1))
      ),
      formula_scale = formula_scale,
      prior_random = prior_random(id = random_block(
        sd = prior("gamma", list(2, 2)),
        cor = prior_lkj(eta = 2),
        monitor = random_monitor(latent = FALSE, coefficients = FALSE, correlation = TRUE)
      ))
    )
    term <- result$formula_design$random_effects[[1L]]
    matrix_names <- outer(1:4, 1:4, function(row, column){
      paste0(term$parameter_stem, "_xRE_CORx_R[", row, ",", column, "]")
    })
    values <- c(
      mu_intercept = 0, mu_x = 0, mu_flag = 0,
      stats::setNames(c(0.5, 1, 1.5), unique(term$sd_parameter_names)),
      stats::setNames(as.vector(correlation), as.vector(matrix_names)),
      stats::setNames(
        as.vector(t(chol(correlation))),
        as.vector(BayesTools:::.bt_random_effect_cholesky_names(term, 4L))
      )
    )
    posterior <- matrix(rep(values, 6L), nrow = 6L, byrow = TRUE, dimnames = list(NULL, names(values)))
    fit <- structure(
      list(
        mcmc = coda::mcmc.list(coda::mcmc(posterior)),
        sample = nrow(posterior),
        monitor = colnames(posterior)
      ),
      class = "BayesTools_fit"
    )
    attr(fit, "prior_list") <- result$prior_list
    attr(fit, "formula_design") <- list(mu = result$formula_design)
    attr(fit, "formula_scale") <- list(mu = result$formula_scale)
    list(term = term, posterior = posterior, fit = attach_test_parameter_map(fit))
  }
  carrier <- flag_carrier()
  term <- carrier$term
  posterior <- carrier$posterior
  fit <- carrier$fit
  expect_identical(term$raw_column_names, c("(Intercept)", "flagTRUE", "flagFALSE:x", "flagTRUE:x"))
  expect_identical(
    BayesTools:::.bt_random_effect_summary_column_components(term),
    c("intercept", "flag", "flag[FALSE]:x", "flag[TRUE]:x")
  )

  # the map builds with unique names; the shared SD keeps the label of its term
  catalog <- parameter_catalog(fit)
  names <- catalog$quantities$canonical_name
  expect_false(anyDuplicated(names) > 0L)
  expected <- c(
    "(mu) sd(intercept)", "(mu) sd(flag)", "(mu) sd(flag:x)",
    "(mu) cor(intercept,flag)", "(mu) cor(intercept,flag[FALSE]:x)",
    "(mu) cor(intercept,flag[TRUE]:x)", "(mu) cor(flag,flag[FALSE]:x)",
    "(mu) cor(flag,flag[TRUE]:x)", "(mu) cor(flag[FALSE]:x,flag[TRUE]:x)"
  )
  expect_true(all(expected %in% names))
  expect_identical(sum(startsWith(names, "(mu) sd(")), 3L)
  expect_identical(sum(startsWith(names, "(mu) cor(")), 6L)

  # tables, draws and correlations work
  table <- JAGS_estimates_table(fit, remove_diagnostics = TRUE)
  expect_true(all(expected %in% rownames(table)))
  columns <- c(intercept = 1L, flag = 2L, "flag[FALSE]:x" = 3L, "flag[TRUE]:x" = 4L)
  for(pair in utils::combn(names(columns), 2L, simplify = FALSE)){
    draws <- parameter_draws(
      fit, parameter_catalog_resolve(catalog, paste0("(mu) cor(", pair[1L], ",", pair[2L], ")"))
    )
    expect_equal(
      as.numeric(as.matrix(draws)),
      rep(correlation[columns[[pair[1L]]], columns[[pair[2L]]]], nrow(posterior)),
      tolerance = 1e-12, info = paste(pair, collapse = ",")
    )
    expect_equal(
      unname(table[paste0("(mu) cor(", pair[1L], ",", pair[2L], ")"), "Mean"]),
      correlation[columns[[pair[1L]]], columns[[pair[2L]]]], tolerance = 1e-12
    )
  }
  expect_equal(unname(table["(mu) sd(flag:x)", "Mean"]), 1.5, tolerance = 1e-12)

  # with a scaled x the indicator columns are both divided by sd(x): one common
  # rescaling certifies their shared SD also in the correlated block, and the
  # original-scale requests return it
  scaled <- flag_carrier(list(x = TRUE))$fit
  expect_true(all(expected %in% parameter_catalog(scaled)$quantities$canonical_name))
  fitted_table <- JAGS_estimates_table(scaled, remove_diagnostics = TRUE)
  expect_identical(rownames(fitted_table), c("(mu) intercept", "(mu) x", "(mu) flag", expected))
  expect_length(attr(fitted_table, "warnings"), 0L)
  expect_equal(as.data.frame(fitted_table)[expected, "Mean"],
               as.data.frame(table)[expected, "Mean"], tolerance = 1e-12)
  raw <- JAGS_estimates_table(scaled, remove_diagnostics = TRUE, random_effects_summary = "raw")
  expect_equal(
    unname(as.data.frame(raw)[grep("sd(", rownames(raw), fixed = TRUE), "Mean"]),
    c(0.5, 1, 1.5), tolerance = 1e-12
  )
  # every row keeps its original-scale value (the exact map of the block applied
  # to the fitted covariance)
  original_table <- JAGS_estimates_table(scaled, transform_scaled = TRUE, remove_diagnostics = TRUE)
  original <- stats::setNames(as.data.frame(original_table)[expected, "Mean"], expected)
  expect_false(anyNA(original))
  expect_length(attr(original_table, "footnotes"), 0L)
  scaled_design <- attr(scaled, "formula_design")$mu
  A <- BayesTools:::.bt_formula_unscale_design_transform(
    BayesTools:::.bt_random_effect_unscale_design_spec(scaled_design$random_effects[[1L]], scaled_design$source_data),
    attr(scaled, "formula_scale")$mu, "mu"
  )$matrix
  tau <- c(0.5, 1, 1.5, 1.5)
  original_covariance <- A %*% (diag(tau) %*% correlation %*% diag(tau)) %*% t(A)
  expect_equal(unname(original[c("(mu) sd(intercept)", "(mu) sd(flag)", "(mu) sd(flag:x)")]),
               unname(sqrt(diag(original_covariance))[1:3]), tolerance = 1e-12)
  expect_equal(unname(sqrt(diag(original_covariance))[3]), unname(sqrt(diag(original_covariance))[4]),
               tolerance = 1e-12)
  original_correlation <- stats::cov2cor(original_covariance)
  for(pair in utils::combn(names(columns), 2L, simplify = FALSE)){
    label <- paste0("(mu) cor(", pair[1L], ",", pair[2L], ")")
    expect_equal(unname(original[label]), original_correlation[columns[[pair[1L]]], columns[[pair[2L]]]],
                 tolerance = 1e-12, info = label)
  }
  # the accessors return the same original-scale values
  sd_draws <- parameter_draws(
    scaled, parameter_catalog_resolve(parameter_catalog(scaled), "(mu) sd(flag:x)")
  )
  expect_equal(as.numeric(as.matrix(sd_draws)), rep(unname(original[["(mu) sd(flag:x)"]]), 6L),
               tolerance = 1e-12)
  correlation_draws <- parameter_draws(
    scaled, parameter_catalog_resolve(parameter_catalog(scaled), "(mu) cor(intercept,flag[TRUE]:x)")
  )
  expect_equal(as.numeric(as.matrix(correlation_draws)),
               rep(unname(original[["(mu) cor(intercept,flag[TRUE]:x)"]]), 6L), tolerance = 1e-12)
  expect_no_error(transform_scale_samples(scaled))

  # a diagonal block keeps the label of the shared SD
  diagonal <- JAGS_formula(
    ~ 1 + x + flag + diag(1 + flag + flag:x | id), "mu", df,
    prior_list = list(
      intercept = prior("normal", list(0, 1)),
      x = prior("normal", list(0, 1)),
      flag = prior("normal", list(0, 1))
    ),
    prior_random = prior_random(id = random_block(
      sd = prior("gamma", list(2, 2)),
      monitor = random_monitor(latent = FALSE, coefficients = FALSE, correlation = FALSE)
    ))
  )
  diagonal_posterior <- BayesTools:::.generate_prior_sample_matrix(diagonal$prior_list, 6L, seed = 1)
  diagonal_fit <- structure(
    list(
      mcmc = coda::mcmc.list(coda::mcmc(diagonal_posterior)),
      sample = nrow(diagonal_posterior),
      monitor = colnames(diagonal_posterior)
    ),
    class = "BayesTools_fit"
  )
  attr(diagonal_fit, "prior_list") <- diagonal$prior_list
  attr(diagonal_fit, "formula_design") <- list(mu = diagonal$formula_design)
  attr(diagonal_fit, "formula_scale") <- list(mu = diagonal$formula_scale)
  diagonal_names <- parameter_catalog(attach_test_parameter_map(diagonal_fit))$quantities$canonical_name
  expect_true(all(c("(mu) sd(intercept)", "(mu) sd(flag)", "(mu) sd(flag:x)") %in% diagonal_names))
  expect_false(any(grepl("cor(", diagonal_names, fixed = TRUE)))
})

test_that("conditioning a nested total uses its parent gates and refuses both gate kinds", {


  # RoBMA's structure: a gated parent allocation split into study and paper
  # SDs. A total is conditioned on its parent-allocation gates; a total whose
  # components all have inclusion gates and which also has parent gates
  # combines two kinds of gates and is refused.
  columns <- colnames(coda::as.mcmc.list(.nested_allocation_gate_split_fit(n = 1L))[[1L]])
  parent_gate <- grep("heterogeneity.*indicator", columns, value = TRUE)
  expect_length(parent_gate, 1L)
  draws <- stats::setNames(list(c(1, 0, 1, 1)), parent_gate)
  total_name <- "(mu) component_1_split: sd_total"
  resolve <- function(fit){
    parameter_catalog_resolve(parameter_catalog(fit), total_name)
  }

  # components without gates: some component is always active, the event is
  # the parent gate
  ungated <- .nested_allocation_gate_split_fit(draws = draws)
  kept <- parameter_mixed_posterior(ungated, resolve(ungated), conditional = TRUE)
  expect_length(kept, 3L)
  expect_identical(
    posterior_metadata(kept, "condition")[c("conditional", "conditional_rule", "averaged")],
    list(conditional = parent_gate, conditional_rule = "AND", averaged = FALSE)
  )
  expect_length(parameter_mixed_posterior(ungated, resolve(ungated)), 4L)

  # every component gated, and the parent gate: refused, the unconditional
  # total is available
  split_inclusion <- list(study = prior("spike", list(.3)), paper = prior("spike", list(.6)))
  split_gates <- grep(
    "component_1_split.*(study|paper).*indicator",
    colnames(coda::as.mcmc.list(.nested_allocation_gate_split_fit(split_inclusion = split_inclusion, n = 1L))[[1L]]),
    value = TRUE
  )
  expect_length(split_gates, 2L)
  gated <- .nested_allocation_gate_split_fit(
    split_inclusion = split_inclusion,
    draws = c(draws, stats::setNames(list(c(1, 1, 0, 1), c(0, 1, 1, 1)), split_gates))
  )
  expect_error(
    parameter_mixed_posterior(gated, resolve(gated), conditional = TRUE),
    paste0(
      "The inclusion event of '", total_name, "' is unavailable: it combines ",
      "parent-allocation and component inclusion gates. Use 'conditional = FALSE'."
    ),
    fixed = TRUE
  )
  expect_error(parameter_support(gated, resolve(gated), conditional = TRUE),
               class = "BayesTools_inclusion_event_unavailable")
  expect_length(parameter_mixed_posterior(gated, resolve(gated)), 4L)
})

test_that("inclusion quantities follow the SD and allocation label conventions", {


  data <- data.frame(
    id = factor(rep(paste0("s", 1:4), each = 6L)),
    x = rep(c(-1, 0, 1), 8L),
    f3 = factor(rep(c("a", "b", "c"), 8L)),
    h3 = factor(rep(c("u", "v"), each = 3L, length.out = 24L)),
    study = factor(rep(c("s1", "s2"), each = 12L)),
    drug = factor(rep(c("a", "b"), 12L)),
    site = factor(rep(c("x", "y", "z"), 8L))
  )
  carrier <- function(formula, prior_random){
    result <- JAGS_formula(
      formula, "mu", data,
      prior_list = list(intercept = prior("normal", list(0, 1))),
      prior_random = prior_random
    )
    posterior <- BayesTools:::.generate_prior_sample_matrix(result$prior_list, 4L, seed = 1)
    fit <- structure(
      list(
        mcmc = coda::mcmc.list(coda::mcmc(posterior)),
        sample = nrow(posterior),
        monitor = colnames(posterior)
      ),
      class = "BayesTools_fit"
    )
    attr(fit, "prior_list") <- result$prior_list
    attr(fit, "formula_design") <- list(mu = result$formula_design)
    attr(fit, "formula_scale") <- list(mu = result$formula_scale)
    attach_test_parameter_map(fit)
  }
  inclusion_names <- function(fit){
    quantities <- parameter_catalog(fit)$quantities
    quantities$canonical_name[quantities$quantity == "inclusion"]
  }
  slab <- prior_spike_and_slab(
    prior("normal", list(0, 1), list(0, Inf)),
    prior_inclusion = prior("beta", list(1, 1))
  )
  monitor <- random_monitor(latent = FALSE, coefficients = FALSE, correlation = FALSE)

  # an SD shared by all the columns of the block
  shared <- carrier(
    ~ 1 + id(1 + x | id), prior_random(id = random_block(sd = slab, monitor = monitor))
  )
  expect_identical(inclusion_names(shared), "(mu) inclusion(sd)")

  # the SD of a term, and of an interaction (no backend names or cell lists)
  terms <- carrier(
    ~ 1 + diag(1 + x + f3 * h3 | id),
    prior_random(id = random_block(sd = slab, monitor = monitor))
  )
  expect_setequal(
    inclusion_names(terms),
    paste0("(mu) inclusion(sd(", c("intercept", "x", "f3", "h3", "f3:h3"), "))")
  )
  expect_false(any(grepl("__xXx__|, ", inclusion_names(terms))))
  # a mixture prior names its components
  mixture <- carrier(
    ~ 1 + diag(1 + f3:h3 | id),
    prior_random(id = random_block(
      sd = prior_mixture(list(prior("spike", list(0)), prior("gamma", list(2, 2))),
                         is_null = c(TRUE, FALSE), components = c("null", "alt")),
      monitor = monitor
    ))
  )
  expect_true("(mu) inclusion(sd(f3:h3)[alt])" %in% inclusion_names(mixture))
  expect_false(any(grepl("__xXx__", inclusion_names(mixture), fixed = TRUE)))

  # the inclusion of an allocation component with an unnamed term takes its
  # public component name, as the variance proportion does
  result <- JAGS_formula(
    ~ 1 + random(1 | study, name = "study", covariance = "diag") +
      random(1 | drug, name = "drug", covariance = "diag") +
      random(1 | site, name = "site", covariance = "diag"),
    "mu", data,
    prior_list = list(intercept = prior("normal", list(0, 1))),
    prior_random = prior_random(allocation = random_variance_allocation(
      name = "allocation", terms = c("study", "drug", "site"),
      component_names = c("Study", "Drug", "Site"),
      sd = prior("gamma", list(2, 2)),
      weights = prior("dirichlet", list(alpha = c(1, 2, 3))),
      inclusion = list(study = prior("spike", list(0.5)), drug = prior("spike", list(0.4)))
    ))
  )
  design <- result$formula_design$random_allocations[[1L]]
  gates <- vapply(design$inclusion, `[[`, character(1), "indicator_name")
  columns <- c(
    design$source_node,
    paste0(design$weight_name, "[", 1:3, "]"),
    gates
  )
  samples <- matrix(1 / 3, nrow = 4L, ncol = length(columns), dimnames = list(NULL, columns))
  samples[, design$source_node] <- 1
  samples[, gates] <- 1
  allocation <- structure(
    list(mcmc = coda::mcmc.list(coda::mcmc(samples)), sample = nrow(samples)),
    class = "BayesTools_fit"
  )
  attr(allocation, "prior_list") <- result$prior_list
  attr(allocation, "formula_design") <- list(mu = result$formula_design)
  allocation <- attach_test_parameter_map(allocation)
  names <- parameter_catalog(allocation)$quantities$canonical_name
  expect_true(all(c(
    "(mu) allocation: var_prop(Study)", "(mu) allocation: inclusion(Study)",
    "(mu) allocation: var_prop(Drug)", "(mu) allocation: inclusion(Drug)"
  ) %in% names))
  expect_false("(mu) allocation: inclusion(study)" %in% names)
})

test_that("spike-and-slab scalar correlations follow the SD inclusion conventions", {


  data <- data.frame(
    id = factor(rep(paste0("s", 1:5), each = 4L)),
    t = factor(rep(1:4, 5L))
  )
  sd_prior <- prior("normal", list(0, 1), list(0, Inf))
  monitor <- random_monitor(latent = FALSE, coefficients = FALSE, correlation = FALSE)
  # prior draws carry the indicator, inclusion probability, and slab variable
  # of the correlation prior, as a fit monitors them
  carrier <- function(structure, cor_scale, cor = NULL){
    # (a raw-scale slab within the CS support of four columns)
    if(is.null(cor)) cor <- prior_spike_and_slab(
      if(identical(cor_scale, "cor")){
        prior("normal", list(0, 0.5), list(-1 / 3, 1))
      }else{
        prior("normal", list(0, 0.5))
      },
      prior_inclusion = prior("beta", list(1, 1))
    )
    result <- JAGS_formula(
      stats::as.formula(paste0("~ 1 + ", structure, "(t | id)")), "mu", data,
      prior_list = list(intercept = prior("normal", list(0, 1))),
      prior_random = prior_random(id = random_block(
        covariance = random_covariance(sd = sd_prior, cor = cor, cor_scale = cor_scale),
        monitor = monitor
      ))
    )
    posterior <- BayesTools:::.generate_prior_sample_matrix(result$prior_list, 40L, seed = 1)
    fit <- structure(
      list(
        mcmc = coda::mcmc.list(coda::mcmc(posterior)),
        sample = nrow(posterior),
        monitor = colnames(posterior)
      ),
      class = "BayesTools_fit"
    )
    attr(fit, "prior_list") <- result$prior_list
    attr(fit, "formula_design") <- list(mu = result$formula_design)
    attr(fit, "formula_scale") <- list(mu = result$formula_scale)
    attach_test_parameter_map(fit)
  }
  backend <- "_(?:indicator|inclusion|variable)$|_xREx__|_rho"

  for(case in list(c("ar1", "fisher_z"), c("hcs", "fisher_z"),
                   c("ar1", "logit"), c("cs", "cor"))){
    fit <- carrier(case[1L], case[2L])
    prior_name <- paste0("mu__xREx__id_", switch(
      case[2L], fisher_z = "rho_z", logit = "rho_logit", cor = "rho"
    ))
    indicator <- as.numeric(as.matrix(coda::as.mcmc.list(fit))[, paste0(prior_name, "_indicator")])
    expect_true(any(indicator == 0) && any(indicator == 1))

    # the inference row is the correlation of the block, as `id: sd(x)` for SDs
    inference <- JAGS_inference_table(fit)
    expect_identical(rownames(inference), "(mu) id: cor")
    expect_equal(inference[["post_prob"]], mean(indicator))

    # the inclusion is a semantic quantity; its backend nodes are internal
    quantities <- parameter_catalog(fit)$quantities
    expect_identical(
      quantities$canonical_name[quantities$quantity == "inclusion"],
      "(mu) inclusion(cor)"
    )
    expect_false(any(grepl(backend, quantities$canonical_name[!quantities$internal])))
    inclusion <- parameter_catalog_resolve(parameter_catalog(fit), "(mu) inclusion(cor)")
    expect_equal(as.numeric(as.matrix(parameter_draws(fit, inclusion))[, 1L]), indicator)

    for(summary in c("standard", "full")){
      for(transform_scaled in c(FALSE, TRUE)){
        estimates <- JAGS_estimates_table(
          fit,
          random_effects_summary = summary,
          transform_scaled = transform_scaled
        )
        expect_true(all(c("(mu) inclusion(cor)", "(mu) cor") %in% rownames(estimates)))
        expect_false(any(grepl(backend, rownames(estimates))))
        expect_equal(as.numeric(estimates["(mu) inclusion(cor)", "Mean"]), mean(indicator))
      }
    }
    raw <- JAGS_estimates_table(fit, random_effects_summary = "raw")
    expect_true("(mu) id: cor (inclusion)" %in% rownames(raw))
    expect_false(any(grepl(backend, rownames(raw))))

    # the prior listing names the scale the prior is specified on
    scale_label <- switch(
      case[2L], fisher_z = "cor (Fisher z)", logit = "cor (logit)", cor = "cor"
    )
    model <- list(
      fit = fit,
      inference = list(m_number = 1, marglik = 0, prior_prob = 1, post_prob = 1, inclusion_BF = 1)
    )
    prior_rows <- unlist(model_summary_table(model)[, 4L])
    expect_true(any(startsWith(prior_rows, paste0("(mu) id: ", scale_label, " ~ "))))

    # conditional summaries condition the correlation on its inclusion event
    cor_draws <- as.numeric(as.matrix(parameter_draws(
      fit,
      parameter_catalog_resolve(parameter_catalog(fit), "(mu) cor")
    ))[, 1L])
    conditional <- JAGS_estimates_table(fit, conditional = TRUE)
    expect_equal(
      as.numeric(conditional["(mu) cor", "Mean"]),
      mean(cor_draws[indicator == 1])
    )

    # parameter_mixed_posterior(conditional = TRUE) keeps those draws (the rows of
    # the conditional summary), names the component indicator as the gate of the
    # event, and restricts the prior of the correlation to the slab, on the scale
    # of the correlation
    selection <- parameter_catalog_resolve(parameter_catalog(fit), "(mu) cor")
    mixed <- parameter_mixed_posterior(fit, selection, conditional = TRUE)
    expect_equal(as.numeric(mixed), cor_draws[indicator == 1])
    expect_identical(BayesTools:::.bt_meta_get(mixed, "draw_index"), which(indicator == 1))
    expect_equal(
      as.numeric(conditional["(mu) cor", c("Mean", "SD", "0.025", "0.5", "0.975")]),
      c(mean(mixed), stats::sd(mixed), stats::quantile(mixed, c(0.025, 0.5, 0.975), names = FALSE)),
      tolerance = 1e-12
    )
    condition <- posterior_metadata(mixed, "condition")
    expect_identical(condition$conditional, paste0(prior_name, "_indicator"))
    expect_identical(condition$conditional_rule, "AND")
    expect_false(condition$averaged)
    expect_true(posterior_atoms_free(mixed))
    expect_false(posterior_atoms_free(parameter_mixed_posterior(fit, selection)))
    density <- posterior_metadata(mixed, "prior_density")
    expect_identical(nrow(density$points), 0L)
    at <- c(-0.3, 0.1, 0.6)
    transform <- parameter_transform(fit, selection)
    # (the CS and HCS correlations of four columns lie in (-1/3, 1))
    lower <- if(case[1L] %in% c("cs", "hcs")) -1 / 3 else -1
    expected <- if(identical(case[2L], "cor")){
      # the normal slab truncated to the support of the correlation
      stats::dnorm(at, 0, 0.5, log = TRUE) -
        log(stats::pnorm(1, 0, 0.5) - stats::pnorm(lower, 0, 0.5))
    }else{
      z <- parameter_transform_inverse(at, transform)
      mass <- if(identical(case[2L], "fisher_z")) 1 - stats::pnorm(atanh(lower), 0, 0.5) else 1
      stats::dnorm(z, 0, 0.5, log = TRUE) - log(parameter_transform_jacobian(z, transform)) -
        log(mass)
    }
    grid <- density$density
    n_grid <- length(grid$x)
    expect_equal(stats::approx(grid$x, grid$y, xout = at)$y, exp(expected), tolerance = 1e-3)
    expect_equal(sum(diff(grid$x) * (grid$y[-1L] + grid$y[-n_grid]) / 2), 1, tolerance = 1e-3)
    if(!identical(case[2L], "logit")){
      expect_equal(
        vapply(at, function(value) prior_density_ordinate(density, value)$log_density, numeric(1)),
        expected,
        tolerance = 1e-8
      )
    }

    # the one-call test of the fit equals the three-step extraction exactly
    # (a point value where the scale has an exact ordinate; the bounded logit
    # has none)
    for(statement in c("(mu) cor > 0.1", if(!identical(case[2L], "logit")) "(mu) cor = 0.2")){
      one_call <- hypothesis_BF(fit, statement, conditional = TRUE, seed = 1)
      manual   <- hypothesis_BF(
        mixed, hypothesis = sub("(mu) cor", "`(mu) cor`", statement, fixed = TRUE), seed = 1
      )
      expect_identical(attr(one_call, "raw_log_BF"), attr(manual, "raw_log_BF"),
                       info = paste(case, statement))
      expect_true(is.finite(attr(one_call, "raw_log_BF")), info = paste(case, statement))
    }
    # a point null at the spike stops without conditional = TRUE
    expect_error(hypothesis_BF(fit, "(mu) cor = 0", conditional = FALSE),
                 class = "BayesTools_point_mass_at_null", info = paste(case, collapse = " "))
  }

  # a null/alternative mixture names its components, as mixture SD priors do
  mixture <- carrier("ar1", "fisher_z", cor = prior_mixture(
    list(prior("spike", list(0)), prior("normal", list(0, 0.5))),
    is_null = c(TRUE, FALSE)
  ))
  expect_identical(rownames(JAGS_inference_table(mixture)), "(mu) id: cor")
  quantities <- parameter_catalog(mixture)$quantities
  expect_setequal(
    quantities$canonical_name[quantities$quantity == "inclusion"],
    c("(mu) inclusion(cor[null])", "(mu) inclusion(cor[alternative])")
  )
  expect_false(any(grepl(backend, quantities$canonical_name[!quantities$internal])))
  expect_false(any(grepl(backend, rownames(JAGS_estimates_table(mixture)))))
  expect_true("(mu) id: cor (inclusion)" %in%
                rownames(JAGS_estimates_table(mixture, random_effects_summary = "raw")))

  # its inclusion event is the 'alternative' component: the conditional summary
  # and parameter_mixed_posterior(conditional = TRUE) keep the same draws
  mixture_selection <- parameter_catalog_resolve(parameter_catalog(mixture), "(mu) cor")
  mixture_indicator <- as.numeric(as.matrix(coda::as.mcmc.list(mixture))[, "mu__xREx__id_rho_z_indicator"])
  expect_true(all(mixture_indicator %in% 1:2) && any(mixture_indicator == 1))
  mixture_draws <- as.numeric(as.matrix(parameter_draws(mixture, mixture_selection))[, 1L])
  mixture_conditional <- parameter_mixed_posterior(mixture, mixture_selection, conditional = TRUE)
  expect_equal(as.numeric(mixture_conditional), mixture_draws[mixture_indicator == 2])
  expect_equal(
    as.numeric(JAGS_estimates_table(mixture, conditional = TRUE)["(mu) cor", "Mean"]),
    mean(mixture_conditional)
  )
  expect_identical(posterior_metadata(mixture_conditional, "condition")$conditional,
                   "mu__xREx__id_rho_z_indicator")
  expect_true(posterior_atoms_free(mixture_conditional))
  # the inclusion indicators of its components are no quantities of an event
  expect_error(
    parameter_mixed_posterior(
      mixture, parameter_catalog_resolve(parameter_catalog(mixture), "(mu) inclusion(cor[alternative])"),
      conditional = TRUE
    ),
    "it is the inclusion indicator of a component of its prior",
    fixed = TRUE
  )
})

test_that("parameter_mixed_posterior conditions on a monitored component indicator only", {

  set.seed(1)
  indicator <- stats::rbinom(100L, 1, 0.5)
  point_fit <- function(monitor_indicator){
    draws <- cbind(
      theta           = ifelse(indicator == 1, stats::rnorm(100L), 0),
      theta_indicator = indicator
    )
    if(!monitor_indicator){
      draws <- draws[, "theta", drop = FALSE]
    }
    .parameter_catalog_test_fit(
      coda::mcmc.list(coda::mcmc(draws)),
      list(theta = prior_spike_and_slab(
        prior("normal", list(0, 1)), prior_inclusion = prior("spike", list(0.5))
      ))
    )
  }

  monitored <- point_fit(TRUE)
  selection <- parameter_catalog_resolve(parameter_catalog(monitored), "theta")
  mixed <- parameter_mixed_posterior(monitored, selection, conditional = TRUE)
  expect_length(mixed, sum(indicator == 1))
  expect_identical(posterior_metadata(mixed, "condition")$conditional, "theta_indicator")
  expect_true(posterior_atoms_free(mixed))

  # without the indicator in the draws the point states are unknown: no atoms
  # are declared, and the inclusion event cannot be identified
  unmonitored <- point_fit(FALSE)
  selection <- parameter_catalog_resolve(parameter_catalog(unmonitored), "theta")
  expect_null(posterior_metadata(parameter_mixed_posterior(unmonitored, selection), "atoms"))
  expect_error(
    parameter_mixed_posterior(unmonitored, selection, conditional = TRUE),
    paste0("The inclusion event of 'theta' is unavailable: the component indicator of ",
           "its prior is not monitored (the point components are not in the draws). ",
           "Use 'conditional = FALSE'."),
    fixed = TRUE
  )
})

test_that("conditional point-component posteriors declare the support of the restricted prior", {

  # A spike at 0 and a slab bounded away from it: the unconditional support
  # reaches down to the spike, the conditional draws never do. The KDE of a
  # point test reflects at exact interval bounds only, so a conditional posterior
  # that kept the unconditional support gives another Bayes factor.
  slab_fit <- function(structure = "id", cor_scale = "fisher_z", n = 1000L){
    data <- data.frame(id = factor(rep(1:5, each = 4L)), t = factor(rep(1:4, 5L)))
    inclusion <- prior("spike", list(0.5))
    covariance <- if(identical(structure, "id")){
      random_covariance(sd = prior_spike_and_slab(prior("uniform", list(1, 2)),
                                                  prior_inclusion = inclusion))
    }else{
      random_covariance(
        sd        = prior("gamma", list(2, 2)),
        cor       = prior_spike_and_slab(prior("uniform", list(0.2, 0.8)),
                                         prior_inclusion = inclusion),
        cor_scale = cor_scale
      )
    }
    formula <- if(identical(structure, "id")) ~ 1 + id(1 | id) else
      stats::as.formula(paste0("~ 1 + ", structure, "(t | id)"))
    compiled <- JAGS_formula(
      formula, "mu", data,
      prior_list   = list(intercept = prior("normal", list(0, 1))),
      prior_random = prior_random(id = random_block(
        covariance = covariance,
        monitor = random_monitor(latent = FALSE, coefficients = FALSE, correlation = FALSE)
      ))
    )
    draws <- BayesTools:::.generate_prior_sample_matrix(compiled$prior_list, n, seed = 42)
    .parameter_catalog_test_fit(
      coda::mcmc.list(coda::mcmc(draws)), compiled$prior_list,
      list(mu = compiled$formula_design), list(mu = compiled$formula_scale)
    )
  }
  support_of <- function(x) posterior_metadata(x, "support")
  expect_interval_support <- function(support, bounds, info){
    expect_equal(support$bounds, bounds, tolerance = 1e-12, info = info)
    expect_length(support$points, 0L)
    expect_true(support$exact, info = info)
    expect_identical(support$type, "interval", info = info)
  }
  # the Bayes factor of a point test on the conditional draws of a fit, against
  # the same draws with the support declared by hand (from the slab, not from
  # the catalog) and with the unconditional support of the catalog
  hand_bayes_factors <- function(fit, name, conditional, bounds, value, components = TRUE){
    selection <- parameter_catalog_resolve(parameter_catalog(fit), name)
    one_call  <- attr(hypothesis_BF(
      fit, paste0(name, " = ", value), conditional = TRUE, seed = 1
    ), "raw_log_BF")
    quoted <- paste0("`", name, "` = ", value)
    hand   <- conditional
    posterior_metadata(hand, "support") <- posterior_support_attribute(bounds)
    stale  <- conditional
    posterior_metadata(stale, "support") <- support_of(parameter_mixed_posterior(fit, selection))
    # (the components of the draws declare the exact support of a single
    # continuous component, which the pooled ordinate is reflected at)
    if(!components) stale <- .bt_meta_set(stale, "components", NULL)
    c(
      one_call = one_call,
      hand     = attr(hypothesis_BF(hand, hypothesis = quoted, seed = 1), "raw_log_BF"),
      stale    = attr(hypothesis_BF(stale, hypothesis = quoted, seed = 1), "raw_log_BF")
    )
  }

  # an SD with a Uniform(1, 2) slab, and its variance
  fit <- slab_fit()
  for(name in c("(mu) sd", "(mu) var")){
    selection <- parameter_catalog_resolve(parameter_catalog(fit), name)
    mixed <- parameter_mixed_posterior(fit, selection, conditional = TRUE)
    bounds <- if(identical(name, "(mu) sd")) c(1, 2) else c(1, 4)
    expect_interval_support(support_of(mixed), bounds, name)
    expect_true(all(as.numeric(mixed) >= bounds[1L] & as.numeric(mixed) <= bounds[2L]), info = name)
    # the unconditional support still reaches the spike
    unconditional <- support_of(parameter_mixed_posterior(fit, selection))
    expect_identical(unconditional$bounds[1L], 0, info = name)
    expect_identical(unconditional$points, 0, info = name)
  }
  sd_selection <- parameter_catalog_resolve(parameter_catalog(fit), "(mu) sd")
  sd_mixed <- parameter_mixed_posterior(fit, sd_selection, conditional = TRUE)
  for(value in c(1, 1.01, 1.5)){
    log_bf <- hand_bayes_factors(fit, "(mu) sd", sd_mixed, c(1, 2), value)
    expect_identical(log_bf[["one_call"]], log_bf[["hand"]], info = as.character(value))
    # (an exact-interval KDE with reflection, from the prior object alone)
    expect_equal(
      log_bf[["one_call"]],
      attr(hypothesis_BF(as.numeric(sd_mixed), prior = prior("uniform", list(1, 2)),
                         hypothesis = paste0("x = ", value), parameter = "x", seed = 1),
           "raw_log_BF"),
      tolerance = 1e-8, info = as.character(value)
    )
  }
  # next to the bound the stale support gave a Bayes factor off by a factor of two
  near_bound <- hand_bayes_factors(fit, "(mu) sd", sd_mixed, c(1, 2), 1.01, components = FALSE)
  expect_gt(abs(near_bound[["stale"]] - near_bound[["hand"]]), 0.3)
  with_components <- hand_bayes_factors(fit, "(mu) sd", sd_mixed, c(1, 2), 1.01)
  expect_identical(with_components[["stale"]], with_components[["hand"]])

  # correlations with a Uniform(0.2, 0.8) slab on the sampling scale
  hand_bounds <- list(
    fisher_z = tanh(c(0.2, 0.8)),
    logit    = -1 + 2 * stats::plogis(c(0.2, 0.8)),
    cor      = c(0.2, 0.8)
  )
  for(cor_scale in names(hand_bounds)){
    fit <- slab_fit("ar1", cor_scale)
    selection <- parameter_catalog_resolve(parameter_catalog(fit), "(mu) cor")
    mixed <- parameter_mixed_posterior(fit, selection, conditional = TRUE)
    bounds <- hand_bounds[[cor_scale]]
    expect_interval_support(support_of(mixed), bounds, cor_scale)
    expect_true(all(as.numeric(mixed) >= bounds[1L] & as.numeric(mixed) <= bounds[2L]),
                info = cor_scale)
    expect_true(support_of(parameter_mixed_posterior(fit, selection))$bounds[1L] <= 0,
                info = cor_scale)
    # (the point ordinate of the bounded-logit scale is unavailable for any prior)
    if(!identical(cor_scale, "logit")){
      value <- bounds[1L] + 0.005
      log_bf <- hand_bayes_factors(fit, "(mu) cor", mixed, bounds, value, components = FALSE)
      expect_identical(log_bf[["one_call"]], log_bf[["hand"]], info = cor_scale)
      expect_gt(abs(log_bf[["stale"]] - log_bf[["hand"]]), 0.3)
      if(identical(cor_scale, "cor")){
        expect_equal(
          log_bf[["one_call"]],
          attr(hypothesis_BF(as.numeric(mixed), prior = prior("uniform", list(0.2, 0.8)),
                             hypothesis = paste0("x = ", value), parameter = "x", seed = 1),
               "raw_log_BF"),
          tolerance = 1e-8
        )
      }
    }
  }

  # a coefficient: the support of as_mixed_posteriors(conditional = ), whose
  # Bayes factor also equals that of the prior object
  set.seed(1)
  indicator <- stats::rbinom(400L, 1, 0.5)
  draws <- cbind(
    theta           = ifelse(indicator == 1, stats::runif(400L, 1, 2), 0),
    theta_indicator = indicator
  )
  fit <- .parameter_catalog_test_fit(
    coda::mcmc.list(coda::mcmc(draws)),
    list(theta = prior_spike_and_slab(prior("uniform", list(1, 2)),
                                      prior_inclusion = prior("spike", list(0.5))))
  )
  selection <- parameter_catalog_resolve(parameter_catalog(fit), "theta")
  mixed <- parameter_mixed_posterior(fit, selection, conditional = TRUE)
  marginal <- marginal_posterior(
    as_mixed_posteriors(fit, "theta", conditional = "theta", n_prior_samples = 500),
    "theta", prior_samples = TRUE, use_formula = FALSE, n_samples = 2048
  )
  expect_interval_support(support_of(mixed), c(1, 2), "theta")
  expect_identical(support_of(mixed)$bounds, support_of(marginal)$bounds)
  expect_identical(support_of(mixed)$exact, support_of(marginal)$exact)
  expect_identical(support_of(mixed)$type, support_of(marginal)$type)
  log_bf <- hand_bayes_factors(fit, "theta", mixed, c(1, 2), 1.01, components = FALSE)
  expect_identical(log_bf[["one_call"]], log_bf[["hand"]])
  expect_gt(abs(log_bf[["stale"]] - log_bf[["hand"]]), 0.1)
  # with the components of the draws, the unconditional support is not needed
  with_components <- hand_bayes_factors(fit, "theta", mixed, c(1, 2), 1.01)
  expect_identical(with_components[["stale"]], with_components[["hand"]])
  expect_equal(
    log_bf[["one_call"]],
    attr(hypothesis_BF(as.numeric(mixed), prior = prior("uniform", list(1, 2)),
                       hypothesis = "x = 1.01", parameter = "x", seed = 1), "raw_log_BF"),
    tolerance = 1e-8
  )
})

test_that("conditional gated allocation quantities declare the support of their inclusion event", {


  # (study, drug) gates drawn independently with probability 1/2, so that the
  # draws visit every gate state
  fit <- .random_effects_gated_total_variance_allocation_fit()
  draws <- BayesTools:::.generate_prior_sample_matrix(attr(fit, "prior_list"), 2000, seed = 42)
  gates <- grep("_indicator$", colnames(as.matrix(coda::as.mcmc.list(fit))), value = TRUE)
  set.seed(123)
  for(gate in gates){
    draws <- cbind(draws, stats::rbinom(nrow(draws), 1, 0.5))
    colnames(draws)[ncol(draws)] <- gate
  }
  fit <- replace_test_projection_draws(fit, coda::mcmc.list(coda::mcmc(draws)))
  catalog <- parameter_catalog(fit)
  reciprocal <- function(x) posterior_transform(x, "exp_lin", list(a = 0, b = -1))

  # a gate that is off puts the SD, the variance, and the total on the atom 0
  # and the variance proportion of the other component on 0; within the event
  # (the gates on) the atom is gone, except the proportion of 1 that remains
  for(case in list(
    list(name = "(mu) study: sd(intercept)", points = numeric()),
    list(name = "(mu) study: var(intercept)", points = numeric()),
    list(name = "(mu) allocation: sd_total", points = numeric()),
    list(name = "(mu) allocation: var_prop(drug)", points = 1)
  )){
    selection <- parameter_catalog_resolve(catalog, case$name)
    unconditional <- parameter_mixed_posterior(fit, selection)
    mixed <- parameter_mixed_posterior(fit, selection, conditional = TRUE)
    before <- posterior_metadata(unconditional, "support")
    support <- posterior_metadata(mixed, "support")

    # the bounds and their exactness are the catalog's; the points are those the
    # event can take, which are the declared atoms of the conditional draws
    expect_identical(support$bounds, before$bounds, info = case$name)
    expect_identical(support$exact, before$exact, info = case$name)
    expect_identical(support$points, case$points, info = case$name)
    expect_identical(support$type, if(length(case$points)) "mixed" else "interval",
                     info = case$name)
    atoms <- posterior_metadata(mixed, "atoms")
    expect_identical(sort(as.numeric(atoms$locations)), case$points, info = case$name)
    # (unconditionally the gate that is off still puts the quantity on 0)
    expect_true(0 %in% before$points, info = case$name)

    # a reciprocal of the conditional draws, which are away from 0, needs the
    # declared support to leave out the atom 0 (its image is infinite)
    stale <- mixed
    posterior_metadata(stale, "support") <- before
    expect_error(reciprocal(stale), class = "BayesTools_transformation_image_unavailable",
                 info = case$name)
    inverse <- reciprocal(mixed)
    expect_identical(posterior_metadata(inverse, "support")$points, case$points,
                     info = case$name)
  }
})
