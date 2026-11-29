skip_if_not_test_profile("unit")

test_that("KDE and posterior plots keep the continuous draw at another component's atom", {

  prior <- prior_mixture(list(prior("point", list(0)), prior("bernoulli", list(.3)),
    prior("uniform", list(1, 2))), is_null = c(TRUE, FALSE, FALSE))
  draws <- cbind(theta = c(0, 1, 1, 1.5), theta_indicator = c(1, 2, 3, 3))
  fit <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(draws)), list(theta = prior))
  selected <- parameter_catalog_resolve(parameter_catalog(fit), "theta")
  # Reference KDE of the two draws labelled uniform, normalized on [1, 2].
  slab <- c(1, 1.5)
  height <- as.numeric(.density_kde_gaussian_height(slab, 1.25, stats::bw.nrd0(slab), c(1, 2)))
  for(conditional in c(FALSE, TRUE)){
    bf <- hypothesis_BF(fit, "theta = 1.25", conditional = conditional, density_method = "KDE",
                        include_densities = TRUE, seed = 1)
    weights <- if(conditional) c(prior = 1/2, posterior = 2/3) else c(prior = 1/3, posterior = 1/2)
    expect_equal(as.numeric(bf$posterior_density), unname(weights["posterior"]) * height)
    expect_equal(exp(as.numeric(attr(bf, "raw_log_BF"))), unname(weights["prior"] / (weights["posterior"] * height)))
    for(samples in list(as_mixed_posteriors(fit, "theta", conditional = if(conditional) "theta"),
                        parameter_plot_samples(fit, selected, conditional = conditional))){
      data <- .plot_data_samples.simple(samples, "theta", 64, "lin", list(a = 3, b = 2), FALSE)
      expect_equal(data$density$samples, 3 + 2 * slab)
      expect_s3_class(plot_posterior(samples, "theta", plot_type = "ggplot"), "ggplot")
    }
  }
  mixed <- parameter_mixed_posterior(fit, selected)
  shuffled <- .bt_draws_subset_rows(mixed, c(4L, 2L, 3L))
  continuous <- function(x) as.numeric(.Savage_Dickey_BF.continuous_posterior(x, posterior_metadata(x, "atoms"))$samples)
  expect_identical(continuous(shuffled), c(1.5, 1))
  # Older producers can still identify the component from its exact support.
  atoms <- posterior_metadata(mixed, "atoms")
  atoms$continuous_rows <- NULL
  posterior_metadata(mixed, "atoms") <- atoms
  expect_identical(continuous(mixed), slab)
  # User declarations with aggregate masses alone have only their locations.
  mixed <- .posterior_components_set(mixed, NULL)
  expect_identical(continuous(mixed), 1.5)
})

test_that("whole factor plots select the continuous rows for each plotted column", {

  data <- data.frame(f = factor(rep(letters[1:3], 3L)))
  binary <- prior_factor("bernoulli", list(.5), contrast = "treatment")
  slab <- prior_factor("uniform", list(1, 2), contrast = "treatment")
  mixture <- prior_mixture(list(binary, slab), is_null = c(FALSE, FALSE))
  compile <- function(p) JAGS_formula(~ 1 + f, "mu", data,
    list(intercept = prior("normal", list(0, 1)), f = p))
  build <- function(p, rows, indicator = NULL){
    formula <- compile(p)
    draws <- .generate_prior_sample_matrix(formula$prior_list, nrow(rows), seed = 1)
    columns <- .JAGS_prior_factor_names("mu_f", formula$prior_list$mu_f)
    draws[, columns] <- rows
    if(!is.null(indicator)) draws[, "mu_f_indicator"] <- indicator
    .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(draws)), formula$prior_list,
                                list(mu = formula$formula_design))
  }
  binary_rows <- rbind(c(1, 0), c(0, 1))
  slab_rows <- rbind(c(1, 1.5), c(1.5, 1))
  fit <- build(mixture, rbind(binary_rows, slab_rows), c(1, 1, 2, 2))
  models <- list(list(fit = build(binary, binary_rows), prior_weights = 3, marglik = bridgesampling_object(0)),
    list(fit = build(slab, slab_rows), prior_weights = 1, marglik = bridgesampling_object(0)))
  averaged <- mix_posteriors(models, "mu_f", list(mu_f = c(FALSE, FALSE)), n_samples = 128L, seed = 4)
  for(samples in list(as_mixed_posteriors(fit, "mu_f"), averaged)){
    rows <- .bt_meta_get(samples$mu_f, "component") == 2L
    atoms <- posterior_metadata(samples$mu_f, "atoms")
    expect_equal(atoms$continuous_rows, rows)
    expected_mass <- if(identical(samples, averaged)) .75 else .5
    expect_equal(sum(atoms$mass), expected_mass)
    plot <- .plot_data_samples.factor(samples, "mu_f", 64, NULL, NULL, FALSE)
    expect_s3_class(plot_posterior(samples, "mu_f", plot_type = "ggplot"), "ggplot")
    for(i in 1:2){
      expect_equal(plot[[paste0("density", i)]]$samples, as.numeric(samples$mu_f[rows, i]))
    }
  }
})

test_that("ordered factor atoms use the eligible total states of each fitted model", {

  members <- prior_mixture(list(prior("point", list(0)), prior("bernoulli", list(.3)),
    prior("uniform", list(1, 2))), is_null = c(TRUE, FALSE, FALSE))
  build <- function(values, branches, levels){
    data <- expand.grid(f = ordered(levels, levels = levels), id = factor(1:4))
    comp <- JAGS_formula(~ 1 + (0 + f || id), "mu", data, list(intercept = prior("normal", list(0, 1))),
      prior_random = prior_random(id = random_block(sd = prior_ordered(members))))
    owner <- names(Filter(is.prior.ordered, comp$prior_list))
    spec <- .bt_ordered_spec(owner, comp$prior_list[[owner]])
    draws <- .generate_prior_sample_matrix(comp$prior_list, length(values), seed = 17)
    draws[, spec$total_names] <- values
    draws[, spec$total_node$spec$indicator] <- branches
    shares <- .bt_ordered_allocation_values(spec$allocations[[1L]], draws)
    draws[, spec$coefficient_names] <- values * shares
    list(owner = owner, fit = .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(draws)),
      comp$prior_list, list(mu = comp$formula_design)))
  }
  two <- build(c(0, 1, 1, 1.5), c(1, 2, 3, 3), c("low", "high"))
  raw <- as_mixed_posteriors(two$fit, two$owner, n_prior_samples = 128L)
  joint <- posterior_metadata(raw[[two$owner]], "atoms")
  expect_equal(as.numeric(joint$locations), c(0, 1))
  expect_equal(joint$mass, c(.25, .25))
  expect_equal(joint$component_probabilities, c(.25, .25, .5))
  plotted <- .plot_data_samples.factor(raw, two$owner, 64, NULL, NULL, FALSE)
  expect_equal(plotted$density1$samples, c(1, 1.5))
  # A subset of single-fit draws reconditions on the retained rows.
  subset <- .bt_draws_subset_rows(raw[[two$owner]], c(2L, 3L, 4L))
  margin <- .posterior_atoms_for_column(posterior_metadata(subset, "atoms"), 1L)
  expect_equal(margin$mass, 1/3)
  expect_identical(margin$continuous_rows, c(FALSE, TRUE, TRUE))

  # Under a random allocation an interior increment vanishes when the total
  # is zero and stays continuous at a nonzero Bernoulli total. The last
  # cumulative level equals the total and keeps both Bernoulli states.
  levels <- c("low", "mid", "high")
  a <- build(c(0, 1, 1.2, 1.5), c(1, 3, 3, 3), levels)
  b <- build(c(1, 1, 0, 1), rep(2L, 4L), levels)
  models <- list(list(fit = a$fit, prior_weights = 3, marglik = bridgesampling_object(0)),
    list(fit = b$fit, prior_weights = 1, marglik = bridgesampling_object(0)))
  for(condition in c(FALSE, TRUE)){
    mixed <- mix_posteriors(models, a$owner, list(c(FALSE, FALSE)),
      conditional = condition, n_samples = 1L, seed = 5)
    # Only model A receives an output draw. Model B supplies the atom at 1.
    source <- .bt_meta_get(mixed[[a$owner]], "ordered_source")
    expect_identical(source$model, 1L)
    p <- if(condition) c(1, 3)/13 else c(.25, .1875)
    joint <- posterior_metadata(mixed[[a$owner]], "atoms")
    expect_equal(as.numeric(joint$locations), c(0, 0))
    expect_equal(joint$mass, p[[1L]])
    transformed <- transform_factor_samples(mixed)[[a$owner]]
    defined <- posterior_metadata(transformed, "atoms")$marginals
    expect_equal(defined[[2L]]$mass, p[[1L]])
    order <- order(defined[[3L]]$locations[, 1L])
    expect_equal(as.numeric(defined[[3L]]$locations[order, 1L]), c(0, 1))
    expect_equal(defined[[3L]]$mass[order], p)
  }
  legacy <- source
  legacy$atom_population <- legacy$single_fit <- NULL
  expect_error(.bt_ordered_source_validate(legacy), "Recreate them from the original fitted models",
               class = "BayesTools_ordered_coordinates_unavailable")
  bad <- source
  bad$atom_population$counts[1L] <- 0
  expect_error(.bt_ordered_source_validate(bad), class = "BayesTools_ordered_coordinates_unavailable")
  # A separate cross-owner projection needs joint states of the extra
  # coordinate; the compact population certifies only its own ordered term.
  source$projection_context <- list(models = lapply(source$models, function(spec){
    list(specs = setNames(list(spec), spec$parameter), priors = list(extra = prior("normal", list(0, 1))))
  }), primitives = cbind(source$primitives, extra = 1))
  source$projection_design <- matrix(c(1, 1), 1L, dimnames = list("q", c(source$models[[1L]]$coefficient_names[1L], "extra")))
  row <- .bt_meta_set(0, "ordered_source", source)
  result <- .bt_ordered_source_semantics(row, matrix(1), "q")
  expect_error(posterior_measure_check(result, "atoms", "q"), "joint states from the complete fitted models",
               class = "BayesTools_formula_atoms_unavailable")
})
