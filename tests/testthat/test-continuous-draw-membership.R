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
